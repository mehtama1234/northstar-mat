#pragma once

#include "../oracle/mlip_dock_oracle.hpp"
#include "v2_avx2_omp_md.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v4 {

using oracle::AtomSystem;
using oracle_v2::EV_PER_A3_TO_GPA;
using oracle_v2::MLIPParams;
using oracle_v2::MLIPResult;

class MLIPEngine {
public:
    explicit MLIPEngine(double skin_A = 0.8) : skin_(skin_A) {}

    void compute_forces(const AtomSystem& sys, const MLIPParams& p, MLIPResult& out) {
        const std::size_t N = sys.N;
        if (out.fx.size() != N) {
            out.fx.resize(N);
            out.fy.resize(N);
            out.fz.resize(N);
            out.rho.resize(N);
        }
        if (dF_.size() != N) {
            dF_.resize(N);
        }

        if (needs_rebuild(sys, p)) {
            build_neighbor_list(sys, p);
        }

        const double L = p.box_L;
        const double invL = 1.0 / L;
        const double rc2 = p.rc * p.rc;
        const double inv_rc = 1.0 / p.rc;

        const double* __restrict__ px = sys.x.data();
        const double* __restrict__ py = sys.y.data();
        const double* __restrict__ pz = sys.z.data();
        double* __restrict__ rho_ptr = out.rho.data();
        double* __restrict__ dF_ptr = dF_.data();
        double* __restrict__ fx_ptr = out.fx.data();
        double* __restrict__ fy_ptr = out.fy.data();
        double* __restrict__ fz_ptr = out.fz.data();

        double u_emb_total = 0.0;
        double u_pair_twice = 0.0;
        double virial_twice = 0.0;

#ifdef _OPENMP
#pragma omp parallel num_threads(N < 1024 ? std::min(2, omp_get_max_threads()) : omp_get_max_threads()) reduction(+ : u_emb_total, u_pair_twice, virial_twice)
#endif
        {
            // ----------------------------------------------------------------
            // Pass 1: Local radial-embedding density rho_i & F'(rho_i)
            // ----------------------------------------------------------------
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (std::size_t i = 0; i < N; ++i) {
                const double xi = px[i];
                const double yi = py[i];
                const double zi = pz[i];
                const auto& nbrs = nbr_list_[i];
                const std::size_t nn = nbrs.size();
                const int* __restrict__ nptr = nbrs.data();

                double rho_i = 0.0;
                std::size_t k = 0;

#if defined(__AVX2__) && defined(__FMA__)
                const __m256d v_xi = _mm256_set1_pd(xi);
                const __m256d v_yi = _mm256_set1_pd(yi);
                const __m256d v_zi = _mm256_set1_pd(zi);
                const __m256d v_L = _mm256_set1_pd(L);
                const __m256d v_invL = _mm256_set1_pd(invL);
                const __m256d v_rc2 = _mm256_set1_pd(rc2);
                const __m256d v_inv_rc = _mm256_set1_pd(inv_rc);
                const __m256d v_neg_eta = _mm256_set1_pd(-p.bp_eta);
                const __m256d v_rs = _mm256_set1_pd(p.bp_rs);
                const __m256d v_one = _mm256_set1_pd(1.0);
                const __m256d v_zero = _mm256_setzero_pd();
                const __m256d v_c10 = _mm256_set1_pd(10.0);
                const __m256d v_cm15 = _mm256_set1_pd(-15.0);
                const __m256d v_c6 = _mm256_set1_pd(6.0);

                __m256d v_rho = _mm256_setzero_pd();

                for (; k + 3 < nn; k += 4) {
                    const int j0 = nptr[k];
                    const int j1 = nptr[k + 1];
                    const int j2 = nptr[k + 2];
                    const int j3 = nptr[k + 3];

                    const __m256d xj = _mm256_set_pd(px[j3], px[j2], px[j1], px[j0]);
                    const __m256d yj = _mm256_set_pd(py[j3], py[j2], py[j1], py[j0]);
                    const __m256d zj = _mm256_set_pd(pz[j3], pz[j2], pz[j1], pz[j0]);

                    __m256d dx = _mm256_sub_pd(v_xi, xj);
                    __m256d dy = _mm256_sub_pd(v_yi, yj);
                    __m256d dz = _mm256_sub_pd(v_zi, zj);

                    dx = _mm256_fnmadd_pd(
                        v_L,
                        _mm256_round_pd(_mm256_mul_pd(dx, v_invL),
                                        _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC),
                        dx);
                    dy = _mm256_fnmadd_pd(
                        v_L,
                        _mm256_round_pd(_mm256_mul_pd(dy, v_invL),
                                        _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC),
                        dy);
                    dz = _mm256_fnmadd_pd(
                        v_L,
                        _mm256_round_pd(_mm256_mul_pd(dz, v_invL),
                                        _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC),
                        dz);

                    const __m256d r2 = _mm256_fmadd_pd(dz, dz, _mm256_fmadd_pd(dy, dy, _mm256_mul_pd(dx, dx)));
                    const __m256d mask = _mm256_and_pd(_mm256_cmp_pd(r2, v_rc2, _CMP_LT_OQ),
                                                       _mm256_cmp_pd(r2, v_zero, _CMP_GT_OQ));
                    if (_mm256_movemask_pd(mask) == 0) {
                        continue;
                    }

                    const __m256d r = _mm256_sqrt_pd(_mm256_blendv_pd(v_rc2, r2, mask));
                    const __m256d s = _mm256_mul_pd(r, v_inv_rc);
                    const __m256d u = _mm256_sub_pd(v_one, s);
                    const __m256d u2 = _mm256_mul_pd(u, u);
                    const __m256d u3 = _mm256_mul_pd(u2, u);
                    const __m256d poly = _mm256_fmadd_pd(u, _mm256_fmadd_pd(v_c6, u, v_cm15), v_c10);
                    const __m256d fc = _mm256_mul_pd(u3, poly);

                    const __m256d drs = _mm256_sub_pd(r, v_rs);
                    const __m256d arg = _mm256_mul_pd(v_neg_eta, _mm256_mul_pd(drs, drs));
                    const __m256d psi = _mm256_and_pd(_mm256_mul_pd(v2::exp_pd_avx2(arg), fc), mask);
                    v_rho = _mm256_add_pd(v_rho, psi);
                }

                rho_i += v2::hsum256_pd(v_rho);
#endif

                for (; k < nn; ++k) {
                    const int j = nptr[k];
                    const double dx = oracle::minimum_image(xi - px[j], L, invL);
                    const double dy = oracle::minimum_image(yi - py[j], L, invL);
                    const double dz = oracle::minimum_image(zi - pz[j], L, invL);
                    const double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < rc2 && r2 > 0.0) {
                        const double r = std::sqrt(r2);
                        double fc = 0.0, dfc = 0.0;
                        oracle_v2::mlip_cutoff(r, inv_rc, fc, dfc);
                        const double drs = r - p.bp_rs;
                        rho_i += std::exp(-p.bp_eta * drs * drs) * fc;
                    }
                }

                rho_ptr[i] = rho_i;
                u_emb_total += oracle_v2::mlip_embedding(rho_i, p);
                dF_ptr[i] = oracle_v2::mlip_embedding_deriv(rho_i, p);
            }
            // Implicit barrier at end of omp for ensures all dF_ptr[j] are visible!

            // ----------------------------------------------------------------
            // Pass 2: Vectorized pair + many-body forces & exact virial trace
            // ----------------------------------------------------------------
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (std::size_t i = 0; i < N; ++i) {
                const double xi = px[i];
                const double yi = py[i];
                const double zi = pz[i];
                const double dFi = dF_ptr[i];

                const auto& nbrs = nbr_list_[i];
                const std::size_t nn = nbrs.size();
                const int* __restrict__ nptr = nbrs.data();

                double fxi = 0.0, fyi = 0.0, fzi = 0.0;
                double up_i = 0.0, vir_i = 0.0;
                std::size_t k = 0;

#if defined(__AVX2__) && defined(__FMA__)
                const __m256d v_xi = _mm256_set1_pd(xi);
                const __m256d v_yi = _mm256_set1_pd(yi);
                const __m256d v_zi = _mm256_set1_pd(zi);
                const __m256d v_dFi = _mm256_set1_pd(dFi);
                const __m256d v_L = _mm256_set1_pd(L);
                const __m256d v_invL = _mm256_set1_pd(invL);
                const __m256d v_rc2 = _mm256_set1_pd(rc2);
                const __m256d v_inv_rc = _mm256_set1_pd(inv_rc);
                const __m256d v_neg30_inv_rc = _mm256_set1_pd(-30.0 * inv_rc);
                const __m256d v_De = _mm256_set1_pd(p.pair_De);
                const __m256d v_neg2aDe = _mm256_set1_pd(-2.0 * p.pair_alpha * p.pair_De);
                const __m256d v_neg_alpha = _mm256_set1_pd(-p.pair_alpha);
                const __m256d v_r0 = _mm256_set1_pd(p.pair_r0);
                const __m256d v_neg_eta = _mm256_set1_pd(-p.bp_eta);
                const __m256d v_neg2eta = _mm256_set1_pd(-2.0 * p.bp_eta);
                const __m256d v_rs = _mm256_set1_pd(p.bp_rs);
                const __m256d v_one = _mm256_set1_pd(1.0);
                const __m256d v_two = _mm256_set1_pd(2.0);
                const __m256d v_zero = _mm256_setzero_pd();
                const __m256d v_c10 = _mm256_set1_pd(10.0);
                const __m256d v_cm15 = _mm256_set1_pd(-15.0);
                const __m256d v_c6 = _mm256_set1_pd(6.0);

                __m256d v_fxi = _mm256_setzero_pd();
                __m256d v_fyi = _mm256_setzero_pd();
                __m256d v_fzi = _mm256_setzero_pd();
                __m256d v_upi = _mm256_setzero_pd();
                __m256d v_viri = _mm256_setzero_pd();

                for (; k + 3 < nn; k += 4) {
                    const int j0 = nptr[k];
                    const int j1 = nptr[k + 1];
                    const int j2 = nptr[k + 2];
                    const int j3 = nptr[k + 3];

                    const __m256d xj = _mm256_set_pd(px[j3], px[j2], px[j1], px[j0]);
                    const __m256d yj = _mm256_set_pd(py[j3], py[j2], py[j1], py[j0]);
                    const __m256d zj = _mm256_set_pd(pz[j3], pz[j2], pz[j1], pz[j0]);

                    __m256d dx = _mm256_sub_pd(v_xi, xj);
                    __m256d dy = _mm256_sub_pd(v_yi, yj);
                    __m256d dz = _mm256_sub_pd(v_zi, zj);

                    dx = _mm256_fnmadd_pd(
                        v_L,
                        _mm256_round_pd(_mm256_mul_pd(dx, v_invL),
                                        _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC),
                        dx);
                    dy = _mm256_fnmadd_pd(
                        v_L,
                        _mm256_round_pd(_mm256_mul_pd(dy, v_invL),
                                        _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC),
                        dy);
                    dz = _mm256_fnmadd_pd(
                        v_L,
                        _mm256_round_pd(_mm256_mul_pd(dz, v_invL),
                                        _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC),
                        dz);

                    const __m256d r2 = _mm256_fmadd_pd(dz, dz, _mm256_fmadd_pd(dy, dy, _mm256_mul_pd(dx, dx)));
                    const __m256d mask = _mm256_and_pd(_mm256_cmp_pd(r2, v_rc2, _CMP_LT_OQ),
                                                       _mm256_cmp_pd(r2, v_zero, _CMP_GT_OQ));
                    if (_mm256_movemask_pd(mask) == 0) {
                        continue;
                    }

                    const __m256d r2_safe = _mm256_blendv_pd(v_rc2, r2, mask);
                    const __m256d r = _mm256_sqrt_pd(r2_safe);
                    const __m256d inv_r = _mm256_div_pd(v_one, r);

                    const __m256d s = _mm256_mul_pd(r, v_inv_rc);
                    const __m256d u = _mm256_sub_pd(v_one, s);
                    const __m256d u2 = _mm256_mul_pd(u, u);
                    const __m256d u3 = _mm256_mul_pd(u2, u);
                    const __m256d poly = _mm256_fmadd_pd(u, _mm256_fmadd_pd(v_c6, u, v_cm15), v_c10);
                    const __m256d fc = _mm256_mul_pd(u3, poly);
                    const __m256d dfc = _mm256_mul_pd(_mm256_mul_pd(v_neg30_inv_rc, u2), _mm256_mul_pd(s, s));

                    const __m256d e1 = v2::exp_pd_avx2(_mm256_mul_pd(v_neg_alpha, _mm256_sub_pd(r, v_r0)));
                    const __m256d e2 = _mm256_mul_pd(e1, e1);
                    const __m256d phi0 = _mm256_mul_pd(v_De, _mm256_fnmadd_pd(v_two, e1, e2));
                    const __m256d dphi0 = _mm256_mul_pd(v_neg2aDe, _mm256_sub_pd(e2, e1));
                    const __m256d phi = _mm256_and_pd(_mm256_mul_pd(phi0, fc), mask);
                    const __m256d dphi = _mm256_fmadd_pd(dphi0, fc, _mm256_mul_pd(phi0, dfc));

                    const __m256d drs = _mm256_sub_pd(r, v_rs);
                    const __m256d g_bp = v2::exp_pd_avx2(_mm256_mul_pd(v_neg_eta, _mm256_mul_pd(drs, drs)));
                    const __m256d dpsi = _mm256_mul_pd(g_bp, _mm256_fmadd_pd(_mm256_mul_pd(v_neg2eta, drs), fc, dfc));

                    const __m256d v_dFj = _mm256_set_pd(dF_ptr[j3], dF_ptr[j2], dF_ptr[j1], dF_ptr[j0]);
                    const __m256d dU_dr = _mm256_fmadd_pd(_mm256_add_pd(v_dFi, v_dFj), dpsi, dphi);
                    const __m256d f_over_r =
                        _mm256_and_pd(_mm256_sub_pd(v_zero, _mm256_mul_pd(dU_dr, inv_r)), mask);

                    v_upi = _mm256_add_pd(v_upi, phi);
                    v_viri = _mm256_fmadd_pd(f_over_r, r2_safe, v_viri);
                    v_fxi = _mm256_fmadd_pd(f_over_r, dx, v_fxi);
                    v_fyi = _mm256_fmadd_pd(f_over_r, dy, v_fyi);
                    v_fzi = _mm256_fmadd_pd(f_over_r, dz, v_fzi);
                }

                fxi += v2::hsum256_pd(v_fxi);
                fyi += v2::hsum256_pd(v_fyi);
                fzi += v2::hsum256_pd(v_fzi);
                up_i += v2::hsum256_pd(v_upi);
                vir_i += v2::hsum256_pd(v_viri);
#endif

                for (; k < nn; ++k) {
                    const int j = nptr[k];
                    const double dx = oracle::minimum_image(xi - px[j], L, invL);
                    const double dy = oracle::minimum_image(yi - py[j], L, invL);
                    const double dz = oracle::minimum_image(zi - pz[j], L, invL);
                    const double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < rc2 && r2 > 0.0) {
                        const double r = std::sqrt(r2);
                        const double inv_r = 1.0 / r;
                        double fc = 0.0, dfc = 0.0;
                        oracle_v2::mlip_cutoff(r, inv_rc, fc, dfc);

                        const double e1 = std::exp(-p.pair_alpha * (r - p.pair_r0));
                        const double e2 = e1 * e1;
                        const double phi0 = p.pair_De * (e2 - 2.0 * e1);
                        const double dphi0 = -2.0 * p.pair_alpha * p.pair_De * (e2 - e1);
                        const double phi = phi0 * fc;
                        const double dphi = dphi0 * fc + phi0 * dfc;

                        const double drs = r - p.bp_rs;
                        const double g_bp = std::exp(-p.bp_eta * drs * drs);
                        const double dpsi = g_bp * (-2.0 * p.bp_eta * drs * fc + dfc);

                        const double dU_dr = dphi + (dFi + dF_ptr[j]) * dpsi;
                        const double f_over_r = -dU_dr * inv_r;

                        up_i += phi;
                        vir_i += f_over_r * r2;
                        fxi += f_over_r * dx;
                        fyi += f_over_r * dy;
                        fzi += f_over_r * dz;
                    }
                }

                fx_ptr[i] = fxi;
                fy_ptr[i] = fyi;
                fz_ptr[i] = fzi;
                u_pair_twice += up_i;
                virial_twice += vir_i;
            }
        }

        const double vol = L * L * L;
        out.potential_energy = u_emb_total + 0.5 * u_pair_twice;
        out.virial_eV = 0.5 * virial_twice;
        out.virial_pressure_GPa = (out.virial_eV / (3.0 * vol)) * EV_PER_A3_TO_GPA;
    }

    void reset() { built_ = false; }

private:
    double skin_ = 0.8;
    bool built_ = false;
    double cached_L_ = -1.0;
    double cached_rc_ = -1.0;
    std::vector<double> ref_x_, ref_y_, ref_z_;
    std::vector<double> dF_;
    std::vector<int> cell_id_, cell_count_, cell_offset_, cell_cursor_, cell_atoms_;
    std::vector<std::vector<int>> nbr_list_;

    bool needs_rebuild(const AtomSystem& sys, const MLIPParams& p) const {
        if (!built_ || nbr_list_.size() != sys.N || cached_L_ != p.box_L || cached_rc_ != p.rc) {
            return true;
        }
        const double L = p.box_L;
        const double invL = 1.0 / L;
        const double thresh2 = (0.5 * skin_) * (0.5 * skin_);
        for (std::size_t i = 0; i < sys.N; ++i) {
            const double dx = oracle::minimum_image(sys.x[i] - ref_x_[i], L, invL);
            const double dy = oracle::minimum_image(sys.y[i] - ref_y_[i], L, invL);
            const double dz = oracle::minimum_image(sys.z[i] - ref_z_[i], L, invL);
            if (dx * dx + dy * dy + dz * dz > thresh2) {
                return true;
            }
        }
        return false;
    }

    void build_neighbor_list(const AtomSystem& sys, const MLIPParams& p) {
        const std::size_t N = sys.N;
        const double L = p.box_L;
        const double invL = 1.0 / L;
        const double r_list = std::min(p.rc + skin_, 0.499 * L);
        const double r_list2 = r_list * r_list;

        cached_L_ = L;
        cached_rc_ = p.rc;
        built_ = true;
        ref_x_ = sys.x;
        ref_y_ = sys.y;
        ref_z_ = sys.z;

        nbr_list_.resize(N);

        const int nc = std::max(3, static_cast<int>(std::floor(L / r_list)));
        const double inv_cell = static_cast<double>(nc) * invL;
        const int ncells = nc * nc * nc;

        cell_id_.resize(N);
        cell_count_.assign(static_cast<std::size_t>(ncells), 0);
        for (std::size_t i = 0; i < N; ++i) {
            double wx = sys.x[i] - L * std::floor(sys.x[i] * invL);
            double wy = sys.y[i] - L * std::floor(sys.y[i] * invL);
            double wz = sys.z[i] - L * std::floor(sys.z[i] * invL);
            int cx = std::clamp(static_cast<int>(wx * inv_cell), 0, nc - 1);
            int cy = std::clamp(static_cast<int>(wy * inv_cell), 0, nc - 1);
            int cz = std::clamp(static_cast<int>(wz * inv_cell), 0, nc - 1);
            const int cid = (cz * nc + cy) * nc + cx;
            cell_id_[i] = cid;
            ++cell_count_[static_cast<std::size_t>(cid)];
        }

        cell_offset_.resize(static_cast<std::size_t>(ncells) + 1);
        cell_offset_[0] = 0;
        for (int c = 0; c < ncells; ++c) {
            cell_offset_[static_cast<std::size_t>(c + 1)] =
                cell_offset_[static_cast<std::size_t>(c)] + cell_count_[static_cast<std::size_t>(c)];
        }
        cell_cursor_ = cell_offset_;
        cell_atoms_.resize(N);
        for (std::size_t i = 0; i < N; ++i) {
            const int cid = cell_id_[i];
            cell_atoms_[static_cast<std::size_t>(cell_cursor_[static_cast<std::size_t>(cid)]++)] =
                static_cast<int>(i);
        }

        const double* __restrict__ px = sys.x.data();
        const double* __restrict__ py = sys.y.data();
        const double* __restrict__ pz = sys.z.data();

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (std::size_t i = 0; i < N; ++i) {
            auto& nbrs = nbr_list_[i];
            nbrs.clear();
            const double xi = px[i];
            const double yi = py[i];
            const double zi = pz[i];
            const int cid = cell_id_[i];
            const int cx = cid % nc;
            const int cy = (cid / nc) % nc;
            const int cz = cid / (nc * nc);

            for (int dz_c = -1; dz_c <= 1; ++dz_c) {
                const int ncz = (cz + dz_c + nc) % nc;
                for (int dy_c = -1; dy_c <= 1; ++dy_c) {
                    const int ncy = (cy + dy_c + nc) % nc;
                    for (int dx_c = -1; dx_c <= 1; ++dx_c) {
                        const int ncx = (cx + dx_c + nc) % nc;
                        const int ncid = (ncz * nc + ncy) * nc + ncx;
                        const int beg = cell_offset_[static_cast<std::size_t>(ncid)];
                        const int end = cell_offset_[static_cast<std::size_t>(ncid + 1)];
                        for (int idx = beg; idx < end; ++idx) {
                            const int j = cell_atoms_[static_cast<std::size_t>(idx)];
                            if (static_cast<std::size_t>(j) == i) continue;
                            const double dx = oracle::minimum_image(xi - px[j], L, invL);
                            const double dy = oracle::minimum_image(yi - py[j], L, invL);
                            const double dz = oracle::minimum_image(zi - pz[j], L, invL);
                            const double r2 = dx * dx + dy * dy + dz * dz;
                            if (r2 < r_list2 && r2 > 0.0) {
                                nbrs.push_back(j);
                            }
                        }
                    }
                }
            }
        }
    }
};

inline MLIPResult compute_forces(const AtomSystem& sys, const MLIPParams& p) {
    MLIPEngine eng(0.8);
    MLIPResult out;
    eng.compute_forces(sys, p, out);
    return out;
}

} // namespace northstar::mat::v4
