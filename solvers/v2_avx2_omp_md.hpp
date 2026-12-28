#pragma once

#include "../oracle/md_oracle.hpp"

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

namespace northstar::mat::v2 {

using oracle::AtomSystem;
using oracle::CutoffConstants;
using oracle::ForceParams;
using oracle::ForceResult;
using oracle::K_ACC_A2_FS2_PER_EV_U;

#if defined(__AVX2__) && defined(__FMA__)

// Exact (< 1e-15 relative error) 4-wide FP64 exp(x) for x in [-700, 0] using Cody-Waite + degree-12 Horner
inline __m256d exp_pd_avx2(__m256d x) {
    const __m256d v_min = _mm256_set1_pd(-700.0);
    const __m256d v_max = _mm256_set1_pd(700.0);
    x = _mm256_max_pd(v_min, _mm256_min_pd(v_max, x));

    const __m256d v_inv_ln2 = _mm256_set1_pd(1.44269504088896340736);
    const __m256d v_ln2_hi = _mm256_set1_pd(6.93147180369123816490e-01);
    const __m256d v_ln2_lo = _mm256_set1_pd(1.90821492927058770002e-10);

    const __m256d kf = _mm256_round_pd(_mm256_mul_pd(x, v_inv_ln2),
                                       _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
    __m256d t = _mm256_fnmadd_pd(kf, v_ln2_hi, x);
    t = _mm256_fnmadd_pd(kf, v_ln2_lo, t);

    // Degree-12 Taylor polynomial for exp(t) on |t| <= ln(2)/2
    __m256d p = _mm256_set1_pd(1.0 / 479001600.0); // 1/12!
    p = _mm256_fmadd_pd(p, t, _mm256_set1_pd(1.0 / 39916800.0));  // 1/11!
    p = _mm256_fmadd_pd(p, t, _mm256_set1_pd(1.0 / 3628800.0));   // 1/10!
    p = _mm256_fmadd_pd(p, t, _mm256_set1_pd(1.0 / 362880.0));    // 1/9!
    p = _mm256_fmadd_pd(p, t, _mm256_set1_pd(1.0 / 40320.0));     // 1/8!
    p = _mm256_fmadd_pd(p, t, _mm256_set1_pd(1.0 / 5040.0));      // 1/7!
    p = _mm256_fmadd_pd(p, t, _mm256_set1_pd(1.0 / 720.0));       // 1/6!
    p = _mm256_fmadd_pd(p, t, _mm256_set1_pd(1.0 / 120.0));       // 1/5!
    p = _mm256_fmadd_pd(p, t, _mm256_set1_pd(1.0 / 24.0));        // 1/4!
    p = _mm256_fmadd_pd(p, t, _mm256_set1_pd(1.0 / 6.0));         // 1/3!
    p = _mm256_fmadd_pd(p, t, _mm256_set1_pd(0.5));               // 1/2!
    p = _mm256_fmadd_pd(p, t, _mm256_set1_pd(1.0));               // 1/1!
    p = _mm256_fmadd_pd(p, t, _mm256_set1_pd(1.0));               // 1/0!

    // Scale by 2^k via IEEE-754 exponent bits
    const __m128i ki32 = _mm256_cvtpd_epi32(kf);
    const __m256i ki64 = _mm256_cvtepi32_epi64(ki32);
    const __m256i exp_bits = _mm256_slli_epi64(_mm256_add_epi64(ki64, _mm256_set1_epi64x(1023)), 52);
    const __m256d scale = _mm256_castsi256_pd(exp_bits);
    return _mm256_mul_pd(p, scale);
}

inline double hsum256_pd(__m256d v) {
    const __m128d lo = _mm256_castpd256_pd128(v);
    const __m128d hi = _mm256_extractf128_pd(v, 1);
    const __m128d sum2 = _mm_add_pd(lo, hi);
    const __m128d shuf = _mm_unpackhi_pd(sum2, sum2);
    return _mm_cvtsd_f64(_mm_add_sd(sum2, shuf));
}

#endif

class VerletEngine {
public:
    explicit VerletEngine(double skin_A = 1.0) : skin_(skin_A) {}

    void compute_forces(const AtomSystem& sys, const ForceParams& p, ForceResult& out) {
        const std::size_t N = sys.N;
        if (out.fx.size() != N) {
            out.fx.resize(N);
            out.fy.resize(N);
            out.fz.resize(N);
        }

        if (needs_rebuild(sys, p)) {
            build_neighbor_list(sys, p);
        }

        const CutoffConstants c = oracle::precompute_cutoff(p);
        const double L = p.box_L;
        const double invL = 1.0 / L;
        const double sig2 = p.lj_sigma * p.lj_sigma;
        const double eps4 = 4.0 * p.lj_epsilon;
        const double eps24 = 24.0 * p.lj_epsilon;
        const double kappa = p.kappa;

        const double* __restrict__ px = sys.x.data();
        const double* __restrict__ py = sys.y.data();
        const double* __restrict__ pz = sys.z.data();
        const double* __restrict__ pq = sys.q.data();
        double* __restrict__ fx = out.fx.data();
        double* __restrict__ fy = out.fy.data();
        double* __restrict__ fz = out.fz.data();

        double total_u_twice = 0.0;

#ifdef _OPENMP
#pragma omp parallel for schedule(guided, 16) reduction(+ : total_u_twice)
#endif
        for (std::size_t i = 0; i < N; ++i) {
            const double xi = px[i];
            const double yi = py[i];
            const double zi = pz[i];
            const double qi = pq[i];
            const double cq_i = c.coul_pref * qi;

            const auto& nbrs = nbr_list_[i];
            const std::size_t nn = nbrs.size();
            const int* __restrict__ nptr = nbrs.data();

            double fxi = 0.0;
            double fyi = 0.0;
            double fzi = 0.0;
            double ui = 0.0;

            std::size_t k = 0;

#if defined(__AVX2__) && defined(__FMA__)
            const __m256d v_xi = _mm256_set1_pd(xi);
            const __m256d v_yi = _mm256_set1_pd(yi);
            const __m256d v_zi = _mm256_set1_pd(zi);
            const __m256d v_cqi = _mm256_set1_pd(cq_i);
            const __m256d v_L = _mm256_set1_pd(L);
            const __m256d v_invL = _mm256_set1_pd(invL);
            const __m256d v_rc = _mm256_set1_pd(c.rc);
            const __m256d v_rc2 = _mm256_set1_pd(c.rc2);
            const __m256d v_sig2 = _mm256_set1_pd(sig2);
            const __m256d v_eps4 = _mm256_set1_pd(eps4);
            const __m256d v_eps24 = _mm256_set1_pd(eps24);
            const __m256d v_u_lj_rc = _mm256_set1_pd(c.u_lj_rc);
            const __m256d v_du_lj_rc = _mm256_set1_pd(c.du_lj_rc);
            const __m256d v_u_y0_rc = _mm256_set1_pd(c.u_y0_rc);
            const __m256d v_du_y0_rc = _mm256_set1_pd(c.du_y0_rc);
            const __m256d v_kappa = _mm256_set1_pd(kappa);
            const __m256d v_neg_kappa = _mm256_set1_pd(-kappa);
            const __m256d v_one = _mm256_set1_pd(1.0);
            const __m256d v_two = _mm256_set1_pd(2.0);
            const __m256d v_zero = _mm256_setzero_pd();

            __m256d v_fxi = _mm256_setzero_pd();
            __m256d v_fyi = _mm256_setzero_pd();
            __m256d v_fzi = _mm256_setzero_pd();
            __m256d v_ui = _mm256_setzero_pd();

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
                const __m256d mask_lt = _mm256_cmp_pd(r2, v_rc2, _CMP_LT_OQ);
                const __m256d mask_gt = _mm256_cmp_pd(r2, v_zero, _CMP_GT_OQ);
                const __m256d mask = _mm256_and_pd(mask_lt, mask_gt);
                if (_mm256_movemask_pd(mask) == 0) {
                    continue;
                }

                const __m256d r2_safe = _mm256_blendv_pd(v_rc2, r2, mask);
                const __m256d r = _mm256_sqrt_pd(r2_safe);
                const __m256d inv_r = _mm256_div_pd(v_one, r);
                const __m256d inv_r2 = _mm256_mul_pd(inv_r, inv_r);
                const __m256d dr = _mm256_sub_pd(r, v_rc);

                // Shifted-Force LJ 12-6
                const __m256d sr2 = _mm256_mul_pd(v_sig2, inv_r2);
                const __m256d sr6 = _mm256_mul_pd(_mm256_mul_pd(sr2, sr2), sr2);
                const __m256d sr12 = _mm256_mul_pd(sr6, sr6);

                const __m256d u_lj_raw = _mm256_mul_pd(v_eps4, _mm256_sub_pd(sr12, sr6));
                const __m256d u_lj = _mm256_fnmadd_pd(dr, v_du_lj_rc, _mm256_sub_pd(u_lj_raw, v_u_lj_rc));

                const __m256d f_lj_term = _mm256_fmsub_pd(v_two, sr12, sr6);
                const __m256d f_lj =
                    _mm256_fmadd_pd(_mm256_mul_pd(v_eps24, inv_r), f_lj_term, v_du_lj_rc);

                // Shifted-Force Screened Coulomb (Yukawa)
                const __m256d qj = _mm256_set_pd(pq[j3], pq[j2], pq[j1], pq[j0]);
                const __m256d qq = _mm256_mul_pd(v_cqi, qj);

                const __m256d kr = _mm256_mul_pd(v_kappa, r);
                const __m256d exp_kr = exp_pd_avx2(_mm256_mul_pd(v_neg_kappa, r));
                const __m256d u_y0 = _mm256_mul_pd(exp_kr, inv_r);
                const __m256d neg_du_y0 = _mm256_mul_pd(_mm256_mul_pd(exp_kr, inv_r2),
                                                        _mm256_add_pd(v_one, kr));

                const __m256d u_y = _mm256_mul_pd(
                    qq, _mm256_fnmadd_pd(dr, v_du_y0_rc, _mm256_sub_pd(u_y0, v_u_y0_rc)));
                const __m256d f_y = _mm256_mul_pd(qq, _mm256_add_pd(neg_du_y0, v_du_y0_rc));

                const __m256d u_tot = _mm256_and_pd(_mm256_add_pd(u_lj, u_y), mask);
                const __m256d f_over_r =
                    _mm256_and_pd(_mm256_mul_pd(_mm256_add_pd(f_lj, f_y), inv_r), mask);

                v_ui = _mm256_add_pd(v_ui, u_tot);
                v_fxi = _mm256_fmadd_pd(f_over_r, dx, v_fxi);
                v_fyi = _mm256_fmadd_pd(f_over_r, dy, v_fyi);
                v_fzi = _mm256_fmadd_pd(f_over_r, dz, v_fzi);
            }

            fxi += hsum256_pd(v_fxi);
            fyi += hsum256_pd(v_fyi);
            fzi += hsum256_pd(v_fzi);
            ui += hsum256_pd(v_ui);
#endif

            // Scalar tail
            for (; k < nn; ++k) {
                const int j = nptr[k];
                double dx = xi - px[j];
                double dy = yi - py[j];
                double dz = zi - pz[j];
                dx -= L * std::round(dx * invL);
                dy -= L * std::round(dy * invL);
                dz -= L * std::round(dz * invL);
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < c.rc2 && r2 > 0.0) {
                    const double r = std::sqrt(r2);
                    const double inv_r = 1.0 / r;
                    const double inv_r2 = inv_r * inv_r;

                    const double sr2 = sig2 * inv_r2;
                    const double sr6 = sr2 * sr2 * sr2;
                    const double sr12 = sr6 * sr6;
                    const double u_lj = eps4 * (sr12 - sr6) - c.u_lj_rc - (r - c.rc) * c.du_lj_rc;
                    const double f_lj = eps24 * inv_r * (2.0 * sr12 - sr6) + c.du_lj_rc;

                    const double qq = cq_i * pq[j];
                    double u_y = 0.0;
                    double f_y = 0.0;
                    if (qq != 0.0) {
                        const double exp_kr = std::exp(-kappa * r);
                        const double u_y0 = exp_kr * inv_r;
                        const double du_y0 = -exp_kr * inv_r2 * (1.0 + kappa * r);
                        u_y = qq * (u_y0 - c.u_y0_rc - (r - c.rc) * c.du_y0_rc);
                        f_y = qq * (-du_y0 + c.du_y0_rc);
                    }

                    ui += (u_lj + u_y);
                    const double f_over_r = (f_lj + f_y) * inv_r;
                    fxi += f_over_r * dx;
                    fyi += f_over_r * dy;
                    fzi += f_over_r * dz;
                }
            }

            fx[i] = fxi;
            fy[i] = fyi;
            fz[i] = fzi;
            total_u_twice += ui;
        }

        out.potential_energy = 0.5 * total_u_twice;
    }

    int rebuild_count() const { return rebuilds_; }

    void reset() {
        built_ = false;
        rebuilds_ = 0;
    }

private:
    bool needs_rebuild(const AtomSystem& sys, const ForceParams& p) const {
        if (!built_ || ref_x_.size() != sys.N || last_L_ != p.box_L || last_rc_ != p.rc) {
            return true;
        }
        const double max_disp2 = 0.25 * skin_ * skin_;
        const double L = p.box_L;
        const double invL = 1.0 / L;
        for (std::size_t i = 0; i < sys.N; ++i) {
            double dx = sys.x[i] - ref_x_[i];
            double dy = sys.y[i] - ref_y_[i];
            double dz = sys.z[i] - ref_z_[i];
            dx -= L * std::round(dx * invL);
            dy -= L * std::round(dy * invL);
            dz -= L * std::round(dz * invL);
            if (dx * dx + dy * dy + dz * dz > max_disp2) {
                return true;
            }
        }
        return false;
    }

    void build_neighbor_list(const AtomSystem& sys, const ForceParams& p) {
        const std::size_t N = sys.N;
        const double L = p.box_L;
        const double invL = 1.0 / L;
        const double r_list = std::min(p.rc + skin_, 0.499 * L);
        const double r_list2 = r_list * r_list;

        ref_x_ = sys.x;
        ref_y_ = sys.y;
        ref_z_ = sys.z;
        last_L_ = L;
        last_rc_ = p.rc;
        built_ = true;
        ++rebuilds_;

        nbr_list_.resize(N);

        const int nc = static_cast<int>(std::floor(L / r_list));
        if (nc < 3) {
            // Small box fallback: parallel all-pairs neighbor list
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for (std::size_t i = 0; i < N; ++i) {
                auto& nbrs = nbr_list_[i];
                nbrs.clear();
                const double xi = sys.x[i];
                const double yi = sys.y[i];
                const double zi = sys.z[i];
                for (std::size_t j = 0; j < N; ++j) {
                    if (i == j) continue;
                    double dx = xi - sys.x[j];
                    double dy = yi - sys.y[j];
                    double dz = zi - sys.z[j];
                    dx -= L * std::round(dx * invL);
                    dy -= L * std::round(dy * invL);
                    dz -= L * std::round(dz * invL);
                    if (dx * dx + dy * dy + dz * dz < r_list2) {
                        nbrs.push_back(static_cast<int>(j));
                    }
                }
            }
            return;
        }

        // 3D Cell-List CSR construction
        const int ncells = nc * nc * nc;
        const double inv_cell = static_cast<double>(nc) * invL;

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
                cell_offset_[static_cast<std::size_t>(c)] +
                cell_count_[static_cast<std::size_t>(c)];
        }

        cell_cursor_ = cell_offset_;
        cell_atoms_.resize(N);
        for (std::size_t i = 0; i < N; ++i) {
            const int cid = cell_id_[i];
            const int pos = cell_cursor_[static_cast<std::size_t>(cid)]++;
            cell_atoms_[static_cast<std::size_t>(pos)] = static_cast<int>(i);
        }

        const double* __restrict__ px = sys.x.data();
        const double* __restrict__ py = sys.y.data();
        const double* __restrict__ pz = sys.z.data();

#ifdef _OPENMP
#pragma omp parallel for schedule(guided, 16)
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
                int nz = cz + dz_c;
                if (nz < 0) nz += nc;
                else if (nz >= nc) nz -= nc;
                for (int dy_c = -1; dy_c <= 1; ++dy_c) {
                    int ny = cy + dy_c;
                    if (ny < 0) ny += nc;
                    else if (ny >= nc) ny -= nc;
                    for (int dx_c = -1; dx_c <= 1; ++dx_c) {
                        int nx = cx + dx_c;
                        if (nx < 0) nx += nc;
                        else if (nx >= nc) nx -= nc;
                        const int ncid = (nz * nc + ny) * nc + nx;
                        const int start = cell_offset_[static_cast<std::size_t>(ncid)];
                        const int end = cell_offset_[static_cast<std::size_t>(ncid + 1)];
                        for (int idx = start; idx < end; ++idx) {
                            const int j = cell_atoms_[static_cast<std::size_t>(idx)];
                            if (static_cast<std::size_t>(j) == i) continue;
                            double dx = xi - px[j];
                            double dy = yi - py[j];
                            double dz = zi - pz[j];
                            dx -= L * std::round(dx * invL);
                            dy -= L * std::round(dy * invL);
                            dz -= L * std::round(dz * invL);
                            if (dx * dx + dy * dy + dz * dz < r_list2) {
                                nbrs.push_back(j);
                            }
                        }
                    }
                }
            }
        }
    }

    double skin_ = 1.0;
    bool built_ = false;
    int rebuilds_ = 0;
    double last_L_ = 0.0;
    double last_rc_ = 0.0;
    std::vector<double> ref_x_, ref_y_, ref_z_;
    std::vector<int> cell_id_, cell_count_, cell_offset_, cell_cursor_, cell_atoms_;
    std::vector<std::vector<int>> nbr_list_;
};

inline ForceResult compute_forces(const AtomSystem& sys, const ForceParams& p) {
    VerletEngine eng(0.5);
    ForceResult out;
    eng.compute_forces(sys, p, out);
    return out;
}

inline int run_nve(AtomSystem& sys, const ForceParams& p, double dt_fs, int steps, double skin_A = 1.0) {
    VerletEngine eng(skin_A);
    ForceResult f;
    eng.compute_forces(sys, p, f);

    const std::size_t N = sys.N;
    const double L = p.box_L;
    const double invL = 1.0 / L;
    const double half_dt = 0.5 * dt_fs;

    for (int s = 0; s < steps; ++s) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (std::size_t i = 0; i < N; ++i) {
            const double inv_m = K_ACC_A2_FS2_PER_EV_U / sys.m[i];
            sys.vx[i] += half_dt * f.fx[i] * inv_m;
            sys.vy[i] += half_dt * f.fy[i] * inv_m;
            sys.vz[i] += half_dt * f.fz[i] * inv_m;
            sys.x[i] += dt_fs * sys.vx[i];
            sys.y[i] += dt_fs * sys.vy[i];
            sys.z[i] += dt_fs * sys.vz[i];
            sys.x[i] -= L * std::floor(sys.x[i] * invL);
            sys.y[i] -= L * std::floor(sys.y[i] * invL);
            sys.z[i] -= L * std::floor(sys.z[i] * invL);
        }

        eng.compute_forces(sys, p, f);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (std::size_t i = 0; i < N; ++i) {
            const double inv_m = K_ACC_A2_FS2_PER_EV_U / sys.m[i];
            sys.vx[i] += half_dt * f.fx[i] * inv_m;
            sys.vy[i] += half_dt * f.fy[i] * inv_m;
            sys.vz[i] += half_dt * f.fz[i] * inv_m;
        }
    }

    return eng.rebuild_count();
}

} // namespace northstar::mat::v2
