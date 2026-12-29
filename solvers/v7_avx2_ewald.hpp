#pragma once

#include "../oracle/mat_v3_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v7 {

using oracle::AtomSystem;
using oracle::K_COULOMB_EV_A;
using oracle::minimum_image;
using oracle_v3::EwaldParams;
using oracle_v3::EwaldResult;
using oracle_v3::INV_SQRT_PI;
using oracle_v3::MADELUNG_NACL_EXACT;
using oracle_v3::PI;

inline AtomSystem build_nacl_rocksalt_lattice(int reps, double a_A, bool thermal_jitter = false, uint64_t seed = 4242) {
    AtomSystem sys;
    const std::size_t N = static_cast<std::size_t>(reps * reps * reps * 8);
    sys.resize(N);
    const double L = static_cast<double>(reps) * a_A;
    static constexpr double BASIS[8][4] = {
        {0.0, 0.0, 0.0, +1.0}, {0.5, 0.5, 0.0, +1.0},
        {0.5, 0.0, 0.5, +1.0}, {0.0, 0.5, 0.5, +1.0},
        {0.5, 0.0, 0.0, -1.0}, {0.0, 0.5, 0.0, -1.0},
        {0.0, 0.0, 0.5, -1.0}, {0.5, 0.5, 0.5, -1.0}
    };
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> disp(-0.18, 0.18);
    std::size_t idx = 0;
    for (int ix = 0; ix < reps; ++ix) {
        for (int iy = 0; iy < reps; ++iy) {
            for (int iz = 0; iz < reps; ++iz) {
                for (int b = 0; b < 8; ++b) {
                    double x = (static_cast<double>(ix) + BASIS[b][0]) * a_A + (thermal_jitter ? disp(rng) : 0.0);
                    double y = (static_cast<double>(iy) + BASIS[b][1]) * a_A + (thermal_jitter ? disp(rng) : 0.0);
                    double z = (static_cast<double>(iz) + BASIS[b][2]) * a_A + (thermal_jitter ? disp(rng) : 0.0);
                    x -= L * std::floor(x / L);
                    y -= L * std::floor(y / L);
                    z -= L * std::floor(z / L);
                    sys.x[idx] = x;
                    sys.y[idx] = y;
                    sys.z[idx] = z;
                    sys.q[idx] = BASIS[b][3];
                    ++idx;
                }
            }
        }
    }
    return sys;
}

// Build charge-neutral ionic cubic benchmark lattice for N = 512 (4x4x4 NaCl) or N = 2048 (8x8x8 L1_0 ionic FCC)
inline AtomSystem build_ionic_benchmark_lattice(std::size_t target_N, EwaldParams& ep) {
    if (target_N == 512) {
        const double a = 5.64;
        ep.box_L = 4.0 * a; // 22.56 A
        ep.r_cut = 7.4;
        ep.alpha = 0.42;
        ep.k_max = 7;
        ep.eps_r = 1.0;
        return build_nacl_rocksalt_lattice(4, a, true, 51201);
    }

    // Default N = 2048: 8x8x8 FCC (4 ions/cell: 2 cations +1, 2 anions -1 -> exact charge neutrality)
    const int nx = 8;
    const double a = 4.48; // ~35.84 A cubic box
    const double L = static_cast<double>(nx) * a;
    ep.box_L = L;
    ep.r_cut = 8.4;
    ep.alpha = 0.36;
    ep.k_max = 7;
    ep.eps_r = 1.0;

    AtomSystem sys;
    sys.resize(target_N);
    static constexpr double FCC_IONIC[4][4] = {
        {0.0, 0.0, 0.0, +1.0},
        {0.5, 0.5, 0.0, +1.0},
        {0.5, 0.0, 0.5, -1.0},
        {0.0, 0.5, 0.5, -1.0}
    };
    std::mt19937_64 rng(204801 + target_N);
    std::uniform_real_distribution<double> disp(-0.18, 0.18);
    std::size_t idx = 0;
    for (int ix = 0; ix < nx && idx < target_N; ++ix) {
        for (int iy = 0; iy < nx && idx < target_N; ++iy) {
            for (int iz = 0; iz < nx && idx < target_N; ++iz) {
                for (int b = 0; b < 4 && idx < target_N; ++b) {
                    double x = (static_cast<double>(ix) + FCC_IONIC[b][0]) * a + disp(rng);
                    double y = (static_cast<double>(iy) + FCC_IONIC[b][1]) * a + disp(rng);
                    double z = (static_cast<double>(iz) + FCC_IONIC[b][2]) * a + disp(rng);
                    x -= L * std::floor(x / L);
                    y -= L * std::floor(y / L);
                    z -= L * std::floor(z / L);
                    sys.x[idx] = x;
                    sys.y[idx] = y;
                    sys.z[idx] = z;
                    sys.q[idx] = FCC_IONIC[b][3];
                    ++idx;
                }
            }
        }
    }
    return sys;
}

class AVX2EwaldEngine {
public:
    void compute_ewald(const AtomSystem& sys, const EwaldParams& p, EwaldResult& out) {
        const std::size_t N = sys.N;
        out.fx.assign(N, 0.0);
        out.fy.assign(N, 0.0);
        out.fz.assign(N, 0.0);
        out.u_real = 0.0;
        out.u_recip = 0.0;
        out.u_self = 0.0;
        out.potential_energy = 0.0;
        if (N == 0) {
            return;
        }

        const double L = p.box_L;
        const double invL = 1.0 / L;
        const double V = L * L * L;
        const double rc = p.r_cut;
        const double rc2 = rc * rc;
        const double alpha = p.alpha;
        const double alpha2 = alpha * alpha;
        const double two_alpha_over_sqrt_pi = 2.0 * alpha * INV_SQRT_PI;
        const double kc = K_COULOMB_EV_A / p.eps_r;

        // --------------------------------------------------------------------
        // 1. Real-space: 3D CSR Cell-List + AVX2 Distance Filter + OpenMP
        // --------------------------------------------------------------------
        const int nc = std::max(1, static_cast<int>(std::floor(L / rc)));
        const bool use_cells = (nc >= 3);
        const int ncells = nc * nc * nc;
        const double inv_cell = static_cast<double>(nc) * invL;

        cell_counts_.assign(static_cast<std::size_t>(ncells), 0);
        atom_cell_.resize(N);

        if (use_cells) {
            for (std::size_t i = 0; i < N; ++i) {
                double wx = sys.x[i] - L * std::floor(sys.x[i] * invL);
                double wy = sys.y[i] - L * std::floor(sys.y[i] * invL);
                double wz = sys.z[i] - L * std::floor(sys.z[i] * invL);
                int cx = std::clamp(static_cast<int>(wx * inv_cell), 0, nc - 1);
                int cy = std::clamp(static_cast<int>(wy * inv_cell), 0, nc - 1);
                int cz = std::clamp(static_cast<int>(wz * inv_cell), 0, nc - 1);
                int cid = (cx * nc + cy) * nc + cz;
                atom_cell_[i] = cid;
                ++cell_counts_[static_cast<std::size_t>(cid)];
            }
            cell_start_.assign(static_cast<std::size_t>(ncells + 1), 0);
            for (int c = 0; c < ncells; ++c) {
                cell_start_[static_cast<std::size_t>(c + 1)] =
                    cell_start_[static_cast<std::size_t>(c)] + cell_counts_[static_cast<std::size_t>(c)];
            }
            cell_cursor_ = cell_start_;
            sorted_x_.resize(N);
            sorted_y_.resize(N);
            sorted_z_.resize(N);
            sorted_q_.resize(N);
            sorted_orig_.resize(N);
            for (std::size_t i = 0; i < N; ++i) {
                int pos = cell_cursor_[static_cast<std::size_t>(atom_cell_[i])]++;
                sorted_x_[static_cast<std::size_t>(pos)] = sys.x[i];
                sorted_y_[static_cast<std::size_t>(pos)] = sys.y[i];
                sorted_z_[static_cast<std::size_t>(pos)] = sys.z[i];
                sorted_q_[static_cast<std::size_t>(pos)] = sys.q[i];
                sorted_orig_[static_cast<std::size_t>(pos)] = static_cast<int>(i);
            }
        }

        int nthreads = 1;
#ifdef _OPENMP
        nthreads = omp_get_max_threads();
#endif
        std::vector<double> t_fx(static_cast<std::size_t>(nthreads) * N, 0.0);
        std::vector<double> t_fy(static_cast<std::size_t>(nthreads) * N, 0.0);
        std::vector<double> t_fz(static_cast<std::size_t>(nthreads) * N, 0.0);

        double u_real_total = 0.0;
        const double* __restrict__ px = sys.x.data();
        const double* __restrict__ py = sys.y.data();
        const double* __restrict__ pz = sys.z.data();
        const double* __restrict__ pq = sys.q.data();
        const double* __restrict__ sx_ptr = use_cells ? sorted_x_.data() : px;
        const double* __restrict__ sy_ptr = use_cells ? sorted_y_.data() : py;
        const double* __restrict__ sz_ptr = use_cells ? sorted_z_.data() : pz;
        const double* __restrict__ sq_ptr = use_cells ? sorted_q_.data() : pq;
        const int* __restrict__ so_ptr = use_cells ? sorted_orig_.data() : nullptr;

        double* __restrict__ fx_ptr = out.fx.data();
        double* __restrict__ fy_ptr = out.fy.data();
        double* __restrict__ fz_ptr = out.fz.data();

#ifdef _OPENMP
#pragma omp parallel reduction(+ : u_real_total)
#endif
        {
            int tid = 0;
#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            double* __restrict__ lfx = t_fx.data() + static_cast<std::size_t>(tid) * N;
            double* __restrict__ lfy = t_fy.data() + static_cast<std::size_t>(tid) * N;
            double* __restrict__ lfz = t_fz.data() + static_cast<std::size_t>(tid) * N;

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
            for (std::size_t i = 0; i < N; ++i) {
                const int i_int = static_cast<int>(i);
                const double xi = px[i];
                const double yi = py[i];
                const double zi = pz[i];
                const double kc_qi = kc * pq[i];
                double fxi = 0.0, fyi = 0.0, fzi = 0.0;
                double ui = 0.0;

                auto process_range = [&](int beg, int end) {
                    int j = beg;
#if defined(__AVX2__) && defined(__FMA__)
                    const __m256d v_xi = _mm256_set1_pd(xi);
                    const __m256d v_yi = _mm256_set1_pd(yi);
                    const __m256d v_zi = _mm256_set1_pd(zi);
                    const __m256d v_L = _mm256_set1_pd(L);
                    const __m256d v_invL = _mm256_set1_pd(invL);
                    const __m256d v_rc2 = _mm256_set1_pd(rc2);
                    const __m256d v_zero = _mm256_setzero_pd();
                    alignas(32) double dx_a[4], dy_a[4], dz_a[4], r2_a[4];

                    for (; j + 4 <= end; j += 4) {
                        __m256d dx = _mm256_sub_pd(v_xi, _mm256_loadu_pd(sx_ptr + j));
                        __m256d dy = _mm256_sub_pd(v_yi, _mm256_loadu_pd(sy_ptr + j));
                        __m256d dz = _mm256_sub_pd(v_zi, _mm256_loadu_pd(sz_ptr + j));
                        dx = _mm256_fnmadd_pd(v_L, _mm256_round_pd(_mm256_mul_pd(dx, v_invL), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC), dx);
                        dy = _mm256_fnmadd_pd(v_L, _mm256_round_pd(_mm256_mul_pd(dy, v_invL), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC), dy);
                        dz = _mm256_fnmadd_pd(v_L, _mm256_round_pd(_mm256_mul_pd(dz, v_invL), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC), dz);

                        __m256d r2 = _mm256_fmadd_pd(dx, dx, _mm256_fmadd_pd(dy, dy, _mm256_mul_pd(dz, dz)));
                        __m256d m_in = _mm256_and_pd(_mm256_cmp_pd(r2, v_rc2, _CMP_LT_OQ),
                                                     _mm256_cmp_pd(r2, v_zero, _CMP_GT_OQ));
                        int mask = _mm256_movemask_pd(m_in);
                        if (mask == 0) {
                            continue;
                        }
                        _mm256_store_pd(dx_a, dx);
                        _mm256_store_pd(dy_a, dy);
                        _mm256_store_pd(dz_a, dz);
                        _mm256_store_pd(r2_a, r2);
                        for (int lane = 0; lane < 4; ++lane) {
                            if (mask & (1 << lane)) {
                                const int oj = use_cells ? so_ptr[j + lane] : (j + lane);
                                if (oj <= i_int) continue;
                                const double r = std::sqrt(r2_a[lane]);
                                const double inv_r = 1.0 / r;
                                const double inv_r2 = inv_r * inv_r;
                                const double ar = alpha * r;
                                const double erfc_ar = std::erfc(ar);
                                const double exp_mar2 = std::exp(-ar * ar);
                                const double qq = kc_qi * sq_ptr[j + lane];
                                ui += qq * erfc_ar * inv_r;
                                const double f_over_r = qq * (erfc_ar * inv_r + two_alpha_over_sqrt_pi * exp_mar2) * inv_r2;
                                const double fx_ij = f_over_r * dx_a[lane];
                                const double fy_ij = f_over_r * dy_a[lane];
                                const double fz_ij = f_over_r * dz_a[lane];
                                fxi += fx_ij;
                                fyi += fy_ij;
                                fzi += fz_ij;
                                lfx[oj] -= fx_ij;
                                lfy[oj] -= fy_ij;
                                lfz[oj] -= fz_ij;
                            }
                        }
                    }
#endif
                    for (; j < end; ++j) {
                        const int oj = use_cells ? so_ptr[j] : j;
                        if (oj <= i_int) continue;
                        const double dx = minimum_image(xi - sx_ptr[j], L, invL);
                        const double dy = minimum_image(yi - sy_ptr[j], L, invL);
                        const double dz = minimum_image(zi - sz_ptr[j], L, invL);
                        const double r2 = dx * dx + dy * dy + dz * dz;
                        if (r2 < rc2 && r2 > 0.0) {
                            const double r = std::sqrt(r2);
                            const double inv_r = 1.0 / r;
                            const double inv_r2 = inv_r * inv_r;
                            const double ar = alpha * r;
                            const double erfc_ar = std::erfc(ar);
                            const double exp_mar2 = std::exp(-ar * ar);
                            const double qq = kc_qi * sq_ptr[j];
                            ui += qq * erfc_ar * inv_r;
                            const double f_over_r = qq * (erfc_ar * inv_r + two_alpha_over_sqrt_pi * exp_mar2) * inv_r2;
                            const double fx_ij = f_over_r * dx;
                            const double fy_ij = f_over_r * dy;
                            const double fz_ij = f_over_r * dz;
                            fxi += fx_ij;
                            fyi += fy_ij;
                            fzi += fz_ij;
                            lfx[oj] -= fx_ij;
                            lfy[oj] -= fy_ij;
                            lfz[oj] -= fz_ij;
                        }
                    }
                };

                if (use_cells) {
                    const int cid = atom_cell_[i];
                    const int cz = cid % nc;
                    const int cy = (cid / nc) % nc;
                    const int cx = cid / (nc * nc);
                    for (int dcx = -1; dcx <= 1; ++dcx) {
                        int ncx = cx + dcx;
                        if (ncx < 0) ncx += nc;
                        else if (ncx >= nc) ncx -= nc;
                        for (int dcy = -1; dcy <= 1; ++dcy) {
                            int ncy = cy + dcy;
                            if (ncy < 0) ncy += nc;
                            else if (ncy >= nc) ncy -= nc;
                            for (int dcz = -1; dcz <= 1; ++dcz) {
                                int ncz = cz + dcz;
                                if (ncz < 0) ncz += nc;
                                else if (ncz >= nc) ncz -= nc;
                                const int ncid = (ncx * nc + ncy) * nc + ncz;
                                process_range(cell_start_[static_cast<std::size_t>(ncid)],
                                              cell_start_[static_cast<std::size_t>(ncid + 1)]);
                            }
                        }
                    }
                } else {
                    process_range(i_int + 1, static_cast<int>(N));
                }

                lfx[i] += fxi;
                lfy[i] += fyi;
                lfz[i] += fzi;
                u_real_total += ui;
            }
        }
        out.u_real = u_real_total;

        // --------------------------------------------------------------------
        // 2. Reciprocal-space: Half-Space + Separable Trig Recurrence Tables
        //    + AVX2+FMA Structure Factor & Force Pass + OpenMP
        // --------------------------------------------------------------------
        const int kmax = p.k_max;
        const int k2_max = kmax * kmax;
        const double k0 = 2.0 * PI * invL;
        const double inv_4alpha2 = 1.0 / (4.0 * alpha2);
        const double four_pi_over_V = (4.0 * PI) / V;

        const std::size_t stride = N;
        const std::size_t tbl_size = static_cast<std::size_t>(kmax + 1) * stride;
        cx_tbl_.resize(tbl_size);
        sx_tbl_.resize(tbl_size);
        cy_tbl_.resize(tbl_size);
        sy_tbl_.resize(tbl_size);
        cz_tbl_.resize(tbl_size);
        sz_tbl_.resize(tbl_size);

        // Build separable 1D trig tables for n = 0..kmax
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (std::size_t i = 0; i < N; ++i) {
            cx_tbl_[i] = 1.0;
            sx_tbl_[i] = 0.0;
            cy_tbl_[i] = 1.0;
            sy_tbl_[i] = 0.0;
            cz_tbl_[i] = 1.0;
            sz_tbl_[i] = 0.0;

            const double tx = k0 * px[i];
            const double ty = k0 * py[i];
            const double tz = k0 * pz[i];
            const double c1x = std::cos(tx), s1x = std::sin(tx);
            const double c1y = std::cos(ty), s1y = std::sin(ty);
            const double c1z = std::cos(tz), s1z = std::sin(tz);

            cx_tbl_[stride + i] = c1x;
            sx_tbl_[stride + i] = s1x;
            cy_tbl_[stride + i] = c1y;
            sy_tbl_[stride + i] = s1y;
            cz_tbl_[stride + i] = c1z;
            sz_tbl_[stride + i] = s1z;

            for (int n = 2; n <= kmax; ++n) {
                const std::size_t prev = static_cast<std::size_t>(n - 1) * stride + i;
                const std::size_t curr = static_cast<std::size_t>(n) * stride + i;
                cx_tbl_[curr] = cx_tbl_[prev] * c1x - sx_tbl_[prev] * s1x;
                sx_tbl_[curr] = sx_tbl_[prev] * c1x + cx_tbl_[prev] * s1x;
                cy_tbl_[curr] = cy_tbl_[prev] * c1y - sy_tbl_[prev] * s1y;
                sy_tbl_[curr] = sy_tbl_[prev] * c1y + cy_tbl_[prev] * s1y;
                cz_tbl_[curr] = cz_tbl_[prev] * c1z - sz_tbl_[prev] * s1z;
                sz_tbl_[curr] = sz_tbl_[prev] * c1z + cz_tbl_[prev] * s1z;
            }
        }

        // Enumerate half-space (nx, ny) columns: nx > 0, or (nx == 0 && ny >= 0)
        struct XYCol {
            int nx;
            int ny;
        };
        std::vector<XYCol> cols;
        cols.reserve(static_cast<std::size_t>((kmax + 1) * (2 * kmax + 1)));
        for (int nx = 0; nx <= kmax; ++nx) {
            const int ny_min = (nx == 0) ? 0 : -kmax;
            for (int ny = ny_min; ny <= kmax; ++ny) {
                if (nx * nx + ny * ny <= k2_max) {
                    cols.push_back({nx, ny});
                }
            }
        }

        double u_recip_total = 0.0;

#ifdef _OPENMP
#pragma omp parallel reduction(+ : u_recip_total)
#endif
        {
            int tid = 0;
#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            double* __restrict__ lfx = t_fx.data() + static_cast<std::size_t>(tid) * N;
            double* __restrict__ lfy = t_fy.data() + static_cast<std::size_t>(tid) * N;
            double* __restrict__ lfz = t_fz.data() + static_cast<std::size_t>(tid) * N;
            std::vector<double> cxy(N), sxy(N), ckr(N), skr(N);

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 2)
#endif
            for (std::size_t ci = 0; ci < cols.size(); ++ci) {
                const int nx = cols[ci].nx;
                const int ny = cols[ci].ny;
                const int ny_abs = std::abs(ny);
                const double ny_sign = (ny < 0) ? -1.0 : 1.0;

                const double* __restrict__ cxp = cx_tbl_.data() + static_cast<std::size_t>(nx) * stride;
                const double* __restrict__ sxp = sx_tbl_.data() + static_cast<std::size_t>(nx) * stride;
                const double* __restrict__ cyp = cy_tbl_.data() + static_cast<std::size_t>(ny_abs) * stride;
                const double* __restrict__ syp = sy_tbl_.data() + static_cast<std::size_t>(ny_abs) * stride;

                // Precompute exp(i * k0 * (nx*x + ny*y)) once per (nx, ny) column
                std::size_t i = 0;
#if defined(__AVX2__) && defined(__FMA__)
                const __m256d v_nys = _mm256_set1_pd(ny_sign);
                for (; i + 4 <= N; i += 4) {
                    const __m256d vcx = _mm256_loadu_pd(cxp + i);
                    const __m256d vsx = _mm256_loadu_pd(sxp + i);
                    const __m256d vcy = _mm256_loadu_pd(cyp + i);
                    const __m256d vsy = _mm256_mul_pd(v_nys, _mm256_loadu_pd(syp + i));
                    _mm256_storeu_pd(cxy.data() + i, _mm256_fnmadd_pd(vsx, vsy, _mm256_mul_pd(vcx, vcy)));
                    _mm256_storeu_pd(sxy.data() + i, _mm256_fmadd_pd(vcx, vsy, _mm256_mul_pd(vsx, vcy)));
                }
#endif
                for (; i < N; ++i) {
                    const double syv = ny_sign * syp[i];
                    cxy[i] = cxp[i] * cyp[i] - sxp[i] * syv;
                    sxy[i] = sxp[i] * cyp[i] + cxp[i] * syv;
                }

                const int nz_min = (nx == 0 && ny == 0) ? 1 : -kmax;
                const double kx = k0 * static_cast<double>(nx);
                const double ky = k0 * static_cast<double>(ny);

                for (int nz = nz_min; nz <= kmax; ++nz) {
                    const int n2 = nx * nx + ny * ny + nz * nz;
                    if (n2 == 0 || n2 > k2_max) {
                        continue;
                    }
                    const int nz_abs = std::abs(nz);
                    const double nz_sign = (nz < 0) ? -1.0 : 1.0;
                    const double kz = k0 * static_cast<double>(nz);
                    const double k2 = kx * kx + ky * ky + kz * kz;
                    const double ak = four_pi_over_V * std::exp(-k2 * inv_4alpha2) / k2;

                    const double* __restrict__ czp = cz_tbl_.data() + static_cast<std::size_t>(nz_abs) * stride;
                    const double* __restrict__ szp = sz_tbl_.data() + static_cast<std::size_t>(nz_abs) * stride;

                    double sc = 0.0;
                    double ss = 0.0;
                    std::size_t j = 0;

#if defined(__AVX2__) && defined(__FMA__)
                    __m256d v_sc = _mm256_setzero_pd();
                    __m256d v_ss = _mm256_setzero_pd();
                    const __m256d v_nzs = _mm256_set1_pd(nz_sign);
                    for (; j + 4 <= N; j += 4) {
                        const __m256d vcxy = _mm256_loadu_pd(cxy.data() + j);
                        const __m256d vsxy = _mm256_loadu_pd(sxy.data() + j);
                        const __m256d vcz = _mm256_loadu_pd(czp + j);
                        const __m256d vsz = _mm256_mul_pd(v_nzs, _mm256_loadu_pd(szp + j));
                        const __m256d vc = _mm256_fnmadd_pd(vsxy, vsz, _mm256_mul_pd(vcxy, vcz));
                        const __m256d vs = _mm256_fmadd_pd(vcxy, vsz, _mm256_mul_pd(vsxy, vcz));
                        _mm256_storeu_pd(ckr.data() + j, vc);
                        _mm256_storeu_pd(skr.data() + j, vs);
                        const __m256d vq = _mm256_loadu_pd(pq + j);
                        v_sc = _mm256_fmadd_pd(vq, vc, v_sc);
                        v_ss = _mm256_fmadd_pd(vq, vs, v_ss);
                    }
                    alignas(32) double sc_a[4], ss_a[4];
                    _mm256_store_pd(sc_a, v_sc);
                    _mm256_store_pd(ss_a, v_ss);
                    sc = sc_a[0] + sc_a[1] + sc_a[2] + sc_a[3];
                    ss = ss_a[0] + ss_a[1] + ss_a[2] + ss_a[3];
#endif
                    for (; j < N; ++j) {
                        const double szv = nz_sign * szp[j];
                        const double c = cxy[j] * czp[j] - sxy[j] * szv;
                        const double s = sxy[j] * czp[j] + cxy[j] * szv;
                        ckr[j] = c;
                        skr[j] = s;
                        sc += pq[j] * c;
                        ss += pq[j] * s;
                    }

                    // Half-space factor 2 cancels 0.5 in energy: U_k = kc * ak * (sc^2 + ss^2)
                    u_recip_total += kc * ak * (sc * sc + ss * ss);

                    // Force pass with half-space factor 2
                    const double pref2 = 2.0 * kc * ak;
                    std::size_t a = 0;
#if defined(__AVX2__) && defined(__FMA__)
                    const __m256d v_p2 = _mm256_set1_pd(pref2);
                    const __m256d v_sc_b = _mm256_set1_pd(sc);
                    const __m256d v_ss_b = _mm256_set1_pd(ss);
                    const __m256d v_kx = _mm256_set1_pd(kx);
                    const __m256d v_ky = _mm256_set1_pd(ky);
                    const __m256d v_kz = _mm256_set1_pd(kz);
                    for (; a + 4 <= N; a += 4) {
                        const __m256d vq = _mm256_loadu_pd(pq + a);
                        const __m256d vc = _mm256_loadu_pd(ckr.data() + a);
                        const __m256d vs = _mm256_loadu_pd(skr.data() + a);
                        const __m256d v_term = _mm256_fnmadd_pd(vc, v_ss_b, _mm256_mul_pd(vs, v_sc_b));
                        const __m256d v_fac = _mm256_mul_pd(_mm256_mul_pd(v_p2, vq), v_term);
                        _mm256_storeu_pd(lfx + a, _mm256_fmadd_pd(v_fac, v_kx, _mm256_loadu_pd(lfx + a)));
                        _mm256_storeu_pd(lfy + a, _mm256_fmadd_pd(v_fac, v_ky, _mm256_loadu_pd(lfy + a)));
                        _mm256_storeu_pd(lfz + a, _mm256_fmadd_pd(v_fac, v_kz, _mm256_loadu_pd(lfz + a)));
                    }
#endif
                    for (; a < N; ++a) {
                        const double fac = pref2 * pq[a] * (skr[a] * sc - ckr[a] * ss);
                        lfx[a] += fac * kx;
                        lfy[a] += fac * ky;
                        lfz[a] += fac * kz;
                    }
                }
            }
        }

        // Reduce thread-local reciprocal forces into out.fx/fy/fz
        for (int t = 0; t < nthreads; ++t) {
            const double* lfx = t_fx.data() + static_cast<std::size_t>(t) * N;
            const double* lfy = t_fy.data() + static_cast<std::size_t>(t) * N;
            const double* lfz = t_fz.data() + static_cast<std::size_t>(t) * N;
            for (std::size_t i = 0; i < N; ++i) {
                fx_ptr[i] += lfx[i];
                fy_ptr[i] += lfy[i];
                fz_ptr[i] += lfz[i];
            }
        }

        // 3. Self-energy correction
        double q2_sum = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            q2_sum += pq[i] * pq[i];
        }
        out.u_recip = u_recip_total;
        out.u_self = -kc * alpha * INV_SQRT_PI * q2_sum;
        out.potential_energy = out.u_real + out.u_recip + out.u_self;
    }

private:
    std::vector<int> cell_counts_;
    std::vector<int> cell_start_;
    std::vector<int> cell_cursor_;
    std::vector<int> atom_cell_;
    std::vector<int> sorted_orig_;
    std::vector<double> sorted_x_, sorted_y_, sorted_z_, sorted_q_;
    std::vector<double> cx_tbl_, sx_tbl_, cy_tbl_, sy_tbl_, cz_tbl_, sz_tbl_;
};

} // namespace northstar::mat::v7
