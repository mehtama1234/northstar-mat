#pragma once

#include "../oracle/mat_v9_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#ifdef __AVX2__
#include <immintrin.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v22 {

using oracle_v9::RRNParams;
using oracle_v9::RRNResult;
using oracle_v9::build_voxel_sigma;
using oracle_v9::harmonic_bond;
using oracle_v9::hashin_shtrikman_3d;

// Assembled 7-point 3D SPD Kirchhoff matrix on interior nodes x in [1, Nx-2].
struct RRNSystem {
    std::size_t Nx = 0;
    std::size_t Ny = 0;
    std::size_t Nz = 0;
    std::size_t plane = 0; // Ny * Nz
    std::size_t M = 0;     // (Nx - 2) * Ny * Nz
    double realized_ceramic_frac = 0.0;
    double sigma_series_mS_cm = 0.0;
    double sigma_parallel_mS_cm = 0.0;
    double hs_lower_mS_cm = 0.0;
    double hs_upper_mS_cm = 0.0;

    std::vector<double> sig;      // Full voxel conductivities (Nx*Ny*Nz)
    std::vector<double> diag;     // Diagonal D_i (size M)
    std::vector<double> inv_diag; // Jacobi preconditioner 1/D_i (size M)
    std::vector<double> gx_m;     // Off-diagonal conductance to x-1 (0 at x=1)
    std::vector<double> gx_p;     // Off-diagonal conductance to x+1 (0 at x=Nx-2)
    std::vector<double> gy_m;     // Off-diagonal conductance to y-1 (0 at y=0)
    std::vector<double> gy_p;     // Off-diagonal conductance to y+1 (0 at y=Ny-1)
    std::vector<double> gz_m;     // Off-diagonal conductance to z-1 (0 at z=0)
    std::vector<double> gz_p;     // Off-diagonal conductance to z+1 (0 at z=Nz-1)
    std::vector<double> rhs;      // RHS b_i (size M)
    double rhs_linf = 0.0;
};

inline RRNSystem assemble_rrn_system(const RRNParams& p) {
    RRNSystem sys{};
    sys.Nx = p.Nx;
    sys.Ny = p.Ny;
    sys.Nz = p.Nz;
    sys.plane = p.Ny * p.Nz;
    sys.M = (p.Nx - 2) * sys.plane;
    sys.sig = build_voxel_sigma(p);

    auto at = [&](std::size_t x, std::size_t y, std::size_t z) -> std::size_t {
        return x * sys.plane + y * sys.Nz + z;
    };

    // Realized finite-volume ceramic fraction (half-weight on Dirichlet boundary planes)
    double w_sum = 0.0;
    double w_high = 0.0;
    const double mid_sig = 0.5 * (p.sigma_high_mS_cm + p.sigma_low_mS_cm);
    for (std::size_t x = 0; x < p.Nx; ++x) {
        const double wx = (x == 0 || x + 1 == p.Nx) ? 0.5 : 1.0;
        for (std::size_t y = 0; y < p.Ny; ++y) {
            for (std::size_t z = 0; z < p.Nz; ++z) {
                w_sum += wx;
                if (sys.sig[at(x, y, z)] > mid_sig) {
                    w_high += wx;
                }
            }
        }
    }
    sys.realized_ceramic_frac = w_high / w_sum;
    const double f_hi = sys.realized_ceramic_frac;
    const double f_lo = 1.0 - f_hi;
    sys.sigma_series_mS_cm = 1.0 / (f_hi / p.sigma_high_mS_cm + f_lo / p.sigma_low_mS_cm);
    sys.sigma_parallel_mS_cm = f_hi * p.sigma_high_mS_cm + f_lo * p.sigma_low_mS_cm;
    hashin_shtrikman_3d(f_hi, p.sigma_low_mS_cm, p.sigma_high_mS_cm,
                        sys.hs_lower_mS_cm, sys.hs_upper_mS_cm);

    sys.diag.assign(sys.M, 0.0);
    sys.inv_diag.assign(sys.M, 0.0);
    sys.gx_m.assign(sys.M, 0.0);
    sys.gx_p.assign(sys.M, 0.0);
    sys.gy_m.assign(sys.M, 0.0);
    sys.gy_p.assign(sys.M, 0.0);
    sys.gz_m.assign(sys.M, 0.0);
    sys.gz_p.assign(sys.M, 0.0);
    sys.rhs.assign(sys.M, 0.0);

    double max_b = 0.0;
    for (std::size_t x = 1; x + 1 < p.Nx; ++x) {
        for (std::size_t y = 0; y < p.Ny; ++y) {
            for (std::size_t z = 0; z < p.Nz; ++z) {
                const std::size_t idx_full = at(x, y, z);
                const std::size_t i = (x - 1) * sys.plane + y * p.Nz + z;
                const double s0 = sys.sig[idx_full];

                const double gxm = harmonic_bond(s0, sys.sig[at(x - 1, y, z)]);
                const double gxp = harmonic_bond(s0, sys.sig[at(x + 1, y, z)]);
                double d = gxm + gxp;

                if (x == 1) {
                    sys.rhs[i] = gxm * 1.0; // Dirichlet V(x=0) = 1.0
                    max_b = std::max(max_b, sys.rhs[i]);
                } else {
                    sys.gx_m[i] = gxm;
                }
                if (x + 2 < p.Nx) {
                    sys.gx_p[i] = gxp;
                }

                if (y > 0) {
                    const double gym = harmonic_bond(s0, sys.sig[at(x, y - 1, z)]);
                    sys.gy_m[i] = gym;
                    d += gym;
                }
                if (y + 1 < p.Ny) {
                    const double gyp = harmonic_bond(s0, sys.sig[at(x, y + 1, z)]);
                    sys.gy_p[i] = gyp;
                    d += gyp;
                }
                if (z > 0) {
                    const double gzm = harmonic_bond(s0, sys.sig[at(x, y, z - 1)]);
                    sys.gz_m[i] = gzm;
                    d += gzm;
                }
                if (z + 1 < p.Nz) {
                    const double gzp = harmonic_bond(s0, sys.sig[at(x, y, z + 1)]);
                    sys.gz_p[i] = gzp;
                    d += gzp;
                }

                sys.diag[i] = d;
                sys.inv_diag[i] = 1.0 / d;
            }
        }
    }
    sys.rhs_linf = max_b;
    return sys;
}

inline RRNResult finalize_rrn_result(const RRNParams& p,
                                     const RRNSystem& sys,
                                     const std::vector<double>& v_int,
                                     std::size_t iters) {
    RRNResult res{};
    res.p_ceramic = p.p_ceramic;
    res.realized_ceramic_frac = sys.realized_ceramic_frac;
    res.sigma_series_mS_cm = sys.sigma_series_mS_cm;
    res.sigma_parallel_mS_cm = sys.sigma_parallel_mS_cm;
    res.hs_lower_mS_cm = sys.hs_lower_mS_cm;
    res.hs_upper_mS_cm = sys.hs_upper_mS_cm;
    res.cg_iters = iters;

    const std::size_t total = p.Nx * sys.plane;
    res.V.assign(total, 0.0);
    for (std::size_t j = 0; j < sys.plane; ++j) {
        res.V[j] = 1.0; // x = 0 electrode
    }
    for (std::size_t i = 0; i < sys.M; ++i) {
        res.V[sys.plane + i] = v_int[i];
    }
    // x = Nx - 1 electrode remains 0.0

    // Compute exact inflow, outflow, and Kirchhoff residual
    double I_in = 0.0;
    double I_out = 0.0;
    auto at = [&](std::size_t x, std::size_t y, std::size_t z) -> std::size_t {
        return x * sys.plane + y * p.Nz + z;
    };
    for (std::size_t y = 0; y < p.Ny; ++y) {
        for (std::size_t z = 0; z < p.Nz; ++z) {
            const double g_in = harmonic_bond(sys.sig[at(0, y, z)], sys.sig[at(1, y, z)]);
            I_in += g_in * (res.V[at(0, y, z)] - res.V[at(1, y, z)]);

            const double g_out = harmonic_bond(sys.sig[at(p.Nx - 2, y, z)], sys.sig[at(p.Nx - 1, y, z)]);
            I_out += g_out * (res.V[at(p.Nx - 2, y, z)] - res.V[at(p.Nx - 1, y, z)]);
        }
    }
    res.I_in = I_in;
    res.I_out = I_out;
    res.current_balance_rel_err = std::abs(I_in - I_out) / std::max(1.0e-30, I_in);
    res.sigma_eff_mS_cm = 0.5 * (I_in + I_out) *
                          (static_cast<double>(p.Nx - 1) / static_cast<double>(sys.plane));

    // Compute exact ||A V - b||_inf / ||b||_inf
    std::vector<double> vp(sys.M + 2 * sys.plane, 0.0);
    for (std::size_t i = 0; i < sys.M; ++i) vp[sys.plane + i] = v_int[i];
    double max_res = 0.0;
    const std::size_t off = sys.plane;
    const std::size_t nz = p.Nz;
    for (std::size_t i = 0; i < sys.M; ++i) {
        const std::size_t k = off + i;
        const double av = sys.diag[i] * vp[k]
                        - sys.gx_m[i] * vp[k - off]
                        - sys.gx_p[i] * vp[k + off]
                        - sys.gy_m[i] * vp[k - nz]
                        - sys.gy_p[i] * vp[k + nz]
                        - sys.gz_m[i] * vp[k - 1]
                        - sys.gz_p[i] * vp[k + 1];
        max_res = std::max(max_res, std::abs(av - sys.rhs[i]));
    }
    res.kirchhoff_rel_linf = max_res / std::max(1.0e-30, sys.rhs_linf);
    return res;
}

// Pure scalar unpreconditioned/Jacobi Conjugate Gradient baseline (explicitly scalar for fair baseline)
inline RRNResult solve_rrn_scalar(const RRNParams& p) {
    const RRNSystem sys = assemble_rrn_system(p);
    const std::size_t M = sys.M;
    const std::size_t off = sys.plane;
    const std::size_t nz = p.Nz;

    std::vector<double> x(M, 0.0);
    // Linear initial guess V(x) = 1 - x / (Nx - 1)
    for (std::size_t ix = 1; ix + 1 < p.Nx; ++ix) {
        const double v0 = 1.0 - static_cast<double>(ix) / static_cast<double>(p.Nx - 1);
        for (std::size_t j = 0; j < sys.plane; ++j) {
            x[(ix - 1) * sys.plane + j] = v0;
        }
    }

    std::vector<double> r(M, 0.0);
    std::vector<double> z(M, 0.0);
    std::vector<double> p_pad(M + 2 * off, 0.0);
    std::vector<double> Ap(M, 0.0);

    // Initial residual r = b - A x
    for (std::size_t i = 0; i < M; ++i) p_pad[off + i] = x[i];
    double rz = 0.0;
    double r_linf = 0.0;
    for (std::size_t i = 0; i < M; ++i) {
        const std::size_t k = off + i;
        const double ax = sys.diag[i] * p_pad[k]
                        - sys.gx_m[i] * p_pad[k - off]
                        - sys.gx_p[i] * p_pad[k + off]
                        - sys.gy_m[i] * p_pad[k - nz]
                        - sys.gy_p[i] * p_pad[k + nz]
                        - sys.gz_m[i] * p_pad[k - 1]
                        - sys.gz_p[i] * p_pad[k + 1];
        r[i] = sys.rhs[i] - ax;
        z[i] = sys.inv_diag[i] * r[i];
        rz += r[i] * z[i];
        r_linf = std::max(r_linf, std::abs(r[i]));
    }
    for (std::size_t i = 0; i < M; ++i) p_pad[off + i] = z[i];

    const double tol_abs = p.cg_tol * std::max(1.0e-30, sys.rhs_linf);
    std::size_t iters = 0;
    while (iters < p.max_iters && r_linf > tol_abs) {
        ++iters;
        double pAp = 0.0;
        for (std::size_t i = 0; i < M; ++i) {
            const std::size_t k = off + i;
            const double val = sys.diag[i] * p_pad[k]
                             - sys.gx_m[i] * p_pad[k - off]
                             - sys.gx_p[i] * p_pad[k + off]
                             - sys.gy_m[i] * p_pad[k - nz]
                             - sys.gy_p[i] * p_pad[k + nz]
                             - sys.gz_m[i] * p_pad[k - 1]
                             - sys.gz_p[i] * p_pad[k + 1];
            Ap[i] = val;
            pAp += p_pad[k] * val;
        }
        if (pAp <= 0.0) break;
        const double alpha = rz / pAp;

        double rz_new = 0.0;
        r_linf = 0.0;
        for (std::size_t i = 0; i < M; ++i) {
            x[i] += alpha * p_pad[off + i];
            r[i] -= alpha * Ap[i];
            const double ar = std::abs(r[i]);
            if (ar > r_linf) r_linf = ar;
            z[i] = sys.inv_diag[i] * r[i];
            rz_new += r[i] * z[i];
        }
        if (r_linf <= tol_abs) break;
        const double beta = rz_new / rz;
        rz = rz_new;
        for (std::size_t i = 0; i < M; ++i) {
            p_pad[off + i] = z[i] + beta * p_pad[off + i];
        }
    }

    return finalize_rrn_result(p, sys, x, iters);
}

// AVX2+FMA vectorized Jacobi-Preconditioned Conjugate Gradient solver.
// Uses padded SoA 7-point stencil so all 4-wide _mm256_loadu_pd accesses are strictly in-bounds.
inline RRNResult solve_rrn_avx2(const RRNParams& p) {
    const RRNSystem sys = assemble_rrn_system(p);
    const std::size_t M = sys.M;
    const std::size_t off = sys.plane;
    const std::size_t nz = p.Nz;

    std::vector<double> x(M, 0.0);
    for (std::size_t ix = 1; ix + 1 < p.Nx; ++ix) {
        const double v0 = 1.0 - static_cast<double>(ix) / static_cast<double>(p.Nx - 1);
        for (std::size_t j = 0; j < sys.plane; ++j) {
            x[(ix - 1) * sys.plane + j] = v0;
        }
    }

    std::vector<double> r(M, 0.0);
    std::vector<double> z(M, 0.0);
    std::vector<double> p_pad(M + 2 * off, 0.0);
    std::vector<double> Ap(M, 0.0);

    const double* diag = sys.diag.data();
    const double* inv_d = sys.inv_diag.data();
    const double* gxm = sys.gx_m.data();
    const double* gxp = sys.gx_p.data();
    const double* gym = sys.gy_m.data();
    const double* gyp = sys.gy_p.data();
    const double* gzm = sys.gz_m.data();
    const double* gzp = sys.gz_p.data();
    const double* rhs = sys.rhs.data();

    // Initial residual
    for (std::size_t i = 0; i < M; ++i) p_pad[off + i] = x[i];
    double rz = 0.0;
    double r_linf = 0.0;
    for (std::size_t i = 0; i < M; ++i) {
        const std::size_t k = off + i;
        const double ax = diag[i] * p_pad[k]
                        - gxm[i] * p_pad[k - off]
                        - gxp[i] * p_pad[k + off]
                        - gym[i] * p_pad[k - nz]
                        - gyp[i] * p_pad[k + nz]
                        - gzm[i] * p_pad[k - 1]
                        - gzp[i] * p_pad[k + 1];
        r[i] = rhs[i] - ax;
        z[i] = inv_d[i] * r[i];
        rz += r[i] * z[i];
        r_linf = std::max(r_linf, std::abs(r[i]));
    }
    for (std::size_t i = 0; i < M; ++i) p_pad[off + i] = z[i];

    const double tol_abs = p.cg_tol * std::max(1.0e-30, sys.rhs_linf);
    std::size_t iters = 0;

#ifdef __AVX2__
    const __m256d sign_mask = _mm256_set1_pd(-0.0);
    auto hsum256 = [](__m256d v) -> double {
        __m128d vlow = _mm256_castpd256_pd128(v);
        __m128d vhigh = _mm256_extractf128_pd(v, 1);
        vlow = _mm_add_pd(vlow, vhigh);
        __m128d high64 = _mm_unpackhi_pd(vlow, vlow);
        return _mm_cvtsd_f64(_mm_add_sd(vlow, high64));
    };
    auto hmax256 = [](__m256d v) -> double {
        __m128d vlow = _mm256_castpd256_pd128(v);
        __m128d vhigh = _mm256_extractf128_pd(v, 1);
        vlow = _mm_max_pd(vlow, vhigh);
        __m128d high64 = _mm_unpackhi_pd(vlow, vlow);
        return _mm_cvtsd_f64(_mm_max_sd(vlow, high64));
    };
#endif

    while (iters < p.max_iters && r_linf > tol_abs) {
        ++iters;
        double pAp = 0.0;
        const double* pp = p_pad.data() + off;
        double* ap_ptr = Ap.data();

#ifdef __AVX2__
        __m256d v_pAp = _mm256_setzero_pd();
        std::size_t i = 0;
        for (; i + 4 <= M; i += 4) {
            const __m256d pc = _mm256_loadu_pd(pp + i);
            __m256d acc = _mm256_mul_pd(_mm256_loadu_pd(diag + i), pc);
            acc = _mm256_fnmadd_pd(_mm256_loadu_pd(gxm + i), _mm256_loadu_pd(pp + i - off), acc);
            acc = _mm256_fnmadd_pd(_mm256_loadu_pd(gxp + i), _mm256_loadu_pd(pp + i + off), acc);
            acc = _mm256_fnmadd_pd(_mm256_loadu_pd(gym + i), _mm256_loadu_pd(pp + i - nz), acc);
            acc = _mm256_fnmadd_pd(_mm256_loadu_pd(gyp + i), _mm256_loadu_pd(pp + i + nz), acc);
            acc = _mm256_fnmadd_pd(_mm256_loadu_pd(gzm + i), _mm256_loadu_pd(pp + i - 1), acc);
            acc = _mm256_fnmadd_pd(_mm256_loadu_pd(gzp + i), _mm256_loadu_pd(pp + i + 1), acc);
            _mm256_storeu_pd(ap_ptr + i, acc);
            v_pAp = _mm256_fmadd_pd(pc, acc, v_pAp);
        }
        pAp = hsum256(v_pAp);
        for (; i < M; ++i) {
            const double val = diag[i] * pp[i]
                             - gxm[i] * pp[i - off]
                             - gxp[i] * pp[i + off]
                             - gym[i] * pp[i - nz]
                             - gyp[i] * pp[i + nz]
                             - gzm[i] * pp[i - 1]
                             - gzp[i] * pp[i + 1];
            ap_ptr[i] = val;
            pAp += pp[i] * val;
        }
#else
        for (std::size_t i = 0; i < M; ++i) {
            const double val = diag[i] * pp[i]
                             - gxm[i] * pp[i - off]
                             - gxp[i] * pp[i + off]
                             - gym[i] * pp[i - nz]
                             - gyp[i] * pp[i + nz]
                             - gzm[i] * pp[i - 1]
                             - gzp[i] * pp[i + 1];
            ap_ptr[i] = val;
            pAp += pp[i] * val;
        }
#endif

        if (pAp <= 0.0) break;
        const double alpha = rz / pAp;

        double rz_new = 0.0;
        r_linf = 0.0;
        double* x_ptr = x.data();
        double* r_ptr = r.data();
        double* z_ptr = z.data();

#ifdef __AVX2__
        const __m256d v_alpha = _mm256_set1_pd(alpha);
        __m256d v_rz = _mm256_setzero_pd();
        __m256d v_rmax = _mm256_setzero_pd();
        std::size_t j = 0;
        for (; j + 4 <= M; j += 4) {
            const __m256d vp = _mm256_loadu_pd(pp + j);
            const __m256d vx = _mm256_fmadd_pd(v_alpha, vp, _mm256_loadu_pd(x_ptr + j));
            _mm256_storeu_pd(x_ptr + j, vx);

            const __m256d vr = _mm256_fnmadd_pd(v_alpha, _mm256_loadu_pd(ap_ptr + j), _mm256_loadu_pd(r_ptr + j));
            _mm256_storeu_pd(r_ptr + j, vr);

            const __m256d vabs = _mm256_andnot_pd(sign_mask, vr);
            v_rmax = _mm256_max_pd(v_rmax, vabs);

            const __m256d vz = _mm256_mul_pd(_mm256_loadu_pd(inv_d + j), vr);
            _mm256_storeu_pd(z_ptr + j, vz);
            v_rz = _mm256_fmadd_pd(vr, vz, v_rz);
        }
        rz_new = hsum256(v_rz);
        r_linf = hmax256(v_rmax);
        for (; j < M; ++j) {
            x_ptr[j] += alpha * pp[j];
            r_ptr[j] -= alpha * ap_ptr[j];
            const double ar = std::abs(r_ptr[j]);
            if (ar > r_linf) r_linf = ar;
            z_ptr[j] = inv_d[j] * r_ptr[j];
            rz_new += r_ptr[j] * z_ptr[j];
        }
#else
        for (std::size_t j = 0; j < M; ++j) {
            x_ptr[j] += alpha * pp[j];
            r_ptr[j] -= alpha * ap_ptr[j];
            const double ar = std::abs(r_ptr[j]);
            if (ar > r_linf) r_linf = ar;
            z_ptr[j] = inv_d[j] * r_ptr[j];
            rz_new += r_ptr[j] * z_ptr[j];
        }
#endif

        if (r_linf <= tol_abs) break;
        const double beta = rz_new / rz;
        rz = rz_new;

        double* pp_mut = p_pad.data() + off;
#ifdef __AVX2__
        const __m256d v_beta = _mm256_set1_pd(beta);
        std::size_t k = 0;
        for (; k + 4 <= M; k += 4) {
            const __m256d vp_new = _mm256_fmadd_pd(v_beta, _mm256_loadu_pd(pp_mut + k), _mm256_loadu_pd(z_ptr + k));
            _mm256_storeu_pd(pp_mut + k, vp_new);
        }
        for (; k < M; ++k) {
            pp_mut[k] = z_ptr[k] + beta * pp_mut[k];
        }
#else
        for (std::size_t k = 0; k < M; ++k) {
            pp_mut[k] = z_ptr[k] + beta * pp_mut[k];
        }
#endif
    }

    return finalize_rrn_result(p, sys, x, iters);
}

inline std::vector<RRNResult> solve_rrn_sweep_scalar(const std::vector<RRNParams>& jobs) {
    std::vector<RRNResult> out(jobs.size());
    for (std::size_t i = 0; i < jobs.size(); ++i) {
        out[i] = solve_rrn_scalar(jobs[i]);
    }
    return out;
}

inline std::vector<RRNResult> solve_rrn_sweep_avx2_omp(const std::vector<RRNParams>& jobs) {
    std::vector<RRNResult> out(jobs.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (std::size_t i = 0; i < jobs.size(); ++i) {
        out[i] = solve_rrn_avx2(jobs[i]);
    }
    return out;
}

} // namespace northstar::mat::v22
