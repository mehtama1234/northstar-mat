#ifndef NORTHSTAR_MAT_V24_NERNST_PLANCK_SCL_HPP
#define NORTHSTAR_MAT_V24_NERNST_PLANCK_SCL_HPP

// ============================================================================
// NorthStar-Mat v10.0.0 — Solver v24: Solid-State Electrolyte
// Nernst-Planck-Poisson Space-Charge Layer (1D/2D Gouy-Chapman & Bikerman)
// ----------------------------------------------------------------------------
// - Supports LLZO (garnet) and LPSCl (sulfide argyrodite) solid electrolytes.
// - Damped Newton-Raphson + tridiagonal Thomas solver (1D) and Newton-PCG (2D).
// - Exact Gouy-Chapman analytical limit (nu=0) + Scharfetter-Gummel zero-flux
//   equilibrium (< 1e-13) + high-field Bikerman steric saturation (nu>0).
// - 4-wide AVX2+FMA+OpenMP lockstep Thomas-Newton multi-voltage/temperature
//   parametric sweep with < 1e-13 scalar equivalence.
// ============================================================================

#include "../oracle/mat_v10_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v24 {

inline oracle_v10::NPPSCLParams make_llzo_params(double phi0_V = 0.08, double steric_nu = 0.0, double T_K = 300.0) {
    oracle_v10::NPPSCLParams p{};
    p.name = "LLZO";
    p.N = 257;
    p.eps_r = 60.0;
    p.c0_m3 = 1.0e25;
    p.T_K = T_K;
    p.phi0_V = phi0_V;
    p.L_over_lambdaD = 12.0;
    p.steric_nu = steric_nu;
    return p;
}

inline oracle_v10::NPPSCLParams make_lpscl_params(double phi0_V = 0.08, double steric_nu = 0.0, double T_K = 300.0) {
    oracle_v10::NPPSCLParams p{};
    p.name = "LPSCl";
    p.N = 257;
    p.eps_r = 15.0;
    p.c0_m3 = 2.5e25;
    p.T_K = T_K;
    p.phi0_V = phi0_V;
    p.L_over_lambdaD = 12.0;
    p.steric_nu = steric_nu;
    return p;
}

inline void rho_and_drho_dimless(double psi, double nu, double& rho, double& drho) {
    if (nu <= 0.0) {
        rho = -std::sinh(psi);
        drho = -std::cosh(psi);
        return;
    }
    const double a = std::abs(psi);
    if (a > 40.0) {
        rho = (psi > 0.0) ? (-1.0 / nu) : (1.0 / nu);
        drho = 0.0;
        return;
    }
    const double s = std::sinh(psi);
    const double c = std::cosh(psi);
    const double denom = (1.0 - nu) + nu * c;
    rho = -s / denom;
    drho = -((1.0 - nu) * c + nu) / (denom * denom);
}

inline void ion_concentrations(double psi, double c0_m3, double nu, double& cp, double& cm) {
    if (nu <= 0.0) {
        cp = c0_m3 * std::exp(-psi);
        cm = c0_m3 * std::exp(psi);
        return;
    }
    const double a = std::abs(psi);
    if (a > 40.0) {
        const double c_sat = (2.0 * c0_m3) / nu;
        if (psi > 0.0) {
            cp = 0.0;
            cm = c_sat;
        } else {
            cp = c_sat;
            cm = 0.0;
        }
        return;
    }
    const double denom = (1.0 - nu) + nu * std::cosh(psi);
    cp = (c0_m3 * std::exp(-psi)) / denom;
    cm = (c0_m3 * std::exp(psi)) / denom;
}

inline oracle_v10::NPPSCLResult solve_npp_scl_1d(const oracle_v10::NPPSCLParams& p) {
    oracle_v10::NPPSCLResult res{};
    const std::size_t N = p.N;
    const double V_T = oracle_v10::npp_thermal_voltage_V(p.T_K);
    const double lambda_D_m = oracle_v10::npp_debye_length_m(p.eps_r, p.c0_m3, p.T_K);
    const double eps = oracle_v10::kEps0_F_m * p.eps_r;
    const double dxi = p.L_over_lambdaD / static_cast<double>(N - 1);
    const double inv_dxi2 = 1.0 / (dxi * dxi);
    const double psi0 = p.phi0_V / V_T;

    res.lambda_D_nm = lambda_D_m * 1.0e9;
    res.x_nm.resize(N);
    res.phi_V.resize(N);
    res.c_plus_m3.resize(N);
    res.c_minus_m3.resize(N);

    std::vector<double> psi(N, 0.0);
    for (std::size_t i = 0; i < N; ++i) {
        const double xi = static_cast<double>(i) * dxi;
        res.x_nm[i] = xi * res.lambda_D_nm;
        psi[i] = (i == 0) ? psi0 : ((i + 1 == N) ? 0.0 : psi0 * std::exp(-xi));
    }

    const std::size_t M = N - 2; // interior nodes 1..N-2
    std::vector<double> c_prime(M, 0.0);
    std::vector<double> d_prime(M, 0.0);
    std::vector<double> delta(M, 0.0);

    int iters = 0;
    double max_res = 0.0;

    for (int it = 0; it < 60; ++it) {
        ++iters;
        max_res = 0.0;

        // Assemble and forward-eliminate tridiagonal Jacobian J * delta = -F
        // Sub/super-diagonal: a = c = inv_dxi2; Main diagonal: b_k = -2*inv_dxi2 + drho
        for (std::size_t k = 0; k < M; ++k) {
            const std::size_t i = k + 1;
            double rho_t = 0.0, drho_t = 0.0;
            rho_and_drho_dimless(psi[i], p.steric_nu, rho_t, drho_t);
            const double f = (psi[i - 1] - 2.0 * psi[i] + psi[i + 1]) * inv_dxi2 + rho_t;
            max_res = std::max(max_res, std::abs(f));

            const double b = -2.0 * inv_dxi2 + drho_t;
            const double rhs = -f;

            if (k == 0) {
                const double inv_b = 1.0 / b;
                c_prime[0] = inv_dxi2 * inv_b;
                d_prime[0] = rhs * inv_b;
            } else {
                const double denom = b - inv_dxi2 * c_prime[k - 1];
                const double inv_d = 1.0 / denom;
                c_prime[k] = inv_dxi2 * inv_d;
                d_prime[k] = (rhs - inv_dxi2 * d_prime[k - 1]) * inv_d;
            }
        }

        if (max_res < 1.0e-13) {
            break;
        }

        // Back substitution
        delta[M - 1] = d_prime[M - 1];
        double max_step = std::abs(delta[M - 1]);
        for (std::size_t k = M - 1; k-- > 0;) {
            delta[k] = d_prime[k] - c_prime[k] * delta[k + 1];
            max_step = std::max(max_step, std::abs(delta[k]));
        }

        // Damping to guarantee monotonic global convergence at high overpotential
        const double damp = (max_step > 2.0) ? (2.0 / max_step) : 1.0;
        for (std::size_t k = 0; k < M; ++k) {
            psi[k + 1] += damp * delta[k];
        }
    }

    // Recompute final residuals & physical fields
    double final_pois = 0.0;
    double sum_rho_tilde = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        res.phi_V[i] = psi[i] * V_T;
        ion_concentrations(psi[i], p.c0_m3, p.steric_nu, res.c_plus_m3[i], res.c_minus_m3[i]);
        if (i > 0 && i + 1 < N) {
            double rho_t = 0.0, drho_t = 0.0;
            rho_and_drho_dimless(psi[i], p.steric_nu, rho_t, drho_t);
            const double lap = (psi[i - 1] - 2.0 * psi[i] + psi[i + 1]) * inv_dxi2;
            final_pois = std::max(final_pois, std::abs(lap + rho_t));
            sum_rho_tilde += rho_t;
        }
    }

    const double flux_l = (psi[0] - psi[1]) / dxi;
    const double flux_r = (psi[N - 2] - psi[N - 1]) / dxi;
    res.poisson_linf_residual = final_pois;
    res.charge_balance_residual = std::abs((flux_l - flux_r) + dxi * sum_rho_tilde);
    res.surface_charge_C_m2 = (eps * V_T / lambda_D_m) * (flux_l - flux_r);
    res.scl_charge_C_m2 = (eps * V_T / lambda_D_m) * (dxi * sum_rho_tilde);
    res.newton_iters = iters;

    // Scharfetter-Gummel zero-flux equilibrium residual (point-ion limit)
    double max_sg = 0.0;
    for (std::size_t i = 0; i + 1 < N; ++i) {
        const double dpsi = psi[i + 1] - psi[i];
        const double jp = std::abs(oracle_v10::npp_bernoulli(-dpsi) * res.c_plus_m3[i + 1] -
                                   oracle_v10::npp_bernoulli(dpsi) * res.c_plus_m3[i]) /
                          std::max(p.c0_m3, std::max(res.c_plus_m3[i], res.c_plus_m3[i + 1]));
        const double jm = std::abs(oracle_v10::npp_bernoulli(dpsi) * res.c_minus_m3[i + 1] -
                                   oracle_v10::npp_bernoulli(-dpsi) * res.c_minus_m3[i]) /
                          std::max(p.c0_m3, std::max(res.c_minus_m3[i], res.c_minus_m3[i + 1]));
        max_sg = std::max(max_sg, std::max(jp, jm));
    }
    res.sg_flux_linf_residual = max_sg;
    return res;
}

// ----------------------------------------------------------------------------
// 2D Solid-State Interface Space-Charge Layer (Newton-PCG with SPD -J)
// ----------------------------------------------------------------------------

inline oracle_v10::NPPSCL2DResult solve_npp_scl_2d(const oracle_v10::NPPSCL2DParams& p) {
    oracle_v10::NPPSCL2DResult res{};
    const std::size_t Nx = p.Nx;
    const std::size_t Ny = p.Ny;
    const std::size_t M_int = (Nx - 2) * Ny;
    const double V_T = oracle_v10::npp_thermal_voltage_V(p.T_K);
    const double dx = p.Lx_over_lambdaD / static_cast<double>(Nx - 1);
    const double dy = p.Ly_over_lambdaD / static_cast<double>(Ny);
    const double inv_dx2 = 1.0 / (dx * dx);
    const double inv_dy2 = 1.0 / (dy * dy);

    std::vector<double> psi(Nx * Ny, 0.0);
    for (std::size_t y = 0; y < Ny; ++y) {
        const double phi_left =
            p.phi0_V * (1.0 + p.modulation * std::cos(2.0 * oracle_v10::kPi * static_cast<double>(y) / static_cast<double>(Ny)));
        const double psi_left = phi_left / V_T;
        for (std::size_t x = 0; x < Nx; ++x) {
            const double xi = static_cast<double>(x) * dx;
            psi[y * Nx + x] = (x == 0) ? psi_left : ((x + 1 == Nx) ? 0.0 : psi_left * std::exp(-xi));
        }
    }

    const std::size_t Nix = Nx - 2;
    auto idx_int = [Nix](std::size_t y, std::size_t ix) { return y * Nix + ix; };

    std::vector<double> rhs(M_int, 0.0);
    std::vector<double> diag_A(M_int, 0.0);
    std::vector<double> x_cg(M_int, 0.0);
    std::vector<double> r_cg(M_int, 0.0);
    std::vector<double> z_cg(M_int, 0.0);
    std::vector<double> p_cg(M_int, 0.0);
    std::vector<double> Ap(M_int, 0.0);

    int outer_iters = 0;
    for (int it = 0; it < 25; ++it) {
        ++outer_iters;
        double max_res = 0.0;

        // Build SPD linear system (-J) * delta = F(psi)
        // where (-J) = -laplacian + (-drho) > 0
        for (std::size_t y = 0; y < Ny; ++y) {
            const std::size_t ym = (y + Ny - 1) % Ny;
            const std::size_t yp = (y + 1) % Ny;
            for (std::size_t ix = 0; ix < Nix; ++ix) {
                const std::size_t x = ix + 1;
                const double c = psi[y * Nx + x];
                double rho_t = 0.0, drho_t = 0.0;
                rho_and_drho_dimless(c, p.steric_nu, rho_t, drho_t);
                const double lap_x = (psi[y * Nx + (x - 1)] - 2.0 * c + psi[y * Nx + (x + 1)]) * inv_dx2;
                const double lap_y = (psi[ym * Nx + x] - 2.0 * c + psi[yp * Nx + x]) * inv_dy2;
                const double f = lap_x + lap_y + rho_t;
                max_res = std::max(max_res, std::abs(f));

                const std::size_t k = idx_int(y, ix);
                rhs[k] = f;
                diag_A[k] = 2.0 * (inv_dx2 + inv_dy2) - drho_t;
                x_cg[k] = 0.0;
                r_cg[k] = f;
                z_cg[k] = f / diag_A[k];
                p_cg[k] = z_cg[k];
            }
        }

        if (max_res < 1.0e-13) {
            break;
        }

        double rz_old = 0.0;
        double r_norm0 = 0.0;
        for (std::size_t k = 0; k < M_int; ++k) {
            rz_old += r_cg[k] * z_cg[k];
            r_norm0 += r_cg[k] * r_cg[k];
        }
        r_norm0 = std::sqrt(r_norm0);

        // Jacobi-PCG inner solve
        for (int cg = 0; cg < 500; ++cg) {
            double pAp = 0.0;
            for (std::size_t y = 0; y < Ny; ++y) {
                const std::size_t ym = (y + Ny - 1) % Ny;
                const std::size_t yp = (y + 1) % Ny;
                for (std::size_t ix = 0; ix < Nix; ++ix) {
                    const std::size_t k = idx_int(y, ix);
                    double val = diag_A[k] * p_cg[k];
                    if (ix > 0) val -= inv_dx2 * p_cg[idx_int(y, ix - 1)];
                    if (ix + 1 < Nix) val -= inv_dx2 * p_cg[idx_int(y, ix + 1)];
                    val -= inv_dy2 * (p_cg[idx_int(ym, ix)] + p_cg[idx_int(yp, ix)]);
                    Ap[k] = val;
                    pAp += p_cg[k] * val;
                }
            }
            if (pAp <= 1.0e-30) break;
            const double alpha_cg = rz_old / pAp;

            double r_sq = 0.0;
            double rz_new = 0.0;
            for (std::size_t k = 0; k < M_int; ++k) {
                x_cg[k] += alpha_cg * p_cg[k];
                r_cg[k] -= alpha_cg * Ap[k];
                r_sq += r_cg[k] * r_cg[k];
                z_cg[k] = r_cg[k] / diag_A[k];
                rz_new += r_cg[k] * z_cg[k];
            }
            if (std::sqrt(r_sq) < 1.0e-13 * std::max(1.0, r_norm0)) {
                break;
            }
            const double beta_cg = rz_new / rz_old;
            for (std::size_t k = 0; k < M_int; ++k) {
                p_cg[k] = z_cg[k] + beta_cg * p_cg[k];
            }
            rz_old = rz_new;
        }

        double max_step = 0.0;
        for (double v : x_cg) max_step = std::max(max_step, std::abs(v));
        const double damp = (max_step > 2.0) ? (2.0 / max_step) : 1.0;

        for (std::size_t y = 0; y < Ny; ++y) {
            for (std::size_t ix = 0; ix < Nix; ++ix) {
                psi[y * Nx + (ix + 1)] += damp * x_cg[idx_int(y, ix)];
            }
        }
    }

    res.phi_V.resize(Nx * Ny);
    for (std::size_t i = 0; i < Nx * Ny; ++i) {
        res.phi_V[i] = psi[i] * V_T;
    }
    res.newton_iters = outer_iters;

    const auto rep = oracle_v10::verify_npp_scl_2d(p, res);
    res.poisson_linf_residual = rep.oracle_poisson_linf;
    res.charge_balance_residual = rep.oracle_charge_balance;
    return res;
}

// ----------------------------------------------------------------------------
// Multi-Voltage & Temperature Parametric Sweep (Scalar vs AVX2+FMA+OpenMP)
// Solves M = n_V * n_T independent 1D Bikerman/Gouy-Chapman profiles using
// 4-wide AVX2+FMA lockstep Thomas-Newton across OpenMP threads.
// ----------------------------------------------------------------------------

struct NPPSweepResult {
    std::size_t n_V = 0;
    std::size_t n_T = 0;
    std::vector<double> surface_charge_C_m2;
    std::vector<double> phi_quarter_V;
    double max_poisson_res = 0.0;
};

inline NPPSweepResult solve_npp_sweep_scalar(
    const oracle_v10::NPPSCLParams& base,
    std::size_t n_V,
    std::size_t n_T,
    double V_min,
    double V_max,
    double T_min,
    double T_max) {
    NPPSweepResult out{};
    out.n_V = n_V;
    out.n_T = n_T;
    const std::size_t total = n_V * n_T;
    out.surface_charge_C_m2.resize(total);
    out.phi_quarter_V.resize(total);

    const std::size_t N = base.N;
    const std::size_t M = N - 2;
    const double dxi = base.L_over_lambdaD / static_cast<double>(N - 1);
    const double inv_dxi2 = 1.0 / (dxi * dxi);
    const double eps = oracle_v10::kEps0_F_m * base.eps_r;

    std::vector<double> psi(N);
    std::vector<double> c_prime(M);
    std::vector<double> d_prime(M);
    std::vector<double> delta(M);

    double max_pois = 0.0;
    for (std::size_t idx = 0; idx < total; ++idx) {
        const std::size_t it = idx / n_V;
        const std::size_t iv = idx % n_V;
        const double T = T_min + ((n_T > 1) ? static_cast<double>(it) / static_cast<double>(n_T - 1) : 0.0) * (T_max - T_min);
        const double V0 = V_min + ((n_V > 1) ? static_cast<double>(iv) / static_cast<double>(n_V - 1) : 0.0) * (V_max - V_min);
        const double V_T = oracle_v10::npp_thermal_voltage_V(T);
        const double lambda_D_m = oracle_v10::npp_debye_length_m(base.eps_r, base.c0_m3, T);
        const double psi0 = V0 / V_T;

        for (std::size_t i = 0; i < N; ++i) {
            psi[i] = (i == 0) ? psi0 : ((i + 1 == N) ? 0.0 : psi0 * std::exp(-static_cast<double>(i) * dxi));
        }

        for (int iter = 0; iter < 24; ++iter) {
            double res_inf = 0.0;
            for (std::size_t k = 0; k < M; ++k) {
                const std::size_t i = k + 1;
                double rho_t = 0.0, drho_t = 0.0;
                rho_and_drho_dimless(psi[i], base.steric_nu, rho_t, drho_t);
                const double f = (psi[i - 1] - 2.0 * psi[i] + psi[i + 1]) * inv_dxi2 + rho_t;
                res_inf = std::max(res_inf, std::abs(f));

                const double b = -2.0 * inv_dxi2 + drho_t;
                if (k == 0) {
                    const double inv_b = 1.0 / b;
                    c_prime[0] = inv_dxi2 * inv_b;
                    d_prime[0] = (-f) * inv_b;
                } else {
                    const double inv_d = 1.0 / (b - inv_dxi2 * c_prime[k - 1]);
                    c_prime[k] = inv_dxi2 * inv_d;
                    d_prime[k] = ((-f) - inv_dxi2 * d_prime[k - 1]) * inv_d;
                }
            }
            if (res_inf < 1.0e-13) break;
            delta[M - 1] = d_prime[M - 1];
            double max_step = std::abs(delta[M - 1]);
            for (std::size_t k = M - 1; k-- > 0;) {
                delta[k] = d_prime[k] - c_prime[k] * delta[k + 1];
                max_step = std::max(max_step, std::abs(delta[k]));
            }
            const double damp = (max_step > 2.0) ? (2.0 / max_step) : 1.0;
            for (std::size_t k = 0; k < M; ++k) {
                psi[k + 1] += damp * delta[k];
            }
        }

        double local_pois = 0.0;
        for (std::size_t i = 1; i + 1 < N; ++i) {
            double rho_t = 0.0, drho_t = 0.0;
            rho_and_drho_dimless(psi[i], base.steric_nu, rho_t, drho_t);
            local_pois = std::max(local_pois, std::abs((psi[i - 1] - 2.0 * psi[i] + psi[i + 1]) * inv_dxi2 + rho_t));
        }
        max_pois = std::max(max_pois, local_pois);

        const double flux_l = (psi[0] - psi[1]) / dxi;
        const double flux_r = (psi[N - 2] - psi[N - 1]) / dxi;
        out.surface_charge_C_m2[idx] = (eps * V_T / lambda_D_m) * (flux_l - flux_r);
        out.phi_quarter_V[idx] = psi[N / 4] * V_T;
    }
    out.max_poisson_res = max_pois;
    return out;
}

#if defined(__AVX2__)
inline __m256d exp_avx2_pd(__m256d x) {
    // Accurate FP64 4-wide exp(x) for |x| <= 40 using Cody-Waite range reduction + degree-11 Taylor
    const __m256d v_inv_ln2 = _mm256_set1_pd(1.44269504088896340736);
    const __m256d v_ln2_hi = _mm256_set1_pd(0.69314718055994530942);
    const __m256d v_ln2_lo = _mm256_set1_pd(2.31904681384629955842e-17);
    const __m256d v_lim = _mm256_set1_pd(40.0);
    const __m256d v_nlim = _mm256_set1_pd(-40.0);
    x = _mm256_max_pd(v_nlim, _mm256_min_pd(v_lim, x));

    const __m256d v_k = _mm256_round_pd(_mm256_mul_pd(x, v_inv_ln2), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
    const __m256d v_r = _mm256_fnmadd_pd(v_k, v_ln2_lo, _mm256_fnmadd_pd(v_k, v_ln2_hi, x));

    // Degree-11 Taylor polynomial via Horner's method (error < 1e-14 on |r| <= 0.35)
    __m256d p = _mm256_set1_pd(1.0 / 39916800.0);
    p = _mm256_fmadd_pd(p, v_r, _mm256_set1_pd(1.0 / 3628800.0));
    p = _mm256_fmadd_pd(p, v_r, _mm256_set1_pd(1.0 / 362880.0));
    p = _mm256_fmadd_pd(p, v_r, _mm256_set1_pd(1.0 / 40320.0));
    p = _mm256_fmadd_pd(p, v_r, _mm256_set1_pd(1.0 / 5040.0));
    p = _mm256_fmadd_pd(p, v_r, _mm256_set1_pd(1.0 / 720.0));
    p = _mm256_fmadd_pd(p, v_r, _mm256_set1_pd(1.0 / 120.0));
    p = _mm256_fmadd_pd(p, v_r, _mm256_set1_pd(1.0 / 24.0));
    p = _mm256_fmadd_pd(p, v_r, _mm256_set1_pd(1.0 / 6.0));
    p = _mm256_fmadd_pd(p, v_r, _mm256_set1_pd(0.5));
    p = _mm256_fmadd_pd(p, v_r, _mm256_set1_pd(1.0));
    p = _mm256_fmadd_pd(p, v_r, _mm256_set1_pd(1.0));

    // Scale by 2^k via IEEE-754 exponent construction
    const __m128i k32 = _mm256_cvtpd_epi32(v_k);
    const __m256i k64 = _mm256_cvtepi32_epi64(k32);
    const __m256i exp_bits = _mm256_slli_epi64(_mm256_add_epi64(k64, _mm256_set1_epi64x(1023)), 52);
    return _mm256_mul_pd(p, _mm256_castsi256_pd(exp_bits));
}
#endif

inline NPPSweepResult solve_npp_sweep_avx2_omp(
    const oracle_v10::NPPSCLParams& base,
    std::size_t n_V,
    std::size_t n_T,
    double V_min,
    double V_max,
    double T_min,
    double T_max) {
    NPPSweepResult out{};
    out.n_V = n_V;
    out.n_T = n_T;
    const std::size_t total = n_V * n_T;
    out.surface_charge_C_m2.resize(total);
    out.phi_quarter_V.resize(total);

    const std::size_t N = base.N;
    const std::size_t M = N - 2;
    const double dxi = base.L_over_lambdaD / static_cast<double>(N - 1);
    const double inv_dxi2 = 1.0 / (dxi * dxi);
    const double eps = oracle_v10::kEps0_F_m * base.eps_r;

    const std::size_t n_batches = (total + 3) / 4;
    std::vector<double> batch_max_pois(n_batches, 0.0);

#ifdef _OPENMP
    #pragma omp parallel
#endif
    {
        std::vector<double> psi_4(N * 4, 0.0);
        std::vector<double> cp_4(M * 4, 0.0);
        std::vector<double> dp_4(M * 4, 0.0);
        std::vector<double> del_4(M * 4, 0.0);

#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 4)
#endif
        for (std::size_t batch = 0; batch < n_batches; ++batch) {
            const std::size_t base_idx = batch * 4;
            const std::size_t lanes = std::min<std::size_t>(4, total - base_idx);

            alignas(32) double V_T_arr[4] = {1.0, 1.0, 1.0, 1.0};
            alignas(32) double lam_arr[4] = {1.0, 1.0, 1.0, 1.0};
            alignas(32) double psi0_arr[4] = {0.0, 0.0, 0.0, 0.0};

            for (std::size_t l = 0; l < lanes; ++l) {
                const std::size_t idx = base_idx + l;
                const std::size_t it = idx / n_V;
                const std::size_t iv = idx % n_V;
                const double T = T_min + ((n_T > 1) ? static_cast<double>(it) / static_cast<double>(n_T - 1) : 0.0) * (T_max - T_min);
                const double V0 = V_min + ((n_V > 1) ? static_cast<double>(iv) / static_cast<double>(n_V - 1) : 0.0) * (V_max - V_min);
                V_T_arr[l] = oracle_v10::npp_thermal_voltage_V(T);
                lam_arr[l] = oracle_v10::npp_debye_length_m(base.eps_r, base.c0_m3, T);
                psi0_arr[l] = V0 / V_T_arr[l];
            }

            for (std::size_t i = 0; i < N; ++i) {
                const double decay = (i == 0) ? 1.0 : ((i + 1 == N) ? 0.0 : std::exp(-static_cast<double>(i) * dxi));
                for (std::size_t l = 0; l < 4; ++l) {
                    psi_4[i * 4 + l] = psi0_arr[l] * decay;
                }
            }

#if defined(__AVX2__)
            const __m256d v_inv_dxi2 = _mm256_set1_pd(inv_dxi2);
            const __m256d v_neg2_inv = _mm256_set1_pd(-2.0 * inv_dxi2);
            const __m256d v_one = _mm256_set1_pd(1.0);
            const __m256d v_half = _mm256_set1_pd(0.5);
            const __m256d v_zero = _mm256_setzero_pd();
            const __m256d v_nu = _mm256_set1_pd(base.steric_nu);
            const __m256d v_1m_nu = _mm256_set1_pd(1.0 - base.steric_nu);
            const __m256d v_sign_mask = _mm256_set1_pd(-0.0);
#endif

            for (int iter = 0; iter < 24; ++iter) {
                double res_inf = 0.0;
#if defined(__AVX2__)
                __m256d v_max_f = v_zero;
#endif
                for (std::size_t k = 0; k < M; ++k) {
                    const std::size_t i = k + 1;
#if defined(__AVX2__)
                    const __m256d v_pm = _mm256_loadu_pd(&psi_4[(i - 1) * 4]);
                    const __m256d v_pc = _mm256_loadu_pd(&psi_4[i * 4]);
                    const __m256d v_pp = _mm256_loadu_pd(&psi_4[(i + 1) * 4]);

                    const __m256d v_ep = exp_avx2_pd(v_pc);
                    const __m256d v_em = _mm256_div_pd(v_one, v_ep);
                    const __m256d v_sinh = _mm256_mul_pd(v_half, _mm256_sub_pd(v_ep, v_em));
                    const __m256d v_cosh = _mm256_mul_pd(v_half, _mm256_add_pd(v_ep, v_em));

                    __m256d v_rho;
                    __m256d v_drho;
                    if (base.steric_nu <= 0.0) {
                        v_rho = _mm256_sub_pd(v_zero, v_sinh);
                        v_drho = _mm256_sub_pd(v_zero, v_cosh);
                    } else {
                        const __m256d v_denom = _mm256_fmadd_pd(v_nu, v_cosh, v_1m_nu);
                        const __m256d v_inv_den = _mm256_div_pd(v_one, v_denom);
                        v_rho = _mm256_sub_pd(v_zero, _mm256_mul_pd(v_sinh, v_inv_den));
                        const __m256d v_num_dr = _mm256_fmadd_pd(v_1m_nu, v_cosh, v_nu);
                        v_drho = _mm256_sub_pd(v_zero, _mm256_mul_pd(v_num_dr, _mm256_mul_pd(v_inv_den, v_inv_den)));
                    }

                    const __m256d v_lap = _mm256_mul_pd(
                        _mm256_add_pd(_mm256_sub_pd(v_pm, _mm256_add_pd(v_pc, v_pc)), v_pp),
                        v_inv_dxi2);
                    const __m256d v_f = _mm256_add_pd(v_lap, v_rho);
                    const __m256d v_abs_f = _mm256_andnot_pd(v_sign_mask, v_f);
                    v_max_f = _mm256_max_pd(v_max_f, v_abs_f);

                    const __m256d v_neg_f = _mm256_sub_pd(v_zero, v_f);
                    const __m256d v_b = _mm256_add_pd(v_neg2_inv, v_drho);

                    if (k == 0) {
                        const __m256d v_inv_b = _mm256_div_pd(v_one, v_b);
                        _mm256_storeu_pd(&cp_4[0], _mm256_mul_pd(v_inv_dxi2, v_inv_b));
                        _mm256_storeu_pd(&dp_4[0], _mm256_mul_pd(v_neg_f, v_inv_b));
                    } else {
                        const __m256d v_cp_prev = _mm256_loadu_pd(&cp_4[(k - 1) * 4]);
                        const __m256d v_dp_prev = _mm256_loadu_pd(&dp_4[(k - 1) * 4]);
                        const __m256d v_den = _mm256_fnmadd_pd(v_inv_dxi2, v_cp_prev, v_b);
                        const __m256d v_inv_d = _mm256_div_pd(v_one, v_den);
                        _mm256_storeu_pd(&cp_4[k * 4], _mm256_mul_pd(v_inv_dxi2, v_inv_d));
                        const __m256d v_num = _mm256_fnmadd_pd(v_inv_dxi2, v_dp_prev, v_neg_f);
                        _mm256_storeu_pd(&dp_4[k * 4], _mm256_mul_pd(v_num, v_inv_d));
                    }
#else
                    for (std::size_t l = 0; l < 4; ++l) {
                        double rho_l = 0.0, drho_l = 0.0;
                        rho_and_drho_dimless(psi_4[i * 4 + l], base.steric_nu, rho_l, drho_l);
                        const double f = (psi_4[(i - 1) * 4 + l] - 2.0 * psi_4[i * 4 + l] + psi_4[(i + 1) * 4 + l]) * inv_dxi2 + rho_l;
                        if (l < lanes) res_inf = std::max(res_inf, std::abs(f));
                        const double b = -2.0 * inv_dxi2 + drho_l;
                        if (k == 0) {
                            const double inv_b = 1.0 / b;
                            cp_4[l] = inv_dxi2 * inv_b;
                            dp_4[l] = (-f) * inv_b;
                        } else {
                            const double inv_d = 1.0 / (b - inv_dxi2 * cp_4[(k - 1) * 4 + l]);
                            cp_4[k * 4 + l] = inv_dxi2 * inv_d;
                            dp_4[k * 4 + l] = ((-f) - inv_dxi2 * dp_4[(k - 1) * 4 + l]) * inv_d;
                        }
                    }
#endif
                }
#if defined(__AVX2__)
                alignas(32) double fbuf[4];
                _mm256_store_pd(fbuf, v_max_f);
                for (std::size_t l = 0; l < lanes; ++l) {
                    res_inf = std::max(res_inf, fbuf[l]);
                }
#endif
                if (res_inf < 1.0e-13) break;

            // Back substitution
            alignas(32) double max_step_l[4] = {0.0, 0.0, 0.0, 0.0};
            for (std::size_t l = 0; l < 4; ++l) {
                del_4[(M - 1) * 4 + l] = dp_4[(M - 1) * 4 + l];
                max_step_l[l] = std::abs(del_4[(M - 1) * 4 + l]);
            }
            for (std::size_t k = M - 1; k-- > 0;) {
#if defined(__AVX2__)
                const __m256d v_dp = _mm256_loadu_pd(&dp_4[k * 4]);
                const __m256d v_cp = _mm256_loadu_pd(&cp_4[k * 4]);
                const __m256d v_dn = _mm256_loadu_pd(&del_4[(k + 1) * 4]);
                const __m256d v_dk = _mm256_fnmadd_pd(v_cp, v_dn, v_dp);
                _mm256_storeu_pd(&del_4[k * 4], v_dk);
                alignas(32) double dbuf[4];
                _mm256_store_pd(dbuf, v_dk);
                for (std::size_t l = 0; l < 4; ++l) {
                    max_step_l[l] = std::max(max_step_l[l], std::abs(dbuf[l]));
                }
#else
                for (std::size_t l = 0; l < 4; ++l) {
                    const double v = dp_4[k * 4 + l] - cp_4[k * 4 + l] * del_4[(k + 1) * 4 + l];
                    del_4[k * 4 + l] = v;
                    max_step_l[l] = std::max(max_step_l[l], std::abs(v));
                }
#endif
            }

            alignas(32) double damp_l[4];
            for (std::size_t l = 0; l < 4; ++l) {
                damp_l[l] = (max_step_l[l] > 2.0) ? (2.0 / max_step_l[l]) : 1.0;
            }
#if defined(__AVX2__)
            const __m256d v_damp = _mm256_load_pd(damp_l);
            for (std::size_t k = 0; k < M; ++k) {
                const __m256d v_p = _mm256_loadu_pd(&psi_4[(k + 1) * 4]);
                const __m256d v_d = _mm256_loadu_pd(&del_4[k * 4]);
                _mm256_storeu_pd(&psi_4[(k + 1) * 4], _mm256_fmadd_pd(v_damp, v_d, v_p));
            }
#else
            for (std::size_t k = 0; k < M; ++k) {
                for (std::size_t l = 0; l < 4; ++l) {
                    psi_4[(k + 1) * 4 + l] += damp_l[l] * del_4[k * 4 + l];
                }
            }
#endif
        }

        double local_max_pois = 0.0;
        for (std::size_t l = 0; l < lanes; ++l) {
            for (std::size_t i = 1; i + 1 < N; ++i) {
                double rho_t = 0.0, drho_t = 0.0;
                rho_and_drho_dimless(psi_4[i * 4 + l], base.steric_nu, rho_t, drho_t);
                const double lap = (psi_4[(i - 1) * 4 + l] - 2.0 * psi_4[i * 4 + l] + psi_4[(i + 1) * 4 + l]) * inv_dxi2;
                local_max_pois = std::max(local_max_pois, std::abs(lap + rho_t));
            }
            const double flux_l = (psi_4[0 * 4 + l] - psi_4[1 * 4 + l]) / dxi;
            const double flux_r = (psi_4[(N - 2) * 4 + l] - psi_4[(N - 1) * 4 + l]) / dxi;
            out.surface_charge_C_m2[base_idx + l] = (eps * V_T_arr[l] / lam_arr[l]) * (flux_l - flux_r);
            out.phi_quarter_V[base_idx + l] = psi_4[(N / 4) * 4 + l] * V_T_arr[l];
        }
        batch_max_pois[batch] = local_max_pois;
        }
    }

    double max_pois = 0.0;
    for (double v : batch_max_pois) max_pois = std::max(max_pois, v);
    out.max_poisson_res = max_pois;
    return out;
}

} // namespace northstar::mat::v24

#endif // NORTHSTAR_MAT_V24_NERNST_PLANCK_SCL_HPP
