#pragma once

#include "../oracle/mat_v6_oracle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v15 {

using oracle_v6::D2Q9_CX;
using oracle_v6::D2Q9_CY;
using oracle_v6::D2Q9_OPP;
using oracle_v6::D2Q9_W;
using oracle_v6::LBMParams;
using oracle_v6::LBMResult;

// Build standard 2D Poiseuille channel mask: solid walls at y = 0 and y = Ny - 1
inline std::vector<std::uint8_t> build_poiseuille_mask(std::size_t Nx, std::size_t Ny) {
    std::vector<std::uint8_t> solid(Nx * Ny, 0);
    for (std::size_t x = 0; x < Nx; ++x) {
        solid[x] = 1;
        solid[(Ny - 1) * Nx + x] = 1;
    }
    return solid;
}

// Build deterministic 2D porous battery-electrode microstructure (solid walls at y=0, Ny-1
// plus staggered circular & rectangular active-material particles, porosity phi ~ 0.65).
inline std::vector<std::uint8_t> build_porous_electrode_mask(std::size_t Nx, std::size_t Ny) {
    std::vector<std::uint8_t> solid = build_poiseuille_mask(Nx, Ny);

    // Staggered active-material circular particles (scaled to Nx x Ny, tuned for phi ~ 0.65)
    struct Circle { double cx_frac, cy_frac, r_frac; };
    const std::array<Circle, 14> circles = {{
        {0.08, 0.24, 0.115}, {0.08, 0.72, 0.115},
        {0.22, 0.48, 0.125}, {0.22, 0.17, 0.085},
        {0.36, 0.27, 0.120}, {0.36, 0.76, 0.115},
        {0.50, 0.50, 0.125}, {0.50, 0.84, 0.085},
        {0.64, 0.25, 0.115}, {0.64, 0.72, 0.120},
        {0.78, 0.47, 0.125}, {0.78, 0.82, 0.085},
        {0.92, 0.26, 0.115}, {0.92, 0.70, 0.115}
    }};

    // Rectangular binder/conductive-carbon bridges
    struct Rect { double x0_f, x1_f, y0_f, y1_f; };
    const std::array<Rect, 5> rects = {{
        {0.13, 0.17, 0.56, 0.78},
        {0.28, 0.32, 0.62, 0.82},
        {0.42, 0.46, 0.14, 0.36},
        {0.56, 0.60, 0.34, 0.54},
        {0.84, 0.88, 0.52, 0.72}
    }};

    const double dNx = static_cast<double>(Nx);
    const double dNy = static_cast<double>(Ny);

    for (std::size_t y = 1; y + 1 < Ny; ++y) {
        for (std::size_t x = 0; x < Nx; ++x) {
            bool is_solid = false;
            const double px = static_cast<double>(x) + 0.5;
            const double py = static_cast<double>(y) + 0.5;

            for (const auto& c : circles) {
                const double cx = c.cx_frac * dNx;
                const double cy = c.cy_frac * dNy;
                const double r = c.r_frac * dNy;
                const double dx = px - cx;
                const double dy = py - cy;
                if (dx * dx + dy * dy <= r * r) {
                    is_solid = true;
                    break;
                }
            }
            if (!is_solid) {
                for (const auto& r : rects) {
                    if (px >= r.x0_f * dNx && px <= r.x1_f * dNx &&
                        py >= r.y0_f * dNy && py <= r.y1_f * dNy) {
                        is_solid = true;
                        break;
                    }
                }
            }
            if (is_solid) {
                solid[y * Nx + x] = 1;
            }
        }
    }
    return solid;
}

// Compute initial uniform plug-flow velocity u0.
// For Poiseuille channels, flat plug flow u0 = (8 / pi^2) * u_max matches only
// the fundamental mode amplitude while leaving all wall shear & parabolic
// profile development to viscous bounce-back diffusion (zero parabolic assumption).
inline double default_initial_ux(const LBMParams& p) {
    if (!p.check_poiseuille) {
        return 0.0;
    }
    const double nu = oracle_v6::compute_lbm_viscosity(p.tau);
    const double H = static_cast<double>(p.Ny - 2);
    const double u_max = (p.F_body * H * H) / (8.0 * p.rho0 * nu);
    return (8.0 / (oracle_v6::PI * oracle_v6::PI)) * u_max;
}

inline void initialize_lbm_state(const LBMParams& p,
                                 const std::vector<std::uint8_t>& solid,
                                 double u0_x,
                                 std::vector<double>& f,
                                 double& initial_mass) {
    const std::size_t M = p.Nx * p.Ny;
    f.assign(9 * M, 0.0);
    initial_mass = 0.0;
    const double u2 = u0_x * u0_x;

    for (std::size_t idx = 0; idx < M; ++idx) {
        const bool is_fluid = (solid[idx] == 0);
        const double ux = is_fluid ? u0_x : 0.0;
        const double u2_loc = is_fluid ? u2 : 0.0;
        const double base = 1.0 - 1.5 * u2_loc;
        for (int q = 0; q < 9; ++q) {
            const double eu = static_cast<double>(D2Q9_CX[static_cast<std::size_t>(q)]) * ux;
            const double feq = D2Q9_W[static_cast<std::size_t>(q)] * p.rho0 *
                               (base + 3.0 * eu + 4.5 * eu * eu);
            f[static_cast<std::size_t>(q) * M + idx] = feq;
        }
        if (is_fluid) {
            initial_mass += p.rho0;
        }
    }
}

inline LBMResult finalize_lbm_result(const LBMParams& p,
                                     const std::vector<std::uint8_t>& solid,
                                     std::vector<double>&& f_cur,
                                     double initial_mass) {
    const std::size_t M = p.Nx * p.Ny;
    LBMResult res{};
    res.solid = solid;
    res.f_final = std::move(f_cur);
    res.rho.assign(M, 0.0);
    res.ux.assign(M, 0.0);
    res.uy.assign(M, 0.0);
    res.initial_mass = initial_mass;

    std::size_t n_fluid = 0;
    double sum_rho = 0.0;
    double sum_ux_all = 0.0;
    double sum_umag_fluid = 0.0;

    for (std::size_t idx = 0; idx < M; ++idx) {
        if (solid[idx] != 0) {
            res.rho[idx] = p.rho0;
            res.ux[idx] = 0.0;
            res.uy[idx] = 0.0;
            continue;
        }
        ++n_fluid;
        const double f0 = res.f_final[0 * M + idx];
        const double f1 = res.f_final[1 * M + idx];
        const double f2 = res.f_final[2 * M + idx];
        const double f3 = res.f_final[3 * M + idx];
        const double f4 = res.f_final[4 * M + idx];
        const double f5 = res.f_final[5 * M + idx];
        const double f6 = res.f_final[6 * M + idx];
        const double f7 = res.f_final[7 * M + idx];
        const double f8 = res.f_final[8 * M + idx];

        const double rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8;
        const double jx = (f1 - f3) + (f5 - f6 - f7 + f8);
        const double jy = (f2 - f4) + (f5 + f6 - f7 - f8);
        const double ux = (jx + 0.5 * p.F_body) / rho;
        const double uy = jy / rho;

        res.rho[idx] = rho;
        res.ux[idx] = ux;
        res.uy[idx] = uy;

        sum_rho += rho;
        sum_ux_all += ux;
        sum_umag_fluid += std::hypot(ux, uy);
    }

    const double nu = oracle_v6::compute_lbm_viscosity(p.tau);
    const double rho_mean = (n_fluid > 0) ? (sum_rho / static_cast<double>(n_fluid)) : p.rho0;
    const double u_mean_superficial = sum_ux_all / static_cast<double>(M);
    res.darcy_permeability = nu * rho_mean * u_mean_superficial / p.F_body;
    res.tortuosity = (sum_ux_all > 0.0) ? (sum_umag_fluid / sum_ux_all) : 1.0;
    return res;
}

// Reference single-threaded scalar D2Q9 BGK + Guo forcing + halfway bounce-back solver
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
inline LBMResult solve_lbm_scalar(const LBMParams& p,
                                  const std::vector<std::uint8_t>& solid,
                                  int n_steps) {
    const std::size_t Nx = p.Nx;
    const std::size_t Ny = p.Ny;
    const std::size_t M = Nx * Ny;
    const double omega = 1.0 / p.tau;
    const double om1 = 1.0 - omega;
    const double half_F = 0.5 * p.F_body;
    const double guo_coeff = (1.0 - 0.5 * omega) * p.F_body;
    const double g0 = (4.0 / 9.0) * guo_coeff;
    const double g1 = (1.0 / 9.0) * guo_coeff;
    const double g5 = (1.0 / 36.0) * guo_coeff;

    std::vector<double> f_cur;
    double initial_mass = 0.0;
    initialize_lbm_state(p, solid, default_initial_ux(p), f_cur, initial_mass);
    std::vector<double> f_nxt(9 * M, 0.0);

    for (int step = 0; step < n_steps; ++step) {
        for (std::size_t idx = 0; idx < M; ++idx) {
            if (solid[idx] != 0) {
                continue;
            }
            const double f0 = f_cur[0 * M + idx];
            const double f1 = f_cur[1 * M + idx];
            const double f2 = f_cur[2 * M + idx];
            const double f3 = f_cur[3 * M + idx];
            const double f4 = f_cur[4 * M + idx];
            const double f5 = f_cur[5 * M + idx];
            const double f6 = f_cur[6 * M + idx];
            const double f7 = f_cur[7 * M + idx];
            const double f8 = f_cur[8 * M + idx];

            const double rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8;
            const double inv_rho = 1.0 / rho;
            const double ux = ((f1 - f3) + (f5 - f6 - f7 + f8) + half_F) * inv_rho;
            const double uy = ((f2 - f4) + (f5 + f6 - f7 - f8)) * inv_rho;

            const double ux3 = 3.0 * ux;
            const double uy3 = 3.0 * uy;
            const double ux6 = 6.0 * ux;
            const double uy9 = 9.0 * uy;
            const double u2 = 1.0 - 1.5 * (ux * ux + uy * uy);

            const double w0r = (4.0 / 9.0) * rho;
            const double w1r = (1.0 / 9.0) * rho;
            const double w5r = (1.0 / 36.0) * rho;

            const double e5 = ux + uy;
            const double e6 = -ux + uy;
            const double e7 = -ux - uy;
            const double e8 = ux - uy;

            f_cur[0 * M + idx] = om1 * f0 + omega * (w0r * u2) + g0 * (-ux3);
            f_cur[1 * M + idx] = om1 * f1 + omega * (w1r * (u2 + ux3 + 4.5 * ux * ux)) + g1 * (3.0 + ux6);
            f_cur[2 * M + idx] = om1 * f2 + omega * (w1r * (u2 + uy3 + 4.5 * uy * uy)) + g1 * (-ux3);
            f_cur[3 * M + idx] = om1 * f3 + omega * (w1r * (u2 - ux3 + 4.5 * ux * ux)) + g1 * (-3.0 + ux6);
            f_cur[4 * M + idx] = om1 * f4 + omega * (w1r * (u2 - uy3 + 4.5 * uy * uy)) + g1 * (-ux3);
            f_cur[5 * M + idx] = om1 * f5 + omega * (w5r * (u2 + 3.0 * e5 + 4.5 * e5 * e5)) + g5 * (3.0 + ux6 + uy9);
            f_cur[6 * M + idx] = om1 * f6 + omega * (w5r * (u2 + 3.0 * e6 + 4.5 * e6 * e6)) + g5 * (-3.0 + ux6 - uy9);
            f_cur[7 * M + idx] = om1 * f7 + omega * (w5r * (u2 + 3.0 * e7 + 4.5 * e7 * e7)) + g5 * (-3.0 + ux6 + uy9);
            f_cur[8 * M + idx] = om1 * f8 + omega * (w5r * (u2 + 3.0 * e8 + 4.5 * e8 * e8)) + g5 * (3.0 + ux6 - uy9);
        }

        for (std::size_t y = 0; y < Ny; ++y) {
            const std::size_t ym = (y > 0) ? (y - 1) : (Ny - 1);
            const std::size_t yp = (y + 1 < Ny) ? (y + 1) : 0;
            const std::size_t row = y * Nx;
            for (std::size_t x = 0; x < Nx; ++x) {
                const std::size_t idx = row + x;
                if (solid[idx] != 0) {
                    continue;
                }
                const std::size_t xm = (x > 0) ? (x - 1) : (Nx - 1);
                const std::size_t xp = (x + 1 < Nx) ? (x + 1) : 0;

                const std::array<std::size_t, 9> src = {
                    idx,
                    row + xm,
                    ym * Nx + x,
                    row + xp,
                    yp * Nx + x,
                    ym * Nx + xm,
                    ym * Nx + xp,
                    yp * Nx + xp,
                    yp * Nx + xm
                };

                f_nxt[0 * M + idx] = f_cur[0 * M + idx];
                for (int q = 1; q < 9; ++q) {
                    const std::size_t sidx = src[static_cast<std::size_t>(q)];
                    if (solid[sidx] == 0) {
                        f_nxt[static_cast<std::size_t>(q) * M + idx] =
                            f_cur[static_cast<std::size_t>(q) * M + sidx];
                    } else {
                        const int opp = D2Q9_OPP[static_cast<std::size_t>(q)];
                        f_nxt[static_cast<std::size_t>(q) * M + idx] =
                            f_cur[static_cast<std::size_t>(opp) * M + idx];
                    }
                }
            }
        }
        f_cur.swap(f_nxt);
    }

    return finalize_lbm_result(p, solid, std::move(f_cur), initial_mass);
}

namespace detail {

#if defined(__AVX2__) && defined(__FMA__)
inline void collide_avx2_4(const __m256d f0, const __m256d f1, const __m256d f2,
                           const __m256d f3, const __m256d f4, const __m256d f5,
                           const __m256d f6, const __m256d f7, const __m256d f8,
                           const double omega, const double om1, const double half_F,
                           const double g0, const double g1, const double g5,
                           double* d0, double* d1, double* d2,
                           double* d3, double* d4, double* d5,
                           double* d6, double* d7, double* d8) {
    const __m256d v_om = _mm256_set1_pd(omega);
    const __m256d v_om1 = _mm256_set1_pd(om1);
    const __m256d v_hF = _mm256_set1_pd(half_F);
    const __m256d v_one = _mm256_set1_pd(1.0);
    const __m256d v_1p5 = _mm256_set1_pd(1.5);
    const __m256d v_3 = _mm256_set1_pd(3.0);
    const __m256d v_4p5 = _mm256_set1_pd(4.5);
    const __m256d v_6 = _mm256_set1_pd(6.0);
    const __m256d v_9 = _mm256_set1_pd(9.0);
    const __m256d v_w0 = _mm256_set1_pd(4.0 / 9.0);
    const __m256d v_w1 = _mm256_set1_pd(1.0 / 9.0);
    const __m256d v_w5 = _mm256_set1_pd(1.0 / 36.0);
    const __m256d v_g0 = _mm256_set1_pd(g0);
    const __m256d v_g1 = _mm256_set1_pd(g1);
    const __m256d v_g5 = _mm256_set1_pd(g5);
    const __m256d v_neg3 = _mm256_set1_pd(-3.0);

    const __m256d rho = _mm256_add_pd(
        _mm256_add_pd(_mm256_add_pd(f0, _mm256_add_pd(f1, f2)),
                      _mm256_add_pd(_mm256_add_pd(f3, f4), _mm256_add_pd(f5, f6))),
        _mm256_add_pd(f7, f8));
    const __m256d inv_rho = _mm256_div_pd(v_one, rho);

    const __m256d jx = _mm256_add_pd(
        _mm256_sub_pd(f1, f3),
        _mm256_sub_pd(_mm256_add_pd(f5, f8), _mm256_add_pd(f6, f7)));
    const __m256d jy = _mm256_add_pd(
        _mm256_sub_pd(f2, f4),
        _mm256_sub_pd(_mm256_add_pd(f5, f6), _mm256_add_pd(f7, f8)));

    const __m256d ux = _mm256_mul_pd(_mm256_add_pd(jx, v_hF), inv_rho);
    const __m256d uy = _mm256_mul_pd(jy, inv_rho);

    const __m256d ux2 = _mm256_mul_pd(ux, ux);
    const __m256d uy2 = _mm256_mul_pd(uy, uy);
    const __m256d u2 = _mm256_fnmadd_pd(v_1p5, _mm256_add_pd(ux2, uy2), v_one);

    const __m256d ux3 = _mm256_mul_pd(v_3, ux);
    const __m256d uy3 = _mm256_mul_pd(v_3, uy);
    const __m256d ux6 = _mm256_mul_pd(v_6, ux);
    const __m256d uy9 = _mm256_mul_pd(v_9, uy);
    const __m256d neg_ux3 = _mm256_sub_pd(_mm256_setzero_pd(), ux3);

    const __m256d w0r = _mm256_mul_pd(v_w0, rho);
    const __m256d w1r = _mm256_mul_pd(v_w1, rho);
    const __m256d w5r = _mm256_mul_pd(v_w5, rho);

    const __m256d e5 = _mm256_add_pd(ux, uy);
    const __m256d e6 = _mm256_sub_pd(uy, ux);
    const __m256d e7 = _mm256_sub_pd(_mm256_setzero_pd(), e5);
    const __m256d e8 = _mm256_sub_pd(ux, uy);

    const __m256d feq0 = _mm256_mul_pd(w0r, u2);
    const __m256d feq1 = _mm256_mul_pd(w1r, _mm256_fmadd_pd(v_4p5, ux2, _mm256_add_pd(u2, ux3)));
    const __m256d feq2 = _mm256_mul_pd(w1r, _mm256_fmadd_pd(v_4p5, uy2, _mm256_add_pd(u2, uy3)));
    const __m256d feq3 = _mm256_mul_pd(w1r, _mm256_fmadd_pd(v_4p5, ux2, _mm256_sub_pd(u2, ux3)));
    const __m256d feq4 = _mm256_mul_pd(w1r, _mm256_fmadd_pd(v_4p5, uy2, _mm256_sub_pd(u2, uy3)));

    const __m256d e5sq = _mm256_mul_pd(e5, e5);
    const __m256d e6sq = _mm256_mul_pd(e6, e6);
    const __m256d feq5 = _mm256_mul_pd(w5r, _mm256_fmadd_pd(v_4p5, e5sq, _mm256_fmadd_pd(v_3, e5, u2)));
    const __m256d feq6 = _mm256_mul_pd(w5r, _mm256_fmadd_pd(v_4p5, e6sq, _mm256_fmadd_pd(v_3, e6, u2)));
    const __m256d feq7 = _mm256_mul_pd(w5r, _mm256_fmadd_pd(v_4p5, e5sq, _mm256_fmadd_pd(v_3, e7, u2)));
    const __m256d feq8 = _mm256_mul_pd(w5r, _mm256_fmadd_pd(v_4p5, e6sq, _mm256_fmadd_pd(v_3, e8, u2)));

    const __m256d s0 = _mm256_mul_pd(v_g0, neg_ux3);
    const __m256d s1 = _mm256_mul_pd(v_g1, _mm256_add_pd(v_3, ux6));
    const __m256d s2 = _mm256_mul_pd(v_g1, neg_ux3);
    const __m256d s3 = _mm256_mul_pd(v_g1, _mm256_add_pd(v_neg3, ux6));
    const __m256d s5 = _mm256_mul_pd(v_g5, _mm256_add_pd(_mm256_add_pd(v_3, ux6), uy9));
    const __m256d s6 = _mm256_mul_pd(v_g5, _mm256_sub_pd(_mm256_add_pd(v_neg3, ux6), uy9));
    const __m256d s7 = _mm256_mul_pd(v_g5, _mm256_add_pd(_mm256_add_pd(v_neg3, ux6), uy9));
    const __m256d s8 = _mm256_mul_pd(v_g5, _mm256_sub_pd(_mm256_add_pd(v_3, ux6), uy9));

    _mm256_storeu_pd(d0, _mm256_fmadd_pd(v_om, feq0, _mm256_fmadd_pd(v_om1, f0, s0)));
    _mm256_storeu_pd(d1, _mm256_fmadd_pd(v_om, feq1, _mm256_fmadd_pd(v_om1, f1, s1)));
    _mm256_storeu_pd(d2, _mm256_fmadd_pd(v_om, feq2, _mm256_fmadd_pd(v_om1, f2, s2)));
    _mm256_storeu_pd(d3, _mm256_fmadd_pd(v_om, feq3, _mm256_fmadd_pd(v_om1, f3, s3)));
    _mm256_storeu_pd(d4, _mm256_fmadd_pd(v_om, feq4, _mm256_fmadd_pd(v_om1, f4, s2)));
    _mm256_storeu_pd(d5, _mm256_fmadd_pd(v_om, feq5, _mm256_fmadd_pd(v_om1, f5, s5)));
    _mm256_storeu_pd(d6, _mm256_fmadd_pd(v_om, feq6, _mm256_fmadd_pd(v_om1, f6, s6)));
    _mm256_storeu_pd(d7, _mm256_fmadd_pd(v_om, feq7, _mm256_fmadd_pd(v_om1, f7, s7)));
    _mm256_storeu_pd(d8, _mm256_fmadd_pd(v_om, feq8, _mm256_fmadd_pd(v_om1, f8, s8)));
}
#endif

inline void collide_scalar_1(double f0, double f1, double f2,
                             double f3, double f4, double f5,
                             double f6, double f7, double f8,
                             double omega, double om1, double half_F,
                             double g0, double g1, double g5,
                             double* dst, std::size_t M, std::size_t idx) {
    const double rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8;
    const double inv_rho = 1.0 / rho;
    const double ux = ((f1 - f3) + (f5 - f6 - f7 + f8) + half_F) * inv_rho;
    const double uy = ((f2 - f4) + (f5 + f6 - f7 - f8)) * inv_rho;

    const double ux3 = 3.0 * ux;
    const double uy3 = 3.0 * uy;
    const double ux6 = 6.0 * ux;
    const double uy9 = 9.0 * uy;
    const double u2 = 1.0 - 1.5 * (ux * ux + uy * uy);

    const double w0r = (4.0 / 9.0) * rho;
    const double w1r = (1.0 / 9.0) * rho;
    const double w5r = (1.0 / 36.0) * rho;

    const double e5 = ux + uy;
    const double e6 = -ux + uy;
    const double e7 = -ux - uy;
    const double e8 = ux - uy;

    dst[0 * M + idx] = om1 * f0 + omega * (w0r * u2) + g0 * (-ux3);
    dst[1 * M + idx] = om1 * f1 + omega * (w1r * (u2 + ux3 + 4.5 * ux * ux)) + g1 * (3.0 + ux6);
    dst[2 * M + idx] = om1 * f2 + omega * (w1r * (u2 + uy3 + 4.5 * uy * uy)) + g1 * (-ux3);
    dst[3 * M + idx] = om1 * f3 + omega * (w1r * (u2 - ux3 + 4.5 * ux * ux)) + g1 * (-3.0 + ux6);
    dst[4 * M + idx] = om1 * f4 + omega * (w1r * (u2 - uy3 + 4.5 * uy * uy)) + g1 * (-ux3);
    dst[5 * M + idx] = om1 * f5 + omega * (w5r * (u2 + 3.0 * e5 + 4.5 * e5 * e5)) + g5 * (3.0 + ux6 + uy9);
    dst[6 * M + idx] = om1 * f6 + omega * (w5r * (u2 + 3.0 * e6 + 4.5 * e6 * e6)) + g5 * (-3.0 + ux6 - uy9);
    dst[7 * M + idx] = om1 * f7 + omega * (w5r * (u2 + 3.0 * e7 + 4.5 * e7 * e7)) + g5 * (-3.0 + ux6 + uy9);
    dst[8 * M + idx] = om1 * f8 + omega * (w5r * (u2 + 3.0 * e8 + 4.5 * e8 * e8)) + g5 * (3.0 + ux6 - uy9);
}

} // namespace detail

// High-performance Fused Pull-Stream + AVX2+FMA+OpenMP BGK LBM solver
// Mathematically identical to n_steps of (Collide -> Pull-Stream), using:
//   1. Peeled initial collision (cur -> cur)
//   2. (n_steps - 1) fused single-pass [Pull-Stream + Collide] iterations (1 barrier/step, zero single barrier)
//   3. Final Pull-Stream
inline LBMResult solve_lbm_avx2_omp(const LBMParams& p,
                                    const std::vector<std::uint8_t>& solid,
                                    int n_steps) {
    const std::size_t Nx = p.Nx;
    const std::size_t Ny = p.Ny;
    const std::size_t M = Nx * Ny;
    const double omega = 1.0 / p.tau;
    const double om1 = 1.0 - omega;
    const double half_F = 0.5 * p.F_body;
    const double guo_coeff = (1.0 - 0.5 * omega) * p.F_body;
    const double g0 = (4.0 / 9.0) * guo_coeff;
    const double g1 = (1.0 / 9.0) * guo_coeff;
    const double g5 = (1.0 / 36.0) * guo_coeff;

    std::vector<double> f_a;
    double initial_mass = 0.0;
    initialize_lbm_state(p, solid, default_initial_ux(p), f_a, initial_mass);
    if (n_steps <= 0) {
        return finalize_lbm_result(p, solid, std::move(f_a), initial_mass);
    }
    std::vector<double> f_b(9 * M, 0.0);

    // Precompute per-4-cell block purity (all 4 cells and their 8-neighborhoods are fluid)
    const std::size_t n_blocks = (Nx >= 2) ? ((Nx - 2) / 4) : 0;
    std::vector<std::uint8_t> block_pure(Ny * std::max<std::size_t>(1, n_blocks), 0);
    for (std::size_t y = 0; y < Ny; ++y) {
        const std::size_t ym = (y > 0) ? (y - 1) : (Ny - 1);
        const std::size_t yp = (y + 1 < Ny) ? (y + 1) : 0;
        for (std::size_t b = 0; b < n_blocks; ++b) {
            const std::size_t x0 = 1 + 4 * b;
            bool pure = true;
            for (std::size_t xx = x0 - 1; xx <= x0 + 4 && pure; ++xx) {
                if (solid[ym * Nx + xx] || solid[y * Nx + xx] || solid[yp * Nx + xx]) {
                    pure = false;
                }
            }
            block_pure[y * n_blocks + b] = pure ? 1 : 0;
        }
    }

    double* const ptr_a = f_a.data();
    double* const ptr_b = f_b.data();
    const std::uint8_t* const solid_ptr = solid.data();

#ifdef _OPENMP
    const int max_t = omp_get_max_threads();
    const int n_threads = (M < 4096) ? 1 : ((M <= 16384) ? std::min(2, max_t) : max_t);
#pragma omp parallel num_threads(n_threads) if (n_threads > 1)
#endif
    {
        // 1. Peeled initial collision (in-place on ptr_a)
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (std::size_t y = 0; y < Ny; ++y) {
            const std::size_t row = y * Nx;
            for (std::size_t x = 0; x < Nx; ++x) {
                const std::size_t idx = row + x;
                if (solid_ptr[idx] != 0) {
                    continue;
                }
                detail::collide_scalar_1(
                    ptr_a[0 * M + idx], ptr_a[1 * M + idx], ptr_a[2 * M + idx],
                    ptr_a[3 * M + idx], ptr_a[4 * M + idx], ptr_a[5 * M + idx],
                    ptr_a[6 * M + idx], ptr_a[7 * M + idx], ptr_a[8 * M + idx],
                    omega, om1, half_F, g0, g1, g5, ptr_a, M, idx);
            }
        }

        // 2. (n_steps - 1) fused [Pull-Stream + AVX2+FMA Collide] iterations (1 barrier/step!)
        for (int step = 0; step < n_steps - 1; ++step) {
            const double* const src = (step & 1) ? ptr_b : ptr_a;
            double* const dst = (step & 1) ? ptr_a : ptr_b;

            const double* const s0 = src + 0 * M;
            const double* const s1 = src + 1 * M;
            const double* const s2 = src + 2 * M;
            const double* const s3 = src + 3 * M;
            const double* const s4 = src + 4 * M;
            const double* const s5 = src + 5 * M;
            const double* const s6 = src + 6 * M;
            const double* const s7 = src + 7 * M;
            const double* const s8 = src + 8 * M;

#if defined(__AVX2__) && defined(__FMA__)
            double* const d0 = dst + 0 * M;
            double* const d1 = dst + 1 * M;
            double* const d2 = dst + 2 * M;
            double* const d3 = dst + 3 * M;
            double* const d4 = dst + 4 * M;
            double* const d5 = dst + 5 * M;
            double* const d6 = dst + 6 * M;
            double* const d7 = dst + 7 * M;
            double* const d8 = dst + 8 * M;
#endif

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (std::size_t y = 0; y < Ny; ++y) {
                const std::size_t ym = (y > 0) ? (y - 1) : (Ny - 1);
                const std::size_t yp = (y + 1 < Ny) ? (y + 1) : 0;
                const std::size_t row = y * Nx;
                const std::size_t row_m = ym * Nx;
                const std::size_t row_p = yp * Nx;

                auto handle_cell = [&](std::size_t x) {
                    const std::size_t idx = row + x;
                    if (solid_ptr[idx] != 0) {
                        return;
                    }
                    const std::size_t xm = (x > 0) ? (x - 1) : (Nx - 1);
                    const std::size_t xp = (x + 1 < Nx) ? (x + 1) : 0;

                    const std::size_t i1 = row + xm;
                    const std::size_t i2 = row_m + x;
                    const std::size_t i3 = row + xp;
                    const std::size_t i4 = row_p + x;
                    const std::size_t i5 = row_m + xm;
                    const std::size_t i6 = row_m + xp;
                    const std::size_t i7 = row_p + xp;
                    const std::size_t i8 = row_p + xm;

                    const double f0 = s0[idx];
                    const double f1 = (solid_ptr[i1] == 0) ? s1[i1] : s3[idx];
                    const double f2 = (solid_ptr[i2] == 0) ? s2[i2] : s4[idx];
                    const double f3 = (solid_ptr[i3] == 0) ? s3[i3] : s1[idx];
                    const double f4 = (solid_ptr[i4] == 0) ? s4[i4] : s2[idx];
                    const double f5 = (solid_ptr[i5] == 0) ? s5[i5] : s7[idx];
                    const double f6 = (solid_ptr[i6] == 0) ? s6[i6] : s8[idx];
                    const double f7 = (solid_ptr[i7] == 0) ? s7[i7] : s5[idx];
                    const double f8 = (solid_ptr[i8] == 0) ? s8[i8] : s6[idx];

                    detail::collide_scalar_1(f0, f1, f2, f3, f4, f5, f6, f7, f8,
                                             omega, om1, half_F, g0, g1, g5, dst, M, idx);
                };

                // x = 0 boundary cell (periodic wrap xm = Nx - 1)
                handle_cell(0);

                std::size_t x = 1;
#if defined(__AVX2__) && defined(__FMA__)
                for (std::size_t b = 0; b < n_blocks; ++b, x += 4) {
                    const std::size_t idx = row + x;
                    if (block_pure[y * n_blocks + b]) {
                        // Direct unaligned AVX2 pull-loads + FMA collision + store (zero branches!)
                        const __m256d f0 = _mm256_loadu_pd(s0 + idx);
                        const __m256d f1 = _mm256_loadu_pd(s1 + idx - 1);
                        const __m256d f2 = _mm256_loadu_pd(s2 + row_m + x);
                        const __m256d f3 = _mm256_loadu_pd(s3 + idx + 1);
                        const __m256d f4 = _mm256_loadu_pd(s4 + row_p + x);
                        const __m256d f5 = _mm256_loadu_pd(s5 + row_m + x - 1);
                        const __m256d f6 = _mm256_loadu_pd(s6 + row_m + x + 1);
                        const __m256d f7 = _mm256_loadu_pd(s7 + row_p + x + 1);
                        const __m256d f8 = _mm256_loadu_pd(s8 + row_p + x - 1);

                        detail::collide_avx2_4(f0, f1, f2, f3, f4, f5, f6, f7, f8,
                                               omega, om1, half_F, g0, g1, g5,
                                               d0 + idx, d1 + idx, d2 + idx,
                                               d3 + idx, d4 + idx, d5 + idx,
                                               d6 + idx, d7 + idx, d8 + idx);
                    } else if (!(solid_ptr[idx] && solid_ptr[idx + 1] &&
                                 solid_ptr[idx + 2] && solid_ptr[idx + 3])) {
                        // Gather 4-cell boundary block into AVX2 registers (solid cells hold rho0 equilibrium)
                        alignas(32) double b0[4], b1[4], b2[4], b3[4], b4[4], b5[4], b6[4], b7[4], b8[4];
                        for (std::size_t k = 0; k < 4; ++k) {
                            const std::size_t xc = x + k;
                            const std::size_t id = row + xc;
                            if (solid_ptr[id] != 0) {
                                b0[k] = 4.0 / 9.0;
                                b1[k] = b2[k] = b3[k] = b4[k] = 1.0 / 9.0;
                                b5[k] = b6[k] = b7[k] = b8[k] = 1.0 / 36.0;
                            } else {
                                const std::size_t i1 = id - 1;
                                const std::size_t i2 = row_m + xc;
                                const std::size_t i3 = id + 1;
                                const std::size_t i4 = row_p + xc;
                                const std::size_t i5 = row_m + xc - 1;
                                const std::size_t i6 = row_m + xc + 1;
                                const std::size_t i7 = row_p + xc + 1;
                                const std::size_t i8 = row_p + xc - 1;
                                b0[k] = s0[id];
                                b1[k] = (solid_ptr[i1] == 0) ? s1[i1] : s3[id];
                                b2[k] = (solid_ptr[i2] == 0) ? s2[i2] : s4[id];
                                b3[k] = (solid_ptr[i3] == 0) ? s3[i3] : s1[id];
                                b4[k] = (solid_ptr[i4] == 0) ? s4[i4] : s2[id];
                                b5[k] = (solid_ptr[i5] == 0) ? s5[i5] : s7[id];
                                b6[k] = (solid_ptr[i6] == 0) ? s6[i6] : s8[id];
                                b7[k] = (solid_ptr[i7] == 0) ? s7[i7] : s5[id];
                                b8[k] = (solid_ptr[i8] == 0) ? s8[i8] : s6[id];
                            }
                        }
                        detail::collide_avx2_4(
                            _mm256_load_pd(b0), _mm256_load_pd(b1), _mm256_load_pd(b2),
                            _mm256_load_pd(b3), _mm256_load_pd(b4), _mm256_load_pd(b5),
                            _mm256_load_pd(b6), _mm256_load_pd(b7), _mm256_load_pd(b8),
                            omega, om1, half_F, g0, g1, g5,
                            d0 + idx, d1 + idx, d2 + idx,
                            d3 + idx, d4 + idx, d5 + idx,
                            d6 + idx, d7 + idx, d8 + idx);
                    }
                }
#endif
                for (; x < Nx; ++x) {
                    handle_cell(x);
                }
            }
        }

        // 3. Final Pull-Stream into final buffer
        const double* const src = ((n_steps - 1) & 1) ? ptr_b : ptr_a;
        double* const dst = ((n_steps - 1) & 1) ? ptr_a : ptr_b;

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (std::size_t y = 0; y < Ny; ++y) {
            const std::size_t ym = (y > 0) ? (y - 1) : (Ny - 1);
            const std::size_t yp = (y + 1 < Ny) ? (y + 1) : 0;
            const std::size_t row = y * Nx;
            const std::size_t row_m = ym * Nx;
            const std::size_t row_p = yp * Nx;

            for (std::size_t x = 0; x < Nx; ++x) {
                const std::size_t idx = row + x;
                if (solid_ptr[idx] != 0) {
                    continue;
                }
                const std::size_t xm = (x > 0) ? (x - 1) : (Nx - 1);
                const std::size_t xp = (x + 1 < Nx) ? (x + 1) : 0;

                const std::size_t i1 = row + xm;
                const std::size_t i2 = row_m + x;
                const std::size_t i3 = row + xp;
                const std::size_t i4 = row_p + x;
                const std::size_t i5 = row_m + xm;
                const std::size_t i6 = row_m + xp;
                const std::size_t i7 = row_p + xp;
                const std::size_t i8 = row_p + xm;

                dst[0 * M + idx] = src[0 * M + idx];
                dst[1 * M + idx] = (solid_ptr[i1] == 0) ? src[1 * M + i1] : src[3 * M + idx];
                dst[2 * M + idx] = (solid_ptr[i2] == 0) ? src[2 * M + i2] : src[4 * M + idx];
                dst[3 * M + idx] = (solid_ptr[i3] == 0) ? src[3 * M + i3] : src[1 * M + idx];
                dst[4 * M + idx] = (solid_ptr[i4] == 0) ? src[4 * M + i4] : src[2 * M + idx];
                dst[5 * M + idx] = (solid_ptr[i5] == 0) ? src[5 * M + i5] : src[7 * M + idx];
                dst[6 * M + idx] = (solid_ptr[i6] == 0) ? src[6 * M + i6] : src[8 * M + idx];
                dst[7 * M + idx] = (solid_ptr[i7] == 0) ? src[7 * M + i7] : src[5 * M + idx];
                dst[8 * M + idx] = (solid_ptr[i8] == 0) ? src[8 * M + i8] : src[6 * M + idx];
            }
        }
    }

    // Final result sits in ptr_b when n_steps is odd, ptr_a when n_steps is even
    if (n_steps & 1) {
        return finalize_lbm_result(p, solid, std::move(f_b), initial_mass);
    }
    return finalize_lbm_result(p, solid, std::move(f_a), initial_mass);
}

} // namespace northstar::mat::v15
