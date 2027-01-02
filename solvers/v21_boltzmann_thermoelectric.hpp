#pragma once

#include "../oracle/mat_v9_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v21 {

using oracle_v9::BTEPointResult;
using oracle_v9::BTEThermoelectricParams;
using oracle_v9::kBoltzmann_eV_K;
using oracle_v9::kElemCharge;

// Composite 8-point Gauss-Legendre evaluator for Onsager integrals L_0, L_1, L_2.
// Splits integration at exact band edges (E_v = -E_g, E_c = 0) so each integrand is C^inf.
inline BTEPointResult solve_bte_point(const BTEThermoelectricParams& p,
                                      std::size_t n_panels = 32) {
    static constexpr double kGL8Nodes[4] = {
        0.1834346424956498049394761,
        0.5255324099163289858177390,
        0.7966664774136267395915539,
        0.9602898564975362316835609
    };
    static constexpr double kGL8Weights[4] = {
        0.3626837833783619829651504,
        0.3137066458778872873379622,
        0.2223810344533744705443560,
        0.1012285362903762591525314
    };

    const double kT = kBoltzmann_eV_K * p.T_K;
    const double inv_2kT = 1.0 / (2.0 * kT);
    const double inv_4kT = 1.0 / (4.0 * kT);
    const double W = 40.0 * kT;
    const double E_lo = p.mu_eV - W;
    const double E_hi = p.mu_eV + W;

    auto integrate_gl8 = [&](double a, double b, bool is_conduction,
                             double& I0, double& I1, double& I2) {
        if (b <= a) return;
        const double h = (b - a) / static_cast<double>(n_panels);
        const double half = 0.5 * h;
        double s0 = 0.0, s1 = 0.0, s2 = 0.0;
        for (std::size_t m = 0; m < n_panels; ++m) {
            const double mid = a + (static_cast<double>(m) + 0.5) * h;
            for (int q = 0; q < 4; ++q) {
                const double dx = half * kGL8Nodes[q];
                const double w = half * kGL8Weights[q];
                for (int sgn : {-1, +1}) {
                    const double E = mid + static_cast<double>(sgn) * dx;
                    const double sig = is_conduction ? (p.sigma_c0 * std::max(0.0, E))
                                                     : (p.sigma_v0 * std::max(0.0, -p.E_g_eV - E));
                    if (sig == 0.0) continue;
                    const double dE = E - p.mu_eV;
                    const double x = dE * inv_2kT;
                    if (std::abs(x) > 30.0) continue;
                    const double ch = std::cosh(x);
                    const double w_val = w * sig * (inv_4kT / (ch * ch));
                    s0 += w_val;
                    s1 += w_val * dE;
                    s2 += w_val * dE * dE;
                }
            }
        }
        I0 += s0;
        I1 += s1;
        I2 += s2;
    };

    double I0 = 0.0, I1 = 0.0, I2 = 0.0;
    // Valence band: E <= -E_g
    integrate_gl8(E_lo, std::min(-p.E_g_eV, E_hi), false, I0, I1, I2);
    // Conduction band: E >= 0
    integrate_gl8(std::max(0.0, E_lo), E_hi, true, I0, I1, I2);

    BTEPointResult r{};
    r.mu_eV = p.mu_eV;
    r.T_K = p.T_K;
    r.L0 = I0 / (kElemCharge * kElemCharge);
    r.L1 = I1 / kElemCharge;
    r.L2 = I2;

    r.sigma_S_m = (kElemCharge * kElemCharge) * r.L0;
    if (r.L0 > 0.0) {
        r.seebeck_V_K = -(1.0 / (kElemCharge * p.T_K)) * (r.L1 / r.L0);
        r.kappa_e_W_mK = (1.0 / p.T_K) * (r.L2 - (r.L1 * r.L1) / r.L0);
        r.power_factor_W_mK2 = r.seebeck_V_K * r.seebeck_V_K * r.sigma_S_m;
        r.lorenz_W_Ohm_K2 = r.kappa_e_W_mK / (r.sigma_S_m * p.T_K);
        r.ZT = (r.power_factor_W_mK2 * p.T_K) / (r.kappa_e_W_mK + p.kappa_L_W_mK);
    }
    return r;
}

struct BTEMapGrid {
    std::vector<double> mu_grid;
    std::vector<double> T_grid;
    std::vector<BTEPointResult> points; // row-major: t_idx * n_mu + m_idx
};

inline BTEMapGrid build_map_grid(std::size_t n_mu, std::size_t n_T,
                                 double mu_min = -0.30, double mu_max = 0.50,
                                 double T_min = 300.0, double T_max = 750.0) {
    BTEMapGrid g{};
    g.mu_grid.resize(n_mu);
    g.T_grid.resize(n_T);
    for (std::size_t i = 0; i < n_mu; ++i) {
        const double frac = (n_mu > 1) ? static_cast<double>(i) / static_cast<double>(n_mu - 1) : 0.0;
        g.mu_grid[i] = mu_min + frac * (mu_max - mu_min);
    }
    for (std::size_t j = 0; j < n_T; ++j) {
        const double frac = (n_T > 1) ? static_cast<double>(j) / static_cast<double>(n_T - 1) : 0.0;
        g.T_grid[j] = T_min + frac * (T_max - T_min);
    }
    g.points.resize(n_mu * n_T);
    return g;
}

inline BTEMapGrid solve_bte_map_scalar(const BTEThermoelectricParams& base_p,
                                       std::size_t n_mu = 256,
                                       std::size_t n_T = 16,
                                       std::size_t n_panels = 32) {
    BTEMapGrid g = build_map_grid(n_mu, n_T);
    for (std::size_t jt = 0; jt < n_T; ++jt) {
        for (std::size_t im = 0; im < n_mu; ++im) {
            BTEThermoelectricParams p = base_p;
            p.T_K = g.T_grid[jt];
            p.mu_eV = g.mu_grid[im];
            g.points[jt * n_mu + im] = solve_bte_point(p, n_panels);
        }
    }
    return g;
}

inline BTEMapGrid solve_bte_map_omp(const BTEThermoelectricParams& base_p,
                                    std::size_t n_mu = 256,
                                    std::size_t n_T = 16,
                                    std::size_t n_panels = 32) {
    BTEMapGrid g = build_map_grid(n_mu, n_T);
    const std::size_t total = n_mu * n_T;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (std::size_t idx = 0; idx < total; ++idx) {
        const std::size_t jt = idx / n_mu;
        const std::size_t im = idx % n_mu;
        BTEThermoelectricParams p = base_p;
        p.T_K = g.T_grid[jt];
        p.mu_eV = g.mu_grid[im];
        g.points[idx] = solve_bte_point(p, n_panels);
    }
    return g;
}

inline std::vector<BTEPointResult> solve_bte_isotherm(const BTEThermoelectricParams& base_p,
                                                      double T_K,
                                                      std::size_t n_mu = 161,
                                                      double mu_min = -0.30,
                                                      double mu_max = 0.50) {
    std::vector<BTEPointResult> out(n_mu);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (std::size_t i = 0; i < n_mu; ++i) {
        const double frac = (n_mu > 1) ? static_cast<double>(i) / static_cast<double>(n_mu - 1) : 0.0;
        BTEThermoelectricParams p = base_p;
        p.T_K = T_K;
        p.mu_eV = mu_min + frac * (mu_max - mu_min);
        out[i] = solve_bte_point(p, 32);
    }
    return out;
}

} // namespace northstar::mat::v21
