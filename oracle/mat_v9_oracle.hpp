#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace northstar::mat::oracle_v9 {

inline constexpr double kPi = 3.1415926535897932384626433832795;
inline constexpr double kElemCharge = 1.602176634e-19;     // C (and J / eV)
inline constexpr double kBoltzmann_J_K = 1.380649e-23;     // J / K
inline constexpr double kBoltzmann_eV_K = kBoltzmann_J_K / kElemCharge; // eV / K
// Exact Wiedemann-Franz Lorenz number L0 = (pi^2 / 3) * (k_B / e)^2 = 2.44300455e-8 W*Ohm/K^2
inline constexpr double kLorenz_WF =
    (kPi * kPi / 3.0) * (kBoltzmann_J_K / kElemCharge) * (kBoltzmann_J_K / kElemCharge);

// ============================================================================
// PART A: v21 Semi-Classical Boltzmann Transport Thermoelectric Oracle
// ============================================================================

struct BTEThermoelectricParams {
    double E_g_eV = 0.15;             // Bi2Te3-class narrow band gap (eV), E_c = 0, E_v = -E_g
    double sigma_c0 = 1.8e7;          // Conduction band transport prefactor S / (m * eV)
    double sigma_v0 = 1.35e7;         // Valence band transport prefactor S / (m * eV)
    double kappa_L_W_mK = 1.2;        // Lattice thermal conductivity W / (m * K)
    double mu_eV = 0.02;              // Chemical potential (eV)
    double T_K = 300.0;               // Temperature (K)
};

struct BTEPointResult {
    double mu_eV = 0.0;
    double T_K = 300.0;
    double L0 = 0.0;                  // Onsager L_0 in 1 / (J * m * s)
    double L1 = 0.0;                  // Onsager L_1 in 1 / (m * s)
    double L2 = 0.0;                  // Onsager L_2 in J / (m * s)
    double sigma_S_m = 0.0;           // Electrical conductivity S / m
    double seebeck_V_K = 0.0;         // Seebeck coefficient V / K
    double kappa_e_W_mK = 0.0;        // Electronic thermal conductivity W / (m * K)
    double power_factor_W_mK2 = 0.0;  // S^2 * sigma in W / (m * K^2)
    double lorenz_W_Ohm_K2 = 0.0;     // L = kappa_e / (sigma * T)
    double ZT = 0.0;                  // Dimensionless thermoelectric figure of merit
};

struct BTEVerificationReport {
    bool passed = false;
    double L0_rel_err = 0.0;
    double L1_rel_err = 0.0;
    double L2_rel_err = 0.0;
    double sigma_rel_err = 0.0;
    double seebeck_rel_err = 0.0;
    double kappa_e_rel_err = 0.0;
    double ZT_rel_err = 0.0;
    double wf_lorenz_rel_err = 0.0;
    std::string reason;
};

// Two-band parabolic acoustic-phonon transport distribution Sigma_cond(E) in S/m:
// Conduction band: E > 0, Valence band: E < -E_g.
inline double transport_distribution_S_m(const BTEThermoelectricParams& p, double E_eV) {
    if (E_eV > 0.0) {
        return p.sigma_c0 * E_eV;
    }
    if (E_eV < -p.E_g_eV) {
        return p.sigma_v0 * (-p.E_g_eV - E_eV);
    }
    return 0.0;
}

// -df/dE in units of 1/eV, evaluated stably without overflow.
inline double neg_df_dE_per_eV(double E_eV, double mu_eV, double T_K) {
    const double kT = kBoltzmann_eV_K * T_K;
    const double x = (E_eV - mu_eV) / (2.0 * kT);
    if (std::abs(x) > 30.0) {
        return 0.0;
    }
    const double ch = std::cosh(x);
    return 1.0 / (4.0 * kT * ch * ch);
}

// Independent 16-point Gauss-Legendre reference quadrature on [a, b] split into n_panels.
inline BTEPointResult reference_bte_point(const BTEThermoelectricParams& p) {
    // 16-point Gauss-Legendre nodes & weights on [-1, 1] (symmetric positive halves)
    static constexpr std::array<double, 8> kNodes = {
        0.0950125098376374401853193,
        0.2816035507792589132304605,
        0.4580167776572273863424194,
        0.6178762444026437484466718,
        0.7554044083550030338951012,
        0.8656312023878317438804679,
        0.9445750230732325760779884,
        0.9894009349916499325961542
    };
    static constexpr std::array<double, 8> kWeights = {
        0.1894506104550684962853967,
        0.1826034150449235888667637,
        0.1691565193950025381893121,
        0.1495959888165767320815017,
        0.1246289712555338720524763,
        0.0951585116824927848099251,
        0.0622535239386478928628438,
        0.0271524594117540948517806
    };

    const double kT = kBoltzmann_eV_K * p.T_K;
    const double W = 40.0 * kT;
    const double E_lo = p.mu_eV - W;
    const double E_hi = p.mu_eV + W;

    // Integrate I_n = int Sigma_cond(E) * (E - mu)^n * (-df/dE) dE in eV^n * S/m
    auto integrate_interval = [&](double a, double b, double& I0, double& I1, double& I2) {
        if (b <= a) return;
        const int n_panels = 16;
        const double h = (b - a) / static_cast<double>(n_panels);
        for (int m = 0; m < n_panels; ++m) {
            const double x0 = a + static_cast<double>(m) * h;
            const double mid = x0 + 0.5 * h;
            const double half = 0.5 * h;
            for (std::size_t q = 0; q < 8; ++q) {
                const double dx = half * kNodes[q];
                const double w = half * kWeights[q];
                for (int sgn : {-1, +1}) {
                    const double E = mid + static_cast<double>(sgn) * dx;
                    const double sig = transport_distribution_S_m(p, E);
                    if (sig == 0.0) continue;
                    const double w_df = w * sig * neg_df_dE_per_eV(E, p.mu_eV, p.T_K);
                    const double dE = E - p.mu_eV;
                    I0 += w_df;
                    I1 += w_df * dE;
                    I2 += w_df * dE * dE;
                }
            }
        }
    };

    double I0 = 0.0, I1 = 0.0, I2 = 0.0;
    // Valence band: E <= -E_g
    integrate_interval(E_lo, std::min(-p.E_g_eV, E_hi), I0, I1, I2);
    // Conduction band: E >= 0
    integrate_interval(std::max(0.0, E_lo), E_hi, I0, I1, I2);

    BTEPointResult r{};
    r.mu_eV = p.mu_eV;
    r.T_K = p.T_K;
    // Convert conductivity-scaled integrals to exact SI Onsager L_n:
    // Sigma_cond(E) = e^2 * Xi(E), and (E_J - mu_J)^n = e^n * (E_eV - mu_eV)^n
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

inline BTEVerificationReport verify_bte_point(const BTEThermoelectricParams& p,
                                              const BTEPointResult& res,
                                              bool check_wf_degenerate = false) {
    BTEVerificationReport rep{};
    if (!std::isfinite(p.E_g_eV) || p.E_g_eV < 0.0 ||
        !std::isfinite(p.sigma_c0) || p.sigma_c0 <= 0.0 ||
        !std::isfinite(p.sigma_v0) || p.sigma_v0 < 0.0 ||
        !std::isfinite(p.kappa_L_W_mK) || p.kappa_L_W_mK <= 0.0 ||
        !std::isfinite(p.mu_eV) || !std::isfinite(p.T_K) || p.T_K <= 0.0) {
        rep.reason = "invalid_params";
        return rep;
    }

    if (!std::isfinite(res.L0) || !std::isfinite(res.L1) || !std::isfinite(res.L2) ||
        !std::isfinite(res.sigma_S_m) || !std::isfinite(res.seebeck_V_K) ||
        !std::isfinite(res.kappa_e_W_mK) || !std::isfinite(res.power_factor_W_mK2) ||
        !std::isfinite(res.lorenz_W_Ohm_K2) || !std::isfinite(res.ZT)) {
        rep.reason = "non_finite_value";
        return rep;
    }

    if (res.sigma_S_m <= 0.0 || res.L0 <= 0.0) {
        rep.reason = "non_positive_sigma";
        return rep;
    }
    if (res.kappa_e_W_mK <= 0.0) {
        rep.reason = "non_positive_kappa_e";
        return rep;
    }
    if (res.ZT < 0.0) {
        rep.reason = "negative_ZT";
        return rep;
    }

    // 1. Exact internal Onsager identities on reported L0, L1, L2
    const double sigma_id = (kElemCharge * kElemCharge) * res.L0;
    const double S_id = -(1.0 / (kElemCharge * p.T_K)) * (res.L1 / res.L0);
    const double ke_id = (1.0 / p.T_K) * (res.L2 - (res.L1 * res.L1) / res.L0);
    const double ZT_id = (S_id * S_id * sigma_id * p.T_K) / (ke_id + p.kappa_L_W_mK);
    const double L_id = ke_id / (sigma_id * p.T_K);

    auto rel_diff = [](double a, double b, double floor_scale) {
        return std::abs(a - b) / std::max(floor_scale, std::abs(b));
    };

    if (rel_diff(res.sigma_S_m, sigma_id, 1.0e-30) >= 1.0e-10) {
        rep.reason = "onsager_sigma_identity_failed";
        return rep;
    }
    if (rel_diff(res.seebeck_V_K, S_id, 1.0e-12) >= 1.0e-10) {
        rep.reason = "onsager_seebeck_identity_failed";
        return rep;
    }
    if (rel_diff(res.kappa_e_W_mK, ke_id, 1.0e-30) >= 1.0e-10) {
        rep.reason = "onsager_kappa_e_identity_failed";
        return rep;
    }
    if (rel_diff(res.ZT, ZT_id, 1.0e-12) >= 1.0e-10) {
        rep.reason = "onsager_ZT_identity_failed";
        return rep;
    }
    if (rel_diff(res.lorenz_W_Ohm_K2, L_id, 1.0e-15) >= 1.0e-10) {
        rep.reason = "onsager_lorenz_identity_failed";
        return rep;
    }

    // 2. Compare against independent 16-point Gauss-Legendre oracle integrals
    const BTEPointResult ref = reference_bte_point(p);
    const double kT_J = kBoltzmann_J_K * p.T_K;
    rep.L0_rel_err = rel_diff(res.L0, ref.L0, 1.0e-30);
    rep.L1_rel_err = rel_diff(res.L1, ref.L1, std::max(1.0e-30, ref.L0 * kT_J));
    rep.L2_rel_err = rel_diff(res.L2, ref.L2, 1.0e-30);
    rep.sigma_rel_err = rel_diff(res.sigma_S_m, ref.sigma_S_m, 1.0e-30);
    rep.seebeck_rel_err = rel_diff(res.seebeck_V_K, ref.seebeck_V_K, 1.0e-10);
    rep.kappa_e_rel_err = rel_diff(res.kappa_e_W_mK, ref.kappa_e_W_mK, 1.0e-30);
    rep.ZT_rel_err = rel_diff(res.ZT, ref.ZT, 1.0e-12);
    rep.wf_lorenz_rel_err = std::abs(res.lorenz_W_Ohm_K2 - kLorenz_WF) / kLorenz_WF;

    if (rep.L0_rel_err >= 1.0e-10 || rep.L1_rel_err >= 1.0e-10 || rep.L2_rel_err >= 1.0e-10) {
        rep.reason = "onsager_integral_mismatch";
        return rep;
    }
    if (rep.sigma_rel_err >= 1.0e-10 || rep.seebeck_rel_err >= 1.0e-10 ||
        rep.kappa_e_rel_err >= 1.0e-10 || rep.ZT_rel_err >= 1.0e-10) {
        rep.reason = "transport_quantity_mismatch";
        return rep;
    }

    // 3. Degenerate metallic Wiedemann-Franz Lorenz limit check
    if (check_wf_degenerate && rep.wf_lorenz_rel_err >= 1.0e-3) {
        rep.reason = "wiedemann_franz_limit_failed";
        return rep;
    }

    rep.passed = true;
    rep.reason = "ok";
    return rep;
}

inline bool verify_bte_sweep_peak_zt(const std::vector<BTEPointResult>& pts,
                                     double min_peak_zt = 1.2) {
    if (pts.empty()) return false;
    double max_zt = -1.0;
    for (const auto& pt : pts) {
        if (!std::isfinite(pt.ZT) || !std::isfinite(pt.sigma_S_m) || !std::isfinite(pt.kappa_e_W_mK)) {
            return false;
        }
        if (pt.sigma_S_m <= 0.0 || pt.kappa_e_W_mK <= 0.0 || pt.ZT < 0.0) {
            return false;
        }
        max_zt = std::max(max_zt, pt.ZT);
    }
    return max_zt > min_peak_zt;
}

// ============================================================================
// PART B: v22 3D Percolation & Random-Resistor-Network (RRN) Electrolyte Oracle
// ============================================================================

struct RRNParams {
    std::size_t Nx = 20;
    std::size_t Ny = 20;
    std::size_t Nz = 20;
    double p_ceramic = 0.45;         // Ceramic volume fraction in [0, 1]
    double sigma_high_mS_cm = 10.0;  // Ceramic LLZO/sulfide conductivity (mS/cm)
    double sigma_low_mS_cm = 0.05;   // Polymer matrix conductivity (mS/cm)
    std::uint64_t seed = 20270102ULL;
    double cg_tol = 1.0e-12;
    std::size_t max_iters = 5000;
};

struct RRNResult {
    double p_ceramic = 0.0;
    double realized_ceramic_frac = 0.0;
    double sigma_eff_mS_cm = 0.0;
    double sigma_series_mS_cm = 0.0;
    double sigma_parallel_mS_cm = 0.0;
    double hs_lower_mS_cm = 0.0;
    double hs_upper_mS_cm = 0.0;
    double I_in = 0.0;
    double I_out = 0.0;
    double current_balance_rel_err = 0.0;
    double kirchhoff_rel_linf = 0.0;
    std::size_t cg_iters = 0;
    // Full 3D nodal voltage field V[x * Ny * Nz + y * Nz + z], size Nx * Ny * Nz
    std::vector<double> V;
};

struct RRNVerificationReport {
    bool passed = false;
    double kirchhoff_rel_linf = 0.0;
    double current_balance_rel_err = 0.0;
    double sigma_eff_rel_err = 0.0;
    double sigma_series_mS_cm = 0.0;
    double sigma_parallel_mS_cm = 0.0;
    double hs_lower_mS_cm = 0.0;
    double hs_upper_mS_cm = 0.0;
    bool wiener_bounds_ok = false;
    bool hs_bounds_ok = false;
    std::string reason;
};

inline std::uint64_t splitmix64(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline double u01_from_hash(std::uint64_t seed, std::size_t idx) {
    const std::uint64_t h = splitmix64(seed ^ (static_cast<std::uint64_t>(idx) * 0x9e3779b97f4a7c15ULL));
    return static_cast<double>(h >> 11) * (1.0 / 9007199254740992.0); // 2^-53
}

// Deterministic 3D voxel conductivity field: sigma_high (ceramic) with prob p_ceramic, else sigma_low.
inline std::vector<double> build_voxel_sigma(const RRNParams& p) {
    const std::size_t total = p.Nx * p.Ny * p.Nz;
    std::vector<double> sig(total, p.sigma_low_mS_cm);
    for (std::size_t idx = 0; idx < total; ++idx) {
        if (u01_from_hash(p.seed, idx) < p.p_ceramic) {
            sig[idx] = p.sigma_high_mS_cm;
        }
    }
    return sig;
}

inline double harmonic_bond(double s1, double s2) {
    return (2.0 * s1 * s2) / (s1 + s2);
}

// 3D Hashin-Shtrikman bounds for isotropic two-phase composite (d = 3)
inline void hashin_shtrikman_3d(double f_high, double s_low, double s_high,
                                double& hs_lower, double& hs_upper) {
    const double f_low = 1.0 - f_high;
    const double ds = s_high - s_low;
    hs_lower = s_low + f_high / (1.0 / ds + f_low / (3.0 * s_low));
    hs_upper = s_high + f_low / (-1.0 / ds + f_high / (3.0 * s_high));
}

inline RRNVerificationReport verify_rrn_3d(const RRNParams& p, const RRNResult& res) {
    RRNVerificationReport rep{};
    if (p.Nx < 4 || p.Ny < 2 || p.Nz < 2 ||
        !std::isfinite(p.p_ceramic) || p.p_ceramic < 0.0 || p.p_ceramic > 1.0 ||
        !std::isfinite(p.sigma_high_mS_cm) || !std::isfinite(p.sigma_low_mS_cm) ||
        p.sigma_low_mS_cm <= 0.0 || p.sigma_high_mS_cm < p.sigma_low_mS_cm) {
        rep.reason = "invalid_params";
        return rep;
    }

    const std::size_t total = p.Nx * p.Ny * p.Nz;
    if (res.V.size() != total) {
        rep.reason = "voltage_size_mismatch";
        return rep;
    }

    if (!std::isfinite(res.sigma_eff_mS_cm) || !std::isfinite(res.I_in) ||
        !std::isfinite(res.I_out) || !std::isfinite(res.realized_ceramic_frac)) {
        rep.reason = "non_finite_summary";
        return rep;
    }
    for (double v : res.V) {
        if (!std::isfinite(v)) {
            rep.reason = "non_finite_voltage";
            return rep;
        }
    }

    const std::size_t ny = p.Ny;
    const std::size_t nz = p.Nz;
    const std::size_t plane = ny * nz;
    auto at = [&](std::size_t x, std::size_t y, std::size_t z) -> std::size_t {
        return x * plane + y * nz + z;
    };

    // Check Dirichlet boundary conditions V(x=0) = 1.0, V(x=Nx-1) = 0.0
    for (std::size_t y = 0; y < ny; ++y) {
        for (std::size_t z = 0; z < nz; ++z) {
            if (std::abs(res.V[at(0, y, z)] - 1.0) > 1.0e-12 ||
                std::abs(res.V[at(p.Nx - 1, y, z)] - 0.0) > 1.0e-12) {
                rep.reason = "dirichlet_bc_violation";
                return rep;
            }
        }
    }

    const std::vector<double> sig = build_voxel_sigma(p);

    // Independent exact Kirchhoff nodal current conservation ||A V - b||_inf / ||b||_inf
    double max_res = 0.0;
    double max_b = 0.0;
    for (std::size_t x = 1; x + 1 < p.Nx; ++x) {
        for (std::size_t y = 0; y < ny; ++y) {
            for (std::size_t z = 0; z < nz; ++z) {
                const std::size_t idx = at(x, y, z);
                const double s0 = sig[idx];
                const double v0 = res.V[idx];
                double net_current = 0.0;

                const double g_xm = harmonic_bond(s0, sig[at(x - 1, y, z)]);
                const double g_xp = harmonic_bond(s0, sig[at(x + 1, y, z)]);
                net_current += g_xm * (v0 - res.V[at(x - 1, y, z)]);
                net_current += g_xp * (v0 - res.V[at(x + 1, y, z)]);

                if (x == 1) {
                    max_b = std::max(max_b, g_xm * 1.0);
                }

                if (y > 0) {
                    const double g_ym = harmonic_bond(s0, sig[at(x, y - 1, z)]);
                    net_current += g_ym * (v0 - res.V[at(x, y - 1, z)]);
                }
                if (y + 1 < ny) {
                    const double g_yp = harmonic_bond(s0, sig[at(x, y + 1, z)]);
                    net_current += g_yp * (v0 - res.V[at(x, y + 1, z)]);
                }
                if (z > 0) {
                    const double g_zm = harmonic_bond(s0, sig[at(x, y, z - 1)]);
                    net_current += g_zm * (v0 - res.V[at(x, y, z - 1)]);
                }
                if (z + 1 < nz) {
                    const double g_zp = harmonic_bond(s0, sig[at(x, y, z + 1)]);
                    net_current += g_zp * (v0 - res.V[at(x, y, z + 1)]);
                }

                max_res = std::max(max_res, std::abs(net_current));
            }
        }
    }

    rep.kirchhoff_rel_linf = max_res / std::max(1.0e-30, max_b);
    if (rep.kirchhoff_rel_linf >= 1.0e-10) {
        rep.reason = "kirchhoff_conservation_failed";
        return rep;
    }

    // Independent inflow vs outflow current balance
    double I_in = 0.0;
    double I_out = 0.0;
    for (std::size_t y = 0; y < ny; ++y) {
        for (std::size_t z = 0; z < nz; ++z) {
            const double g_in = harmonic_bond(sig[at(0, y, z)], sig[at(1, y, z)]);
            I_in += g_in * (res.V[at(0, y, z)] - res.V[at(1, y, z)]);

            const double g_out = harmonic_bond(sig[at(p.Nx - 2, y, z)], sig[at(p.Nx - 1, y, z)]);
            I_out += g_out * (res.V[at(p.Nx - 2, y, z)] - res.V[at(p.Nx - 1, y, z)]);
        }
    }

    if (I_in <= 0.0 || I_out <= 0.0) {
        rep.reason = "non_positive_current";
        return rep;
    }
    rep.current_balance_rel_err = std::abs(I_in - I_out) / I_in;
    if (rep.current_balance_rel_err >= 1.0e-10) {
        rep.reason = "inflow_outflow_mismatch";
        return rep;
    }

    const double geom_factor = static_cast<double>(p.Nx - 1) / static_cast<double>(ny * nz);
    const double sigma_eff_ref = 0.5 * (I_in + I_out) * geom_factor;
    rep.sigma_eff_rel_err = std::abs(res.sigma_eff_mS_cm - sigma_eff_ref) / sigma_eff_ref;
    if (rep.sigma_eff_rel_err >= 1.0e-10) {
        rep.reason = "sigma_eff_mismatch";
        return rep;
    }

    // Exact finite-volume Wiener bounds (half-weight on Dirichlet boundary planes x=0, Nx-1)
    double w_sum = 0.0;
    double w_high = 0.0;
    for (std::size_t x = 0; x < p.Nx; ++x) {
        const double wx = (x == 0 || x + 1 == p.Nx) ? 0.5 : 1.0;
        for (std::size_t y = 0; y < ny; ++y) {
            for (std::size_t z = 0; z < nz; ++z) {
                w_sum += wx;
                if (sig[at(x, y, z)] > 0.5 * (p.sigma_high_mS_cm + p.sigma_low_mS_cm)) {
                    w_high += wx;
                }
            }
        }
    }
    const double f_high = w_high / w_sum;
    const double f_low = 1.0 - f_high;

    rep.sigma_series_mS_cm = 1.0 / (f_high / p.sigma_high_mS_cm + f_low / p.sigma_low_mS_cm);
    rep.sigma_parallel_mS_cm = f_high * p.sigma_high_mS_cm + f_low * p.sigma_low_mS_cm;
    hashin_shtrikman_3d(f_high, p.sigma_low_mS_cm, p.sigma_high_mS_cm, rep.hs_lower_mS_cm, rep.hs_upper_mS_cm);

    const double eps_bnd = 1.0e-12 * rep.sigma_parallel_mS_cm;
    rep.wiener_bounds_ok = (res.sigma_eff_mS_cm >= rep.sigma_series_mS_cm - eps_bnd) &&
                           (res.sigma_eff_mS_cm <= rep.sigma_parallel_mS_cm + eps_bnd);
    rep.hs_bounds_ok = (res.sigma_eff_mS_cm >= rep.hs_lower_mS_cm - eps_bnd) &&
                       (res.sigma_eff_mS_cm <= rep.hs_upper_mS_cm + eps_bnd);

    if (!rep.wiener_bounds_ok) {
        rep.reason = "wiener_bound_violation";
        return rep;
    }

    rep.passed = true;
    rep.reason = "ok";
    return rep;
}

// Verify strict 3D percolation conductivity jump across p_c ~ 0.3116:
// sigma_eff(p=0.60) > 10 * sigma_eff(p=0.15)
inline bool verify_rrn_percolation_jump(double sigma_p15, double sigma_p60, double min_jump = 10.0) {
    if (!std::isfinite(sigma_p15) || !std::isfinite(sigma_p60) || sigma_p15 <= 0.0 || sigma_p60 <= 0.0) {
        return false;
    }
    return sigma_p60 > min_jump * sigma_p15;
}

} // namespace northstar::mat::oracle_v9
