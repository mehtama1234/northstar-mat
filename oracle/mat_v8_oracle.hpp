#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace northstar::mat::oracle_v8 {

inline constexpr double kPi = 3.1415926535897932384626433832795;
inline constexpr double kFaraday = 96485.33212;      // C / mol
inline constexpr double kGasConst = 8.314462618;     // J / (mol * K)
inline constexpr double kElemCharge = 1.602176634e-19; // C
inline constexpr double kEps0 = 8.8541878128e-12;    // F / m

// ============================================================================
// PART A: v19 Solid-State Li-Ion Spherical-Diffusion + Butler-Volmer Oracle
// ============================================================================

struct DFNCellParams {
    std::size_t N_r = 64;             // spherical finite-volume shells
    double R_p_m = 5.0e-6;            // active particle radius (5 um)
    double D_s0_m2_s = 6.0e-14;       // solid diffusivity at 298.15 K (m^2/s)
    double Ea_D_J_mol = 35000.0;      // solid diffusion activation energy
    double c_max_mol_m3 = 51765.0;    // NMC811 max Li+ concentration (mol/m^3)
    double theta_init = 0.90;         // initial lithiation / SOC
    double I0_ref_A = 18.0;           // reference exchange current at 298.15 K (A)
    double Ea_k_J_mol = 25000.0;      // Butler-Volmer kinetics activation energy
    double R_ohm_298_Ohm = 0.018;     // ohmic electrolyte+contact resistance at 298.15 K
    double Ea_R_J_mol = 18000.0;      // electrolyte ionic conduction activation energy
    double T_K = 298.15;              // cell temperature (K)
    double Q_nom_Ah = 3.5;            // nominal 1C cell capacity (Ah)
    double cell_mass_kg = 0.048;      // cell mass (kg) for Ragone Wh/kg
    double V_cutoff_V = 3.0;          // lower cutoff voltage (V)
    double target_dod = 0.65;         // target depth of discharge (fraction of Q_nom)
    double C_rate = 1.0;              // discharge C-rate (0.0 => OCV equilibrium)
    std::size_t n_steps = 200;        // Crank-Nicolson time steps

    double D_s() const {
        return D_s0_m2_s * std::exp(-(Ea_D_J_mol / kGasConst) * (1.0 / T_K - 1.0 / 298.15));
    }

    double I0_scale() const {
        return I0_ref_A * std::exp(-(Ea_k_J_mol / kGasConst) * (1.0 / T_K - 1.0 / 298.15));
    }

    double R_ohm() const {
        return R_ohm_298_Ohm * std::exp((Ea_R_J_mol / kGasConst) * (1.0 / T_K - 1.0 / 298.15));
    }

    double particle_volume() const {
        return (4.0 / 3.0) * kPi * R_p_m * R_p_m * R_p_m;
    }

    // Effective Faraday scaling F_eff (C / mol_in_single_particle) such that
    // discharging at 1C (I = Q_nom_Ah) for 3600 s removes c_max * V_p moles.
    double F_eff() const {
        return (Q_nom_Ah * 3600.0) / (c_max_mol_m3 * particle_volume());
    }
};

// Smooth, strictly increasing NMC811 / Li-metal cell OCV curve U_ocv(theta) in Volts.
inline double ocv_nmc811(double theta) {
    return 3.50 + 0.72 * theta + 0.14 * std::tanh(5.0 * (theta - 0.55)) -
           0.06 * std::exp(-14.0 * (theta - 0.05));
}

// Symmetric (alpha_a = alpha_c = 0.5) Butler-Volmer overpotential (V) for discharge current I >= 0.
inline double butler_volmer_eta(const DFNCellParams& p, double I_A, double theta_surf) {
    if (I_A == 0.0) return 0.0;
    const double th = std::clamp(theta_surf, 1.0e-9, 1.0 - 1.0e-9);
    const double I0 = p.I0_scale() * std::sqrt(th * (1.0 - th));
    return (2.0 * kGasConst * p.T_K / kFaraday) * std::asinh(I_A / (2.0 * I0));
}

// Exact spherical shell mass integral: int_0^R 4*pi*r^2 c_s(r) dr
inline double spherical_shell_mass(const DFNCellParams& p, const std::vector<double>& c_s) {
    const std::size_t nr = c_s.size();
    const double dr = p.R_p_m / static_cast<double>(nr);
    double total = 0.0;
    for (std::size_t i = 0; i < nr; ++i) {
        const double r_in = static_cast<double>(i) * dr;
        const double r_out = static_cast<double>(i + 1) * dr;
        const double vol = (4.0 / 3.0) * kPi * (r_out * r_out * r_out - r_in * r_in * r_in);
        total += vol * c_s[i];
    }
    return total;
}

struct DFNDischargeResult {
    double C_rate = 0.0;
    double T_K = 298.15;
    double I_A = 0.0;
    double t_final_s = 0.0;
    double M0_mol = 0.0;
    double M_final_mol = 0.0;
    double max_mass_rel_err = 0.0;
    double V_init_V = 0.0;
    double V_avg_V = 0.0;
    double V_final_V = 0.0;
    double specific_energy_Wh_kg = 0.0;
    double specific_power_W_kg = 0.0;
    double min_c_s = 0.0;
    double max_c_s = 0.0;
    std::vector<double> r_centers_m;
    std::vector<double> c_final_mol_m3;
    std::vector<double> t_grid_s;
    std::vector<double> V_grid_V;
    std::vector<double> theta_surf_grid;
    std::vector<double> mass_mol_grid;
};

struct DFNVerificationReport {
    bool passed = false;
    double final_mass_rel_err = 0.0;
    double max_history_mass_rel_err = 0.0;
    double ocv_err_V = 0.0;
    double max_voltage_model_err_V = 0.0;
    bool bounds_ok = false;
    std::string reason;
};

inline DFNVerificationReport verify_dfn_cell(const DFNCellParams& p,
                                             const DFNDischargeResult& res) {
    DFNVerificationReport rep{};
    if (p.N_r < 8 || p.R_p_m <= 0.0 || p.c_max_mol_m3 <= 0.0 || p.T_K <= 0.0 ||
        p.Q_nom_Ah <= 0.0 || p.cell_mass_kg <= 0.0 || p.C_rate < 0.0) {
        rep.reason = "invalid_params";
        return rep;
    }
    if (res.c_final_mol_m3.size() != p.N_r || res.r_centers_m.size() != p.N_r) {
        rep.reason = "radial_size_mismatch";
        return rep;
    }
    const std::size_t nt = res.t_grid_s.size();
    if (nt < 2 || res.V_grid_V.size() != nt || res.theta_surf_grid.size() != nt ||
        res.mass_mol_grid.size() != nt) {
        rep.reason = "history_size_mismatch";
        return rep;
    }

    auto finite_vec = [](const std::vector<double>& v) {
        for (double x : v) {
            if (!std::isfinite(x)) return false;
        }
        return true;
    };
    if (!std::isfinite(res.I_A) || !std::isfinite(res.t_final_s) || !std::isfinite(res.M0_mol) ||
        !std::isfinite(res.M_final_mol) || !std::isfinite(res.V_avg_V) ||
        !std::isfinite(res.V_init_V) || !std::isfinite(res.V_final_V) ||
        !std::isfinite(res.specific_energy_Wh_kg) || !std::isfinite(res.specific_power_W_kg) ||
        !finite_vec(res.c_final_mol_m3) || !finite_vec(res.r_centers_m) ||
        !finite_vec(res.t_grid_s) || !finite_vec(res.V_grid_V) ||
        !finite_vec(res.theta_surf_grid) || !finite_vec(res.mass_mol_grid)) {
        rep.reason = "non_finite_value";
        return rep;
    }

    const double I_expected = p.C_rate * p.Q_nom_Ah;
    if (std::abs(res.I_A - I_expected) > 1.0e-12 * std::max(1.0, I_expected)) {
        rep.reason = "current_mismatch";
        return rep;
    }

    const double F_eff = p.F_eff();
    const double M0_exact = p.theta_init * p.c_max_mol_m3 * p.particle_volume();
    if (std::abs(res.M0_mol - M0_exact) / M0_exact > 1.0e-12) {
        rep.reason = "initial_mass_mismatch";
        return rep;
    }

    // 1. Concentration bounds 0 < c_s < c_max
    rep.bounds_ok = true;
    for (double c : res.c_final_mol_m3) {
        if (!(c > 0.0 && c < p.c_max_mol_m3)) {
            rep.bounds_ok = false;
            rep.reason = "concentration_out_of_bounds";
            return rep;
        }
    }
    for (double th : res.theta_surf_grid) {
        if (!(th > 0.0 && th < 1.0)) {
            rep.bounds_ok = false;
            rep.reason = "surface_theta_out_of_bounds";
            return rep;
        }
    }

    // 2. Independent spherical finite-volume mass conservation check
    const double M_final_exact = spherical_shell_mass(p, res.c_final_mol_m3);
    const double M_expected_final = M0_exact - (I_expected * res.t_final_s) / F_eff;
    rep.final_mass_rel_err = std::abs(M_final_exact - M_expected_final) / M0_exact;
    if (rep.final_mass_rel_err >= 1.0e-11) {
        rep.reason = "final_mass_conservation_failed";
        return rep;
    }
    if (std::abs(res.M_final_mol - M_final_exact) / M0_exact >= 1.0e-12) {
        rep.reason = "reported_final_mass_mismatch";
        return rep;
    }

    double max_hist_err = 0.0;
    for (std::size_t k = 0; k < nt; ++k) {
        if (k > 0 && res.t_grid_s[k] <= res.t_grid_s[k - 1]) {
            rep.reason = "non_monotonic_time";
            return rep;
        }
        const double M_exp_k = M0_exact - (I_expected * res.t_grid_s[k]) / F_eff;
        const double err_k = std::abs(res.mass_mol_grid[k] - M_exp_k) / M0_exact;
        max_hist_err = std::max(max_hist_err, err_k);
    }
    rep.max_history_mass_rel_err = max_hist_err;
    if (max_hist_err >= 1.0e-11) {
        rep.reason = "history_mass_conservation_failed";
        return rep;
    }

    // 3. Independent Butler-Volmer + OCV + Ohmic voltage check
    const double R_ohm = p.R_ohm();
    const double U0 = ocv_nmc811(p.theta_init);
    double max_v_err = 0.0;
    double max_ocv_err = 0.0;
    double energy_J = 0.0;
    for (std::size_t k = 0; k < nt; ++k) {
        const double th_s = res.theta_surf_grid[k];
        const double V_ref = ocv_nmc811(th_s) - butler_volmer_eta(p, I_expected, th_s) -
                             I_expected * R_ohm;
        max_v_err = std::max(max_v_err, std::abs(res.V_grid_V[k] - V_ref));
        if (p.C_rate == 0.0) {
            max_ocv_err = std::max(max_ocv_err, std::abs(res.V_grid_V[k] - U0));
        }
        if (k > 0) {
            const double dt = res.t_grid_s[k] - res.t_grid_s[k - 1];
            energy_J += 0.5 * (res.V_grid_V[k - 1] + res.V_grid_V[k]) * I_expected * dt;
        }
    }
    rep.max_voltage_model_err_V = max_v_err;
    rep.ocv_err_V = max_ocv_err;

    if (p.C_rate == 0.0 && max_ocv_err >= 1.0e-12) {
        rep.reason = "zero_current_ocv_violation";
        return rep;
    }
    if (max_v_err >= 1.0e-10) {
        rep.reason = "voltage_model_mismatch";
        return rep;
    }

    // Verify Ragone specific energy & power consistency
    if (p.C_rate > 0.0) {
        const double E_Wh_kg_ref = (energy_J / 3600.0) / p.cell_mass_kg;
        const double P_W_kg_ref = (energy_J / res.t_final_s) / p.cell_mass_kg;
        const double V_avg_ref = (energy_J / (I_expected * res.t_final_s));
        if (std::abs(res.specific_energy_Wh_kg - E_Wh_kg_ref) > 1.0e-8 * std::max(1.0, E_Wh_kg_ref) ||
            std::abs(res.specific_power_W_kg - P_W_kg_ref) > 1.0e-8 * std::max(1.0, P_W_kg_ref) ||
            std::abs(res.V_avg_V - V_avg_ref) > 1.0e-9) {
            rep.reason = "ragone_consistency_mismatch";
            return rep;
        }
    }

    rep.passed = true;
    rep.reason = "ok";
    return rep;
}

inline bool verify_dfn_rate_monotonicity(const std::vector<DFNDischargeResult>& suite) {
    if (suite.size() < 2) return false;
    for (std::size_t i = 1; i < suite.size(); ++i) {
        if (!(suite[i].C_rate > suite[i - 1].C_rate)) return false;
        if (!(suite[i].V_avg_V < suite[i - 1].V_avg_V)) return false;
        if (!(suite[i].specific_energy_Wh_kg < suite[i - 1].specific_energy_Wh_kg)) return false;
        if (!(suite[i].specific_power_W_kg > suite[i - 1].specific_power_W_kg)) return false;
    }
    return true;
}

// ============================================================================
// PART B: v20 Kubo-Greenwood Optical Conductivity & Dielectric Sum-Rule Oracle
// ============================================================================

struct KuboOpticalParams {
    double t_eV = 2.7;             // nearest-neighbor hopping (eV)
    double a_cc_A = 1.42;          // C-C bond length (Angstrom)
    double gap_eV = 0.0;           // band gap Delta (0.0 for Graphene, 1.6 for 2D TMD)
    double d_eff_A = 3.35;         // effective 2D layer thickness (Angstrom)
    double sigma_eV = 0.16;        // Gaussian broadening (eV)
    std::size_t nk = 256;          // nk x nk shifted Monkhorst-Pack k-mesh
    std::size_t n_omega = 256;     // photon energy grid points
    double omega_max_eV = 19.0;    // max photon energy (eV)
    double g_spin = 2.0;           // spin degeneracy

    // Unit cell area in Angstrom^2: (3*sqrt(3)/2) * a_cc^2
    double unit_cell_area_A2() const {
        return 1.5 * std::sqrt(3.0) * a_cc_A * a_cc_A;
    }

    // Dimensionless-to-dielectric energy scale alpha_2D = e / (4 * eps0 * d_eff) in eV
    double alpha_2d_eV() const {
        const double d_m = d_eff_A * 1.0e-10;
        return kElemCharge / (4.0 * kEps0 * d_m);
    }

    // Prefactor C_opt = 4 * alpha_2D * g_spin / Omega_c (units: eV / A^2)
    double c_opt() const {
        return 4.0 * alpha_2d_eV() * g_spin / unit_cell_area_A2();
    }
};

struct KuboOpticalResult {
    std::vector<double> omega_eV;
    std::vector<double> sigma_over_sigma0;
    std::vector<double> eps2;
    std::vector<double> eps1;
    double plateau_mean = 0.0;
    double plateau_max_dev = 0.0;
    double f_sum_numeric = 0.0;
    double f_sum_dipole = 0.0;
    double onset_energy_eV = 0.0;
};

struct KuboVerificationReport {
    bool passed = false;
    double plateau_max_err = 0.0;
    double max_kk_err = 0.0;
    double f_sum_rel_err = 0.0;
    double min_eps2 = 0.0;
    double subgap_max_sigma = 0.0;
    std::string reason;
};

// Independent exact microscopic dipole matrix sum for the optical f-sum rule:
// int_0^inf E * eps2(E) dE = pi * C_opt * (1/N_k^2) * sum_k |<c|hbar*v_x|v>|^2 / E_cv(k)
inline double exact_dipole_f_sum(const KuboOpticalParams& p) {
    const double a = p.a_cc_A;
    const double dx1 = a, dy1 = 0.0;
    const double dx2 = -0.5 * a, dy2 = 0.5 * std::sqrt(3.0) * a;
    const double dx3 = -0.5 * a, dy3 = -0.5 * std::sqrt(3.0) * a;

    const double b1x = (2.0 * kPi) / (3.0 * a);
    const double b1y = (2.0 * kPi) / (std::sqrt(3.0) * a);
    const double b2x = b1x;
    const double b2y = -b1y;

    const double m = 0.5 * p.gap_eV;
    const double inv_nk = 1.0 / static_cast<double>(p.nk);
    double sum_w = 0.0;

    for (std::size_t i = 0; i < p.nk; ++i) {
        const double u = (static_cast<double>(i) + 0.5) * inv_nk;
        for (std::size_t j = 0; j < p.nk; ++j) {
            const double v = (static_cast<double>(j) + 0.5) * inv_nk;
            const double kx = u * b1x + v * b2x;
            const double ky = u * b1y + v * b2y;

            const double ph1 = kx * dx1 + ky * dy1;
            const double ph2 = kx * dx2 + ky * dy2;
            const double ph3 = kx * dx3 + ky * dy3;

            const double c1 = std::cos(ph1), s1 = std::sin(ph1);
            const double c2 = std::cos(ph2), s2 = std::sin(ph2);
            const double c3 = std::cos(ph3), s3 = std::sin(ph3);

            const double f_re = c1 + c2 + c3;
            const double f_im = s1 + s2 + s3;
            const double fx_re = -(dx1 * s1 + dx2 * s2 + dx3 * s3);
            const double fx_im = (dx1 * c1 + dx2 * c2 + dx3 * c3);

            const double hx = -p.t_eV * f_re;
            const double hy = p.t_eV * f_im;
            const double E2 = m * m + hx * hx + hy * hy;
            const double E = std::sqrt(E2);
            const double E_cv = 2.0 * E;

            const double vx = -p.t_eV * fx_re;
            const double vy = p.t_eV * fx_im;
            const double hv = hx * vx + hy * vy;
            const double v_inter_sq = (vx * vx + vy * vy) - (hv * hv) / E2;
            sum_w += v_inter_sq / E_cv;
        }
    }
    const double avg_w = sum_w * inv_nk * inv_nk;
    return kPi * p.c_opt() * avg_w;
}

// Independent Kramers-Kronig Hilbert transform from eps2(omega) on a uniform grid [0, omega_max].
// Uses Ohta-Ishida / Maclaurin alternating-point quadrature with exact odd parity eps2(-w) = -eps2(w).
inline std::vector<double> kramers_kronig_eps1(const std::vector<double>& omega,
                                               const std::vector<double>& eps2) {
    const int n = static_cast<int>(omega.size());
    std::vector<double> eps1(static_cast<std::size_t>(n), 1.0);
    if (n < 5) return eps1;
    const double h = omega[1] - omega[0];

    for (int i = 0; i < n; ++i) {
        const double wi = omega[static_cast<std::size_t>(i)];
        double sum = 0.0;
        for (int j = -(n - 1); j <= n - 1; ++j) {
            if (((j - i) & 1) == 0) continue;
            const double wj = static_cast<double>(j) * h;
            const double e2j = (j >= 0) ? eps2[static_cast<std::size_t>(j)]
                                        : -eps2[static_cast<std::size_t>(-j)];
            sum += e2j / (wj - wi);
        }
        eps1[static_cast<std::size_t>(i)] = 1.0 + (2.0 * h / kPi) * sum;
    }
    return eps1;
}

inline KuboVerificationReport verify_kubo_optical(const KuboOpticalParams& p,
                                                  const KuboOpticalResult& res) {
    KuboVerificationReport rep{};
    if (p.nk < 16 || p.n_omega < 32 || p.t_eV <= 0.0 || p.a_cc_A <= 0.0 ||
        p.sigma_eV <= 0.0 || p.omega_max_eV <= 0.0 || p.gap_eV < 0.0) {
        rep.reason = "invalid_params";
        return rep;
    }
    if (res.omega_eV.size() != p.n_omega || res.sigma_over_sigma0.size() != p.n_omega ||
        res.eps2.size() != p.n_omega || res.eps1.size() != p.n_omega) {
        rep.reason = "spectrum_size_mismatch";
        return rep;
    }

    for (std::size_t i = 0; i < p.n_omega; ++i) {
        if (!std::isfinite(res.omega_eV[i]) || !std::isfinite(res.sigma_over_sigma0[i]) ||
            !std::isfinite(res.eps2[i]) || !std::isfinite(res.eps1[i])) {
            rep.reason = "non_finite_spectrum";
            return rep;
        }
    }

    // 1. Check uniform frequency grid & non-negativity of eps2(omega) and sigma(omega)
    const double dw = p.omega_max_eV / static_cast<double>(p.n_omega - 1);
    double min_e2 = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < p.n_omega; ++i) {
        const double w_exp = static_cast<double>(i) * dw;
        if (std::abs(res.omega_eV[i] - w_exp) > 1.0e-12 * std::max(1.0, w_exp)) {
            rep.reason = "omega_grid_mismatch";
            return rep;
        }
        min_e2 = std::min(min_e2, res.eps2[i]);
        if (res.eps2[i] < -1.0e-15 || res.sigma_over_sigma0[i] < -1.0e-15) {
            rep.min_eps2 = min_e2;
            rep.reason = "negative_eps2";
            return rep;
        }
    }
    rep.min_eps2 = min_e2;

    // 2. Exact Kramers-Kronig Hilbert-transform consistency (< 1e-6)
    const std::vector<double> eps1_kk = kramers_kronig_eps1(res.omega_eV, res.eps2);
    double max_kk = 0.0;
    for (std::size_t i = 0; i + 2 < p.n_omega; ++i) {
        max_kk = std::max(max_kk, std::abs(res.eps1[i] - eps1_kk[i]));
    }
    rep.max_kk_err = max_kk;
    if (max_kk >= 1.0e-6) {
        rep.reason = "kramers_kronig_violation";
        return rep;
    }

    // 3. Exact optical f-sum rule (< 1e-10 vs direct dipole matrix sum)
    double f_num = 0.0;
    for (std::size_t i = 0; i < p.n_omega; ++i) {
        const double wt = (i == 0 || i + 1 == p.n_omega) ? 0.5 : 1.0;
        f_num += wt * res.omega_eV[i] * res.eps2[i];
    }
    f_num *= dw;
    const double f_ref = exact_dipole_f_sum(p);
    rep.f_sum_rel_err = std::abs(f_num - f_ref) / std::max(1.0e-30, f_ref);
    if (rep.f_sum_rel_err >= 1.0e-10) {
        rep.reason = "f_sum_rule_violation";
        return rep;
    }

    // 4. Material-specific universal physics checks
    if (p.gap_eV == 0.0) {
        // Graphene universal optical conductivity plateau sigma(omega)/sigma0 ~ 1.0 in [0.5, 1.0] eV
        double max_dev = 0.0;
        int count = 0;
        for (std::size_t i = 0; i < p.n_omega; ++i) {
            if (res.omega_eV[i] >= 0.5 && res.omega_eV[i] <= 1.0) {
                max_dev = std::max(max_dev, std::abs(res.sigma_over_sigma0[i] - 1.0));
                ++count;
            }
        }
        rep.plateau_max_err = max_dev;
        if (count == 0 || max_dev >= 2.0e-2) {
            rep.reason = "graphene_universal_plateau_failed";
            return rep;
        }
    } else if (p.gap_eV >= 0.8) {
        // Gapped 2D Dirac/TMD semiconductor: sub-gap transparency and onset at hbar*omega = Delta
        double max_sub = 0.0;
        double onset_w = -1.0;
        for (std::size_t i = 0; i < p.n_omega; ++i) {
            if (res.omega_eV[i] <= p.gap_eV - 5.0 * p.sigma_eV) {
                max_sub = std::max(max_sub, res.sigma_over_sigma0[i]);
            }
            if (onset_w < 0.0 && res.sigma_over_sigma0[i] >= 0.25) {
                onset_w = res.omega_eV[i];
            }
        }
        rep.subgap_max_sigma = max_sub;
        if (max_sub >= 1.0e-3) {
            rep.reason = "subgap_absorption_leak";
            return rep;
        }
        if (onset_w < 0.0 || std::abs(onset_w - p.gap_eV) > 2.5 * p.sigma_eV) {
            rep.reason = "optical_gap_onset_mismatch";
            return rep;
        }
    }

    rep.passed = true;
    rep.reason = "ok";
    return rep;
}

} // namespace northstar::mat::oracle_v8
