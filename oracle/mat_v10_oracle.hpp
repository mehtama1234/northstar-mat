#ifndef NORTHSTAR_MAT_V10_ORACLE_HPP
#define NORTHSTAR_MAT_V10_ORACLE_HPP

// ============================================================================
// NorthStar-Mat v10.0.0 — FROZEN FP64 PHYSICS ORACLE (SHA-256 LOCKED)
// ----------------------------------------------------------------------------
// Independently verifies:
//   (A) v23 Ferroelectric Landau-Ginzburg-Devonshire (LGD) Hysteresis,
//       2D Domain-Wall Ginzburg Gradient Relaxation & Piezoelectric Coupling:
//       - Free energy equilibrium residual |dF/dP| < 1e-11 (MV/m) & stability
//       - Exact analytical remnant polarization P_r = sqrt(-alpha / beta) (< 1%)
//       - Exact analytical coercive field E_c = (2/(3*sqrt(3)))*|alpha|*sqrt(|alpha|/beta) (< 1%)
//       - Hysteresis loop dissipation area oint E dP > 0
//       - Exact piezoelectric constitutive strain S = s^E T + d E residual < 1e-12
//       - 2D TDGL domain-wall free-energy decrease & analytical width xi = sqrt(2*kappa/|alpha|)
//   (B) v24 Solid-State Electrolyte Nernst-Planck-Poisson Space-Charge Layer (1D & 2D):
//       - Dimensionless discrete Poisson residual ||nabla^2 psi + rho_tilde||_inf < 1e-11
//       - Exact Gouy-Chapman analytical potential profile & Debye length lambda_D (< 1%)
//       - Scharfetter-Gummel zero-flux equilibrium residual < 1e-11 (point-ion limit)
//       - Global electroneutrality / discrete Gauss charge-balance residual < 1e-11
//       - High-field steric Bikerman saturation (c_+ + c_- < c_max = 2*c0/nu)
//       - Scalar vs AVX2+OpenMP equivalence < 1e-12
// ============================================================================

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace northstar::mat::oracle_v10 {

inline constexpr double kEps0_F_m = 8.8541878128e-12;
inline constexpr double kKB_J_K = 1.380649e-23;
inline constexpr double kECharge_C = 1.602176634e-19;
inline constexpr double kPi = 3.141592653589793238462643383279502884;

// ============================================================================
// PART A: v23 Ferroelectric LGD Hysteresis & Piezoelectric Coupling Oracle
// ============================================================================

struct LGDMaterialParams {
    std::string name = "PZT-5H";
    double T_c_K = 638.0;            // Curie temperature [K]
    double T_K = 300.0;              // Operating temperature [K]
    double alpha0_MV_m_C_K = 0.24;   // Curie-Weiss stiffness [MV*m/(C*K)]
    double beta_MV_m5_C3 = 320.0;    // 4th-order Landau coeff [MV*m^5/C^3]
    double d33_pC_N = 593.0;         // Piezoelectric d33 [pC/N == 1e-12 m/V == 1e-6 (MV/m)^-1]
    double s33E_pPa_inv = 20.7;      // Elastic compliance s33^E [1e-12 Pa^-1 == 1e-6 MPa^-1]
    double kappa_MV_nm2_m_C = 160.0; // Ginzburg gradient coeff [MV*nm^2*m/C]
};

inline double lgd_alpha(const LGDMaterialParams& p) {
    return p.alpha0_MV_m_C_K * (p.T_K - p.T_c_K);
}

inline double lgd_free_energy_MJ_m3(double alpha, double beta, double P, double E) {
    const double P2 = P * P;
    return 0.5 * alpha * P2 + 0.25 * beta * P2 * P2 - E * P;
}

inline double lgd_dF_dP(double alpha, double beta, double P, double E) {
    return alpha * P + beta * P * P * P - E;
}

inline double lgd_d2F_dP2(double alpha, double beta, double P) {
    return alpha + 3.0 * beta * P * P;
}

inline double lgd_exact_Pr(const LGDMaterialParams& p) {
    const double alpha = lgd_alpha(p);
    if (alpha >= 0.0 || p.beta_MV_m5_C3 <= 0.0) return 0.0;
    return std::sqrt(-alpha / p.beta_MV_m5_C3);
}

inline double lgd_exact_Ec(const LGDMaterialParams& p) {
    const double alpha = lgd_alpha(p);
    if (alpha >= 0.0 || p.beta_MV_m5_C3 <= 0.0) return 0.0;
    const double abs_a = std::abs(alpha);
    return (2.0 / (3.0 * std::sqrt(3.0))) * abs_a * std::sqrt(abs_a / p.beta_MV_m5_C3);
}

inline double piezo_exact_strain(const LGDMaterialParams& p, double stress_MPa, double E_MV_m) {
    // S = s^E * T + d * E (dimensionless strain)
    return (p.s33E_pPa_inv * 1.0e-6) * stress_MPa + (p.d33_pC_N * 1.0e-6) * E_MV_m;
}

struct LGDHysteresisResult {
    std::vector<double> E_MV_m;
    std::vector<double> P_C_m2;
    std::vector<double> strain;
    double stress_MPa = 0.0;
    double Pr_meas_C_m2 = 0.0;
    double Ec_meas_MV_m = 0.0;
    double loop_area_MJ_m3 = 0.0;
    double max_dF_dP_residual = 0.0;
};

struct LGDHysteresisReport {
    bool passed = false;
    double max_dF_dP_residual = 0.0;
    double min_stability_d2F_dP2 = 0.0;
    double Pr_exact_C_m2 = 0.0;
    double Pr_rel_err = 0.0;
    double Ec_exact_MV_m = 0.0;
    double Ec_rel_err = 0.0;
    double oracle_loop_area_MJ_m3 = 0.0;
    double loop_area_rel_err = 0.0;
    double max_piezo_strain_err = 0.0;
    std::string reason = "ok";
};

inline LGDHysteresisReport verify_lgd_hysteresis(
    const LGDMaterialParams& p,
    const LGDHysteresisResult& res) {
    LGDHysteresisReport rep{};
    const double alpha = lgd_alpha(p);
    if (!std::isfinite(alpha) || alpha >= 0.0 || !std::isfinite(p.beta_MV_m5_C3) || p.beta_MV_m5_C3 <= 0.0) {
        rep.reason = "invalid_ferroelectric_params";
        return rep;
    }
    const std::size_t n = res.E_MV_m.size();
    if (n < 64 || res.P_C_m2.size() != n || res.strain.size() != n) {
        rep.reason = "invalid_loop_sizes";
        return rep;
    }
    if (!std::isfinite(res.stress_MPa) || !std::isfinite(res.Pr_meas_C_m2) ||
        !std::isfinite(res.Ec_meas_MV_m) || !std::isfinite(res.loop_area_MJ_m3)) {
        rep.reason = "non_finite_summary";
        return rep;
    }

    double max_res = 0.0;
    double min_curv = std::numeric_limits<double>::infinity();
    double max_piezo_err = 0.0;

    for (std::size_t i = 0; i < n; ++i) {
        const double E = res.E_MV_m[i];
        const double P = res.P_C_m2[i];
        const double S = res.strain[i];
        if (!std::isfinite(E) || !std::isfinite(P) || !std::isfinite(S)) {
            rep.reason = "non_finite_loop_point";
            return rep;
        }
        const double r = std::abs(lgd_dF_dP(alpha, p.beta_MV_m5_C3, P, E));
        const double curv = lgd_d2F_dP2(alpha, p.beta_MV_m5_C3, P);
        max_res = std::max(max_res, r);
        min_curv = std::min(min_curv, curv);

        const double s_exact = piezo_exact_strain(p, res.stress_MPa, E);
        max_piezo_err = std::max(max_piezo_err, std::abs(S - s_exact));
    }

    // Independent hysteresis dissipation area: W = oint E dP (trapezoidal)
    double area = 0.0;
    for (std::size_t i = 0; i + 1 < n; ++i) {
        area += 0.5 * (res.E_MV_m[i] + res.E_MV_m[i + 1]) * (res.P_C_m2[i + 1] - res.P_C_m2[i]);
    }

    const double pr_exact = lgd_exact_Pr(p);
    const double ec_exact = lgd_exact_Ec(p);
    const double pr_rel = std::abs(res.Pr_meas_C_m2 - pr_exact) / pr_exact;
    const double ec_rel = std::abs(res.Ec_meas_MV_m - ec_exact) / ec_exact;
    const double area_rel = std::abs(res.loop_area_MJ_m3 - area) / std::max(1.0e-12, std::abs(area));

    rep.max_dF_dP_residual = max_res;
    rep.min_stability_d2F_dP2 = min_curv;
    rep.Pr_exact_C_m2 = pr_exact;
    rep.Pr_rel_err = pr_rel;
    rep.Ec_exact_MV_m = ec_exact;
    rep.Ec_rel_err = ec_rel;
    rep.oracle_loop_area_MJ_m3 = area;
    rep.loop_area_rel_err = area_rel;
    rep.max_piezo_strain_err = max_piezo_err;

    if (max_res >= 1.0e-11) {
        rep.reason = "lgd_equilibrium_residual_exceeded";
        return rep;
    }
    if (min_curv <= 0.0) {
        rep.reason = "lgd_unstable_branch_detected";
        return rep;
    }
    if (pr_rel >= 0.01) {
        rep.reason = "remnant_polarization_error_exceeds_1pct";
        return rep;
    }
    if (ec_rel >= 0.01) {
        rep.reason = "coercive_field_error_exceeds_1pct";
        return rep;
    }
    if (area <= 0.0 || res.loop_area_MJ_m3 <= 0.0) {
        rep.reason = "non_positive_hysteresis_dissipation";
        return rep;
    }
    if (area_rel >= 1.0e-6) {
        rep.reason = "hysteresis_area_mismatch";
        return rep;
    }
    if (max_piezo_err >= 1.0e-12) {
        rep.reason = "piezoelectric_strain_residual_exceeded";
        return rep;
    }

    rep.passed = true;
    return rep;
}

struct DomainWall2DParams {
    LGDMaterialParams mat{};
    std::size_t Nx = 64;
    std::size_t Ny = 32;
    double dx_nm = 0.5;
    double dt = 1.0e-4;
    int n_steps = 400;
};

struct DomainWall2DResult {
    std::vector<double> P_initial;
    std::vector<double> P_final;
    double F_initial = 0.0;
    double F_final = 0.0;
    double max_energy_increase = 0.0;
    double wall_width_meas_nm = 0.0;
};

struct DomainWall2DReport {
    bool passed = false;
    double oracle_F_initial = 0.0;
    double oracle_F_final = 0.0;
    double wall_width_exact_nm = 0.0;
    double wall_width_rel_err = 0.0;
    double max_el_residual = 0.0;
    std::string reason = "ok";
};

inline double compute_domain_wall_2d_energy(
    const DomainWall2DParams& p,
    const std::vector<double>& P) {
    const std::size_t Nx = p.Nx;
    const std::size_t Ny = p.Ny;
    const double alpha = lgd_alpha(p.mat);
    const double beta = p.mat.beta_MV_m5_C3;
    const double kappa = p.mat.kappa_MV_nm2_m_C;
    const double inv_dx = 1.0 / p.dx_nm;
    const double cell_area = p.dx_nm * p.dx_nm;

    double F = 0.0;
    for (std::size_t y = 0; y < Ny; ++y) {
        const std::size_t yp = (y + 1) % Ny;
        for (std::size_t x = 0; x < Nx; ++x) {
            const std::size_t xp = (x + 1) % Nx;
            const double val = P[y * Nx + x];
            const double dpx = (P[y * Nx + xp] - val) * inv_dx;
            const double dpy = (P[yp * Nx + x] - val) * inv_dx;
            const double bulk = 0.5 * alpha * val * val + 0.25 * beta * val * val * val * val;
            const double grad = 0.5 * kappa * (dpx * dpx + dpy * dpy);
            F += (bulk + grad) * cell_area;
        }
    }
    return F;
}

inline DomainWall2DReport verify_domain_wall_2d(
    const DomainWall2DParams& p,
    const DomainWall2DResult& res) {
    DomainWall2DReport rep{};
    const std::size_t M = p.Nx * p.Ny;
    if (p.Nx < 16 || p.Ny < 8 || res.P_initial.size() != M || res.P_final.size() != M) {
        rep.reason = "invalid_2d_grid_size";
        return rep;
    }
    for (std::size_t i = 0; i < M; ++i) {
        if (!std::isfinite(res.P_initial[i]) || !std::isfinite(res.P_final[i])) {
            rep.reason = "non_finite_2d_field";
            return rep;
        }
    }

    const double alpha = lgd_alpha(p.mat);
    const double beta = p.mat.beta_MV_m5_C3;
    const double kappa = p.mat.kappa_MV_nm2_m_C;
    if (alpha >= 0.0 || beta <= 0.0 || kappa <= 0.0) {
        rep.reason = "invalid_2d_material_params";
        return rep;
    }

    rep.oracle_F_initial = compute_domain_wall_2d_energy(p, res.P_initial);
    rep.oracle_F_final = compute_domain_wall_2d_energy(p, res.P_final);
    rep.wall_width_exact_nm = std::sqrt(2.0 * kappa / std::abs(alpha));
    rep.wall_width_rel_err =
        std::abs(res.wall_width_meas_nm - rep.wall_width_exact_nm) / rep.wall_width_exact_nm;

    // Euler-Lagrange residual ||alpha*P + beta*P^3 - kappa*laplacian(P)||_inf
    const double inv_dx2 = 1.0 / (p.dx_nm * p.dx_nm);
    double max_el = 0.0;
    for (std::size_t y = 0; y < p.Ny; ++y) {
        const std::size_t ym = (y + p.Ny - 1) % p.Ny;
        const std::size_t yp = (y + 1) % p.Ny;
        for (std::size_t x = 0; x < p.Nx; ++x) {
            const std::size_t xm = (x + p.Nx - 1) % p.Nx;
            const std::size_t xp = (x + 1) % p.Nx;
            const double c = res.P_final[y * p.Nx + x];
            const double lap = (res.P_final[y * p.Nx + xm] + res.P_final[y * p.Nx + xp] +
                                res.P_final[ym * p.Nx + x] + res.P_final[yp * p.Nx + x] -
                                4.0 * c) * inv_dx2;
            const double el = std::abs(alpha * c + beta * c * c * c - kappa * lap);
            max_el = std::max(max_el, el);
        }
    }
    rep.max_el_residual = max_el;

    if (std::abs(res.F_initial - rep.oracle_F_initial) > 1.0e-8 * std::max(1.0, std::abs(rep.oracle_F_initial)) ||
        std::abs(res.F_final - rep.oracle_F_final) > 1.0e-8 * std::max(1.0, std::abs(rep.oracle_F_final))) {
        rep.reason = "2d_free_energy_mismatch";
        return rep;
    }
    if (!(rep.oracle_F_final < rep.oracle_F_initial)) {
        rep.reason = "2d_free_energy_did_not_decrease";
        return rep;
    }
    if (res.max_energy_increase > 1.0e-10) {
        rep.reason = "2d_non_monotonic_tdgl_energy";
        return rep;
    }
    if (rep.wall_width_rel_err >= 0.05) {
        rep.reason = "2d_domain_wall_width_error";
        return rep;
    }

    rep.passed = true;
    return rep;
}

// ============================================================================
// PART B: v24 Solid-State Electrolyte Nernst-Planck-Poisson SCL Oracle
// ============================================================================

struct NPPSCLParams {
    std::string name = "LLZO";
    std::size_t N = 257;
    double eps_r = 60.0;
    double c0_m3 = 1.0e25;
    double T_K = 300.0;
    double phi0_V = 0.08;
    double L_over_lambdaD = 12.0;
    double steric_nu = 0.0; // 0.0 => exact Gouy-Chapman; >0 => Bikerman steric saturation
};

inline double npp_thermal_voltage_V(double T_K) {
    return (kKB_J_K * T_K) / kECharge_C;
}

inline double npp_debye_length_m(double eps_r, double c0_m3, double T_K) {
    const double eps = kEps0_F_m * eps_r;
    return std::sqrt((eps * kKB_J_K * T_K) / (2.0 * kECharge_C * kECharge_C * c0_m3));
}

inline double npp_rho_dimless(double psi, double nu) {
    // Dimensionless Poisson: d^2(psi)/d(xi)^2 + rho_tilde(psi) = 0
    // rho_tilde(psi) = -sinh(psi) / ((1 - nu) + nu * cosh(psi))
    if (nu <= 0.0) {
        return -std::sinh(psi);
    }
    const double denom = (1.0 - nu) + nu * std::cosh(psi);
    return -std::sinh(psi) / denom;
}

inline double npp_gouy_chapman_phi_V(double x_m, double phi0_V, double V_T, double lambda_D_m) {
    const double gamma0 = std::tanh(phi0_V / (4.0 * V_T));
    const double arg = gamma0 * std::exp(-x_m / lambda_D_m);
    return 4.0 * V_T * std::atanh(arg);
}

inline double npp_bernoulli(double u) {
    if (std::abs(u) < 1.0e-4) {
        const double u2 = u * u;
        return 1.0 - 0.5 * u + u2 / 12.0 - (u2 * u2) / 720.0;
    }
    if (u > 500.0) return 0.0;
    if (u < -500.0) return -u;
    return u / std::expm1(u);
}

struct NPPSCLResult {
    std::vector<double> x_nm;
    std::vector<double> phi_V;
    std::vector<double> c_plus_m3;
    std::vector<double> c_minus_m3;
    double lambda_D_nm = 0.0;
    double surface_charge_C_m2 = 0.0;
    double scl_charge_C_m2 = 0.0;
    double poisson_linf_residual = 0.0;
    double charge_balance_residual = 0.0;
    double sg_flux_linf_residual = 0.0;
    int newton_iters = 0;
};

struct NPPSCLReport {
    bool passed = false;
    double oracle_poisson_linf = 0.0;
    double oracle_charge_balance = 0.0;
    double oracle_lambda_D_nm = 0.0;
    double lambda_D_rel_err = 0.0;
    double gouy_chapman_rel_err = 0.0;
    double oracle_sg_flux_linf = 0.0;
    bool steric_bounded_ok = true;
    std::string reason = "ok";
};

inline NPPSCLReport verify_npp_scl_1d(
    const NPPSCLParams& p,
    const NPPSCLResult& res) {
    NPPSCLReport rep{};
    if (p.N < 17 || p.eps_r <= 0.0 || p.c0_m3 <= 0.0 || p.T_K <= 0.0 ||
        p.L_over_lambdaD <= 2.0 || p.steric_nu < 0.0 || p.steric_nu >= 0.95) {
        rep.reason = "invalid_npp_params";
        return rep;
    }
    const std::size_t N = p.N;
    if (res.x_nm.size() != N || res.phi_V.size() != N ||
        res.c_plus_m3.size() != N || res.c_minus_m3.size() != N) {
        rep.reason = "invalid_npp_array_sizes";
        return rep;
    }

    const double V_T = npp_thermal_voltage_V(p.T_K);
    const double lambda_D_m = npp_debye_length_m(p.eps_r, p.c0_m3, p.T_K);
    const double lambda_D_nm = lambda_D_m * 1.0e9;
    rep.oracle_lambda_D_nm = lambda_D_nm;
    rep.lambda_D_rel_err = std::abs(res.lambda_D_nm - lambda_D_nm) / lambda_D_nm;

    if (!std::isfinite(res.lambda_D_nm) || rep.lambda_D_rel_err >= 0.01) {
        rep.reason = "debye_length_mismatch";
        return rep;
    }

    for (std::size_t i = 0; i < N; ++i) {
        if (!std::isfinite(res.x_nm[i]) || !std::isfinite(res.phi_V[i]) ||
            !std::isfinite(res.c_plus_m3[i]) || !std::isfinite(res.c_minus_m3[i])) {
            rep.reason = "non_finite_npp_field";
            return rep;
        }
        if (res.c_plus_m3[i] < 0.0 || res.c_minus_m3[i] < 0.0) {
            rep.reason = "negative_ion_concentration";
            return rep;
        }
    }

    // Boundary conditions: phi(0) = phi0_V, phi(L) = 0.0
    if (std::abs(res.phi_V.front() - p.phi0_V) > 1.0e-12 ||
        std::abs(res.phi_V.back() - 0.0) > 1.0e-12) {
        rep.reason = "boundary_condition_mismatch";
        return rep;
    }

    const double dxi = p.L_over_lambdaD / static_cast<double>(N - 1);
    const double inv_dxi2 = 1.0 / (dxi * dxi);

    // 1. Independent discrete Poisson residual in natural dimensionless scaling
    //    (equivalent to (lambda_D^2 / V_T) * (d^2 phi / dx^2 + rho / eps))
    double max_pois = 0.0;
    double sum_rho_tilde = 0.0;
    double max_conc_err = 0.0;

    for (std::size_t i = 0; i < N; ++i) {
        const double psi = res.phi_V[i] / V_T;
        const double denom = (p.steric_nu > 0.0)
            ? ((1.0 - p.steric_nu) + p.steric_nu * std::cosh(psi))
            : 1.0;
        const double cp_exact = p.c0_m3 * std::exp(-psi) / denom;
        const double cm_exact = p.c0_m3 * std::exp(psi) / denom;
        max_conc_err = std::max(max_conc_err, std::abs(res.c_plus_m3[i] - cp_exact) / std::max(1.0, cp_exact));
        max_conc_err = std::max(max_conc_err, std::abs(res.c_minus_m3[i] - cm_exact) / std::max(1.0, cm_exact));

        if (i > 0 && i + 1 < N) {
            const double psi_m = res.phi_V[i - 1] / V_T;
            const double psi_p = res.phi_V[i + 1] / V_T;
            const double lap = (psi_m - 2.0 * psi + psi_p) * inv_dxi2;
            const double rho_t = npp_rho_dimless(psi, p.steric_nu);
            max_pois = std::max(max_pois, std::abs(lap + rho_t));
            sum_rho_tilde += rho_t;
        }
    }
    rep.oracle_poisson_linf = max_pois;

    // 2. Global electroneutrality / discrete Gauss's law charge balance:
    //    (psi_0 - psi_1)/dxi - (psi_{N-2} - psi_{N-1})/dxi + dxi * sum_{i=1}^{N-2} rho_tilde_i = 0
    const double flux_left = (res.phi_V[0] - res.phi_V[1]) / (V_T * dxi);
    const double flux_right = (res.phi_V[N - 2] - res.phi_V[N - 1]) / (V_T * dxi);
    const double charge_bal = std::abs((flux_left - flux_right) + dxi * sum_rho_tilde);
    rep.oracle_charge_balance = charge_bal;

    if (max_pois >= 1.0e-11) {
        rep.reason = "poisson_residual_exceeded";
        return rep;
    }
    if (charge_bal >= 1.0e-11) {
        rep.reason = "electroneutrality_charge_balance_exceeded";
        return rep;
    }
    if (max_conc_err >= 1.0e-11) {
        rep.reason = "ion_concentration_mismatch";
        return rep;
    }

    // 3. Point-ion Gouy-Chapman exact analytical profile & Scharfetter-Gummel zero-flux check
    if (p.steric_nu == 0.0) {
        double sq_err = 0.0;
        double sq_ref = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            const double x_m = static_cast<double>(i) * dxi * lambda_D_m;
            const double phi_gc = npp_gouy_chapman_phi_V(x_m, p.phi0_V, V_T, lambda_D_m);
            const double diff = res.phi_V[i] - phi_gc;
            sq_err += diff * diff;
            sq_ref += phi_gc * phi_gc;
        }
        rep.gouy_chapman_rel_err = (sq_ref > 0.0) ? std::sqrt(sq_err / sq_ref) : 0.0;

        // Scharfetter-Gummel discrete zero-flux equilibrium check
        double max_sg = 0.0;
        for (std::size_t i = 0; i + 1 < N; ++i) {
            const double dpsi = (res.phi_V[i + 1] - res.phi_V[i]) / V_T;
            const double jp = std::abs(npp_bernoulli(-dpsi) * res.c_plus_m3[i + 1] -
                                       npp_bernoulli(dpsi) * res.c_plus_m3[i]) /
                              std::max(p.c0_m3, std::max(res.c_plus_m3[i], res.c_plus_m3[i + 1]));
            const double jm = std::abs(npp_bernoulli(dpsi) * res.c_minus_m3[i + 1] -
                                       npp_bernoulli(-dpsi) * res.c_minus_m3[i]) /
                              std::max(p.c0_m3, std::max(res.c_minus_m3[i], res.c_minus_m3[i + 1]));
            max_sg = std::max(max_sg, std::max(jp, jm));
        }
        rep.oracle_sg_flux_linf = max_sg;

        if (rep.gouy_chapman_rel_err >= 0.01) {
            rep.reason = "gouy_chapman_profile_error_exceeds_1pct";
            return rep;
        }
        if (max_sg >= 1.0e-11) {
            rep.reason = "scharfetter_gummel_flux_nonzero";
            return rep;
        }
    } else {
        // 4. Bikerman steric saturation verification: c_+ + c_- < c_max = 2*c0 / nu
        const double c_max = (2.0 * p.c0_m3) / p.steric_nu;
        for (std::size_t i = 0; i < N; ++i) {
            if (res.c_plus_m3[i] + res.c_minus_m3[i] >= c_max * (1.0 + 1.0e-12)) {
                rep.steric_bounded_ok = false;
                rep.reason = "steric_saturation_limit_violated";
                return rep;
            }
        }
        if (std::abs(p.phi0_V) > 2.0 * V_T) {
            const double boltz_peak = p.c0_m3 * std::exp(std::abs(p.phi0_V) / V_T);
            const double actual_peak = std::max(res.c_plus_m3[0], res.c_minus_m3[0]);
            if (!(actual_peak < boltz_peak)) {
                rep.steric_bounded_ok = false;
                rep.reason = "steric_suppression_absent";
                return rep;
            }
        }
    }

    rep.passed = true;
    return rep;
}

struct NPPSCL2DParams {
    std::size_t Nx = 65;
    std::size_t Ny = 32;
    double eps_r = 60.0;
    double c0_m3 = 1.0e25;
    double T_K = 300.0;
    double phi0_V = 0.06;
    double modulation = 0.15; // phi(0, y) = phi0 * (1 + modulation * cos(2*pi*y/Ly))
    double Lx_over_lambdaD = 10.0;
    double Ly_over_lambdaD = 6.0;
    double steric_nu = 0.05;
};

struct NPPSCL2DResult {
    std::vector<double> phi_V; // row-major Ny x Nx
    double poisson_linf_residual = 0.0;
    double charge_balance_residual = 0.0;
    int newton_iters = 0;
};

struct NPPSCL2DReport {
    bool passed = false;
    double oracle_poisson_linf = 0.0;
    double oracle_charge_balance = 0.0;
    std::string reason = "ok";
};

inline NPPSCL2DReport verify_npp_scl_2d(
    const NPPSCL2DParams& p,
    const NPPSCL2DResult& res) {
    NPPSCL2DReport rep{};
    const std::size_t Nx = p.Nx;
    const std::size_t Ny = p.Ny;
    if (Nx < 9 || Ny < 8 || res.phi_V.size() != Nx * Ny) {
        rep.reason = "invalid_2d_npp_size";
        return rep;
    }
    for (double v : res.phi_V) {
        if (!std::isfinite(v)) {
            rep.reason = "non_finite_2d_npp";
            return rep;
        }
    }

    const double V_T = npp_thermal_voltage_V(p.T_K);
    const double dx = p.Lx_over_lambdaD / static_cast<double>(Nx - 1);
    const double dy = p.Ly_over_lambdaD / static_cast<double>(Ny);
    const double inv_dx2 = 1.0 / (dx * dx);
    const double inv_dy2 = 1.0 / (dy * dy);

    double max_pois = 0.0;
    double total_flux_x = 0.0;
    double total_rho = 0.0;

    for (std::size_t y = 0; y < Ny; ++y) {
        const double expected_left =
            p.phi0_V * (1.0 + p.modulation * std::cos(2.0 * kPi * static_cast<double>(y) / static_cast<double>(Ny)));
        if (std::abs(res.phi_V[y * Nx + 0] - expected_left) > 1.0e-12 ||
            std::abs(res.phi_V[y * Nx + (Nx - 1)] - 0.0) > 1.0e-12) {
            rep.reason = "2d_npp_bc_mismatch";
            return rep;
        }
        const std::size_t ym = (y + Ny - 1) % Ny;
        const std::size_t yp = (y + 1) % Ny;

        const double flux_l = (res.phi_V[y * Nx + 0] - res.phi_V[y * Nx + 1]) / (V_T * dx);
        const double flux_r = (res.phi_V[y * Nx + (Nx - 2)] - res.phi_V[y * Nx + (Nx - 1)]) / (V_T * dx);
        total_flux_x += (flux_l - flux_r) * dy;

        for (std::size_t x = 1; x + 1 < Nx; ++x) {
            const double psi = res.phi_V[y * Nx + x] / V_T;
            const double lap_x = (res.phi_V[y * Nx + (x - 1)] - 2.0 * res.phi_V[y * Nx + x] +
                                  res.phi_V[y * Nx + (x + 1)]) / V_T * inv_dx2;
            const double lap_y = (res.phi_V[ym * Nx + x] - 2.0 * res.phi_V[y * Nx + x] +
                                  res.phi_V[yp * Nx + x]) / V_T * inv_dy2;
            const double rho_t = npp_rho_dimless(psi, p.steric_nu);
            max_pois = std::max(max_pois, std::abs(lap_x + lap_y + rho_t));
            total_rho += rho_t * dx * dy;
        }
    }

    rep.oracle_poisson_linf = max_pois;
    rep.oracle_charge_balance = std::abs(total_flux_x + total_rho);

    if (max_pois >= 1.0e-11) {
        rep.reason = "2d_poisson_residual_exceeded";
        return rep;
    }
    if (rep.oracle_charge_balance >= 1.0e-11) {
        rep.reason = "2d_charge_balance_exceeded";
        return rep;
    }
    rep.passed = true;
    return rep;
}

inline double verify_scalar_vs_avx2_equiv(
    const std::vector<double>& scalar_vals,
    const std::vector<double>& avx2_vals) {
    if (scalar_vals.size() != avx2_vals.size() || scalar_vals.empty()) {
        return std::numeric_limits<double>::infinity();
    }
    double max_diff = 0.0;
    for (std::size_t i = 0; i < scalar_vals.size(); ++i) {
        if (!std::isfinite(scalar_vals[i]) || !std::isfinite(avx2_vals[i])) {
            return std::numeric_limits<double>::infinity();
        }
        max_diff = std::max(max_diff, std::abs(scalar_vals[i] - avx2_vals[i]));
    }
    return max_diff;
}

} // namespace northstar::mat::oracle_v10

#endif // NORTHSTAR_MAT_V10_ORACLE_HPP
