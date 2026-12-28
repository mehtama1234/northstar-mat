#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace northstar::mat::oracle {

// Physical constants (CODATA 2018 exact / standard atomistic units)
// Length: Angstrom (A), Energy: eV, Mass: atomic mass unit (u), Charge: e, Time: fs
inline constexpr double K_ACC_A2_FS2_PER_EV_U = 9.64853321233100184e-3;
inline constexpr double K_COULOMB_EV_A = 14.39964547842567;
inline constexpr double K_BOLTZMANN_EV_K = 8.617333262e-5;
inline constexpr double K_BOLTZMANN_J_K = 1.380649e-23;
inline constexpr double E_CHARGE_C = 1.602176634e-19;
inline constexpr double G_LI_METAL_GPA = 3.4;          // Lithium metal shear modulus (GPa)
inline constexpr double MONROE_NEWMAN_G_MIN_GPA = 6.8; // 2 * G_Li dendrite suppression floor
inline constexpr double MIN_VOLTAGE_WINDOW_V = 4.3;    // High-voltage cathode stability floor

struct ForceParams {
    double box_L = 20.0;        // Cubic periodic box edge length (Angstrom)
    double rc = 6.5;            // Interaction cutoff radius (Angstrom), must satisfy rc < 0.5 * box_L
    double lj_epsilon = 0.015;  // Lennard-Jones well depth (eV)
    double lj_sigma = 2.65;     // Lennard-Jones collision diameter (Angstrom)
    double kappa = 0.45;        // Yukawa/Wolf electrostatic screening parameter (1/Angstrom)
    double eps_r = 4.0;         // Relative dielectric permittivity
};

struct AtomSystem {
    std::size_t N = 0;
    std::vector<double> x, y, z;
    std::vector<double> vx, vy, vz;
    std::vector<double> q;
    std::vector<double> m;

    void resize(std::size_t n) {
        N = n;
        x.assign(n, 0.0);
        y.assign(n, 0.0);
        z.assign(n, 0.0);
        vx.assign(n, 0.0);
        vy.assign(n, 0.0);
        vz.assign(n, 0.0);
        q.assign(n, 0.0);
        m.assign(n, 6.941);
    }
};

struct ForceResult {
    std::vector<double> fx, fy, fz;
    double potential_energy = 0.0;
};

struct CutoffConstants {
    double rc = 0.0;
    double rc2 = 0.0;
    double u_lj_rc = 0.0;
    double du_lj_rc = 0.0;
    double u_y0_rc = 0.0;
    double du_y0_rc = 0.0;
    double coul_pref = 0.0;
};

inline CutoffConstants precompute_cutoff(const ForceParams& p) {
    CutoffConstants c{};
    c.rc = p.rc;
    c.rc2 = p.rc * p.rc;
    const double inv_rc = 1.0 / p.rc;
    const double sr = p.lj_sigma * inv_rc;
    const double sr2 = sr * sr;
    const double sr6 = sr2 * sr2 * sr2;
    const double sr12 = sr6 * sr6;
    c.u_lj_rc = 4.0 * p.lj_epsilon * (sr12 - sr6);
    c.du_lj_rc = -24.0 * p.lj_epsilon * inv_rc * (2.0 * sr12 - sr6);

    const double exp_krc = std::exp(-p.kappa * p.rc);
    c.u_y0_rc = exp_krc * inv_rc;
    c.du_y0_rc = -exp_krc * inv_rc * inv_rc * (1.0 + p.kappa * p.rc);
    c.coul_pref = K_COULOMB_EV_A / p.eps_r;
    return c;
}

inline bool is_valid_system(const AtomSystem& sys, const ForceParams& p, std::string& reason) {
    if (sys.N == 0) {
        reason = "Empty atom system (N == 0)";
        return false;
    }
    if (sys.x.size() != sys.N || sys.y.size() != sys.N || sys.z.size() != sys.N ||
        sys.vx.size() != sys.N || sys.vy.size() != sys.N || sys.vz.size() != sys.N ||
        sys.q.size() != sys.N || sys.m.size() != sys.N) {
        reason = "Inconsistent AoS/SoA vector lengths";
        return false;
    }
    if (!std::isfinite(p.box_L) || p.box_L <= 0.0 ||
        !std::isfinite(p.rc) || p.rc <= 0.0 || p.rc >= 0.5 * p.box_L ||
        !std::isfinite(p.lj_epsilon) || p.lj_epsilon < 0.0 ||
        !std::isfinite(p.lj_sigma) || p.lj_sigma <= 0.0 ||
        !std::isfinite(p.kappa) || p.kappa < 0.0 ||
        !std::isfinite(p.eps_r) || p.eps_r <= 0.0) {
        reason = "Invalid ForceParams (must be finite, positive, and rc < box_L / 2)";
        return false;
    }
    for (std::size_t i = 0; i < sys.N; ++i) {
        if (!std::isfinite(sys.x[i]) || !std::isfinite(sys.y[i]) || !std::isfinite(sys.z[i]) ||
            !std::isfinite(sys.vx[i]) || !std::isfinite(sys.vy[i]) || !std::isfinite(sys.vz[i]) ||
            !std::isfinite(sys.q[i]) || !std::isfinite(sys.m[i]) || sys.m[i] <= 0.0) {
            reason = "Non-finite coordinate/velocity/charge/mass or non-positive mass detected";
            return false;
        }
    }
    return true;
}

inline double minimum_image(double d, double L, double invL) {
    return d - L * std::round(d * invL);
}

inline double compute_kinetic_energy(const AtomSystem& sys) {
    double sum_mv2 = 0.0;
    for (std::size_t i = 0; i < sys.N; ++i) {
        const double v2 = sys.vx[i] * sys.vx[i] + sys.vy[i] * sys.vy[i] + sys.vz[i] * sys.vz[i];
        sum_mv2 += sys.m[i] * v2;
    }
    return 0.5 * sum_mv2 / K_ACC_A2_FS2_PER_EV_U;
}

inline void compute_linear_momentum(const AtomSystem& sys, double& px, double& py, double& pz) {
    px = 0.0;
    py = 0.0;
    pz = 0.0;
    for (std::size_t i = 0; i < sys.N; ++i) {
        px += sys.m[i] * sys.vx[i];
        py += sys.m[i] * sys.vy[i];
        pz += sys.m[i] * sys.vz[i];
    }
}

// Frozen exact FP64 O(N^2) minimum-image PBC reference for Shifted-Force LJ 12-6 + Yukawa Coulomb
inline ForceResult compute_reference_forces(const AtomSystem& sys, const ForceParams& p) {
    ForceResult out;
    out.fx.assign(sys.N, 0.0);
    out.fy.assign(sys.N, 0.0);
    out.fz.assign(sys.N, 0.0);
    out.potential_energy = 0.0;

    std::string reason;
    if (!is_valid_system(sys, p, reason)) {
        out.potential_energy = std::numeric_limits<double>::quiet_NaN();
        return out;
    }

    const CutoffConstants c = precompute_cutoff(p);
    const double L = p.box_L;
    const double invL = 1.0 / L;
    const double sig2 = p.lj_sigma * p.lj_sigma;
    const double eps4 = 4.0 * p.lj_epsilon;
    const double eps24 = 24.0 * p.lj_epsilon;

    double total_u = 0.0;
    for (std::size_t i = 0; i < sys.N; ++i) {
        const double xi = sys.x[i];
        const double yi = sys.y[i];
        const double zi = sys.z[i];
        const double qi = sys.q[i];

        double fxi = 0.0;
        double fyi = 0.0;
        double fzi = 0.0;

        for (std::size_t j = i + 1; j < sys.N; ++j) {
            const double dx = minimum_image(xi - sys.x[j], L, invL);
            const double dy = minimum_image(yi - sys.y[j], L, invL);
            const double dz = minimum_image(zi - sys.z[j], L, invL);
            const double r2 = dx * dx + dy * dy + dz * dz;

            if (r2 < c.rc2 && r2 > 0.0) {
                const double r = std::sqrt(r2);
                const double inv_r = 1.0 / r;
                const double inv_r2 = inv_r * inv_r;

                // Shifted-Force LJ 12-6
                const double sr2 = sig2 * inv_r2;
                const double sr6 = sr2 * sr2 * sr2;
                const double sr12 = sr6 * sr6;
                const double u_lj = eps4 * (sr12 - sr6) - c.u_lj_rc - (r - c.rc) * c.du_lj_rc;
                const double f_lj_mag = eps24 * inv_r * (2.0 * sr12 - sr6) + c.du_lj_rc;

                // Shifted-Force Screened Coulomb (Yukawa/Wolf)
                const double qq = c.coul_pref * qi * sys.q[j];
                double u_y = 0.0;
                double f_y_mag = 0.0;
                if (qq != 0.0) {
                    const double exp_kr = std::exp(-p.kappa * r);
                    const double u_y0 = exp_kr * inv_r;
                    const double du_y0 = -exp_kr * inv_r2 * (1.0 + p.kappa * r);
                    u_y = qq * (u_y0 - c.u_y0_rc - (r - c.rc) * c.du_y0_rc);
                    f_y_mag = qq * (-du_y0 + c.du_y0_rc);
                }

                total_u += (u_lj + u_y);

                const double f_over_r = (f_lj_mag + f_y_mag) * inv_r;
                const double fx_ij = f_over_r * dx;
                const double fy_ij = f_over_r * dy;
                const double fz_ij = f_over_r * dz;

                fxi += fx_ij;
                fyi += fy_ij;
                fzi += fz_ij;

                out.fx[j] -= fx_ij;
                out.fy[j] -= fy_ij;
                out.fz[j] -= fz_ij;
            }
        }

        out.fx[i] += fxi;
        out.fy[i] += fyi;
        out.fz[i] += fzi;
    }

    out.potential_energy = total_u;
    return out;
}

struct ForceVerifyReport {
    bool passed = false;
    double force_linf_err = 0.0;
    double energy_rel_err = 0.0;
    double newton3_linf = 0.0;
    std::string message;
};

inline ForceVerifyReport verify_forces(const AtomSystem& sys,
                                       const ForceParams& p,
                                       const ForceResult& solver_res,
                                       double force_tol = 1e-11,
                                       double energy_tol = 1e-12,
                                       double newton3_tol = 1e-11) {
    ForceVerifyReport rep;
    std::string reason;
    if (!is_valid_system(sys, p, reason)) {
        rep.message = reason;
        return rep;
    }
    if (solver_res.fx.size() != sys.N || solver_res.fy.size() != sys.N ||
        solver_res.fz.size() != sys.N || !std::isfinite(solver_res.potential_energy)) {
        rep.message = "Invalid solver ForceResult dimensions or non-finite potential energy";
        return rep;
    }

    const ForceResult ref = compute_reference_forces(sys, p);

    double max_f_err = 0.0;
    double sum_fx = 0.0, sum_fy = 0.0, sum_fz = 0.0;
    for (std::size_t i = 0; i < sys.N; ++i) {
        if (!std::isfinite(solver_res.fx[i]) || !std::isfinite(solver_res.fy[i]) ||
            !std::isfinite(solver_res.fz[i])) {
            rep.message = "Non-finite force component in solver output";
            return rep;
        }
        max_f_err = std::max(max_f_err, std::abs(solver_res.fx[i] - ref.fx[i]));
        max_f_err = std::max(max_f_err, std::abs(solver_res.fy[i] - ref.fy[i]));
        max_f_err = std::max(max_f_err, std::abs(solver_res.fz[i] - ref.fz[i]));
        sum_fx += solver_res.fx[i];
        sum_fy += solver_res.fy[i];
        sum_fz += solver_res.fz[i];
    }

    const double u_denom = std::max(1.0, std::abs(ref.potential_energy));
    const double u_rel_err = std::abs(solver_res.potential_energy - ref.potential_energy) / u_denom;
    const double n3_linf = std::max({std::abs(sum_fx), std::abs(sum_fy), std::abs(sum_fz)});

    rep.force_linf_err = max_f_err;
    rep.energy_rel_err = u_rel_err;
    rep.newton3_linf = n3_linf;

    if (max_f_err >= force_tol) {
        rep.message = "Force L_inf mismatch exceeds tolerance";
        return rep;
    }
    if (u_rel_err >= energy_tol) {
        rep.message = "Potential energy relative mismatch exceeds tolerance";
        return rep;
    }
    if (n3_linf >= newton3_tol) {
        rep.message = "Newton 3rd law violation (net force non-zero)";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

struct FDVerifyReport {
    bool passed = false;
    double max_abs_err = 0.0;
    std::string message;
};

// Central finite-difference check: F_i == -dU/dr_i
inline FDVerifyReport verify_finite_difference_gradient(const AtomSystem& sys,
                                                        const ForceParams& p,
                                                        const ForceResult& candidate_forces,
                                                        double eps = 1e-6,
                                                        double tol = 1e-6,
                                                        std::size_t max_atoms_check = 12) {
    FDVerifyReport rep;
    std::string reason;
    if (!is_valid_system(sys, p, reason)) {
        rep.message = reason;
        return rep;
    }
    if (candidate_forces.fx.size() != sys.N || candidate_forces.fy.size() != sys.N ||
        candidate_forces.fz.size() != sys.N) {
        rep.message = "Candidate force vector size mismatch";
        return rep;
    }

    AtomSystem tmp = sys;
    const std::size_t n_check = std::min(sys.N, max_atoms_check);
    double max_err = 0.0;

    for (std::size_t i = 0; i < n_check; ++i) {
        // x
        tmp.x[i] = sys.x[i] + eps;
        const double ux_p = compute_reference_forces(tmp, p).potential_energy;
        tmp.x[i] = sys.x[i] - eps;
        const double ux_m = compute_reference_forces(tmp, p).potential_energy;
        tmp.x[i] = sys.x[i];
        const double fx_fd = -(ux_p - ux_m) / (2.0 * eps);

        // y
        tmp.y[i] = sys.y[i] + eps;
        const double uy_p = compute_reference_forces(tmp, p).potential_energy;
        tmp.y[i] = sys.y[i] - eps;
        const double uy_m = compute_reference_forces(tmp, p).potential_energy;
        tmp.y[i] = sys.y[i];
        const double fy_fd = -(uy_p - uy_m) / (2.0 * eps);

        // z
        tmp.z[i] = sys.z[i] + eps;
        const double uz_p = compute_reference_forces(tmp, p).potential_energy;
        tmp.z[i] = sys.z[i] - eps;
        const double uz_m = compute_reference_forces(tmp, p).potential_energy;
        tmp.z[i] = sys.z[i];
        const double fz_fd = -(uz_p - uz_m) / (2.0 * eps);

        max_err = std::max(max_err, std::abs(candidate_forces.fx[i] - fx_fd));
        max_err = std::max(max_err, std::abs(candidate_forces.fy[i] - fy_fd));
        max_err = std::max(max_err, std::abs(candidate_forces.fz[i] - fz_fd));
    }

    rep.max_abs_err = max_err;
    if (!std::isfinite(max_err) || max_err >= tol) {
        rep.message = "Central finite-difference gradient check failed";
        return rep;
    }
    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

struct NVEVerifyReport {
    bool passed = false;
    double e0 = 0.0;
    double e_final = 0.0;
    double rel_energy_drift = 0.0;
    double momentum_linf = 0.0;
    std::string message;
};

inline NVEVerifyReport verify_nve_conservation(const AtomSystem& initial_sys,
                                               const AtomSystem& final_sys,
                                               const ForceParams& p,
                                               double energy_drift_tol = 1e-4,
                                               double momentum_tol = 1e-11) {
    NVEVerifyReport rep;
    std::string reason;
    if (!is_valid_system(initial_sys, p, reason) || !is_valid_system(final_sys, p, reason)) {
        rep.message = reason;
        return rep;
    }
    if (initial_sys.N != final_sys.N) {
        rep.message = "Atom count changed during NVE trajectory";
        return rep;
    }

    const double u0 = compute_reference_forces(initial_sys, p).potential_energy;
    const double k0 = compute_kinetic_energy(initial_sys);
    const double uf = compute_reference_forces(final_sys, p).potential_energy;
    const double kf = compute_kinetic_energy(final_sys);

    rep.e0 = u0 + k0;
    rep.e_final = uf + kf;
    const double denom = std::max(1e-12, std::abs(rep.e0));
    rep.rel_energy_drift = std::abs(rep.e_final - rep.e0) / denom;

    double px = 0.0, py = 0.0, pz = 0.0;
    compute_linear_momentum(final_sys, px, py, pz);
    rep.momentum_linf = std::max({std::abs(px), std::abs(py), std::abs(pz)});

    if (!std::isfinite(rep.rel_energy_drift) || rep.rel_energy_drift >= energy_drift_tol) {
        rep.message = "NVE total energy drift exceeds tolerance";
        return rep;
    }
    if (!std::isfinite(rep.momentum_linf) || rep.momentum_linf >= momentum_tol) {
        rep.message = "Linear momentum conservation violated";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

// Exact Nernst-Einstein ionic conductivity in mS/cm
// Inputs: D_Li in cm^2/s, n_Li in 1/Angstrom^3, T in Kelvin
inline double compute_nernst_einstein_mS_cm(double D_Li_cm2_s, double n_Li_per_A3, double T_kelvin) {
    if (!std::isfinite(D_Li_cm2_s) || !std::isfinite(n_Li_per_A3) || !std::isfinite(T_kelvin) ||
        D_Li_cm2_s <= 0.0 || n_Li_per_A3 <= 0.0 || T_kelvin <= 0.0) {
        return 0.0;
    }
    const double n_m3 = n_Li_per_A3 * 1e30;
    const double D_m2_s = D_Li_cm2_s * 1e-4;
    const double sigma_S_m = (n_m3 * E_CHARGE_C * E_CHARGE_C * D_m2_s) / (K_BOLTZMANN_J_K * T_kelvin);
    return sigma_S_m * 10.0; // 1 S/m = 10 mS/cm
}

struct ElectrolyteCandidate {
    double voltage_window_V = 0.0;
    double shear_modulus_GPa = 0.0;
    double D_Li_cm2_s = 0.0;
    double n_Li_per_A3 = 0.0;
    double temperature_K = 300.0;
    double sigma_mS_cm = 0.0;
};

struct BatteryVerifyReport {
    bool passed = false;
    double expected_sigma_mS_cm = 0.0;
    double sigma_rel_err = 0.0;
    std::string message;
};

inline BatteryVerifyReport verify_electrolyte_candidate(const ElectrolyteCandidate& cand) {
    BatteryVerifyReport rep;
    if (!std::isfinite(cand.voltage_window_V) || !std::isfinite(cand.shear_modulus_GPa) ||
        !std::isfinite(cand.D_Li_cm2_s) || !std::isfinite(cand.n_Li_per_A3) ||
        !std::isfinite(cand.temperature_K) || !std::isfinite(cand.sigma_mS_cm)) {
        rep.message = "Non-finite battery electrolyte parameter";
        return rep;
    }
    if (cand.voltage_window_V < MIN_VOLTAGE_WINDOW_V) {
        rep.message = "Electrochemical voltage window below 4.3 V feasibility floor";
        return rep;
    }
    if (cand.shear_modulus_GPa < MONROE_NEWMAN_G_MIN_GPA) {
        rep.message = "Shear modulus below 6.8 GPa Monroe-Newman dendrite suppression criterion";
        return rep;
    }
    if (cand.D_Li_cm2_s <= 0.0) {
        rep.message = "Einstein diffusivity D_Li must be strictly positive";
        return rep;
    }
    if (cand.n_Li_per_A3 <= 0.0 || cand.temperature_K <= 0.0) {
        rep.message = "Li+ number density and temperature must be strictly positive";
        return rep;
    }

    rep.expected_sigma_mS_cm =
        compute_nernst_einstein_mS_cm(cand.D_Li_cm2_s, cand.n_Li_per_A3, cand.temperature_K);
    const double denom = std::max(1e-12, std::abs(rep.expected_sigma_mS_cm));
    rep.sigma_rel_err = std::abs(cand.sigma_mS_cm - rep.expected_sigma_mS_cm) / denom;
    if (rep.sigma_rel_err >= 1e-9) {
        rep.message = "Reported ionic conductivity does not match exact Nernst-Einstein law";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

} // namespace northstar::mat::oracle
