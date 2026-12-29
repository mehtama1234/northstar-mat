#pragma once

#include "md_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace northstar::mat::oracle_v2 {

using oracle::AtomSystem;
using oracle::K_ACC_A2_FS2_PER_EV_U;
using oracle::K_BOLTZMANN_EV_K;
using oracle::minimum_image;

inline constexpr double EV_PER_A3_TO_GPA = 160.2176634;
inline constexpr double K_COULOMB_KCAL_A = 332.063713; // kcal*A / (mol * e^2)

// ============================================================================
// 1. Many-Body EAM / Behler-Parrinello Radial-Embedding MLIP Oracle
//    U = sum_i F_emb(rho_i) + 0.5 * sum_{i!=j} phi(r_ij)
//    Smooth C^2 quintic cutoff f_c(r) = u^3 (10 - 15u + 6u^2), u = 1 - r/rc
// ============================================================================

struct MLIPParams {
    double box_L = 24.0;      // Cubic periodic box length (A)
    double rc = 6.0;          // C^2 cutoff radius (A), must satisfy rc < 0.5 * box_L
    // Morse-type pair potential phi_0(r) = D_e * (exp(-2*alpha*(r-r0)) - 2*exp(-alpha*(r-r0)))
    double pair_De = 0.32;    // Pair well depth (eV)
    double pair_alpha = 1.35; // Pair stiffness (1/A)
    double pair_r0 = 2.85;    // Pair equilibrium distance (A)
    // Behler-Parrinello Gaussian radial density psi_0(r) = exp(-eta*(r-rs)^2)
    double bp_eta = 0.35;     // Radial width parameter (1/A^2)
    double bp_rs = 2.60;      // Radial center (A)
    // Smooth nonlinear embedding F_emb(rho) = -A * sqrt(rho + delta) + B * rho + C * rho^2
    double emb_A = 1.85;      // Attractive square-root embedding strength (eV)
    double emb_B = 0.14;      // Linear embedding coefficient (eV)
    double emb_C = 0.018;     // Quadratic repulsive embedding coefficient (eV)
    double emb_delta = 1e-6;  // Smoothness regularization at rho -> 0
};

struct MLIPResult {
    std::vector<double> fx, fy, fz;
    std::vector<double> rho;
    double potential_energy = 0.0;
    double virial_eV = 0.0;
    double virial_pressure_GPa = 0.0;
};

inline bool is_valid_mlip_system(const AtomSystem& sys, const MLIPParams& p, std::string& reason) {
    if (sys.N == 0) {
        reason = "Empty atom system (N == 0)";
        return false;
    }
    if (sys.x.size() != sys.N || sys.y.size() != sys.N || sys.z.size() != sys.N) {
        reason = "Inconsistent coordinate vector lengths";
        return false;
    }
    if (!std::isfinite(p.box_L) || p.box_L <= 0.0 ||
        !std::isfinite(p.rc) || p.rc <= 0.0 || p.rc >= 0.5 * p.box_L ||
        !std::isfinite(p.pair_De) || p.pair_De < 0.0 ||
        !std::isfinite(p.pair_alpha) || p.pair_alpha <= 0.0 ||
        !std::isfinite(p.pair_r0) || p.pair_r0 <= 0.0 ||
        !std::isfinite(p.bp_eta) || p.bp_eta < 0.0 ||
        !std::isfinite(p.bp_rs) ||
        !std::isfinite(p.emb_A) || !std::isfinite(p.emb_B) || !std::isfinite(p.emb_C) ||
        !std::isfinite(p.emb_delta) || p.emb_delta <= 0.0) {
        reason = "Invalid MLIPParams (must be finite, positive, and rc < box_L / 2)";
        return false;
    }
    for (std::size_t i = 0; i < sys.N; ++i) {
        if (!std::isfinite(sys.x[i]) || !std::isfinite(sys.y[i]) || !std::isfinite(sys.z[i])) {
            reason = "Non-finite atomic coordinate detected";
            return false;
        }
    }
    return true;
}

// Smooth C^2 quintic cutoff and its derivative df_c/dr
inline void mlip_cutoff(double r, double inv_rc, double& fc, double& dfc) {
    const double s = r * inv_rc;
    const double u = 1.0 - s;
    const double u2 = u * u;
    fc = u2 * u * (10.0 + u * (-15.0 + 6.0 * u));
    dfc = -30.0 * inv_rc * u2 * s * s;
}

inline double mlip_embedding(double rho, const MLIPParams& p) {
    return -p.emb_A * std::sqrt(rho + p.emb_delta) + p.emb_B * rho + p.emb_C * rho * rho;
}

inline double mlip_embedding_deriv(double rho, const MLIPParams& p) {
    return -0.5 * p.emb_A / std::sqrt(rho + p.emb_delta) + p.emb_B + 2.0 * p.emb_C * rho;
}

// Frozen exact FP64 O(N^2) two-pass Many-Body EAM / Behler-Parrinello MLIP Reference
inline MLIPResult compute_mlip_reference(const AtomSystem& sys, const MLIPParams& p) {
    MLIPResult out;
    out.fx.assign(sys.N, 0.0);
    out.fy.assign(sys.N, 0.0);
    out.fz.assign(sys.N, 0.0);
    out.rho.assign(sys.N, 0.0);

    std::string reason;
    if (!is_valid_mlip_system(sys, p, reason)) {
        out.potential_energy = std::numeric_limits<double>::quiet_NaN();
        out.virial_eV = std::numeric_limits<double>::quiet_NaN();
        out.virial_pressure_GPa = std::numeric_limits<double>::quiet_NaN();
        return out;
    }

    const double L = p.box_L;
    const double invL = 1.0 / L;
    const double rc2 = p.rc * p.rc;
    const double inv_rc = 1.0 / p.rc;

    // Pass 1: Accumulate local radial-embedding density rho_i
    for (std::size_t i = 0; i < sys.N; ++i) {
        const double xi = sys.x[i];
        const double yi = sys.y[i];
        const double zi = sys.z[i];
        for (std::size_t j = i + 1; j < sys.N; ++j) {
            const double dx = minimum_image(xi - sys.x[j], L, invL);
            const double dy = minimum_image(yi - sys.y[j], L, invL);
            const double dz = minimum_image(zi - sys.z[j], L, invL);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < rc2 && r2 > 0.0) {
                const double r = std::sqrt(r2);
                double fc = 0.0, dfc = 0.0;
                mlip_cutoff(r, inv_rc, fc, dfc);
                const double drs = r - p.bp_rs;
                const double psi = std::exp(-p.bp_eta * drs * drs) * fc;
                out.rho[i] += psi;
                out.rho[j] += psi;
            }
        }
    }

    // Embedding energy & derivative dF/drho
    std::vector<double> dF(sys.N, 0.0);
    double u_emb = 0.0;
    for (std::size_t i = 0; i < sys.N; ++i) {
        u_emb += mlip_embedding(out.rho[i], p);
        dF[i] = mlip_embedding_deriv(out.rho[i], p);
    }

    // Pass 2: Pair energy, many-body + pair forces, and exact configurational virial
    double u_pair = 0.0;
    double virial = 0.0;
    for (std::size_t i = 0; i < sys.N; ++i) {
        const double xi = sys.x[i];
        const double yi = sys.y[i];
        const double zi = sys.z[i];
        const double dFi = dF[i];
        double fxi = 0.0, fyi = 0.0, fzi = 0.0;

        for (std::size_t j = i + 1; j < sys.N; ++j) {
            const double dx = minimum_image(xi - sys.x[j], L, invL);
            const double dy = minimum_image(yi - sys.y[j], L, invL);
            const double dz = minimum_image(zi - sys.z[j], L, invL);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < rc2 && r2 > 0.0) {
                const double r = std::sqrt(r2);
                const double inv_r = 1.0 / r;
                double fc = 0.0, dfc = 0.0;
                mlip_cutoff(r, inv_rc, fc, dfc);

                // Morse pair potential & derivative
                const double e1 = std::exp(-p.pair_alpha * (r - p.pair_r0));
                const double e2 = e1 * e1;
                const double phi0 = p.pair_De * (e2 - 2.0 * e1);
                const double dphi0 = -2.0 * p.pair_alpha * p.pair_De * (e2 - e1);
                const double phi = phi0 * fc;
                const double dphi = dphi0 * fc + phi0 * dfc;
                u_pair += phi;

                // Radial-embedding density derivative
                const double drs = r - p.bp_rs;
                const double g_bp = std::exp(-p.bp_eta * drs * drs);
                const double dpsi = g_bp * (-2.0 * p.bp_eta * drs * fc + dfc);

                // Total scalar derivative dU_ij / dr
                const double dU_dr = dphi + (dFi + dF[j]) * dpsi;
                const double f_over_r = -dU_dr * inv_r;

                const double fx_ij = f_over_r * dx;
                const double fy_ij = f_over_r * dy;
                const double fz_ij = f_over_r * dz;

                fxi += fx_ij;
                fyi += fy_ij;
                fzi += fz_ij;
                out.fx[j] -= fx_ij;
                out.fy[j] -= fy_ij;
                out.fz[j] -= fz_ij;

                virial += dx * fx_ij + dy * fy_ij + dz * fz_ij;
            }
        }

        out.fx[i] += fxi;
        out.fy[i] += fyi;
        out.fz[i] += fzi;
    }

    const double vol = L * L * L;
    out.potential_energy = u_emb + u_pair;
    out.virial_eV = virial;
    out.virial_pressure_GPa = (virial / (3.0 * vol)) * EV_PER_A3_TO_GPA;
    return out;
}

struct MLIPVerifyReport {
    bool passed = false;
    double force_linf_err = 0.0;
    double energy_rel_err = 0.0;
    double newton3_linf = 0.0;
    double virial_pressure_err = 0.0;
    std::string message;
};

inline MLIPVerifyReport verify_mlip(const AtomSystem& sys,
                                    const MLIPParams& p,
                                    const MLIPResult& solver_res,
                                    double force_tol = 1e-11,
                                    double energy_tol = 1e-12,
                                    double newton3_tol = 1e-11,
                                    double virial_tol = 1e-10) {
    MLIPVerifyReport rep;
    std::string reason;
    if (!is_valid_mlip_system(sys, p, reason)) {
        rep.message = reason;
        return rep;
    }
    if (solver_res.fx.size() != sys.N || solver_res.fy.size() != sys.N ||
        solver_res.fz.size() != sys.N ||
        !std::isfinite(solver_res.potential_energy) ||
        !std::isfinite(solver_res.virial_pressure_GPa)) {
        rep.message = "Invalid MLIPResult dimensions or non-finite scalar outputs";
        return rep;
    }

    const MLIPResult ref = compute_mlip_reference(sys, p);

    double max_f_err = 0.0;
    double sum_fx = 0.0, sum_fy = 0.0, sum_fz = 0.0;
    for (std::size_t i = 0; i < sys.N; ++i) {
        if (!std::isfinite(solver_res.fx[i]) || !std::isfinite(solver_res.fy[i]) ||
            !std::isfinite(solver_res.fz[i])) {
            rep.message = "Non-finite MLIP force component";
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
    const double p_denom = std::max(1.0, std::abs(ref.virial_pressure_GPa));
    const double p_err = std::abs(solver_res.virial_pressure_GPa - ref.virial_pressure_GPa) / p_denom;

    rep.force_linf_err = max_f_err;
    rep.energy_rel_err = u_rel_err;
    rep.newton3_linf = n3_linf;
    rep.virial_pressure_err = p_err;

    if (max_f_err >= force_tol) {
        rep.message = "MLIP force L_inf mismatch exceeds tolerance";
        return rep;
    }
    if (u_rel_err >= energy_tol) {
        rep.message = "MLIP potential energy relative mismatch exceeds tolerance";
        return rep;
    }
    if (n3_linf >= newton3_tol) {
        rep.message = "MLIP Newton 3rd law violation (net force non-zero)";
        return rep;
    }
    if (p_err >= virial_tol) {
        rep.message = "MLIP virial pressure mismatch exceeds tolerance";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

struct MLIPFDReport {
    bool passed = false;
    double max_abs_err = 0.0;
    std::string message;
};

inline MLIPFDReport verify_mlip_finite_difference(const AtomSystem& sys,
                                                  const MLIPParams& p,
                                                  const MLIPResult& candidate,
                                                  double eps = 1e-6,
                                                  double tol = 1e-6,
                                                  std::size_t max_atoms_check = 10) {
    MLIPFDReport rep;
    std::string reason;
    if (!is_valid_mlip_system(sys, p, reason)) {
        rep.message = reason;
        return rep;
    }
    if (candidate.fx.size() != sys.N || candidate.fy.size() != sys.N || candidate.fz.size() != sys.N) {
        rep.message = "Candidate MLIP force vector size mismatch";
        return rep;
    }

    AtomSystem tmp = sys;
    const std::size_t n_check = std::min(sys.N, max_atoms_check);
    double max_err = 0.0;

    for (std::size_t i = 0; i < n_check; ++i) {
        tmp.x[i] = sys.x[i] + eps;
        const double uxp = compute_mlip_reference(tmp, p).potential_energy;
        tmp.x[i] = sys.x[i] - eps;
        const double uxm = compute_mlip_reference(tmp, p).potential_energy;
        tmp.x[i] = sys.x[i];
        const double fx_fd = -(uxp - uxm) / (2.0 * eps);

        tmp.y[i] = sys.y[i] + eps;
        const double uyp = compute_mlip_reference(tmp, p).potential_energy;
        tmp.y[i] = sys.y[i] - eps;
        const double uym = compute_mlip_reference(tmp, p).potential_energy;
        tmp.y[i] = sys.y[i];
        const double fy_fd = -(uyp - uym) / (2.0 * eps);

        tmp.z[i] = sys.z[i] + eps;
        const double uzp = compute_mlip_reference(tmp, p).potential_energy;
        tmp.z[i] = sys.z[i] - eps;
        const double uzm = compute_mlip_reference(tmp, p).potential_energy;
        tmp.z[i] = sys.z[i];
        const double fz_fd = -(uzp - uzm) / (2.0 * eps);

        max_err = std::max(max_err, std::abs(candidate.fx[i] - fx_fd));
        max_err = std::max(max_err, std::abs(candidate.fy[i] - fy_fd));
        max_err = std::max(max_err, std::abs(candidate.fz[i] - fz_fd));
    }

    rep.max_abs_err = max_err;
    if (!std::isfinite(max_err) || max_err >= tol) {
        rep.message = "MLIP central finite-difference gradient check failed";
        return rep;
    }
    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

// ============================================================================
// 2. NVT Thermostat & Exact Linear Arrhenius Log-Diffusivity Verifier
// ============================================================================

struct NVTPoint {
    double T_target_K = 0.0;
    double T_avg_K = 0.0;
    double D_cm2_s = 0.0;
};

struct ArrheniusVerifyReport {
    bool passed = false;
    double max_temp_rel_err = 0.0;
    double oracle_Ea_eV = 0.0;
    double oracle_D0_cm2_s = 0.0;
    double oracle_r2 = 0.0;
    double Ea_rel_err = 0.0;
    std::string message;
};

inline ArrheniusVerifyReport verify_nvt_arrhenius(const std::vector<NVTPoint>& points,
                                                  double reported_Ea_eV,
                                                  double reported_D0_cm2_s,
                                                  double temp_rel_tol = 0.08,
                                                  double min_r2 = 0.90) {
    ArrheniusVerifyReport rep;
    if (points.size() < 3) {
        rep.message = "Arrhenius regression requires at least 3 temperature points";
        return rep;
    }
    if (!std::isfinite(reported_Ea_eV) || !std::isfinite(reported_D0_cm2_s) ||
        reported_Ea_eV <= 0.0 || reported_D0_cm2_s <= 0.0) {
        rep.message = "Reported Arrhenius Ea and D0 must be finite and strictly positive";
        return rep;
    }

    const std::size_t n = points.size();
    std::vector<double> xs(n, 0.0), ys(n, 0.0);
    double max_t_err = 0.0;
    double mean_x = 0.0, mean_y = 0.0;

    for (std::size_t k = 0; k < n; ++k) {
        const auto& pt = points[k];
        if (!std::isfinite(pt.T_target_K) || !std::isfinite(pt.T_avg_K) || !std::isfinite(pt.D_cm2_s) ||
            pt.T_target_K <= 0.0 || pt.T_avg_K <= 0.0 || pt.D_cm2_s <= 0.0) {
            rep.message = "Non-finite or non-positive NVT temperature or diffusivity";
            return rep;
        }
        const double t_err = std::abs(pt.T_avg_K - pt.T_target_K) / pt.T_target_K;
        max_t_err = std::max(max_t_err, t_err);
        xs[k] = 1.0 / (K_BOLTZMANN_EV_K * pt.T_target_K);
        ys[k] = std::log(pt.D_cm2_s);
        mean_x += xs[k];
        mean_y += ys[k];
    }

    rep.max_temp_rel_err = max_t_err;
    if (max_t_err >= temp_rel_tol) {
        rep.message = "NVT canonical temperature deviation exceeds 8% tolerance";
        return rep;
    }

    mean_x /= static_cast<double>(n);
    mean_y /= static_cast<double>(n);

    double sxx = 0.0, sxy = 0.0, syy = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
        const double dx = xs[k] - mean_x;
        const double dy = ys[k] - mean_y;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    if (sxx <= 1e-18 || syy <= 1e-18) {
        rep.message = "Degenerate Arrhenius temperature or diffusivity spread";
        return rep;
    }

    const double slope = sxy / sxx;
    const double intercept = mean_y - slope * mean_x;
    rep.oracle_Ea_eV = -slope;
    rep.oracle_D0_cm2_s = std::exp(intercept);

    double ss_res = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
        const double y_hat = intercept + slope * xs[k];
        const double err = ys[k] - y_hat;
        ss_res += err * err;
    }
    rep.oracle_r2 = 1.0 - ss_res / syy;

    if (rep.oracle_Ea_eV <= 0.0) {
        rep.message = "Unphysical non-positive Arrhenius activation energy Ea";
        return rep;
    }
    if (!std::isfinite(rep.oracle_r2) || rep.oracle_r2 < min_r2) {
        rep.message = "Arrhenius linear regression R^2 below 0.90 floor";
        return rep;
    }

    rep.Ea_rel_err = std::abs(reported_Ea_eV - rep.oracle_Ea_eV) / std::max(1e-12, std::abs(rep.oracle_Ea_eV));
    const double d0_rel_err =
        std::abs(reported_D0_cm2_s - rep.oracle_D0_cm2_s) / std::max(1e-30, std::abs(rep.oracle_D0_cm2_s));
    if (rep.Ea_rel_err >= 1e-9 || d0_rel_err >= 1e-9) {
        rep.message = "Reported Ea or D0 does not match exact OLS Arrhenius regression";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

// ============================================================================
// 3. De Novo Ligand-Pocket Docking & Lipinski/QED ADMET Verifier
// ============================================================================

struct DockingParams {
    double rc_A = 12.0;          // Receptor-ligand cutoff radius (A)
    double eps_r = 4.0;          // Binding-pocket dielectric permittivity
    double kappa_invA = 0.25;    // Debye-Huckel screening parameter (1/A)
    double hb_depth_kcal = 2.80; // H-bond well depth (kcal/mol)
    double hb_r0_A = 2.85;       // Optimal H-bond donor-acceptor distance (A)
    double hb_sigma_A = 0.45;    // H-bond Gaussian width (A)
    double clash_scale = 0.72;   // Steric clash threshold: r < clash_scale * sigma_ij
    double tors_kcal_per_rot = 0.298; // AutoDock4 torsional entropy penalty per rotatable bond
};

struct DockAtoms {
    std::size_t N = 0;
    std::vector<double> x, y, z;
    std::vector<double> q;       // Partial charge (e)
    std::vector<double> sigma;   // LJ sigma (A)
    std::vector<double> epsilon; // LJ epsilon (kcal/mol)
    std::vector<int> hb_type;    // 0 = none, 1 = H-bond donor, 2 = H-bond acceptor

    void resize(std::size_t n) {
        N = n;
        x.assign(n, 0.0);
        y.assign(n, 0.0);
        z.assign(n, 0.0);
        q.assign(n, 0.0);
        sigma.assign(n, 3.4);
        epsilon.assign(n, 0.12);
        hb_type.assign(n, 0);
    }
};

struct ADMETProps {
    double MW = 0.0;      // Molecular weight (Da), Lipinski <= 500
    double LogP = 0.0;    // Octanol-water partition coeff, Lipinski <= 5
    int HBD = 0;          // H-bond donors, Lipinski <= 5
    int HBA = 0;          // H-bond acceptors, Lipinski <= 10
    double TPSA = 0.0;    // Topological polar surface area (A^2), <= 140
    int RotB = 0;         // Rotatable bonds
};

// Bickerton et al. (Nature Chemistry 2012) Asymmetric Double Sigmoid (ADS) QED descriptor
inline double ads_desirability(double x, double a, double b, double c, double d, double e, double f, double dmax) {
    const double t1 = 1.0 / (1.0 + std::exp(-(x - c + 0.5 * d) / e));
    const double t2 = 1.0 - 1.0 / (1.0 + std::exp(-(x - c - 0.5 * d) / f));
    const double val = (a + b * t1 * t2) / dmax;
    return std::clamp(val, 1e-6, 1.0);
}

inline double compute_qed_score(const ADMETProps& p) {
    // Bickerton 2012 published ADS parameters for MW, ALOGP, HBA, HBD, PSA, ROTB
    const double d_mw = ads_desirability(
        p.MW, 2.817065973, 392.5754953, 290.7489764, 2.419764353, 49.22325677, 65.37051707, 104.98055614);
    const double d_logp = ads_desirability(
        p.LogP, 3.172690585, 137.8624751, 2.534937431, 4.581497897, 0.822739154, 0.576295591, 131.31866035);
    const double d_hba = ads_desirability(
        static_cast<double>(p.HBA), 2.948620388, 160.4605972, 3.615294657, 4.435986202, 0.290141953, 1.300669958, 148.77630464);
    const double d_hbd = ads_desirability(
        static_cast<double>(p.HBD), 1.618662227, 1010.051101, 0.985094388, 0.000000000001, 0.713820843, 0.920922555, 258.16326158);
    const double d_psa = ads_desirability(
        p.TPSA, 1.876861559, 125.2232657, 62.90773554, 87.83366614, 12.01999824, 28.51324732, 104.56861672);
    const double d_rotb = ads_desirability(
        static_cast<double>(p.RotB), 0.010000000, 272.4121427, 2.558379970, 1.565547684, 1.271567166, 2.758063707, 105.44204028);

    // Bickerton QED_mo weights normalized over the 6 descriptors
    constexpr double w_mw = 0.66, w_logp = 0.46, w_hba = 0.05, w_hbd = 0.61, w_psa = 0.06, w_rotb = 0.65;
    constexpr double w_sum = w_mw + w_logp + w_hba + w_hbd + w_psa + w_rotb;
    const double log_qed = (w_mw * std::log(d_mw) + w_logp * std::log(d_logp) +
                            w_hba * std::log(d_hba) + w_hbd * std::log(d_hbd) +
                            w_psa * std::log(d_psa) + w_rotb * std::log(d_rotb)) / w_sum;
    return std::exp(log_qed);
}

struct DockScore {
    double delta_G_kcal = 0.0;
    double e_lj_kcal = 0.0;
    double e_elec_kcal = 0.0;
    double e_hbond_kcal = 0.0;
    int clash_count = 0;
};

inline bool is_valid_dock_atoms(const DockAtoms& a) {
    if (a.N == 0 || a.x.size() != a.N || a.y.size() != a.N || a.z.size() != a.N ||
        a.q.size() != a.N || a.sigma.size() != a.N || a.epsilon.size() != a.N ||
        a.hb_type.size() != a.N) {
        return false;
    }
    for (std::size_t i = 0; i < a.N; ++i) {
        if (!std::isfinite(a.x[i]) || !std::isfinite(a.y[i]) || !std::isfinite(a.z[i]) ||
            !std::isfinite(a.q[i]) || !std::isfinite(a.sigma[i]) || a.sigma[i] <= 0.0 ||
            !std::isfinite(a.epsilon[i]) || a.epsilon[i] < 0.0) {
            return false;
        }
    }
    return true;
}

// Frozen exact FP64 O(M * L) Receptor-Ligand Docking Reference
inline DockScore compute_docking_reference(const DockAtoms& receptor,
                                           const DockAtoms& ligand,
                                           int ligand_rotb,
                                           const DockingParams& p) {
    DockScore out{};
    if (!is_valid_dock_atoms(receptor) || !is_valid_dock_atoms(ligand) || ligand_rotb < 0 ||
        !std::isfinite(p.rc_A) || p.rc_A <= 0.0 || !std::isfinite(p.eps_r) || p.eps_r <= 0.0) {
        out.delta_G_kcal = std::numeric_limits<double>::quiet_NaN();
        return out;
    }

    const double rc2 = p.rc_A * p.rc_A;
    const double coul_pref = K_COULOMB_KCAL_A / p.eps_r;
    const double inv_2hb_sig2 = 0.5 / (p.hb_sigma_A * p.hb_sigma_A);

    double e_lj = 0.0;
    double e_elec = 0.0;
    double e_hb = 0.0;
    int clashes = 0;

    for (std::size_t b = 0; b < ligand.N; ++b) {
        const double lx = ligand.x[b];
        const double ly = ligand.y[b];
        const double lz = ligand.z[b];
        const double lq = ligand.q[b];
        const double lsig = ligand.sigma[b];
        const double leps = ligand.epsilon[b];
        const int lhb = ligand.hb_type[b];

        for (std::size_t a = 0; a < receptor.N; ++a) {
            const double dx = lx - receptor.x[a];
            const double dy = ly - receptor.y[a];
            const double dz = lz - receptor.z[a];
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 >= rc2) {
                continue;
            }
            const double r = std::sqrt(r2);
            const double sig_ab = 0.5 * (lsig + receptor.sigma[a]);
            if (r < p.clash_scale * sig_ab) {
                ++clashes;
            }
            const double r_eff = std::max(r, 0.5);
            const double inv_r = 1.0 / r_eff;
            const double sr = sig_ab * inv_r;
            const double sr2 = sr * sr;
            const double sr6 = sr2 * sr2 * sr2;
            const double sr12 = sr6 * sr6;
            const double eps_ab = std::sqrt(leps * receptor.epsilon[a]);
            e_lj += 4.0 * eps_ab * (sr12 - sr6);

            const double qq = coul_pref * lq * receptor.q[a];
            if (qq != 0.0) {
                e_elec += qq * std::exp(-p.kappa_invA * r_eff) * inv_r;
            }

            const int rhb = receptor.hb_type[a];
            if ((lhb == 1 && rhb == 2) || (lhb == 2 && rhb == 1)) {
                const double dr_hb = r_eff - p.hb_r0_A;
                e_hb -= p.hb_depth_kcal * std::exp(-dr_hb * dr_hb * inv_2hb_sig2);
            }
        }
    }

    out.e_lj_kcal = e_lj;
    out.e_elec_kcal = e_elec;
    out.e_hbond_kcal = e_hb;
    out.clash_count = clashes;
    out.delta_G_kcal = e_lj + e_elec + e_hb + p.tors_kcal_per_rot * static_cast<double>(ligand_rotb);
    return out;
}

struct DockingVerifyReport {
    bool passed = false;
    double delta_G_abs_err = 0.0;
    double qed_abs_err = 0.0;
    int oracle_clashes = 0;
    double oracle_delta_G_kcal = 0.0;
    double oracle_qed = 0.0;
    std::string message;
};

inline DockingVerifyReport verify_docking_candidate(const DockAtoms& receptor,
                                                    const DockAtoms& ligand,
                                                    const ADMETProps& admet,
                                                    double reported_delta_G_kcal,
                                                    double reported_qed,
                                                    const DockingParams& p,
                                                    double energy_tol = 1e-12) {
    DockingVerifyReport rep;
    if (!is_valid_dock_atoms(receptor) || !is_valid_dock_atoms(ligand)) {
        rep.message = "Invalid receptor or ligand atomic geometry";
        return rep;
    }
    if (!std::isfinite(reported_delta_G_kcal) || !std::isfinite(reported_qed) ||
        !std::isfinite(admet.MW) || !std::isfinite(admet.LogP) || !std::isfinite(admet.TPSA) ||
        admet.MW <= 0.0 || admet.HBD < 0 || admet.HBA < 0 || admet.TPSA < 0.0 || admet.RotB < 0) {
        rep.message = "Non-finite or invalid ADMET / docking parameters";
        return rep;
    }

    const DockScore ref = compute_docking_reference(receptor, ligand, admet.RotB, p);
    rep.oracle_delta_G_kcal = ref.delta_G_kcal;
    rep.oracle_clashes = ref.clash_count;
    rep.delta_G_abs_err = std::abs(reported_delta_G_kcal - ref.delta_G_kcal);

    if (rep.delta_G_abs_err >= energy_tol) {
        rep.message = "Reported docking Delta G mismatch exceeds 1e-12 kcal/mol tolerance";
        return rep;
    }
    if (ref.clash_count > 0) {
        rep.message = "Steric clash detected between ligand and receptor binding pocket";
        return rep;
    }

    // Lipinski Rule-of-5 + Veber TPSA ADMET Filter
    if (admet.MW > 500.0) {
        rep.message = "Lipinski violation: MW > 500 Da";
        return rep;
    }
    if (admet.LogP > 5.0) {
        rep.message = "Lipinski violation: LogP > 5";
        return rep;
    }
    if (admet.HBD > 5) {
        rep.message = "Lipinski violation: HBD > 5";
        return rep;
    }
    if (admet.HBA > 10) {
        rep.message = "Lipinski violation: HBA > 10";
        return rep;
    }
    if (admet.TPSA > 140.0) {
        rep.message = "ADMET violation: TPSA > 140 A^2";
        return rep;
    }

    rep.oracle_qed = compute_qed_score(admet);
    rep.qed_abs_err = std::abs(reported_qed - rep.oracle_qed);
    if (rep.qed_abs_err >= 1e-12) {
        rep.message = "Reported QED score does not match exact Bickerton ADS formula";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

} // namespace northstar::mat::oracle_v2
