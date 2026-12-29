#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace northstar::mat::oracle_v6 {

// Physical constants (CODATA 2018)
inline constexpr double PI = 3.14159265358979323846;
inline constexpr double AMU_TO_KG = 1.66053906660e-27;
inline constexpr double ANGSTROM_TO_M = 1.0e-10;
inline constexpr double HBAR_J_S = 1.054571817e-34;
inline constexpr double KB_J_PER_K = 1.380649e-23;

// ============================================================================
// 1. D2Q9 Lattice Boltzmann (LBM) Porous-Electrode Flow Oracle
//    Lattice units: dx = 1, dt = 1, c_s^2 = 1/3, nu = (tau - 0.5) / 3.
//    Guo forcing scheme with halfway bounce-back solid boundaries.
//    Independently verifies:
//      1. Strict finiteness & positivity of all 9 distribution functions (f_i >= 0)
//      2. Exact total fluid mass conservation |M(T) - M(0)| / M(0) < 1e-12
//      3. Exact bounce-back solid-node zero-velocity enforcement (|u_solid| == 0)
//      4. Exact macroscopic consistency of (rho, ux, uy) with f_i & Guo forcing
//      5. Analytical Poiseuille parabolic velocity profile match (L2_rel < 2e-2)
//      6. Exact Darcy permeability k = nu * rho * u_mean / F_body & tortuosity >= 1
// ============================================================================

inline constexpr std::array<int, 9> D2Q9_CX = {0, 1, 0, -1, 0, 1, -1, -1, 1};
inline constexpr std::array<int, 9> D2Q9_CY = {0, 0, 1, 0, -1, 1, 1, -1, -1};
inline constexpr std::array<int, 9> D2Q9_OPP = {0, 3, 4, 1, 2, 7, 8, 5, 6};
inline constexpr std::array<double, 9> D2Q9_W = {
    4.0 / 9.0,
    1.0 / 9.0, 1.0 / 9.0, 1.0 / 9.0, 1.0 / 9.0,
    1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0
};

struct LBMParams {
    std::size_t Nx = 64;
    std::size_t Ny = 32;
    double tau = 1.25;         // BGK relaxation time (> 0.5)
    double F_body = 1.0e-5;    // Constant x-body force per unit volume
    double rho0 = 1.0;         // Reference fluid density
    bool check_poiseuille = true;
};

struct LBMResult {
    std::vector<std::uint8_t> solid; // Nx * Ny (0 = fluid, 1 = solid)
    std::vector<double> f_final;     // SoA: 9 * (Nx * Ny), index q * M + idx
    std::vector<double> rho;         // Nx * Ny
    std::vector<double> ux;          // Nx * Ny
    std::vector<double> uy;          // Nx * Ny
    double initial_mass = 0.0;       // Total fluid mass at t = 0
    double darcy_permeability = 0.0; // Reported k = nu * rho_mean * u_superficial / F_body
    double tortuosity = 1.0;         // Reported hydraulic tortuosity sum(|u|) / sum(u_x)
};

struct LBMVerifyReport {
    bool passed = false;
    double nu = 0.0;
    double porosity = 0.0;
    double initial_mass = 0.0;
    double final_mass = 0.0;
    double mass_rel_err = 0.0;
    double min_f = 0.0;
    double max_solid_vel = 0.0;
    double max_macro_err = 0.0;
    double poiseuille_l2_rel = 0.0;
    double oracle_darcy_k = 0.0;
    double darcy_k_rel_err = 0.0;
    double oracle_tortuosity = 0.0;
    double tortuosity_err = 0.0;
    std::string message;
};

inline bool is_valid_lbm_params(const LBMParams& p, std::string& reason) {
    if (p.Nx < 8 || p.Ny < 8) {
        reason = "LBM grid dimensions must satisfy Nx >= 8 and Ny >= 8";
        return false;
    }
    if (!std::isfinite(p.tau) || p.tau <= 0.5) {
        reason = "LBM relaxation time tau must be finite and > 0.5";
        return false;
    }
    if (!std::isfinite(p.F_body) || p.F_body <= 0.0) {
        reason = "LBM body force F_body must be finite and > 0";
        return false;
    }
    if (!std::isfinite(p.rho0) || p.rho0 <= 0.0) {
        reason = "LBM reference density rho0 must be finite and > 0";
        return false;
    }
    return true;
}

inline double compute_lbm_viscosity(double tau) {
    return (tau - 0.5) / 3.0;
}

inline double analytical_poiseuille_ux(std::size_t y,
                                       std::size_t Ny,
                                       double F_body,
                                       double rho_mean,
                                       double nu) {
    if (y == 0 || y + 1 >= Ny) {
        return 0.0;
    }
    const double H = static_cast<double>(Ny - 2);
    const double y_tilde = static_cast<double>(y) - 0.5;
    return (F_body / (2.0 * rho_mean * nu)) * y_tilde * (H - y_tilde);
}

inline LBMVerifyReport verify_lbm(const LBMParams& p,
                                  const LBMResult& res,
                                  double mass_tol = 1e-12,
                                  double poiseuille_tol = 2e-2,
                                  double darcy_tol = 1e-11) {
    LBMVerifyReport rep{};
    std::string reason;
    if (!is_valid_lbm_params(p, reason)) {
        rep.message = reason;
        return rep;
    }

    const std::size_t M = p.Nx * p.Ny;
    if (res.solid.size() != M || res.f_final.size() != 9 * M ||
        res.rho.size() != M || res.ux.size() != M || res.uy.size() != M) {
        rep.message = "LBM result array sizes do not match Nx * Ny (or 9 * Nx * Ny)";
        return rep;
    }
    if (!std::isfinite(res.initial_mass) || res.initial_mass <= 0.0 ||
        !std::isfinite(res.darcy_permeability) || !std::isfinite(res.tortuosity)) {
        rep.message = "LBM scalar summary fields must be finite and initial_mass > 0";
        return rep;
    }

    const double nu = compute_lbm_viscosity(p.tau);
    rep.nu = nu;
    rep.initial_mass = res.initial_mass;

    std::size_t n_fluid = 0;
    double final_mass = 0.0;
    double min_f = 1.0e300;
    double max_solid_vel = 0.0;
    double max_macro_err = 0.0;
    double sum_ux_all = 0.0;
    double sum_umag_fluid = 0.0;

    for (std::size_t idx = 0; idx < M; ++idx) {
        const std::uint8_t s = res.solid[idx];
        if (s != 0 && s != 1) {
            rep.message = "LBM solid mask must contain only 0 (fluid) or 1 (solid)";
            return rep;
        }
        if (!std::isfinite(res.rho[idx]) || !std::isfinite(res.ux[idx]) || !std::isfinite(res.uy[idx])) {
            rep.message = "Non-finite macroscopic field (rho, ux, uy) detected";
            return rep;
        }

        if (s != 0) {
            const double vmag = std::hypot(res.ux[idx], res.uy[idx]);
            if (vmag > max_solid_vel) {
                max_solid_vel = vmag;
            }
            continue;
        }

        ++n_fluid;
        double rho_loc = 0.0;
        double jx = 0.0;
        double jy = 0.0;
        for (int q = 0; q < 9; ++q) {
            const double fq = res.f_final[static_cast<std::size_t>(q) * M + idx];
            if (!std::isfinite(fq)) {
                rep.message = "Non-finite distribution function f_i detected";
                return rep;
            }
            if (fq < min_f) {
                min_f = fq;
            }
            rho_loc += fq;
            jx += static_cast<double>(D2Q9_CX[static_cast<std::size_t>(q)]) * fq;
            jy += static_cast<double>(D2Q9_CY[static_cast<std::size_t>(q)]) * fq;
        }

        if (rho_loc <= 0.0) {
            rep.message = "Non-positive fluid density rho <= 0 detected";
            return rep;
        }

        final_mass += rho_loc;
        const double ux_orc = (jx + 0.5 * p.F_body) / rho_loc;
        const double uy_orc = jy / rho_loc;

        max_macro_err = std::max(max_macro_err, std::abs(res.rho[idx] - rho_loc));
        max_macro_err = std::max(max_macro_err, std::abs(res.ux[idx] - ux_orc));
        max_macro_err = std::max(max_macro_err, std::abs(res.uy[idx] - uy_orc));

        sum_ux_all += ux_orc;
        sum_umag_fluid += std::hypot(ux_orc, uy_orc);
    }

    if (n_fluid == 0) {
        rep.message = "Degenerate LBM domain with zero fluid nodes";
        return rep;
    }

    rep.porosity = static_cast<double>(n_fluid) / static_cast<double>(M);
    rep.final_mass = final_mass;
    rep.mass_rel_err = std::abs(final_mass - res.initial_mass) / res.initial_mass;
    rep.min_f = min_f;
    rep.max_solid_vel = max_solid_vel;
    rep.max_macro_err = max_macro_err;

    // 1. Strict positivity of all 9 distribution functions
    if (rep.min_f < 0.0) {
        rep.message = "Distribution function positivity violated (f_i < 0)";
        return rep;
    }

    // 2. Exact total fluid mass conservation
    if (rep.mass_rel_err >= mass_tol) {
        rep.message = "Total fluid mass conservation violated (|M(T) - M(0)| / M(0) >= 1e-12)";
        return rep;
    }

    // 3. Exact bounce-back solid-node zero-velocity enforcement
    if (rep.max_solid_vel > 1e-15) {
        rep.message = "Solid-node zero-velocity boundary condition violated";
        return rep;
    }

    // 4. Macroscopic consistency with f_i
    if (rep.max_macro_err >= 1e-11) {
        rep.message = "Reported (rho, ux, uy) inconsistent with distribution functions f_i";
        return rep;
    }

    const double rho_mean = final_mass / static_cast<double>(n_fluid);
    const double u_mean_superficial = sum_ux_all / static_cast<double>(M);

    // 5. Analytical Poiseuille parabolic velocity profile check
    if (p.check_poiseuille) {
        for (std::size_t x = 0; x < p.Nx; ++x) {
            if (res.solid[x] != 1 || res.solid[(p.Ny - 1) * p.Nx + x] != 1) {
                rep.message = "Poiseuille channel requires solid walls at y = 0 and y = Ny - 1";
                return rep;
            }
        }
        double num = 0.0;
        double den = 0.0;
        for (std::size_t y = 1; y + 1 < p.Ny; ++y) {
            const double u_ex = analytical_poiseuille_ux(y, p.Ny, p.F_body, rho_mean, nu);
            for (std::size_t x = 0; x < p.Nx; ++x) {
                const std::size_t idx = y * p.Nx + x;
                if (res.solid[idx] != 0) {
                    rep.message = "Poiseuille channel interior must be pure fluid";
                    return rep;
                }
                const double diff = res.ux[idx] - u_ex;
                num += diff * diff;
                den += u_ex * u_ex;
            }
        }
        if (den <= 0.0) {
            rep.message = "Degenerate analytical Poiseuille reference velocity";
            return rep;
        }
        rep.poiseuille_l2_rel = std::sqrt(num / den);
        if (rep.poiseuille_l2_rel >= poiseuille_tol) {
            rep.message = "Poiseuille parabolic velocity profile L2 error exceeds threshold";
            return rep;
        }
    }

    // 6. Exact Darcy permeability k = nu * rho * u_mean / F_body & tortuosity
    if (u_mean_superficial <= 0.0) {
        rep.message = "Superficial mean x-velocity must be strictly positive";
        return rep;
    }
    rep.oracle_darcy_k = nu * rho_mean * u_mean_superficial / p.F_body;
    rep.darcy_k_rel_err = std::abs(res.darcy_permeability - rep.oracle_darcy_k) / rep.oracle_darcy_k;
    if (rep.darcy_k_rel_err >= darcy_tol) {
        rep.message = "Darcy permeability mismatch (|k_solver - k_oracle| / k_oracle >= 1e-11)";
        return rep;
    }

    rep.oracle_tortuosity = sum_umag_fluid / sum_ux_all;
    rep.tortuosity_err = std::abs(res.tortuosity - rep.oracle_tortuosity);
    if (rep.oracle_tortuosity < 1.0 - 1e-12 || rep.tortuosity_err >= 1e-11) {
        rep.message = "Hydraulic tortuosity invalid or mismatched";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

// ============================================================================
// 2. Crystal Phonon Dispersion & Hermitian Dynamical Matrix Oracle
//    1D Monatomic & Diatomic Harmonic Crystal Chains across 1st BZ q in [0, pi/a].
//    Units: m in amu, K in N/m, a in Angstrom, omega in rad/ps, v_s in m/s.
//    Independently verifies:
//      1. Exact Hermitian dynamical matrix eigenpairs ||D(q) e_k - omega_k^2 e_k||_inf < 1e-11
//      2. Eigenvector unit normalization & mutual orthogonality (< 1e-11)
//      3. Dynamic stability: omega_k^2 >= -1e-12 (zero imaginary soft modes)
//      4. Exact analytical optical-acoustic band gap:
//           omega_ac_max = sqrt(2K/m_heavy), omega_opt_min = sqrt(2K/m_light)
//      5. Exact analytical acoustic sound velocity v_s (rel err < 1e-11)
// ============================================================================

struct PhononCrystalParams {
    std::string name;
    bool is_diatomic = false;
    double m1_amu = 39.948;      // Atom 1 mass (amu)
    double m2_amu = 39.948;      // Atom 2 mass (amu; ignored or == m1 for monatomic)
    double spring_K_N_m = 1.15;  // Harmonic nearest-neighbor force constant (N/m)
    double lattice_a_A = 3.76;   // Unit-cell lattice constant (Angstrom)
};

struct PhononQPoint {
    double q_inv_A = 0.0;
    std::vector<double> omega2_rad_ps2;                         // length nbands (1 or 2), ascending
    std::vector<double> omega_rad_ps;                           // length nbands (1 or 2), ascending
    std::vector<std::vector<std::complex<double>>> eigenvectors; // [band][component]
};

struct PhononDispersionResult {
    std::vector<PhononQPoint> points;
    double acoustic_max_rad_ps = 0.0;
    double optical_min_rad_ps = 0.0;
    double band_gap_rad_ps = 0.0;
    double sound_velocity_m_s = 0.0;
    double debye_temp_K = 0.0;
};

struct PhononVerifyReport {
    bool passed = false;
    double max_eigenpair_err = 0.0;
    double max_ortho_err = 0.0;
    double min_omega2_rad_ps2 = 0.0;
    double oracle_acoustic_max_rad_ps = 0.0;
    double oracle_optical_min_rad_ps = 0.0;
    double oracle_band_gap_rad_ps = 0.0;
    double band_gap_abs_err = 0.0;
    double oracle_sound_velocity_m_s = 0.0;
    double sound_velocity_rel_err = 0.0;
    std::string message;
};

inline bool is_valid_phonon_params(const PhononCrystalParams& p, std::string& reason) {
    if (!std::isfinite(p.m1_amu) || p.m1_amu <= 0.0 ||
        !std::isfinite(p.spring_K_N_m) || p.spring_K_N_m <= 0.0 ||
        !std::isfinite(p.lattice_a_A) || p.lattice_a_A <= 0.0) {
        reason = "Phonon crystal parameters (m1, K, a) must be finite and > 0";
        return false;
    }
    if (p.is_diatomic && (!std::isfinite(p.m2_amu) || p.m2_amu <= 0.0)) {
        reason = "Diatomic crystal mass m2_amu must be finite and > 0";
        return false;
    }
    return true;
}

// Convert K/m from (N/m)/amu into (rad/ps)^2 = 1e-24 * (N/m) / (amu * AMU_TO_KG)
inline double force_over_mass_rad_ps2(double K_N_m, double m_amu) {
    return (K_N_m / (m_amu * AMU_TO_KG)) * 1.0e-24;
}

inline std::vector<std::vector<std::complex<double>>> build_dynamical_matrix(
    const PhononCrystalParams& p,
    double q_inv_A) {
    const double qa = q_inv_A * p.lattice_a_A;
    if (!p.is_diatomic) {
        const double km = force_over_mass_rad_ps2(p.spring_K_N_m, p.m1_amu);
        const double d00 = 2.0 * km * (1.0 - std::cos(qa));
        return {{std::complex<double>(d00, 0.0)}};
    }

    const double km1 = force_over_mass_rad_ps2(p.spring_K_N_m, p.m1_amu);
    const double km2 = force_over_mass_rad_ps2(p.spring_K_N_m, p.m2_amu);
    const double k_geo = force_over_mass_rad_ps2(p.spring_K_N_m, std::sqrt(p.m1_amu * p.m2_amu));
    const std::complex<double> phase_m(std::cos(qa), -std::sin(qa)); // exp(-i q a)
    const std::complex<double> off = -k_geo * (std::complex<double>(1.0, 0.0) + phase_m);

    return {
        {std::complex<double>(2.0 * km1, 0.0), off},
        {std::conj(off), std::complex<double>(2.0 * km2, 0.0)}
    };
}

inline double analytical_sound_velocity_m_s(const PhononCrystalParams& p) {
    const double a_m = p.lattice_a_A * ANGSTROM_TO_M;
    if (!p.is_diatomic) {
        return a_m * std::sqrt(p.spring_K_N_m / (p.m1_amu * AMU_TO_KG));
    }
    const double m_sum_kg = (p.m1_amu + p.m2_amu) * AMU_TO_KG;
    return a_m * std::sqrt(p.spring_K_N_m / (2.0 * m_sum_kg));
}

inline PhononVerifyReport verify_phonon_dispersion(const PhononCrystalParams& p,
                                                   const PhononDispersionResult& res,
                                                   double eig_tol = 1e-11,
                                                   double soft_tol = -1e-12,
                                                   double gap_tol = 1e-11,
                                                   double vs_rel_tol = 1e-11) {
    PhononVerifyReport rep{};
    std::string reason;
    if (!is_valid_phonon_params(p, reason)) {
        rep.message = reason;
        return rep;
    }
    if (res.points.size() < 2) {
        rep.message = "Phonon dispersion must contain at least 2 q-points";
        return rep;
    }
    if (!std::isfinite(res.acoustic_max_rad_ps) || !std::isfinite(res.optical_min_rad_ps) ||
        !std::isfinite(res.band_gap_rad_ps) || !std::isfinite(res.sound_velocity_m_s)) {
        rep.message = "Non-finite phonon summary observables";
        return rep;
    }

    const std::size_t nbands = p.is_diatomic ? 2 : 1;
    const double q_bz_max = PI / p.lattice_a_A;

    double max_eig_err = 0.0;
    double max_ortho_err = 0.0;
    double min_w2 = 1.0e300;
    bool has_gamma = false;
    bool has_bz_edge = false;

    for (const auto& pt : res.points) {
        if (!std::isfinite(pt.q_inv_A) || pt.q_inv_A < -1e-12 || pt.q_inv_A > q_bz_max + 1e-12) {
            rep.message = "q-point outside First Brillouin Zone [0, pi/a]";
            return rep;
        }
        if (std::abs(pt.q_inv_A) < 1e-12) {
            has_gamma = true;
        }
        if (std::abs(pt.q_inv_A - q_bz_max) < 1e-12) {
            has_bz_edge = true;
        }

        if (pt.omega2_rad_ps2.size() != nbands || pt.omega_rad_ps.size() != nbands ||
            pt.eigenvectors.size() != nbands) {
            rep.message = "Phonon q-point band count mismatch";
            return rep;
        }

        const auto D = build_dynamical_matrix(p, pt.q_inv_A);

        for (std::size_t b = 0; b < nbands; ++b) {
            const double w2 = pt.omega2_rad_ps2[b];
            const double w = pt.omega_rad_ps[b];
            if (!std::isfinite(w2) || !std::isfinite(w)) {
                rep.message = "Non-finite phonon eigenvalue or frequency";
                return rep;
            }
            if (w2 < min_w2) {
                min_w2 = w2;
            }
            if (w2 < soft_tol) {
                rep.min_omega2_rad_ps2 = min_w2;
                rep.message = "Dynamic instability detected: imaginary soft phonon mode (omega^2 < -1e-12)";
                return rep;
            }
            const double w_expected = std::sqrt(std::max(0.0, w2));
            if (std::abs(w - w_expected) >= eig_tol) {
                rep.message = "Phonon frequency omega inconsistent with sqrt(omega^2)";
                return rep;
            }
            if (b > 0 && pt.omega2_rad_ps2[b] + 1e-12 < pt.omega2_rad_ps2[b - 1]) {
                rep.message = "Phonon branches are not sorted ascending (acoustic <= optical)";
                return rep;
            }

            const auto& vec = pt.eigenvectors[b];
            if (vec.size() != nbands) {
                rep.message = "Phonon eigenvector dimension mismatch";
                return rep;
            }
            double norm2 = 0.0;
            for (std::size_t r = 0; r < nbands; ++r) {
                if (!std::isfinite(vec[r].real()) || !std::isfinite(vec[r].imag())) {
                    rep.message = "Non-finite phonon eigenvector entry";
                    return rep;
                }
                norm2 += std::norm(vec[r]);
            }
            max_ortho_err = std::max(max_ortho_err, std::abs(std::sqrt(norm2) - 1.0));

            // Exact Hermitian eigenpair check: ||D(q) e_k - omega_k^2 e_k||_inf
            for (std::size_t r = 0; r < nbands; ++r) {
                std::complex<double> De(0.0, 0.0);
                for (std::size_t c = 0; c < nbands; ++c) {
                    De += D[r][c] * vec[c];
                }
                const std::complex<double> resid = De - w2 * vec[r];
                max_eig_err = std::max(max_eig_err, std::abs(resid));
            }
        }

        if (nbands == 2) {
            std::complex<double> ip(0.0, 0.0);
            for (std::size_t r = 0; r < 2; ++r) {
                ip += std::conj(pt.eigenvectors[0][r]) * pt.eigenvectors[1][r];
            }
            max_ortho_err = std::max(max_ortho_err, std::abs(ip));
        }
    }

    rep.max_eigenpair_err = max_eig_err;
    rep.max_ortho_err = max_ortho_err;
    rep.min_omega2_rad_ps2 = min_w2;

    if (!has_gamma || !has_bz_edge) {
        rep.message = "Phonon dispersion must include both Gamma (q=0) and BZ boundary (q=pi/a)";
        return rep;
    }
    if (rep.max_ortho_err >= eig_tol) {
        rep.message = "Phonon eigenvectors are not orthonormal (err >= 1e-11)";
        return rep;
    }
    if (rep.max_eigenpair_err >= eig_tol) {
        rep.message = "Dynamical matrix eigenpair residual ||D(q)e - w^2 e||_inf >= 1e-11";
        return rep;
    }

    // Exact analytical optical-acoustic band gap
    if (!p.is_diatomic) {
        rep.oracle_acoustic_max_rad_ps = 2.0 * std::sqrt(force_over_mass_rad_ps2(p.spring_K_N_m, p.m1_amu));
        rep.oracle_optical_min_rad_ps = rep.oracle_acoustic_max_rad_ps;
        rep.oracle_band_gap_rad_ps = 0.0;
    } else {
        const double m_heavy = std::max(p.m1_amu, p.m2_amu);
        const double m_light = std::min(p.m1_amu, p.m2_amu);
        rep.oracle_acoustic_max_rad_ps = std::sqrt(2.0 * force_over_mass_rad_ps2(p.spring_K_N_m, m_heavy));
        rep.oracle_optical_min_rad_ps = std::sqrt(2.0 * force_over_mass_rad_ps2(p.spring_K_N_m, m_light));
        rep.oracle_band_gap_rad_ps = rep.oracle_optical_min_rad_ps - rep.oracle_acoustic_max_rad_ps;
    }

    rep.band_gap_abs_err = std::abs(res.band_gap_rad_ps - rep.oracle_band_gap_rad_ps);
    if (std::abs(res.acoustic_max_rad_ps - rep.oracle_acoustic_max_rad_ps) >= gap_tol ||
        std::abs(res.optical_min_rad_ps - rep.oracle_optical_min_rad_ps) >= gap_tol ||
        rep.band_gap_abs_err >= gap_tol) {
        rep.message = "Optical-acoustic band gap mismatch vs analytical sqrt(2K/m_light) - sqrt(2K/m_heavy)";
        return rep;
    }

    // Exact analytical acoustic sound velocity
    rep.oracle_sound_velocity_m_s = analytical_sound_velocity_m_s(p);
    rep.sound_velocity_rel_err =
        std::abs(res.sound_velocity_m_s - rep.oracle_sound_velocity_m_s) / rep.oracle_sound_velocity_m_s;
    if (rep.sound_velocity_rel_err >= vs_rel_tol) {
        rep.message = "Acoustic sound velocity mismatch vs analytical v_s (rel err >= 1e-11)";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

} // namespace northstar::mat::oracle_v6
