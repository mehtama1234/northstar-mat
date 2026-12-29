#pragma once

#include "md_oracle.hpp"
#include "mlip_dock_oracle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace northstar::mat::oracle_v3 {

using oracle::AtomSystem;
using oracle::K_COULOMB_EV_A;
using oracle::minimum_image;
using oracle_v2::EV_PER_A3_TO_GPA;
using oracle_v2::MLIPParams;

inline constexpr double PI = 3.14159265358979323846;
inline constexpr double INV_SQRT_PI = 0.56418958354775628695;
inline constexpr double MADELUNG_NACL_EXACT = 1.74756459463318219;

// ============================================================================
// 1. 3D Smooth Ewald Summation Electrostatics Oracle
//    U = U_real + U_recip + U_self
//    Exact FP64 real-space erfc(alpha*r)/r + reciprocal k-space structure
//    factor S(k) + self-energy reference.
// ============================================================================

struct EwaldParams {
    double box_L = 22.56; // Cubic periodic box length (A)
    double alpha = 0.35;  // Ewald splitting parameter (1/A)
    double r_cut = 9.0;   // Real-space cutoff (A), must satisfy r_cut < 0.5 * box_L
    int k_max = 7;        // Reciprocal-space integer cutoff: 0 < nx^2+ny^2+nz^2 <= k_max^2
    double eps_r = 1.0;   // Relative dielectric permittivity
};

struct EwaldResult {
    std::vector<double> fx, fy, fz;
    double u_real = 0.0;
    double u_recip = 0.0;
    double u_self = 0.0;
    double potential_energy = 0.0;
};

inline bool is_valid_ewald_system(const AtomSystem& sys, const EwaldParams& p, std::string& reason) {
    if (sys.N == 0) {
        reason = "Empty atom system (N == 0)";
        return false;
    }
    if (sys.x.size() != sys.N || sys.y.size() != sys.N || sys.z.size() != sys.N ||
        sys.q.size() != sys.N) {
        reason = "Inconsistent coordinate or charge vector lengths";
        return false;
    }
    if (!std::isfinite(p.box_L) || p.box_L <= 0.0 ||
        !std::isfinite(p.alpha) || p.alpha <= 0.0 ||
        !std::isfinite(p.r_cut) || p.r_cut <= 0.0 || p.r_cut >= 0.5 * p.box_L ||
        p.k_max < 1 || p.k_max > 32 ||
        !std::isfinite(p.eps_r) || p.eps_r <= 0.0) {
        reason = "Invalid EwaldParams (must be finite, positive, k_max in [1,32], r_cut < box_L/2)";
        return false;
    }
    double q_sum = 0.0;
    for (std::size_t i = 0; i < sys.N; ++i) {
        if (!std::isfinite(sys.x[i]) || !std::isfinite(sys.y[i]) ||
            !std::isfinite(sys.z[i]) || !std::isfinite(sys.q[i])) {
            reason = "Non-finite coordinate or charge detected";
            return false;
        }
        q_sum += sys.q[i];
    }
    if (std::abs(q_sum) >= 1e-12) {
        reason = "System violates charge neutrality (|sum q_i| >= 1e-12)";
        return false;
    }
    return true;
}

// Frozen exact FP64 reference 3D Smooth Ewald Summation
inline EwaldResult compute_ewald_reference(const AtomSystem& sys, const EwaldParams& p) {
    EwaldResult out;
    out.fx.assign(sys.N, 0.0);
    out.fy.assign(sys.N, 0.0);
    out.fz.assign(sys.N, 0.0);

    std::string reason;
    if (!is_valid_ewald_system(sys, p, reason)) {
        out.potential_energy = std::numeric_limits<double>::quiet_NaN();
        return out;
    }

    const double L = p.box_L;
    const double invL = 1.0 / L;
    const double V = L * L * L;
    const double rc2 = p.r_cut * p.r_cut;
    const double alpha = p.alpha;
    const double alpha2 = alpha * alpha;
    const double two_alpha_over_sqrt_pi = 2.0 * alpha * INV_SQRT_PI;
    const double kc = K_COULOMB_EV_A / p.eps_r;

    // 1. Real-space O(N^2) pairwise sum
    double u_real = 0.0;
    for (std::size_t i = 0; i < sys.N; ++i) {
        const double xi = sys.x[i];
        const double yi = sys.y[i];
        const double zi = sys.z[i];
        const double qi = sys.q[i];
        double fxi = 0.0, fyi = 0.0, fzi = 0.0;

        for (std::size_t j = i + 1; j < sys.N; ++j) {
            const double dx = minimum_image(xi - sys.x[j], L, invL);
            const double dy = minimum_image(yi - sys.y[j], L, invL);
            const double dz = minimum_image(zi - sys.z[j], L, invL);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < rc2 && r2 > 0.0) {
                const double r = std::sqrt(r2);
                const double inv_r = 1.0 / r;
                const double inv_r2 = inv_r * inv_r;
                const double ar = alpha * r;
                const double erfc_ar = std::erfc(ar);
                const double exp_mar2 = std::exp(-ar * ar);
                const double qq = kc * qi * sys.q[j];

                u_real += qq * erfc_ar * inv_r;

                const double f_over_r = qq * (erfc_ar * inv_r + two_alpha_over_sqrt_pi * exp_mar2) * inv_r2;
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

    // 2. Reciprocal-space exact k-space structure factor sum
    const double k0 = 2.0 * PI * invL;
    const double inv_4alpha2 = 1.0 / (4.0 * alpha2);
    const double four_pi_over_V = (4.0 * PI) / V;
    const int k2_max = p.k_max * p.k_max;

    double u_recip = 0.0;
    for (int nx = -p.k_max; nx <= p.k_max; ++nx) {
        for (int ny = -p.k_max; ny <= p.k_max; ++ny) {
            for (int nz = -p.k_max; nz <= p.k_max; ++nz) {
                const int n2 = nx * nx + ny * ny + nz * nz;
                if (n2 == 0 || n2 > k2_max) {
                    continue;
                }
                const double kx = k0 * static_cast<double>(nx);
                const double ky = k0 * static_cast<double>(ny);
                const double kz = k0 * static_cast<double>(nz);
                const double k2 = kx * kx + ky * ky + kz * kz;
                const double ak = four_pi_over_V * std::exp(-k2 * inv_4alpha2) / k2;

                double sc = 0.0;
                double ss = 0.0;
                for (std::size_t j = 0; j < sys.N; ++j) {
                    const double kr = kx * sys.x[j] + ky * sys.y[j] + kz * sys.z[j];
                    sc += sys.q[j] * std::cos(kr);
                    ss += sys.q[j] * std::sin(kr);
                }

                u_recip += 0.5 * kc * ak * (sc * sc + ss * ss);

                const double pref = kc * ak;
                for (std::size_t i = 0; i < sys.N; ++i) {
                    const double kr = kx * sys.x[i] + ky * sys.y[i] + kz * sys.z[i];
                    const double fac = pref * sys.q[i] * (std::sin(kr) * sc - std::cos(kr) * ss);
                    out.fx[i] += fac * kx;
                    out.fy[i] += fac * ky;
                    out.fz[i] += fac * kz;
                }
            }
        }
    }

    // 3. Self-energy correction
    double q2_sum = 0.0;
    for (std::size_t i = 0; i < sys.N; ++i) {
        q2_sum += sys.q[i] * sys.q[i];
    }
    const double u_self = -kc * alpha * INV_SQRT_PI * q2_sum;

    out.u_real = u_real;
    out.u_recip = u_recip;
    out.u_self = u_self;
    out.potential_energy = u_real + u_recip + u_self;
    return out;
}

struct EwaldVerifyReport {
    bool passed = false;
    double charge_sum_abs = 0.0;
    double force_linf_err = 0.0;
    double energy_rel_err = 0.0;
    double newton3_linf = 0.0;
    std::string message;
};

inline EwaldVerifyReport verify_ewald(const AtomSystem& sys,
                                      const EwaldParams& p,
                                      const EwaldResult& solver_res,
                                      double force_tol = 1e-11,
                                      double energy_tol = 1e-12,
                                      double newton3_tol = 1e-11) {
    EwaldVerifyReport rep;
    double q_sum = 0.0;
    for (double q : sys.q) {
        q_sum += q;
    }
    rep.charge_sum_abs = std::abs(q_sum);

    std::string reason;
    if (!is_valid_ewald_system(sys, p, reason)) {
        rep.message = reason;
        return rep;
    }
    if (solver_res.fx.size() != sys.N || solver_res.fy.size() != sys.N ||
        solver_res.fz.size() != sys.N || !std::isfinite(solver_res.potential_energy)) {
        rep.message = "Invalid EwaldResult dimensions or non-finite potential energy";
        return rep;
    }

    const EwaldResult ref = compute_ewald_reference(sys, p);

    double max_f_err = 0.0;
    double sum_fx = 0.0, sum_fy = 0.0, sum_fz = 0.0;
    for (std::size_t i = 0; i < sys.N; ++i) {
        if (!std::isfinite(solver_res.fx[i]) || !std::isfinite(solver_res.fy[i]) ||
            !std::isfinite(solver_res.fz[i])) {
            rep.message = "Non-finite Ewald force component";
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
    rep.force_linf_err = max_f_err;
    rep.energy_rel_err = std::abs(solver_res.potential_energy - ref.potential_energy) / u_denom;
    rep.newton3_linf = std::max({std::abs(sum_fx), std::abs(sum_fy), std::abs(sum_fz)});

    if (rep.force_linf_err >= force_tol) {
        rep.message = "Ewald force L_inf mismatch exceeds 1e-11 tolerance";
        return rep;
    }
    if (rep.energy_rel_err >= energy_tol) {
        rep.message = "Ewald potential energy relative mismatch exceeds 1e-12 tolerance";
        return rep;
    }
    if (rep.newton3_linf >= newton3_tol) {
        rep.message = "Ewald Newton 3rd law violation (net force non-zero)";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

struct MadelungVerifyReport {
    bool passed = false;
    double computed_madelung = 0.0;
    double abs_err = 0.0;
    std::string message;
};

inline MadelungVerifyReport verify_madelung_nacl(double reported_madelung,
                                                 double potential_energy_eV,
                                                 std::size_t num_ions,
                                                 double lattice_a_A,
                                                 double eps_r = 1.0,
                                                 double tol = 1e-8) {
    MadelungVerifyReport rep;
    if (num_ions == 0 || !std::isfinite(reported_madelung) || !std::isfinite(potential_energy_eV) ||
        !std::isfinite(lattice_a_A) || lattice_a_A <= 0.0 || !std::isfinite(eps_r) || eps_r <= 0.0) {
        rep.message = "Invalid Madelung parameters";
        return rep;
    }
    const double r0 = 0.5 * lattice_a_A;
    const double kc = K_COULOMB_EV_A / eps_r;
    const double m_from_u = -2.0 * r0 * potential_energy_eV / (kc * static_cast<double>(num_ions));
    rep.computed_madelung = m_from_u;
    rep.abs_err = std::abs(reported_madelung - MADELUNG_NACL_EXACT);
    if (std::abs(reported_madelung - m_from_u) >= 1e-11) {
        rep.message = "Reported Madelung constant inconsistent with Ewald energy";
        return rep;
    }
    if (rep.abs_err >= tol) {
        rep.message = "NaCl rock-salt Madelung constant error exceeds 1e-8 tolerance";
        return rep;
    }
    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

// ============================================================================
// 2. 3D Crystal Elastic Stiffness Tensor (C_11, C_12, C_44) & Born Stability Oracle
//    Independently recomputes C_11, C_12, C_44 from finite-strain virial stress
//    perturbations, checks match < 1e-6 GPa, verifies Born mechanical stability,
//    and verifies exact Voigt-Reuss-Hill K_VRH, G_VRH, Poisson ratio, and
//    Cauchy pressure.
// ============================================================================

enum class CrystalModelType {
    FCC_LJ_ARGON = 0,
    FCC_EAM_MLIP = 1,
    IONIC_ROCKSALT_NACL = 2
};

struct CrystalSpec {
    CrystalModelType model = CrystalModelType::FCC_LJ_ARGON;
    int reps = 3;         // Cubic supercell repeats along x, y, z
    double a0_A = 5.26;   // Cubic conventional lattice parameter (A)
    double rc_A = 7.5;    // Short-range cutoff (A), must be < 0.5 * reps * a0_A
    // FCC LJ Argon parameters
    double lj_epsilon = 0.010323; // eV
    double lj_sigma = 3.405;      // A
    // FCC EAM MLIP parameters
    MLIPParams mlip{};
    // Ionic Rock-Salt NaCl Born-Mayer + Ewald parameters
    double bm_A_eV = 1256.0;      // Born-Mayer repulsive prefactor (eV)
    double bm_rho_A = 0.317;      // Born-Mayer softness length (A)
    double ewald_alpha = 0.42;    // 1/A
    int ewald_kmax = 8;
};

struct ElasticTensorResult {
    double C11_GPa = 0.0;
    double C12_GPa = 0.0;
    double C44_GPa = 0.0;
    double K_VRH_GPa = 0.0;
    double G_VRH_GPa = 0.0;
    double poisson_ratio = 0.0;
    double cauchy_pressure_GPa = 0.0;
    double residual_pressure_GPa = 0.0;
    bool born_stable = false;
};

struct ElasticVerifyReport {
    bool passed = false;
    double max_Cij_err_GPa = 0.0;
    double max_modulus_err_GPa = 0.0;
    bool born_stable = false;
    ElasticTensorResult oracle_tensor{};
    std::string message;
};

inline void build_crystal_fractional(const CrystalSpec& spec,
                                     std::vector<double>& sx,
                                     std::vector<double>& sy,
                                     std::vector<double>& sz,
                                     std::vector<double>& q,
                                     double& L0) {
    sx.clear();
    sy.clear();
    sz.clear();
    q.clear();
    L0 = static_cast<double>(spec.reps) * spec.a0_A;
    const double inv_reps = 1.0 / static_cast<double>(spec.reps);

    if (spec.model == CrystalModelType::IONIC_ROCKSALT_NACL) {
        static constexpr double NACL_BASIS[8][4] = {
            {0.0, 0.0, 0.0, +1.0}, {0.5, 0.5, 0.0, +1.0},
            {0.5, 0.0, 0.5, +1.0}, {0.0, 0.5, 0.5, +1.0},
            {0.5, 0.0, 0.0, -1.0}, {0.0, 0.5, 0.0, -1.0},
            {0.0, 0.0, 0.5, -1.0}, {0.5, 0.5, 0.5, -1.0}
        };
        for (int ix = 0; ix < spec.reps; ++ix) {
            for (int iy = 0; iy < spec.reps; ++iy) {
                for (int iz = 0; iz < spec.reps; ++iz) {
                    for (int b = 0; b < 8; ++b) {
                        sx.push_back((static_cast<double>(ix) + NACL_BASIS[b][0]) * inv_reps);
                        sy.push_back((static_cast<double>(iy) + NACL_BASIS[b][1]) * inv_reps);
                        sz.push_back((static_cast<double>(iz) + NACL_BASIS[b][2]) * inv_reps);
                        q.push_back(NACL_BASIS[b][3]);
                    }
                }
            }
        }
    } else {
        static constexpr double FCC_BASIS[4][3] = {
            {0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}
        };
        for (int ix = 0; ix < spec.reps; ++ix) {
            for (int iy = 0; iy < spec.reps; ++iy) {
                for (int iz = 0; iz < spec.reps; ++iz) {
                    for (int b = 0; b < 4; ++b) {
                        sx.push_back((static_cast<double>(ix) + FCC_BASIS[b][0]) * inv_reps);
                        sy.push_back((static_cast<double>(iy) + FCC_BASIS[b][1]) * inv_reps);
                        sz.push_back((static_cast<double>(iz) + FCC_BASIS[b][2]) * inv_reps);
                        q.push_back(0.0);
                    }
                }
            }
        }
    }
}

// Compute 3x3 symmetric Cauchy stress tensor (in GPa) under strain tensor eps (row-major 3x3)
// Convention: sigma_ab = (1/V) * dU / d(eps_ab) (tension positive, compression negative).
inline std::array<double, 9> compute_crystal_stress_GPa(const CrystalSpec& spec,
                                                        const std::vector<double>& sx,
                                                        const std::vector<double>& sy,
                                                        const std::vector<double>& sz,
                                                        const std::vector<double>& q,
                                                        double L0,
                                                        const std::array<double, 9>& eps) {
    // Deformed box matrix H = (I + eps) * L0
    std::array<double, 9> H{};
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            H[r * 3 + c] = ((r == c ? 1.0 : 0.0) + eps[r * 3 + c]) * L0;
        }
    }
    const double detH =
        H[0] * (H[4] * H[8] - H[5] * H[7]) -
        H[1] * (H[3] * H[8] - H[5] * H[6]) +
        H[2] * (H[3] * H[7] - H[4] * H[6]);
    const double V = std::abs(detH);
    const std::size_t N = sx.size();
    const double rc = spec.rc_A;
    const double rc2 = rc * rc;
    const double inv_rc = 1.0 / rc;

    std::array<double, 9> W{}; // dU / d(eps_ab) in eV

    auto min_img_vec = [&](std::size_t i, std::size_t j, double& dx, double& dy, double& dz) {
        double dsx = sx[i] - sx[j];
        double dsy = sy[i] - sy[j];
        double dsz = sz[i] - sz[j];
        dsx -= std::round(dsx);
        dsy -= std::round(dsy);
        dsz -= std::round(dsz);
        dx = H[0] * dsx + H[1] * dsy + H[2] * dsz;
        dy = H[3] * dsx + H[4] * dsy + H[5] * dsz;
        dz = H[6] * dsx + H[7] * dsy + H[8] * dsz;
    };

    auto accum_pair_virial = [&](double dU_dr_over_r, double dx, double dy, double dz) {
        W[0] += dU_dr_over_r * dx * dx;
        W[1] += dU_dr_over_r * dx * dy;
        W[2] += dU_dr_over_r * dx * dz;
        W[3] += dU_dr_over_r * dy * dx;
        W[4] += dU_dr_over_r * dy * dy;
        W[5] += dU_dr_over_r * dy * dz;
        W[6] += dU_dr_over_r * dz * dx;
        W[7] += dU_dr_over_r * dz * dy;
        W[8] += dU_dr_over_r * dz * dz;
    };

    if (spec.model == CrystalModelType::FCC_LJ_ARGON) {
        // Smooth C^2 cutoff LJ 12-6
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t j = i + 1; j < N; ++j) {
                double dx = 0.0, dy = 0.0, dz = 0.0;
                min_img_vec(i, j, dx, dy, dz);
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < rc2 && r2 > 0.0) {
                    const double r = std::sqrt(r2);
                    const double inv_r = 1.0 / r;
                    const double sr = spec.lj_sigma * inv_r;
                    const double sr2 = sr * sr;
                    const double sr6 = sr2 * sr2 * sr2;
                    const double sr12 = sr6 * sr6;
                    const double u0 = 4.0 * spec.lj_epsilon * (sr12 - sr6);
                    const double du0 = -24.0 * spec.lj_epsilon * inv_r * (2.0 * sr12 - sr6);
                    double fc = 0.0, dfc = 0.0;
                    oracle_v2::mlip_cutoff(r, inv_rc, fc, dfc);
                    const double dU_dr = du0 * fc + u0 * dfc;
                    accum_pair_virial(dU_dr * inv_r, dx, dy, dz);
                }
            }
        }
    } else if (spec.model == CrystalModelType::FCC_EAM_MLIP) {
        // Two-pass exact EAM / Behler-Parrinello MLIP virial stress
        const MLIPParams& mp = spec.mlip;
        const double mrc = mp.rc;
        const double mrc2 = mrc * mrc;
        const double inv_mrc = 1.0 / mrc;
        std::vector<double> rho(N, 0.0);
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t j = i + 1; j < N; ++j) {
                double dx = 0.0, dy = 0.0, dz = 0.0;
                min_img_vec(i, j, dx, dy, dz);
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < mrc2 && r2 > 0.0) {
                    const double r = std::sqrt(r2);
                    double fc = 0.0, dfc = 0.0;
                    oracle_v2::mlip_cutoff(r, inv_mrc, fc, dfc);
                    const double drs = r - mp.bp_rs;
                    const double psi = std::exp(-mp.bp_eta * drs * drs) * fc;
                    rho[i] += psi;
                    rho[j] += psi;
                }
            }
        }
        std::vector<double> dF(N, 0.0);
        for (std::size_t i = 0; i < N; ++i) {
            dF[i] = oracle_v2::mlip_embedding_deriv(rho[i], mp);
        }
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t j = i + 1; j < N; ++j) {
                double dx = 0.0, dy = 0.0, dz = 0.0;
                min_img_vec(i, j, dx, dy, dz);
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < mrc2 && r2 > 0.0) {
                    const double r = std::sqrt(r2);
                    const double inv_r = 1.0 / r;
                    double fc = 0.0, dfc = 0.0;
                    oracle_v2::mlip_cutoff(r, inv_mrc, fc, dfc);
                    const double e1 = std::exp(-mp.pair_alpha * (r - mp.pair_r0));
                    const double e2 = e1 * e1;
                    const double phi0 = mp.pair_De * (e2 - 2.0 * e1);
                    const double dphi0 = -2.0 * mp.pair_alpha * mp.pair_De * (e2 - e1);
                    const double dphi = dphi0 * fc + phi0 * dfc;
                    const double drs = r - mp.bp_rs;
                    const double g_bp = std::exp(-mp.bp_eta * drs * drs);
                    const double dpsi = g_bp * (-2.0 * mp.bp_eta * drs * fc + dfc);
                    const double dU_dr = dphi + (dF[i] + dF[j]) * dpsi;
                    accum_pair_virial(dU_dr * inv_r, dx, dy, dz);
                }
            }
        }
    } else {
        // Ionic Rock-Salt NaCl: Smooth Born-Mayer repulsion + Exact Triclinic 3D Ewald
        const double alpha = spec.ewald_alpha;
        const double alpha2 = alpha * alpha;
        const double two_alpha_over_sqrt_pi = 2.0 * alpha * INV_SQRT_PI;
        const double inv_bm_rho = 1.0 / spec.bm_rho_A;

        // Real-space (Born-Mayer + Ewald real)
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t j = i + 1; j < N; ++j) {
                double dx = 0.0, dy = 0.0, dz = 0.0;
                min_img_vec(i, j, dx, dy, dz);
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < rc2 && r2 > 0.0) {
                    const double r = std::sqrt(r2);
                    const double inv_r = 1.0 / r;
                    const double inv_r2 = inv_r * inv_r;
                    double dU_dr_over_r = 0.0;

                    // Born-Mayer short-range repulsion with smooth C^2 cutoff
                    double fc = 0.0, dfc = 0.0;
                    oracle_v2::mlip_cutoff(r, inv_rc, fc, dfc);
                    const double u_bm = spec.bm_A_eV * std::exp(-r * inv_bm_rho);
                    const double du_bm = -u_bm * inv_bm_rho;
                    dU_dr_over_r += (du_bm * fc + u_bm * dfc) * inv_r;

                    // Ewald real-space electrostatic contribution
                    const double ar = alpha * r;
                    const double erfc_ar = std::erfc(ar);
                    const double exp_mar2 = std::exp(-ar * ar);
                    const double qq = K_COULOMB_EV_A * q[i] * q[j];
                    // dU_real / dr = -qq * (erfc(ar)/r^2 + (2*alpha/sqrt(pi))*exp(-ar^2)/r)
                    dU_dr_over_r -= qq * (erfc_ar * inv_r + two_alpha_over_sqrt_pi * exp_mar2) * inv_r2;

                    accum_pair_virial(dU_dr_over_r, dx, dy, dz);
                }
            }
        }

        // Reciprocal-space exact triclinic Ewald stress tensor
        // B = 2*pi * (H^-1)^T
        const double inv_det = 1.0 / detH;
        // Cofactor matrix of H gives (H^-1)^T * detH
        std::array<double, 9> B{};
        B[0] = 2.0 * PI * (H[4] * H[8] - H[5] * H[7]) * inv_det;
        B[1] = 2.0 * PI * (H[5] * H[6] - H[3] * H[8]) * inv_det;
        B[2] = 2.0 * PI * (H[3] * H[7] - H[4] * H[6]) * inv_det;
        B[3] = 2.0 * PI * (H[2] * H[7] - H[1] * H[8]) * inv_det;
        B[4] = 2.0 * PI * (H[0] * H[8] - H[2] * H[6]) * inv_det;
        B[5] = 2.0 * PI * (H[1] * H[6] - H[0] * H[7]) * inv_det;
        B[6] = 2.0 * PI * (H[1] * H[5] - H[2] * H[4]) * inv_det;
        B[7] = 2.0 * PI * (H[2] * H[3] - H[0] * H[5]) * inv_det;
        B[8] = 2.0 * PI * (H[0] * H[4] - H[1] * H[3]) * inv_det;

        const double inv_4alpha2 = 1.0 / (4.0 * alpha2);
        const double inv_2alpha2 = 1.0 / (2.0 * alpha2);
        const double four_pi_over_V = (4.0 * PI) / V;
        const int kmax = spec.ewald_kmax;
        const int k2_max = kmax * kmax;

        for (int nx = -kmax; nx <= kmax; ++nx) {
            for (int ny = -kmax; ny <= kmax; ++ny) {
                for (int nz = -kmax; nz <= kmax; ++nz) {
                    const int n2 = nx * nx + ny * ny + nz * nz;
                    if (n2 == 0 || n2 > k2_max) {
                        continue;
                    }
                    const double dnx = static_cast<double>(nx);
                    const double dny = static_cast<double>(ny);
                    const double dnz = static_cast<double>(nz);
                    const double kx = B[0] * dnx + B[1] * dny + B[2] * dnz;
                    const double ky = B[3] * dnx + B[4] * dny + B[5] * dnz;
                    const double kz = B[6] * dnx + B[7] * dny + B[8] * dnz;
                    const double k2 = kx * kx + ky * ky + kz * kz;
                    const double ak = four_pi_over_V * std::exp(-k2 * inv_4alpha2) / k2;

                    double sc = 0.0, ss = 0.0;
                    for (std::size_t j = 0; j < N; ++j) {
                        const double phase = 2.0 * PI * (dnx * sx[j] + dny * sy[j] + dnz * sz[j]);
                        sc += q[j] * std::cos(phase);
                        ss += q[j] * std::sin(phase);
                    }
                    const double s2 = sc * sc + ss * ss;
                    const double u_k = 0.5 * K_COULOMB_EV_A * ak * s2;
                    const double coeff = 2.0 / k2 + inv_2alpha2;

                    const double kv[3] = {kx, ky, kz};
                    for (int a = 0; a < 3; ++a) {
                        for (int b = 0; b < 3; ++b) {
                            const double delta_ab = (a == b) ? 1.0 : 0.0;
                            W[a * 3 + b] += u_k * (-delta_ab + coeff * kv[a] * kv[b]);
                        }
                    }
                }
            }
        }
    }

    std::array<double, 9> sigma_GPa{};
    const double scale = EV_PER_A3_TO_GPA / V;
    for (int k = 0; k < 9; ++k) {
        sigma_GPa[k] = W[k] * scale;
    }
    return sigma_GPa;
}

inline ElasticTensorResult compute_elastic_tensor_reference(const CrystalSpec& spec,
                                                            double strain_delta = 1e-5) {
    ElasticTensorResult res{};
    std::vector<double> sx, sy, sz, q;
    double L0 = 0.0;
    build_crystal_fractional(spec, sx, sy, sz, q, L0);

    const std::array<double, 9> eps0 = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    const auto s0 = compute_crystal_stress_GPa(spec, sx, sy, sz, q, L0, eps0);
    res.residual_pressure_GPa = -(s0[0] + s0[4] + s0[8]) / 3.0;

    // Uniaxial strain +-delta along x -> C11 and C12
    std::array<double, 9> ep_x = eps0;
    std::array<double, 9> em_x = eps0;
    ep_x[0] = +strain_delta;
    em_x[0] = -strain_delta;
    const auto sp_x = compute_crystal_stress_GPa(spec, sx, sy, sz, q, L0, ep_x);
    const auto sm_x = compute_crystal_stress_GPa(spec, sx, sy, sz, q, L0, em_x);

    res.C11_GPa = (sp_x[0] - sm_x[0]) / (2.0 * strain_delta);
    res.C12_GPa = 0.5 * ((sp_x[4] - sm_x[4]) + (sp_x[8] - sm_x[8])) / (2.0 * strain_delta);

    // Engineering shear strain gamma_xy = +-delta -> eps_xy = eps_yx = +-delta/2 -> C44
    std::array<double, 9> ep_s = eps0;
    std::array<double, 9> em_s = eps0;
    ep_s[1] = +0.5 * strain_delta;
    ep_s[3] = +0.5 * strain_delta;
    em_s[1] = -0.5 * strain_delta;
    em_s[3] = -0.5 * strain_delta;
    const auto sp_s = compute_crystal_stress_GPa(spec, sx, sy, sz, q, L0, ep_s);
    const auto sm_s = compute_crystal_stress_GPa(spec, sx, sy, sz, q, L0, em_s);

    res.C44_GPa = (sp_s[1] - sm_s[1]) / (2.0 * strain_delta);

    // Born mechanical stability criteria for cubic crystals
    res.born_stable = ((res.C11_GPa - res.C12_GPa) > 0.0) &&
                      ((res.C11_GPa + 2.0 * res.C12_GPa) > 0.0) &&
                      (res.C44_GPa > 0.0);

    // Voigt-Reuss-Hill moduli, Poisson ratio, and Cauchy pressure
    res.K_VRH_GPa = (res.C11_GPa + 2.0 * res.C12_GPa) / 3.0;
    if (res.born_stable) {
        const double G_V = (res.C11_GPa - res.C12_GPa + 3.0 * res.C44_GPa) / 5.0;
        const double G_R = (5.0 * (res.C11_GPa - res.C12_GPa) * res.C44_GPa) /
                           (4.0 * res.C44_GPa + 3.0 * (res.C11_GPa - res.C12_GPa));
        res.G_VRH_GPa = 0.5 * (G_V + G_R);
        res.poisson_ratio = (3.0 * res.K_VRH_GPa - 2.0 * res.G_VRH_GPa) /
                            (2.0 * (3.0 * res.K_VRH_GPa + res.G_VRH_GPa));
    } else {
        res.G_VRH_GPa = 0.0;
        res.poisson_ratio = 0.0;
    }
    res.cauchy_pressure_GPa = res.C12_GPa - res.C44_GPa;
    return res;
}

inline ElasticVerifyReport verify_elastic_tensor(const CrystalSpec& spec,
                                                 const ElasticTensorResult& candidate,
                                                 double tol_GPa = 1e-6,
                                                 double strain_delta = 1e-5) {
    ElasticVerifyReport rep;
    if (spec.reps < 1 || !std::isfinite(spec.a0_A) || spec.a0_A <= 0.0 ||
        !std::isfinite(spec.rc_A) || spec.rc_A <= 0.0 ||
        spec.rc_A >= 0.5 * static_cast<double>(spec.reps) * spec.a0_A) {
        rep.message = "Invalid CrystalSpec geometry (rc must be < box_L / 2)";
        return rep;
    }
    if (!std::isfinite(candidate.C11_GPa) || !std::isfinite(candidate.C12_GPa) ||
        !std::isfinite(candidate.C44_GPa) || !std::isfinite(candidate.K_VRH_GPa) ||
        !std::isfinite(candidate.G_VRH_GPa) || !std::isfinite(candidate.poisson_ratio) ||
        !std::isfinite(candidate.cauchy_pressure_GPa)) {
        rep.message = "Non-finite elastic tensor values";
        return rep;
    }

    const ElasticTensorResult ref = compute_elastic_tensor_reference(spec, strain_delta);
    rep.oracle_tensor = ref;
    rep.born_stable = ref.born_stable;

    // Check Born mechanical stability first (rejects unstable crystals!)
    const bool cand_born = ((candidate.C11_GPa - candidate.C12_GPa) > 0.0) &&
                           ((candidate.C11_GPa + 2.0 * candidate.C12_GPa) > 0.0) &&
                           (candidate.C44_GPa > 0.0);
    if (!cand_born || !ref.born_stable) {
        rep.message = "Crystal fails Born mechanical stability criteria (C11-C12>0, C11+2C12>0, C44>0)";
        return rep;
    }

    rep.max_Cij_err_GPa = std::max({
        std::abs(candidate.C11_GPa - ref.C11_GPa),
        std::abs(candidate.C12_GPa - ref.C12_GPa),
        std::abs(candidate.C44_GPa - ref.C44_GPa)
    });
    if (rep.max_Cij_err_GPa >= tol_GPa) {
        rep.message = "Elastic constants (C11, C12, C44) mismatch exceeds 1e-6 GPa tolerance";
        return rep;
    }

    const double k_err = std::abs(candidate.K_VRH_GPa - ref.K_VRH_GPa);
    const double g_err = std::abs(candidate.G_VRH_GPa - ref.G_VRH_GPa);
    const double cp_err = std::abs(candidate.cauchy_pressure_GPa - ref.cauchy_pressure_GPa);
    const double nu_err = std::abs(candidate.poisson_ratio - ref.poisson_ratio);
    rep.max_modulus_err_GPa = std::max({k_err, g_err, cp_err});

    if (rep.max_modulus_err_GPa >= tol_GPa || nu_err >= 1e-6) {
        rep.message = "VRH moduli (K_VRH, G_VRH), Poisson ratio, or Cauchy pressure mismatch";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

// ============================================================================
// 3. Retrosynthesis Pathway & Exact Stoichiometry Oracle
//    Verifies every step exists in the library, satisfies exact atom & mass
//    balance, starts only from commercial feedstocks, reaches the target
//    molecule, and matches exact cumulative yield prod(y_i) and total cost
//    sum(c_i) (< 1e-12).
// ============================================================================

struct Formula {
    int C = 0;
    int H = 0;
    int N = 0;
    int O = 0;
    int F = 0;
    int P = 0;
    int S = 0;
    int Li = 0;
    int Cl = 0;
    int B = 0;

    bool is_nonnegative() const {
        return C >= 0 && H >= 0 && N >= 0 && O >= 0 && F >= 0 &&
               P >= 0 && S >= 0 && Li >= 0 && Cl >= 0 && B >= 0;
    }

    double molar_mass() const {
        return 12.011 * C + 1.008 * H + 14.007 * N + 15.999 * O + 18.998 * F +
               30.974 * P + 32.060 * S + 6.941 * Li + 35.450 * Cl + 10.810 * B;
    }

    Formula operator+(const Formula& o) const {
        return {C + o.C, H + o.H, N + o.N, O + o.O, F + o.F,
                P + o.P, S + o.S, Li + o.Li, Cl + o.Cl, B + o.B};
    }

    Formula scaled(int k) const {
        return {C * k, H * k, N * k, O * k, F * k,
                P * k, S * k, Li * k, Cl * k, B * k};
    }

    bool operator==(const Formula& o) const {
        return C == o.C && H == o.H && N == o.N && O == o.O && F == o.F &&
               P == o.P && S == o.S && Li == o.Li && Cl == o.Cl && B == o.B;
    }
};

struct MoleculeNode {
    int id = -1;
    std::string name;
    Formula formula{};
    bool is_commercial = false;
};

struct ReactionStep {
    int id = -1;
    std::string name;
    std::vector<std::pair<int, int>> reactants; // (molecule_id, stoichiometric_coeff >= 1)
    int product_id = -1;
    int product_stoich = 1;
    Formula byproduct_formula{}; // Stoichiometric leaving group / byproduct for exact atom balance
    double yield = 0.0;          // Fractional yield in (0, 1]
    double cost_usd = 0.0;       // Step + reagent cost c_i >= 0
};

struct ReactionLibrary {
    std::vector<MoleculeNode> molecules;
    std::vector<ReactionStep> reactions;
};

struct SynthesisRoute {
    int target_id = -1;
    std::vector<int> reaction_ids; // Topological execution order from commercial feedstocks -> target
    double reported_cumulative_yield = 0.0;
    double reported_total_cost_usd = 0.0;
};

struct RetroVerifyReport {
    bool passed = false;
    double oracle_cumulative_yield = 0.0;
    double oracle_total_cost_usd = 0.0;
    double yield_abs_err = 0.0;
    double cost_abs_err = 0.0;
    int steps_verified = 0;
    bool atom_balance_ok = false;
    std::string message;
};

inline RetroVerifyReport verify_retrosynthesis_route(const ReactionLibrary& lib,
                                                     const SynthesisRoute& route,
                                                     double tol = 1e-12) {
    RetroVerifyReport rep;
    if (route.reaction_ids.empty()) {
        rep.message = "Synthesis route is empty";
        return rep;
    }
    if (!std::isfinite(route.reported_cumulative_yield) ||
        !std::isfinite(route.reported_total_cost_usd)) {
        rep.message = "Non-finite reported yield or cost";
        return rep;
    }

    std::unordered_map<int, const MoleculeNode*> mol_map;
    mol_map.reserve(lib.molecules.size());
    std::unordered_set<int> available;
    for (const auto& m : lib.molecules) {
        if (!m.formula.is_nonnegative()) {
            rep.message = "Library contains molecule with negative atom count";
            return rep;
        }
        mol_map[m.id] = &m;
        if (m.is_commercial) {
            available.insert(m.id);
        }
    }
    if (mol_map.find(route.target_id) == mol_map.end()) {
        rep.message = "Target molecule ID does not exist in library";
        return rep;
    }

    std::unordered_map<int, const ReactionStep*> rxn_map;
    rxn_map.reserve(lib.reactions.size());
    for (const auto& r : lib.reactions) {
        rxn_map[r.id] = &r;
    }

    std::unordered_set<int> used_rxns;
    double cum_yield = 1.0;
    double tot_cost = 0.0;
    int last_product = -1;

    for (int rid : route.reaction_ids) {
        auto it = rxn_map.find(rid);
        if (it == rxn_map.end()) {
            rep.message = "Proposed reaction step ID does not exist in reaction library";
            return rep;
        }
        if (!used_rxns.insert(rid).second) {
            rep.message = "Duplicate reaction step detected in synthesis route";
            return rep;
        }
        const ReactionStep& rxn = *(it->second);
        if (rxn.reactants.empty() || rxn.product_stoich < 1 ||
            !std::isfinite(rxn.yield) || rxn.yield <= 0.0 || rxn.yield > 1.0 ||
            !std::isfinite(rxn.cost_usd) || rxn.cost_usd < 0.0 ||
            !rxn.byproduct_formula.is_nonnegative()) {
            rep.message = "Invalid reaction step parameters (yield/cost/stoichiometry)";
            return rep;
        }
        auto pit = mol_map.find(rxn.product_id);
        if (pit == mol_map.end()) {
            rep.message = "Reaction product ID does not exist in library";
            return rep;
        }

        // Verify all reactants are commercial feedstocks or already synthesized
        Formula lhs{};
        for (const auto& [mid, stoich] : rxn.reactants) {
            if (stoich < 1) {
                rep.message = "Non-positive reactant stoichiometric coefficient";
                return rep;
            }
            auto mit = mol_map.find(mid);
            if (mit == mol_map.end()) {
                rep.message = "Reaction reactant ID does not exist in library";
                return rep;
            }
            if (available.find(mid) == available.end()) {
                rep.message = "Reactant is neither a commercial feedstock nor produced by an earlier step";
                return rep;
            }
            lhs = lhs + mit->second->formula.scaled(stoich);
        }

        // Verify exact atom & mass balance
        const Formula rhs = pit->second->formula.scaled(rxn.product_stoich) + rxn.byproduct_formula;
        if (!(lhs == rhs) || std::abs(lhs.molar_mass() - rhs.molar_mass()) >= 1e-12) {
            rep.message = "Reaction violates exact atom/mass stoichiometric balance";
            return rep;
        }

        cum_yield *= rxn.yield;
        tot_cost += rxn.cost_usd;
        available.insert(rxn.product_id);
        last_product = rxn.product_id;
        ++rep.steps_verified;
    }

    if (last_product != route.target_id || available.find(route.target_id) == available.end()) {
        rep.message = "Synthesis route does not reach the target molecule";
        return rep;
    }

    rep.atom_balance_ok = true;
    rep.oracle_cumulative_yield = cum_yield;
    rep.oracle_total_cost_usd = tot_cost;
    rep.yield_abs_err = std::abs(route.reported_cumulative_yield - cum_yield);
    rep.cost_abs_err = std::abs(route.reported_total_cost_usd - tot_cost);

    if (rep.yield_abs_err >= tol) {
        rep.message = "Reported cumulative yield does not match exact prod(y_i) within 1e-12";
        return rep;
    }
    if (rep.cost_abs_err >= tol) {
        rep.message = "Reported total cost does not match exact sum(c_i) within 1e-12";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

} // namespace northstar::mat::oracle_v3
