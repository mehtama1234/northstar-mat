#pragma once

#include "md_oracle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace northstar::mat::oracle_v4 {

using oracle::minimum_image;

inline constexpr double PI = 3.14159265358979323846;
inline constexpr double KB_EV_PER_K = 8.617333262e-5;       // Boltzmann constant (eV/K)
inline constexpr double KB_J_PER_K = 1.380649e-23;          // Exact SI Boltzmann constant (J/K)
inline constexpr double BAR_A3_TO_J = 1.0e-25;              // 1 bar * 1 A^3 = 1e5 Pa * 1e-30 m^3 = 1e-25 J

// ============================================================================
// 1. Self-Consistent Field (SCF) Kohn-Sham / Hartree-Hubbard Electronic
//    Structure Oracle
//    Independently rebuilds H(n) from reported site electron density n,
//    verifies exact eigenpairs (||H(n)*psi_k - eps_k*psi_k||_inf < 1e-10),
//    wavefunction orthonormality (||Psi^T Psi - I||_inf < 1e-10),
//    total electron count (|sum n_i - N_e| < 1e-11),
//    SCF fixed-point consistency (||n_out(Psi) - n||_inf < 1e-9),
//    and exact HOMO-LUMO band gap eps_LUMO - eps_HOMO.
// ============================================================================

struct SCFSystem {
    std::size_t N = 0;                 // Number of tight-binding / Kohn-Sham sites
    int n_electrons = 0;               // Total electrons (must be even, 2 <= N_e <= 2*N - 2)
    std::vector<double> H0;            // N*N symmetric core Hamiltonian (eV), row-major
    std::vector<double> U_onsite;      // N on-site Hubbard/Hartree parameters (eV)
    std::vector<double> V_coulomb;     // N*N symmetric inter-site screened Coulomb matrix (eV)
    std::vector<double> n_ref;         // N neutral reference site densities
    double xc_alpha = 0.0;             // Local Slater/LDA-like exchange-correlation strength (eV)
};

struct SCFResult {
    std::vector<double> n;             // N converged site electron densities
    std::vector<double> eigenvalues;   // N eigenvalues sorted ascending (eV)
    std::vector<double> eigenvectors;  // N*N eigenvectors stored column-contiguous: psi_k[i] = eigenvectors[k*N + i]
    double homo_eV = 0.0;
    double lumo_eV = 0.0;
    double band_gap_eV = 0.0;
    double total_energy_eV = 0.0;
    int iterations = 0;
};

struct SCFVerifyReport {
    bool passed = false;
    double eigenpair_linf_err = 0.0;
    double ortho_linf_err = 0.0;
    double electron_count_err = 0.0;
    double scf_residual_linf = 0.0;
    double band_gap_err = 0.0;
    double oracle_homo_eV = 0.0;
    double oracle_lumo_eV = 0.0;
    double oracle_band_gap_eV = 0.0;
    std::string message;
};

inline bool is_valid_scf_system(const SCFSystem& sys, std::string& reason) {
    const std::size_t N = sys.N;
    if (N < 2) {
        reason = "SCFSystem must have N >= 2 sites";
        return false;
    }
    if (sys.n_electrons < 2 || (sys.n_electrons % 2) != 0 ||
        static_cast<std::size_t>(sys.n_electrons) > 2 * N - 2) {
        reason = "SCFSystem n_electrons must be even and in [2, 2*N - 2]";
        return false;
    }
    if (sys.H0.size() != N * N || sys.U_onsite.size() != N ||
        sys.V_coulomb.size() != N * N || sys.n_ref.size() != N) {
        reason = "Inconsistent SCFSystem array dimensions";
        return false;
    }
    if (!std::isfinite(sys.xc_alpha) || sys.xc_alpha < 0.0) {
        reason = "Invalid xc_alpha (must be finite and >= 0)";
        return false;
    }
    for (std::size_t i = 0; i < N; ++i) {
        if (!std::isfinite(sys.U_onsite[i]) || sys.U_onsite[i] < 0.0 ||
            !std::isfinite(sys.n_ref[i]) || sys.n_ref[i] < 0.0) {
            reason = "Invalid U_onsite or n_ref entry";
            return false;
        }
        for (std::size_t j = 0; j < N; ++j) {
            const double hij = sys.H0[i * N + j];
            const double hji = sys.H0[j * N + i];
            const double vij = sys.V_coulomb[i * N + j];
            const double vji = sys.V_coulomb[j * N + i];
            if (!std::isfinite(hij) || !std::isfinite(vij)) {
                reason = "Non-finite entry in H0 or V_coulomb";
                return false;
            }
            if (std::abs(hij - hji) > 1e-12 || std::abs(vij - vji) > 1e-12) {
                reason = "H0 or V_coulomb is not symmetric";
                return false;
            }
        }
    }
    return true;
}

// Independently build Kohn-Sham / Hartree-Hubbard effective Hamiltonian H(n)
inline std::vector<double> build_ks_hamiltonian(const SCFSystem& sys,
                                                const std::vector<double>& n) {
    const std::size_t N = sys.N;
    std::vector<double> H = sys.H0;
    std::vector<double> dn(N, 0.0);
    for (std::size_t i = 0; i < N; ++i) {
        dn[i] = n[i] - sys.n_ref[i];
    }
    for (std::size_t i = 0; i < N; ++i) {
        double v_hartree = 0.5 * sys.U_onsite[i] * dn[i];
        const double* v_row = &sys.V_coulomb[i * N];
        for (std::size_t j = 0; j < N; ++j) {
            v_hartree += v_row[j] * dn[j];
        }
        double v_xc = 0.0;
        if (sys.xc_alpha > 0.0) {
            const double ni_clamped = std::max(n[i], 1e-12);
            const double nr_clamped = std::max(sys.n_ref[i], 1e-12);
            v_xc = -sys.xc_alpha * (std::cbrt(ni_clamped) - std::cbrt(nr_clamped));
        }
        H[i * N + i] += v_hartree + v_xc;
    }
    return H;
}

inline SCFVerifyReport verify_scf(const SCFSystem& sys,
                                  const SCFResult& res,
                                  double eigenpair_tol = 1e-10,
                                  double ortho_tol = 1e-10,
                                  double electron_tol = 1e-11,
                                  double scf_tol = 1e-9,
                                  double gap_tol = 1e-10) {
    SCFVerifyReport rep;
    std::string reason;
    if (!is_valid_scf_system(sys, reason)) {
        rep.message = reason;
        return rep;
    }

    const std::size_t N = sys.N;
    const std::size_t n_occ = static_cast<std::size_t>(sys.n_electrons / 2);

    if (res.n.size() != N || res.eigenvalues.size() != N || res.eigenvectors.size() != N * N) {
        rep.message = "Invalid SCFResult vector dimensions";
        return rep;
    }
    if (!std::isfinite(res.homo_eV) || !std::isfinite(res.lumo_eV) ||
        !std::isfinite(res.band_gap_eV) || !std::isfinite(res.total_energy_eV)) {
        rep.message = "Non-finite scalar field in SCFResult";
        return rep;
    }

    double n_sum = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        if (!std::isfinite(res.n[i]) || res.n[i] < -1e-12 || !std::isfinite(res.eigenvalues[i])) {
            rep.message = "Non-finite or negative electron density / non-finite eigenvalue";
            return rep;
        }
        n_sum += res.n[i];
    }
    for (std::size_t idx = 0; idx < N * N; ++idx) {
        if (!std::isfinite(res.eigenvectors[idx])) {
            rep.message = "Non-finite eigenvector component";
            return rep;
        }
    }

    // Check eigenvalues sorted ascending
    for (std::size_t k = 1; k < N; ++k) {
        if (res.eigenvalues[k] + 1e-12 < res.eigenvalues[k - 1]) {
            rep.message = "Eigenvalues are not sorted in ascending order";
            return rep;
        }
    }

    // 1. Total electron count check
    rep.electron_count_err = std::abs(n_sum - static_cast<double>(sys.n_electrons));
    if (rep.electron_count_err >= electron_tol) {
        rep.message = "Total electron count mismatch (|sum n_i - N_e| >= 1e-11)";
        return rep;
    }

    // 2. Independently rebuild H(n) and verify exact eigenpairs
    const std::vector<double> H = build_ks_hamiltonian(sys, res.n);
    double max_eig_err = 0.0;
    for (std::size_t k = 0; k < N; ++k) {
        const double* psi_k = &res.eigenvectors[k * N];
        const double eps_k = res.eigenvalues[k];
        for (std::size_t i = 0; i < N; ++i) {
            const double* h_row = &H[i * N];
            double h_psi = 0.0;
            for (std::size_t j = 0; j < N; ++j) {
                h_psi += h_row[j] * psi_k[j];
            }
            const double err = std::abs(h_psi - eps_k * psi_k[i]);
            if (err > max_eig_err) {
                max_eig_err = err;
            }
        }
    }
    rep.eigenpair_linf_err = max_eig_err;
    if (rep.eigenpair_linf_err >= eigenpair_tol) {
        rep.message = "Eigenpair residual ||H(n)*psi_k - eps_k*psi_k||_inf exceeds 1e-10";
        return rep;
    }

    // 3. Wavefunction orthonormality ||Psi^T Psi - I||_inf
    double max_ortho_err = 0.0;
    for (std::size_t a = 0; a < N; ++a) {
        const double* psi_a = &res.eigenvectors[a * N];
        for (std::size_t b = a; b < N; ++b) {
            const double* psi_b = &res.eigenvectors[b * N];
            double dot = 0.0;
            for (std::size_t i = 0; i < N; ++i) {
                dot += psi_a[i] * psi_b[i];
            }
            const double target = (a == b) ? 1.0 : 0.0;
            const double err = std::abs(dot - target);
            if (err > max_ortho_err) {
                max_ortho_err = err;
            }
        }
    }
    rep.ortho_linf_err = max_ortho_err;
    if (rep.ortho_linf_err >= ortho_tol) {
        rep.message = "Wavefunction orthonormality ||Psi^T Psi - I||_inf exceeds 1e-10";
        return rep;
    }

    // 4. SCF fixed-point consistency ||n_out(Psi) - n||_inf < 1e-9
    double max_scf_err = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        double n_out_i = 0.0;
        for (std::size_t k = 0; k < n_occ; ++k) {
            const double c = res.eigenvectors[k * N + i];
            n_out_i += 2.0 * c * c;
        }
        const double err = std::abs(n_out_i - res.n[i]);
        if (err > max_scf_err) {
            max_scf_err = err;
        }
    }
    rep.scf_residual_linf = max_scf_err;
    if (rep.scf_residual_linf >= scf_tol) {
        rep.message = "SCF fixed-point residual ||n_out(Psi) - n||_inf exceeds 1e-9";
        return rep;
    }

    // 5. Exact HOMO-LUMO band gap verification
    rep.oracle_homo_eV = res.eigenvalues[n_occ - 1];
    rep.oracle_lumo_eV = res.eigenvalues[n_occ];
    rep.oracle_band_gap_eV = rep.oracle_lumo_eV - rep.oracle_homo_eV;
    rep.band_gap_err = std::max({
        std::abs(res.homo_eV - rep.oracle_homo_eV),
        std::abs(res.lumo_eV - rep.oracle_lumo_eV),
        std::abs(res.band_gap_eV - rep.oracle_band_gap_eV)
    });
    if (rep.band_gap_err >= gap_tol) {
        rep.message = "HOMO, LUMO, or band gap mismatch exceeds 1e-10 eV";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

// ============================================================================
// 2. Climbing-Image Nudged Elastic Band (CI-NEB) Transition-State Barrier Oracle
//    Given a 3D solid-state Li+ hopping potential landscape V(r) and an M-image
//    Minimum Energy Path (MEP), independently evaluates V(r_m), analytical
//    -grad V(r_m), and analytical Hessian Hess(V(r_m)). Verifies:
//      - Endpoints sit at true local minima (||grad V||_inf < 1e-7, Hess > 0)
//      - Climbing-image saddle has ||grad V(r_saddle)||_inf < 1e-6
//      - Negative curvature along path tangent & exact index-1 saddle
//      - Exact migration barrier E_a = V(r_saddle) - V(r_start) (< 1e-9 eV)
// ============================================================================

struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

struct FrameworkSite {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    double amplitude_eV = 0.0; // Positive repulsive bottleneck or negative trapping pocket
    double width_A = 0.8;      // Gaussian width sigma (A)
};

struct LiHoppingPES {
    std::string name;
    double hop_length_A = 3.2;     // Distance between adjacent Li+ lattice sites along x (A)
    double periodic_v0_eV = 0.24;  // Base periodic channel hopping amplitude (eV)
    double k_y_eV_A2 = 0.80;       // Transverse confinement stiffness along y (eV/A^2)
    double k_z_eV_A2 = 0.85;       // Transverse confinement stiffness along z (eV/A^2)
    double tilt_eV_A = 0.0;        // Optional linear site asymmetry (eV/A)
    std::vector<FrameworkSite> sites;
};

struct PESEval {
    double V_eV = 0.0;
    Vec3 grad{};                   // +grad V(r) in eV/A
    Vec3 force{};                  // -grad V(r) in eV/A
    std::array<double, 9> hess{};  // 3x3 symmetric Hessian d^2V / (dr_a dr_b) in eV/A^2
};

inline PESEval evaluate_li_pes(const LiHoppingPES& pes, const Vec3& r) {
    PESEval out{};
    const double k_x = 2.0 * PI / pes.hop_length_A;
    const double theta = k_x * r.x;
    const double cth = std::cos(theta);
    const double sth = std::sin(theta);

    // Base periodic channel + transverse harmonic confinement
    out.V_eV = 0.5 * pes.periodic_v0_eV * (1.0 - cth)
             + 0.5 * pes.k_y_eV_A2 * r.y * r.y
             + 0.5 * pes.k_z_eV_A2 * r.z * r.z
             + pes.tilt_eV_A * r.x;

    out.grad.x = 0.5 * pes.periodic_v0_eV * k_x * sth + pes.tilt_eV_A;
    out.grad.y = pes.k_y_eV_A2 * r.y;
    out.grad.z = pes.k_z_eV_A2 * r.z;

    out.hess[0] = 0.5 * pes.periodic_v0_eV * k_x * k_x * cth;
    out.hess[4] = pes.k_y_eV_A2;
    out.hess[8] = pes.k_z_eV_A2;

    // Smooth 3D Gaussian framework bottleneck / anion sites
    for (const auto& s : pes.sites) {
        const double dx = r.x - s.x;
        const double dy = r.y - s.y;
        const double dz = r.z - s.z;
        const double inv_w2 = 1.0 / (s.width_A * s.width_A);
        const double r2 = dx * dx + dy * dy + dz * dz;
        const double g = s.amplitude_eV * std::exp(-0.5 * r2 * inv_w2);

        out.V_eV += g;
        out.grad.x += -g * inv_w2 * dx;
        out.grad.y += -g * inv_w2 * dy;
        out.grad.z += -g * inv_w2 * dz;

        const double dr[3] = {dx, dy, dz};
        const double inv_w4 = inv_w2 * inv_w2;
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) {
                const double delta_ab = (a == b) ? 1.0 : 0.0;
                out.hess[a * 3 + b] += g * (dr[a] * dr[b] * inv_w4 - delta_ab * inv_w2);
            }
        }
    }

    out.force = {-out.grad.x, -out.grad.y, -out.grad.z};
    return out;
}

// Exact symmetric 3x3 eigenvalues sorted ascending via analytic Jacobi rotations
inline std::array<double, 3> eigenvalues_sym3x3(const std::array<double, 9>& M) {
    double A[3][3] = {
        {M[0], M[1], M[2]},
        {M[3], M[4], M[5]},
        {M[6], M[7], M[8]}
    };
    for (int iter = 0; iter < 50; ++iter) {
        int p = 0, q = 1;
        double max_off = std::abs(A[0][1]);
        if (std::abs(A[0][2]) > max_off) { p = 0; q = 2; max_off = std::abs(A[0][2]); }
        if (std::abs(A[1][2]) > max_off) { p = 1; q = 2; max_off = std::abs(A[1][2]); }
        if (max_off < 1e-15) {
            break;
        }
        const double tau = (A[q][q] - A[p][p]) / (2.0 * A[p][q]);
        const double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                      : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
        const double c = 1.0 / std::sqrt(1.0 + t * t);
        const double s = t * c;
        const double app = A[p][p];
        const double aqq = A[q][q];
        const double apq = A[p][q];
        A[p][p] = app - t * apq;
        A[q][q] = aqq + t * apq;
        A[p][q] = 0.0;
        A[q][p] = 0.0;
        const int r = 3 - p - q;
        const double arp = A[r][p];
        const double arq = A[r][q];
        A[r][p] = A[p][r] = c * arp - s * arq;
        A[r][q] = A[q][r] = s * arp + c * arq;
    }
    std::array<double, 3> evals = {A[0][0], A[1][1], A[2][2]};
    std::sort(evals.begin(), evals.end());
    return evals;
}

struct CINEBResult {
    std::vector<Vec3> images;          // M images along MEP
    std::vector<double> energies_eV;   // Reported V(r_m) at each image
    std::size_t saddle_index = 0;      // Index of climbing image (1 <= saddle_index <= M-2)
    double barrier_eV = 0.0;           // Reported E_a = V(r_saddle) - V(r_start)
    int iterations = 0;
};

struct CINEBVerifyReport {
    bool passed = false;
    double start_grad_linf = 0.0;
    double end_grad_linf = 0.0;
    double saddle_grad_linf = 0.0;
    double tangent_curvature = 0.0;
    std::array<double, 3> saddle_hess_eigs{};
    double max_image_energy_err = 0.0;
    double barrier_err_eV = 0.0;
    double oracle_barrier_eV = 0.0;
    std::string message;
};

inline double vec3_linf(const Vec3& v) {
    return std::max({std::abs(v.x), std::abs(v.y), std::abs(v.z)});
}

inline CINEBVerifyReport verify_cineb(const LiHoppingPES& pes,
                                      const CINEBResult& res,
                                      double endpoint_grad_tol = 1e-7,
                                      double saddle_grad_tol = 1e-6,
                                      double barrier_tol = 1e-9) {
    CINEBVerifyReport rep;
    const std::size_t M = res.images.size();
    if (M < 5 || res.energies_eV.size() != M) {
        rep.message = "CI-NEB path must have M >= 5 images and matching energies vector";
        return rep;
    }
    if (res.saddle_index < 1 || res.saddle_index + 1 >= M) {
        rep.message = "Invalid saddle_index (must be strictly interior: 1 <= s <= M-2)";
        return rep;
    }
    if (!std::isfinite(res.barrier_eV) || !std::isfinite(pes.hop_length_A) || pes.hop_length_A <= 0.0) {
        rep.message = "Non-finite barrier or invalid PES parameters";
        return rep;
    }

    std::vector<PESEval> evals(M);
    double max_e_err = 0.0;
    for (std::size_t m = 0; m < M; ++m) {
        const auto& r = res.images[m];
        if (!std::isfinite(r.x) || !std::isfinite(r.y) || !std::isfinite(r.z) ||
            !std::isfinite(res.energies_eV[m])) {
            rep.message = "Non-finite image coordinate or energy";
            return rep;
        }
        evals[m] = evaluate_li_pes(pes, r);
        max_e_err = std::max(max_e_err, std::abs(evals[m].V_eV - res.energies_eV[m]));
    }
    rep.max_image_energy_err = max_e_err;
    if (rep.max_image_energy_err >= barrier_tol) {
        rep.message = "Reported image energies disagree with oracle V(r_m) (>= 1e-9 eV)";
        return rep;
    }

    // 1. Verify endpoints are distinct true local minima
    const Vec3& r0 = res.images.front();
    const Vec3& r1 = res.images.back();
    const double sep = std::sqrt((r1.x - r0.x) * (r1.x - r0.x) +
                                 (r1.y - r0.y) * (r1.y - r0.y) +
                                 (r1.z - r0.z) * (r1.z - r0.z));
    if (sep < 0.5) {
        rep.message = "NEB endpoints are not distinct minima (separation < 0.5 A)";
        return rep;
    }

    rep.start_grad_linf = vec3_linf(evals.front().grad);
    rep.end_grad_linf = vec3_linf(evals.back().grad);
    if (rep.start_grad_linf >= endpoint_grad_tol || rep.end_grad_linf >= endpoint_grad_tol) {
        rep.message = "Endpoint gradient ||grad V||_inf exceeds 1e-7 eV/A";
        return rep;
    }

    const auto start_eigs = eigenvalues_sym3x3(evals.front().hess);
    const auto end_eigs = eigenvalues_sym3x3(evals.back().hess);
    if (start_eigs[0] <= 1e-4 || end_eigs[0] <= 1e-4) {
        rep.message = "Endpoint is not a true local minimum (Hessian not positive definite)";
        return rep;
    }

    // 2. Verify climbing-image saddle stationary condition
    const std::size_t s = res.saddle_index;
    rep.saddle_grad_linf = vec3_linf(evals[s].grad);
    if (rep.saddle_grad_linf >= saddle_grad_tol) {
        rep.message = "Climbing-image saddle ||grad V(r_saddle)||_inf exceeds 1e-6 eV/A";
        return rep;
    }

    // 3. Verify negative curvature along path tangent and exact index-1 saddle
    const Vec3& rp = res.images[s + 1];
    const Vec3& rm = res.images[s - 1];
    const double tx = rp.x - rm.x;
    const double ty = rp.y - rm.y;
    const double tz = rp.z - rm.z;
    const double tnorm = std::sqrt(tx * tx + ty * ty + tz * tz);
    if (tnorm < 1e-8) {
        rep.message = "Degenerate tangent vector at climbing-image saddle";
        return rep;
    }
    const double tau[3] = {tx / tnorm, ty / tnorm, tz / tnorm};
    double kappa = 0.0;
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            kappa += tau[a] * evals[s].hess[a * 3 + b] * tau[b];
        }
    }
    rep.tangent_curvature = kappa;
    rep.saddle_hess_eigs = eigenvalues_sym3x3(evals[s].hess);

    if (rep.tangent_curvature >= -1e-4) {
        rep.message = "Saddle point does not have negative curvature along path tangent";
        return rep;
    }
    if (!(rep.saddle_hess_eigs[0] < -1e-4 && rep.saddle_hess_eigs[1] > 1e-4 && rep.saddle_hess_eigs[2] > 1e-4)) {
        rep.message = "Climbing image is not a true index-1 saddle (requires 1 negative, 2 positive Hessian eigenvalues)";
        return rep;
    }

    if (evals[s].V_eV <= evals.front().V_eV + 1e-4 || evals[s].V_eV <= evals.back().V_eV + 1e-4) {
        rep.message = "Saddle energy is not strictly higher than both endpoint minima";
        return rep;
    }

    // 4. Verify exact migration barrier E_a = V(r_saddle) - V(r_start)
    rep.oracle_barrier_eV = evals[s].V_eV - evals.front().V_eV;
    rep.barrier_err_eV = std::abs(res.barrier_eV - rep.oracle_barrier_eV);
    if (rep.barrier_err_eV >= barrier_tol) {
        rep.message = "Migration barrier E_a error exceeds 1e-9 eV";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

// ============================================================================
// 3. Grand Canonical Monte Carlo (GCMC) Nanoporous MOF Adsorption Verifier
//    Independently evaluates exact host-guest + guest-guest shifted LJ 12-6
//    interaction energy (|U_solver - U_oracle| < 1e-11), checks zero steric
//    overlap, verifies non-negative monotonic uptake across low-to-high
//    pressure isotherm, and verifies exact Henry's-law / Boltzmann GCMC
//    insertion & deletion acceptance consistency.
// ============================================================================

struct MOFSystem {
    double box_L = 36.0;                      // Cubic periodic box length (A)
    double r_cut = 10.0;                      // LJ cutoff (A), must satisfy r_cut < 0.5 * box_L
    double framework_mass_g_per_mol_cell = 14000.0; // Mass of one periodic MOF cell (g/mol)
    double guest_eps_eV = 0.0170;             // CO2 guest LJ epsilon (eV)
    double guest_sigma_A = 3.75;              // CO2 guest LJ sigma (A)
    double overlap_factor = 0.65;             // Steric overlap if r < overlap_factor * sigma
    std::vector<double> hx, hy, hz;           // Host framework atom coordinates (A)
    std::vector<double> h_eps_eV;             // Host atom LJ epsilon (eV)
    std::vector<double> h_sigma_A;            // Host atom LJ sigma (A)
};

struct GCMCEnergyRef {
    double host_guest_eV = 0.0;
    double guest_guest_eV = 0.0;
    double total_energy_eV = 0.0;
    std::size_t steric_overlaps = 0;
};

inline bool is_valid_mof_system(const MOFSystem& mof, std::string& reason) {
    const std::size_t Nh = mof.hx.size();
    if (Nh == 0) {
        reason = "Empty MOF host framework";
        return false;
    }
    if (mof.hy.size() != Nh || mof.hz.size() != Nh ||
        mof.h_eps_eV.size() != Nh || mof.h_sigma_A.size() != Nh) {
        reason = "Inconsistent MOF host array dimensions";
        return false;
    }
    if (!std::isfinite(mof.box_L) || mof.box_L <= 0.0 ||
        !std::isfinite(mof.r_cut) || mof.r_cut <= 0.0 || mof.r_cut >= 0.5 * mof.box_L ||
        !std::isfinite(mof.framework_mass_g_per_mol_cell) || mof.framework_mass_g_per_mol_cell <= 0.0 ||
        !std::isfinite(mof.guest_eps_eV) || mof.guest_eps_eV <= 0.0 ||
        !std::isfinite(mof.guest_sigma_A) || mof.guest_sigma_A <= 0.0 ||
        !std::isfinite(mof.overlap_factor) || mof.overlap_factor <= 0.0) {
        reason = "Invalid MOFSystem scalar parameters";
        return false;
    }
    for (std::size_t i = 0; i < Nh; ++i) {
        if (!std::isfinite(mof.hx[i]) || !std::isfinite(mof.hy[i]) || !std::isfinite(mof.hz[i]) ||
            !std::isfinite(mof.h_eps_eV[i]) || mof.h_eps_eV[i] <= 0.0 ||
            !std::isfinite(mof.h_sigma_A[i]) || mof.h_sigma_A[i] <= 0.0) {
            reason = "Non-finite or non-positive MOF host atom parameter";
            return false;
        }
    }
    return true;
}

inline double lj_shifted_pair(double r2, double eps, double sigma, double rc2) {
    const double s2 = sigma * sigma;
    const double sr2 = s2 / r2;
    const double sr6 = sr2 * sr2 * sr2;
    const double sr12 = sr6 * sr6;
    const double src2 = s2 / rc2;
    const double src6 = src2 * src2 * src2;
    const double src12 = src6 * src6;
    return 4.0 * eps * ((sr12 - sr6) - (src12 - src6));
}

inline GCMCEnergyRef compute_gcmc_energy_reference(const MOFSystem& mof,
                                                   const std::vector<double>& gx,
                                                   const std::vector<double>& gy,
                                                   const std::vector<double>& gz) {
    GCMCEnergyRef out{};
    const std::size_t Nh = mof.hx.size();
    const std::size_t Ng = gx.size();
    const double L = mof.box_L;
    const double invL = 1.0 / L;
    const double rc2 = mof.r_cut * mof.r_cut;
    const double rmin_gg2 = (mof.overlap_factor * mof.guest_sigma_A) * (mof.overlap_factor * mof.guest_sigma_A);

    // 1. Host-guest interaction energy
    double u_hg = 0.0;
    for (std::size_t g = 0; g < Ng; ++g) {
        const double x = gx[g];
        const double y = gy[g];
        const double z = gz[g];
        for (std::size_t h = 0; h < Nh; ++h) {
            const double dx = minimum_image(x - mof.hx[h], L, invL);
            const double dy = minimum_image(y - mof.hy[h], L, invL);
            const double dz = minimum_image(z - mof.hz[h], L, invL);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < rc2) {
                const double sig_hg = 0.5 * (mof.h_sigma_A[h] + mof.guest_sigma_A);
                const double rmin_hg2 = (mof.overlap_factor * sig_hg) * (mof.overlap_factor * sig_hg);
                if (r2 < rmin_hg2) {
                    ++out.steric_overlaps;
                } else {
                    const double eps_hg = std::sqrt(mof.h_eps_eV[h] * mof.guest_eps_eV);
                    u_hg += lj_shifted_pair(r2, eps_hg, sig_hg, rc2);
                }
            }
        }
    }

    // 2. Guest-guest interaction energy
    double u_gg = 0.0;
    for (std::size_t i = 0; i < Ng; ++i) {
        for (std::size_t j = i + 1; j < Ng; ++j) {
            const double dx = minimum_image(gx[i] - gx[j], L, invL);
            const double dy = minimum_image(gy[i] - gy[j], L, invL);
            const double dz = minimum_image(gz[i] - gz[j], L, invL);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < rc2) {
                if (r2 < rmin_gg2) {
                    ++out.steric_overlaps;
                } else {
                    u_gg += lj_shifted_pair(r2, mof.guest_eps_eV, mof.guest_sigma_A, rc2);
                }
            }
        }
    }

    out.host_guest_eV = u_hg;
    out.guest_guest_eV = u_gg;
    out.total_energy_eV = u_hg + u_gg;
    return out;
}

inline double gcmc_insertion_acceptance(double pressure_bar,
                                        double T_K,
                                        double box_L_A,
                                        std::size_t N_before,
                                        double delta_U_eV) {
    const double V_A3 = box_L_A * box_L_A * box_L_A;
    const double beta_PV = (pressure_bar * V_A3 * BAR_A3_TO_J) / (KB_J_PER_K * T_K);
    const double beta_eV = 1.0 / (KB_EV_PER_K * T_K);
    const double arg = -beta_eV * delta_U_eV;
    if (arg > 60.0) {
        return 1.0;
    }
    const double prob = (beta_PV / static_cast<double>(N_before + 1)) * std::exp(arg);
    return std::min(1.0, std::max(0.0, prob));
}

inline double gcmc_deletion_acceptance(double pressure_bar,
                                       double T_K,
                                       double box_L_A,
                                       std::size_t N_before,
                                       double delta_U_eV) {
    if (N_before == 0) {
        return 0.0;
    }
    const double V_A3 = box_L_A * box_L_A * box_L_A;
    const double beta_PV = (pressure_bar * V_A3 * BAR_A3_TO_J) / (KB_J_PER_K * T_K);
    const double beta_eV = 1.0 / (KB_EV_PER_K * T_K);
    const double arg = -beta_eV * delta_U_eV;
    if (arg > 60.0) {
        return 1.0;
    }
    const double prob = (static_cast<double>(N_before) / beta_PV) * std::exp(arg);
    return std::min(1.0, std::max(0.0, prob));
}

struct GCMCConfigVerifyReport {
    bool passed = false;
    double energy_abs_err = 0.0;
    double oracle_energy_eV = 0.0;
    std::size_t steric_overlaps = 0;
    std::string message;
};

inline GCMCConfigVerifyReport verify_gcmc_configuration(const MOFSystem& mof,
                                                        const std::vector<double>& gx,
                                                        const std::vector<double>& gy,
                                                        const std::vector<double>& gz,
                                                        double reported_energy_eV,
                                                        double energy_tol = 1e-11) {
    GCMCConfigVerifyReport rep;
    std::string reason;
    if (!is_valid_mof_system(mof, reason)) {
        rep.message = reason;
        return rep;
    }
    const std::size_t Ng = gx.size();
    if (gy.size() != Ng || gz.size() != Ng || !std::isfinite(reported_energy_eV)) {
        rep.message = "Inconsistent guest coordinate lengths or non-finite energy";
        return rep;
    }
    for (std::size_t i = 0; i < Ng; ++i) {
        if (!std::isfinite(gx[i]) || !std::isfinite(gy[i]) || !std::isfinite(gz[i])) {
            rep.message = "Non-finite guest coordinate";
            return rep;
        }
    }

    const GCMCEnergyRef ref = compute_gcmc_energy_reference(mof, gx, gy, gz);
    rep.oracle_energy_eV = ref.total_energy_eV;
    rep.steric_overlaps = ref.steric_overlaps;
    rep.energy_abs_err = std::abs(reported_energy_eV - ref.total_energy_eV);

    if (rep.steric_overlaps > 0) {
        rep.message = "Steric overlap detected in GCMC configuration";
        return rep;
    }
    if (rep.energy_abs_err >= energy_tol) {
        rep.message = "GCMC energy mismatch |U_solver - U_oracle| exceeds 1e-11 eV";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

struct GCMCIsothermPoint {
    double pressure_bar = 0.0;
    double avg_loading_N = 0.0;
    double uptake_mmol_g = 0.0;
    std::vector<double> final_gx, final_gy, final_gz;
    double final_energy_eV = 0.0;
    // Boltzmann / Henry's-law acceptance consistency witness
    std::size_t acc_check_N_before = 10;
    double acc_check_dU_insert_eV = -0.15;
    double reported_acc_insert = 0.0;
    double acc_check_dU_delete_eV = +0.15;
    double reported_acc_delete = 0.0;
};

struct GCMCIsothermVerifyReport {
    bool passed = false;
    double max_energy_abs_err = 0.0;
    double max_acceptance_err = 0.0;
    double max_uptake_conv_err = 0.0;
    std::size_t total_steric_overlaps = 0;
    bool monotonic_uptake = false;
    std::string message;
};

inline GCMCIsothermVerifyReport verify_gcmc_isotherm(const MOFSystem& mof,
                                                     const std::vector<GCMCIsothermPoint>& pts,
                                                     double T_K = 298.0,
                                                     double energy_tol = 1e-11) {
    GCMCIsothermVerifyReport rep;
    std::string reason;
    if (!is_valid_mof_system(mof, reason)) {
        rep.message = reason;
        return rep;
    }
    if (!std::isfinite(T_K) || T_K <= 0.0 || pts.size() < 4) {
        rep.message = "Invalid temperature or fewer than 4 isotherm points";
        return rep;
    }

    bool mono = true;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        const auto& p = pts[i];
        if (!std::isfinite(p.pressure_bar) || p.pressure_bar <= 0.0 ||
            !std::isfinite(p.avg_loading_N) || p.avg_loading_N < 0.0 ||
            !std::isfinite(p.uptake_mmol_g) || p.uptake_mmol_g < 0.0) {
            rep.message = "Invalid or negative pressure / uptake in isotherm";
            return rep;
        }
        if (i > 0) {
            if (p.pressure_bar <= pts[i - 1].pressure_bar) {
                rep.message = "Isotherm pressures must be strictly increasing";
                return rep;
            }
            if (p.uptake_mmol_g + 1e-6 < pts[i - 1].uptake_mmol_g) {
                mono = false;
            }
        }

        // 1. Verify final configuration energy and zero steric overlap
        const auto crep = verify_gcmc_configuration(
            mof, p.final_gx, p.final_gy, p.final_gz, p.final_energy_eV, energy_tol);
        rep.max_energy_abs_err = std::max(rep.max_energy_abs_err, crep.energy_abs_err);
        rep.total_steric_overlaps += crep.steric_overlaps;
        if (!crep.passed) {
            rep.message = "Isotherm point config failed: " + crep.message;
            return rep;
        }

        // 2. Verify uptake mmol/g conversion from avg_loading_N
        const double expected_mmol_g = 1000.0 * p.avg_loading_N / mof.framework_mass_g_per_mol_cell;
        const double conv_err = std::abs(p.uptake_mmol_g - expected_mmol_g);
        rep.max_uptake_conv_err = std::max(rep.max_uptake_conv_err, conv_err);
        if (conv_err >= 1e-9) {
            rep.message = "Uptake mmol/g inconsistent with avg_loading_N and framework mass";
            return rep;
        }

        // 3. Verify exact Henry's-law / Grand Canonical Boltzmann acceptance probabilities
        const double ref_ins = gcmc_insertion_acceptance(
            p.pressure_bar, T_K, mof.box_L, p.acc_check_N_before, p.acc_check_dU_insert_eV);
        const double ref_del = gcmc_deletion_acceptance(
            p.pressure_bar, T_K, mof.box_L, p.acc_check_N_before, p.acc_check_dU_delete_eV);
        const double acc_err = std::max(std::abs(p.reported_acc_insert - ref_ins),
                                        std::abs(p.reported_acc_delete - ref_del));
        rep.max_acceptance_err = std::max(rep.max_acceptance_err, acc_err);
        if (acc_err >= 1e-11) {
            rep.message = "GCMC Henry's-law / Boltzmann acceptance probability mismatch (>= 1e-11)";
            return rep;
        }
    }

    rep.monotonic_uptake = mono && (pts.back().uptake_mmol_g > pts.front().uptake_mmol_g + 0.05);
    if (!rep.monotonic_uptake) {
        rep.message = "Isotherm uptake is not monotonically increasing across low-to-high pressure";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

} // namespace northstar::mat::oracle_v4
