#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace northstar::mat::oracle_v7 {

inline constexpr double PI = 3.141592653589793238462643383279502884;
inline constexpr double HBAR_EV_S = 6.582119569e-16;
inline constexpr double ANGSTROM_TO_M = 1.0e-10;
inline constexpr double G0_MICRO_S = 77.48091729863649; // 2 e^2 / h in micro-Siemens (uA/V)

using cpx = std::complex<double>;

// ============================================================================
// Internal linear-algebra utilities (oracle-private, zero dependencies)
// ============================================================================
namespace detail {

inline bool is_finite_cpx(const cpx& z) {
    return std::isfinite(z.real()) && std::isfinite(z.imag());
}

inline double mat_hermitian_err(const std::vector<cpx>& H, std::size_t n) {
    double err = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const cpx hij = H[i * n + j];
            const cpx hji = H[j * n + i];
            if (!is_finite_cpx(hij) || !is_finite_cpx(hji)) {
                return std::numeric_limits<double>::infinity();
            }
            err = std::max(err, std::abs(hij - std::conj(hji)));
        }
    }
    return err;
}

// Verify H * psi_m = E_m * psi_m and U^H * U = I for all m = 0..n-1.
// eigenvectors stored as eigenvectors[m * n + i] = component i of eigenstate m.
inline void verify_hermitian_eigenpairs(
    const std::vector<cpx>& H,
    std::size_t n,
    const std::vector<double>& evals,
    const std::vector<cpx>& evecs,
    double& out_eig_err,
    double& out_ortho_err) {
    out_eig_err = std::numeric_limits<double>::infinity();
    out_ortho_err = std::numeric_limits<double>::infinity();

    if (H.size() != n * n || evals.size() != n || evecs.size() != n * n) {
        return;
    }
    for (double e : evals) {
        if (!std::isfinite(e)) return;
    }
    for (const cpx& z : evecs) {
        if (!is_finite_cpx(z)) return;
    }

    // Check sorted ascending
    for (std::size_t m = 1; m < n; ++m) {
        if (evals[m] + 1.0e-12 < evals[m - 1]) {
            return;
        }
    }

    double max_eig = 0.0;
    for (std::size_t m = 0; m < n; ++m) {
        const double em = evals[m];
        for (std::size_t i = 0; i < n; ++i) {
            cpx acc(0.0, 0.0);
            for (std::size_t j = 0; j < n; ++j) {
                acc += H[i * n + j] * evecs[m * n + j];
            }
            const cpx diff = acc - em * evecs[m * n + i];
            max_eig = std::max(max_eig, std::abs(diff));
        }
    }

    double max_ortho = 0.0;
    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = 0; b < n; ++b) {
            cpx dot(0.0, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                dot += std::conj(evecs[a * n + i]) * evecs[b * n + i];
            }
            const cpx target = (a == b) ? cpx(1.0, 0.0) : cpx(0.0, 0.0);
            max_ortho = std::max(max_ortho, std::abs(dot - target));
        }
    }

    out_eig_err = max_eig;
    out_ortho_err = max_ortho;
}

// Wrap angle into [0, 2*PI) and compute circular distance to target.
inline double circle_angle_dist(double a, double target) {
    const double two_pi = 2.0 * PI;
    double d = std::fmod(a - target, two_pi);
    if (d < 0.0) d += two_pi;
    if (d > PI) d = two_pi - d;
    return std::abs(d);
}

// Exact analytical 1D semi-infinite tight-binding lead surface self-energy
// for onsite energy eps0 and hopping -t (t > 0).
inline cpx analytic_1d_self_energy(double E, double eps0, double t) {
    const double z = (E - eps0) / (2.0 * t);
    if (std::abs(z) < 1.0) {
        return cpx(t * z, -t * std::sqrt(1.0 - z * z));
    }
    if (z >= 1.0) {
        return cpx(t * (z - std::sqrt(z * z - 1.0)), 0.0);
    }
    return cpx(t * (z + std::sqrt(z * z - 1.0)), 0.0);
}

// Independent 1D transfer-matrix transmission T(E) for onsite potential V[0..L-1]
// with uniform nearest-neighbor hopping -t attached to uniform leads (eps=0, -t).
inline double transfer_matrix_1d_transmission(
    double E,
    double t,
    const std::vector<double>& V) {
    const double z = E / (2.0 * t);
    if (std::abs(z) >= 1.0 - 1.0e-14) {
        return 0.0;
    }
    const double k = std::acos(-z); // E = -2 t cos(k), k in (0, pi)
    const cpx eik(std::cos(k), std::sin(k));
    const cpx emik(std::cos(k), -std::sin(k));

    // Propagate from right lead (site L, L-1) backward or left to right:
    // Site equation: -t psi_{n-1} + V_n psi_n - t psi_{n+1} = E psi_n
    // => psi_{n-1} = ((V_n - E)/t) psi_n - psi_{n+1}
    // Start with outgoing wave on right: psi_L = e^{i k L}, psi_{L+1} = e^{i k (L+1)}
    // Equivalently normalize by e^{-i k L}: psi_L = 1, psi_{L+1} = e^{i k}.
    // Wait: at n = L-1, psi_{L-1} is inside device; first step uses n = L-1?
    // Check n = L (first site of right lead, V_L = 0):
    //   psi_{L-1} = (-E/t) psi_L - psi_{L+1} = (2 cos k)*1 - e^{ik} = e^{-ik}.
    // That matches psi_n = e^{i k n} for all n >= L-1!
    cpx psi_next = cpx(1.0, 0.0); // psi_L
    cpx psi_curr = emik;          // psi_{L-1}
    for (int n = static_cast<int>(V.size()) - 1; n >= 0; --n) {
        const double alpha = (V[static_cast<std::size_t>(n)] - E) / t;
        const cpx psi_prev = alpha * psi_curr - psi_next;
        psi_next = psi_curr;
        psi_curr = psi_prev;
    }
    // Now psi_next = psi_0 and psi_curr = psi_{-1}.
    // In left lead (n <= 0): psi_n = A e^{i k n} + B e^{-i k n}
    // psi_0 = A + B,  psi_{-1} = A e^{-ik} + B e^{ik}
    // Solve for A:
    // psi_0 e^{ik} - psi_{-1} = A (e^{ik} - e^{-ik}) = 2 i sin(k) A
    const cpx num = psi_next * eik - psi_curr;
    const cpx denom = cpx(0.0, 2.0 * std::sin(k));
    const cpx A = num / denom;
    const double absA2 = std::norm(A);
    if (!std::isfinite(absA2) || absA2 <= 0.0) {
        return 0.0;
    }
    return 1.0 / absA2;
}

// Exact analytical W x W surface self-energy for a 2D square-lattice ribbon lead
// of width W with open transverse BCs (hopping -ty) and longitudinal hopping -tx.
inline std::vector<cpx> analytic_ribbon_self_energy(
    double E,
    std::size_t W,
    double tx,
    double ty,
    int& out_open_channels) {
    std::vector<cpx> sigma(W * W, cpx(0.0, 0.0));
    const double norm = 2.0 / static_cast<double>(W + 1);
    int open_ch = 0;

    std::vector<double> sin_table(W * W, 0.0);
    for (std::size_t m = 0; m < W; ++m) {
        const double km = PI * static_cast<double>(m + 1) / static_cast<double>(W + 1);
        for (std::size_t y = 0; y < W; ++y) {
            sin_table[m * W + y] = std::sin(km * static_cast<double>(y + 1));
        }
    }

    for (std::size_t m = 0; m < W; ++m) {
        const double km = PI * static_cast<double>(m + 1) / static_cast<double>(W + 1);
        const double eps_m = -2.0 * ty * std::cos(km);
        if (std::abs(E - eps_m) < 2.0 * tx) {
            ++open_ch;
        }
        const cpx sm = analytic_1d_self_energy(E, eps_m, tx) * norm;
        for (std::size_t y1 = 0; y1 < W; ++y1) {
            const double s1 = sin_table[m * W + y1];
            for (std::size_t y2 = 0; y2 < W; ++y2) {
                sigma[y1 * W + y2] += sm * (s1 * sin_table[m * W + y2]);
            }
        }
    }
    out_open_channels = open_ch;
    return sigma;
}

} // namespace detail

// ============================================================================
// PART A: v17 Tight-Binding Band Structure, DOS & SSH Topological Oracle
// ============================================================================

struct KPointEigenpair {
    std::array<double, 3> k_cart = {0.0, 0.0, 0.0};
    std::array<double, 3> k_frac = {0.0, 0.0, 0.0};
    double path_s = 0.0;
    std::vector<double> eigenvalues;        // length Nb, sorted ascending
    std::vector<cpx> eigenvectors;          // length Nb*Nb; [band * Nb + orb]
};

struct GrapheneParams {
    double t_eV = 2.7;
    double a_cc_A = 1.42;
    std::size_t dos_nk = 256;
    std::size_t dos_nbins = 256;
    double dos_sigma_eV = 0.08;
};

struct GrapheneResult {
    std::vector<KPointEigenpair> band_path; // Gamma -> M -> K -> Gamma
    std::size_t idx_M = 0;
    std::size_t idx_K = 0;
    double dirac_gap_K_eV = 0.0;
    double fermi_velocity_m_s = 0.0;
    std::vector<double> dos_E;
    std::vector<double> dos_g;
    double integrated_dos = 0.0;
    double van_hove_peak_dos = 0.0;
    double dirac_point_dos = 0.0;
};

struct GrapheneVerifyReport {
    bool passed = false;
    double max_eigenpair_err = 0.0;
    double max_ortho_err = 0.0;
    double max_analytic_err = 0.0;
    double dirac_gap_K_eV = 0.0;
    double vF_rel_err = 0.0;
    double dos_sum_err = 0.0;
    std::string reason;
};

inline std::vector<cpx> build_graphene_H(
    const GrapheneParams& p,
    const std::array<double, 3>& k_frac) {
    // k . a1 = 2*pi * u,  k . a2 = 2*pi * v
    const double phi1 = 2.0 * PI * k_frac[0];
    const double phi2 = 2.0 * PI * k_frac[1];
    const cpx f = cpx(1.0, 0.0)
                + cpx(std::cos(phi1), std::sin(phi1))
                + cpx(std::cos(phi2), std::sin(phi2));
    const cpx h01 = -p.t_eV * f;
    return {cpx(0.0, 0.0), h01, std::conj(h01), cpx(0.0, 0.0)};
}

inline double graphene_exact_vF_m_s(const GrapheneParams& p) {
    return (1.5 * p.t_eV * p.a_cc_A * ANGSTROM_TO_M) / HBAR_EV_S;
}

inline GrapheneVerifyReport verify_graphene(
    const GrapheneParams& p,
    const GrapheneResult& res) {
    GrapheneVerifyReport rep{};
    if (!std::isfinite(p.t_eV) || p.t_eV <= 0.0 ||
        !std::isfinite(p.a_cc_A) || p.a_cc_A <= 0.0 ||
        res.band_path.size() < 4 || res.idx_K >= res.band_path.size()) {
        rep.reason = "Invalid graphene parameters or band path";
        return rep;
    }

    for (const auto& kp : res.band_path) {
        const auto H = build_graphene_H(p, kp.k_frac);
        double eig_err = 0.0;
        double ortho_err = 0.0;
        detail::verify_hermitian_eigenpairs(H, 2, kp.eigenvalues, kp.eigenvectors, eig_err, ortho_err);
        rep.max_eigenpair_err = std::max(rep.max_eigenpair_err, eig_err);
        rep.max_ortho_err = std::max(rep.max_ortho_err, ortho_err);

        const double exact_abs = std::abs(H[1]);
        const double err_minus = std::abs(kp.eigenvalues[0] - (-exact_abs));
        const double err_plus = std::abs(kp.eigenvalues[1] - exact_abs);
        rep.max_analytic_err = std::max({rep.max_analytic_err, err_minus, err_plus});
    }

    // Verify K-point Dirac cone (k_frac must be at a Dirac point where |f(K)| == 0)
    const auto& kpK = res.band_path[res.idx_K];
    const auto HK = build_graphene_H(p, kpK.k_frac);
    if (std::abs(HK[1]) > 1.0e-12) {
        rep.reason = "idx_K is not a graphene Dirac K-point";
        return rep;
    }
    rep.dirac_gap_K_eV = std::abs(kpK.eigenvalues[1] - kpK.eigenvalues[0]);
    if (std::abs(res.dirac_gap_K_eV - rep.dirac_gap_K_eV) > 1.0e-12) {
        rep.reason = "Reported dirac_gap_K_eV disagrees with K-point eigenvalues";
        return rep;
    }

    // Verify Dirac velocity v_F
    const double exact_vF = graphene_exact_vF_m_s(p);
    rep.vF_rel_err = std::abs(res.fermi_velocity_m_s - exact_vF) / exact_vF;

    // Verify integrated DOS sum rule: integral g(E) dE = N_bands = 2.0
    if (res.dos_E.size() < 16 || res.dos_E.size() != res.dos_g.size()) {
        rep.reason = "Invalid graphene DOS arrays";
        return rep;
    }
    double integral = 0.0;
    for (std::size_t i = 0; i < res.dos_g.size(); ++i) {
        if (!std::isfinite(res.dos_E[i]) || !std::isfinite(res.dos_g[i]) || res.dos_g[i] < -1.0e-12) {
            rep.reason = "Non-finite or negative graphene DOS";
            return rep;
        }
        if (i + 1 < res.dos_E.size()) {
            const double dE = res.dos_E[i + 1] - res.dos_E[i];
            if (dE <= 0.0) {
                rep.reason = "Non-increasing graphene DOS energy grid";
                return rep;
            }
            integral += 0.5 * (res.dos_g[i] + res.dos_g[i + 1]) * dE;
        }
    }
    rep.dos_sum_err = std::abs(integral - 2.0);

    if (rep.max_eigenpair_err >= 1.0e-12) {
        rep.reason = "Graphene eigenpair residual >= 1e-12";
        return rep;
    }
    if (rep.max_ortho_err >= 1.0e-11) {
        rep.reason = "Graphene eigenvector orthogonality >= 1e-11";
        return rep;
    }
    if (rep.max_analytic_err >= 1.0e-12) {
        rep.reason = "Graphene analytical dispersion mismatch >= 1e-12";
        return rep;
    }
    if (rep.dirac_gap_K_eV >= 1.0e-13) {
        rep.reason = "Graphene K-point Dirac gap >= 1e-13";
        return rep;
    }
    if (!std::isfinite(rep.vF_rel_err) || rep.vF_rel_err >= 1.0e-10) {
        rep.reason = "Graphene Fermi velocity v_F error >= 1e-10";
        return rep;
    }
    if (rep.dos_sum_err >= 1.0e-3 || std::abs(res.integrated_dos - integral) >= 1.0e-6) {
        rep.reason = "Graphene DOS sum rule != 2.0";
        return rep;
    }
    if (!(res.van_hove_peak_dos > res.dirac_point_dos * 3.0)) {
        rep.reason = "Graphene van Hove singularity not resolved above Dirac point";
        return rep;
    }

    rep.passed = true;
    rep.reason = "OK";
    return rep;
}

// ----------------------------------------------------------------------------
// 1D SSH Topological Insulator Oracle
// ----------------------------------------------------------------------------
struct SSHParams {
    double t1_eV = 1.4;
    double t2_eV = 0.6;
    std::size_t n_kpts = 128;
    std::size_t open_cells = 24;
};

struct SSHResult {
    std::vector<KPointEigenpair> bloch_kpts; // uniform k in [0, 2*pi)
    double band_gap_eV = 0.0;
    double zak_phase_rad = 0.0;              // in [0, 2*pi)
    int winding_number = 0;                  // 0 (trivial) or 1 (topological)
    std::vector<double> open_eigenvalues;    // 2 * open_cells sorted ascending
    double min_abs_open_energy_eV = 0.0;
    std::vector<cpx> edge_mode_vec;          // eigenvector of min |E| mode
    double edge_localization_weight = 0.0;   // weight on first 2 and last 2 cells
};

struct SSHVerifyReport {
    bool passed = false;
    double max_eigenpair_err = 0.0;
    double max_ortho_err = 0.0;
    double band_gap_err = 0.0;
    double zak_phase_err = 0.0;
    double edge_eigenpair_err = 0.0;
    std::string reason;
};

inline std::vector<cpx> build_ssh_H(const SSHParams& p, double k) {
    const cpx h01 = cpx(p.t1_eV, 0.0) + p.t2_eV * cpx(std::cos(k), -std::sin(k));
    return {cpx(0.0, 0.0), h01, std::conj(h01), cpx(0.0, 0.0)};
}

inline std::vector<cpx> build_ssh_open_H(const SSHParams& p) {
    const std::size_t N = 2 * p.open_cells;
    std::vector<cpx> H(N * N, cpx(0.0, 0.0));
    for (std::size_t c = 0; c < p.open_cells; ++c) {
        const std::size_t a = 2 * c;
        const std::size_t b = 2 * c + 1;
        H[a * N + b] = cpx(p.t1_eV, 0.0);
        H[b * N + a] = cpx(p.t1_eV, 0.0);
        if (c + 1 < p.open_cells) {
            const std::size_t next_a = 2 * (c + 1);
            H[b * N + next_a] = cpx(p.t2_eV, 0.0);
            H[next_a * N + b] = cpx(p.t2_eV, 0.0);
        }
    }
    return H;
}

inline SSHVerifyReport verify_ssh(const SSHParams& p, const SSHResult& res) {
    SSHVerifyReport rep{};
    if (!std::isfinite(p.t1_eV) || p.t1_eV <= 0.0 ||
        !std::isfinite(p.t2_eV) || p.t2_eV <= 0.0 ||
        std::abs(p.t1_eV - p.t2_eV) < 1.0e-9 ||
        res.bloch_kpts.size() < 16 || p.open_cells < 8) {
        rep.reason = "Invalid SSH parameters or k-mesh";
        return rep;
    }

    const std::size_t M = res.bloch_kpts.size();
    double min_gap = std::numeric_limits<double>::infinity();
    cpx wilson_prod(1.0, 0.0);

    for (std::size_t m = 0; m < M; ++m) {
        const double k = 2.0 * PI * static_cast<double>(m) / static_cast<double>(M);
        const auto& kp = res.bloch_kpts[m];
        if (std::abs(kp.k_cart[0] - k) > 1.0e-11) {
            rep.reason = "SSH k-mesh is not uniform on [0, 2*pi)";
            return rep;
        }
        const auto H = build_ssh_H(p, k);
        double eig_err = 0.0;
        double ortho_err = 0.0;
        detail::verify_hermitian_eigenpairs(H, 2, kp.eigenvalues, kp.eigenvectors, eig_err, ortho_err);
        rep.max_eigenpair_err = std::max(rep.max_eigenpair_err, eig_err);
        rep.max_ortho_err = std::max(rep.max_ortho_err, ortho_err);
        min_gap = std::min(min_gap, kp.eigenvalues[1] - kp.eigenvalues[0]);

        // Wilson loop overlap <u_-(k_m) | u_-(k_{m+1})>
        const auto& kp_next = res.bloch_kpts[(m + 1) % M];
        cpx ov = std::conj(kp.eigenvectors[0]) * kp_next.eigenvectors[0]
               + std::conj(kp.eigenvectors[1]) * kp_next.eigenvectors[1];
        wilson_prod *= ov;
    }

    const double exact_gap = 2.0 * std::abs(p.t1_eV - p.t2_eV);
    rep.band_gap_err = std::max(std::abs(res.band_gap_eV - exact_gap), std::abs(min_gap - exact_gap));

    // Independent Zak phase from Wilson loop
    double oracle_zak = -std::arg(wilson_prod);
    if (oracle_zak < 0.0) oracle_zak += 2.0 * PI;
    const bool is_topological = (p.t1_eV < p.t2_eV);
    const double expected_zak = is_topological ? PI : 0.0;
    const int expected_w = is_topological ? 1 : 0;

    rep.zak_phase_err = std::max(
        detail::circle_angle_dist(res.zak_phase_rad, expected_zak),
        detail::circle_angle_dist(oracle_zak, expected_zak));

    if (res.winding_number != expected_w) {
        rep.reason = "SSH winding number mismatch";
        return rep;
    }

    // Verify open-chain edge mode eigenpair
    const std::size_t N = 2 * p.open_cells;
    if (res.open_eigenvalues.size() != N || res.edge_mode_vec.size() != N) {
        rep.reason = "Invalid SSH open-chain arrays";
        return rep;
    }
    const auto H_open = build_ssh_open_H(p);
    double min_abs_e = std::numeric_limits<double>::infinity();
    double signed_min_e = 0.0;
    for (double e : res.open_eigenvalues) {
        if (!std::isfinite(e)) {
            rep.reason = "Non-finite SSH open-chain eigenvalue";
            return rep;
        }
        if (std::abs(e) < min_abs_e) {
            min_abs_e = std::abs(e);
            signed_min_e = e;
        }
    }
    if (std::abs(res.min_abs_open_energy_eV - min_abs_e) > 1.0e-12) {
        rep.reason = "Reported min_abs_open_energy_eV mismatch";
        return rep;
    }

    double vec_norm2 = 0.0;
    for (const cpx& z : res.edge_mode_vec) {
        if (!detail::is_finite_cpx(z)) {
            rep.reason = "Non-finite SSH edge mode eigenvector";
            return rep;
        }
        vec_norm2 += std::norm(z);
    }
    if (std::abs(vec_norm2 - 1.0) > 1.0e-11) {
        rep.reason = "SSH edge mode eigenvector not normalized";
        return rep;
    }

    double edge_res = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        cpx acc(0.0, 0.0);
        for (std::size_t j = 0; j < N; ++j) {
            acc += H_open[i * N + j] * res.edge_mode_vec[j];
        }
        edge_res = std::max(edge_res, std::abs(acc - signed_min_e * res.edge_mode_vec[i]));
    }
    rep.edge_eigenpair_err = edge_res;

    if (rep.max_eigenpair_err >= 1.0e-12 || rep.max_ortho_err >= 1.0e-11) {
        rep.reason = "SSH Bloch eigenpair or orthogonality error";
        return rep;
    }
    if (rep.band_gap_err >= 1.0e-12) {
        rep.reason = "SSH band gap != 2|t1 - t2|";
        return rep;
    }
    if (rep.zak_phase_err >= 1.0e-10) {
        rep.reason = "SSH quantized Zak phase error >= 1e-10";
        return rep;
    }
    if (rep.edge_eigenpair_err >= 1.0e-12) {
        rep.reason = "SSH open-chain eigenpair residual >= 1e-12";
        return rep;
    }
    if (is_topological) {
        if (min_abs_e >= 1.0e-5) {
            rep.reason = "Topological SSH chain missing zero-energy edge mode";
            return rep;
        }
        if (res.edge_localization_weight < 0.80) {
            rep.reason = "Topological SSH zero-mode not localized at edges";
            return rep;
        }
    } else {
        if (min_abs_e < std::abs(p.t1_eV - p.t2_eV) - 1.0e-6) {
            rep.reason = "Trivial SSH chain unexpectedly has in-gap mode";
            return rep;
        }
    }

    rep.passed = true;
    rep.reason = "OK";
    return rep;
}

// ----------------------------------------------------------------------------
// 3D Diamond-Cubic Silicon sp^3 8-Band Chadi-Cohen / Slater-Koster Oracle
// ----------------------------------------------------------------------------
struct SiliconSP3Params {
    double a_A = 5.431;
    // Standard Chadi-Cohen / Vogl nearest-neighbor sp^3 parameters for Si (eV)
    double E_s = -4.20;
    double E_p = 1.715;
    double V_ss = -8.30;
    double V_xx = 1.715;
    double V_xy = 4.575;
    double V_sp = 2.40;
    std::size_t dos_nk = 16;
    std::size_t dos_nbins = 256;
    double dos_sigma_eV = 0.25;
};

struct SiliconSP3Result {
    std::vector<KPointEigenpair> band_path; // L -> Gamma -> X -> U,K -> Gamma
    std::size_t idx_Gamma = 0;
    double vbm_eV = 0.0;
    double cbm_eV = 0.0;
    double indirect_gap_eV = 0.0;
    double direct_gap_gamma_eV = 0.0;
    std::vector<double> dos_E;
    std::vector<double> dos_g;
    double integrated_dos = 0.0;
};

struct SiliconVerifyReport {
    bool passed = false;
    double max_eigenpair_err = 0.0;
    double max_ortho_err = 0.0;
    double dos_sum_err = 0.0;
    bool is_indirect = false;
    std::string reason;
};

// Build exact 8x8 Hermitian sp^3 Bloch Hamiltonian for diamond-cubic Si.
// Basis order: [s0, px0, py0, pz0, s1, px1, py1, pz1].
// k_cart is in rad/Angstrom.
inline std::vector<cpx> build_silicon_sp3_H(
    const SiliconSP3Params& p,
    const std::array<double, 3>& k_cart) {
    const double q = 0.25 * p.a_A;
    const double kx = k_cart[0] * q;
    const double ky = k_cart[1] * q;
    const double kz = k_cart[2] * q;

    const double th1 =  kx + ky + kz;
    const double th2 =  kx - ky - kz;
    const double th3 = -kx + ky - kz;
    const double th4 = -kx - ky + kz;

    const cpx e1(std::cos(th1), std::sin(th1));
    const cpx e2(std::cos(th2), std::sin(th2));
    const cpx e3(std::cos(th3), std::sin(th3));
    const cpx e4(std::cos(th4), std::sin(th4));

    const cpx g0 = 0.25 * (e1 + e2 + e3 + e4);
    const cpx g1 = 0.25 * (e1 + e2 - e3 - e4);
    const cpx g2 = 0.25 * (e1 - e2 + e3 - e4);
    const cpx g3 = 0.25 * (e1 - e2 - e3 + e4);

    std::vector<cpx> H(64, cpx(0.0, 0.0));
    // Diagonal blocks (atom 0 and atom 1)
    H[0 * 8 + 0] = cpx(p.E_s, 0.0);
    H[1 * 8 + 1] = cpx(p.E_p, 0.0);
    H[2 * 8 + 2] = cpx(p.E_p, 0.0);
    H[3 * 8 + 3] = cpx(p.E_p, 0.0);

    H[4 * 8 + 4] = cpx(p.E_s, 0.0);
    H[5 * 8 + 5] = cpx(p.E_p, 0.0);
    H[6 * 8 + 6] = cpx(p.E_p, 0.0);
    H[7 * 8 + 7] = cpx(p.E_p, 0.0);

    // Off-diagonal block H_01 (rows 0..3, cols 4..7)
    auto set_pair = [&](std::size_t r, std::size_t c, cpx val) {
        H[r * 8 + c] = val;
        H[c * 8 + r] = std::conj(val);
    };

    set_pair(0, 4, p.V_ss * g0);
    set_pair(0, 5, p.V_sp * g1);
    set_pair(0, 6, p.V_sp * g2);
    set_pair(0, 7, p.V_sp * g3);

    set_pair(1, 4, -p.V_sp * g1);
    set_pair(2, 4, -p.V_sp * g2);
    set_pair(3, 4, -p.V_sp * g3);

    set_pair(1, 5, p.V_xx * g0);
    set_pair(2, 6, p.V_xx * g0);
    set_pair(3, 7, p.V_xx * g0);

    set_pair(1, 6, p.V_xy * g3);
    set_pair(1, 7, p.V_xy * g2);
    set_pair(2, 5, p.V_xy * g3);
    set_pair(2, 7, p.V_xy * g1);
    set_pair(3, 5, p.V_xy * g2);
    set_pair(3, 6, p.V_xy * g1);

    return H;
}

inline SiliconVerifyReport verify_silicon_sp3(
    const SiliconSP3Params& p,
    const SiliconSP3Result& res) {
    SiliconVerifyReport rep{};
    if (!std::isfinite(p.a_A) || p.a_A <= 0.0 ||
        res.band_path.size() < 4 || res.idx_Gamma >= res.band_path.size()) {
        rep.reason = "Invalid Silicon sp3 parameters or band path";
        return rep;
    }

    double vbm = -std::numeric_limits<double>::infinity();
    double cbm = std::numeric_limits<double>::infinity();
    for (const auto& kp : res.band_path) {
        const auto H = build_silicon_sp3_H(p, kp.k_cart);
        double eig_err = 0.0;
        double ortho_err = 0.0;
        detail::verify_hermitian_eigenpairs(H, 8, kp.eigenvalues, kp.eigenvectors, eig_err, ortho_err);
        rep.max_eigenpair_err = std::max(rep.max_eigenpair_err, eig_err);
        rep.max_ortho_err = std::max(rep.max_ortho_err, ortho_err);
        vbm = std::max(vbm, kp.eigenvalues[3]);
        cbm = std::min(cbm, kp.eigenvalues[4]);
    }

    const auto& kpG = res.band_path[res.idx_Gamma];
    const double direct_G = kpG.eigenvalues[4] - kpG.eigenvalues[3];
    const double indirect_g = cbm - vbm;

    if (std::abs(res.vbm_eV - vbm) > 1.0e-11 ||
        std::abs(res.cbm_eV - cbm) > 1.0e-11 ||
        std::abs(res.indirect_gap_eV - indirect_g) > 1.0e-11 ||
        std::abs(res.direct_gap_gamma_eV - direct_G) > 1.0e-11) {
        rep.reason = "Reported Silicon VBM/CBM/gaps disagree with eigenvalues";
        return rep;
    }
    rep.is_indirect = (indirect_g > 0.0) && (indirect_g + 0.05 < direct_G);

    // DOS sum rule: integral g(E) dE = 8.0
    if (res.dos_E.size() < 16 || res.dos_E.size() != res.dos_g.size()) {
        rep.reason = "Invalid Silicon DOS arrays";
        return rep;
    }
    double integral = 0.0;
    for (std::size_t i = 0; i < res.dos_g.size(); ++i) {
        if (!std::isfinite(res.dos_E[i]) || !std::isfinite(res.dos_g[i]) || res.dos_g[i] < -1.0e-12) {
            rep.reason = "Non-finite or negative Silicon DOS";
            return rep;
        }
        if (i + 1 < res.dos_E.size()) {
            const double dE = res.dos_E[i + 1] - res.dos_E[i];
            if (dE <= 0.0) {
                rep.reason = "Non-increasing Silicon DOS energy grid";
                return rep;
            }
            integral += 0.5 * (res.dos_g[i] + res.dos_g[i + 1]) * dE;
        }
    }
    rep.dos_sum_err = std::abs(integral - 8.0);

    if (rep.max_eigenpair_err >= 1.0e-12) {
        rep.reason = "Silicon sp3 eigenpair residual >= 1e-12";
        return rep;
    }
    if (rep.max_ortho_err >= 1.0e-11) {
        rep.reason = "Silicon sp3 orthogonality error >= 1e-11";
        return rep;
    }
    if (!rep.is_indirect) {
        rep.reason = "Silicon sp3 band gap is not indirect";
        return rep;
    }
    if (rep.dos_sum_err >= 1.0e-2 || std::abs(res.integrated_dos - integral) >= 1.0e-6) {
        rep.reason = "Silicon DOS sum rule != 8.0";
        return rep;
    }

    rep.passed = true;
    rep.reason = "OK";
    return rep;
}

// ============================================================================
// PART B: v18 NEGF Ballistic Quantum Transport Oracle
// ============================================================================

struct NEGFProbe {
    double E_eV = 0.0;
    double T_E = 0.0;
    std::vector<cpx> Gr; // M x M retarded Green's function (row-major)
};

struct NEGF1DParams {
    std::size_t L = 16;
    double t_eV = 1.0;
    std::vector<double> onsite_V_eV; // length L
    bool is_pristine_wire = false;
    bool check_rtd_resonance = false;
};

struct NEGF1DResult {
    std::vector<double> E_grid;
    std::vector<double> T_grid;
    std::vector<NEGFProbe> probes; // subset of energies with full M x M G^r
    double peak_resonance_E_eV = 0.0;
    double peak_resonance_T = 0.0;
};

struct NEGFIVResult {
    std::vector<double> bias_V;
    std::vector<double> current_uA;
    double peak_bias_V = 0.0;
    double peak_current_uA = 0.0;
    double valley_bias_V = 0.0;
    double valley_current_uA = 0.0;
    double pvr = 0.0;
    bool has_ndr = false;
};

struct NEGFRibbonParams {
    std::size_t W = 4;
    std::size_t L = 8;
    double tx_eV = 1.0;
    double ty_eV = 1.0;
    bool has_defect = false;
    std::size_t defect_x = 4;
    std::size_t defect_y = 1;
    double defect_V_eV = 2.0;
};

struct NEGFRibbonResult {
    std::vector<double> E_grid;
    std::vector<double> T_grid;
    std::vector<NEGFProbe> probes;
    int max_channels_observed = 0;
};

struct NEGFVerifyReport {
    bool passed = false;
    double max_dyson_err = 0.0;
    double max_tm_err = 0.0;
    double max_unitarity_err = 0.0;
    double max_exact_err = 0.0;
    double rtd_peak_err = 0.0;
    std::string reason;
};

inline NEGFVerifyReport verify_negf_1d(
    const NEGF1DParams& p,
    const NEGF1DResult& res) {
    NEGFVerifyReport rep{};
    if (p.L < 2 || !std::isfinite(p.t_eV) || p.t_eV <= 0.0 ||
        p.onsite_V_eV.size() != p.L ||
        res.E_grid.empty() || res.E_grid.size() != res.T_grid.size() ||
        res.probes.empty()) {
        rep.reason = "Invalid 1D NEGF parameters or empty arrays";
        return rep;
    }

    // 1. Cross-check every energy point against independent transfer matrix & unitarity
    for (std::size_t k = 0; k < res.E_grid.size(); ++k) {
        const double E = res.E_grid[k];
        const double T = res.T_grid[k];
        if (!std::isfinite(E) || !std::isfinite(T)) {
            rep.reason = "Non-finite energy or transmission in 1D NEGF";
            return rep;
        }
        const double u_viol = std::max(0.0, std::max(-T, T - 1.0));
        rep.max_unitarity_err = std::max(rep.max_unitarity_err, u_viol);

        const double T_tm = detail::transfer_matrix_1d_transmission(E, p.t_eV, p.onsite_V_eV);
        rep.max_tm_err = std::max(rep.max_tm_err, std::abs(T - T_tm));

        if (p.is_pristine_wire && std::abs(E) < 2.0 * p.t_eV - 1.0e-6) {
            rep.max_exact_err = std::max(rep.max_exact_err, std::abs(T - 1.0));
        }
    }

    // 2. Verify exact Dyson identity (E I - H_C - Sigma_L - Sigma_R) G^r = I
    //    and Landauer trace T(E) = Tr[Gamma_L G^r Gamma_R G^a] on all probes
    const std::size_t M = p.L;
    for (const auto& pr : res.probes) {
        if (pr.Gr.size() != M * M || !std::isfinite(pr.E_eV) || !std::isfinite(pr.T_E)) {
            rep.reason = "Invalid 1D NEGF probe Green's function";
            return rep;
        }
        for (const cpx& z : pr.Gr) {
            if (!detail::is_finite_cpx(z)) {
                rep.reason = "Non-finite entry in 1D NEGF G^r";
                return rep;
            }
        }
        const cpx sig = detail::analytic_1d_self_energy(pr.E_eV, 0.0, p.t_eV);
        const double gamma = -2.0 * sig.imag(); // i*(sig - conj(sig)) = -2 Im(sig) >= 0

        // Compute A * Gr - I where A = E I - H_C - Sigma_L - Sigma_R
        for (std::size_t i = 0; i < M; ++i) {
            cpx diag = cpx(pr.E_eV - p.onsite_V_eV[i], 0.0);
            if (i == 0) diag -= sig;
            if (i + 1 == M) diag -= sig;
            for (std::size_t j = 0; j < M; ++j) {
                cpx val = diag * pr.Gr[i * M + j];
                if (i > 0) val += p.t_eV * pr.Gr[(i - 1) * M + j];
                if (i + 1 < M) val += p.t_eV * pr.Gr[(i + 1) * M + j];
                const cpx target = (i == j) ? cpx(1.0, 0.0) : cpx(0.0, 0.0);
                rep.max_dyson_err = std::max(rep.max_dyson_err, std::abs(val - target));
            }
        }

        // For 1D leads on site 0 and site M-1: Tr[Gamma_L Gr Gamma_R Ga] = gamma_L * gamma_R * |Gr(0, M-1)|^2
        const double T_dyson = gamma * gamma * std::norm(pr.Gr[0 * M + (M - 1)]);
        rep.max_tm_err = std::max(rep.max_tm_err, std::abs(pr.T_E - T_dyson));
    }

    // 3. Check RTD resonant peak T(E_r) = 1.0
    if (p.check_rtd_resonance) {
        const double T_peak_tm = detail::transfer_matrix_1d_transmission(
            res.peak_resonance_E_eV, p.t_eV, p.onsite_V_eV);
        rep.rtd_peak_err = std::max(
            std::abs(res.peak_resonance_T - 1.0),
            std::abs(T_peak_tm - 1.0));
        if (rep.rtd_peak_err >= 1.0e-11) {
            rep.reason = "Symmetric RTD resonance peak |T(E_r) - 1| >= 1e-11";
            return rep;
        }
    }

    if (rep.max_unitarity_err >= 1.0e-12) {
        rep.reason = "1D NEGF unitarity bound violated";
        return rep;
    }
    if (rep.max_dyson_err >= 1.0e-12) {
        rep.reason = "1D NEGF Dyson identity residual >= 1e-12";
        return rep;
    }
    if (rep.max_tm_err >= 1.0e-12) {
        rep.reason = "1D NEGF transfer-matrix cross-check >= 1e-12";
        return rep;
    }
    if (p.is_pristine_wire && rep.max_exact_err >= 1.0e-12) {
        rep.reason = "1D ballistic wire T(E) != 1.0 within 1e-12";
        return rep;
    }

    rep.passed = true;
    rep.reason = "OK";
    return rep;
}

inline bool verify_negf_rtd_iv(const NEGFIVResult& iv) {
    if (iv.bias_V.size() < 10 || iv.bias_V.size() != iv.current_uA.size()) {
        return false;
    }
    for (std::size_t i = 0; i < iv.bias_V.size(); ++i) {
        if (!std::isfinite(iv.bias_V[i]) || !std::isfinite(iv.current_uA[i])) {
            return false;
        }
        if (iv.current_uA[i] < -1.0e-12) {
            return false;
        }
        if (i > 0 && iv.bias_V[i] <= iv.bias_V[i - 1]) {
            return false;
        }
    }
    if (std::abs(iv.bias_V[0]) < 1.0e-12 && std::abs(iv.current_uA[0]) > 1.0e-10) {
        return false;
    }
    if (!iv.has_ndr || iv.valley_bias_V <= iv.peak_bias_V ||
        iv.peak_current_uA <= 0.0 || iv.valley_current_uA <= 0.0 ||
        iv.pvr < 1.2) {
        return false;
    }
    return true;
}

inline NEGFVerifyReport verify_negf_ribbon(
    const NEGFRibbonParams& p,
    const NEGFRibbonResult& res) {
    NEGFVerifyReport rep{};
    if (p.W < 2 || p.L < 2 ||
        !std::isfinite(p.tx_eV) || p.tx_eV <= 0.0 ||
        !std::isfinite(p.ty_eV) || p.ty_eV <= 0.0 ||
        res.E_grid.empty() || res.E_grid.size() != res.T_grid.size() ||
        res.probes.empty()) {
        rep.reason = "Invalid 2D ribbon NEGF parameters or empty arrays";
        return rep;
    }

    const std::size_t W = p.W;
    const std::size_t L = p.L;
    const std::size_t M = W * L;

    // 1. Check unitarity bound 0 <= T(E) <= N_ch(E) <= W and pristine staircase
    for (std::size_t k = 0; k < res.E_grid.size(); ++k) {
        const double E = res.E_grid[k];
        const double T = res.T_grid[k];
        if (!std::isfinite(E) || !std::isfinite(T)) {
            rep.reason = "Non-finite energy or transmission in 2D ribbon";
            return rep;
        }
        int open_ch = 0;
        double min_edge_dist = std::numeric_limits<double>::infinity();
        for (std::size_t m = 0; m < W; ++m) {
            const double km = PI * static_cast<double>(m + 1) / static_cast<double>(W + 1);
            const double eps_m = -2.0 * p.ty_eV * std::cos(km);
            const double d_lo = std::abs(E - (eps_m - 2.0 * p.tx_eV));
            const double d_hi = std::abs(E - (eps_m + 2.0 * p.tx_eV));
            min_edge_dist = std::min({min_edge_dist, d_lo, d_hi});
            if (std::abs(E - eps_m) < 2.0 * p.tx_eV) {
                ++open_ch;
            }
        }
        const double ch_bound = static_cast<double>(open_ch);
        const double u_viol = std::max(0.0, std::max(-T, T - ch_bound));
        rep.max_unitarity_err = std::max(rep.max_unitarity_err, u_viol);

        if (!p.has_defect && min_edge_dist > 1.0e-3) {
            rep.max_exact_err = std::max(rep.max_exact_err, std::abs(T - ch_bound));
        }
    }

    // 2. Verify exact Dyson identity and Landauer trace on all probe energies
    //    using oracle's independent analytical eigenmode self-energy!
    for (const auto& pr : res.probes) {
        if (pr.Gr.size() != M * M || !std::isfinite(pr.E_eV) || !std::isfinite(pr.T_E)) {
            rep.reason = "Invalid 2D ribbon probe Green's function";
            return rep;
        }
        for (const cpx& z : pr.Gr) {
            if (!detail::is_finite_cpx(z)) {
                rep.reason = "Non-finite entry in 2D ribbon G^r";
                return rep;
            }
        }

        int open_ch = 0;
        const auto sigW = detail::analytic_ribbon_self_energy(pr.E_eV, W, p.tx_eV, p.ty_eV, open_ch);
        (void)open_ch;

        // Build A = E I - H_C - Sigma_L - Sigma_R (where site index = x * W + y)
        std::vector<cpx> A(M * M, cpx(0.0, 0.0));
        for (std::size_t x = 0; x < L; ++x) {
            for (std::size_t y = 0; y < W; ++y) {
                const std::size_t idx = x * W + y;
                double V = 0.0;
                if (p.has_defect && x == p.defect_x && y == p.defect_y) {
                    V = p.defect_V_eV;
                }
                A[idx * M + idx] = cpx(pr.E_eV - V, 0.0);
                if (y > 0) A[idx * M + (idx - 1)] += cpx(p.ty_eV, 0.0);
                if (y + 1 < W) A[idx * M + (idx + 1)] += cpx(p.ty_eV, 0.0);
                if (x > 0) A[idx * M + (idx - W)] += cpx(p.tx_eV, 0.0);
                if (x + 1 < L) A[idx * M + (idx + W)] += cpx(p.tx_eV, 0.0);
            }
        }
        // Subtract Sigma_L on x = 0 block and Sigma_R on x = L-1 block
        const std::size_t r_off = (L - 1) * W;
        for (std::size_t y1 = 0; y1 < W; ++y1) {
            for (std::size_t y2 = 0; y2 < W; ++y2) {
                A[y1 * M + y2] -= sigW[y1 * W + y2];
                A[(r_off + y1) * M + (r_off + y2)] -= sigW[y1 * W + y2];
            }
        }

        // Check ||A * Gr - I||_inf
        for (std::size_t i = 0; i < M; ++i) {
            for (std::size_t j = 0; j < M; ++j) {
                cpx acc(0.0, 0.0);
                for (std::size_t k = 0; k < M; ++k) {
                    acc += A[i * M + k] * pr.Gr[k * M + j];
                }
                const cpx target = (i == j) ? cpx(1.0, 0.0) : cpx(0.0, 0.0);
                rep.max_dyson_err = std::max(rep.max_dyson_err, std::abs(acc - target));
            }
        }

        // Compute T_oracle = Re Tr[Gamma_L Gr_{0,L-1} Gamma_R Gr_{0,L-1}^H]
        std::vector<cpx> gamW(W * W, cpx(0.0, 0.0));
        for (std::size_t y1 = 0; y1 < W; ++y1) {
            for (std::size_t y2 = 0; y2 < W; ++y2) {
                const cpx s12 = sigW[y1 * W + y2];
                const cpx s21 = sigW[y2 * W + y1];
                gamW[y1 * W + y2] = cpx(0.0, 1.0) * (s12 - std::conj(s21));
            }
        }
        // X = Gamma_L * Gr_{0,L-1}  (W x W)
        std::vector<cpx> X(W * W, cpx(0.0, 0.0));
        for (std::size_t i = 0; i < W; ++i) {
            for (std::size_t j = 0; j < W; ++j) {
                cpx acc(0.0, 0.0);
                for (std::size_t k = 0; k < W; ++k) {
                    acc += gamW[i * W + k] * pr.Gr[k * M + (r_off + j)];
                }
                X[i * W + j] = acc;
            }
        }
        // Y = Gamma_R * (Gr_{0,L-1})^H  (W x W)
        std::vector<cpx> Y(W * W, cpx(0.0, 0.0));
        for (std::size_t i = 0; i < W; ++i) {
            for (std::size_t j = 0; j < W; ++j) {
                cpx acc(0.0, 0.0);
                for (std::size_t k = 0; k < W; ++k) {
                    acc += gamW[i * W + k] * std::conj(pr.Gr[j * M + (r_off + k)]);
                }
                Y[i * W + j] = acc;
            }
        }
        cpx tr(0.0, 0.0);
        for (std::size_t i = 0; i < W; ++i) {
            for (std::size_t k = 0; k < W; ++k) {
                tr += X[i * W + k] * Y[k * W + i];
            }
        }
        rep.max_tm_err = std::max(rep.max_tm_err, std::abs(pr.T_E - tr.real()));
    }

    if (rep.max_unitarity_err >= 1.0e-12) {
        rep.reason = "2D ribbon NEGF unitarity bound violated";
        return rep;
    }
    if (rep.max_dyson_err >= 1.0e-12) {
        rep.reason = "2D ribbon NEGF Dyson identity residual >= 1e-12";
        return rep;
    }
    if (rep.max_tm_err >= 1.0e-11) {
        rep.reason = "2D ribbon NEGF Landauer trace mismatch >= 1e-11";
        return rep;
    }
    if (!p.has_defect && rep.max_exact_err >= 1.0e-10) {
        rep.reason = "Pristine 2D ribbon quantized conductance step mismatch >= 1e-10";
        return rep;
    }

    rep.passed = true;
    rep.reason = "OK";
    return rep;
}

} // namespace northstar::mat::oracle_v7
