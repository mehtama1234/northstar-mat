#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace northstar::mat::oracle_v5 {

inline constexpr double KB_EV_PER_K = 8.617333262e-5; // Boltzmann constant (eV/K)

// ============================================================================
// 1. 2D Cahn-Hilliard Phase-Field Spinodal Decomposition Oracle
//    Periodic N x N grid with double-well Ginzburg-Landau free energy:
//      F[c] = sum_{x,y} (0.25*(c^2 - 1)^2 + 0.5*eps^2*|grad c|^2) * dx^2
//    Using forward differences for |grad c|^2 so that the exact discrete
//    variational derivative (1/dx^2) dF/dc is identically:
//      mu[y,x] = c^3 - c - eps^2 * laplacian(c)[y,x]
//    Independently verifies:
//      1. Exact mass/concentration conservation |mean(c_t) - mean(c_0)| < 1e-11
//      2. Monotonic free-energy dissipation F[c_{t+1}] <= F[c_t] + 1e-11
//      3. Exact discrete chemical potential match ||mu_solver - mu_oracle||_inf < 1e-12
//      4. Bounded finite concentration & non-trivial phase separation (var(c_T) > var(c_0))
// ============================================================================

struct CahnHilliardParams {
    std::size_t N = 64;
    double dx = 1.0;
    double eps = 1.0;
    double mobility = 1.0;
    double dt = 0.05;
};

struct CahnHilliardStats {
    double mean = 0.0;
    double variance = 0.0;
    double min_c = 0.0;
    double max_c = 0.0;
    double free_energy = 0.0;
};

struct CahnHilliardTrajectory {
    std::vector<std::vector<double>> snapshots; // c_0, c_1, ..., c_T (each N*N)
    std::vector<double> final_mu;               // Solver-reported mu at c_T (N*N)
};

struct CahnHilliardVerifyReport {
    bool passed = false;
    double max_mass_err = 0.0;
    double max_energy_increase = 0.0;
    double initial_free_energy = 0.0;
    double final_free_energy = 0.0;
    double mu_linf_err = 0.0;
    double initial_variance = 0.0;
    double final_variance = 0.0;
    double min_c = 0.0;
    double max_c = 0.0;
    std::string message;
};

inline bool is_valid_ch_params(const CahnHilliardParams& p, std::string& reason) {
    if (p.N < 8) {
        reason = "CahnHilliard grid N must be >= 8";
        return false;
    }
    if (!std::isfinite(p.dx) || p.dx <= 0.0 ||
        !std::isfinite(p.eps) || p.eps <= 0.0 ||
        !std::isfinite(p.mobility) || p.mobility <= 0.0 ||
        !std::isfinite(p.dt) || p.dt <= 0.0) {
        reason = "CahnHilliard parameters (dx, eps, mobility, dt) must be finite and > 0";
        return false;
    }
    return true;
}

inline std::vector<double> compute_ch_chemical_potential(const CahnHilliardParams& p,
                                                         const std::vector<double>& c) {
    const std::size_t N = p.N;
    const double inv_dx2 = 1.0 / (p.dx * p.dx);
    const double eps2_inv_dx2 = (p.eps * p.eps) * inv_dx2;
    std::vector<double> mu(N * N, 0.0);

    for (std::size_t y = 0; y < N; ++y) {
        const std::size_t yp = (y + 1 < N) ? (y + 1) : 0;
        const std::size_t ym = (y > 0) ? (y - 1) : (N - 1);
        const std::size_t row = y * N;
        const std::size_t row_p = yp * N;
        const std::size_t row_m = ym * N;
        for (std::size_t x = 0; x < N; ++x) {
            const std::size_t xp = (x + 1 < N) ? (x + 1) : 0;
            const std::size_t xm = (x > 0) ? (x - 1) : (N - 1);
            const double cij = c[row + x];
            const double lap_stencil = c[row + xp] + c[row + xm] + c[row_p + x] + c[row_m + x] - 4.0 * cij;
            mu[row + x] = cij * cij * cij - cij - eps2_inv_dx2 * lap_stencil;
        }
    }
    return mu;
}

inline double compute_ch_free_energy(const CahnHilliardParams& p,
                                     const std::vector<double>& c) {
    const std::size_t N = p.N;
    const double dx2 = p.dx * p.dx;
    const double inv_dx2 = 1.0 / dx2;
    const double half_eps2_inv_dx2 = 0.5 * (p.eps * p.eps) * inv_dx2;
    double F = 0.0;

    for (std::size_t y = 0; y < N; ++y) {
        const std::size_t yp = (y + 1 < N) ? (y + 1) : 0;
        const std::size_t row = y * N;
        const std::size_t row_p = yp * N;
        for (std::size_t x = 0; x < N; ++x) {
            const std::size_t xp = (x + 1 < N) ? (x + 1) : 0;
            const double cij = c[row + x];
            const double well = 0.25 * (cij * cij - 1.0) * (cij * cij - 1.0);
            const double dcx = c[row + xp] - cij;
            const double dcy = c[row_p + x] - cij;
            const double grad_term = half_eps2_inv_dx2 * (dcx * dcx + dcy * dcy);
            F += (well + grad_term) * dx2;
        }
    }
    return F;
}

inline CahnHilliardStats compute_ch_stats(const CahnHilliardParams& p,
                                          const std::vector<double>& c) {
    CahnHilliardStats st{};
    const std::size_t M = c.size();
    if (M == 0) {
        return st;
    }
    double sum = 0.0;
    double mn = c[0];
    double mx = c[0];
    for (std::size_t i = 0; i < M; ++i) {
        const double v = c[i];
        sum += v;
        if (v < mn) mn = v;
        if (v > mx) mx = v;
    }
    const double mean = sum / static_cast<double>(M);
    double var_sum = 0.0;
    for (std::size_t i = 0; i < M; ++i) {
        const double d = c[i] - mean;
        var_sum += d * d;
    }
    st.mean = mean;
    st.variance = var_sum / static_cast<double>(M);
    st.min_c = mn;
    st.max_c = mx;
    st.free_energy = compute_ch_free_energy(p, c);
    return st;
}

inline CahnHilliardVerifyReport verify_cahn_hilliard(const CahnHilliardParams& p,
                                                     const CahnHilliardTrajectory& traj,
                                                     double mass_tol = 1e-11,
                                                     double energy_tol = 1e-11,
                                                     double mu_tol = 1e-12,
                                                     double bound_limit = 2.0) {
    CahnHilliardVerifyReport rep{};
    std::string reason;
    if (!is_valid_ch_params(p, reason)) {
        rep.message = reason;
        return rep;
    }
    if (traj.snapshots.size() < 2) {
        rep.message = "CahnHilliard trajectory must contain at least 2 snapshots (c_0, ..., c_T)";
        return rep;
    }
    const std::size_t M = p.N * p.N;
    if (traj.final_mu.size() != M) {
        rep.message = "final_mu size does not match N*N";
        return rep;
    }

    for (std::size_t t = 0; t < traj.snapshots.size(); ++t) {
        if (traj.snapshots[t].size() != M) {
            rep.message = "Snapshot size does not match N*N";
            return rep;
        }
        for (std::size_t i = 0; i < M; ++i) {
            const double v = traj.snapshots[t][i];
            if (!std::isfinite(v)) {
                rep.message = "Non-finite (NaN/Inf) concentration value in snapshot";
                return rep;
            }
            if (std::abs(v) > bound_limit) {
                rep.message = "Concentration exceeds boundedness limit";
                return rep;
            }
        }
    }
    for (std::size_t i = 0; i < M; ++i) {
        if (!std::isfinite(traj.final_mu[i])) {
            rep.message = "Non-finite (NaN/Inf) value in final_mu";
            return rep;
        }
    }

    const CahnHilliardStats st0 = compute_ch_stats(p, traj.snapshots.front());
    rep.initial_free_energy = st0.free_energy;
    rep.initial_variance = st0.variance;

    double prev_F = st0.free_energy;
    double max_mass_err = 0.0;
    double max_e_inc = 0.0;
    CahnHilliardStats st_last = st0;

    for (std::size_t t = 1; t < traj.snapshots.size(); ++t) {
        const CahnHilliardStats st = compute_ch_stats(p, traj.snapshots[t]);
        const double dm = std::abs(st.mean - st0.mean);
        if (dm > max_mass_err) {
            max_mass_err = dm;
        }
        const double dF = st.free_energy - prev_F;
        if (dF > max_e_inc) {
            max_e_inc = dF;
        }
        prev_F = st.free_energy;
        st_last = st;
    }

    rep.max_mass_err = max_mass_err;
    rep.max_energy_increase = max_e_inc;
    rep.final_free_energy = st_last.free_energy;
    rep.final_variance = st_last.variance;
    rep.min_c = st_last.min_c;
    rep.max_c = st_last.max_c;

    // 1. Exact mass conservation
    if (rep.max_mass_err >= mass_tol) {
        rep.message = "Mass conservation violated (|mean(c_t) - mean(c_0)| >= 1e-11)";
        return rep;
    }

    // 2. Monotonic Ginzburg-Landau free-energy dissipation
    if (rep.max_energy_increase > energy_tol) {
        rep.message = "Free energy increased (F[c_{t+1}] > F[c_t] + 1e-11)";
        return rep;
    }

    // 3. Exact discrete chemical potential check at c_T
    const std::vector<double> oracle_mu = compute_ch_chemical_potential(p, traj.snapshots.back());
    double max_mu_err = 0.0;
    for (std::size_t i = 0; i < M; ++i) {
        const double err = std::abs(traj.final_mu[i] - oracle_mu[i]);
        if (err > max_mu_err) {
            max_mu_err = err;
        }
    }
    rep.mu_linf_err = max_mu_err;
    if (rep.mu_linf_err >= mu_tol) {
        rep.message = "Discrete chemical potential mismatch (||mu_solver - mu_oracle||_inf >= 1e-12)";
        return rep;
    }

    // 4. Non-trivial spinodal phase separation
    if (!(rep.final_variance > rep.initial_variance)) {
        rep.message = "Non-trivial phase separation failed (var(c_T) <= var(c_0))";
        return rep;
    }

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

// ============================================================================
// 2. Rejection-Free BKL Kinetic Monte Carlo (KMC) Surface Diffusion Oracle
//    2D periodic L x L square crystal surface with binary occupancy {0, 1}.
//    Each occupied site i with n_nn in {0..4} occupied nearest neighbors
//    can hop to any empty nearest neighbor with exact Arrhenius rate:
//      r_i = nu_0 * exp(-(E_diff + n_nn * E_bond) / (k_B * T))
//    Independently verifies:
//      1. Valid binary lattice occupancy (strictly 0 or 1)
//      2. Exact atom-count conservation N_atoms(T) == N_atoms(0)
//      3. Positive stochastic time advancement t_KMC > 0
//      4. Exact total propensity |R_solver - R_oracle| / R_oracle < 1e-12
// ============================================================================

struct KMCParams {
    std::size_t L = 32;
    double temperature_K = 450.0;
    double nu0_hz = 1.0e13;
    double E_diff_eV = 0.45;
    double E_bond_eV = 0.18;
};

struct KMCResult {
    std::vector<std::uint8_t> initial_lattice; // L*L binary occupancy (0 or 1)
    std::vector<std::uint8_t> final_lattice;   // L*L binary occupancy (0 or 1)
    double reported_final_total_rate = 0.0;    // R_solver at final_lattice (s^-1)
    double total_time_s = 0.0;                 // Cumulative stochastic KMC time (s)
    std::size_t num_events = 0;                // Number of executed hop events
    double initial_roughness = 0.0;            // Broken bonds per atom at t=0
    double final_roughness = 0.0;              // Broken bonds per atom at t=T
};

struct KMCVerifyReport {
    bool passed = false;
    std::size_t initial_atoms = 0;
    std::size_t final_atoms = 0;
    double oracle_total_rate = 0.0;
    double total_rate_rel_err = 0.0;
    double oracle_initial_roughness = 0.0;
    double oracle_final_roughness = 0.0;
    std::string message;
};

inline bool is_valid_kmc_params(const KMCParams& p, std::string& reason) {
    if (p.L < 4) {
        reason = "KMC lattice side L must be >= 4";
        return false;
    }
    if (!std::isfinite(p.temperature_K) || p.temperature_K <= 0.0 ||
        !std::isfinite(p.nu0_hz) || p.nu0_hz <= 0.0 ||
        !std::isfinite(p.E_diff_eV) || p.E_diff_eV < 0.0 ||
        !std::isfinite(p.E_bond_eV) || p.E_bond_eV < 0.0) {
        reason = "Invalid KMCParams (T, nu0 must be finite > 0; E_diff, E_bond finite >= 0)";
        return false;
    }
    return true;
}

inline double compute_kmc_hop_rate(const KMCParams& p, int n_nn) {
    const double E_i = p.E_diff_eV + static_cast<double>(n_nn) * p.E_bond_eV;
    return p.nu0_hz * std::exp(-E_i / (KB_EV_PER_K * p.temperature_K));
}

inline double compute_kmc_total_rate(const KMCParams& p,
                                     const std::vector<std::uint8_t>& lattice) {
    const std::size_t L = p.L;
    double rate_table[5];
    for (int n = 0; n <= 4; ++n) {
        rate_table[n] = compute_kmc_hop_rate(p, n);
    }

    double R_total = 0.0;
    for (std::size_t y = 0; y < L; ++y) {
        const std::size_t yp = (y + 1 < L) ? (y + 1) : 0;
        const std::size_t ym = (y > 0) ? (y - 1) : (L - 1);
        const std::size_t row = y * L;
        const std::size_t row_p = yp * L;
        const std::size_t row_m = ym * L;
        for (std::size_t x = 0; x < L; ++x) {
            if (lattice[row + x] == 0) {
                continue;
            }
            const std::size_t xp = (x + 1 < L) ? (x + 1) : 0;
            const std::size_t xm = (x > 0) ? (x - 1) : (L - 1);
            const int n_nn = static_cast<int>(lattice[row + xp]) +
                             static_cast<int>(lattice[row + xm]) +
                             static_cast<int>(lattice[row_p + x]) +
                             static_cast<int>(lattice[row_m + x]);
            const int n_empty = 4 - n_nn;
            if (n_empty > 0) {
                R_total += static_cast<double>(n_empty) * rate_table[n_nn];
            }
        }
    }
    return R_total;
}

// Broken-bond density per atom (measures surface step-edge roughness; lower = smoother/more compact)
inline double compute_kmc_roughness(std::size_t L,
                                    const std::vector<std::uint8_t>& lattice) {
    std::size_t n_atoms = 0;
    std::size_t broken_bonds = 0;
    for (std::size_t y = 0; y < L; ++y) {
        const std::size_t yp = (y + 1 < L) ? (y + 1) : 0;
        const std::size_t row = y * L;
        const std::size_t row_p = yp * L;
        for (std::size_t x = 0; x < L; ++x) {
            const std::size_t xp = (x + 1 < L) ? (x + 1) : 0;
            const std::uint8_t occ = lattice[row + x];
            n_atoms += occ;
            if (occ != lattice[row + xp]) {
                ++broken_bonds;
            }
            if (occ != lattice[row_p + x]) {
                ++broken_bonds;
            }
        }
    }
    if (n_atoms == 0) {
        return 0.0;
    }
    return static_cast<double>(broken_bonds) / static_cast<double>(n_atoms);
}

inline KMCVerifyReport verify_kmc(const KMCParams& p,
                                  const KMCResult& res,
                                  double rate_rel_tol = 1e-12) {
    KMCVerifyReport rep{};
    std::string reason;
    if (!is_valid_kmc_params(p, reason)) {
        rep.message = reason;
        return rep;
    }
    const std::size_t M = p.L * p.L;
    if (res.initial_lattice.size() != M || res.final_lattice.size() != M) {
        rep.message = "KMC lattice dimensions do not match L*L";
        return rep;
    }
    if (!std::isfinite(res.reported_final_total_rate) ||
        !std::isfinite(res.total_time_s)) {
        rep.message = "Non-finite KMC total rate or time";
        return rep;
    }
    if (res.num_events == 0) {
        rep.message = "KMC num_events must be > 0";
        return rep;
    }
    if (res.total_time_s <= 0.0) {
        rep.message = "KMC stochastic time advancement must be strictly positive (t_KMC > 0)";
        return rep;
    }

    std::size_t n0 = 0;
    std::size_t nT = 0;
    for (std::size_t i = 0; i < M; ++i) {
        const std::uint8_t a = res.initial_lattice[i];
        const std::uint8_t b = res.final_lattice[i];
        if ((a != 0 && a != 1) || (b != 0 && b != 1)) {
            rep.message = "Invalid lattice occupancy (must be strictly 0 or 1)";
            return rep;
        }
        n0 += a;
        nT += b;
    }
    rep.initial_atoms = n0;
    rep.final_atoms = nT;

    if (n0 == 0 || n0 == M) {
        rep.message = "Degenerate KMC lattice (empty or completely full)";
        return rep;
    }
    if (nT != n0) {
        rep.message = "Atom-count conservation violated (N_atoms(T) != N_atoms(0))";
        return rep;
    }

    rep.oracle_total_rate = compute_kmc_total_rate(p, res.final_lattice);
    if (rep.oracle_total_rate <= 0.0 || !std::isfinite(rep.oracle_total_rate)) {
        rep.message = "Oracle KMC total rate is non-positive or non-finite";
        return rep;
    }

    rep.total_rate_rel_err = std::abs(res.reported_final_total_rate - rep.oracle_total_rate) /
                             rep.oracle_total_rate;
    if (rep.total_rate_rel_err >= rate_rel_tol) {
        rep.message = "KMC total propensity mismatch (|R_solver - R_oracle| / R_oracle >= 1e-12)";
        return rep;
    }

    rep.oracle_initial_roughness = compute_kmc_roughness(p.L, res.initial_lattice);
    rep.oracle_final_roughness = compute_kmc_roughness(p.L, res.final_lattice);

    rep.passed = true;
    rep.message = "PASS";
    return rep;
}

} // namespace northstar::mat::oracle_v5
