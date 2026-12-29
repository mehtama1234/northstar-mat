#include "../oracle/mat_v5_oracle.hpp"

#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

using namespace northstar::mat::oracle_v5;

namespace {

CahnHilliardTrajectory make_valid_ch_trajectory(const CahnHilliardParams& p) {
    const std::size_t N = p.N;
    const std::size_t M = N * N;
    std::vector<double> c(M, 0.0);
    std::mt19937_64 rng(5001ULL);
    std::uniform_real_distribution<double> dist(-0.08, 0.08);
    double sum = 0.0;
    for (std::size_t i = 0; i < M; ++i) {
        c[i] = dist(rng);
        sum += c[i];
    }
    const double mean = sum / static_cast<double>(M);
    for (std::size_t i = 0; i < M; ++i) {
        c[i] -= mean;
    }

    CahnHilliardTrajectory traj;
    traj.snapshots.push_back(c);

    // Advance 1500 stable explicit steps (dt_sub = 0.01, T = 15.0) so spinodal modes grow past initial noise
    const double dt_sub = 0.01;
    const double inv_dx2 = 1.0 / (p.dx * p.dx);
    std::vector<double> c_next(M, 0.0);
    for (int step = 0; step < 1500; ++step) {
        const std::vector<double> mu = compute_ch_chemical_potential(p, c);
        for (std::size_t y = 0; y < N; ++y) {
            const std::size_t yp = (y + 1 < N) ? (y + 1) : 0;
            const std::size_t ym = (y > 0) ? (y - 1) : (N - 1);
            const std::size_t row = y * N;
            const std::size_t row_p = yp * N;
            const std::size_t row_m = ym * N;
            for (std::size_t x = 0; x < N; ++x) {
                const std::size_t xp = (x + 1 < N) ? (x + 1) : 0;
                const std::size_t xm = (x > 0) ? (x - 1) : (N - 1);
                const double lap_mu = (mu[row + xp] + mu[row + xm] + mu[row_p + x] + mu[row_m + x] - 4.0 * mu[row + x]) * inv_dx2;
                c_next[row + x] = c[row + x] + dt_sub * p.mobility * lap_mu;
            }
        }
        c.swap(c_next);
        if ((step + 1) % 300 == 0) {
            traj.snapshots.push_back(c);
        }
    }
    traj.final_mu = compute_ch_chemical_potential(p, traj.snapshots.back());
    return traj;
}

KMCResult make_valid_kmc_result(const KMCParams& p) {
    const std::size_t M = p.L * p.L;
    KMCResult res{};
    res.initial_lattice.assign(M, 0);
    for (std::size_t i = 0; i < M / 4; ++i) {
        res.initial_lattice[(i * 3) % M] = 1;
    }
    res.final_lattice = res.initial_lattice;
    // Perform a valid single-atom hop (swap an occupied site with an empty site)
    std::size_t src = 0;
    std::size_t dst = 0;
    for (std::size_t i = 0; i < M; ++i) {
        if (res.final_lattice[i] == 1) { src = i; break; }
    }
    for (std::size_t i = 0; i < M; ++i) {
        if (res.final_lattice[i] == 0) { dst = i; break; }
    }
    res.final_lattice[src] = 0;
    res.final_lattice[dst] = 1;

    res.reported_final_total_rate = compute_kmc_total_rate(p, res.final_lattice);
    res.total_time_s = 1.25e-5;
    res.num_events = 100;
    res.initial_roughness = compute_kmc_roughness(p.L, res.initial_lattice);
    res.final_roughness = compute_kmc_roughness(p.L, res.final_lattice);
    return res;
}

} // namespace

int main() {
    int passed = 0;
    int total = 0;

    auto check = [&](const std::string& name, bool cond) {
        ++total;
        if (cond) {
            ++passed;
            std::cout << "[PASS] " << name << "\n";
        } else {
            std::cout << "[FAIL] " << name << "\n";
        }
    };

    // ------------------------------------------------------------------------
    // A. 2D Cahn-Hilliard Phase-Field Oracle Tests (Tests 1-9)
    // ------------------------------------------------------------------------
    {
        CahnHilliardParams p{};
        p.N = 16;
        p.dx = 1.0;
        p.eps = 1.0;
        p.mobility = 1.0;
        p.dt = 0.01;

        const CahnHilliardTrajectory good = make_valid_ch_trajectory(p);
        const auto rep_ok = verify_cahn_hilliard(p, good);
        check("T01_CH_Valid_Spinodal_Trajectory_Accepted",
              rep_ok.passed && rep_ok.max_mass_err < 1e-11 &&
              rep_ok.max_energy_increase <= 1e-11 && rep_ok.mu_linf_err < 1e-12 &&
              rep_ok.final_variance > rep_ok.initial_variance);

        // Adversarial: mass non-conservation rejected
        CahnHilliardTrajectory bad_mass = good;
        bad_mass.snapshots.back()[0] += 1e-6;
        bad_mass.final_mu = compute_ch_chemical_potential(p, bad_mass.snapshots.back());
        const auto rep_mass = verify_cahn_hilliard(p, bad_mass);
        check("T02_CH_Mass_NonConservation_Rejected", !rep_mass.passed);

        // Adversarial: free-energy increase rejected (reverse snapshot order)
        CahnHilliardTrajectory bad_energy = good;
        std::swap(bad_energy.snapshots[1], bad_energy.snapshots[2]);
        bad_energy.final_mu = compute_ch_chemical_potential(p, bad_energy.snapshots.back());
        const auto rep_energy = verify_cahn_hilliard(p, bad_energy);
        check("T03_CH_FreeEnergy_Increase_Rejected", !rep_energy.passed);

        // Adversarial: wrong discrete chemical potential rejected
        CahnHilliardTrajectory bad_mu = good;
        bad_mu.final_mu[5] += 1e-8;
        const auto rep_mu = verify_cahn_hilliard(p, bad_mu);
        check("T04_CH_Wrong_ChemicalPotential_Rejected", !rep_mu.passed);

        // Adversarial: NaN concentration rejected
        CahnHilliardTrajectory bad_nan = good;
        bad_nan.snapshots.back()[3] = std::numeric_limits<double>::quiet_NaN();
        const auto rep_nan = verify_cahn_hilliard(p, bad_nan);
        check("T05_CH_NaN_Concentration_Rejected", !rep_nan.passed);

        // Adversarial: NaN chemical potential rejected
        CahnHilliardTrajectory bad_mu_nan = good;
        bad_mu_nan.final_mu[0] = std::numeric_limits<double>::quiet_NaN();
        const auto rep_mu_nan = verify_cahn_hilliard(p, bad_mu_nan);
        check("T06_CH_NaN_ChemicalPotential_Rejected", !rep_mu_nan.passed);

        // Adversarial: unbounded concentration blow-up rejected
        CahnHilliardTrajectory bad_bound = good;
        bad_bound.snapshots.back()[0] = 5.0;
        bad_bound.snapshots.back()[1] = -5.0;
        bad_bound.final_mu = compute_ch_chemical_potential(p, bad_bound.snapshots.back());
        const auto rep_bound = verify_cahn_hilliard(p, bad_bound);
        check("T07_CH_Unbounded_Concentration_Rejected", !rep_bound.passed);

        // Adversarial: zero evolution / no phase separation (var(c_T) == var(c_0)) rejected
        CahnHilliardTrajectory bad_static = good;
        bad_static.snapshots = {good.snapshots.front(), good.snapshots.front()};
        bad_static.final_mu = compute_ch_chemical_potential(p, bad_static.snapshots.back());
        const auto rep_static = verify_cahn_hilliard(p, bad_static);
        check("T08_CH_No_PhaseSeparation_Rejected", !rep_static.passed);

        // Adversarial: too few snapshots rejected
        CahnHilliardTrajectory bad_len = good;
        bad_len.snapshots.resize(1);
        const auto rep_len = verify_cahn_hilliard(p, bad_len);
        check("T09_CH_Single_Snapshot_Rejected", !rep_len.passed);
    }

    // ------------------------------------------------------------------------
    // B. BKL Kinetic Monte Carlo (KMC) Surface Diffusion Oracle Tests (Tests 10-16)
    // ------------------------------------------------------------------------
    {
        KMCParams kp{};
        kp.L = 16;
        kp.temperature_K = 450.0;
        kp.nu0_hz = 1.0e13;
        kp.E_diff_eV = 0.45;
        kp.E_bond_eV = 0.18;

        const KMCResult good = make_valid_kmc_result(kp);
        const auto rep_ok = verify_kmc(kp, good);
        check("T10_KMC_Valid_SurfaceDiffusion_Accepted",
              rep_ok.passed && rep_ok.total_rate_rel_err < 1e-12 &&
              rep_ok.initial_atoms == rep_ok.final_atoms);

        // Adversarial: wrong total propensity rate rejected
        KMCResult bad_rate = good;
        bad_rate.reported_final_total_rate *= (1.0 + 1e-8);
        const auto rep_rate = verify_kmc(kp, bad_rate);
        check("T11_KMC_Wrong_TotalRate_Rejected", !rep_rate.passed);

        // Adversarial: atom-count change rejected
        KMCResult bad_atoms = good;
        for (std::size_t i = 0; i < bad_atoms.final_lattice.size(); ++i) {
            if (bad_atoms.final_lattice[i] == 0) {
                bad_atoms.final_lattice[i] = 1;
                break;
            }
        }
        bad_atoms.reported_final_total_rate = compute_kmc_total_rate(kp, bad_atoms.final_lattice);
        const auto rep_atoms = verify_kmc(kp, bad_atoms);
        check("T12_KMC_AtomCount_Change_Rejected", !rep_atoms.passed);

        // Adversarial: negative KMC time rejected
        KMCResult bad_neg_t = good;
        bad_neg_t.total_time_s = -1e-6;
        const auto rep_neg_t = verify_kmc(kp, bad_neg_t);
        check("T13_KMC_Negative_Time_Rejected", !rep_neg_t.passed);

        // Adversarial: zero KMC time rejected
        KMCResult bad_zero_t = good;
        bad_zero_t.total_time_s = 0.0;
        const auto rep_zero_t = verify_kmc(kp, bad_zero_t);
        check("T14_KMC_Zero_Time_Rejected", !rep_zero_t.passed);

        // Adversarial: invalid lattice occupancy (value 2) rejected
        KMCResult bad_occ = good;
        bad_occ.final_lattice[0] = 2;
        const auto rep_occ = verify_kmc(kp, bad_occ);
        check("T15_KMC_Invalid_Occupancy_Rejected", !rep_occ.passed);

        // Adversarial: NaN total rate rejected
        KMCResult bad_nan_r = good;
        bad_nan_r.reported_final_total_rate = std::numeric_limits<double>::quiet_NaN();
        const auto rep_nan_r = verify_kmc(kp, bad_nan_r);
        check("T16_KMC_NaN_TotalRate_Rejected", !rep_nan_r.passed);
    }

    std::cout << "\nSummary: " << passed << " / " << total << " v5 oracle tests passed.\n";
    return (passed == total) ? 0 : 1;
}
