#include "../oracle/md_oracle.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <string>

using namespace northstar::mat::oracle;

namespace {

AtomSystem make_test_ionic_system(std::size_t n_side, double spacing, ForceParams& p) {
    AtomSystem sys;
    const std::size_t N = n_side * n_side * n_side;
    sys.resize(N);
    p.box_L = static_cast<double>(n_side) * spacing;
    p.rc = std::min(6.5, 0.45 * p.box_L);
    p.lj_epsilon = 0.018;
    p.lj_sigma = 2.60;
    p.kappa = 0.45;
    p.eps_r = 4.0;

    std::mt19937_64 rng(42);
    std::uniform_real_distribution<double> disp(-0.18, 0.18);
    std::normal_distribution<double> vel(0.0, 0.008);

    std::size_t idx = 0;
    double px = 0.0, py = 0.0, pz = 0.0, total_m = 0.0;
    for (std::size_t ix = 0; ix < n_side; ++ix) {
        for (std::size_t iy = 0; iy < n_side; ++iy) {
            for (std::size_t iz = 0; iz < n_side; ++iz) {
                sys.x[idx] = (static_cast<double>(ix) + 0.5) * spacing + disp(rng);
                sys.y[idx] = (static_cast<double>(iy) + 0.5) * spacing + disp(rng);
                sys.z[idx] = (static_cast<double>(iz) + 0.5) * spacing + disp(rng);
                const bool cation = ((ix + iy + iz) % 2 == 0);
                sys.q[idx] = cation ? 1.0 : -1.0;
                sys.m[idx] = cation ? 6.941 : 32.06;
                sys.vx[idx] = vel(rng);
                sys.vy[idx] = vel(rng);
                sys.vz[idx] = vel(rng);
                px += sys.m[idx] * sys.vx[idx];
                py += sys.m[idx] * sys.vy[idx];
                pz += sys.m[idx] * sys.vz[idx];
                total_m += sys.m[idx];
                ++idx;
            }
        }
    }
    // Zero total linear momentum
    const double vcm_x = px / total_m;
    const double vcm_y = py / total_m;
    const double vcm_z = pz / total_m;
    for (std::size_t i = 0; i < N; ++i) {
        sys.vx[i] -= vcm_x;
        sys.vy[i] -= vcm_y;
        sys.vz[i] -= vcm_z;
    }
    return sys;
}

void run_nve_steps_oracle(AtomSystem& sys, const ForceParams& p, double dt_fs, int steps) {
    ForceResult f = compute_reference_forces(sys, p);
    const double L = p.box_L;
    for (int s = 0; s < steps; ++s) {
        for (std::size_t i = 0; i < sys.N; ++i) {
            const double inv_m = K_ACC_A2_FS2_PER_EV_U / sys.m[i];
            sys.vx[i] += 0.5 * dt_fs * f.fx[i] * inv_m;
            sys.vy[i] += 0.5 * dt_fs * f.fy[i] * inv_m;
            sys.vz[i] += 0.5 * dt_fs * f.fz[i] * inv_m;
            sys.x[i] += dt_fs * sys.vx[i];
            sys.y[i] += dt_fs * sys.vy[i];
            sys.z[i] += dt_fs * sys.vz[i];
            sys.x[i] -= L * std::floor(sys.x[i] / L);
            sys.y[i] -= L * std::floor(sys.y[i] / L);
            sys.z[i] -= L * std::floor(sys.z[i] / L);
        }
        f = compute_reference_forces(sys, p);
        for (std::size_t i = 0; i < sys.N; ++i) {
            const double inv_m = K_ACC_A2_FS2_PER_EV_U / sys.m[i];
            sys.vx[i] += 0.5 * dt_fs * f.fx[i] * inv_m;
            sys.vy[i] += 0.5 * dt_fs * f.fy[i] * inv_m;
            sys.vz[i] += 0.5 * dt_fs * f.fz[i] * inv_m;
        }
    }
}

int g_passed = 0;
int g_failed = 0;

void expect(bool cond, const std::string& name) {
    if (cond) {
        std::cout << "[PASS] " << name << "\n";
        ++g_passed;
    } else {
        std::cerr << "[FAIL] " << name << "\n";
        ++g_failed;
    }
}

} // namespace

int main() {
    ForceParams p{};
    const AtomSystem sys = make_test_ionic_system(4, 3.6, p);
    const ForceResult ref = compute_reference_forces(sys, p);

    // 1. Valid force & energy check
    {
        const auto rep = verify_forces(sys, p, ref);
        expect(rep.passed && rep.force_linf_err == 0.0 && rep.newton3_linf < 1e-13,
               "01_valid_forces_and_energy_accepted");
    }

    // 2. Perturbed force rejected
    {
        ForceResult bad = ref;
        bad.fx[5] += 2e-11;
        bad.fx[6] -= 2e-11; // preserves Newton's 3rd law, tests force L_inf gate
        const auto rep = verify_forces(sys, p, bad);
        expect(!rep.passed, "02_perturbed_force_rejected");
    }

    // 3. Broken Newton's 3rd law rejected (individual error < 1e-11, sum > 1e-11)
    {
        ForceResult bad = ref;
        for (std::size_t i = 0; i < sys.N; ++i) {
            bad.fx[i] += 2e-12; // 64 * 2e-12 = 1.28e-10 > 1e-11
        }
        const auto rep = verify_forces(sys, p, bad);
        expect(!rep.passed && rep.newton3_linf > 1e-11, "03_broken_newton3_rejected");
    }

    // 4. Wrong potential energy rejected
    {
        ForceResult bad = ref;
        bad.potential_energy += 1e-9 * std::max(1.0, std::abs(ref.potential_energy));
        const auto rep = verify_forces(sys, p, bad);
        expect(!rep.passed, "04_wrong_potential_energy_rejected");
    }

    // 5. NaN coordinate rejected
    {
        AtomSystem bad_sys = sys;
        bad_sys.x[0] = std::numeric_limits<double>::quiet_NaN();
        const auto rep = verify_forces(bad_sys, p, ref);
        expect(!rep.passed, "05_nan_coordinate_rejected");
    }

    // 6. NaN solver force rejected
    {
        ForceResult bad = ref;
        bad.fz[3] = std::numeric_limits<double>::quiet_NaN();
        const auto rep = verify_forces(sys, p, bad);
        expect(!rep.passed, "06_nan_solver_force_rejected");
    }

    // 7. Central finite-difference force-vs-potential gradient check passes
    {
        const auto rep = verify_finite_difference_gradient(sys, p, ref, 1e-6, 1e-6, 12);
        expect(rep.passed && rep.max_abs_err < 1e-6, "07_fd_gradient_check_passes");
    }

    // 8. Corrupted force fails finite-difference gradient check
    {
        ForceResult bad = ref;
        bad.fy[2] += 1e-4;
        const auto rep = verify_finite_difference_gradient(sys, p, bad, 1e-6, 1e-6, 12);
        expect(!rep.passed, "08_corrupted_fd_gradient_rejected");
    }

    // 9. Valid NVE Velocity-Verlet trajectory passes energy & momentum conservation
    AtomSystem final_sys = sys;
    run_nve_steps_oracle(final_sys, p, 0.5, 30);
    {
        const auto rep = verify_nve_conservation(sys, final_sys, p, 1e-4, 1e-11);
        expect(rep.passed && rep.rel_energy_drift < 1e-4 && rep.momentum_linf < 1e-11,
               "09_valid_nve_trajectory_accepted");
    }

    // 10. NVE energy drift violation rejected (zero momentum preserved)
    {
        AtomSystem drifted = final_sys;
        for (std::size_t i = 0; i < drifted.N; ++i) {
            drifted.vx[i] *= 1.15;
            drifted.vy[i] *= 1.15;
            drifted.vz[i] *= 1.15;
        }
        const auto rep = verify_nve_conservation(sys, drifted, p, 1e-4, 1e-11);
        expect(!rep.passed, "10_nve_energy_drift_rejected");
    }

    // 11. Linear momentum drift rejected
    {
        AtomSystem drifted = final_sys;
        for (std::size_t i = 0; i < drifted.N; ++i) {
            drifted.vx[i] += 1e-7;
        }
        const auto rep = verify_nve_conservation(sys, drifted, p, 1e-4, 1e-11);
        expect(!rep.passed, "11_nve_momentum_drift_rejected");
    }

    // 12. Valid solid-state battery electrolyte candidate accepted
    const double D_valid = 4.2e-8; // cm^2/s
    const double n_valid = 0.022;  // 1/A^3
    const double T_valid = 300.0;  // K
    const double sigma_valid = compute_nernst_einstein_mS_cm(D_valid, n_valid, T_valid);
    const ElectrolyteCandidate valid_cand{4.65, 18.2, D_valid, n_valid, T_valid, sigma_valid};
    {
        const auto rep = verify_electrolyte_candidate(valid_cand);
        expect(rep.passed && sigma_valid > 1.0, "12_valid_electrolyte_accepted");
    }

    // 13. Monroe-Newman dendrite shear-modulus violation rejected (G < 6.8 GPa)
    {
        ElectrolyteCandidate bad = valid_cand;
        bad.shear_modulus_GPa = 5.4;
        const auto rep = verify_electrolyte_candidate(bad);
        expect(!rep.passed, "13_dendrite_shear_modulus_violation_rejected");
    }

    // 14. Electrochemical voltage-window violation rejected (V < 4.3 V)
    {
        ElectrolyteCandidate bad = valid_cand;
        bad.voltage_window_V = 3.85;
        const auto rep = verify_electrolyte_candidate(bad);
        expect(!rep.passed, "14_voltage_window_violation_rejected");
    }

    // 15. Non-positive diffusivity rejected
    {
        ElectrolyteCandidate bad = valid_cand;
        bad.D_Li_cm2_s = 0.0;
        bad.sigma_mS_cm = 0.0;
        const auto rep = verify_electrolyte_candidate(bad);
        expect(!rep.passed, "15_non_positive_diffusivity_rejected");
    }

    // 16. Inflated / inconsistent Nernst-Einstein conductivity rejected
    {
        ElectrolyteCandidate bad = valid_cand;
        bad.sigma_mS_cm *= 1.05;
        const auto rep = verify_electrolyte_candidate(bad);
        expect(!rep.passed, "16_inconsistent_nernst_einstein_rejected");
    }

    std::cout << "\nOracle Test Summary: " << g_passed << " passed, " << g_failed << " failed.\n";
    return (g_failed == 0) ? 0 : 1;
}
