#include "../oracle/mlip_dock_oracle.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

using namespace northstar::mat::oracle;
using namespace northstar::mat::oracle_v2;

namespace {

AtomSystem make_mlip_test_system(std::size_t n_side, double spacing, MLIPParams& p) {
    AtomSystem sys;
    const std::size_t N = n_side * n_side * n_side;
    sys.resize(N);
    p.box_L = static_cast<double>(n_side) * spacing;
    p.rc = std::min(6.0, 0.45 * p.box_L);

    std::mt19937_64 rng(2026);
    std::uniform_real_distribution<double> disp(-0.20, 0.20);
    std::size_t idx = 0;
    for (std::size_t ix = 0; ix < n_side; ++ix) {
        for (std::size_t iy = 0; iy < n_side; ++iy) {
            for (std::size_t iz = 0; iz < n_side; ++iz) {
                double x = (static_cast<double>(ix) + 0.5) * spacing + disp(rng);
                double y = (static_cast<double>(iy) + 0.5) * spacing + disp(rng);
                double z = (static_cast<double>(iz) + 0.5) * spacing + disp(rng);
                x -= p.box_L * std::floor(x / p.box_L);
                y -= p.box_L * std::floor(y / p.box_L);
                z -= p.box_L * std::floor(z / p.box_L);
                sys.x[idx] = x;
                sys.y[idx] = y;
                sys.z[idx] = z;
                ++idx;
            }
        }
    }
    return sys;
}

void make_docking_test_pair(DockAtoms& receptor, DockAtoms& ligand) {
    receptor.resize(16);
    for (std::size_t i = 0; i < 16; ++i) {
        const double ang = (2.0 * 3.14159265358979323846 * static_cast<double>(i)) / 16.0;
        const double ring_r = 5.6 + 0.5 * static_cast<double>(i % 2);
        receptor.x[i] = ring_r * std::cos(ang);
        receptor.y[i] = ring_r * std::sin(ang);
        receptor.z[i] = (i % 2 == 0) ? -1.2 : 1.2;
        receptor.q[i] = (i % 4 == 0) ? -0.35 : ((i % 4 == 2) ? 0.25 : 0.0);
        receptor.sigma[i] = 3.40;
        receptor.epsilon[i] = 0.14;
        receptor.hb_type[i] = (i % 4 == 0) ? 2 : ((i % 4 == 2) ? 1 : 0);
    }

    ligand.resize(6);
    for (std::size_t j = 0; j < 6; ++j) {
        const double ang = (2.0 * 3.14159265358979323846 * static_cast<double>(j)) / 6.0;
        ligand.x[j] = 1.8 * std::cos(ang);
        ligand.y[j] = 1.8 * std::sin(ang);
        ligand.z[j] = (j % 2 == 0) ? -0.3 : 0.3;
        ligand.q[j] = (j % 2 == 0) ? 0.25 : -0.25;
        ligand.sigma[j] = 3.30;
        ligand.epsilon[j] = 0.12;
        ligand.hb_type[j] = (j == 0) ? 1 : ((j == 3) ? 2 : 0);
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
    // --- Part A: Many-Body EAM / Behler-Parrinello MLIP Oracle Tests ---
    MLIPParams mp{};
    const AtomSystem sys = make_mlip_test_system(4, 3.2, mp);
    const MLIPResult ref = compute_mlip_reference(sys, mp);

    // 1. Valid MLIP forces, energy, Newton 3rd law, virial pressure accepted
    {
        const auto rep = verify_mlip(sys, mp, ref);
        expect(rep.passed && rep.force_linf_err == 0.0 && rep.newton3_linf < 1e-13 &&
                   rep.virial_pressure_err == 0.0,
               "01_mlip_valid_forces_energy_virial_accepted");
    }

    // 2. Perturbed MLIP force rejected
    {
        MLIPResult bad = ref;
        bad.fx[3] += 2e-11;
        bad.fx[4] -= 2e-11;
        const auto rep = verify_mlip(sys, mp, bad);
        expect(!rep.passed, "02_mlip_perturbed_force_rejected");
    }

    // 3. Broken MLIP Newton's 3rd law rejected
    {
        MLIPResult bad = ref;
        for (std::size_t i = 0; i < sys.N; ++i) {
            bad.fy[i] += 2e-12;
        }
        const auto rep = verify_mlip(sys, mp, bad);
        expect(!rep.passed && rep.newton3_linf > 1e-11, "03_mlip_broken_newton3_rejected");
    }

    // 4. Wrong MLIP potential energy rejected
    {
        MLIPResult bad = ref;
        bad.potential_energy += 1e-9 * std::max(1.0, std::abs(ref.potential_energy));
        const auto rep = verify_mlip(sys, mp, bad);
        expect(!rep.passed, "04_mlip_wrong_energy_rejected");
    }

    // 5. Wrong MLIP virial pressure rejected
    {
        MLIPResult bad = ref;
        bad.virial_pressure_GPa += 1e-7 * std::max(1.0, std::abs(ref.virial_pressure_GPa));
        const auto rep = verify_mlip(sys, mp, bad);
        expect(!rep.passed, "05_mlip_wrong_virial_pressure_rejected");
    }

    // 6. NaN coordinate in MLIP system rejected
    {
        AtomSystem bad_sys = sys;
        bad_sys.z[2] = std::numeric_limits<double>::quiet_NaN();
        const auto rep = verify_mlip(bad_sys, mp, ref);
        expect(!rep.passed, "06_mlip_nan_coordinate_rejected");
    }

    // 7. Central finite-difference force gradient check passes (< 1e-6)
    {
        const auto rep = verify_mlip_finite_difference(sys, mp, ref, 1e-6, 1e-6, 10);
        expect(rep.passed && rep.max_abs_err < 1e-6, "07_mlip_fd_gradient_passes");
    }

    // 8. Corrupted MLIP force fails finite-difference gradient check
    {
        MLIPResult bad = ref;
        bad.fx[1] += 5e-5;
        const auto rep = verify_mlip_finite_difference(sys, mp, bad, 1e-6, 1e-6, 10);
        expect(!rep.passed, "08_mlip_corrupted_fd_gradient_rejected");
    }

    // --- Part B: NVT Thermostat & Arrhenius Verifier Tests ---
    const double true_Ea = 0.18;
    const double true_D0 = 2.5e-4;
    const std::vector<NVTPoint> good_arr = {
        {300.0, 304.2, true_D0 * std::exp(-true_Ea / (K_BOLTZMANN_EV_K * 300.0))},
        {450.0, 446.5, true_D0 * std::exp(-true_Ea / (K_BOLTZMANN_EV_K * 450.0))},
        {600.0, 608.1, true_D0 * std::exp(-true_Ea / (K_BOLTZMANN_EV_K * 600.0))},
    };

    // 9. Valid NVT Arrhenius dataset accepted
    {
        const auto rep = verify_nvt_arrhenius(good_arr, true_Ea, true_D0);
        expect(rep.passed && rep.oracle_r2 > 0.9999 && rep.max_temp_rel_err < 0.08,
               "09_nvt_arrhenius_valid_accepted");
    }

    // 10. NVT canonical temperature deviation >= 8% rejected
    {
        auto bad_arr = good_arr;
        bad_arr[1].T_avg_K = 495.0; // +10% error > 8%
        const auto rep = verify_nvt_arrhenius(bad_arr, true_Ea, true_D0);
        expect(!rep.passed, "10_nvt_temperature_drift_rejected");
    }

    // 11. Non-linear Arrhenius data (R^2 < 0.90) rejected
    {
        std::vector<NVTPoint> bad_arr = {
            {300.0, 301.0, 1.0e-7},
            {450.0, 449.0, 8.0e-7},
            {600.0, 598.0, 2.0e-7},
        };
        const auto rep = verify_nvt_arrhenius(bad_arr, 0.05, 1e-6);
        expect(!rep.passed, "11_arrhenius_low_r2_rejected");
    }

    // 12. Tampered reported activation energy rejected
    {
        const auto rep = verify_nvt_arrhenius(good_arr, true_Ea * 1.05, true_D0);
        expect(!rep.passed, "12_arrhenius_tampered_Ea_rejected");
    }

    // --- Part C: Ligand-Pocket Docking & Lipinski/QED ADMET Verifier Tests ---
    DockAtoms receptor, ligand;
    make_docking_test_pair(receptor, ligand);
    DockingParams dp{};
    ADMETProps good_admet{365.4, 2.85, 2, 5, 78.2, 4};
    const DockScore dref = compute_docking_reference(receptor, ligand, good_admet.RotB, dp);
    const double qed_ref = compute_qed_score(good_admet);

    // 13. Valid docked ligand & ADMET accepted
    {
        const auto rep = verify_docking_candidate(receptor, ligand, good_admet, dref.delta_G_kcal, qed_ref, dp);
        expect(rep.passed && rep.oracle_clashes == 0 && rep.delta_G_abs_err == 0.0 && rep.oracle_qed > 0.5,
               "13_docking_admet_valid_accepted");
    }

    // 14. Perturbed docking Delta G (> 1e-12) rejected
    {
        const auto rep = verify_docking_candidate(
            receptor, ligand, good_admet, dref.delta_G_kcal + 5e-12, qed_ref, dp);
        expect(!rep.passed, "14_docking_deltaG_mismatch_rejected");
    }

    // 15. Steric clash pose rejected
    {
        DockAtoms clashing = ligand;
        clashing.x[0] = receptor.x[0] + 0.5;
        clashing.y[0] = receptor.y[0];
        clashing.z[0] = receptor.z[0];
        const DockScore cref = compute_docking_reference(receptor, clashing, good_admet.RotB, dp);
        const auto rep = verify_docking_candidate(
            receptor, clashing, good_admet, cref.delta_G_kcal, qed_ref, dp);
        expect(!rep.passed && rep.oracle_clashes > 0, "15_docking_steric_clash_rejected");
    }

    // 16. Lipinski MW > 500 rejected
    {
        ADMETProps bad = good_admet;
        bad.MW = 515.0;
        const auto rep = verify_docking_candidate(
            receptor, ligand, bad, dref.delta_G_kcal, compute_qed_score(bad), dp);
        expect(!rep.passed, "16_admet_lipinski_mw_rejected");
    }

    // 17. Lipinski LogP > 5 and Veber TPSA > 140 rejected
    {
        ADMETProps bad1 = good_admet;
        bad1.LogP = 5.4;
        const auto rep1 = verify_docking_candidate(
            receptor, ligand, bad1, dref.delta_G_kcal, compute_qed_score(bad1), dp);

        ADMETProps bad2 = good_admet;
        bad2.TPSA = 148.0;
        const auto rep2 = verify_docking_candidate(
            receptor, ligand, bad2, dref.delta_G_kcal, compute_qed_score(bad2), dp);

        ADMETProps bad3 = good_admet;
        bad3.HBD = 6;
        const auto rep3 = verify_docking_candidate(
            receptor, ligand, bad3, dref.delta_G_kcal, compute_qed_score(bad3), dp);

        ADMETProps bad4 = good_admet;
        bad4.HBA = 11;
        const auto rep4 = verify_docking_candidate(
            receptor, ligand, bad4, dref.delta_G_kcal, compute_qed_score(bad4), dp);

        expect(!rep1.passed && !rep2.passed && !rep3.passed && !rep4.passed,
               "17_admet_logp_tpsa_hbd_hba_violations_rejected");
    }

    // 18. Tampered QED score rejected
    {
        const auto rep = verify_docking_candidate(
            receptor, ligand, good_admet, dref.delta_G_kcal, qed_ref + 1e-6, dp);
        expect(!rep.passed, "18_admet_tampered_qed_rejected");
    }

    std::cout << "\nOracle v2 Test Summary: " << g_passed << " passed, " << g_failed << " failed.\n";
    return (g_failed == 0) ? 0 : 1;
}
