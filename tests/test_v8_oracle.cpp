#include "../oracle/mat_v8_oracle.hpp"
#include "../solvers/v19_dfn_battery_cell.hpp"
#include "../solvers/v20_kubo_optical.hpp"

#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace northstar::mat;
using namespace northstar::mat::oracle_v8;

int main() {
    int passed = 0;
    int total = 0;

    auto check = [&](const std::string& name, bool cond, const std::string& detail = "") {
        ++total;
        if (cond) {
            ++passed;
            std::cout << "[PASS] " << name << "\n";
        } else {
            std::cout << "[FAIL] " << name;
            if (!detail.empty()) std::cout << " (" << detail << ")";
            std::cout << "\n";
        }
    };

    // ------------------------------------------------------------------------
    // A. v19 DFN Spherical-Diffusion + Butler-Volmer Battery Cell Tests (T01-T09)
    // ------------------------------------------------------------------------
    {
        DFNCellParams p0{};
        p0.C_rate = 0.0;
        p0.n_steps = 100;
        const auto res0 = v19::solve_dfn_discharge(p0);
        const auto rep0 = verify_dfn_cell(p0, res0);
        check("T01_DFN_ZeroCurrent_OCV_Exact",
              rep0.passed && rep0.ocv_err_V < 1.0e-12 && rep0.final_mass_rel_err < 1.0e-11,
              rep0.reason);

        const double crates[5] = {0.5, 1.0, 2.0, 3.0, 5.0};
        std::vector<DFNDischargeResult> suite;
        bool all_ok = true;
        double worst_mass_err = 0.0;
        for (double cr : crates) {
            DFNCellParams p{};
            p.C_rate = cr;
            p.n_steps = 200;
            const auto r = v19::solve_dfn_discharge(p);
            const auto rep = verify_dfn_cell(p, r);
            if (!rep.passed) all_ok = false;
            worst_mass_err = std::max(worst_mass_err, rep.final_mass_rel_err);
            suite.push_back(r);
        }
        const bool mono_ok = verify_dfn_rate_monotonicity(suite);
        check("T02_DFN_MultiCRate_Valid_And_Monotonic",
              all_ok && mono_ok && worst_mass_err < 1.0e-12);

        DFNCellParams p2{};
        p2.C_rate = 2.0;
        p2.n_steps = 200;
        const auto res2 = suite[2];

        // T03: Mass-leaking profile rejected
        {
            auto bad = res2;
            for (double& c : bad.c_final_mol_m3) c *= 0.9999;
            bad.M_final_mol = spherical_shell_mass(p2, bad.c_final_mol_m3);
            const auto rep = verify_dfn_cell(p2, bad);
            check("T03_DFN_Mass_Leak_Rejected", !rep.passed);
        }

        // T04: History mass drift rejected
        {
            auto bad = res2;
            bad.mass_mol_grid[bad.mass_mol_grid.size() / 2] *= 1.0001;
            const auto rep = verify_dfn_cell(p2, bad);
            check("T04_DFN_History_Mass_Drift_Rejected", !rep.passed);
        }

        // T05: Zero-current OCV violation rejected
        {
            auto bad = res0;
            bad.V_grid_V[10] += 1.0e-6;
            const auto rep = verify_dfn_cell(p0, bad);
            check("T05_DFN_OCV_Violation_Rejected", !rep.passed);
        }

        // T06: Butler-Volmer / voltage model tamper rejected
        {
            auto bad = res2;
            bad.V_grid_V[bad.V_grid_V.size() / 2] += 1.0e-4;
            const auto rep = verify_dfn_cell(p2, bad);
            check("T06_DFN_ButlerVolmer_Voltage_Tamper_Rejected", !rep.passed);
        }

        // T07: Out-of-bounds concentrations (< 0 or > c_max) rejected
        {
            auto bad_low = res2;
            bad_low.c_final_mol_m3[0] = -10.0;
            auto bad_high = res2;
            bad_high.c_final_mol_m3[0] = p2.c_max_mol_m3 * 1.01;
            check("T07_DFN_OutOfBounds_Concentration_Rejected",
                  !verify_dfn_cell(p2, bad_low).passed && !verify_dfn_cell(p2, bad_high).passed);
        }

        // T08: NaN rejected
        {
            auto bad = res2;
            bad.V_grid_V[5] = std::numeric_limits<double>::quiet_NaN();
            const auto rep = verify_dfn_cell(p2, bad);
            check("T08_DFN_NaN_Rejected", !rep.passed);
        }

        // T09: Rate monotonicity violation rejected & OpenMP sweep bit-exact vs scalar
        {
            auto bad_suite = suite;
            std::swap(bad_suite[3].V_avg_V, bad_suite[4].V_avg_V);
            const bool rejected = !verify_dfn_rate_monotonicity(bad_suite);

            const auto jobs = v19::build_sweep_64(100);
            const auto sw_s = v19::run_sweep_scalar(jobs);
            const auto sw_p = v19::run_sweep_omp(jobs);
            double max_diff = 0.0;
            for (std::size_t i = 0; i < jobs.size(); ++i) {
                max_diff = std::max(max_diff, std::abs(sw_s[i].V_avg_V - sw_p[i].V_avg_V));
                max_diff = std::max(max_diff, std::abs(sw_s[i].specific_energy_Wh_kg - sw_p[i].specific_energy_Wh_kg));
            }
            check("T09_DFN_Monotonicity_Rejected_And_OMP_Exact", rejected && max_diff < 1.0e-14);
        }
    }

    // ------------------------------------------------------------------------
    // B. v20 Kubo-Greenwood Optical Conductivity & Dielectric Sum-Rule (T10-T18)
    // ------------------------------------------------------------------------
    {
        KuboOpticalParams gp{};
        gp.nk = 128; // fast in unit tests
        gp.n_omega = 256;
        gp.gap_eV = 0.0;
        const auto gr_omp = v20::solve_kubo_avx2_omp(gp);
        const auto rep_gr = verify_kubo_optical(gp, gr_omp);
        check("T10_Kubo_Graphene_Universal_Plateau_And_SumRule",
              rep_gr.passed && rep_gr.plateau_max_err < 2.0e-2 &&
              rep_gr.max_kk_err < 1.0e-6 && rep_gr.f_sum_rel_err < 1.0e-10 &&
              rep_gr.min_eps2 >= 0.0,
              rep_gr.reason);

        KuboOpticalParams tp = gp;
        tp.gap_eV = 1.6;
        const auto tmd_omp = v20::solve_kubo_avx2_omp(tp);
        const auto rep_tmd = verify_kubo_optical(tp, tmd_omp);
        check("T11_Kubo_Gapped_TMD_Absorption_Onset",
              rep_tmd.passed && rep_tmd.subgap_max_sigma < 1.0e-3 &&
              rep_tmd.max_kk_err < 1.0e-6 && rep_tmd.f_sum_rel_err < 1.0e-10,
              rep_tmd.reason);

        // T12: AVX2+OMP matches scalar reference
        {
            KuboOpticalParams sp = gp;
            sp.nk = 64;
            const auto r_s = v20::solve_kubo_scalar(sp);
            const auto r_p = v20::solve_kubo_avx2_omp(sp);
            double max_d = 0.0;
            for (std::size_t i = 0; i < sp.n_omega; ++i) {
                max_d = std::max(max_d, std::abs(r_s.eps2[i] - r_p.eps2[i]));
                max_d = std::max(max_d, std::abs(r_s.eps1[i] - r_p.eps1[i]));
                max_d = std::max(max_d, std::abs(r_s.sigma_over_sigma0[i] - r_p.sigma_over_sigma0[i]));
            }
            check("T12_Kubo_AVX2_OMP_Matches_Scalar", max_d < 1.0e-11);
        }

        // T13: Negative eps2 rejected
        {
            auto bad = gr_omp;
            bad.eps2[10] = -1.0e-5;
            const auto rep = verify_kubo_optical(gp, bad);
            check("T13_Kubo_Negative_Eps2_Rejected", !rep.passed);
        }

        // T14: Broken Kramers-Kronig pair rejected
        {
            auto bad = gr_omp;
            bad.eps1[25] += 1.0e-3;
            const auto rep = verify_kubo_optical(gp, bad);
            check("T14_Kubo_Broken_KramersKronig_Rejected", !rep.passed);
        }

        // T15: Broken f-sum rule rejected (even when KK is self-consistent!)
        {
            auto bad = gr_omp;
            for (std::size_t i = 0; i < gp.n_omega; ++i) {
                bad.eps2[i] *= 1.001;
                bad.sigma_over_sigma0[i] *= 1.001;
            }
            bad.eps1 = kramers_kronig_eps1(bad.omega_eV, bad.eps2);
            const auto rep = verify_kubo_optical(gp, bad);
            check("T15_Kubo_Broken_FSum_Rule_Rejected", !rep.passed && rep.reason == "f_sum_rule_violation");
        }

        // T16: Wrong universal conductance rejected
        {
            auto bad = gr_omp;
            for (std::size_t i = 0; i < gp.n_omega; ++i) {
                if (bad.omega_eV[i] >= 0.5 && bad.omega_eV[i] <= 1.0) {
                    bad.sigma_over_sigma0[i] *= 1.10;
                    bad.eps2[i] *= 1.10;
                }
            }
            bad.eps1 = kramers_kronig_eps1(bad.omega_eV, bad.eps2);
            const auto rep = verify_kubo_optical(gp, bad);
            check("T16_Kubo_Wrong_Universal_Conductance_Rejected", !rep.passed);
        }

        // T17: Sub-gap absorption leak in gapped TMD rejected
        {
            auto bad = tmd_omp;
            const std::size_t idx = 8; // ~0.56 eV << 1.6 eV
            bad.sigma_over_sigma0[idx] = 0.05;
            bad.eps2[idx] = 0.05 * tp.alpha_2d_eV() / bad.omega_eV[idx];
            bad.eps1 = kramers_kronig_eps1(bad.omega_eV, bad.eps2);
            const auto rep = verify_kubo_optical(tp, bad);
            check("T17_Kubo_Subgap_Leak_Rejected", !rep.passed);
        }

        // T18: NaN rejected
        {
            auto bad = gr_omp;
            bad.eps1[12] = std::numeric_limits<double>::quiet_NaN();
            const auto rep = verify_kubo_optical(gp, bad);
            check("T18_Kubo_NaN_Rejected", !rep.passed);
        }
    }

    std::cout << "\nSummary: " << passed << "/" << total << " v8 oracle tests PASSED.\n";
    return (passed == total) ? 0 : 1;
}
