#include "../oracle/mat_v9_oracle.hpp"
#include "../solvers/v21_boltzmann_thermoelectric.hpp"
#include "../solvers/v22_percolation_rrn_3d.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace northstar::mat;

namespace {

int g_pass = 0;
int g_fail = 0;

void check(bool cond, const std::string& name, const std::string& detail = "") {
    if (cond) {
        ++g_pass;
        std::cout << "[PASS] " << name;
        if (!detail.empty()) std::cout << " (" << detail << ")";
        std::cout << "\n";
    } else {
        ++g_fail;
        std::cerr << "[FAIL] " << name;
        if (!detail.empty()) std::cerr << " (" << detail << ")";
        std::cerr << "\n";
    }
}

} // namespace

int main() {
    // ------------------------------------------------------------------------
    // PART A: v21 Semi-Classical Boltzmann Transport Thermoelectric Tests
    // ------------------------------------------------------------------------
    {
        oracle_v9::BTEThermoelectricParams p{};
        p.mu_eV = 0.01;
        p.T_K = 300.0;
        const auto res = v21::solve_bte_point(p);
        const auto rep = oracle_v9::verify_bte_point(p, res, false);
        check(rep.passed && res.seebeck_V_K < 0.0 && res.sigma_S_m > 0.0 && res.kappa_e_W_mK > 0.0,
              "V9_01_BTE_Optimal_Doping_300K",
              "ZT=" + std::to_string(res.ZT) + ", S_uVK=" + std::to_string(res.seebeck_V_K * 1e6));
    }

    {
        oracle_v9::BTEThermoelectricParams p{};
        p.mu_eV = -0.18;
        p.T_K = 450.0;
        const auto res = v21::solve_bte_point(p);
        const auto rep = oracle_v9::verify_bte_point(p, res, false);
        check(rep.passed && res.seebeck_V_K > 0.0 && res.sigma_S_m > 0.0,
              "V9_02_BTE_PType_Valence_450K",
              "ZT=" + std::to_string(res.ZT) + ", S_uVK=" + std::to_string(res.seebeck_V_K * 1e6));
    }

    {
        oracle_v9::BTEThermoelectricParams p{};
        p.mu_eV = -0.075;
        p.T_K = 600.0;
        const auto res = v21::solve_bte_point(p);
        const auto rep = oracle_v9::verify_bte_point(p, res, false);
        check(rep.passed && res.kappa_e_W_mK > 0.0,
              "V9_03_BTE_Midgap_Bipolar_600K",
              "L/L0=" + std::to_string(res.lorenz_W_Ohm_K2 / oracle_v9::kLorenz_WF));
    }

    {
        oracle_v9::BTEThermoelectricParams p{};
        p.mu_eV = 2.0; // Degenerate metallic regime: mu / (k_B T) ~ 77.4
        p.T_K = 300.0;
        const auto res = v21::solve_bte_point(p);
        const auto rep = oracle_v9::verify_bte_point(p, res, true);
        check(rep.passed && rep.wf_lorenz_rel_err < 1.0e-3,
              "V9_04_BTE_Degenerate_Wiedemann_Franz",
              "wf_rel_err=" + std::to_string(rep.wf_lorenz_rel_err));
    }

    {
        oracle_v9::BTEThermoelectricParams base{};
        const double temps[4] = {300.0, 450.0, 600.0, 750.0};
        std::vector<oracle_v9::BTEPointResult> all_pts;
        double peak_zt = 0.0;
        for (double T : temps) {
            const auto curve = v21::solve_bte_isotherm(base, T, 161, -0.30, 0.50);
            for (const auto& pt : curve) {
                all_pts.push_back(pt);
                peak_zt = std::max(peak_zt, pt.ZT);
            }
        }
        check(oracle_v9::verify_bte_sweep_peak_zt(all_pts, 1.2),
              "V9_05_BTE_Peak_ZT_Above_1_2",
              "peak_ZT=" + std::to_string(peak_zt));
    }

    {
        oracle_v9::BTEThermoelectricParams base{};
        const auto g_sc = v21::solve_bte_map_scalar(base, 32, 4, 12);
        const auto g_omp = v21::solve_bte_map_omp(base, 32, 4, 12);
        double max_diff = 0.0;
        for (std::size_t i = 0; i < g_sc.points.size(); ++i) {
            max_diff = std::max(max_diff, std::abs(g_sc.points[i].ZT - g_omp.points[i].ZT));
        }
        check(max_diff < 1.0e-14, "V9_06_BTE_Scalar_vs_OMP_BitMatch",
              "max_diff=" + std::to_string(max_diff));
    }

    // Adversarial v21 tests
    {
        oracle_v9::BTEThermoelectricParams p{};
        p.mu_eV = 0.02;
        p.T_K = 300.0;
        auto bad = v21::solve_bte_point(p);
        bad.seebeck_V_K *= 1.01;
        const auto rep = oracle_v9::verify_bte_point(p, bad, false);
        check(!rep.passed && rep.reason == "onsager_seebeck_identity_failed",
              "V9_07_BTE_Adversarial_Broken_Onsager_Seebeck", rep.reason);
    }

    {
        oracle_v9::BTEThermoelectricParams p{};
        p.mu_eV = 0.02;
        p.T_K = 300.0;
        auto bad = v21::solve_bte_point(p);
        bad.kappa_e_W_mK *= 1.02;
        const auto rep = oracle_v9::verify_bte_point(p, bad, false);
        check(!rep.passed && rep.reason == "onsager_kappa_e_identity_failed",
              "V9_08_BTE_Adversarial_Broken_Onsager_Kappa", rep.reason);
    }

    {
        oracle_v9::BTEThermoelectricParams p{};
        p.mu_eV = 0.02;
        p.T_K = 300.0;
        auto bad = v21::solve_bte_point(p);
        bad.kappa_e_W_mK = -0.5;
        const auto rep = oracle_v9::verify_bte_point(p, bad, false);
        check(!rep.passed && rep.reason == "non_positive_kappa_e",
              "V9_09_BTE_Adversarial_Negative_Kappa_e", rep.reason);
    }

    {
        oracle_v9::BTEThermoelectricParams p{};
        p.mu_eV = 0.02; // Non-degenerate semiconductor: L != L0_WF
        p.T_K = 300.0;
        const auto res = v21::solve_bte_point(p);
        const auto rep = oracle_v9::verify_bte_point(p, res, true);
        check(!rep.passed && rep.reason == "wiedemann_franz_limit_failed",
              "V9_10_BTE_Adversarial_Wrong_Wiedemann_Franz", rep.reason);
    }

    {
        oracle_v9::BTEThermoelectricParams p{};
        p.mu_eV = 0.02;
        p.T_K = 300.0;
        auto bad = v21::solve_bte_point(p);
        bad.ZT = std::numeric_limits<double>::quiet_NaN();
        const auto rep = oracle_v9::verify_bte_point(p, bad, false);
        check(!rep.passed && rep.reason == "non_finite_value",
              "V9_11_BTE_Adversarial_NaN_Rejected", rep.reason);
    }

    // ------------------------------------------------------------------------
    // PART B: v22 3D Percolation & Random-Resistor-Network (RRN) Tests
    // ------------------------------------------------------------------------
    {
        oracle_v9::RRNParams p{};
        p.Nx = 12; p.Ny = 12; p.Nz = 12;
        p.p_ceramic = 1.0; // Pure ceramic
        const auto res = v22::solve_rrn_avx2(p);
        const auto rep = oracle_v9::verify_rrn_3d(p, res);
        check(rep.passed && std::abs(res.sigma_eff_mS_cm - 10.0) < 1.0e-11,
              "V9_12_RRN_Uniform_Exact_Conductivity",
              "sigma_eff=" + std::to_string(res.sigma_eff_mS_cm));
    }

    oracle_v9::RRNResult r_p15{};
    {
        oracle_v9::RRNParams p{};
        p.Nx = 20; p.Ny = 20; p.Nz = 20;
        p.p_ceramic = 0.15;
        r_p15 = v22::solve_rrn_avx2(p);
        const auto rep = oracle_v9::verify_rrn_3d(p, r_p15);
        check(rep.passed && rep.kirchhoff_rel_linf < 1.0e-10 &&
              rep.current_balance_rel_err < 1.0e-10 && rep.wiener_bounds_ok,
              "V9_13_RRN_Below_Percolation_p015",
              "sigma_eff=" + std::to_string(r_p15.sigma_eff_mS_cm) + " mS/cm");
    }

    oracle_v9::RRNResult r_p60{};
    {
        oracle_v9::RRNParams p{};
        p.Nx = 20; p.Ny = 20; p.Nz = 20;
        p.p_ceramic = 0.60;
        r_p60 = v22::solve_rrn_avx2(p);
        const auto rep = oracle_v9::verify_rrn_3d(p, r_p60);
        check(rep.passed && rep.kirchhoff_rel_linf < 1.0e-10 &&
              rep.current_balance_rel_err < 1.0e-10 && rep.wiener_bounds_ok,
              "V9_14_RRN_Above_Percolation_p060",
              "sigma_eff=" + std::to_string(r_p60.sigma_eff_mS_cm) + " mS/cm");
    }

    {
        const double jump = r_p60.sigma_eff_mS_cm / r_p15.sigma_eff_mS_cm;
        check(oracle_v9::verify_rrn_percolation_jump(r_p15.sigma_eff_mS_cm, r_p60.sigma_eff_mS_cm, 10.0),
              "V9_15_RRN_Percolation_Jump_10x",
              "jump=" + std::to_string(jump) + "x");
    }

    {
        oracle_v9::RRNParams p{};
        p.Nx = 16; p.Ny = 16; p.Nz = 16;
        p.p_ceramic = 0.45;
        const auto r_sc = v22::solve_rrn_scalar(p);
        const auto r_av = v22::solve_rrn_avx2(p);
        double max_dv = 0.0;
        for (std::size_t i = 0; i < r_sc.V.size(); ++i) {
            max_dv = std::max(max_dv, std::abs(r_sc.V[i] - r_av.V[i]));
        }
        const double ds = std::abs(r_sc.sigma_eff_mS_cm - r_av.sigma_eff_mS_cm);
        check(max_dv < 1.0e-10 && ds < 1.0e-10,
              "V9_16_RRN_Scalar_vs_AVX2_Agreement",
              "max_dV=" + std::to_string(max_dv));
    }

    // Adversarial v22 tests
    {
        oracle_v9::RRNParams p{};
        p.Nx = 12; p.Ny = 12; p.Nz = 12;
        p.p_ceramic = 0.45;
        auto bad = v22::solve_rrn_avx2(p);
        bad.V[6 * 12 * 12 + 6 * 12 + 6] += 0.05; // Break Kirchhoff at center node
        const auto rep = oracle_v9::verify_rrn_3d(p, bad);
        check(!rep.passed && rep.reason == "kirchhoff_conservation_failed",
              "V9_17_RRN_Adversarial_Broken_Kirchhoff", rep.reason);
    }

    {
        oracle_v9::RRNParams p{};
        p.Nx = 12; p.Ny = 12; p.Nz = 12;
        p.p_ceramic = 0.45;
        auto bad = v22::solve_rrn_avx2(p);
        bad.V[0] = 0.9; // Break Dirichlet electrode BC
        const auto rep = oracle_v9::verify_rrn_3d(p, bad);
        check(!rep.passed && rep.reason == "dirichlet_bc_violation",
              "V9_18_RRN_Adversarial_Dirichlet_BC_Violation", rep.reason);
    }

    {
        oracle_v9::RRNParams p{};
        p.Nx = 12; p.Ny = 12; p.Nz = 12;
        p.p_ceramic = 0.45;
        auto bad = v22::solve_rrn_avx2(p);
        bad.sigma_eff_mS_cm = bad.sigma_parallel_mS_cm * 1.5; // Violate Wiener upper bound
        const auto rep = oracle_v9::verify_rrn_3d(p, bad);
        check(!rep.passed, "V9_19_RRN_Adversarial_Wiener_Bound_Violation", rep.reason);
    }

    {
        oracle_v9::RRNParams p{};
        p.Nx = 12; p.Ny = 12; p.Nz = 12;
        p.p_ceramic = 0.45;
        auto bad = v22::solve_rrn_avx2(p);
        bad.V[3 * 12 * 12 + 3] = std::numeric_limits<double>::quiet_NaN();
        const auto rep = oracle_v9::verify_rrn_3d(p, bad);
        const bool bad_jump = oracle_v9::verify_rrn_percolation_jump(1.0, 2.0, 10.0);
        check(!rep.passed && rep.reason == "non_finite_voltage" && !bad_jump,
              "V9_20_RRN_Adversarial_NaN_And_NoJump", rep.reason);
    }

    std::cout << "\nSummary: " << g_pass << " passed, " << g_fail << " failed (20 total v9 tests).\n";
    return (g_fail == 0) ? 0 : 1;
}
