#include "../oracle/mat_v10_oracle.hpp"
#include "../solvers/v23_ferroelectric_lgd.hpp"
#include "../solvers/v24_nernst_planck_scl.hpp"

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
    // PART A: v23 Ferroelectric LGD Hysteresis, 2D Domain Wall & Piezo Tests
    // ------------------------------------------------------------------------
    const auto fe_suite = v23::build_ferroelectric_suite();

    {
        const auto& pzt = fe_suite[0];
        const auto res = v23::solve_lgd_hysteresis(pzt, 1000, 2.5, 25.0);
        const auto rep = oracle_v10::verify_lgd_hysteresis(pzt, res);
        check(rep.passed && rep.max_dF_dP_residual < 1e-11 && rep.Pr_rel_err < 0.01 &&
                  rep.Ec_rel_err < 0.01 && rep.max_piezo_strain_err < 1e-12 &&
                  rep.oracle_loop_area_MJ_m3 > 0.0,
              "V10_01_LGD_PZT5H_Hysteresis_and_Piezo",
              "Pr=" + std::to_string(res.Pr_meas_C_m2) + ", Ec=" + std::to_string(res.Ec_meas_MV_m) +
                  ", res=" + std::to_string(rep.max_dF_dP_residual));
    }

    {
        const auto& bto = fe_suite[1];
        const auto res = v23::solve_lgd_hysteresis(bto, 1000, 2.5, -15.0);
        const auto rep = oracle_v10::verify_lgd_hysteresis(bto, res);
        check(rep.passed && rep.Pr_rel_err < 0.01 && rep.Ec_rel_err < 0.01 &&
                  rep.max_piezo_strain_err < 1e-12,
              "V10_02_LGD_BaTiO3_Hysteresis_and_Piezo",
              "Pr=" + std::to_string(res.Pr_meas_C_m2) + ", Ec=" + std::to_string(res.Ec_meas_MV_m));
    }

    {
        const auto& hzo = fe_suite[2];
        const auto res = v23::solve_lgd_hysteresis(hzo, 1000, 2.5, 50.0);
        const auto rep = oracle_v10::verify_lgd_hysteresis(hzo, res);
        check(rep.passed && rep.Pr_rel_err < 0.01 && rep.Ec_rel_err < 0.01 &&
                  rep.max_piezo_strain_err < 1e-12,
              "V10_03_LGD_HZO_Hysteresis_and_Piezo",
              "Pr=" + std::to_string(res.Pr_meas_C_m2) + ", Ec=" + std::to_string(res.Ec_meas_MV_m));
    }

    {
        oracle_v10::DomainWall2DParams dwp{};
        dwp.mat = fe_suite[0]; // PZT-5H
        dwp.Nx = 64;
        dwp.Ny = 16;
        dwp.dx_nm = 0.4;
        dwp.dt = 1.0e-4;
        dwp.n_steps = 800;
        const auto dw = v23::solve_domain_wall_2d(dwp);
        const auto rep = oracle_v10::verify_domain_wall_2d(dwp, dw);
        check(rep.passed && dw.F_final < dw.F_initial && rep.wall_width_rel_err < 0.05,
              "V10_04_LGD_2D_DomainWall_Ginzburg_Relaxation",
              "xi_meas=" + std::to_string(dw.wall_width_meas_nm) +
                  " vs xi_exact=" + std::to_string(rep.wall_width_exact_nm));
    }

    {
        const auto& pzt = fe_suite[0];
        const auto sc = v23::solve_lgd_sweep_scalar(pzt, 16, 32, 250.0, 550.0, 5.0, 60.0, 20.0);
        const auto avx = v23::solve_lgd_sweep_avx2_omp(pzt, 16, 32, 250.0, 550.0, 5.0, 60.0, 20.0);
        const double diff_p = oracle_v10::verify_scalar_vs_avx2_equiv(sc.P_C_m2, avx.P_C_m2);
        const double diff_s = oracle_v10::verify_scalar_vs_avx2_equiv(sc.strain, avx.strain);
        check(diff_p < 1e-12 && diff_s < 1e-12 && avx.max_residual < 1e-11,
              "V10_05_LGD_Scalar_vs_AVX2_OMP_Equiv",
              "diff_P=" + std::to_string(diff_p) + ", diff_S=" + std::to_string(diff_s));
    }

    // Adversarial v23 tests
    {
        const auto& pzt = fe_suite[0];
        auto bad = v23::solve_lgd_hysteresis(pzt, 500, 2.5, 20.0);
        bad.P_C_m2[10] += 1.0e-5; // break |dF/dP| < 1e-11
        const auto rep = oracle_v10::verify_lgd_hysteresis(pzt, bad);
        check(!rep.passed && rep.reason == "lgd_equilibrium_residual_exceeded",
              "V10_06_LGD_Adversarial_Broken_Equilibrium", rep.reason);
    }

    {
        const auto& pzt = fe_suite[0];
        auto bad = v23::solve_lgd_hysteresis(pzt, 500, 2.5, 20.0);
        bad.Pr_meas_C_m2 *= 1.05; // 5% error > 1%
        const auto rep = oracle_v10::verify_lgd_hysteresis(pzt, bad);
        check(!rep.passed && rep.reason == "remnant_polarization_error_exceeds_1pct",
              "V10_07_LGD_Adversarial_Wrong_Pr", rep.reason);
    }

    {
        const auto& pzt = fe_suite[0];
        auto bad = v23::solve_lgd_hysteresis(pzt, 500, 2.5, 20.0);
        bad.Ec_meas_MV_m *= 0.95; // 5% error > 1%
        const auto rep = oracle_v10::verify_lgd_hysteresis(pzt, bad);
        check(!rep.passed && rep.reason == "coercive_field_error_exceeds_1pct",
              "V10_08_LGD_Adversarial_Wrong_Ec", rep.reason);
    }

    {
        const auto& pzt = fe_suite[0];
        auto bad = v23::solve_lgd_hysteresis(pzt, 500, 2.5, 20.0);
        bad.strain[20] += 1.0e-9; // break piezo residual < 1e-12
        const auto rep = oracle_v10::verify_lgd_hysteresis(pzt, bad);
        check(!rep.passed && rep.reason == "piezoelectric_strain_residual_exceeded",
              "V10_09_LGD_Adversarial_Broken_Piezo_Strain", rep.reason);
    }

    {
        const auto& pzt = fe_suite[0];
        auto bad = v23::solve_lgd_hysteresis(pzt, 500, 2.5, 20.0);
        // Reverse loop direction => negative dissipation area
        std::reverse(bad.E_MV_m.begin(), bad.E_MV_m.end());
        std::reverse(bad.P_C_m2.begin(), bad.P_C_m2.end());
        std::reverse(bad.strain.begin(), bad.strain.end());
        bad.loop_area_MJ_m3 = -bad.loop_area_MJ_m3;
        const auto rep = oracle_v10::verify_lgd_hysteresis(pzt, bad);
        check(!rep.passed && rep.reason == "non_positive_hysteresis_dissipation",
              "V10_10_LGD_Adversarial_Negative_Hysteresis_Area", rep.reason);
    }

    // ------------------------------------------------------------------------
    // PART B: v24 Solid-State Electrolyte Nernst-Planck-Poisson SCL Tests
    // ------------------------------------------------------------------------
    {
        const auto p = v24::make_llzo_params(0.08, 0.0, 300.0);
        const auto res = v24::solve_npp_scl_1d(p);
        const auto rep = oracle_v10::verify_npp_scl_1d(p, res);
        check(rep.passed && rep.oracle_poisson_linf < 1e-11 &&
                  rep.oracle_charge_balance < 1e-11 &&
                  rep.gouy_chapman_rel_err < 0.01 &&
                  rep.lambda_D_rel_err < 0.01 &&
                  rep.oracle_sg_flux_linf < 1e-11,
              "V10_11_NPP_LLZO_GouyChapman_Exact",
              "pois=" + std::to_string(rep.oracle_poisson_linf) +
                  ", gc_err=" + std::to_string(rep.gouy_chapman_rel_err) +
                  ", bal=" + std::to_string(rep.oracle_charge_balance));
    }

    {
        const auto p = v24::make_lpscl_params(0.10, 0.0, 300.0);
        const auto res = v24::solve_npp_scl_1d(p);
        const auto rep = oracle_v10::verify_npp_scl_1d(p, res);
        check(rep.passed && rep.oracle_poisson_linf < 1e-11 &&
                  rep.gouy_chapman_rel_err < 0.01 && rep.oracle_sg_flux_linf < 1e-11,
              "V10_12_NPP_LPSCl_GouyChapman_Exact",
              "lambda_D_nm=" + std::to_string(res.lambda_D_nm) +
                  ", gc_err=" + std::to_string(rep.gouy_chapman_rel_err));
    }

    {
        // High-field Bikerman steric saturation at 0.50 V overpotential (LLZO)
        const auto p = v24::make_llzo_params(0.50, 0.05, 300.0);
        const auto res = v24::solve_npp_scl_1d(p);
        const auto rep = oracle_v10::verify_npp_scl_1d(p, res);
        const double c_max = (2.0 * p.c0_m3) / p.steric_nu;
        check(rep.passed && rep.steric_bounded_ok &&
                  rep.oracle_poisson_linf < 1e-11 &&
                  rep.oracle_charge_balance < 1e-11 &&
                  res.c_minus_m3[0] < c_max,
              "V10_13_NPP_LLZO_HighField_Bikerman_Steric_0_50V",
              "c_peak/c_max=" + std::to_string(res.c_minus_m3[0] / c_max) +
                  ", pois=" + std::to_string(rep.oracle_poisson_linf));
    }

    {
        // 2D Solid-State Interface with spatially modulated electrode potential
        oracle_v10::NPPSCL2DParams p2d{};
        p2d.Nx = 49;
        p2d.Ny = 24;
        p2d.phi0_V = 0.08;
        p2d.steric_nu = 0.05;
        const auto res2d = v24::solve_npp_scl_2d(p2d);
        const auto rep2d = oracle_v10::verify_npp_scl_2d(p2d, res2d);
        check(rep2d.passed && rep2d.oracle_poisson_linf < 1e-11 &&
                  rep2d.oracle_charge_balance < 1e-11,
              "V10_14_NPP_2D_Interface_Poisson_and_Gauss",
              "pois=" + std::to_string(rep2d.oracle_poisson_linf) +
                  ", bal=" + std::to_string(rep2d.oracle_charge_balance));
    }

    {
        const auto base = v24::make_llzo_params(0.10, 0.05, 300.0);
        const auto sc = v24::solve_npp_sweep_scalar(base, 8, 4, 0.02, 0.40, 280.0, 360.0);
        const auto avx = v24::solve_npp_sweep_avx2_omp(base, 8, 4, 0.02, 0.40, 280.0, 360.0);
        const double diff_q = oracle_v10::verify_scalar_vs_avx2_equiv(sc.surface_charge_C_m2, avx.surface_charge_C_m2);
        const double diff_p = oracle_v10::verify_scalar_vs_avx2_equiv(sc.phi_quarter_V, avx.phi_quarter_V);
        check(diff_q < 1e-12 && diff_p < 1e-12 && avx.max_poisson_res < 1e-11,
              "V10_15_NPP_Scalar_vs_AVX2_OMP_Equiv",
              "diff_Q=" + std::to_string(diff_q) + ", diff_phi=" + std::to_string(diff_p));
    }

    // Adversarial v24 tests
    {
        const auto p = v24::make_llzo_params(0.08, 0.0, 300.0);
        auto bad = v24::solve_npp_scl_1d(p);
        bad.phi_V[10] += 1.0e-5; // perturb interior potential
        const auto rep = oracle_v10::verify_npp_scl_1d(p, bad);
        check(!rep.passed && rep.reason == "poisson_residual_exceeded",
              "V10_16_NPP_Adversarial_Broken_Poisson", rep.reason);
    }

    {
        const auto p = v24::make_llzo_params(0.08, 0.0, 300.0);
        auto bad = v24::solve_npp_scl_1d(p);
        bad.lambda_D_nm *= 1.05; // 5% Debye length error > 1%
        const auto rep = oracle_v10::verify_npp_scl_1d(p, bad);
        check(!rep.passed && rep.reason == "debye_length_mismatch",
              "V10_17_NPP_Adversarial_Wrong_Debye_Length", rep.reason);
    }

    {
        const auto p = v24::make_llzo_params(0.08, 0.0, 300.0);
        auto bad = v24::solve_npp_scl_1d(p);
        bad.c_plus_m3[5] *= 1.10; // break Boltzmann / SG equilibrium
        const auto rep = oracle_v10::verify_npp_scl_1d(p, bad);
        check(!rep.passed && rep.reason == "ion_concentration_mismatch",
              "V10_18_NPP_Adversarial_Broken_Ion_Concentration", rep.reason);
    }

    {
        const auto p = v24::make_llzo_params(0.08, 0.0, 300.0);
        auto bad = v24::solve_npp_scl_1d(p);
        bad.phi_V[0] = std::numeric_limits<double>::quiet_NaN();
        const auto rep = oracle_v10::verify_npp_scl_1d(p, bad);
        check(!rep.passed && rep.reason == "non_finite_npp_field",
              "V10_19_NPP_Adversarial_NaN_Field", rep.reason);
    }

    {
        oracle_v10::NPPSCL2DParams p2d{};
        p2d.Nx = 33;
        p2d.Ny = 16;
        auto bad = v24::solve_npp_scl_2d(p2d);
        bad.phi_V[5 * p2d.Nx + 5] += 1.0e-4;
        const auto rep = oracle_v10::verify_npp_scl_2d(p2d, bad);
        check(!rep.passed && rep.reason == "2d_poisson_residual_exceeded",
              "V10_20_NPP_Adversarial_2D_Poisson", rep.reason);
    }

    std::cout << "\nSummary: " << g_pass << " passed, " << g_fail << " failed.\n";
    return (g_fail == 0) ? 0 : 1;
}
