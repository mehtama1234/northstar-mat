#include "../oracle/mat_v10_oracle.hpp"
#include "../solvers/v23_ferroelectric_lgd.hpp"
#include "../solvers/v24_nernst_planck_scl.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace northstar::mat;

namespace {

using Clock = std::chrono::steady_clock;

double elapsed_ms(Clock::time_point t0, Clock::time_point t1) {
    return std::chrono::duration<double, std::milli>(t1 - t0).count();
}

void write_json_array(std::ofstream& ofs, const std::vector<double>& v, std::size_t stride = 1) {
    ofs << "[";
    bool first = true;
    for (std::size_t i = 0; i < v.size(); i += stride) {
        if (!first) ofs << ", ";
        ofs << v[i];
        first = false;
    }
    ofs << "]";
}

} // namespace

int main(int argc, char** argv) {
    bool smoke = false;
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--smoke") {
            smoke = true;
        }
    }

    int omp_threads = 1;
#ifdef _OPENMP
    omp_threads = omp_get_max_threads();
#endif

    std::cout << "=== NorthStar-Mat v10.0.0 Ferroelectric LGD & Nernst-Planck-Poisson SCL Benchmark ===\n";
    std::cout << "Mode: " << (smoke ? "SMOKE (Sanitizer)" : "FULL SILICON")
              << " | OpenMP threads: " << omp_threads << "\n\n";

    bool global_ok = true;

    // ------------------------------------------------------------------------
    // 1. v23 Ferroelectric LGD Hysteresis, 2D Domain Wall & Piezo Coupling
    // ------------------------------------------------------------------------
    const auto fe_suite = v23::build_ferroelectric_suite();
    const std::size_t n_half = smoke ? 500 : 1000;
    const double stress_MPa = 25.0;

    struct MaterialBench {
        oracle_v10::LGDMaterialParams params;
        oracle_v10::LGDHysteresisResult res;
        oracle_v10::LGDHysteresisReport rep;
    };
    std::vector<MaterialBench> fe_results;
    bool fe_all_ok = true;
    double fe_max_res = 0.0;
    double fe_max_piezo_err = 0.0;

    for (const auto& mat : fe_suite) {
        const auto res = v23::solve_lgd_hysteresis(mat, n_half, 2.5, stress_MPa);
        const auto rep = oracle_v10::verify_lgd_hysteresis(mat, res);
        fe_all_ok = fe_all_ok && rep.passed;
        fe_max_res = std::max(fe_max_res, rep.max_dF_dP_residual);
        fe_max_piezo_err = std::max(fe_max_piezo_err, rep.max_piezo_strain_err);
        std::cout << "[v23 LGD] " << mat.name
                  << " | Pr=" << std::fixed << std::setprecision(4) << res.Pr_meas_C_m2
                  << " C/m^2 (err=" << std::scientific << std::setprecision(2) << rep.Pr_rel_err * 100.0 << "%)"
                  << " | Ec=" << std::fixed << std::setprecision(2) << res.Ec_meas_MV_m
                  << " MV/m (err=" << std::scientific << std::setprecision(2) << rep.Ec_rel_err * 100.0 << "%)"
                  << " | W_loss=" << std::fixed << std::setprecision(3) << res.loop_area_MJ_m3 << " MJ/m^3"
                  << " | |dF/dP|=" << std::scientific << std::setprecision(2) << rep.max_dF_dP_residual
                  << " | piezo_err=" << rep.max_piezo_strain_err
                  << " | Oracle=" << (rep.passed ? "PASS" : "FAIL") << "\n";
        fe_results.push_back({mat, res, rep});
    }

    // 2D Domain-Wall Ginzburg Gradient Relaxation (PZT-5H)
    oracle_v10::DomainWall2DParams dwp{};
    dwp.mat = fe_suite[0];
    dwp.Nx = 64;
    dwp.Ny = smoke ? 8 : 16;
    dwp.dx_nm = 0.4;
    dwp.dt = 1.0e-4;
    dwp.n_steps = 800;
    const auto dw_res = v23::solve_domain_wall_2d(dwp);
    const auto dw_rep = oracle_v10::verify_domain_wall_2d(dwp, dw_res);
    fe_all_ok = fe_all_ok && dw_rep.passed;
    std::cout << "[v23 2D Domain Wall] PZT-5H " << dwp.Nx << "x" << dwp.Ny
              << " | F: " << std::fixed << std::setprecision(2) << dw_res.F_initial << " -> " << dw_res.F_final
              << " | xi=" << std::setprecision(4) << dw_res.wall_width_meas_nm
              << " vs " << dw_rep.wall_width_exact_nm << " nm"
              << " | Oracle=" << (dw_rep.passed ? "PASS" : "FAIL") << "\n";

    // v23 AVX2+FMA+OpenMP Multi-Temperature / Field Parametric Sweep Benchmark
    const std::size_t fe_nT = smoke ? 16 : 256;
    const std::size_t fe_nE = smoke ? 32 : 512;
    const int fe_reps = smoke ? 1 : 4;

    // Warmup
    (void)v23::solve_lgd_sweep_avx2_omp(fe_suite[0], fe_nT, fe_nE, 250.0, 580.0, 5.0, 80.0, stress_MPa);

    auto t0 = Clock::now();
    v23::LGDSweepResult fe_sc{};
    for (int r = 0; r < fe_reps; ++r) {
        fe_sc = v23::solve_lgd_sweep_scalar(fe_suite[0], fe_nT, fe_nE, 250.0, 580.0, 5.0, 80.0, stress_MPa);
    }
    auto t1 = Clock::now();
    const double fe_scalar_ms = elapsed_ms(t0, t1) / static_cast<double>(fe_reps);

    t0 = Clock::now();
    v23::LGDSweepResult fe_avx{};
    for (int r = 0; r < fe_reps; ++r) {
        fe_avx = v23::solve_lgd_sweep_avx2_omp(fe_suite[0], fe_nT, fe_nE, 250.0, 580.0, 5.0, 80.0, stress_MPa);
    }
    t1 = Clock::now();
    const double fe_avx_ms = elapsed_ms(t0, t1) / static_cast<double>(fe_reps);
    const double fe_speedup = fe_scalar_ms / std::max(1.0e-6, fe_avx_ms);
    const double fe_equiv_diff = std::max(
        oracle_v10::verify_scalar_vs_avx2_equiv(fe_sc.P_C_m2, fe_avx.P_C_m2),
        oracle_v10::verify_scalar_vs_avx2_equiv(fe_sc.strain, fe_avx.strain));
    fe_all_ok = fe_all_ok && (fe_equiv_diff < 1.0e-12) && (fe_avx.max_residual < 1.0e-11);
    if (!smoke) {
        fe_all_ok = fe_all_ok && (fe_speedup >= 2.0);
    }

    std::cout << "[v23 Sweep] " << fe_nT << "x" << fe_nE << "=" << (fe_nT * fe_nE) << " (T,E) pts"
              << " | scalar=" << std::fixed << std::setprecision(2) << fe_scalar_ms << " ms"
              << " | AVX2+OMP=" << fe_avx_ms << " ms"
              << " | speedup=" << fe_speedup << "x"
              << " | diff=" << std::scientific << std::setprecision(2) << fe_equiv_diff << "\n\n";

    // ------------------------------------------------------------------------
    // 2. v24 Solid-State Electrolyte Nernst-Planck-Poisson Space-Charge Layer
    // ------------------------------------------------------------------------
    const auto p_llzo_gc = v24::make_llzo_params(0.08, 0.0, 300.0);
    const auto res_llzo_gc = v24::solve_npp_scl_1d(p_llzo_gc);
    const auto rep_llzo_gc = oracle_v10::verify_npp_scl_1d(p_llzo_gc, res_llzo_gc);

    const auto p_lpscl_gc = v24::make_lpscl_params(0.10, 0.0, 300.0);
    const auto res_lpscl_gc = v24::solve_npp_scl_1d(p_lpscl_gc);
    const auto rep_lpscl_gc = oracle_v10::verify_npp_scl_1d(p_lpscl_gc, res_lpscl_gc);

    bool npp_all_ok = rep_llzo_gc.passed && rep_lpscl_gc.passed;
    double npp_max_pois = std::max(rep_llzo_gc.oracle_poisson_linf, rep_lpscl_gc.oracle_poisson_linf);
    double npp_max_bal = std::max(rep_llzo_gc.oracle_charge_balance, rep_lpscl_gc.oracle_charge_balance);

    std::cout << "[v24 NPP GC] LLZO  0.08V | lam_D=" << std::fixed << std::setprecision(4) << res_llzo_gc.lambda_D_nm
              << " nm | GC_err=" << std::scientific << std::setprecision(2) << rep_llzo_gc.gouy_chapman_rel_err
              << " | pois=" << rep_llzo_gc.oracle_poisson_linf
              << " | bal=" << rep_llzo_gc.oracle_charge_balance
              << " | SG=" << rep_llzo_gc.oracle_sg_flux_linf
              << " | Oracle=" << (rep_llzo_gc.passed ? "PASS" : "FAIL") << "\n";
    std::cout << "[v24 NPP GC] LPSCl 0.10V | lam_D=" << std::fixed << std::setprecision(4) << res_lpscl_gc.lambda_D_nm
              << " nm | GC_err=" << std::scientific << std::setprecision(2) << rep_lpscl_gc.gouy_chapman_rel_err
              << " | pois=" << rep_lpscl_gc.oracle_poisson_linf
              << " | bal=" << rep_lpscl_gc.oracle_charge_balance
              << " | SG=" << rep_lpscl_gc.oracle_sg_flux_linf
              << " | Oracle=" << (rep_lpscl_gc.passed ? "PASS" : "FAIL") << "\n";

    // High-field Bikerman steric overpotential sweep for LLZO (nu=0.05)
    const double overpotentials[5] = {0.05, 0.15, 0.30, 0.50, 0.80};
    struct StericCase {
        double phi0_V;
        oracle_v10::NPPSCLResult res;
        oracle_v10::NPPSCLReport rep;
    };
    std::vector<StericCase> steric_cases;
    for (double v0 : overpotentials) {
        const auto p = v24::make_llzo_params(v0, 0.05, 300.0);
        const auto r = v24::solve_npp_scl_1d(p);
        const auto rep = oracle_v10::verify_npp_scl_1d(p, r);
        npp_all_ok = npp_all_ok && rep.passed;
        npp_max_pois = std::max(npp_max_pois, rep.oracle_poisson_linf);
        npp_max_bal = std::max(npp_max_bal, rep.oracle_charge_balance);
        steric_cases.push_back({v0, r, rep});
        std::cout << "[v24 Bikerman] LLZO " << std::fixed << std::setprecision(2) << v0 << "V"
                  << " | sigma_s=" << std::setprecision(4) << r.surface_charge_C_m2 << " C/m^2"
                  << " | c_peak/c0=" << std::setprecision(2) << (r.c_minus_m3[0] / p.c0_m3)
                  << " | pois=" << std::scientific << rep.oracle_poisson_linf
                  << " | Oracle=" << (rep.passed ? "PASS" : "FAIL") << "\n";
    }

    // 2D Solid-State Interface Space-Charge Layer
    oracle_v10::NPPSCL2DParams p2d{};
    p2d.Nx = smoke ? 33 : 65;
    p2d.Ny = smoke ? 16 : 32;
    p2d.phi0_V = 0.08;
    p2d.steric_nu = 0.05;
    const auto res_2d = v24::solve_npp_scl_2d(p2d);
    const auto rep_2d = oracle_v10::verify_npp_scl_2d(p2d, res_2d);
    npp_all_ok = npp_all_ok && rep_2d.passed;
    npp_max_pois = std::max(npp_max_pois, rep_2d.oracle_poisson_linf);
    npp_max_bal = std::max(npp_max_bal, rep_2d.oracle_charge_balance);
    std::cout << "[v24 2D SCL] " << p2d.Nx << "x" << p2d.Ny
              << " | pois=" << std::scientific << std::setprecision(2) << rep_2d.oracle_poisson_linf
              << " | bal=" << rep_2d.oracle_charge_balance
              << " | iters=" << res_2d.newton_iters
              << " | Oracle=" << (rep_2d.passed ? "PASS" : "FAIL") << "\n";

    // v24 AVX2+FMA+OpenMP Multi-Voltage / Temperature Sweep Benchmark
    const auto npp_base = v24::make_llzo_params(0.10, 0.05, 300.0);
    const std::size_t npp_nV = smoke ? 8 : 32;
    const std::size_t npp_nT = smoke ? 4 : 16;
    const int npp_reps = smoke ? 1 : 3;

    // Warmup
    (void)v24::solve_npp_sweep_avx2_omp(npp_base, npp_nV, npp_nT, 0.02, 0.50, 280.0, 380.0);

    t0 = Clock::now();
    v24::NPPSweepResult npp_sc{};
    for (int r = 0; r < npp_reps; ++r) {
        npp_sc = v24::solve_npp_sweep_scalar(npp_base, npp_nV, npp_nT, 0.02, 0.50, 280.0, 380.0);
    }
    t1 = Clock::now();
    const double npp_scalar_ms = elapsed_ms(t0, t1) / static_cast<double>(npp_reps);

    t0 = Clock::now();
    v24::NPPSweepResult npp_avx{};
    for (int r = 0; r < npp_reps; ++r) {
        npp_avx = v24::solve_npp_sweep_avx2_omp(npp_base, npp_nV, npp_nT, 0.02, 0.50, 280.0, 380.0);
    }
    t1 = Clock::now();
    const double npp_avx_ms = elapsed_ms(t0, t1) / static_cast<double>(npp_reps);
    const double npp_speedup = npp_scalar_ms / std::max(1.0e-6, npp_avx_ms);
    const double npp_equiv_diff = std::max(
        oracle_v10::verify_scalar_vs_avx2_equiv(npp_sc.surface_charge_C_m2, npp_avx.surface_charge_C_m2),
        oracle_v10::verify_scalar_vs_avx2_equiv(npp_sc.phi_quarter_V, npp_avx.phi_quarter_V));
    npp_all_ok = npp_all_ok && (npp_equiv_diff < 1.0e-12) && (npp_avx.max_poisson_res < 1.0e-11);
    if (!smoke) {
        npp_all_ok = npp_all_ok && (npp_speedup >= 2.0);
    }

    std::cout << "[v24 Sweep] " << npp_nV << "x" << npp_nT << "=" << (npp_nV * npp_nT) << " (V,T) profiles (N=" << npp_base.N << ")"
              << " | scalar=" << std::fixed << std::setprecision(2) << npp_scalar_ms << " ms"
              << " | AVX2+OMP=" << npp_avx_ms << " ms"
              << " | speedup=" << npp_speedup << "x"
              << " | diff=" << std::scientific << std::setprecision(2) << npp_equiv_diff << "\n\n";

    global_ok = fe_all_ok && npp_all_ok;

    if (!smoke) {
        std::ofstream ofs("results/mat_v10_results.json");
        ofs << std::setprecision(12);
        ofs << "{\n";
        ofs << "  \"version\": \"10.0.0\",\n";
        ofs << "  \"measured_on_silicon\": true,\n";
        ofs << "  \"gpu_measured\": false,\n";
        ofs << "  \"omp_threads\": " << omp_threads << ",\n";
        ofs << "  \"all_gates_verified\": " << (global_ok ? "true" : "false") << ",\n";

        // v23 Ferroelectric LGD
        ofs << "  \"ferroelectric_lgd\": {\n";
        ofs << "    \"all_verified\": " << (fe_all_ok ? "true" : "false") << ",\n";
        ofs << "    \"max_dF_dP_residual\": " << fe_max_res << ",\n";
        ofs << "    \"max_piezo_strain_err\": " << fe_max_piezo_err << ",\n";
        ofs << "    \"sweep\": {\n";
        ofs << "      \"n_T\": " << fe_nT << ",\n";
        ofs << "      \"n_E\": " << fe_nE << ",\n";
        ofs << "      \"total_points\": " << (fe_nT * fe_nE) << ",\n";
        ofs << "      \"scalar_ms\": " << fe_scalar_ms << ",\n";
        ofs << "      \"avx2_omp_ms\": " << fe_avx_ms << ",\n";
        ofs << "      \"speedup_x\": " << fe_speedup << ",\n";
        ofs << "      \"scalar_vs_avx2_diff\": " << fe_equiv_diff << ",\n";
        ofs << "      \"max_residual\": " << fe_avx.max_residual << "\n";
        ofs << "    },\n";
        ofs << "    \"domain_wall_2d\": {\n";
        ofs << "      \"Nx\": " << dwp.Nx << ",\n";
        ofs << "      \"Ny\": " << dwp.Ny << ",\n";
        ofs << "      \"F_initial\": " << dw_res.F_initial << ",\n";
        ofs << "      \"F_final\": " << dw_res.F_final << ",\n";
        ofs << "      \"wall_width_meas_nm\": " << dw_res.wall_width_meas_nm << ",\n";
        ofs << "      \"wall_width_exact_nm\": " << dw_rep.wall_width_exact_nm << ",\n";
        ofs << "      \"wall_width_rel_err\": " << dw_rep.wall_width_rel_err << ",\n";
        ofs << "      \"oracle_verified\": " << (dw_rep.passed ? "true" : "false") << "\n";
        ofs << "    },\n";
        ofs << "    \"materials\": [\n";
        for (std::size_t i = 0; i < fe_results.size(); ++i) {
            const auto& m = fe_results[i];
            ofs << "      {\n";
            ofs << "        \"name\": \"" << m.params.name << "\",\n";
            ofs << "        \"T_c_K\": " << m.params.T_c_K << ",\n";
            ofs << "        \"T_K\": " << m.params.T_K << ",\n";
            ofs << "        \"Pr_meas_C_m2\": " << m.res.Pr_meas_C_m2 << ",\n";
            ofs << "        \"Pr_exact_C_m2\": " << m.rep.Pr_exact_C_m2 << ",\n";
            ofs << "        \"Pr_rel_err\": " << m.rep.Pr_rel_err << ",\n";
            ofs << "        \"Ec_meas_MV_m\": " << m.res.Ec_meas_MV_m << ",\n";
            ofs << "        \"Ec_exact_MV_m\": " << m.rep.Ec_exact_MV_m << ",\n";
            ofs << "        \"Ec_rel_err\": " << m.rep.Ec_rel_err << ",\n";
            ofs << "        \"loop_area_MJ_m3\": " << m.res.loop_area_MJ_m3 << ",\n";
            ofs << "        \"max_dF_dP_residual\": " << m.rep.max_dF_dP_residual << ",\n";
            ofs << "        \"max_piezo_strain_err\": " << m.rep.max_piezo_strain_err << ",\n";
            ofs << "        \"d33_pC_N\": " << m.params.d33_pC_N << ",\n";
            ofs << "        \"oracle_verified\": " << (m.rep.passed ? "true" : "false") << ",\n";
            ofs << "        \"E_loop_MV_m\": ";
            write_json_array(ofs, m.res.E_MV_m, 25);
            ofs << ",\n";
            ofs << "        \"P_loop_C_m2\": ";
            write_json_array(ofs, m.res.P_C_m2, 25);
            ofs << "\n      }" << (i + 1 < fe_results.size() ? "," : "") << "\n";
        }
        ofs << "    ]\n";
        ofs << "  },\n";

        // v24 Nernst-Planck-Poisson SCL
        ofs << "  \"nernst_planck_scl\": {\n";
        ofs << "    \"all_verified\": " << (npp_all_ok ? "true" : "false") << ",\n";
        ofs << "    \"max_poisson_linf\": " << npp_max_pois << ",\n";
        ofs << "    \"max_charge_balance\": " << npp_max_bal << ",\n";
        ofs << "    \"llzo_gouy_chapman\": {\n";
        ofs << "      \"phi0_V\": " << p_llzo_gc.phi0_V << ",\n";
        ofs << "      \"lambda_D_nm\": " << res_llzo_gc.lambda_D_nm << ",\n";
        ofs << "      \"lambda_D_rel_err\": " << rep_llzo_gc.lambda_D_rel_err << ",\n";
        ofs << "      \"gouy_chapman_rel_err\": " << rep_llzo_gc.gouy_chapman_rel_err << ",\n";
        ofs << "      \"poisson_linf\": " << rep_llzo_gc.oracle_poisson_linf << ",\n";
        ofs << "      \"charge_balance\": " << rep_llzo_gc.oracle_charge_balance << ",\n";
        ofs << "      \"sg_flux_linf\": " << rep_llzo_gc.oracle_sg_flux_linf << ",\n";
        ofs << "      \"surface_charge_C_m2\": " << res_llzo_gc.surface_charge_C_m2 << ",\n";
        ofs << "      \"oracle_verified\": " << (rep_llzo_gc.passed ? "true" : "false") << ",\n";
        ofs << "      \"x_nm\": ";
        write_json_array(ofs, res_llzo_gc.x_nm, 4);
        ofs << ",\n";
        ofs << "      \"phi_V\": ";
        write_json_array(ofs, res_llzo_gc.phi_V, 4);
        ofs << "\n    },\n";
        ofs << "    \"lpscl_gouy_chapman\": {\n";
        ofs << "      \"phi0_V\": " << p_lpscl_gc.phi0_V << ",\n";
        ofs << "      \"lambda_D_nm\": " << res_lpscl_gc.lambda_D_nm << ",\n";
        ofs << "      \"lambda_D_rel_err\": " << rep_lpscl_gc.lambda_D_rel_err << ",\n";
        ofs << "      \"gouy_chapman_rel_err\": " << rep_lpscl_gc.gouy_chapman_rel_err << ",\n";
        ofs << "      \"poisson_linf\": " << rep_lpscl_gc.oracle_poisson_linf << ",\n";
        ofs << "      \"charge_balance\": " << rep_lpscl_gc.oracle_charge_balance << ",\n";
        ofs << "      \"sg_flux_linf\": " << rep_lpscl_gc.oracle_sg_flux_linf << ",\n";
        ofs << "      \"surface_charge_C_m2\": " << res_lpscl_gc.surface_charge_C_m2 << ",\n";
        ofs << "      \"oracle_verified\": " << (rep_lpscl_gc.passed ? "true" : "false") << "\n";
        ofs << "    },\n";
        ofs << "    \"steric_bikerman_sweep\": [\n";
        for (std::size_t i = 0; i < steric_cases.size(); ++i) {
            const auto& sc = steric_cases[i];
            ofs << "      {\n";
            ofs << "        \"phi0_V\": " << sc.phi0_V << ",\n";
            ofs << "        \"surface_charge_C_m2\": " << sc.res.surface_charge_C_m2 << ",\n";
            ofs << "        \"peak_c_over_c0\": " << (sc.res.c_minus_m3[0] / 1.0e25) << ",\n";
            ofs << "        \"poisson_linf\": " << sc.rep.oracle_poisson_linf << ",\n";
            ofs << "        \"charge_balance\": " << sc.rep.oracle_charge_balance << ",\n";
            ofs << "        \"newton_iters\": " << sc.res.newton_iters << ",\n";
            ofs << "        \"steric_bounded_ok\": " << (sc.rep.steric_bounded_ok ? "true" : "false") << ",\n";
            ofs << "        \"oracle_verified\": " << (sc.rep.passed ? "true" : "false") << "\n";
            ofs << "      }" << (i + 1 < steric_cases.size() ? "," : "") << "\n";
        }
        ofs << "    ],\n";
        ofs << "    \"interface_2d\": {\n";
        ofs << "      \"Nx\": " << p2d.Nx << ",\n";
        ofs << "      \"Ny\": " << p2d.Ny << ",\n";
        ofs << "      \"poisson_linf\": " << rep_2d.oracle_poisson_linf << ",\n";
        ofs << "      \"charge_balance\": " << rep_2d.oracle_charge_balance << ",\n";
        ofs << "      \"newton_iters\": " << res_2d.newton_iters << ",\n";
        ofs << "      \"oracle_verified\": " << (rep_2d.passed ? "true" : "false") << "\n";
        ofs << "    },\n";
        ofs << "    \"sweep\": {\n";
        ofs << "      \"n_V\": " << npp_nV << ",\n";
        ofs << "      \"n_T\": " << npp_nT << ",\n";
        ofs << "      \"total_profiles\": " << (npp_nV * npp_nT) << ",\n";
        ofs << "      \"grid_N\": " << npp_base.N << ",\n";
        ofs << "      \"scalar_ms\": " << npp_scalar_ms << ",\n";
        ofs << "      \"avx2_omp_ms\": " << npp_avx_ms << ",\n";
        ofs << "      \"speedup_x\": " << npp_speedup << ",\n";
        ofs << "      \"scalar_vs_avx2_diff\": " << npp_equiv_diff << ",\n";
        ofs << "      \"max_poisson_res\": " << npp_avx.max_poisson_res << "\n";
        ofs << "    }\n";
        ofs << "  }\n";
        ofs << "}\n";
        std::cout << "Wrote results/mat_v10_results.json (all_gates_verified="
                  << (global_ok ? "true" : "false") << ")\n";
    }

    return global_ok ? 0 : 1;
}
