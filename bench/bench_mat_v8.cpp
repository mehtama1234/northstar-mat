#include "../oracle/mat_v8_oracle.hpp"
#include "../solvers/v19_dfn_battery_cell.hpp"
#include "../solvers/v20_kubo_optical.hpp"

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

    std::cout << "=== NorthStar-Mat v8.0.0 DFN Li-Ion Battery Cell & Kubo-Greenwood Optical Benchmark ===\n";
    std::cout << "Mode: " << (smoke ? "SMOKE (Sanitizer)" : "FULL SILICON")
              << " | OpenMP threads: " << omp_threads << "\n\n";

    bool global_ok = true;

    // ------------------------------------------------------------------------
    // 1. v19 Pseudo-2D (DFN) Spherical Solid-Phase Diffusion + Butler-Volmer Cell
    // ------------------------------------------------------------------------
    oracle_v8::DFNCellParams p_ocv{};
    p_ocv.C_rate = 0.0;
    p_ocv.n_steps = 100;
    const auto res_ocv = v19::solve_dfn_discharge(p_ocv);
    const auto rep_ocv = oracle_v8::verify_dfn_cell(p_ocv, res_ocv);

    const double crates[5] = {0.5, 1.0, 2.0, 3.0, 5.0};
    std::vector<oracle_v8::DFNDischargeResult> suite;
    std::vector<oracle_v8::DFNVerificationReport> suite_reps;
    bool dfn_suite_ok = rep_ocv.passed;
    double dfn_max_mass_err = rep_ocv.final_mass_rel_err;

    for (double cr : crates) {
        oracle_v8::DFNCellParams p{};
        p.C_rate = cr;
        p.n_steps = 200;
        const auto r = v19::solve_dfn_discharge(p);
        const auto rep = oracle_v8::verify_dfn_cell(p, r);
        dfn_suite_ok = dfn_suite_ok && rep.passed;
        dfn_max_mass_err = std::max(dfn_max_mass_err, std::max(rep.final_mass_rel_err, rep.max_history_mass_rel_err));
        suite.push_back(r);
        suite_reps.push_back(rep);
    }
    const bool dfn_mono_ok = oracle_v8::verify_dfn_rate_monotonicity(suite);

    // 64-point parametric sweep (8 C-rates x 8 temperatures) scalar vs OpenMP
    const std::size_t sweep_steps = smoke ? 80 : 1600;
    const auto sweep_jobs = v19::build_sweep_64(sweep_steps);

    auto t0 = Clock::now();
    const auto sweep_scalar = v19::run_sweep_scalar(sweep_jobs);
    auto t1 = Clock::now();
    const double dfn_scalar_ms = elapsed_ms(t0, t1);

    (void)v19::run_sweep_omp(sweep_jobs); // warmup
    t0 = Clock::now();
    const auto sweep_omp = v19::run_sweep_omp(sweep_jobs);
    t1 = Clock::now();
    const double dfn_omp_ms = elapsed_ms(t0, t1);
    const double dfn_speedup = dfn_scalar_ms / std::max(1.0e-6, dfn_omp_ms);

    double sweep_diff = 0.0;
    for (std::size_t i = 0; i < sweep_jobs.size(); ++i) {
        sweep_diff = std::max(sweep_diff, std::abs(sweep_scalar[i].V_avg_V - sweep_omp[i].V_avg_V));
        sweep_diff = std::max(sweep_diff, std::abs(sweep_scalar[i].specific_energy_Wh_kg - sweep_omp[i].specific_energy_Wh_kg));
    }

    const bool dfn_all_ok = dfn_suite_ok && dfn_mono_ok && (sweep_diff < 1.0e-13);
    global_ok = global_ok && dfn_all_ok;

    std::cout << "=== v19 DFN Spherical-Diffusion + Butler-Volmer Li-Ion Cell (N_r=64, 64-pt Sweep) ===\n";
    std::cout << "  0C OCV err: " << std::scientific << std::setprecision(2) << rep_ocv.ocv_err_V
              << " V | Max mass err: " << dfn_max_mass_err
              << " | Monotonicity: " << (dfn_mono_ok ? "PASS" : "FAIL") << "\n";
    for (std::size_t i = 0; i < suite.size(); ++i) {
        std::cout << "  " << std::fixed << std::setprecision(1) << suite[i].C_rate
                  << "C: V_avg=" << std::setprecision(4) << suite[i].V_avg_V
                  << " V | E_spec=" << std::setprecision(1) << suite[i].specific_energy_Wh_kg
                  << " Wh/kg | P_spec=" << suite[i].specific_power_W_kg
                  << " W/kg | mass_err=" << std::scientific << std::setprecision(2) << suite_reps[i].final_mass_rel_err << "\n";
    }
    std::cout << "  64-pt Sweep (" << sweep_steps << " steps): Scalar=" << std::fixed << std::setprecision(2)
              << dfn_scalar_ms << " ms | OMP=" << dfn_omp_ms << " ms | Speedup=" << dfn_speedup
              << "x | Oracle v8: " << (dfn_all_ok ? "PASS" : "FAIL") << "\n\n";

    // ------------------------------------------------------------------------
    // 2. v20 Kubo-Greenwood Optical Conductivity & Kramers-Kronig Dielectric Spectrum
    // ------------------------------------------------------------------------
    oracle_v8::KuboOpticalParams gr_p{};
    gr_p.nk = smoke ? 128 : 256;
    gr_p.n_omega = 256;
    gr_p.gap_eV = 0.0;

    t0 = Clock::now();
    const auto gr_scalar = v20::solve_kubo_scalar(gr_p);
    t1 = Clock::now();
    const double gr_scalar_ms = elapsed_ms(t0, t1);

    (void)v20::solve_kubo_avx2_omp(gr_p); // warmup
    t0 = Clock::now();
    const auto gr_omp = v20::solve_kubo_avx2_omp(gr_p);
    t1 = Clock::now();
    const double gr_omp_ms = elapsed_ms(t0, t1);
    const double gr_speedup = gr_scalar_ms / std::max(1.0e-6, gr_omp_ms);

    const auto rep_gr = oracle_v8::verify_kubo_optical(gr_p, gr_omp);
    double gr_diff = 0.0;
    for (std::size_t i = 0; i < gr_p.n_omega; ++i) {
        gr_diff = std::max(gr_diff, std::abs(gr_scalar.eps1[i] - gr_omp.eps1[i]));
        gr_diff = std::max(gr_diff, std::abs(gr_scalar.eps2[i] - gr_omp.eps2[i]));
        gr_diff = std::max(gr_diff, std::abs(gr_scalar.sigma_over_sigma0[i] - gr_omp.sigma_over_sigma0[i]));
    }
    const bool gr_ok = rep_gr.passed && (gr_diff < 1.0e-11);

    // Gapped 2D Dirac / TMD semiconductor (Delta = 1.6 eV)
    oracle_v8::KuboOpticalParams tmd_p = gr_p;
    tmd_p.gap_eV = 1.6;
    t0 = Clock::now();
    const auto tmd_omp = v20::solve_kubo_avx2_omp(tmd_p);
    t1 = Clock::now();
    const double tmd_omp_ms = elapsed_ms(t0, t1);
    const auto rep_tmd = oracle_v8::verify_kubo_optical(tmd_p, tmd_omp);
    const bool tmd_ok = rep_tmd.passed;

    const bool kubo_all_ok = gr_ok && tmd_ok;
    global_ok = global_ok && kubo_all_ok;

    std::cout << "=== v20 Kubo-Greenwood Optical Conductivity & Kramers-Kronig (" << gr_p.nk << "x" << gr_p.nk << " k-mesh, 256 E) ===\n";
    std::cout << "  Graphene: Scalar=" << std::fixed << std::setprecision(2) << gr_scalar_ms
              << " ms | AVX2+OMP=" << gr_omp_ms << " ms | Speedup=" << gr_speedup << "x\n";
    std::cout << "    plateau_mean=" << std::setprecision(5) << gr_omp.plateau_mean
              << " (max_dev=" << std::scientific << std::setprecision(2) << rep_gr.plateau_max_err
              << ") | KK_err=" << rep_gr.max_kk_err
              << " | f_sum_err=" << rep_gr.f_sum_rel_err
              << " | diff=" << gr_diff
              << " | Oracle v8: " << (gr_ok ? "PASS" : "FAIL") << "\n";
    std::cout << "  2D TMD (Delta=1.6 eV): AVX2+OMP=" << std::fixed << std::setprecision(2) << tmd_omp_ms
              << " ms | onset=" << std::setprecision(3) << tmd_omp.onset_energy_eV
              << " eV | subgap_max=" << std::scientific << std::setprecision(2) << rep_tmd.subgap_max_sigma
              << " | KK_err=" << rep_tmd.max_kk_err
              << " | f_sum_err=" << rep_tmd.f_sum_rel_err
              << " | Oracle v8: " << (tmd_ok ? "PASS" : "FAIL") << "\n\n";

    if (!smoke) {
        std::ofstream ofs("results/mat_v8_results.json");
        ofs << std::setprecision(12);
        ofs << "{\n";
        ofs << "  \"version\": \"8.0.0\",\n";
        ofs << "  \"measured_on_silicon\": true,\n";
        ofs << "  \"gpu_measured\": false,\n";
        ofs << "  \"omp_threads\": " << omp_threads << ",\n";
        ofs << "  \"all_gates_verified\": " << (global_ok ? "true" : "false") << ",\n";

        // v19 DFN battery cell
        ofs << "  \"dfn_battery_cell\": {\n";
        ofs << "    \"all_verified\": " << (dfn_all_ok ? "true" : "false") << ",\n";
        ofs << "    \"N_r\": " << p_ocv.N_r << ",\n";
        ofs << "    \"ocv_err_V\": " << rep_ocv.ocv_err_V << ",\n";
        ofs << "    \"max_mass_rel_err\": " << dfn_max_mass_err << ",\n";
        ofs << "    \"rate_monotonicity_ok\": " << (dfn_mono_ok ? "true" : "false") << ",\n";
        ofs << "    \"sweep_points\": " << sweep_jobs.size() << ",\n";
        ofs << "    \"sweep_steps\": " << sweep_steps << ",\n";
        ofs << "    \"sweep_scalar_ms\": " << dfn_scalar_ms << ",\n";
        ofs << "    \"sweep_omp_ms\": " << dfn_omp_ms << ",\n";
        ofs << "    \"sweep_speedup_x\": " << dfn_speedup << ",\n";
        ofs << "    \"sweep_max_diff\": " << sweep_diff << ",\n";
        ofs << "    \"rates\": [\n";
        for (std::size_t i = 0; i < suite.size(); ++i) {
            ofs << "      {\n";
            ofs << "        \"C_rate\": " << suite[i].C_rate << ",\n";
            ofs << "        \"I_A\": " << suite[i].I_A << ",\n";
            ofs << "        \"t_final_s\": " << suite[i].t_final_s << ",\n";
            ofs << "        \"V_init_V\": " << suite[i].V_init_V << ",\n";
            ofs << "        \"V_avg_V\": " << suite[i].V_avg_V << ",\n";
            ofs << "        \"V_final_V\": " << suite[i].V_final_V << ",\n";
            ofs << "        \"specific_energy_Wh_kg\": " << suite[i].specific_energy_Wh_kg << ",\n";
            ofs << "        \"specific_power_W_kg\": " << suite[i].specific_power_W_kg << ",\n";
            ofs << "        \"final_mass_rel_err\": " << suite_reps[i].final_mass_rel_err << ",\n";
            ofs << "        \"oracle_verified\": " << (suite_reps[i].passed ? "true" : "false") << ",\n";
            ofs << "        \"t_grid_s\": ";
            write_json_array(ofs, suite[i].t_grid_s, 4);
            ofs << ",\n";
            ofs << "        \"V_grid_V\": ";
            write_json_array(ofs, suite[i].V_grid_V, 4);
            ofs << "\n      }" << (i + 1 < suite.size() ? "," : "") << "\n";
        }
        ofs << "    ],\n";
        ofs << "    \"radial_5c_r_um\": [";
        for (std::size_t i = 0; i < suite.back().r_centers_m.size(); ++i) {
            if (i > 0) ofs << ", ";
            ofs << (suite.back().r_centers_m[i] * 1.0e6);
        }
        ofs << "],\n";
        ofs << "    \"radial_5c_theta\": [";
        for (std::size_t i = 0; i < suite.back().c_final_mol_m3.size(); ++i) {
            if (i > 0) ofs << ", ";
            ofs << (suite.back().c_final_mol_m3[i] / p_ocv.c_max_mol_m3);
        }
        ofs << "]\n";
        ofs << "  },\n";

        // v20 Kubo-Greenwood optical conductivity
        ofs << "  \"kubo_optical\": {\n";
        ofs << "    \"all_verified\": " << (kubo_all_ok ? "true" : "false") << ",\n";
        ofs << "    \"graphene\": {\n";
        ofs << "      \"nk\": " << gr_p.nk << ",\n";
        ofs << "      \"n_omega\": " << gr_p.n_omega << ",\n";
        ofs << "      \"scalar_ms\": " << gr_scalar_ms << ",\n";
        ofs << "      \"avx2_omp_ms\": " << gr_omp_ms << ",\n";
        ofs << "      \"speedup_x\": " << gr_speedup << ",\n";
        ofs << "      \"plateau_mean\": " << gr_omp.plateau_mean << ",\n";
        ofs << "      \"plateau_max_err\": " << rep_gr.plateau_max_err << ",\n";
        ofs << "      \"max_kk_err\": " << rep_gr.max_kk_err << ",\n";
        ofs << "      \"f_sum_rel_err\": " << rep_gr.f_sum_rel_err << ",\n";
        ofs << "      \"min_eps2\": " << rep_gr.min_eps2 << ",\n";
        ofs << "      \"scalar_vs_avx2_diff\": " << gr_diff << ",\n";
        ofs << "      \"oracle_verified\": " << (gr_ok ? "true" : "false") << ",\n";
        ofs << "      \"omega_eV\": ";
        write_json_array(ofs, gr_omp.omega_eV, 2);
        ofs << ",\n";
        ofs << "      \"sigma_over_sigma0\": ";
        write_json_array(ofs, gr_omp.sigma_over_sigma0, 2);
        ofs << ",\n";
        ofs << "      \"eps1\": ";
        write_json_array(ofs, gr_omp.eps1, 2);
        ofs << ",\n";
        ofs << "      \"eps2\": ";
        write_json_array(ofs, gr_omp.eps2, 2);
        ofs << "\n    },\n";
        ofs << "    \"tmd_gapped\": {\n";
        ofs << "      \"nk\": " << tmd_p.nk << ",\n";
        ofs << "      \"n_omega\": " << tmd_p.n_omega << ",\n";
        ofs << "      \"gap_eV\": " << tmd_p.gap_eV << ",\n";
        ofs << "      \"avx2_omp_ms\": " << tmd_omp_ms << ",\n";
        ofs << "      \"onset_energy_eV\": " << tmd_omp.onset_energy_eV << ",\n";
        ofs << "      \"subgap_max_sigma\": " << rep_tmd.subgap_max_sigma << ",\n";
        ofs << "      \"max_kk_err\": " << rep_tmd.max_kk_err << ",\n";
        ofs << "      \"f_sum_rel_err\": " << rep_tmd.f_sum_rel_err << ",\n";
        ofs << "      \"min_eps2\": " << rep_tmd.min_eps2 << ",\n";
        ofs << "      \"oracle_verified\": " << (tmd_ok ? "true" : "false") << ",\n";
        ofs << "      \"omega_eV\": ";
        write_json_array(ofs, tmd_omp.omega_eV, 2);
        ofs << ",\n";
        ofs << "      \"sigma_over_sigma0\": ";
        write_json_array(ofs, tmd_omp.sigma_over_sigma0, 2);
        ofs << ",\n";
        ofs << "      \"eps1\": ";
        write_json_array(ofs, tmd_omp.eps1, 2);
        ofs << ",\n";
        ofs << "      \"eps2\": ";
        write_json_array(ofs, tmd_omp.eps2, 2);
        ofs << "\n    }\n";
        ofs << "  }\n";
        ofs << "}\n";
        std::cout << "Wrote results/mat_v8_results.json (all_gates_verified="
                  << (global_ok ? "true" : "false") << ")\n";
    }

    return global_ok ? 0 : 1;
}
