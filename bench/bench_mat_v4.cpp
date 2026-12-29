#include "../oracle/mat_v4_oracle.hpp"
#include "../solvers/v10_quantum_scf.hpp"
#include "../solvers/v11_cineb_barrier.hpp"
#include "../solvers/v12_avx2_gcmc_mof.hpp"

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

struct SCFBenchRow {
    std::string name;
    std::size_t N = 0;
    int n_electrons = 0;
    int linear_iters = 0;
    int diis_iters = 0;
    double iter_speedup_x = 0.0;
    double linear_ms = 0.0;
    double diis_ms = 0.0;
    double homo_eV = 0.0;
    double lumo_eV = 0.0;
    double band_gap_eV = 0.0;
    double total_energy_eV = 0.0;
    double eigenpair_linf_err = 0.0;
    double ortho_linf_err = 0.0;
    double scf_residual_linf = 0.0;
    bool verified = false;
};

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

    std::cout << "=== NorthStar-Mat v4.0.0 Quantum SCF, CI-NEB & GCMC MOF Benchmark ===\n";
    std::cout << "Mode: " << (smoke ? "SMOKE (Sanitizer)" : "FULL SILICON")
              << " | OpenMP threads: " << omp_threads << "\n\n";

    bool global_ok = true;

    // ------------------------------------------------------------------------
    // 1. v10 AVX2+OpenMP Kohn-Sham / Hartree-Hubbard SCF (Pulay-DIIS vs Linear)
    // ------------------------------------------------------------------------
    std::cout << "=== v10 AVX2+OpenMP Self-Consistent Electronic Structure (Pulay-DIIS vs Linear) ===\n";
    std::cout << std::left
              << std::setw(30) << "System"
              << std::setw(8) << "Sites"
              << std::setw(10) << "Lin Iter"
              << std::setw(10) << "DIIS Iter"
              << std::setw(10) << "Iter Gain"
              << std::setw(11) << "Gap (eV)"
              << std::setw(13) << "||Hpsi-e||"
              << std::setw(13) << "||dn||_inf"
              << "Oracle\n";
    std::cout << std::string(112, '-') << "\n";

    struct SCFCaseSpec {
        std::string name;
        oracle_v4::SCFSystem sys;
        double linear_beta;
        double diis_beta;
    };

    std::vector<SCFCaseSpec> scf_cases = {
        {"AGNR-64 Graphene Nanoribbon", v10::build_agnr_64(), 0.08, 0.25},
        {"Doped Cathode Cluster (48)", v10::build_doped_cathode_48(), 0.08, 0.25}
    };

    std::vector<SCFBenchRow> scf_rows;
    bool all_scf_ok = true;

    for (const auto& sc : scf_cases) {
        SCFBenchRow row{};
        row.name = sc.name;
        row.N = sc.sys.N;
        row.n_electrons = sc.sys.n_electrons;

        const auto tl0 = Clock::now();
        const auto res_lin = v10::solve_scf(sc.sys, false, 1e-11, 500, sc.linear_beta, sc.diis_beta, 8);
        const auto tl1 = Clock::now();
        row.linear_ms = elapsed_ms(tl0, tl1);
        row.linear_iters = res_lin.iterations;

        const auto td0 = Clock::now();
        const auto res_diis = v10::solve_scf(sc.sys, true, 1e-11, 200, sc.linear_beta, sc.diis_beta, 8);
        const auto td1 = Clock::now();
        row.diis_ms = elapsed_ms(td0, td1);
        row.diis_iters = res_diis.iterations;
        row.iter_speedup_x = static_cast<double>(row.linear_iters) / std::max(1, row.diis_iters);

        const auto vrep = oracle_v4::verify_scf(sc.sys, res_diis);
        row.homo_eV = res_diis.homo_eV;
        row.lumo_eV = res_diis.lumo_eV;
        row.band_gap_eV = res_diis.band_gap_eV;
        row.total_energy_eV = res_diis.total_energy_eV;
        row.eigenpair_linf_err = vrep.eigenpair_linf_err;
        row.ortho_linf_err = vrep.ortho_linf_err;
        row.scf_residual_linf = vrep.scf_residual_linf;
        row.verified = vrep.passed && (row.eigenpair_linf_err < 1e-11) &&
                       (row.scf_residual_linf < 1e-10) && (row.iter_speedup_x >= 3.0);

        if (!row.verified) {
            all_scf_ok = false;
            global_ok = false;
            std::cerr << "SCF VERIFICATION FAILED for " << row.name << ": " << vrep.message
                      << " (iter_speedup=" << row.iter_speedup_x << "x)\n";
        }
        scf_rows.push_back(row);

        std::cout << std::left << std::setw(30) << row.name
                  << std::setw(8) << row.N
                  << std::setw(10) << row.linear_iters
                  << std::setw(10) << row.diis_iters
                  << std::fixed << std::setprecision(2) << std::setw(10) << (std::to_string(row.iter_speedup_x).substr(0, 4) + "x")
                  << std::setprecision(4) << std::setw(11) << row.band_gap_eV
                  << std::scientific << std::setprecision(2)
                  << std::setw(13) << row.eigenpair_linf_err
                  << std::setw(13) << row.scf_residual_linf
                  << (row.verified ? "PASS" : "FAIL") << "\n";
    }

    // ------------------------------------------------------------------------
    // 2. v11 CI-NEB + FIRE Solid-State Li+ Vacancy Hopping Barriers
    // ------------------------------------------------------------------------
    std::cout << "\n=== v11 CI-NEB + FIRE Li+ Migration Barriers (Solid-State Electrolytes) ===\n";
    const auto tn0 = Clock::now();
    const auto cineb_suite = v11::run_cineb_electrolyte_suite();
    const auto tn1 = Clock::now();
    const double cineb_ms = elapsed_ms(tn0, tn1);

    std::cout << std::left
              << std::setw(24) << "Electrolyte"
              << std::setw(20) << "Family"
              << std::setw(11) << "Ea (eV)"
              << std::setw(13) << "||g_sad||"
              << std::setw(12) << "Curv_tau"
              << std::setw(8) << "Iters"
              << "Oracle\n";
    std::cout << std::string(95, '-') << "\n";

    bool all_cineb_ok = true;
    for (const auto& c : cineb_suite) {
        const bool ok = c.verify.passed && (c.verify.saddle_grad_linf < 1e-7);
        if (!ok) {
            all_cineb_ok = false;
            global_ok = false;
            std::cerr << "CI-NEB VERIFICATION FAILED for " << c.composition << ": " << c.verify.message << "\n";
        }
        std::cout << std::left << std::setw(24) << c.composition
                  << std::setw(20) << c.family
                  << std::fixed << std::setprecision(5) << std::setw(11) << c.result.barrier_eV
                  << std::scientific << std::setprecision(2) << std::setw(13) << c.verify.saddle_grad_linf
                  << std::fixed << std::setprecision(3) << std::setw(12) << c.verify.tangent_curvature
                  << std::setw(8) << c.result.iterations
                  << (ok ? "PASS" : "FAIL") << "\n";
    }
    std::cout << "CI-NEB Suite Runtime: " << std::fixed << std::setprecision(2) << cineb_ms << " ms\n";

    // ------------------------------------------------------------------------
    // 3. v12 AVX2+FMA+OpenMP GCMC Nanoporous MOF CO2 Adsorption Isotherm (298 K)
    // ------------------------------------------------------------------------
    std::cout << "\n=== v12 AVX2+FMA+OpenMP GCMC Nanoporous MOF CO2 Capture (298 K) ===\n";
    const oracle_v4::MOFSystem mof = v12::build_nanoporous_mof_lattice();
    const v12::AVX2GCMCEngine gcmc_eng(mof);
    const double T_K = 298.0;
    const std::vector<double> pressures = {0.1, 0.5, 1.0, 5.0, 10.0, 20.0};
    const int equil_moves = smoke ? 1500 : 24000;
    const int prod_moves = smoke ? 1500 : 32000;

    std::vector<oracle_v4::GCMCIsothermPoint> isotherm(pressures.size());
    const auto tg0 = Clock::now();
    #pragma omp parallel for schedule(static)
    for (std::size_t idx = 0; idx < pressures.size(); ++idx) {
        isotherm[idx] = gcmc_eng.run_isotherm_point(
            pressures[idx], T_K, equil_moves, prod_moves, 4040ULL + 997ULL * idx);
    }
    const auto tg1 = Clock::now();
    const double isotherm_ms = elapsed_ms(tg0, tg1);

    const auto iso_rep = oracle_v4::verify_gcmc_isotherm(mof, isotherm, T_K, 1e-11);

    // Benchmark Scalar vs AVX2+FMA+OpenMP GCMC energy evaluation on high-pressure MOF config
    const auto& hi_pt = isotherm.back();
    const int bench_reps = smoke ? 4 : 80;

    // Scalar reference timing
    oracle_v4::GCMCEnergyRef scalar_ref{};
    const auto ts0 = Clock::now();
    for (int r = 0; r < bench_reps; ++r) {
        scalar_ref = oracle_v4::compute_gcmc_energy_reference(
            mof, hi_pt.final_gx, hi_pt.final_gy, hi_pt.final_gz);
    }
    const auto ts1 = Clock::now();
    const double gcmc_scalar_ms = elapsed_ms(ts0, ts1) / static_cast<double>(bench_reps);

    // AVX2+FMA+OpenMP timing
    double avx2_u = 0.0;
    bool avx2_ov = false;
    avx2_u = gcmc_eng.compute_total_energy_avx2_omp(hi_pt.final_gx, hi_pt.final_gy, hi_pt.final_gz, avx2_ov);
    const auto tv0 = Clock::now();
    for (int r = 0; r < bench_reps; ++r) {
        avx2_u = gcmc_eng.compute_total_energy_avx2_omp(hi_pt.final_gx, hi_pt.final_gy, hi_pt.final_gz, avx2_ov);
    }
    const auto tv1 = Clock::now();
    const double gcmc_avx2_ms = elapsed_ms(tv0, tv1) / static_cast<double>(bench_reps);
    const double gcmc_speedup_x = gcmc_scalar_ms / std::max(1e-9, gcmc_avx2_ms);
    const double gcmc_energy_abs_err = std::abs(avx2_u - scalar_ref.total_energy_eV);

    std::cout << "MOF Framework: " << mof.hx.size() << " host atoms | Box L = " << mof.box_L
              << " A | T = " << T_K << " K | Isotherm Runtime: " << std::fixed << std::setprecision(1)
              << isotherm_ms << " ms\n";
    std::cout << "GCMC Energy Kernel (N_guests=" << hi_pt.final_gx.size() << "): "
              << "Scalar = " << std::setprecision(3) << gcmc_scalar_ms << " ms | "
              << "v12 AVX2+OMP = " << gcmc_avx2_ms << " ms | "
              << "Speedup = " << std::setprecision(2) << gcmc_speedup_x << "x | "
              << "|dU| = " << std::scientific << std::setprecision(2) << gcmc_energy_abs_err << " eV\n\n";

    std::cout << std::left
              << std::setw(12) << "P (bar)"
              << std::setw(12) << "<N> CO2"
              << std::setw(16) << "Uptake (mmol/g)"
              << std::setw(12) << "Final N"
              << std::setw(15) << "Final U (eV)"
              << "Oracle\n";
    std::cout << std::string(74, '-') << "\n";
    for (const auto& pt : isotherm) {
        std::cout << std::left << std::fixed
                  << std::setprecision(1) << std::setw(12) << pt.pressure_bar
                  << std::setprecision(2) << std::setw(12) << pt.avg_loading_N
                  << std::setprecision(4) << std::setw(16) << pt.uptake_mmol_g
                  << std::setw(12) << pt.final_gx.size()
                  << std::setprecision(4) << std::setw(15) << pt.final_energy_eV
                  << (iso_rep.passed ? "PASS" : "FAIL") << "\n";
    }

    const bool gcmc_ok = iso_rep.passed && !avx2_ov && (gcmc_energy_abs_err < 1e-11) &&
                         (smoke || gcmc_speedup_x >= 2.0);
    if (!gcmc_ok) {
        global_ok = false;
        std::cerr << "GCMC VERIFICATION FAILED: " << iso_rep.message
                  << " (speedup=" << gcmc_speedup_x << "x, dU=" << gcmc_energy_abs_err << ")\n";
    }

    // Write verified JSON report in full mode
    if (!smoke) {
        std::ofstream ofs("results/mat_v4_results.json");
        ofs << std::setprecision(12);
        ofs << "{\n";
        ofs << "  \"project\": \"NorthStar-Mat\",\n";
        ofs << "  \"version\": \"4.0.0\",\n";
        ofs << "  \"measured_on_silicon\": true,\n";
        ofs << "  \"gpu_measured\": false,\n";
        ofs << "  \"hardware\": {\n";
        ofs << "    \"arch\": \"x86_64\",\n";
        ofs << "    \"isa\": \"AVX2+FMA\",\n";
        ofs << "    \"omp_threads\": " << omp_threads << "\n";
        ofs << "  },\n";
        ofs << "  \"all_gates_verified\": " << (global_ok ? "true" : "false") << ",\n";

        // v10 Quantum SCF
        ofs << "  \"quantum_scf\": {\n";
        ofs << "    \"all_verified\": " << (all_scf_ok ? "true" : "false") << ",\n";
        ofs << "    \"systems\": [\n";
        for (std::size_t i = 0; i < scf_rows.size(); ++i) {
            const auto& r = scf_rows[i];
            ofs << "      {\n";
            ofs << "        \"name\": \"" << r.name << "\",\n";
            ofs << "        \"sites\": " << r.N << ",\n";
            ofs << "        \"n_electrons\": " << r.n_electrons << ",\n";
            ofs << "        \"linear_iters\": " << r.linear_iters << ",\n";
            ofs << "        \"diis_iters\": " << r.diis_iters << ",\n";
            ofs << "        \"iter_speedup_x\": " << r.iter_speedup_x << ",\n";
            ofs << "        \"linear_ms\": " << r.linear_ms << ",\n";
            ofs << "        \"diis_ms\": " << r.diis_ms << ",\n";
            ofs << "        \"homo_eV\": " << r.homo_eV << ",\n";
            ofs << "        \"lumo_eV\": " << r.lumo_eV << ",\n";
            ofs << "        \"band_gap_eV\": " << r.band_gap_eV << ",\n";
            ofs << "        \"total_energy_eV\": " << r.total_energy_eV << ",\n";
            ofs << "        \"eigenpair_linf_err\": " << r.eigenpair_linf_err << ",\n";
            ofs << "        \"ortho_linf_err\": " << r.ortho_linf_err << ",\n";
            ofs << "        \"scf_residual_linf\": " << r.scf_residual_linf << ",\n";
            ofs << "        \"oracle_verified\": " << (r.verified ? "true" : "false") << "\n";
            ofs << "      }" << (i + 1 < scf_rows.size() ? "," : "") << "\n";
        }
        ofs << "    ]\n";
        ofs << "  },\n";

        // v11 CI-NEB
        ofs << "  \"cineb_barriers\": {\n";
        ofs << "    \"runtime_ms\": " << cineb_ms << ",\n";
        ofs << "    \"all_verified\": " << (all_cineb_ok ? "true" : "false") << ",\n";
        ofs << "    \"electrolytes\": [\n";
        for (std::size_t i = 0; i < cineb_suite.size(); ++i) {
            const auto& c = cineb_suite[i];
            ofs << "      {\n";
            ofs << "        \"composition\": \"" << c.composition << "\",\n";
            ofs << "        \"family\": \"" << c.family << "\",\n";
            ofs << "        \"num_images\": " << c.result.images.size() << ",\n";
            ofs << "        \"saddle_index\": " << c.result.saddle_index << ",\n";
            ofs << "        \"iterations\": " << c.result.iterations << ",\n";
            ofs << "        \"barrier_eV\": " << c.result.barrier_eV << ",\n";
            ofs << "        \"start_grad_linf\": " << c.verify.start_grad_linf << ",\n";
            ofs << "        \"end_grad_linf\": " << c.verify.end_grad_linf << ",\n";
            ofs << "        \"saddle_grad_linf\": " << c.verify.saddle_grad_linf << ",\n";
            ofs << "        \"tangent_curvature\": " << c.verify.tangent_curvature << ",\n";
            ofs << "        \"barrier_err_eV\": " << c.verify.barrier_err_eV << ",\n";
            ofs << "        \"mep_energies_eV\": [";
            for (std::size_t m = 0; m < c.result.energies_eV.size(); ++m) {
                ofs << (c.result.energies_eV[m] - c.result.energies_eV.front())
                    << (m + 1 < c.result.energies_eV.size() ? ", " : "");
            }
            ofs << "],\n";
            ofs << "        \"oracle_verified\": " << ((c.verify.passed && c.verify.saddle_grad_linf < 1e-7) ? "true" : "false") << "\n";
            ofs << "      }" << (i + 1 < cineb_suite.size() ? "," : "") << "\n";
        }
        ofs << "    ]\n";
        ofs << "  },\n";

        // v12 GCMC MOF
        ofs << "  \"gcmc_mof\": {\n";
        ofs << "    \"temperature_K\": " << T_K << ",\n";
        ofs << "    \"host_atoms\": " << mof.hx.size() << ",\n";
        ofs << "    \"box_L_A\": " << mof.box_L << ",\n";
        ofs << "    \"isotherm_runtime_ms\": " << isotherm_ms << ",\n";
        ofs << "    \"bench_guests\": " << hi_pt.final_gx.size() << ",\n";
        ofs << "    \"scalar_energy_ms\": " << gcmc_scalar_ms << ",\n";
        ofs << "    \"avx2_energy_ms\": " << gcmc_avx2_ms << ",\n";
        ofs << "    \"speedup_x\": " << gcmc_speedup_x << ",\n";
        ofs << "    \"energy_abs_err_eV\": " << gcmc_energy_abs_err << ",\n";
        ofs << "    \"max_isotherm_energy_err_eV\": " << iso_rep.max_energy_abs_err << ",\n";
        ofs << "    \"max_acceptance_err\": " << iso_rep.max_acceptance_err << ",\n";
        ofs << "    \"steric_overlaps\": " << iso_rep.total_steric_overlaps << ",\n";
        ofs << "    \"monotonic_uptake\": " << (iso_rep.monotonic_uptake ? "true" : "false") << ",\n";
        ofs << "    \"oracle_verified\": " << (gcmc_ok ? "true" : "false") << ",\n";
        ofs << "    \"isotherm\": [\n";
        for (std::size_t i = 0; i < isotherm.size(); ++i) {
            const auto& pt = isotherm[i];
            ofs << "      {\n";
            ofs << "        \"pressure_bar\": " << pt.pressure_bar << ",\n";
            ofs << "        \"avg_loading_N\": " << pt.avg_loading_N << ",\n";
            ofs << "        \"uptake_mmol_g\": " << pt.uptake_mmol_g << ",\n";
            ofs << "        \"final_guests\": " << pt.final_gx.size() << ",\n";
            ofs << "        \"final_energy_eV\": " << pt.final_energy_eV << "\n";
            ofs << "      }" << (i + 1 < isotherm.size() ? "," : "") << "\n";
        }
        ofs << "    ]\n";
        ofs << "  }\n";
        ofs << "}\n";
        ofs.close();
        std::cout << "\nWrote verified results to results/mat_v4_results.json\n";
    }

    return global_ok ? 0 : 1;
}
