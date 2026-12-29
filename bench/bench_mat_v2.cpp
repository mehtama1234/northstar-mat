#include "../oracle/mlip_dock_oracle.hpp"
#include "../solvers/v4_avx2_mlip.hpp"
#include "../solvers/v5_nvt_arrhenius.hpp"
#include "../solvers/v6_avx2_docking_admet.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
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

oracle::AtomSystem build_mlip_system(std::size_t target_N, oracle_v2::MLIPParams& p) {
    // Constant solid-state atomic density rho = 1 / 3.45^3 A^-3 (~0.02435 A^-3)
    const double rho = 1.0 / (3.45 * 3.45 * 3.45);
    const double L = std::cbrt(static_cast<double>(target_N) / rho);

    oracle::AtomSystem sys;
    sys.resize(target_N);
    p.box_L = L;
    p.rc = 6.0;

    int nx = 8, basis = 1;
    if (target_N == 512) {
        nx = 8;
        basis = 1; // 8^3 = 512
    } else if (target_N == 2048) {
        nx = 8;
        basis = 4; // 8^3 * 4 FCC = 2048
    } else if (target_N == 4096) {
        nx = 16;
        basis = 1; // 16^3 = 4096
    } else {
        nx = static_cast<int>(std::ceil(std::cbrt(static_cast<double>(target_N))));
        basis = 1;
    }

    static constexpr double FCC_BASIS[4][3] = {
        {0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}
    };
    const double a = L / static_cast<double>(nx);
    std::mt19937_64 rng(7777 + target_N);
    std::uniform_real_distribution<double> disp(-0.18, 0.18);

    std::size_t idx = 0;
    for (int ix = 0; ix < nx && idx < target_N; ++ix) {
        for (int iy = 0; iy < nx && idx < target_N; ++iy) {
            for (int iz = 0; iz < nx && idx < target_N; ++iz) {
                for (int b = 0; b < basis && idx < target_N; ++b) {
                    const double bx = (basis == 4) ? FCC_BASIS[b][0] : 0.0;
                    const double by = (basis == 4) ? FCC_BASIS[b][1] : 0.0;
                    const double bz = (basis == 4) ? FCC_BASIS[b][2] : 0.0;
                    double x = (static_cast<double>(ix) + bx + 0.25) * a + disp(rng);
                    double y = (static_cast<double>(iy) + by + 0.25) * a + disp(rng);
                    double z = (static_cast<double>(iz) + bz + 0.25) * a + disp(rng);
                    x -= L * std::floor(x / L);
                    y -= L * std::floor(y / L);
                    z -= L * std::floor(z / L);
                    sys.x[idx] = x;
                    sys.y[idx] = y;
                    sys.z[idx] = z;
                    ++idx;
                }
            }
        }
    }
    return sys;
}

struct MLIPBenchRow {
    std::size_t N = 0;
    double box_L_A = 0.0;
    double scalar_ms = 0.0;
    double v4_avx2_ms = 0.0;
    double speedup_x = 0.0;
    double force_linf_err = 0.0;
    double energy_rel_err = 0.0;
    double newton3_linf = 0.0;
    double virial_pressure_GPa = 0.0;
    double virial_pressure_err = 0.0;
    double fd_grad_err = -1.0;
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

    std::cout << "=== NorthStar-Mat v2.0.0 MLIP, NVT Arrhenius & Drug-Discovery Benchmark ===\n";
    std::cout << "Mode: " << (smoke ? "SMOKE (Sanitizer)" : "FULL SILICON")
              << " | OpenMP threads: " << omp_threads << "\n\n";

    bool global_ok = true;

    // ------------------------------------------------------------------------
    // 1. v4 Many-Body EAM / Behler-Parrinello MLIP Benchmark (N = 512, 2048, 4096)
    // ------------------------------------------------------------------------
    std::cout << "=== v4 AVX2+FMA+OpenMP Many-Body EAM/MLIP Force & Virial Engine ===\n";
    std::cout << std::left
              << std::setw(8) << "N"
              << std::setw(14) << "Scalar (ms)"
              << std::setw(14) << "v4 AVX2 (ms)"
              << std::setw(12) << "Speedup"
              << std::setw(14) << "||dF||_inf"
              << std::setw(14) << "Virial err"
              << "Status\n";
    std::cout << std::string(84, '-') << "\n";

    const std::vector<std::size_t> mlip_sizes = smoke ? std::vector<std::size_t>{512}
                                                      : std::vector<std::size_t>{512, 2048, 4096};
    std::vector<MLIPBenchRow> mlip_rows;

    for (std::size_t N : mlip_sizes) {
        oracle_v2::MLIPParams mp{};
        const oracle::AtomSystem sys = build_mlip_system(N, mp);

        MLIPBenchRow row{};
        row.N = N;
        row.box_L_A = mp.box_L;

        // Time exact scalar O(N^2) MLIP reference
        const int s_reps = (N <= 512) ? 4 : 1;
        oracle_v2::MLIPResult ref;
        const auto ts0 = Clock::now();
        for (int r = 0; r < s_reps; ++r) {
            ref = oracle_v2::compute_mlip_reference(sys, mp);
        }
        const auto ts1 = Clock::now();
        row.scalar_ms = elapsed_ms(ts0, ts1) / static_cast<double>(s_reps);

        // Time v4 AVX2+FMA+OpenMP two-pass MLIP engine (Verlet neighbor-list reuse)
        v4::MLIPEngine eng(0.8);
        oracle_v2::MLIPResult out;
        // Warmup & build Verlet neighbor list
        eng.compute_forces(sys, mp, out);
        const int v_reps = (N <= 2048) ? 20 : 12;
        const auto tv0 = Clock::now();
        for (int r = 0; r < v_reps; ++r) {
            eng.compute_forces(sys, mp, out);
        }
        const auto tv1 = Clock::now();
        row.v4_avx2_ms = elapsed_ms(tv0, tv1) / static_cast<double>(v_reps);
        row.speedup_x = row.scalar_ms / std::max(1e-9, row.v4_avx2_ms);

        const auto rep = oracle_v2::verify_mlip(sys, mp, out);
        row.force_linf_err = rep.force_linf_err;
        row.energy_rel_err = rep.energy_rel_err;
        row.newton3_linf = rep.newton3_linf;
        row.virial_pressure_GPa = out.virial_pressure_GPa;
        row.virial_pressure_err = rep.virial_pressure_err;

        bool fd_ok = true;
        if (N == 512) {
            const auto fd = oracle_v2::verify_mlip_finite_difference(sys, mp, out, 1e-6, 1e-6, 6);
            row.fd_grad_err = fd.max_abs_err;
            fd_ok = fd.passed;
        }

        row.verified = rep.passed && fd_ok;
        if (!row.verified) {
            global_ok = false;
            std::cerr << "MLIP VERIFICATION FAILED for N=" << N << ": " << rep.message << "\n";
        }
        mlip_rows.push_back(row);

        std::cout << std::left
                  << std::setw(8) << row.N
                  << std::fixed << std::setprecision(3)
                  << std::setw(14) << row.scalar_ms
                  << std::setw(14) << row.v4_avx2_ms
                  << std::setprecision(1) << std::setw(12)
                  << (std::to_string(static_cast<int>(std::round(row.speedup_x))) + "x")
                  << std::scientific << std::setprecision(2)
                  << std::setw(14) << row.force_linf_err
                  << std::setw(14) << row.virial_pressure_err
                  << (row.verified ? "PASS" : "FAIL") << "\n";
    }

    if (!smoke && !mlip_rows.empty() && mlip_rows.back().speedup_x < 12.0) {
        global_ok = false;
        std::cerr << "MLIP SPEEDUP GATE FAILED: " << mlip_rows.back().speedup_x << "x < 12x\n";
    }

    // ------------------------------------------------------------------------
    // 2. v5 Langevin NVT Solid-State Li-Ion Arrhenius Diffusion (300K, 450K, 600K)
    // ------------------------------------------------------------------------
    std::cout << "\n=== v5 BAOAB Langevin NVT Solid-State Li-Ion Arrhenius Diffusion ===\n";
    const auto ta0 = Clock::now();
    const auto arr = smoke ? v5::run_arrhenius_sweep(250, 1600)
                           : v5::run_arrhenius_sweep(400, 2400);
    const auto ta1 = Clock::now();
    const double arr_ms = elapsed_ms(ta0, ta1);

    for (const auto& run : arr.runs) {
        std::cout << std::fixed << std::setprecision(1)
                  << "T_target = " << run.T_target_K << " K | T_avg = " << run.T_avg_K
                  << " K (err = " << std::setprecision(2) << (run.temp_rel_err * 100.0) << "%) | "
                  << std::scientific << std::setprecision(3)
                  << "D_Li = " << run.D_cm2_s << " cm^2/s | "
                  << std::fixed << std::setprecision(2)
                  << "sigma = " << run.sigma_mS_cm << " mS/cm\n";
    }
    std::cout << std::fixed << std::setprecision(4)
              << "Arrhenius Fit: Ea = " << arr.Ea_eV << " eV | D0 = "
              << std::scientific << std::setprecision(3) << arr.D0_cm2_s
              << " cm^2/s | R^2 = " << std::fixed << std::setprecision(4) << arr.r2
              << " | Runtime = " << std::setprecision(1) << arr_ms << " ms | Oracle: "
              << (arr.oracle_verified ? "PASS" : "FAIL") << "\n";

    if (!arr.oracle_verified) {
        global_ok = false;
        std::cerr << "NVT ARRHENIUS VERIFICATION FAILED: " << arr.report.message << "\n";
    }

    // ------------------------------------------------------------------------
    // 3. v6 AVX2+OpenMP Ligand-Pocket Docking & De Novo ADMET Pareto Optimizer
    // ------------------------------------------------------------------------
    std::cout << "\n=== v6 AVX2+OpenMP Ligand-Pocket Docking & De Novo ADMET Pareto ===\n";
    const std::size_t n_ligands = smoke ? 128 : 2048;
    const auto dock = v6::run_docking_admet_campaign(n_ligands);

    std::cout << std::fixed << std::setprecision(3)
              << "Candidates: " << dock.num_candidates << " vs " << dock.receptor_atoms << "-atom pocket\n"
              << "Scalar: " << dock.scalar_ms << " ms | AVX2+OMP: " << dock.avx2_omp_ms
              << " ms | Speedup: " << std::setprecision(2) << dock.speedup_x << "x"
              << " | Max |dDeltaG|: " << std::scientific << std::setprecision(2) << dock.max_deltaG_err_kcal
              << " kcal/mol\n"
              << std::fixed << std::setprecision(3)
              << "ADMET+Clash Feasible: " << dock.feasible_count
              << " | Pareto Frontier: " << dock.pareto_frontier.size() << " hits (Oracle: "
              << (dock.all_pareto_verified ? "PASS" : "FAIL") << ")\n";
    if (!dock.pareto_frontier.empty()) {
        std::cout << "Best Affinity Hit : Delta G = " << dock.best_affinity.score.delta_G_kcal
                  << " kcal/mol | QED = " << dock.best_affinity.qed
                  << " | MW = " << dock.best_affinity.admet.MW
                  << " | LogP = " << dock.best_affinity.admet.LogP
                  << " | Scaffold = " << dock.best_affinity.scaffold << "\n";
        std::cout << "Best QED Hit      : Delta G = " << dock.best_qed.score.delta_G_kcal
                  << " kcal/mol | QED = " << dock.best_qed.qed
                  << " | MW = " << dock.best_qed.admet.MW
                  << " | LogP = " << dock.best_qed.admet.LogP
                  << " | Scaffold = " << dock.best_qed.scaffold << "\n";
    }

    const bool dock_ok = dock.all_pareto_verified &&
                         (dock.max_deltaG_err_kcal < 1e-12) &&
                         (smoke || dock.speedup_x >= 8.0);
    if (!dock_ok) {
        global_ok = false;
        std::cerr << "DOCKING VERIFICATION FAILED! speedup=" << dock.speedup_x
                  << " max_err=" << dock.max_deltaG_err_kcal << "\n";
    }

    // Write verified JSON report in full mode
    if (!smoke) {
        std::ofstream ofs("results/mat_v2_results.json");
        ofs << std::setprecision(12);
        ofs << "{\n";
        ofs << "  \"project\": \"NorthStar-Mat\",\n";
        ofs << "  \"version\": \"2.0.0\",\n";
        ofs << "  \"measured_on_silicon\": true,\n";
        ofs << "  \"gpu_measured\": false,\n";
        ofs << "  \"hardware\": {\n";
        ofs << "    \"arch\": \"x86_64\",\n";
        ofs << "    \"isa\": \"AVX2+FMA\",\n";
        ofs << "    \"omp_threads\": " << omp_threads << "\n";
        ofs << "  },\n";
        ofs << "  \"all_gates_verified\": " << (global_ok ? "true" : "false") << ",\n";

        // MLIP benchmarks
        ofs << "  \"mlip_benchmarks\": [\n";
        for (std::size_t i = 0; i < mlip_rows.size(); ++i) {
            const auto& r = mlip_rows[i];
            ofs << "    {\n";
            ofs << "      \"N\": " << r.N << ",\n";
            ofs << "      \"box_L_A\": " << r.box_L_A << ",\n";
            ofs << "      \"scalar_ms\": " << r.scalar_ms << ",\n";
            ofs << "      \"v4_avx2_ms\": " << r.v4_avx2_ms << ",\n";
            ofs << "      \"speedup_x\": " << r.speedup_x << ",\n";
            ofs << "      \"force_linf_err\": " << r.force_linf_err << ",\n";
            ofs << "      \"energy_rel_err\": " << r.energy_rel_err << ",\n";
            ofs << "      \"newton3_linf\": " << r.newton3_linf << ",\n";
            ofs << "      \"virial_pressure_GPa\": " << r.virial_pressure_GPa << ",\n";
            ofs << "      \"virial_pressure_err\": " << r.virial_pressure_err << ",\n";
            ofs << "      \"fd_grad_err\": " << r.fd_grad_err << ",\n";
            ofs << "      \"verified\": " << (r.verified ? "true" : "false") << "\n";
            ofs << "    }" << (i + 1 < mlip_rows.size() ? "," : "") << "\n";
        }
        ofs << "  ],\n";

        // NVT Arrhenius
        ofs << "  \"nvt_arrhenius\": {\n";
        ofs << "    \"runtime_ms\": " << arr_ms << ",\n";
        ofs << "    \"Ea_eV\": " << arr.Ea_eV << ",\n";
        ofs << "    \"D0_cm2_s\": " << arr.D0_cm2_s << ",\n";
        ofs << "    \"r2\": " << arr.r2 << ",\n";
        ofs << "    \"max_temp_rel_err\": " << arr.max_temp_rel_err << ",\n";
        ofs << "    \"n_Li_per_A3\": " << arr.n_Li_per_A3 << ",\n";
        ofs << "    \"oracle_verified\": " << (arr.oracle_verified ? "true" : "false") << ",\n";
        ofs << "    \"temperatures\": [\n";
        for (std::size_t i = 0; i < arr.runs.size(); ++i) {
            const auto& t = arr.runs[i];
            ofs << "      {\n";
            ofs << "        \"T_target_K\": " << t.T_target_K << ",\n";
            ofs << "        \"T_avg_K\": " << t.T_avg_K << ",\n";
            ofs << "        \"T_std_K\": " << t.T_std_K << ",\n";
            ofs << "        \"temp_rel_err\": " << t.temp_rel_err << ",\n";
            ofs << "        \"D_cm2_s\": " << t.D_cm2_s << ",\n";
            ofs << "        \"sigma_mS_cm\": " << t.sigma_mS_cm << "\n";
            ofs << "      }" << (i + 1 < arr.runs.size() ? "," : "") << "\n";
        }
        ofs << "    ]\n";
        ofs << "  },\n";

        // Docking & ADMET
        ofs << "  \"docking_admet\": {\n";
        ofs << "    \"receptor_atoms\": " << dock.receptor_atoms << ",\n";
        ofs << "    \"num_candidates\": " << dock.num_candidates << ",\n";
        ofs << "    \"feasible_count\": " << dock.feasible_count << ",\n";
        ofs << "    \"scalar_ms\": " << dock.scalar_ms << ",\n";
        ofs << "    \"avx2_omp_ms\": " << dock.avx2_omp_ms << ",\n";
        ofs << "    \"speedup_x\": " << dock.speedup_x << ",\n";
        ofs << "    \"max_deltaG_err_kcal\": " << dock.max_deltaG_err_kcal << ",\n";
        ofs << "    \"all_pareto_verified\": " << (dock.all_pareto_verified ? "true" : "false") << ",\n";
        ofs << "    \"pareto_frontier\": [\n";
        for (std::size_t i = 0; i < dock.pareto_frontier.size(); ++i) {
            const auto& c = dock.pareto_frontier[i];
            ofs << "      {\"id\": " << c.id
                << ", \"scaffold\": \"" << c.scaffold << "\""
                << ", \"delta_G_kcal\": " << c.score.delta_G_kcal
                << ", \"qed\": " << c.qed
                << ", \"MW\": " << c.admet.MW
                << ", \"LogP\": " << c.admet.LogP
                << ", \"HBD\": " << c.admet.HBD
                << ", \"HBA\": " << c.admet.HBA
                << ", \"TPSA\": " << c.admet.TPSA
                << ", \"RotB\": " << c.admet.RotB
                << ", \"clashes\": " << c.score.clash_count
                << ", \"oracle_verified\": " << (c.oracle_verified ? "true" : "false")
                << "}" << (i + 1 < dock.pareto_frontier.size() ? "," : "") << "\n";
        }
        ofs << "    ],\n";
        ofs << "    \"sampled_cloud\": [\n";
        const std::size_t stride = std::max<std::size_t>(1, dock.all_candidates.size() / 400);
        bool first = true;
        for (std::size_t i = 0; i < dock.all_candidates.size(); i += stride) {
            const auto& c = dock.all_candidates[i];
            if (c.score.delta_G_kcal > 10.0) continue; // Skip extreme clashing poses from plot cloud
            if (!first) ofs << ",\n";
            first = false;
            ofs << "      {\"delta_G_kcal\": " << c.score.delta_G_kcal
                << ", \"qed\": " << c.qed
                << ", \"feasible\": " << (c.feasible ? "true" : "false") << "}";
        }
        ofs << "\n    ]\n";
        ofs << "  }\n";
        ofs << "}\n";
        ofs.close();
        std::cout << "\nWrote verified results to results/mat_v2_results.json\n";
    }

    return global_ok ? 0 : 1;
}
