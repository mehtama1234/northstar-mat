#include "../oracle/mat_v5_oracle.hpp"
#include "../solvers/v13_cahn_hilliard.hpp"
#include "../solvers/v14_kmc_growth.hpp"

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

struct CHBenchRow {
    std::size_t N = 0;
    int n_steps = 0;
    double dt = 0.0;
    double scalar_ms = 0.0;
    double avx2_omp_ms = 0.0;
    double speedup_x = 0.0;
    double initial_free_energy = 0.0;
    double final_free_energy = 0.0;
    double max_mass_err = 0.0;
    double max_energy_increase = 0.0;
    double mu_linf_err = 0.0;
    double scalar_vs_avx2_linf = 0.0;
    double initial_variance = 0.0;
    double final_variance = 0.0;
    std::vector<double> energy_trace;
    bool verified = false;
};

struct KMCBenchRow {
    double temperature_K = 0.0;
    std::size_t L = 0;
    std::size_t num_events = 0;
    std::size_t initial_atoms = 0;
    std::size_t final_atoms = 0;
    double runtime_ms = 0.0;
    double total_time_s = 0.0;
    double oracle_total_rate = 0.0;
    double total_rate_rel_err = 0.0;
    double initial_roughness = 0.0;
    double final_roughness = 0.0;
    double roughness_reduction_pct = 0.0;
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

    std::cout << "=== NorthStar-Mat v5.0.0 Cahn-Hilliard Phase-Field & BKL KMC Benchmark ===\n";
    std::cout << "Mode: " << (smoke ? "SMOKE (Sanitizer)" : "FULL SILICON")
              << " | OpenMP threads: " << omp_threads << "\n\n";

    bool global_ok = true;

    // ------------------------------------------------------------------------
    // 1. v13 AVX2+FMA+OpenMP 2D Cahn-Hilliard Spinodal Decomposition (64x64, 128x128)
    // ------------------------------------------------------------------------
    std::cout << "=== v13 AVX2+FMA+OpenMP 2D Cahn-Hilliard Phase-Field (200 steps) ===\n";
    std::cout << std::left
              << std::setw(10) << "Grid"
              << std::setw(11) << "Scalar"
              << std::setw(12) << "AVX2+OMP"
              << std::setw(10) << "Speedup"
              << std::setw(18) << "Free Energy"
              << std::setw(12) << "Mass Err"
              << std::setw(12) << "||dmu||"
              << "Oracle\n";
    std::cout << std::string(94, '-') << "\n";

    const std::vector<std::size_t> grids = smoke ? std::vector<std::size_t>{32}
                                                 : std::vector<std::size_t>{64, 128};
    const int n_steps = smoke ? 150 : 200;
    const int snap_stride = smoke ? 30 : 20;

    std::vector<CHBenchRow> ch_rows;
    bool all_ch_ok = true;

    for (std::size_t N : grids) {
        oracle_v5::CahnHilliardParams p{};
        p.N = N;
        p.dx = 1.0;
        p.eps = 1.0;
        p.mobility = 1.0;
        p.dt = 0.08; // 8 stable substeps of 0.01 per macro-step -> T = 16.0 over 200 steps

        const std::vector<double> c0 = v13::build_electrode_initial_field(N, 0.0, 0.05, 51301ULL + N);

        // Warmup AVX2+OMP
        (void)v13::solve_cahn_hilliard_avx2_omp(p, c0, 4, 4);

        const auto ts0 = Clock::now();
        const auto traj_scalar = v13::solve_cahn_hilliard_scalar(p, c0, n_steps, snap_stride);
        const auto ts1 = Clock::now();
        const double scalar_ms = elapsed_ms(ts0, ts1);

        const auto tv0 = Clock::now();
        const auto traj_avx2 = v13::solve_cahn_hilliard_avx2_omp(p, c0, n_steps, snap_stride);
        const auto tv1 = Clock::now();
        const double avx2_ms = elapsed_ms(tv0, tv1);

        const double speedup_x = scalar_ms / std::max(1e-9, avx2_ms);

        // Compare scalar vs AVX2 final concentration field
        double max_diff = 0.0;
        const auto& cf_s = traj_scalar.snapshots.back();
        const auto& cf_v = traj_avx2.snapshots.back();
        for (std::size_t i = 0; i < cf_s.size(); ++i) {
            max_diff = std::max(max_diff, std::abs(cf_s[i] - cf_v[i]));
        }

        const auto rep = oracle_v5::verify_cahn_hilliard(p, traj_avx2);

        CHBenchRow row{};
        row.N = N;
        row.n_steps = n_steps;
        row.dt = p.dt;
        row.scalar_ms = scalar_ms;
        row.avx2_omp_ms = avx2_ms;
        row.speedup_x = speedup_x;
        row.initial_free_energy = rep.initial_free_energy;
        row.final_free_energy = rep.final_free_energy;
        row.max_mass_err = rep.max_mass_err;
        row.max_energy_increase = rep.max_energy_increase;
        row.mu_linf_err = rep.mu_linf_err;
        row.scalar_vs_avx2_linf = max_diff;
        row.initial_variance = rep.initial_variance;
        row.final_variance = rep.final_variance;
        for (const auto& snap : traj_avx2.snapshots) {
            row.energy_trace.push_back(oracle_v5::compute_ch_free_energy(p, snap));
        }

        const bool speed_ok = smoke || (N < 128) || (row.speedup_x >= 3.0);
        row.verified = rep.passed && (row.max_mass_err < 1e-12) &&
                       (row.scalar_vs_avx2_linf < 1e-11) && speed_ok;

        if (!row.verified) {
            all_ch_ok = false;
            global_ok = false;
            std::cerr << "CAHN-HILLIARD VERIFICATION FAILED for " << N << "x" << N << ": "
                      << rep.message << " (speedup=" << row.speedup_x << "x, diff=" << max_diff << ")\n";
        }
        ch_rows.push_back(row);

        std::ostringstream f_str;
        f_str << std::fixed << std::setprecision(1) << row.initial_free_energy << "->" << row.final_free_energy;
        std::cout << std::left
                  << std::setw(10) << (std::to_string(N) + "x" + std::to_string(N))
                  << std::fixed << std::setprecision(2) << std::setw(11) << (std::to_string(row.scalar_ms).substr(0, 6) + " ms")
                  << std::setw(12) << (std::to_string(row.avx2_omp_ms).substr(0, 5) + " ms")
                  << std::setw(10) << (std::to_string(row.speedup_x).substr(0, 5) + "x")
                  << std::setw(18) << f_str.str()
                  << std::scientific << std::setprecision(2)
                  << std::setw(12) << row.max_mass_err
                  << std::setw(12) << row.mu_linf_err
                  << (row.verified ? "PASS" : "FAIL") << "\n";
    }

    // ------------------------------------------------------------------------
    // 2. v14 Rejection-Free BKL KMC Surface Diffusion & Thermal Annealing (350 K vs 550 K)
    // ------------------------------------------------------------------------
    std::cout << "\n=== v14 BKL Kinetic Monte Carlo Surface Diffusion & Thermal Annealing ===\n";
    std::cout << std::left
              << std::setw(10) << "Temp (K)"
              << std::setw(10) << "Events"
              << std::setw(12) << "t_KMC (s)"
              << std::setw(18) << "Roughness"
              << std::setw(12) << "Smooth %"
              << std::setw(12) << "|dR|/R"
              << std::setw(10) << "Atoms"
              << "Oracle\n";
    std::cout << std::string(92, '-') << "\n";

    const std::size_t kmc_L = 32;
    const std::size_t kmc_events = smoke ? 5000 : 50000;
    const std::vector<std::uint8_t> init_surface = v14::build_rough_surface(kmc_L, 0.25, 51401ULL);
    const std::vector<double> temps = {350.0, 550.0};

    std::vector<KMCBenchRow> kmc_rows;
    bool all_kmc_ok = true;

    for (std::size_t ti = 0; ti < temps.size(); ++ti) {
        oracle_v5::KMCParams kp{};
        kp.L = kmc_L;
        kp.temperature_K = temps[ti];
        kp.nu0_hz = 1.0e13;
        kp.E_diff_eV = 0.45;
        kp.E_bond_eV = 0.18;

        const auto tk0 = Clock::now();
        const auto kres = v14::run_bkl_kmc(kp, init_surface, kmc_events, 51409ULL + 101ULL * ti);
        const auto tk1 = Clock::now();
        const double runtime_ms = elapsed_ms(tk0, tk1);

        const auto krep = oracle_v5::verify_kmc(kp, kres);

        KMCBenchRow row{};
        row.temperature_K = kp.temperature_K;
        row.L = kp.L;
        row.num_events = kres.num_events;
        row.initial_atoms = krep.initial_atoms;
        row.final_atoms = krep.final_atoms;
        row.runtime_ms = runtime_ms;
        row.total_time_s = kres.total_time_s;
        row.oracle_total_rate = krep.oracle_total_rate;
        row.total_rate_rel_err = krep.total_rate_rel_err;
        row.initial_roughness = krep.oracle_initial_roughness;
        row.final_roughness = krep.oracle_final_roughness;
        row.roughness_reduction_pct =
            100.0 * (row.initial_roughness - row.final_roughness) / std::max(1e-12, row.initial_roughness);
        row.verified = krep.passed && (row.final_roughness < row.initial_roughness);

        if (!row.verified) {
            all_kmc_ok = false;
            global_ok = false;
            std::cerr << "KMC VERIFICATION FAILED at T=" << kp.temperature_K << " K: "
                      << krep.message << " (roughness " << row.initial_roughness
                      << " -> " << row.final_roughness << ")\n";
        }
        kmc_rows.push_back(row);

        std::ostringstream r_str;
        r_str << std::fixed << std::setprecision(3) << row.initial_roughness << "->" << row.final_roughness;
        std::cout << std::left
                  << std::fixed << std::setprecision(1) << std::setw(10) << row.temperature_K
                  << std::setw(10) << row.num_events
                  << std::scientific << std::setprecision(2) << std::setw(12) << row.total_time_s
                  << std::setw(18) << r_str.str()
                  << std::fixed << std::setprecision(1) << std::setw(12) << (std::to_string(row.roughness_reduction_pct).substr(0, 4) + "%")
                  << std::scientific << std::setprecision(2) << std::setw(12) << row.total_rate_rel_err
                  << std::setw(10) << (std::to_string(row.initial_atoms) + "/" + std::to_string(row.final_atoms))
                  << (row.verified ? "PASS" : "FAIL") << "\n";
    }

    if (!smoke) {
        std::ofstream ofs("results/mat_v5_results.json");
        ofs << std::setprecision(12);
        ofs << "{\n";
        ofs << "  \"project\": \"NorthStar-Mat\",\n";
        ofs << "  \"version\": \"5.0.0\",\n";
        ofs << "  \"measured_on_silicon\": true,\n";
        ofs << "  \"gpu_measured\": false,\n";
        ofs << "  \"hardware\": {\n";
        ofs << "    \"arch\": \"x86_64\",\n";
        ofs << "    \"isa\": \"AVX2+FMA\",\n";
        ofs << "    \"omp_threads\": " << omp_threads << "\n";
        ofs << "  },\n";
        ofs << "  \"all_gates_verified\": " << (global_ok ? "true" : "false") << ",\n";

        // v13 Cahn-Hilliard
        ofs << "  \"cahn_hilliard\": {\n";
        ofs << "    \"all_verified\": " << (all_ch_ok ? "true" : "false") << ",\n";
        ofs << "    \"grids\": [\n";
        for (std::size_t i = 0; i < ch_rows.size(); ++i) {
            const auto& r = ch_rows[i];
            ofs << "      {\n";
            ofs << "        \"N\": " << r.N << ",\n";
            ofs << "        \"n_steps\": " << r.n_steps << ",\n";
            ofs << "        \"dt\": " << r.dt << ",\n";
            ofs << "        \"scalar_ms\": " << r.scalar_ms << ",\n";
            ofs << "        \"avx2_omp_ms\": " << r.avx2_omp_ms << ",\n";
            ofs << "        \"speedup_x\": " << r.speedup_x << ",\n";
            ofs << "        \"initial_free_energy\": " << r.initial_free_energy << ",\n";
            ofs << "        \"final_free_energy\": " << r.final_free_energy << ",\n";
            ofs << "        \"max_mass_err\": " << r.max_mass_err << ",\n";
            ofs << "        \"max_energy_increase\": " << r.max_energy_increase << ",\n";
            ofs << "        \"mu_linf_err\": " << r.mu_linf_err << ",\n";
            ofs << "        \"scalar_vs_avx2_linf\": " << r.scalar_vs_avx2_linf << ",\n";
            ofs << "        \"initial_variance\": " << r.initial_variance << ",\n";
            ofs << "        \"final_variance\": " << r.final_variance << ",\n";
            ofs << "        \"energy_trace\": [";
            for (std::size_t k = 0; k < r.energy_trace.size(); ++k) {
                ofs << r.energy_trace[k] << (k + 1 < r.energy_trace.size() ? ", " : "");
            }
            ofs << "],\n";
            ofs << "        \"oracle_verified\": " << (r.verified ? "true" : "false") << "\n";
            ofs << "      }" << (i + 1 < ch_rows.size() ? "," : "") << "\n";
        }
        ofs << "    ]\n";
        ofs << "  },\n";

        // v14 BKL KMC
        ofs << "  \"kmc_surface_diffusion\": {\n";
        ofs << "    \"all_verified\": " << (all_kmc_ok ? "true" : "false") << ",\n";
        ofs << "    \"runs\": [\n";
        for (std::size_t i = 0; i < kmc_rows.size(); ++i) {
            const auto& r = kmc_rows[i];
            ofs << "      {\n";
            ofs << "        \"temperature_K\": " << r.temperature_K << ",\n";
            ofs << "        \"L\": " << r.L << ",\n";
            ofs << "        \"num_events\": " << r.num_events << ",\n";
            ofs << "        \"initial_atoms\": " << r.initial_atoms << ",\n";
            ofs << "        \"final_atoms\": " << r.final_atoms << ",\n";
            ofs << "        \"runtime_ms\": " << r.runtime_ms << ",\n";
            ofs << "        \"total_time_s\": " << r.total_time_s << ",\n";
            ofs << "        \"oracle_total_rate\": " << r.oracle_total_rate << ",\n";
            ofs << "        \"total_rate_rel_err\": " << r.total_rate_rel_err << ",\n";
            ofs << "        \"initial_roughness\": " << r.initial_roughness << ",\n";
            ofs << "        \"final_roughness\": " << r.final_roughness << ",\n";
            ofs << "        \"roughness_reduction_pct\": " << r.roughness_reduction_pct << ",\n";
            ofs << "        \"oracle_verified\": " << (r.verified ? "true" : "false") << "\n";
            ofs << "      }" << (i + 1 < kmc_rows.size() ? "," : "") << "\n";
        }
        ofs << "    ]\n";
        ofs << "  }\n";
        ofs << "}\n";
        ofs.close();
        std::cout << "\nWrote verified results to results/mat_v5_results.json\n";
    }

    return global_ok ? 0 : 1;
}
