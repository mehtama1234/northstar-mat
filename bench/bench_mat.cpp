#include "../oracle/md_oracle.hpp"
#include "../solvers/v0_scalar_allpairs.hpp"
#include "../solvers/v1_cell_list.hpp"
#include "../solvers/v2_avx2_omp_md.hpp"
#include "../solvers/v3_battery_electrolyte_opt.hpp"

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

oracle::AtomSystem build_ionic_benchmark_system(std::size_t N, oracle::ForceParams& p) {
    // Constant number density rho = 1 / 3.6^3 A^-3 (~0.02143 A^-3, typical solid-state ion density)
    const double spacing = 3.6;
    const int n_side = static_cast<int>(std::round(std::cbrt(static_cast<double>(N))));
    const std::size_t actual_N = static_cast<std::size_t>(n_side) * n_side * n_side;

    oracle::AtomSystem sys;
    sys.resize(actual_N);

    p.box_L = static_cast<double>(n_side) * spacing;
    p.rc = 6.5;
    p.lj_epsilon = 0.015;
    p.lj_sigma = 2.60;
    p.kappa = 0.45;
    p.eps_r = 4.0;

    std::mt19937_64 rng(1337 + actual_N);
    std::uniform_real_distribution<double> disp(-0.22, 0.22);
    std::normal_distribution<double> vel(0.0, 0.008);

    std::size_t idx = 0;
    double px = 0.0, py = 0.0, pz = 0.0, total_m = 0.0;
    for (int ix = 0; ix < n_side; ++ix) {
        for (int iy = 0; iy < n_side; ++iy) {
            for (int iz = 0; iz < n_side; ++iz) {
                double x = (static_cast<double>(ix) + 0.5) * spacing + disp(rng);
                double y = (static_cast<double>(iy) + 0.5) * spacing + disp(rng);
                double z = (static_cast<double>(iz) + 0.5) * spacing + disp(rng);
                x -= p.box_L * std::floor(x / p.box_L);
                y -= p.box_L * std::floor(y / p.box_L);
                z -= p.box_L * std::floor(z / p.box_L);
                sys.x[idx] = x;
                sys.y[idx] = y;
                sys.z[idx] = z;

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

    const double vcm_x = px / total_m;
    const double vcm_y = py / total_m;
    const double vcm_z = pz / total_m;
    for (std::size_t i = 0; i < actual_N; ++i) {
        sys.vx[i] -= vcm_x;
        sys.vy[i] -= vcm_y;
        sys.vz[i] -= vcm_z;
    }
    return sys;
}

struct ScaleBench {
    std::size_t N = 0;
    double box_L = 0.0;
    double v0_force_ms = 0.0;
    double v1_force_ms = 0.0;
    double v2_force_ms = 0.0;
    double v2_nve_ms_per_step = 0.0;
    double v1_nve_ms_per_step = 0.0;
    double speedup_force_v2_vs_v0 = 0.0;
    double speedup_nve_v2_vs_v0 = 0.0;
    double speedup_nve_v2_vs_v1 = 0.0;
    double v2_force_linf_err = 0.0;
    double v2_energy_rel_err = 0.0;
    double v2_newton3_linf = 0.0;
    double nve_rel_energy_drift = 0.0;
    double nve_momentum_linf = 0.0;
    int nve_steps = 0;
    int verlet_rebuilds = 0;
    bool all_verified = false;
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

    std::cout << "=== NorthStar-Mat v1.0.0 Atomistic Physics & Solid-State Battery Benchmark ===\n";
    std::cout << "Mode: " << (smoke ? "SMOKE (Sanitizer)" : "FULL SILICON")
              << " | OpenMP threads: " << omp_threads << "\n\n";

    // Sizes: 8^3=512, 13^3=2197 (~2048), 20^3=8000 (~8192) -> let's use exact 512, 2048, 8192!
    // Wait: to get exact 512, 2048, 8192 on a cubic lattice:
    // 512 = 8x8x8, 2048 = 4 * 8^3 (FCC 8x8x8 unit cells = 2048!), 8192 = 4 * 12^3? No, 16x16x16=4096, 20x20x20=8000,
    // or 16x16x8 = 2048 (orthorhombic? No, we use cubic box_L), or 4-atom FCC conventional cell:
    // 8^3 = 512; 8x8x8 FCC (4 atoms/cell) = 2048; 16x16x16 BCC (2 atoms/cell) = 8192!
    // Let's build exact N = 512, 2048, 8192 in a cubic box!
    auto build_exact_N = [](std::size_t target_N, oracle::ForceParams& p) -> oracle::AtomSystem {
        if (target_N == 512) {
            return build_ionic_benchmark_system(512, p);
        }
        // Cubic box with constant density rho = 1 / 3.6^3 A^-3
        const double rho = 1.0 / (3.6 * 3.6 * 3.6);
        const double L = std::cbrt(static_cast<double>(target_N) / rho);
        oracle::AtomSystem sys;
        sys.resize(target_N);

        p.box_L = L;
        p.rc = 6.5;
        p.lj_epsilon = 0.015;
        p.lj_sigma = 2.60;
        p.kappa = 0.45;
        p.eps_r = 4.0;

        // Place target_N atoms on a cubic grid (or BCC/FCC) with exact target_N count
        int nx = 0, ny = 0, nz = 0;
        int basis = 1;
        if (target_N == 2048) {
            // FCC: 4 atoms per cell, 8x8x8 cells = 2048 exact
            nx = ny = nz = 8;
            basis = 4;
        } else if (target_N == 8192) {
            // BCC: 2 atoms per cell, 16x16x16 cells = 8192 exact
            nx = ny = nz = 16;
            basis = 2;
        } else {
            nx = ny = nz = static_cast<int>(std::ceil(std::cbrt(static_cast<double>(target_N))));
            basis = 1;
        }

        const double ax = L / static_cast<double>(nx);
        const double ay = L / static_cast<double>(ny);
        const double az = L / static_cast<double>(nz);

        std::mt19937_64 rng(1337 + target_N);
        std::uniform_real_distribution<double> disp(-0.18, 0.18);
        std::normal_distribution<double> vel(0.0, 0.008);

        static constexpr double FCC_BASIS[4][3] = {
            {0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}
        };
        static constexpr double BCC_BASIS[2][3] = {
            {0.0, 0.0, 0.0}, {0.5, 0.5, 0.5}
        };

        std::size_t idx = 0;
        double px = 0.0, py = 0.0, pz = 0.0, total_m = 0.0;
        for (int ix = 0; ix < nx && idx < target_N; ++ix) {
            for (int iy = 0; iy < ny && idx < target_N; ++iy) {
                for (int iz = 0; iz < nz && idx < target_N; ++iz) {
                    for (int b = 0; b < basis && idx < target_N; ++b) {
                        const double bx = (basis == 4) ? FCC_BASIS[b][0]
                                        : (basis == 2) ? BCC_BASIS[b][0] : 0.0;
                        const double by = (basis == 4) ? FCC_BASIS[b][1]
                                        : (basis == 2) ? BCC_BASIS[b][1] : 0.0;
                        const double bz = (basis == 4) ? FCC_BASIS[b][2]
                                        : (basis == 2) ? BCC_BASIS[b][2] : 0.0;
                        double x = (static_cast<double>(ix) + bx + 0.25) * ax + disp(rng);
                        double y = (static_cast<double>(iy) + by + 0.25) * ay + disp(rng);
                        double z = (static_cast<double>(iz) + bz + 0.25) * az + disp(rng);
                        x -= L * std::floor(x / L);
                        y -= L * std::floor(y / L);
                        z -= L * std::floor(z / L);
                        sys.x[idx] = x;
                        sys.y[idx] = y;
                        sys.z[idx] = z;

                        const bool cation = ((ix + iy + iz + b) % 2 == 0);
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
        }
        const double vcm_x = px / total_m;
        const double vcm_y = py / total_m;
        const double vcm_z = pz / total_m;
        for (std::size_t i = 0; i < target_N; ++i) {
            sys.vx[i] -= vcm_x;
            sys.vy[i] -= vcm_y;
            sys.vz[i] -= vcm_z;
        }
        return sys;
    };

    const std::vector<std::size_t> sizes = smoke ? std::vector<std::size_t>{512}
                                                 : std::vector<std::size_t>{512, 2048, 8192};
    const int nve_steps = smoke ? 20 : 200;

    std::vector<ScaleBench> scale_results;
    bool global_ok = true;

    std::cout << std::left
              << std::setw(8) << "N"
              << std::setw(12) << "v0 (ms)"
              << std::setw(12) << "v1 (ms)"
              << std::setw(12) << "v2 (ms)"
              << std::setw(14) << "v2 NVE ms/st"
              << std::setw(12) << "Speedup"
              << std::setw(14) << "||dF||_inf"
              << std::setw(14) << "NVE dE/E"
              << "Status\n";
    std::cout << std::string(106, '-') << "\n";

    for (std::size_t N : sizes) {
        oracle::ForceParams p{};
        const oracle::AtomSystem sys0 = build_exact_N(N, p);

        ScaleBench sb{};
        sb.N = sys0.N;
        sb.box_L = p.box_L;
        sb.nve_steps = nve_steps;

        // Time v0 (scalar O(N^2))
        const int v0_reps = (N <= 512) ? 10 : (N <= 2048 ? 3 : 1);
        oracle::ForceResult f_v0;
        const auto t0_v0 = Clock::now();
        for (int r = 0; r < v0_reps; ++r) {
            f_v0 = v0::compute_forces(sys0, p);
        }
        const auto t1_v0 = Clock::now();
        sb.v0_force_ms = elapsed_ms(t0_v0, t1_v0) / static_cast<double>(v0_reps);

        // Time v1 (cell-list O(N))
        const int v1_reps = (N <= 2048) ? 10 : 5;
        oracle::ForceResult f_v1;
        const auto t0_v1 = Clock::now();
        for (int r = 0; r < v1_reps; ++r) {
            f_v1 = v1::compute_forces(sys0, p);
        }
        const auto t1_v1 = Clock::now();
        sb.v1_force_ms = elapsed_ms(t0_v1, t1_v1) / static_cast<double>(v1_reps);

        // Time v2 single-step (including neighbor list build) + steady-state NVE
        const int v2_reps = (N <= 2048) ? 10 : 5;
        oracle::ForceResult f_v2;
        const auto t0_v2 = Clock::now();
        for (int r = 0; r < v2_reps; ++r) {
            f_v2 = v2::compute_forces(sys0, p);
        }
        const auto t1_v2 = Clock::now();
        sb.v2_force_ms = elapsed_ms(t0_v2, t1_v2) / static_cast<double>(v2_reps);

        // Oracle verification of v1 and v2 forces
        const auto rep_v1 = oracle::verify_forces(sys0, p, f_v1);
        const auto rep_v2 = oracle::verify_forces(sys0, p, f_v2);
        sb.v2_force_linf_err = rep_v2.force_linf_err;
        sb.v2_energy_rel_err = rep_v2.energy_rel_err;
        sb.v2_newton3_linf = rep_v2.newton3_linf;

        // Time v1 NVE (20 steps for throughput comparison)
        {
            oracle::AtomSystem sys_v1 = sys0;
            const int v1_nve_steps = smoke ? 5 : 20;
            const auto tv1_0 = Clock::now();
            v1::run_nve(sys_v1, p, 0.25, v1_nve_steps);
            const auto tv1_1 = Clock::now();
            sb.v1_nve_ms_per_step = elapsed_ms(tv1_0, tv1_1) / static_cast<double>(v1_nve_steps);
        }

        // Time v2 NVE over full 200 steps (with Verlet list reuse) & verify NVE conservation
        oracle::AtomSystem sys_v2 = sys0;
        const auto tv2_0 = Clock::now();
        sb.verlet_rebuilds = v2::run_nve(sys_v2, p, 0.25, nve_steps, 1.0);
        const auto tv2_1 = Clock::now();
        sb.v2_nve_ms_per_step = elapsed_ms(tv2_0, tv2_1) / static_cast<double>(nve_steps);

        const auto nve_rep = oracle::verify_nve_conservation(sys0, sys_v2, p, 1e-4, 1e-11);
        sb.nve_rel_energy_drift = nve_rep.rel_energy_drift;
        sb.nve_momentum_linf = nve_rep.momentum_linf;

        sb.speedup_force_v2_vs_v0 = sb.v0_force_ms / std::max(1e-9, sb.v2_force_ms);
        sb.speedup_nve_v2_vs_v0 = sb.v0_force_ms / std::max(1e-9, sb.v2_nve_ms_per_step);
        sb.speedup_nve_v2_vs_v1 = sb.v1_nve_ms_per_step / std::max(1e-9, sb.v2_nve_ms_per_step);

        sb.all_verified = rep_v1.passed && rep_v2.passed && nve_rep.passed;
        if (!sb.all_verified) {
            global_ok = false;
            std::cerr << "VERIFICATION FAILED for N=" << N
                      << " | v1: " << rep_v1.message
                      << " | v2: " << rep_v2.message
                      << " | nve: " << nve_rep.message << "\n";
        }

        scale_results.push_back(sb);

        std::cout << std::left
                  << std::setw(8) << sb.N
                  << std::fixed << std::setprecision(3)
                  << std::setw(12) << sb.v0_force_ms
                  << std::setw(12) << sb.v1_force_ms
                  << std::setw(12) << sb.v2_force_ms
                  << std::setw(14) << sb.v2_nve_ms_per_step
                  << std::setprecision(1) << std::setw(12) << (std::to_string(static_cast<int>(std::round(sb.speedup_nve_v2_vs_v0))) + "x")
                  << std::scientific << std::setprecision(2)
                  << std::setw(14) << sb.v2_force_linf_err
                  << std::setw(14) << sb.nve_rel_energy_drift
                  << (sb.all_verified ? "PASS" : "FAIL") << "\n";
    }

    // Solid-State Battery Electrolyte Diffusion & Pareto Optimization (v3)
    std::cout << "\n=== v3 Solid-State Li-Ion Electrolyte Pareto Discovery ===\n";
    const auto tb_0 = Clock::now();
    const auto pareto = smoke ? v3::optimize_electrolyte_pareto(8, 2, 120)
                              : v3::optimize_electrolyte_pareto(28, 7, 440);
    const auto tb_1 = Clock::now();
    const double battery_opt_ms = elapsed_ms(tb_0, tb_1);

    const bool battery_ok = pareto.baseline.oracle_verified &&
                            !pareto.pareto_front.empty() &&
                            pareto.best_conductivity.oracle_verified &&
                            (pareto.conductivity_gain_x > 1.5);
    if (!battery_ok) {
        global_ok = false;
        std::cerr << "BATTERY OPTIMIZATION VERIFICATION FAILED!\n";
    }

    std::cout << std::fixed << std::setprecision(3);
    std::cout << "Evaluations: " << pareto.total_evaluations
              << " | Feasible (Oracle Verified): " << pareto.feasible_count
              << " | Pareto Frontier Points: " << pareto.pareto_front.size()
              << " | Runtime: " << battery_opt_ms << " ms\n";
    std::cout << "Baseline Garnet    : sigma = " << pareto.baseline.sigma_mS_cm
              << " mS/cm | V_win = " << pareto.baseline.voltage_window_V
              << " V | G = " << pareto.baseline.shear_modulus_GPa
              << " GPa | D_Li(300K) = " << std::scientific << std::setprecision(2)
              << pareto.baseline.D_Li_300K_cm2_s << " cm^2/s\n";
    std::cout << std::fixed << std::setprecision(3);
    std::cout << "Best Conductivity  : sigma = " << pareto.best_conductivity.sigma_mS_cm
              << " mS/cm | V_win = " << pareto.best_conductivity.voltage_window_V
              << " V | G = " << pareto.best_conductivity.shear_modulus_GPa
              << " GPa | Gain = " << std::setprecision(2) << pareto.conductivity_gain_x << "x\n";
    std::cout << std::fixed << std::setprecision(3);
    std::cout << "Best Voltage Window: sigma = " << pareto.best_voltage.sigma_mS_cm
              << " mS/cm | V_win = " << pareto.best_voltage.voltage_window_V
              << " V | G = " << pareto.best_voltage.shear_modulus_GPa << " GPa\n";

    // Write verified JSON report in full mode
    if (!smoke) {
        std::ofstream ofs("results/mat_v1_results.json");
        ofs << std::setprecision(12);
        ofs << "{\n";
        ofs << "  \"project\": \"NorthStar-Mat\",\n";
        ofs << "  \"version\": \"1.0.0\",\n";
        ofs << "  \"measured_on_silicon\": true,\n";
        ofs << "  \"gpu_measured\": false,\n";
        ofs << "  \"hardware\": {\n";
        ofs << "    \"arch\": \"x86_64\",\n";
        ofs << "    \"isa\": \"AVX2+FMA\",\n";
        ofs << "    \"omp_threads\": " << omp_threads << "\n";
        ofs << "  },\n";
        ofs << "  \"all_gates_verified\": " << (global_ok ? "true" : "false") << ",\n";
        ofs << "  \"md_benchmarks\": [\n";
        for (std::size_t i = 0; i < scale_results.size(); ++i) {
            const auto& sb = scale_results[i];
            ofs << "    {\n";
            ofs << "      \"N\": " << sb.N << ",\n";
            ofs << "      \"box_L_A\": " << sb.box_L << ",\n";
            ofs << "      \"v0_force_ms\": " << sb.v0_force_ms << ",\n";
            ofs << "      \"v1_force_ms\": " << sb.v1_force_ms << ",\n";
            ofs << "      \"v2_force_ms\": " << sb.v2_force_ms << ",\n";
            ofs << "      \"v1_nve_ms_per_step\": " << sb.v1_nve_ms_per_step << ",\n";
            ofs << "      \"v2_nve_ms_per_step\": " << sb.v2_nve_ms_per_step << ",\n";
            ofs << "      \"speedup_force_v2_vs_v0\": " << sb.speedup_force_v2_vs_v0 << ",\n";
            ofs << "      \"speedup_nve_v2_vs_v0\": " << sb.speedup_nve_v2_vs_v0 << ",\n";
            ofs << "      \"speedup_nve_v2_vs_v1\": " << sb.speedup_nve_v2_vs_v1 << ",\n";
            ofs << "      \"v2_force_linf_err\": " << sb.v2_force_linf_err << ",\n";
            ofs << "      \"v2_energy_rel_err\": " << sb.v2_energy_rel_err << ",\n";
            ofs << "      \"v2_newton3_linf\": " << sb.v2_newton3_linf << ",\n";
            ofs << "      \"nve_steps\": " << sb.nve_steps << ",\n";
            ofs << "      \"verlet_rebuilds\": " << sb.verlet_rebuilds << ",\n";
            ofs << "      \"nve_rel_energy_drift\": " << sb.nve_rel_energy_drift << ",\n";
            ofs << "      \"nve_momentum_linf\": " << sb.nve_momentum_linf << ",\n";
            ofs << "      \"verified\": " << (sb.all_verified ? "true" : "false") << "\n";
            ofs << "    }" << (i + 1 < scale_results.size() ? "," : "") << "\n";
        }
        ofs << "  ],\n";
        ofs << "  \"battery_optimization\": {\n";
        ofs << "    \"runtime_ms\": " << battery_opt_ms << ",\n";
        ofs << "    \"total_evaluations\": " << pareto.total_evaluations << ",\n";
        ofs << "    \"feasible_count\": " << pareto.feasible_count << ",\n";
        ofs << "    \"conductivity_gain_x\": " << pareto.conductivity_gain_x << ",\n";
        ofs << "    \"constraints\": {\n";
        ofs << "      \"min_voltage_window_V\": " << oracle::MIN_VOLTAGE_WINDOW_V << ",\n";
        ofs << "      \"min_shear_modulus_GPa\": " << oracle::MONROE_NEWMAN_G_MIN_GPA << "\n";
        ofs << "    },\n";

        auto write_eval = [&](const std::string& key, const v3::ElectrolyteEval& e, bool include_msd, bool comma) {
            ofs << "    \"" << key << "\": {\n";
            ofs << "      \"family\": \"" << e.design.family << "\",\n";
            ofs << "      \"a_lattice_A\": " << e.design.a_lattice << ",\n";
            ofs << "      \"kappa_invA\": " << e.design.kappa << ",\n";
            ofs << "      \"x_vac\": " << e.design.x_vac << ",\n";
            ofs << "      \"k_lat_eV_A2\": " << e.design.k_lat << ",\n";
            ofs << "      \"sigma_mS_cm\": " << e.sigma_mS_cm << ",\n";
            ofs << "      \"voltage_window_V\": " << e.voltage_window_V << ",\n";
            ofs << "      \"shear_modulus_GPa\": " << e.shear_modulus_GPa << ",\n";
            ofs << "      \"D_Li_300K_cm2_s\": " << e.D_Li_300K_cm2_s << ",\n";
            ofs << "      \"D_md_800K_cm2_s\": " << e.D_md_cm2_s << ",\n";
            ofs << "      \"activation_eV\": " << e.activation_eV << ",\n";
            ofs << "      \"n_Li_per_A3\": " << e.n_Li_per_A3 << ",\n";
            ofs << "      \"oracle_verified\": " << (e.oracle_verified ? "true" : "false");
            if (include_msd) {
                ofs << ",\n      \"msd_time_ps\": [";
                for (std::size_t k = 0; k < e.msd_time_ps.size(); ++k) {
                    ofs << e.msd_time_ps[k] << (k + 1 < e.msd_time_ps.size() ? ", " : "");
                }
                ofs << "],\n      \"msd_A2\": [";
                for (std::size_t k = 0; k < e.msd_A2.size(); ++k) {
                    ofs << e.msd_A2[k] << (k + 1 < e.msd_A2.size() ? ", " : "");
                }
                ofs << "]\n";
            } else {
                ofs << "\n";
            }
            ofs << "    }" << (comma ? "," : "") << "\n";
        };

        write_eval("baseline", pareto.baseline, true, true);
        write_eval("best_conductivity", pareto.best_conductivity, true, true);
        write_eval("best_voltage", pareto.best_voltage, false, true);

        ofs << "    \"pareto_frontier\": [\n";
        for (std::size_t i = 0; i < pareto.pareto_front.size(); ++i) {
            const auto& e = pareto.pareto_front[i];
            ofs << "      {\"family\": \"" << e.design.family
                << "\", \"sigma_mS_cm\": " << e.sigma_mS_cm
                << ", \"voltage_window_V\": " << e.voltage_window_V
                << ", \"shear_modulus_GPa\": " << e.shear_modulus_GPa
                << ", \"a_lattice_A\": " << e.design.a_lattice
                << ", \"kappa_invA\": " << e.design.kappa
                << ", \"x_vac\": " << e.design.x_vac
                << ", \"k_lat_eV_A2\": " << e.design.k_lat
                << ", \"oracle_verified\": " << (e.oracle_verified ? "true" : "false")
                << "}" << (i + 1 < pareto.pareto_front.size() ? "," : "") << "\n";
        }
        ofs << "    ],\n";

        ofs << "    \"sampled_cloud\": [\n";
        for (std::size_t i = 0; i < pareto.all_evaluated.size(); ++i) {
            const auto& e = pareto.all_evaluated[i];
            ofs << "      {\"sigma_mS_cm\": " << e.sigma_mS_cm
                << ", \"voltage_window_V\": " << e.voltage_window_V
                << ", \"shear_modulus_GPa\": " << e.shear_modulus_GPa
                << ", \"feasible\": " << (e.oracle_verified ? "true" : "false")
                << "}" << (i + 1 < pareto.all_evaluated.size() ? "," : "") << "\n";
        }
        ofs << "    ]\n";
        ofs << "  }\n";
        ofs << "}\n";
        ofs.close();
        std::cout << "\nWrote verified results to results/mat_v1_results.json\n";
    }

    return global_ok ? 0 : 1;
}
