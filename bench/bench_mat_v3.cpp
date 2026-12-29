#include "../oracle/mat_v3_oracle.hpp"
#include "../solvers/v7_avx2_ewald.hpp"
#include "../solvers/v8_crystal_elastic_tensor.hpp"
#include "../solvers/v9_retrosynthesis_planner.hpp"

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

struct EwaldBenchRow {
    std::size_t N = 0;
    double box_L_A = 0.0;
    double alpha = 0.0;
    int k_max = 0;
    double scalar_ms = 0.0;
    double v7_avx2_ms = 0.0;
    double speedup_x = 0.0;
    double force_linf_err = 0.0;
    double energy_rel_err = 0.0;
    double newton3_linf = 0.0;
    double potential_energy_eV = 0.0;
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

    std::cout << "=== NorthStar-Mat v3.0.0 Ewald, Elastic-Tensor & Retrosynthesis Benchmark ===\n";
    std::cout << "Mode: " << (smoke ? "SMOKE (Sanitizer)" : "FULL SILICON")
              << " | OpenMP threads: " << omp_threads << "\n\n";

    bool global_ok = true;

    // ------------------------------------------------------------------------
    // 1. v7 AVX2+FMA+OpenMP 3D Ewald Electrostatics & NaCl Madelung Constant
    // ------------------------------------------------------------------------
    std::cout << "=== v7 AVX2+FMA+OpenMP 3D Smooth Ewald Electrostatics ===\n";

    // 1A. Exact NaCl Rock-Salt Madelung Constant Verification (2x2x2 = 64 ions)
    const double nacl_a = 5.64;
    const oracle::AtomSystem nacl_64 = v7::build_nacl_rocksalt_lattice(2, nacl_a, false);
    oracle_v3::EwaldParams ep_mad{};
    ep_mad.box_L = 2.0 * nacl_a;
    ep_mad.r_cut = 5.4;
    ep_mad.alpha = 4.6 / ep_mad.r_cut;
    ep_mad.k_max = 14;
    ep_mad.eps_r = 1.0;

    v7::AVX2EwaldEngine ewald_eng;
    oracle_v3::EwaldResult mad_res;
    ewald_eng.compute_ewald(nacl_64, ep_mad, mad_res);
    const double madelung_computed =
        -2.0 * (0.5 * nacl_a) * mad_res.potential_energy / (oracle::K_COULOMB_EV_A * static_cast<double>(nacl_64.N));
    const auto mad_ver = oracle_v3::verify_madelung_nacl(
        madelung_computed, mad_res.potential_energy, nacl_64.N, nacl_a, 1.0, 1e-8);
    const auto mad_ewald_ver = oracle_v3::verify_ewald(nacl_64, ep_mad, mad_res);

    std::cout << std::fixed << std::setprecision(12)
              << "NaCl Rock-Salt Madelung Constant: computed = " << madelung_computed
              << " | exact = " << oracle_v3::MADELUNG_NACL_EXACT
              << " | abs_err = " << std::scientific << std::setprecision(2) << mad_ver.abs_err
              << " | Oracle: " << ((mad_ver.passed && mad_ewald_ver.passed) ? "PASS" : "FAIL") << "\n\n";
    if (!mad_ver.passed || !mad_ewald_ver.passed) {
        global_ok = false;
        std::cerr << "MADELUNG VERIFICATION FAILED: " << mad_ver.message << " / " << mad_ewald_ver.message << "\n";
    }

    // 1B. N = 512 and N = 2,048 Ionic Lattice Speedup & Force/Energy Accuracy
    std::cout << std::left
              << std::setw(8) << "N"
              << std::setw(14) << "Scalar (ms)"
              << std::setw(14) << "v7 AVX2 (ms)"
              << std::setw(12) << "Speedup"
              << std::setw(14) << "||dF||_inf"
              << std::setw(14) << "|dU|/|U|"
              << "Status\n";
    std::cout << std::string(84, '-') << "\n";

    const std::vector<std::size_t> ewald_sizes = smoke ? std::vector<std::size_t>{512}
                                                       : std::vector<std::size_t>{512, 2048};
    std::vector<EwaldBenchRow> ewald_rows;

    for (std::size_t N : ewald_sizes) {
        oracle_v3::EwaldParams ep{};
        const oracle::AtomSystem sys = v7::build_ionic_benchmark_lattice(N, ep);

        EwaldBenchRow row{};
        row.N = N;
        row.box_L_A = ep.box_L;
        row.alpha = ep.alpha;
        row.k_max = ep.k_max;

        // Time exact scalar reference
        const int s_reps = (N <= 512) ? 2 : 1;
        oracle_v3::EwaldResult ref;
        const auto ts0 = Clock::now();
        for (int r = 0; r < s_reps; ++r) {
            ref = oracle_v3::compute_ewald_reference(sys, ep);
        }
        const auto ts1 = Clock::now();
        row.scalar_ms = elapsed_ms(ts0, ts1) / static_cast<double>(s_reps);

        // Time v7 AVX2+FMA+OpenMP Ewald engine
        oracle_v3::EwaldResult out;
        ewald_eng.compute_ewald(sys, ep, out); // warmup
        const int v_reps = smoke ? 1 : ((N <= 512) ? 10 : 5);
        const auto tv0 = Clock::now();
        for (int r = 0; r < v_reps; ++r) {
            ewald_eng.compute_ewald(sys, ep, out);
        }
        const auto tv1 = Clock::now();
        row.v7_avx2_ms = elapsed_ms(tv0, tv1) / static_cast<double>(v_reps);
        row.speedup_x = row.scalar_ms / std::max(1e-9, row.v7_avx2_ms);

        const auto rep = oracle_v3::verify_ewald(sys, ep, out);
        row.force_linf_err = rep.force_linf_err;
        row.energy_rel_err = rep.energy_rel_err;
        row.newton3_linf = rep.newton3_linf;
        row.potential_energy_eV = out.potential_energy;
        row.verified = rep.passed;

        if (!row.verified) {
            global_ok = false;
            std::cerr << "EWALD VERIFICATION FAILED for N=" << N << ": " << rep.message << "\n";
        }
        ewald_rows.push_back(row);

        std::cout << std::left
                  << std::setw(8) << row.N
                  << std::fixed << std::setprecision(3)
                  << std::setw(14) << row.scalar_ms
                  << std::setw(14) << row.v7_avx2_ms
                  << std::setprecision(1) << std::setw(12)
                  << (std::to_string(static_cast<int>(std::round(row.speedup_x))) + "x")
                  << std::scientific << std::setprecision(2)
                  << std::setw(14) << row.force_linf_err
                  << std::setw(14) << row.energy_rel_err
                  << (row.verified ? "PASS" : "FAIL") << "\n";
    }

    if (!smoke && !ewald_rows.empty() && ewald_rows.back().speedup_x < 4.0) {
        global_ok = false;
        std::cerr << "EWALD SPEEDUP GATE FAILED: " << ewald_rows.back().speedup_x << "x < 4x\n";
    }

    // ------------------------------------------------------------------------
    // 2. v8 3D Crystal Elastic Stiffness Tensor (C11, C12, C44) & Born Stability
    // ------------------------------------------------------------------------
    std::cout << "\n=== v8 3D Crystal Elastic Tensor & Born Mechanical Stability ===\n";
    const auto te0 = Clock::now();
    const auto elastic_results = v8::run_elastic_suite();
    const auto te1 = Clock::now();
    const double elastic_ms = elapsed_ms(te0, te1);

    std::cout << std::left
              << std::setw(26) << "Crystal"
              << std::setw(8) << "a0 (A)"
              << std::setw(9) << "C11"
              << std::setw(9) << "C12"
              << std::setw(9) << "C44"
              << std::setw(9) << "K_VRH"
              << std::setw(9) << "G_VRH"
              << std::setw(8) << "nu"
              << std::setw(10) << "C12-C44"
              << "Oracle\n";
    std::cout << std::string(103, '-') << "\n";

    bool all_elastic_ok = true;
    for (const auto& c : elastic_results) {
        if (!c.verify.passed || !c.tensor.born_stable) {
            all_elastic_ok = false;
            global_ok = false;
            std::cerr << "ELASTIC VERIFICATION FAILED for " << c.name << ": " << c.verify.message << "\n";
        }
        std::cout << std::left << std::setw(26) << c.name
                  << std::fixed << std::setprecision(3) << std::setw(8) << c.a0_A
                  << std::setprecision(2)
                  << std::setw(9) << c.tensor.C11_GPa
                  << std::setw(9) << c.tensor.C12_GPa
                  << std::setw(9) << c.tensor.C44_GPa
                  << std::setw(9) << c.tensor.K_VRH_GPa
                  << std::setw(9) << c.tensor.G_VRH_GPa
                  << std::setprecision(3) << std::setw(8) << c.tensor.poisson_ratio
                  << std::setprecision(2) << std::setw(10) << c.tensor.cauchy_pressure_GPa
                  << (c.verify.passed ? "PASS" : "FAIL") << "\n";
    }
    std::cout << "Elastic Suite Runtime: " << std::fixed << std::setprecision(1) << elastic_ms << " ms\n";

    // ------------------------------------------------------------------------
    // 3. v9 Multi-Objective A* / Pareto Retrosynthesis Route Optimizer (220 Rxns)
    // ------------------------------------------------------------------------
    std::cout << "\n=== v9 Multi-Objective A* / Pareto Retrosynthesis Planner ===\n";
    const auto tr0 = Clock::now();
    v9::HypergraphBenchmark hb;
    const auto retro_results = v9::run_retrosynthesis_campaign(hb);
    const auto tr1 = Clock::now();
    const double retro_ms = elapsed_ms(tr0, tr1);

    std::cout << "Hypergraph: " << hb.lib.molecules.size() << " molecules | "
              << hb.lib.reactions.size() << " exact atom-balanced reactions | "
              << "Runtime: " << std::fixed << std::setprecision(2) << retro_ms << " ms\n\n";

    bool all_retro_ok = (hb.lib.reactions.size() == 220);
    if (!all_retro_ok) {
        global_ok = false;
        std::cerr << "RETROSYNTHESIS REACTION COUNT MISMATCH: " << hb.lib.reactions.size() << " != 220\n";
    }

    for (const auto& r : retro_results) {
        std::cout << "Target: " << r.target.name << " [" << r.target.domain << "]\n"
                  << std::fixed << std::setprecision(4)
                  << "  Greedy BFS     : yield = " << (r.greedy_bfs.yield * 100.0) << "% | cost = $"
                  << std::setprecision(2) << r.greedy_bfs.cost_usd
                  << " | steps = " << r.greedy_bfs.rxns.size()
                  << " | Oracle: " << (r.greedy_bfs.oracle_verified ? "PASS" : "FAIL") << "\n"
                  << "  A* Max-Yield   : yield = " << std::setprecision(4) << (r.best_yield.yield * 100.0)
                  << "% | cost = $" << std::setprecision(2) << r.best_yield.cost_usd
                  << " | steps = " << r.best_yield.rxns.size() << "\n"
                  << "  A* Min-Cost    : yield = " << std::setprecision(4) << (r.best_cost.yield * 100.0)
                  << "% | cost = $" << std::setprecision(2) << r.best_cost.cost_usd
                  << " | steps = " << r.best_cost.rxns.size() << "\n"
                  << "  Pareto Points  : " << r.pareto_frontier.size()
                  << " | Beats Greedy (Yield & Cost): " << (r.beats_greedy_both ? "YES" : "NO")
                  << " | All Oracle Verified: " << (r.all_pareto_verified ? "PASS" : "FAIL") << "\n";
        if (!r.all_pareto_verified || !r.beats_greedy_both || !r.greedy_bfs.oracle_verified) {
            all_retro_ok = false;
            global_ok = false;
            std::cerr << "RETROSYNTHESIS GATE FAILED for " << r.target.name << "\n";
        }
    }

    // Write verified JSON report in full mode
    if (!smoke) {
        std::ofstream ofs("results/mat_v3_results.json");
        ofs << std::setprecision(12);
        ofs << "{\n";
        ofs << "  \"project\": \"NorthStar-Mat\",\n";
        ofs << "  \"version\": \"3.0.0\",\n";
        ofs << "  \"measured_on_silicon\": true,\n";
        ofs << "  \"gpu_measured\": false,\n";
        ofs << "  \"hardware\": {\n";
        ofs << "    \"arch\": \"x86_64\",\n";
        ofs << "    \"isa\": \"AVX2+FMA\",\n";
        ofs << "    \"omp_threads\": " << omp_threads << "\n";
        ofs << "  },\n";
        ofs << "  \"all_gates_verified\": " << (global_ok ? "true" : "false") << ",\n";

        // Madelung constant
        ofs << "  \"nacl_madelung\": {\n";
        ofs << "    \"num_ions\": " << nacl_64.N << ",\n";
        ofs << "    \"lattice_a_A\": " << nacl_a << ",\n";
        ofs << "    \"computed\": " << madelung_computed << ",\n";
        ofs << "    \"exact\": " << oracle_v3::MADELUNG_NACL_EXACT << ",\n";
        ofs << "    \"abs_err\": " << mad_ver.abs_err << ",\n";
        ofs << "    \"verified\": " << ((mad_ver.passed && mad_ewald_ver.passed) ? "true" : "false") << "\n";
        ofs << "  },\n";

        // Ewald benchmarks
        ofs << "  \"ewald_benchmarks\": [\n";
        for (std::size_t i = 0; i < ewald_rows.size(); ++i) {
            const auto& r = ewald_rows[i];
            ofs << "    {\n";
            ofs << "      \"N\": " << r.N << ",\n";
            ofs << "      \"box_L_A\": " << r.box_L_A << ",\n";
            ofs << "      \"alpha\": " << r.alpha << ",\n";
            ofs << "      \"k_max\": " << r.k_max << ",\n";
            ofs << "      \"scalar_ms\": " << r.scalar_ms << ",\n";
            ofs << "      \"v7_avx2_ms\": " << r.v7_avx2_ms << ",\n";
            ofs << "      \"speedup_x\": " << r.speedup_x << ",\n";
            ofs << "      \"force_linf_err\": " << r.force_linf_err << ",\n";
            ofs << "      \"energy_rel_err\": " << r.energy_rel_err << ",\n";
            ofs << "      \"newton3_linf\": " << r.newton3_linf << ",\n";
            ofs << "      \"potential_energy_eV\": " << r.potential_energy_eV << ",\n";
            ofs << "      \"verified\": " << (r.verified ? "true" : "false") << "\n";
            ofs << "    }" << (i + 1 < ewald_rows.size() ? "," : "") << "\n";
        }
        ofs << "  ],\n";

        // Elastic tensors
        ofs << "  \"elastic_tensors\": {\n";
        ofs << "    \"runtime_ms\": " << elastic_ms << ",\n";
        ofs << "    \"all_verified\": " << (all_elastic_ok ? "true" : "false") << ",\n";
        ofs << "    \"crystals\": [\n";
        for (std::size_t i = 0; i < elastic_results.size(); ++i) {
            const auto& c = elastic_results[i];
            ofs << "      {\n";
            ofs << "        \"name\": \"" << c.name << "\",\n";
            ofs << "        \"lattice\": \"" << c.lattice << "\",\n";
            ofs << "        \"num_atoms\": " << c.num_atoms << ",\n";
            ofs << "        \"a0_A\": " << c.a0_A << ",\n";
            ofs << "        \"C11_GPa\": " << c.tensor.C11_GPa << ",\n";
            ofs << "        \"C12_GPa\": " << c.tensor.C12_GPa << ",\n";
            ofs << "        \"C44_GPa\": " << c.tensor.C44_GPa << ",\n";
            ofs << "        \"K_VRH_GPa\": " << c.tensor.K_VRH_GPa << ",\n";
            ofs << "        \"G_VRH_GPa\": " << c.tensor.G_VRH_GPa << ",\n";
            ofs << "        \"poisson_ratio\": " << c.tensor.poisson_ratio << ",\n";
            ofs << "        \"cauchy_pressure_GPa\": " << c.tensor.cauchy_pressure_GPa << ",\n";
            ofs << "        \"residual_pressure_GPa\": " << c.tensor.residual_pressure_GPa << ",\n";
            ofs << "        \"born_stable\": " << (c.tensor.born_stable ? "true" : "false") << ",\n";
            ofs << "        \"max_Cij_err_GPa\": " << c.verify.max_Cij_err_GPa << ",\n";
            ofs << "        \"oracle_verified\": " << (c.verify.passed ? "true" : "false") << "\n";
            ofs << "      }" << (i + 1 < elastic_results.size() ? "," : "") << "\n";
        }
        ofs << "    ]\n";
        ofs << "  },\n";

        // Retrosynthesis
        ofs << "  \"retrosynthesis\": {\n";
        ofs << "    \"num_molecules\": " << hb.lib.molecules.size() << ",\n";
        ofs << "    \"num_reactions\": " << hb.lib.reactions.size() << ",\n";
        ofs << "    \"runtime_ms\": " << retro_ms << ",\n";
        ofs << "    \"all_verified\": " << (all_retro_ok ? "true" : "false") << ",\n";
        ofs << "    \"targets\": [\n";
        for (std::size_t i = 0; i < retro_results.size(); ++i) {
            const auto& r = retro_results[i];
            ofs << "      {\n";
            ofs << "        \"domain\": \"" << r.target.domain << "\",\n";
            ofs << "        \"name\": \"" << r.target.name << "\",\n";
            ofs << "        \"greedy_bfs\": {\"yield\": " << r.greedy_bfs.yield
                << ", \"cost_usd\": " << r.greedy_bfs.cost_usd
                << ", \"steps\": " << r.greedy_bfs.rxns.size()
                << ", \"oracle_verified\": " << (r.greedy_bfs.oracle_verified ? "true" : "false") << "},\n";
            ofs << "        \"best_yield\": {\"yield\": " << r.best_yield.yield
                << ", \"cost_usd\": " << r.best_yield.cost_usd
                << ", \"steps\": " << r.best_yield.rxns.size()
                << ", \"oracle_verified\": " << (r.best_yield.oracle_verified ? "true" : "false") << "},\n";
            ofs << "        \"best_cost\": {\"yield\": " << r.best_cost.yield
                << ", \"cost_usd\": " << r.best_cost.cost_usd
                << ", \"steps\": " << r.best_cost.rxns.size()
                << ", \"oracle_verified\": " << (r.best_cost.oracle_verified ? "true" : "false") << "},\n";
            ofs << "        \"beats_greedy_both\": " << (r.beats_greedy_both ? "true" : "false") << ",\n";
            ofs << "        \"all_pareto_verified\": " << (r.all_pareto_verified ? "true" : "false") << ",\n";
            ofs << "        \"pareto_frontier\": [\n";
            for (std::size_t j = 0; j < r.pareto_frontier.size(); ++j) {
                const auto& pt = r.pareto_frontier[j];
                ofs << "          {\"yield\": " << pt.yield
                    << ", \"cost_usd\": " << pt.cost_usd
                    << ", \"steps\": " << pt.rxns.size()
                    << ", \"oracle_verified\": " << (pt.oracle_verified ? "true" : "false")
                    << "}" << (j + 1 < r.pareto_frontier.size() ? "," : "") << "\n";
            }
            ofs << "        ]\n";
            ofs << "      }" << (i + 1 < retro_results.size() ? "," : "") << "\n";
        }
        ofs << "    ]\n";
        ofs << "  }\n";
        ofs << "}\n";
        ofs.close();
        std::cout << "\nWrote verified results to results/mat_v3_results.json\n";
    }

    return global_ok ? 0 : 1;
}
