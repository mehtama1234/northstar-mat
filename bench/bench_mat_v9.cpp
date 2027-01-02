#include "../oracle/mat_v9_oracle.hpp"
#include "../solvers/v21_boltzmann_thermoelectric.hpp"
#include "../solvers/v22_percolation_rrn_3d.hpp"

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

    std::cout << "=== NorthStar-Mat v9.0.0 Boltzmann Thermoelectric & 3D Percolation RRN Benchmark ===\n";
    std::cout << "Mode: " << (smoke ? "SMOKE (Sanitizer)" : "FULL SILICON")
              << " | OpenMP threads: " << omp_threads << "\n\n";

    bool global_ok = true;

    // ------------------------------------------------------------------------
    // 1. v21 Semi-Classical Boltzmann Transport Thermoelectric (Bi2Te3-class)
    // ------------------------------------------------------------------------
    oracle_v9::BTEThermoelectricParams bte_base{};
    const double temps[4] = {300.0, 450.0, 600.0, 750.0};
    const std::size_t n_iso_mu = smoke ? 41 : 81;

    struct IsothermSummary {
        double T_K = 0.0;
        double peak_ZT = 0.0;
        double opt_mu_eV = 0.0;
        double opt_seebeck_uV_K = 0.0;
        double opt_sigma_S_m = 0.0;
        double opt_kappa_e_W_mK = 0.0;
        double opt_power_factor_mW_mK2 = 0.0;
        double max_onsager_err = 0.0;
        bool verified = false;
        std::vector<double> mu_eV;
        std::vector<double> ZT;
        std::vector<double> seebeck_uV_K;
        std::vector<double> power_factor_mW_mK2;
    };

    std::vector<IsothermSummary> isotherms;
    std::vector<oracle_v9::BTEPointResult> all_iso_pts;
    bool bte_iso_ok = true;
    double bte_global_peak_zt = 0.0;
    double bte_max_onsager_err = 0.0;

    for (double T : temps) {
        const auto pts = v21::solve_bte_isotherm(bte_base, T, n_iso_mu, -0.30, 0.50);
        IsothermSummary s{};
        s.T_K = T;
        s.verified = true;
        for (const auto& pt : pts) {
            oracle_v9::BTEThermoelectricParams qp = bte_base;
            qp.mu_eV = pt.mu_eV;
            qp.T_K = pt.T_K;
            const auto rep = oracle_v9::verify_bte_point(qp, pt, false);
            const double err = std::max({rep.L0_rel_err, rep.L1_rel_err, rep.L2_rel_err,
                                         rep.sigma_rel_err, rep.seebeck_rel_err,
                                         rep.kappa_e_rel_err, rep.ZT_rel_err});
            s.max_onsager_err = std::max(s.max_onsager_err, err);
            s.verified = s.verified && rep.passed;
            s.mu_eV.push_back(pt.mu_eV);
            s.ZT.push_back(pt.ZT);
            s.seebeck_uV_K.push_back(pt.seebeck_V_K * 1.0e6);
            s.power_factor_mW_mK2.push_back(pt.power_factor_W_mK2 * 1.0e3);
            if (pt.ZT > s.peak_ZT) {
                s.peak_ZT = pt.ZT;
                s.opt_mu_eV = pt.mu_eV;
                s.opt_seebeck_uV_K = pt.seebeck_V_K * 1.0e6;
                s.opt_sigma_S_m = pt.sigma_S_m;
                s.opt_kappa_e_W_mK = pt.kappa_e_W_mK;
                s.opt_power_factor_mW_mK2 = pt.power_factor_W_mK2 * 1.0e3;
            }
            all_iso_pts.push_back(pt);
        }
        bte_iso_ok = bte_iso_ok && s.verified;
        bte_global_peak_zt = std::max(bte_global_peak_zt, s.peak_ZT);
        bte_max_onsager_err = std::max(bte_max_onsager_err, s.max_onsager_err);
        isotherms.push_back(std::move(s));
    }

    // Degenerate metallic Wiedemann-Franz Lorenz limit check
    oracle_v9::BTEThermoelectricParams wf_p = bte_base;
    wf_p.mu_eV = 2.0;
    wf_p.T_K = 300.0;
    const auto wf_res = v21::solve_bte_point(wf_p, 32);
    const auto wf_rep = oracle_v9::verify_bte_point(wf_p, wf_res, true);
    const bool peak_zt_ok = oracle_v9::verify_bte_sweep_peak_zt(all_iso_pts, 1.2);

    // 2D (mu, T) map sweep: 256 x 16 = 4,096 points (64 x 4 in smoke)
    const std::size_t map_n_mu = smoke ? 64 : 256;
    const std::size_t map_n_T = smoke ? 4 : 16;
    const std::size_t map_panels = smoke ? 16 : 64;

    auto t0 = Clock::now();
    const auto map_scalar = v21::solve_bte_map_scalar(bte_base, map_n_mu, map_n_T, map_panels);
    auto t1 = Clock::now();
    const double bte_scalar_ms = elapsed_ms(t0, t1);

    (void)v21::solve_bte_map_omp(bte_base, map_n_mu, map_n_T, map_panels); // warmup
    t0 = Clock::now();
    const auto map_omp = v21::solve_bte_map_omp(bte_base, map_n_mu, map_n_T, map_panels);
    t1 = Clock::now();
    const double bte_omp_ms = elapsed_ms(t0, t1);
    const double bte_speedup = bte_scalar_ms / std::max(1.0e-6, bte_omp_ms);

    double bte_map_diff = 0.0;
    for (std::size_t i = 0; i < map_scalar.points.size(); ++i) {
        bte_map_diff = std::max(bte_map_diff, std::abs(map_scalar.points[i].ZT - map_omp.points[i].ZT));
    }

    const bool bte_all_ok = bte_iso_ok && wf_rep.passed && peak_zt_ok && (bte_map_diff < 1.0e-13);
    global_ok = global_ok && bte_all_ok;

    std::cout << "=== v21 Boltzmann Transport Thermoelectric (Bi2Te3-class, E_g=0.15 eV, k_L=1.2 W/mK) ===\n";
    for (const auto& s : isotherms) {
        std::cout << "  T=" << std::fixed << std::setprecision(0) << s.T_K
                  << " K: peak ZT=" << std::setprecision(4) << s.peak_ZT
                  << " at mu=" << std::setprecision(3) << s.opt_mu_eV
                  << " eV | S=" << std::setprecision(1) << s.opt_seebeck_uV_K
                  << " uV/K | PF=" << std::setprecision(2) << s.opt_power_factor_mW_mK2
                  << " mW/(mK^2) | Onsager err=" << std::scientific << std::setprecision(2)
                  << s.max_onsager_err << " | " << (s.verified ? "PASS" : "FAIL") << "\n";
    }
    std::cout << "  Degenerate Wiedemann-Franz (mu=2.0 eV, 300 K): L=" << std::scientific
              << std::setprecision(6) << wf_res.lorenz_W_Ohm_K2
              << " vs L0=" << oracle_v9::kLorenz_WF
              << " (rel_err=" << std::setprecision(2) << wf_rep.wf_lorenz_rel_err << ") | "
              << (wf_rep.passed ? "PASS" : "FAIL") << "\n";
    std::cout << "  2D (mu, T) Map (" << map_n_mu << "x" << map_n_T << "=" << (map_n_mu * map_n_T)
              << " pts): scalar=" << std::fixed << std::setprecision(2) << bte_scalar_ms
              << " ms | OMP=" << bte_omp_ms << " ms | speedup=" << bte_speedup
              << "x | diff=" << std::scientific << std::setprecision(2) << bte_map_diff << "\n\n";

    // ------------------------------------------------------------------------
    // 2. v22 AVX2+OpenMP 3D Percolation Random-Resistor-Network Electrolyte
    // ------------------------------------------------------------------------
    const std::size_t rrn_N = smoke ? 12 : 20;
    const double p_fracs[6] = {0.15, 0.25, 0.32, 0.45, 0.60, 0.80};

    // Build 6 primary jobs (for verified percolation curve) and 18-job batch (6 x 3 seeds) for timing
    std::vector<oracle_v9::RRNParams> primary_jobs;
    for (int k = 0; k < 6; ++k) {
        oracle_v9::RRNParams rp{};
        rp.Nx = rrn_N;
        rp.Ny = rrn_N;
        rp.Nz = rrn_N;
        rp.p_ceramic = p_fracs[k];
        rp.sigma_high_mS_cm = 10.0;
        rp.sigma_low_mS_cm = 0.05;
        rp.seed = 20270102ULL;
        rp.cg_tol = 1.0e-14;
        primary_jobs.push_back(rp);
    }

    const int n_seeds_bench = smoke ? 1 : 3;
    std::vector<oracle_v9::RRNParams> bench_jobs;
    for (int s = 0; s < n_seeds_bench; ++s) {
        for (int k = 0; k < 6; ++k) {
            oracle_v9::RRNParams rp = primary_jobs[static_cast<std::size_t>(k)];
            rp.seed = 20270102ULL + static_cast<std::uint64_t>(s) * 1009ULL;
            bench_jobs.push_back(rp);
        }
    }

    t0 = Clock::now();
    const auto rrn_scalar_batch = v22::solve_rrn_sweep_scalar(bench_jobs);
    t1 = Clock::now();
    const double rrn_scalar_ms = elapsed_ms(t0, t1);

    (void)v22::solve_rrn_sweep_avx2_omp(bench_jobs); // warmup
    t0 = Clock::now();
    const auto rrn_avx2_batch = v22::solve_rrn_sweep_avx2_omp(bench_jobs);
    t1 = Clock::now();
    const double rrn_avx2_omp_ms = elapsed_ms(t0, t1);
    const double rrn_speedup = rrn_scalar_ms / std::max(1.0e-6, rrn_avx2_omp_ms);

    double rrn_scalar_vs_avx2_diff = 0.0;
    for (std::size_t i = 0; i < bench_jobs.size(); ++i) {
        rrn_scalar_vs_avx2_diff = std::max(
            rrn_scalar_vs_avx2_diff,
            std::abs(rrn_scalar_batch[i].sigma_eff_mS_cm - rrn_avx2_batch[i].sigma_eff_mS_cm));
    }

    // Verify all 6 primary fractions against Oracle v9
    std::vector<oracle_v9::RRNResult> rrn_primary(rrn_avx2_batch.begin(), rrn_avx2_batch.begin() + 6);
    std::vector<oracle_v9::RRNVerificationReport> rrn_reps;
    bool rrn_suite_ok = true;
    double rrn_max_kirchhoff = 0.0;
    double rrn_max_balance = 0.0;
    for (std::size_t k = 0; k < 6; ++k) {
        const auto rep = oracle_v9::verify_rrn_3d(primary_jobs[k], rrn_primary[k]);
        rrn_suite_ok = rrn_suite_ok && rep.passed;
        rrn_max_kirchhoff = std::max(rrn_max_kirchhoff, rep.kirchhoff_rel_linf);
        rrn_max_balance = std::max(rrn_max_balance, rep.current_balance_rel_err);
        rrn_reps.push_back(rep);
    }

    const double sigma_p15 = rrn_primary[0].sigma_eff_mS_cm;
    const double sigma_p60 = rrn_primary[4].sigma_eff_mS_cm;
    const double perc_jump = sigma_p60 / std::max(1.0e-30, sigma_p15);
    const bool perc_jump_ok = oracle_v9::verify_rrn_percolation_jump(sigma_p15, sigma_p60, 10.0);

    const bool rrn_all_ok = rrn_suite_ok && perc_jump_ok && (rrn_scalar_vs_avx2_diff < 1.0e-10);
    global_ok = global_ok && rrn_all_ok;

    std::cout << "=== v22 3D Percolation Random-Resistor-Network Composite Electrolyte ("
              << rrn_N << "x" << rrn_N << "x" << rrn_N << "=" << (rrn_N * rrn_N * rrn_N)
              << " nodes) ===\n";
    for (std::size_t k = 0; k < 6; ++k) {
        const auto& r = rrn_primary[k];
        const auto& rep = rrn_reps[k];
        std::cout << "  p=" << std::fixed << std::setprecision(2) << r.p_ceramic
                  << " (f_real=" << std::setprecision(3) << r.realized_ceramic_frac
                  << "): sigma_eff=" << std::setprecision(4) << r.sigma_eff_mS_cm
                  << " mS/cm [Wiener: " << std::setprecision(4) << rep.sigma_series_mS_cm
                  << " .. " << std::setprecision(3) << rep.sigma_parallel_mS_cm
                  << "] | Kirchhoff=" << std::scientific << std::setprecision(2) << rep.kirchhoff_rel_linf
                  << " | bal=" << rep.current_balance_rel_err
                  << " | iters=" << r.cg_iters << " | " << (rep.passed ? "PASS" : "FAIL") << "\n";
    }
    std::cout << "  Percolation jump sigma(0.60)/sigma(0.15) = " << std::fixed << std::setprecision(2)
              << perc_jump << "x (> 10x) | " << (perc_jump_ok ? "PASS" : "FAIL") << "\n";
    std::cout << "  Sweep (" << bench_jobs.size() << " 3D solves): scalar=" << std::setprecision(2)
              << rrn_scalar_ms << " ms | AVX2+OMP=" << rrn_avx2_omp_ms
              << " ms | speedup=" << rrn_speedup << "x | diff=" << std::scientific
              << std::setprecision(2) << rrn_scalar_vs_avx2_diff << "\n\n";

    if (!smoke) {
        std::ofstream ofs("results/mat_v9_results.json");
        ofs << std::setprecision(12);
        ofs << "{\n";
        ofs << "  \"version\": \"9.0.0\",\n";
        ofs << "  \"measured_on_silicon\": true,\n";
        ofs << "  \"gpu_measured\": false,\n";
        ofs << "  \"omp_threads\": " << omp_threads << ",\n";
        ofs << "  \"all_gates_verified\": " << (global_ok ? "true" : "false") << ",\n";

        // v21 Boltzmann Transport Thermoelectric
        ofs << "  \"boltzmann_thermoelectric\": {\n";
        ofs << "    \"all_verified\": " << (bte_all_ok ? "true" : "false") << ",\n";
        ofs << "    \"E_g_eV\": " << bte_base.E_g_eV << ",\n";
        ofs << "    \"kappa_L_W_mK\": " << bte_base.kappa_L_W_mK << ",\n";
        ofs << "    \"peak_ZT\": " << bte_global_peak_zt << ",\n";
        ofs << "    \"max_onsager_err\": " << bte_max_onsager_err << ",\n";
        ofs << "    \"wiedemann_franz\": {\n";
        ofs << "      \"mu_eV\": " << wf_p.mu_eV << ",\n";
        ofs << "      \"T_K\": " << wf_p.T_K << ",\n";
        ofs << "      \"lorenz_W_Ohm_K2\": " << wf_res.lorenz_W_Ohm_K2 << ",\n";
        ofs << "      \"lorenz_exact_W_Ohm_K2\": " << oracle_v9::kLorenz_WF << ",\n";
        ofs << "      \"rel_err\": " << wf_rep.wf_lorenz_rel_err << ",\n";
        ofs << "      \"oracle_verified\": " << (wf_rep.passed ? "true" : "false") << "\n";
        ofs << "    },\n";
        ofs << "    \"map_2d\": {\n";
        ofs << "      \"n_mu\": " << map_n_mu << ",\n";
        ofs << "      \"n_T\": " << map_n_T << ",\n";
        ofs << "      \"total_points\": " << (map_n_mu * map_n_T) << ",\n";
        ofs << "      \"scalar_ms\": " << bte_scalar_ms << ",\n";
        ofs << "      \"omp_ms\": " << bte_omp_ms << ",\n";
        ofs << "      \"speedup_x\": " << bte_speedup << ",\n";
        ofs << "      \"scalar_vs_omp_diff\": " << bte_map_diff << "\n";
        ofs << "    },\n";
        ofs << "    \"isotherms\": [\n";
        for (std::size_t i = 0; i < isotherms.size(); ++i) {
            const auto& s = isotherms[i];
            ofs << "      {\n";
            ofs << "        \"T_K\": " << s.T_K << ",\n";
            ofs << "        \"peak_ZT\": " << s.peak_ZT << ",\n";
            ofs << "        \"opt_mu_eV\": " << s.opt_mu_eV << ",\n";
            ofs << "        \"opt_seebeck_uV_K\": " << s.opt_seebeck_uV_K << ",\n";
            ofs << "        \"opt_sigma_S_m\": " << s.opt_sigma_S_m << ",\n";
            ofs << "        \"opt_kappa_e_W_mK\": " << s.opt_kappa_e_W_mK << ",\n";
            ofs << "        \"opt_power_factor_mW_mK2\": " << s.opt_power_factor_mW_mK2 << ",\n";
            ofs << "        \"max_onsager_err\": " << s.max_onsager_err << ",\n";
            ofs << "        \"oracle_verified\": " << (s.verified ? "true" : "false") << ",\n";
            ofs << "        \"mu_eV\": ";
            write_json_array(ofs, s.mu_eV);
            ofs << ",\n";
            ofs << "        \"ZT\": ";
            write_json_array(ofs, s.ZT);
            ofs << ",\n";
            ofs << "        \"seebeck_uV_K\": ";
            write_json_array(ofs, s.seebeck_uV_K);
            ofs << ",\n";
            ofs << "        \"power_factor_mW_mK2\": ";
            write_json_array(ofs, s.power_factor_mW_mK2);
            ofs << "\n      }" << (i + 1 < isotherms.size() ? "," : "") << "\n";
        }
        ofs << "    ]\n";
        ofs << "  },\n";

        // v22 3D Percolation RRN Composite Electrolyte
        ofs << "  \"percolation_rrn_3d\": {\n";
        ofs << "    \"all_verified\": " << (rrn_all_ok ? "true" : "false") << ",\n";
        ofs << "    \"Nx\": " << rrn_N << ",\n";
        ofs << "    \"Ny\": " << rrn_N << ",\n";
        ofs << "    \"Nz\": " << rrn_N << ",\n";
        ofs << "    \"total_nodes\": " << (rrn_N * rrn_N * rrn_N) << ",\n";
        ofs << "    \"sigma_high_mS_cm\": 10.0,\n";
        ofs << "    \"sigma_low_mS_cm\": 0.05,\n";
        ofs << "    \"percolation_threshold_pc\": 0.3116,\n";
        ofs << "    \"percolation_jump_x\": " << perc_jump << ",\n";
        ofs << "    \"percolation_jump_ok\": " << (perc_jump_ok ? "true" : "false") << ",\n";
        ofs << "    \"max_kirchhoff_rel_linf\": " << rrn_max_kirchhoff << ",\n";
        ofs << "    \"max_current_balance_err\": " << rrn_max_balance << ",\n";
        ofs << "    \"bench_solves\": " << bench_jobs.size() << ",\n";
        ofs << "    \"scalar_ms\": " << rrn_scalar_ms << ",\n";
        ofs << "    \"avx2_omp_ms\": " << rrn_avx2_omp_ms << ",\n";
        ofs << "    \"speedup_x\": " << rrn_speedup << ",\n";
        ofs << "    \"scalar_vs_avx2_diff\": " << rrn_scalar_vs_avx2_diff << ",\n";
        ofs << "    \"fractions\": [\n";
        for (std::size_t k = 0; k < 6; ++k) {
            const auto& r = rrn_primary[k];
            const auto& rep = rrn_reps[k];
            ofs << "      {\n";
            ofs << "        \"p_ceramic\": " << r.p_ceramic << ",\n";
            ofs << "        \"realized_ceramic_frac\": " << r.realized_ceramic_frac << ",\n";
            ofs << "        \"sigma_eff_mS_cm\": " << r.sigma_eff_mS_cm << ",\n";
            ofs << "        \"sigma_series_mS_cm\": " << rep.sigma_series_mS_cm << ",\n";
            ofs << "        \"sigma_parallel_mS_cm\": " << rep.sigma_parallel_mS_cm << ",\n";
            ofs << "        \"hs_lower_mS_cm\": " << rep.hs_lower_mS_cm << ",\n";
            ofs << "        \"hs_upper_mS_cm\": " << rep.hs_upper_mS_cm << ",\n";
            ofs << "        \"kirchhoff_rel_linf\": " << rep.kirchhoff_rel_linf << ",\n";
            ofs << "        \"current_balance_rel_err\": " << rep.current_balance_rel_err << ",\n";
            ofs << "        \"cg_iters\": " << r.cg_iters << ",\n";
            ofs << "        \"wiener_bounds_ok\": " << (rep.wiener_bounds_ok ? "true" : "false") << ",\n";
            ofs << "        \"hs_bounds_ok\": " << (rep.hs_bounds_ok ? "true" : "false") << ",\n";
            ofs << "        \"oracle_verified\": " << (rep.passed ? "true" : "false") << "\n";
            ofs << "      }" << (k + 1 < 6 ? "," : "") << "\n";
        }
        ofs << "    ]\n";
        ofs << "  }\n";
        ofs << "}\n";
        std::cout << "Wrote results/mat_v9_results.json (all_gates_verified="
                  << (global_ok ? "true" : "false") << ")\n";
    }

    return global_ok ? 0 : 1;
}
