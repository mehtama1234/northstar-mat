#include "../oracle/mat_v7_oracle.hpp"
#include "../solvers/v17_tight_binding_dos.hpp"
#include "../solvers/v18_negf_transport.hpp"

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

    std::cout << "=== NorthStar-Mat v7.0.0 Tight-Binding Band Structure & NEGF Quantum Transport Benchmark ===\n";
    std::cout << "Mode: " << (smoke ? "SMOKE (Sanitizer)" : "FULL SILICON")
              << " | OpenMP threads: " << omp_threads << "\n\n";

    bool global_ok = true;

    // ------------------------------------------------------------------------
    // 1. v17a 2D Graphene Honeycomb Band Structure + 256x256 AVX2+OMP DOS
    // ------------------------------------------------------------------------
    oracle_v7::GrapheneParams gp{};
    gp.dos_nk = smoke ? 64 : 256;
    gp.dos_nbins = 256;
    gp.dos_sigma_eV = 0.08;

    auto t0 = Clock::now();
    const auto gr_scalar = v17::solve_graphene_scalar(gp, 40);
    auto t1 = Clock::now();
    const double gr_scalar_ms = elapsed_ms(t0, t1);

    // Warmup + timed AVX2+OMP
    (void)v17::solve_graphene_avx2_omp(gp, 40);
    t0 = Clock::now();
    const auto gr_omp = v17::solve_graphene_avx2_omp(gp, 40);
    t1 = Clock::now();
    const double gr_omp_ms = elapsed_ms(t0, t1);
    const double gr_speedup = gr_scalar_ms / std::max(1.0e-6, gr_omp_ms);

    const auto rep_gr = oracle_v7::verify_graphene(gp, gr_omp);
    double gr_dos_diff = 0.0;
    for (std::size_t i = 0; i < gr_omp.dos_g.size(); ++i) {
        gr_dos_diff = std::max(gr_dos_diff, std::abs(gr_omp.dos_g[i] - gr_scalar.dos_g[i]));
    }
    const bool gr_ok = rep_gr.passed && (gr_dos_diff < 1.0e-12);
    global_ok = global_ok && gr_ok;

    std::cout << "=== v17a 2D Graphene Honeycomb (" << gp.dos_nk << "x" << gp.dos_nk << " k-mesh DOS) ===\n";
    std::cout << "  Scalar: " << std::fixed << std::setprecision(2) << gr_scalar_ms
              << " ms | AVX2+OMP: " << gr_omp_ms << " ms | Speedup: " << gr_speedup << "x\n";
    std::cout << "  Dirac gap(K)=" << std::scientific << std::setprecision(2) << rep_gr.dirac_gap_K_eV
              << " eV | v_F=" << std::fixed << std::setprecision(1) << gr_omp.fermi_velocity_m_s
              << " m/s (rel_err=" << std::scientific << std::setprecision(2) << rep_gr.vF_rel_err
              << ") | eig_err=" << rep_gr.max_eigenpair_err
              << " | DOS_int=" << std::fixed << std::setprecision(6) << gr_omp.integrated_dos
              << " | Oracle v7: " << (gr_ok ? "PASS" : "FAIL") << "\n\n";

    // ------------------------------------------------------------------------
    // 2. v17b 1D SSH Topological Insulator (Trivial vs Topological)
    // ------------------------------------------------------------------------
    oracle_v7::SSHParams ssh_triv_p{};
    ssh_triv_p.t1_eV = 1.4;
    ssh_triv_p.t2_eV = 0.6;
    ssh_triv_p.n_kpts = 128;
    ssh_triv_p.open_cells = 24;

    oracle_v7::SSHParams ssh_topo_p{};
    ssh_topo_p.t1_eV = 0.6;
    ssh_topo_p.t2_eV = 1.4;
    ssh_topo_p.n_kpts = 128;
    ssh_topo_p.open_cells = 24;

    const auto ssh_triv = v17::solve_ssh_chain(ssh_triv_p);
    const auto ssh_topo = v17::solve_ssh_chain(ssh_topo_p);
    const auto rep_ssh_triv = oracle_v7::verify_ssh(ssh_triv_p, ssh_triv);
    const auto rep_ssh_topo = oracle_v7::verify_ssh(ssh_topo_p, ssh_topo);
    const bool ssh_ok = rep_ssh_triv.passed && rep_ssh_topo.passed;
    global_ok = global_ok && ssh_ok;

    std::cout << "=== v17b 1D SSH Topological Insulator (Trivial vs Topological, 48-site open chain) ===\n";
    std::cout << "  Trivial     (t1=1.4, t2=0.6): gap=" << std::fixed << std::setprecision(4) << ssh_triv.band_gap_eV
              << " eV | Zak=" << ssh_triv.zak_phase_rad << " rad (W=" << ssh_triv.winding_number
              << ") | min|E_open|=" << ssh_triv.min_abs_open_energy_eV << " eV | Oracle: "
              << (rep_ssh_triv.passed ? "PASS" : "FAIL") << "\n";
    std::cout << "  Topological (t1=0.6, t2=1.4): gap=" << std::fixed << std::setprecision(4) << ssh_topo.band_gap_eV
              << " eV | Zak=" << ssh_topo.zak_phase_rad << " rad (W=" << ssh_topo.winding_number
              << ") | min|E_open|=" << std::scientific << std::setprecision(2) << ssh_topo.min_abs_open_energy_eV
              << " eV (edge_w=" << std::fixed << std::setprecision(4) << ssh_topo.edge_localization_weight
              << ") | Oracle: " << (rep_ssh_topo.passed ? "PASS" : "FAIL") << "\n\n";

    // ------------------------------------------------------------------------
    // 3. v17c 3D Diamond-Cubic Silicon sp^3 8-Band Chadi-Cohen / Slater-Koster
    // ------------------------------------------------------------------------
    oracle_v7::SiliconSP3Params sp{};
    sp.dos_nk = smoke ? 6 : 20; // 20^3 = 8,000 k-points in full silicon mode
    sp.dos_nbins = 256;

    t0 = Clock::now();
    const auto si_scalar = v17::solve_silicon_sp3_scalar(sp, 30);
    t1 = Clock::now();
    const double si_scalar_ms = elapsed_ms(t0, t1);

    t0 = Clock::now();
    const auto si_omp = v17::solve_silicon_sp3_omp(sp, 30);
    t1 = Clock::now();
    const double si_omp_ms = elapsed_ms(t0, t1);
    const double si_speedup = si_scalar_ms / std::max(1.0e-6, si_omp_ms);

    const auto rep_si = oracle_v7::verify_silicon_sp3(sp, si_omp);
    const bool si_ok = rep_si.passed;
    global_ok = global_ok && si_ok;

    std::cout << "=== v17c 3D Diamond-Cubic Silicon sp^3 8-Band (" << sp.dos_nk << "^3 = "
              << (sp.dos_nk * sp.dos_nk * sp.dos_nk) << " k-points) ===\n";
    std::cout << "  Scalar: " << std::fixed << std::setprecision(2) << si_scalar_ms
              << " ms | OpenMP: " << si_omp_ms << " ms | Speedup: " << si_speedup << "x\n";
    std::cout << "  Indirect gap=" << std::setprecision(4) << si_omp.indirect_gap_eV
              << " eV | Direct gap(Gamma)=" << si_omp.direct_gap_gamma_eV
              << " eV | eig_err=" << std::scientific << std::setprecision(2) << rep_si.max_eigenpair_err
              << " | DOS_int=" << std::fixed << std::setprecision(6) << si_omp.integrated_dos
              << " | Oracle v7: " << (si_ok ? "PASS" : "FAIL") << "\n\n";

    // ------------------------------------------------------------------------
    // 4. v18a 1D Pristine Ballistic Nanowire & Symmetric Double-Barrier RTD
    // ------------------------------------------------------------------------
    const std::size_t n_energy_1d = smoke ? 128 : 2048;
    const auto p_wire = v18::build_pristine_1d_wire_params(16, 1.0);
    const auto wire_res = v18::solve_negf_1d_omp(p_wire, n_energy_1d);
    const auto rep_wire = oracle_v7::verify_negf_1d(p_wire, wire_res);
    global_ok = global_ok && rep_wire.passed;

    const auto p_rtd = v18::build_symmetric_rtd_params();
    const auto rtd_res = v18::solve_negf_1d_omp(p_rtd, n_energy_1d);
    const auto rep_rtd = oracle_v7::verify_negf_1d(p_rtd, rtd_res);
    const auto rtd_iv = v18::compute_rtd_iv_curve(p_rtd, rtd_res.peak_resonance_E_eV, smoke ? 31 : 77, 3.8);
    const bool rtd_iv_ok = oracle_v7::verify_negf_rtd_iv(rtd_iv);
    const bool rtd_ok = rep_rtd.passed && rtd_iv_ok;
    global_ok = global_ok && rtd_ok;

    std::cout << "=== v18a 1D NEGF Ballistic Wire & Symmetric Double-Barrier RTD (N_E=" << n_energy_1d << ") ===\n";
    std::cout << "  Pristine 1D Wire: max|T-1|=" << std::scientific << std::setprecision(2) << rep_wire.max_exact_err
              << " | Dyson=" << rep_wire.max_dyson_err << " | TM_diff=" << rep_wire.max_tm_err
              << " | Oracle: " << (rep_wire.passed ? "PASS" : "FAIL") << "\n";
    std::cout << "  Symmetric RTD:    E_r=" << std::fixed << std::setprecision(6) << rtd_res.peak_resonance_E_eV
              << " eV | T(E_r)=" << std::setprecision(12) << rtd_res.peak_resonance_T
              << " | Dyson=" << std::scientific << std::setprecision(2) << rep_rtd.max_dyson_err
              << " | TM_diff=" << rep_rtd.max_tm_err << "\n";
    std::cout << "  RTD NDR I(V):     I_peak=" << std::fixed << std::setprecision(3) << rtd_iv.peak_current_uA
              << " uA @ " << rtd_iv.peak_bias_V << " V -> I_valley=" << rtd_iv.valley_current_uA
              << " uA @ " << rtd_iv.valley_bias_V << " V | PVR=" << std::setprecision(2) << rtd_iv.pvr
              << "x | Oracle: " << (rtd_ok ? "PASS" : "FAIL") << "\n\n";

    // ------------------------------------------------------------------------
    // 5. v18b 2D Multi-Channel Nanoribbon (W=4, L=8, M=32, N_E=2048, OpenMP vs Scalar)
    // ------------------------------------------------------------------------
    const std::size_t n_energy_rib = smoke ? 64 : 2048;
    const auto p_rib0 = v18::build_ribbon_params(false);
    const auto p_rib1 = v18::build_ribbon_params(true);

    t0 = Clock::now();
    const auto rib0_scalar = v18::solve_negf_ribbon_scalar(p_rib0, n_energy_rib);
    t1 = Clock::now();
    const double rib0_scalar_ms = elapsed_ms(t0, t1);

    t0 = Clock::now();
    const auto rib0_omp = v18::solve_negf_ribbon_omp(p_rib0, n_energy_rib);
    t1 = Clock::now();
    const double rib0_omp_ms = elapsed_ms(t0, t1);
    const double rib0_speedup = rib0_scalar_ms / std::max(1.0e-6, rib0_omp_ms);

    const auto rib1_omp = v18::solve_negf_ribbon_omp(p_rib1, n_energy_rib);

    const auto rep_rib0 = oracle_v7::verify_negf_ribbon(p_rib0, rib0_omp);
    const auto rep_rib1 = oracle_v7::verify_negf_ribbon(p_rib1, rib1_omp);
    double rib0_par_diff = 0.0;
    for (std::size_t i = 0; i < rib0_omp.T_grid.size(); ++i) {
        rib0_par_diff = std::max(rib0_par_diff, std::abs(rib0_omp.T_grid[i] - rib0_scalar.T_grid[i]));
    }
    const bool rib_ok = rep_rib0.passed && rep_rib1.passed && (rib0_par_diff < 1.0e-12);
    global_ok = global_ok && rib_ok;

    std::cout << "=== v18b 2D Nanoribbon NEGF (W=4, L=8, M=32, N_E=" << n_energy_rib << ") ===\n";
    std::cout << "  Pristine Scalar: " << std::fixed << std::setprecision(2) << rib0_scalar_ms
              << " ms | OpenMP: " << rib0_omp_ms << " ms | Speedup: " << rib0_speedup << "x\n";
    std::cout << "  Pristine: max_ch=" << rib0_omp.max_channels_observed
              << " | step_err=" << std::scientific << std::setprecision(2) << rep_rib0.max_exact_err
              << " | Dyson=" << rep_rib0.max_dyson_err << " | Oracle: " << (rep_rib0.passed ? "PASS" : "FAIL") << "\n";
    std::cout << "  Defect:   Dyson=" << rep_rib1.max_dyson_err
              << " | unitarity=" << rep_rib1.max_unitarity_err
              << " | Oracle: " << (rep_rib1.passed ? "PASS" : "FAIL") << "\n";

    if (!smoke) {
        std::ofstream ofs("results/mat_v7_results.json");
        ofs << std::setprecision(12);
        ofs << "{\n";
        ofs << "  \"version\": \"7.0.0\",\n";
        ofs << "  \"measured_on_silicon\": true,\n";
        ofs << "  \"gpu_measured\": false,\n";
        ofs << "  \"all_gates_verified\": " << (global_ok ? "true" : "false") << ",\n";
        ofs << "  \"hardware\": {\n";
        ofs << "    \"arch\": \"x86_64 AVX2+FMA\",\n";
        ofs << "    \"omp_threads\": " << omp_threads << "\n";
        ofs << "  },\n";

        // v17 Tight-Binding
        ofs << "  \"tight_binding\": {\n";
        ofs << "    \"all_verified\": " << ((gr_ok && ssh_ok && si_ok) ? "true" : "false") << ",\n";

        // Graphene
        std::vector<double> gr_s, gr_e0, gr_e1;
        for (const auto& kp : gr_omp.band_path) {
            gr_s.push_back(kp.path_s);
            gr_e0.push_back(kp.eigenvalues[0]);
            gr_e1.push_back(kp.eigenvalues[1]);
        }
        ofs << "    \"graphene\": {\n";
        ofs << "      \"dos_nk\": " << gp.dos_nk << ",\n";
        ofs << "      \"total_kpts\": " << (gp.dos_nk * gp.dos_nk) << ",\n";
        ofs << "      \"scalar_ms\": " << gr_scalar_ms << ",\n";
        ofs << "      \"avx2_omp_ms\": " << gr_omp_ms << ",\n";
        ofs << "      \"speedup_x\": " << gr_speedup << ",\n";
        ofs << "      \"dirac_gap_K_eV\": " << rep_gr.dirac_gap_K_eV << ",\n";
        ofs << "      \"fermi_velocity_m_s\": " << gr_omp.fermi_velocity_m_s << ",\n";
        ofs << "      \"vF_rel_err\": " << rep_gr.vF_rel_err << ",\n";
        ofs << "      \"max_eigenpair_err\": " << rep_gr.max_eigenpair_err << ",\n";
        ofs << "      \"max_analytic_err\": " << rep_gr.max_analytic_err << ",\n";
        ofs << "      \"integrated_dos\": " << gr_omp.integrated_dos << ",\n";
        ofs << "      \"dos_sum_err\": " << rep_gr.dos_sum_err << ",\n";
        ofs << "      \"van_hove_peak_dos\": " << gr_omp.van_hove_peak_dos << ",\n";
        ofs << "      \"dirac_point_dos\": " << gr_omp.dirac_point_dos << ",\n";
        ofs << "      \"idx_M\": " << gr_omp.idx_M << ",\n";
        ofs << "      \"idx_K\": " << gr_omp.idx_K << ",\n";
        ofs << "      \"path_s\": "; write_json_array(ofs, gr_s); ofs << ",\n";
        ofs << "      \"band_valence\": "; write_json_array(ofs, gr_e0); ofs << ",\n";
        ofs << "      \"band_conduction\": "; write_json_array(ofs, gr_e1); ofs << ",\n";
        ofs << "      \"dos_E\": "; write_json_array(ofs, gr_omp.dos_E, 2); ofs << ",\n";
        ofs << "      \"dos_g\": "; write_json_array(ofs, gr_omp.dos_g, 2); ofs << ",\n";
        ofs << "      \"oracle_verified\": " << (gr_ok ? "true" : "false") << "\n";
        ofs << "    },\n";

        // SSH
        ofs << "    \"ssh\": {\n";
        ofs << "      \"trivial\": {\n";
        ofs << "        \"t1_eV\": " << ssh_triv_p.t1_eV << ",\n";
        ofs << "        \"t2_eV\": " << ssh_triv_p.t2_eV << ",\n";
        ofs << "        \"band_gap_eV\": " << ssh_triv.band_gap_eV << ",\n";
        ofs << "        \"zak_phase_rad\": " << ssh_triv.zak_phase_rad << ",\n";
        ofs << "        \"zak_phase_err\": " << rep_ssh_triv.zak_phase_err << ",\n";
        ofs << "        \"winding_number\": " << ssh_triv.winding_number << ",\n";
        ofs << "        \"min_abs_open_energy_eV\": " << ssh_triv.min_abs_open_energy_eV << ",\n";
        ofs << "        \"max_eigenpair_err\": " << rep_ssh_triv.max_eigenpair_err << ",\n";
        ofs << "        \"oracle_verified\": " << (rep_ssh_triv.passed ? "true" : "false") << "\n";
        ofs << "      },\n";
        ofs << "      \"topological\": {\n";
        ofs << "        \"t1_eV\": " << ssh_topo_p.t1_eV << ",\n";
        ofs << "        \"t2_eV\": " << ssh_topo_p.t2_eV << ",\n";
        ofs << "        \"band_gap_eV\": " << ssh_topo.band_gap_eV << ",\n";
        ofs << "        \"zak_phase_rad\": " << ssh_topo.zak_phase_rad << ",\n";
        ofs << "        \"zak_phase_err\": " << rep_ssh_topo.zak_phase_err << ",\n";
        ofs << "        \"winding_number\": " << ssh_topo.winding_number << ",\n";
        ofs << "        \"min_abs_open_energy_eV\": " << ssh_topo.min_abs_open_energy_eV << ",\n";
        ofs << "        \"edge_localization_weight\": " << ssh_topo.edge_localization_weight << ",\n";
        ofs << "        \"max_eigenpair_err\": " << rep_ssh_topo.max_eigenpair_err << ",\n";
        ofs << "        \"edge_eigenpair_err\": " << rep_ssh_topo.edge_eigenpair_err << ",\n";
        ofs << "        \"oracle_verified\": " << (rep_ssh_topo.passed ? "true" : "false") << "\n";
        ofs << "      }\n";
        ofs << "    },\n";

        // Silicon sp3
        std::vector<double> si_s;
        std::vector<std::vector<double>> si_bands(8);
        for (const auto& kp : si_omp.band_path) {
            si_s.push_back(kp.path_s);
            for (std::size_t b = 0; b < 8; ++b) si_bands[b].push_back(kp.eigenvalues[b]);
        }
        ofs << "    \"silicon_sp3\": {\n";
        ofs << "      \"dos_nk\": " << sp.dos_nk << ",\n";
        ofs << "      \"total_kpts\": " << (sp.dos_nk * sp.dos_nk * sp.dos_nk) << ",\n";
        ofs << "      \"scalar_ms\": " << si_scalar_ms << ",\n";
        ofs << "      \"omp_ms\": " << si_omp_ms << ",\n";
        ofs << "      \"speedup_x\": " << si_speedup << ",\n";
        ofs << "      \"vbm_eV\": " << si_omp.vbm_eV << ",\n";
        ofs << "      \"cbm_eV\": " << si_omp.cbm_eV << ",\n";
        ofs << "      \"indirect_gap_eV\": " << si_omp.indirect_gap_eV << ",\n";
        ofs << "      \"direct_gap_gamma_eV\": " << si_omp.direct_gap_gamma_eV << ",\n";
        ofs << "      \"max_eigenpair_err\": " << rep_si.max_eigenpair_err << ",\n";
        ofs << "      \"integrated_dos\": " << si_omp.integrated_dos << ",\n";
        ofs << "      \"dos_sum_err\": " << rep_si.dos_sum_err << ",\n";
        ofs << "      \"path_s\": "; write_json_array(ofs, si_s); ofs << ",\n";
        ofs << "      \"bands\": [\n";
        for (std::size_t b = 0; b < 8; ++b) {
            ofs << "        "; write_json_array(ofs, si_bands[b]);
            ofs << (b + 1 < 8 ? ",\n" : "\n");
        }
        ofs << "      ],\n";
        ofs << "      \"oracle_verified\": " << (si_ok ? "true" : "false") << "\n";
        ofs << "    }\n";
        ofs << "  },\n";

        // v18 NEGF Transport
        ofs << "  \"negf_transport\": {\n";
        ofs << "    \"all_verified\": " << ((rep_wire.passed && rtd_ok && rib_ok) ? "true" : "false") << ",\n";
        ofs << "    \"wire_1d\": {\n";
        ofs << "      \"L\": " << p_wire.L << ",\n";
        ofs << "      \"n_energy\": " << n_energy_1d << ",\n";
        ofs << "      \"max_ballistic_err\": " << rep_wire.max_exact_err << ",\n";
        ofs << "      \"max_dyson_err\": " << rep_wire.max_dyson_err << ",\n";
        ofs << "      \"max_tm_err\": " << rep_wire.max_tm_err << ",\n";
        ofs << "      \"oracle_verified\": " << (rep_wire.passed ? "true" : "false") << "\n";
        ofs << "    },\n";
        ofs << "    \"rtd_double_barrier\": {\n";
        ofs << "      \"L\": " << p_rtd.L << ",\n";
        ofs << "      \"n_energy\": " << n_energy_1d << ",\n";
        ofs << "      \"peak_resonance_E_eV\": " << rtd_res.peak_resonance_E_eV << ",\n";
        ofs << "      \"peak_resonance_T\": " << rtd_res.peak_resonance_T << ",\n";
        ofs << "      \"rtd_peak_err\": " << rep_rtd.rtd_peak_err << ",\n";
        ofs << "      \"max_dyson_err\": " << rep_rtd.max_dyson_err << ",\n";
        ofs << "      \"max_tm_err\": " << rep_rtd.max_tm_err << ",\n";
        ofs << "      \"iv_peak_bias_V\": " << rtd_iv.peak_bias_V << ",\n";
        ofs << "      \"iv_peak_current_uA\": " << rtd_iv.peak_current_uA << ",\n";
        ofs << "      \"iv_valley_bias_V\": " << rtd_iv.valley_bias_V << ",\n";
        ofs << "      \"iv_valley_current_uA\": " << rtd_iv.valley_current_uA << ",\n";
        ofs << "      \"iv_pvr\": " << rtd_iv.pvr << ",\n";
        ofs << "      \"has_ndr\": " << (rtd_iv.has_ndr ? "true" : "false") << ",\n";
        ofs << "      \"E_grid\": "; write_json_array(ofs, rtd_res.E_grid, 8); ofs << ",\n";
        ofs << "      \"T_grid\": "; write_json_array(ofs, rtd_res.T_grid, 8); ofs << ",\n";
        ofs << "      \"bias_V\": "; write_json_array(ofs, rtd_iv.bias_V); ofs << ",\n";
        ofs << "      \"current_uA\": "; write_json_array(ofs, rtd_iv.current_uA); ofs << ",\n";
        ofs << "      \"oracle_verified\": " << (rtd_ok ? "true" : "false") << "\n";
        ofs << "    },\n";
        ofs << "    \"ribbon_2d\": {\n";
        ofs << "      \"W\": " << p_rib0.W << ",\n";
        ofs << "      \"L\": " << p_rib0.L << ",\n";
        ofs << "      \"n_energy\": " << n_energy_rib << ",\n";
        ofs << "      \"scalar_ms\": " << rib0_scalar_ms << ",\n";
        ofs << "      \"omp_ms\": " << rib0_omp_ms << ",\n";
        ofs << "      \"speedup_x\": " << rib0_speedup << ",\n";
        ofs << "      \"max_channels\": " << rib0_omp.max_channels_observed << ",\n";
        ofs << "      \"pristine_dyson_err\": " << rep_rib0.max_dyson_err << ",\n";
        ofs << "      \"pristine_step_err\": " << rep_rib0.max_exact_err << ",\n";
        ofs << "      \"defect_dyson_err\": " << rep_rib1.max_dyson_err << ",\n";
        ofs << "      \"defect_unitarity_err\": " << rep_rib1.max_unitarity_err << ",\n";
        ofs << "      \"E_grid\": "; write_json_array(ofs, rib0_omp.E_grid, 8); ofs << ",\n";
        ofs << "      \"T_pristine\": "; write_json_array(ofs, rib0_omp.T_grid, 8); ofs << ",\n";
        ofs << "      \"T_defect\": "; write_json_array(ofs, rib1_omp.T_grid, 8); ofs << ",\n";
        ofs << "      \"oracle_verified\": " << (rib_ok ? "true" : "false") << "\n";
        ofs << "    }\n";
        ofs << "  }\n";
        ofs << "}\n";
        ofs.close();
        std::cout << "\nWrote verified results to results/mat_v7_results.json\n";
    }

    return global_ok ? 0 : 1;
}
