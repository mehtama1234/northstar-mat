#include "../oracle/mat_v6_oracle.hpp"
#include "../solvers/v15_lbm_porous_electrode.hpp"
#include "../solvers/v16_phonon_dispersion.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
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

struct PoiseuilleBenchRow {
    std::size_t Nx = 0;
    std::size_t Ny = 0;
    int n_steps = 0;
    double tau = 0.0;
    double nu = 0.0;
    double scalar_ms = 0.0;
    double avx2_omp_ms = 0.0;
    double speedup_x = 0.0;
    double mlups = 0.0;
    double poiseuille_l2_rel = 0.0;
    double mass_rel_err = 0.0;
    double darcy_k = 0.0;
    double scalar_vs_avx2_ux_linf = 0.0;
    std::vector<double> profile_ux_lbm;
    std::vector<double> profile_ux_exact;
    bool verified = false;
};

struct PorousBenchResult {
    std::size_t Nx = 0;
    std::size_t Ny = 0;
    int n_steps = 0;
    double tau = 0.0;
    double nu = 0.0;
    double porosity = 0.0;
    double scalar_ms = 0.0;
    double avx2_omp_ms = 0.0;
    double speedup_x = 0.0;
    double mlups = 0.0;
    double mass_rel_err = 0.0;
    double darcy_k = 0.0;
    double tortuosity = 0.0;
    double min_f = 0.0;
    bool verified = false;
};

struct PhononBenchRow {
    std::string name;
    bool is_diatomic = false;
    double m1_amu = 0.0;
    double m2_amu = 0.0;
    double spring_K_N_m = 0.0;
    double lattice_a_A = 0.0;
    std::size_t n_qpts = 0;
    double runtime_us = 0.0;
    double acoustic_max_rad_ps = 0.0;
    double optical_min_rad_ps = 0.0;
    double optical_max_rad_ps = 0.0;
    double band_gap_rad_ps = 0.0;
    double sound_velocity_m_s = 0.0;
    double debye_temp_K = 0.0;
    double max_eigenpair_err = 0.0;
    double sound_velocity_rel_err = 0.0;
    double min_omega2_rad_ps2 = 0.0;
    std::vector<double> q_frac;
    std::vector<double> acoustic_branch;
    std::vector<double> optical_branch;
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

    std::cout << "=== NorthStar-Mat v6.0.0 D2Q9 LBM Porous-Electrode & Crystal Phonon Benchmark ===\n";
    std::cout << "Mode: " << (smoke ? "SMOKE (Sanitizer)" : "FULL SILICON")
              << " | OpenMP threads: " << omp_threads << "\n\n";

    bool global_ok = true;

    // ------------------------------------------------------------------------
    // 1. v15a AVX2+FMA+OpenMP D2Q9 LBM Poiseuille Channel (64x32 & 128x64, 1,000 steps)
    // ------------------------------------------------------------------------
    std::cout << "=== v15a AVX2+FMA+OpenMP D2Q9 LBM Poiseuille Channel (1,000 steps) ===\n";
    std::cout << std::left
              << std::setw(10) << "Grid"
              << std::setw(12) << "Scalar"
              << std::setw(12) << "AVX2+OMP"
              << std::setw(10) << "Speedup"
              << std::setw(12) << "MLUPS"
              << std::setw(12) << "L2 Err"
              << std::setw(12) << "Mass Err"
              << "Oracle\n";
    std::cout << std::string(88, '-') << "\n";

    const std::vector<std::pair<std::size_t, std::size_t>> poiseuille_grids =
        smoke ? std::vector<std::pair<std::size_t, std::size_t>>{{32, 16}}
              : std::vector<std::pair<std::size_t, std::size_t>>{{64, 32}, {128, 64}};
    const int n_steps_lbm = smoke ? 250 : 1000;

    std::vector<PoiseuilleBenchRow> poiseuille_rows;
    bool all_poiseuille_ok = true;

    for (const auto& [Nx, Ny] : poiseuille_grids) {
        oracle_v6::LBMParams p{};
        p.Nx = Nx;
        p.Ny = Ny;
        p.tau = 1.0;
        p.F_body = 1.0e-5;
        p.rho0 = 1.0;
        p.check_poiseuille = true;

        const auto solid = v15::build_poiseuille_mask(Nx, Ny);

        // Warmup AVX2+OMP
        (void)v15::solve_lbm_avx2_omp(p, solid, 16);

        const auto ts0 = Clock::now();
        const auto res_scalar = v15::solve_lbm_scalar(p, solid, n_steps_lbm);
        const auto ts1 = Clock::now();
        const double scalar_ms = elapsed_ms(ts0, ts1);

        const auto tv0 = Clock::now();
        const auto res_avx2 = v15::solve_lbm_avx2_omp(p, solid, n_steps_lbm);
        const auto tv1 = Clock::now();
        const double avx2_ms = elapsed_ms(tv0, tv1);

        const double speedup_x = scalar_ms / std::max(1e-9, avx2_ms);
        const double mlups = (static_cast<double>(Nx * Ny) * static_cast<double>(n_steps_lbm)) /
                             (avx2_ms * 1.0e3);

        double max_ux_diff = 0.0;
        for (std::size_t i = 0; i < res_scalar.ux.size(); ++i) {
            max_ux_diff = std::max(max_ux_diff, std::abs(res_scalar.ux[i] - res_avx2.ux[i]));
        }

        const auto rep = oracle_v6::verify_lbm(p, res_avx2);

        PoiseuilleBenchRow row{};
        row.Nx = Nx;
        row.Ny = Ny;
        row.n_steps = n_steps_lbm;
        row.tau = p.tau;
        row.nu = rep.nu;
        row.scalar_ms = scalar_ms;
        row.avx2_omp_ms = avx2_ms;
        row.speedup_x = speedup_x;
        row.mlups = mlups;
        row.poiseuille_l2_rel = rep.poiseuille_l2_rel;
        row.mass_rel_err = rep.mass_rel_err;
        row.darcy_k = rep.oracle_darcy_k;
        row.scalar_vs_avx2_ux_linf = max_ux_diff;

        const double rho_mean = rep.final_mass / static_cast<double>(Nx * (Ny - 2));
        for (std::size_t y = 0; y < Ny; ++y) {
            row.profile_ux_lbm.push_back(res_avx2.ux[y * Nx + Nx / 2]);
            row.profile_ux_exact.push_back(
                oracle_v6::analytical_poiseuille_ux(y, Ny, p.F_body, rho_mean, rep.nu));
        }

        const bool speed_ok = smoke || (Nx >= 128 ? (row.speedup_x >= 4.0) : (row.speedup_x >= 3.0));
        row.verified = rep.passed && (row.poiseuille_l2_rel < 1e-2) &&
                       (row.mass_rel_err < 1e-12) && (row.scalar_vs_avx2_ux_linf < 1e-12) &&
                       speed_ok;

        if (!row.verified) {
            all_poiseuille_ok = false;
            global_ok = false;
            std::cerr << "LBM POISEUILLE VERIFICATION FAILED for " << Nx << "x" << Ny << ": "
                      << rep.message << " (L2=" << row.poiseuille_l2_rel
                      << ", speedup=" << row.speedup_x << "x, diff=" << max_ux_diff << ")\n";
        }
        poiseuille_rows.push_back(row);

        std::ostringstream s_ms, v_ms, sp_s, ml_s;
        s_ms << std::fixed << std::setprecision(2) << row.scalar_ms << " ms";
        v_ms << std::fixed << std::setprecision(2) << row.avx2_omp_ms << " ms";
        sp_s << std::fixed << std::setprecision(1) << row.speedup_x << "x";
        ml_s << std::fixed << std::setprecision(1) << row.mlups;
        std::cout << std::left
                  << std::setw(10) << (std::to_string(Nx) + "x" + std::to_string(Ny))
                  << std::setw(12) << s_ms.str()
                  << std::setw(12) << v_ms.str()
                  << std::setw(10) << sp_s.str()
                  << std::setw(12) << ml_s.str()
                  << std::scientific << std::setprecision(2)
                  << std::setw(12) << row.poiseuille_l2_rel
                  << std::setw(12) << row.mass_rel_err
                  << (row.verified ? "PASS" : "FAIL") << "\n";
    }

    // ------------------------------------------------------------------------
    // 2. v15b Porous Battery-Electrode Microstructure (128x64, phi ~ 0.65)
    // ------------------------------------------------------------------------
    std::cout << "\n=== v15b Porous Battery-Electrode Microstructure (Darcy Permeability & Tortuosity) ===\n";
    PorousBenchResult porous{};
    {
        oracle_v6::LBMParams pp{};
        pp.Nx = smoke ? 64 : 128;
        pp.Ny = smoke ? 32 : 64;
        pp.tau = 1.0;
        pp.F_body = 1.0e-5;
        pp.rho0 = 1.0;
        pp.check_poiseuille = false;

        const auto solid_por = v15::build_porous_electrode_mask(pp.Nx, pp.Ny);
        const int por_steps = smoke ? 250 : 1000;

        (void)v15::solve_lbm_avx2_omp(pp, solid_por, 16);

        const auto ts0 = Clock::now();
        const auto res_s = v15::solve_lbm_scalar(pp, solid_por, por_steps);
        const auto ts1 = Clock::now();
        const double scalar_ms = elapsed_ms(ts0, ts1);

        const auto tv0 = Clock::now();
        const auto res_v = v15::solve_lbm_avx2_omp(pp, solid_por, por_steps);
        const auto tv1 = Clock::now();
        const double avx2_ms = elapsed_ms(tv0, tv1);

        const auto rep = oracle_v6::verify_lbm(pp, res_v);
        double max_ux_diff = 0.0;
        for (std::size_t i = 0; i < res_s.ux.size(); ++i) {
            max_ux_diff = std::max(max_ux_diff, std::abs(res_s.ux[i] - res_v.ux[i]));
        }

        porous.Nx = pp.Nx;
        porous.Ny = pp.Ny;
        porous.n_steps = por_steps;
        porous.tau = pp.tau;
        porous.nu = rep.nu;
        porous.porosity = rep.porosity;
        porous.scalar_ms = scalar_ms;
        porous.avx2_omp_ms = avx2_ms;
        porous.speedup_x = scalar_ms / std::max(1e-9, avx2_ms);
        porous.mlups = (static_cast<double>(pp.Nx * pp.Ny) * static_cast<double>(por_steps)) /
                       (avx2_ms * 1.0e3);
        porous.mass_rel_err = rep.mass_rel_err;
        porous.darcy_k = rep.oracle_darcy_k;
        porous.tortuosity = rep.oracle_tortuosity;
        porous.min_f = rep.min_f;
        porous.verified = rep.passed && (rep.mass_rel_err < 1e-12) &&
                          (rep.porosity > 0.50 && rep.porosity < 0.80) &&
                          (rep.oracle_darcy_k > 0.0) && (rep.oracle_tortuosity > 1.0) &&
                          (max_ux_diff < 1e-12);

        if (!porous.verified) {
            global_ok = false;
            std::cerr << "POROUS ELECTRODE LBM FAILED: " << rep.message
                      << " (phi=" << rep.porosity << ", k=" << rep.oracle_darcy_k
                      << ", tau_h=" << rep.oracle_tortuosity << ")\n";
        }

        std::cout << "Grid=" << porous.Nx << "x" << porous.Ny
                  << " | Porosity phi=" << std::fixed << std::setprecision(4) << porous.porosity
                  << " | Darcy k=" << std::setprecision(4) << porous.darcy_k
                  << " | Tortuosity=" << std::setprecision(4) << porous.tortuosity
                  << " | Speedup=" << std::setprecision(1) << porous.speedup_x << "x"
                  << " | Mass Err=" << std::scientific << std::setprecision(2) << porous.mass_rel_err
                  << " | Oracle=" << (porous.verified ? "PASS" : "FAIL") << "\n";
    }

    // ------------------------------------------------------------------------
    // 3. v16 Crystal Phonon Dispersion & Acoustic Sound Velocity (65 q-points)
    // ------------------------------------------------------------------------
    std::cout << "\n=== v16 Crystal Phonon Dispersion & Lattice Sound Velocity (65 q-points) ===\n";
    std::cout << std::left
              << std::setw(16) << "Crystal"
              << std::setw(12) << "v_s (m/s)"
              << std::setw(14) << "Ac Max"
              << std::setw(14) << "Opt Min"
              << std::setw(14) << "Band Gap"
              << std::setw(12) << "Eig Err"
              << "Oracle\n";
    std::cout << std::string(88, '-') << "\n";

    const auto crystal_suite = v16::build_phonon_crystal_suite();
    std::vector<PhononBenchRow> phonon_rows;
    bool all_phonon_ok = true;
    const std::size_t n_qpts = 65;

    for (const auto& cp : crystal_suite) {
        const auto tp0 = Clock::now();
        const auto pres = v16::solve_phonon_dispersion(cp, n_qpts);
        const auto tp1 = Clock::now();
        const double runtime_us = elapsed_ms(tp0, tp1) * 1000.0;

        const auto prep = oracle_v6::verify_phonon_dispersion(cp, pres);

        PhononBenchRow row{};
        row.name = cp.name;
        row.is_diatomic = cp.is_diatomic;
        row.m1_amu = cp.m1_amu;
        row.m2_amu = cp.m2_amu;
        row.spring_K_N_m = cp.spring_K_N_m;
        row.lattice_a_A = cp.lattice_a_A;
        row.n_qpts = n_qpts;
        row.runtime_us = runtime_us;
        row.acoustic_max_rad_ps = pres.acoustic_max_rad_ps;
        row.optical_min_rad_ps = pres.optical_min_rad_ps;
        row.optical_max_rad_ps = cp.is_diatomic ? pres.points.front().omega_rad_ps[1]
                                                : pres.acoustic_max_rad_ps;
        row.band_gap_rad_ps = pres.band_gap_rad_ps;
        row.sound_velocity_m_s = pres.sound_velocity_m_s;
        row.debye_temp_K = pres.debye_temp_K;
        row.max_eigenpair_err = prep.max_eigenpair_err;
        row.sound_velocity_rel_err = prep.sound_velocity_rel_err;
        row.min_omega2_rad_ps2 = prep.min_omega2_rad_ps2;

        const double q_max = oracle_v6::PI / cp.lattice_a_A;
        for (const auto& pt : pres.points) {
            row.q_frac.push_back(pt.q_inv_A / q_max);
            row.acoustic_branch.push_back(pt.omega_rad_ps[0]);
            if (cp.is_diatomic) {
                row.optical_branch.push_back(pt.omega_rad_ps[1]);
            }
        }

        row.verified = prep.passed && (prep.max_eigenpair_err < 1e-11) &&
                       (prep.sound_velocity_rel_err < 1e-11) &&
                       (prep.min_omega2_rad_ps2 >= -1e-12);
        if (!row.verified) {
            all_phonon_ok = false;
            global_ok = false;
            std::cerr << "PHONON VERIFICATION FAILED for " << cp.name << ": " << prep.message << "\n";
        }
        phonon_rows.push_back(row);

        std::cout << std::left
                  << std::setw(16) << row.name
                  << std::fixed << std::setprecision(2) << std::setw(12) << row.sound_velocity_m_s
                  << std::setprecision(4) << std::setw(14) << row.acoustic_max_rad_ps
                  << std::setw(14) << row.optical_min_rad_ps
                  << std::setw(14) << row.band_gap_rad_ps
                  << std::scientific << std::setprecision(2) << std::setw(12) << row.max_eigenpair_err
                  << (row.verified ? "PASS" : "FAIL") << "\n";
    }

    if (!smoke) {
        std::ofstream ofs("results/mat_v6_results.json");
        ofs << std::setprecision(12);
        ofs << "{\n";
        ofs << "  \"project\": \"NorthStar-Mat\",\n";
        ofs << "  \"version\": \"6.0.0\",\n";
        ofs << "  \"measured_on_silicon\": true,\n";
        ofs << "  \"gpu_measured\": false,\n";
        ofs << "  \"hardware\": {\n";
        ofs << "    \"arch\": \"x86_64\",\n";
        ofs << "    \"isa\": \"AVX2+FMA\",\n";
        ofs << "    \"omp_threads\": " << omp_threads << "\n";
        ofs << "  },\n";
        ofs << "  \"all_gates_verified\": " << (global_ok ? "true" : "false") << ",\n";

        // v15a Poiseuille
        ofs << "  \"lbm_poiseuille\": {\n";
        ofs << "    \"all_verified\": " << (all_poiseuille_ok ? "true" : "false") << ",\n";
        ofs << "    \"grids\": [\n";
        for (std::size_t i = 0; i < poiseuille_rows.size(); ++i) {
            const auto& r = poiseuille_rows[i];
            ofs << "      {\n";
            ofs << "        \"Nx\": " << r.Nx << ",\n";
            ofs << "        \"Ny\": " << r.Ny << ",\n";
            ofs << "        \"n_steps\": " << r.n_steps << ",\n";
            ofs << "        \"tau\": " << r.tau << ",\n";
            ofs << "        \"nu\": " << r.nu << ",\n";
            ofs << "        \"scalar_ms\": " << r.scalar_ms << ",\n";
            ofs << "        \"avx2_omp_ms\": " << r.avx2_omp_ms << ",\n";
            ofs << "        \"speedup_x\": " << r.speedup_x << ",\n";
            ofs << "        \"mlups\": " << r.mlups << ",\n";
            ofs << "        \"poiseuille_l2_rel\": " << r.poiseuille_l2_rel << ",\n";
            ofs << "        \"mass_rel_err\": " << r.mass_rel_err << ",\n";
            ofs << "        \"darcy_k\": " << r.darcy_k << ",\n";
            ofs << "        \"scalar_vs_avx2_ux_linf\": " << r.scalar_vs_avx2_ux_linf << ",\n";
            ofs << "        \"profile_ux_lbm\": [";
            for (std::size_t k = 0; k < r.profile_ux_lbm.size(); ++k) {
                ofs << r.profile_ux_lbm[k] << (k + 1 < r.profile_ux_lbm.size() ? ", " : "");
            }
            ofs << "],\n";
            ofs << "        \"profile_ux_exact\": [";
            for (std::size_t k = 0; k < r.profile_ux_exact.size(); ++k) {
                ofs << r.profile_ux_exact[k] << (k + 1 < r.profile_ux_exact.size() ? ", " : "");
            }
            ofs << "],\n";
            ofs << "        \"oracle_verified\": " << (r.verified ? "true" : "false") << "\n";
            ofs << "      }" << (i + 1 < poiseuille_rows.size() ? "," : "") << "\n";
        }
        ofs << "    ]\n";
        ofs << "  },\n";

        // v15b Porous Battery-Electrode
        ofs << "  \"lbm_porous_electrode\": {\n";
        ofs << "    \"Nx\": " << porous.Nx << ",\n";
        ofs << "    \"Ny\": " << porous.Ny << ",\n";
        ofs << "    \"n_steps\": " << porous.n_steps << ",\n";
        ofs << "    \"tau\": " << porous.tau << ",\n";
        ofs << "    \"nu\": " << porous.nu << ",\n";
        ofs << "    \"porosity\": " << porous.porosity << ",\n";
        ofs << "    \"scalar_ms\": " << porous.scalar_ms << ",\n";
        ofs << "    \"avx2_omp_ms\": " << porous.avx2_omp_ms << ",\n";
        ofs << "    \"speedup_x\": " << porous.speedup_x << ",\n";
        ofs << "    \"mlups\": " << porous.mlups << ",\n";
        ofs << "    \"mass_rel_err\": " << porous.mass_rel_err << ",\n";
        ofs << "    \"darcy_k\": " << porous.darcy_k << ",\n";
        ofs << "    \"tortuosity\": " << porous.tortuosity << ",\n";
        ofs << "    \"min_f\": " << porous.min_f << ",\n";
        ofs << "    \"oracle_verified\": " << (porous.verified ? "true" : "false") << "\n";
        ofs << "  },\n";

        // v16 Phonon Dispersion
        ofs << "  \"phonon_dispersion\": {\n";
        ofs << "    \"all_verified\": " << (all_phonon_ok ? "true" : "false") << ",\n";
        ofs << "    \"crystals\": [\n";
        for (std::size_t i = 0; i < phonon_rows.size(); ++i) {
            const auto& r = phonon_rows[i];
            ofs << "      {\n";
            ofs << "        \"name\": \"" << r.name << "\",\n";
            ofs << "        \"is_diatomic\": " << (r.is_diatomic ? "true" : "false") << ",\n";
            ofs << "        \"m1_amu\": " << r.m1_amu << ",\n";
            ofs << "        \"m2_amu\": " << r.m2_amu << ",\n";
            ofs << "        \"spring_K_N_m\": " << r.spring_K_N_m << ",\n";
            ofs << "        \"lattice_a_A\": " << r.lattice_a_A << ",\n";
            ofs << "        \"n_qpts\": " << r.n_qpts << ",\n";
            ofs << "        \"runtime_us\": " << r.runtime_us << ",\n";
            ofs << "        \"acoustic_max_rad_ps\": " << r.acoustic_max_rad_ps << ",\n";
            ofs << "        \"optical_min_rad_ps\": " << r.optical_min_rad_ps << ",\n";
            ofs << "        \"optical_max_rad_ps\": " << r.optical_max_rad_ps << ",\n";
            ofs << "        \"band_gap_rad_ps\": " << r.band_gap_rad_ps << ",\n";
            ofs << "        \"sound_velocity_m_s\": " << r.sound_velocity_m_s << ",\n";
            ofs << "        \"debye_temp_K\": " << r.debye_temp_K << ",\n";
            ofs << "        \"max_eigenpair_err\": " << r.max_eigenpair_err << ",\n";
            ofs << "        \"sound_velocity_rel_err\": " << r.sound_velocity_rel_err << ",\n";
            ofs << "        \"min_omega2_rad_ps2\": " << r.min_omega2_rad_ps2 << ",\n";
            ofs << "        \"q_frac\": [";
            for (std::size_t k = 0; k < r.q_frac.size(); ++k) {
                ofs << r.q_frac[k] << (k + 1 < r.q_frac.size() ? ", " : "");
            }
            ofs << "],\n";
            ofs << "        \"acoustic_branch\": [";
            for (std::size_t k = 0; k < r.acoustic_branch.size(); ++k) {
                ofs << r.acoustic_branch[k] << (k + 1 < r.acoustic_branch.size() ? ", " : "");
            }
            ofs << "],\n";
            ofs << "        \"optical_branch\": [";
            for (std::size_t k = 0; k < r.optical_branch.size(); ++k) {
                ofs << r.optical_branch[k] << (k + 1 < r.optical_branch.size() ? ", " : "");
            }
            ofs << "],\n";
            ofs << "        \"oracle_verified\": " << (r.verified ? "true" : "false") << "\n";
            ofs << "      }" << (i + 1 < phonon_rows.size() ? "," : "") << "\n";
        }
        ofs << "    ]\n";
        ofs << "  }\n";
        ofs << "}\n";
        ofs.close();
        std::cout << "\nWrote verified results to results/mat_v6_results.json\n";
    }

    return global_ok ? 0 : 1;
}
