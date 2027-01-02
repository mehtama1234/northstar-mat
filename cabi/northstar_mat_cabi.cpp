#include "northstar_mat_cabi.h"

#include "../oracle/md_oracle.hpp"
#include "../oracle/mat_v3_oracle.hpp"
#include "../oracle/mat_v4_oracle.hpp"
#include "../oracle/mat_v5_oracle.hpp"
#include "../oracle/mat_v6_oracle.hpp"
#include "../oracle/mat_v7_oracle.hpp"
#include "../oracle/mat_v8_oracle.hpp"
#include "../oracle/mat_v9_oracle.hpp"
#include "../oracle/mat_v10_oracle.hpp"
#include "../solvers/v2_avx2_omp_md.hpp"
#include "../solvers/v7_avx2_ewald.hpp"
#include "../solvers/v11_cineb_barrier.hpp"
#include "../solvers/v13_cahn_hilliard.hpp"
#include "../solvers/v15_lbm_porous_electrode.hpp"
#include "../solvers/v16_phonon_dispersion.hpp"
#include "../solvers/v17_tight_binding_dos.hpp"
#include "../solvers/v18_negf_transport.hpp"
#include "../solvers/v19_dfn_battery_cell.hpp"
#include "../solvers/v20_kubo_optical.hpp"
#include "../solvers/v21_boltzmann_thermoelectric.hpp"
#include "../solvers/v22_percolation_rrn_3d.hpp"
#include "../solvers/v23_ferroelectric_lgd.hpp"
#include "../solvers/v24_nernst_planck_scl.hpp"

#include <cmath>
#include <cstddef>
#include <random>
#include <vector>

using namespace northstar::mat;

namespace {

oracle::AtomSystem build_cabi_md_512(oracle::ForceParams& p) {
    const double spacing = 3.6;
    const int n_side = 8; // 8^3 = 512 atoms
    const std::size_t actual_N = 512;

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

} // namespace

extern "C" {

NS_MAT_API const char* ns_mat_version(void) {
    return "10.0.0";
}

NS_MAT_API int ns_mat_abi_version(void) {
    return 10;
}

NS_MAT_API int ns_mat_md_step_512(double dt_fs,
                                  int n_steps,
                                  double* out_potential_eV,
                                  double* out_kinetic_eV,
                                  double* out_rel_energy_drift) {
    if (!std::isfinite(dt_fs) || dt_fs <= 0.0 || dt_fs > 5.0 || n_steps <= 0) {
        return -1;
    }
    try {
        oracle::ForceParams p{};
        oracle::AtomSystem sys = build_cabi_md_512(p);

        const oracle::ForceResult f0 = v2::compute_forces(sys, p);
        const double ke0 = oracle::compute_kinetic_energy(sys);
        const double e0 = f0.potential_energy + ke0;

        (void)v2::run_nve(sys, p, dt_fs, n_steps, 1.0);

        const oracle::ForceResult f1 = v2::compute_forces(sys, p);
        const double ke1 = oracle::compute_kinetic_energy(sys);
        const double e1 = f1.potential_energy + ke1;
        const double rel_drift = std::abs(e1 - e0) / std::max(1.0, std::abs(e0));

        if (out_potential_eV != nullptr) *out_potential_eV = f1.potential_energy;
        if (out_kinetic_eV != nullptr) *out_kinetic_eV = ke1;
        if (out_rel_energy_drift != nullptr) *out_rel_energy_drift = rel_drift;
        return 0;
    } catch (...) {
        return -99;
    }
}

NS_MAT_API int ns_mat_ewald_madelung(int reps,
                                     double* out_madelung,
                                     double* out_abs_err) {
    if (reps < 2 || reps > 6) {
        return -1;
    }
    try {
        const double nacl_a = 5.64;
        const oracle::AtomSystem nacl = v7::build_nacl_rocksalt_lattice(reps, nacl_a, false);
        oracle_v3::EwaldParams ep{};
        ep.box_L = static_cast<double>(reps) * nacl_a;
        ep.r_cut = 5.4;
        ep.alpha = 4.6 / ep.r_cut;
        ep.k_max = 14;
        ep.eps_r = 1.0;

        v7::AVX2EwaldEngine eng;
        oracle_v3::EwaldResult res;
        eng.compute_ewald(nacl, ep, res);

        const double madelung =
            -2.0 * (0.5 * nacl_a) * res.potential_energy /
            (oracle::K_COULOMB_EV_A * static_cast<double>(nacl.N));
        const double abs_err = std::abs(madelung - oracle_v3::MADELUNG_NACL_EXACT);

        if (out_madelung != nullptr) *out_madelung = madelung;
        if (out_abs_err != nullptr) *out_abs_err = abs_err;
        return 0;
    } catch (...) {
        return -99;
    }
}

NS_MAT_API int ns_mat_cineb_barrier(int electrolyte_id,
                                    double* out_barrier_eV,
                                    double* out_saddle_grad_linf) {
    if (electrolyte_id < 0 || electrolyte_id > 2) {
        return -1;
    }
    try {
        auto suite = v11::build_electrolyte_pes_suite();
        const auto& pes = suite[static_cast<std::size_t>(electrolyte_id)].pes;
        const auto res = v11::solve_cineb_fire(pes, 17, 2.0, 150, 4000, 1e-9);
        const auto ver = oracle_v4::verify_cineb(pes, res);
        if (!ver.passed) {
            return -2;
        }
        if (out_barrier_eV != nullptr) *out_barrier_eV = res.barrier_eV;
        if (out_saddle_grad_linf != nullptr) *out_saddle_grad_linf = ver.saddle_grad_linf;
        return 0;
    } catch (...) {
        return -99;
    }
}

NS_MAT_API int ns_mat_cahn_hilliard_step(int N,
                                         double dx,
                                         double eps,
                                         double mobility,
                                         double dt,
                                         int n_steps,
                                         double* c_inout,
                                         double* out_free_energy,
                                         double* out_mean_c) {
    if (N < 8 || c_inout == nullptr || n_steps <= 0 ||
        !std::isfinite(dx) || dx <= 0.0 ||
        !std::isfinite(eps) || eps <= 0.0 ||
        !std::isfinite(mobility) || mobility <= 0.0 ||
        !std::isfinite(dt) || dt <= 0.0) {
        return -1;
    }
    try {
        const std::size_t uN = static_cast<std::size_t>(N);
        const std::size_t M = uN * uN;
        std::vector<double> c_vec(M);
        for (std::size_t i = 0; i < M; ++i) {
            if (!std::isfinite(c_inout[i])) {
                return -2;
            }
            c_vec[i] = c_inout[i];
        }

        oracle_v5::CahnHilliardParams p{};
        p.N = uN;
        p.dx = dx;
        p.eps = eps;
        p.mobility = mobility;
        p.dt = dt;

        const auto traj = v13::solve_cahn_hilliard_avx2_omp(p, std::move(c_vec), n_steps, n_steps);
        const auto& cf = traj.snapshots.back();
        const auto st = oracle_v5::compute_ch_stats(p, cf);

        for (std::size_t i = 0; i < M; ++i) {
            c_inout[i] = cf[i];
        }
        if (out_free_energy != nullptr) *out_free_energy = st.free_energy;
        if (out_mean_c != nullptr) *out_mean_c = st.mean;
        return 0;
    } catch (...) {
        return -99;
    }
}

NS_MAT_API int ns_mat_lbm_poiseuille(int Nx,
                                     int Ny,
                                     double tau,
                                     double F_body,
                                     int n_steps,
                                     double* out_l2_rel_err,
                                     double* out_mass_rel_err,
                                     double* out_darcy_k) {
    if (Nx < 8 || Ny < 8 || n_steps <= 0 ||
        !std::isfinite(tau) || tau <= 0.5 ||
        !std::isfinite(F_body) || F_body <= 0.0) {
        return -1;
    }
    try {
        oracle_v6::LBMParams p{};
        p.Nx = static_cast<std::size_t>(Nx);
        p.Ny = static_cast<std::size_t>(Ny);
        p.tau = tau;
        p.F_body = F_body;
        p.rho0 = 1.0;
        p.check_poiseuille = true;

        const auto solid = v15::build_poiseuille_mask(p.Nx, p.Ny);
        const auto res = v15::solve_lbm_avx2_omp(p, solid, n_steps);
        const auto rep = oracle_v6::verify_lbm(p, res);
        if (!rep.passed) {
            return -2;
        }
        if (out_l2_rel_err != nullptr) *out_l2_rel_err = rep.poiseuille_l2_rel;
        if (out_mass_rel_err != nullptr) *out_mass_rel_err = rep.mass_rel_err;
        if (out_darcy_k != nullptr) *out_darcy_k = rep.oracle_darcy_k;
        return 0;
    } catch (...) {
        return -99;
    }
}

NS_MAT_API int ns_mat_phonon_dispersion(int crystal_id,
                                        int n_qpts,
                                        double* out_sound_velocity_m_s,
                                        double* out_band_gap_rad_ps,
                                        double* out_max_eig_err) {
    if (crystal_id < 0 || crystal_id > 2 || n_qpts < 2) {
        return -1;
    }
    try {
        const auto suite = v16::build_phonon_crystal_suite();
        const auto& p = suite[static_cast<std::size_t>(crystal_id)];
        const auto res = v16::solve_phonon_dispersion(p, static_cast<std::size_t>(n_qpts));
        const auto rep = oracle_v6::verify_phonon_dispersion(p, res);
        if (!rep.passed) {
            return -2;
        }
        if (out_sound_velocity_m_s != nullptr) *out_sound_velocity_m_s = res.sound_velocity_m_s;
        if (out_band_gap_rad_ps != nullptr) *out_band_gap_rad_ps = res.band_gap_rad_ps;
        if (out_max_eig_err != nullptr) *out_max_eig_err = rep.max_eigenpair_err;
        return 0;
    } catch (...) {
        return -99;
    }
}

NS_MAT_API int ns_mat_tight_binding_v17(int material_id,
                                        int dos_nk,
                                        double* out_gap_eV,
                                        double* out_metric,
                                        double* out_max_eig_err) {
    if (material_id < 0 || material_id > 3 || dos_nk < 4 || dos_nk > 512) {
        return -1;
    }
    try {
        if (material_id == 0) {
            oracle_v7::GrapheneParams gp{};
            gp.dos_nk = static_cast<std::size_t>(dos_nk);
            const auto res = v17::solve_graphene_avx2_omp(gp, 30);
            const auto rep = oracle_v7::verify_graphene(gp, res);
            if (!rep.passed) return -2;
            if (out_gap_eV != nullptr) *out_gap_eV = rep.dirac_gap_K_eV;
            if (out_metric != nullptr) *out_metric = res.fermi_velocity_m_s;
            if (out_max_eig_err != nullptr) *out_max_eig_err = rep.max_eigenpair_err;
            return 0;
        }
        if (material_id == 1 || material_id == 2) {
            oracle_v7::SSHParams sp{};
            sp.t1_eV = (material_id == 1) ? 1.4 : 0.6;
            sp.t2_eV = (material_id == 1) ? 0.6 : 1.4;
            sp.n_kpts = std::max<std::size_t>(64, static_cast<std::size_t>(dos_nk));
            sp.open_cells = 24;
            const auto res = v17::solve_ssh_chain(sp);
            const auto rep = oracle_v7::verify_ssh(sp, res);
            if (!rep.passed) return -2;
            if (out_gap_eV != nullptr) *out_gap_eV = res.band_gap_eV;
            if (out_metric != nullptr) *out_metric = res.zak_phase_rad;
            if (out_max_eig_err != nullptr) *out_max_eig_err = rep.max_eigenpair_err;
            return 0;
        }
        oracle_v7::SiliconSP3Params sip{};
        sip.dos_nk = std::min<std::size_t>(24, static_cast<std::size_t>(dos_nk));
        const auto res = v17::solve_silicon_sp3_omp(sip, 24);
        const auto rep = oracle_v7::verify_silicon_sp3(sip, res);
        if (!rep.passed) return -2;
        if (out_gap_eV != nullptr) *out_gap_eV = res.indirect_gap_eV;
        if (out_metric != nullptr) *out_metric = res.direct_gap_gamma_eV;
        if (out_max_eig_err != nullptr) *out_max_eig_err = rep.max_eigenpair_err;
        return 0;
    } catch (...) {
        return -99;
    }
}

NS_MAT_API int ns_mat_negf_transport_v18(int device_id,
                                         int n_energy,
                                         double* out_peak_T,
                                         double* out_dyson_err,
                                         double* out_extra) {
    if (device_id < 0 || device_id > 3 || n_energy < 16 || n_energy > 16384) {
        return -1;
    }
    try {
        const std::size_t ne = static_cast<std::size_t>(n_energy);
        if (device_id == 0) {
            const auto p = v18::build_pristine_1d_wire_params(16, 1.0);
            const auto res = v18::solve_negf_1d_omp(p, ne);
            const auto rep = oracle_v7::verify_negf_1d(p, res);
            if (!rep.passed) return -2;
            if (out_peak_T != nullptr) *out_peak_T = res.peak_resonance_T;
            if (out_dyson_err != nullptr) *out_dyson_err = rep.max_dyson_err;
            if (out_extra != nullptr) *out_extra = rep.max_exact_err;
            return 0;
        }
        if (device_id == 1) {
            const auto p = v18::build_symmetric_rtd_params();
            const auto res = v18::solve_negf_1d_omp(p, ne);
            const auto rep = oracle_v7::verify_negf_1d(p, res);
            const auto iv = v18::compute_rtd_iv_curve(p, res.peak_resonance_E_eV, 77, 3.8);
            if (!rep.passed || !oracle_v7::verify_negf_rtd_iv(iv)) return -2;
            if (out_peak_T != nullptr) *out_peak_T = res.peak_resonance_T;
            if (out_dyson_err != nullptr) *out_dyson_err = rep.max_dyson_err;
            if (out_extra != nullptr) *out_extra = iv.pvr;
            return 0;
        }
        const bool has_defect = (device_id == 3);
        const auto p = v18::build_ribbon_params(has_defect);
        const auto res = v18::solve_negf_ribbon_omp(p, ne);
        const auto rep = oracle_v7::verify_negf_ribbon(p, res);
        if (!rep.passed) return -2;
        double max_T = 0.0;
        for (double t : res.T_grid) max_T = std::max(max_T, t);
        if (out_peak_T != nullptr) *out_peak_T = max_T;
        if (out_dyson_err != nullptr) *out_dyson_err = rep.max_dyson_err;
        if (out_extra != nullptr) *out_extra = has_defect ? rep.max_unitarity_err : rep.max_exact_err;
        return 0;
    } catch (...) {
        return -99;
    }
}

NS_MAT_API int ns_mat_dfn_battery_v19(double c_rate,
                                      double temp_K,
                                      int n_steps,
                                      double* out_v_avg_V,
                                      double* out_spec_energy_Wh_kg,
                                      double* out_mass_rel_err) {
    if (!std::isfinite(c_rate) || c_rate < 0.0 || c_rate > 20.0 ||
        !std::isfinite(temp_K) || temp_K < 250.0 || temp_K > 360.0 ||
        n_steps < 10 || n_steps > 10000) {
        return -1;
    }
    try {
        oracle_v8::DFNCellParams p{};
        p.C_rate = c_rate;
        p.T_K = temp_K;
        p.n_steps = static_cast<std::size_t>(n_steps);
        const auto res = v19::solve_dfn_discharge(p);
        const auto rep = oracle_v8::verify_dfn_cell(p, res);
        if (!rep.passed) return -2;
        if (out_v_avg_V != nullptr) *out_v_avg_V = res.V_avg_V;
        if (out_spec_energy_Wh_kg != nullptr) *out_spec_energy_Wh_kg = res.specific_energy_Wh_kg;
        if (out_mass_rel_err != nullptr) {
            *out_mass_rel_err = std::max(rep.final_mass_rel_err, rep.max_history_mass_rel_err);
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

NS_MAT_API int ns_mat_kubo_optical_v20(double gap_eV,
                                       int nk,
                                       int n_omega,
                                       double* out_metric,
                                       double* out_kk_err,
                                       double* out_f_sum_err) {
    if (!std::isfinite(gap_eV) || gap_eV < 0.0 || gap_eV > 6.0 ||
        nk < 16 || nk > 512 || n_omega < 32 || n_omega > 1024) {
        return -1;
    }
    try {
        oracle_v8::KuboOpticalParams p{};
        p.gap_eV = gap_eV;
        p.nk = static_cast<std::size_t>(nk);
        p.n_omega = static_cast<std::size_t>(n_omega);
        const auto res = v20::solve_kubo_avx2_omp(p);
        const auto rep = oracle_v8::verify_kubo_optical(p, res);
        if (!rep.passed) return -2;
        if (out_metric != nullptr) {
            *out_metric = (gap_eV == 0.0) ? res.plateau_mean : res.onset_energy_eV;
        }
        if (out_kk_err != nullptr) *out_kk_err = rep.max_kk_err;
        if (out_f_sum_err != nullptr) *out_f_sum_err = rep.f_sum_rel_err;
        return 0;
    } catch (...) {
        return -99;
    }
}

NS_MAT_API int ns_mat_thermoelectric_bte_v21(double mu_eV,
                                             double temp_K,
                                             double* out_sigma_S_m,
                                             double* out_seebeck_uV_K,
                                             double* out_kappa_e_W_mK,
                                             double* out_ZT) {
    if (!std::isfinite(mu_eV) || mu_eV < -2.0 || mu_eV > 5.0 ||
        !std::isfinite(temp_K) || temp_K < 50.0 || temp_K > 1500.0) {
        return -1;
    }
    try {
        oracle_v9::BTEThermoelectricParams p{};
        p.mu_eV = mu_eV;
        p.T_K = temp_K;
        const auto res = v21::solve_bte_point(p, 32);
        const auto rep = oracle_v9::verify_bte_point(p, res, false);
        if (!rep.passed) return -2;
        if (out_sigma_S_m != nullptr) *out_sigma_S_m = res.sigma_S_m;
        if (out_seebeck_uV_K != nullptr) *out_seebeck_uV_K = res.seebeck_V_K * 1.0e6;
        if (out_kappa_e_W_mK != nullptr) *out_kappa_e_W_mK = res.kappa_e_W_mK;
        if (out_ZT != nullptr) *out_ZT = res.ZT;
        return 0;
    } catch (...) {
        return -99;
    }
}

NS_MAT_API int ns_mat_percolation_rrn_v22(int n_side,
                                          double p_ceramic,
                                          double* out_sigma_eff_mS_cm,
                                          double* out_kirchhoff_err,
                                          double* out_balance_err) {
    if (n_side < 4 || n_side > 48 ||
        !std::isfinite(p_ceramic) || p_ceramic < 0.0 || p_ceramic > 1.0) {
        return -1;
    }
    try {
        oracle_v9::RRNParams p{};
        p.Nx = static_cast<std::size_t>(n_side);
        p.Ny = static_cast<std::size_t>(n_side);
        p.Nz = static_cast<std::size_t>(n_side);
        p.p_ceramic = p_ceramic;
        p.cg_tol = 1.0e-14;
        const auto res = v22::solve_rrn_avx2(p);
        const auto rep = oracle_v9::verify_rrn_3d(p, res);
        if (!rep.passed) return -2;
        if (out_sigma_eff_mS_cm != nullptr) *out_sigma_eff_mS_cm = res.sigma_eff_mS_cm;
        if (out_kirchhoff_err != nullptr) *out_kirchhoff_err = rep.kirchhoff_rel_linf;
        if (out_balance_err != nullptr) *out_balance_err = rep.current_balance_rel_err;
        return 0;
    } catch (...) {
        return -99;
    }
}

NS_MAT_API int ns_mat_lgd_ferroelectric(int material_id,
                                        double temp_K,
                                        double stress_MPa,
                                        double* out_Pr_C_m2,
                                        double* out_Ec_MV_m,
                                        double* out_loop_area_MJ_m3,
                                        double* out_max_residual) {
    if (material_id < 0 || material_id > 2 ||
        !std::isfinite(temp_K) || temp_K < 50.0 ||
        !std::isfinite(stress_MPa) || std::abs(stress_MPa) > 500.0) {
        return -1;
    }
    try {
        auto suite = v23::build_ferroelectric_suite();
        auto p = suite[static_cast<std::size_t>(material_id)];
        if (temp_K > p.T_c_K - 10.0) {
            return -1;
        }
        p.T_K = temp_K;
        const auto res = v23::solve_lgd_hysteresis(p, 1000, 2.5, stress_MPa);
        const auto rep = oracle_v10::verify_lgd_hysteresis(p, res);
        if (!rep.passed) return -2;
        if (out_Pr_C_m2 != nullptr) *out_Pr_C_m2 = res.Pr_meas_C_m2;
        if (out_Ec_MV_m != nullptr) *out_Ec_MV_m = res.Ec_meas_MV_m;
        if (out_loop_area_MJ_m3 != nullptr) *out_loop_area_MJ_m3 = res.loop_area_MJ_m3;
        if (out_max_residual != nullptr) *out_max_residual = rep.max_dF_dP_residual;
        return 0;
    } catch (...) {
        return -99;
    }
}

NS_MAT_API int ns_mat_nernst_planck_scl(int electrolyte_id,
                                        double phi0_V,
                                        double steric_nu,
                                        double temp_K,
                                        double* out_lambda_D_nm,
                                        double* out_surface_charge_C_m2,
                                        double* out_poisson_res,
                                        double* out_charge_bal_err) {
    if (electrolyte_id < 0 || electrolyte_id > 1 ||
        !std::isfinite(phi0_V) || std::abs(phi0_V) > 1.5 ||
        !std::isfinite(steric_nu) || steric_nu < 0.0 || steric_nu > 0.90 ||
        !std::isfinite(temp_K) || temp_K < 200.0 || temp_K > 600.0) {
        return -1;
    }
    try {
        const auto p = (electrolyte_id == 0)
            ? v24::make_llzo_params(phi0_V, steric_nu, temp_K)
            : v24::make_lpscl_params(phi0_V, steric_nu, temp_K);
        const auto res = v24::solve_npp_scl_1d(p);
        const auto rep = oracle_v10::verify_npp_scl_1d(p, res);
        if (!rep.passed) return -2;
        if (out_lambda_D_nm != nullptr) *out_lambda_D_nm = res.lambda_D_nm;
        if (out_surface_charge_C_m2 != nullptr) *out_surface_charge_C_m2 = res.surface_charge_C_m2;
        if (out_poisson_res != nullptr) *out_poisson_res = rep.oracle_poisson_linf;
        if (out_charge_bal_err != nullptr) *out_charge_bal_err = rep.oracle_charge_balance;
        return 0;
    } catch (...) {
        return -99;
    }
}

} // extern "C"
