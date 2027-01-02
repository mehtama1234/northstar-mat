#ifndef NORTHSTAR_MAT_CABI_H
#define NORTHSTAR_MAT_CABI_H

#ifdef __cplusplus
extern "C" {
#endif

#if defined(__GNUC__) || defined(__clang__)
#define NS_MAT_API __attribute__((visibility("default")))
#else
#define NS_MAT_API
#endif

/* Returns semantic version string ("10.0.0"). */
NS_MAT_API const char* ns_mat_version(void);

/* Returns integer ABI version (10). */
NS_MAT_API int ns_mat_abi_version(void);

/*
 * Runs an N=512 periodic ionic NVE Molecular Dynamics trajectory using the
 * v2 AVX2+FMA+OpenMP Verlet engine.
 * Returns 0 on success, non-zero on invalid arguments or verification failure.
 */
NS_MAT_API int ns_mat_md_step_512(double dt_fs,
                                  int n_steps,
                                  double* out_potential_eV,
                                  double* out_kinetic_eV,
                                  double* out_rel_energy_drift);

/*
 * Computes the 3D Smooth Ewald NaCl rock-salt Madelung constant on a
 * (reps x reps x reps) cubic supercell (reps >= 2, recommended reps = 2).
 * Returns 0 on success, non-zero on invalid arguments.
 */
NS_MAT_API int ns_mat_ewald_madelung(int reps,
                                     double* out_madelung,
                                     double* out_abs_err);

/*
 * Runs v11 Climbing-Image NEB + FIRE to find the exact index-1 transition-state
 * saddle and Li+ migration barrier for a solid-state electrolyte:
 *   electrolyte_id = 0: Li7La3Zr2O12 (LLZO Garnet)
 *   electrolyte_id = 1: Li6PS5Cl (Sulfide Argyrodite)
 *   electrolyte_id = 2: Li3YCl6 (Halide)
 * Returns 0 on success, non-zero on invalid arguments or oracle failure.
 */
NS_MAT_API int ns_mat_cineb_barrier(int electrolyte_id,
                                    double* out_barrier_eV,
                                    double* out_saddle_grad_linf);

/*
 * Advances a periodic N x N 2D Cahn-Hilliard concentration field in-place
 * using the v13 AVX2+FMA+OpenMP phase-field solver for n_steps macro-steps.
 * c_inout must point to at least N * N doubles (row-major).
 * Returns 0 on success, non-zero on invalid arguments.
 */
NS_MAT_API int ns_mat_cahn_hilliard_step(int N,
                                         double dx,
                                         double eps,
                                         double mobility,
                                         double dt,
                                         int n_steps,
                                         double* c_inout,
                                         double* out_free_energy,
                                         double* out_mean_c);

/*
 * Runs the v15 AVX2+FMA+OpenMP D2Q9 BGK Lattice Boltzmann solver on a 2D
 * Poiseuille channel (Nx x Ny) for n_steps and verifies against Oracle v6.
 * Returns 0 on success, non-zero on invalid arguments or verification failure.
 */
NS_MAT_API int ns_mat_lbm_poiseuille(int Nx,
                                     int Ny,
                                     double tau,
                                     double F_body,
                                     int n_steps,
                                     double* out_l2_rel_err,
                                     double* out_mass_rel_err,
                                     double* out_darcy_k);

/*
 * Computes 1D crystal phonon dispersion across n_qpts Brillouin-zone points
 * using the v16 Hermitian dynamical-matrix engine and verifies against Oracle v6:
 *   crystal_id = 0: Monatomic Ar
 *   crystal_id = 1: Diatomic NaCl
 *   crystal_id = 2: Diatomic LiCl
 * Returns 0 on success, non-zero on invalid arguments or verification failure.
 */
NS_MAT_API int ns_mat_phonon_dispersion(int crystal_id,
                                        int n_qpts,
                                        double* out_sound_velocity_m_s,
                                        double* out_band_gap_rad_ps,
                                        double* out_max_eig_err);

/*
 * Computes tight-binding electronic band structure, DOS, and topological
 * invariants using the v17 OpenMP+AVX2 engine and verifies against Oracle v7:
 *   material_id = 0: 2D Graphene honeycomb (out_gap_eV=Dirac gap, out_metric=v_F m/s)
 *   material_id = 1: 1D SSH Trivial (out_gap_eV=gap, out_metric=Zak phase rad)
 *   material_id = 2: 1D SSH Topological (out_gap_eV=gap, out_metric=Zak phase rad)
 *   material_id = 3: 3D Diamond-Cubic Si sp3 (out_gap_eV=indirect gap, out_metric=direct gap)
 * Returns 0 on success, non-zero on invalid arguments or verification failure.
 */
NS_MAT_API int ns_mat_tight_binding_v17(int material_id,
                                        int dos_nk,
                                        double* out_gap_eV,
                                        double* out_metric,
                                        double* out_max_eig_err);

/*
 * Computes Non-Equilibrium Green's Function (NEGF) ballistic quantum transport
 * using the v18 OpenMP engine and verifies against Oracle v7:
 *   device_id = 0: 1D Pristine ballistic wire (out_peak_T=1.0, out_extra=max|T-1|)
 *   device_id = 1: 1D Symmetric RTD (out_peak_T=T(E_r), out_extra=NDR PVR)
 *   device_id = 2: 2D Pristine nanoribbon W=4,L=8 (out_peak_T=4.0, out_extra=step_err)
 *   device_id = 3: 2D Defect nanoribbon W=4,L=8 (out_peak_T=max T, out_extra=unitarity_err)
 * Returns 0 on success, non-zero on invalid arguments or verification failure.
 */
NS_MAT_API int ns_mat_negf_transport_v18(int device_id,
                                         int n_energy,
                                         double* out_peak_T,
                                         double* out_dyson_err,
                                         double* out_extra);

/*
 * Runs the v19 Pseudo-2D (DFN) spherical solid-phase diffusion + Butler-Volmer
 * Li-ion cell solver (N_r=64 Crank-Nicolson) and verifies against Oracle v8:
 *   c_rate >= 0.0 (0.0 => OCV equilibrium, e.g. 0.5, 1.0, 2.0, 3.0, 5.0)
 *   temp_K in [250.0, 360.0], n_steps in [10, 10000]
 * Returns 0 on success, non-zero on invalid arguments or verification failure.
 */
NS_MAT_API int ns_mat_dfn_battery_v19(double c_rate,
                                      double temp_K,
                                      int n_steps,
                                      double* out_v_avg_V,
                                      double* out_spec_energy_Wh_kg,
                                      double* out_mass_rel_err);

/*
 * Runs the v20 AVX2+OpenMP Kubo-Greenwood optical conductivity & Kramers-Kronig
 * dielectric spectrum solver and verifies against Oracle v8:
 *   gap_eV == 0.0: 2D Graphene (out_metric = plateau mean sigma/sigma0)
 *   gap_eV > 0.0:  2D Gapped Dirac/TMD (out_metric = optical onset energy eV)
 * Returns 0 on success, non-zero on invalid arguments or verification failure.
 */
NS_MAT_API int ns_mat_kubo_optical_v20(double gap_eV,
                                       int nk,
                                       int n_omega,
                                       double* out_metric,
                                       double* out_kk_err,
                                       double* out_f_sum_err);

/*
 * Evaluates the v21 Semi-Classical Boltzmann Transport Thermoelectric model
 * (Bi2Te3-class, E_g=0.15 eV, kappa_L=1.2 W/(m*K)) and verifies against Oracle v9:
 *   mu_eV in [-2.0, 5.0], temp_K in [50.0, 1500.0]
 * Returns 0 on success, non-zero on invalid arguments or verification failure.
 */
NS_MAT_API int ns_mat_thermoelectric_bte_v21(double mu_eV,
                                             double temp_K,
                                             double* out_sigma_S_m,
                                             double* out_seebeck_uV_K,
                                             double* out_kappa_e_W_mK,
                                             double* out_ZT);

/*
 * Solves the v22 AVX2+FMA 3D Percolation Random-Resistor-Network composite
 * ceramic/polymer electrolyte (n_side x n_side x n_side) via Jacobi-PCG and
 * verifies Kirchhoff conservation, current balance, and Wiener bounds against Oracle v9:
 *   n_side in [4, 48], p_ceramic in [0.0, 1.0]
 * Returns 0 on success, non-zero on invalid arguments or verification failure.
 */
NS_MAT_API int ns_mat_percolation_rrn_v22(int n_side,
                                          double p_ceramic,
                                          double* out_sigma_eff_mS_cm,
                                          double* out_kirchhoff_err,
                                          double* out_balance_err);

/*
 * Solves the v23 Ferroelectric LGD Hysteresis & Piezoelectric Coupling model
 * and verifies equilibrium residual, analytical Pr/Ec, dissipation positivity,
 * and piezoelectric strain against Oracle v10:
 *   material_id = 0: PZT-5H, 1: BaTiO3, 2: HZO
 *   temp_K in [50.0, T_c - 10.0], stress_MPa in [-500.0, 500.0]
 * Returns 0 on success, non-zero on invalid arguments or verification failure.
 */
NS_MAT_API int ns_mat_lgd_ferroelectric(int material_id,
                                        double temp_K,
                                        double stress_MPa,
                                        double* out_Pr_C_m2,
                                        double* out_Ec_MV_m,
                                        double* out_loop_area_MJ_m3,
                                        double* out_max_residual);

/*
 * Solves the v24 Solid-State Electrolyte Nernst-Planck-Poisson Space-Charge Layer
 * (Gouy-Chapman limit when steric_nu == 0.0, Bikerman steric when steric_nu > 0.0)
 * and verifies Poisson residual, charge balance, Debye length, and Gouy-Chapman /
 * steric bounds against Oracle v10:
 *   electrolyte_id = 0: LLZO (eps_r=60), 1: LPSCl (eps_r=15)
 *   phi0_V in [-1.5, 1.5], steric_nu in [0.0, 0.90], temp_K in [200.0, 600.0]
 * Returns 0 on success, non-zero on invalid arguments or verification failure.
 */
NS_MAT_API int ns_mat_nernst_planck_scl(int electrolyte_id,
                                        double phi0_V,
                                        double steric_nu,
                                        double temp_K,
                                        double* out_lambda_D_nm,
                                        double* out_surface_charge_C_m2,
                                        double* out_poisson_res,
                                        double* out_charge_bal_err);

#ifdef __cplusplus
}
#endif

#endif /* NORTHSTAR_MAT_CABI_H */
