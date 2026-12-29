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

/* Returns semantic version string ("6.0.0"). */
NS_MAT_API const char* ns_mat_version(void);

/* Returns integer ABI version (6). */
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

#ifdef __cplusplus
}
#endif

#endif /* NORTHSTAR_MAT_CABI_H */
