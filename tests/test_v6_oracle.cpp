#include "../oracle/mat_v6_oracle.hpp"
#include "../solvers/v15_lbm_porous_electrode.hpp"
#include "../solvers/v16_phonon_dispersion.hpp"

#include <cmath>
#include <complex>
#include <cstddef>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace northstar::mat;
using namespace northstar::mat::oracle_v6;

int main() {
    int passed = 0;
    int total = 0;

    auto check = [&](const std::string& name, bool cond) {
        ++total;
        if (cond) {
            ++passed;
            std::cout << "[PASS] " << name << "\n";
        } else {
            std::cout << "[FAIL] " << name << "\n";
        }
    };

    // ------------------------------------------------------------------------
    // A. D2Q9 Lattice Boltzmann (LBM) Porous-Electrode Oracle Tests (T01-T09)
    // ------------------------------------------------------------------------
    {
        LBMParams p{};
        p.Nx = 32;
        p.Ny = 16;
        p.tau = 1.0;
        p.F_body = 2.0e-5;
        p.rho0 = 1.0;
        p.check_poiseuille = true;

        const auto solid_poiseuille = v15::build_poiseuille_mask(p.Nx, p.Ny);
        const LBMResult good_poiseuille = v15::solve_lbm_avx2_omp(p, solid_poiseuille, 600);
        const auto rep_ok = verify_lbm(p, good_poiseuille);
        check("T01_LBM_Valid_Poiseuille_v15_Accepted",
              rep_ok.passed && rep_ok.mass_rel_err < 1e-12 &&
              rep_ok.poiseuille_l2_rel < 1e-2 && rep_ok.min_f >= 0.0 &&
              rep_ok.max_solid_vel == 0.0);

        // T02: Valid porous battery-electrode microstructure
        LBMParams p_por = p;
        p_por.Nx = 64;
        p_por.Ny = 32;
        p_por.check_poiseuille = false;
        const auto solid_por = v15::build_porous_electrode_mask(p_por.Nx, p_por.Ny);
        const LBMResult good_por = v15::solve_lbm_avx2_omp(p_por, solid_por, 400);
        const auto rep_por = verify_lbm(p_por, good_por);
        check("T02_LBM_Valid_Porous_Electrode_v15_Accepted",
              rep_por.passed && rep_por.mass_rel_err < 1e-12 &&
              rep_por.oracle_darcy_k > 0.0 && rep_por.oracle_tortuosity > 1.0);

        // T03: Negative distribution function f_i < 0 rejected
        {
            LBMResult bad = good_poiseuille;
            const std::size_t M = p.Nx * p.Ny;
            const std::size_t fluid_idx = 2 * p.Nx + 4;
            bad.f_final[5 * M + fluid_idx] = -1.0e-4;
            const auto rep = verify_lbm(p, bad);
            check("T03_LBM_Negative_Distribution_fi_Rejected", !rep.passed);
        }

        // T04: Mass non-conservation rejected
        {
            LBMResult bad = good_poiseuille;
            bad.initial_mass *= (1.0 + 1.0e-6);
            const auto rep = verify_lbm(p, bad);
            check("T04_LBM_Mass_NonConservation_Rejected", !rep.passed);
        }

        // T05: Non-zero solid-node velocity rejected
        {
            LBMResult bad = good_poiseuille;
            bad.ux[5] = 1.0e-4; // y = 0 is solid wall
            const auto rep = verify_lbm(p, bad);
            check("T05_LBM_NonZero_Solid_Velocity_Rejected", !rep.passed);
        }

        // T06: Wrong Poiseuille velocity profile rejected (e.g., flat plug flow at t=0)
        {
            const LBMResult bad = v15::solve_lbm_avx2_omp(p, solid_poiseuille, 1);
            const auto rep = verify_lbm(p, bad);
            check("T06_LBM_Wrong_Poiseuille_Profile_Rejected", !rep.passed);
        }

        // T07: Wrong Darcy permeability rejected
        {
            LBMResult bad = good_poiseuille;
            bad.darcy_permeability *= 1.05;
            const auto rep = verify_lbm(p, bad);
            check("T07_LBM_Wrong_Darcy_Permeability_Rejected", !rep.passed);
        }

        // T08: Reported macroscopic ux inconsistent with f_i rejected
        {
            LBMResult bad = good_poiseuille;
            bad.ux[2 * p.Nx + 4] += 1.0e-6;
            const auto rep = verify_lbm(p, bad);
            check("T08_LBM_Macroscopic_Inconsistency_Rejected", !rep.passed);
        }

        // T09: Invalid tau <= 0.5 and NaN in f_final rejected
        {
            LBMParams bad_p = p;
            bad_p.tau = 0.5;
            const auto rep_tau = verify_lbm(bad_p, good_poiseuille);

            LBMResult bad_nan = good_poiseuille;
            bad_nan.f_final[2 * p.Nx + 4] = std::numeric_limits<double>::quiet_NaN();
            const auto rep_nan = verify_lbm(p, bad_nan);
            check("T09_LBM_Invalid_Tau_And_NaN_Rejected", !rep_tau.passed && !rep_nan.passed);
        }
    }

    // ------------------------------------------------------------------------
    // B. Crystal Phonon Dispersion & Dynamical Matrix Oracle Tests (T10-T18)
    // ------------------------------------------------------------------------
    {
        const auto suite = v16::build_phonon_crystal_suite();
        const PhononCrystalParams& ar = suite[0];
        const PhononCrystalParams& nacl = suite[1];
        const PhononCrystalParams& licl = suite[2];

        const PhononDispersionResult res_ar = v16::solve_phonon_dispersion(ar, 65);
        const auto rep_ar = verify_phonon_dispersion(ar, res_ar);
        check("T10_Phonon_Valid_Monatomic_Ar_v16_Accepted",
              rep_ar.passed && rep_ar.max_eigenpair_err < 1e-11 &&
              rep_ar.sound_velocity_rel_err < 1e-11 && rep_ar.oracle_band_gap_rad_ps == 0.0);

        const PhononDispersionResult res_nacl = v16::solve_phonon_dispersion(nacl, 65);
        const auto rep_nacl = verify_phonon_dispersion(nacl, res_nacl);
        check("T11_Phonon_Valid_Diatomic_NaCl_v16_Accepted",
              rep_nacl.passed && rep_nacl.max_eigenpair_err < 1e-11 &&
              rep_nacl.band_gap_abs_err < 1e-11 && rep_nacl.oracle_band_gap_rad_ps > 0.0 &&
              rep_nacl.sound_velocity_rel_err < 1e-11);

        const PhononDispersionResult res_licl = v16::solve_phonon_dispersion(licl, 65);
        const auto rep_licl = verify_phonon_dispersion(licl, res_licl);
        check("T12_Phonon_Valid_Diatomic_LiCl_v16_Accepted",
              rep_licl.passed && rep_licl.max_eigenpair_err < 1e-11 &&
              rep_licl.oracle_band_gap_rad_ps > rep_nacl.oracle_band_gap_rad_ps);

        // T13: Perturbed phonon eigenvalue rejected
        {
            PhononDispersionResult bad = res_nacl;
            bad.points[32].omega2_rad_ps2[1] += 1.0e-5;
            bad.points[32].omega_rad_ps[1] = std::sqrt(bad.points[32].omega2_rad_ps2[1]);
            const auto rep = verify_phonon_dispersion(nacl, bad);
            check("T13_Phonon_Perturbed_Eigenvalue_Rejected", !rep.passed);
        }

        // T14: Imaginary soft mode (omega^2 < -1e-12) rejected
        {
            PhononDispersionResult bad = res_nacl;
            bad.points[10].omega2_rad_ps2[0] = -1.0e-4;
            bad.points[10].omega_rad_ps[0] = 0.0;
            const auto rep = verify_phonon_dispersion(nacl, bad);
            check("T14_Phonon_Imaginary_Soft_Mode_Rejected", !rep.passed);
        }

        // T15: Wrong acoustic sound velocity rejected
        {
            PhononDispersionResult bad = res_nacl;
            bad.sound_velocity_m_s *= (1.0 + 1.0e-5);
            const auto rep = verify_phonon_dispersion(nacl, bad);
            check("T15_Phonon_Wrong_Acoustic_Sound_Velocity_Rejected", !rep.passed);
        }

        // T16: Wrong optical-acoustic band gap rejected
        {
            PhononDispersionResult bad = res_nacl;
            bad.band_gap_rad_ps += 1.0e-5;
            const auto rep = verify_phonon_dispersion(nacl, bad);
            check("T16_Phonon_Wrong_Band_Gap_Rejected", !rep.passed);
        }

        // T17: Non-orthonormal eigenvector rejected
        {
            PhononDispersionResult bad = res_nacl;
            bad.points[20].eigenvectors[0][0] *= 1.01;
            const auto rep = verify_phonon_dispersion(nacl, bad);
            check("T17_Phonon_NonOrthonormal_Eigenvector_Rejected", !rep.passed);
        }

        // T18: Invalid mass and missing BZ boundary point rejected
        {
            PhononCrystalParams bad_p = nacl;
            bad_p.m2_amu = -5.0;
            const auto rep_m = verify_phonon_dispersion(bad_p, res_nacl);

            PhononDispersionResult bad_bz = res_nacl;
            bad_bz.points.pop_back(); // removes q = pi/a
            const auto rep_bz = verify_phonon_dispersion(nacl, bad_bz);
            check("T18_Phonon_Invalid_Mass_And_Missing_BZ_Edge_Rejected", !rep_m.passed && !rep_bz.passed);
        }
    }

    std::cout << "\nSummary: " << passed << "/" << total << " v6 oracle tests passed.\n";
    return (passed == total) ? 0 : 1;
}
