#include "../oracle/mat_v4_oracle.hpp"

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

using namespace northstar::mat::oracle_v4;

namespace {

// Minimal exact Jacobi eigensolver solely for constructing a valid ground-truth
// 4-site SCF test fixture in test_v4_oracle.cpp.
void jacobi_sym_eig(std::size_t N,
                    std::vector<double> A,
                    std::vector<double>& evals,
                    std::vector<double>& evecs_col_major) {
    evecs_col_major.assign(N * N, 0.0);
    for (std::size_t i = 0; i < N; ++i) {
        evecs_col_major[i * N + i] = 1.0;
    }
    for (int sweep = 0; sweep < 100; ++sweep) {
        double max_off = 0.0;
        std::size_t p = 0, q = 1;
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t j = i + 1; j < N; ++j) {
                const double v = std::abs(A[i * N + j]);
                if (v > max_off) {
                    max_off = v;
                    p = i;
                    q = j;
                }
            }
        }
        if (max_off < 1e-15) {
            break;
        }
        const double app = A[p * N + p];
        const double aqq = A[q * N + q];
        const double apq = A[p * N + q];
        const double tau = (aqq - app) / (2.0 * apq);
        const double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                      : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
        const double c = 1.0 / std::sqrt(1.0 + t * t);
        const double s = t * c;
        A[p * N + p] = app - t * apq;
        A[q * N + q] = aqq + t * apq;
        A[p * N + q] = 0.0;
        A[q * N + p] = 0.0;
        for (std::size_t r = 0; r < N; ++r) {
            if (r != p && r != q) {
                const double arp = A[r * N + p];
                const double arq = A[r * N + q];
                A[r * N + p] = A[p * N + r] = c * arp - s * arq;
                A[r * N + q] = A[q * N + r] = s * arp + c * arq;
            }
        }
        for (std::size_t r = 0; r < N; ++r) {
            const double vp = evecs_col_major[p * N + r];
            const double vq = evecs_col_major[q * N + r];
            evecs_col_major[p * N + r] = c * vp - s * vq;
            evecs_col_major[q * N + r] = s * vp + c * vq;
        }
    }
    evals.resize(N);
    for (std::size_t i = 0; i < N; ++i) {
        evals[i] = A[i * N + i];
    }
    // Sort ascending
    for (std::size_t i = 0; i < N; ++i) {
        std::size_t best = i;
        for (std::size_t j = i + 1; j < N; ++j) {
            if (evals[j] < evals[best]) {
                best = j;
            }
        }
        if (best != i) {
            std::swap(evals[i], evals[best]);
            for (std::size_t r = 0; r < N; ++r) {
                std::swap(evecs_col_major[i * N + r], evecs_col_major[best * N + r]);
            }
        }
    }
}

SCFSystem make_test_scf_system() {
    SCFSystem sys;
    sys.N = 4;
    sys.n_electrons = 4;
    sys.H0.assign(16, 0.0);
    sys.V_coulomb.assign(16, 0.0);
    sys.U_onsite = {2.0, 2.0, 2.0, 2.0};
    sys.n_ref = {1.0, 1.0, 1.0, 1.0};
    sys.xc_alpha = 0.2;

    // Asymmetric 4-site chain
    const double eps0[4] = {-0.4, 0.2, -0.1, 0.3};
    for (std::size_t i = 0; i < 4; ++i) {
        sys.H0[i * 4 + i] = eps0[i];
    }
    for (std::size_t i = 0; i < 3; ++i) {
        sys.H0[i * 4 + (i + 1)] = -1.5;
        sys.H0[(i + 1) * 4 + i] = -1.5;
    }
    for (std::size_t i = 0; i < 4; ++i) {
        for (std::size_t j = 0; j < 4; ++j) {
            if (i != j) {
                const double dist = std::abs(static_cast<double>(i) - static_cast<double>(j));
                sys.V_coulomb[i * 4 + j] = 0.5 / dist;
            }
        }
    }
    return sys;
}

SCFResult solve_test_scf(const SCFSystem& sys) {
    SCFResult res;
    res.n = sys.n_ref;
    const std::size_t N = sys.N;
    const std::size_t n_occ = static_cast<std::size_t>(sys.n_electrons / 2);
    for (int it = 0; it < 200; ++it) {
        const auto H = build_ks_hamiltonian(sys, res.n);
        jacobi_sym_eig(N, H, res.eigenvalues, res.eigenvectors);
        std::vector<double> n_out(N, 0.0);
        double max_diff = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t k = 0; k < n_occ; ++k) {
                const double c = res.eigenvectors[k * N + i];
                n_out[i] += 2.0 * c * c;
            }
            max_diff = std::max(max_diff, std::abs(n_out[i] - res.n[i]));
        }
        res.iterations = it + 1;
        if (max_diff < 1e-13) {
            res.n = n_out;
            break;
        }
        for (std::size_t i = 0; i < N; ++i) {
            res.n[i] = 0.7 * res.n[i] + 0.3 * n_out[i];
        }
    }
    // Final diagonalization at converged n
    const auto H = build_ks_hamiltonian(sys, res.n);
    jacobi_sym_eig(N, H, res.eigenvalues, res.eigenvectors);
    res.homo_eV = res.eigenvalues[n_occ - 1];
    res.lumo_eV = res.eigenvalues[n_occ];
    res.band_gap_eV = res.lumo_eV - res.homo_eV;
    res.total_energy_eV = 2.0 * (res.eigenvalues[0] + res.eigenvalues[1]);
    return res;
}

LiHoppingPES make_test_pes() {
    LiHoppingPES pes;
    pes.name = "Test_Li_Channel";
    pes.hop_length_A = 3.2;
    pes.periodic_v0_eV = 0.25;
    pes.k_y_eV_A2 = 0.80;
    pes.k_z_eV_A2 = 0.90;
    pes.tilt_eV_A = 0.0;
    // Symmetric channel (no off-axis sites) so exact minima are at (0,0,0) and (3.2,0,0),
    // and exact index-1 saddle is at (1.6, 0, 0) with V = 0.25 eV.
    return pes;
}

CINEBResult make_valid_cineb(const LiHoppingPES& pes) {
    CINEBResult res;
    const std::size_t M = 9;
    res.images.resize(M);
    res.energies_eV.resize(M);
    for (std::size_t m = 0; m < M; ++m) {
        const double frac = static_cast<double>(m) / static_cast<double>(M - 1);
        res.images[m] = {frac * pes.hop_length_A, 0.0, 0.0};
        res.energies_eV[m] = evaluate_li_pes(pes, res.images[m]).V_eV;
    }
    res.saddle_index = 4;
    res.barrier_eV = res.energies_eV[res.saddle_index] - res.energies_eV[0];
    res.iterations = 10;
    return res;
}

MOFSystem make_test_mof() {
    MOFSystem mof;
    mof.box_L = 24.0;
    mof.r_cut = 9.0;
    mof.framework_mass_g_per_mol_cell = 4000.0;
    mof.guest_eps_eV = 0.017;
    mof.guest_sigma_A = 3.75;
    mof.overlap_factor = 0.65;
    // 8 corner host atoms at (0,0,0), (12,0,0), etc. leaving large open pores around (6,6,6)
    for (int ix = 0; ix < 2; ++ix) {
        for (int iy = 0; iy < 2; ++iy) {
            for (int iz = 0; iz < 2; ++iz) {
                mof.hx.push_back(ix * 12.0);
                mof.hy.push_back(iy * 12.0);
                mof.hz.push_back(iz * 12.0);
                mof.h_eps_eV.push_back(0.010);
                mof.h_sigma_A.push_back(3.40);
            }
        }
    }
    return mof;
}

std::vector<GCMCIsothermPoint> make_valid_isotherm(const MOFSystem& mof, double T_K) {
    const double pressures[4] = {0.1, 1.0, 5.0, 20.0};
    const double loadings[4] = {1.5, 4.0, 8.0, 12.0};
    std::vector<GCMCIsothermPoint> pts;
    for (int i = 0; i < 4; ++i) {
        GCMCIsothermPoint pt{};
        pt.pressure_bar = pressures[i];
        pt.avg_loading_N = loadings[i];
        pt.uptake_mmol_g = 1000.0 * pt.avg_loading_N / mof.framework_mass_g_per_mol_cell;
        // Place 2 non-overlapping guests well inside open pores
        pt.final_gx = {6.0, 18.0};
        pt.final_gy = {6.0, 18.0};
        pt.final_gz = {6.0, 18.0};
        pt.final_energy_eV = compute_gcmc_energy_reference(mof, pt.final_gx, pt.final_gy, pt.final_gz).total_energy_eV;
        pt.acc_check_N_before = 4;
        pt.acc_check_dU_insert_eV = -0.12;
        pt.reported_acc_insert = gcmc_insertion_acceptance(
            pt.pressure_bar, T_K, mof.box_L, pt.acc_check_N_before, pt.acc_check_dU_insert_eV);
        pt.acc_check_dU_delete_eV = +0.12;
        pt.reported_acc_delete = gcmc_deletion_acceptance(
            pt.pressure_bar, T_K, mof.box_L, pt.acc_check_N_before, pt.acc_check_dU_delete_eV);
        pts.push_back(pt);
    }
    return pts;
}

} // namespace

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
    // A. SCF Kohn-Sham / Hartree-Hubbard Oracle Tests (Tests 1-6)
    // ------------------------------------------------------------------------
    {
        const SCFSystem sys = make_test_scf_system();
        const SCFResult good = solve_test_scf(sys);
        const auto rep_ok = verify_scf(sys, good);
        check("T01_SCF_Valid_Solution_Accepted",
              rep_ok.passed && rep_ok.eigenpair_linf_err < 1e-10 && rep_ok.scf_residual_linf < 1e-9);

        // Adversarial: non-orthogonal wavefunctions rejected
        SCFResult bad_ortho = good;
        bad_ortho.eigenvectors[0] += 1e-4;
        const auto rep_ortho = verify_scf(sys, bad_ortho, 1.0, 1e-10, 1e-11, 1.0, 1.0);
        check("T02_SCF_NonOrthogonal_Wavefunctions_Rejected", !rep_ortho.passed);

        // Adversarial: broken SCF fixed-point rejected
        SCFResult bad_scf = good;
        bad_scf.n[0] += 1e-4;
        bad_scf.n[1] -= 1e-4; // Preserve total electron count
        // Re-diagonalize at perturbed n so eigenpairs & ortho pass, only SCF fixed-point fails!
        const auto H_pert = build_ks_hamiltonian(sys, bad_scf.n);
        jacobi_sym_eig(sys.N, H_pert, bad_scf.eigenvalues, bad_scf.eigenvectors);
        bad_scf.homo_eV = bad_scf.eigenvalues[1];
        bad_scf.lumo_eV = bad_scf.eigenvalues[2];
        bad_scf.band_gap_eV = bad_scf.lumo_eV - bad_scf.homo_eV;
        const auto rep_scf = verify_scf(sys, bad_scf);
        check("T03_SCF_Broken_FixedPoint_Rejected", !rep_scf.passed);

        // Adversarial: wrong total electron count rejected
        SCFResult bad_ne = good;
        bad_ne.n[0] += 1e-5;
        const auto rep_ne = verify_scf(sys, bad_ne);
        check("T04_SCF_Wrong_Electron_Count_Rejected", !rep_ne.passed);

        // Adversarial: perturbed eigenpair rejected
        SCFResult bad_eig = good;
        bad_eig.eigenvalues[0] += 1e-5;
        const auto rep_eig = verify_scf(sys, bad_eig);
        check("T05_SCF_Perturbed_Eigenpair_Rejected", !rep_eig.passed);

        // Adversarial: wrong HOMO-LUMO band gap rejected
        SCFResult bad_gap = good;
        bad_gap.band_gap_eV += 1e-4;
        const auto rep_gap = verify_scf(sys, bad_gap);
        check("T06_SCF_Wrong_HOMO_LUMO_Gap_Rejected", !rep_gap.passed);
    }

    // ------------------------------------------------------------------------
    // B. CI-NEB Transition-State Barrier Oracle Tests (Tests 7-12)
    // ------------------------------------------------------------------------
    {
        const LiHoppingPES pes = make_test_pes();
        const CINEBResult good = make_valid_cineb(pes);
        const auto rep_ok = verify_cineb(pes, good);
        check("T07_CINEB_Valid_Index1_Saddle_Accepted",
              rep_ok.passed && rep_ok.saddle_grad_linf < 1e-6 && rep_ok.tangent_curvature < 0.0);

        // Adversarial: non-saddle image (displaced from saddle) rejected
        CINEBResult bad_saddle = good;
        bad_saddle.images[4].x += 0.05;
        bad_saddle.energies_eV[4] = evaluate_li_pes(pes, bad_saddle.images[4]).V_eV;
        bad_saddle.barrier_eV = bad_saddle.energies_eV[4] - bad_saddle.energies_eV[0];
        const auto rep_bs = verify_cineb(pes, bad_saddle);
        check("T08_CINEB_NonSaddle_Image_Rejected", !rep_bs.passed);

        // Adversarial: wrong migration barrier rejected
        CINEBResult bad_ea = good;
        bad_ea.barrier_eV += 1e-6;
        const auto rep_ea = verify_cineb(pes, bad_ea);
        check("T09_CINEB_Wrong_Barrier_Rejected", !rep_ea.passed);

        // Adversarial: endpoint not at local minimum rejected
        CINEBResult bad_end = good;
        bad_end.images[0].x += 0.01;
        bad_end.energies_eV[0] = evaluate_li_pes(pes, bad_end.images[0]).V_eV;
        bad_end.barrier_eV = bad_end.energies_eV[4] - bad_end.energies_eV[0];
        const auto rep_end = verify_cineb(pes, bad_end);
        check("T10_CINEB_NonMinimum_Endpoint_Rejected", !rep_end.passed);

        // Adversarial: stationary local minimum claimed as saddle (grad=0, positive curvature!) rejected
        CINEBResult min_as_saddle = good;
        min_as_saddle.images[4] = {0.0, 0.0, 0.0};
        min_as_saddle.energies_eV[4] = evaluate_li_pes(pes, min_as_saddle.images[4]).V_eV;
        min_as_saddle.barrier_eV = 0.0;
        const auto rep_min = verify_cineb(pes, min_as_saddle);
        check("T11_CINEB_LocalMinimum_Claimed_As_Saddle_Rejected", !rep_min.passed);

        // Adversarial: tampered image energy rejected
        CINEBResult bad_e = good;
        bad_e.energies_eV[2] += 1e-5;
        const auto rep_e = verify_cineb(pes, bad_e);
        check("T12_CINEB_Tampered_Image_Energy_Rejected", !rep_e.passed);
    }

    // ------------------------------------------------------------------------
    // C. GCMC Nanoporous MOF Adsorption Oracle Tests (Tests 13-18)
    // ------------------------------------------------------------------------
    {
        const MOFSystem mof = make_test_mof();
        const double T_K = 298.0;
        const auto good_iso = make_valid_isotherm(mof, T_K);

        const auto rep_cfg = verify_gcmc_configuration(
            mof, good_iso[0].final_gx, good_iso[0].final_gy, good_iso[0].final_gz,
            good_iso[0].final_energy_eV);
        const auto rep_iso = verify_gcmc_isotherm(mof, good_iso, T_K);
        check("T13_GCMC_Valid_Config_And_Isotherm_Accepted",
              rep_cfg.passed && rep_iso.passed && rep_iso.monotonic_uptake);

        // Adversarial: overlapping host-guest atom rejected
        std::vector<double> ox = {0.2, 18.0}; // 0.2 A from host atom at (0,0,0)!
        std::vector<double> oy = {0.0, 18.0};
        std::vector<double> oz = {0.0, 18.0};
        const auto oref = compute_gcmc_energy_reference(mof, ox, oy, oz);
        const auto rep_ohg = verify_gcmc_configuration(mof, ox, oy, oz, oref.total_energy_eV);
        check("T14_GCMC_HostGuest_Steric_Overlap_Rejected", !rep_ohg.passed && rep_ohg.steric_overlaps > 0);

        // Adversarial: overlapping guest-guest pair rejected
        std::vector<double> ggx = {6.0, 6.5}; // 0.5 A apart (< 0.65 * 3.75)
        std::vector<double> ggy = {6.0, 6.0};
        std::vector<double> ggz = {6.0, 6.0};
        const auto ggref = compute_gcmc_energy_reference(mof, ggx, ggy, ggz);
        const auto rep_ogg = verify_gcmc_configuration(mof, ggx, ggy, ggz, ggref.total_energy_eV);
        check("T15_GCMC_GuestGuest_Steric_Overlap_Rejected", !rep_ogg.passed && rep_ogg.steric_overlaps > 0);

        // Adversarial: wrong GCMC energy rejected
        const auto rep_bu = verify_gcmc_configuration(
            mof, good_iso[0].final_gx, good_iso[0].final_gy, good_iso[0].final_gz,
            good_iso[0].final_energy_eV + 1e-8);
        check("T16_GCMC_Wrong_Energy_Rejected", !rep_bu.passed);

        // Adversarial: non-monotonic isotherm rejected
        auto bad_mono = good_iso;
        bad_mono[2].avg_loading_N = 2.0;
        bad_mono[2].uptake_mmol_g = 1000.0 * 2.0 / mof.framework_mass_g_per_mol_cell;
        const auto rep_mono = verify_gcmc_isotherm(mof, bad_mono, T_K);
        check("T17_GCMC_NonMonotonic_Isotherm_Rejected", !rep_mono.passed);

        // Adversarial: wrong Boltzmann / Henry's-law acceptance probability rejected
        auto bad_acc = good_iso;
        bad_acc[1].reported_acc_insert += 1e-6;
        const auto rep_acc = verify_gcmc_isotherm(mof, bad_acc, T_K);
        check("T18_GCMC_Wrong_Boltzmann_Acceptance_Rejected", !rep_acc.passed);
    }

    std::cout << "\nSummary: " << passed << " / " << total << " v4 oracle tests passed.\n";
    return (passed == total) ? 0 : 1;
}
