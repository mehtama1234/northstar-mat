#include "../oracle/mat_v7_oracle.hpp"
#include "../solvers/v17_tight_binding_dos.hpp"
#include "../solvers/v18_negf_transport.hpp"

#include <cmath>
#include <complex>
#include <cstddef>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace northstar::mat;
using namespace northstar::mat::oracle_v7;

int main() {
    int passed = 0;
    int total = 0;

    auto check = [&](const std::string& name, bool cond, const std::string& detail = "") {
        ++total;
        if (cond) {
            ++passed;
            std::cout << "[PASS] " << name << "\n";
        } else {
            std::cout << "[FAIL] " << name;
            if (!detail.empty()) std::cout << " (" << detail << ")";
            std::cout << "\n";
        }
    };

    // ------------------------------------------------------------------------
    // A. v17 Tight-Binding Band Structure, DOS & SSH Topology Tests (T01-T09)
    // ------------------------------------------------------------------------
    {
        GrapheneParams gp{};
        gp.dos_nk = 128; // fast in unit tests
        gp.dos_nbins = 256;
        const GrapheneResult gr = v17::solve_graphene_avx2_omp(gp, 30);
        const auto rep_gr = verify_graphene(gp, gr);
        check("T01_TB_Graphene_Valid_v17_Accepted",
              rep_gr.passed && rep_gr.max_eigenpair_err < 1.0e-12 &&
              rep_gr.max_analytic_err < 1.0e-12 && rep_gr.dirac_gap_K_eV < 1.0e-13 &&
              rep_gr.vF_rel_err < 1.0e-10 && rep_gr.dos_sum_err < 1.0e-3,
              rep_gr.reason);

        // T02: Perturbed K-point Dirac gap rejected
        {
            GrapheneResult bad = gr;
            bad.band_path[bad.idx_K].eigenvalues[1] += 1.0e-5;
            bad.dirac_gap_K_eV = 1.0e-5;
            const auto rep = verify_graphene(gp, bad);
            check("T02_TB_Graphene_Perturbed_Dirac_Gap_Rejected", !rep.passed);
        }

        // T03: Wrong Fermi velocity rejected
        {
            GrapheneResult bad = gr;
            bad.fermi_velocity_m_s *= 1.01;
            const auto rep = verify_graphene(gp, bad);
            check("T03_TB_Graphene_Wrong_Fermi_Velocity_Rejected", !rep.passed);
        }

        // T04: Corrupted DOS sum rule rejected
        {
            GrapheneResult bad = gr;
            for (double& g : bad.dos_g) g *= 1.05;
            bad.integrated_dos *= 1.05;
            const auto rep = verify_graphene(gp, bad);
            check("T04_TB_Graphene_Corrupted_DOS_Sum_Rule_Rejected", !rep.passed);
        }

        // T05: Valid trivial (t1 > t2) and topological (t1 < t2) SSH chains
        SSHParams p_triv{};
        p_triv.t1_eV = 1.4;
        p_triv.t2_eV = 0.6;
        p_triv.n_kpts = 128;
        p_triv.open_cells = 24;
        const SSHResult res_triv = v17::solve_ssh_chain(p_triv);
        const auto rep_triv = verify_ssh(p_triv, res_triv);

        SSHParams p_topo{};
        p_topo.t1_eV = 0.6;
        p_topo.t2_eV = 1.4;
        p_topo.n_kpts = 128;
        p_topo.open_cells = 24;
        const SSHResult res_topo = v17::solve_ssh_chain(p_topo);
        const auto rep_topo = verify_ssh(p_topo, res_topo);

        check("T05_TB_SSH_Trivial_And_Topological_Valid_Accepted",
              rep_triv.passed && rep_topo.passed &&
              res_triv.winding_number == 0 && res_topo.winding_number == 1 &&
              rep_triv.zak_phase_err < 1.0e-10 && rep_topo.zak_phase_err < 1.0e-10 &&
              res_topo.min_abs_open_energy_eV < 1.0e-6 &&
              res_triv.min_abs_open_energy_eV > 0.7,
              rep_triv.passed ? rep_topo.reason : rep_triv.reason);

        // T06: Corrupted Zak phase rejected
        {
            SSHResult bad = res_topo;
            bad.zak_phase_rad += 0.01;
            const auto rep = verify_ssh(p_topo, bad);
            check("T06_TB_SSH_Wrong_Zak_Phase_Rejected", !rep.passed);
        }

        // T07: Wrong SSH band gap & corrupted open-chain edge eigenvector rejected
        {
            SSHResult bad_gap = res_topo;
            bad_gap.band_gap_eV += 1.0e-4;
            const auto rep_g = verify_ssh(p_topo, bad_gap);

            SSHResult bad_vec = res_topo;
            bad_vec.edge_mode_vec[0] += cpx(1.0e-3, 0.0);
            const auto rep_v = verify_ssh(p_topo, bad_vec);
            check("T07_TB_SSH_Wrong_Band_Gap_And_Edge_Vec_Rejected",
                  !rep_g.passed && !rep_v.passed);
        }

        // T08: Valid 3D Diamond-Cubic Silicon sp^3 8-band indirect gap
        SiliconSP3Params sp{};
        sp.dos_nk = 10; // fast in unit tests
        const SiliconSP3Result res_si = v17::solve_silicon_sp3_omp(sp, 24);
        const auto rep_si = verify_silicon_sp3(sp, res_si);
        check("T08_TB_Silicon_SP3_Valid_Indirect_Gap_Accepted",
              rep_si.passed && rep_si.max_eigenpair_err < 1.0e-12 &&
              rep_si.is_indirect && res_si.indirect_gap_eV > 0.5 &&
              res_si.indirect_gap_eV < res_si.direct_gap_gamma_eV,
              rep_si.reason);

        // T09: Perturbed Silicon eigenpair and non-orthonormal eigenvector rejected
        {
            SiliconSP3Result bad_e = res_si;
            bad_e.band_path[5].eigenvalues[4] += 1.0e-4;
            const auto rep_e = verify_silicon_sp3(sp, bad_e);

            SiliconSP3Result bad_v = res_si;
            bad_v.band_path[5].eigenvectors[0] *= 1.02;
            const auto rep_v = verify_silicon_sp3(sp, bad_v);
            check("T09_TB_Silicon_SP3_Perturbed_Eigenpair_And_Ortho_Rejected",
                  !rep_e.passed && !rep_v.passed);
        }
    }

    // ------------------------------------------------------------------------
    // B. v18 NEGF Ballistic Quantum Transport Oracle Tests (T10-T18)
    // ------------------------------------------------------------------------
    {
        // T10: Pristine 1D ballistic nanowire T(E) == 1.0
        const NEGF1DParams p_wire = v18::build_pristine_1d_wire_params(16, 1.0);
        const NEGF1DResult res_wire = v18::solve_negf_1d_omp(p_wire, 256);
        const auto rep_wire = verify_negf_1d(p_wire, res_wire);
        check("T10_NEGF_1D_Pristine_Ballistic_Wire_Accepted",
              rep_wire.passed && rep_wire.max_exact_err < 1.0e-12 &&
              rep_wire.max_dyson_err < 1.0e-12 && rep_wire.max_tm_err < 1.0e-12,
              rep_wire.reason);

        // T11: Symmetric double-barrier RTD exact T(E_r) = 1.0 + NDR in I(V)
        const NEGF1DParams p_rtd = v18::build_symmetric_rtd_params();
        const NEGF1DResult res_rtd = v18::solve_negf_1d_omp(p_rtd, 512);
        const auto rep_rtd = verify_negf_1d(p_rtd, res_rtd);
        const NEGFIVResult iv_rtd = v18::compute_rtd_iv_curve(p_rtd, res_rtd.peak_resonance_E_eV, 77, 3.8);
        const bool iv_ok = verify_negf_rtd_iv(iv_rtd);
        check("T11_NEGF_1D_Symmetric_RTD_Resonance_And_NDR_Accepted",
              rep_rtd.passed && rep_rtd.rtd_peak_err < 1.0e-11 &&
              rep_rtd.max_dyson_err < 1.0e-12 && rep_rtd.max_tm_err < 1.0e-12 &&
              iv_ok && iv_rtd.pvr > 1.5,
              rep_rtd.passed ? (iv_ok ? "OK" : "IV_NDR_FAIL") : rep_rtd.reason);

        // T12: Unitarity violation T(E) > 1 or T(E) < 0 rejected
        {
            NEGF1DResult bad_hi = res_wire;
            bad_hi.T_grid[10] = 1.01;
            const auto rep_hi = verify_negf_1d(p_wire, bad_hi);

            NEGF1DResult bad_lo = res_rtd;
            bad_lo.T_grid[10] = -0.005;
            const auto rep_lo = verify_negf_1d(p_rtd, bad_lo);
            check("T12_NEGF_1D_Unitarity_Violation_Rejected",
                  !rep_hi.passed && !rep_lo.passed);
        }

        // T13: Corrupted Dyson Green's function G^r rejected
        {
            NEGF1DResult bad = res_wire;
            bad.probes[4].Gr[0] += cpx(1.0e-5, 0.0);
            const auto rep = verify_negf_1d(p_wire, bad);
            check("T13_NEGF_1D_Corrupted_Dyson_Gr_Rejected", !rep.passed);
        }

        // T14: Transfer-matrix cross-check catches corrupted T(E)
        {
            NEGF1DResult bad = res_rtd;
            bad.T_grid[100] += 1.0e-4;
            const auto rep = verify_negf_1d(p_rtd, bad);
            check("T14_NEGF_1D_Transfer_Matrix_Mismatch_Rejected", !rep.passed);
        }

        // T15: Off-resonance RTD peak rejected
        {
            NEGF1DResult bad = res_rtd;
            bad.peak_resonance_E_eV += 0.05;
            const auto rep = verify_negf_1d(p_rtd, bad);
            check("T15_NEGF_1D_Wrong_RTD_Resonance_Peak_Rejected", !rep.passed);
        }

        // T16: Pristine 2D nanoribbon (W=4, L=8) quantized conductance steps
        const NEGFRibbonParams p_rib0 = v18::build_ribbon_params(false);
        const NEGFRibbonResult res_rib0 = v18::solve_negf_ribbon_omp(p_rib0, 256);
        const auto rep_rib0 = verify_negf_ribbon(p_rib0, res_rib0);
        check("T16_NEGF_2D_Ribbon_Pristine_Quantized_Steps_Accepted",
              rep_rib0.passed && rep_rib0.max_dyson_err < 1.0e-12 &&
              rep_rib0.max_unitarity_err < 1.0e-12 &&
              res_rib0.max_channels_observed == 4,
              rep_rib0.reason);

        // T17: 2D nanoribbon with point-defect scattering suppresses transmission
        const NEGFRibbonParams p_rib1 = v18::build_ribbon_params(true);
        const NEGFRibbonResult res_rib1 = v18::solve_negf_ribbon_omp(p_rib1, 256);
        const auto rep_rib1 = verify_negf_ribbon(p_rib1, res_rib1);
        double avg_pristine = 0.0;
        double avg_defect = 0.0;
        for (std::size_t i = 0; i < res_rib0.T_grid.size(); ++i) {
            avg_pristine += res_rib0.T_grid[i];
            avg_defect += res_rib1.T_grid[i];
        }
        check("T17_NEGF_2D_Ribbon_Point_Defect_Scattering_Accepted",
              rep_rib1.passed && rep_rib1.max_dyson_err < 1.0e-12 &&
              rep_rib1.max_unitarity_err < 1.0e-12 &&
              avg_defect < avg_pristine * 0.92,
              rep_rib1.reason);

        // T18: Corrupted 2D ribbon G^r and NaN in T_grid rejected
        {
            NEGFRibbonResult bad_gr = res_rib0;
            bad_gr.probes[3].Gr[7] += cpx(0.0, 1.0e-5);
            const auto rep_g = verify_negf_ribbon(p_rib0, bad_gr);

            NEGFRibbonResult bad_nan = res_rib1;
            bad_nan.T_grid[42] = std::numeric_limits<double>::quiet_NaN();
            const auto rep_n = verify_negf_ribbon(p_rib1, bad_nan);
            check("T18_NEGF_2D_Ribbon_Corrupted_Dyson_And_NaN_Rejected",
                  !rep_g.passed && !rep_n.passed);
        }
    }

    std::cout << "\nSummary: " << passed << "/" << total << " v7 oracle tests passed.\n";
    return (passed == total) ? 0 : 1;
}
