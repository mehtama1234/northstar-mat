#include "../oracle/mat_v3_oracle.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

using namespace northstar::mat::oracle;
using namespace northstar::mat::oracle_v2;
using namespace northstar::mat::oracle_v3;

namespace {

AtomSystem make_nacl_supercell(int reps, double a_A, bool displace = false) {
    AtomSystem sys;
    const std::size_t N = static_cast<std::size_t>(reps * reps * reps * 8);
    sys.resize(N);
    const double L = static_cast<double>(reps) * a_A;
    static constexpr double BASIS[8][4] = {
        {0.0, 0.0, 0.0, +1.0}, {0.5, 0.5, 0.0, +1.0},
        {0.5, 0.0, 0.5, +1.0}, {0.0, 0.5, 0.5, +1.0},
        {0.5, 0.0, 0.0, -1.0}, {0.0, 0.5, 0.0, -1.0},
        {0.0, 0.0, 0.5, -1.0}, {0.5, 0.5, 0.5, -1.0}
    };
    std::mt19937_64 rng(3030);
    std::uniform_real_distribution<double> disp(-0.15, 0.15);
    std::size_t idx = 0;
    for (int ix = 0; ix < reps; ++ix) {
        for (int iy = 0; iy < reps; ++iy) {
            for (int iz = 0; iz < reps; ++iz) {
                for (int b = 0; b < 8; ++b) {
                    double x = (static_cast<double>(ix) + BASIS[b][0]) * a_A + (displace ? disp(rng) : 0.0);
                    double y = (static_cast<double>(iy) + BASIS[b][1]) * a_A + (displace ? disp(rng) : 0.0);
                    double z = (static_cast<double>(iz) + BASIS[b][2]) * a_A + (displace ? disp(rng) : 0.0);
                    x -= L * std::floor(x / L);
                    y -= L * std::floor(y / L);
                    z -= L * std::floor(z / L);
                    sys.x[idx] = x;
                    sys.y[idx] = y;
                    sys.z[idx] = z;
                    sys.q[idx] = BASIS[b][3];
                    ++idx;
                }
            }
        }
    }
    return sys;
}

ReactionLibrary make_small_retro_lib() {
    ReactionLibrary lib;
    // Commercial feedstocks: Li2S (0), P2S5 (1), LiCl (2)
    // Intermediate: Li3PS4 (3)
    // Target: Li6PS5Cl (4)
    // Non-commercial unproduced molecule: PhantomX (5)
    lib.molecules = {
        {0, "Li2S", Formula{0, 0, 0, 0, 0, 0, 1, 2, 0, 0}, true},
        {1, "P2S5", Formula{0, 0, 0, 0, 0, 2, 5, 0, 0, 0}, true},
        {2, "LiCl", Formula{0, 0, 0, 0, 0, 0, 0, 1, 1, 0}, true},
        {3, "Li3PS4", Formula{0, 0, 0, 0, 0, 1, 4, 3, 0, 0}, false},
        {4, "Li6PS5Cl", Formula{0, 0, 0, 0, 0, 1, 5, 6, 1, 0}, false},
        {5, "Unproduced_Intermediate", Formula{0, 0, 0, 0, 0, 1, 4, 3, 0, 0}, false},
    };
    // Rxn 0: 3 Li2S + 1 P2S5 -> 2 Li3PS4 (exact: Li6 P2 S8 == 2 * Li3 P S4)
    // Rxn 1: 1 Li3PS4 + 1 Li2S + 1 LiCl -> 1 Li6PS5Cl (exact: Li6 P S5 Cl)
    // Rxn 2 (bad atom balance): 1 Li3PS4 + 1 LiCl -> 1 Li6PS5Cl (missing Li2S!)
    // Rxn 3 (uses non-commercial unproduced molecule 5): 1 Unproduced + 1 Li2S + 1 LiCl -> 1 Li6PS5Cl
    lib.reactions = {
        {0, "Sulfidation_to_Li3PS4", {{0, 3}, {1, 1}}, 3, 2, Formula{}, 0.92, 42.5},
        {1, "Argyrodite_Anneal", {{3, 1}, {0, 1}, {2, 1}}, 4, 1, Formula{}, 0.88, 65.0},
        {2, "Unbalanced_Fake_Step", {{3, 1}, {2, 1}}, 4, 1, Formula{}, 0.99, 10.0},
        {3, "NonCommercial_Shortcut", {{5, 1}, {0, 1}, {2, 1}}, 4, 1, Formula{}, 0.95, 15.0},
    };
    return lib;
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
    // A. 3D Smooth Ewald Summation & NaCl Madelung Constant Tests (Tests 1-7)
    // ------------------------------------------------------------------------
    {
        const double a_nacl = 5.64;
        const AtomSystem nacl = make_nacl_supercell(2, a_nacl, false); // N = 64
        EwaldParams ep{};
        ep.box_L = 2.0 * a_nacl;
        ep.r_cut = 5.4;
        ep.alpha = 4.6 / ep.r_cut;
        ep.k_max = 14;
        ep.eps_r = 1.0;

        const EwaldResult ref = compute_ewald_reference(nacl, ep);
        const auto vrep = verify_ewald(nacl, ep, ref);
        check("T01_Ewald_Valid_NaCl_Reference_Accepted", vrep.passed && vrep.force_linf_err < 1e-11);

        const double m_val = -2.0 * (0.5 * a_nacl) * ref.potential_energy / (K_COULOMB_EV_A * static_cast<double>(nacl.N));
        const auto mrep = verify_madelung_nacl(m_val, ref.potential_energy, nacl.N, a_nacl, 1.0, 1e-8);
        check("T02_Ewald_Exact_NaCl_Madelung_Constant_Under_1e8", mrep.passed && mrep.abs_err < 1e-8);

        // Adversarial: non-neutral charges rejected
        AtomSystem non_neutral = nacl;
        non_neutral.q[0] += 0.05;
        const auto rep_nn = verify_ewald(non_neutral, ep, ref);
        check("T03_Ewald_NonNeutral_Charges_Rejected", !rep_nn.passed);

        // Adversarial: perturbed Ewald force rejected
        const AtomSystem disp_sys = make_nacl_supercell(2, a_nacl, true);
        EwaldParams ep_fast = ep;
        ep_fast.k_max = 6;
        const EwaldResult ref_disp = compute_ewald_reference(disp_sys, ep_fast);
        EwaldResult bad_f = ref_disp;
        bad_f.fx[0] += 1e-8;
        bad_f.fx[1] -= 1e-8; // Preserve Newton's 3rd law so only force error triggers
        const auto rep_bf = verify_ewald(disp_sys, ep_fast, bad_f);
        check("T04_Ewald_Perturbed_Force_Rejected", !rep_bf.passed);

        // Adversarial: perturbed Ewald energy rejected
        EwaldResult bad_u = ref_disp;
        bad_u.potential_energy += 1e-6;
        const auto rep_bu = verify_ewald(disp_sys, ep_fast, bad_u);
        check("T05_Ewald_Perturbed_Energy_Rejected", !rep_bu.passed);

        // Adversarial: Newton's 3rd law violation rejected
        EwaldResult bad_n3 = ref_disp;
        bad_n3.fx[0] += 1e-9; // Also triggers force err, test with loose force_tol
        const auto rep_n3 = verify_ewald(disp_sys, ep_fast, bad_n3, 1.0, 1.0, 1e-11);
        check("T06_Ewald_Newton3_Violation_Rejected", !rep_n3.passed);

        // Adversarial: invalid r_cut >= L/2 rejected
        EwaldParams bad_ep = ep_fast;
        bad_ep.r_cut = 0.55 * bad_ep.box_L;
        const auto rep_rc = verify_ewald(disp_sys, bad_ep, ref_disp);
        check("T07_Ewald_Invalid_Cutoff_Rejected", !rep_rc.passed);
    }

    // ------------------------------------------------------------------------
    // B. 3D Crystal Elastic Tensor & Born Stability Tests (Tests 8-12)
    // ------------------------------------------------------------------------
    {
        CrystalSpec lj_spec{};
        lj_spec.model = CrystalModelType::FCC_LJ_ARGON;
        lj_spec.reps = 3;
        lj_spec.a0_A = 5.26;
        lj_spec.rc_A = 7.4;
        lj_spec.lj_epsilon = 0.010323;
        lj_spec.lj_sigma = 3.405;

        const ElasticTensorResult lj_ref = compute_elastic_tensor_reference(lj_spec);
        const auto rep_lj = verify_elastic_tensor(lj_spec, lj_ref);
        check("T08_Elastic_Valid_FCC_LJ_Argon_Accepted", rep_lj.passed && lj_ref.born_stable);

        // Adversarial: tampered C11 rejected
        ElasticTensorResult bad_c11 = lj_ref;
        bad_c11.C11_GPa += 1e-3;
        const auto rep_bc11 = verify_elastic_tensor(lj_spec, bad_c11);
        check("T09_Elastic_Tampered_C11_Rejected", !rep_bc11.passed);

        // Adversarial: wrong K_VRH / G_VRH rejected
        ElasticTensorResult bad_vrh = lj_ref;
        bad_vrh.G_VRH_GPa += 1e-3;
        const auto rep_bvrh = verify_elastic_tensor(lj_spec, bad_vrh);
        check("T10_Elastic_Tampered_G_VRH_Rejected", !rep_bvrh.passed);

        // Adversarial: Born-unstable candidate (C11 - C12 <= 0) rejected
        ElasticTensorResult unstable_cand = lj_ref;
        unstable_cand.C12_GPa = unstable_cand.C11_GPa + 5.0;
        const auto rep_unst = verify_elastic_tensor(lj_spec, unstable_cand);
        check("T11_Elastic_Born_Unstable_Candidate_Rejected", !rep_unst.passed);

        // Adversarial: physically unstable over-stretched crystal rejected by oracle
        CrystalSpec stretched = lj_spec;
        stretched.a0_A = 6.30; // Past spinodal / mechanical instability point
        const ElasticTensorResult st_ref = compute_elastic_tensor_reference(stretched);
        const auto rep_st = verify_elastic_tensor(stretched, st_ref);
        check("T12_Elastic_Physically_Unstable_Crystal_Rejected", !st_ref.born_stable && !rep_st.passed);
    }

    // ------------------------------------------------------------------------
    // C. Retrosynthesis Pathway & Exact Stoichiometry Tests (Tests 13-18)
    // ------------------------------------------------------------------------
    {
        const ReactionLibrary lib = make_small_retro_lib();

        // Valid 2-step route: Rxn 0 -> Rxn 1 -> Li6PS5Cl (target 4)
        SynthesisRoute good_route{};
        good_route.target_id = 4;
        good_route.reaction_ids = {0, 1};
        good_route.reported_cumulative_yield = 0.92 * 0.88;
        good_route.reported_total_cost_usd = 42.5 + 65.0;
        const auto rep_ok = verify_retrosynthesis_route(lib, good_route);
        check("T13_Retro_Valid_Stoichiometric_Route_Accepted", rep_ok.passed && rep_ok.steps_verified == 2);

        // Adversarial: non-existent reaction ID rejected
        SynthesisRoute bad_id = good_route;
        bad_id.reaction_ids = {0, 999};
        const auto rep_id = verify_retrosynthesis_route(lib, bad_id);
        check("T14_Retro_Invalid_Reaction_ID_Rejected", !rep_id.passed);

        // Adversarial: non-commercial / unproduced feedstock rejected
        SynthesisRoute bad_feed{};
        bad_feed.target_id = 4;
        bad_feed.reaction_ids = {3};
        bad_feed.reported_cumulative_yield = 0.95;
        bad_feed.reported_total_cost_usd = 15.0;
        const auto rep_feed = verify_retrosynthesis_route(lib, bad_feed);
        check("T15_Retro_NonCommercial_Feedstock_Rejected", !rep_feed.passed);

        // Adversarial: atom/mass balance violation rejected
        SynthesisRoute bad_bal{};
        bad_bal.target_id = 4;
        bad_bal.reaction_ids = {0, 2};
        bad_bal.reported_cumulative_yield = 0.92 * 0.99;
        bad_bal.reported_total_cost_usd = 42.5 + 10.0;
        const auto rep_bal = verify_retrosynthesis_route(lib, bad_bal);
        check("T16_Retro_Atom_Balance_Violation_Rejected", !rep_bal.passed);

        // Adversarial: wrong cumulative yield rejected
        SynthesisRoute bad_yld = good_route;
        bad_yld.reported_cumulative_yield += 1e-6;
        const auto rep_yld = verify_retrosynthesis_route(lib, bad_yld);
        check("T17_Retro_Wrong_Cumulative_Yield_Rejected", !rep_yld.passed);

        // Adversarial: wrong total cost rejected
        SynthesisRoute bad_cost = good_route;
        bad_cost.reported_total_cost_usd -= 1e-6;
        const auto rep_cost = verify_retrosynthesis_route(lib, bad_cost);
        check("T18_Retro_Wrong_Total_Cost_Rejected", !rep_cost.passed);
    }

    std::cout << "\nSummary: " << passed << " / " << total << " v3 oracle tests passed.\n";
    return (passed == total) ? 0 : 1;
}
