#pragma once

#include "../oracle/mat_v3_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <queue>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace northstar::mat::v9 {

using oracle_v3::Formula;
using oracle_v3::MoleculeNode;
using oracle_v3::ReactionLibrary;
using oracle_v3::ReactionStep;
using oracle_v3::RetroVerifyReport;
using oracle_v3::SynthesisRoute;

struct TargetSpec {
    int target_id = -1;
    std::string domain;
    std::string name;
};

struct HypergraphBenchmark {
    ReactionLibrary lib;
    std::vector<TargetSpec> targets;
};

// Helper to create an exact atom-balanced reaction step:
// lhs = sum(stoich * mol[r]) must be >= product_stoich * mol[product] element-wise;
// byproduct_formula = lhs - rhs (exact conservation of every element and molar mass).
inline void add_balanced_reaction(ReactionLibrary& lib,
                                  const std::string& name,
                                  const std::vector<std::pair<int, int>>& reactants,
                                  int product_id,
                                  int product_stoich,
                                  double yield,
                                  double cost_usd) {
    Formula lhs{};
    for (const auto& [mid, st] : reactants) {
        lhs = lhs + lib.molecules[static_cast<std::size_t>(mid)].formula.scaled(st);
    }
    const Formula rhs = lib.molecules[static_cast<std::size_t>(product_id)].formula.scaled(product_stoich);
    Formula byp{
        lhs.C - rhs.C, lhs.H - rhs.H, lhs.N - rhs.N, lhs.O - rhs.O, lhs.F - rhs.F,
        lhs.P - rhs.P, lhs.S - rhs.S, lhs.Li - rhs.Li, lhs.Cl - rhs.Cl, lhs.B - rhs.B
    };
    ReactionStep step{};
    step.id = static_cast<int>(lib.reactions.size());
    step.name = name;
    step.reactants = reactants;
    step.product_id = product_id;
    step.product_stoich = product_stoich;
    step.byproduct_formula = byp;
    step.yield = yield;
    step.cost_usd = cost_usd;
    lib.reactions.push_back(step);
}

// Build deterministic 220-reaction organic + solid-state battery precursor hypergraph
// spanning 3 targets:
//   1. Solid-State Sulfide Precursor (Li6PS5Cl Argyrodite)         — 74 reactions
//   2. Fluorinated Electrolyte Salt (LiDFOB, LiBC2O4F2)            — 73 reactions
//   3. Macrocycle Drug Lead (Kinase-Macrocycle, C18H22N4O4F)       — 73 reactions
inline HypergraphBenchmark build_retrosynthesis_hypergraph() {
    HypergraphBenchmark hb;
    auto& lib = hb.lib;

    auto add_mol = [&](const std::string& name, Formula f, bool commercial) -> int {
        int id = static_cast<int>(lib.molecules.size());
        lib.molecules.push_back({id, name, f, commercial});
        return id;
    };

    // ========================================================================
    // Sub-network 1: Solid-State Sulfide Precursor (Li6PS5Cl Argyrodite)
    // ========================================================================
    const int m_Li2S   = add_mol("Li2S",      Formula{0,0,0,0,0,0,1,2,0,0}, true);
    const int m_P2S5   = add_mol("P2S5",      Formula{0,0,0,0,0,2,5,0,0,0}, true);
    const int m_LiCl   = add_mol("LiCl",      Formula{0,0,0,0,0,0,0,1,1,0}, true);
    const int m_LiOH   = add_mol("LiOH",      Formula{0,1,0,1,0,0,0,1,0,0}, true);
    const int m_H2S    = add_mol("H2S",       Formula{0,2,0,0,0,0,1,0,0,0}, true);
    const int m_S      = add_mol("S_elem",    Formula{0,0,0,0,0,0,1,0,0,0}, true);
    const int m_LiH    = add_mol("LiH",       Formula{0,1,0,0,0,0,0,1,0,0}, true);
    const int m_PCl3   = add_mol("PCl3",      Formula{0,0,0,0,0,1,0,0,3,0}, true);

    // Intermediates for Li6PS5Cl
    const int m_Li2S_wet   = add_mol("Li2S_wet_refined", Formula{0,0,0,0,0,0,1,2,0,0}, false);
    const int m_Li2S_hyd   = add_mol("Li2S_hydride_syn", Formula{0,0,0,0,0,0,1,2,0,0}, false);
    const int m_PSCl3      = add_mol("PSCl3",            Formula{0,0,0,0,0,1,1,0,3,0}, false);
    const int m_Li3PS4_a   = add_mol("Li3PS4_melt",      Formula{0,0,0,0,0,1,4,3,0,0}, false);
    const int m_Li3PS4_b   = add_mol("Li3PS4_beta_BM",   Formula{0,0,0,0,0,1,4,3,0,0}, false);
    const int m_Li3PS4_s   = add_mol("Li3PS4_solv_THF",  Formula{0,0,0,0,0,1,4,3,0,0}, false);
    const int m_Li7P3S11   = add_mol("Li7P3S11_pre",     Formula{0,0,0,0,0,3,11,7,0,0}, false);
    const int m_Li5PS4Cl2  = add_mol("Li5PS4Cl2_int",    Formula{0,0,0,0,0,1,4,5,2,0}, false);
    const int m_Li6PS5Cl   = add_mol("Li6PS5Cl_Argyrodite", Formula{0,0,0,0,0,1,5,6,1,0}, false);

    // Greedy BFS 2-hop trap (placed first so unweighted BFS discovers 2-step high-cost/low-yield route)
    add_balanced_reaction(lib, "Melt_Li3PS4_direct", {{m_Li2S, 3}, {m_P2S5, 1}}, m_Li3PS4_a, 2, 0.70, 148.0);
    add_balanced_reaction(lib, "Melt_Argyrodite_direct", {{m_Li3PS4_a, 1}, {m_Li2S, 1}, {m_LiCl, 1}}, m_Li6PS5Cl, 1, 0.72, 162.0);

    // High-yield & low-cost multi-step Pareto pathways for Li6PS5Cl
    // Stage 1: Wet & hydride Li2S synthesis + PSCl3 + Li3PS4 polymorphs
    for (int k = 0; k < 10; ++k) {
        double y = 0.86 + 0.011 * k;
        double c = 18.0 + 3.5 * k;
        add_balanced_reaction(lib, "Wet_Li2S_route_" + std::to_string(k),
                              {{m_LiOH, 2}, {m_H2S, 1}}, m_Li2S_wet, 1, y, c);
    }
    for (int k = 0; k < 8; ++k) {
        double y = 0.88 + 0.012 * k;
        double c = 26.0 + 4.2 * k;
        add_balanced_reaction(lib, "Hydride_Li2S_route_" + std::to_string(k),
                              {{m_LiH, 2}, {m_S, 1}}, m_Li2S_hyd, 1, y, c);
    }
    for (int k = 0; k < 6; ++k) {
        double y = 0.87 + 0.015 * k;
        double c = 24.0 + 5.0 * k;
        add_balanced_reaction(lib, "PSCl3_sulfidation_" + std::to_string(k),
                              {{m_PCl3, 1}, {m_S, 1}}, m_PSCl3, 1, y, c);
    }
    // Stage 2: beta-Li3PS4 ball-mill & THF-solvated routes
    for (int k = 0; k < 10; ++k) {
        double y = 0.85 + 0.012 * k;
        double c = 28.0 + 5.8 * k;
        add_balanced_reaction(lib, "BallMill_beta_Li3PS4_" + std::to_string(k),
                              {{m_Li2S_wet, 3}, {m_P2S5, 1}}, m_Li3PS4_b, 2, y, c);
    }
    for (int k = 0; k < 10; ++k) {
        double y = 0.89 + 0.009 * k;
        double c = 40.0 + 6.5 * k;
        add_balanced_reaction(lib, "THF_solv_Li3PS4_" + std::to_string(k),
                              {{m_Li2S_hyd, 3}, {m_P2S5, 1}}, m_Li3PS4_s, 2, y, c);
    }
    // Stage 3: Li7P3S11 & Li5PS4Cl2 intermediates
    for (int k = 0; k < 8; ++k) {
        double y = 0.84 + 0.016 * k;
        double c = 32.0 + 6.0 * k;
        add_balanced_reaction(lib, "Li7P3S11_anneal_" + std::to_string(k),
                              {{m_Li2S_wet, 7}, {m_P2S5, 3}}, m_Li7P3S11, 2, y, c);
    }
    for (int k = 0; k < 6; ++k) {
        double y = 0.86 + 0.018 * k;
        double c = 34.0 + 5.5 * k;
        add_balanced_reaction(lib, "Li5PS4Cl2_via_PSCl3_" + std::to_string(k),
                              {{m_PSCl3, 1}, {m_Li2S_hyd, 3}}, m_Li5PS4Cl2, 1, y, c);
    }
    // Final Argyrodite assembly (14 variants -> total 74 reactions in Sub-network 1)
    for (int k = 0; k < 5; ++k) {
        double y = 0.87 + 0.022 * k;
        double c = 30.0 + 11.0 * k;
        add_balanced_reaction(lib, "Argyrodite_from_beta_" + std::to_string(k),
                              {{m_Li3PS4_b, 1}, {m_Li2S, 1}, {m_LiCl, 1}}, m_Li6PS5Cl, 1, y, c);
    }
    for (int k = 0; k < 5; ++k) {
        double y = 0.90 + 0.018 * k;
        double c = 45.0 + 12.0 * k;
        add_balanced_reaction(lib, "Argyrodite_from_solv_" + std::to_string(k),
                              {{m_Li3PS4_s, 1}, {m_Li2S, 1}, {m_LiCl, 1}}, m_Li6PS5Cl, 1, y, c);
    }
    for (int k = 0; k < 4; ++k) {
        double y = 0.85 + 0.028 * k;
        double c = 24.0 + 10.0 * k;
        // 1 Li7P3S11 + 4 Li2S + 3 LiCl -> 3 Li6PS5Cl (Li: 7+8+3=18, P:3, S:11+4=15, Cl:3)
        add_balanced_reaction(lib, "Argyrodite_from_Li7P3S11_" + std::to_string(k),
                              {{m_Li7P3S11, 1}, {m_Li2S, 4}, {m_LiCl, 3}}, m_Li6PS5Cl, 3, y, c);
    }

    // ========================================================================
    // Sub-network 2: Fluorinated Electrolyte Salt (LiDFOB, LiBC2O4F2)
    // ========================================================================
    const int m_LiBF4   = add_mol("LiBF4",       Formula{0,0,0,0,4,0,0,1,0,1}, true);
    const int m_H2C2O4  = add_mol("H2C2O4",      Formula{2,2,0,4,0,0,0,0,0,0}, true);
    const int m_BOH3    = add_mol("B(OH)3",      Formula{0,3,0,3,0,0,0,0,0,1}, true);
    const int m_BF3     = add_mol("BF3",         Formula{0,0,0,0,3,0,0,0,0,1}, true);
    const int m_LiF     = add_mol("LiF",         Formula{0,0,0,0,1,0,0,1,0,0}, true);
    const int m_HF      = add_mol("HF",          Formula{0,1,0,0,1,0,0,0,0,0}, true);
    const int m_Li2CO3  = add_mol("Li2CO3",      Formula{1,0,0,3,0,0,0,2,0,0}, true);

    // Intermediates for LiDFOB
    const int m_LiDFOB_crude = add_mol("LiDFOB_crude",    Formula{2,0,0,4,2,0,0,1,0,1}, false);
    const int m_HBF4_int     = add_mol("HBF4_anhydrous",  Formula{0,1,0,0,4,0,0,0,0,1}, false);
    const int m_LiBF4_syn    = add_mol("LiBF4_clean",     Formula{0,0,0,0,4,0,0,1,0,1}, false);
    const int m_LiBOB_int    = add_mol("LiBOB_int",       Formula{4,0,0,8,0,0,0,1,0,1}, false);
    const int m_Li2C2O4_syn  = add_mol("Li2C2O4_pure",    Formula{2,0,0,4,0,0,0,2,0,0}, false);
    const int m_LiDFOB       = add_mol("LiDFOB_BatteryGrade", Formula{2,0,0,4,2,0,0,1,0,1}, false);

    // Greedy BFS 2-hop trap (placed first: LiBF4 + H2C2O4 -> LiDFOB_crude -> LiDFOB)
    // LHS: LiBF4 + H2C2O4 = Li B C2 H2 O4 F4 = LiBC2O4F2 + 2 HF
    add_balanced_reaction(lib, "Direct_HF_Elim_Crude", {{m_LiBF4, 1}, {m_H2C2O4, 1}}, m_LiDFOB_crude, 1, 0.64, 185.0);
    add_balanced_reaction(lib, "Recryst_LiDFOB_Crude", {{m_LiDFOB_crude, 1}}, m_LiDFOB, 1, 0.78, 135.0);

    // Multi-step Pareto routes for LiDFOB (71 additional reactions -> 73 total)
    // B(OH)3 + 4 HF -> HBF4 + 3 H2O
    for (int k = 0; k < 10; ++k) {
        double y = 0.88 + 0.010 * k;
        double c = 14.0 + 3.0 * k;
        add_balanced_reaction(lib, "Fluoroboric_acid_syn_" + std::to_string(k),
                              {{m_BOH3, 1}, {m_HF, 4}}, m_HBF4_int, 1, y, c);
    }
    // 2 HBF4 + Li2CO3 -> 2 LiBF4_clean + H2O + CO2
    for (int k = 0; k < 10; ++k) {
        double y = 0.87 + 0.011 * k;
        double c = 18.0 + 3.8 * k;
        add_balanced_reaction(lib, "Neutralize_LiBF4_clean_" + std::to_string(k),
                              {{m_HBF4_int, 2}, {m_Li2CO3, 1}}, m_LiBF4_syn, 2, y, c);
    }
    // Li2CO3 + H2C2O4 -> Li2C2O4_pure + H2O + CO2
    for (int k = 0; k < 10; ++k) {
        double y = 0.89 + 0.009 * k;
        double c = 15.0 + 3.2 * k;
        add_balanced_reaction(lib, "Lithiation_oxalate_" + std::to_string(k),
                              {{m_Li2CO3, 1}, {m_H2C2O4, 1}}, m_Li2C2O4_syn, 1, y, c);
    }
    // 2 B(OH)3 + 4 H2C2O4 + Li2CO3 -> 2 LiBOB + 7 H2O + CO2
    for (int k = 0; k < 12; ++k) {
        double y = 0.85 + 0.011 * k;
        double c = 26.0 + 5.0 * k;
        add_balanced_reaction(lib, "LiBOB_condensation_" + std::to_string(k),
                              {{m_BOH3, 2}, {m_H2C2O4, 4}, {m_Li2CO3, 1}}, m_LiBOB_int, 2, y, c);
    }
    // Final LiDFOB steps (29 variants):
    // Route A: LiBOB + LiBF4_clean -> 2 LiDFOB (exact: Li2 B2 C4 O8 F4 == 2 * LiBC2O4F2, zero byproduct!)
    for (int k = 0; k < 10; ++k) {
        double y = 0.90 + 0.009 * k;
        double c = 28.0 + 7.5 * k;
        add_balanced_reaction(lib, "Disproportionation_LiBOB_LiBF4_" + std::to_string(k),
                              {{m_LiBOB_int, 1}, {m_LiBF4_syn, 1}}, m_LiDFOB, 2, y, c);
    }
    // Route B: Li2C2O4_pure + 2 BF3 -> LiDFOB + LiBF4 (byproduct LiBF4: Li B F4)
    for (int k = 0; k < 10; ++k) {
        double y = 0.88 + 0.011 * k;
        double c = 32.0 + 8.0 * k;
        add_balanced_reaction(lib, "BF3_oxalate_cleavage_" + std::to_string(k),
                              {{m_Li2C2O4_syn, 1}, {m_BF3, 2}}, m_LiDFOB, 1, y, c);
    }
    // Route C: LiBOB + BF3 + LiF -> 2 LiDFOB (exact: Li2 B2 C4 O8 F4 == 2 * LiBC2O4F2)
    for (int k = 0; k < 9; ++k) {
        double y = 0.89 + 0.011 * k;
        double c = 22.0 + 6.5 * k;
        add_balanced_reaction(lib, "LiBOB_BF3_LiF_exchange_" + std::to_string(k),
                              {{m_LiBOB_int, 1}, {m_BF3, 1}, {m_LiF, 1}}, m_LiDFOB, 2, y, c);
    }

    // ========================================================================
    // Sub-network 3: Macrocycle Drug Lead (Kinase-Macrocycle, C18H22N4O4F)
    // ========================================================================
    const int m_ArylF   = add_mol("FluoroPyrimidine_Core", Formula{6,5,2,0,1,0,0,0,1,0}, true); // C6H5N2FCl
    const int m_LinkerA = add_mol("AcidLinker_C4",         Formula{4,6,0,3,0,0,0,0,0,0}, true); // C4H6O3
    const int m_Diamine = add_mol("DiamineHinge_C4",       Formula{4,10,2,0,0,0,0,0,0,0}, true);// C4H10N2
    const int m_Tether  = add_mol("AlkylTether_C4",        Formula{4,8,0,2,0,0,0,0,0,0}, true); // C4H8O2

    // Intermediates for Macrocycle-Kinase-Lead (C18H22N4O4F)
    // Sum of all 4 building blocks: C18 H29 N4 O5 F Cl
    // Target C18 H22 N4 O4 F -> net leaving groups across sequence: HCl + H2O + 2 H2 (exact!)
    const int m_LinearCrude = add_mol("LinearPrecursor_Crude", Formula{18,26,4,5,1,0,0,0,0,0}, false); // after -HCl -H2
    const int m_FragLeft    = add_mol("ArylLinker_LeftFrag",   Formula{10,10,2,3,1,0,0,0,0,0}, false); // ArylF + LinkerA - HCl
    const int m_FragRight   = add_mol("AmideTether_RightFrag", Formula{8,16,2,1,0,0,0,0,0,0}, false);  // Diamine + Tether - H2O
    const int m_SecoAcid    = add_mol("SecoMacrocycle_Acid",   Formula{18,24,4,4,1,0,0,0,0,0}, false); // Left + Right - H2
    const int m_PreOrg      = add_mol("PreOrganized_Seco",     Formula{18,24,4,4,1,0,0,0,0,0}, false); // Template-assisted isomer
    const int m_MacroLead   = add_mol("Macrocycle_Kinase_Lead", Formula{18,22,4,4,1,0,0,0,0,0}, false);

    // Greedy BFS 2-hop trap (placed first: 1-pot linear assembly -> unassisted macrocyclization)
    add_balanced_reaction(lib, "OnePot_Linear_Crude",
                          {{m_ArylF, 1}, {m_LinkerA, 1}, {m_Diamine, 1}, {m_Tether, 1}},
                          m_LinearCrude, 1, 0.58, 225.0);
    add_balanced_reaction(lib, "Unassisted_HighDilution_Macrocyclization",
                          {{m_LinearCrude, 1}}, m_MacroLead, 1, 0.65, 235.0);

    // Convergent Pareto routes for Macrocycle_Kinase_Lead (71 additional reactions -> 73 total)
    // Left fragment: ArylF + LinkerA -> FragLeft + HCl
    for (int k = 0; k < 14; ++k) {
        double y = 0.84 + 0.010 * k;
        double c = 28.0 + 5.2 * k;
        add_balanced_reaction(lib, "Suzuki_ArylLinker_" + std::to_string(k),
                              {{m_ArylF, 1}, {m_LinkerA, 1}}, m_FragLeft, 1, y, c);
    }
    // Right fragment: Diamine + Tether -> FragRight + H2O
    for (int k = 0; k < 14; ++k) {
        double y = 0.85 + 0.0095 * k;
        double c = 22.0 + 4.8 * k;
        add_balanced_reaction(lib, "Amide_DiamineTether_" + std::to_string(k),
                              {{m_Diamine, 1}, {m_Tether, 1}}, m_FragRight, 1, y, c);
    }
    // Convergent coupling: FragLeft + FragRight -> SecoAcid + H2
    for (int k = 0; k < 15; ++k) {
        double y = 0.83 + 0.0105 * k;
        double c = 34.0 + 6.4 * k;
        add_balanced_reaction(lib, "Convergent_Coupling_Seco_" + std::to_string(k),
                              {{m_FragLeft, 1}, {m_FragRight, 1}}, m_SecoAcid, 1, y, c);
    }
    // Pre-organization chelation: SecoAcid -> PreOrg (isomerization / H-bond pre-organization)
    for (int k = 0; k < 10; ++k) {
        double y = 0.92 + 0.007 * k;
        double c = 16.0 + 3.5 * k;
        add_balanced_reaction(lib, "Template_PreOrganization_" + std::to_string(k),
                              {{m_SecoAcid, 1}}, m_PreOrg, 1, y, c);
    }
    // Final macrocyclization: SecoAcid -> MacroLead + H2 (9 variants) & PreOrg -> MacroLead + H2 (9 variants)
    for (int k = 0; k < 9; ++k) {
        double y = 0.78 + 0.020 * k;
        double c = 38.0 + 9.5 * k;
        add_balanced_reaction(lib, "RCM_Macrocyclization_Direct_" + std::to_string(k),
                              {{m_SecoAcid, 1}}, m_MacroLead, 1, y, c);
    }
    for (int k = 0; k < 9; ++k) {
        double y = 0.86 + 0.014 * k;
        double c = 42.0 + 8.5 * k;
        add_balanced_reaction(lib, "Templated_RCM_Macrocyclization_" + std::to_string(k),
                              {{m_PreOrg, 1}}, m_MacroLead, 1, y, c);
    }

    hb.targets = {
        {m_Li6PS5Cl, "Solid-State Sulfide Precursor", "Li6PS5Cl (Argyrodite)"},
        {m_LiDFOB,   "Fluorinated Electrolyte Salt",  "LiDFOB (LiBC2O4F2)"},
        {m_MacroLead,"Macrocycle Drug Lead",          "Macrocycle-Kinase-Lead (C18H22N4O4F)"}
    };
    return hb;
}

struct RoutePlan {
    std::vector<int> rxns; // Topological execution order
    double yield = 1.0;
    double cost_usd = 0.0;
    bool oracle_verified = false;
};

struct TargetRetroResult {
    TargetSpec target{};
    RoutePlan greedy_bfs{};
    RoutePlan best_yield{};
    RoutePlan best_cost{};
    std::vector<RoutePlan> pareto_frontier;
    bool all_pareto_verified = false;
    bool beats_greedy_both = false;
};

inline bool dominates(const RoutePlan& a, const RoutePlan& b) {
    return (a.yield >= b.yield - 1e-12) &&
           (a.cost_usd <= b.cost_usd + 1e-12) &&
           ((a.yield > b.yield + 1e-12) || (a.cost_usd < b.cost_usd - 1e-12));
}

inline void prune_pareto(std::vector<RoutePlan>& plans) {
    std::sort(plans.begin(), plans.end(), [](const RoutePlan& a, const RoutePlan& b) {
        if (std::abs(a.cost_usd - b.cost_usd) > 1e-12) {
            return a.cost_usd < b.cost_usd;
        }
        return a.yield > b.yield;
    });
    std::vector<RoutePlan> nd;
    nd.reserve(plans.size());
    double best_y = -1.0;
    for (const auto& p : plans) {
        if (p.yield > best_y + 1e-12) {
            nd.push_back(p);
            best_y = p.yield;
        }
    }
    plans = std::move(nd);
}

// Merge two topological reaction sequences without duplicating shared intermediate reactions
inline RoutePlan combine_reactant_plans(const std::vector<RoutePlan>& sub_plans,
                                        const ReactionStep& step,
                                        const ReactionLibrary& lib) {
    RoutePlan out;
    std::unordered_set<int> seen;
    for (const auto& sp : sub_plans) {
        for (int rid : sp.rxns) {
            if (seen.insert(rid).second) {
                out.rxns.push_back(rid);
            }
        }
    }
    out.rxns.push_back(step.id);

    out.yield = 1.0;
    out.cost_usd = 0.0;
    for (int rid : out.rxns) {
        const auto& r = lib.reactions[static_cast<std::size_t>(rid)];
        out.yield *= r.yield;
        out.cost_usd += r.cost_usd;
    }
    return out;
}

// Naive Greedy BFS baseline: finds minimum-hop route from commercial feedstocks to target
inline RoutePlan solve_greedy_bfs(const ReactionLibrary& lib, int target_id) {
    const std::size_t M = lib.molecules.size();
    std::vector<int> min_hops(M, std::numeric_limits<int>::max());
    std::vector<RoutePlan> plan_for(M);

    for (const auto& m : lib.molecules) {
        if (m.is_commercial) {
            min_hops[static_cast<std::size_t>(m.id)] = 0;
            plan_for[static_cast<std::size_t>(m.id)] = RoutePlan{{}, 1.0, 0.0, false};
        }
    }

    bool changed = true;
    while (changed) {
        changed = false;
        for (const auto& r : lib.reactions) {
            bool ready = true;
            int max_r_hops = 0;
            for (const auto& [mid, st] : r.reactants) {
                (void)st;
                if (min_hops[static_cast<std::size_t>(mid)] == std::numeric_limits<int>::max()) {
                    ready = false;
                    break;
                }
                max_r_hops = std::max(max_r_hops, min_hops[static_cast<std::size_t>(mid)]);
            }
            if (!ready) continue;

            const int cand_hops = max_r_hops + 1;
            const std::size_t pid = static_cast<std::size_t>(r.product_id);
            if (cand_hops < min_hops[pid]) {
                std::vector<RoutePlan> subs;
                for (const auto& [mid, st] : r.reactants) {
                    (void)st;
                    if (!lib.molecules[static_cast<std::size_t>(mid)].is_commercial) {
                        subs.push_back(plan_for[static_cast<std::size_t>(mid)]);
                    }
                }
                plan_for[pid] = combine_reactant_plans(subs, r, lib);
                min_hops[pid] = cand_hops;
                changed = true;
            }
        }
    }
    return plan_for[static_cast<std::size_t>(target_id)];
}

// Multi-Objective A* / Pareto Hypergraph Route Optimizer
// Computes admissible A* cost/yield lower bounds to target, then expands non-dominated
// Pareto frontier states across the reaction hypergraph.
inline std::vector<RoutePlan> solve_pareto_astar(const ReactionLibrary& lib, int target_id) {
    const std::size_t M = lib.molecules.size();

    // Build reverse adjacency for admissible A* heuristic h(m) -> target
    std::vector<std::vector<int>> outgoing_rxns(M);
    for (const auto& r : lib.reactions) {
        for (const auto& [mid, st] : r.reactants) {
            (void)st;
            outgoing_rxns[static_cast<std::size_t>(mid)].push_back(r.id);
        }
    }

    // Admissible reverse Dijkstra lower bound on remaining cost to target
    std::vector<double> h_cost(M, std::numeric_limits<double>::infinity());
    {
        using PQItem = std::pair<double, int>;
        std::priority_queue<PQItem, std::vector<PQItem>, std::greater<PQItem>> pq;
        h_cost[static_cast<std::size_t>(target_id)] = 0.0;
        pq.push({0.0, target_id});
        while (!pq.empty()) {
            auto [d, u] = pq.top();
            pq.pop();
            if (d > h_cost[static_cast<std::size_t>(u)] + 1e-12) continue;
            for (const auto& r : lib.reactions) {
                if (r.product_id == u) {
                    const double nd = d + r.cost_usd;
                    for (const auto& [mid, st] : r.reactants) {
                        (void)st;
                        if (nd < h_cost[static_cast<std::size_t>(mid)]) {
                            h_cost[static_cast<std::size_t>(mid)] = nd;
                            pq.push({nd, mid});
                        }
                    }
                }
            }
        }
    }

    // Pareto sets per molecule
    std::vector<std::vector<RoutePlan>> pareto(M);
    for (const auto& m : lib.molecules) {
        if (m.is_commercial) {
            pareto[static_cast<std::size_t>(m.id)].push_back(RoutePlan{{}, 1.0, 0.0, false});
        }
    }

    // A* priority queue over molecules ordered by best f = g_cost + h_cost
    struct MolNode {
        double f_score;
        int mol_id;
        bool operator>(const MolNode& o) const { return f_score > o.f_score; }
    };
    std::priority_queue<MolNode, std::vector<MolNode>, std::greater<MolNode>> open;
    for (const auto& m : lib.molecules) {
        if (m.is_commercial && std::isfinite(h_cost[static_cast<std::size_t>(m.id)])) {
            open.push({h_cost[static_cast<std::size_t>(m.id)], m.id});
        }
    }

    std::vector<std::size_t> expanded_version(M, 0);
    std::vector<std::size_t> current_version(M, 1);

    // Helper: Cartesian combination of reactant Pareto fronts for a reaction step
    auto expand_reaction = [&](const ReactionStep& r) -> bool {
        if (!std::isfinite(h_cost[static_cast<std::size_t>(r.product_id)])) {
            return false; // Pruned by A* reachability heuristic
        }
        std::vector<int> non_comm_reactants;
        for (const auto& [mid, st] : r.reactants) {
            (void)st;
            if (pareto[static_cast<std::size_t>(mid)].empty()) {
                return false;
            }
            if (!lib.molecules[static_cast<std::size_t>(mid)].is_commercial) {
                non_comm_reactants.push_back(mid);
            }
        }

        std::vector<RoutePlan> candidates;
        if (non_comm_reactants.empty()) {
            candidates.push_back(combine_reactant_plans({}, r, lib));
        } else if (non_comm_reactants.size() == 1) {
            const auto& p0 = pareto[static_cast<std::size_t>(non_comm_reactants[0])];
            candidates.reserve(p0.size());
            for (const auto& s0 : p0) {
                candidates.push_back(combine_reactant_plans({s0}, r, lib));
            }
        } else {
            // Recursive Cartesian product for multi-reactant convergent steps
            std::vector<RoutePlan> acc;
            std::vector<RoutePlan> cur;
            auto dfs = [&](auto&& self, std::size_t idx) -> void {
                if (idx == non_comm_reactants.size()) {
                    acc.push_back(combine_reactant_plans(cur, r, lib));
                    return;
                }
                for (const auto& sp : pareto[static_cast<std::size_t>(non_comm_reactants[idx])]) {
                    cur.push_back(sp);
                    self(self, idx + 1);
                    cur.pop_back();
                }
            };
            dfs(dfs, 0);
            candidates = std::move(acc);
        }

        const std::size_t pid = static_cast<std::size_t>(r.product_id);
        const std::size_t old_sz = pareto[pid].size();
        const double old_best_y = old_sz ? pareto[pid].back().yield : -1.0;
        const double old_min_c = old_sz ? pareto[pid].front().cost_usd : 1e30;

        bool inserted = false;
        for (const auto& cand : candidates) {
            bool is_dom = false;
            for (const auto& ex : pareto[pid]) {
                if (dominates(ex, cand) ||
                    (std::abs(ex.yield - cand.yield) < 1e-12 && std::abs(ex.cost_usd - cand.cost_usd) < 1e-12)) {
                    is_dom = true;
                    break;
                }
            }
            if (!is_dom) {
                pareto[pid].push_back(cand);
                inserted = true;
            }
        }
        if (inserted) {
            prune_pareto(pareto[pid]);
            const bool improved = (pareto[pid].size() != old_sz) ||
                                  (pareto[pid].back().yield > old_best_y + 1e-12) ||
                                  (pareto[pid].front().cost_usd < old_min_c - 1e-12);
            if (improved) {
                ++current_version[pid];
                return true;
            }
        }
        return false;
    };

    while (!open.empty()) {
        const MolNode top = open.top();
        open.pop();
        const std::size_t u = static_cast<std::size_t>(top.mol_id);
        if (expanded_version[u] == current_version[u]) {
            continue;
        }
        expanded_version[u] = current_version[u];

        for (int rid : outgoing_rxns[u]) {
            const auto& r = lib.reactions[static_cast<std::size_t>(rid)];
            if (expand_reaction(r)) {
                const std::size_t pid = static_cast<std::size_t>(r.product_id);
                const double g_min = pareto[pid].front().cost_usd;
                open.push({g_min + h_cost[pid], r.product_id});
            }
        }
    }

    return pareto[static_cast<std::size_t>(target_id)];
}

inline std::vector<TargetRetroResult> run_retrosynthesis_campaign(HypergraphBenchmark& hb) {
    hb = build_retrosynthesis_hypergraph();
    std::vector<TargetRetroResult> out;

    for (const auto& tgt : hb.targets) {
        TargetRetroResult res{};
        res.target = tgt;

        // 1. Greedy BFS baseline
        res.greedy_bfs = solve_greedy_bfs(hb.lib, tgt.target_id);
        {
            SynthesisRoute sr{tgt.target_id, res.greedy_bfs.rxns, res.greedy_bfs.yield, res.greedy_bfs.cost_usd};
            res.greedy_bfs.oracle_verified = oracle_v3::verify_retrosynthesis_route(hb.lib, sr).passed;
        }

        // 2. Multi-Objective A* Pareto Optimizer
        res.pareto_frontier = solve_pareto_astar(hb.lib, tgt.target_id);
        res.all_pareto_verified = !res.pareto_frontier.empty();
        for (auto& pt : res.pareto_frontier) {
            SynthesisRoute sr{tgt.target_id, pt.rxns, pt.yield, pt.cost_usd};
            pt.oracle_verified = oracle_v3::verify_retrosynthesis_route(hb.lib, sr).passed;
            if (!pt.oracle_verified) {
                res.all_pareto_verified = false;
            }
        }

        if (!res.pareto_frontier.empty()) {
            res.best_cost = res.pareto_frontier.front();
            res.best_yield = res.pareto_frontier.back();
            bool strictly_dominates_greedy = false;
            for (const auto& pt : res.pareto_frontier) {
                if (pt.yield > res.greedy_bfs.yield + 1e-6 && pt.cost_usd < res.greedy_bfs.cost_usd - 1e-6) {
                    strictly_dominates_greedy = true;
                    break;
                }
            }
            res.beats_greedy_both = strictly_dominates_greedy &&
                                    (res.best_yield.yield > res.greedy_bfs.yield) &&
                                    (res.best_cost.cost_usd < res.greedy_bfs.cost_usd);
        }
        out.push_back(res);
    }
    return out;
}

} // namespace northstar::mat::v9
