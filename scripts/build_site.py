#!/usr/bin/env python3
"""Generate Zero-CDN interactive SVG dashboard (site/index.html) from v1 through v10 silicon results."""

import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
V1_PATH = ROOT / "results" / "mat_v1_results.json"
V2_PATH = ROOT / "results" / "mat_v2_results.json"
V3_PATH = ROOT / "results" / "mat_v3_results.json"
V4_PATH = ROOT / "results" / "mat_v4_results.json"
V5_PATH = ROOT / "results" / "mat_v5_results.json"
V6_PATH = ROOT / "results" / "mat_v6_results.json"
V7_PATH = ROOT / "results" / "mat_v7_results.json"
V8_PATH = ROOT / "results" / "mat_v8_results.json"
V9_PATH = ROOT / "results" / "mat_v9_results.json"
V10_PATH = ROOT / "results" / "mat_v10_results.json"
OUT_PATH = ROOT / "site" / "index.html"


def main() -> int:
    for p in (V1_PATH, V2_PATH, V3_PATH, V4_PATH, V5_PATH, V6_PATH, V7_PATH, V8_PATH, V9_PATH, V10_PATH):
        if not p.exists():
            print(f"ERROR: {p} not found. Run bench_mat through bench_mat_v10 first.", file=sys.stderr)
            return 1

    d1 = json.loads(V1_PATH.read_text(encoding="utf-8"))
    d2 = json.loads(V2_PATH.read_text(encoding="utf-8"))
    d3 = json.loads(V3_PATH.read_text(encoding="utf-8"))
    d4 = json.loads(V4_PATH.read_text(encoding="utf-8"))
    d5 = json.loads(V5_PATH.read_text(encoding="utf-8"))
    d6 = json.loads(V6_PATH.read_text(encoding="utf-8"))
    d7 = json.loads(V7_PATH.read_text(encoding="utf-8"))
    d8 = json.loads(V8_PATH.read_text(encoding="utf-8"))
    d9 = json.loads(V9_PATH.read_text(encoding="utf-8"))
    d10 = json.loads(V10_PATH.read_text(encoding="utf-8"))

    for tag, d in (
        ("v1", d1), ("v2", d2), ("v3", d3), ("v4", d4), ("v5", d5),
        ("v6", d6), ("v7", d7), ("v8", d8), ("v9", d9), ("v10", d10),
    ):
        if not d.get("measured_on_silicon", False) or d.get("gpu_measured", True):
            print(f"ERROR: {tag} silicon/GPU provenance flags invalid.", file=sys.stderr)
            return 1
        if not d.get("all_gates_verified", False):
            print(f"ERROR: {tag} all_gates_verified is false.", file=sys.stderr)
            return 1

    # v1
    md_rows = d1["md_benchmarks"]
    peak_md = md_rows[-1]
    batt = d1["battery_optimization"]
    base = batt["baseline"]
    best_sig = batt["best_conductivity"]
    best_v = batt["best_voltage"]

    # v2
    mlip_rows = d2["mlip_benchmarks"]
    peak_mlip = mlip_rows[-1]
    arr = d2["nvt_arrhenius"]
    dock = d2["docking_admet"]

    # v3
    mad = d3["nacl_madelung"]
    ewald_rows = d3["ewald_benchmarks"]
    peak_ewald = ewald_rows[-1]
    elastics = d3["elastic_tensors"]["crystals"]
    retro = d3["retrosynthesis"]
    total_pareto_routes = sum(len(t["pareto_frontier"]) for t in retro["targets"])

    # v4
    scf_systems = d4["quantum_scf"]["systems"]
    peak_diis_gain = max(s["iter_speedup_x"] for s in scf_systems)
    cineb_rows = d4["cineb_barriers"]["electrolytes"]
    min_ea_row = min(cineb_rows, key=lambda r: r["barrier_eV"])
    gcmc = d4["gcmc_mof"]
    iso = gcmc["isotherm"]

    # v5
    ch_grids = d5["cahn_hilliard"]["grids"]
    peak_ch = ch_grids[-1]
    kmc_runs = d5["kmc_surface_diffusion"]["runs"]
    best_kmc_smooth = max(r["roughness_reduction_pct"] for r in kmc_runs)

    # v6
    lbm_poiseuille = d6["lbm_poiseuille"]["grids"]
    peak_lbm = lbm_poiseuille[-1]
    lbm_porous = d6["lbm_porous_electrode"]
    phonon_crystals = d6["phonon_dispersion"]["crystals"]
    licl_phonon = phonon_crystals[-1]

    # v7
    tb = d7["tight_binding"]
    tb_gr = tb["graphene"]
    tb_ssh_triv = tb["ssh"]["trivial"]
    tb_ssh_topo = tb["ssh"]["topological"]
    tb_si = tb["silicon_sp3"]
    negf = d7["negf_transport"]
    negf_wire = negf["wire_1d"]
    negf_rtd = negf["rtd_double_barrier"]
    negf_rib = negf["ribbon_2d"]

    # v8
    dfn = d8["dfn_battery_cell"]
    dfn_rates = dfn["rates"]
    kubo = d8["kubo_optical"]
    k_gr = kubo["graphene"]
    k_tmd = kubo["tmd_gapped"]

    # v9
    bte = d9["boltzmann_thermoelectric"]
    bte_wf = bte["wiedemann_franz"]
    bte_map = bte["map_2d"]
    bte_isos = bte["isotherms"]
    rrn = d9["percolation_rrn_3d"]
    rrn_fracs = rrn["fractions"]

    # v10
    fe = d10["ferroelectric_lgd"]
    fe_mats = fe["materials"]
    fe_sw = fe["sweep"]
    fe_dw = fe["domain_wall_2d"]
    npp = d10["nernst_planck_scl"]
    npp_llzo = npp["llzo_gouy_chapman"]
    npp_lpscl = npp["lpscl_gouy_chapman"]
    npp_steric = npp["steric_bikerman_sweep"]
    npp_sw = npp["sweep"]

    embedded_json = json.dumps({
        "v1": d1, "v2": d2, "v3": d3, "v4": d4, "v5": d5,
        "v6": d6, "v7": d7, "v8": d8, "v9": d9, "v10": d10,
    })

    v23_table_rows = [
        (
            f"<tr><td>{m['name']}</td>"
            f"<td class='accent'>{m['Pr_meas_C_m2']:.4f} C/m&sup2;</td>"
            f"<td>{m['Ec_meas_MV_m']:.2f} MV/m ({m['Ec_rel_err']*100:.2f}%)</td>"
            f"<td>{m['loop_area_MJ_m3']:.3f} MJ/m&sup3;</td>"
            f"<td>{m['max_dF_dP_residual']:.2e}</td>"
            f"<td>{m['max_piezo_strain_err']:.1e}</td>"
            f"<td class='pass'>{'PASS' if m['oracle_verified'] else 'FAIL'}</td></tr>"
        )
        for m in fe_mats
    ]

    v24_table_rows = [
        (
            f"<tr><td>LLZO {sc['phi0_V']:.2f} V</td>"
            f"<td class='accent'>{sc['surface_charge_C_m2']:.4f} C/m&sup2;</td>"
            f"<td>{sc['peak_c_over_c0']:.2f}&times; c_0</td>"
            f"<td>{sc['poisson_linf']:.2e}</td>"
            f"<td>{sc['charge_balance']:.2e}</td>"
            f"<td>{sc['newton_iters']}</td>"
            f"<td class='pass'>{'PASS' if sc['oracle_verified'] else 'FAIL'}</td></tr>"
        )
        for sc in npp_steric
    ]

    v21_table_rows = [
        (
            f"<tr><td>{s['T_K']:.0f} K</td>"
            f"<td class='accent'>{s['peak_ZT']:.4f}</td>"
            f"<td>{s['opt_mu_eV']:+.3f} eV</td>"
            f"<td>{s['opt_seebeck_uV_K']:.1f} &mu;V/K</td>"
            f"<td>{s['opt_power_factor_mW_mK2']:.2f} mW/(m&middot;K&sup2;)</td>"
            f"<td>{s['max_onsager_err']:.2e}</td>"
            f"<td class='pass'>{'PASS' if s['oracle_verified'] else 'FAIL'}</td></tr>"
        )
        for s in bte_isos
    ]

    v22_table_rows = [
        (
            f"<tr><td>{f['p_ceramic']:.2f} ({f['realized_ceramic_frac']:.3f})</td>"
            f"<td class='accent'>{f['sigma_eff_mS_cm']:.4f} mS/cm</td>"
            f"<td>[{f['sigma_series_mS_cm']:.4f}, {f['sigma_parallel_mS_cm']:.3f}]</td>"
            f"<td>{f['kirchhoff_rel_linf']:.2e}</td>"
            f"<td>{f['current_balance_rel_err']:.2e}</td>"
            f"<td>{f['cg_iters']}</td>"
            f"<td class='pass'>{'PASS' if f['oracle_verified'] else 'FAIL'}</td></tr>"
        )
        for f in rrn_fracs
    ]

    v19_table_rows = [
        (
            f"<tr><td>{r['C_rate']:.1f}C ({r['I_A']:.2f} A)</td>"
            f"<td>{r['V_init_V']:.4f} V</td><td>{r['V_avg_V']:.4f} V</td>"
            f"<td>{r['specific_energy_Wh_kg']:.1f} Wh/kg</td>"
            f"<td class='accent'>{r['specific_power_W_kg']:.1f} W/kg</td>"
            f"<td>{r['final_mass_rel_err']:.2e}</td>"
            f"<td class='pass'>{'PASS' if r['oracle_verified'] else 'FAIL'}</td></tr>"
        )
        for r in dfn_rates
    ]

    v20_table_rows = [
        (
            f"<tr><td>2D Graphene ({k_gr['nk']}&times;{k_gr['nk']} k-mesh)</td>"
            f"<td>{k_gr['scalar_ms']:.1f} ms</td><td>{k_gr['avx2_omp_ms']:.1f} ms</td>"
            f"<td class='accent'>{k_gr['speedup_x']:.2f}x</td>"
            f"<td>&sigma;/&sigma;_0 = {k_gr['plateau_mean']:.5f} (dev={k_gr['plateau_max_err']:.2e})</td>"
            f"<td>{k_gr['max_kk_err']:.2e}</td><td>{k_gr['f_sum_rel_err']:.2e}</td>"
            f"<td class='pass'>{'PASS' if k_gr['oracle_verified'] else 'FAIL'}</td></tr>"
        ),
        (
            f"<tr><td>2D Gapped Dirac / TMD (&Delta;={k_tmd['gap_eV']:.1f} eV)</td>"
            f"<td>&mdash;</td><td>{k_tmd['avx2_omp_ms']:.1f} ms</td><td>&mdash;</td>"
            f"<td>Onset={k_tmd['onset_energy_eV']:.3f} eV, subgap={k_tmd['subgap_max_sigma']:.1e}</td>"
            f"<td>{k_tmd['max_kk_err']:.2e}</td><td>{k_tmd['f_sum_rel_err']:.2e}</td>"
            f"<td class='pass'>{'PASS' if k_tmd['oracle_verified'] else 'FAIL'}</td></tr>"
        ),
    ]

    v17_table_rows = [
        (
            f"<tr><td>2D Graphene ({tb_gr['dos_nk']}&times;{tb_gr['dos_nk']})</td>"
            f"<td>{tb_gr['scalar_ms']:.2f} ms</td><td>{tb_gr['avx2_omp_ms']:.2f} ms</td>"
            f"<td class='accent'>{tb_gr['speedup_x']:.1f}x</td>"
            f"<td>Dirac gap={tb_gr['dirac_gap_K_eV']:.1e} eV, v_F={tb_gr['fermi_velocity_m_s']/1e5:.3f}&times;10&sup5; m/s</td>"
            f"<td>{tb_gr['max_eigenpair_err']:.2e}</td>"
            f"<td class='pass'>{'PASS' if tb_gr['oracle_verified'] else 'FAIL'}</td></tr>"
        ),
        (
            f"<tr><td>1D SSH Trivial (t1=1.4, t2=0.6)</td>"
            f"<td>&mdash;</td><td>&mdash;</td><td>&mdash;</td>"
            f"<td>Gap={tb_ssh_triv['band_gap_eV']:.2f} eV, Zak={tb_ssh_triv['zak_phase_rad']:.2e} (W=0)</td>"
            f"<td>{tb_ssh_triv['max_eigenpair_err']:.2e}</td>"
            f"<td class='pass'>{'PASS' if tb_ssh_triv['oracle_verified'] else 'FAIL'}</td></tr>"
        ),
        (
            f"<tr><td>1D SSH Topological (t1=0.6, t2=1.4)</td>"
            f"<td>&mdash;</td><td>&mdash;</td><td>&mdash;</td>"
            f"<td>Gap={tb_ssh_topo['band_gap_eV']:.2f} eV, Zak=&pi; (W=1), |E_edge|={tb_ssh_topo['min_abs_open_energy_eV']:.1e}</td>"
            f"<td>{tb_ssh_topo['max_eigenpair_err']:.2e}</td>"
            f"<td class='pass'>{'PASS' if tb_ssh_topo['oracle_verified'] else 'FAIL'}</td></tr>"
        ),
        (
            f"<tr><td>3D Silicon sp&sup3; ({tb_si['dos_nk']}&sup3; k-pts)</td>"
            f"<td>{tb_si['scalar_ms']:.2f} ms</td><td>{tb_si['omp_ms']:.2f} ms</td>"
            f"<td class='accent'>{tb_si['speedup_x']:.1f}x</td>"
            f"<td>Indirect={tb_si['indirect_gap_eV']:.3f} eV (Direct &Gamma;={tb_si['direct_gap_gamma_eV']:.2f} eV)</td>"
            f"<td>{tb_si['max_eigenpair_err']:.2e}</td>"
            f"<td class='pass'>{'PASS' if tb_si['oracle_verified'] else 'FAIL'}</td></tr>"
        ),
    ]

    v18_table_rows = [
        (
            f"<tr><td>1D Pristine Wire (L={negf_wire['L']})</td>"
            f"<td>{negf_wire['n_energy']:,}</td><td>&mdash;</td>"
            f"<td>max|T&minus;1|={negf_wire['max_ballistic_err']:.2e}</td>"
            f"<td>{negf_wire['max_dyson_err']:.2e}</td>"
            f"<td>{negf_wire['max_tm_err']:.2e}</td>"
            f"<td class='pass'>{'PASS' if negf_wire['oracle_verified'] else 'FAIL'}</td></tr>"
        ),
        (
            f"<tr><td>1D Symmetric RTD (L={negf_rtd['L']})</td>"
            f"<td>{negf_rtd['n_energy']:,}</td><td>&mdash;</td>"
            f"<td>T(E_r)={negf_rtd['peak_resonance_T']:.10f}, PVR={negf_rtd['iv_pvr']:.2f}x</td>"
            f"<td>{negf_rtd['max_dyson_err']:.2e}</td>"
            f"<td>{negf_rtd['max_tm_err']:.2e}</td>"
            f"<td class='pass'>{'PASS' if negf_rtd['oracle_verified'] else 'FAIL'}</td></tr>"
        ),
        (
            f"<tr><td>2D Ribbon Pristine ({negf_rib['W']}&times;{negf_rib['L']})</td>"
            f"<td>{negf_rib['n_energy']:,}</td>"
            f"<td class='accent'>{negf_rib['speedup_x']:.1f}x</td>"
            f"<td>{negf_rib['max_channels']} G_0 steps (err={negf_rib['pristine_step_err']:.1e})</td>"
            f"<td>{negf_rib['pristine_dyson_err']:.2e}</td>"
            f"<td>0.00e+00</td>"
            f"<td class='pass'>{'PASS' if negf_rib['oracle_verified'] else 'FAIL'}</td></tr>"
        ),
        (
            f"<tr><td>2D Ribbon Point Defect ({negf_rib['W']}&times;{negf_rib['L']})</td>"
            f"<td>{negf_rib['n_energy']:,}</td><td>&mdash;</td>"
            f"<td>Impurity scattering (unitarity={negf_rib['defect_unitarity_err']:.1e})</td>"
            f"<td>{negf_rib['defect_dyson_err']:.2e}</td>"
            f"<td>&mdash;</td>"
            f"<td class='pass'>{'PASS' if negf_rib['oracle_verified'] else 'FAIL'}</td></tr>"
        ),
    ]

    lbm_table_rows = []
    for g in lbm_poiseuille:
        lbm_table_rows.append(
            f"<tr>"
            f"<td>Poiseuille {g['Nx']}&times;{g['Ny']}</td>"
            f"<td>{g['n_steps']:,}</td>"
            f"<td>{g['scalar_ms']:.2f} ms</td>"
            f"<td>{g['avx2_omp_ms']:.2f} ms</td>"
            f"<td class='accent'>{g['speedup_x']:.1f}x</td>"
            f"<td>{g['mlups']:.1f}</td>"
            f"<td>{g['poiseuille_l2_rel']:.2e}</td>"
            f"<td>{g['mass_rel_err']:.2e}</td>"
            f"<td><span class='badge pass'>PASS</span></td>"
            f"</tr>"
        )
    lbm_table_rows.append(
        f"<tr>"
        f"<td>Porous Electrode {lbm_porous['Nx']}&times;{lbm_porous['Ny']} (&phi;={lbm_porous['porosity']:.3f})</td>"
        f"<td>{lbm_porous['n_steps']:,}</td>"
        f"<td>{lbm_porous['scalar_ms']:.2f} ms</td>"
        f"<td>{lbm_porous['avx2_omp_ms']:.2f} ms</td>"
        f"<td class='accent'>{lbm_porous['speedup_x']:.1f}x</td>"
        f"<td>{lbm_porous['mlups']:.1f}</td>"
        f"<td>k={lbm_porous['darcy_k']:.3f}, &tau;={lbm_porous['tortuosity']:.3f}</td>"
        f"<td>{lbm_porous['mass_rel_err']:.2e}</td>"
        f"<td><span class='badge pass'>PASS</span></td>"
        f"</tr>"
    )

    phonon_table_rows = []
    for c in phonon_crystals:
        phonon_table_rows.append(
            f"<tr>"
            f"<td>{c['name']}</td>"
            f"<td>{c['n_qpts']}</td>"
            f"<td class='accent'>{c['sound_velocity_m_s']:.2f} m/s</td>"
            f"<td>{c['acoustic_max_rad_ps']:.4f}</td>"
            f"<td>{c['optical_min_rad_ps']:.4f}</td>"
            f"<td class='accent'>{c['band_gap_rad_ps']:.4f} rad/ps</td>"
            f"<td>{c['debye_temp_K']:.1f} K</td>"
            f"<td>{c['max_eigenpair_err']:.2e}</td>"
            f"<td><span class='badge pass'>PASS</span></td>"
            f"</tr>"
        )

    ch_table_rows = []
    for g in ch_grids:
        ch_table_rows.append(
            f"<tr>"
            f"<td>{g['N']}&times;{g['N']}</td>"
            f"<td>{g['n_steps']}</td>"
            f"<td>{g['scalar_ms']:.2f} ms</td>"
            f"<td>{g['avx2_omp_ms']:.2f} ms</td>"
            f"<td class='accent'>{g['speedup_x']:.1f}x</td>"
            f"<td>{g['initial_free_energy']:.1f} &rarr; {g['final_free_energy']:.1f}</td>"
            f"<td>{g['max_mass_err']:.2e}</td>"
            f"<td>{g['mu_linf_err']:.2e}</td>"
            f"<td><span class='badge pass'>PASS</span></td>"
            f"</tr>"
        )

    kmc_table_rows = []
    for r in kmc_runs:
        kmc_table_rows.append(
            f"<tr>"
            f"<td>{r['temperature_K']:.0f} K</td>"
            f"<td>{r['num_events']:,}</td>"
            f"<td>{r['total_time_s']:.2e} s</td>"
            f"<td>{r['initial_roughness']:.3f} &rarr; {r['final_roughness']:.3f}</td>"
            f"<td class='accent'>&minus;{r['roughness_reduction_pct']:.1f}%</td>"
            f"<td>{r['total_rate_rel_err']:.2e}</td>"
            f"<td>{r['initial_atoms']}/{r['final_atoms']}</td>"
            f"<td><span class='badge pass'>PASS</span></td>"
            f"</tr>"
        )

    scf_table_rows = []
    for s in scf_systems:
        scf_table_rows.append(
            f"<tr>"
            f"<td>{s['name']}</td>"
            f"<td>{s['sites']}</td>"
            f"<td>{s['linear_iters']}</td>"
            f"<td>{s['diis_iters']}</td>"
            f"<td class='accent'>{s['iter_speedup_x']:.1f}x</td>"
            f"<td>{s['band_gap_eV']:.4f} eV</td>"
            f"<td>{s['eigenpair_linf_err']:.2e}</td>"
            f"<td>{s['scf_residual_linf']:.2e}</td>"
            f"<td><span class='badge pass'>PASS</span></td>"
            f"</tr>"
        )

    cineb_table_rows = []
    for c in cineb_rows:
        cineb_table_rows.append(
            f"<tr>"
            f"<td>{c['composition']}</td>"
            f"<td>{c['family']}</td>"
            f"<td class='accent'>{c['barrier_eV']:.4f} eV</td>"
            f"<td>{c['saddle_grad_linf']:.2e}</td>"
            f"<td>{c['tangent_curvature']:.3f}</td>"
            f"<td>{c['iterations']}</td>"
            f"<td><span class='badge pass'>PASS</span></td>"
            f"</tr>"
        )

    ewald_table_rows = []
    for r in ewald_rows:
        ewald_table_rows.append(
            f"<tr>"
            f"<td>{r['N']:,}</td>"
            f"<td>{r['box_L_A']:.2f} &Aring;</td>"
            f"<td>{r['alpha']:.2f} / k={r['k_max']}</td>"
            f"<td>{r['scalar_ms']:.3f} ms</td>"
            f"<td>{r['v7_avx2_ms']:.3f} ms</td>"
            f"<td class='accent'>{r['speedup_x']:.1f}x</td>"
            f"<td>{r['force_linf_err']:.2e}</td>"
            f"<td>{r['energy_rel_err']:.2e}</td>"
            f"<td><span class='badge pass'>PASS</span></td>"
            f"</tr>"
        )

    elastic_table_rows = []
    for c in elastics:
        elastic_table_rows.append(
            f"<tr>"
            f"<td>{c['name']}</td>"
            f"<td>{c['a0_A']:.3f} &Aring;</td>"
            f"<td>{c['C11_GPa']:.2f}</td>"
            f"<td>{c['C12_GPa']:.2f}</td>"
            f"<td>{c['C44_GPa']:.2f}</td>"
            f"<td>{c['K_VRH_GPa']:.2f}</td>"
            f"<td>{c['G_VRH_GPa']:.2f}</td>"
            f"<td>{c['poisson_ratio']:.3f}</td>"
            f"<td class='accent'>{c['cauchy_pressure_GPa']:+.2f}</td>"
            f"<td><span class='badge pass'>PASS</span></td>"
            f"</tr>"
        )

    md_table_rows = []
    for r in md_rows:
        md_table_rows.append(
            f"<tr>"
            f"<td>{r['N']:,}</td>"
            f"<td>{r['box_L_A']:.2f} &Aring;</td>"
            f"<td>{r['v0_force_ms']:.3f} ms</td>"
            f"<td>{r['v1_force_ms']:.3f} ms</td>"
            f"<td>{r['v2_nve_ms_per_step']:.3f} ms</td>"
            f"<td class='accent'>{r['speedup_nve_v2_vs_v0']:.1f}x</td>"
            f"<td>{r['v2_force_linf_err']:.2e}</td>"
            f"<td>{r['nve_rel_energy_drift']:.2e}</td>"
            f"<td><span class='badge pass'>PASS</span></td>"
            f"</tr>"
        )

    mlip_table_rows = []
    for r in mlip_rows:
        mlip_table_rows.append(
            f"<tr>"
            f"<td>{r['N']:,}</td>"
            f"<td>{r['box_L_A']:.2f} &Aring;</td>"
            f"<td>{r['scalar_ms']:.3f} ms</td>"
            f"<td>{r['v4_avx2_ms']:.3f} ms</td>"
            f"<td class='accent'>{r['speedup_x']:.1f}x</td>"
            f"<td>{r['force_linf_err']:.2e}</td>"
            f"<td>{r['energy_rel_err']:.2e}</td>"
            f"<td>{r['virial_pressure_err']:.2e}</td>"
            f"<td><span class='badge pass'>PASS</span></td>"
            f"</tr>"
        )

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>NorthStar-Mat v10.0.0 — Ferroelectric LGD Hysteresis, Solid-State Nernst-Planck-Poisson SCL, Boltzmann Thermoelectrics, 3D Percolation RRN, C ABI v10 &amp; Multi-Scale Physics Dashboard</title>
<style>
  :root {{
    --bg: #0b1017;
    --panel: #131b26;
    --border: #223044;
    --text: #e6edf3;
    --muted: #8b9bb0;
    --accent: #38bdf8;
    --green: #34d399;
    --amber: #fbbf24;
    --violet: #a78bfa;
    --red: #f87171;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    padding: 28px 20px 60px;
    background: var(--bg);
    color: var(--text);
    font-family: ui-sans-serif, system-ui, -apple-system, Segoe UI, Roboto, Helvetica, Arial, sans-serif;
    line-height: 1.5;
  }}
  .wrap {{ max-width: 1200px; margin: 0 auto; }}
  header {{
    display: flex; flex-wrap: wrap; justify-content: space-between; align-items: baseline;
    border-bottom: 1px solid var(--border); padding-bottom: 16px; margin-bottom: 24px;
  }}
  h1 {{ margin: 0; font-size: 1.65rem; letter-spacing: -0.02em; }}
  .sub {{ color: var(--muted); font-size: 0.92rem; margin-top: 4px; }}
  .pill {{
    display: inline-block; padding: 4px 10px; border-radius: 999px;
    font-size: 0.78rem; font-weight: 600; background: #0f2922; color: var(--green);
    border: 1px solid #1e5243;
  }}
  .section-title {{
    font-size: 0.85rem; text-transform: uppercase; letter-spacing: 0.08em;
    color: var(--accent); margin: 28px 0 12px; font-weight: 700;
  }}
  .kpis {{
    display: grid; grid-template-columns: repeat(auto-fit, minmax(210px, 1fr));
    gap: 14px; margin-bottom: 22px;
  }}
  .kpi {{
    background: var(--panel); border: 1px solid var(--border); border-radius: 10px; padding: 16px;
  }}
  .kpi-label {{ color: var(--muted); font-size: 0.78rem; text-transform: uppercase; letter-spacing: 0.04em; }}
  .kpi-val {{ font-size: 1.55rem; font-weight: 700; margin-top: 4px; color: var(--accent); }}
  .kpi-val.green {{ color: var(--green); }}
  .kpi-val.violet {{ color: var(--violet); }}
  .kpi-sub {{ color: var(--muted); font-size: 0.8rem; margin-top: 4px; }}
  .grid-2 {{
    display: grid; grid-template-columns: repeat(auto-fit, minmax(460px, 1fr));
    gap: 18px; margin-bottom: 22px;
  }}
  .card {{
    background: var(--panel); border: 1px solid var(--border); border-radius: 10px; padding: 18px;
    margin-bottom: 20px;
  }}
  .card h2 {{ margin: 0 0 6px; font-size: 1.06rem; }}
  .card p.desc {{ margin: 0 0 12px; color: var(--muted); font-size: 0.84rem; }}
  .tabs {{ display: flex; flex-wrap: wrap; gap: 6px; margin-bottom: 10px; }}
  .tab-btn {{
    background: #0d141e; color: var(--muted); border: 1px solid var(--border);
    border-radius: 6px; padding: 4px 10px; font-size: 0.78rem; cursor: pointer;
  }}
  .tab-btn.active {{ background: #16293d; color: var(--accent); border-color: var(--accent); font-weight: 600; }}
  svg {{ width: 100%; height: auto; display: block; background: #0d141e; border-radius: 8px; border: 1px solid #1c2838; }}
  .inspector {{
    margin-top: 10px; padding: 10px 12px; background: #0d141e; border: 1px solid #1c2838;
    border-radius: 8px; font-size: 0.83rem; color: var(--text); min-height: 44px;
  }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.85rem; }}
  th, td {{ padding: 9px 10px; border-bottom: 1px solid var(--border); text-align: right; }}
  th:first-child, td:first-child {{ text-align: left; }}
  th {{ color: var(--muted); font-weight: 600; font-size: 0.76rem; text-transform: uppercase; }}
  td.accent {{ color: var(--accent); font-weight: 700; }}
  .badge.pass {{
    background: #0f2922; color: var(--green); border: 1px solid #1e5243;
    padding: 2px 8px; border-radius: 6px; font-size: 0.74rem; font-weight: 700;
  }}
  footer {{ margin-top: 28px; color: var(--muted); font-size: 0.8rem; text-align: center; }}
</style>
</head>
<body>
<div class="wrap">
  <header>
    <div>
      <h1>NorthStar-Mat v10.0.0</h1>
      <div class="sub">Hardware-Verified Ferroelectric LGD Hysteresis &amp; Piezoelectric Coupling (v23), Solid-State Electrolyte Nernst-Planck-Poisson Space-Charge Layer (v24), Unified C ABI v10 &amp; Python SDK, Boltzmann Thermoelectrics, 3D Percolation RRN, DFN Battery, Kubo Optical, Tight-Binding, NEGF, LBM, Phonons, Cahn-Hilliard, KMC, Quantum SCF, CI-NEB, GCMC, Ewald &amp; MLIP (x86_64 AVX2+FMA, {d10['omp_threads']}-Core OpenMP, Zero-CDN)</div>
    </div>
    <span class="pill">V1 &ndash; V10 ORACLES VERIFIED &bull; C ABI v10 &bull; MEASURED ON SILICON (CPU)</span>
  </header>

  <div class="section-title">v10.0.0 — Ferroelectric LGD Hysteresis &amp; Piezoelectric Coupling (v23), Solid-State Nernst-Planck-Poisson SCL (v24) &amp; Unified C ABI v10</div>
  <section class="kpis">
    <div class="kpi">
      <div class="kpi-label">v23 LGD (T, E) Sweep ({fe_sw['n_T']}&times;{fe_sw['n_E']}={fe_sw['total_points']:,} pts)</div>
      <div class="kpi-val green">{fe_sw['speedup_x']:.2f}x</div>
      <div class="kpi-sub">{fe_sw['scalar_ms']:.1f} ms scalar &rarr; {fe_sw['avx2_omp_ms']:.1f} ms AVX2+OMP &bull; |dF/dP| = {fe['max_dF_dP_residual']:.1e} &bull; diff = {fe_sw['scalar_vs_avx2_diff']:.1e}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v23 2D Domain Wall &amp; Piezo Coupling</div>
      <div class="kpi-val">{fe_dw['wall_width_meas_nm']:.3f} nm</div>
      <div class="kpi-sub">PZT-5H &xi;_exact = {fe_dw['wall_width_exact_nm']:.3f} nm &bull; F: {fe_dw['F_initial']:.0f} &rarr; {fe_dw['F_final']:.0f} &bull; piezo err = {fe['max_piezo_strain_err']:.1e}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v24 NPP SCL Sweep ({npp_sw['n_V']}&times;{npp_sw['n_T']}={npp_sw['total_profiles']} profiles)</div>
      <div class="kpi-val violet">{npp_sw['speedup_x']:.2f}x</div>
      <div class="kpi-sub">{npp_sw['scalar_ms']:.1f} ms scalar &rarr; {npp_sw['avx2_omp_ms']:.1f} ms AVX2+OMP &bull; pois = {npp['max_poisson_linf']:.1e} &bull; bal = {npp['max_charge_balance']:.1e}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Unified C ABI v10 + Python SDK</div>
      <div class="kpi-val green">16 / 16 Exported</div>
      <div class="kpi-sub">libnorthstar_mat.so (ABI v10) &bull; v5+v6+v7+v8+v9+v10 Backwards-Compat PASS</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v23 Ferroelectric LGD P-E Hysteresis Loops (PZT-5H, BaTiO3, HZO)</h2>
      <p class="desc">Exact Newton-Raphson branch continuation (|&part;F/&part;P| &lt; 1e-11 MV/m, analytical P_r &amp; E_c &lt; 1%, positive dissipation &oint;E dP &gt; 0, and exact piezoelectric strain S = s^E T + d E &lt; 1e-12 vs ORACLE_V10.sha256).</p>
      <div class="tabs" id="lgd-tabs"></div>
      <svg id="lgd-svg" viewBox="0 0 540 310" role="img" aria-label="Ferroelectric LGD P-E hysteresis loops"></svg>
      <div class="inspector" id="lgd-info">Switch tabs to inspect PZT-5H, BaTiO3, and HZO ferroelectric P-E hysteresis loops.</div>
    </div>
    <div class="card">
      <h2>v24 Solid-State Electrolyte Nernst-Planck-Poisson SCL (LLZO &amp; LPSCl)</h2>
      <p class="desc">Damped Newton-Raphson / Scharfetter-Gummel solver: exact Gouy-Chapman profile (LLZO err = {npp_llzo['gouy_chapman_rel_err']:.2e}, LPSCl err = {npp_lpscl['gouy_chapman_rel_err']:.2e}), discrete Gauss electroneutrality (&lt; 1e-11), and high-field Bikerman steric saturation.</p>
      <div class="tabs" id="npp-tabs"></div>
      <svg id="npp-svg" viewBox="0 0 540 310" role="img" aria-label="Solid-state electrolyte space-charge layer potential and Bikerman saturation"></svg>
      <div class="inspector" id="npp-info">Switch tabs to inspect LLZO Gouy-Chapman potential profile &phi;(x) or Bikerman steric surface-charge saturation.</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v23 Ferroelectric Materials Summary (300 K, T_stress = 25 MPa)</h2>
      <table>
        <thead>
          <tr>
            <th>Material</th>
            <th>Remnant P_r</th>
            <th>Coercive E_c (err)</th>
            <th>Loop Area</th>
            <th>|&part;F/&part;P|</th>
            <th>Piezo Err</th>
            <th>Oracle v10</th>
          </tr>
        </thead>
        <tbody>
          {''.join(v23_table_rows)}
        </tbody>
      </table>
    </div>
    <div class="card">
      <h2>v24 LLZO High-Field Bikerman Steric Overpotential Sweep (&nu; = 0.05)</h2>
      <table>
        <thead>
          <tr>
            <th>Interface Bias</th>
            <th>Surface Charge</th>
            <th>Peak c / c_0</th>
            <th>Poisson L_&infin;</th>
            <th>Charge Bal</th>
            <th>Iters</th>
            <th>Oracle v10</th>
          </tr>
        </thead>
        <tbody>
          {''.join(v24_table_rows)}
        </tbody>
      </table>
    </div>
  </section>

  <div class="section-title">v9.0.0 — Semi-Classical Boltzmann Transport Thermoelectrics (v21), 3D Percolation RRN Composite Electrolyte (v22) &amp; Unified C ABI v9</div>
  <section class="kpis">
    <div class="kpi">
      <div class="kpi-label">v21 Bi2Te3 Peak ZT (E_g=0.15 eV)</div>
      <div class="kpi-val green">{bte['peak_ZT']:.4f}</div>
      <div class="kpi-sub">Wiedemann-Franz rel err = {bte_wf['rel_err']:.2e} &bull; Onsager err = {bte['max_onsager_err']:.1e}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v21 2D (&mu;, T) Map ({bte_map['n_mu']}&times;{bte_map['n_T']}={bte_map['total_points']:,} pts)</div>
      <div class="kpi-val">{bte_map['speedup_x']:.2f}x</div>
      <div class="kpi-sub">{bte_map['scalar_ms']:.1f} ms scalar &rarr; {bte_map['omp_ms']:.1f} ms OpenMP &bull; diff = {bte_map['scalar_vs_omp_diff']:.1e}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v22 3D Percolation Jump (20&times;20&times;20)</div>
      <div class="kpi-val violet">{rrn['percolation_jump_x']:.2f}x</div>
      <div class="kpi-sub">&sigma;(0.60)/&sigma;(0.15) across p_c&approx;0.3116 &bull; AVX2+OMP = {rrn['speedup_x']:.2f}x &bull; bal = {rrn['max_current_balance_err']:.1e}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Unified C ABI v9 + Python SDK</div>
      <div class="kpi-val green">14 / 14 Exported</div>
      <div class="kpi-sub">libnorthstar_mat.so (ABI v9) &bull; v5+v6+v7+v8+v9 Backwards-Compat PASS</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v21 Boltzmann Transport Thermoelectric (Bi2Te3-Class, 300&ndash;750 K)</h2>
      <p class="desc">Two-band parabolic + bipolar narrow-gap Onsager integrals L_0, L_1, L_2 (rel err &lt; 1e-10 vs 16-pt Gauss-Legendre ORACLE_V9.sha256), degenerate Wiedemann-Franz Lorenz limit (&lt; 1e-3), and bipolar high-T roll-off.</p>
      <div class="tabs" id="bte-tabs"></div>
      <svg id="bte-svg" viewBox="0 0 540 310" role="img" aria-label="Boltzmann transport thermoelectric ZT, Seebeck, and power factor curves"></svg>
      <div class="inspector" id="bte-info">Switch tabs to inspect Bi2Te3 ZT(&mu;), Seebeck S(&mu;), or Power Factor S&sup2;&sigma;(&mu;) across 300 K &ndash; 750 K.</div>
    </div>
    <div class="card">
      <h2>v22 3D Percolation RRN Composite Electrolyte (20&times;20&times;20 = 8,000 Nodes)</h2>
      <p class="desc">AVX2+FMA+OpenMP Jacobi-PCG Kirchhoff solver (&sigma;_ceramic=10.0 mS/cm, &sigma;_polymer=0.05 mS/cm): exact current balance (&lt; 1e-12), strict Wiener &amp; 3D Hashin-Shtrikman bounds, and 33.6x jump across p_c &approx; 0.3116.</p>
      <div class="tabs" id="rrn-tabs"></div>
      <svg id="rrn-svg" viewBox="0 0 540 310" role="img" aria-label="3D percolation random resistor network effective conductivity vs ceramic fraction"></svg>
      <div class="inspector" id="rrn-info">Switch tabs to inspect log-scale percolation transition across p_c = 0.3116 or linear Wiener &amp; Hashin-Shtrikman bounds.</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v21 Bi2Te3 Thermoelectric Isotherms (E_g=0.15 eV, &kappa;_L=1.2 W/m&middot;K)</h2>
      <table>
        <thead>
          <tr>
            <th>Temperature</th>
            <th>Peak ZT</th>
            <th>Optimal &mu;</th>
            <th>Seebeck S</th>
            <th>Power Factor</th>
            <th>Onsager Err</th>
            <th>Oracle v9</th>
          </tr>
        </thead>
        <tbody>
          {''.join(v21_table_rows)}
        </tbody>
      </table>
    </div>
    <div class="card">
      <h2>v22 3D Composite Electrolyte Percolation Sweep (20&times;20&times;20)</h2>
      <table>
        <thead>
          <tr>
            <th>p_ceramic (realized)</th>
            <th>&sigma;_eff</th>
            <th>Wiener Bounds</th>
            <th>Kirchhoff</th>
            <th>Balance Err</th>
            <th>CG Iters</th>
            <th>Oracle v9</th>
          </tr>
        </thead>
        <tbody>
          {''.join(v22_table_rows)}
        </tbody>
      </table>
    </div>
  </section>

  <div class="section-title">v8.0.0 — DFN Solid-State Li-Ion Fast-Charge Cell (v19), Kubo-Greenwood Optical Conductivity &amp; Kramers-Kronig (v20) &amp; Unified C ABI v8</div>
  <section class="kpis">
    <div class="kpi">
      <div class="kpi-label">v19 DFN 64-pt Thermal/C-Rate Sweep</div>
      <div class="kpi-val">{dfn['sweep_speedup_x']:.2f}x</div>
      <div class="kpi-sub">N_r={dfn['N_r']} Crank-Nicolson &bull; max mass err = {dfn['max_mass_rel_err']:.1e} &bull; 0C OCV err = {dfn['ocv_err_V']:.1e} V</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v19 Ragone Trade-off (0.5C &rarr; 5C)</div>
      <div class="kpi-val green">{dfn_rates[0]['specific_energy_Wh_kg']:.1f} &rarr; {dfn_rates[-1]['specific_energy_Wh_kg']:.1f} Wh/kg</div>
      <div class="kpi-sub">V_avg: {dfn_rates[0]['V_avg_V']:.3f} &rarr; {dfn_rates[-1]['V_avg_V']:.3f} V &bull; Peak {dfn_rates[-1]['specific_power_W_kg']:.0f} W/kg</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v20 Kubo Optical ({k_gr['nk']}&times;{k_gr['nk']} k-mesh)</div>
      <div class="kpi-val violet">{k_gr['speedup_x']:.2f}x</div>
      <div class="kpi-sub">Graphene &sigma;/&sigma;_0 = {k_gr['plateau_mean']:.4f} &bull; KK err = {k_gr['max_kk_err']:.1e} &bull; f-sum = {k_gr['f_sum_rel_err']:.1e}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Unified C ABI v8 + Python SDK</div>
      <div class="kpi-val green">12 / 12 Exported</div>
      <div class="kpi-sub">libnorthstar_mat.so (ABI v8) &bull; v5+v6+v7+v8 Backwards-Compat PASS</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v19 DFN Spherical-Diffusion + Butler-Volmer Li-Ion Cell</h2>
      <p class="desc">Conservative radial finite-volume Crank-Nicolson (N_r=64, mass conservation &lt; 1e-11), exact 0C OCV equilibrium (&lt; 1e-12), and monotonic fast-charge voltage &amp; Ragone polarization across 0.5C&ndash;5C (ORACLE_V8.sha256).</p>
      <div class="tabs" id="dfn-tabs"></div>
      <svg id="dfn-svg" viewBox="0 0 540 310" role="img" aria-label="DFN Li-ion battery cell discharge and Ragone plots"></svg>
      <div class="inspector" id="dfn-info">Switch tabs to inspect 0.5C&ndash;5C discharge voltage curves, Ragone specific-energy vs power trade-off, or 5C spherical radial Li+ concentration gradient.</div>
    </div>
    <div class="card">
      <h2>v20 Kubo-Greenwood Optical Conductivity &amp; Kramers-Kronig Spectrum</h2>
      <p class="desc">256&times;256 AVX2+OpenMP k-mesh interband dipole matrix elements: Graphene universal &sigma;(&omega;)=&pi;e&sup2;/(2h) plateau, gapped 2D TMD (&Delta;=1.6 eV) onset, exact Kramers-Kronig (&lt; 1e-6) &amp; optical f-sum rule (&lt; 1e-10).</p>
      <div class="tabs" id="kubo-tabs"></div>
      <svg id="kubo-svg" viewBox="0 0 540 310" role="img" aria-label="Kubo-Greenwood optical conductivity and dielectric spectrum"></svg>
      <div class="inspector" id="kubo-info">Switch tabs to inspect Graphene vs 2D TMD optical conductivity &sigma;/&sigma;_0 or Kramers-Kronig dielectric pair (&epsilon;_1, &epsilon;_2).</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v19 DFN Multi-C-Rate Fast-Charge Benchmark (NMC811 / Li-Metal, N_r=64)</h2>
      <table>
        <thead>
          <tr>
            <th>C-Rate (Current)</th>
            <th>V_init</th>
            <th>V_avg</th>
            <th>Specific Energy</th>
            <th>Specific Power</th>
            <th>Mass Rel Err</th>
            <th>Oracle v8</th>
          </tr>
        </thead>
        <tbody>
          {''.join(v19_table_rows)}
        </tbody>
      </table>
    </div>
    <div class="card">
      <h2>v20 Kubo-Greenwood Optical &amp; Dielectric Sum-Rule Benchmark (256 Photon E)</h2>
      <table>
        <thead>
          <tr>
            <th>2D Material</th>
            <th>Scalar</th>
            <th>AVX2+OMP</th>
            <th>Speedup</th>
            <th>Optical Physics</th>
            <th>KK Err</th>
            <th>f-Sum Err</th>
            <th>Oracle v8</th>
          </tr>
        </thead>
        <tbody>
          {''.join(v20_table_rows)}
        </tbody>
      </table>
    </div>
  </section>

  <div class="section-title">v7.0.0 — Tight-Binding Electronic Band Structure &amp; Topology (v17), NEGF Ballistic Quantum Transport (v18) &amp; Unified C ABI v7</div>
  <section class="kpis">
    <div class="kpi">
      <div class="kpi-label">v17a Graphene ({tb_gr['dos_nk']}&times;{tb_gr['dos_nk']} DOS)</div>
      <div class="kpi-val">{tb_gr['speedup_x']:.1f}x</div>
      <div class="kpi-sub">Dirac gap(K) = {tb_gr['dirac_gap_K_eV']:.1e} eV &bull; v_F = {tb_gr['fermi_velocity_m_s']/1e5:.3f}&times;10&sup5; m/s</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v17b/c SSH Topology &amp; Si sp&sup3;</div>
      <div class="kpi-val violet">Zak = 0 / &pi;</div>
      <div class="kpi-sub">Si indirect = {tb_si['indirect_gap_eV']:.3f} eV &bull; {tb_si['speedup_x']:.1f}x OMP ({tb_si['total_kpts']:,} k-pts)</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v18 NEGF RTD &amp; 2D Ribbon</div>
      <div class="kpi-val green">{negf_rib['speedup_x']:.1f}x</div>
      <div class="kpi-sub">RTD T(E_r) = {negf_rtd['peak_resonance_T']:.6f} &bull; NDR PVR = {negf_rtd['iv_pvr']:.2f}x &bull; {negf_rib['max_channels']} G_0 steps</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Unified C ABI v7 + Python SDK</div>
      <div class="kpi-val green">10 / 10 Exported</div>
      <div class="kpi-sub">libnorthstar_mat.so (ABI v7) &bull; v5+v6+v7 Backwards-Compat PASS</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v17 Tight-Binding Electronic Band Structure &amp; Density of States</h2>
      <p class="desc">Hermitian Bloch eigenpairs (&lt; 1e-12) across 2D Graphene (&Gamma;&rarr;M&rarr;K&rarr;&Gamma; Dirac cone &amp; van Hove peaks) and 3D Diamond-Cubic Silicon sp&sup3; 8-band indirect gap (ORACLE_V7.sha256).</p>
      <div class="tabs" id="tb-tabs"></div>
      <svg id="tb-svg" viewBox="0 0 540 310" role="img" aria-label="Tight-binding band structure and DOS"></svg>
      <div class="inspector" id="tb-info">Switch tabs to inspect Graphene Dirac bands, 256&times;256 k-mesh van Hove DOS, or 8-band Silicon sp&sup3; indirect band gap.</div>
    </div>
    <div class="card">
      <h2>v18 NEGF Ballistic Quantum Transport, RTD NDR &amp; 2D Ribbon Steps</h2>
      <p class="desc">Exact Dyson identity (&lt; 1e-12), transfer-matrix cross-check (&lt; 1e-12), Sancho-Rubio self-energies, quantized 2D conductance steps, and symmetric double-barrier RTD Negative Differential Resistance.</p>
      <div class="tabs" id="negf-tabs"></div>
      <svg id="negf-svg" viewBox="0 0 540 310" role="img" aria-label="NEGF ballistic quantum transport"></svg>
      <div class="inspector" id="negf-info">Switch tabs to inspect 2D nanoribbon quantized conductance (pristine vs defect), RTD resonant transmission T(E), or Esaki-Tsu NDR I(V).</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v17 Tight-Binding Band Structure, DOS &amp; SSH Topology Benchmark</h2>
      <p class="desc">OpenMP+AVX2 Brillouin-zone k-mesh throughput and topological invariants verified against frozen ORACLE_V7.sha256.</p>
      <div style="overflow-x:auto;">
        <table>
          <thead>
            <tr>
              <th>System</th>
              <th>Scalar</th>
              <th>AVX2+OMP</th>
              <th>Speedup</th>
              <th>Physics Invariant</th>
              <th>Eig Err</th>
              <th>Oracle v7</th>
            </tr>
          </thead>
          <tbody>
            {''.join(v17_table_rows)}
          </tbody>
        </table>
      </div>
    </div>
    <div class="card">
      <h2>v18 NEGF Ballistic Quantum Transport Benchmark (N_E = 2,048)</h2>
      <p class="desc">Landauer-B&uuml;ttiker transmission, Dyson residual ||A G^r &minus; I||_&infin;, and independent transfer-matrix cross-check (ORACLE_V7.sha256).</p>
      <div style="overflow-x:auto;">
        <table>
          <thead>
            <tr>
              <th>Device</th>
              <th>N_E</th>
              <th>OMP</th>
              <th>Transport Metric</th>
              <th>Dyson Err</th>
              <th>TM Diff</th>
              <th>Oracle v7</th>
            </tr>
          </thead>
          <tbody>
            {''.join(v18_table_rows)}
          </tbody>
        </table>
      </div>
    </div>
  </section>

  <div class="section-title">v6.0.0 — D2Q9 Lattice Boltzmann Porous-Electrode Flow, Crystal Phonon Dispersion &amp; Unified C ABI v6</div>
  <section class="kpis">
    <div class="kpi">
      <div class="kpi-label">v15 LBM Poiseuille ({peak_lbm['Nx']}&times;{peak_lbm['Ny']})</div>
      <div class="kpi-val">{peak_lbm['speedup_x']:.1f}x</div>
      <div class="kpi-sub">{peak_lbm['mlups']:.1f} MLUPS &bull; L2 = {peak_lbm['poiseuille_l2_rel']:.2e} &bull; Mass Err = {peak_lbm['mass_rel_err']:.1e}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v15b Porous Battery Electrode</div>
      <div class="kpi-val green">k = {lbm_porous['darcy_k']:.3f}</div>
      <div class="kpi-sub">Porosity &phi; = {lbm_porous['porosity']:.3f} &bull; Tortuosity &tau; = {lbm_porous['tortuosity']:.3f} &bull; {lbm_porous['speedup_x']:.1f}x</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v16 Phonon Band Gap (LiCl)</div>
      <div class="kpi-val violet">{licl_phonon['band_gap_rad_ps']:.2f} rad/ps</div>
      <div class="kpi-sub">v_s = {licl_phonon['sound_velocity_m_s']:.1f} m/s &bull; ||De-&omega;&sup2;e|| &lt; 1e-12 &bull; 0 soft modes</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Unified C ABI v6 + Python SDK</div>
      <div class="kpi-val green">8 / 8 Exported</div>
      <div class="kpi-sub">libnorthstar_mat.so (ABI v6) &bull; v5+v6 Backwards-Compat PASS</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v15a D2Q9 LBM Poiseuille Velocity Profile vs Analytical Solution</h2>
      <p class="desc">Mid-channel x-velocity profile u_x(y) on 64&times;32 and 128&times;64 grids after 1,000 steps (Guo forcing + halfway bounce-back, L2 &lt; 1e-2, verified by frozen ORACLE_V6.sha256).</p>
      <div class="tabs" id="lbm-tabs"></div>
      <svg id="lbm-svg" viewBox="0 0 540 310" role="img" aria-label="D2Q9 LBM Poiseuille velocity profile"></svg>
      <div class="inspector" id="lbm-info">Hover over any y-slice point to compare AVX2+OMP D2Q9 LBM u_x(y) against the exact analytical Poiseuille parabola.</div>
    </div>
    <div class="card">
      <h2>v16 Crystal Phonon Band Structure (1st Brillouin Zone, 65 q-Points)</h2>
      <p class="desc">Exact Hermitian dynamical-matrix eigenvalues &omega;(q) for 1D Monatomic Ar and Diatomic NaCl / LiCl chains with shaded optical-acoustic band gap (&radic;(2K/m_heavy) to &radic;(2K/m_light)).</p>
      <div class="tabs" id="phonon-tabs"></div>
      <svg id="phonon-svg" viewBox="0 0 540 310" role="img" aria-label="Crystal phonon dispersion band structure"></svg>
      <div class="inspector" id="phonon-info">Hover over any Brillouin-zone point q/(pi/a) to inspect acoustic &amp; optical frequencies, sound velocity v_s, and eigenpair residual.</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v15 AVX2+FMA+OpenMP D2Q9 LBM Benchmark</h2>
      <p class="desc">Fused single-pass Pull-Stream + AVX2+FMA BGK collision vs scalar reference (ORACLE_V6.sha256).</p>
      <div style="overflow-x:auto;">
        <table>
          <thead>
            <tr>
              <th>Case</th>
              <th>Steps</th>
              <th>Scalar</th>
              <th>AVX2+OMP</th>
              <th>Speedup</th>
              <th>MLUPS</th>
              <th>L2 / Darcy</th>
              <th>Mass Err</th>
              <th>Oracle v6</th>
            </tr>
          </thead>
          <tbody>
            {''.join(lbm_table_rows)}
          </tbody>
        </table>
      </div>
    </div>
    <div class="card">
      <h2>v16 Crystal Phonon Dispersion &amp; Sound Velocity</h2>
      <p class="desc">Hermitian dynamical matrix D(q) across 65 q-points with exact Born-Huang acoustic sound velocity v_s (ORACLE_V6.sha256).</p>
      <div style="overflow-x:auto;">
        <table>
          <thead>
            <tr>
              <th>Crystal</th>
              <th>q-Pts</th>
              <th>v_s</th>
              <th>Ac Max</th>
              <th>Opt Min</th>
              <th>Band Gap</th>
              <th>&Theta;_D</th>
              <th>Eig Err</th>
              <th>Oracle v6</th>
            </tr>
          </thead>
          <tbody>
            {''.join(phonon_table_rows)}
          </tbody>
        </table>
      </div>
    </div>
  </section>

  <div class="section-title">v5.0.0 — 2D Cahn-Hilliard Phase-Field, Rejection-Free BKL KMC &amp; Unified C ABI + Python SDK (Preserved Bit-Exact)</div>
  <section class="kpis">
    <div class="kpi">
      <div class="kpi-label">v13 Cahn-Hilliard ({peak_ch['N']}&times;{peak_ch['N']})</div>
      <div class="kpi-val">{peak_ch['speedup_x']:.1f}x</div>
      <div class="kpi-sub">Scalar {peak_ch['scalar_ms']:.1f} ms &rarr; AVX2+OMP {peak_ch['avx2_omp_ms']:.2f} ms &bull; |&Delta;mean| = {peak_ch['max_mass_err']:.1e}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v13 Free-Energy Dissipation</div>
      <div class="kpi-val green">Monotonic PASS</div>
      <div class="kpi-sub">F: {peak_ch['initial_free_energy']:.1f} &rarr; {peak_ch['final_free_energy']:.1f} &bull; ||&Delta;&mu;|| = {peak_ch['mu_linf_err']:.1e}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v14 BKL KMC Annealing</div>
      <div class="kpi-val violet">&minus;{best_kmc_smooth:.1f}% Roughness</div>
      <div class="kpi-sub">50,000 hops (350 K &amp; 550 K) &bull; |&Delta;R|/R &lt; 1e-14 &bull; Exact atoms</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Unified C ABI + Python SDK</div>
      <div class="kpi-val green">6 / 6 Exported</div>
      <div class="kpi-sub">libnorthstar_mat.so (ABI v5) &bull; Zero-dep ctypes E2E PASS</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v13 2D Cahn-Hilliard Free-Energy Dissipation (128&times;128)</h2>
      <p class="desc">Monotonic Ginzburg-Landau free-energy decay F[c] across 200 spinodal decomposition steps verified by frozen ORACLE_V5.sha256 (|&Delta;mean| &lt; 1e-17, ||&Delta;&mu;|| = 0).</p>
      <svg id="ch-svg" viewBox="0 0 540 310" role="img" aria-label="Cahn-Hilliard free energy dissipation"></svg>
      <div class="inspector" id="ch-info">Hover over any snapshot point along the 128&times;128 Cahn-Hilliard trajectory to inspect macro-step and exact Ginzburg-Landau free energy F[c].</div>
    </div>
    <div class="card">
      <h2>v14 BKL KMC Surface Roughness Smoothing (350 K vs 550 K)</h2>
      <p class="desc">Rejection-free Bortz-Kalos-Lebowitz Kinetic Monte Carlo over 50,000 atomic hop events on a 32&times;32 crystal surface (256 adatoms). Broken-bond density drops dramatically under thermal annealing.</p>
      <svg id="kmc-svg" viewBox="0 0 540 310" role="img" aria-label="BKL KMC roughness smoothing"></svg>
      <div class="inspector" id="kmc-info">Hover over either temperature bar group (350 K or 550 K) to inspect initial vs final roughness, stochastic time t_KMC (s), and exact propensity error.</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v13 AVX2+FMA+OpenMP Cahn-Hilliard Benchmark</h2>
      <p class="desc">Halo-padded 2D periodic stencil with single-region OpenMP parallelization vs scalar reference (ORACLE_V5.sha256).</p>
      <div style="overflow-x:auto;">
        <table>
          <thead>
            <tr>
              <th>Grid</th>
              <th>Steps</th>
              <th>Scalar</th>
              <th>AVX2+OMP</th>
              <th>Speedup</th>
              <th>F[c]</th>
              <th>Mass Err</th>
              <th>||&Delta;&mu;||</th>
              <th>Oracle v5</th>
            </tr>
          </thead>
          <tbody>
            {''.join(ch_table_rows)}
          </tbody>
        </table>
      </div>
    </div>
    <div class="card">
      <h2>v14 Rejection-Free BKL KMC Surface Diffusion</h2>
      <p class="desc">Hierarchical row-sum propensity tree with exact Arrhenius barriers E_i = E_diff + n_nn &middot; E_bond (ORACLE_V5.sha256).</p>
      <div style="overflow-x:auto;">
        <table>
          <thead>
            <tr>
              <th>Temp</th>
              <th>Events</th>
              <th>t_KMC</th>
              <th>Roughness</th>
              <th>Smooth</th>
              <th>|&Delta;R|/R</th>
              <th>Atoms</th>
              <th>Oracle v5</th>
            </tr>
          </thead>
          <tbody>
            {''.join(kmc_table_rows)}
          </tbody>
        </table>
      </div>
    </div>
  </section>

  <div class="section-title">v4.0.0 — Quantum SCF Electronic Structure, CI-NEB Li+ Barriers &amp; GCMC Nanoporous MOF CO2 Capture (Preserved Bit-Exact)</div>
  <section class="kpis">
    <div class="kpi">
      <div class="kpi-label">v10 Pulay-DIIS SCF Gain</div>
      <div class="kpi-val">{peak_diis_gain:.1f}x</div>
      <div class="kpi-sub">Fewer SCF iterations vs linear mixing &bull; ||H&psi;-&epsilon;&psi;|| &lt; 1e-14</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v11 CI-NEB Index-1 Saddles</div>
      <div class="kpi-val green">3 / 3 Verified</div>
      <div class="kpi-sub">Lowest E_a: {min_ea_row['composition']} ({min_ea_row['barrier_eV']:.3f} eV) &bull; ||g|| &lt; 1e-9</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v12 GCMC AVX2+OMP Speedup</div>
      <div class="kpi-val violet">{gcmc['speedup_x']:.1f}x</div>
      <div class="kpi-sub">Scalar {gcmc['scalar_energy_ms']:.2f} ms &rarr; AVX2+OMP {gcmc['avx2_energy_ms']:.3f} ms &bull; |dU| = {gcmc['energy_abs_err_eV']:.1e}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v12 MOF CO2 Isotherm (298 K)</div>
      <div class="kpi-val green">{iso[-1]['uptake_mmol_g']:.2f} mmol/g</div>
      <div class="kpi-sub">{iso[0]['uptake_mmol_g']:.2f} &rarr; {iso[-1]['uptake_mmol_g']:.2f} mmol/g (0.1&ndash;20 bar) &bull; 0 overlaps</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v11 CI-NEB + FIRE Li+ Migration Barrier Profiles (eV)</h2>
      <p class="desc">17-image Minimum Energy Paths across 3 solid-state electrolyte families. Star markers show exact index-1 saddles verified by frozen ORACLE_V4.sha256 (||grad V||_inf &lt; 1e-9, negative tangent curvature).</p>
      <svg id="cineb-svg" viewBox="0 0 540 310" role="img" aria-label="CI-NEB migration barrier profiles"></svg>
      <div class="inspector" id="cineb-info">Hover over any image point along the Garnet, Argyrodite, or Halide MEP to inspect image index, relative energy (eV), and saddle convergence.</div>
    </div>
    <div class="card">
      <h2>v12 GCMC Nanoporous MOF CO2 Adsorption Isotherm (298 K)</h2>
      <p class="desc">6-point Grand Canonical Monte Carlo Type-I Langmuir curve ({gcmc['host_atoms']:,} host atoms, 36 &Aring; periodic cell). Exact host-guest + guest-guest LJ energy (&lt; 1e-11 eV) and Boltzmann acceptance verified.</p>
      <svg id="gcmc-svg" viewBox="0 0 540 310" role="img" aria-label="GCMC CO2 adsorption isotherm"></svg>
      <div class="inspector" id="gcmc-info">Hover over any pressure point (0.1 to 20.0 bar) to inspect average CO2 loading &lt;N&gt;, uptake (mmol/g), and exact final energy (eV).</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v10 AVX2+OpenMP Quantum SCF (Pulay-DIIS vs Linear Mixing)</h2>
      <p class="desc">Householder+QL eigensolver &amp; Pulay-DIIS fixed-point convergence on 64-site Graphene Nanoribbon &amp; 48-site Doped Cathode Cluster (ORACLE_V4.sha256).</p>
      <div style="overflow-x:auto;">
        <table>
          <thead>
            <tr>
              <th>System</th>
              <th>Sites</th>
              <th>Lin</th>
              <th>DIIS</th>
              <th>Gain</th>
              <th>Gap</th>
              <th>||H&psi;-&epsilon;&psi;||</th>
              <th>||dn||_inf</th>
              <th>Oracle</th>
            </tr>
          </thead>
          <tbody>
            {''.join(scf_table_rows)}
          </tbody>
        </table>
      </div>
    </div>
    <div class="card">
      <h2>v11 CI-NEB + FIRE Solid-State Electrolyte Barriers</h2>
      <p class="desc">Exact index-1 transition-state saddle convergence across Garnet, Sulfide Argyrodite, and Halide electrolytes (ORACLE_V4.sha256).</p>
      <div style="overflow-x:auto;">
        <table>
          <thead>
            <tr>
              <th>Electrolyte</th>
              <th>Family</th>
              <th>E_a (eV)</th>
              <th>||g_sad||</th>
              <th>Curv_&tau;</th>
              <th>Iters</th>
              <th>Oracle</th>
            </tr>
          </thead>
          <tbody>
            {''.join(cineb_table_rows)}
          </tbody>
        </table>
      </div>
    </div>
  </section>

  <div class="section-title">v3.0.0 — 3D Smooth Ewald Electrostatics, Crystal Elastic Tensors &amp; Retrosynthesis (Preserved Bit-Exact)</div>
  <section class="kpis">
    <div class="kpi">
      <div class="kpi-label">v7 Ewald Speedup (N={peak_ewald['N']:,})</div>
      <div class="kpi-val">{peak_ewald['speedup_x']:.1f}x</div>
      <div class="kpi-sub">Scalar {peak_ewald['scalar_ms']:.1f} ms &rarr; AVX2+OMP {peak_ewald['v7_avx2_ms']:.2f} ms</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">NaCl Madelung Constant</div>
      <div class="kpi-val green">{mad['computed']:.9f}</div>
      <div class="kpi-sub">Exact 1.747564595 &bull; |err| = {mad['abs_err']:.2e} (&lt; 1e-8)</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v8 3D Crystal Elastic Tensors</div>
      <div class="kpi-val violet">3 / 3 Born Stable</div>
      <div class="kpi-sub">LJ Argon, EAM Metal (+35.9 GPa Cauchy), Ionic NaCl</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v9 Retrosynthesis A* ({retro['num_reactions']} Rxns)</div>
      <div class="kpi-val green">{total_pareto_routes} Pareto Routes</div>
      <div class="kpi-sub">3 / 3 targets strictly beat Greedy BFS on yield &amp; cost</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v8 3D Crystal Elastic Stiffness &amp; VRH Moduli (GPa)</h2>
      <p class="desc">Finite-strain virial stress tensor perturbations across 3 crystal classes. Central-pair crystals obey Cauchy relation (C12 &minus; C44 = 0); many-body EAM Metal exhibits positive metallic Cauchy pressure.</p>
      <svg id="elastic-svg" viewBox="0 0 540 310" role="img" aria-label="Crystal elastic moduli"></svg>
      <div class="inspector" id="elastic-info">Hover over any crystal bar group to inspect C11, C12, C44, K_VRH, G_VRH, Poisson ratio &nu;, and Cauchy pressure.</div>
    </div>
    <div class="card">
      <h2>v9 Multi-Objective A* Retrosynthesis Pareto vs Greedy BFS</h2>
      <p class="desc">220 exact atom-balanced reactions. Green curve shows Oracle-verified Pareto frontier (max cumulative yield vs min total cost); amber star marks naive Greedy BFS baseline.</p>
      <div class="tabs" id="retro-tabs">
        <button class="tab-btn active" data-tidx="0">Li6PS5Cl (Argyrodite)</button>
        <button class="tab-btn" data-tidx="1">LiDFOB Salt</button>
        <button class="tab-btn" data-tidx="2">Macrocycle Lead</button>
      </div>
      <svg id="retro-svg" viewBox="0 0 540 275" role="img" aria-label="Retrosynthesis Pareto frontier"></svg>
      <div class="inspector" id="retro-info">Hover over any green Pareto route or the amber Greedy BFS point to inspect yield, cost, and step count.</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v7 AVX2+FMA+OpenMP 3D Smooth Ewald Benchmark</h2>
      <p class="desc">CSR cell-list real-space erfc + half-space separable trig-table reciprocal k-space structure factor engine (ORACLE_V3.sha256).</p>
      <div style="overflow-x:auto;">
        <table>
          <thead>
            <tr>
              <th>Ions (N)</th>
              <th>Box L</th>
              <th>&alpha; / k_max</th>
              <th>Scalar</th>
              <th>v7 AVX2</th>
              <th>Speedup</th>
              <th>||dF||_inf</th>
              <th>|dU/U|</th>
              <th>Oracle v3</th>
            </tr>
          </thead>
          <tbody>
            {''.join(ewald_table_rows)}
          </tbody>
        </table>
      </div>
    </div>
    <div class="card">
      <h2>v8 3D Crystal Elastic Tensor &amp; Born Stability (GPa)</h2>
      <p class="desc">Zero-pressure equilibrated crystals independently verified by frozen v3 finite-strain virial stress oracle (&lt; 1e-6 GPa).</p>
      <div style="overflow-x:auto;">
        <table>
          <thead>
            <tr>
              <th>Crystal</th>
              <th>a0</th>
              <th>C11</th>
              <th>C12</th>
              <th>C44</th>
              <th>K_VRH</th>
              <th>G_VRH</th>
              <th>&nu;</th>
              <th>C12-C44</th>
              <th>Oracle</th>
            </tr>
          </thead>
          <tbody>
            {''.join(elastic_table_rows)}
          </tbody>
        </table>
      </div>
    </div>
  </section>

  <div class="section-title">v2.0.0 — Many-Body EAM/MLIP, NVT Arrhenius &amp; De Novo Drug Discovery (Preserved Bit-Exact)</div>
  <section class="kpis">
    <div class="kpi">
      <div class="kpi-label">v4 MLIP Speedup (N={peak_mlip['N']:,})</div>
      <div class="kpi-val">{peak_mlip['speedup_x']:.1f}x</div>
      <div class="kpi-sub">Scalar {peak_mlip['scalar_ms']:.1f} ms &rarr; AVX2+OMP {peak_mlip['v4_avx2_ms']:.2f} ms</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v4 MLIP Force &amp; Virial</div>
      <div class="kpi-val green">{peak_mlip['force_linf_err']:.2e}</div>
      <div class="kpi-sub">||dF||_inf &lt; 1e-11 &bull; Virial err {peak_mlip['virial_pressure_err']:.2e}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v5 NVT Arrhenius Fit</div>
      <div class="kpi-val violet">R&sup2; = {arr['r2']:.4f}</div>
      <div class="kpi-sub">E_a = {arr['Ea_eV']:.4f} eV &bull; Max |dT/T| = {arr['max_temp_rel_err']*100:.2f}%</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v6 Docking + ADMET</div>
      <div class="kpi-val green">{dock['speedup_x']:.2f}x</div>
      <div class="kpi-sub">{dock['num_candidates']:,} poses vs {dock['receptor_atoms']}-atom pocket &bull; {len(dock['pareto_frontier'])} Pareto hits</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v5 Langevin NVT Arrhenius Plot: ln(D) vs 1000 / T</h2>
      <p class="desc">3D BAOAB Langevin NVT Li+ diffusion at 300 K, 450 K, and 600 K. Exact OLS slope extracts E_a = {arr['Ea_eV']:.4f} eV (R&sup2; = {arr['r2']:.4f}).</p>
      <svg id="arr-svg" viewBox="0 0 540 310" role="img" aria-label="Arrhenius plot"></svg>
      <div class="inspector" id="arr-info">Hover over any temperature point to inspect T_target, T_avg, diffusivity D_Li (cm&sup2;/s), and Nernst-Einstein conductivity.</div>
    </div>
    <div class="card">
      <h2>v6 De Novo Docking &amp; ADMET Pareto Frontier (&Delta;G vs QED)</h2>
      <p class="desc">{dock['num_candidates']:,} ligand analogs screened against 256-atom pocket (Max |d&Delta;G| = {dock['max_deltaG_err_kcal']:.2e} kcal/mol). Green hits pass Lipinski Ro5, TPSA &le; 140, zero steric clashes.</p>
      <svg id="dock-svg" viewBox="0 0 540 310" role="img" aria-label="Docking Pareto frontier"></svg>
      <div class="inspector" id="dock-info">Hover or click any green Pareto hit to inspect scaffold, &Delta;G (kcal/mol), QED, MW, LogP, HBD/HBA, and TPSA.</div>
    </div>
  </section>

  <section class="card">
    <h2>v4 Many-Body EAM / Behler-Parrinello MLIP Silicon Benchmark (ORACLE_V2.sha256)</h2>
    <p class="desc">Two-pass AVX2+FMA+OpenMP Verlet cell-list engine vs exact FP64 O(N&sup2;) oracle (C&sup2; quintic cutoff, Morse pair + Gaussian radial embedding).</p>
    <div style="overflow-x:auto;">
      <table>
        <thead>
          <tr>
            <th>Atoms (N)</th>
            <th>Box L</th>
            <th>Scalar O(N&sup2;)</th>
            <th>v4 AVX2+OMP</th>
            <th>Speedup</th>
            <th>||dF||_inf</th>
            <th>|dU/U|</th>
            <th>Virial Err</th>
            <th>Oracle v2</th>
          </tr>
        </thead>
        <tbody>
          {''.join(mlip_table_rows)}
        </tbody>
      </table>
    </div>
  </section>

  <div class="section-title">v1.0.0 — Pairwise NVE Molecular Dynamics &amp; Solid-State Electrolyte Pareto (Preserved Bit-Exact)</div>
  <section class="kpis">
    <div class="kpi">
      <div class="kpi-label">v2 NVE MD Speedup (N={peak_md['N']:,})</div>
      <div class="kpi-val">{peak_md['speedup_nve_v2_vs_v0']:.1f}x</div>
      <div class="kpi-sub">v0 {peak_md['v0_force_ms']:.1f} ms &rarr; v2 {peak_md['v2_nve_ms_per_step']:.2f} ms/step</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v2 Oracle Force Match</div>
      <div class="kpi-val green">{peak_md['v2_force_linf_err']:.2e}</div>
      <div class="kpi-sub">200-step NVE |dE/E| = {peak_md['nve_rel_energy_drift']:.2e}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v3 Conductivity Gain</div>
      <div class="kpi-val green">{batt['conductivity_gain_x']:.2f}x</div>
      <div class="kpi-sub">{base['sigma_mS_cm']:.2f} &rarr; {best_sig['sigma_mS_cm']:.2f} mS/cm (300 K)</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">v3 Electrolyte Pareto</div>
      <div class="kpi-val">{len(batt['pareto_frontier'])} pts</div>
      <div class="kpi-sub">All satisfy V &ge; 4.3 V &amp; G &ge; 6.8 GPa</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>v3 3D MD Mean-Squared Displacement MSD(t) at 800 K</h2>
      <p class="desc">Unwrapped Li+ trajectory MSD(t) comparing Baseline Garnet vs Evolved Superionic Electrolyte.</p>
      <svg id="msd-svg" viewBox="0 0 540 310" role="img" aria-label="MSD curve"></svg>
      <div class="inspector" id="msd-info">Hover over any point on the MSD curves to inspect time (ps) and MSD (&Aring;&sup2;).</div>
    </div>
    <div class="card">
      <h2>v3 Solid-State Electrolyte Pareto Frontier (&sigma; vs V_window)</h2>
      <p class="desc">NSGA-style evolutionary search ({batt['total_evaluations']} MD evaluations). Green points are Oracle-verified Pareto optimal.</p>
      <svg id="pareto-svg" viewBox="0 0 540 310" role="img" aria-label="Electrolyte Pareto frontier"></svg>
      <div class="inspector" id="pareto-info">Hover or click any Pareto point to inspect lattice spacing a, screening &kappa;, vacancy x_vac, and shear modulus G.</div>
    </div>
  </section>

  <section class="card">
    <h2>v1/v2 Pairwise Molecular Dynamics Silicon Benchmark (ORACLE.sha256)</h2>
    <p class="desc">Shifted-Force Lennard-Jones 12-6 + Screened Yukawa Coulomb in 3D Minimum-Image PBC (200-step Velocity-Verlet NVE, dt = 0.25 fs).</p>
    <div style="overflow-x:auto;">
      <table>
        <thead>
          <tr>
            <th>Atoms (N)</th>
            <th>Box L</th>
            <th>v0 Scalar O(N&sup2;)</th>
            <th>v1 Cell-List</th>
            <th>v2 NVE / Step</th>
            <th>Speedup</th>
            <th>||dF||_inf</th>
            <th>NVE |dE/E|</th>
            <th>Oracle v1</th>
          </tr>
        </thead>
        <tbody>
          {''.join(md_table_rows)}
        </tbody>
      </table>
    </div>
  </section>

  <footer>
    NorthStar-Mat v7.0.0 &bull; Self-contained offline build &bull; Zero external CDN requests &bull; 7 Frozen SHA-256 Oracles Verified &bull; Unified C ABI v7 + Python SDK &bull; Best High-Voltage Electrolyte: V={best_v['voltage_window_V']:.2f} V, &sigma;={best_v['sigma_mS_cm']:.2f} mS/cm
  </footer>
</div>

<script>
const ALL = {embedded_json};
const D1 = ALL.v1;
const D2 = ALL.v2;
const D3 = ALL.v3;
const D4 = ALL.v4;
const D5 = ALL.v5;
const D6 = ALL.v6;
const D7 = ALL.v7;
const D8 = ALL.v8;
const D9 = ALL.v9;
const D10 = ALL.v10;

(function renderFerroelectricLGD() {{
  const tabs = document.getElementById("lgd-tabs");
  const svg = document.getElementById("lgd-svg");
  const info = document.getElementById("lgd-info");
  const fe = D10.ferroelectric_lgd;
  const mats = fe.materials;
  const colors = ["#34d399", "#38bdf8", "#a78bfa"];
  let active = 0;

  function draw() {{
    const m = mats[active];
    const W = 540, H = 310, padL = 58, padR = 20, padT = 24, padB = 42;
    const pw = W - padL - padR, ph = H - padT - padB;
    const eMax = Math.max(...m.E_loop_MV_m.map(Math.abs)) * 1.05;
    const pMax = Math.max(...m.P_loop_C_m2.map(Math.abs)) * 1.15;
    const sx = e => padL + ((e + eMax) / (2 * eMax)) * pw;
    const sy = p => padT + ph - ((p + pMax) / (2 * pMax)) * ph;
    let out = [];
    out.push(`<line x1="${{padL}}" y1="${{sy(0).toFixed(1)}}" x2="${{W - padR}}" y2="${{sy(0).toFixed(1)}}" stroke="#475569" stroke-width="1.2"/>`);
    out.push(`<line x1="${{sx(0).toFixed(1)}}" y1="${{padT}}" x2="${{sx(0).toFixed(1)}}" y2="${{padT + ph}}" stroke="#475569" stroke-width="1.2"/>`);
    const pts = m.E_loop_MV_m.map((e, k) => `${{sx(e).toFixed(1)}},${{sy(m.P_loop_C_m2[k]).toFixed(1)}}`).join(" ");
    out.push(`<polyline points="${{pts}}" fill="none" stroke="${{colors[active % colors.length]}}" stroke-width="2.2"/>`);
    out.push(`<circle cx="${{sx(0).toFixed(1)}}" cy="${{sy(m.Pr_meas_C_m2).toFixed(1)}}" r="4" fill="#fbbf24"/>`);
    out.push(`<circle cx="${{sx(m.Ec_meas_MV_m).toFixed(1)}}" cy="${{sy(0).toFixed(1)}}" r="4" fill="#f87171"/>`);
    out.push(`<text x="${{padL + 8}}" y="${{padT + 14}}" fill="${{colors[active % colors.length]}}" font-size="11" font-weight="600">${{m.name}}: P_r = ${{m.Pr_meas_C_m2.toFixed(4)}} C/m&sup2;, E_c = ${{m.Ec_meas_MV_m.toFixed(2)}} MV/m</text>`);
    out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Electric Field E (MV/m)</text>`);
    out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Polarization P (C/m&sup2;)</text>`);
    svg.innerHTML = out.join("");
    info.innerHTML = `<strong>v23 ${{m.name}} (300 K):</strong> P_r = ${{m.Pr_meas_C_m2.toFixed(4)}} C/m&sup2; (err ${{(m.Pr_rel_err * 100).toFixed(3)}}%), E_c = ${{m.Ec_meas_MV_m.toFixed(2)}} MV/m (err ${{(m.Ec_rel_err * 100).toFixed(2)}}%), W_loss = ${{m.loop_area_MJ_m3.toFixed(3)}} MJ/m&sup3;, |&part;F/&part;P| = ${{m.max_dF_dP_residual.toExponential(2)}}`;
  }}

  mats.forEach((m, idx) => {{
    const btn = document.createElement("button");
    btn.className = "tab" + (idx === 0 ? " active" : "");
    btn.textContent = m.name;
    btn.onclick = () => {{
      active = idx;
      tabs.querySelectorAll(".tab").forEach((b, j) => b.classList.toggle("active", j === idx));
      draw();
    }};
    tabs.appendChild(btn);
  }});
  draw();
}})();

(function renderNernstPlanckSCL() {{
  const tabs = document.getElementById("npp-tabs");
  const svg = document.getElementById("npp-svg");
  const info = document.getElementById("npp-info");
  const npp = D10.nernst_planck_scl;
  const gc = npp.llzo_gouy_chapman;
  const bk = npp.steric_bikerman_sweep;
  const modes = ["LLZO Gouy-Chapman \u03c6(x)", "Bikerman Steric \u03c3_s(V)"];
  let active = 0;

  function draw() {{
    const W = 540, H = 310, padL = 58, padR = 20, padT = 24, padB = 42;
    const pw = W - padL - padR, ph = H - padT - padB;
    let out = [];
    out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);

    if (active === 0) {{
      const maxX = Math.max(...gc.x_nm);
      const maxY = gc.phi0_V * 1.05;
      const sx = x => padL + (x / maxX) * pw;
      const sy = y => padT + ph - (y / maxY) * ph;
      const pts = gc.x_nm.map((x, k) => `${{sx(x).toFixed(1)}},${{sy(gc.phi_V[k]).toFixed(1)}}`).join(" ");
      out.push(`<polyline points="${{pts}}" fill="none" stroke="#38bdf8" stroke-width="2.2"/>`);
      const xLam = sx(gc.lambda_D_nm).toFixed(1);
      out.push(`<line x1="${{xLam}}" y1="${{padT}}" x2="${{xLam}}" y2="${{padT + ph}}" stroke="#fbbf24" stroke-dasharray="4,3" stroke-width="1.3"/>`);
      out.push(`<text x="${{(Number(xLam) + 6).toFixed(1)}}" y="${{padT + 16}}" fill="#fbbf24" font-size="10" font-weight="600">&lambda;_D = ${{gc.lambda_D_nm.toFixed(3)}} nm</text>`);
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Distance from Electrode x (nm)</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Potential &phi;(x) (V)</text>`);
      info.innerHTML = `<strong>LLZO Gouy-Chapman (0.08 V, 300 K):</strong> &lambda;_D = ${{gc.lambda_D_nm.toFixed(4)}} nm, L2 err vs exact GC = ${{gc.gouy_chapman_rel_err.toExponential(2)}}, Poisson L_&infin; = ${{gc.poisson_linf.toExponential(2)}}, SG flux = ${{gc.sg_flux_linf.toExponential(2)}}`;
    }} else {{
      const maxV = 0.85;
      const maxQ = Math.max(...bk.map(r => r.surface_charge_C_m2)) * 1.15;
      const sx = v => padL + (v / maxV) * pw;
      const sy = q => padT + ph - (q / maxQ) * ph;
      const pts = bk.map(r => `${{sx(r.phi0_V).toFixed(1)}},${{sy(r.surface_charge_C_m2).toFixed(1)}}`).join(" ");
      out.push(`<polyline points="${{pts}}" fill="none" stroke="#a78bfa" stroke-width="2.2"/>`);
      bk.forEach(r => {{
        out.push(`<circle cx="${{sx(r.phi0_V).toFixed(1)}}" cy="${{sy(r.surface_charge_C_m2).toFixed(1)}}" r="4" fill="#34d399"/>`);
      }});
      out.push(`<text x="${{padL + 10}}" y="${{padT + 14}}" fill="#a78bfa" font-size="10" font-weight="600">Bikerman Steric Saturation (&nu; = 0.05, c_max = 40 c_0)</text>`);
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Applied Overpotential &phi;_0 (V)</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Surface Charge &sigma;_s (C/m&sup2;)</text>`);
      info.innerHTML = `<strong>High-Field Steric Saturation:</strong> &sigma;_s grows sub-exponentially (&radic;&phi;_0) as interfacial Li+ saturates at c_max = 40 c_0; 512-profile AVX2+OMP sweep = ${{npp.sweep.speedup_x.toFixed(2)}}x speedup.`;
    }}
    svg.innerHTML = out.join("");
  }}

  modes.forEach((m, idx) => {{
    const btn = document.createElement("button");
    btn.className = "tab" + (idx === 0 ? " active" : "");
    btn.textContent = m;
    btn.onclick = () => {{
      active = idx;
      tabs.querySelectorAll(".tab").forEach((b, j) => b.classList.toggle("active", j === idx));
      draw();
    }};
    tabs.appendChild(btn);
  }});
  draw();
}})();

(function renderThermoelectricBTE() {{
  const tabs = document.getElementById("bte-tabs");
  const svg = document.getElementById("bte-svg");
  const info = document.getElementById("bte-info");
  const bte = D9.boltzmann_thermoelectric;
  const modes = ["ZT(\u03bc)", "Seebeck S(\u03bc)", "Power Factor"];
  const colors = ["#34d399", "#38bdf8", "#fbbf24", "#f87171"];
  let active = 0;

  function draw() {{
    const W = 540, H = 310, padL = 58, padR = 20, padT = 24, padB = 42;
    const pw = W - padL - padR, ph = H - padT - padB;
    const muMin = -0.30, muMax = 0.50;
    const sx = m => padL + ((m - muMin) / (muMax - muMin)) * pw;
    let out = [];
    out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    // Mark band gap [-0.15, 0.0]
    const xEv = sx(-bte.E_g_eV).toFixed(1), xEc = sx(0.0).toFixed(1);
    out.push(`<rect x="${{xEv}}" y="${{padT}}" width="${{(Number(xEc) - Number(xEv)).toFixed(1)}}" height="${{ph}}" fill="#a78bfa" fill-opacity="0.08"/>`);
    out.push(`<text x="${{((Number(xEv) + Number(xEc)) / 2).toFixed(1)}}" y="${{padT + ph - 6}}" fill="#a78bfa" font-size="9" text-anchor="middle">E_g=0.15eV</text>`);

    if (active === 0) {{
      const maxY = 1.5;
      const sy = y => padT + ph - (y / maxY) * ph;
      for (let y = 0; y <= 1.51; y += 0.3) {{
        const py = sy(y).toFixed(1);
        out.push(`<line x1="${{padL}}" y1="${{py}}" x2="${{W - padR}}" y2="${{py}}" stroke="#1c2838" stroke-width="1"/>`);
        out.push(`<text x="${{padL - 8}}" y="${{(Number(py) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{y.toFixed(1)}}</text>`);
      }}
      bte.isotherms.forEach((s, idx) => {{
        const pts = s.mu_eV.map((m, k) => `${{sx(m).toFixed(1)}},${{sy(s.ZT[k]).toFixed(1)}}`).join(" ");
        out.push(`<polyline points="${{pts}}" fill="none" stroke="${{colors[idx % colors.length]}}" stroke-width="2.1"/>`);
        out.push(`<text x="${{padL + 10 + idx * 88}}" y="${{padT + 14}}" fill="${{colors[idx % colors.length]}}" font-size="10" font-weight="600">${{s.T_K.toFixed(0)}} K (${{s.peak_ZT.toFixed(2)}})</text>`);
      }});
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Chemical Potential &mu; (eV)</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Figure of Merit ZT</text>`);
      info.innerHTML = `<strong>v21 Bi2Te3 ZT(&mu;, T):</strong> Peak ZT = ${{bte.peak_ZT.toFixed(4)}} at 300 K (&mu; = -0.010 eV) with authentic bipolar roll-off at 600&ndash;750 K &bull; Degenerate Wiedemann-Franz rel err = ${{bte.wiedemann_franz.rel_err.toExponential(2)}}`;
    }} else if (active === 1) {{
      const minS = -350, maxS = 350;
      const sy = v => padT + ph - ((v - minS) / (maxS - minS)) * ph;
      [-300, -150, 0, 150, 300].forEach(v => {{
        const py = sy(v).toFixed(1);
        out.push(`<line x1="${{padL}}" y1="${{py}}" x2="${{W - padR}}" y2="${{py}}" stroke="${{v === 0 ? '#475569' : '#1c2838'}}" stroke-width="1"/>`);
        out.push(`<text x="${{padL - 8}}" y="${{(Number(py) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{v}}</text>`);
      }});
      bte.isotherms.forEach((s, idx) => {{
        const pts = s.mu_eV.map((m, k) => `${{sx(m).toFixed(1)}},${{sy(Math.max(minS, Math.min(maxS, s.seebeck_uV_K[k]))).toFixed(1)}}`).join(" ");
        out.push(`<polyline points="${{pts}}" fill="none" stroke="${{colors[idx % colors.length]}}" stroke-width="2.0"/>`);
        out.push(`<text x="${{padL + 10 + idx * 72}}" y="${{padT + 14}}" fill="${{colors[idx % colors.length]}}" font-size="10" font-weight="600">${{s.T_K.toFixed(0)}} K</text>`);
      }});
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Chemical Potential &mu; (eV)</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Seebeck S (&mu;V/K)</text>`);
      info.innerHTML = `<strong>Bipolar Seebeck Sign Reversal:</strong> S &gt; 0 (p-type valence holes) for &mu; &lt; -E_g, S &lt; 0 (n-type conduction electrons) for &mu; &gt; 0, with zero-crossing inside the 0.15 eV gap.`;
    }} else {{
      const maxPF = 35.0;
      const sy = v => padT + ph - (Math.min(maxPF, v) / maxPF) * ph;
      [0, 10, 20, 30].forEach(v => {{
        const py = sy(v).toFixed(1);
        out.push(`<line x1="${{padL}}" y1="${{py}}" x2="${{W - padR}}" y2="${{py}}" stroke="#1c2838" stroke-width="1"/>`);
        out.push(`<text x="${{padL - 8}}" y="${{(Number(py) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{v}}</text>`);
      }});
      bte.isotherms.forEach((s, idx) => {{
        const pts = s.mu_eV.map((m, k) => `${{sx(m).toFixed(1)}},${{sy(s.power_factor_mW_mK2[k]).toFixed(1)}}`).join(" ");
        out.push(`<polyline points="${{pts}}" fill="none" stroke="${{colors[idx % colors.length]}}" stroke-width="2.0"/>`);
        out.push(`<text x="${{padL + 10 + idx * 72}}" y="${{padT + 14}}" fill="${{colors[idx % colors.length]}}" font-size="10" font-weight="600">${{s.T_K.toFixed(0)}} K</text>`);
      }});
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Chemical Potential &mu; (eV)</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Power Factor (mW/mK&sup2;)</text>`);
      info.innerHTML = `<strong>Thermoelectric Power Factor S&sup2;&sigma;:</strong> Optimal doping balances rising conductivity &sigma; against falling |S|; 256&times;16 OpenMP 2D map runs in ${{bte.map_2d.omp_ms.toFixed(1)}} ms (${{bte.map_2d.speedup_x.toFixed(2)}}x speedup).`;
    }}
    svg.innerHTML = out.join("");
  }}

  modes.forEach((m, idx) => {{
    const btn = document.createElement("button");
    btn.className = "tab" + (idx === 0 ? " active" : "");
    btn.textContent = m;
    btn.onclick = () => {{
      active = idx;
      tabs.querySelectorAll(".tab").forEach((b, j) => b.classList.toggle("active", j === idx));
      draw();
    }};
    tabs.appendChild(btn);
  }});
  draw();
}})();

(function renderPercolationRRN() {{
  const tabs = document.getElementById("rrn-tabs");
  const svg = document.getElementById("rrn-svg");
  const info = document.getElementById("rrn-info");
  const rrn = D9.percolation_rrn_3d;
  const fracs = rrn.fractions;
  const modes = ["Percolation Curve (log)", "Wiener & HS Bounds (linear)"];
  let active = 0;

  function draw() {{
    const W = 540, H = 310, padL = 58, padR = 20, padT = 24, padB = 42;
    const pw = W - padL - padR, ph = H - padT - padB;
    const sx = p => padL + (p / 0.90) * pw;
    let out = [];
    out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);

    // Percolation threshold marker p_c = 0.3116
    const xPc = sx(rrn.percolation_threshold_pc).toFixed(1);
    out.push(`<line x1="${{xPc}}" y1="${{padT}}" x2="${{xPc}}" y2="${{padT + ph}}" stroke="#f87171" stroke-dasharray="4,3" stroke-width="1.3"/>`);
    out.push(`<text x="${{(Number(xPc) + 5).toFixed(1)}}" y="${{padT + 14}}" fill="#f87171" font-size="10" font-weight="600">p_c &approx; 0.3116</text>`);

    if (active === 0) {{
      const minLog = -1.5, maxLog = 1.05; // 0.03 .. 11 mS/cm
      const sy = v => padT + ph - ((Math.log10(Math.max(1e-3, v)) - minLog) / (maxLog - minLog)) * ph;
      [0.05, 0.1, 0.5, 1.0, 5.0, 10.0].forEach(v => {{
        const py = sy(v).toFixed(1);
        out.push(`<line x1="${{padL}}" y1="${{py}}" x2="${{W - padR}}" y2="${{py}}" stroke="#1c2838" stroke-width="1"/>`);
        out.push(`<text x="${{padL - 8}}" y="${{(Number(py) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{v}}</text>`);
      }});
      const parPts = fracs.map(f => `${{sx(f.p_ceramic).toFixed(1)}},${{sy(f.sigma_parallel_mS_cm).toFixed(1)}}`).join(" ");
      const serPts = fracs.map(f => `${{sx(f.p_ceramic).toFixed(1)}},${{sy(f.sigma_series_mS_cm).toFixed(1)}}`).join(" ");
      const effPts = fracs.map(f => `${{sx(f.p_ceramic).toFixed(1)}},${{sy(f.sigma_eff_mS_cm).toFixed(1)}}`).join(" ");
      out.push(`<polyline points="${{parPts}}" fill="none" stroke="#64748b" stroke-dasharray="4,3" stroke-width="1.4"/>`);
      out.push(`<polyline points="${{serPts}}" fill="none" stroke="#64748b" stroke-dasharray="4,3" stroke-width="1.4"/>`);
      out.push(`<polyline points="${{effPts}}" fill="none" stroke="#34d399" stroke-width="2.4"/>`);
      fracs.forEach(f => {{
        const cx = sx(f.p_ceramic).toFixed(1), cy = sy(f.sigma_eff_mS_cm).toFixed(1);
        out.push(`<circle cx="${{cx}}" cy="${{cy}}" r="4.5" fill="#34d399" stroke="#0b1017" stroke-width="1.3"/>`);
      }});
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Ceramic Volume Fraction p</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">&sigma;_eff (mS/cm, log)</text>`);
      info.innerHTML = `<strong>3D Site Percolation Jump:</strong> &sigma;_eff jumps ${{rrn.percolation_jump_x.toFixed(2)}}x from p=0.15 (${{fracs[0].sigma_eff_mS_cm.toFixed(4)}} mS/cm) to p=0.60 (${{fracs[4].sigma_eff_mS_cm.toFixed(4)}} mS/cm) &bull; Max Kirchhoff residual = ${{rrn.max_kirchhoff_rel_linf.toExponential(2)}}`;
    }} else {{
      const maxS = 9.0;
      const sy = v => padT + ph - (Math.min(maxS, v) / maxS) * ph;
      [0, 2, 4, 6, 8].forEach(v => {{
        const py = sy(v).toFixed(1);
        out.push(`<line x1="${{padL}}" y1="${{py}}" x2="${{W - padR}}" y2="${{py}}" stroke="#1c2838" stroke-width="1"/>`);
        out.push(`<text x="${{padL - 8}}" y="${{(Number(py) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{v}}</text>`);
      }});
      const parPts = fracs.map(f => `${{sx(f.p_ceramic).toFixed(1)}},${{sy(f.sigma_parallel_mS_cm).toFixed(1)}}`).join(" ");
      const hsUpPts = fracs.map(f => `${{sx(f.p_ceramic).toFixed(1)}},${{sy(f.hs_upper_mS_cm).toFixed(1)}}`).join(" ");
      const hsLoPts = fracs.map(f => `${{sx(f.p_ceramic).toFixed(1)}},${{sy(f.hs_lower_mS_cm).toFixed(1)}}`).join(" ");
      const effPts = fracs.map(f => `${{sx(f.p_ceramic).toFixed(1)}},${{sy(f.sigma_eff_mS_cm).toFixed(1)}}`).join(" ");
      out.push(`<polyline points="${{parPts}}" fill="none" stroke="#64748b" stroke-dasharray="4,3" stroke-width="1.3"/>`);
      out.push(`<polyline points="${{hsUpPts}}" fill="none" stroke="#a78bfa" stroke-dasharray="3,2" stroke-width="1.5"/>`);
      out.push(`<polyline points="${{hsLoPts}}" fill="none" stroke="#a78bfa" stroke-dasharray="3,2" stroke-width="1.5"/>`);
      out.push(`<polyline points="${{effPts}}" fill="none" stroke="#38bdf8" stroke-width="2.4"/>`);
      fracs.forEach(f => {{
        out.push(`<circle cx="${{sx(f.p_ceramic).toFixed(1)}}" cy="${{sy(f.sigma_eff_mS_cm).toFixed(1)}}" r="4.5" fill="#38bdf8" stroke="#0b1017" stroke-width="1.3"/>`);
      }});
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Ceramic Volume Fraction p</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">&sigma;_eff (mS/cm)</text>`);
      info.innerHTML = `<strong>Wiener &amp; Hashin-Shtrikman Bounds:</strong> Every 3D RRN solve strictly obeys &sigma;_series &le; &sigma;_eff &le; &sigma;_parallel with inflow/outflow balance &lt; ${{rrn.max_current_balance_err.toExponential(2)}} (${{rrn.speedup_x.toFixed(2)}}x AVX2+OMP speedup).`;
    }}
    svg.innerHTML = out.join("");
  }}

  modes.forEach((m, idx) => {{
    const btn = document.createElement("button");
    btn.className = "tab" + (idx === 0 ? " active" : "");
    btn.textContent = m;
    btn.onclick = () => {{
      active = idx;
      tabs.querySelectorAll(".tab").forEach((b, j) => b.classList.toggle("active", j === idx));
      draw();
    }};
    tabs.appendChild(btn);
  }});
  draw();
}})();

(function renderDFNBattery() {{
  const tabs = document.getElementById("dfn-tabs");
  const svg = document.getElementById("dfn-svg");
  const info = document.getElementById("dfn-info");
  const dfn = D8.dfn_battery_cell;
  const modes = ["Discharge V(DOD)", "Ragone Plot", "5C Radial Li+"];
  const colors = ["#34d399", "#38bdf8", "#a78bfa", "#fbbf24", "#f87171"];
  let active = 0;

  function draw() {{
    const W = 540, H = 310, padL = 56, padR = 20, padT = 24, padB = 42;
    const pw = W - padL - padR, ph = H - padT - padB;
    let out = [];
    out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);

    if (active === 0) {{
      const minV = 3.0, maxV = 4.4;
      const sx = f => padL + f * pw;
      const sy = v => padT + ph - ((v - minV) / (maxV - minV)) * ph;
      for (let v = 3.0; v <= 4.41; v += 0.2) {{
        const y = sy(v).toFixed(1);
        out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
        out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{v.toFixed(1)}}V</text>`);
      }}
      dfn.rates.forEach((r, idx) => {{
        const tf = Math.max(1e-9, r.t_final_s);
        const pts = r.t_grid_s.map((t, k) => `${{sx(t / tf).toFixed(1)}},${{sy(r.V_grid_V[k]).toFixed(1)}}`).join(" ");
        out.push(`<polyline points="${{pts}}" fill="none" stroke="${{colors[idx % colors.length]}}" stroke-width="2.1"/>`);
        out.push(`<text x="${{padL + 10 + idx * 82}}" y="${{padT + 14}}" fill="${{colors[idx % colors.length]}}" font-size="10" font-weight="600">${{r.C_rate.toFixed(1)}}C</text>`);
      }});
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Normalized Discharge Fraction (t / t_final)</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Cell Voltage (V)</text>`);
      info.innerHTML = `<strong>v19 Multi-C-Rate Discharge:</strong> Strict voltage monotonicity V_avg(5C)=${{dfn.rates[4].V_avg_V.toFixed(4)}}V &lt; V_avg(3C)=${{dfn.rates[3].V_avg_V.toFixed(4)}}V &lt; V_avg(1C)=${{dfn.rates[1].V_avg_V.toFixed(4)}}V &bull; Max spherical mass error = ${{dfn.max_mass_rel_err.toExponential(2)}}`;
    }} else if (active === 1) {{
      const maxP = Math.max(...dfn.rates.map(r => r.specific_power_W_kg)) * 1.1;
      const minE = 155, maxE = 192;
      const sx = p => padL + (p / maxP) * pw;
      const sy = e => padT + ph - ((e - minE) / (maxE - minE)) * ph;
      for (let e = 160; e <= 190; e += 10) {{
        const y = sy(e).toFixed(1);
        out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
        out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{e}}</text>`);
      }}
      const pts = dfn.rates.map(r => `${{sx(r.specific_power_W_kg).toFixed(1)}},${{sy(r.specific_energy_Wh_kg).toFixed(1)}}`).join(" ");
      out.push(`<polyline points="${{pts}}" fill="none" stroke="#38bdf8" stroke-width="2.2"/>`);
      dfn.rates.forEach((r, idx) => {{
        const cx = sx(r.specific_power_W_kg).toFixed(1);
        const cy = sy(r.specific_energy_Wh_kg).toFixed(1);
        out.push(`<circle cx="${{cx}}" cy="${{cy}}" r="4.8" fill="${{colors[idx % colors.length]}}" stroke="#0b1017" stroke-width="1.3"/>`);
        out.push(`<text x="${{cx}}" y="${{(Number(cy) - 8).toFixed(1)}}" fill="#e6edf3" font-size="10" text-anchor="middle">${{r.C_rate.toFixed(1)}}C</text>`);
      }});
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Specific Power (W/kg)</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Specific Energy (Wh/kg)</text>`);
      info.innerHTML = `<strong>Ragone Trade-Off:</strong> 0.5C delivers ${{dfn.rates[0].specific_energy_Wh_kg.toFixed(1)}} Wh/kg at ${{dfn.rates[0].specific_power_W_kg.toFixed(0)}} W/kg; 5C delivers ${{dfn.rates[4].specific_energy_Wh_kg.toFixed(1)}} Wh/kg at ${{dfn.rates[4].specific_power_W_kg.toFixed(0)}} W/kg.`;
    }} else {{
      const rs = dfn.radial_5c_r_um;
      const th = dfn.radial_5c_theta;
      const maxR = Math.max(...rs);
      const minT = Math.min(...th) * 0.9, maxT = Math.max(...th) * 1.05;
      const sx = r => padL + (r / maxR) * pw;
      const sy = v => padT + ph - ((v - minT) / Math.max(1e-6, maxT - minT)) * ph;
      const pts = rs.map((r, k) => `${{sx(r).toFixed(1)}},${{sy(th[k]).toFixed(1)}}`).join(" ");
      out.push(`<polyline points="${{pts}}" fill="none" stroke="#f87171" stroke-width="2.4"/>`);
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Particle Radius r (&mu;m, N_r=${{dfn.N_r}} shells)</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Solid Lithiation &theta;(r) = c_s / c_max</text>`);
      info.innerHTML = `<strong>5C Concentration Polarization:</strong> Core &theta;(0)=${{th[0].toFixed(4)}} vs Surface &theta;(R)=${{th[th.length - 1].toFixed(4)}} (strictly bounded in (0, 1)).`;
    }}
    svg.innerHTML = out.join("");
  }}

  modes.forEach((m, i) => {{
    const btn = document.createElement("button");
    btn.className = "tab" + (i === 0 ? " active" : "");
    btn.textContent = m;
    btn.onclick = () => {{
      active = i;
      tabs.querySelectorAll(".tab").forEach((b, j) => b.classList.toggle("active", j === i));
      draw();
    }};
    tabs.appendChild(btn);
  }});
  draw();
}})();

(function renderKuboOptical() {{
  const tabs = document.getElementById("kubo-tabs");
  const svg = document.getElementById("kubo-svg");
  const info = document.getElementById("kubo-info");
  const kubo = D8.kubo_optical;
  const modes = ["Conductivity sigma/sigma0", "Graphene eps1/eps2 (KK)", "2D TMD eps1/eps2 (KK)"];
  let active = 0;

  function draw() {{
    const W = 540, H = 310, padL = 56, padR = 20, padT = 24, padB = 42;
    const pw = W - padL - padR, ph = H - padT - padB;
    let out = [];
    out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);

    if (active === 0) {{
      const gr = kubo.graphene, tmd = kubo.tmd_gapped;
      const maxW = 10.0, maxS = 4.5;
      const sx = w => padL + (w / maxW) * pw;
      const sy = s => padT + ph - (Math.min(maxS, s) / maxS) * ph;
      const y1 = sy(1.0).toFixed(1);
      out.push(`<line x1="${{padL}}" y1="${{y1}}" x2="${{W - padR}}" y2="${{y1}}" stroke="#fbbf24" stroke-dasharray="4,3" stroke-width="1.2"/>`);
      out.push(`<text x="${{W - padR - 4}}" y="${{(Number(y1) - 5).toFixed(1)}}" fill="#fbbf24" font-size="10" text-anchor="end">Universal &sigma;_0 = &pi;e&sup2;/(2h)</text>`);
      const xGap = sx(1.6).toFixed(1);
      out.push(`<line x1="${{xGap}}" y1="${{padT}}" x2="${{xGap}}" y2="${{padT + ph}}" stroke="#a78bfa" stroke-dasharray="3,3" stroke-width="1.1"/>`);
      const grPts = gr.omega_eV.map((w, k) => w <= maxW ? `${{sx(w).toFixed(1)}},${{sy(gr.sigma_over_sigma0[k]).toFixed(1)}}` : null).filter(Boolean).join(" ");
      const tmdPts = tmd.omega_eV.map((w, k) => w <= maxW ? `${{sx(w).toFixed(1)}},${{sy(tmd.sigma_over_sigma0[k]).toFixed(1)}}` : null).filter(Boolean).join(" ");
      out.push(`<polyline points="${{grPts}}" fill="none" stroke="#38bdf8" stroke-width="2.1"/>`);
      out.push(`<polyline points="${{tmdPts}}" fill="none" stroke="#a78bfa" stroke-width="2.1"/>`);
      out.push(`<text x="${{padL + 10}}" y="${{padT + 14}}" fill="#38bdf8" font-size="10" font-weight="600">Graphene (&Delta;=0)</text>`);
      out.push(`<text x="${{padL + 125}}" y="${{padT + 14}}" fill="#a78bfa" font-size="10" font-weight="600">2D TMD (&Delta;=1.6 eV)</text>`);
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Photon Energy &hbar;&omega; (eV)</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">&sigma;(&omega;) / &sigma;_0</text>`);
      info.innerHTML = `<strong>Universal Optical Conductivity:</strong> Graphene plateau &sigma;/&sigma;_0 = ${{gr.plateau_mean.toFixed(5)}} (max dev ${{gr.plateau_max_err.toExponential(2)}}); 2D TMD absorption onset at ${{tmd.onset_energy_eV.toFixed(2)}} eV (sub-gap &lt; ${{tmd.subgap_max_sigma.toExponential(1)}}).`;
    }} else {{
      const mat = active === 1 ? kubo.graphene : kubo.tmd_gapped;
      const maxW = 12.0;
      const minY = -10.0, maxY = 25.0;
      const sx = w => padL + (w / maxW) * pw;
      const sy = v => padT + ph - ((Math.max(minY, Math.min(maxY, v)) - minY) / (maxY - minY)) * ph;
      const y0 = sy(0.0).toFixed(1);
      out.push(`<line x1="${{padL}}" y1="${{y0}}" x2="${{W - padR}}" y2="${{y0}}" stroke="#475569" stroke-dasharray="3,3" stroke-width="1"/>`);
      const p1 = mat.omega_eV.map((w, k) => w <= maxW ? `${{sx(w).toFixed(1)}},${{sy(mat.eps1[k]).toFixed(1)}}` : null).filter(Boolean).join(" ");
      const p2 = mat.omega_eV.map((w, k) => w <= maxW ? `${{sx(w).toFixed(1)}},${{sy(mat.eps2[k]).toFixed(1)}}` : null).filter(Boolean).join(" ");
      out.push(`<polyline points="${{p1}}" fill="none" stroke="#34d399" stroke-width="2.0"/>`);
      out.push(`<polyline points="${{p2}}" fill="none" stroke="#f87171" stroke-width="2.0"/>`);
      out.push(`<text x="${{padL + 10}}" y="${{padT + 14}}" fill="#34d399" font-size="10" font-weight="600">&epsilon;_1(&omega;) Real</text>`);
      out.push(`<text x="${{padL + 105}}" y="${{padT + 14}}" fill="#f87171" font-size="10" font-weight="600">&epsilon;_2(&omega;) Imag (&ge; 0)</text>`);
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Photon Energy &hbar;&omega; (eV)</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Dielectric Function &epsilon;(&omega;)</text>`);
      info.innerHTML = `<strong>Kramers-Kronig &amp; f-Sum Rule:</strong> Max KK Hilbert error = ${{mat.max_kk_err.toExponential(2)}} (&lt; 1e-6) &bull; Optical f-sum rel error = ${{mat.f_sum_rel_err.toExponential(2)}} (&lt; 1e-10).`;
    }}
    svg.innerHTML = out.join("");
  }}

  modes.forEach((m, i) => {{
    const btn = document.createElement("button");
    btn.className = "tab" + (i === 0 ? " active" : "");
    btn.textContent = m;
    btn.onclick = () => {{
      active = i;
      tabs.querySelectorAll(".tab").forEach((b, j) => b.classList.toggle("active", j === i));
      draw();
    }};
    tabs.appendChild(btn);
  }});
  draw();
}})();

(function renderTightBinding() {{
  const tabs = document.getElementById("tb-tabs");
  const svg = document.getElementById("tb-svg");
  const info = document.getElementById("tb-info");
  const modes = ["Graphene Bands", "Graphene 256x256 DOS", "Silicon sp3 8-Band"];
  let active = 0;

  function draw() {{
    const W = 540, H = 310, padL = 56, padR = 20, padT = 24, padB = 42;
    const pw = W - padL - padR, ph = H - padT - padB;
    let out = [];

    if (active === 0) {{
      const g = D7.tight_binding.graphene;
      const xs = g.path_s, v = g.band_valence, c = g.band_conduction;
      const maxS = xs[xs.length - 1] || 1;
      const minE = -9.0, maxE = 9.0;
      const sx = s => padL + (s / maxS) * pw;
      const sy = e => padT + ph - ((e - minE) / (maxE - minE)) * ph;

      for (let e = -8; e <= 8; e += 4) {{
        const y = sy(e).toFixed(1);
        out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
        out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{e.toFixed(0)}}</text>`);
      }}
      out.push(`<line x1="${{padL}}" y1="${{sy(0).toFixed(1)}}" x2="${{W - padR}}" y2="${{sy(0).toFixed(1)}}" stroke="#334155" stroke-width="1" stroke-dasharray="4,3"/>`);
      const marks = [[0, "Γ"], [xs[g.idx_M], "M"], [xs[g.idx_K], "K"], [maxS, "Γ"]];
      marks.forEach(([s, lbl]) => {{
        const x = sx(s).toFixed(1);
        out.push(`<line x1="${{x}}" y1="${{padT}}" x2="${{x}}" y2="${{padT + ph}}" stroke="#263447" stroke-width="1"/>`);
        out.push(`<text x="${{x}}" y="${{padT + ph + 16}}" fill="#cbd5e1" font-size="11" text-anchor="middle">${{lbl}}</text>`);
      }});
      const vPts = xs.map((s, i) => `${{sx(s).toFixed(1)}},${{sy(v[i]).toFixed(1)}}`).join(" ");
      const cPts = xs.map((s, i) => `${{sx(s).toFixed(1)}},${{sy(c[i]).toFixed(1)}}`).join(" ");
      out.push(`<polyline points="${{vPts}}" fill="none" stroke="#38bdf8" stroke-width="2.4"/>`);
      out.push(`<polyline points="${{cPts}}" fill="none" stroke="#a78bfa" stroke-width="2.4"/>`);
      out.push(`<circle cx="${{sx(xs[g.idx_K]).toFixed(1)}}" cy="${{sy(0).toFixed(1)}}" r="4.5" fill="#34d399" stroke="#0b1017" stroke-width="1.2"/>`);
      out.push(`<text x="${{W - padR - 4}}" y="${{padT + 14}}" fill="#34d399" font-size="10" text-anchor="end">Dirac K-point gap = ${{g.dirac_gap_K_eV.toExponential(2)}} eV</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Energy E (eV)</text>`);
      info.innerHTML = `<strong>2D Graphene Honeycomb</strong> &bull; v_F=${{g.fermi_velocity_m_s.toFixed(1)}} m/s &bull; ||H&psi;&minus;E&psi;||=${{g.max_eigenpair_err.toExponential(2)}} &bull; AVX2+OMP DOS speedup=${{g.speedup_x.toFixed(1)}}x`;
    }} else if (active === 1) {{
      const g = D7.tight_binding.graphene;
      const xs = g.dos_E, ys = g.dos_g;
      const minE = xs[0], maxE = xs[xs.length - 1];
      const maxG = Math.max(...ys, 0.5) * 1.12;
      const sx = e => padL + ((e - minE) / (maxE - minE)) * pw;
      const sy = v => padT + ph - (v / maxG) * ph;

      for (let i = 0; i <= 4; i++) {{
        const gv = (maxG * i) / 4;
        const y = sy(gv).toFixed(1);
        out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
        out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{gv.toFixed(2)}}</text>`);
      }}
      const pts = xs.map((e, i) => `${{sx(e).toFixed(1)}},${{sy(ys[i]).toFixed(1)}}`).join(" ");
      out.push(`<polyline points="${{pts}}" fill="none" stroke="#34d399" stroke-width="2.2"/>`);
      out.push(`<text x="${{W - padR - 4}}" y="${{padT + 14}}" fill="#34d399" font-size="10" text-anchor="end">∫g(E)dE = ${{g.integrated_dos.toFixed(6)}} (exact 2.0)</text>`);
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Energy E (eV) — van Hove singularities at ±2.7 eV</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">DOS g(E) (states/eV)</text>`);
      info.innerHTML = `<strong>Graphene ${{g.dos_nk}}&times;${{g.dos_nk}} DOS</strong> &bull; van Hove peak=${{g.van_hove_peak_dos.toFixed(3)}} &bull; Dirac DOS=${{g.dirac_point_dos.toFixed(3)}} &bull; Scalar ${{g.scalar_ms.toFixed(2)}} ms &rarr; AVX2+OMP ${{g.avx2_omp_ms.toFixed(2)}} ms (${{g.speedup_x.toFixed(1)}}x)`;
    }} else {{
      const si = D7.tight_binding.silicon_sp3;
      const xs = si.path_s, bands = si.bands;
      const maxS = xs[xs.length - 1] || 1;
      const minE = -13.0, maxE = 8.0;
      const sx = s => padL + (s / maxS) * pw;
      const sy = e => padT + ph - ((e - minE) / (maxE - minE)) * ph;

      for (let e = -12; e <= 8; e += 4) {{
        const y = sy(e).toFixed(1);
        out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
        out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{e.toFixed(0)}}</text>`);
      }}
      out.push(`<rect x="${{padL}}" y="${{sy(si.cbm_eV).toFixed(1)}}" width="${{pw}}" height="${{(sy(si.vbm_eV) - sy(si.cbm_eV)).toFixed(1)}}" fill="#34d399" fill-opacity="0.16"/>`);
      bands.forEach((b, bi) => {{
        const pts = xs.map((s, i) => `${{sx(s).toFixed(1)}},${{sy(b[i]).toFixed(1)}}`).join(" ");
        const col = bi < 4 ? "#38bdf8" : "#a78bfa";
        out.push(`<polyline points="${{pts}}" fill="none" stroke="${{col}}" stroke-width="1.8"/>`);
      }});
      out.push(`<text x="${{W - padR - 4}}" y="${{padT + 14}}" fill="#34d399" font-size="10" text-anchor="end">Indirect Gap = ${{si.indirect_gap_eV.toFixed(3)}} eV (Direct Γ = ${{si.direct_gap_gamma_eV.toFixed(2)}} eV)</text>`);
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">FCC Path: L &rarr; Γ &rarr; X &rarr; K &rarr; Γ</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Energy E (eV)</text>`);
      info.innerHTML = `<strong>3D Diamond-Cubic Silicon sp&sup3;</strong> &bull; Indirect=${{si.indirect_gap_eV.toFixed(4)}} eV &bull; Direct(&Gamma;)=${{si.direct_gap_gamma_eV.toFixed(4)}} eV &bull; OpenMP ${{si.speedup_x.toFixed(1)}}x (${{si.total_kpts.toLocaleString()}} k-pts)`;
    }}
    out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    svg.innerHTML = out.join("");
  }}

  tabs.innerHTML = modes.map((m, i) => `<button class="tab-btn ${{i === active ? "active" : ""}}" data-i="${{i}}">${{m}}</button>`).join("");
  tabs.querySelectorAll(".tab-btn").forEach(btn => {{
    btn.addEventListener("click", () => {{
      active = Number(btn.dataset.i);
      tabs.querySelectorAll(".tab-btn").forEach(b => b.classList.toggle("active", Number(b.dataset.i) === active));
      draw();
    }});
  }});
  draw();
}})();

(function renderNEGF() {{
  const tabs = document.getElementById("negf-tabs");
  const svg = document.getElementById("negf-svg");
  const info = document.getElementById("negf-info");
  const modes = ["2D Ribbon Steps", "RTD Transmission T(E)", "RTD I(V) NDR"];
  let active = 0;

  function draw() {{
    const W = 540, H = 310, padL = 56, padR = 20, padT = 24, padB = 42;
    const pw = W - padL - padR, ph = H - padT - padB;
    let out = [];

    if (active === 0) {{
      const r = D7.negf_transport.ribbon_2d;
      const xs = r.E_grid, tp = r.T_pristine, td = r.T_defect;
      const minE = xs[0], maxE = xs[xs.length - 1];
      const sx = e => padL + ((e - minE) / (maxE - minE)) * pw;
      const sy = t => padT + ph - (t / 4.4) * ph;

      for (let c = 0; c <= 4; c++) {{
        const y = sy(c).toFixed(1);
        out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
        out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{c}} G0</text>`);
      }}
      const pPts = xs.map((e, i) => `${{sx(e).toFixed(1)}},${{sy(tp[i]).toFixed(1)}}`).join(" ");
      const dPts = xs.map((e, i) => `${{sx(e).toFixed(1)}},${{sy(td[i]).toFixed(1)}}`).join(" ");
      out.push(`<polyline points="${{pPts}}" fill="none" stroke="#38bdf8" stroke-width="2.2"/>`);
      out.push(`<polyline points="${{dPts}}" fill="none" stroke="#f59e0b" stroke-width="2.0"/>`);
      out.push(`<text x="${{W - padR - 4}}" y="${{padT + 14}}" fill="#38bdf8" font-size="10" text-anchor="end">&#9473; Pristine W=4 (${{r.speedup_x.toFixed(1)}}x OMP)</text>`);
      out.push(`<text x="${{W - padR - 4}}" y="${{padT + 28}}" fill="#f59e0b" font-size="10" text-anchor="end">&#9473; Point Defect (V_imp = 2.0 eV)</text>`);
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Energy E (eV)</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Transmission T(E)</text>`);
      info.innerHTML = `<strong>2D Nanoribbon (W=${{r.W}}, L=${{r.L}}, N_E=${{r.n_energy}})</strong> &bull; Pristine Dyson=${{r.pristine_dyson_err.toExponential(2)}} &bull; Defect Dyson=${{r.defect_dyson_err.toExponential(2)}} &bull; Speedup=${{r.speedup_x.toFixed(1)}}x`;
    }} else if (active === 1) {{
      const r = D7.negf_transport.rtd_double_barrier;
      const xs = r.E_grid, ts = r.T_grid;
      const minE = xs[0], maxE = xs[xs.length - 1];
      const sx = e => padL + ((e - minE) / (maxE - minE)) * pw;
      const sy = t => padT + ph - (t / 1.1) * ph;

      for (let i = 0; i <= 4; i++) {{
        const tv = i * 0.25;
        const y = sy(tv).toFixed(1);
        out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
        out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{tv.toFixed(2)}}</text>`);
      }}
      const pts = xs.map((e, i) => `${{sx(e).toFixed(1)}},${{sy(ts[i]).toFixed(1)}}`).join(" ");
      out.push(`<polyline points="${{pts}}" fill="none" stroke="#a78bfa" stroke-width="2.2"/>`);
      out.push(`<circle cx="${{sx(r.peak_resonance_E_eV).toFixed(1)}}" cy="${{sy(r.peak_resonance_T).toFixed(1)}}" r="4.5" fill="#34d399" stroke="#0b1017" stroke-width="1.2"/>`);
      out.push(`<text x="${{W - padR - 4}}" y="${{padT + 14}}" fill="#34d399" font-size="10" text-anchor="end">Resonance T(E_r) = ${{r.peak_resonance_T.toFixed(10)}}</text>`);
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Energy E (eV)</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Transmission T(E)</text>`);
      info.innerHTML = `<strong>Symmetric Double-Barrier RTD</strong> &bull; E_r=${{r.peak_resonance_E_eV.toFixed(6)}} eV &bull; T(E_r)=${{r.peak_resonance_T.toFixed(12)}} &bull; Dyson=${{r.max_dyson_err.toExponential(2)}} &bull; TM_diff=${{r.max_tm_err.toExponential(2)}}`;
    }} else {{
      const r = D7.negf_transport.rtd_double_barrier;
      const vs = r.bias_V, is = r.current_uA;
      const maxV = vs[vs.length - 1] || 1;
      const maxI = Math.max(...is, 1) * 1.15;
      const sx = v => padL + (v / maxV) * pw;
      const sy = cur => padT + ph - (cur / maxI) * ph;

      for (let i = 0; i <= 4; i++) {{
        const iv = (maxI * i) / 4;
        const y = sy(iv).toFixed(1);
        out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
        out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{iv.toFixed(1)}}</text>`);
      }}
      const pts = vs.map((v, i) => `${{sx(v).toFixed(1)}},${{sy(is[i]).toFixed(1)}}`).join(" ");
      out.push(`<polyline points="${{pts}}" fill="none" stroke="#34d399" stroke-width="2.4"/>`);
      out.push(`<circle cx="${{sx(r.iv_peak_bias_V).toFixed(1)}}" cy="${{sy(r.iv_peak_current_uA).toFixed(1)}}" r="4.5" fill="#38bdf8" stroke="#0b1017" stroke-width="1.2"/>`);
      out.push(`<circle cx="${{sx(r.iv_valley_bias_V).toFixed(1)}}" cy="${{sy(r.iv_valley_current_uA).toFixed(1)}}" r="4.5" fill="#f59e0b" stroke="#0b1017" stroke-width="1.2"/>`);
      out.push(`<text x="${{W - padR - 4}}" y="${{padT + 14}}" fill="#34d399" font-size="10" text-anchor="end">Esaki-Tsu NDR PVR = ${{r.iv_pvr.toFixed(2)}}x</text>`);
      out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Bias Voltage V (V)</text>`);
      out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Landauer Current I (μA)</text>`);
      info.innerHTML = `<strong>RTD Landauer I(V) NDR</strong> &bull; Peak=${{r.iv_peak_current_uA.toFixed(2)}} &mu;A @ ${{r.iv_peak_bias_V.toFixed(2)}} V &rarr; Valley=${{r.iv_valley_current_uA.toFixed(2)}} &mu;A @ ${{r.iv_valley_bias_V.toFixed(2)}} V &bull; PVR=${{r.iv_pvr.toFixed(2)}}x`;
    }}
    out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    svg.innerHTML = out.join("");
  }}

  tabs.innerHTML = modes.map((m, i) => `<button class="tab-btn ${{i === active ? "active" : ""}}" data-i="${{i}}">${{m}}</button>`).join("");
  tabs.querySelectorAll(".tab-btn").forEach(btn => {{
    btn.addEventListener("click", () => {{
      active = Number(btn.dataset.i);
      tabs.querySelectorAll(".tab-btn").forEach(b => b.classList.toggle("active", Number(b.dataset.i) === active));
      draw();
    }});
  }});
  draw();
}})();

(function renderLBM() {{
  const tabs = document.getElementById("lbm-tabs");
  const svg = document.getElementById("lbm-svg");
  const info = document.getElementById("lbm-info");
  const grids = D6.lbm_poiseuille.grids;
  let active = grids.length - 1;

  function draw() {{
    const g = grids[active];
    const lbm = g.profile_ux_lbm;
    const ex = g.profile_ux_exact;
    const Ny = g.Ny;
    const W = 540, H = 310, padL = 62, padR = 20, padT = 26, padB = 42;
    const pw = W - padL - padR, ph = H - padT - padB;

    const maxU = Math.max(...lbm, ...ex, 1e-6) * 1.12;
    const sx = y => padL + (y / Math.max(1, Ny - 1)) * pw;
    const sy = u => padT + ph - (u / maxU) * ph;

    let out = [];
    for (let i = 0; i <= 4; i++) {{
      const uv = (maxU * i) / 4;
      const y = sy(uv).toFixed(1);
      out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
      out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{uv.toExponential(1)}}</text>`);
    }}
    out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Channel Cross-Section y (0 to ${{Ny - 1}}, solid walls at ends)</text>`);
    out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Velocity u_x (lattice units)</text>`);

    const exPts = ex.map((u, y) => `${{sx(y).toFixed(1)}},${{sy(u).toFixed(1)}}`).join(" ");
    const lbmPts = lbm.map((u, y) => `${{sx(y).toFixed(1)}},${{sy(u).toFixed(1)}}`).join(" ");
    out.push(`<polyline points="${{exPts}}" fill="none" stroke="#a78bfa" stroke-width="2.2" stroke-dasharray="5,3"/>`);
    out.push(`<polyline points="${{lbmPts}}" fill="none" stroke="#38bdf8" stroke-width="2.4"/>`);

    const stride = Ny > 40 ? 2 : 1;
    for (let y = 0; y < Ny; y += stride) {{
      out.push(`<circle class="lbm-pt" data-y="${{y}}" cx="${{sx(y).toFixed(1)}}" cy="${{sy(lbm[y]).toFixed(1)}}" r="3.4" fill="#34d399" stroke="#0b1017" stroke-width="1" style="cursor:pointer"/>`);
    }}
    out.push(`<text x="${{W - padR - 4}}" y="${{padT + 14}}" fill="#38bdf8" font-size="10" text-anchor="end">&#9473; AVX2+OMP LBM (${{g.speedup_x.toFixed(1)}}x)</text>`);
    out.push(`<text x="${{W - padR - 4}}" y="${{padT + 28}}" fill="#a78bfa" font-size="10" text-anchor="end">- - Analytical Poiseuille (L2=${{g.poiseuille_l2_rel.toExponential(2)}})</text>`);
    svg.innerHTML = out.join("");

    svg.querySelectorAll(".lbm-pt").forEach(el => {{
      el.addEventListener("mouseenter", () => {{
        const y = Number(el.dataset.y);
        info.innerHTML = `<strong>${{g.Nx}}&times;${{g.Ny}} Poiseuille</strong> &bull; y=${{y}} &bull; u_LBM=${{lbm[y].toExponential(4)}} &bull; u_Exact=${{ex[y].toExponential(4)}} &bull; L2_rel=${{g.poiseuille_l2_rel.toExponential(2)}} &bull; Mass Err=${{g.mass_rel_err.toExponential(2)}}`;
      }});
    }});
  }}

  tabs.innerHTML = grids.map((g, i) => `<button class="tab-btn ${{i === active ? "active" : ""}}" data-i="${{i}}">${{g.Nx}}&times;${{g.Ny}} (${{g.speedup_x.toFixed(1)}}x)</button>`).join("");
  tabs.querySelectorAll(".tab-btn").forEach(btn => {{
    btn.addEventListener("click", () => {{
      active = Number(btn.dataset.i);
      tabs.querySelectorAll(".tab-btn").forEach(b => b.classList.toggle("active", Number(b.dataset.i) === active));
      draw();
    }});
  }});
  draw();
}})();

(function renderPhonon() {{
  const tabs = document.getElementById("phonon-tabs");
  const svg = document.getElementById("phonon-svg");
  const info = document.getElementById("phonon-info");
  const crystals = D6.phonon_dispersion.crystals;
  let active = 1; // Diatomic-NaCl default

  function draw() {{
    const c = crystals[active];
    const qf = c.q_frac;
    const ac = c.acoustic_branch;
    const op = c.optical_branch;
    const W = 540, H = 310, padL = 56, padR = 20, padT = 26, padB = 42;
    const pw = W - padL - padR, ph = H - padT - padB;

    const maxW = Math.max(...ac, ...(op.length ? op : [0]), 1.0) * 1.12;
    const sx = q => padL + q * pw;
    const sy = w => padT + ph - (w / maxW) * ph;

    let out = [];
    for (let i = 0; i <= 4; i++) {{
      const wv = (maxW * i) / 4;
      const y = sy(wv).toFixed(1);
      out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
      out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{wv.toFixed(1)}}</text>`);
    }}

    if (c.is_diatomic && c.band_gap_rad_ps > 0) {{
      const yTop = sy(c.optical_min_rad_ps);
      const yBot = sy(c.acoustic_max_rad_ps);
      out.push(`<rect x="${{padL}}" y="${{yTop.toFixed(1)}}" width="${{pw}}" height="${{(yBot - yTop).toFixed(1)}}" fill="#a78bfa" fill-opacity="0.14"/>`);
      out.push(`<text x="${{padL + 8}}" y="${{((yTop + yBot) / 2 + 4).toFixed(1)}}" fill="#a78bfa" font-size="10">Optical-Acoustic Band Gap: ${{c.band_gap_rad_ps.toFixed(2)}} rad/ps</text>`);
    }}

    out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Wavevector q / (&pi;/a) across 1st Brillouin Zone (&Gamma; &rarr; X)</text>`);
    out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Frequency &omega;(q) (rad/ps)</text>`);

    const acPts = ac.map((w, i) => `${{sx(qf[i]).toFixed(1)}},${{sy(w).toFixed(1)}}`).join(" ");
    out.push(`<polyline points="${{acPts}}" fill="none" stroke="#38bdf8" stroke-width="2.6"/>`);
    if (op.length) {{
      const opPts = op.map((w, i) => `${{sx(qf[i]).toFixed(1)}},${{sy(w).toFixed(1)}}`).join(" ");
      out.push(`<polyline points="${{opPts}}" fill="none" stroke="#fbbf24" stroke-width="2.6"/>`);
    }}

    for (let i = 0; i < qf.length; i += 4) {{
      out.push(`<circle class="ph-pt" data-i="${{i}}" cx="${{sx(qf[i]).toFixed(1)}}" cy="${{sy(ac[i]).toFixed(1)}}" r="3.6" fill="#34d399" stroke="#0b1017" stroke-width="1" style="cursor:pointer"/>`);
      if (op.length) {{
        out.push(`<circle class="ph-pt" data-i="${{i}}" cx="${{sx(qf[i]).toFixed(1)}}" cy="${{sy(op[i]).toFixed(1)}}" r="3.6" fill="#fbbf24" stroke="#0b1017" stroke-width="1" style="cursor:pointer"/>`);
      }}
    }}
    svg.innerHTML = out.join("");

    svg.querySelectorAll(".ph-pt").forEach(el => {{
      el.addEventListener("mouseenter", () => {{
        const i = Number(el.dataset.i);
        const optStr = op.length ? ` &bull; &omega;_opt=${{op[i].toFixed(3)}} rad/ps` : "";
        info.innerHTML = `<strong>${{c.name}}</strong> &bull; q/(&pi;/a)=${{qf[i].toFixed(3)}} &bull; &omega;_ac=${{ac[i].toFixed(3)}} rad/ps${{optStr}} &bull; v_s=${{c.sound_velocity_m_s.toFixed(1)}} m/s &bull; Eig Err=${{c.max_eigenpair_err.toExponential(2)}}`;
      }});
    }});
  }}

  tabs.innerHTML = crystals.map((c, i) => `<button class="tab-btn ${{i === active ? "active" : ""}}" data-i="${{i}}">${{c.name}}</button>`).join("");
  tabs.querySelectorAll(".tab-btn").forEach(btn => {{
    btn.addEventListener("click", () => {{
      active = Number(btn.dataset.i);
      tabs.querySelectorAll(".tab-btn").forEach(b => b.classList.toggle("active", Number(b.dataset.i) === active));
      draw();
    }});
  }});
  draw();
}})();

(function renderCahnHilliard() {{
  const svg = document.getElementById("ch-svg");
  const info = document.getElementById("ch-info");
  const grids = D5.cahn_hilliard.grids;
  const g = grids[grids.length - 1];
  const trace = g.energy_trace;
  const W = 540, H = 310, padL = 62, padR = 20, padT = 26, padB = 42;
  const pw = W - padL - padR, ph = H - padT - padB;

  const minF = Math.min(...trace) * 0.995;
  const maxF = Math.max(...trace) * 1.005;
  const spanF = Math.max(1e-6, maxF - minF);
  const sx = i => padL + (i / Math.max(1, trace.length - 1)) * pw;
  const sy = f => padT + ph - ((f - minF) / spanF) * ph;

  let out = [];
  for (let i = 0; i <= 4; i++) {{
    const fv = minF + (spanF * i) / 4;
    const y = sy(fv).toFixed(1);
    out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
    out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{fv.toFixed(0)}}</text>`);
  }}
  out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Spinodal Decomposition Step (0 to ${{g.n_steps}}, dt=${{g.dt}})</text>`);
  out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Ginzburg-Landau F[c]</text>`);

  const pts = trace.map((f, i) => `${{sx(i).toFixed(1)}},${{sy(f).toFixed(1)}}`).join(" ");
  out.push(`<polyline points="${{pts}}" fill="none" stroke="#38bdf8" stroke-width="2.6"/>`);
  trace.forEach((f, i) => {{
    const stepNum = Math.round((i / Math.max(1, trace.length - 1)) * g.n_steps);
    out.push(`<circle class="ch-pt" data-i="${{i}}" data-step="${{stepNum}}" cx="${{sx(i).toFixed(1)}}" cy="${{sy(f).toFixed(1)}}" r="4.2" fill="#34d399" stroke="#0b1017" stroke-width="1.2" style="cursor:pointer"/>`);
  }});
  svg.innerHTML = out.join("");

  svg.querySelectorAll(".ch-pt").forEach(el => {{
    el.addEventListener("mouseenter", () => {{
      const i = Number(el.dataset.i);
      const st = Number(el.dataset.step);
      const f = trace[i];
      info.innerHTML = `<strong>${{g.N}}&times;${{g.N}} Grid</strong> &bull; Step ${{st}} / ${{g.n_steps}} &bull; F[c] = ${{f.toFixed(3)}} &bull; &Delta;F = ${{(f - trace[0]).toFixed(3)}} &bull; Speedup = ${{g.speedup_x.toFixed(1)}}x`;
    }});
  }});
}})();

(function renderKMC() {{
  const svg = document.getElementById("kmc-svg");
  const info = document.getElementById("kmc-info");
  const runs = D5.kmc_surface_diffusion.runs;
  const W = 540, H = 310, padL = 56, padR = 20, padT = 26, padB = 46;
  const pw = W - padL - padR, ph = H - padT - padB;
  const maxR = Math.max(...runs.map(r => Math.max(r.initial_roughness, r.final_roughness)), 1.0) * 1.15;
  const sy = v => padT + ph - (v / maxR) * ph;

  let out = [];
  for (let i = 0; i <= 4; i++) {{
    const rv = (maxR * i) / 4;
    const y = sy(rv).toFixed(1);
    out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
    out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{rv.toFixed(2)}}</text>`);
  }}
  out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Broken Bonds / Atom</text>`);

  const groupW = pw / runs.length;
  runs.forEach((r, idx) => {{
    const cx = padL + groupW * (idx + 0.5);
    const bw = 46;
    const yInit = sy(r.initial_roughness);
    const yFin = sy(r.final_roughness);
    out.push(`<rect class="kmc-bar" data-idx="${{idx}}" x="${{(cx - bw - 6).toFixed(1)}}" y="${{yInit.toFixed(1)}}" width="${{bw}}" height="${{(padT + ph - yInit).toFixed(1)}}" rx="4" fill="#fbbf24" style="cursor:pointer"/>`);
    out.push(`<rect class="kmc-bar" data-idx="${{idx}}" x="${{(cx + 6).toFixed(1)}}" y="${{yFin.toFixed(1)}}" width="${{bw}}" height="${{(padT + ph - yFin).toFixed(1)}}" rx="4" fill="#34d399" style="cursor:pointer"/>`);
    out.push(`<text x="${{(cx - bw/2 - 6).toFixed(1)}}" y="${{(yInit - 6).toFixed(1)}}" fill="#fbbf24" font-size="10" text-anchor="middle">${{r.initial_roughness.toFixed(2)}}</text>`);
    out.push(`<text x="${{(cx + bw/2 + 6).toFixed(1)}}" y="${{(yFin - 6).toFixed(1)}}" fill="#34d399" font-size="10" text-anchor="middle">${{r.final_roughness.toFixed(2)}}</text>`);
    out.push(`<text x="${{cx.toFixed(1)}}" y="${{padT + ph + 18}}" fill="#e6edf3" font-size="11" font-weight="600" text-anchor="middle">${{r.temperature_K.toFixed(0)}} K (&minus;${{r.roughness_reduction_pct.toFixed(1)}}%)</text>`);
  }});

  out.push(`<rect x="${{padL + 10}}" y="${{padT + 4}}" width="10" height="10" rx="2" fill="#fbbf24"/>`);
  out.push(`<text x="${{padL + 26}}" y="${{padT + 13}}" fill="#e6edf3" font-size="10">Initial Roughness (t = 0)</text>`);
  out.push(`<rect x="${{padL + 170}}" y="${{padT + 4}}" width="10" height="10" rx="2" fill="#34d399"/>`);
  out.push(`<text x="${{padL + 186}}" y="${{padT + 13}}" fill="#e6edf3" font-size="10">Annealed (50k BKL hops)</text>`);
  svg.innerHTML = out.join("");

  svg.querySelectorAll(".kmc-bar").forEach(el => {{
    el.addEventListener("mouseenter", () => {{
      const r = runs[Number(el.dataset.idx)];
      info.innerHTML = `<strong>${{r.temperature_K.toFixed(0)}} K BKL KMC</strong> &bull; Roughness ${{r.initial_roughness.toFixed(3)}} &rarr; ${{r.final_roughness.toFixed(3)}} (&minus;${{r.roughness_reduction_pct.toFixed(1)}}%) &bull; t_KMC = ${{r.total_time_s.toExponential(2)}} s &bull; |&Delta;R|/R = ${{r.total_rate_rel_err.toExponential(2)}}`;
    }});
  }});
}})();

(function renderCINEB() {{
  const svg = document.getElementById("cineb-svg");
  const info = document.getElementById("cineb-info");
  const list = D4.cineb_barriers.electrolytes;
  const W = 540, H = 310, padL = 56, padR = 20, padT = 26, padB = 42;
  const pw = W - padL - padR, ph = H - padT - padB;
  const maxE = Math.max(...list.map(e => e.barrier_eV), 0.1) * 1.16;
  const colors = ["#fbbf24", "#34d399", "#38bdf8"];

  const sx = frac => padL + frac * pw;
  const sy = ev => padT + ph - (ev / maxE) * ph;

  let out = [];
  for (let i = 0; i <= 4; i++) {{
    const yv = (maxE * i) / 4;
    const y = sy(yv).toFixed(1);
    out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
    out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{yv.toFixed(2)}}</text>`);
  }}
  out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Normalized Reaction Coordinate (Li+ Hopping MEP)</text>`);
  out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Relative Energy V(r) - V(r0) (eV)</text>`);

  list.forEach((el, ei) => {{
    const col = colors[ei % colors.length];
    const es = el.mep_energies_eV;
    const M = es.length;
    const pts = es.map((ev, m) => `${{sx(m / (M - 1)).toFixed(1)}},${{sy(ev).toFixed(1)}}`).join(" ");
    out.push(`<polyline points="${{pts}}" fill="none" stroke="${{col}}" stroke-width="2.3"/>`);
    es.forEach((ev, m) => {{
      const isSad = (m === el.saddle_index);
      const r = isSad ? 5.6 : 3.2;
      out.push(`<circle class="neb-pt" data-ei="${{ei}}" data-m="${{m}}" cx="${{sx(m / (M - 1)).toFixed(1)}}" cy="${{sy(ev).toFixed(1)}}" r="${{r}}" fill="${{col}}" stroke="#0b1017" stroke-width="${{isSad ? 1.8 : 1.0}}" style="cursor:pointer"/>`);
    }});
    const lx = padL + 8 + ei * 155;
    out.push(`<rect x="${{lx}}" y="8" width="10" height="3" fill="${{col}}"/>`);
    out.push(`<text x="${{lx + 14}}" y="13" fill="#e6edf3" font-size="9.5">${{el.family}} (${{el.barrier_eV.toFixed(3)}} eV)</text>`);
  }});
  svg.innerHTML = out.join("");

  svg.querySelectorAll(".neb-pt").forEach(pt => {{
    pt.addEventListener("mouseenter", () => {{
      const el = list[Number(pt.dataset.ei)];
      const m = Number(pt.dataset.m);
      const ev = el.mep_energies_eV[m];
      const tag = (m === el.saddle_index) ? " [CLIMBING-IMAGE SADDLE]" : "";
      info.innerHTML = `<strong>${{el.composition}} (${{el.family}})</strong>${{tag}} &bull; Image ${{m}}/${{el.num_images - 1}} &bull; &Delta;V = ${{ev.toFixed(5)}} eV &bull; E_a = ${{el.barrier_eV.toFixed(5)}} eV &bull; ||grad V_sad||_inf = ${{el.saddle_grad_linf.toExponential(2)}}`;
    }});
  }});
}})();

(function renderGCMC() {{
  const svg = document.getElementById("gcmc-svg");
  const info = document.getElementById("gcmc-info");
  const gcmc = D4.gcmc_mof;
  const iso = gcmc.isotherm;
  const W = 540, H = 310, padL = 56, padR = 24, padT = 24, padB = 42;
  const pw = W - padL - padR, ph = H - padT - padB;
  const maxP = Math.max(...iso.map(p => p.pressure_bar), 20.0) * 1.05;
  const maxU = Math.max(...iso.map(p => p.uptake_mmol_g), 1.0) * 1.14;

  const sx = p => padL + (p / maxP) * pw;
  const sy = u => padT + ph - (u / maxU) * ph;

  let out = [];
  for (let i = 0; i <= 4; i++) {{
    const yv = (maxU * i) / 4;
    const y = sy(yv).toFixed(1);
    out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
    out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{yv.toFixed(1)}}</text>`);
  }}
  [0, 5, 10, 15, 20].forEach(pv => {{
    const x = sx(pv).toFixed(1);
    out.push(`<line x1="${{x}}" y1="${{padT}}" x2="${{x}}" y2="${{padT + ph}}" stroke="#1c2838" stroke-dasharray="3,3" stroke-width="1"/>`);
    out.push(`<text x="${{x}}" y="${{padT + ph + 14}}" fill="#8b9bb0" font-size="10" text-anchor="middle">${{pv}}</text>`);
  }});
  out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">CO2 Pressure P (bar) at 298 K</text>`);
  out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">CO2 Uptake (mmol/g)</text>`);

  const pts = iso.map(p => `${{sx(p.pressure_bar).toFixed(1)}},${{sy(p.uptake_mmol_g).toFixed(1)}}`).join(" ");
  out.push(`<polyline points="${{pts}}" fill="none" stroke="#a78bfa" stroke-width="2.6"/>`);
  iso.forEach((p, idx) => {{
    out.push(`<circle class="gcmc-pt" data-idx="${{idx}}" cx="${{sx(p.pressure_bar).toFixed(1)}}" cy="${{sy(p.uptake_mmol_g).toFixed(1)}}" r="5.5" fill="#34d399" stroke="#0b1017" stroke-width="1.6" style="cursor:pointer"/>`);
  }});
  out.push(`<text x="${{padL + 12}}" y="${{padT + 18}}" fill="#a78bfa" font-size="10.5" font-weight="600">Type-I Langmuir Isotherm &bull; AVX2+OMP ${{gcmc.speedup_x.toFixed(1)}}x &bull; |dU| = ${{gcmc.energy_abs_err_eV.toExponential(1)}} eV</text>`);
  svg.innerHTML = out.join("");

  svg.querySelectorAll(".gcmc-pt").forEach(el => {{
    el.addEventListener("mouseenter", () => {{
      const p = iso[Number(el.dataset.idx)];
      info.innerHTML = `<strong>P = ${{p.pressure_bar.toFixed(1)}} bar (298 K)</strong> &bull; Uptake = ${{p.uptake_mmol_g.toFixed(4)}} mmol/g &bull; &lt;N&gt; = ${{p.avg_loading_N.toFixed(2)}} CO2 &bull; Final N = ${{p.final_guests}} &bull; Final U = ${{p.final_energy_eV.toFixed(4)}} eV &bull; Oracle: PASS`;
    }});
  }});
}})();

(function renderElastic() {{
  const svg = document.getElementById("elastic-svg");
  const info = document.getElementById("elastic-info");
  const crystals = D3.elastic_tensors.crystals;
  const W = 540, H = 310, padL = 54, padR = 20, padT = 28, padB = 52;
  const pw = W - padL - padR, ph = H - padT - padB;
  const maxVal = Math.max(...crystals.map(c => Math.max(c.C11_GPa, c.K_VRH_GPa)), 10) * 1.12;
  const sy = v => padT + ph - (v / maxVal) * ph;

  let out = [];
  for (let i = 0; i <= 4; i++) {{
    const yv = (maxVal * i) / 4;
    const y = sy(yv).toFixed(1);
    out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
    out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{yv.toFixed(0)}}</text>`);
  }}
  out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Elastic Modulus (GPa)</text>`);

  const keys = [
    ["C11_GPa", "C11", "#38bdf8"],
    ["C12_GPa", "C12", "#a78bfa"],
    ["C44_GPa", "C44", "#fbbf24"],
    ["K_VRH_GPa", "K_VRH", "#34d399"],
    ["G_VRH_GPa", "G_VRH", "#f472b6"]
  ];
  keys.forEach((k, i) => {{
    const lx = padL + 10 + i * 86;
    out.push(`<rect x="${{lx}}" y="8" width="10" height="8" fill="${{k[2]}}" rx="2"/>`);
    out.push(`<text x="${{lx + 14}}" y="16" fill="#e6edf3" font-size="10">${{k[1]}}</text>`);
  }});

  const groupW = pw / crystals.length;
  const barW = 18;
  crystals.forEach((c, ci) => {{
    const gx = padL + ci * groupW + (groupW - keys.length * (barW + 3)) / 2;
    keys.forEach((k, ki) => {{
      const val = c[k[0]];
      const bx = gx + ki * (barW + 3);
      const by = sy(val);
      const bh = Math.max(2, padT + ph - by);
      out.push(`<rect class="el-bar" data-ci="${{ci}}" x="${{bx.toFixed(1)}}" y="${{by.toFixed(1)}}" width="${{barW}}" height="${{bh.toFixed(1)}}" fill="${{k[2]}}" rx="2" style="cursor:pointer"/>`);
    }});
    const cx = padL + ci * groupW + groupW / 2;
    out.push(`<text x="${{cx.toFixed(1)}}" y="${{padT + ph + 16}}" fill="#e6edf3" font-size="10" text-anchor="middle">${{c.name.replace(" (v4 MLIP)", "")}}</text>`);
    out.push(`<text x="${{cx.toFixed(1)}}" y="${{padT + ph + 30}}" fill="#8b9bb0" font-size="9" text-anchor="middle">Cauchy: ${{c.cauchy_pressure_GPa >= 0 ? "+" : ""}}${{c.cauchy_pressure_GPa.toFixed(1)}} GPa</text>`);
  }});
  svg.innerHTML = out.join("");

  svg.querySelectorAll(".el-bar").forEach(el => {{
    el.addEventListener("mouseenter", () => {{
      const c = crystals[Number(el.dataset.ci)];
      info.innerHTML = `<strong>${{c.name}}</strong> (${{c.lattice}}, a0=${{c.a0_A.toFixed(3)}} &Aring;) &bull; C11=${{c.C11_GPa.toFixed(2)}}, C12=${{c.C12_GPa.toFixed(2)}}, C44=${{c.C44_GPa.toFixed(2)}} GPa &bull; K_VRH=${{c.K_VRH_GPa.toFixed(2)}}, G_VRH=${{c.G_VRH_GPa.toFixed(2)}} GPa &bull; &nu;=${{c.poisson_ratio.toFixed(3)}} &bull; Cauchy=${{c.cauchy_pressure_GPa.toFixed(2)}} GPa`;
    }});
  }});
}})();

(function renderRetro() {{
  const svg = document.getElementById("retro-svg");
  const info = document.getElementById("retro-info");
  const tabs = document.querySelectorAll("#retro-tabs .tab-btn");

  function draw(tidx) {{
    const t = D3.retrosynthesis.targets[tidx];
    const front = t.pareto_frontier;
    const bfs = t.greedy_bfs;
    const W = 540, H = 275, padL = 56, padR = 24, padT = 22, padB = 42;
    const pw = W - padL - padR, ph = H - padT - padB;

    const allC = [...front.map(p => p.cost_usd), bfs.cost_usd];
    const minC = Math.max(0, Math.min(...allC) * 0.85);
    const maxC = Math.max(...allC) * 1.08;
    const minY = Math.max(0, Math.min(...front.map(p => p.yield), bfs.yield) * 0.85);
    const maxY = Math.min(1.0, Math.max(...front.map(p => p.yield), bfs.yield) * 1.06);

    const sx = c => padL + ((c - minC) / (maxC - minC)) * pw;
    const sy = y => padT + ph - ((y - minY) / (maxY - minY)) * ph;

    let out = [];
    for (let i = 0; i <= 4; i++) {{
      const yv = minY + (maxY - minY) * (i / 4);
      const y = sy(yv).toFixed(1);
      out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
      out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{(yv * 100).toFixed(0)}}%</text>`);
    }}
    out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
    out.push(`<text x="${{padL + pw / 2}}" y="${{H - 8}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Total Synthesis Cost (USD, lower is better)</text>`);
    out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Cumulative Yield (%)</text>`);

    // Highlight dominance region relative to Greedy BFS
    const bx = sx(bfs.cost_usd), by = sy(bfs.yield);
    out.push(`<rect x="${{padL}}" y="${{padT}}" width="${{Math.max(0, bx - padL).toFixed(1)}}" height="${{Math.max(0, by - padT).toFixed(1)}}" fill="#34d399" opacity="0.06"/>`);

    const fPts = front.map(p => `${{sx(p.cost_usd).toFixed(1)}},${{sy(p.yield).toFixed(1)}}`).join(" ");
    out.push(`<polyline points="${{fPts}}" fill="none" stroke="#34d399" stroke-width="2.2"/>`);

    const stride = Math.max(1, Math.floor(front.length / 45));
    front.forEach((p, idx) => {{
      if (idx % stride !== 0 && idx !== front.length - 1) return;
      out.push(`<circle class="retro-pt" data-idx="${{idx}}" cx="${{sx(p.cost_usd).toFixed(1)}}" cy="${{sy(p.yield).toFixed(1)}}" r="3.8" fill="#34d399" stroke="#0b1017" stroke-width="1.1" style="cursor:pointer"/>`);
    }});

    out.push(`<circle id="retro-bfs" cx="${{bx.toFixed(1)}}" cy="${{by.toFixed(1)}}" r="6" fill="#fbbf24" stroke="#0b1017" stroke-width="1.5" style="cursor:pointer"/>`);
    out.push(`<text x="${{(bx - 8).toFixed(1)}}" y="${{(by + 16).toFixed(1)}}" fill="#fbbf24" font-size="10" text-anchor="end">Greedy BFS (${{(bfs.yield*100).toFixed(1)}}%, $${{bfs.cost_usd.toFixed(0)}})</text>`);
    svg.innerHTML = out.join("");

    info.innerHTML = `<strong>${{t.name}}</strong> &bull; ${{front.length}} Oracle-verified Pareto routes &bull; Best Yield: ${{(t.best_yield.yield*100).toFixed(1)}}% ($${{t.best_yield.cost_usd.toFixed(2)}}) &bull; Min Cost: $${{t.best_cost.cost_usd.toFixed(2)}} (${{(t.best_cost.yield*100).toFixed(1)}}%) vs Greedy BFS ${{(bfs.yield*100).toFixed(1)}}% ($${{bfs.cost_usd.toFixed(2)}})`;

    svg.querySelectorAll(".retro-pt").forEach(el => {{
      el.addEventListener("mouseenter", () => {{
        const p = front[Number(el.dataset.idx)];
        info.innerHTML = `<strong>A* Pareto Route (${{t.name}})</strong> &bull; Cumulative Yield = ${{(p.yield*100).toFixed(2)}}% &bull; Total Cost = $${{p.cost_usd.toFixed(2)}} &bull; Steps = ${{p.steps}} &bull; Oracle: PASS`;
      }});
    }});
    document.getElementById("retro-bfs").addEventListener("mouseenter", () => {{
      info.innerHTML = `<strong>Naive Greedy BFS (${{t.name}})</strong> &bull; Cumulative Yield = ${{(bfs.yield*100).toFixed(2)}}% &bull; Total Cost = $${{bfs.cost_usd.toFixed(2)}} &bull; Steps = ${{bfs.steps}} (strictly dominated by A* Pareto frontier)`;
    }});
  }}

  tabs.forEach(btn => {{
    btn.addEventListener("click", () => {{
      tabs.forEach(b => b.classList.remove("active"));
      btn.classList.add("active");
      draw(Number(btn.dataset.tidx));
    }});
  }});
  draw(0);
}})();

(function renderArrhenius() {{
  const svg = document.getElementById("arr-svg");
  const info = document.getElementById("arr-info");
  const arr = D2.nvt_arrhenius;
  const pts = arr.temperatures.map(t => ({{
    ...t,
    invT: 1000.0 / t.T_target_K,
    lnD: Math.log(t.D_cm2_s)
  }}));
  const W = 540, H = 310, padL = 62, padR = 24, padT = 24, padB = 44;
  const pw = W - padL - padR, ph = H - padT - padB;

  const minX = 1.4, maxX = 3.6;
  const minY = Math.min(...pts.map(p => p.lnD)) - 0.35;
  const maxY = Math.max(...pts.map(p => p.lnD)) + 0.35;
  const sx = x => padL + ((x - minX) / (maxX - minX)) * pw;
  const sy = y => padT + ph - ((y - minY) / (maxY - minY)) * ph;

  let out = [];
  for (let i = 0; i <= 4; i++) {{
    const yv = minY + (maxY - minY) * (i / 4);
    const y = sy(yv).toFixed(1);
    out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
    out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{yv.toFixed(2)}}</text>`);
  }}
  [1.67, 2.22, 3.33].forEach((xv, i) => {{
    const x = sx(xv).toFixed(1);
    const lbl = ["600K", "450K", "300K"][i];
    out.push(`<line x1="${{x}}" y1="${{padT}}" x2="${{x}}" y2="${{padT + ph}}" stroke="#1c2838" stroke-dasharray="3,3" stroke-width="1"/>`);
    out.push(`<text x="${{x}}" y="${{padT + ph + 14}}" fill="#8b9bb0" font-size="10" text-anchor="middle">${{xv.toFixed(2)}} (${{lbl}})</text>`);
  }});
  out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<text x="${{padL + pw / 2}}" y="${{H - 8}}" fill="#8b9bb0" font-size="11" text-anchor="middle">1000 / T (K^-1)</text>`);
  out.push(`<text x="16" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 16 ${{padT + ph / 2}})">ln(D_Li [cm^2/s])</text>`);

  const kB = 8.617333262e-5;
  const fitY = invT => Math.log(arr.D0_cm2_s) - arr.Ea_eV * (invT / (1000.0 * kB));
  out.push(`<line x1="${{sx(1.55).toFixed(1)}}" y1="${{sy(fitY(1.55)).toFixed(1)}}" x2="${{sx(3.45).toFixed(1)}}" y2="${{sy(fitY(3.45)).toFixed(1)}}" stroke="#a78bfa" stroke-width="2.4" stroke-dasharray="6,3"/>`);

  pts.forEach((p, idx) => {{
    out.push(`<circle class="arr-pt" data-idx="${{idx}}" cx="${{sx(p.invT).toFixed(1)}}" cy="${{sy(p.lnD).toFixed(1)}}" r="6" fill="#34d399" stroke="#0b1017" stroke-width="1.8" style="cursor:pointer"/>`);
  }});
  out.push(`<text x="${{padL + 12}}" y="${{padT + 18}}" fill="#a78bfa" font-size="11" font-weight="600">OLS Fit: E_a = ${{arr.Ea_eV.toFixed(4)}} eV, R^2 = ${{arr.r2.toFixed(4)}}</text>`);
  svg.innerHTML = out.join("");

  svg.querySelectorAll(".arr-pt").forEach(el => {{
    el.addEventListener("mouseenter", () => {{
      const p = pts[Number(el.dataset.idx)];
      info.innerHTML = `<strong>T_target = ${{p.T_target_K.toFixed(0)}} K</strong> &bull; T_avg = ${{p.T_avg_K.toFixed(1)}} K (&plusmn;${{p.T_std_K.toFixed(1)}} K, err ${{(p.temp_rel_err*100).toFixed(2)}}%) &bull; D_Li = ${{p.D_cm2_s.toExponential(3)}} cm&sup2;/s &bull; &sigma; = ${{p.sigma_mS_cm.toFixed(1)}} mS/cm`;
    }});
  }});
}})();

(function renderDockPareto() {{
  const svg = document.getElementById("dock-svg");
  const info = document.getElementById("dock-info");
  const dock = D2.docking_admet;
  const cloud = dock.sampled_cloud;
  const front = dock.pareto_frontier;

  const W = 540, H = 310, padL = 56, padR = 20, padT = 22, padB = 42;
  const pw = W - padL - padR, ph = H - padT - padB;

  const allG = [...cloud.map(p => p.delta_G_kcal), ...front.map(p => p.delta_G_kcal)];
  const minG = Math.min(...allG, -10) - 4;
  const maxG = Math.min(5.0, Math.max(...allG, -5) + 4);
  const sx = g => padL + ((g - minG) / (maxG - minG)) * pw;
  const sy = q => padT + ph - (q * ph);

  let out = [];
  for (let q = 0.0; q <= 1.01; q += 0.25) {{
    const y = sy(q).toFixed(1);
    out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
    out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{q.toFixed(2)}}</text>`);
  }}
  out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Binding Affinity Delta G (kcal/mol, more negative = tighter)</text>`);
  out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Drug-Likeness (QED)</text>`);

  cloud.forEach(p => {{
    if (p.delta_G_kcal > maxG || p.delta_G_kcal < minG) return;
    out.push(`<circle cx="${{sx(p.delta_G_kcal).toFixed(1)}}" cy="${{sy(p.qed).toFixed(1)}}" r="2.2" fill="${{p.feasible ? "#38bdf8" : "#f87171"}}" opacity="${{p.feasible ? 0.35 : 0.25}}"/>`);
  }});

  const fPts = front.map(p => `${{sx(p.delta_G_kcal).toFixed(1)}},${{sy(p.qed).toFixed(1)}}`).join(" ");
  out.push(`<polyline points="${{fPts}}" fill="none" stroke="#34d399" stroke-width="2.2"/>`);
  front.forEach((p, idx) => {{
    out.push(`<circle class="dock-pt" data-idx="${{idx}}" cx="${{sx(p.delta_G_kcal).toFixed(1)}}" cy="${{sy(p.qed).toFixed(1)}}" r="4.5" fill="#34d399" stroke="#0b1017" stroke-width="1.3" style="cursor:pointer"/>`);
  }});
  svg.innerHTML = out.join("");

  svg.querySelectorAll(".dock-pt").forEach(el => {{
    const show = () => {{
      const p = front[Number(el.dataset.idx)];
      info.innerHTML = `<strong>Hit #${{p.id}} (${{p.scaffold}})</strong> &bull; &Delta;G = ${{p.delta_G_kcal.toFixed(2)}} kcal/mol &bull; QED = ${{p.qed.toFixed(3)}} &bull; MW=${{p.MW.toFixed(1)}}, LogP=${{p.LogP.toFixed(2)}}, HBD=${{p.HBD}}, HBA=${{p.HBA}}, TPSA=${{p.TPSA.toFixed(1)}} &bull; Clashes=${{p.clashes}}`;
    }};
    el.addEventListener("mouseenter", show);
    el.addEventListener("click", show);
  }});
}})();

(function renderMSD() {{
  const svg = document.getElementById("msd-svg");
  const info = document.getElementById("msd-info");
  const base = D1.battery_optimization.baseline;
  const best = D1.battery_optimization.best_conductivity;
  const W = 540, H = 310, padL = 56, padR = 20, padT = 22, padB = 42;
  const pw = W - padL - padR, ph = H - padT - padB;

  const maxT = Math.max(...base.msd_time_ps, ...best.msd_time_ps, 0.1);
  const maxM = Math.max(...base.msd_A2, ...best.msd_A2, 1.0) * 1.1;
  const sx = t => padL + (t / maxT) * pw;
  const sy = m => padT + ph - (m / maxM) * ph;

  let out = [];
  for (let i = 0; i <= 4; i++) {{
    const yv = (maxM * i) / 4;
    const y = sy(yv).toFixed(1);
    out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
    out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{yv.toFixed(1)}}</text>`);
  }}
  out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">MD Time (ps)</text>`);
  out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Li+ MSD (A^2)</text>`);

  function addSeries(series, color, key) {{
    const pts = series.msd_time_ps.map((t, i) => `${{sx(t).toFixed(1)}},${{sy(series.msd_A2[i]).toFixed(1)}}`).join(" ");
    out.push(`<polyline points="${{pts}}" fill="none" stroke="${{color}}" stroke-width="2.4"/>`);
    series.msd_time_ps.forEach((t, i) => {{
      const m = series.msd_A2[i];
      out.push(`<circle class="msd-pt" data-series="${{key}}" data-idx="${{i}}" cx="${{sx(t).toFixed(1)}}" cy="${{sy(m).toFixed(1)}}" r="3.6" fill="${{color}}" stroke="#0b1017" stroke-width="1" style="cursor:pointer"/>`);
    }});
  }}
  addSeries(base, "#fbbf24", "base");
  addSeries(best, "#34d399", "best");

  out.push(`<rect x="${{padL + 10}}" y="${{padT + 6}}" width="10" height="3" fill="#34d399"/>`);
  out.push(`<text x="${{padL + 26}}" y="${{padT + 11}}" fill="#e6edf3" font-size="10">Evolved (${{best.sigma_mS_cm.toFixed(2)}} mS/cm)</text>`);
  out.push(`<rect x="${{padL + 10}}" y="${{padT + 22}}" width="10" height="3" fill="#fbbf24"/>`);
  out.push(`<text x="${{padL + 26}}" y="${{padT + 27}}" fill="#e6edf3" font-size="10">Baseline (${{base.sigma_mS_cm.toFixed(2)}} mS/cm)</text>`);
  svg.innerHTML = out.join("");

  svg.querySelectorAll(".msd-pt").forEach(el => {{
    el.addEventListener("mouseenter", () => {{
      const s = el.dataset.series === "best" ? best : base;
      const lbl = el.dataset.series === "best" ? "Evolved Superionic" : "Baseline Garnet";
      const i = Number(el.dataset.idx);
      info.innerHTML = `<strong>${{lbl}}</strong> &bull; t = ${{s.msd_time_ps[i].toFixed(3)}} ps &bull; MSD = ${{s.msd_A2[i].toFixed(3)}} &Aring;&sup2; &bull; &sigma;(300K) = ${{s.sigma_mS_cm.toFixed(2)}} mS/cm`;
    }});
  }});
}})();

(function renderPareto() {{
  const svg = document.getElementById("pareto-svg");
  const info = document.getElementById("pareto-info");
  const batt = D1.battery_optimization;
  const cloud = batt.sampled_cloud;
  const front = batt.pareto_frontier;
  const base = batt.baseline;

  const W = 540, H = 310, padL = 56, padR = 20, padT = 22, padB = 42;
  const pw = W - padL - padR, ph = H - padT - padB;

  const maxSig = Math.max(...cloud.map(p => p.sigma_mS_cm), 1.0) * 1.08;
  const minV = 3.6, maxV = 5.65;
  const sx = s => padL + (s / maxSig) * pw;
  const sy = v => padT + ph - ((v - minV) / (maxV - minV)) * ph;

  let out = [];
  for (let v = 3.8; v <= 5.61; v += 0.4) {{
    const y = sy(v).toFixed(1);
    out.push(`<line x1="${{padL}}" y1="${{y}}" x2="${{W - padR}}" y2="${{y}}" stroke="#1c2838" stroke-width="1"/>`);
    out.push(`<text x="${{padL - 8}}" y="${{(Number(y) + 4).toFixed(1)}}" fill="#8b9bb0" font-size="10" text-anchor="end">${{v.toFixed(1)}}V</text>`);
  }}
  const yFloor = sy(4.3).toFixed(1);
  out.push(`<line x1="${{padL}}" y1="${{yFloor}}" x2="${{W - padR}}" y2="${{yFloor}}" stroke="#f87171" stroke-dasharray="4,3" stroke-width="1.3"/>`);
  out.push(`<text x="${{W - padR - 4}}" y="${{(Number(yFloor) - 5).toFixed(1)}}" fill="#f87171" font-size="10" text-anchor="end">4.3 V Stability Floor</text>`);
  out.push(`<line x1="${{padL}}" y1="${{padT + ph}}" x2="${{W - padR}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<line x1="${{padL}}" y1="${{padT}}" x2="${{padL}}" y2="${{padT + ph}}" stroke="#334155" stroke-width="1.2"/>`);
  out.push(`<text x="${{padL + pw / 2}}" y="${{H - 10}}" fill="#8b9bb0" font-size="11" text-anchor="middle">Ionic Conductivity sigma (mS/cm at 300 K)</text>`);
  out.push(`<text x="15" y="${{padT + ph / 2}}" fill="#8b9bb0" font-size="11" text-anchor="middle" transform="rotate(-90 15 ${{padT + ph / 2}})">Voltage Window (V)</text>`);

  cloud.forEach(p => {{
    if (p.voltage_window_V < minV) return;
    out.push(`<circle cx="${{sx(p.sigma_mS_cm).toFixed(1)}}" cy="${{sy(p.voltage_window_V).toFixed(1)}}" r="2.3" fill="${{p.feasible ? "#38bdf8" : "#f87171"}}" opacity="${{p.feasible ? 0.35 : 0.25}}"/>`);
  }});

  const fPts = front.map(p => `${{sx(p.sigma_mS_cm).toFixed(1)}},${{sy(p.voltage_window_V).toFixed(1)}}`).join(" ");
  out.push(`<polyline points="${{fPts}}" fill="none" stroke="#34d399" stroke-width="2.2"/>`);
  out.push(`<circle id="pareto-base" cx="${{sx(base.sigma_mS_cm).toFixed(1)}}" cy="${{sy(base.voltage_window_V).toFixed(1)}}" r="5.5" fill="#fbbf24" stroke="#0b1017" stroke-width="1.5" style="cursor:pointer"/>`);
  front.forEach((p, idx) => {{
    out.push(`<circle class="pareto-pt" data-idx="${{idx}}" cx="${{sx(p.sigma_mS_cm).toFixed(1)}}" cy="${{sy(p.voltage_window_V).toFixed(1)}}" r="4.5" fill="#34d399" stroke="#0b1017" stroke-width="1.3" style="cursor:pointer"/>`);
  }});
  svg.innerHTML = out.join("");

  svg.querySelectorAll(".pareto-pt").forEach(el => {{
    const show = () => {{
      const p = front[Number(el.dataset.idx)];
      info.innerHTML = `<strong>Pareto (${{p.family}})</strong> &bull; &sigma; = ${{p.sigma_mS_cm.toFixed(2)}} mS/cm &bull; V = ${{p.voltage_window_V.toFixed(2)}} V &bull; G = ${{p.shear_modulus_GPa.toFixed(1)}} GPa &bull; a = ${{p.a_lattice_A.toFixed(2)}} &Aring;, &kappa; = ${{p.kappa_invA.toFixed(2)}}, x_vac = ${{p.x_vac.toFixed(2)}}`;
    }};
    el.addEventListener("mouseenter", show);
    el.addEventListener("click", show);
  }});
  document.getElementById("pareto-base").addEventListener("mouseenter", () => {{
    info.innerHTML = `<strong>Baseline Garnet</strong> &bull; &sigma; = ${{base.sigma_mS_cm.toFixed(2)}} mS/cm &bull; V = ${{base.voltage_window_V.toFixed(2)}} V &bull; G = ${{base.shear_modulus_GPa.toFixed(1)}} GPa`;
  }});
}})();
</script>
</body>
</html>
"""

    if re.search(r"https?://", html):
        print("ERROR: External URL detected in generated HTML!", file=sys.stderr)
        return 1

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(html, encoding="utf-8")
    print(f"Generated Zero-CDN v10.0.0 dashboard: {OUT_PATH} ({len(html):,} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
