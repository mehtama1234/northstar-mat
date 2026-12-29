#!/usr/bin/env python3
"""Generate Zero-CDN interactive SVG dashboard (site/index.html) from v1 + v2 silicon results."""

import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
V1_PATH = ROOT / "results" / "mat_v1_results.json"
V2_PATH = ROOT / "results" / "mat_v2_results.json"
OUT_PATH = ROOT / "site" / "index.html"


def main() -> int:
    for p in (V1_PATH, V2_PATH):
        if not p.exists():
            print(f"ERROR: {p} not found. Run bench_mat and bench_mat_v2 first.", file=sys.stderr)
            return 1

    d1 = json.loads(V1_PATH.read_text(encoding="utf-8"))
    d2 = json.loads(V2_PATH.read_text(encoding="utf-8"))

    for tag, d in (("v1", d1), ("v2", d2)):
        if not d.get("measured_on_silicon", False) or d.get("gpu_measured", True):
            print(f"ERROR: {tag} silicon/GPU provenance flags invalid.", file=sys.stderr)
            return 1
        if not d.get("all_gates_verified", False):
            print(f"ERROR: {tag} all_gates_verified is false.", file=sys.stderr)
            return 1

    md_rows = d1["md_benchmarks"]
    peak_md = md_rows[-1]
    batt = d1["battery_optimization"]
    base = batt["baseline"]
    best_sig = batt["best_conductivity"]
    best_v = batt["best_voltage"]

    mlip_rows = d2["mlip_benchmarks"]
    peak_mlip = mlip_rows[-1]
    arr = d2["nvt_arrhenius"]
    dock = d2["docking_admet"]

    embedded_json = json.dumps({"v1": d1, "v2": d2})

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
<title>NorthStar-Mat v2.0.0 — MLIP, NVT Arrhenius &amp; Drug-Discovery Dashboard</title>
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
      <h1>NorthStar-Mat v2.0.0</h1>
      <div class="sub">Hardware-Verified Many-Body EAM/MLIP, Langevin NVT Arrhenius Diffusion, Solid-State Battery &amp; De Novo Ligand-Pocket Docking (x86_64 AVX2+FMA, {d2['hardware']['omp_threads']}-Core OpenMP, Zero-CDN)</div>
    </div>
    <span class="pill">V1 + V2 ORACLES VERIFIED &bull; MEASURED ON SILICON (CPU)</span>
  </header>

  <div class="section-title">v2.0.0 — Many-Body EAM/MLIP, NVT Arrhenius &amp; De Novo Drug Discovery</div>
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
    <h2>v4 Many-Body EAM / Behler-Parrinello MLIP Silicon Benchmark</h2>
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
    NorthStar-Mat v2.0.0 &bull; Self-contained offline build &bull; Zero external CDN requests &bull; Best High-Voltage Electrolyte: V={best_v['voltage_window_V']:.2f} V, &sigma;={best_v['sigma_mS_cm']:.2f} mS/cm
  </footer>
</div>

<script>
const ALL = {embedded_json};
const D1 = ALL.v1;
const D2 = ALL.v2;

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

  // OLS fit line: lnD(x) = ln(D0) - Ea / (kB * (1000/x))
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
    print(f"Generated Zero-CDN v2.0.0 dashboard: {OUT_PATH} ({len(html):,} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
