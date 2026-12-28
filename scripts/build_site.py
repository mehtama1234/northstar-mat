#!/usr/bin/env python3
"""Generate Zero-CDN interactive SVG dashboard (site/index.html) from results/mat_v1_results.json."""

import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS_PATH = ROOT / "results" / "mat_v1_results.json"
OUT_PATH = ROOT / "site" / "index.html"


def main() -> int:
    if not RESULTS_PATH.exists():
        print(f"ERROR: {RESULTS_PATH} not found. Run bench_mat first.", file=sys.stderr)
        return 1

    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))
    if not data.get("measured_on_silicon", False) or data.get("gpu_measured", True):
        print("ERROR: Silicon/GPU provenance flags invalid.", file=sys.stderr)
        return 1
    if not data.get("all_gates_verified", False):
        print("ERROR: all_gates_verified is false.", file=sys.stderr)
        return 1

    md_rows = data["md_benchmarks"]
    peak_md = md_rows[-1]
    batt = data["battery_optimization"]
    base = batt["baseline"]
    best_sig = batt["best_conductivity"]
    best_v = batt["best_voltage"]

    embedded_json = json.dumps(data)

    md_table_rows = []
    for r in md_rows:
        md_table_rows.append(
            f"<tr>"
            f"<td>{r['N']:,}</td>"
            f"<td>{r['box_L_A']:.2f} &Aring;</td>"
            f"<td>{r['v0_force_ms']:.3f} ms</td>"
            f"<td>{r['v1_force_ms']:.3f} ms</td>"
            f"<td>{r['v2_force_ms']:.3f} ms</td>"
            f"<td>{r['v2_nve_ms_per_step']:.3f} ms</td>"
            f"<td class='accent'>{r['speedup_nve_v2_vs_v0']:.1f}x</td>"
            f"<td>{r['v2_force_linf_err']:.2e}</td>"
            f"<td>{r['nve_rel_energy_drift']:.2e}</td>"
            f"<td><span class='badge pass'>PASS</span></td>"
            f"</tr>"
        )

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>NorthStar-Mat v1.0.0 — Atomistic MD &amp; Solid-State Battery Electrolyte Dashboard</title>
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
  .wrap {{ max-width: 1180px; margin: 0 auto; }}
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
  .kpis {{
    display: grid; grid-template-columns: repeat(auto-fit, minmax(220px, 1fr));
    gap: 14px; margin-bottom: 24px;
  }}
  .kpi {{
    background: var(--panel); border: 1px solid var(--border); border-radius: 10px; padding: 16px;
  }}
  .kpi-label {{ color: var(--muted); font-size: 0.8rem; text-transform: uppercase; letter-spacing: 0.04em; }}
  .kpi-val {{ font-size: 1.6rem; font-weight: 700; margin-top: 4px; color: var(--accent); }}
  .kpi-val.green {{ color: var(--green); }}
  .kpi-sub {{ color: var(--muted); font-size: 0.82rem; margin-top: 4px; }}
  .grid-2 {{
    display: grid; grid-template-columns: repeat(auto-fit, minmax(460px, 1fr));
    gap: 18px; margin-bottom: 24px;
  }}
  .card {{
    background: var(--panel); border: 1px solid var(--border); border-radius: 10px; padding: 18px;
  }}
  .card h2 {{ margin: 0 0 6px; font-size: 1.08rem; }}
  .card p.desc {{ margin: 0 0 12px; color: var(--muted); font-size: 0.85rem; }}
  svg {{ width: 100%; height: auto; display: block; background: #0d141e; border-radius: 8px; border: 1px solid #1c2838; }}
  .inspector {{
    margin-top: 10px; padding: 10px 12px; background: #0d141e; border: 1px solid #1c2838;
    border-radius: 8px; font-size: 0.84rem; color: var(--text); min-height: 44px;
  }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.86rem; }}
  th, td {{ padding: 9px 10px; border-bottom: 1px solid var(--border); text-align: right; }}
  th:first-child, td:first-child {{ text-align: left; }}
  th {{ color: var(--muted); font-weight: 600; font-size: 0.78rem; text-transform: uppercase; }}
  td.accent {{ color: var(--accent); font-weight: 700; }}
  .badge.pass {{
    background: #0f2922; color: var(--green); border: 1px solid #1e5243;
    padding: 2px 8px; border-radius: 6px; font-size: 0.75rem; font-weight: 700;
  }}
  footer {{ margin-top: 28px; color: var(--muted); font-size: 0.8rem; text-align: center; }}
</style>
</head>
<body>
<div class="wrap">
  <header>
    <div>
      <h1>NorthStar-Mat v1.0.0</h1>
      <div class="sub">Hardware-Verified Atomistic Molecular Dynamics &amp; Solid-State Li-Ion Electrolyte Optimizer (x86_64 AVX2+FMA, {data['hardware']['omp_threads']}-Core OpenMP, Zero-CDN)</div>
    </div>
    <span class="pill">ORACLE VERIFIED &bull; MEASURED ON SILICON (CPU)</span>
  </header>

  <section class="kpis">
    <div class="kpi">
      <div class="kpi-label">Peak MD Speedup (N={peak_md['N']:,})</div>
      <div class="kpi-val">{peak_md['speedup_nve_v2_vs_v0']:.1f}x</div>
      <div class="kpi-sub">v0 {peak_md['v0_force_ms']:.1f} ms &rarr; v2 NVE {peak_md['v2_nve_ms_per_step']:.2f} ms/step</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Oracle Force Agreement</div>
      <div class="kpi-val green">{peak_md['v2_force_linf_err']:.2e}</div>
      <div class="kpi-sub">||F_v2 &minus; F_oracle||_inf &lt; 1e-11 (FP64 exact)</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Electrolyte Conductivity Gain</div>
      <div class="kpi-val green">{batt['conductivity_gain_x']:.2f}x</div>
      <div class="kpi-sub">{base['sigma_mS_cm']:.2f} &rarr; {best_sig['sigma_mS_cm']:.2f} mS/cm (300 K)</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Verified Pareto Frontier</div>
      <div class="kpi-val">{len(batt['pareto_frontier'])} pts</div>
      <div class="kpi-sub">All satisfy V &ge; 4.3 V &amp; G &ge; 6.8 GPa (Monroe-Newman)</div>
    </div>
  </section>

  <section class="grid-2">
    <div class="card">
      <h2>3D MD Mean-Squared Displacement MSD(t) at 800 K</h2>
      <p class="desc">Unwrapped Li+ trajectory MSD(t) comparing Baseline Garnet vs Evolved Superionic Electrolyte. Hover data points to inspect.</p>
      <svg id="msd-svg" viewBox="0 0 540 310" role="img" aria-label="MSD curve"></svg>
      <div class="inspector" id="msd-info">Hover over any point on the MSD curves to inspect time (ps) and mean-squared displacement (&Aring;&sup2;).</div>
    </div>
    <div class="card">
      <h2>Solid-State Electrolyte Pareto Frontier (&sigma; vs V_window)</h2>
      <p class="desc">NSGA-style evolutionary search ({batt['total_evaluations']} MD evaluations). Green points are Oracle-verified Pareto optimal (G &ge; 6.8 GPa, V &ge; 4.3 V).</p>
      <svg id="pareto-svg" viewBox="0 0 540 310" role="img" aria-label="Pareto frontier"></svg>
      <div class="inspector" id="pareto-info">Hover or click any Pareto point to inspect lattice spacing a, screening &kappa;, vacancy x_vac, stiffness k_lat, and shear modulus G.</div>
    </div>
  </section>

  <section class="card">
    <h2>Silicon Molecular Dynamics Benchmark &amp; Oracle Verification</h2>
    <p class="desc">Shifted-Force Lennard-Jones 12-6 + Screened Yukawa Coulomb in 3D Minimum-Image PBC (200-step Velocity-Verlet NVE, dt = 0.25 fs).</p>
    <div style="overflow-x:auto;">
      <table>
        <thead>
          <tr>
            <th>Atoms (N)</th>
            <th>Box L</th>
            <th>v0 Scalar O(N&sup2;)</th>
            <th>v1 Cell-List</th>
            <th>v2 Single Force</th>
            <th>v2 NVE / Step</th>
            <th>Speedup (v2/v0)</th>
            <th>||dF||_inf</th>
            <th>NVE |dE/E|</th>
            <th>Oracle</th>
          </tr>
        </thead>
        <tbody>
          {''.join(md_table_rows)}
        </tbody>
      </table>
    </div>
  </section>

  <footer>
    NorthStar-Mat v1.0.0 &bull; Self-contained offline build &bull; Zero external CDN requests &bull; Best High-Voltage Candidate: V={best_v['voltage_window_V']:.2f} V, &sigma;={best_v['sigma_mS_cm']:.2f} mS/cm, G={best_v['shear_modulus_GPa']:.1f} GPa
  </footer>
</div>

<script>
const DATA = {embedded_json};

(function renderMSD() {{
  const svg = document.getElementById("msd-svg");
  const info = document.getElementById("msd-info");
  const base = DATA.battery_optimization.baseline;
  const best = DATA.battery_optimization.best_conductivity;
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
  const batt = DATA.battery_optimization;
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
    out.push(`<circle class="pareto-pt" data-idx="${{idx}}" cx="${{sx(p.sigma_mS_cm).toFixed(1)}}" cy="${{sy(p.voltage_window_V).toFixed(1)}}" r="4.5" fill="#34d399" stroke="#0b1017" stroke-width="1.2" style="cursor:pointer"/>`);
  }});
  svg.innerHTML = out.join("");

  const bMark = document.getElementById("pareto-base");
  if (bMark) {{
    bMark.addEventListener("mouseenter", () => {{
      info.innerHTML = `<strong>Baseline Garnet</strong> &bull; &sigma; = ${{base.sigma_mS_cm.toFixed(3)}} mS/cm &bull; V = ${{base.voltage_window_V.toFixed(3)}} V &bull; G = ${{base.shear_modulus_GPa.toFixed(2)}} GPa`;
    }});
  }}
  svg.querySelectorAll(".pareto-pt").forEach(el => {{
    const show = () => {{
      const idx = Number(el.dataset.idx);
      const p = front[idx];
      info.innerHTML = `<strong>Pareto #${{idx + 1}} (${{p.family}})</strong> &bull; &sigma; = ${{p.sigma_mS_cm.toFixed(3)}} mS/cm &bull; V = ${{p.voltage_window_V.toFixed(3)}} V &bull; G = ${{p.shear_modulus_GPa.toFixed(2)}} GPa &bull; a = ${{p.a_lattice_A.toFixed(2)}} &Aring;, &kappa; = ${{p.kappa_invA.toFixed(2)}}, x_vac = ${{p.x_vac.toFixed(2)}}, k_lat = ${{p.k_lat_eV_A2.toFixed(2)}}`;
    }};
    el.addEventListener("mouseenter", show);
    el.addEventListener("click", show);
  }});
}})();
</script>
</body>
</html>
"""

    # Enforce strict Zero-CDN policy (no external http:// or https:// links)
    if re.search(r"https?://", html):
        print("ERROR: External URL detected in generated site/index.html!", file=sys.stderr)
        return 1

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(html, encoding="utf-8")
    print(f"Generated Zero-CDN dashboard at {OUT_PATH} ({len(html):,} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
