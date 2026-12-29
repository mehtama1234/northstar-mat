# NorthStar-Mat v2.0.0

**Hardware-Verified Many-Body EAM/MLIP, Langevin NVT Arrhenius Diffusion, Solid-State Li-Ion Battery & De Novo Ligand-Pocket Docking Suite (C++20, AVX2+FMA, OpenMP)**

`NorthStar-Mat` is a self-contained, zero-dependency C++20 atomistic physics, solid-state battery, and drug-discovery suite built under a strict **"No Self-Grading"** engineering contract. Every force kernel, virial tensor, NVE/NVT trajectory, Arrhenius regression, electrolyte formulation, and ligand-pocket docking score is independently verified against two SHA-256 frozen FP64 brute-force physics oracles:
- **v1 Oracle (`oracle/md_oracle.hpp`, locked in `ORACLE.sha256`):** Preserved bit-exact from `v1.0.0`.
- **v2 Oracle (`oracle/mlip_dock_oracle.hpp`, locked in `ORACLE_V2.sha256`):** Frozen exact FP64 Many-Body EAM / Behler-Parrinello MLIP, NVT/Arrhenius, and Docking/ADMET verifier.

## Measured Silicon Results — v2.0.0 (4-Core x86_64 Intel Xeon AVX2+FMA, `g++ 13.3.0`, CPU Only)

### v4 Many-Body EAM / Behler-Parrinello Radial-Embedding MLIP Engine
Smooth $C^2$ quintic cutoff, Morse pair potential + Gaussian radial-embedding density + nonlinear embedding functional $U = \sum_i F_{\text{emb}}(\rho_i) + \frac{1}{2}\sum_{i\neq j}\phi(r_{ij})$:

| Atoms ($N$) | Box $L$ | Scalar $O(N^2)$ | `v4` AVX2+OMP | Speedup | $\|\mathbf{F}_{v4} - \mathbf{F}_{\text{oracle}}\|_\infty$ | Virial Pressure Err | Oracle v2 |
|---:|---:|---:|---:|---:|---:|---:|:---:|
| 512 | 27.60 Å | 4.844 ms | 0.228 ms | **21.2x** | `7.91e-16` | `2.71e-15` | PASS |
| 2,048 | 43.81 Å | 67.563 ms | 0.782 ms | **86.4x** | `9.99e-16` | `2.99e-15` | PASS |
| 4,096 | 55.20 Å | 307.156 ms | 1.095 ms | **280.4x** | `1.08e-15` | `1.04e-15` | PASS |

### v5 BAOAB Langevin NVT Solid-State Li-Ion Arrhenius Diffusion (`300 K, 450 K, 600 K`)
- **Canonical Thermostat Stability:** `300.0 K` $\to$ `300.8 K` (`0.27%`), `450.0 K` $\to$ `458.2 K` (`1.83%`), `600.0 K` $\to$ `594.0 K` (`1.00%`) — all well under `8%` gate.
- **Exact OLS Arrhenius Regression:** $E_a = 0.0567\text{ eV}$, $D_0 = 4.517 \times 10^{-4}\text{ cm}^2/\text{s}$, **$R^2 = 0.9995$** ($\ge 0.90$, Oracle v2 PASS).

### v6 AVX2+OpenMP Ligand-Pocket Docking & De Novo ADMET Pareto Optimizer
- **Screening Throughput:** `2,048` candidate ligand poses/analogs vs `256`-atom protein binding pocket — Scalar `337.938 ms` $\to$ AVX2+OpenMP `24.568 ms` (**13.76x speedup**).
- **Oracle Accuracy:** $\max |\Delta G_{\text{AVX2}} - \Delta G_{\text{oracle}}| = 6.39 \times 10^{-13}\text{ kcal/mol}$ ($< 10^{-12}$ across all 2,048 poses).
- **ADMET & Pareto Frontier:** `1,443` Lipinski Ro5 (`MW <= 500`, `LogP <= 5`, `HBD <= 5`, `HBA <= 10`, `TPSA <= 140`) + zero-clash feasible hits; **27 Oracle-verified Pareto hits** spanning $\Delta G = -96.74\text{ kcal/mol}$ (best affinity) to $\text{QED} = 0.989$ (best drug-likeness).

---

## Measured Silicon Results — v1.0.0 (Preserved & Re-Verified)

| Atoms ($N$) | Box $L$ | `v0` Scalar $O(N^2)$ | `v1` Cell-List | `v2` AVX2+OMP NVE | Speedup (`v2` vs `v0`) | $\|\mathbf{F}_{v2} - \mathbf{F}_{\text{oracle}}\|_\infty$ | 200-Step NVE $|\Delta E / E_0|$ | Oracle v1 |
|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 512 | 28.80 Å | 2.577 ms | 1.141 ms | 0.161 ms/step | **16.0x** | `2.84e-16` | `6.32e-06` | PASS |
| 2,048 | 45.72 Å | 35.595 ms | 3.462 ms | 0.427 ms/step | **83.4x** | `2.50e-16` | `2.76e-06` | PASS |
| 8,192 | 72.57 Å | 540.056 ms | 15.293 ms | 1.703 ms/step | **317.1x** | `2.74e-16` | `4.71e-06` | PASS |

- **v3 Solid-State Li-Ion Electrolyte Pareto Discovery:** `197` 3D MD evaluations, `185` Oracle-verified feasible, **25 Pareto frontier points**, **13.56x conductivity gain** (`0.735 -> 9.960 mS/cm` at `300 K`, $V_{\text{win}} \ge 4.3\text{ V}$, $G \ge 6.8\text{ GPa}$).

## Architecture

- **`oracle/md_oracle.hpp` (`ORACLE.sha256`):** Frozen v1 FP64 $O(N^2)$ PBC reference for Shifted-Force LJ 12-6 + Yukawa Coulomb, NVE conservation, and Nernst-Einstein battery constraints.
- **`oracle/mlip_dock_oracle.hpp` (`ORACLE_V2.sha256`):** Frozen v2 FP64 verifier for Many-Body EAM/Behler-Parrinello MLIP (energy, forces, Newton's 3rd law, central FD gradient, virial pressure), NVT thermostat & exact OLS Arrhenius regression, and Ligand-Pocket Docking (LJ + Screened Coulomb + H-bond + steric clash) + Lipinski/Veber/Bickerton QED ADMET filter.
- **`solvers/v0..v3`:** v1 scalar, cell-list, AVX2+OMP Verlet MD, and solid-state electrolyte Pareto optimizer.
- **`solvers/v4_avx2_mlip.hpp`:** Two-pass AVX2+FMA+OpenMP Many-Body EAM/MLIP force & virial engine with CSR cell-list and Verlet skin reuse.
- **`solvers/v5_nvt_arrhenius.hpp`:** 3D BAOAB Langevin NVT Li-ion diffusion engine (`300 K, 450 K, 600 K`) with exact OLS Arrhenius extraction.
- **`solvers/v6_avx2_docking_admet.hpp`:** 2x-unrolled AVX2+FMA+OpenMP ligand-pocket docking & De Novo ADMET Pareto optimizer with compact polar H-bond lists.
- **`tests/test_oracle.cpp` (16 tests) & `tests/test_v2_oracle.cpp` (18 tests):** 34 positive & adversarial unit tests across both frozen oracles.
- **`bench/bench_mat.cpp` & `bench/bench_mat_v2.cpp`:** Silicon benchmarks writing `results/mat_v1_results.json` and `results/mat_v2_results.json` (`measured_on_silicon: true`, `gpu_measured: false`).
- **`scripts/build_site.py` & `site/index.html`:** Zero-CDN interactive SVG dashboard (v2 Arrhenius plot, Docking/ADMET Pareto frontier, v4 MLIP table + v1 MSD curves & electrolyte Pareto).

## Reproduce All 4 Verification Gates

```bash
./scripts/run_all_gates.sh
```

1. **Gate 1:** `sha256sum -c ORACLE.sha256` and `sha256sum -c ORACLE_V2.sha256`
2. **Gate 2:** `-std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror` build + 34 adversarial oracle tests (16 v1 + 18 v2)
3. **Gate 3:** Full silicon benchmarks (`bench_mat` + `bench_mat_v2`) + strict JSON audits + Zero-CDN `site/index.html` check
4. **Gate 4:** AddressSanitizer + UndefinedBehaviorSanitizer (`-fsanitize=address,undefined`) on `test_oracle`, `test_v2_oracle`, `bench_mat --smoke`, and `bench_mat_v2 --smoke`
