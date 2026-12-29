# NorthStar-Mat v3.0.0

**Hardware-Verified 3D Smooth Ewald Electrostatics, Crystal Elastic Tensors, Multi-Objective Retrosynthesis, Many-Body EAM/MLIP, Langevin NVT Arrhenius Diffusion, Solid-State Li-Ion Battery & De Novo Ligand-Pocket Docking Suite (C++20, AVX2+FMA, OpenMP)**

`NorthStar-Mat` is a self-contained, zero-dependency C++20 atomistic physics, crystal mechanics, retrosynthesis, solid-state battery, and drug-discovery suite built under a strict **"No Self-Grading"** engineering contract. Every force kernel, electrostatic sum, elastic stiffness tensor, synthesis pathway, virial tensor, NVE/NVT trajectory, Arrhenius regression, electrolyte formulation, and ligand-pocket docking score is independently verified against **three SHA-256 frozen FP64 physics & chemistry oracles**:
- **v1 Oracle (`oracle/md_oracle.hpp`, locked in `ORACLE.sha256`):** Preserved bit-exact from `v1.0.0`.
- **v2 Oracle (`oracle/mlip_dock_oracle.hpp`, locked in `ORACLE_V2.sha256`):** Preserved bit-exact from `v2.0.0`.
- **v3 Oracle (`oracle/mat_v3_oracle.hpp`, locked in `ORACLE_V3.sha256`):** Frozen exact FP64 3D Smooth Ewald Summation & NaCl Madelung constant verifier, 3D Crystal Elastic Stiffness Tensor (`C_11, C_12, C_44`) & Born stability verifier, and Retrosynthesis Pathway & Exact Atom/Mass Stoichiometry verifier.

---

## Measured Silicon Results — v3.0.0 (4-Core x86_64 Intel Xeon AVX2+FMA, `g++ 13.3.0`, CPU Only)

### v7 AVX2+FMA+OpenMP 3D Smooth Ewald Electrostatics Engine
Exact 3D Smooth Ewald summation $U = U_{\text{real}}(\operatorname{erfc}(\alpha r)/r) + U_{\text{recip}}(S(\mathbf{k})) + U_{\text{self}}$ combining CSR cell-list real-space with Newton's 3rd law half-pairs and half-space separable trigonometric recurrence tables vectorized with AVX2+FMA:
- **NaCl Rock-Salt Madelung Constant (`2x2x2`, 64 ions):** computed `1.74756459509` vs exact `1.74756459463` (**abs error `4.55e-10`**, `< 1e-8`, Oracle v3 PASS).

| Ions ($N$) | Box $L$ | $\alpha$ / $k_{\max}$ | Scalar Ewald | `v7` AVX2+OMP | Speedup | $\|\mathbf{F}_{v7} - \mathbf{F}_{\text{oracle}}\|_\infty$ | $|\Delta U|/|U|$ | Oracle v3 |
|---:|---:|:---:|---:|---:|---:|---:|---:|:---:|
| 512 | 22.56 Å | 0.42 / 7 | 71.882 ms | 1.368 ms | **52.5x** | `5.52e-15` | `0.00e+00` | PASS |
| 2,048 | 35.84 Å | 0.36 / 7 | 247.140 ms | 6.505 ms | **38.0x** | `1.77e-14` | `4.78e-16` | PASS |

### v8 3D Crystal Elastic Stiffness Tensor (`C_11, C_12, C_44`) & Born Mechanical Stability
Zero-pressure equilibrated crystals independently verified by finite-strain virial stress tensor perturbations (`< 1e-6 GPa`, Born stability `C_11 - C_12 > 0`, `C_11 + 2*C_12 > 0`, `C_44 > 0`):

| Crystal | Lattice | $a_0$ (Å) | $C_{11}$ (GPa) | $C_{12}$ (GPa) | $C_{44}$ (GPa) | $K_{\text{VRH}}$ | $G_{\text{VRH}}$ | $\nu$ | Cauchy ($C_{12}-C_{44}$) | Oracle v3 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| FCC LJ Argon | FCC (`3x3x3`) | 5.258 | 2.47 | 1.35 | 1.35 | 1.72 | 0.95 | 0.267 | `0.00` GPa | PASS |
| FCC EAM Metal (`v4` MLIP) | FCC (`4x4x4`) | 3.925 | 95.12 | 71.65 | 35.73 | 79.48 | 22.89 | 0.369 | `+35.93` GPa | PASS |
| Ionic Rock-Salt NaCl | B1 (`2x2x2`) | 5.270 | 75.96 | 18.64 | 18.64 | 37.75 | 22.16 | 0.255 | `0.00` GPa | PASS |

### v9 Multi-Objective A* / Pareto Retrosynthesis Planner (220 Atom-Balanced Reactions)
Deterministic 220-reaction organic + solid-state battery precursor hypergraph (40 molecules, 100% exact elemental & molar-mass balance, all routes verified by `ORACLE_V3.sha256` to `< 1e-12`):

| Target | Domain | Greedy BFS (Yield / Cost) | A* Max-Yield Route | A* Min-Cost Route | Pareto Routes | Beats Greedy (Both) | Oracle v3 |
|---|---|---:|---:|---:|---:|:---:|:---:|
| `Li6PS5Cl` (Argyrodite) | Solid-State Sulfide | `50.4%` / `$310.00` | **`91.0%`** / `$246.90` | `61.4%` / **`$74.00`** | 83 | YES | PASS |
| `LiDFOB` (`LiBC2O4F2`) | Fluorinated Salt | `49.9%` / `$320.00` | **`95.1%`** / `$147.80` | `78.3%` / **`$47.00`** | 28 | YES | PASS |
| `Macrocycle-Kinase-Lead` | Macrocycle Drug | `37.7%` / `$460.00` | **`88.1%`** / `$461.10` | `46.2%` / **`$122.00`** | 600 | YES | PASS |

---

## Measured Silicon Results — v2.0.0 & v1.0.0 (Preserved & Re-Verified)

- **v4 Many-Body EAM/MLIP (`N = 4,096`):** **223.4x speedup** over scalar $O(N^2)$, $\|\mathbf{F}_{v4} - \mathbf{F}_{\text{oracle}}\|_\infty = 1.08 \times 10^{-15}$, Oracle v2 PASS.
- **v5 BAOAB Langevin NVT Arrhenius (`300 K, 450 K, 600 K`):** $E_a = 0.0567\text{ eV}$, $R^2 = 0.9995$, max $|\Delta T / T| = 1.83\%$, Oracle v2 PASS.
- **v6 AVX2+OpenMP Ligand-Pocket Docking & ADMET (`2,048` ligands vs `256`-atom pocket):** **15.93x speedup**, $\max |\Delta G_{\text{err}}| = 6.39 \times 10^{-13}\text{ kcal/mol}$, **27 Oracle-verified Pareto hits**, Oracle v2 PASS.
- **v2 Pairwise NVE Molecular Dynamics (`N = 8,192`):** **257.4x speedup** over `v0` scalar, $\|\Delta \mathbf{F}\|_\infty < 10^{-15}$, 200-step NVE $|\Delta E / E_0| < 10^{-5}$, Oracle v1 PASS.
- **v3 Solid-State Li-Ion Electrolyte Pareto Discovery:** **13.56x conductivity gain** (`0.735 -> 9.960 mS/cm` at `300 K`, $V_{\text{win}} \ge 4.3\text{ V}$, $G \ge 6.8\text{ GPa}$), 25 Oracle-verified Pareto points.

## Architecture

- **`oracle/md_oracle.hpp` (`ORACLE.sha256`):** Frozen v1 FP64 reference (LJ+Yukawa MD, NVE conservation, Nernst-Einstein battery constraints).
- **`oracle/mlip_dock_oracle.hpp` (`ORACLE_V2.sha256`):** Frozen v2 FP64 reference (Many-Body EAM/MLIP, NVT Arrhenius, Ligand-Pocket Docking & Lipinski/QED ADMET).
- **`oracle/mat_v3_oracle.hpp` (`ORACLE_V3.sha256`):** Frozen v3 FP64 reference (3D Smooth Ewald Summation & Madelung constant, 3D Crystal Elastic Tensor & Born Stability, Retrosynthesis Pathway & Exact Stoichiometry).
- **`solvers/v0..v6`:** Preserved v1 & v2 engines.
- **`solvers/v7_avx2_ewald.hpp`:** AVX2+FMA+OpenMP 3D Smooth Ewald Electrostatics Engine (CSR cell-list real-space + half-space separable trig-table reciprocal-space).
- **`solvers/v8_crystal_elastic_tensor.hpp`:** 3D Crystal Elastic Stiffness Tensor (`C_11, C_12, C_44`), VRH Moduli & Born Stability Engine (LJ Argon, EAM Metal, Ionic Rock-Salt NaCl).
- **`solvers/v9_retrosynthesis_planner.hpp`:** Multi-Objective A* / Pareto Retrosynthesis Route Optimizer on a 220-reaction organic + solid-state battery precursor hypergraph.
- **`tests/test_oracle.cpp` (16), `tests/test_v2_oracle.cpp` (18), `tests/test_v3_oracle.cpp` (18):** 52 positive & adversarial unit tests across all 3 frozen oracles.
- **`bench/bench_mat.cpp`, `bench/bench_mat_v2.cpp`, `bench/bench_mat_v3.cpp`:** Silicon benchmarks writing `results/mat_v1_results.json`, `results/mat_v2_results.json`, and `results/mat_v3_results.json` (`measured_on_silicon: true`, `gpu_measured: false`).
- **`scripts/build_site.py` & `site/index.html`:** Zero-CDN interactive SVG dashboard showcasing v1 + v2 + v3.

## Reproduce All 4 Verification Gates

```bash
./scripts/run_all_gates.sh
```

1. **Gate 1:** `sha256sum -c ORACLE.sha256`, `ORACLE_V2.sha256`, and `ORACLE_V3.sha256`
2. **Gate 2:** `-std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror` build + 52 adversarial oracle tests (16 v1 + 18 v2 + 18 v3)
3. **Gate 3:** Full silicon benchmarks (`bench_mat`, `bench_mat_v2`, `bench_mat_v3`) + strict JSON audits + Zero-CDN `site/index.html` check
4. **Gate 4:** AddressSanitizer + UndefinedBehaviorSanitizer (`-fsanitize=address,undefined`) on all 3 test suites and all 3 `--smoke` benchmarks
