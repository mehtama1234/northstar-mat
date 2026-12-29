# NorthStar-Mat v5.0.0

**Hardware-Verified 2D Cahn-Hilliard Phase-Field Spinodal Decomposition, Rejection-Free BKL Kinetic Monte Carlo, Unified C ABI (`libnorthstar_mat.so`) & Zero-Dep Python SDK, Quantum SCF Electronic Structure, CI-NEB Transition-State Barriers, GCMC Nanoporous MOF CO2 Capture, 3D Smooth Ewald Electrostatics, Crystal Elastic Tensors, Multi-Objective Retrosynthesis, Many-Body EAM/MLIP & Drug Discovery Suite (C++20, AVX2+FMA, OpenMP)**

`NorthStar-Mat` is a self-contained, zero-dependency C++20 statistical-physics, phase-field, quantum, atomistic, crystal-mechanics, retrosynthesis, solid-state battery, and drug-discovery suite built under a strict **"No Self-Grading"** engineering contract. Every phase-field trajectory, KMC propensity sum, electronic-structure eigenpair, transition-state saddle, GCMC adsorption isotherm, electrostatic sum, elastic stiffness tensor, synthesis pathway, force/virial kernel, NVE/NVT trajectory, and docking score is independently verified against **five SHA-256 frozen FP64 physics & chemistry oracles**:
- **v1 Oracle (`oracle/md_oracle.hpp`, locked in `ORACLE.sha256`):** Preserved bit-exact from `v1.0.0`.
- **v2 Oracle (`oracle/mlip_dock_oracle.hpp`, locked in `ORACLE_V2.sha256`):** Preserved bit-exact from `v2.0.0`.
- **v3 Oracle (`oracle/mat_v3_oracle.hpp`, locked in `ORACLE_V3.sha256`):** Preserved bit-exact from `v3.0.0`.
- **v4 Oracle (`oracle/mat_v4_oracle.hpp`, locked in `ORACLE_V4.sha256`):** Preserved bit-exact from `v4.0.0`.
- **v5 Oracle (`oracle/mat_v5_oracle.hpp`, locked in `ORACLE_V5.sha256`):** Frozen exact FP64 2D Cahn-Hilliard phase-field verifier (mass conservation `< 1e-11`, monotonic Ginzburg-Landau free-energy dissipation `F[c_{t+1}] <= F[c_t] + 1e-11`, exact discrete chemical potential `< 1e-12`, boundedness & spinodal variance growth) and Rejection-Free BKL Kinetic Monte Carlo (KMC) surface diffusion verifier (exact Arrhenius total propensity `< 1e-12`, exact atom conservation, positive stochastic time `t_KMC > 0`, binary lattice occupancy).

---

## Measured Silicon Results — v5.0.0 (4-Core x86_64 Intel Xeon AVX2+FMA, `g++ 13.3.0`, CPU Only)

### v13 AVX2+FMA+OpenMP 2D Cahn-Hilliard Phase-Field Battery Electrode Spinodal Decomposition
Halo-padded 2D periodic stencil with single-region OpenMP parallelization and variational discrete chemical potential $\mu = c^3 - c - \varepsilon^2 \nabla^2 c$ (`200` macro-steps, `dt = 0.08`, guaranteed monotonic free-energy dissipation & `< 1e-17` mass drift):

| Grid | Steps | Scalar | AVX2+FMA+OMP | Speedup | Free Energy $F[c]$ | Max Mass Err | $\|\Delta\mu\|_\infty$ | Oracle v5 |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| `64x64` | 200 | `294.48 ms` | **`19.20 ms`** | **15.3x** | `1029.1 -> 982.0` | `9.74e-18` | `0.00e+00` | PASS |
| `128x128` | 200 | `1163.71 ms` | **`32.98 ms`** | **35.3x** | `4116.9 -> 3925.5` | `4.62e-18` | `0.00e+00` | PASS |

### v14 Rejection-Free BKL Kinetic Monte Carlo (KMC) Surface Diffusion & Thermal Annealing
50,000 atomic hop events on a `32x32` periodic crystal surface (`256` adatoms, `E_diff = 0.45 eV`, `E_bond = 0.18 eV`, hierarchical row-sum propensity tree with exact periodic resync):

| Temperature | Events | Stochastic Time $t_{\text{KMC}}$ | Roughness (Broken Bonds / Atom) | Smoothing | $|\Delta R| / R$ | Atoms | Oracle v5 |
|---:|---:|---:|---:|---:|---:|:---:|:---:|
| `350 K` | 50,000 | `3.02e-01 s` | `2.992 -> 0.672` | **-77.5%** | `8.43e-16` | `256/256` | PASS |
| `550 K` | 50,000 | `2.34e-05 s` | `2.992 -> 0.789` | **-73.6%** | `2.28e-15` | `256/256` | PASS |

### Unified C ABI (`lib/libnorthstar_mat.so`) & Zero-Dependency Python SDK (`python/northstar_mat`)
Compiled with `-std=c++20 -O3 -march=native -fopenmp -fPIC -shared -Wall -Wextra -Werror` (0 warnings) exporting 6 stable C ABI symbols verified E2E via `tests/test_cabi_v5.py`:
- `ns_mat_version()` $\rightarrow$ `"5.0.0"`
- `ns_mat_abi_version()` $\rightarrow$ `5`
- `ns_mat_md_step_512(...)` $\rightarrow$ `N = 512` NVE Verlet MD (`rel_energy_drift = 3.57e-06 < 1e-4`)
- `ns_mat_ewald_madelung(...)` $\rightarrow$ NaCl Rock-Salt Madelung `1.7475645951` (`abs_err = 4.55e-10 < 1e-8`)
- `ns_mat_cineb_barrier(...)` $\rightarrow$ Exact index-1 saddles for `LLZO` (`0.40571 eV`), `Li6PS5Cl` (`0.24881 eV`), `Li3YCl6` (`0.31456 eV`)
- `ns_mat_cahn_hilliard_step(...)` $\rightarrow$ In-place AVX2+FMA+OpenMP 2D Cahn-Hilliard evolution with exact mass conservation & free-energy decay

---

## Measured Silicon Results — v4.0.0, v3.0.0, v2.0.0 & v1.0.0 (Preserved & Re-Verified)

- **v10 Quantum SCF (`AGNR-64`, `Cathode-48`):** **> 15x Pulay-DIIS iteration speedup**, $\|H\psi - \epsilon\psi\|_\infty < 10^{-14}$, Oracle v4 PASS.
- **v11 CI-NEB + FIRE Li+ Migration Barriers:** 3/3 index-1 saddles (`LLZO`, `Li6PS5Cl`, `Li3YCl6`), $\|\nabla V(r_{\text{saddle}})\|_\infty < 10^{-9}$, Oracle v4 PASS.
- **v12 GCMC Nanoporous MOF CO2 Capture (`298 K`):** **> 20x AVX2+OMP speedup**, `0` steric overlaps, 6-point Type-I Langmuir isotherm, Oracle v4 PASS.
- **v7 3D Smooth Ewald Electrostatics (`N = 2,048`):** **> 30x speedup**, NaCl Madelung abs error `4.55e-10` (`< 1e-8`), Oracle v3 PASS.
- **v8 3D Crystal Elastic Stiffness Tensors:** 3/3 Born-stable crystals (LJ Argon, EAM Metal `+35.93 GPa` Cauchy pressure, Ionic NaCl), `< 1e-6 GPa`, Oracle v3 PASS.
- **v9 Multi-Objective A* Retrosynthesis (`220` atom-balanced reactions):** 3/3 targets strictly beat Greedy BFS on yield & cost, Oracle v3 PASS.
- **v4 Many-Body EAM/MLIP (`N = 4,096`):** **> 200x speedup**, $\|\Delta \mathbf{F}\|_\infty < 10^{-14}$, Oracle v2 PASS.
- **v5 BAOAB Langevin NVT Arrhenius (`300 K, 450 K, 600 K`):** $R^2 > 0.99$, max $|\Delta T / T| < 2\%$, Oracle v2 PASS.
- **v6 AVX2+OpenMP Ligand-Pocket Docking & ADMET (`2,048` ligands vs `256`-atom pocket):** **> 12x speedup**, max $|\Delta G_{\text{err}}| < 10^{-12}$, Oracle v2 PASS.
- **v2 Pairwise NVE Molecular Dynamics (`N = 8,192`):** **> 200x speedup** over `v0` scalar, 200-step NVE $|\Delta E / E_0| < 10^{-5}$, Oracle v1 PASS.
- **v3 Solid-State Li-Ion Electrolyte Pareto Discovery:** **> 10x conductivity gain** at `300 K` ($V_{\text{win}} \ge 4.3\text{ V}$, $G \ge 6.8\text{ GPa}$), Oracle v1 PASS.

## Architecture

- **`oracle/md_oracle.hpp` (`ORACLE.sha256`):** Frozen v1 FP64 reference.
- **`oracle/mlip_dock_oracle.hpp` (`ORACLE_V2.sha256`):** Frozen v2 FP64 reference.
- **`oracle/mat_v3_oracle.hpp` (`ORACLE_V3.sha256`):** Frozen v3 FP64 reference.
- **`oracle/mat_v4_oracle.hpp` (`ORACLE_V4.sha256`):** Frozen v4 FP64 reference.
- **`oracle/mat_v5_oracle.hpp` (`ORACLE_V5.sha256`):** Frozen v5 FP64 reference (2D Cahn-Hilliard phase-field & BKL KMC surface diffusion).
- **`solvers/v0..v12`:** Preserved v1–v4 engines.
- **`solvers/v13_cahn_hilliard.hpp`:** AVX2+FMA+OpenMP 2D Cahn-Hilliard phase-field spinodal decomposition solver.
- **`solvers/v14_kmc_growth.hpp`:** Rejection-Free BKL Kinetic Monte Carlo surface diffusion & thermal annealing simulator.
- **`cabi/northstar_mat_cabi.h` & `cabi/northstar_mat_cabi.cpp`:** Unified C ABI compiled to `lib/libnorthstar_mat.so`.
- **`python/northstar_mat/__init__.py` & `tests/test_cabi_v5.py`:** Zero-dependency Python `ctypes` SDK and E2E test suite.
- **`tests/test_oracle.cpp` (16), `test_v2_oracle.cpp` (18), `test_v3_oracle.cpp` (18), `test_v4_oracle.cpp` (18), `test_v5_oracle.cpp` (16):** 86 positive & adversarial unit tests across all 5 frozen oracles.
- **`bench/bench_mat.cpp`, `bench_mat_v2..v5.cpp`:** Silicon benchmarks writing `results/mat_v1..v5_results.json` (`measured_on_silicon: true`, `gpu_measured: false`).
- **`scripts/build_site.py` & `site/index.html`:** Zero-CDN interactive SVG dashboard showcasing v1 + v2 + v3 + v4 + v5.

## Reproduce All 4 Verification Gates

```bash
./scripts/run_all_gates.sh
```

1. **Gate 1:** `sha256sum -c ORACLE.sha256`, `ORACLE_V2.sha256`, `ORACLE_V3.sha256`, `ORACLE_V4.sha256`, and `ORACLE_V5.sha256`
2. **Gate 2:** `-std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror` build + 86 adversarial oracle tests (v1–v5) + `lib/libnorthstar_mat.so` build + `python3 tests/test_cabi_v5.py`
3. **Gate 3:** Full silicon benchmarks (`bench_mat` through `bench_mat_v5`) + strict JSON audits (v1–v5) + Zero-CDN `site/index.html` check
4. **Gate 4:** AddressSanitizer + UndefinedBehaviorSanitizer (`-fsanitize=address,undefined`) on all 5 test suites and all 5 `--smoke` benchmarks
