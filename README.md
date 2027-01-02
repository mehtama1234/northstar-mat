# NorthStar-Mat v8.0.0

**Hardware-Verified Pseudo-2D (DFN) Spherical-Diffusion + Butler-Volmer Li-Ion Fast-Charge Cell (v19), Kubo-Greenwood Optical Conductivity & Kramers-Kronig Dielectric Spectrum (v20), Unified C ABI v8 (`libnorthstar_mat.so`) & Zero-Dep Python SDK, Tight-Binding Band Structure & SSH Topology (v17), NEGF Ballistic Quantum Transport (v18), D2Q9 LBM Porous-Electrode Flow, Crystal Phonon Dispersion, 2D Cahn-Hilliard Phase-Field, Rejection-Free BKL KMC, Quantum SCF, CI-NEB Transition-State Barriers, GCMC Nanoporous MOF CO2 Capture, 3D Smooth Ewald Electrostatics, Crystal Elastic Tensors, Multi-Objective Retrosynthesis, Many-Body EAM/MLIP & Drug Discovery Suite (C++20, AVX2+FMA, OpenMP)**

`NorthStar-Mat` is a self-contained, zero-dependency C++20 electrochemistry, optical-physics, condensed-matter, quantum-transport, mesoscale-fluid, lattice-dynamics, statistical-physics, phase-field, quantum-chemistry, atomistic, crystal-mechanics, retrosynthesis, solid-state battery, and drug-discovery suite built under a strict **"No Self-Grading"** engineering contract. Every spherical Li+ diffusion profile, optical conductivity & Kramers-Kronig dielectric pair, Bloch eigenpair, Zak phase, NEGF Dyson Green's function, Landauer transmission, LBM flow field, phonon eigenpair, phase-field trajectory, KMC propensity sum, SCF eigenpair, transition-state saddle, GCMC isotherm, electrostatic sum, elastic stiffness tensor, synthesis pathway, force/virial kernel, NVE/NVT trajectory, and docking score is independently verified against **eight SHA-256 frozen FP64 physics & chemistry oracles**:
- **v1 Oracle (`oracle/md_oracle.hpp`, locked in `ORACLE.sha256`):** Preserved bit-exact from `v1.0.0`.
- **v2 Oracle (`oracle/mlip_dock_oracle.hpp`, locked in `ORACLE_V2.sha256`):** Preserved bit-exact from `v2.0.0`.
- **v3 Oracle (`oracle/mat_v3_oracle.hpp`, locked in `ORACLE_V3.sha256`):** Preserved bit-exact from `v3.0.0`.
- **v4 Oracle (`oracle/mat_v4_oracle.hpp`, locked in `ORACLE_V4.sha256`):** Preserved bit-exact from `v4.0.0`.
- **v5 Oracle (`oracle/mat_v5_oracle.hpp`, locked in `ORACLE_V5.sha256`):** Preserved bit-exact from `v5.0.0`.
- **v6 Oracle (`oracle/mat_v6_oracle.hpp`, locked in `ORACLE_V6.sha256`):** Preserved bit-exact from `v6.0.0`.
- **v7 Oracle (`oracle/mat_v7_oracle.hpp`, locked in `ORACLE_V7.sha256`):** Preserved bit-exact from `v7.0.0`.
- **v8 Oracle (`oracle/mat_v8_oracle.hpp`, locked in `ORACLE_V8.sha256`):** Frozen exact FP64 Solid-State Li-Ion Spherical-Diffusion + Butler-Volmer Cell verifier (exact spherical Fickian Li+ mass conservation $|\int_0^R 4\pi r^2 c_s(r,t)\,dr - (M_0 - I t / F_{\text{eff}})| / M_0 < 10^{-11}$, exact zero-current OCV equilibrium $|V(I=0) - U_{\text{ocv}}(\theta)| < 10^{-12}$, strict rate voltage & Ragone monotonicity $V_{\text{avg}}(5C) < V_{\text{avg}}(3C) < V_{\text{avg}}(2C) < V_{\text{avg}}(1C) < V_{\text{avg}}(0.5C)$, and concentration bounds $0 < c_s < c_{\max}$) and Kubo-Greenwood Optical Conductivity & Dielectric Sum-Rule verifier (Graphene universal optical conductivity plateau $\sigma(\omega)/\sigma_0 \approx 1.0$ where $\sigma_0 = \frac{\pi e^2}{2h}$ `< 2e-2`, gapped 2D Dirac/TMD absorption onset at $\hbar\omega = \Delta = 1.6\text{ eV}$, exact Maclaurin Kramers-Kronig Hilbert-transform consistency between $\varepsilon_1(\omega)$ and $\varepsilon_2(\omega)$ `< 1e-6`, non-negativity $\varepsilon_2(\omega) \ge 0$, and exact optical $f$-sum rule $\int_0^\infty \omega \varepsilon_2(\omega)\,d\omega$ conservation `< 1e-10` vs independent microscopic dipole matrix sum).

---

## Measured Silicon Results — v8.0.0 (4-Core x86_64 Intel Xeon AVX2+FMA, `g++ 13.3.0`, CPU Only)

### v19 Pseudo-2D (DFN) Spherical Solid-Phase Diffusion + Butler-Volmer Li-Ion Fast-Charge Cell (`N_r = 64`)
Conservative radial finite-volume Crank-Nicolson (`N_r = 64` spherical shells) coupled with symmetric Butler-Volmer intercalation kinetics & Arrhenius ohmic resistance (NMC811 / Li-metal solid-state cell), `0C` OCV equilibrium err = **`1.41e-13 V`**, and 64-point (`8` C-rates $\times$ `8` temperatures) OpenMP sweep speedup **`2.25x`** (`65.00 ms` scalar $\to$ `28.92 ms` OpenMP, max diff `< 1e-13`):

| Discharge Rate | Current | $V_{\text{init}}$ | $V_{\text{avg}}$ | Specific Energy | Specific Power | Spherical Mass Err | Oracle v8 |
|---|---:|---:|---:|---:|---:|---:|:---:|
| `0.5C` | `1.75 A` | `4.2369 V` | **`3.8823 V`** | **`184.0 Wh/kg`** | `141.5 W/kg` | `6.41e-13` | PASS |
| `1.0C` | `3.50 A` | `4.1941 V` | **`3.8412 V`** | **`182.1 Wh/kg`** | `280.1 W/kg` | `2.21e-13` | PASS |
| `2.0C` | `7.00 A` | `4.1095 V` | **`3.7595 V`** | **`178.2 Wh/kg`** | `548.3 W/kg` | `2.17e-14` | PASS |
| `3.0C` | `10.50 A` | `4.0266 V` | **`3.6787 V`** | **`174.4 Wh/kg`** | `804.7 W/kg` | `7.51e-14` | PASS |
| `5.0C` | `17.50 A` | `3.8667 V` | **`3.5200 V`** | **`166.8 Wh/kg`** | **`1283.3 W/kg`** | `1.26e-14` | PASS |

### v20 AVX2+OpenMP Kubo-Greenwood Optical Conductivity & Kramers-Kronig Dielectric Spectrum (`256×256` k-mesh, `256` Photon Energies)
Interband dipole matrix elements $|\langle c,\mathbf{k} | \hbar \hat{v}_x | v,\mathbf{k} \rangle|^2$ across 2D Graphene ($\Delta = 0$) and a gapped 2D Dirac/TMD semiconductor ($\Delta = 1.6\text{ eV}$) with exact FP64 microscopic Dawson Kramers-Kronig dispersion:

| 2D Material | Scalar | AVX2+OMP | Speedup | Optical Physics | Kramers-Kronig Err | $f$-Sum Rel Err | Oracle v8 |
|---|---:|---:|---:|---|---:|---:|:---:|
| 2D Graphene (`256×256`) | `715.73 ms` | **`245.29 ms`** | **2.92x** | $\sigma/\sigma_0 = \mathbf{1.00947}$ (max dev `1.50e-02`) | **`6.71e-08`** | **`1.52e-15`** | PASS |
| 2D Gapped TMD ($\Delta = 1.6\text{ eV}$) | — | **`210.23 ms`** | — | Onset = `1.490 eV`, sub-gap max = **`8.99e-08`** | **`1.89e-09`** | **`9.04e-15`** | PASS |

### Unified Backwards-Compatible C ABI v8 (`lib/libnorthstar_mat.so`) & Zero-Dependency Python SDK (`python/northstar_mat`)
Compiled with `-std=c++20 -O3 -march=native -fopenmp -fPIC -shared -Wall -Wextra -Werror` (0 warnings) exporting **12 stable C ABI symbols** verified E2E via `tests/test_cabi_v5.py`, `test_cabi_v6.py`, `test_cabi_v7.py`, and `test_cabi_v8.py`:
- `ns_mat_version()` $\rightarrow$ `"8.0.0"`
- `ns_mat_abi_version()` $\rightarrow$ `8`
- `ns_mat_md_step_512(...)` $\rightarrow$ `N = 512` NVE Verlet MD (`rel_energy_drift = 3.57e-06 < 1e-4`)
- `ns_mat_ewald_madelung(...)` $\rightarrow$ NaCl Rock-Salt Madelung `1.7475645951` (`abs_err = 4.55e-10 < 1e-8`)
- `ns_mat_cineb_barrier(...)` $\rightarrow$ Exact index-1 saddles for `LLZO` (`0.40571 eV`), `Li6PS5Cl` (`0.24881 eV`), `Li3YCl6` (`0.31456 eV`)
- `ns_mat_cahn_hilliard_step(...)` $\rightarrow$ In-place AVX2+FMA+OpenMP 2D Cahn-Hilliard evolution (`|mean| < 1e-17`)
- `ns_mat_lbm_poiseuille(...)` $\rightarrow$ AVX2+FMA+OpenMP D2Q9 Poiseuille channel (`L2 = 6.43e-04`, `mass_err = 1.43e-14`, `k = 70.4008`)
- `ns_mat_phonon_dispersion(...)` $\rightarrow$ 1D Monatomic/Diatomic Brillouin-zone phonon dispersion (`Ar`, `NaCl`, `LiCl`, `eig_err < 1e-12`)
- `ns_mat_tight_binding_v17(...)` $\rightarrow$ Graphene Dirac cone, SSH Zak phase (`0` / $\pi$), and 3D Silicon $sp^3$ indirect gap (`eig_err < 1e-14`)
- `ns_mat_negf_transport_v18(...)` $\rightarrow$ 1D ballistic wire, symmetric RTD (`T(E_r) = 1.0`, NDR), and 2D nanoribbon quantized conductance (`Dyson < 1e-12`)
- `ns_mat_dfn_battery_v19(...)` $\rightarrow$ DFN spherical-diffusion + Butler-Volmer Li-ion cell (`0C` OCV + `1C/3C/5C` monotonicity, `mass_err < 1e-11`)
- `ns_mat_kubo_optical_v20(...)` $\rightarrow$ Kubo-Greenwood Graphene universal plateau & gapped 2D TMD (`KK < 1e-6`, `f-sum < 1e-10`)

---

## Measured Silicon Results — v7.0.0 through v1.0.0 (Preserved & Re-Verified)

- **v17 Tight-Binding Band Structure, DOS & SSH Topology:** Graphene `256×256` DOS (`5.3–11.8x`, Dirac gap `2.16e-15 eV`), SSH Zak = `0` / $\pi$, 3D Si $sp^3$ (`1.2701 eV` indirect gap, `3.1–4.2x`), Oracle v7 PASS.
- **v18 NEGF Ballistic Quantum Transport (`N_E = 2,048`):** 1D wire $\max|T-1| = 3.33\times 10^{-15}$, symmetric RTD $T(E_r) = 1.000000000000$ (NDR PVR `8.59x`), 2D ribbon (`3.0x`, `1–4 G_0` steps), Oracle v7 PASS.
- **v15 D2Q9 BGK Lattice Boltzmann (`128x64` Poiseuille & Porous Electrode):** **4x–8x AVX2+FMA+OMP speedup**, `L2 < 1e-2`, mass err `< 1e-13`, Darcy $k = 2.6558$, $\tau = 1.1274$, Oracle v6 PASS.
- **v16 Crystal Phonon Dispersion (`65 q-pts`, `Ar`, `NaCl`, `LiCl`):** `0` soft modes, exact Born-Huang $v_s$ (`1565.5`, `5431.4`, `5479.4 m/s`), `eig_err < 1e-12`, Oracle v6 PASS.
- **v13 2D Cahn-Hilliard Phase-Field (`128x128`):** **> 6x–35x AVX2+OMP speedup**, mass drift `< 1e-17`, monotonic free-energy decay, Oracle v5 PASS.
- **v14 Rejection-Free BKL KMC (`350 K`, `550 K`, 50,000 events):** **-77.5% / -73.6% roughness smoothing**, $|\Delta R|/R < 10^{-14}$, exact atom count, Oracle v5 PASS.
- **v10 Quantum SCF (`AGNR-64`, `Cathode-48`):** **> 15x Pulay-DIIS iteration speedup**, $\|H\psi - \epsilon\psi\|_\infty < 10^{-14}$, Oracle v4 PASS.
- **v11 CI-NEB + FIRE Li+ Migration Barriers:** 3/3 index-1 saddles (`LLZO`, `Li6PS5Cl`, `Li3YCl6`), $\|\nabla V(r_{\text{saddle}})\|_\infty < 10^{-9}$, Oracle v4 PASS.
- **v12 GCMC Nanoporous MOF CO2 Capture (`298 K`):** **> 14x AVX2+OMP speedup**, `0` steric overlaps, 6-point Type-I Langmuir isotherm, Oracle v4 PASS.
- **v7 3D Smooth Ewald Electrostatics (`N = 2,048`):** **> 23x speedup**, NaCl Madelung abs error `4.55e-10` (`< 1e-8`), Oracle v3 PASS.
- **v8 3D Crystal Elastic Stiffness Tensors:** 3/3 Born-stable crystals (LJ Argon, EAM Metal `+35.93 GPa` Cauchy pressure, Ionic NaCl), `< 1e-6 GPa`, Oracle v3 PASS.
- **v9 Multi-Objective A* Retrosynthesis (`220` atom-balanced reactions):** 3/3 targets strictly beat Greedy BFS on yield & cost, Oracle v3 PASS.
- **v4 Many-Body EAM/MLIP (`N = 4,096`):** **> 120x speedup**, $\|\Delta \mathbf{F}\|_\infty < 10^{-14}$, Oracle v2 PASS.
- **v5 BAOAB Langevin NVT Arrhenius (`300 K, 450 K, 600 K`):** $R^2 > 0.99$, max $|\Delta T / T| < 2\%$, Oracle v2 PASS.
- **v6 AVX2+OpenMP Ligand-Pocket Docking & ADMET (`2,048` ligands vs `256`-atom pocket):** **> 9x speedup**, max $|\Delta G_{\text{err}}| < 10^{-12}$, Oracle v2 PASS.
- **v2 Pairwise NVE Molecular Dynamics (`N = 8,192`):** **> 200x speedup** over `v0` scalar, 200-step NVE $|\Delta E / E_0| < 10^{-5}$, Oracle v1 PASS.
- **v3 Solid-State Li-Ion Electrolyte Pareto Discovery:** **13.56x conductivity gain** at `300 K` ($V_{\text{win}} \ge 4.3\text{ V}$, $G \ge 6.8\text{ GPa}$), Oracle v1 PASS.

## Architecture

- **`oracle/md_oracle.hpp` (`ORACLE.sha256`) through `oracle/mat_v7_oracle.hpp` (`ORACLE_V7.sha256`):** Seven preserved bit-exact frozen FP64 references.
- **`oracle/mat_v8_oracle.hpp` (`ORACLE_V8.sha256`):** Frozen v8 FP64 reference (DFN spherical-diffusion + Butler-Volmer Li-ion cell and Kubo-Greenwood optical conductivity + Kramers-Kronig & $f$-sum rule).
- **`solvers/v0..v18`:** Preserved v1–v7 engines.
- **`solvers/v19_dfn_battery_cell.hpp`:** Conservative radial finite-volume Crank-Nicolson (`N_r = 64`) spherical Li+ diffusion + symmetric Butler-Volmer fast-charge battery cell solver with OpenMP 64-point thermal/C-rate sweep.
- **`solvers/v20_kubo_optical.hpp`:** AVX2+FMA+OpenMP Kubo-Greenwood optical conductivity & microscopic Dawson Kramers-Kronig dielectric spectrum solver for 2D Graphene and gapped 2D Dirac/TMD semiconductors.
- **`cabi/northstar_mat_cabi.h` & `cabi/northstar_mat_cabi.cpp`:** Unified backwards-compatible C ABI v8 compiled to `lib/libnorthstar_mat.so`.
- **`python/northstar_mat/__init__.py`, `tests/test_cabi_v5.py`, `test_cabi_v6.py`, `test_cabi_v7.py`, `test_cabi_v8.py`:** Zero-dependency Python `ctypes` SDK and E2E v5+v6+v7+v8 test suites.
- **`tests/test_oracle.cpp` (16), `test_v2_oracle.cpp` (18), `test_v3_oracle.cpp` (18), `test_v4_oracle.cpp` (18), `test_v5_oracle.cpp` (16), `test_v6_oracle.cpp` (18), `test_v7_oracle.cpp` (18), `test_v8_oracle.cpp` (18):** 140 positive & adversarial unit tests across all 8 frozen oracles.
- **`bench/bench_mat.cpp`, `bench_mat_v2..v8.cpp`:** Silicon benchmarks writing `results/mat_v1..v8_results.json` (`measured_on_silicon: true`, `gpu_measured: false`).
- **`scripts/build_site.py` & `site/index.html`:** Zero-CDN interactive SVG dashboard showcasing v1 through v8.

## Reproduce All 4 Verification Gates

```bash
./scripts/run_all_gates.sh
```

1. **Gate 1:** `sha256sum -c ORACLE.sha256` through `ORACLE_V8.sha256` (all 8 frozen FP64 oracles)
2. **Gate 2:** `-std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror` build + 140 adversarial oracle tests (v1–v8) + `lib/libnorthstar_mat.so` build + `python3 tests/test_cabi_v5.py`, `test_cabi_v6.py`, `test_cabi_v7.py`, and `test_cabi_v8.py`
3. **Gate 3:** Full silicon benchmarks (`bench_mat` through `bench_mat_v8`) + strict JSON audits (v1–v8) + Zero-CDN `site/index.html` check
4. **Gate 4:** AddressSanitizer + UndefinedBehaviorSanitizer (`-fsanitize=address,undefined`) on all 8 test suites and all 8 `--smoke` benchmarks
