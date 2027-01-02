# NorthStar-Mat v9.0.0

**Hardware-Verified Semi-Classical Boltzmann Transport Thermoelectric Engine (v21), AVX2+OpenMP 3D Percolation Random-Resistor-Network Composite Solid-State Electrolyte (v22), Unified C ABI v9 (`libnorthstar_mat.so`) & Zero-Dep Python SDK, DFN Li-Ion Fast-Charge Cell (v19), Kubo-Greenwood Optical Conductivity & Kramers-Kronig Dielectric Spectrum (v20), Tight-Binding Band Structure & SSH Topology (v17), NEGF Ballistic Quantum Transport (v18), D2Q9 LBM Porous-Electrode Flow, Crystal Phonon Dispersion, 2D Cahn-Hilliard Phase-Field, Rejection-Free BKL KMC, Quantum SCF, CI-NEB Transition-State Barriers, GCMC Nanoporous MOF CO2 Capture, 3D Smooth Ewald Electrostatics, Crystal Elastic Tensors, Multi-Objective Retrosynthesis, Many-Body EAM/MLIP & Drug Discovery Suite (C++20, AVX2+FMA, OpenMP)**

`NorthStar-Mat` is a self-contained, zero-dependency C++20 thermoelectric-transport, percolation-physics, electrochemistry, optical-physics, condensed-matter, quantum-transport, mesoscale-fluid, lattice-dynamics, statistical-physics, phase-field, quantum-chemistry, atomistic, crystal-mechanics, retrosynthesis, solid-state battery, and drug-discovery suite built under a strict **"No Self-Grading"** engineering contract. Every Onsager thermoelectric integral, 3D Kirchhoff potential field, spherical Li+ diffusion profile, optical conductivity & Kramers-Kronig dielectric pair, Bloch eigenpair, Zak phase, NEGF Dyson Green's function, Landauer transmission, LBM flow field, phonon eigenpair, phase-field trajectory, KMC propensity sum, SCF eigenpair, transition-state saddle, GCMC isotherm, electrostatic sum, elastic stiffness tensor, synthesis pathway, force/virial kernel, NVE/NVT trajectory, and docking score is independently verified against **nine SHA-256 frozen FP64 physics & chemistry oracles**:
- **v1–v8 Oracles (`ORACLE.sha256` through `ORACLE_V8.sha256`):** All eight prior frozen FP64 physics & chemistry references preserved bit-exact.
- **v9 Oracle (`oracle/mat_v9_oracle.hpp`, locked in `ORACLE_V9.sha256`):** Frozen exact FP64 Semi-Classical Boltzmann Transport Thermoelectric verifier (independent 16-point Gauss-Legendre Onsager integrals $L_n(\mu, T)$, exact transport identities $\sigma = e^2 L_0$, $S = -\frac{1}{e T}\frac{L_1}{L_0}$, $\kappa_e = \frac{1}{T}(L_2 - L_1^2/L_0)$, $ZT = \frac{S^2 \sigma T}{\kappa_e + \kappa_L}$ to `< 1e-10`, exact degenerate metallic Wiedemann-Franz Lorenz limit $L_0^{\text{WF}} = \frac{\pi^2}{3}(k_B/e)^2 = 2.44300455\times 10^{-8}\text{ W}\Omega/\text{K}^2$ to `< 1e-3`, positivity $\sigma > 0, \kappa_e > 0$, and `Bi2Te3`-class $ZT_{\max} > 1.2$) and 3D Percolation Random-Resistor-Network Composite Electrolyte verifier (exact 3D Kirchhoff nodal conservation $\|A V - b\|_\infty / \|b\|_\infty < 10^{-10}$, exact inflow = outflow current balance $|I_{\text{in}} - I_{\text{out}}| / I_{\text{in}} < 10^{-10}$, strict Wiener bounds $\sigma_{\text{series}} \le \sigma_{\text{eff}} \le \sigma_{\text{parallel}}$ + 3D Hashin-Shtrikman bounds, and strict percolation jump $\sigma_{\text{eff}}(p=0.60) > 10 \cdot \sigma_{\text{eff}}(p=0.15)$ across $p_c \approx 0.3116$).

---

## Measured Silicon Results — v9.0.0 (4-Core x86_64 Intel Xeon AVX2+FMA, `g++ 13.3.0`, CPU Only)

### v21 Semi-Classical Boltzmann Transport Thermoelectric (`Bi2Te3`-class, $E_g = 0.15\text{ eV}$, $\kappa_L = 1.2\text{ W/(m K)}$)
Two-band parabolic + bipolar narrow-gap Onsager solver across $\mu \in [-0.30, +0.50]\text{ eV}$ and $T \in \{300, 450, 600, 750\}\text{ K}$, degenerate metallic Wiedemann-Franz Lorenz check (`mu = 2.0 eV, 300 K`) = **`2.441662e-8`** vs $L_0^{\text{WF}} = 2.443005\times 10^{-8}$ (`rel_err = 5.50e-4 < 1e-3`), and 4-core OpenMP 2D $(\mu, T)$ map sweep (`256 × 16 = 4,096` points) speedup **`2.34x`** (`93.25 ms` scalar $\to$ `39.84 ms` OpenMP, max diff `0.00e+00`):

| Temperature | Peak $ZT$ | Optimal $\mu$ | Seebeck $S$ | Power Factor $S^2\sigma$ | Max Onsager Err | Oracle v9 |
|---|---:|---:|---:|---:|---:|:---:|
| `300 K` | **`1.3508`** | `-0.010 eV` | `-223.8 uV/K` | `12.15 mW/(m·K²)` | `5.72e-12` | PASS |
| `450 K` | **`1.1381`** | `+0.010 eV` | `-178.9 uV/K` | `18.83 mW/(m·K²)` | `7.82e-13` | PASS |
| `600 K` | **`0.8994`** | `+0.030 eV` | `-157.5 uV/K` | `24.18 mW/(m·K²)` | `2.37e-13` | PASS |
| `750 K` | **`0.7570`** | `+0.060 eV` | `-140.7 uV/K` | `29.72 mW/(m·K²)` | `4.53e-13` | PASS |

### v22 AVX2+OpenMP 3D Percolation Random-Resistor-Network Composite Electrolyte (`20×20×20 = 8,000` Nodes)
3D cubic composite ceramic ($\sigma_{\text{high}} = 10.0\text{ mS/cm}$) + polymer ($\sigma_{\text{low}} = 0.05\text{ mS/cm}$) electrolyte solved via padded-SoA AVX2+FMA+OpenMP Jacobi-Preconditioned Conjugate Gradient: **33.56x** percolation conductivity jump across $p_c \approx 0.3116$ ($\sigma(0.60)/\sigma(0.15) = 2.4362 / 0.0726$), 18-solve sweep speedup **`3.54x`** (`198.40 ms` scalar $\to$ `56.05 ms` AVX2+OMP, diff `1.78e-15`):

| $p_{\text{ceramic}}$ (Realized) | $\sigma_{\text{eff}}$ | Wiener Bounds $[\sigma_{\text{ser}}, \sigma_{\text{par}}]$ | Kirchhoff $\|AV-b\|_\infty/\|b\|_\infty$ | Current Balance $|I_{\text{in}}-I_{\text{out}}|/I_{\text{in}}$ | CG Iters | Oracle v9 |
|---|---:|---|---:|---:|---:|:---:|
| `0.15` (`0.152`) | **`0.0726 mS/cm`** | `[0.0589, 1.566]` | `1.19e-14` | `6.28e-14` | `373` | PASS |
| `0.25` (`0.251`) | **`0.1210 mS/cm`** | `[0.0666, 2.543]` | `1.47e-14` | `3.38e-13` | `454` | PASS |
| `0.32` (`0.316`) | **`0.2166 mS/cm`** | `[0.0730, 3.196]` | `1.19e-14` | `2.12e-14` | `440` | PASS |
| `0.45` (`0.452`) | **`0.8607 mS/cm`** | `[0.0909, 4.552]` | `9.21e-15` | `9.39e-14` | `308` | PASS |
| `0.60` (`0.609`) | **`2.4362 mS/cm`** | `[0.1268, 6.107]` | `1.21e-14` | `9.89e-14` | `231` | PASS |
| `0.80` (`0.803`) | **`5.6161 mS/cm`** | `[0.2482, 8.036]` | `1.32e-14` | `4.99e-14` | `195` | PASS |

### Unified Backwards-Compatible C ABI v9 (`lib/libnorthstar_mat.so`) & Zero-Dependency Python SDK (`python/northstar_mat`)
Compiled with `-std=c++20 -O3 -march=native -fopenmp -fPIC -shared -Wall -Wextra -Werror` (0 warnings) exporting **14 stable C ABI symbols** verified E2E via `tests/test_cabi_v5.py` through `tests/test_cabi_v9.py`:
- `ns_mat_version()` $\rightarrow$ `"9.0.0"`
- `ns_mat_abi_version()` $\rightarrow$ `9`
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
- `ns_mat_thermoelectric_bte_v21(...)` $\rightarrow$ `Bi2Te3` Boltzmann Transport Thermoelectric (`ZT = 1.3508`, degenerate Wiedemann-Franz `rel_err = 5.50e-4`)
- `ns_mat_percolation_rrn_v22(...)` $\rightarrow$ AVX2+FMA 3D Percolation RRN Composite Electrolyte (`20×20×20`, `33.56x` jump, `balance < 1e-13`)

---

## Measured Silicon Results — v8.0.0 through v1.0.0 (Preserved & Re-Verified)

- **v19 DFN Spherical-Diffusion + Butler-Volmer Li-Ion Cell (`N_r = 64`):** `0C` OCV err `1.41e-13 V`, `0.5C -> 5C` monotonic polarization (`184.0 -> 166.8 Wh/kg`), 64-pt OpenMP sweep `2.25x`, Oracle v8 PASS.
- **v20 Kubo-Greenwood Optical Conductivity & Kramers-Kronig (`256×256` k-mesh):** Graphene universal plateau `1.00947` (`2.92x`, KK `6.71e-8`, $f$-sum `1.52e-15`), 2D TMD onset `1.490 eV`, Oracle v8 PASS.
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

- **`oracle/md_oracle.hpp` (`ORACLE.sha256`) through `oracle/mat_v8_oracle.hpp` (`ORACLE_V8.sha256`):** Eight preserved bit-exact frozen FP64 references.
- **`oracle/mat_v9_oracle.hpp` (`ORACLE_V9.sha256`):** Frozen v9 FP64 reference (Semi-Classical Boltzmann Transport Thermoelectric Onsager + Wiedemann-Franz verifier and 3D Percolation Random-Resistor-Network Kirchhoff + Wiener/Hashin-Shtrikman verifier).
- **`solvers/v0..v20`:** Preserved v1–v8 engines.
- **`solvers/v21_boltzmann_thermoelectric.hpp`:** Two-band parabolic + bipolar narrow-gap Boltzmann Transport Thermoelectric solver (`Bi2Te3`-class) with composite 8-point Gauss-Legendre band-edge quadrature and 4-core OpenMP 2D $(\mu, T)$ sweep.
- **`solvers/v22_percolation_rrn_3d.hpp`:** Padded-SoA AVX2+FMA+OpenMP Jacobi-Preconditioned Conjugate Gradient 3D Percolation Random-Resistor-Network composite ceramic/polymer electrolyte solver.
- **`cabi/northstar_mat_cabi.h` & `cabi/northstar_mat_cabi.cpp`:** Unified backwards-compatible C ABI v9 compiled to `lib/libnorthstar_mat.so`.
- **`python/northstar_mat/__init__.py`, `tests/test_cabi_v5..v9.py`:** Zero-dependency Python `ctypes` SDK and E2E v5+v6+v7+v8+v9 test suites.
- **`tests/test_oracle.cpp` (16) through `tests/test_v9_oracle.cpp` (20):** 160 positive & adversarial unit tests across all 9 frozen oracles.
- **`bench/bench_mat.cpp`, `bench_mat_v2..v9.cpp`:** Silicon benchmarks writing `results/mat_v1..v9_results.json` (`measured_on_silicon: true`, `gpu_measured: false`).
- **`scripts/build_site.py` & `site/index.html`:** Zero-CDN interactive SVG dashboard showcasing v1 through v9.

## Reproduce All 4 Verification Gates

```bash
./scripts/run_all_gates.sh
```

1. **Gate 1:** `sha256sum -c ORACLE.sha256` through `ORACLE_V9.sha256` (all 9 frozen FP64 oracles)
2. **Gate 2:** `-std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror` build + 160 adversarial oracle tests (v1–v9) + `lib/libnorthstar_mat.so` build + `python3 tests/test_cabi_v5.py` through `test_cabi_v9.py`
3. **Gate 3:** Full silicon benchmarks (`bench_mat` through `bench_mat_v9`) + strict JSON audits (v1–v9) + Zero-CDN `site/index.html` check
4. **Gate 4:** AddressSanitizer + UndefinedBehaviorSanitizer (`-fsanitize=address,undefined`) on all 9 test suites and all 9 `--smoke` benchmarks
