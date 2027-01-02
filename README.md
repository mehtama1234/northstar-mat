# NorthStar-Mat v10.0.0

**Hardware-Verified Ferroelectric Landau-Ginzburg-Devonshire Hysteresis & Piezoelectric Coupling Engine (v23), Solid-State Electrolyte Nernst-Planck-Poisson Space-Charge Layer Engine (v24), Unified C ABI v10 (`libnorthstar_mat.so`) & Zero-Dep Python SDK, Boltzmann Transport Thermoelectrics (v21), 3D Percolation RRN Composite Electrolyte (v22), DFN Li-Ion Fast-Charge Cell (v19), Kubo-Greenwood Optical Conductivity & Kramers-Kronig (v20), Tight-Binding Band Structure & SSH Topology (v17), NEGF Ballistic Quantum Transport (v18), D2Q9 LBM Porous-Electrode Flow, Crystal Phonon Dispersion, 2D Cahn-Hilliard Phase-Field, Rejection-Free BKL KMC, Quantum SCF, CI-NEB Transition-State Barriers, GCMC Nanoporous MOF CO2 Capture, 3D Smooth Ewald Electrostatics, Crystal Elastic Tensors, Multi-Objective Retrosynthesis, Many-Body EAM/MLIP & Drug Discovery Suite (C++20, AVX2+FMA, OpenMP)**

`NorthStar-Mat` is a self-contained, zero-dependency C++20 multi-scale computational materials & condensed-matter physics suite built under a strict **"No Self-Grading"** engineering contract. Every ferroelectric hysteresis branch, piezoelectric strain, Nernst-Planck-Poisson space-charge profile, Onsager thermoelectric integral, 3D Kirchhoff potential field, spherical Li+ diffusion profile, optical conductivity & Kramers-Kronig dielectric pair, Bloch eigenpair, Zak phase, NEGF Dyson Green's function, Landauer transmission, LBM flow field, phonon eigenpair, phase-field trajectory, KMC propensity sum, SCF eigenpair, transition-state saddle, GCMC isotherm, electrostatic sum, elastic stiffness tensor, synthesis pathway, force/virial kernel, NVE/NVT trajectory, and docking score is independently verified against **ten SHA-256 frozen FP64 physics & chemistry oracles**:
- **v1–v9 Oracles (`ORACLE.sha256` through `ORACLE_V9.sha256`):** All nine prior frozen FP64 physics & chemistry references preserved bit-exact.
- **v10 Oracle (`oracle/mat_v10_oracle.hpp`, locked in `ORACLE_V10.sha256`):** Frozen exact FP64 Ferroelectric LGD & Piezoelectric Coupling verifier (equilibrium residual $|\partial F/\partial P| < 10^{-11}$, exact analytical remnant polarization $P_r = \sqrt{-\alpha/\beta}$ and coercive field $E_c = \frac{2}{3\sqrt{3}}|\alpha|\sqrt{|\alpha|/\beta}$ within `< 1%`, hysteresis dissipation positivity $\oint E\,dP > 0$, exact piezoelectric strain $S = s^E T + d E$ residual `< 1e-12`, and 2D Ginzburg domain-wall relaxation) and 1D/2D Solid-State Electrolyte Nernst-Planck-Poisson Space-Charge Layer verifier (discrete Poisson residual $\|\nabla^2 \tilde{\phi} + \tilde{\rho}\|_\infty < 10^{-11}$, exact Gouy-Chapman analytical potential profile & Debye length $\lambda_D$ within `< 1%`, Scharfetter-Gummel zero-flux equilibrium `< 1e-11`, global electroneutrality / Gauss charge-balance residual `< 1e-11`, high-field Bikerman steric saturation, and scalar-vs-AVX2+OpenMP equivalence `< 1e-12`).

---

## Measured Silicon Results — v10.0.0 (4-Core x86_64 Intel Xeon AVX2+FMA, `g++ 13.3.0`, CPU Only)

### v23 Ferroelectric LGD Hysteresis, 2D Domain-Wall TDGL & Piezoelectric Coupling (`PZT-5H`, `BaTiO3`, `HZO`)
Exact Newton-Raphson branch continuation across full P-E cycles (`T = 300 K`, `T_stress = 25 MPa`), 2D `64×16` PZT-5H 180° domain-wall Ginzburg relaxation (`F: 1753.54 -> -494.07`, $\xi = 1.9258$ vs $1.9861\text{ nm}$ exact), and 4-wide AVX2+FMA+OpenMP `(T, E)` parametric sweep (`256 × 512 = 131,072` points) speedup **`4.77x`** (`48.97 ms` scalar $\to$ `10.28 ms` AVX2+OMP, diff `1.11e-16`):

| Material | Remnant $P_r$ | Coercive $E_c$ (err) | Loop Area $W_{\text{loss}}$ | Max $|\partial F/\partial P|$ | Piezo Strain Err | Oracle v10 |
|---|---:|---:|---:|---:|---:|:---:|
| `PZT-5H` | **`0.5035 C/m²`** | `15.76 MV/m` (`0.25%`) | `30.914 MJ/m³` | `3.55e-14` | `0.00e+00` | PASS |
| `BaTiO3` | **`0.2612 C/m²`** | `6.19 MV/m` (`0.25%`) | `6.293 MJ/m³` | `9.77e-15` | `0.00e+00` | PASS |
| `HZO` | **`0.2000 C/m²`** | `77.17 MV/m` (`0.25%`) | `60.132 MJ/m³` | `1.71e-13` | `0.00e+00` | PASS |

### v24 Solid-State Electrolyte Nernst-Planck-Poisson Space-Charge Layer (`LLZO` & `LPSCl`, 1D & 2D)
Damped Newton-Raphson / Scharfetter-Gummel solver in exact Gouy-Chapman limit (`LLZO`: $\lambda_D = 2.0703\text{ nm}$, GC L2 err `3.25e-4`, SG flux `4.44e-16`; `LPSCl`: $\lambda_D = 0.6547\text{ nm}$, GC L2 err `5.67e-4`), 2D `65×32` modulated interface (`pois = 5.33e-14`, `bal = 3.20e-14`), and 4-wide AVX2+FMA+OpenMP `(V, T)` sweep (`32 × 16 = 512` full `N=257` profiles) speedup **`7.96x`** (`173.21 ms` scalar $\to$ `21.76 ms` AVX2+OMP, diff `1.46e-16`):

| LLZO Interface Bias ($\nu = 0.05$) | Surface Charge $\sigma_s$ | Peak $c / c_0$ ($c_{\max} = 40 c_0$) | Poisson $L_\infty$ | Charge Balance | Newton Iters | Oracle v10 |
|---|---:|---:|---:|---:|---:|:---:|
| `0.05 V` | **`0.0140 C/m²`** | `6.14×` | `2.61e-13` | `4.44e-16` | `7` | PASS |
| `0.15 V` | **`0.0598 C/m²`** | `35.88×` | `1.03e-12` | `1.78e-15` | `10` | PASS |
| `0.30 V` | **`0.1150 C/m²`** | `39.99×` | `1.12e-12` | `8.88e-16` | `12` | PASS |
| `0.50 V` | **`0.1629 C/m²`** | `40.00×` | `2.31e-12` | `1.78e-15` | `14` | PASS |
| `0.80 V` | **`0.2159 C/m²`** | `40.00×` | `4.65e-12` | `1.78e-15` | `16` | PASS |

### Unified Backwards-Compatible C ABI v10 (`lib/libnorthstar_mat.so`) & Zero-Dependency Python SDK (`python/northstar_mat`)
Compiled with `-std=c++20 -O3 -march=native -fopenmp -fPIC -shared -Wall -Wextra -Werror` (0 warnings) exporting **16 stable C ABI symbols** verified E2E via `tests/test_cabi_v5.py` through `tests/test_cabi_v10.py`:
- `ns_mat_version()` $\rightarrow$ `"10.0.0"`
- `ns_mat_abi_version()` $\rightarrow$ `10`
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
- `ns_mat_lgd_ferroelectric(...)` $\rightarrow$ Ferroelectric LGD Hysteresis & Piezoelectric Coupling (`PZT-5H`, `BaTiO3`, `HZO`, `|dF/dP| < 1e-11`)
- `ns_mat_nernst_planck_scl(...)` $\rightarrow$ Solid-State Electrolyte Nernst-Planck-Poisson SCL (`LLZO`/`LPSCl`, Gouy-Chapman & Bikerman steric, `pois < 1e-11`)

---

## Measured Silicon Results — v9.0.0 through v1.0.0 (Preserved & Re-Verified)

- **v21 Semi-Classical Boltzmann Transport Thermoelectric (`Bi2Te3`-class):** Peak $ZT = 1.3508$ at `300 K`, degenerate Wiedemann-Franz `rel_err = 5.50e-4`, 4,096-pt OpenMP map `2.34x`, Oracle v9 PASS.
- **v22 3D Percolation RRN Composite Electrolyte (`20×20×20`):** `33.56x` conductivity jump across $p_c \approx 0.3116$, AVX2+OMP `3.54x`, current balance `< 1e-12`, Oracle v9 PASS.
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

- **`oracle/md_oracle.hpp` (`ORACLE.sha256`) through `oracle/mat_v9_oracle.hpp` (`ORACLE_V9.sha256`):** Nine preserved bit-exact frozen FP64 references.
- **`oracle/mat_v10_oracle.hpp` (`ORACLE_V10.sha256`):** Frozen v10 FP64 reference (Ferroelectric LGD hysteresis + 2D domain-wall + piezoelectric verifier and 1D/2D Solid-State Electrolyte Nernst-Planck-Poisson SCL verifier).
- **`solvers/v0..v22`:** Preserved v1–v9 engines.
- **`solvers/v23_ferroelectric_lgd.hpp`:** Ferroelectric LGD hysteresis (`PZT-5H`, `BaTiO3`, `HZO`), 2D domain-wall Ginzburg relaxation, piezoelectric coupling, and 4-wide AVX2+FMA+OpenMP `(T, E)` sweep.
- **`solvers/v24_nernst_planck_scl.hpp`:** 1D/2D Solid-State Electrolyte Nernst-Planck-Poisson Space-Charge Layer (`LLZO`, `LPSCl`), Gouy-Chapman + Bikerman steric saturation, and 4-wide AVX2+FMA+OpenMP `(V, T)` sweep.
- **`cabi/northstar_mat_cabi.h` & `cabi/northstar_mat_cabi.cpp`:** Unified backwards-compatible C ABI v10 compiled to `lib/libnorthstar_mat.so`.
- **`python/northstar_mat/__init__.py`, `tests/test_cabi_v5..v10.py`:** Zero-dependency Python `ctypes` SDK and E2E v5+v6+v7+v8+v9+v10 test suites.
- **`tests/test_oracle.cpp` (16) through `tests/test_v10_oracle.cpp` (20):** 180 positive & adversarial unit tests across all 10 frozen oracles.
- **`bench/bench_mat.cpp`, `bench_mat_v2..v10.cpp`:** Silicon benchmarks writing `results/mat_v1..v10_results.json` (`measured_on_silicon: true`, `gpu_measured: false`).
- **`scripts/build_site.py` & `site/index.html`:** Zero-CDN interactive SVG dashboard showcasing v1 through v10.

## Reproduce All 4 Verification Gates

```bash
./scripts/run_all_gates.sh
```

1. **Gate 1:** `sha256sum -c ORACLE.sha256` through `ORACLE_V10.sha256` (all 10 frozen FP64 oracles)
2. **Gate 2:** `-std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror` build + 180 adversarial oracle tests (v1–v10) + `lib/libnorthstar_mat.so` build + `python3 tests/test_cabi_v5.py` through `test_cabi_v10.py`
3. **Gate 3:** Full silicon benchmarks (`bench_mat` through `bench_mat_v10`) + strict JSON audits (v1–v10) + Zero-CDN `site/index.html` check
4. **Gate 4:** AddressSanitizer + UndefinedBehaviorSanitizer (`-fsanitize=address,undefined`) on all 10 test suites and all 10 `--smoke` benchmarks
