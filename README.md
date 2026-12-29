# NorthStar-Mat v6.0.0

**Hardware-Verified D2Q9 Lattice Boltzmann Porous-Electrode Flow, Crystal Phonon Dispersion & Dynamical Matrix, Unified C ABI v6 (`libnorthstar_mat.so`) & Zero-Dep Python SDK, 2D Cahn-Hilliard Phase-Field, Rejection-Free BKL KMC, Quantum SCF, CI-NEB Transition-State Barriers, GCMC Nanoporous MOF CO2 Capture, 3D Smooth Ewald Electrostatics, Crystal Elastic Tensors, Multi-Objective Retrosynthesis, Many-Body EAM/MLIP & Drug Discovery Suite (C++20, AVX2+FMA, OpenMP)**

`NorthStar-Mat` is a self-contained, zero-dependency C++20 mesoscale-fluid, lattice-dynamics, statistical-physics, phase-field, quantum, atomistic, crystal-mechanics, retrosynthesis, solid-state battery, and drug-discovery suite built under a strict **"No Self-Grading"** engineering contract. Every LBM flow field, Darcy permeability, phonon eigenpair, phase-field trajectory, KMC propensity sum, electronic-structure eigenpair, transition-state saddle, GCMC adsorption isotherm, electrostatic sum, elastic stiffness tensor, synthesis pathway, force/virial kernel, NVE/NVT trajectory, and docking score is independently verified against **six SHA-256 frozen FP64 physics & chemistry oracles**:
- **v1 Oracle (`oracle/md_oracle.hpp`, locked in `ORACLE.sha256`):** Preserved bit-exact from `v1.0.0`.
- **v2 Oracle (`oracle/mlip_dock_oracle.hpp`, locked in `ORACLE_V2.sha256`):** Preserved bit-exact from `v2.0.0`.
- **v3 Oracle (`oracle/mat_v3_oracle.hpp`, locked in `ORACLE_V3.sha256`):** Preserved bit-exact from `v3.0.0`.
- **v4 Oracle (`oracle/mat_v4_oracle.hpp`, locked in `ORACLE_V4.sha256`):** Preserved bit-exact from `v4.0.0`.
- **v5 Oracle (`oracle/mat_v5_oracle.hpp`, locked in `ORACLE_V5.sha256`):** Preserved bit-exact from `v5.0.0`.
- **v6 Oracle (`oracle/mat_v6_oracle.hpp`, locked in `ORACLE_V6.sha256`):** Frozen exact FP64 D2Q9 Lattice Boltzmann porous-electrode flow verifier (total fluid mass conservation $|M(T) - M(0)|/M(0) < 10^{-12}$, strict positivity $f_i \ge 0$, exact bounce-back zero solid velocity, analytical Poiseuille parabolic profile $L_2 < 2\times 10^{-2}$, exact Darcy permeability $k = \nu \rho u_{\text{mean}} / F_{\text{body}}$ and tortuosity $\tau \ge 1$) and Crystal Phonon Dispersion verifier (exact Hermitian dynamical matrix $D(q)$ eigenpairs $\|D(q)e_k - \omega_k^2 e_k\|_\infty < 10^{-11}$, dynamic stability $\omega_k^2 \ge -10^{-12}$, exact analytical optical-acoustic band gap $\sqrt{2K/m_{\text{heavy}}} \to \sqrt{2K/m_{\text{light}}}$, and exact acoustic sound velocity $v_s$).

---

## Measured Silicon Results — v6.0.0 (4-Core x86_64 Intel Xeon AVX2+FMA, `g++ 13.3.0`, CPU Only)

### v15 AVX2+FMA+OpenMP D2Q9 BGK Lattice Boltzmann Engine (Poiseuille Channel & Porous Battery Electrode)
Fused single-pass Pull-Stream + AVX2+FMA BGK collision with Guo body forcing and halfway bounce-back (`SoA` `f[9][N]` layout, `1,000` steps, $\tau = 1.0$, $\nu = 1/6$):

| Case | Steps | Scalar | AVX2+FMA+OMP | Speedup | Throughput | Accuracy / Darcy | Mass Err | Oracle v6 |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| Poiseuille `64x32` | 1,000 | `121.06 ms` | **`27.50 ms`** | **4.4x** | `74.5 MLUPS` | `L2 = 6.43e-04` | `1.43e-14` | PASS |
| Poiseuille `128x64` | 1,000 | `535.26 ms` | **`69.21–101.07 ms`** | **5.3–8.0x** | `81–118 MLUPS` | `L2 = 6.34e-03` | `3.67e-15` | PASS |
| Porous Electrode `128x64` ($\phi = 0.653$) | 1,000 | `428.0 ms` | **`76–118 ms`** | **3.6–5.6x** | `70–108 MLUPS` | `k = 2.6558`, $\tau = 1.1274$ | `5.54e-14` | PASS |

### v16 Crystal Phonon Dispersion & Born-Huang Acoustic Sound Velocity (65 Brillouin-Zone $q$-Points)
Exact cancellation-free $2\times 2$ Hermitian dynamical-matrix diagonalization across $q \in [0, \pi/a]$ with zero imaginary soft modes ($\min \omega^2 \ge 0$):

| Crystal | $q$-Points | Sound Velocity $v_s$ | Acoustic Max | Optical Min | Band Gap | Debye $\Theta_D$ | $\|D e - \omega^2 e\|_\infty$ | Oracle v6 |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| `Monatomic-Ar` | 65 | **`1565.54 m/s`** | `8.3274 rad/ps` | `8.3274 rad/ps` | `0.0000 rad/ps` | `63.6 K` | `0.00e+00` | PASS |
| `Diatomic-NaCl` | 65 | **`5431.38 m/s`** | `24.7286 rad/ps` | `30.7086 rad/ps` | **`5.9799 rad/ps`** | `188.9 K` | `3.15e-13` | PASS |
| `Diatomic-LiCl` | 65 | **`5479.38 m/s`** | `23.3144 rad/ps` | `52.6914 rad/ps` | **`29.3770 rad/ps`** | `178.1 K` | `5.75e-13` | PASS |

### Unified Backwards-Compatible C ABI v6 (`lib/libnorthstar_mat.so`) & Zero-Dependency Python SDK (`python/northstar_mat`)
Compiled with `-std=c++20 -O3 -march=native -fopenmp -fPIC -shared -Wall -Wextra -Werror` (0 warnings) exporting **8 stable C ABI symbols** verified E2E via both `tests/test_cabi_v5.py` and `tests/test_cabi_v6.py`:
- `ns_mat_version()` $\rightarrow$ `"6.0.0"`
- `ns_mat_abi_version()` $\rightarrow$ `6`
- `ns_mat_md_step_512(...)` $\rightarrow$ `N = 512` NVE Verlet MD (`rel_energy_drift = 3.57e-06 < 1e-4`)
- `ns_mat_ewald_madelung(...)` $\rightarrow$ NaCl Rock-Salt Madelung `1.7475645951` (`abs_err = 4.55e-10 < 1e-8`)
- `ns_mat_cineb_barrier(...)` $\rightarrow$ Exact index-1 saddles for `LLZO` (`0.40571 eV`), `Li6PS5Cl` (`0.24881 eV`), `Li3YCl6` (`0.31456 eV`)
- `ns_mat_cahn_hilliard_step(...)` $\rightarrow$ In-place AVX2+FMA+OpenMP 2D Cahn-Hilliard evolution (`|mean| < 1e-17`)
- `ns_mat_lbm_poiseuille(...)` $\rightarrow$ AVX2+FMA+OpenMP D2Q9 Poiseuille channel (`L2 = 6.43e-04`, `mass_err = 1.43e-14`, `k = 70.4008`)
- `ns_mat_phonon_dispersion(...)` $\rightarrow$ 1D Monatomic/Diatomic Brillouin-zone phonon dispersion (`Ar`, `NaCl`, `LiCl`, `eig_err < 1e-12`)

---

## Measured Silicon Results — v5.0.0 through v1.0.0 (Preserved & Re-Verified)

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

- **`oracle/md_oracle.hpp` (`ORACLE.sha256`):** Frozen v1 FP64 reference.
- **`oracle/mlip_dock_oracle.hpp` (`ORACLE_V2.sha256`):** Frozen v2 FP64 reference.
- **`oracle/mat_v3_oracle.hpp` (`ORACLE_V3.sha256`):** Frozen v3 FP64 reference.
- **`oracle/mat_v4_oracle.hpp` (`ORACLE_V4.sha256`):** Frozen v4 FP64 reference.
- **`oracle/mat_v5_oracle.hpp` (`ORACLE_V5.sha256`):** Frozen v5 FP64 reference.
- **`oracle/mat_v6_oracle.hpp` (`ORACLE_V6.sha256`):** Frozen v6 FP64 reference (D2Q9 LBM porous-electrode flow & crystal phonon dispersion).
- **`solvers/v0..v14`:** Preserved v1–v5 engines.
- **`solvers/v15_lbm_porous_electrode.hpp`:** Fused AVX2+FMA+OpenMP D2Q9 BGK Lattice Boltzmann Poiseuille & porous battery-electrode engine.
- **`solvers/v16_phonon_dispersion.hpp`:** 1D Monatomic & Diatomic crystal phonon dispersion and Born-Huang sound-velocity engine.
- **`cabi/northstar_mat_cabi.h` & `cabi/northstar_mat_cabi.cpp`:** Unified backwards-compatible C ABI v6 compiled to `lib/libnorthstar_mat.so`.
- **`python/northstar_mat/__init__.py`, `tests/test_cabi_v5.py`, `tests/test_cabi_v6.py`:** Zero-dependency Python `ctypes` SDK and E2E v5+v6 test suites.
- **`tests/test_oracle.cpp` (16), `test_v2_oracle.cpp` (18), `test_v3_oracle.cpp` (18), `test_v4_oracle.cpp` (18), `test_v5_oracle.cpp` (16), `test_v6_oracle.cpp` (18):** 104 positive & adversarial unit tests across all 6 frozen oracles.
- **`bench/bench_mat.cpp`, `bench_mat_v2..v6.cpp`:** Silicon benchmarks writing `results/mat_v1..v6_results.json` (`measured_on_silicon: true`, `gpu_measured: false`).
- **`scripts/build_site.py` & `site/index.html`:** Zero-CDN interactive SVG dashboard showcasing v1 + v2 + v3 + v4 + v5 + v6.

## Reproduce All 4 Verification Gates

```bash
./scripts/run_all_gates.sh
```

1. **Gate 1:** `sha256sum -c ORACLE.sha256` through `ORACLE_V6.sha256` (all 6 frozen FP64 oracles)
2. **Gate 2:** `-std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror` build + 104 adversarial oracle tests (v1–v6) + `lib/libnorthstar_mat.so` build + `python3 tests/test_cabi_v5.py` & `python3 tests/test_cabi_v6.py`
3. **Gate 3:** Full silicon benchmarks (`bench_mat` through `bench_mat_v6`) + strict JSON audits (v1–v6) + Zero-CDN `site/index.html` check
4. **Gate 4:** AddressSanitizer + UndefinedBehaviorSanitizer (`-fsanitize=address,undefined`) on all 6 test suites and all 6 `--smoke` benchmarks
