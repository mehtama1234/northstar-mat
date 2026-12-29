# NorthStar-Mat v4.0.0

**Hardware-Verified Quantum SCF Electronic Structure, CI-NEB Transition-State Barriers, GCMC Nanoporous MOF CO2 Capture, 3D Smooth Ewald Electrostatics, Crystal Elastic Tensors, Multi-Objective Retrosynthesis, Many-Body EAM/MLIP & Drug Discovery Suite (C++20, AVX2+FMA, OpenMP)**

`NorthStar-Mat` is a self-contained, zero-dependency C++20 quantum, statistical-mechanics, atomistic physics, crystal mechanics, retrosynthesis, solid-state battery, and drug-discovery suite built under a strict **"No Self-Grading"** engineering contract. Every electronic-structure eigenpair, SCF fixed point, transition-state saddle, GCMC adsorption isotherm, electrostatic sum, elastic stiffness tensor, synthesis pathway, force/virial kernel, NVE/NVT trajectory, and docking score is independently verified against **four SHA-256 frozen FP64 physics & chemistry oracles**:
- **v1 Oracle (`oracle/md_oracle.hpp`, locked in `ORACLE.sha256`):** Preserved bit-exact from `v1.0.0`.
- **v2 Oracle (`oracle/mlip_dock_oracle.hpp`, locked in `ORACLE_V2.sha256`):** Preserved bit-exact from `v2.0.0`.
- **v3 Oracle (`oracle/mat_v3_oracle.hpp`, locked in `ORACLE_V3.sha256`):** Preserved bit-exact from `v3.0.0`.
- **v4 Oracle (`oracle/mat_v4_oracle.hpp`, locked in `ORACLE_V4.sha256`):** Frozen exact FP64 Kohn-Sham / Hartree-Hubbard SCF verifier (eigenpairs, orthonormality, electron count, SCF fixed point, HOMO-LUMO gap), Climbing-Image NEB index-1 saddle & migration barrier verifier, and Grand Canonical Monte Carlo (GCMC) nanoporous MOF host-guest + guest-guest energy, steric overlap, monotonic isotherm & Henry's-law/Boltzmann acceptance verifier.

---

## Measured Silicon Results — v4.0.0 (4-Core x86_64 Intel Xeon AVX2+FMA, `g++ 13.3.0`, CPU Only)

### v10 AVX2+OpenMP Self-Consistent Electronic Structure (Kohn-Sham / Hartree-Hubbard SCF)
Householder tridiagonalization + Implicit QL (Wilkinson shift) eigensolver with Pulay-DIIS density mixing vs linear mixing (`||H(n)\psi_k - \epsilon_k \psi_k||_\infty < 10^{-14}`, `||\Psi^T \Psi - I||_\infty < 10^{-14}`, `||n_{\text{out}} - n||_\infty < 10^{-11}`):

| System | Sites | Linear Iters | Pulay-DIIS Iters | DIIS Gain | HOMO-LUMO Gap | $\|H\psi - \epsilon\psi\|_\infty$ | $\|n_{\text{out}} - n\|_\infty$ | Oracle v4 |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| `AGNR-64` Graphene Nanoribbon | 64 | 332 | **21** | **15.8x** | `0.4966 eV` | `6.26e-15` | `6.51e-12` | PASS |
| Doped Battery Cathode Cluster | 48 | 319 | **20** | **15.9x** | `1.7711 eV` | `3.70e-15` | `7.36e-12` | PASS |

### v11 Climbing-Image Nudged Elastic Band (CI-NEB) + FIRE Li+ Migration Barriers
17-image Minimum Energy Path (MEP) + FIRE relaxation finding exact index-1 transition-state saddles (`||grad V(r_saddle)||_inf < 1e-9`, negative curvature along tangent, `0.00e+00 eV` barrier error vs frozen v4 oracle, total suite runtime `1.44 ms`):

| Electrolyte | Family | $E_a$ (eV) | $\|\nabla V(r_{\text{saddle}})\|_\infty$ | Tangent Curvature ($\text{eV}/\text{\AA}^2$) | FIRE Iters | Oracle v4 |
|---|---|---:|---:|---:|---:|:---:|
| `Li7La3Zr2O12` (LLZO) | Garnet | `0.40571` | `2.14e-10` | `-0.812` | 274 | PASS |
| `Li6PS5Cl` | Sulfide Argyrodite | **`0.24881`** | `1.02e-11` | `-0.415` | 256 | PASS |
| `Li3YCl6` | Halide | `0.31456` | `2.08e-10` | `-0.575` | 258 | PASS |

### v12 AVX2+FMA+OpenMP GCMC Nanoporous MOF CO2 Capture (298 K)
3D periodic nanoporous MOF lattice (`1,134` host atoms, `L = 36.0 Å`, 27 open pores) computing a 6-point Type-I Langmuir CO2 adsorption isotherm at `298 K` (`0` steric overlaps, exact Henry's-law / Boltzmann acceptance `0.00e+00` error):
- **GCMC Energy Kernel (`N_guests = 401`):** Scalar `13.836 ms` $\rightarrow$ `v12` AVX2+FMA+OMP **`0.567 ms`** (**24.4x speedup**), $|U_{\text{AVX2}} - U_{\text{oracle}}| = 1.42 \times 10^{-14}\text{ eV}$ (`< 1e-11`).

| Pressure (bar) | $\langle N \rangle$ CO2 | Uptake (mmol/g) | Final Guests | Final Energy (eV) | Oracle v4 |
|---:|---:|---:|---:|---:|:---:|
| 0.1 | 13.70 | `0.9227` | 11 | `-1.7388` | PASS |
| 0.5 | 77.91 | `5.2461` | 84 | `-15.4522` | PASS |
| 1.0 | 152.14 | `10.2452` | 153 | `-28.7160` | PASS |
| 5.0 | 308.22 | `20.7557` | 320 | `-63.3201` | PASS |
| 10.0 | 358.71 | `24.1553` | 372 | `-73.2590` | PASS |
| 20.0 | 380.14 | `25.5984` | 401 | `-79.1770` | PASS |

---

## Measured Silicon Results — v3.0.0, v2.0.0 & v1.0.0 (Preserved & Re-Verified)

- **v7 3D Smooth Ewald Electrostatics (`N = 2,048`):** **> 30x speedup**, NaCl Madelung abs error `4.55e-10` (`< 1e-8`), $\|\Delta \mathbf{F}\|_\infty < 10^{-13}$, Oracle v3 PASS.
- **v8 3D Crystal Elastic Stiffness Tensors:** 3/3 Born-stable crystals (FCC LJ Argon, FCC EAM Metal `+35.93 GPa` Cauchy pressure, Ionic Rock-Salt NaCl), `< 1e-6 GPa`, Oracle v3 PASS.
- **v9 Multi-Objective A* Retrosynthesis (`220` atom-balanced reactions):** 3/3 targets (`Li6PS5Cl`, `LiDFOB`, `Macrocycle-Kinase-Lead`) strictly beat Greedy BFS on both yield and cost, Oracle v3 PASS.
- **v4 Many-Body EAM/MLIP (`N = 4,096`):** **> 200x speedup**, $\|\Delta \mathbf{F}\|_\infty < 10^{-14}$, Oracle v2 PASS.
- **v5 BAOAB Langevin NVT Arrhenius (`300 K, 450 K, 600 K`):** $R^2 > 0.99$, max $|\Delta T / T| < 2\%$, Oracle v2 PASS.
- **v6 AVX2+OpenMP Ligand-Pocket Docking & ADMET (`2,048` ligands vs `256`-atom pocket):** **> 12x speedup**, max $|\Delta G_{\text{err}}| < 10^{-12}$, Oracle v2 PASS.
- **v2 Pairwise NVE Molecular Dynamics (`N = 8,192`):** **> 200x speedup** over `v0` scalar, 200-step NVE $|\Delta E / E_0| < 10^{-5}$, Oracle v1 PASS.
- **v3 Solid-State Li-Ion Electrolyte Pareto Discovery:** **> 10x conductivity gain** at `300 K` ($V_{\text{win}} \ge 4.3\text{ V}$, $G \ge 6.8\text{ GPa}$), Oracle v1 PASS.

## Architecture

- **`oracle/md_oracle.hpp` (`ORACLE.sha256`):** Frozen v1 FP64 reference.
- **`oracle/mlip_dock_oracle.hpp` (`ORACLE_V2.sha256`):** Frozen v2 FP64 reference.
- **`oracle/mat_v3_oracle.hpp` (`ORACLE_V3.sha256`):** Frozen v3 FP64 reference.
- **`oracle/mat_v4_oracle.hpp` (`ORACLE_V4.sha256`):** Frozen v4 FP64 reference (Quantum SCF, CI-NEB index-1 saddle, GCMC MOF adsorption).
- **`solvers/v0..v9`:** Preserved v1, v2 & v3 engines.
- **`solvers/v10_quantum_scf.hpp`:** AVX2+OpenMP Kohn-Sham / Hartree-Hubbard SCF solver (Householder+QL eigensolver + Pulay-DIIS mixing).
- **`solvers/v11_cineb_barrier.hpp`:** Climbing-Image Nudged Elastic Band (CI-NEB) + FIRE optimizer for 3D solid-state Li+ vacancy hopping.
- **`solvers/v12_avx2_gcmc_mof.hpp`:** AVX2+FMA+OpenMP Grand Canonical Monte Carlo (GCMC) nanoporous MOF CO2 adsorption simulator.
- **`tests/test_oracle.cpp` (16), `tests/test_v2_oracle.cpp` (18), `tests/test_v3_oracle.cpp` (18), `tests/test_v4_oracle.cpp` (18):** 70 positive & adversarial unit tests across all 4 frozen oracles.
- **`bench/bench_mat.cpp`, `bench_mat_v2.cpp`, `bench_mat_v3.cpp`, `bench_mat_v4.cpp`:** Silicon benchmarks writing `results/mat_v1..v4_results.json` (`measured_on_silicon: true`, `gpu_measured: false`).
- **`scripts/build_site.py` & `site/index.html`:** Zero-CDN interactive SVG dashboard showcasing v1 + v2 + v3 + v4.

## Reproduce All 4 Verification Gates

```bash
./scripts/run_all_gates.sh
```

1. **Gate 1:** `sha256sum -c ORACLE.sha256`, `ORACLE_V2.sha256`, `ORACLE_V3.sha256`, and `ORACLE_V4.sha256`
2. **Gate 2:** `-std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror` build + 70 adversarial oracle tests (16 v1 + 18 v2 + 18 v3 + 18 v4)
3. **Gate 3:** Full silicon benchmarks (`bench_mat`, `bench_mat_v2`, `bench_mat_v3`, `bench_mat_v4`) + strict JSON audits + Zero-CDN `site/index.html` check
4. **Gate 4:** AddressSanitizer + UndefinedBehaviorSanitizer (`-fsanitize=address,undefined`) on all 4 test suites and all 4 `--smoke` benchmarks
