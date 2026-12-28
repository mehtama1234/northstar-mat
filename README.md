# NorthStar-Mat v1.0.0

**Hardware-Verified Atomistic Molecular Dynamics & Solid-State Li-Ion Battery Electrolyte Optimizer (C++20, AVX2+FMA, OpenMP)**

`NorthStar-Mat` is a self-contained, zero-dependency C++20 atomistic physics engine and solid-state battery electrolyte discovery suite built under a strict **"No Self-Grading"** engineering contract. Every force kernel, NVE trajectory, and electrolyte formulation is independently verified against a SHA-256 frozen FP64 brute-force physics oracle (`oracle/md_oracle.hpp`, locked in `ORACLE.sha256`).

## Measured Silicon Results (4-Core x86_64 Intel Xeon AVX2+FMA, `g++ 13.3.0`, CPU Only)

| Atoms ($N$) | Box $L$ | `v0` Scalar $O(N^2)$ | `v1` Cell-List | `v2` AVX2+OMP NVE | Speedup (`v2` vs `v0`) | $\|\mathbf{F}_{v2} - \mathbf{F}_{\text{oracle}}\|_\infty$ | 200-Step NVE $|\Delta E / E_0|$ | Oracle |
|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 512 | 28.80 Å | 2.545 ms | 1.174 ms | 0.168 ms/step | **15.1x** | `2.84e-16` | `6.32e-06` | PASS |
| 2,048 | 45.72 Å | 43.388 ms | 3.975 ms | 0.459 ms/step | **94.5x** | `2.50e-16` | `2.76e-06` | PASS |
| 8,192 | 72.57 Å | 594.151 ms | 15.583 ms | 1.694 ms/step | **350.7x** | `2.74e-16` | `4.71e-06` | PASS |

### Solid-State Li-Ion Electrolyte Pareto Discovery (`v3`)
- **Evaluations:** 197 3D MD trajectories (1,128 ms total, 185 Oracle-verified feasible, **25 Pareto frontier points**)
- **Baseline Garnet:** $\sigma = 0.735\text{ mS/cm}$, $V_{\text{win}} = 5.194\text{ V}$, $G = 13.534\text{ GPa}$, $D_{\text{Li}}(300\text{ K}) = 1.16 \times 10^{-8}\text{ cm}^2/\text{s}$
- **Evolved Superionic Best Conductivity:** $\sigma = 9.960\text{ mS/cm}$ (**13.56x gain**), $V_{\text{win}} = 4.359\text{ V} \ge 4.3\text{ V}$, $G = 8.667\text{ GPa} \ge 6.8\text{ GPa}$ (Monroe-Newman dendrite suppression)
- **Evolved High-Voltage Boundary:** $V_{\text{win}} = 5.510\text{ V}$, $\sigma = 0.713\text{ mS/cm}$, $G = 19.687\text{ GPa}$

## Architecture

- **`oracle/md_oracle.hpp` (`ORACLE.sha256`):** Frozen exact FP64 $O(N^2)$ minimum-image PBC reference for Shifted-Force Lennard-Jones 12-6 + Shifted-Force Screened Coulomb (Yukawa/Wolf). Verifies force $L_\infty$ (`< 1e-11`), relative potential energy (`< 1e-12`), Newton's 3rd law (`< 1e-11`), central finite-difference gradient (`< 1e-6`), NVE energy drift (`< 1e-4`), linear momentum conservation (`< 1e-11`), and solid-state electrolyte constraints ($V \ge 4.3\text{ V}$, $G \ge 6.8\text{ GPa}$, $D_{\text{Li}} > 0$, exact Nernst-Einstein $\sigma$).
- **`solvers/v0_scalar_allpairs.hpp`:** Scalar FP64 $O(N^2)$ reference baseline.
- **`solvers/v1_cell_list.hpp`:** 3D Cell-Linked-List $O(N)$ half-shell 13-neighbor Newton's 3rd law solver.
- **`solvers/v2_avx2_omp_md.hpp`:** 4-wide FP64 AVX2+FMA+OpenMP Verlet Neighbor-List MD engine with branchless Cody-Waite degree-12 `exp_pd_avx2` (`< 1e-15` relative error) and automatic skin displacement rebuilds.
- **`solvers/v3_battery_electrolyte_opt.hpp`:** 3D Li+ lattice MD diffusion engine (`MSD(t)` $\to$ Einstein $D_{\text{Li}}$ $\to$ Nernst-Einstein $\sigma$) coupled with an NSGA-style evolutionary Pareto optimizer.
- **`tests/test_oracle.cpp`:** 16 adversarial & positive unit tests validating the frozen oracle.
- **`bench/bench_mat.cpp`:** Silicon benchmark & JSON emitter (`results/mat_v1_results.json`, `measured_on_silicon: true`, `gpu_measured: false`).
- **`scripts/build_site.py` & `site/index.html`:** Zero-CDN interactive SVG dashboard (MSD curves + clickable Pareto frontier).

## Reproduce All 4 Verification Gates

```bash
./scripts/run_all_gates.sh
```

1. **Gate 1:** `sha256sum -c ORACLE.sha256` (Oracle integrity lock)
2. **Gate 2:** `-std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror` build + 16 adversarial oracle tests
3. **Gate 3:** Full silicon benchmark (`N=512, 2048, 8192` + `v3` Pareto optimization) + JSON audit + Zero-CDN `site/index.html` check
4. **Gate 4:** AddressSanitizer + UndefinedBehaviorSanitizer (`-fsanitize=address,undefined`) on `test_oracle` and `bench_mat --smoke`
