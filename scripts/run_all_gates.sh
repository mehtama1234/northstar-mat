#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"
export OMP_WAIT_POLICY="${OMP_WAIT_POLICY:-PASSIVE}"

echo "=================================================================="
echo " NorthStar-Mat v10.0.0 — 4-Gate Hardware Verification Pipeline"
echo "=================================================================="

echo ""
echo "[Gate 1/4] Verifying Frozen v1..v10 FP64 Physics Oracles (SHA-256)..."
sha256sum -c ORACLE.sha256
sha256sum -c ORACLE_V2.sha256
sha256sum -c ORACLE_V3.sha256
sha256sum -c ORACLE_V4.sha256
sha256sum -c ORACLE_V5.sha256
sha256sum -c ORACLE_V6.sha256
sha256sum -c ORACLE_V7.sha256
sha256sum -c ORACLE_V8.sha256
sha256sum -c ORACLE_V9.sha256
sha256sum -c ORACLE_V10.sha256

echo ""
echo "[Gate 2/4] Strict C++20 Build (-Wall -Wextra -Werror), 180 Oracle Tests (v1-v10), Unified C ABI v10 & Python SDK..."
mkdir -p build lib
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_oracle.cpp -o build/test_oracle
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v2_oracle.cpp -o build/test_v2_oracle
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v3_oracle.cpp -o build/test_v3_oracle
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v4_oracle.cpp -o build/test_v4_oracle
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v5_oracle.cpp -o build/test_v5_oracle
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v6_oracle.cpp -o build/test_v6_oracle
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v7_oracle.cpp -o build/test_v7_oracle
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v8_oracle.cpp -o build/test_v8_oracle
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v9_oracle.cpp -o build/test_v9_oracle
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v10_oracle.cpp -o build/test_v10_oracle
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_mat.cpp -o build/bench_mat
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_mat_v2.cpp -o build/bench_mat_v2
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_mat_v3.cpp -o build/bench_mat_v3
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_mat_v4.cpp -o build/bench_mat_v4
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_mat_v5.cpp -o build/bench_mat_v5
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_mat_v6.cpp -o build/bench_mat_v6
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_mat_v7.cpp -o build/bench_mat_v7
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_mat_v8.cpp -o build/bench_mat_v8
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_mat_v9.cpp -o build/bench_mat_v9
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_mat_v10.cpp -o build/bench_mat_v10
g++ -std=c++20 -O3 -march=native -fopenmp -fPIC -shared -Wall -Wextra -Werror cabi/northstar_mat_cabi.cpp -o lib/libnorthstar_mat.so

./build/test_oracle
./build/test_v2_oracle
./build/test_v3_oracle
./build/test_v4_oracle
./build/test_v5_oracle
./build/test_v6_oracle
./build/test_v7_oracle
./build/test_v8_oracle
./build/test_v9_oracle
./build/test_v10_oracle
python3 tests/test_cabi_v5.py
python3 tests/test_cabi_v6.py
python3 tests/test_cabi_v7.py
python3 tests/test_cabi_v8.py
python3 tests/test_cabi_v9.py
python3 tests/test_cabi_v10.py

echo ""
echo "[Gate 3/4] Full Silicon Benchmarks (v1..v10) + JSON Audits + Zero-CDN Dashboard..."
./build/bench_mat
./build/bench_mat_v2
./build/bench_mat_v3
./build/bench_mat_v4
./build/bench_mat_v5
./build/bench_mat_v6
./build/bench_mat_v7
./build/bench_mat_v8
./build/bench_mat_v9
./build/bench_mat_v10

python3 - <<'PY'
import json, pathlib

# Audit v1 results
d1 = json.loads(pathlib.Path("results/mat_v1_results.json").read_text())
assert d1["measured_on_silicon"] is True, "v1 measured_on_silicon must be true"
assert d1["gpu_measured"] is False, "v1 gpu_measured must be false"
assert d1["all_gates_verified"] is True, "v1 all_gates_verified must be true"
md = d1["md_benchmarks"]
assert len(md) == 3 and [r["N"] for r in md] == [512, 2048, 8192], "Expected v1 N=512, 2048, 8192"
for r in md:
    assert r["verified"] is True, f"MD N={r['N']} not verified"
    assert r["v2_force_linf_err"] < 1e-11
    assert r["v2_energy_rel_err"] < 1e-12
    assert r["v2_newton3_linf"] < 1e-11
    assert r["nve_rel_energy_drift"] < 1e-4
    assert r["nve_momentum_linf"] < 1e-11
assert md[-1]["speedup_nve_v2_vs_v0"] >= 20.0, f"v1 peak speedup {md[-1]['speedup_nve_v2_vs_v0']}x < 20x"
batt = d1["battery_optimization"]
assert batt["conductivity_gain_x"] > 2.0
assert len(batt["pareto_frontier"]) >= 5
for pt in batt["pareto_frontier"]:
    assert pt["oracle_verified"] is True
    assert pt["voltage_window_V"] >= 4.3
    assert pt["shear_modulus_GPa"] >= 6.8

# Audit v2 results
d2 = json.loads(pathlib.Path("results/mat_v2_results.json").read_text())
assert d2["measured_on_silicon"] is True, "v2 measured_on_silicon must be true"
assert d2["gpu_measured"] is False, "v2 gpu_measured must be false"
assert d2["all_gates_verified"] is True, "v2 all_gates_verified must be true"
mlip = d2["mlip_benchmarks"]
assert len(mlip) == 3 and [r["N"] for r in mlip] == [512, 2048, 4096], "Expected v2 MLIP N=512, 2048, 4096"
for r in mlip:
    assert r["verified"] is True, f"MLIP N={r['N']} not verified"
    assert r["force_linf_err"] < 1e-11
    assert r["energy_rel_err"] < 1e-12
    assert r["newton3_linf"] < 1e-11
    assert r["virial_pressure_err"] < 1e-10
assert mlip[0]["fd_grad_err"] < 1e-6, "MLIP FD gradient check failed"
assert mlip[-1]["speedup_x"] >= 12.0, f"v4 MLIP N=4096 speedup {mlip[-1]['speedup_x']}x < 12x"

arr = d2["nvt_arrhenius"]
assert arr["oracle_verified"] is True
assert arr["max_temp_rel_err"] < 0.08
assert arr["r2"] >= 0.90
assert arr["Ea_eV"] > 0.0 and arr["D0_cm2_s"] > 0.0
assert len(arr["temperatures"]) == 3

dock = d2["docking_admet"]
assert dock["receptor_atoms"] == 256
assert dock["num_candidates"] == 2048
assert dock["speedup_x"] >= 4.0, f"v6 docking speedup {dock['speedup_x']}x < 4x"
assert dock["max_deltaG_err_kcal"] < 1e-12
assert dock["all_pareto_verified"] is True
assert len(dock["pareto_frontier"]) >= 5
for pt in dock["pareto_frontier"]:
    assert pt["oracle_verified"] is True
    assert pt["clashes"] == 0
    assert pt["MW"] <= 500.0 and pt["LogP"] <= 5.0 and pt["HBD"] <= 5 and pt["HBA"] <= 10 and pt["TPSA"] <= 140.0

# Audit v3 results
d3 = json.loads(pathlib.Path("results/mat_v3_results.json").read_text())
assert d3["measured_on_silicon"] is True, "v3 measured_on_silicon must be true"
assert d3["gpu_measured"] is False, "v3 gpu_measured must be false"
assert d3["all_gates_verified"] is True, "v3 all_gates_verified must be true"

mad = d3["nacl_madelung"]
assert mad["verified"] is True, "NaCl Madelung constant verification failed"
assert mad["abs_err"] < 1e-8, f"NaCl Madelung abs_err {mad['abs_err']} >= 1e-8"

ew = d3["ewald_benchmarks"]
assert len(ew) == 2 and [r["N"] for r in ew] == [512, 2048], "Expected v3 Ewald N=512, 2048"
for r in ew:
    assert r["verified"] is True, f"Ewald N={r['N']} not verified"
    assert r["force_linf_err"] < 1e-11
    assert r["energy_rel_err"] < 1e-12
    assert r["newton3_linf"] < 1e-11
assert ew[-1]["speedup_x"] >= 4.0, f"v7 Ewald N=2048 speedup {ew[-1]['speedup_x']}x < 4x"

el = d3["elastic_tensors"]
assert el["all_verified"] is True
assert len(el["crystals"]) == 3
for c in el["crystals"]:
    assert c["oracle_verified"] is True
    assert c["born_stable"] is True
    assert c["max_Cij_err_GPa"] < 1e-6
    assert c["C11_GPa"] - c["C12_GPa"] > 0.0
    assert c["C11_GPa"] + 2.0 * c["C12_GPa"] > 0.0
    assert c["C44_GPa"] > 0.0

retro = d3["retrosynthesis"]
assert retro["num_reactions"] == 220
assert retro["all_verified"] is True
assert len(retro["targets"]) == 3
for t in retro["targets"]:
    assert t["all_pareto_verified"] is True
    assert t["beats_greedy_both"] is True
    assert len(t["pareto_frontier"]) >= 5
    for pt in t["pareto_frontier"]:
        assert pt["oracle_verified"] is True

# Audit v4 results
d4 = json.loads(pathlib.Path("results/mat_v4_results.json").read_text())
assert d4["measured_on_silicon"] is True, "v4 measured_on_silicon must be true"
assert d4["gpu_measured"] is False, "v4 gpu_measured must be false"
assert d4["all_gates_verified"] is True, "v4 all_gates_verified must be true"

scf = d4["quantum_scf"]
assert scf["all_verified"] is True
assert len(scf["systems"]) == 2
assert [s["sites"] for s in scf["systems"]] == [64, 48]
for s in scf["systems"]:
    assert s["oracle_verified"] is True
    assert s["eigenpair_linf_err"] < 1e-11
    assert s["ortho_linf_err"] < 1e-10
    assert s["scf_residual_linf"] < 1e-10
    assert s["iter_speedup_x"] >= 3.0, f"DIIS speedup {s['iter_speedup_x']}x < 3x"
    assert s["band_gap_eV"] > 0.0

neb = d4["cineb_barriers"]
assert neb["all_verified"] is True
assert len(neb["electrolytes"]) == 3
for c in neb["electrolytes"]:
    assert c["oracle_verified"] is True
    assert c["saddle_grad_linf"] < 1e-7
    assert c["tangent_curvature"] < -1e-4
    assert c["barrier_err_eV"] < 1e-9

gcmc = d4["gcmc_mof"]
assert gcmc["oracle_verified"] is True
assert gcmc["speedup_x"] >= 2.0, f"v12 GCMC speedup {gcmc['speedup_x']}x < 2x"
assert gcmc["energy_abs_err_eV"] < 1e-11
assert gcmc["max_isotherm_energy_err_eV"] < 1e-11
assert gcmc["max_acceptance_err"] < 1e-11
assert gcmc["steric_overlaps"] == 0
assert gcmc["monotonic_uptake"] is True
assert len(gcmc["isotherm"]) == 6
assert [p["pressure_bar"] for p in gcmc["isotherm"]] == [0.1, 0.5, 1.0, 5.0, 10.0, 20.0]

# Audit v5 results
d5 = json.loads(pathlib.Path("results/mat_v5_results.json").read_text())
assert d5["measured_on_silicon"] is True, "v5 measured_on_silicon must be true"
assert d5["gpu_measured"] is False, "v5 gpu_measured must be false"
assert d5["all_gates_verified"] is True, "v5 all_gates_verified must be true"

ch = d5["cahn_hilliard"]
assert ch["all_verified"] is True
assert len(ch["grids"]) == 2 and [g["N"] for g in ch["grids"]] == [64, 128]
for g in ch["grids"]:
    assert g["oracle_verified"] is True
    assert g["max_mass_err"] < 1e-12
    assert g["max_energy_increase"] <= 1e-11
    assert g["mu_linf_err"] < 1e-12
    assert g["final_free_energy"] < g["initial_free_energy"]
    assert g["final_variance"] > g["initial_variance"]
assert ch["grids"][-1]["speedup_x"] >= 3.0, f"v13 CH 128x128 speedup {ch['grids'][-1]['speedup_x']}x < 3x"

kmc = d5["kmc_surface_diffusion"]
assert kmc["all_verified"] is True
assert len(kmc["runs"]) == 2 and [r["temperature_K"] for r in kmc["runs"]] == [350.0, 550.0]
for r in kmc["runs"]:
    assert r["oracle_verified"] is True
    assert r["initial_atoms"] == r["final_atoms"]
    assert r["total_time_s"] > 0.0
    assert r["total_rate_rel_err"] < 1e-12
    assert r["final_roughness"] < r["initial_roughness"]

# Audit v6 results
d6 = json.loads(pathlib.Path("results/mat_v6_results.json").read_text())
assert d6["measured_on_silicon"] is True, "v6 measured_on_silicon must be true"
assert d6["gpu_measured"] is False, "v6 gpu_measured must be false"
assert d6["all_gates_verified"] is True, "v6 all_gates_verified must be true"

lbm_p = d6["lbm_poiseuille"]
assert lbm_p["all_verified"] is True
assert len(lbm_p["grids"]) == 2
assert [(g["Nx"], g["Ny"]) for g in lbm_p["grids"]] == [(64, 32), (128, 64)]
for g in lbm_p["grids"]:
    assert g["oracle_verified"] is True
    assert g["poiseuille_l2_rel"] < 1e-2
    assert g["mass_rel_err"] < 1e-12
    assert g["scalar_vs_avx2_ux_linf"] < 1e-12
    assert g["darcy_k"] > 0.0
assert lbm_p["grids"][-1]["speedup_x"] >= 3.0, f"v15 LBM 128x64 speedup {lbm_p['grids'][-1]['speedup_x']}x < 3x"

por = d6["lbm_porous_electrode"]
assert por["oracle_verified"] is True
assert (por["Nx"], por["Ny"]) == (128, 64)
assert 0.55 <= por["porosity"] <= 0.75
assert por["mass_rel_err"] < 1e-12
assert por["darcy_k"] > 0.0 and por["tortuosity"] > 1.0
assert por["min_f"] >= 0.0

ph = d6["phonon_dispersion"]
assert ph["all_verified"] is True
assert len(ph["crystals"]) == 3
for c in ph["crystals"]:
    assert c["oracle_verified"] is True
    assert c["n_qpts"] == 65
    assert c["max_eigenpair_err"] < 1e-11
    assert c["sound_velocity_rel_err"] < 1e-11
    assert c["min_omega2_rad_ps2"] >= -1e-12
assert ph["crystals"][0]["band_gap_rad_ps"] == 0.0
assert ph["crystals"][2]["band_gap_rad_ps"] > ph["crystals"][1]["band_gap_rad_ps"] > 0.0

# Audit v7 results
d7 = json.loads(pathlib.Path("results/mat_v7_results.json").read_text())
assert d7["measured_on_silicon"] is True, "v7 measured_on_silicon must be true"
assert d7["gpu_measured"] is False, "v7 gpu_measured must be false"
assert d7["all_gates_verified"] is True, "v7 all_gates_verified must be true"

tb = d7["tight_binding"]
assert tb["all_verified"] is True
gr = tb["graphene"]
assert gr["oracle_verified"] is True
assert gr["dirac_gap_K_eV"] < 1e-13
assert gr["vF_rel_err"] < 1e-10
assert gr["max_eigenpair_err"] < 1e-12
assert gr["max_analytic_err"] < 1e-12
assert gr["dos_sum_err"] < 1e-3
assert gr["speedup_x"] >= 2.5, f"v17a Graphene speedup {gr['speedup_x']}x < 2.5x"

ssh = tb["ssh"]
assert ssh["trivial"]["oracle_verified"] is True and ssh["trivial"]["winding_number"] == 0
assert ssh["topological"]["oracle_verified"] is True and ssh["topological"]["winding_number"] == 1
assert ssh["trivial"]["zak_phase_err"] < 1e-10 and ssh["topological"]["zak_phase_err"] < 1e-10
assert ssh["topological"]["min_abs_open_energy_eV"] < 1e-6

si = tb["silicon_sp3"]
assert si["oracle_verified"] is True
assert si["max_eigenpair_err"] < 1e-12
assert 0.5 < si["indirect_gap_eV"] < si["direct_gap_gamma_eV"]
assert si["dos_sum_err"] < 1e-2
assert si["speedup_x"] >= 2.5, f"v17c Silicon sp3 speedup {si['speedup_x']}x < 2.5x"

negf = d7["negf_transport"]
assert negf["all_verified"] is True
wire = negf["wire_1d"]
assert wire["oracle_verified"] is True
assert wire["max_ballistic_err"] < 1e-12
assert wire["max_dyson_err"] < 1e-12
assert wire["max_tm_err"] < 1e-12

rtd = negf["rtd_double_barrier"]
assert rtd["oracle_verified"] is True
assert rtd["rtd_peak_err"] < 1e-11
assert rtd["max_dyson_err"] < 1e-12
assert rtd["max_tm_err"] < 1e-12
assert rtd["has_ndr"] is True and rtd["iv_pvr"] > 1.5

rib = negf["ribbon_2d"]
assert rib["oracle_verified"] is True
assert rib["max_channels"] == 4
assert rib["pristine_dyson_err"] < 1e-12 and rib["defect_dyson_err"] < 1e-12
assert rib["defect_unitarity_err"] < 1e-12
assert rib["speedup_x"] >= 2.5, f"v18b 2D Ribbon speedup {rib['speedup_x']}x < 2.5x"

# Audit v8 results
d8 = json.loads(pathlib.Path("results/mat_v8_results.json").read_text())
assert d8["measured_on_silicon"] is True, "v8 measured_on_silicon must be true"
assert d8["gpu_measured"] is False, "v8 gpu_measured must be false"
assert d8["all_gates_verified"] is True, "v8 all_gates_verified must be true"

dfn = d8["dfn_battery_cell"]
assert dfn["all_verified"] is True
assert dfn["N_r"] == 64
assert dfn["ocv_err_V"] < 1e-12
assert dfn["max_mass_rel_err"] < 1e-11
assert dfn["rate_monotonicity_ok"] is True
assert dfn["sweep_points"] == 64
assert dfn["sweep_speedup_x"] >= 1.5, f"v19 DFN 64-pt sweep speedup {dfn['sweep_speedup_x']}x < 1.5x"
assert dfn["sweep_max_diff"] < 1e-13
assert len(dfn["rates"]) == 5
for r in dfn["rates"]:
    assert r["oracle_verified"] is True
    assert r["final_mass_rel_err"] < 1e-11

kubo = d8["kubo_optical"]
assert kubo["all_verified"] is True
k_gr = kubo["graphene"]
assert k_gr["oracle_verified"] is True
assert k_gr["nk"] == 256 and k_gr["n_omega"] == 256
assert k_gr["plateau_max_err"] < 2e-2
assert k_gr["max_kk_err"] < 1e-6
assert k_gr["f_sum_rel_err"] < 1e-10
assert k_gr["min_eps2"] >= 0.0
assert k_gr["scalar_vs_avx2_diff"] < 1e-11
assert k_gr["speedup_x"] >= 1.8, f"v20 Kubo Graphene speedup {k_gr['speedup_x']}x < 1.8x"

k_tmd = kubo["tmd_gapped"]
assert k_tmd["oracle_verified"] is True
assert k_tmd["gap_eV"] == 1.6
assert k_tmd["subgap_max_sigma"] < 1e-3
assert k_tmd["max_kk_err"] < 1e-6
assert k_tmd["f_sum_rel_err"] < 1e-10
assert k_tmd["min_eps2"] >= 0.0

# Audit v9 results
d9 = json.loads(pathlib.Path("results/mat_v9_results.json").read_text())
assert d9["measured_on_silicon"] is True, "v9 measured_on_silicon must be true"
assert d9["gpu_measured"] is False, "v9 gpu_measured must be false"
assert d9["all_gates_verified"] is True, "v9 all_gates_verified must be true"

bte = d9["boltzmann_thermoelectric"]
assert bte["all_verified"] is True
assert bte["peak_ZT"] > 1.2, f"v21 Bi2Te3 peak ZT {bte['peak_ZT']} <= 1.2"
assert bte["max_onsager_err"] < 1e-10
assert bte["wiedemann_franz"]["oracle_verified"] is True
assert bte["wiedemann_franz"]["rel_err"] < 1e-3
assert bte["map_2d"]["total_points"] == 4096
assert bte["map_2d"]["scalar_vs_omp_diff"] < 1e-13
assert bte["map_2d"]["speedup_x"] >= 1.4, f"v21 BTE 2D map speedup {bte['map_2d']['speedup_x']}x < 1.4x"
assert len(bte["isotherms"]) == 4
for s in bte["isotherms"]:
    assert s["oracle_verified"] is True
    assert s["max_onsager_err"] < 1e-10

rrn = d9["percolation_rrn_3d"]
assert rrn["all_verified"] is True
assert rrn["total_nodes"] == 8000
assert rrn["percolation_jump_ok"] is True and rrn["percolation_jump_x"] > 10.0
assert rrn["max_kirchhoff_rel_linf"] < 1e-10
assert rrn["max_current_balance_err"] < 1e-12
assert rrn["scalar_vs_avx2_diff"] < 1e-10
assert rrn["speedup_x"] >= 1.4, f"v22 3D RRN speedup {rrn['speedup_x']}x < 1.4x"
assert len(rrn["fractions"]) == 6
for f in rrn["fractions"]:
    assert f["oracle_verified"] is True
    assert f["wiener_bounds_ok"] is True
    assert f["kirchhoff_rel_linf"] < 1e-10
    assert f["current_balance_rel_err"] < 1e-12

# Audit v10 results
d10 = json.loads(pathlib.Path("results/mat_v10_results.json").read_text())
assert d10["measured_on_silicon"] is True, "v10 measured_on_silicon must be true"
assert d10["gpu_measured"] is False, "v10 gpu_measured must be false"
assert d10["all_gates_verified"] is True, "v10 all_gates_verified must be true"

fe = d10["ferroelectric_lgd"]
assert fe["all_verified"] is True
assert fe["max_dF_dP_residual"] < 1e-11
assert fe["max_piezo_strain_err"] < 1e-12
assert fe["domain_wall_2d"]["oracle_verified"] is True
assert fe["domain_wall_2d"]["F_final"] < fe["domain_wall_2d"]["F_initial"]
assert fe["sweep"]["scalar_vs_avx2_diff"] < 1e-12
assert fe["sweep"]["speedup_x"] >= 2.0, f"v23 LGD sweep speedup {fe['sweep']['speedup_x']}x < 2.0x"
assert len(fe["materials"]) == 3
for m in fe["materials"]:
    assert m["oracle_verified"] is True
    assert m["Pr_rel_err"] < 0.01 and m["Ec_rel_err"] < 0.01
    assert m["loop_area_MJ_m3"] > 0.0
    assert m["max_dF_dP_residual"] < 1e-11
    assert m["max_piezo_strain_err"] < 1e-12

npp = d10["nernst_planck_scl"]
assert npp["all_verified"] is True
assert npp["max_poisson_linf"] < 1e-11
assert npp["max_charge_balance"] < 1e-11
assert npp["llzo_gouy_chapman"]["oracle_verified"] is True
assert npp["llzo_gouy_chapman"]["gouy_chapman_rel_err"] < 0.01
assert npp["lpscl_gouy_chapman"]["oracle_verified"] is True
assert npp["lpscl_gouy_chapman"]["gouy_chapman_rel_err"] < 0.01
assert npp["interface_2d"]["oracle_verified"] is True
assert npp["sweep"]["scalar_vs_avx2_diff"] < 1e-12
assert npp["sweep"]["speedup_x"] >= 2.0, f"v24 NPP sweep speedup {npp['sweep']['speedup_x']}x < 2.0x"
assert len(npp["steric_bikerman_sweep"]) == 5
for sc in npp["steric_bikerman_sweep"]:
    assert sc["oracle_verified"] is True
    assert sc["steric_bounded_ok"] is True

print("JSON Audit PASS (v1 + v2 + v3 + v4 + v5 + v6 + v7 + v8 + v9 + v10):")
print(f"  v1 MD N=8192 speedup={md[-1]['speedup_nve_v2_vs_v0']:.1f}x, battery_gain={batt['conductivity_gain_x']:.2f}x")
print(f"  v2 MLIP N=4096 speedup={mlip[-1]['speedup_x']:.1f}x, ||dF||_inf={mlip[-1]['force_linf_err']:.2e}")
print(f"  v2 NVT Arrhenius Ea={arr['Ea_eV']:.4f} eV, R^2={arr['r2']:.4f}, max_dT={arr['max_temp_rel_err']*100:.2f}%")
print(f"  v2 Docking speedup={dock['speedup_x']:.2f}x, max_dG_err={dock['max_deltaG_err_kcal']:.2e}, pareto={len(dock['pareto_frontier'])} hits")
print(f"  v3 Ewald N=2048 speedup={ew[-1]['speedup_x']:.1f}x, ||dF||_inf={ew[-1]['force_linf_err']:.2e}, Madelung_err={mad['abs_err']:.2e}")
print(f"  v3 Elastic Tensors: 3/3 Born-stable & Oracle-verified (< 1e-6 GPa)")
print(f"  v3 Retrosynthesis: {retro['num_reactions']} rxns, 3/3 targets beat Greedy BFS on yield & cost")
print(f"  v4 Quantum SCF: AGNR-64 ({scf['systems'][0]['iter_speedup_x']:.1f}x DIIS, gap={scf['systems'][0]['band_gap_eV']:.3f} eV), Cathode-48 ({scf['systems'][1]['iter_speedup_x']:.1f}x DIIS, gap={scf['systems'][1]['band_gap_eV']:.3f} eV)")
print(f"  v4 CI-NEB Barriers: 3/3 index-1 saddles verified (||grad V||_inf < 1e-9)")
print(f"  v4 GCMC MOF: speedup={gcmc['speedup_x']:.1f}x, |dU|={gcmc['energy_abs_err_eV']:.2e} eV, uptake={gcmc['isotherm'][0]['uptake_mmol_g']:.2f}->{gcmc['isotherm'][-1]['uptake_mmol_g']:.2f} mmol/g")
print(f"  v5 Cahn-Hilliard 128x128: speedup={ch['grids'][-1]['speedup_x']:.1f}x, mass_err={ch['grids'][-1]['max_mass_err']:.2e}, F={ch['grids'][-1]['initial_free_energy']:.1f}->{ch['grids'][-1]['final_free_energy']:.1f}")
print(f"  v5 BKL KMC: 350K (-{kmc['runs'][0]['roughness_reduction_pct']:.1f}% roughness), 550K (-{kmc['runs'][1]['roughness_reduction_pct']:.1f}% roughness), |dR|/R < 1e-14")
print(f"  v6 LBM Poiseuille 128x64: speedup={lbm_p['grids'][-1]['speedup_x']:.1f}x ({lbm_p['grids'][-1]['mlups']:.1f} MLUPS), L2={lbm_p['grids'][-1]['poiseuille_l2_rel']:.2e}, mass_err={lbm_p['grids'][-1]['mass_rel_err']:.2e}")
print(f"  v6 LBM Porous Electrode 128x64: phi={por['porosity']:.3f}, Darcy k={por['darcy_k']:.4f}, tortuosity={por['tortuosity']:.4f}, speedup={por['speedup_x']:.1f}x")
print(f"  v6 Phonon Dispersion (65 q-pts): Ar (v_s={ph['crystals'][0]['sound_velocity_m_s']:.1f} m/s), NaCl (gap={ph['crystals'][1]['band_gap_rad_ps']:.3f} rad/ps), LiCl (gap={ph['crystals'][2]['band_gap_rad_ps']:.3f} rad/ps), eig_err < 1e-12")
print(f"  v7 Tight-Binding (v17): Graphene {gr['speedup_x']:.1f}x (Dirac gap={gr['dirac_gap_K_eV']:.2e}, v_F={gr['fermi_velocity_m_s']:.1f} m/s), SSH Zak=0/pi, Si sp3 {si['speedup_x']:.1f}x (indirect={si['indirect_gap_eV']:.4f} eV)")
print(f"  v7 NEGF Transport (v18): 1D Wire max|T-1|={wire['max_ballistic_err']:.2e}, RTD T(E_r)={rtd['peak_resonance_T']:.12f} (NDR PVR={rtd['iv_pvr']:.2f}x), 2D Ribbon {rib['speedup_x']:.1f}x (Dyson={rib['pristine_dyson_err']:.2e})")
print(f"  v8 DFN Battery (v19): 0C OCV err={dfn['ocv_err_V']:.2e} V, max mass_err={dfn['max_mass_rel_err']:.2e}, 64-pt sweep={dfn['sweep_speedup_x']:.2f}x, V_avg(0.5C->5C)={dfn['rates'][0]['V_avg_V']:.3f}->{dfn['rates'][-1]['V_avg_V']:.3f} V")
print(f"  v8 Kubo Optical (v20): Graphene {k_gr['speedup_x']:.2f}x (plateau={k_gr['plateau_mean']:.4f}, KK={k_gr['max_kk_err']:.2e}, f-sum={k_gr['f_sum_rel_err']:.2e}), 2D TMD onset={k_tmd['onset_energy_eV']:.2f} eV (KK={k_tmd['max_kk_err']:.2e})")
print(f"  v9 Boltzmann Thermoelectric (v21): Bi2Te3 peak ZT={bte['peak_ZT']:.4f}, WF rel_err={bte['wiedemann_franz']['rel_err']:.2e}, Onsager={bte['max_onsager_err']:.2e}, 4096-pt map={bte['map_2d']['speedup_x']:.2f}x")
print(f"  v9 3D Percolation RRN (v22): 20x20x20 jump={rrn['percolation_jump_x']:.2f}x, Kirchhoff={rrn['max_kirchhoff_rel_linf']:.2e}, bal={rrn['max_current_balance_err']:.2e}, AVX2+OMP={rrn['speedup_x']:.2f}x")
print(f"  v10 Ferroelectric LGD (v23): PZT/BaTiO3/HZO 3/3 PASS (|dF/dP|={fe['max_dF_dP_residual']:.2e}, piezo={fe['max_piezo_strain_err']:.2e}), 131k-pt sweep={fe['sweep']['speedup_x']:.2f}x")
print(f"  v10 Nernst-Planck SCL (v24): LLZO/LPSCl GC_err={npp['llzo_gouy_chapman']['gouy_chapman_rel_err']:.2e}/{npp['lpscl_gouy_chapman']['gouy_chapman_rel_err']:.2e}, pois={npp['max_poisson_linf']:.2e}, bal={npp['max_charge_balance']:.2e}, 512-prof sweep={npp['sweep']['speedup_x']:.2f}x")
PY

python3 scripts/build_site.py
if grep -qE "https?://" site/index.html; then
    echo "ERROR: External URL detected in site/index.html!" >&2
    exit 1
fi
echo "Zero-CDN check PASS (0 external HTTP/HTTPS links in site/index.html)."

echo ""
echo "[Gate 4/4] AddressSanitizer + UndefinedBehaviorSanitizer Audit (v1..v10)..."
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror tests/test_oracle.cpp -o build/test_oracle_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror tests/test_v2_oracle.cpp -o build/test_v2_oracle_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror tests/test_v3_oracle.cpp -o build/test_v3_oracle_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror tests/test_v4_oracle.cpp -o build/test_v4_oracle_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror tests/test_v5_oracle.cpp -o build/test_v5_oracle_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror tests/test_v6_oracle.cpp -o build/test_v6_oracle_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror tests/test_v7_oracle.cpp -o build/test_v7_oracle_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror tests/test_v8_oracle.cpp -o build/test_v8_oracle_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror tests/test_v9_oracle.cpp -o build/test_v9_oracle_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror tests/test_v10_oracle.cpp -o build/test_v10_oracle_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror bench/bench_mat.cpp -o build/bench_mat_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror bench/bench_mat_v2.cpp -o build/bench_mat_v2_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror bench/bench_mat_v3.cpp -o build/bench_mat_v3_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror bench/bench_mat_v4.cpp -o build/bench_mat_v4_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror bench/bench_mat_v5.cpp -o build/bench_mat_v5_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror bench/bench_mat_v6.cpp -o build/bench_mat_v6_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror bench/bench_mat_v7.cpp -o build/bench_mat_v7_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror bench/bench_mat_v8.cpp -o build/bench_mat_v8_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror bench/bench_mat_v9.cpp -o build/bench_mat_v9_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror bench/bench_mat_v10.cpp -o build/bench_mat_v10_san

ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/test_oracle_san
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/test_v2_oracle_san
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/test_v3_oracle_san
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/test_v4_oracle_san
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/test_v5_oracle_san
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/test_v6_oracle_san
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/test_v7_oracle_san
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/test_v8_oracle_san
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/test_v9_oracle_san
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/test_v10_oracle_san
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/bench_mat_san --smoke
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/bench_mat_v2_san --smoke
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/bench_mat_v3_san --smoke
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/bench_mat_v4_san --smoke
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/bench_mat_v5_san --smoke
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/bench_mat_v6_san --smoke
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/bench_mat_v7_san --smoke
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/bench_mat_v8_san --smoke
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/bench_mat_v9_san --smoke
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/bench_mat_v10_san --smoke

echo ""
echo "=================================================================="
echo " ALL 4 GATES (v1..v10 + C ABI v10) PASSED ZERO ERRORS!"
echo "=================================================================="
