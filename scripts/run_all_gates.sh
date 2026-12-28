#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

echo "=================================================================="
echo " NorthStar-Mat v1.0.0 — 4-Gate Hardware Verification Pipeline"
echo "=================================================================="

echo ""
echo "[Gate 1/4] Verifying Frozen FP64 Atomistic Physics Oracle SHA-256..."
sha256sum -c ORACLE.sha256

echo ""
echo "[Gate 2/4] Strict C++20 Build (-Wall -Wextra -Werror) & 16 Oracle Adversarial Tests..."
mkdir -p build
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_oracle.cpp -o build/test_oracle
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_mat.cpp -o build/bench_mat
./build/test_oracle

echo ""
echo "[Gate 3/4] Full Silicon Benchmark + JSON Audit + Zero-CDN Dashboard..."
./build/bench_mat
python3 - <<'PY'
import json, pathlib, sys
data = json.loads(pathlib.Path("results/mat_v1_results.json").read_text())
assert data["measured_on_silicon"] is True, "measured_on_silicon must be true"
assert data["gpu_measured"] is False, "gpu_measured must be false"
assert data["all_gates_verified"] is True, "all_gates_verified must be true"
md = data["md_benchmarks"]
assert len(md) == 3 and [r["N"] for r in md] == [512, 2048, 8192], "Expected N=512, 2048, 8192"
for r in md:
    assert r["verified"] is True, f"MD N={r['N']} not verified"
    assert r["v2_force_linf_err"] < 1e-11, f"Force err too high for N={r['N']}"
    assert r["v2_energy_rel_err"] < 1e-12, f"Energy err too high for N={r['N']}"
    assert r["v2_newton3_linf"] < 1e-11, f"Newton 3rd law violation for N={r['N']}"
    assert r["nve_rel_energy_drift"] < 1e-4, f"NVE energy drift too high for N={r['N']}"
    assert r["nve_momentum_linf"] < 1e-11, f"NVE momentum drift too high for N={r['N']}"
assert md[-1]["speedup_nve_v2_vs_v0"] >= 20.0, f"Peak speedup {md[-1]['speedup_nve_v2_vs_v0']}x < 20x"
batt = data["battery_optimization"]
assert batt["conductivity_gain_x"] > 2.0, "Conductivity gain too small"
assert len(batt["pareto_frontier"]) >= 5, "Too few Pareto points"
for pt in batt["pareto_frontier"]:
    assert pt["oracle_verified"] is True
    assert pt["voltage_window_V"] >= 4.3
    assert pt["shear_modulus_GPa"] >= 6.8
print(f"JSON Audit PASS: N=8192 speedup={md[-1]['speedup_nve_v2_vs_v0']:.1f}x, "
      f"force_err={md[-1]['v2_force_linf_err']:.2e}, "
      f"conductivity_gain={batt['conductivity_gain_x']:.2f}x, "
      f"pareto_pts={len(batt['pareto_frontier'])}")
PY

python3 scripts/build_site.py
if grep -qE "https?://" site/index.html; then
    echo "ERROR: External URL detected in site/index.html!" >&2
    exit 1
fi
echo "Zero-CDN check PASS (0 external HTTP/HTTPS links in site/index.html)."

echo ""
echo "[Gate 4/4] AddressSanitizer + UndefinedBehaviorSanitizer Audit..."
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror tests/test_oracle.cpp -o build/test_oracle_san
g++ -std=c++20 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fopenmp \
    -Wall -Wextra -Werror bench/bench_mat.cpp -o build/bench_mat_san
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/test_oracle_san
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ./build/bench_mat_san --smoke

echo ""
echo "=================================================================="
echo " ALL 4 GATES PASSED WITH ZERO ERRORS AND ZERO WARNINGS!"
echo "=================================================================="
