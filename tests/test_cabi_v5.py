#!/usr/bin/env python3
"""E2E verification of all 6 NorthStar-Mat v5.0.0 C ABI symbols via zero-dep Python SDK."""

import math
import pathlib
import random
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

import northstar_mat as nsm  # noqa: E402


def main() -> int:
    # 1. ns_mat_version (backwards-compatible: major >= 5)
    ver = nsm.version()
    major = int(ver.split(".")[0])
    assert major >= 5, f"Expected version >= 5.0.0, got {ver!r}"
    print(f"[PASS] CABI_01_ns_mat_version = {ver}")

    # 2. ns_mat_abi_version (backwards-compatible: abi >= 5)
    abi = nsm.abi_version()
    assert abi >= 5, f"Expected ABI version >= 5, got {abi}"
    print(f"[PASS] CABI_02_ns_mat_abi_version = {abi}")

    # 3. ns_mat_md_step_512
    md = nsm.md_step_512(dt_fs=0.5, n_steps=50)
    assert math.isfinite(md["potential_eV"]) and math.isfinite(md["kinetic_eV"])
    assert md["kinetic_eV"] > 0.0
    assert md["rel_energy_drift"] < 1e-4, f"NVE drift too high: {md['rel_energy_drift']}"
    print(
        f"[PASS] CABI_03_ns_mat_md_step_512: U={md['potential_eV']:.4f} eV, "
        f"K={md['kinetic_eV']:.4f} eV, drift={md['rel_energy_drift']:.2e}"
    )

    # 4. ns_mat_ewald_madelung
    mad = nsm.ewald_madelung(reps=2)
    assert abs(mad["madelung"] - 1.7475645946331822) < 1e-8
    assert mad["abs_err"] < 1e-8, f"Madelung abs_err too high: {mad['abs_err']}"
    print(
        f"[PASS] CABI_04_ns_mat_ewald_madelung: M={mad['madelung']:.10f}, "
        f"abs_err={mad['abs_err']:.2e}"
    )

    # 5. ns_mat_cineb_barrier (all 3 solid-state electrolytes)
    names = ["LLZO", "Li6PS5Cl", "Li3YCl6"]
    barriers = []
    for eid, name in enumerate(names):
        res = nsm.cineb_barrier(electrolyte_id=eid)
        assert res["barrier_eV"] > 0.1 and res["barrier_eV"] < 1.0
        assert res["saddle_grad_linf"] < 1e-7
        barriers.append(res["barrier_eV"])
        print(
            f"[PASS] CABI_05_ns_mat_cineb_barrier[{eid}:{name}]: "
            f"Ea={res['barrier_eV']:.5f} eV, ||g_sad||={res['saddle_grad_linf']:.2e}"
        )
    # Physical ordering: sulfide Li6PS5Cl < halide Li3YCl6 < garnet LLZO
    assert barriers[1] < barriers[2] < barriers[0], f"Unexpected barrier ordering: {barriers}"

    # 6. ns_mat_cahn_hilliard_step
    N = 32
    rng = random.Random(5050)
    c0 = [rng.uniform(-0.05, 0.05) for _ in range(N * N)]
    mean0 = sum(c0) / len(c0)
    c0 = [v - mean0 for v in c0]
    var0 = sum(v * v for v in c0) / len(c0)

    c1, f1, mean1 = nsm.cahn_hilliard_step(c0, N=N, dx=1.0, eps=1.0, mobility=1.0, dt=0.08, n_steps=50)
    c2, f2, mean2 = nsm.cahn_hilliard_step(c1, N=N, dx=1.0, eps=1.0, mobility=1.0, dt=0.08, n_steps=150)
    var2 = sum((v - mean2) ** 2 for v in c2) / len(c2)

    assert abs(mean1) < 1e-12 and abs(mean2) < 1e-12, f"Mass drift: {mean1}, {mean2}"
    assert f2 < f1, f"Free energy did not decrease: {f1} -> {f2}"
    assert var2 > var0, f"Variance did not grow: {var0} -> {var2}"
    print(
        f"[PASS] CABI_06_ns_mat_cahn_hilliard_step: F={f1:.2f}->{f2:.2f}, "
        f"|mean|={abs(mean2):.2e}, var={var0:.5f}->{var2:.5f}"
    )

    # 7. Adversarial invalid-argument rejection
    try:
        nsm.cineb_barrier(electrolyte_id=99)
        raise AssertionError("Expected RuntimeError for invalid electrolyte_id")
    except RuntimeError:
        print("[PASS] CABI_07_Invalid_Args_Rejected")

    print("\nSummary: All 6 exported C ABI symbols + adversarial check PASSED via Python SDK.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
