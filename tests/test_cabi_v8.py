#!/usr/bin/env python3
"""E2E verification of NorthStar-Mat v8.0.0 C ABI (version 8 + v19 DFN Battery + v20 Kubo Optical + adversarial)."""

import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

import northstar_mat as nsm  # noqa: E402


def main() -> int:
    # 1. Backwards-compatible v8+ version & ABI version >= 8
    ver = nsm.version()
    major = int(ver.split(".")[0])
    assert major >= 8, f"Expected version >= 8.0.0, got {ver!r}"
    print(f"[PASS] CABI_V8_01_ns_mat_version = {ver}")

    abi = nsm.abi_version()
    assert abi >= 8, f"Expected ABI version >= 8, got {abi}"
    print(f"[PASS] CABI_V8_02_ns_mat_abi_version = {abi}")

    # 2. ns_mat_dfn_battery_v19 (0C OCV, 1C, 3C, 5C monotonicity + mass conservation)
    b0 = nsm.dfn_battery_v19(c_rate=0.0, temp_K=298.15, n_steps=100)
    assert math.isfinite(b0["V_avg_V"]) and b0["mass_rel_err"] < 1e-11
    print(
        f"[PASS] CABI_V8_03_ns_mat_dfn_battery_v19[0C-OCV]: "
        f"V_ocv={b0['V_avg_V']:.6f} V, mass_err={b0['mass_rel_err']:.2e}"
    )

    b1 = nsm.dfn_battery_v19(c_rate=1.0, temp_K=298.15, n_steps=200)
    b3 = nsm.dfn_battery_v19(c_rate=3.0, temp_K=298.15, n_steps=200)
    b5 = nsm.dfn_battery_v19(c_rate=5.0, temp_K=298.15, n_steps=200)
    assert b5["V_avg_V"] < b3["V_avg_V"] < b1["V_avg_V"] < b0["V_avg_V"]
    assert b5["specific_energy_Wh_kg"] < b3["specific_energy_Wh_kg"] < b1["specific_energy_Wh_kg"]
    assert max(b1["mass_rel_err"], b3["mass_rel_err"], b5["mass_rel_err"]) < 1e-11
    print(
        f"[PASS] CABI_V8_04_ns_mat_dfn_battery_v19[1C/3C/5C]: "
        f"V_avg={b1['V_avg_V']:.4f}/{b3['V_avg_V']:.4f}/{b5['V_avg_V']:.4f} V, "
        f"E_spec={b1['specific_energy_Wh_kg']:.1f}/{b3['specific_energy_Wh_kg']:.1f}/{b5['specific_energy_Wh_kg']:.1f} Wh/kg"
    )

    # 3. ns_mat_kubo_optical_v20 (Graphene universal plateau & gapped 2D TMD)
    gr = nsm.kubo_optical_v20(gap_eV=0.0, nk=128, n_omega=256)
    assert abs(gr["metric"] - 1.0) < 2e-2, f"Graphene plateau off: {gr}"
    assert gr["kk_err"] < 1e-6, f"Graphene KK err too high: {gr}"
    assert gr["f_sum_err"] < 1e-10, f"Graphene f-sum err too high: {gr}"
    print(
        f"[PASS] CABI_V8_05_ns_mat_kubo_optical_v20[Graphene]: "
        f"plateau={gr['metric']:.5f}, KK={gr['kk_err']:.2e}, f_sum={gr['f_sum_err']:.2e}"
    )

    tmd = nsm.kubo_optical_v20(gap_eV=1.6, nk=128, n_omega=256)
    assert abs(tmd["metric"] - 1.6) < 0.4, f"TMD onset off: {tmd}"
    assert tmd["kk_err"] < 1e-6, f"TMD KK err too high: {tmd}"
    assert tmd["f_sum_err"] < 1e-10, f"TMD f-sum err too high: {tmd}"
    print(
        f"[PASS] CABI_V8_06_ns_mat_kubo_optical_v20[2D-TMD]: "
        f"onset={tmd['metric']:.3f} eV, KK={tmd['kk_err']:.2e}, f_sum={tmd['f_sum_err']:.2e}"
    )

    # 4. Adversarial invalid-argument rejection on v8 symbols
    for label, fn in [
        ("negative_c_rate", lambda: nsm.dfn_battery_v19(c_rate=-1.0, temp_K=298.15, n_steps=100)),
        ("invalid_temp_K", lambda: nsm.dfn_battery_v19(c_rate=1.0, temp_K=100.0, n_steps=100)),
        ("invalid_n_steps", lambda: nsm.dfn_battery_v19(c_rate=1.0, temp_K=298.15, n_steps=2)),
        ("negative_gap_eV", lambda: nsm.kubo_optical_v20(gap_eV=-0.5, nk=64, n_omega=256)),
        ("invalid_nk", lambda: nsm.kubo_optical_v20(gap_eV=0.0, nk=4, n_omega=256)),
        ("invalid_n_omega", lambda: nsm.kubo_optical_v20(gap_eV=0.0, nk=64, n_omega=8)),
    ]:
        try:
            fn()
            raise AssertionError(f"Expected RuntimeError for {label}")
        except RuntimeError:
            print(f"[PASS] CABI_V8_07_Invalid_Args_Rejected[{label}]")

    print("\nSummary: All v8.0.0 C ABI symbols + adversarial checks PASSED via Python SDK.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
