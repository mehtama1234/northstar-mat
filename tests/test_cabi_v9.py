#!/usr/bin/env python3
"""E2E verification of NorthStar-Mat v9.0.0 C ABI (version 9 + v21 BTE Thermoelectric + v22 3D RRN + adversarial)."""

import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

import northstar_mat as nsm  # noqa: E402


def main() -> int:
    # 1. Backwards-compatible v9+ version & ABI version >= 9
    ver = nsm.version()
    major = int(ver.split(".")[0])
    assert major >= 9, f"Expected version >= 9.0.0, got {ver!r}"
    print(f"[PASS] CABI_V9_01_ns_mat_version = {ver}")

    abi = nsm.abi_version()
    assert abi >= 9, f"Expected ABI version >= 9, got {abi}"
    print(f"[PASS] CABI_V9_02_ns_mat_abi_version = {abi}")

    # 2. ns_mat_thermoelectric_bte_v21 (Bi2Te3 optimal n-type ZT > 1.2, p-type, degenerate Wiedemann-Franz)
    n_opt = nsm.thermoelectric_bte_v21(mu_eV=-0.01, temp_K=300.0)
    assert n_opt["ZT"] > 1.2, f"Expected Bi2Te3 optimal ZT > 1.2, got {n_opt}"
    assert n_opt["seebeck_uV_K"] < -150.0 and n_opt["sigma_S_m"] > 0.0 and n_opt["kappa_e_W_mK"] > 0.0
    print(
        f"[PASS] CABI_V9_03_ns_mat_thermoelectric_bte_v21[Bi2Te3-n]: "
        f"ZT={n_opt['ZT']:.4f}, S={n_opt['seebeck_uV_K']:.1f} uV/K, sigma={n_opt['sigma_S_m']:.1f} S/m"
    )

    p_val = nsm.thermoelectric_bte_v21(mu_eV=-0.18, temp_K=450.0)
    assert p_val["seebeck_uV_K"] > 100.0 and p_val["ZT"] > 0.5
    print(
        f"[PASS] CABI_V9_04_ns_mat_thermoelectric_bte_v21[Bi2Te3-p]: "
        f"ZT={p_val['ZT']:.4f}, S={p_val['seebeck_uV_K']:.1f} uV/K"
    )

    wf = nsm.thermoelectric_bte_v21(mu_eV=2.0, temp_K=300.0)
    lorenz = wf["kappa_e_W_mK"] / (wf["sigma_S_m"] * 300.0)
    l0_wf = (math.pi ** 2 / 3.0) * (1.380649e-23 / 1.602176634e-19) ** 2
    wf_rel = abs(lorenz - l0_wf) / l0_wf
    assert wf_rel < 1e-3, f"Wiedemann-Franz rel_err too high: {wf_rel}"
    print(
        f"[PASS] CABI_V9_05_ns_mat_thermoelectric_bte_v21[Wiedemann-Franz]: "
        f"L={lorenz:.6e} vs L0={l0_wf:.6e} (rel_err={wf_rel:.2e})"
    )

    # 3. ns_mat_percolation_rrn_v22 (20x20x20 below/above p_c percolation jump > 10x + Kirchhoff balance)
    r15 = nsm.percolation_rrn_v22(n_side=20, p_ceramic=0.15)
    r60 = nsm.percolation_rrn_v22(n_side=20, p_ceramic=0.60)
    jump = r60["sigma_eff_mS_cm"] / r15["sigma_eff_mS_cm"]
    assert jump > 10.0, f"Expected percolation jump > 10x, got {jump:.2f}x"
    assert r15["kirchhoff_err"] < 1e-10 and r60["kirchhoff_err"] < 1e-10
    assert r15["balance_err"] < 1e-12 and r60["balance_err"] < 1e-12
    print(
        f"[PASS] CABI_V9_06_ns_mat_percolation_rrn_v22[20x20x20]: "
        f"sigma(0.15)={r15['sigma_eff_mS_cm']:.4f}, sigma(0.60)={r60['sigma_eff_mS_cm']:.4f} mS/cm "
        f"(jump={jump:.2f}x, max_bal={max(r15['balance_err'], r60['balance_err']):.2e})"
    )

    # 4. Adversarial invalid-argument rejection on v9 symbols
    for label, fn in [
        ("bte_mu_too_low", lambda: nsm.thermoelectric_bte_v21(mu_eV=-5.0, temp_K=300.0)),
        ("bte_temp_too_low", lambda: nsm.thermoelectric_bte_v21(mu_eV=0.0, temp_K=10.0)),
        ("bte_nan_mu", lambda: nsm.thermoelectric_bte_v21(mu_eV=float("nan"), temp_K=300.0)),
        ("rrn_n_side_too_small", lambda: nsm.percolation_rrn_v22(n_side=2, p_ceramic=0.5)),
        ("rrn_p_negative", lambda: nsm.percolation_rrn_v22(n_side=12, p_ceramic=-0.1)),
        ("rrn_p_gt_one", lambda: nsm.percolation_rrn_v22(n_side=12, p_ceramic=1.2)),
    ]:
        try:
            fn()
            raise AssertionError(f"Expected RuntimeError for {label}")
        except RuntimeError:
            print(f"[PASS] CABI_V9_07_Invalid_Args_Rejected[{label}]")

    print("\nSummary: All v9.0.0 C ABI symbols + adversarial checks PASSED via Python SDK.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
