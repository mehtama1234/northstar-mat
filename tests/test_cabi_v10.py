#!/usr/bin/env python3
"""E2E verification of NorthStar-Mat v10.0.0 C ABI (version 10 + v23 LGD Ferroelectric + v24 Nernst-Planck SCL + adversarial)."""

import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

import northstar_mat as nsm  # noqa: E402


def main() -> int:
    # 1. Exact v10.0.0 version & ABI version 10
    ver = nsm.version()
    assert ver == "10.0.0", f"Expected version 10.0.0, got {ver!r}"
    print(f"[PASS] CABI_V10_01_ns_mat_version = {ver}")

    abi = nsm.abi_version()
    assert abi == 10, f"Expected ABI version 10, got {abi}"
    print(f"[PASS] CABI_V10_02_ns_mat_abi_version = {abi}")

    # 2. ns_mat_lgd_ferroelectric (PZT-5H, BaTiO3, HZO)
    pzt = nsm.lgd_ferroelectric(material_id=0, temp_K=300.0, stress_MPa=25.0)
    assert abs(pzt["Pr_C_m2"] - 0.503488) < 1e-3
    assert pzt["loop_area_MJ_m3"] > 0.0 and pzt["max_residual"] < 1e-11
    print(
        f"[PASS] CABI_V10_03_ns_mat_lgd_ferroelectric[PZT-5H]: "
        f"Pr={pzt['Pr_C_m2']:.4f} C/m^2, Ec={pzt['Ec_MV_m']:.2f} MV/m, "
        f"W_loss={pzt['loop_area_MJ_m3']:.3f} MJ/m^3, res={pzt['max_residual']:.2e}"
    )

    hzo = nsm.lgd_ferroelectric(material_id=2, temp_K=300.0, stress_MPa=50.0)
    assert abs(hzo["Pr_C_m2"] - 0.2000) < 1e-3 and hzo["Ec_MV_m"] > 70.0
    assert hzo["loop_area_MJ_m3"] > 0.0 and hzo["max_residual"] < 1e-11
    print(
        f"[PASS] CABI_V10_04_ns_mat_lgd_ferroelectric[HZO]: "
        f"Pr={hzo['Pr_C_m2']:.4f} C/m^2, Ec={hzo['Ec_MV_m']:.2f} MV/m"
    )

    # 3. ns_mat_nernst_planck_scl (LLZO Gouy-Chapman, LPSCl Gouy-Chapman, LLZO Bikerman 0.50V)
    llzo_gc = nsm.nernst_planck_scl(electrolyte_id=0, phi0_V=0.08, steric_nu=0.0, temp_K=300.0)
    assert 2.0 < llzo_gc["lambda_D_nm"] < 2.2
    assert llzo_gc["poisson_res"] < 1e-11 and llzo_gc["charge_bal_err"] < 1e-11
    print(
        f"[PASS] CABI_V10_05_ns_mat_nernst_planck_scl[LLZO-GC]: "
        f"lambda_D={llzo_gc['lambda_D_nm']:.4f} nm, sigma_s={llzo_gc['surface_charge_C_m2']:.4f} C/m^2, "
        f"pois={llzo_gc['poisson_res']:.2e}, bal={llzo_gc['charge_bal_err']:.2e}"
    )

    llzo_bk = nsm.nernst_planck_scl(electrolyte_id=0, phi0_V=0.50, steric_nu=0.05, temp_K=300.0)
    assert llzo_bk["poisson_res"] < 1e-11 and llzo_bk["charge_bal_err"] < 1e-11
    assert llzo_bk["surface_charge_C_m2"] > llzo_gc["surface_charge_C_m2"]
    print(
        f"[PASS] CABI_V10_06_ns_mat_nernst_planck_scl[LLZO-Bikerman-0.50V]: "
        f"sigma_s={llzo_bk['surface_charge_C_m2']:.4f} C/m^2, pois={llzo_bk['poisson_res']:.2e}"
    )

    # 4. Adversarial invalid-argument rejection on v10 symbols
    for label, fn in [
        ("lgd_bad_material", lambda: nsm.lgd_ferroelectric(material_id=9, temp_K=300.0, stress_MPa=0.0)),
        ("lgd_above_Tc", lambda: nsm.lgd_ferroelectric(material_id=1, temp_K=420.0, stress_MPa=0.0)),
        ("lgd_nan_temp", lambda: nsm.lgd_ferroelectric(material_id=0, temp_K=float("nan"), stress_MPa=0.0)),
        ("npp_bad_electrolyte", lambda: nsm.nernst_planck_scl(electrolyte_id=5, phi0_V=0.08, steric_nu=0.0, temp_K=300.0)),
        ("npp_bad_steric", lambda: nsm.nernst_planck_scl(electrolyte_id=0, phi0_V=0.08, steric_nu=0.99, temp_K=300.0)),
        ("npp_temp_too_low", lambda: nsm.nernst_planck_scl(electrolyte_id=0, phi0_V=0.08, steric_nu=0.0, temp_K=50.0)),
    ]:
        try:
            fn()
            raise AssertionError(f"Expected RuntimeError for {label}")
        except RuntimeError:
            print(f"[PASS] CABI_V10_07_Invalid_Args_Rejected[{label}]")

    print("\nSummary: All v10.0.0 C ABI symbols + adversarial checks PASSED via Python SDK.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
