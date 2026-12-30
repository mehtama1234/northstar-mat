#!/usr/bin/env python3
"""E2E verification of NorthStar-Mat v6.0.0 C ABI (version 6 + v15 LBM + v16 Phonon + adversarial)."""

import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

import northstar_mat as nsm  # noqa: E402


def main() -> int:
    # 1. Backwards-compatible v6+ version & ABI version >= 6
    ver = nsm.version()
    major = int(ver.split(".")[0])
    assert major >= 6, f"Expected version >= 6.0.0, got {ver!r}"
    print(f"[PASS] CABI_V6_01_ns_mat_version = {ver}")

    abi = nsm.abi_version()
    assert abi >= 6, f"Expected ABI version >= 6, got {abi}"
    print(f"[PASS] CABI_V6_02_ns_mat_abi_version = {abi}")

    # 2. ns_mat_lbm_poiseuille (64x32, 1000 steps)
    lbm = nsm.lbm_poiseuille(Nx=64, Ny=32, tau=1.0, F_body=1.0e-5, n_steps=1000)
    assert math.isfinite(lbm["l2_rel_err"]) and lbm["l2_rel_err"] < 1e-2, f"Poiseuille L2 err too high: {lbm}"
    assert math.isfinite(lbm["mass_rel_err"]) and lbm["mass_rel_err"] < 1e-12, f"Mass err too high: {lbm}"
    assert math.isfinite(lbm["darcy_k"]) and lbm["darcy_k"] > 0.0
    print(
        f"[PASS] CABI_V6_03_ns_mat_lbm_poiseuille: L2={lbm['l2_rel_err']:.2e}, "
        f"mass_err={lbm['mass_rel_err']:.2e}, k={lbm['darcy_k']:.4f}"
    )

    # 3. ns_mat_phonon_dispersion (Ar, NaCl, LiCl)
    names = ["Monatomic-Ar", "Diatomic-NaCl", "Diatomic-LiCl"]
    gaps = []
    for cid, name in enumerate(names):
        ph = nsm.phonon_dispersion(crystal_id=cid, n_qpts=65)
        assert math.isfinite(ph["sound_velocity_m_s"]) and ph["sound_velocity_m_s"] > 500.0
        assert math.isfinite(ph["max_eig_err"]) and ph["max_eig_err"] < 1e-11
        if cid == 0:
            assert abs(ph["band_gap_rad_ps"]) < 1e-11
        else:
            assert ph["band_gap_rad_ps"] > 1.0
        gaps.append(ph["band_gap_rad_ps"])
        print(
            f"[PASS] CABI_V6_04_ns_mat_phonon_dispersion[{cid}:{name}]: "
            f"v_s={ph['sound_velocity_m_s']:.2f} m/s, gap={ph['band_gap_rad_ps']:.4f} rad/ps, "
            f"eig_err={ph['max_eig_err']:.2e}"
        )
    # Physical mass-ratio ordering: gap(LiCl) > gap(NaCl) > gap(Ar)=0
    assert gaps[2] > gaps[1] > gaps[0] == 0.0, f"Unexpected band-gap ordering: {gaps}"

    # 4. Adversarial invalid-argument rejection on v6 symbols
    for label, fn in [
        ("invalid_tau", lambda: nsm.lbm_poiseuille(Nx=32, Ny=16, tau=0.4, F_body=1e-5, n_steps=100)),
        ("invalid_crystal_id", lambda: nsm.phonon_dispersion(crystal_id=9, n_qpts=65)),
        ("invalid_n_qpts", lambda: nsm.phonon_dispersion(crystal_id=1, n_qpts=1)),
    ]:
        try:
            fn()
            raise AssertionError(f"Expected RuntimeError for {label}")
        except RuntimeError:
            print(f"[PASS] CABI_V6_05_Invalid_Args_Rejected[{label}]")

    print("\nSummary: All v6.0.0 C ABI symbols + adversarial checks PASSED via Python SDK.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
