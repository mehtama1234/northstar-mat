#!/usr/bin/env python3
"""E2E verification of NorthStar-Mat v7.0.0 C ABI (version 7 + v17 Tight-Binding + v18 NEGF + adversarial)."""

import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

import northstar_mat as nsm  # noqa: E402


def main() -> int:
    # 1. Backwards-compatible v7+ version & ABI version >= 7
    ver = nsm.version()
    major = int(ver.split(".")[0])
    assert major >= 7, f"Expected version >= 7.0.0, got {ver!r}"
    print(f"[PASS] CABI_V7_01_ns_mat_version = {ver}")

    abi = nsm.abi_version()
    assert abi >= 7, f"Expected ABI version >= 7, got {abi}"
    print(f"[PASS] CABI_V7_02_ns_mat_abi_version = {abi}")

    # 2. ns_mat_tight_binding_v17 (Graphene, SSH Trivial, SSH Topological, Silicon sp3)
    gr = nsm.tight_binding_v17(material_id=0, dos_nk=64)
    assert gr["gap_eV"] < 1e-13, f"Graphene Dirac gap too high: {gr}"
    assert abs(gr["metric"] - 873730.69) / 873730.69 < 1e-4, f"Unexpected Graphene v_F: {gr}"
    assert gr["max_eig_err"] < 1e-12
    print(
        f"[PASS] CABI_V7_03_ns_mat_tight_binding_v17[Graphene]: "
        f"gap={gr['gap_eV']:.2e} eV, v_F={gr['metric']:.1f} m/s, eig_err={gr['max_eig_err']:.2e}"
    )

    ssh_triv = nsm.tight_binding_v17(material_id=1, dos_nk=64)
    ssh_topo = nsm.tight_binding_v17(material_id=2, dos_nk=64)
    assert abs(ssh_triv["gap_eV"] - 1.6) < 1e-12 and abs(ssh_triv["metric"]) < 1e-10
    assert abs(ssh_topo["gap_eV"] - 1.6) < 1e-12 and abs(ssh_topo["metric"] - math.pi) < 1e-10
    print(
        f"[PASS] CABI_V7_04_ns_mat_tight_binding_v17[SSH]: "
        f"trivial Zak={ssh_triv['metric']:.2e}, topo Zak={ssh_topo['metric']:.6f} rad"
    )

    si = nsm.tight_binding_v17(material_id=3, dos_nk=8)
    assert 0.5 < si["gap_eV"] < si["metric"], f"Silicon gap not indirect: {si}"
    assert si["max_eig_err"] < 1e-12
    print(
        f"[PASS] CABI_V7_05_ns_mat_tight_binding_v17[Silicon-sp3]: "
        f"indirect={si['gap_eV']:.4f} eV, direct(Gamma)={si['metric']:.4f} eV, eig_err={si['max_eig_err']:.2e}"
    )

    # 3. ns_mat_negf_transport_v18 (1D wire, 1D RTD, 2D pristine ribbon, 2D defect ribbon)
    wire = nsm.negf_transport_v18(device_id=0, n_energy=256)
    assert abs(wire["peak_T"] - 1.0) < 1e-12 and wire["dyson_err"] < 1e-12 and wire["extra"] < 1e-12
    print(
        f"[PASS] CABI_V7_06_ns_mat_negf_transport_v18[1D-Wire]: "
        f"T={wire['peak_T']:.12f}, dyson={wire['dyson_err']:.2e}, max|T-1|={wire['extra']:.2e}"
    )

    rtd = nsm.negf_transport_v18(device_id=1, n_energy=512)
    assert abs(rtd["peak_T"] - 1.0) < 1e-11 and rtd["dyson_err"] < 1e-12 and rtd["extra"] > 1.5
    print(
        f"[PASS] CABI_V7_07_ns_mat_negf_transport_v18[1D-RTD]: "
        f"T(E_r)={rtd['peak_T']:.12f}, dyson={rtd['dyson_err']:.2e}, NDR PVR={rtd['extra']:.2f}x"
    )

    rib0 = nsm.negf_transport_v18(device_id=2, n_energy=256)
    rib1 = nsm.negf_transport_v18(device_id=3, n_energy=256)
    assert abs(rib0["peak_T"] - 4.0) < 1e-10 and rib0["dyson_err"] < 1e-12
    assert rib1["dyson_err"] < 1e-12 and rib1["extra"] < 1e-12
    print(
        f"[PASS] CABI_V7_08_ns_mat_negf_transport_v18[2D-Ribbon]: "
        f"pristine max_T={rib0['peak_T']:.4f} (dyson={rib0['dyson_err']:.2e}), "
        f"defect dyson={rib1['dyson_err']:.2e}"
    )

    # 4. Adversarial invalid-argument rejection on v7 symbols
    for label, fn in [
        ("invalid_material_id", lambda: nsm.tight_binding_v17(material_id=9, dos_nk=64)),
        ("invalid_dos_nk", lambda: nsm.tight_binding_v17(material_id=0, dos_nk=2)),
        ("invalid_device_id", lambda: nsm.negf_transport_v18(device_id=7, n_energy=256)),
        ("invalid_n_energy", lambda: nsm.negf_transport_v18(device_id=0, n_energy=4)),
    ]:
        try:
            fn()
            raise AssertionError(f"Expected RuntimeError for {label}")
        except RuntimeError:
            print(f"[PASS] CABI_V7_09_Invalid_Args_Rejected[{label}]")

    print("\nSummary: All v7.0.0 C ABI symbols + adversarial checks PASSED via Python SDK.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
