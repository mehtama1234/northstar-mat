"""Zero-dependency Python ctypes SDK for NorthStar-Mat v10.0.0 Unified C ABI."""

from __future__ import annotations

import ctypes
import os
import pathlib
from typing import Dict, List, Sequence, Tuple

__all__ = [
    "version",
    "abi_version",
    "md_step_512",
    "ewald_madelung",
    "cineb_barrier",
    "cahn_hilliard_step",
    "lbm_poiseuille",
    "phonon_dispersion",
    "tight_binding_v17",
    "negf_transport_v18",
    "dfn_battery_v19",
    "kubo_optical_v20",
    "thermoelectric_bte_v21",
    "percolation_rrn_v22",
    "lgd_ferroelectric",
    "nernst_planck_scl",
    "load_library",
]


def _default_lib_path() -> pathlib.Path:
    env_path = os.environ.get("NORTHSTAR_MAT_LIB")
    if env_path:
        return pathlib.Path(env_path)
    repo_root = pathlib.Path(__file__).resolve().parent.parent.parent
    return repo_root / "lib" / "libnorthstar_mat.so"


_LIB: ctypes.CDLL | None = None


def load_library(lib_path: str | os.PathLike[str] | None = None) -> ctypes.CDLL:
    """Load libnorthstar_mat.so and bind all 6 exported C ABI symbols."""
    global _LIB
    if _LIB is not None and lib_path is None:
        return _LIB

    path = pathlib.Path(lib_path) if lib_path is not None else _default_lib_path()
    if not path.exists():
        raise FileNotFoundError(f"NorthStar-Mat shared library not found at {path}")

    lib = ctypes.CDLL(str(path))

    lib.ns_mat_version.argtypes = []
    lib.ns_mat_version.restype = ctypes.c_char_p

    lib.ns_mat_abi_version.argtypes = []
    lib.ns_mat_abi_version.restype = ctypes.c_int

    lib.ns_mat_md_step_512.argtypes = [
        ctypes.c_double,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ns_mat_md_step_512.restype = ctypes.c_int

    lib.ns_mat_ewald_madelung.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ns_mat_ewald_madelung.restype = ctypes.c_int

    lib.ns_mat_cineb_barrier.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ns_mat_cineb_barrier.restype = ctypes.c_int

    lib.ns_mat_cahn_hilliard_step.argtypes = [
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ns_mat_cahn_hilliard_step.restype = ctypes.c_int

    lib.ns_mat_lbm_poiseuille.argtypes = [
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ns_mat_lbm_poiseuille.restype = ctypes.c_int

    lib.ns_mat_phonon_dispersion.argtypes = [
        ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ns_mat_phonon_dispersion.restype = ctypes.c_int

    lib.ns_mat_tight_binding_v17.argtypes = [
        ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ns_mat_tight_binding_v17.restype = ctypes.c_int

    lib.ns_mat_negf_transport_v18.argtypes = [
        ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ns_mat_negf_transport_v18.restype = ctypes.c_int

    lib.ns_mat_dfn_battery_v19.argtypes = [
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ns_mat_dfn_battery_v19.restype = ctypes.c_int

    lib.ns_mat_kubo_optical_v20.argtypes = [
        ctypes.c_double,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ns_mat_kubo_optical_v20.restype = ctypes.c_int

    lib.ns_mat_thermoelectric_bte_v21.argtypes = [
        ctypes.c_double,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ns_mat_thermoelectric_bte_v21.restype = ctypes.c_int

    lib.ns_mat_percolation_rrn_v22.argtypes = [
        ctypes.c_int,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ns_mat_percolation_rrn_v22.restype = ctypes.c_int

    lib.ns_mat_lgd_ferroelectric.argtypes = [
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ns_mat_lgd_ferroelectric.restype = ctypes.c_int

    lib.ns_mat_nernst_planck_scl.argtypes = [
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.ns_mat_nernst_planck_scl.restype = ctypes.c_int

    if lib_path is None:
        _LIB = lib
    return lib


def version() -> str:
    """Return semantic version string from ns_mat_version."""
    lib = load_library()
    raw = lib.ns_mat_version()
    return raw.decode("utf-8")


def abi_version() -> int:
    """Return integer ABI version from ns_mat_abi_version."""
    lib = load_library()
    return int(lib.ns_mat_abi_version())


def md_step_512(dt_fs: float = 0.5, n_steps: int = 50) -> Dict[str, float]:
    """Run N=512 periodic ionic NVE MD via ns_mat_md_step_512."""
    lib = load_library()
    pot = ctypes.c_double(0.0)
    kin = ctypes.c_double(0.0)
    drift = ctypes.c_double(0.0)
    rc = lib.ns_mat_md_step_512(
        ctypes.c_double(dt_fs),
        ctypes.c_int(n_steps),
        ctypes.byref(pot),
        ctypes.byref(kin),
        ctypes.byref(drift),
    )
    if rc != 0:
        raise RuntimeError(f"ns_mat_md_step_512 failed with error code {rc}")
    return {
        "potential_eV": pot.value,
        "kinetic_eV": kin.value,
        "rel_energy_drift": drift.value,
    }


def ewald_madelung(reps: int = 2) -> Dict[str, float]:
    """Compute 3D Smooth Ewald NaCl Madelung constant via ns_mat_ewald_madelung."""
    lib = load_library()
    mad = ctypes.c_double(0.0)
    err = ctypes.c_double(0.0)
    rc = lib.ns_mat_ewald_madelung(
        ctypes.c_int(reps),
        ctypes.byref(mad),
        ctypes.byref(err),
    )
    if rc != 0:
        raise RuntimeError(f"ns_mat_ewald_madelung failed with error code {rc}")
    return {
        "madelung": mad.value,
        "abs_err": err.value,
    }


def cineb_barrier(electrolyte_id: int = 1) -> Dict[str, float]:
    """Compute CI-NEB + FIRE Li+ migration barrier via ns_mat_cineb_barrier."""
    lib = load_library()
    ea = ctypes.c_double(0.0)
    grad = ctypes.c_double(0.0)
    rc = lib.ns_mat_cineb_barrier(
        ctypes.c_int(electrolyte_id),
        ctypes.byref(ea),
        ctypes.byref(grad),
    )
    if rc != 0:
        raise RuntimeError(f"ns_mat_cineb_barrier failed with error code {rc}")
    return {
        "barrier_eV": ea.value,
        "saddle_grad_linf": grad.value,
    }


def cahn_hilliard_step(
    c_grid: Sequence[float],
    N: int,
    dx: float = 1.0,
    eps: float = 1.0,
    mobility: float = 1.0,
    dt: float = 0.08,
    n_steps: int = 25,
) -> Tuple[List[float], float, float]:
    """Advance periodic N x N 2D Cahn-Hilliard field via ns_mat_cahn_hilliard_step."""
    if len(c_grid) != N * N:
        raise ValueError(f"Expected c_grid length {N * N}, got {len(c_grid)}")
    lib = load_library()
    buf = (ctypes.c_double * (N * N))(*c_grid)
    free_e = ctypes.c_double(0.0)
    mean_c = ctypes.c_double(0.0)
    rc = lib.ns_mat_cahn_hilliard_step(
        ctypes.c_int(N),
        ctypes.c_double(dx),
        ctypes.c_double(eps),
        ctypes.c_double(mobility),
        ctypes.c_double(dt),
        ctypes.c_int(n_steps),
        buf,
        ctypes.byref(free_e),
        ctypes.byref(mean_c),
    )
    if rc != 0:
        raise RuntimeError(f"ns_mat_cahn_hilliard_step failed with error code {rc}")
    return list(buf), free_e.value, mean_c.value


def lbm_poiseuille(
    Nx: int = 64,
    Ny: int = 32,
    tau: float = 1.0,
    F_body: float = 1.0e-5,
    n_steps: int = 1000,
) -> Dict[str, float]:
    """Run D2Q9 BGK LBM Poiseuille channel via ns_mat_lbm_poiseuille."""
    lib = load_library()
    l2_err = ctypes.c_double(0.0)
    mass_err = ctypes.c_double(0.0)
    darcy_k = ctypes.c_double(0.0)
    rc = lib.ns_mat_lbm_poiseuille(
        ctypes.c_int(Nx),
        ctypes.c_int(Ny),
        ctypes.c_double(tau),
        ctypes.c_double(F_body),
        ctypes.c_int(n_steps),
        ctypes.byref(l2_err),
        ctypes.byref(mass_err),
        ctypes.byref(darcy_k),
    )
    if rc != 0:
        raise RuntimeError(f"ns_mat_lbm_poiseuille failed with error code {rc}")
    return {
        "l2_rel_err": l2_err.value,
        "mass_rel_err": mass_err.value,
        "darcy_k": darcy_k.value,
    }


def phonon_dispersion(crystal_id: int = 1, n_qpts: int = 65) -> Dict[str, float]:
    """Compute 1D crystal phonon dispersion via ns_mat_phonon_dispersion."""
    lib = load_library()
    vs = ctypes.c_double(0.0)
    gap = ctypes.c_double(0.0)
    eig_err = ctypes.c_double(0.0)
    rc = lib.ns_mat_phonon_dispersion(
        ctypes.c_int(crystal_id),
        ctypes.c_int(n_qpts),
        ctypes.byref(vs),
        ctypes.byref(gap),
        ctypes.byref(eig_err),
    )
    if rc != 0:
        raise RuntimeError(f"ns_mat_phonon_dispersion failed with error code {rc}")
    return {
        "sound_velocity_m_s": vs.value,
        "band_gap_rad_ps": gap.value,
        "max_eig_err": eig_err.value,
    }


def tight_binding_v17(material_id: int = 0, dos_nk: int = 64) -> Dict[str, float]:
    """Compute v17 tight-binding band structure / topology via ns_mat_tight_binding_v17."""
    lib = load_library()
    gap = ctypes.c_double(0.0)
    metric = ctypes.c_double(0.0)
    eig_err = ctypes.c_double(0.0)
    rc = lib.ns_mat_tight_binding_v17(
        ctypes.c_int(material_id),
        ctypes.c_int(dos_nk),
        ctypes.byref(gap),
        ctypes.byref(metric),
        ctypes.byref(eig_err),
    )
    if rc != 0:
        raise RuntimeError(f"ns_mat_tight_binding_v17 failed with error code {rc}")
    return {
        "gap_eV": gap.value,
        "metric": metric.value,
        "max_eig_err": eig_err.value,
    }


def negf_transport_v18(device_id: int = 0, n_energy: int = 256) -> Dict[str, float]:
    """Compute v18 NEGF ballistic quantum transport via ns_mat_negf_transport_v18."""
    lib = load_library()
    peak_t = ctypes.c_double(0.0)
    dyson_err = ctypes.c_double(0.0)
    extra = ctypes.c_double(0.0)
    rc = lib.ns_mat_negf_transport_v18(
        ctypes.c_int(device_id),
        ctypes.c_int(n_energy),
        ctypes.byref(peak_t),
        ctypes.byref(dyson_err),
        ctypes.byref(extra),
    )
    if rc != 0:
        raise RuntimeError(f"ns_mat_negf_transport_v18 failed with error code {rc}")
    return {
        "peak_T": peak_t.value,
        "dyson_err": dyson_err.value,
        "extra": extra.value,
    }


def dfn_battery_v19(
    c_rate: float = 1.0,
    temp_K: float = 298.15,
    n_steps: int = 200,
) -> Dict[str, float]:
    """Run v19 DFN spherical-diffusion + Butler-Volmer Li-ion cell via ns_mat_dfn_battery_v19."""
    lib = load_library()
    v_avg = ctypes.c_double(0.0)
    e_spec = ctypes.c_double(0.0)
    mass_err = ctypes.c_double(0.0)
    rc = lib.ns_mat_dfn_battery_v19(
        ctypes.c_double(c_rate),
        ctypes.c_double(temp_K),
        ctypes.c_int(n_steps),
        ctypes.byref(v_avg),
        ctypes.byref(e_spec),
        ctypes.byref(mass_err),
    )
    if rc != 0:
        raise RuntimeError(f"ns_mat_dfn_battery_v19 failed with error code {rc}")
    return {
        "V_avg_V": v_avg.value,
        "specific_energy_Wh_kg": e_spec.value,
        "mass_rel_err": mass_err.value,
    }


def kubo_optical_v20(
    gap_eV: float = 0.0,
    nk: int = 128,
    n_omega: int = 256,
) -> Dict[str, float]:
    """Compute v20 Kubo-Greenwood optical conductivity & Kramers-Kronig via ns_mat_kubo_optical_v20."""
    lib = load_library()
    metric = ctypes.c_double(0.0)
    kk_err = ctypes.c_double(0.0)
    f_sum_err = ctypes.c_double(0.0)
    rc = lib.ns_mat_kubo_optical_v20(
        ctypes.c_double(gap_eV),
        ctypes.c_int(nk),
        ctypes.c_int(n_omega),
        ctypes.byref(metric),
        ctypes.byref(kk_err),
        ctypes.byref(f_sum_err),
    )
    if rc != 0:
        raise RuntimeError(f"ns_mat_kubo_optical_v20 failed with error code {rc}")
    return {
        "metric": metric.value,
        "kk_err": kk_err.value,
        "f_sum_err": f_sum_err.value,
    }


def thermoelectric_bte_v21(
    mu_eV: float = -0.01,
    temp_K: float = 300.0,
) -> Dict[str, float]:
    """Evaluate v21 Boltzmann Transport Thermoelectric (Bi2Te3-class) via ns_mat_thermoelectric_bte_v21."""
    lib = load_library()
    sigma = ctypes.c_double(0.0)
    seebeck = ctypes.c_double(0.0)
    kappa_e = ctypes.c_double(0.0)
    zt = ctypes.c_double(0.0)
    rc = lib.ns_mat_thermoelectric_bte_v21(
        ctypes.c_double(mu_eV),
        ctypes.c_double(temp_K),
        ctypes.byref(sigma),
        ctypes.byref(seebeck),
        ctypes.byref(kappa_e),
        ctypes.byref(zt),
    )
    if rc != 0:
        raise RuntimeError(f"ns_mat_thermoelectric_bte_v21 failed with error code {rc}")
    return {
        "sigma_S_m": sigma.value,
        "seebeck_uV_K": seebeck.value,
        "kappa_e_W_mK": kappa_e.value,
        "ZT": zt.value,
    }


def percolation_rrn_v22(
    n_side: int = 20,
    p_ceramic: float = 0.45,
) -> Dict[str, float]:
    """Solve v22 AVX2+FMA 3D Percolation RRN composite electrolyte via ns_mat_percolation_rrn_v22."""
    lib = load_library()
    sigma_eff = ctypes.c_double(0.0)
    kirchhoff_err = ctypes.c_double(0.0)
    balance_err = ctypes.c_double(0.0)
    rc = lib.ns_mat_percolation_rrn_v22(
        ctypes.c_int(n_side),
        ctypes.c_double(p_ceramic),
        ctypes.byref(sigma_eff),
        ctypes.byref(kirchhoff_err),
        ctypes.byref(balance_err),
    )
    if rc != 0:
        raise RuntimeError(f"ns_mat_percolation_rrn_v22 failed with error code {rc}")
    return {
        "sigma_eff_mS_cm": sigma_eff.value,
        "kirchhoff_err": kirchhoff_err.value,
        "balance_err": balance_err.value,
    }


def lgd_ferroelectric(
    material_id: int = 0,
    temp_K: float = 300.0,
    stress_MPa: float = 25.0,
) -> Dict[str, float]:
    """Solve v23 Ferroelectric LGD Hysteresis & Piezoelectric Coupling via ns_mat_lgd_ferroelectric."""
    lib = load_library()
    pr = ctypes.c_double(0.0)
    ec = ctypes.c_double(0.0)
    area = ctypes.c_double(0.0)
    res = ctypes.c_double(0.0)
    rc = lib.ns_mat_lgd_ferroelectric(
        ctypes.c_int(material_id),
        ctypes.c_double(temp_K),
        ctypes.c_double(stress_MPa),
        ctypes.byref(pr),
        ctypes.byref(ec),
        ctypes.byref(area),
        ctypes.byref(res),
    )
    if rc != 0:
        raise RuntimeError(f"ns_mat_lgd_ferroelectric failed with error code {rc}")
    return {
        "Pr_C_m2": pr.value,
        "Ec_MV_m": ec.value,
        "loop_area_MJ_m3": area.value,
        "max_residual": res.value,
    }


def nernst_planck_scl(
    electrolyte_id: int = 0,
    phi0_V: float = 0.08,
    steric_nu: float = 0.0,
    temp_K: float = 300.0,
) -> Dict[str, float]:
    """Solve v24 Solid-State Electrolyte Nernst-Planck-Poisson SCL via ns_mat_nernst_planck_scl."""
    lib = load_library()
    lam = ctypes.c_double(0.0)
    sig = ctypes.c_double(0.0)
    pois = ctypes.c_double(0.0)
    bal = ctypes.c_double(0.0)
    rc = lib.ns_mat_nernst_planck_scl(
        ctypes.c_int(electrolyte_id),
        ctypes.c_double(phi0_V),
        ctypes.c_double(steric_nu),
        ctypes.c_double(temp_K),
        ctypes.byref(lam),
        ctypes.byref(sig),
        ctypes.byref(pois),
        ctypes.byref(bal),
    )
    if rc != 0:
        raise RuntimeError(f"ns_mat_nernst_planck_scl failed with error code {rc}")
    return {
        "lambda_D_nm": lam.value,
        "surface_charge_C_m2": sig.value,
        "poisson_res": pois.value,
        "charge_bal_err": bal.value,
    }
