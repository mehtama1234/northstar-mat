"""Zero-dependency Python ctypes SDK for NorthStar-Mat v6.0.0 Unified C ABI."""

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
