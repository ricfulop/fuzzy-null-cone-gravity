"""Norm-regulated nonlinear holomorphic gradient flow and exact tangent Jacobian.

Integrates the generalized Lefschetz-thimble flow:
    dz/dt = alpha(z) * conj(G(z)),    alpha(z) = (1 + ||G(z)||_2^2 / g0^2)^(-1/2)
together with the exact tangent Jacobian J(t) = dz(t)/dx:
    dJ/dt = alpha * conj(H(z) J) - (alpha^3 / g0^2) * conj(G(z)) outer Re(conj(G(z))^T H(z) J)
    J(0) = I_D.

Strictly NO Complex Langevin and NO linear contours.
"""
from __future__ import annotations

import math
import warnings

import numpy as np
try:
    from scipy.linalg.lapack import zgetrf
    _HAS_SCIPY_ZGETRF = True
except Exception:
    zgetrf = None
    _HAS_SCIPY_ZGETRF = False

from kernel_fast import HolomorphicIKKT


def complex_slogdet(mat: np.ndarray) -> tuple[complex, float]:
    """Warning-free exact complex determinant unit phase and log-modulus."""
    if _HAS_SCIPY_ZGETRF:
        lu, piv, info = zgetrf(mat)
        if info != 0:
            raise FloatingPointError(f"Singular Jacobian in zgetrf (info={info})")
        diag = lu.diagonal()
        abs_d = np.abs(diag)
        if np.any(abs_d == 0.0) or not np.all(np.isfinite(abs_d)):
            raise FloatingPointError("Zero or nonfinite diagonal in Jacobian LU")
        logabs = float(np.sum(np.log(abs_d)))
        swaps = int(np.sum(piv != np.arange(1, len(piv) + 1, dtype=piv.dtype)))
        unit_prod = complex(np.prod(diag / abs_d))
        if swaps % 2 == 1:
            unit_prod = -unit_prod
        return unit_prod / abs(unit_prod), logabs
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        sign, logabs = np.linalg.slogdet(mat)
    if not np.isfinite(logabs) or abs(sign) == 0.0:
        raise FloatingPointError("Singular Jacobian in NumPy slogdet fallback")
    return complex(sign / abs(sign)), float(logabs)


def _rhs(
    model: HolomorphicIKKT,
    z_flat: np.ndarray,
    jac: np.ndarray | None,
    g0: float,
    wrong_conj: bool = False,
) -> tuple[np.ndarray, np.ndarray | None, float]:
    ev = model.evaluate_holomorphic(z_flat, need_hess=(jac is not None), need_phase=False)
    grad = ev["grad"]
    g_norm2 = float(np.vdot(grad, grad).real)
    inv_g0sq = 1.0 / (g0 * g0)
    alpha = 1.0 / math.sqrt(1.0 + g_norm2 * inv_g0sq)
    if wrong_conj:
        return alpha * grad, None, g_norm2

    g_conj = grad.conj()
    dz = alpha * g_conj
    if jac is None:
        return dz, None, g_norm2

    hess = ev["hess"]
    hj = hess @ jac
    v_real = np.real(g_conj @ hj)
    djac = alpha * hj.conj() - (alpha * alpha * alpha * inv_g0sq) * np.outer(g_conj, v_real)
    return dz, djac, g_norm2


def populate_flow_phase(model: HolomorphicIKKT, fs: dict[str, object], need_sv: bool = False) -> dict[str, object]:
    """Lazily compute exact Pfaffian phase, conservation drift, and optional singular values without re-integrating."""
    if fs["action_phase"] is None:
        pf0 = model.pfaffian_unit_phase(fs["matrix_0"])
        action_phase_0 = pf0 * np.exp(-1j * complex(fs["sb_0"]).imag)
        action_phase_0 /= abs(action_phase_0)
        pfT = model.pfaffian_unit_phase(fs["matrix_T"])
        action_phase = pfT * np.exp(-1j * complex(fs["sb"]).imag)
        action_phase /= abs(action_phase)
        total_phase = fs["jac_phase"] * action_phase
        total_phase /= abs(total_phase)
        fs["action_phase"] = complex(action_phase)
        fs["total_phase"] = complex(total_phase)
        fs["im_drift"] = float(abs(np.angle(action_phase / action_phase_0)))
    if need_sv and fs["sv_min_M"] is None:
        fs["sv_min_M"] = float(np.linalg.svdvals(fs["matrix_T"])[-1])
        fs["sv_min_J"] = float(np.linalg.svdvals(fs["jac"])[-1]) if fs["jac"] is not None else 1.0
    return fs


def integrate_flow(
    model: HolomorphicIKKT,
    x_real: np.ndarray,
    flow_time: float,
    g0: float = 20.0,
    rk_steps: int = 2,
    need_jacobian: bool = True,
    need_phase: bool = True,
    need_sv: bool = False,
    wrong_conj: bool = False,
) -> dict[str, object]:
    """Integrate norm-regulated holomorphic flow from real x_real to flow_time."""
    x_flat = np.asarray(x_real, dtype=np.float64).reshape(model.dim)
    z = x_flat.astype(np.complex128)
    dim = model.dim

    ev0 = model.evaluate_holomorphic(z, need_hess=False, need_phase=False)
    s_full_re_0 = float(ev0["s_full_re"])

    if flow_time == 0.0:
        jac = np.eye(dim, dtype=np.complex128) if need_jacobian else None
        out: dict[str, object] = {
            "z": z.reshape(10, model.d),
            "jac": jac,
            "sb_0": complex(ev0["sb"]),
            "sb": complex(ev0["sb"]),
            "matrix_0": ev0["matrix"],
            "matrix_T": ev0["matrix"],
            "logabs_pf": float(ev0["logabs_pf"]),
            "s_full_re": s_full_re_0,
            "s_full_re_0": s_full_re_0,
            "delta_s_re": 0.0,
            "logabs_det_j": 0.0,
            "s_eff": s_full_re_0,
            "action_phase": None,
            "jac_phase": 1.0 + 0.0j,
            "total_phase": None,
            "im_drift": 0.0,
            "displacement_norm": 0.0,
            "max_imag_z": 0.0,
            "sv_min_M": None,
            "sv_min_J": None,
        }
        if need_phase or need_sv:
            populate_flow_phase(model, out, need_sv=need_sv)
        return out

    dt = float(flow_time) / int(rk_steps)
    jac = np.eye(dim, dtype=np.complex128) if need_jacobian else None

    for _ in range(int(rk_steps)):
        k1_z, k1_j, _ = _rhs(model, z, jac, g0, wrong_conj=wrong_conj)
        z2 = z + 0.5 * dt * k1_z
        j2 = (jac + 0.5 * dt * k1_j) if jac is not None else None
        k2_z, k2_j, _ = _rhs(model, z2, j2, g0, wrong_conj=wrong_conj)
        z3 = z + 0.5 * dt * k2_z
        j3 = (jac + 0.5 * dt * k2_j) if jac is not None else None
        k3_z, k3_j, _ = _rhs(model, z3, j3, g0, wrong_conj=wrong_conj)
        z4 = z + dt * k3_z
        j4 = (jac + dt * k3_j) if jac is not None else None
        k4_z, k4_j, _ = _rhs(model, z4, j4, g0, wrong_conj=wrong_conj)

        z = z + (dt / 6.0) * (k1_z + 2.0 * k2_z + 2.0 * k3_z + k4_z)
        if jac is not None:
            jac = jac + (dt / 6.0) * (k1_j + 2.0 * k2_j + 2.0 * k3_j + k4_j)

    evT = model.evaluate_holomorphic(z, need_hess=False, need_phase=False)
    sb_T = complex(evT["sb"])
    logabs_pf_T = float(evT["logabs_pf"])
    s_full_re_T = float(evT["s_full_re"])

    if jac is not None:
        sign_j, logabs_det_j = complex_slogdet(jac)
        jac_phase = sign_j
    else:
        logabs_det_j = 0.0
        jac_phase = 1.0 + 0.0j

    out = {
        "z": z.reshape(10, model.d),
        "jac": jac,
        "sb_0": complex(ev0["sb"]),
        "sb": sb_T,
        "matrix_0": ev0["matrix"],
        "matrix_T": evT["matrix"],
        "logabs_pf": logabs_pf_T,
        "s_full_re": s_full_re_T,
        "s_full_re_0": s_full_re_0,
        "delta_s_re": s_full_re_T - s_full_re_0,
        "logabs_det_j": logabs_det_j,
        "s_eff": s_full_re_T - logabs_det_j,
        "action_phase": None,
        "jac_phase": jac_phase,
        "total_phase": None,
        "im_drift": None,
        "displacement_norm": float(np.linalg.norm(z - x_flat)),
        "max_imag_z": float(np.max(np.abs(z.imag))),
        "sv_min_M": None,
        "sv_min_J": None,
    }
    if need_phase or need_sv:
        populate_flow_phase(model, out, need_sv=need_sv)
    return out


def fd_flow_jacobian(
    model: HolomorphicIKKT,
    x_real: np.ndarray,
    flow_time: float,
    g0: float = 20.0,
    rk_steps: int = 2,
    eps: float = 1e-6,
) -> np.ndarray:
    """Direct central finite-difference Jacobian d phi_T(x) / dx for independent verification."""
    x_flat = np.asarray(x_real, dtype=np.float64).reshape(model.dim)
    j_fd = np.empty((model.dim, model.dim), dtype=np.complex128)
    for col in range(model.dim):
        xp = x_flat.copy()
        xm = x_flat.copy()
        xp[col] += eps
        xm[col] -= eps
        zp = integrate_flow(
            model, xp, flow_time, g0=g0, rk_steps=rk_steps, need_jacobian=False, need_phase=False
        )["z"].reshape(model.dim)
        zm = integrate_flow(
            model, xm, flow_time, g0=g0, rk_steps=rk_steps, need_jacobian=False, need_phase=False
        )["z"].reshape(model.dim)
        j_fd[:, col] = (zp - zm) / (2.0 * eps)
    return j_fd
