#!/usr/bin/env python3
"""Bridge B Mission 2: Certified 4D Species Scale Bound Under Standard Model Content.

Combines two complementary, IR-safe physical mechanisms across
N_sp in {0, 1, 10, 50, 118 (exact SM), 300, 1000, 3000}:
  1. Dispersive 4-Graviton (4h) Inelastic Unitarity + Dynamical Eikonal + BH Entropy SDPs:
       - Exact IR-finite 2 -> 2 minimal Einstein+matter partial-wave unitarity floor
         rho_J^{(4+-)}(s) >= sum_X (1/2) |S_J^{(4+- -> X Xbar)}(s)|^2
         satisfying Parseval's theorem and the universal 1 : 3 : 12 optical ratio
         N_T = N_S + 3 N_F + 12 N_V (= 283 for SM: N_V=12, N_F=45, N_H=4, N_sp=118).
       - Tested across Attack 2 smeared SDPs (R = 8, 10, 12; ir_rs_plus_uv & uv_only;
         stdBH vs S_BH >= N_sp; sub-cutoff 0<s<1 SM running sensitivity) AND Attack 4
         non-projective Clarabel LP48 & coupled 2x2 SOCP32 (with exact Schur-complement
         channel bound [[rho_0+, rho_04], [rho_04, rho_4+ - rho_SM]] >= 0).
  2. Coupled 4D Spin-2 Flavor-Singlet Channel [hh, S_singlet] & BH Species Compton Radius:
       - Tree unitarity |Re a_2| <= 1/2  =>  N_T G_N M_new^2 <= 60  (M ~ N_T^{-1/2})
       - Schwinger-Dyson UHP Landau-ghost analyticity |s_ghost| >= 1 => N_T G_N M_new^2 <= 240
       - BH species entropy Compton horizon R_S(M_BH_min) <= M_new^{-1} => G_N M_new^2 <= pi / N_sp
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import sparse
from scipy.special import eval_jacobi

THIS_DIR = Path(__file__).resolve().parent
MODAL_BRIDGE_DIR = Path("/repo/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap")
if MODAL_BRIDGE_DIR.exists():
    for _mp in (
        "/repo/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap",
        "/repo/exploratory/nonstring_4d_graviton/sprint2_as_bh_entropy",
        "/repo/exploratory/nonstring_4d_graviton/sprint2_as_bh_entropy/upstream",
        "/repo/exploratory/nonstring_4d_graviton/moonshot1_minimal_greyzone",
        "/repo/exploratory/nonstring_4d_graviton/attack4_nonprojective_sampling",
        "/repo/exploratory/nonstring_4d_graviton/moonshot2_regime2_finitewidth",
        "/repo/exploratory/nonstring_4d_graviton/sprint2_nonklt_5pt",
    ):
        if _mp not in sys.path:
            sys.path.insert(0, _mp)
elif str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import common_bridgeB as cb

try:
    import modal
except ImportError:
    modal = None


M_PL_STD_GEV = 1.22089e19
M_PL_RED_GEV = M_PL_STD_GEV / math.sqrt(8.0 * math.pi)
M_GUT_GEV = 2.0e16

N_SP_GRID = [0, 1, 10, 50, 118, 300, 1000, 3000]


def _species_tuple(n_sp: int, matter_family: str) -> Tuple[float, float, float]:
    if n_sp == 0:
        return (0.0, 0.0, 0.0)
    if matter_family == "pure_scalar":
        return (float(n_sp), 0.0, 0.0)
    if matter_family == "sm_ratio":
        scale = float(n_sp) / 118.0
        return (4.0 * scale, 45.0 * scale, 12.0 * scale)
    raise ValueError(f"Unknown matter_family={matter_family}")


# ---------------------------------------------------------------------------
# 1. Exact IR-Safe 2 -> 2 Minimal Einstein+Matter Partial Waves (1 : 3 : 12)
# ---------------------------------------------------------------------------


def _wigner_d_mn(J: int, m1: int, m2: int, x: np.ndarray) -> np.ndarray:
    """Evaluate Wigner d^J_{m1, m2}(x) for m1 >= |m2| >= 0."""
    a = m1 - m2
    b = m1 + m2
    k = J - m1
    norm = math.sqrt(
        math.factorial(J + m1) * math.factorial(J - m1)
        / (math.factorial(J + m2) * math.factorial(J - m2))
    )
    return (
        norm
        * (((1.0 - x) * 0.5) ** (0.5 * a))
        * (((1.0 + x) * 0.5) ** (0.5 * b))
        * eval_jacobi(k, a, b, x)
    )


def build_exact_2to2_inelastic_table(j_max: int = 130, n_quad: int = 220) -> Dict[str, Any]:
    """Compute exact IR-finite partial-wave coefficients C[spin][J] for h+ h- -> X Xbar.

    At (8*pi*G_N * s = 1), inelastic 2->2 unitarity bounds:
      rho_J^{(4+-)}(s) >= sum_X (N_X * C[X][J]) * (8*pi*G_N * s)^2.
    For scalar (spin 0), only even J >= 4 (4+) contribute; Weyl (1/2) & vector (1)
    contribute across both 4+ (even J >= 4) and 4- (odd J >= 5).
    """
    xg, wg = leggauss(n_quad)
    vals_sc = 0.25 * (1.0 - xg * xg)
    vals_wy = 0.25 * np.sqrt(np.maximum(0.0, 1.0 - xg)) * (np.maximum(0.0, 1.0 + xg) ** 1.5)
    vals_vc = 0.25 * ((1.0 + xg) ** 2)

    table: Dict[str, Dict[int, float]] = {"sc": {}, "weyl": {}, "vec": {}}
    for J in range(4, j_max + 1):
        d40 = _wigner_d_mn(J, 4, 0, xg)
        d41 = _wigner_d_mn(J, 4, 1, xg)
        d42 = _wigner_d_mn(J, 4, 2, xg)
        ov_sc = float(np.sum(wg * vals_sc * d40))
        ov_wy = float(np.sum(wg * vals_wy * d41))
        ov_vc = float(np.sum(wg * vals_vc * d42))
        table["sc"][J] = 0.5 * (ov_sc * ov_sc) / (512.0 * math.pi * math.pi)
        table["weyl"][J] = 1.0 * (ov_wy * ov_wy) / (512.0 * math.pi * math.pi)
        table["vec"][J] = 1.0 * (ov_vc * ov_vc) / (512.0 * math.pi * math.pi)

    parseval = {}
    for key, mult_exact in [("sc", 1.0), ("weyl", 3.0), ("vec", 12.0)]:
        exact_fwd = mult_exact / (960.0 * math.pi)
        pw_sum = 8.0 * math.pi * sum((2 * J + 1) * table[key][J] for J in range(4, j_max + 1))
        parseval[key] = {
            "exact_fwd": exact_fwd,
            "pw_sum": pw_sum,
            "rel_err": (pw_sum - exact_fwd) / exact_fwd,
        }
    return {"table": table, "j_max": j_max, "parseval": parseval}


_C_TABLE_CACHE: Optional[Dict[str, Any]] = None


def get_c_table() -> Dict[str, Any]:
    global _C_TABLE_CACHE
    if _C_TABLE_CACHE is None:
        _C_TABLE_CACHE = build_exact_2to2_inelastic_table(j_max=130, n_quad=220)
    return _C_TABLE_CACHE


def sm_floor_vec_attack2(
    sys_uv: Any,
    G_N: float,
    n_s: float,
    n_f: float,
    n_v: float,
    include_continuum: bool = True,
    floor_mode: str = "born",
) -> np.ndarray:
    """Compute rho_lo^{SM}(col) for every Attack 2 column from exact 2->2 unitarity."""
    if n_s == 0.0 and n_f == 0.0 and n_v == 0.0:
        return np.zeros(len(sys_uv.s_arr), dtype=np.float64)
    tab = get_c_table()["table"]
    j_cap = get_c_table()["j_max"]
    k2 = 8.0 * math.pi * G_N
    flo = np.zeros(len(sys_uv.s_arr), dtype=np.float64)
    for idx, m_t in enumerate(sys_uv.meta):
        ch, s_val, third = m_t[0], float(m_t[1]), float(m_t[2])
        if ch in ("h4+", "h4-"):
            J = int(round(third))
        elif include_continuum and ch in ("b_h4+", "b_h4-"):
            impact_b = third
            j_raw = int(round(0.5 * impact_b * math.sqrt(s_val) - 0.5))
            if ch == "b_h4+":
                J = max(4, j_raw + (j_raw % 2))
            else:
                J = max(5, j_raw + (1 - (j_raw % 2)))
        else:
            continue
        if J <= j_cap:
            cJ = n_s * tab["sc"][J] + n_f * tab["weyl"][J] + n_v * tab["vec"][J]
            val = cJ * ((k2 * s_val) ** 2)
            flo[idx] = (1.0 - math.exp(-min(val, 50.0))) if floor_mode == "unitarized" else val
    return flo


def sm_floor_attack4_pm(
    pairs: Sequence[Tuple[int, int]],
    mus: np.ndarray,
    k2_fixed: float,
    n_s: float,
    n_f: float,
    n_v: float,
    floor_mode: str = "born",
) -> np.ndarray:
    """Compute rho_lo^{SM} for Attack 4 (J, iz) 4+ / 4- pairs."""
    if not pairs or (n_s == 0.0 and n_f == 0.0 and n_v == 0.0):
        return np.zeros(len(pairs), dtype=np.float64)
    tab = get_c_table()["table"]
    j_cap = get_c_table()["j_max"]
    flo = np.zeros(len(pairs), dtype=np.float64)
    for k, (J, iz) in enumerate(pairs):
        if 4 <= J <= j_cap:
            cJ = n_s * tab["sc"][J] + n_f * tab["weyl"][J] + n_v * tab["vec"][J]
            val = cJ * ((k2_fixed * float(mus[iz])) ** 2)
            flo[k] = (1.0 - math.exp(-min(val, 50.0))) if floor_mode == "unitarized" else val
    return flo


# ---------------------------------------------------------------------------
# 2. Sub-Cutoff (0 < s < 1) SM Loop Sensitivity Check
# ---------------------------------------------------------------------------


def compute_subcutoff_sm_rhs_shift(
    basis: Any,
    G_N: float,
    n_s: float,
    n_f: float,
    n_v: float,
    s_min: float = 1e-4,
    n_s_sub: int = 16,
) -> Dict[str, Any]:
    """Quantify sub-cutoff (0 < s < 1) SM 2->2 inelastic spectral shift to Attack 2 B2_imp.

    Integrates the IR-finite 2->2 SM spectral density rho_J^{(4+-)}(s) ~ (k2*s)^2
    over s in [s_min, 1.0]. Because rho ~ s^2 cancels the 1/s^2 dispersive pole weight,
    the integral converges cleanly at s -> 0 and shifts B2_imp by O(N_T * k2).
    """
    tab = get_c_table()["table"]
    k2 = 8.0 * math.pi * G_N
    xq, wq = leggauss(n_s_sub)
    s_nodes = s_min + (1.0 - s_min) * 0.5 * (xq + 1.0)
    ds_nodes = (1.0 - s_min) * 0.5 * wq
    p2 = basis.p2
    Phi = basis.Phi
    meas = basis.meas
    R = basis.R
    shift_b2 = np.zeros(R + 1, dtype=np.float64)
    pref_4h = 1.0 / (math.pi * max(G_N, 1e-30))

    for sv, dsv in zip(s_nodes, ds_nodes):
        z = 1.0 - 2.0 * p2 / sv
        in_cut = p2 < sv
        if not np.any(in_cut):
            continue
        dmp = np.where(in_cut, sv - p2, 1.0)
        dpp = sv + p2
        p6 = p2 ** 3
        s2_4 = Phi @ np.where(in_cut, (p6 / ((sv * sv) * dpp)) * meas, 0.0)
        for J in range(4, 29):
            cJ = n_s * tab["sc"][J] + n_f * tab["weyl"][J] + n_v * tab["vec"][J]
            if cJ <= 0.0:
                continue
            rho_val = cJ * ((k2 * sv) ** 2)
            w_disc = (2 * J + 1) * dsv * pref_4h / (sv ** 3)
            p08 = np.where(in_cut, eval_jacobi(J - 4, 0, 8, np.clip(z, -1.0, 1.0)), 0.0)
            col_b2 = Phi @ (np.where(in_cut, p08 * ((dmp * dmp) / (sv * sv)), 0.0) * meas) + s2_4
            shift_b2 += w_disc * rho_val * col_b2
    rel_norm = float(np.linalg.norm(shift_b2) / max(np.linalg.norm(basis.v_pole_l1[: R + 1]), 1e-30))
    v_shift = np.zeros(basis.nvar_l1, dtype=np.float64)
    v_shift[: R + 1] = shift_b2
    return {"v_shift_l1": v_shift, "rel_norm_vs_pole": rel_norm}


# ---------------------------------------------------------------------------
# 3. Certified Attack 4 LP48 & SOCP32 Solvers with Custom SM Floor + Farkas
# ---------------------------------------------------------------------------


def _verify_conic_farkas(
    A_orig: sparse.csc_matrix,
    b_orig: np.ndarray,
    cones: List[Any],
    z_ray: np.ndarray,
) -> Dict[str, Any]:
    """Verify exact unscaled Farkas certificate A^T z = 0, b.z < 0, z in K^*."""
    import clarabel

    bz = float(b_orig @ z_ray)
    z_norm = max(float(np.linalg.norm(z_ray)), 1e-30)
    b_norm = max(float(np.linalg.norm(b_orig)), 1e-30)
    atz_rel = float(np.linalg.norm(A_orig.T @ z_ray) / max(1.0, float(sparse.linalg.norm(A_orig, ord=np.inf)) * z_norm))
    rel_bz = bz / (b_norm * z_norm)

    cursor = 0
    min_nn = 0.0
    min_soc = 0.0
    for c in cones:
        if isinstance(c, clarabel.ZeroConeT):
            cursor += c.dim
        elif isinstance(c, clarabel.NonnegativeConeT):
            seg = z_ray[cursor : cursor + c.dim]
            if len(seg) > 0:
                min_nn = min(min_nn, float(np.min(seg)) / z_norm)
            cursor += c.dim
        elif isinstance(c, clarabel.SecondOrderConeT):
            seg = z_ray[cursor : cursor + c.dim]
            norm_tail = float(np.linalg.norm(seg[1:]))
            min_soc = min(min_soc, float(seg[0] - norm_tail) / z_norm)
            cursor += c.dim
    ok = bool(bz < -1e-9 and rel_bz < -1e-10 and atz_rel <= 1e-7 and min_nn >= -1e-7 and min_soc >= -1e-7)
    return {
        "certified_infeasible": ok,
        "b_dot_z": bz,
        "rel_b_dot_z": rel_bz,
        "rel_AT_z": atz_rel,
        "min_nonneg_rel": min_nn,
        "min_soc_rel": min_soc,
    }


def solve_attack4_lp_sm(
    ups: Dict[str, Any],
    sys_obj: Any,
    k2_fixed: float,
    n_s: float,
    n_f: float,
    n_v: float,
    objective: str = "g4_max",
    beta: Optional[float] = 0.84,
    c_BH: Optional[float] = 0.5,
    e_min_mode: str = "m_new",
    e_min_val: float = 1.0,
    rho_max_grey: float = 2.0,
    compute_farkas: bool = True,
    floor_mode: str = "born",
) -> Dict[str, Any]:
    """Solve Attack 4 LP48 with SM 2->2 partial-wave lower bound using Clarabel."""
    import clarabel

    sm1 = ups["sm1"]
    t0 = time.time()
    n_var = sys_obj.n_var
    n_eft = sys_obj.n_eft
    eft_idx = {name: i for i, name in enumerate(sys_obj.eft_names)}
    n_pp = len(sys_obj.pp_pairs)
    n_pm = len(sys_obj.pm_pairs)

    bh_info = sm1.compute_attack4_bh_mask(sys_obj, k2_fixed, beta, c_BH, e_min_mode=e_min_mode, e_min_val=e_min_val)
    is_bh = bh_info["is_bh_fn"]
    delta_mu = bh_info["delta_mu"]

    lb = np.full(n_var, -np.inf, dtype=np.float64)
    ub = np.full(n_var, np.inf, dtype=np.float64)
    for nm in ("k2", "g4", "q3"):
        if nm in eft_idx:
            lb[eft_idx[nm]] = 0.0
    lb[eft_idx["k2"]] = float(k2_fixed)
    ub[eft_idx["k2"]] = float(k2_fixed)

    # Scalar 0+ / 0- spectral bounds
    for k, (J, iz) in enumerate(sys_obj.pp_pairs):
        col = n_eft + k
        if is_bh(J, iz):
            dm = float(delta_mu[iz])
            lb[col] = 1.0 - dm
            ub[col] = 1.0 + dm
        else:
            lb[col] = 0.0
            ub[col] = float(rho_max_grey)

    # Tensor 4+ / 4- spectral bounds with exact SM 2->2 inelastic floor
    flo_pm = sm_floor_attack4_pm(sys_obj.pm_pairs, sys_obj.mus, k2_fixed, n_s, n_f, n_v, floor_mode=floor_mode)
    for k, (J, iz) in enumerate(sys_obj.pm_pairs):
        col = n_eft + n_pp + k
        if is_bh(J, iz):
            dm = float(delta_mu[iz])
            lb[col] = max(1.0 - dm, float(flo_pm[k]))
            ub[col] = 1.0 + dm
        else:
            lb[col] = float(flo_pm[k])
            ub[col] = float(rho_max_grey)

    bad_box = np.where(lb > ub + 1e-12)[0]
    if len(bad_box) > 0:
        return {
            "feasible": False,
            "status": "InfeasibleBoxFloorExceedsCap",
            "farkas": {
                "certified_infeasible": True,
                "method": "direct_box_floor_exceeds_ub",
                "n_violated_cols": int(len(bad_box)),
                "max_violation": float(np.max(lb[bad_box] - ub[bad_box])),
            },
            "elapsed_sec": round(time.time() - t0, 3),
        }

    q_obj = np.zeros(n_var, dtype=np.float64)
    sign_mult = 1.0
    if objective == "g4_max":
        q_obj[eft_idx["g4"]] = -1.0
        sign_mult = -1.0
    elif objective == "g4_min":
        q_obj[eft_idx["g4"]] = 1.0
    elif objective == "feasibility":
        pass
    else:
        raise ValueError(f"Unsupported objective={objective}")

    A_eq = sparse.csc_matrix(sys_obj.A_eq_scaled)
    n_eq = A_eq.shape[0]
    # Fixed columns as ZeroConeT + box inequalities as NonnegativeConeT
    fix_mask = np.isfinite(lb) & np.isfinite(ub) & (np.abs(ub - lb) <= 1e-14)
    fix_idx = np.where(fix_mask)[0]
    lb_idx = np.where((~fix_mask) & np.isfinite(lb))[0]
    ub_idx = np.where((~fix_mask) & np.isfinite(ub))[0]

    rows = [A_eq]
    b_list = [np.zeros(n_eq, dtype=np.float64)]
    cones: List[Any] = []
    if len(fix_idx) > 0:
        A_fix = sparse.csc_matrix((np.ones(len(fix_idx)), (np.arange(len(fix_idx)), fix_idx)), shape=(len(fix_idx), n_var))
        rows.append(A_fix)
        b_list.append(lb[fix_idx].copy())
    cones.append(clarabel.ZeroConeT(n_eq + len(fix_idx)))

    n_nn = len(lb_idx) + len(ub_idx)
    if len(lb_idx) > 0:
        A_lb = sparse.csc_matrix((-np.ones(len(lb_idx)), (np.arange(len(lb_idx)), lb_idx)), shape=(len(lb_idx), n_var))
        rows.append(A_lb)
        b_list.append(-lb[lb_idx].copy())
    if len(ub_idx) > 0:
        A_ub = sparse.csc_matrix((np.ones(len(ub_idx)), (np.arange(len(ub_idx)), ub_idx)), shape=(len(ub_idx), n_var))
        rows.append(A_ub)
        b_list.append(ub[ub_idx].copy())
    if n_nn > 0:
        cones.append(clarabel.NonnegativeConeT(n_nn))

    A_full = sparse.vstack(rows, format="csc")
    b_full = np.concatenate(b_list)
    P_zero = sparse.csc_matrix((n_var, n_var), dtype=np.float64)

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-10
    settings.tol_gap_rel = 1e-10
    settings.tol_feas = 1e-10
    settings.max_iter = 2000

    sol = clarabel.DefaultSolver(P_zero, q_obj, A_full, b_full, cones, settings).solve()
    ok = sol.status in (clarabel.SolverStatus.Solved, clarabel.SolverStatus.AlmostSolved)
    if not ok:
        fk = None
        if compute_farkas and sol.z is not None:
            fk = _verify_conic_farkas(A_full, b_full, cones, np.asarray(sol.z, dtype=np.float64))
        return {
            "feasible": False,
            "status": str(sol.status),
            "farkas": fk,
            "elapsed_sec": round(time.time() - t0, 3),
        }

    x = np.asarray(sol.x, dtype=np.float64)
    p_val = float(sign_mult * sol.obj_val)
    d_val = float(sign_mult * sol.obj_val_dual)
    rel_gap = abs(p_val - d_val) / max(1.0, abs(p_val), abs(d_val))
    raw_res = sys_obj.A_eq_raw @ x
    rel_eq = float(np.linalg.norm(raw_res) / max(1.0, np.linalg.norm(sys_obj.A_eq_raw, ord=np.inf) * np.linalg.norm(x, ord=np.inf)))
    return {
        "feasible": True,
        "status": str(sol.status),
        "obj_val": p_val,
        "dual_val": d_val,
        "rel_dual_gap": rel_gap,
        "rel_eq_res": rel_eq,
        "eft": {nm: float(x[eft_idx[nm]]) for nm in sys_obj.eft_names},
        "elapsed_sec": round(time.time() - t0, 3),
    }


def solve_attack4_socp_sm(
    ups: Dict[str, Any],
    sys_obj: Any,
    k2_fixed: float,
    n_s: float,
    n_f: float,
    n_v: float,
    objective: str = "g4_max",
    beta: Optional[float] = 0.84,
    c_BH: Optional[float] = 0.5,
    e_min_mode: str = "m_new",
    e_min_val: float = 1.0,
    rho_max_grey: float = 2.0,
    compute_farkas: bool = True,
    floor_mode: str = "born",
) -> Dict[str, Any]:
    """Solve Attack 4 coupled 2x2 SOCP32 with exact SM Schur constraint [[ppe, off], [off, pm - flo]] >= 0."""
    import clarabel

    sm1 = ups["sm1"]
    t0 = time.time()
    n_var = sys_obj.n_var
    eft_idx = {name: i for i, name in enumerate(sys_obj.eft_names)}
    m = sys_obj.socp_meta

    bh_info = sm1.compute_attack4_bh_mask(sys_obj, k2_fixed, beta, c_BH, e_min_mode=e_min_mode, e_min_val=e_min_val)
    is_bh = bh_info["is_bh_fn"]
    delta_mu = bh_info["delta_mu"]

    q_obj = np.zeros(n_var, dtype=np.float64)
    sign_mult = 1.0
    if objective == "g4_max":
        q_obj[eft_idx["g4"]] = -1.0
        sign_mult = -1.0
    elif objective == "feasibility":
        pass
    else:
        raise ValueError(f"Unsupported SOCP objective={objective}")

    rows_l, cols_l, vals_l, b_l, cones = [], [], [], [], []
    row_cursor = 0

    def add_coo(r: np.ndarray, c_i: np.ndarray, v: np.ndarray, bv: np.ndarray) -> None:
        nonlocal row_cursor
        if len(bv) == 0:
            return
        rows_l.append(r + row_cursor)
        cols_l.append(c_i)
        vals_l.append(v)
        b_l.append(bv)
        row_cursor += len(bv)

    # 1. ZeroConeT: A_eq_scaled x = 0 and k2 = k2_fixed
    A_sp = sparse.coo_matrix(sys_obj.A_eq_scaled)
    n_eq = sys_obj.A_eq_scaled.shape[0]
    add_coo(A_sp.row, A_sp.col, A_sp.data, np.zeros(n_eq, dtype=np.float64))
    add_coo(np.array([0]), np.array([eft_idx["k2"]]), np.array([1.0]), np.array([float(k2_fixed)]))
    cones.append(clarabel.ZeroConeT(n_eq + 1))

    # 2. NonnegativeConeT
    n_nn = 0

    def add_box(idxs: np.ndarray, lo_v: np.ndarray, hi_v: np.ndarray) -> None:
        nonlocal n_nn
        k = len(idxs)
        if k == 0:
            return
        add_coo(np.arange(k), idxs, -np.ones(k), -lo_v)
        add_coo(np.arange(k), idxs, np.ones(k), hi_v)
        n_nn += 2 * k

    # EFT >= 0
    for nm in ("g4", "q3"):
        if nm in eft_idx:
            add_coo(np.array([0]), np.array([eft_idx[nm]]), np.array([-1.0]), np.array([0.0]))
            n_nn += 1

    # Scalar & odd-4- pair classifications
    def _bh_bounds(pairs: List[Tuple[int, int]]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        cnt = len(pairs)
        lo_a = np.zeros(cnt, dtype=np.float64)
        hi_a = np.full(cnt, float(rho_max_grey), dtype=np.float64)
        bh_a = np.zeros(cnt, dtype=bool)
        for k, (J, iz) in enumerate(pairs):
            if is_bh(J, iz):
                dm = float(delta_mu[iz])
                lo_a[k] = 1.0 - dm
                hi_a[k] = 1.0 + dm
                bh_a[k] = True
        return lo_a, hi_a, bh_a

    # pp_odd, low_pp
    for off_key, n_key, pairs_key in [
        ("off_pp_odd", "n_pp_odd", sys_obj.pp_pairs),
        ("off_low_pp", "n_low_pp", m["low_pp_pairs"]),
    ]:
        lo_a, hi_a, _ = _bh_bounds(pairs_key)
        idxs = np.arange(m[off_key], m[off_key] + m[n_key])
        add_box(idxs, lo_a, hi_a)

    # odd_pm with SM 2->2 floor
    lo_opm, hi_opm, _ = _bh_bounds(m["odd_pm_pairs"])
    flo_opm = sm_floor_attack4_pm(m["odd_pm_pairs"], sys_obj.mus, k2_fixed, n_s, n_f, n_v, floor_mode=floor_mode)
    lo_opm = np.maximum(lo_opm, flo_opm)
    if np.any(lo_opm > hi_opm + 1e-12):
        return {
            "feasible": False,
            "status": "InfeasibleOddPmFloorExceedsCap",
            "farkas": {"certified_infeasible": True, "method": "direct_box_floor_exceeds_ub"},
            "elapsed_sec": round(time.time() - t0, 3),
        }
    add_box(np.arange(m["off_odd_pm"], m["off_odd_pm"] + m["n_odd_pm"]), lo_opm, hi_opm)

    # Even J >= 4 blocks
    lo_blk, hi_blk, _ = _bh_bounds(m["even_ge4_pairs"])
    flo_blk = sm_floor_attack4_pm(m["even_ge4_pairs"], sys_obj.mus, k2_fixed, n_s, n_f, n_v, floor_mode=floor_mode)
    lo_ppe = lo_blk.copy()
    lo_pm = np.maximum(lo_blk, flo_blk)
    if np.any(lo_pm > hi_blk + 1e-12):
        return {
            "feasible": False,
            "status": "InfeasibleEvenPmFloorExceedsCap",
            "farkas": {"certified_infeasible": True, "method": "direct_box_floor_exceeds_ub"},
            "elapsed_sec": round(time.time() - t0, 3),
        }

    b_ppe = np.arange(m["off_blk_ppe"], m["off_blk_ppe"] + m["n_blk"])
    b_pm = np.arange(m["off_blk_pm"], m["off_blk_pm"] + m["n_blk"])
    b_off = np.arange(m["off_blk_off"], m["off_blk_off"] + m["n_blk"])
    add_box(b_ppe, lo_ppe, hi_blk)
    add_box(b_pm, lo_pm, hi_blk)
    cones.append(clarabel.NonnegativeConeT(n_nn))

    # 3. SecondOrderConeT(3) blocks
    nk = m["n_blk"]
    if nk > 0:
        kb = np.arange(nk, dtype=int)
        r_c = np.concatenate([3 * kb, 3 * kb, 3 * kb + 1, 3 * kb + 2, 3 * kb + 2])
        c_c = np.concatenate([b_ppe, b_pm, b_off, b_ppe, b_pm])

        # Lower PSD cone: [[ppe - lo_ppe, off], [off, pm - lo_pm]] >= 0
        # s = [(ppe - lo_ppe) + (pm - lo_pm), 2*off, (ppe - lo_ppe) - (pm - lo_pm)] in Q^3
        # => -M x + s = [-(lo_ppe + lo_pm), 0, -(lo_ppe - lo_pm)]
        b1 = np.zeros(3 * nk, dtype=np.float64)
        b1[0::3] = -(lo_ppe + lo_pm)
        b1[2::3] = -(lo_ppe - lo_pm)
        v1 = np.concatenate([np.full(nk, -1.0), np.full(nk, -1.0), np.full(nk, -2.0), np.full(nk, -1.0), np.full(nk, 1.0)])
        add_coo(r_c, c_c, v1, b1)
        cones.extend([clarabel.SecondOrderConeT(3)] * nk)

        # Upper PSD cone: hi_blk * I_2 - [[ppe, off], [off, pm]] >= 0
        b2 = np.zeros(3 * nk, dtype=np.float64)
        b2[0::3] = 2.0 * hi_blk
        v2 = np.concatenate([np.full(nk, 1.0), np.full(nk, 1.0), np.full(nk, 2.0), np.full(nk, 1.0), np.full(nk, -1.0)])
        add_coo(r_c, c_c, v2, b2)
        cones.extend([clarabel.SecondOrderConeT(3)] * nk)

    A_mat = sparse.csc_matrix((np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))), shape=(row_cursor, n_var))
    P_zero = sparse.csc_matrix((n_var, n_var), dtype=np.float64)
    b_vec = np.concatenate(b_l)

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9
    settings.reduced_tol_gap_abs = 1e-7
    settings.reduced_tol_gap_rel = 1e-7
    settings.reduced_tol_feas = 1e-7
    settings.max_iter = 600

    sol = clarabel.DefaultSolver(P_zero, q_obj, A_mat, b_vec, cones, settings).solve()
    ok = sol.status in (clarabel.SolverStatus.Solved, clarabel.SolverStatus.AlmostSolved)
    if not ok:
        fk = None
        if compute_farkas and sol.z is not None:
            fk = _verify_conic_farkas(A_mat, b_vec, cones, np.asarray(sol.z, dtype=np.float64))
        return {
            "feasible": False,
            "status": str(sol.status),
            "farkas": fk,
            "elapsed_sec": round(time.time() - t0, 3),
        }

    x = np.asarray(sol.x, dtype=np.float64)
    p_val = float(sign_mult * sol.obj_val)
    d_val = float(sign_mult * sol.obj_val_dual)
    rel_gap = abs(p_val - d_val) / max(1.0, abs(p_val), abs(d_val))
    raw_res = sys_obj.A_eq_raw @ x
    rel_eq = float(np.linalg.norm(raw_res) / max(1.0, np.linalg.norm(sys_obj.A_eq_raw, ord=np.inf) * np.linalg.norm(x, ord=np.inf)))
    return {
        "feasible": True,
        "status": str(sol.status),
        "obj_val": p_val,
        "dual_val": d_val,
        "rel_dual_gap": rel_gap,
        "rel_eq_res": rel_eq,
        "eft": {nm: float(x[eft_idx[nm]]) for nm in sys_obj.eft_names},
        "elapsed_sec": round(time.time() - t0, 3),
    }


# ---------------------------------------------------------------------------
# 4. Coupled Spin-2 Flavor-Singlet [hh, S_singlet] & BH Species Entropy Curves
# ---------------------------------------------------------------------------


def eval_spin2_singlet_and_bh_bounds(n_sp_grid: Sequence[int]) -> Dict[str, Any]:
    """Evaluate exact analytic 4D spin-2 flavor-singlet and BH species Compton curves."""
    curves: Dict[str, List[Dict[str, Any]]] = {"sm_ratio": [], "pure_scalar": []}
    for fam in ("sm_ratio", "pure_scalar"):
        for n_sp in n_sp_grid:
            ns, nf, nv = _species_tuple(n_sp, fam)
            n_t = ns + 3.0 * nf + 12.0 * nv
            n_1loop = ns + (8.0 / 3.0) * nf + (20.0 / 3.0) * nv
            row: Dict[str, Any] = {
                "N_sp": int(n_sp),
                "N_S": ns,
                "N_F": nf,
                "N_V": nv,
                "N_T": n_t,
                "N_eff_1loop": n_1loop,
            }
            if n_sp > 0:
                m_bh_compton = math.sqrt(math.pi / float(n_sp))
                m_dvali_std = 1.0 / math.sqrt(float(n_sp))
                m_a2_unit = math.sqrt(60.0 / n_t)
                m_uhp_ghost = math.sqrt(240.0 / n_t)
                row.update(
                    {
                        "bh_species_compton_M_MPl_std": m_bh_compton,
                        "bh_species_compton_GeV": m_bh_compton * M_PL_STD_GEV,
                        "dvali_naive_M_MPl_std": m_dvali_std,
                        "dvali_naive_GeV": m_dvali_std * M_PL_STD_GEV,
                        "spin2_singlet_unitarity_M_MPl_std": m_a2_unit,
                        "spin2_singlet_unitarity_GeV": m_a2_unit * M_PL_STD_GEV,
                        "spin2_singlet_uhp_ghost_M_MPl_std": m_uhp_ghost,
                        "spin2_singlet_uhp_ghost_GeV": m_uhp_ghost * M_PL_STD_GEV,
                    }
                )
            curves[fam].append(row)
    return curves


# ---------------------------------------------------------------------------
# 5. Unified Worker & Power-Law Scaling Fit
# ---------------------------------------------------------------------------


def _run_species_task(task: Dict[str, Any]) -> Dict[str, Any]:
    """Execute one independent Mission 2 species-cutoff bisection task cleanly."""
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    ups = cb.load_upstream_modules()
    c2, g4, sm1 = ups["c2"], ups["g4"], ups["sm1"]
    t0 = time.time()

    kind = str(task["kind"])
    n_sp = int(task["N_sp"])
    fam = str(task.get("matter_family", "sm_ratio"))
    ns, nf, nv = _species_tuple(n_sp, fam)
    bh_mode = str(task.get("bh_mode", "std_bh"))

    if kind == "a2":
        R = int(task["R"])
        eik_model = str(task.get("eik_model", "ir_rs_plus_uv"))
        full_uv_free = bool(task.get("full_uv_free", False))
        obj_kind = str(task.get("obj_kind", "g0_max"))
        refined = R >= 12
        basis = c2.build_smearing_basis(R=R, p_ir=0.01, p_max=0.85, npts_scale=2 if refined else 1)
        s_grid_max = 450.0 if refined else 320.0
        n_s_main = 110 if refined else 60
        n_s_tail = 20 if refined else 14
        j_disc_cap = 90 if refined else 60
        b_bins = 22 if refined else 16

        def _eval_gn(gn: float, cert_fk: bool = False) -> Tuple[bool, Dict[str, Any]]:
            sys_uv, _, vr1, _, geom = sm1.build_attack2_system(
                ups,
                basis,
                G_N=gn,
                r_min=0.84,
                b_min=2.0,
                j_eik_min=20,
                eik_model=eik_model,
                s_grid_max=s_grid_max,
                n_s_main=n_s_main,
                n_s_tail=n_s_tail,
                j_disc_cap=j_disc_cap,
                b_bins_per_s=b_bins,
                full_uv_free=full_uv_free,
            )
            e_min_ratio = math.sqrt(max(1.0, float(n_sp) / (4.0 * math.pi * gn))) if (bh_mode == "species_bh" and n_sp > 0) else 1.0
            bm = sm1.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=e_min_ratio)
            flo = sm_floor_vec_attack2(sys_uv, gn, ns, nf, nv, include_continuum=True)
            rho_lo = np.maximum(bm["rho_lo"], flo)
            if np.any(rho_lo > bm["rho_hi"] + 1e-12):
                n_viol = int(np.sum(rho_lo > bm["rho_hi"] + 1e-12))
                return False, {
                    "feasible": False,
                    "status": "InfeasibleBoxFloorExceedsCap",
                    "rel_dual_gap": 0.0,
                    "farkas": {
                        "certified_infeasible": True,
                        "method": "direct_box_floor_exceeds_ub",
                        "n_violated": n_viol,
                        "max_violation": float(np.max(rho_lo - bm["rho_hi"])),
                    },
                }
            r = sm1.solve_attack2_lp_general(
                ups,
                sys_uv,
                vr1,
                obj_kind=obj_kind,
                rho_lo=rho_lo,
                rho_hi=bm["rho_hi"],
                compute_farkas=cert_fk,
            )
            info = {
                "feasible": bool(r["feasible"]),
                "status": str(r.get("status", "")),
                "rel_dual_gap": float(r["rel_dual_gap"]) if r["feasible"] else None,
                "g0": float(r["g0_val"]) if r["feasible"] else None,
                "farkas": {k: v for k, v in r["farkas"].items() if k != "y_orig"} if (not r["feasible"] and r.get("farkas")) else None,
            }
            return bool(r["feasible"]), info

        lo_guess = float(task.get("lo_guess", 1e-4 if (eik_model == "uv_only" or full_uv_free) else 1.2e-3))
        b = sm1.bisect_monotone_threshold(
            lambda g: _eval_gn(g, False),
            x_lo=lo_guess,
            x_hi=1.2,
            feasible_at_low=True,
            log_mid=True,
            n_bisect=11,
            expand_hi_max=4.0,
            expand_lo_min=1e-6 if (eik_model == "uv_only" or full_uv_free) else 1.0e-3,
            certify_infeas_fn=lambda g: _eval_gn(g, True),
        )
        gf = b["x_feas"]
        gi = b["x_infeas"]
        m_std = math.sqrt(gf) if gf else None
        return {
            **task,
            "N_S": ns,
            "N_F": nf,
            "N_V": nv,
            "N_T": ns + 3.0 * nf + 12.0 * nv,
            "status": b["status"],
            "gn_max_feas": gf,
            "gn_min_infeas": gi,
            "M_over_MPl_std_max": m_std,
            "M_over_MPl_red_max": math.sqrt(8.0 * math.pi * gf) if gf else None,
            "M_GeV_max": (m_std * M_PL_STD_GEV) if m_std else None,
            "feas_info": b.get("feas_info"),
            "infeas_info": b.get("infeas_info"),
            "elapsed_sec": round(time.time() - t0, 2),
        }

    if kind == "a4":
        cfg_key = str(task.get("cfg_key", "lp48"))
        if cfg_key == "lp48":
            cfg = g4.SamplingConfig(Jmax=48, Na_low=16, Na_mid=6, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True)
        elif cfg_key == "socp32":
            cfg = g4.SamplingConfig(
                Jmax=32, Na_low=11, Na_mid=4, Nmu=140, Na_high=0, min_j0_m2=1.0,
                rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"),
                mode="coupled_socp", nonproj=True,
            )
        else:
            raise ValueError(f"Unknown cfg_key={cfg_key}")
        sys_obj = g4.build_4d_system(cfg)
        use_socp = cfg_key == "socp32"

        def _eval_k2(kv: float, cert_fk: bool = False) -> Tuple[bool, Dict[str, Any]]:
            # S_BH = k2 * s_BH / 2 >= N_sp => E_min / M_new = sqrt(max(1, 2 * N_sp / k2))
            e_ratio = math.sqrt(max(1.0, 2.0 * float(n_sp) / max(kv, 1e-30))) if (bh_mode == "species_bh" and n_sp > 0) else 1.0
            if use_socp:
                r = solve_attack4_socp_sm(ups, sys_obj, kv, ns, nf, nv, objective="g4_max", beta=0.84, c_BH=0.5)
            else:
                r = solve_attack4_lp_sm(
                    ups, sys_obj, kv, ns, nf, nv, objective="g4_max",
                    beta=0.84, c_BH=0.5, e_min_mode="m_new", e_min_val=e_ratio,
                    compute_farkas=cert_fk,
                )
            info = {
                "feasible": bool(r["feasible"]),
                "status": str(r.get("status", "")),
                "rel_dual_gap": float(r["rel_dual_gap"]) if r["feasible"] else None,
                "g4": float(r["eft"]["g4"]) if r["feasible"] else None,
                "farkas": r.get("farkas"),
            }
            return bool(r["feasible"]), info

        b = sm1.bisect_monotone_threshold(
            lambda kv: _eval_k2(kv, False),
            x_lo=0.01,
            x_hi=9.0,
            feasible_at_low=True,
            log_mid=True,
            n_bisect=12,
            expand_hi_max=16.0,
            expand_lo_min=1e-5,
            certify_infeas_fn=lambda kv: _eval_k2(kv, True),
        )
        kf = b["x_feas"]
        ki = b["x_infeas"]
        gn_f = (kf / (8.0 * math.pi)) if kf else None
        m_std = math.sqrt(gn_f) if gn_f else None
        return {
            **task,
            "N_S": ns,
            "N_F": nf,
            "N_V": nv,
            "N_T": ns + 3.0 * nf + 12.0 * nv,
            "status": b["status"],
            "k2_max_feas": kf,
            "k2_min_infeas": ki,
            "gn_max_feas": gn_f,
            "M_over_MPl_std_max": m_std,
            "M_over_MPl_red_max": math.sqrt(kf) if kf else None,
            "M_GeV_max": (m_std * M_PL_STD_GEV) if m_std else None,
            "feas_info": b.get("feas_info"),
            "infeas_info": b.get("infeas_info"),
            "elapsed_sec": round(time.time() - t0, 2),
        }

    raise ValueError(f"Unknown task kind={kind}")


def fit_species_scaling(rows: List[Dict[str, Any]], key: str = "M_over_MPl_std_max") -> Dict[str, Any]:
    """Fit M_max/M_Pl = A * N_sp^{-p} on N_sp >= 1 points."""
    pts = [
        (float(r["N_sp"]), float(r[key]))
        for r in rows
        if r.get("N_sp", 0) >= 1 and r.get(key) is not None and r[key] > 0.0
    ]
    pts.sort(key=lambda t: t[0])
    if len(pts) < 3:
        return {"n_pts": len(pts), "p_exponent": None, "r2": None}
    xs = np.log([p[0] for p in pts])
    ys = np.log([p[1] for p in pts])
    slope, intercept = np.polyfit(xs, ys, 1)
    y_hat = slope * xs + intercept
    ss_res = float(np.sum((ys - y_hat) ** 2))
    ss_tot = float(np.sum((ys - np.mean(ys)) ** 2))
    r2 = 1.0 - ss_res / max(ss_tot, 1e-30)
    # Also fit on large-N tail (N_sp >= 50)
    pts_tail = [(n, v) for n, v in pts if n >= 50]
    p_tail = None
    if len(pts_tail) >= 3:
        xt = np.log([p[0] for p in pts_tail])
        yt = np.log([p[1] for p in pts_tail])
        sl_t, _ = np.polyfit(xt, yt, 1)
        p_tail = float(-sl_t)
    return {
        "n_pts": len(pts),
        "p_exponent": float(-slope),
        "p_tail_Nge50": p_tail,
        "prefactor": float(math.exp(intercept)),
        "r2": float(r2),
    }


# ---------------------------------------------------------------------------
# 6. Mandatory Positive Controls First + Local Smoke + Modal Execution
# ---------------------------------------------------------------------------


def run_positive_controls() -> Dict[str, Any]:
    """Verify exact positive controls BEFORE running species sweeps."""
    ups = cb.load_upstream_modules()
    c2 = ups["c2"]
    ctab = get_c_table()
    for key, tol in [("sc", 1e-8), ("weyl", 1e-5), ("vec", 1e-3)]:
        assert abs(ctab["parseval"][key]["rel_err"]) < tol, ctab["parseval"]

    n_sp_unbroken = 4 + 2 * 45 + 2 * 12
    n_sp_broken = 1 + 2 * 45 + 2 * 9 + 3 * 3
    n_t_unbroken = 4 + 3 * 45 + 12 * 12
    n_t_broken = 1 + 3 * 45 + 9 * 12 + 3 * (12 + 1)
    assert n_sp_unbroken == 118 and n_sp_broken == 118
    assert n_t_unbroken == 283 and n_t_broken == 283

    r_a2_r8 = _run_species_task({"kind": "a2", "R": 8, "N_sp": 0, "matter_family": "sm_ratio", "eik_model": "ir_rs_plus_uv", "bh_mode": "std_bh"})
    r_a4_lp = _run_species_task({"kind": "a4", "cfg_key": "lp48", "N_sp": 0, "matter_family": "sm_ratio", "bh_mode": "std_bh"})
    assert abs(r_a2_r8["M_over_MPl_std_max"] - 0.9806) < 0.01, r_a2_r8
    assert abs(r_a4_lp["M_over_MPl_red_max"] - 2.6443) < 0.01, r_a4_lp
    assert r_a2_r8["feas_info"]["rel_dual_gap"] < 1e-8
    assert r_a4_lp["feas_info"]["rel_dual_gap"] < 1e-8
    assert r_a4_lp["infeas_info"]["farkas"]["certified_infeasible"]

    # 4. Sub-cutoff (0 < s < 1) SM 2->2 loop shift magnitude check at SM G_N=0.008
    basis8 = c2.build_smearing_basis(R=8, p_ir=0.01, p_max=0.85)
    sub_sm = compute_subcutoff_sm_rhs_shift(basis8, G_N=0.008, n_s=4.0, n_f=45.0, n_v=12.0)

    print(
        f"[Mission 2 Controls PASS] Parseval(1:3:12) max_err={max(abs(ctab['parseval'][k]['rel_err']) for k in ('sc','weyl','vec')):.2e} | "
        f"N=0 A2_R8={r_a2_r8['M_over_MPl_std_max']:.4f} M_std, A4_LP48={r_a4_lp['M_over_MPl_red_max']:.4f} M_red | "
        f"subcutoff SM shift={sub_sm['rel_norm_vs_pole']:.2e}",
        flush=True,
    )
    return {
        "parseval": ctab["parseval"],
        "sm_unbroken_vs_broken_invariance": {
            "N_sp_unbroken": n_sp_unbroken,
            "N_sp_broken": n_sp_broken,
            "N_T_unbroken": n_t_unbroken,
            "N_T_broken": n_t_broken,
            "N_eff_1loop_unbroken": 4 + (8.0 / 3.0) * 45 + (20.0 / 3.0) * 12,
        },
        "pure_gr_a2_r8": r_a2_r8,
        "pure_gr_a4_lp48": r_a4_lp,
        "subcutoff_sm_shift_G008": {
            "G_N": 0.008,
            "rel_norm_vs_pole": sub_sm["rel_norm_vs_pole"],
        },
    }


def _build_task_manifest(mode: str) -> List[Dict[str, Any]]:
    tasks: List[Dict[str, Any]] = []
    if mode == "local_smoke":
        for n_sp in (0, 1, 118, 1000):
            tasks.append({"kind": "a2", "R": 8, "N_sp": n_sp, "matter_family": "sm_ratio", "eik_model": "uv_only", "bh_mode": "std_bh"})
            tasks.append({"kind": "a4", "cfg_key": "lp48", "N_sp": n_sp, "matter_family": "sm_ratio", "bh_mode": "std_bh"})
        return tasks

    if mode != "full":
        raise ValueError(f"Unknown mode={mode}")

    for R in (8, 10, 12):
        for n_sp in N_SP_GRID:
            tasks.append({"kind": "a2", "R": R, "N_sp": n_sp, "matter_family": "sm_ratio", "eik_model": "uv_only", "bh_mode": "std_bh"})
    for n_sp in N_SP_GRID:
        tasks.append({"kind": "a2", "R": 8, "N_sp": n_sp, "matter_family": "sm_ratio", "eik_model": "uv_only", "bh_mode": "species_bh"})
        if n_sp > 0:
            tasks.append({"kind": "a2", "R": 8, "N_sp": n_sp, "matter_family": "pure_scalar", "eik_model": "uv_only", "bh_mode": "std_bh"})
    for n_sp in (0, 1, 10, 50, 118, 300, 1000):
        tasks.append({"kind": "a2", "R": 8, "N_sp": n_sp, "matter_family": "sm_ratio", "eik_model": "ir_rs_plus_uv", "bh_mode": "std_bh"})
        tasks.append({"kind": "a2", "R": 8, "N_sp": n_sp, "matter_family": "sm_ratio", "eik_model": "ir_rs_plus_uv", "bh_mode": "species_bh"})
    for R in (10, 12):
        for n_sp in N_SP_GRID:
            tasks.append({"kind": "a2", "R": R, "N_sp": n_sp, "matter_family": "sm_ratio", "eik_model": "ir_rs_plus_uv", "bh_mode": "std_bh", "full_uv_free": True, "obj_kind": "feasibility"})
            if R == 12:
                tasks.append({"kind": "a2", "R": R, "N_sp": n_sp, "matter_family": "sm_ratio", "eik_model": "ir_rs_plus_uv", "bh_mode": "species_bh", "full_uv_free": True, "obj_kind": "feasibility"})
    # 4) Attack 4 LP48 across full N_sp_grid (SM-ratio std_bh, species_bh, pure_scalar) & SOCP32
    for n_sp in N_SP_GRID:
        tasks.append({"kind": "a4", "cfg_key": "lp48", "N_sp": n_sp, "matter_family": "sm_ratio", "bh_mode": "std_bh"})
        tasks.append({"kind": "a4", "cfg_key": "lp48", "N_sp": n_sp, "matter_family": "sm_ratio", "bh_mode": "species_bh"})
        if n_sp > 0:
            tasks.append({"kind": "a4", "cfg_key": "lp48", "N_sp": n_sp, "matter_family": "pure_scalar", "bh_mode": "std_bh"})
    for n_sp in (0, 1, 10, 118, 1000, 3000):
        tasks.append({"kind": "a4", "cfg_key": "socp32", "N_sp": n_sp, "matter_family": "sm_ratio", "bh_mode": "std_bh"})
    return tasks


def _finalize_and_save(controls: Dict[str, Any], results: List[Dict[str, Any]], errors: List[Dict[str, Any]], mode: str, elapsed: float) -> Dict[str, Any]:
    """Assemble power-law scaling fits, SM GeV comparisons, and write mission2 JSON."""
    singlet_bh = eval_spin2_singlet_and_bh_bounds(N_SP_GRID)

    def _flt(kind: str, **cond: Any) -> List[Dict[str, Any]]:
        out = [
            r for r in results
            if r["kind"] == kind and all(r.get(k) == v for k, v in cond.items())
        ]
        out.sort(key=lambda d: int(d["N_sp"]))
        return out

    series = {
        "a2_R8_uv_sm_stdBH": _flt("a2", R=8, matter_family="sm_ratio", eik_model="uv_only", bh_mode="std_bh"),
        "a2_R10_uv_sm_stdBH": _flt("a2", R=10, matter_family="sm_ratio", eik_model="uv_only", bh_mode="std_bh"),
        "a2_R12_uv_sm_stdBH": _flt("a2", R=12, matter_family="sm_ratio", eik_model="uv_only", bh_mode="std_bh"),
        "a2_R8_uv_sm_speciesBH": _flt("a2", R=8, matter_family="sm_ratio", eik_model="uv_only", bh_mode="species_bh"),
        "a2_R8_uv_scalar_stdBH": _flt("a2", R=8, matter_family="pure_scalar", eik_model="uv_only", bh_mode="std_bh"),
        "a2_R8_irrs_sm_stdBH": _flt("a2", R=8, matter_family="sm_ratio", eik_model="ir_rs_plus_uv", bh_mode="std_bh"),
        "a2_R10_irrs_sm_stdBH": _flt("a2", R=10, matter_family="sm_ratio", eik_model="ir_rs_plus_uv", bh_mode="std_bh"),
        "a2_R12_irrs_sm_stdBH": _flt("a2", R=12, matter_family="sm_ratio", eik_model="ir_rs_plus_uv", bh_mode="std_bh"),
        "a2_R12_irrs_sm_speciesBH": _flt("a2", R=12, matter_family="sm_ratio", eik_model="ir_rs_plus_uv", bh_mode="species_bh"),
        "a4_lp48_sm_stdBH": _flt("a4", cfg_key="lp48", matter_family="sm_ratio", bh_mode="std_bh"),
        "a4_lp48_sm_speciesBH": _flt("a4", cfg_key="lp48", matter_family="sm_ratio", bh_mode="species_bh"),
        "a4_lp48_scalar_stdBH": _flt("a4", cfg_key="lp48", matter_family="pure_scalar", bh_mode="std_bh"),
        "a4_socp32_sm_stdBH": _flt("a4", cfg_key="socp32", matter_family="sm_ratio", bh_mode="std_bh"),
    }
    fits = {k: fit_species_scaling(v) for k, v in series.items() if len(v) >= 3}
    fits["bh_species_compton"] = fit_species_scaling(singlet_bh["sm_ratio"], key="bh_species_compton_M_MPl_std")
    fits["spin2_singlet_unitarity"] = fit_species_scaling(singlet_bh["sm_ratio"], key="spin2_singlet_unitarity_M_MPl_std")

    # Max dual gap and SM (N_sp=118) headline comparison vs M_GUT and M_Pl_red
    max_gap = 0.0
    n_farkas_ok = 0
    for r in [controls["pure_gr_a2_r8"], controls["pure_gr_a4_lp48"]] + results:
        fi = r.get("feas_info") or {}
        if fi.get("rel_dual_gap") is not None:
            max_gap = max(max_gap, float(fi["rel_dual_gap"]))
        ii = r.get("infeas_info") or {}
        if ii.get("farkas") and ii["farkas"].get("certified_infeasible"):
            n_farkas_ok += 1

    sm_summary: Dict[str, Any] = {}
    for sname, srows in series.items():
        r118 = next((x for x in srows if x["N_sp"] == 118), None)
        if r118 and r118.get("M_over_MPl_std_max"):
            m_std = float(r118["M_over_MPl_std_max"])
            m_gev = float(r118["M_GeV_max"])
            sm_summary[sname] = {
                "M_over_MPl_std": m_std,
                "M_over_MPl_red": float(r118["M_over_MPl_red_max"]),
                "M_GeV": m_gev,
                "ratio_to_M_GUT": m_gev / M_GUT_GEV,
                "ratio_to_M_Pl_red": m_gev / M_PL_RED_GEV,
            }
    sm_singlet = next(x for x in singlet_bh["sm_ratio"] if x["N_sp"] == 118)
    sm_summary["bh_species_compton"] = {
        "M_over_MPl_std": sm_singlet["bh_species_compton_M_MPl_std"],
        "M_GeV": sm_singlet["bh_species_compton_GeV"],
        "ratio_to_M_GUT": sm_singlet["bh_species_compton_GeV"] / M_GUT_GEV,
        "ratio_to_M_Pl_red": sm_singlet["bh_species_compton_GeV"] / M_PL_RED_GEV,
    }
    sm_summary["spin2_singlet_unitarity"] = {
        "M_over_MPl_std": sm_singlet["spin2_singlet_unitarity_M_MPl_std"],
        "M_GeV": sm_singlet["spin2_singlet_unitarity_GeV"],
        "ratio_to_M_GUT": sm_singlet["spin2_singlet_unitarity_GeV"] / M_GUT_GEV,
        "ratio_to_M_Pl_red": sm_singlet["spin2_singlet_unitarity_GeV"] / M_PL_RED_GEV,
    }

    payload = {
        "mission": "Bridge B Mission 2: Certified 4D Species Scale Bound Under Standard Model Content",
        "mode": mode,
        "reference_scales_GeV": {
            "M_Pl_std": M_PL_STD_GEV,
            "M_Pl_red": M_PL_RED_GEV,
            "M_GUT": M_GUT_GEV,
        },
        "positive_controls": controls,
        "series": series,
        "spin2_singlet_and_bh_curves": singlet_bh,
        "scaling_fits": fits,
        "sm_n118_cutoff_summary": sm_summary,
        "max_rel_dual_gap": float(max_gap),
        "n_farkas_certified_thresholds": int(n_farkas_ok),
        "n_tasks_ok": len(results),
        "n_errors": len(errors),
        "errors": errors,
        "elapsed_sec": round(elapsed, 2),
    }
    out_fname = "mission2_species_scale_smoke.json" if mode == "local_smoke" else "mission2_species_scale.json"
    out_path = cb.OUT_DIR / out_fname
    cb.save_json_strict(out_path, payload)
    cb.append_decision(
        phase="mission2_species_scale",
        decision=f"Completed {mode} species-scale sweep ({len(results)} tasks, R=8/10/12 + LP48/SOCP32 + Singlet [hh,S])",
        why="Test Dvali N_sp^{-1/2} species bound vs 4h 1-loop inelastic exponent p and extract certified SM+GR cutoff",
        evidence=f"max_rel_dual_gap={max_gap:.2e}; n_farkas={n_farkas_ok}; fits={ {k: round(v['p_exponent'],3) for k,v in fits.items() if v.get('p_exponent')} }",
        result=f"Saved {out_path.name} cleanly (errors={len(errors)})",
    )
    return payload


# ---------------------------------------------------------------------------
# 7. Modal App Definition (Strictly CPU Workers, timeout <= 1200s)
# ---------------------------------------------------------------------------

if modal is not None:
    app = modal.App("bridgeB-sm-species-scale")
    image = (
        modal.Image.debian_slim(python_version="3.12")
        .pip_install("numpy>=1.26", "scipy>=1.11", "clarabel>=0.11.0", "highspy>=1.7", "mpmath>=1.3", "sympy>=1.12")
        .add_local_dir(str(THIS_DIR), remote_path="/repo/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap", copy=False)
        .add_local_dir(str(cb.SPRINT2_DIR), remote_path="/repo/exploratory/nonstring_4d_graviton/sprint2_as_bh_entropy", copy=False)
        .add_local_dir(str(cb.MOONSHOT1_DIR), remote_path="/repo/exploratory/nonstring_4d_graviton/moonshot1_minimal_greyzone", copy=False)
        .add_local_dir(str(cb.EXPLORATORY_DIR / "nonstring_4d_graviton/attack4_nonprojective_sampling"), remote_path="/repo/exploratory/nonstring_4d_graviton/attack4_nonprojective_sampling", copy=False)
        .add_local_dir(str(cb.MOONSHOT2_DIR), remote_path="/repo/exploratory/nonstring_4d_graviton/moonshot2_regime2_finitewidth", copy=False)
        .add_local_dir(str(cb.EXPLORATORY_DIR / "nonstring_4d_graviton/sprint2_nonklt_5pt"), remote_path="/repo/exploratory/nonstring_4d_graviton/sprint2_nonklt_5pt", copy=False)
    )

    @app.function(image=image, cpu=4.0, memory=8192, timeout=1200, max_containers=20)
    def run_species_worker_modal(task: Dict[str, Any]) -> str:
        res = _run_species_task(task)
        return json.dumps(res)

    @app.local_entrypoint()
    def modal_main(mode: str = "full") -> None:
        t0 = time.time()
        controls = run_positive_controls()
        tasks = _build_task_manifest(mode)
        print(f"=== Dispatching {len(tasks)} Mission 2 CPU tasks to Modal (max_containers=20, mode={mode}) ===", flush=True)
        results: List[Dict[str, Any]] = []
        errors: List[Dict[str, Any]] = []
        for task, raw in zip(tasks, run_species_worker_modal.map(tasks, return_exceptions=True)):
            if isinstance(raw, Exception):
                errors.append({"task": task, "error": repr(raw)})
                print(f"  [WARN] task failed: {task} -> {raw!r}", flush=True)
            else:
                row = json.loads(raw)
                results.append(row)
                print(
                    f"  done {row['kind']:2s} R={row.get('R', row.get('cfg_key'))} "
                    f"N={row['N_sp']:4d} ({row['matter_family']}, {row['bh_mode']}): "
                    f"M/MPl_std={row.get('M_over_MPl_std_max')} dt={row['elapsed_sec']}s",
                    flush=True,
                )
        payload = _finalize_and_save(controls, results, errors, mode=mode, elapsed=time.time() - t0)
        print(f"=== Modal Mission 2 DONE: {payload['n_tasks_ok']} total ok, max_gap={payload['max_rel_dual_gap']:.2e} ===", flush=True)


def run_local(mode: str = "local_smoke") -> Dict[str, Any]:
    """Run Mission 2 locally (default: fast smoke test verifying controls & solver end-to-end)."""
    t0 = time.time()
    controls = run_positive_controls()
    tasks = _build_task_manifest(mode)
    results = []
    errors = []
    for task in tasks:
        row = _run_species_task(task)
        results.append(row)
        print(
            f"  local {row['kind']:2s} R={row.get('R', row.get('cfg_key'))} "
            f"N={row['N_sp']:4d}: M/MPl_std={row['M_over_MPl_std_max']:.5f} dt={row['elapsed_sec']}s",
            flush=True,
        )
    return _finalize_and_save(controls, results, errors, mode=mode, elapsed=time.time() - t0)


if __name__ == "__main__":
    mode_arg = sys.argv[1] if len(sys.argv) > 1 else "local_smoke"
    run_local(mode_arg)
