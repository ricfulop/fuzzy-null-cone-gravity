#!/usr/bin/env python3
"""Attack 1 solver: 4D non-SUSY islands, primal spectra, continuous EFM zeros, & classifier.

Solves exact zero-truncation 4D graviton bootstrap systems (Type I / SUSY baseline,
non-SUSY MHV, and fully coupled 3-helicity 2x2 PSD system) across p_max in {0.85, 0.995},
R in {8, 10, 12}, and three corners:
  (i)   std     : standard non-SUSY spectrum (max g_0, max a_3^2, max f_0, 2D islands)
  (ii)  pg_gap4 : heavy scalar gap m_{J=0}^2 >= 4
  (iii) no_j0   : scalar-decoupled J >= 2

Extracts BOTH primal spectral weights (including 2x2 PSD rank/mixing angles) AND
continuous 60-digit mpmath dual functional zeros (efm_zeros_mp), performs mesh refinement
and AKR Sec. 4.5 spurious-state exclusion carving, and runs a quantitative Regge/threshold
classifier saved incrementally to ART_DIR/attack1_islands_and_spectra.json.
"""

from __future__ import annotations

import json
import math
import multiprocessing
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cvxpy as cp
import mpmath as mp
import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parent))
import exact_sum_rules_4d as esr
from exact_sum_rules_4d import (
    ART_DIR,
    MODE_COUPLED,
    MODE_MHV,
    MODE_SUSY,
    _jacobi_table_mp,
    _pt44_ratio_mp,
    append_decision,
    build_context,
    build_heterotic_uv_mp,
    build_virasoro_shapiro_uv_mp,
    equilibrate_system,
)

OUT_JSON = ART_DIR / "attack1_islands_and_spectra.json"


# ---------------------------------------------------------------------------
# Constraint Subset / Exclusion Masks
# ---------------------------------------------------------------------------


def build_corner_masks(
    ctx: Dict[str, Any], corner: str, exclusion: Optional[str] = None
) -> Tuple[np.ndarray, np.ndarray]:
    """Return boolean (sc_mask, psd_mask) for corner ('std', 'pg_gap4', 'no_j0') + optional exclusion."""
    sc_metas = ctx["sc_metas"]
    psd_metas = ctx["psd_metas"]
    sc_mask = np.ones(len(sc_metas), dtype=bool)
    psd_mask = np.ones(len(psd_metas), dtype=bool)

    def _keep_corner(m: Tuple[Any, ...]) -> bool:
        if corner == "pg_gap4":
            if m[0] in ("h0+", "h0-") and int(m[2]) == 0 and float(m[1]) < 4.0 - 1e-9:
                return False
        elif corner == "no_j0":
            if m[0] in ("h0+", "h0-") and int(m[2]) == 0:
                return False
        return True

    def _keep_exclusion(m: Tuple[Any, ...]) -> bool:
        if exclusion is None:
            return True
        kind = m[0]
        is_disc = kind in ("h0+", "h0-", "h4+", "h4-", "2x2")
        is_r2 = kind.startswith("r2_")
        is_b = kind.startswith("b_")
        if exclusion == "excl_thresh_j0":
            return not (kind in ("h0+", "h0-") and int(m[2]) == 0 and float(m[1]) < 1.5 - 1e-9)
        if exclusion == "excl_thresh_j2_j4":
            return not (is_disc and int(m[2]) in (2, 4) and float(m[1]) < 1.5 - 1e-9)
        if exclusion == "excl_thresh_all":
            return not (is_disc and float(m[1]) < 1.25 - 1e-9)
        if exclusion == "excl_highJ_lowM":
            if is_disc:
                return int(m[2]) <= 2.0 * float(m[1]) + 2.0 + 1e-9
            if is_r2:
                j_eff = 0.5 * float(m[2]) * math.sqrt(float(m[1]))
                return j_eff <= 2.0 * float(m[1]) + 2.0
            return True
        if exclusion == "excl_above_vs":
            if is_disc:
                return int(m[2]) <= float(m[1]) + 2.0 + 1e-9
            if is_r2:
                j_eff = 0.5 * float(m[2]) * math.sqrt(float(m[1]))
                return j_eff <= float(m[1]) + 2.0
            return True
        if exclusion == "excl_interm":
            return not (is_disc and 1.5 <= float(m[1]) <= 100.0)
        if exclusion == "excl_large_b":
            if is_b and float(m[1]) > 40.0 + 1e-9:
                return False
            if is_r2 and float(m[2]) > 40.0 + 1e-9:
                return False
            return True
        raise ValueError(f"Unknown exclusion={exclusion}")

    for i, m in enumerate(sc_metas):
        sc_mask[i] = _keep_corner(m) and _keep_exclusion(m)
    for i, m in enumerate(psd_metas):
        psd_mask[i] = _keep_corner(m) and _keep_exclusion(m)
    return sc_mask, psd_mask


def eval_active_min_eig(
    ctx: Dict[str, Any],
    c_raw: np.ndarray,
    M_sc_act: np.ndarray,
    sc_norms_act: np.ndarray,
    M_0p_act: np.ndarray,
    M_4p_act: np.ndarray,
    M_04_act: np.ndarray,
    psd_norms_act: np.ndarray,
) -> Dict[str, Any]:
    """Compute exact minimum normalized eigenvalue across ONLY the active masked constraints."""
    sc_v = (M_sc_act @ c_raw) / sc_norms_act if len(M_sc_act) else np.zeros(0)
    min_sc = float(np.min(sc_v)) if len(sc_v) else 0.0
    if len(M_0p_act):
        A = M_0p_act @ c_raw
        B = M_4p_act @ c_raw
        C2 = M_04_act @ c_raw
        psd_v = 0.5 * (A + B - np.sqrt((A - B) ** 2 + C2 * C2)) / psd_norms_act
        min_psd = float(np.min(psd_v))
    else:
        min_psd = float("inf")
    return {
        "min_sc_f64": min_sc,
        "min_psd_f64": min_psd,
        "min_eig_f64": min(min_sc, min_psd),
    }


def _precontract_curve_weights_mp(
    ctx: Dict[str, Any], c_np: np.ndarray, dps_w: int
) -> Dict[str, Any]:
    """Precontract c @ Phi_k * meas ONCE at dps_w so evaluating M(m2,J)@c takes O(nq) instead of O(nq*nr)."""
    mp.mp.dps = dps_w
    nq, nr, sl = ctx["nq"], ctx["nr"], ctx["sl"]
    c_mp = [mp.mpf(repr(float(x))) for x in c_np]
    meas = ctx["meas_mp"]
    Ws: Dict[int, List[Any]] = {}
    for k_idx, k_key in ((1, "c1"), (2, "c2"), (3, "c3"), (4, "c4"), (5, "c5"), (6, "c6")):
        if k_key not in sl:
            Ws[k_idx] = [mp.mpf(0)] * nq
            continue
        s0 = sl[k_key].start
        phi_k = ctx["Phi_p9_mp"] if k_idx == 2 else (ctx["Phi_p5_mp"] if k_idx == 3 else ctx["Phi_base_mp"])
        Ws[k_idx] = [
            +meas[i] * sum(c_mp[s0 + r] * phi_k[r][i] for r in range(nr))
            for i in range(nq)
        ]
    return {
        "dps": dps_w,
        "c_mp": c_mp,
        "Ws": Ws,
        "p2": ctx["p2_mp"],
        "p4": ctx["p4_mp"],
        "cf3": c_mp[sl["cf3"]],
        "cf4": c_mp[sl["cf4"]] if "cf4" in sl else mp.mpf(0),
        "db3": c_mp[sl["db3"]] if "db3" in sl else mp.mpf(0),
    }


def _eval_channel_dot_pure(
    mode: str,
    dps: int,
    nq: int,
    p2: List[Any],
    p4: List[Any],
    Ws: Dict[int, List[Any]],
    cf3_c: Any,
    cf4_c: Any,
    db3_c: Any,
    ch: str,
    m2: Any,
    J: int,
    p00_tbl: Optional[List[List[Any]]] = None,
    p08_tbl: Optional[List[List[Any]]] = None,
    p80_tbl: Optional[List[List[Any]]] = None,
    p44_tbl: Optional[List[List[Any]]] = None,
    dmp: Optional[List[Any]] = None,
    dpp: Optional[List[Any]] = None,
) -> Tuple[Any, Optional[float]]:
    """Pure mpmath inner dot evaluation using precontracted W_k (safe for spawn workers)."""
    mp.mp.dps = dps
    one, two = mp.mpf(1), mp.mpf(2)
    W1, W2, W3, W4, W5, W6 = Ws[1], Ws[2], Ws[3], Ws[4], Ws[5], Ws[6]

    m2sq = m2 * m2
    m2cu = m2sq * m2
    kf = one / m2sq
    if dmp is None:
        dmp = [m2 - p2[i] for i in range(nq)]
    if dpp is None:
        dpp = [m2 + p2[i] for i in range(nq)]
    z = None if (p00_tbl is not None or p08_tbl is not None) else [one - two * p2[i] / m2 for i in range(nq)]

    def _h0_dot(sgn_f0: Any) -> Any:
        pj = (p00_tbl if p00_tbl is not None else _jacobi_table_mp(J, 0, 0, z))[J]
        jj1 = mp.mpf(J * (J + 1))
        s = kf * (cf3_c + sgn_f0 * cf4_c) - jj1 / m2cu * db3_c
        for i in range(nq):
            d_m = dmp[i]
            d_p = dpp[i]
            p2i = p2[i]
            s += (
                W1[i] * pj[i] * (two * m2 - p2i) / (two * m2)
                - W2[i] * jj1 / (m2cu * d_p)
                - W5[i] * pj[i] / m2
                + W6[i] * (pj[i] / (m2 * d_m) - p2i / (m2sq * d_m))
            )
            if mode == MODE_COUPLED:
                s += sgn_f0 * W4[i] * (
                    m2 * (two * m2 - p2i) / (d_m * d_m) * pj[i]
                    + p4[i]
                    * (two * jj1 * p2i * d_m - (4 * m2sq + m2 * p2i - 3 * p4[i]))
                    / (m2 * (d_m * d_m) * d_p)
                )
        return s

    def _h4_dot() -> Any:
        p08 = (p08_tbl if p08_tbl is not None else _jacobi_table_mp(J - 4, 0, 8, z))[J - 4]
        p80 = (p80_tbl if p80_tbl is not None else _jacobi_table_mp(J - 4, 8, 0, z))[J - 4]
        sgnJ = one if (J % 2 == 0) else -one
        jj_m21 = mp.mpf(J * (J + 1) - 21)
        s = kf * cf3_c + mp.mpf(1 - (J - 4) * (J + 5)) / m2cu * db3_c
        for i in range(nq):
            d_m = dmp[i]
            d_p = dpp[i]
            p2i = p2[i]
            s += (
                W1[i] * p08[i] * (two * m2 - p2i) / (two * m2)
                + W2[i] * ((two * m2 - p2i) * sgnJ * p80[i] + jj_m21 * d_m - m2) / (m2cu * d_m * d_m)
                + W5[i] * p08[i] / m2
                + W6[i] * (p08[i] * kf + p2i / (m2sq * d_p))
            )
        return s

    if ch == "h0+":
        return _h0_dot(one), None
    if ch == "h0-":
        return _h0_dot(-one), None
    if ch in ("h4+", "h4-"):
        return _h4_dot(), None
    A = _h0_dot(one)
    B = _h4_dot()
    p44 = (p44_tbl if p44_tbl is not None else _jacobi_table_mp(J - 4, 4, 4, z))[J - 4]
    fac = _pt44_ratio_mp(J)
    C2 = fac * sum(W3[i] * p44[i] * (two * m2 - p2[i]) for i in range(nq)) / m2cu
    lam_dot = (A + B - mp.sqrt((A - B) ** 2 + C2 * C2)) / two
    th_deg = 0.5 * math.degrees(math.atan2(float(-C2), float(-(A - B))))
    return lam_dot, float(th_deg)


def _eval_channel_dot_from_W(
    ctx: Dict[str, Any],
    pre: Dict[str, Any],
    ch: str,
    m2: Any,
    J: int,
    p00_tbl: Optional[List[List[Any]]] = None,
    p08_tbl: Optional[List[List[Any]]] = None,
    p80_tbl: Optional[List[List[Any]]] = None,
    p44_tbl: Optional[List[List[Any]]] = None,
    dmp: Optional[List[Any]] = None,
    dpp: Optional[List[Any]] = None,
) -> Any:
    """Evaluate exact unnormalized M(m2,J) @ c (or min eig of 2x2) using precontracted W_k."""
    return _eval_channel_dot_pure(
        ctx["mode"],
        pre["dps"],
        ctx["nq"],
        pre["p2"],
        pre["p4"],
        pre["Ws"],
        pre["cf3"],
        pre["cf4"],
        pre["db3"],
        ch,
        m2,
        J,
        p00_tbl=p00_tbl,
        p08_tbl=p08_tbl,
        p80_tbl=p80_tbl,
        p44_tbl=p44_tbl,
        dmp=dmp,
        dpp=dpp,
    )


def _refine_min_chunk_mp(payload: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Spawn-safe mpmath candidate refinement worker: optional 35-digit parabola + exact dps=60 check."""
    mode = str(payload["mode"])
    dps = int(payload["dps"])
    nq = int(payload["nq"])
    jobs = payload["jobs"]

    mp.mp.dps = 35
    p2_35 = [mp.mpf(s) for s in payload["p2_35"]]
    p4_35 = [mp.mpf(s) for s in payload["p4_35"]]
    W35 = {int(k): [mp.mpf(s) for s in lst] for k, lst in payload["W35"].items()}
    cf3_35, cf4_35, db3_35 = (mp.mpf(s) for s in payload["sc35"])

    mp.mp.dps = dps
    p2_60 = [mp.mpf(s) for s in payload["p2_60"]]
    p4_60 = [mp.mpf(s) for s in payload["p4_60"]]
    W60 = {int(k): [mp.mpf(s) for s in lst] for k, lst in payload["W60"].items()}
    cf3_60, cf4_60, db3_60 = (mp.mpf(s) for s in payload["sc60"])

    out: List[Dict[str, Any]] = []
    for ch, J, xm_f, is_thresh, do_parabola in jobs:
        if do_parabola and (not is_thresh) and (xm_f > 1.0 + 1e-6) and (J <= 20):
            h = min(1e-6 * max(1.0, xm_f), 0.25 * (xm_f - 1.0))
            mp.mp.dps = 35
            xM = mp.mpf(repr(xm_f))
            xL = xM - mp.mpf(repr(h))
            xR = xM + mp.mpf(repr(h))
            fL, _ = _eval_channel_dot_pure(mode, 35, nq, p2_35, p4_35, W35, cf3_35, cf4_35, db3_35, ch, xL, J)
            fM, _ = _eval_channel_dot_pure(mode, 35, nq, p2_35, p4_35, W35, cf3_35, cf4_35, db3_35, ch, xM, J)
            fR, _ = _eval_channel_dot_pure(mode, 35, nq, p2_35, p4_35, W35, cf3_35, cf4_35, db3_35, ch, xR, J)
            d1 = xM - xL
            d2 = xM - xR
            num = (d1 * d1) * (fM - fR) - (d2 * d2) * (fM - fL)
            den = d1 * (fM - fR) - d2 * (fM - fL)
            xm_mp = (xM - num / (2 * den)) if den > 0 else xM
            if not (xL <= xm_mp <= xR):
                xm_mp = xM
            mp.mp.dps = dps
            xm_mp = +xm_mp
        else:
            mp.mp.dps = dps
            xm_mp = mp.mpf(repr(xm_f))

        dot_60, th = _eval_channel_dot_pure(mode, dps, nq, p2_60, p4_60, W60, cf3_60, cf4_60, db3_60, ch, xm_mp, J)
        m2_out = float(xm_mp)
        out.append({
            "channel": ch,
            "J": J,
            "m2": m2_out,
            "dot_60": float(dot_60),
            "is_threshold": bool(is_thresh or abs(m2_out - 1.0) < 1e-3),
            "theta_null_deg": th,
        })
    return out


def eval_active_mp_critical(
    ctx: Dict[str, Any],
    c_raw: np.ndarray,
    sc_metas_act: Sequence[Tuple[Any, ...]],
    M_sc_act: np.ndarray,
    sc_norms_act: np.ndarray,
    psd_metas_act: Sequence[Tuple[Any, ...]],
    M_0p_act: np.ndarray,
    M_4p_act: np.ndarray,
    M_04_act: np.ndarray,
    psd_norms_act: np.ndarray,
) -> Dict[str, Any]:
    """Verify the most critical active rows in 60-digit mpmath using precontracted W_k & cached Jacobi."""
    pre60 = _precontract_curve_weights_mp(ctx, np.asarray(c_raw, dtype=np.float64), ctx["dps"])
    c_mp = pre60["c_mp"]
    nvar, nq = ctx["nvar"], ctx["nq"]
    one, two = mp.mpf(1), mp.mpf(2)
    p2 = pre60["p2"]

    def _dot(rw: List[Any]) -> Any:
        return sum(rw[i] * c_mp[i] for i in range(nvar))

    j_cache: Dict[Tuple[float, int, int, int], List[List[Any]]] = {}
    g_cache: Dict[float, Tuple[Any, List[Any], List[Any], List[Any]]] = {}

    def _get_disc_cached(m2_f: float, max_n: int, a: int, b: int) -> Tuple[Any, List[Any], List[Any], List[List[Any]]]:
        if m2_f not in g_cache:
            m2 = mp.mpf(repr(m2_f))
            g_cache[m2_f] = (m2, [m2 - p2[i] for i in range(nq)], [m2 + p2[i] for i in range(nq)], [one - two * p2[i] / m2 for i in range(nq)])
        m2, dmp, dpp, z = g_cache[m2_f]
        for (km2, ka, kb, kn), tbl in j_cache.items():
            if km2 == m2_f and ka == a and kb == b and kn >= max_n:
                return m2, dmp, dpp, tbl
        tbl = _jacobi_table_mp(max_n, a, b, z)
        j_cache[(m2_f, a, b, max_n)] = tbl
        return m2, dmp, dpp, tbl

    sc_v = (M_sc_act @ c_raw) / sc_norms_act if len(M_sc_act) else np.zeros(0)
    sc_idx_pick = set()
    if len(sc_v):
        sc_idx_pick.update(np.argsort(sc_v)[:4].tolist())
        disc = [i for i, m in enumerate(sc_metas_act) if m[0] in ("h0+", "h0-", "h4+", "h4-")]
        if disc:
            sc_idx_pick.update(sorted(disc, key=lambda i: sc_v[i])[:10])
        for i, m in enumerate(sc_metas_act):
            if m[0].startswith("binf") or m[0].startswith("fwd") or m[0] == "ray_dB3_pure":
                sc_idx_pick.add(i)

    min_sc_mp = float("inf")
    min_sc_meta = None
    for i in sorted(sc_idx_pick):
        m = sc_metas_act[i]
        if m[0].startswith("b_") or m[0].startswith("r2_"):
            val = float(sc_v[i])
        elif m[0] in ("h0+", "h0-", "h4+", "h4-"):
            ch, m2_f, J = m[0], float(m[1]), int(m[2])
            if ch in ("h0+", "h0-"):
                m2, dmp, dpp, p00 = _get_disc_cached(m2_f, J, 0, 0)
                dot_v, _ = _eval_channel_dot_from_W(ctx, pre60, ch, m2, J, p00_tbl=p00, dmp=dmp, dpp=dpp)
            else:
                m2, dmp, dpp, p08 = _get_disc_cached(m2_f, J - 4, 0, 8)
                _, _, _, p80 = _get_disc_cached(m2_f, J - 4, 8, 0)
                dot_v, _ = _eval_channel_dot_from_W(ctx, pre60, ch, m2, J, p08_tbl=p08, p80_tbl=p80, dmp=dmp, dpp=dpp)
            val = float(dot_v / mp.mpf(repr(float(sc_norms_act[i]))))
        else:
            rw = ctx["eval_row_mp"](m)
            val = float(_dot(rw) / mp.mpf(repr(float(sc_norms_act[i]))))
        if val < min_sc_mp:
            min_sc_mp = val
            min_sc_meta = m

    min_psd_mp = float("inf")
    min_psd_meta = None
    if len(M_0p_act):
        A = M_0p_act @ c_raw; B = M_4p_act @ c_raw; C2 = M_04_act @ c_raw
        psd_v = 0.5 * (A + B - np.sqrt((A - B) ** 2 + C2 * C2)) / psd_norms_act
        psd_pick = set(np.argsort(psd_v)[:4].tolist())
        disc_p = [i for i, m in enumerate(psd_metas_act) if m[0] == "2x2"]
        if disc_p:
            psd_pick.update(sorted(disc_p, key=lambda i: psd_v[i])[:10])
        for i, m in enumerate(psd_metas_act):
            if m[0] == "binf_2x2":
                psd_pick.add(i)
        for i in sorted(psd_pick):
            m = psd_metas_act[i]
            if m[0].startswith("b_") or m[0].startswith("r2_"):
                lam = float(psd_v[i])
            elif m[0] == "2x2":
                m2_f, J = float(m[1]), int(m[2])
                m2, dmp, dpp, p00 = _get_disc_cached(m2_f, J, 0, 0)
                _, _, _, p08 = _get_disc_cached(m2_f, J - 4, 0, 8)
                _, _, _, p80 = _get_disc_cached(m2_f, J - 4, 8, 0)
                _, _, _, p44 = _get_disc_cached(m2_f, J - 4, 4, 4)
                lam_dot, _ = _eval_channel_dot_from_W(ctx, pre60, "2x2", m2, J, p00_tbl=p00, p08_tbl=p08, p80_tbl=p80, p44_tbl=p44, dmp=dmp, dpp=dpp)
                lam = float(lam_dot / mp.mpf(repr(float(psd_norms_act[i]))))
            else:
                r0p, r4p, r04 = ctx["eval_row_mp"](m)
                nrm = mp.mpf(repr(float(psd_norms_act[i])))
                Am = _dot(r0p) / nrm; Bm = _dot(r4p) / nrm; C2m = _dot(r04) / nrm
                lam = float((Am + Bm - mp.sqrt((Am - Bm) ** 2 + C2m * C2m)) / two)
            if lam < min_psd_mp:
                min_psd_mp = lam
                min_psd_meta = m

    return {
        "min_sc_mp_critical": min_sc_mp,
        "min_sc_meta": min_sc_meta,
        "min_psd_mp_critical": min_psd_mp,
        "min_psd_meta": min_psd_meta,
        "min_eig_mp_critical": min(min_sc_mp, min_psd_mp),
    }


# ---------------------------------------------------------------------------
# Primal + Dual Solvers (HiGHS LP & Clarabel SOCP with Equilibration)
# ---------------------------------------------------------------------------


def _orient_dual(
    y_s: np.ndarray,
    inv_c: np.ndarray,
    M_sc_act: np.ndarray,
    sc_norms_act: np.ndarray,
    M_0p_act: np.ndarray,
    M_4p_act: np.ndarray,
    M_04_act: np.ndarray,
    psd_norms_act: np.ndarray,
) -> Tuple[np.ndarray, Dict[str, Any]]:
    """Orient CVXPY/HiGHS equality multiplier so M @ c_raw >= 0 across active blocks."""
    c_pos = np.asarray(y_s, dtype=np.float64) * inv_c
    c_neg = -c_pos

    def _min_eig(c: np.ndarray) -> float:
        m_sc = float(np.min((M_sc_act @ c) / sc_norms_act)) if len(M_sc_act) else 0.0
        if len(M_0p_act):
            A = M_0p_act @ c
            B = M_4p_act @ c
            C2 = M_04_act @ c
            m_psd = float(np.min(0.5 * (A + B - np.sqrt((A - B) ** 2 + C2 * C2)) / psd_norms_act))
        else:
            m_psd = float("inf")
        return min(m_sc, m_psd)

    me_p = _min_eig(c_pos)
    me_n = _min_eig(c_neg)
    c_raw = c_pos if me_p >= me_n else c_neg
    stats = eval_active_min_eig(
        {}, c_raw, M_sc_act, sc_norms_act, M_0p_act, M_4p_act, M_04_act, psd_norms_act
    )
    return c_raw, stats


def _linprog_with_clarabel_fallback(
    c_v: np.ndarray,
    A_eq: np.ndarray,
    b_eq: np.ndarray,
    bounds: Sequence[Tuple[Optional[float], Optional[float]]],
) -> Tuple[bool, Optional[np.ndarray], Optional[np.ndarray], str]:
    """Solve standard LP with HiGHS first, falling back to Clarabel conic LP on R=12 simplex stalls."""
    sol = linprog(c_v, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    if sol.success:
        return True, np.asarray(sol.x, dtype=np.float64), np.asarray(sol.eqlin.marginals, dtype=np.float64), "optimal"
    x = cp.Variable(len(c_v))
    nn_idx = [j for j, (lb, ub) in enumerate(bounds) if lb is not None and lb == 0.0 and ub is None]
    eq_c = (A_eq @ x == b_eq)
    cons = [eq_c] + ([x[nn_idx] >= 0] if nn_idx else [])
    prob = cp.Problem(cp.Minimize(c_v @ x), cons)
    for tol, mi in ((1e-8, 1500), (1e-7, 2500)):
        try:
            prob.solve(solver=cp.CLARABEL, verbose=False, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=mi)
        except Exception:
            continue
        if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
            break
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or x.value is None:
        return False, None, None, str(prob.status)
    return True, np.asarray(x.value, dtype=np.float64), np.asarray(eq_c.dual_value, dtype=np.float64), str(prob.status)


def solve_lp_highs(
    ctx: Dict[str, Any],
    objective: str = "g0_max",
    a3: float = 0.0,
    f0: Optional[float] = None,
    corner: str = "std",
    exclusion: Optional[str] = None,
) -> Dict[str, Any]:
    """Exact primal-dual LP solver via HiGHS (with Clarabel fallback) for MODE_SUSY and MODE_MHV."""
    assert ctx["mode"] in (MODE_SUSY, MODE_MHV)
    sc_mask, _ = build_corner_masks(ctx, corner, exclusion)
    M_sc_act = ctx["M_sc_raw"][sc_mask]
    sc_metas_act = [m for k, m in enumerate(ctx["sc_metas"]) if sc_mask[k]]
    sc_norms_act = np.maximum(np.linalg.norm(M_sc_act, axis=1), 1e-12)

    eqs = equilibrate_system(ctx, M_sc_raw_in=M_sc_act)
    M_s = eqs["M_sc_s"]
    n_sc = M_s.shape[0]
    rhs_raw = ctx["v_pole_f"] + a3 * ctx["v_a3_f"] + (a3 * a3) * ctx["v_a3sq_f"]
    if f0 is not None:
        rhs_raw = rhs_raw + float(f0) * ctx["v_f0_f"]
    rhs_s = rhs_raw * eqs["inv_c"]

    cols = [M_s.T]
    bounds: List[Tuple[Optional[float], Optional[float]]] = [(0.0, None)] * n_sc
    c_obj = np.zeros(n_sc + (1 if objective == "a3sq_max" or ctx["mode"] == MODE_SUSY else 2), dtype=np.float64)

    if ctx["mode"] == MODE_SUSY:
        cols.append((-eqs["v_g0_s"])[:, None])
        bounds.append((0.0, None))
        idx_g0 = n_sc
        c_obj[idx_g0] = -1.0 if objective == "g0_max" else 1.0
        ok, x_sol, y_s, lp_status = _linprog_with_clarabel_fallback(c_obj[: n_sc + 1], np.hstack(cols), rhs_s, bounds)
        if not ok or x_sol is None:
            return {"status": lp_status, "feasible": False}
        g0_val = float(x_sol[idx_g0])
        f0_val = 0.0
        a3sq_val = 0.0
        target_vec = ctx["v_g0_f"]
        obj_val = g0_val
    else:
        if objective == "a3sq_max":
            # Free g0 >= 0, free f0 (if f0 is None), maximize a3^2 linear in v_a3sq_s
            cols.append((-eqs["v_g0_s"])[:, None])
            bounds.append((0.0, None))
            cols.append((-eqs["v_a3sq_s"])[:, None])
            bounds.append((0.0, None))
            if f0 is None:
                cols.append((-eqs["v_f0_s"])[:, None])
                bounds.append((None, None))
            c_obj_v = np.zeros(len(bounds))
            c_obj_v[n_sc + 1] = -1.0
            rhs_s_0 = (ctx["v_pole_f"] + (float(f0) * ctx["v_f0_f"] if f0 is not None else 0.0)) * eqs["inv_c"]
            rhs_raw = ctx["v_pole_f"] + (float(f0) * ctx["v_f0_f"] if f0 is not None else 0.0)
            ok, x_sol, y_s, lp_status = _linprog_with_clarabel_fallback(c_obj_v, np.hstack(cols), rhs_s_0, bounds)
            if not ok or x_sol is None:
                return {"status": lp_status, "feasible": False}
            g0_val = float(x_sol[n_sc])
            a3sq_val = float(x_sol[n_sc + 1])
            f0_val = float(x_sol[n_sc + 2]) if f0 is None else float(f0)
            target_vec = ctx["v_a3sq_f"]
            obj_val = a3sq_val
        else:
            cols.append((-eqs["v_g0_s"])[:, None])
            bounds.append((0.0, None))
            if f0 is None:
                cols.append((-eqs["v_f0_s"])[:, None])
                bounds.append((None, None))
            c_obj_v = np.zeros(len(bounds))
            if objective == "g0_max":
                c_obj_v[n_sc] = -1.0
                target_vec = ctx["v_g0_f"]
            elif objective == "f0_max":
                assert f0 is None
                c_obj_v[n_sc + 1] = -1.0
                target_vec = ctx["v_f0_f"]
            elif objective == "f0_min":
                assert f0 is None
                c_obj_v[n_sc + 1] = 1.0
                target_vec = ctx["v_f0_f"]
            else:
                raise ValueError(objective)
            ok, x_sol, y_s, lp_status = _linprog_with_clarabel_fallback(c_obj_v, np.hstack(cols), rhs_s, bounds)
            if not ok or x_sol is None:
                return {"status": lp_status, "feasible": False}
            g0_val = float(x_sol[n_sc])
            f0_val = float(x_sol[n_sc + 1]) if f0 is None else float(f0)
            a3sq_val = float(a3 * a3)
            obj_val = g0_val if objective == "g0_max" else f0_val

    w_raw = np.maximum(np.asarray(x_sol[:n_sc], dtype=np.float64), 0.0) / eqs["sc_norms_eq"]
    c_raw, f64_stats = _orient_dual(
        y_s, eqs["inv_c"], M_sc_act, sc_norms_act, np.zeros((0, ctx["nvar"])), np.zeros((0, ctx["nvar"])), np.zeros((0, ctx["nvar"])), np.zeros(0)
    )
    denom = float(c_raw @ target_vec)
    dual_val = float(-(c_raw @ rhs_raw) / denom) if abs(denom) > 1e-18 else float("nan")
    rel_dual_gap = abs(obj_val - dual_val) / max(1.0, abs(obj_val)) if not math.isnan(dual_val) else float("nan")

    return {
        "status": lp_status,
        "feasible": True,
        "objective": objective,
        "corner": corner,
        "exclusion": exclusion,
        "g0": g0_val,
        "f0": f0_val,
        "a3": float(math.sqrt(max(0.0, a3sq_val))) if objective == "a3sq_max" else float(a3),
        "a3_sq": a3sq_val,
        "obj_val": obj_val,
        "dual_val": dual_val,
        "rel_dual_gap": rel_dual_gap,
        "min_eig_f64": f64_stats["min_eig_f64"],
        "c_raw": c_raw,
        "w_raw": w_raw,
        "u_raw": np.zeros(0),
        "v_raw": np.zeros(0),
        "r_raw": np.zeros(0),
        "active_sc_metas": sc_metas_act,
        "active_psd_metas": [],
        "active_M_sc_raw": M_sc_act,
        "active_M_0p_raw": np.zeros((0, ctx["nvar"])),
        "active_M_4p_raw": np.zeros((0, ctx["nvar"])),
        "active_M_04_raw": np.zeros((0, ctx["nvar"])),
        "active_sc_norms": sc_norms_act,
        "active_psd_norms": np.zeros(0),
    }


def _solve_clarabel_pure_np(payload: Dict[str, Any]) -> Dict[str, Any]:
    """Picklable pure-numpy Primal Clarabel SOCP worker (safe for macOS spawn ProcessPoolExecutor)."""
    M_sc_s = payload["M_sc_s"]
    M_0p_s = payload["M_0p_s"]
    M_4p_s = payload["M_4p_s"]
    M_04_s = payload["M_04_s"]
    sc_norms_eq = payload["sc_norms_eq"]
    psd_norms_eq = payload["psd_norms_eq"]
    inv_c = payload["inv_c"]
    v_pole_s = payload["v_pole_s"]
    v_g0_s = payload["v_g0_s"]
    v_a3_s = payload["v_a3_s"]
    v_a3sq_s = payload["v_a3sq_s"]
    v_f0_s = payload["v_f0_s"]
    objective = str(payload["objective"])
    a3 = float(payload.get("a3", 0.0))
    g0_fixed = payload.get("g0_fixed", None)
    f0_fixed = payload.get("f0_fixed", None)

    n_sc = M_sc_s.shape[0]
    n_psd = M_0p_s.shape[0]

    w = cp.Variable(n_sc, nonneg=True)
    u = cp.Variable(n_psd, nonneg=True)
    v = cp.Variable(n_psd, nonneg=True)
    r = cp.Variable(n_psd)
    lhs_s = w @ M_sc_s
    if n_psd:
        lhs_s = lhs_s + u @ M_0p_s + v @ M_4p_s + r @ M_04_s

    constraints: List[Any] = []
    if n_psd:
        constraints.append(cp.SOC(u + v, cp.vstack([u - v, 2.0 * r])))

    if objective == "schur_a3_max":
        a3_var = cp.Variable()
        a3sq_var = cp.Variable(nonneg=True)
        g0_var = cp.Variable(nonneg=True) if g0_fixed is None else None
        f0_var = cp.Variable() if f0_fixed is None else None
        rhs_s = v_pole_s + a3_var * v_a3_s + a3sq_var * v_a3sq_s
        rhs_s = rhs_s + (g0_var * v_g0_s if g0_var is not None else float(g0_fixed) * v_g0_s)
        rhs_s = rhs_s + (f0_var * v_f0_s if f0_var is not None else float(f0_fixed) * v_f0_s)
        eq_con = (lhs_s == rhs_s)
        constraints.append(eq_con)
        constraints.append(cp.SOC(1.0 + a3sq_var, cp.vstack([1.0 - a3sq_var, 2.0 * a3_var])))
        cp_obj = cp.Maximize(a3_var)
    else:
        rhs_s = v_pole_s + a3 * v_a3_s + (a3 * a3) * v_a3sq_s
        if g0_fixed is not None:
            rhs_s = rhs_s + float(g0_fixed) * v_g0_s
        if f0_fixed is not None:
            rhs_s = rhs_s + float(f0_fixed) * v_f0_s
        g0_var = cp.Variable(nonneg=True) if g0_fixed is None else None
        f0_var = cp.Variable() if f0_fixed is None else None
        extra_s = 0
        if g0_var is not None:
            extra_s = extra_s + g0_var * v_g0_s
        if f0_var is not None:
            extra_s = extra_s + f0_var * v_f0_s
        eq_con = (lhs_s == rhs_s + extra_s)
        constraints.append(eq_con)
        a3_var = None
        a3sq_var = None
        if objective == "g0_max":
            cp_obj = cp.Maximize(g0_var)
        elif objective == "g0_min":
            cp_obj = cp.Minimize(g0_var)
        elif objective == "f0_max":
            cp_obj = cp.Maximize(f0_var)
        elif objective == "f0_min":
            cp_obj = cp.Minimize(f0_var)
        elif objective == "feasibility":
            cp_obj = cp.Minimize(0)
        else:
            raise ValueError(f"Unknown objective={objective}")

    idx_db3 = payload.get("idx_db3", None)
    max_db3_err = payload.get("max_db3_err", None)
    bisect_fast = bool(payload.get("bisect_fast", False))
    schedule = ((1e-7, 800),) if bisect_fast else ((1e-8, 1500), (1e-7, 2500))
    prob = cp.Problem(cp_obj, constraints)
    for tol, mi in schedule:
        try:
            prob.solve(solver=cp.CLARABEL, verbose=False, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=mi)
        except Exception:
            continue
        if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE, cp.INFEASIBLE):
            break

    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or w.value is None:
        return {"status": str(prob.status), "feasible": False, "a3": a3, "db3_rel_err": 0.0, "meta_tag": payload.get("meta_tag")}

    w_v = np.maximum(np.asarray(w.value, dtype=np.float64), 0.0)
    u_v = np.maximum(np.asarray(u.value, dtype=np.float64), 0.0) if n_psd else np.zeros(0)
    v_v = np.maximum(np.asarray(v.value, dtype=np.float64), 0.0) if n_psd else np.zeros(0)
    r_v = np.asarray(r.value, dtype=np.float64) if n_psd else np.zeros(0)

    w_raw = w_v / sc_norms_eq
    u_raw = u_v / psd_norms_eq if n_psd else np.zeros(0)
    v_raw = v_v / psd_norms_eq if n_psd else np.zeros(0)
    r_raw = r_v / psd_norms_eq if n_psd else np.zeros(0)

    g0_val = float(g0_var.value) if g0_var is not None else float(g0_fixed)
    f0_val = float(f0_var.value) if f0_var is not None else float(f0_fixed)
    a3_val = float(a3_var.value) if a3_var is not None else a3
    a3sq_val = float(a3sq_var.value) if a3sq_var is not None else a3 * a3

    db3_rel_err = 0.0
    if idx_db3 is not None and a3sq_val > 1e-4:
        j_d = int(idx_db3)
        lhs_s_val = float(w_v @ M_sc_s[:, j_d])
        if n_psd:
            lhs_s_val += float(u_v @ M_0p_s[:, j_d] + v_v @ M_4p_s[:, j_d] + r_v @ M_04_s[:, j_d])
        rhs_s_val = float(
            v_pole_s[j_d]
            + a3_val * v_a3_s[j_d]
            + a3sq_val * v_a3sq_s[j_d]
            + g0_val * v_g0_s[j_d]
            + f0_val * v_f0_s[j_d]
        )
        db3_rel_err = float(abs((lhs_s_val - rhs_s_val) / inv_c[j_d]) / max(1.0, a3sq_val))
    if max_db3_err is not None and db3_rel_err > float(max_db3_err):
        return {
            "status": "primal_db3_inaccurate",
            "feasible": False,
            "a3": a3,
            "db3_rel_err": db3_rel_err,
            "meta_tag": payload.get("meta_tag"),
        }

    return {
        "status": str(prob.status),
        "feasible": True,
        "objective": objective,
        "meta_tag": payload.get("meta_tag"),
        "g0": g0_val,
        "f0": f0_val,
        "a3": a3_val,
        "a3_sq": a3sq_val,
        "db3_rel_err": db3_rel_err,
        "obj_val": float(prob.value),
        "y_s": np.asarray(eq_con.dual_value, dtype=np.float64),
        "w_raw": w_raw,
        "u_raw": u_raw,
        "v_raw": v_raw,
        "r_raw": r_raw,
        "inv_c": inv_c,
    }


def _pack_eqs_payload(
    eqs: Dict[str, Any],
    objective: str,
    a3: float = 0.0,
    g0_fixed: Optional[float] = None,
    f0_fixed: Optional[float] = None,
    meta_tag: Any = None,
    bisect_fast: bool = False,
    idx_db3: Optional[int] = None,
    max_db3_err: Optional[float] = None,
) -> Dict[str, Any]:
    return {
        "M_sc_s": eqs["M_sc_s"],
        "M_0p_s": eqs["M_0p_s"],
        "M_4p_s": eqs["M_4p_s"],
        "M_04_s": eqs["M_04_s"],
        "sc_norms_eq": eqs["sc_norms_eq"],
        "psd_norms_eq": eqs["psd_norms_eq"],
        "inv_c": eqs["inv_c"],
        "idx_db3": eqs.get("idx_db3") if idx_db3 is None else idx_db3,
        "max_db3_err": max_db3_err,
        "v_pole_s": eqs["v_pole_s"],
        "v_g0_s": eqs["v_g0_s"],
        "v_a3_s": eqs["v_a3_s"],
        "v_a3sq_s": eqs["v_a3sq_s"],
        "v_f0_s": eqs["v_f0_s"],
        "objective": objective,
        "a3": float(a3),
        "g0_fixed": g0_fixed,
        "f0_fixed": f0_fixed,
        "meta_tag": meta_tag,
        "bisect_fast": bool(bisect_fast),
    }


def _bisect_a3_max_eqs(
    eqs: Dict[str, Any],
    a3_upper_hint: Optional[float] = None,
    tol_a3: float = 1.5e-3,
    n_bisect_fallback: int = 12,
) -> Tuple[bool, float]:
    """Shared Schur-seeded / hint-seeded a3_max bisection with R<=10 db3 accuracy gate."""
    db3_gate: Optional[float] = 0.015 if eqs["M_sc_s"].shape[1] <= 66 else None
    r_sch = _solve_clarabel_pure_np(_pack_eqs_payload(eqs, "schur_a3_max"))
    sch_gap = (float(r_sch["a3_sq"]) - float(r_sch["a3"]) ** 2) if r_sch["feasible"] else float("inf")
    use_hint = (a3_upper_hint is not None) and (
        (not r_sch["feasible"])
        or (sch_gap > 0.01)
        or (float(r_sch["a3"]) < float(a3_upper_hint) - 0.12)
        or (float(r_sch["a3"]) > float(a3_upper_hint) + 0.02)
    )

    if use_hint:
        hi = float(a3_upper_hint)
        lo = max(0.0, float(a3_upper_hint) - 0.12)
        found_lo = False
        for _ in range(8):
            rt = _solve_clarabel_pure_np(_pack_eqs_payload(eqs, "g0_max", a3=lo, bisect_fast=True, max_db3_err=db3_gate))
            if rt["feasible"]:
                found_lo = True
                break
            if lo <= 0.0:
                break
            lo = max(0.0, lo - 0.2)
        if not found_lo:
            r0 = _solve_clarabel_pure_np(_pack_eqs_payload(eqs, "g0_max", a3=0.0, bisect_fast=True, max_db3_err=db3_gate))
            if not r0["feasible"]:
                return False, 0.0
            lo = 0.0
        nb = 7
    elif r_sch["feasible"]:
        hi = max(0.0, float(r_sch["a3"])) + 0.002
        lo = max(0.0, hi - 0.028)
        found_lo = False
        for _ in range(8):
            rt = _solve_clarabel_pure_np(_pack_eqs_payload(eqs, "g0_max", a3=lo, bisect_fast=True, max_db3_err=db3_gate))
            if rt["feasible"]:
                found_lo = True
                break
            if lo <= 0.0:
                return False, 0.0
            lo = max(0.0, lo - 0.15)
        if not found_lo:
            return False, 0.0
        nb = 5
    else:
        r0 = _solve_clarabel_pure_np(_pack_eqs_payload(eqs, "g0_max", a3=0.0, bisect_fast=True, max_db3_err=db3_gate))
        if not r0["feasible"]:
            return False, 0.0
        lo, hi = 0.0, 4.5
        nb = n_bisect_fallback

    for _ in range(nb):
        if hi - lo < tol_a3:
            break
        mid = 0.5 * (lo + hi)
        rm = _solve_clarabel_pure_np(_pack_eqs_payload(eqs, "g0_max", a3=mid, bisect_fast=True, max_db3_err=db3_gate))
        if rm["feasible"]:
            lo = mid
        else:
            hi = mid
    return True, float(lo)


def _solve_a3_max_worker(args: Tuple[Any, ...]) -> Dict[str, Any]:
    """Pure-numpy Schur/hint-seeded bisection worker for parallel corner & exclusion checks."""
    if len(args) == 3:
        eqs, tag, a3_upper_hint = args
    else:
        eqs, tag = args
        a3_upper_hint = None
    ok, a3_lo = _bisect_a3_max_eqs(eqs, a3_upper_hint=a3_upper_hint)
    if not ok:
        return {"tag": tag, "a3_max": None, "a3_sq": None, "feasible": False}
    return {"tag": tag, "a3_max": float(a3_lo), "a3_sq": float(a3_lo * a3_lo), "feasible": True}


def solve_coupled_socp_clarabel(
    ctx: Dict[str, Any],
    objective: str = "g0_max",
    a3: float = 0.0,
    f0: Optional[float] = None,
    g0_fixed: Optional[float] = None,
    corner: str = "std",
    exclusion: Optional[str] = None,
    max_cuts: int = 2,
    m2_scan: Optional[Sequence[float]] = None,
    audit_mp: bool = True,
    max_db3_err: Optional[float] = None,
) -> Dict[str, Any]:
    """Column-equilibrated Primal Clarabel SOCP for 3-helicity 2x2 PSD bootstrap."""
    sc_mask, psd_mask = build_corner_masks(ctx, corner, exclusion)
    M_sc_work = ctx["M_sc_raw"][sc_mask].copy()
    sc_metas_w = [m for k, m in enumerate(ctx["sc_metas"]) if sc_mask[k]]
    M_0p_work = ctx["M_0p_raw"][psd_mask].copy()
    M_4p_work = ctx["M_4p_raw"][psd_mask].copy()
    M_04_work = ctx["M_04_raw"][psd_mask].copy()
    psd_metas_w = [m for k, m in enumerate(ctx["psd_metas"]) if psd_mask[k]]

    rhs_const = ctx["v_pole_f"] + float(a3) * ctx["v_a3_f"] + float(a3 * a3) * ctx["v_a3sq_f"]
    if g0_fixed is not None:
        rhs_const = rhs_const + float(g0_fixed) * ctx["v_g0_f"]
    if f0 is not None:
        rhs_const = rhs_const + float(f0) * ctx["v_f0_f"]

    if objective in ("g0_max", "g0_min"):
        target_vec = ctx["v_g0_f"]
    elif objective in ("f0_max", "f0_min"):
        target_vec = ctx["v_f0_f"]
    else:
        target_vec = ctx["v_pole_f"]

    n_cuts_added = 0
    best_res: Optional[Dict[str, Any]] = None

    for cut_round in range(max_cuts + 1):
        eqs = equilibrate_system(
            ctx,
            M_sc_raw_in=M_sc_work,
            M_0p_raw_in=M_0p_work,
            M_4p_raw_in=M_4p_work,
            M_04_raw_in=M_04_work,
        )
        n_psd = eqs["M_0p_s"].shape[0]
        sc_norms_act = np.maximum(np.linalg.norm(M_sc_work, axis=1), 1e-12)
        psd_norms_act = (
            np.maximum.reduce([
                np.linalg.norm(M_0p_work, axis=1),
                np.linalg.norm(M_4p_work, axis=1),
                np.linalg.norm(M_04_work, axis=1),
                np.full(n_psd, 1e-12),
            ])
            if n_psd
            else np.zeros(0)
        )

        sol = _solve_clarabel_pure_np(
            _pack_eqs_payload(eqs, objective, a3=a3, g0_fixed=g0_fixed, f0_fixed=f0, max_db3_err=max_db3_err)
        )
        if not sol["feasible"]:
            return {"status": sol["status"], "feasible": False}

        c_raw, f64_stats = _orient_dual(
            sol["y_s"], eqs["inv_c"], M_sc_work, sc_norms_act, M_0p_work, M_4p_work, M_04_work, psd_norms_act
        )
        if objective not in ("feasibility", "schur_a3_max"):
            denom = float(c_raw @ target_vec)
            dual_val = float(-(c_raw @ rhs_const) / denom) if abs(denom) > 1e-18 else float("nan")
            rel_dual_gap = abs(sol["obj_val"] - dual_val) / max(1.0, abs(sol["obj_val"])) if not math.isnan(dual_val) else float("nan")
        else:
            dual_val = 0.0
            rel_dual_gap = 0.0

        # Check out-of-grid cutting planes on dense m2_scan if requested
        added_this_round = 0
        if m2_scan is not None and len(m2_scan) > 0 and cut_round < max_cuts:
            ssc, sscm, s0p, s4p, s04, spsdm = ctx["eval_batch_f64"](
                m2_scan, ctx["j_even"], ctx["j_odd"], apply_j0_gap=True
            )
            add_sc_rows, add_sc_m = [], []
            if len(ssc):
                nrms = np.maximum(np.linalg.norm(ssc, axis=1), 1e-12)
                vals = (ssc @ c_raw) / nrms
                bad = [idx_b for idx_b in np.argsort(vals) if vals[idx_b] < -5e-5]
                for idx_b in bad:
                    mb = sscm[idx_b]
                    if corner == "pg_gap4" and mb[0] in ("h0+", "h0-") and mb[2] == 0 and mb[1] < 4.0 - 1e-9:
                        continue
                    if corner == "no_j0" and mb[0] in ("h0+", "h0-") and mb[2] == 0:
                        continue
                    add_sc_rows.append(ssc[idx_b]); add_sc_m.append(mb)
                    if len(add_sc_rows) >= 25:
                        break
            add_0p, add_4p, add_04, add_pm = [], [], [], []
            if len(s0p):
                nrms = np.maximum.reduce([
                    np.linalg.norm(s0p, axis=1), np.linalg.norm(s4p, axis=1), np.linalg.norm(s04, axis=1), np.full(len(s0p), 1e-12)
                ])
                As = s0p @ c_raw; Bs = s4p @ c_raw; C2s = s04 @ c_raw
                lams = 0.5 * (As + Bs - np.sqrt((As - Bs) ** 2 + C2s * C2s)) / nrms
                for idx_b in np.argsort(lams):
                    if lams[idx_b] >= -5e-5:
                        break
                    add_0p.append(s0p[idx_b]); add_4p.append(s4p[idx_b]); add_04.append(s04[idx_b]); add_pm.append(spsdm[idx_b])
                    if len(add_0p) >= 20:
                        break
            if add_sc_rows:
                M_sc_work = np.vstack([M_sc_work, np.vstack(add_sc_rows)])
                sc_metas_w.extend(add_sc_m)
                added_this_round += len(add_sc_rows)
            if add_0p:
                M_0p_work = np.vstack([M_0p_work, np.vstack(add_0p)])
                M_4p_work = np.vstack([M_4p_work, np.vstack(add_4p)])
                M_04_work = np.vstack([M_04_work, np.vstack(add_04)])
                psd_metas_w.extend(add_pm)
                added_this_round += len(add_0p)
            n_cuts_added += added_this_round

        best_res = {
            "status": sol["status"],
            "feasible": True,
            "objective": objective,
            "corner": corner,
            "exclusion": exclusion,
            "g0": sol["g0"],
            "f0": sol["f0"],
            "a3": sol["a3"],
            "a3_sq": sol["a3_sq"],
            "db3_rel_err": sol.get("db3_rel_err", 0.0),
            "obj_val": sol["obj_val"],
            "dual_val": dual_val,
            "rel_dual_gap": rel_dual_gap,
            "min_eig_f64": f64_stats["min_eig_f64"],
            "n_cuts_added": n_cuts_added,
            "c_raw": c_raw,
            "w_raw": sol["w_raw"],
            "u_raw": sol["u_raw"],
            "v_raw": sol["v_raw"],
            "r_raw": sol["r_raw"],
            "active_sc_metas": sc_metas_w,
            "active_psd_metas": psd_metas_w,
            "active_M_sc_raw": M_sc_work,
            "active_M_0p_raw": M_0p_work,
            "active_M_4p_raw": M_4p_work,
            "active_M_04_raw": M_04_work,
            "active_sc_norms": sc_norms_act,
            "active_psd_norms": psd_norms_act,
        }
        if added_this_round == 0:
            break

    assert best_res is not None
    if audit_mp:
        best_res["mp_audit"] = eval_active_mp_critical(
            ctx,
            best_res["c_raw"],
            best_res["active_sc_metas"],
            best_res["active_M_sc_raw"],
            best_res["active_sc_norms"],
            best_res["active_psd_metas"],
            best_res["active_M_0p_raw"],
            best_res["active_M_4p_raw"],
            best_res["active_M_04_raw"],
            best_res["active_psd_norms"],
        )
    else:
        best_res["mp_audit"] = None
    return best_res


def solve_coupled_a3_max(
    ctx: Dict[str, Any],
    corner: str = "std",
    exclusion: Optional[str] = None,
    n_bisect: int = 7,
    tol_a3: float = 1e-3,
    m2_scan: Optional[Sequence[float]] = None,
    audit_mp: bool = True,
    a3_upper_hint: Optional[float] = None,
) -> Tuple[Optional[float], Dict[str, Any]]:
    """Schur/hint-seeded fixed-a3 bisection maximizing a_3 (reuses _bisect_a3_max_eqs)."""
    sc_mask, psd_mask = build_corner_masks(ctx, corner, exclusion)
    eqs = equilibrate_system(
        ctx,
        M_sc_raw_in=ctx["M_sc_raw"][sc_mask],
        M_0p_raw_in=ctx["M_0p_raw"][psd_mask],
        M_4p_raw_in=ctx["M_4p_raw"][psd_mask],
        M_04_raw_in=ctx["M_04_raw"][psd_mask],
    )
    ok, lo = _bisect_a3_max_eqs(
        eqs,
        a3_upper_hint=a3_upper_hint,
        tol_a3=max(tol_a3, 1.5e-3),
        n_bisect_fallback=max(n_bisect, 12),
    )
    if not ok:
        return None, {"feasible": False, "status": "infeasible", "a3": 0.0}

    db3_gate: Optional[float] = 0.015 if ctx["nvar"] <= 66 else None
    cuts = 1 if audit_mp else 0
    scan = m2_scan if audit_mp else None
    attempts = [(eps, db3_gate) for eps in (2e-3, 5e-3, 1.5e-2, 3e-2)] + [(3e-2, None), (0.0, None)]
    for eps, gate in attempts:
        a3_corner = max(0.0, lo - eps) if eps > 0.0 else 0.0
        corner_res = solve_coupled_socp_clarabel(
            ctx,
            objective="g0_max",
            a3=a3_corner,
            corner=corner,
            exclusion=exclusion,
            max_cuts=cuts,
            m2_scan=scan,
            audit_mp=audit_mp,
            max_db3_err=gate,
        )
        if corner_res["feasible"]:
            eff_max = lo if (eps > 0.0 and abs(lo - a3_corner) <= 2.5e-3) else corner_res["a3"]
            return float(eff_max), corner_res

    return float(lo), {"feasible": False, "status": "infeasible", "a3": float(lo)}


# ---------------------------------------------------------------------------
# Primal Spectral Extraction & High-Precision Dual Zeros (efm_zeros_mp)
# ---------------------------------------------------------------------------


def extract_primal_spectrum(ctx: Dict[str, Any], res: Dict[str, Any]) -> Dict[str, Any]:
    """Extract normalized primal weights, 2x2 purity/mixing angles, & mass-clustered peaks."""
    w_raw = res["w_raw"]
    u_raw = res["u_raw"]
    v_raw = res["v_raw"]
    r_raw = res["r_raw"]
    sc_metas = res["active_sc_metas"]
    psd_metas = res["active_psd_metas"]
    M_sc_r = res["active_M_sc_raw"]
    M_0p_r = res["active_M_0p_raw"]
    M_4p_r = res["active_M_4p_raw"]
    M_04_r = res["active_M_04_raw"]
    sc_norms = res["active_sc_norms"]
    psd_norms = res["active_psd_norms"]
    sl = ctx["sl"]

    # Exact c1 LHS target vector includes v_pole_f[c1] + a3^2 * v_a3sq_f[c1] so sum(pole_share) == 1.0
    c1_slice = sl["c1"] if "c1" in sl else sl["b2imp"]
    c1_rhs = ctx["v_pole_f"][c1_slice] + float(res.get("a3_sq", 0.0)) * ctx["v_a3sq_f"][c1_slice]
    vp_norm2 = max(1e-30, float(np.dot(c1_rhs, c1_rhs)))

    total_wt = float(np.sum(w_raw * sc_norms))
    if len(u_raw):
        total_wt += float(np.sum((u_raw + v_raw) * psd_norms))
    total_wt = max(total_wt, 1e-30)

    def _classify_regime(kind: str) -> str:
        if kind in ("h0+", "h0-", "h4+", "h4-", "2x2"):
            return "discrete"
        if kind.startswith("r2_"):
            return "r2"
        if kind.startswith("b_"):
            return "b_space"
        return "asymptotic"

    states: List[Dict[str, Any]] = []
    wt_thresh = 1e-13 * total_wt

    for i, m in enumerate(sc_metas):
        wt_norm = float(w_raw[i] * sc_norms[i])
        contrib = w_raw[i] * M_sc_r[i]
        pshare = float(np.dot(contrib[c1_slice], c1_rhs) / vp_norm2)
        if wt_norm < wt_thresh and abs(pshare) < 1e-8:
            continue
        row = M_sc_r[i]
        kind = m[0]
        rec = {
            "regime": _classify_regime(kind),
            "channel": kind,
            "m2": float(m[1]) if kind in ("h0+", "h0-", "h4+", "h4-", "r2_h0+", "r2_h0-", "r2_h4+", "r2_h4-", "ray_Jinf_0+", "ray_Jinf_0-", "ray_Jinf_4") else None,
            "J": int(m[2]) if kind in ("h0+", "h0-", "h4+", "h4-") else (0.5 * float(m[2]) * math.sqrt(float(m[1])) if kind.startswith("r2_") else None),
            "b": float(m[2]) if kind.startswith("r2_") else (float(m[1]) if kind.startswith("b_") else None),
            "raw_weight": float(w_raw[i]),
            "weight_norm": wt_norm,
            "weight_frac": wt_norm / total_wt,
            "pole_share": pshare,
            "cf3_contrib": float(contrib[sl["cf3"]]),
            "cf4_contrib": float(contrib[sl["cf4"]]) if "cf4" in sl else 0.0,
            "db3_contrib": float(contrib[sl["db3"]]) if "db3" in sl else 0.0,
            "rank1_purity": 0.0,
            "theta_deg": None,
        }
        states.append(rec)

    for i, m in enumerate(psd_metas):
        tr = float(u_raw[i] + v_raw[i])
        wt_norm = float(tr * psd_norms[i])
        uu, vv, rr = float(u_raw[i]), float(v_raw[i]), float(r_raw[i])
        contrib = uu * M_0p_r[i] + vv * M_4p_r[i] + rr * M_04_r[i]
        pshare = float(np.dot(contrib[c1_slice], c1_rhs) / vp_norm2)
        if wt_norm < wt_thresh and abs(pshare) < 1e-8:
            continue
        diff = uu - vv
        disc_root = math.sqrt(diff * diff + 4.0 * rr * rr)
        lam1 = 0.5 * (tr + disc_root)
        lam2 = max(0.0, 0.5 * (tr - disc_root))
        theta_deg = 0.5 * math.degrees(math.atan2(2.0 * rr, diff))
        kind = m[0]
        rec = {
            "regime": _classify_regime(kind),
            "channel": kind,
            "m2": float(m[1]) if kind in ("2x2", "r2_2x2") else None,
            "J": int(m[2]) if kind == "2x2" else (0.5 * float(m[2]) * math.sqrt(float(m[1])) if kind == "r2_2x2" else None),
            "b": float(m[2]) if kind == "r2_2x2" else (float(m[1]) if kind == "b_2x2" else None),
            "raw_weight": tr,
            "weight_norm": wt_norm,
            "weight_frac": wt_norm / total_wt,
            "pole_share": pshare,
            "cf3_contrib": float(contrib[sl["cf3"]]),
            "cf4_contrib": float(contrib[sl["cf4"]]) if "cf4" in sl else 0.0,
            "db3_contrib": float(contrib[sl["db3"]]) if "db3" in sl else 0.0,
            "rank1_purity": float(lam2 / max(lam1, 1e-30)),
            "theta_deg": float(theta_deg),
        }
        states.append(rec)

    # Cluster discrete states by (channel, J) and adjacent log-m^2 spacing (< 0.14)
    disc_groups: Dict[Tuple[str, int], List[Dict[str, Any]]] = {}
    for st in states:
        if st["regime"] == "discrete" and st["J"] is not None:
            disc_groups.setdefault((st["channel"], int(st["J"])), []).append(st)

    clusters: List[Dict[str, Any]] = []
    for (ch, J), grp in disc_groups.items():
        grp.sort(key=lambda s: s["m2"])
        cur = [grp[0]]
        for st in grp[1:]:
            if (st["m2"] - cur[-1]["m2"]) / cur[-1]["m2"] <= 0.14:
                cur.append(st)
            else:
                clusters.append(_summarize_cluster(ch, J, cur, total_wt))
                cur = [st]
        clusters.append(_summarize_cluster(ch, J, cur, total_wt))

    clusters.sort(key=lambda c: (abs(c["pole_share"]), c["weight_norm"]), reverse=True)
    b_states = sorted([s for s in states if s["regime"] == "b_space"], key=lambda s: (abs(s["pole_share"]), s["weight_norm"]), reverse=True)
    r2_states = sorted([s for s in states if s["regime"] == "r2"], key=lambda s: (abs(s["pole_share"]), s["weight_norm"]), reverse=True)
    asym_states = sorted([s for s in states if s["regime"] == "asymptotic"], key=lambda s: (abs(s["pole_share"]), s["weight_norm"]), reverse=True)

    return {
        "total_norm_weight": total_wt,
        "n_active_states": len(states),
        "n_clusters": len(clusters),
        "clusters": clusters,
        "b_states_top": b_states[:15],
        "r2_states_top": r2_states[:15],
        "asym_states": asym_states,
        "all_states": states,
    }


def _summarize_cluster(ch: str, J: int, items: List[Dict[str, Any]], total_wt: float) -> Dict[str, Any]:
    w_sum = sum(x["weight_norm"] for x in items)
    m2_peak = sum(x["weight_norm"] * x["m2"] for x in items) / max(w_sum, 1e-30)
    pole_sum = sum(x["pole_share"] for x in items)
    cf3_sum = sum(x["cf3_contrib"] for x in items)
    cf4_sum = sum(x["cf4_contrib"] for x in items)
    db3_sum = sum(x["db3_contrib"] for x in items)
    pur = sum(x["weight_norm"] * x["rank1_purity"] for x in items) / max(w_sum, 1e-30)
    thetas = [x["theta_deg"] for x in items if x["theta_deg"] is not None]
    theta_w = (
        sum(x["weight_norm"] * x["theta_deg"] for x in items if x["theta_deg"] is not None) / max(w_sum, 1e-30)
        if thetas
        else None
    )
    return {
        "channel": ch,
        "J": J,
        "m2_peak": float(m2_peak),
        "m2_min": float(items[0]["m2"]),
        "m2_max": float(items[-1]["m2"]),
        "n_grid_pts": len(items),
        "weight_norm": float(w_sum),
        "weight_frac": float(w_sum / total_wt),
        "pole_share": float(pole_sum),
        "cf3_contrib": float(cf3_sum),
        "cf4_contrib": float(cf4_sum),
        "db3_contrib": float(db3_sum),
        "rank1_purity": float(pur),
        "theta_deg": float(theta_w) if theta_w is not None else None,
        "b_eff": float(2.0 * J / math.sqrt(max(1.0, m2_peak))),
    }


def _eval_single_channel_mp(
    ctx: Dict[str, Any], c_mp: List[Any], channel: str, m2_val: Any, J: int
) -> Tuple[float, Optional[float]]:
    """Evaluate exact 60-digit mpmath normalized eigenvalue at continuous m^2 for one (channel, J)."""
    one, two = mp.mpf(1), mp.mpf(2)
    nq = ctx["nq"]
    nr = ctx["nr"]
    sl = ctx["sl"]
    nvar = ctx["nvar"]
    mode = ctx["mode"]
    p2 = ctx["p2_mp"]
    p4 = ctx["p4_mp"]
    int_c = ctx["integrate_curve_mp"]

    m2 = m2_val
    m2sq = m2 * m2
    m2cu = m2sq * m2
    kf = one / m2sq
    dmp = [m2 - p2[i] for i in range(nq)]
    dpp = [m2 + p2[i] for i in range(nq)]
    z = [one - two * p2[i] / m2 for i in range(nq)]

    def _dot(rw: List[Any]) -> Any:
        return sum(rw[i] * c_mp[i] for i in range(nvar))

    def _nrm(rw: List[Any]) -> Any:
        return mp.sqrt(sum(x * x for x in rw))

    if channel in ("h0+", "h0-"):
        pj = _jacobi_table_mp(J, 0, 0, z)[J]
        sgn_f0 = one if channel == "h0+" else -one
        rw = [mp.mpf(0)] * nvar
        c1 = int_c(1, [pj[i] * (two * m2 - p2[i]) / (two * m2) for i in range(nq)])
        c2 = int_c(2, [-mp.mpf(J * (J + 1)) / (m2cu * dpp[i]) for i in range(nq)])
        c5 = int_c(5, [pj[i] * (-one / m2) for i in range(nq)])
        c6 = int_c(6, [pj[i] / (m2 * dmp[i]) - p2[i] / (m2sq * dmp[i]) for i in range(nq)])
        for r in range(nr):
            rw[sl["c1"].start + r] = c1[r]; rw[sl["c2"].start + r] = c2[r]
            rw[sl["c5"].start + r] = c5[r]; rw[sl["c6"].start + r] = c6[r]
        if mode == MODE_COUPLED:
            jj1 = mp.mpf(J * (J + 1))
            c4 = int_c(4, [
                sgn_f0 * (
                    m2 * (two * m2 - p2[i]) / (dmp[i] ** 2) * pj[i]
                    + p4[i] * (two * jj1 * p2[i] * dmp[i] - (4 * m2sq + m2 * p2[i] - 3 * p4[i])) / (m2 * (dmp[i] ** 2) * dpp[i])
                ) for i in range(nq)
            ])
            for r in range(nr):
                rw[sl["c4"].start + r] = c4[r]
        rw[sl["cf3"]] = kf; rw[sl["cf4"]] = sgn_f0 * kf; rw[sl["db3"]] = -mp.mpf(J * (J + 1)) / m2cu
        return float(_dot(rw) / max(mp.mpf("1e-12"), _nrm(rw))), None

    if channel in ("h4+", "h4-"):
        p08 = _jacobi_table_mp(J - 4, 0, 8, z)[J - 4]
        p80 = _jacobi_table_mp(J - 4, 8, 0, z)[J - 4]
        sgnJ = one if (J % 2 == 0) else -one
        jj_m21 = mp.mpf(J * (J + 1) - 21)
        rw = [mp.mpf(0)] * nvar
        c1 = int_c(1, [p08[i] * (two * m2 - p2[i]) / (two * m2) for i in range(nq)])
        c2 = int_c(2, [((two * m2 - p2[i]) * sgnJ * p80[i] + jj_m21 * dmp[i] - m2) / (m2cu * (dmp[i] ** 2)) for i in range(nq)])
        c5 = int_c(5, [p08[i] / m2 for i in range(nq)])
        c6 = int_c(6, [p08[i] * kf + p2[i] / (m2sq * dpp[i]) for i in range(nq)])
        for r in range(nr):
            rw[sl["c1"].start + r] = c1[r]; rw[sl["c2"].start + r] = c2[r]
            rw[sl["c5"].start + r] = c5[r]; rw[sl["c6"].start + r] = c6[r]
        rw[sl["cf3"]] = kf; rw[sl["db3"]] = mp.mpf(1 - (J - 4) * (J + 5)) / m2cu
        return float(_dot(rw) / max(mp.mpf("1e-12"), _nrm(rw))), None

    # 2x2 PSD channel (even J >= 4)
    assert channel == "2x2"
    pj = _jacobi_table_mp(J, 0, 0, z)[J]
    p08 = _jacobi_table_mp(J - 4, 0, 8, z)[J - 4]
    p80 = _jacobi_table_mp(J - 4, 8, 0, z)[J - 4]
    p44 = _jacobi_table_mp(J - 4, 4, 4, z)[J - 4]
    jj1 = mp.mpf(J * (J + 1))
    jj_m21 = mp.mpf(J * (J + 1) - 21)
    fac = _pt44_ratio_mp(J)

    r0p = [mp.mpf(0)] * nvar
    c1 = int_c(1, [pj[i] * (two * m2 - p2[i]) / (two * m2) for i in range(nq)])
    c2 = int_c(2, [-jj1 / (m2cu * dpp[i]) for i in range(nq)])
    c5 = int_c(5, [pj[i] * (-one / m2) for i in range(nq)])
    c6 = int_c(6, [pj[i] / (m2 * dmp[i]) - p2[i] / (m2sq * dmp[i]) for i in range(nq)])
    c4 = int_c(4, [
        m2 * (two * m2 - p2[i]) / (dmp[i] ** 2) * pj[i]
        + p4[i] * (two * jj1 * p2[i] * dmp[i] - (4 * m2sq + m2 * p2[i] - 3 * p4[i])) / (m2 * (dmp[i] ** 2) * dpp[i])
        for i in range(nq)
    ])
    for r in range(nr):
        r0p[sl["c1"].start + r] = c1[r]; r0p[sl["c2"].start + r] = c2[r]; r0p[sl["c4"].start + r] = c4[r]
        r0p[sl["c5"].start + r] = c5[r]; r0p[sl["c6"].start + r] = c6[r]
    r0p[sl["cf3"]] = kf; r0p[sl["cf4"]] = kf; r0p[sl["db3"]] = -jj1 / m2cu

    r4p = [mp.mpf(0)] * nvar
    k1 = int_c(1, [p08[i] * (two * m2 - p2[i]) / (two * m2) for i in range(nq)])
    k2 = int_c(2, [((two * m2 - p2[i]) * p80[i] + jj_m21 * dmp[i] - m2) / (m2cu * (dmp[i] ** 2)) for i in range(nq)])
    k5 = int_c(5, [p08[i] / m2 for i in range(nq)])
    k6 = int_c(6, [p08[i] * kf + p2[i] / (m2sq * dpp[i]) for i in range(nq)])
    for r in range(nr):
        r4p[sl["c1"].start + r] = k1[r]; r4p[sl["c2"].start + r] = k2[r]
        r4p[sl["c5"].start + r] = k5[r]; r4p[sl["c6"].start + r] = k6[r]
    r4p[sl["cf3"]] = kf; r4p[sl["db3"]] = mp.mpf(1 - (J - 4) * (J + 5)) / m2cu

    r04 = [mp.mpf(0)] * nvar
    k3 = int_c(3, [fac * p44[i] * (two * m2 - p2[i]) / m2cu for i in range(nq)])
    for r in range(nr):
        r04[sl["c3"].start + r] = k3[r]

    sc = max(mp.mpf("1e-12"), _nrm(r0p), _nrm(r4p), _nrm(r04))
    A = _dot(r0p) / sc
    B = _dot(r4p) / sc
    C2 = _dot(r04) / sc
    lam = (A + B - mp.sqrt((A - B) ** 2 + C2 * C2)) / two
    # Null eigenvector of [[A, C2/2], [C2/2, B]] for minimal eigenvalue: (-sin(th), cos(th)) or (cos(th), sin(th))
    # w^T M w >= 0 -> extremal primal mixing angle satisfies theta_null = 0.5*atan2(-C2, -(A-B))?
    # Note M null vector e=(cos th, sin th) has e^T M e = 0 => tan(2th) = -C2/(A-B), cos(2th) has opposite sign to (A-B)
    th_deg = 0.5 * math.degrees(math.atan2(float(-C2), float(-(A - B))))
    return float(lam), float(th_deg)


def efm_zeros_mp(
    ctx: Dict[str, Any],
    c_raw: np.ndarray,
    corner: str = "std",
    store_profiles: bool = False,
    pool: Optional[ProcessPoolExecutor] = None,
) -> Dict[str, Any]:
    """Extract continuous dual functional minima/zeros in (m^2, J) via 7-round float64 zoom + parallel 60-digit mpmath."""
    mp.mp.dps = ctx["dps"]
    c_np = np.asarray(c_raw, dtype=np.float64)
    pre35 = _precontract_curve_weights_mp(ctx, c_np, 35)
    pre60 = _precontract_curve_weights_mp(ctx, c_np, ctx["dps"])
    mp.mp.dps = ctx["dps"]

    m2_prof = np.unique(np.concatenate([np.geomspace(1.0, 1.5, 90, endpoint=False), np.geomspace(1.5, 160.0, 150)]))
    J_e_scan = [0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 24, 28, 32, 36, 40]
    J_o_scan = [5, 7, 9, 11, 13, 15, 17, 19, 23, 27, 29, 31, 35, 39]

    ssc, sscm, s0p, s4p, s04, spsdm = ctx["eval_batch_f64"](m2_prof, J_e_scan, J_o_scan, apply_j0_gap=False)
    curves: Dict[Tuple[str, int], Tuple[List[float], List[float]]] = {}

    if len(ssc):
        nrms = np.maximum(np.linalg.norm(ssc, axis=1), 1e-12)
        vals = (ssc @ c_np) / nrms
        for i, m in enumerate(sscm):
            ch, m2v, J = m[0], float(m[1]), int(m[2])
            if corner == "pg_gap4" and ch in ("h0+", "h0-") and J == 0 and m2v < 4.0 - 1e-9:
                continue
            if corner == "no_j0" and ch in ("h0+", "h0-") and J == 0:
                continue
            key = (ch, J)
            if key not in curves:
                curves[key] = ([], [])
            curves[key][0].append(m2v)
            curves[key][1].append(float(vals[i]))

    if len(s0p):
        nrms = np.maximum.reduce([
            np.linalg.norm(s0p, axis=1), np.linalg.norm(s4p, axis=1), np.linalg.norm(s04, axis=1), np.full(len(s0p), 1e-12)
        ])
        A = s0p @ c_np; B = s4p @ c_np; C2 = s04 @ c_np
        lams = 0.5 * (A + B - np.sqrt((A - B) ** 2 + C2 * C2)) / nrms
        for i, m in enumerate(spsdm):
            ch, m2v, J = m[0], float(m[1]), int(m[2])
            key = (ch, J)
            if key not in curves:
                curves[key] = ([], [])
            curves[key][0].append(m2v)
            curves[key][1].append(float(lams[i]))

    zeros: List[Dict[str, Any]] = []
    profiles_out: Dict[str, Any] = {}
    tol_cand = 2e-4
    tol_refine = 8e-5

    def _eval_batch_1ch_f64(ch: str, m2_arr: np.ndarray, J: int) -> Tuple[np.ndarray, np.ndarray]:
        je = [J] if J % 2 == 0 else []
        jo = [J] if J % 2 == 1 else []
        bs, bsm, b0, b4, b04, bpm = ctx["eval_batch_f64"](m2_arr, je, jo, apply_j0_gap=False)
        if ch == "2x2":
            idx_l = [i_b for i_b, mb in enumerate(bpm) if mb[0] == "2x2"]
            b0s, b4s, b04s = b0[idx_l], b4[idx_l], b04[idx_l]
            nrms = np.maximum.reduce([np.linalg.norm(b0s, axis=1), np.linalg.norm(b4s, axis=1), np.linalg.norm(b04s, axis=1), np.full(len(idx_l), 1e-12)])
            Av = b0s @ c_np; Bv = b4s @ c_np; C2v = b04s @ c_np
            return 0.5 * (Av + Bv - np.sqrt((Av - Bv) ** 2 + C2v * C2v)) / nrms, nrms
        idx_l = [i_b for i_b, mb in enumerate(bsm) if mb[0] == ch]
        bss = bs[idx_l]
        nrms = np.maximum(np.linalg.norm(bss, axis=1), 1e-12)
        return (bss @ c_np) / nrms, nrms

    stage2_jobs: List[Tuple[str, int, float, bool, bool]] = []
    for (ch, J), (xs, ys) in sorted(curves.items()):
        arr_x = np.array(xs); arr_y = np.array(ys)
        if store_profiles and J in (0, 2, 4, 5, 6, 8, 10, 12, 16, 20):
            profiles_out[f"{ch}_J{J}"] = {"m2": arr_x.tolist(), "val": arr_y.tolist()}
        n_pts = len(arr_x)
        if n_pts < 3:
            continue

        if arr_y[0] < 1e-4:
            stage2_jobs.append((ch, J, float(arr_x[0]), True, False))

        # Pure local minima (eliminates noisy double-crossing splits), deduplicated & capped at 2 deepest
        cands: List[Tuple[float, float, float, float]] = []
        for idx in range(1, n_pts - 1):
            if arr_y[idx] <= arr_y[idx - 1] and arr_y[idx] <= arr_y[idx + 1] and arr_y[idx] < tol_cand:
                cands.append((float(arr_y[idx]), float(arr_x[idx]), float(arr_x[idx - 1]), float(arr_x[idx + 1])))

        cands.sort(key=lambda t: t[0])
        picked_cands: List[Tuple[float, float, float, float]] = []
        for cnd in cands:
            if all(abs(cnd[1] - p[1]) / max(1.0, cnd[1]) > 0.08 for p in picked_cands):
                picked_cands.append(cnd)
            if len(picked_cands) >= 2:
                break

        # Stage 1: 7 rounds of 33-pt float64 batch zoom -> bracket width <= 1e-8
        for _, _, a_f, b_f in picked_cands:
            af, bf = a_f, b_f
            fmin_f64 = float("inf")
            xm_f = 0.5 * (af + bf)
            for _ in range(7):
                if bf - af <= 1e-8:
                    break
                pts = np.linspace(af, bf, 33)
                vals_z, _ = _eval_batch_1ch_f64(ch, pts, J)
                im = int(np.argmin(vals_z))
                fmin_f64 = float(vals_z[im])
                xm_f = float(pts[im])
                af = float(pts[max(0, im - 1)])
                bf = float(pts[min(32, im + 1)])
            if fmin_f64 <= tol_refine:
                stage2_jobs.append((ch, J, xm_f, False, bool((xm_f > 1.0 + 1e-6) and (J <= 20))))

    if stage2_jobs:
        dps = int(ctx["dps"])
        mp.mp.dps = 35
        W35_strs = {str(k): [mp.nstr(x, 42) for x in lst] for k, lst in pre35["Ws"].items()}
        sc35_strs = [mp.nstr(pre35["cf3"], 42), mp.nstr(pre35["cf4"], 42), mp.nstr(pre35["db3"], 42)]
        p2_35_strs = [mp.nstr(+x, 42) for x in ctx["p2_mp"]]
        p4_35_strs = [mp.nstr(+x, 42) for x in ctx["p4_mp"]]

        mp.mp.dps = dps
        W60_strs = {str(k): [mp.nstr(x, dps + 8) for x in lst] for k, lst in pre60["Ws"].items()}
        sc60_strs = [mp.nstr(pre60["cf3"], dps + 8), mp.nstr(pre60["cf4"], dps + 8), mp.nstr(pre60["db3"], dps + 8)]
        p2_60_strs = [mp.nstr(x, dps + 8) for x in ctx["p2_mp"]]
        p4_60_strs = [mp.nstr(x, dps + 8) for x in ctx["p4_mp"]]

        # Sort descending by J & deal round-robin to avoid worker stragglers
        sorted_jobs = sorted(stage2_jobs, key=lambda t: t[1], reverse=True)
        n_chunks = min(6, len(sorted_jobs))
        chunks = [sorted_jobs[i::n_chunks] for i in range(n_chunks)]
        chunk_payloads = [
            {
                "mode": ctx["mode"],
                "dps": dps,
                "nq": ctx["nq"],
                "p2_35": p2_35_strs,
                "p4_35": p4_35_strs,
                "W35": W35_strs,
                "sc35": sc35_strs,
                "p2_60": p2_60_strs,
                "p4_60": p4_60_strs,
                "W60": W60_strs,
                "sc60": sc60_strs,
                "jobs": ch_jobs,
            }
            for ch_jobs in chunks
        ]
        if pool is not None and n_chunks > 1:
            refined_nested = list(pool.map(_refine_min_chunk_mp, chunk_payloads))
        elif len(stage2_jobs) >= 4 and n_chunks > 1:
            spawn_ctx = multiprocessing.get_context("spawn")
            with ProcessPoolExecutor(max_workers=n_chunks, mp_context=spawn_ctx) as tmp_pool:
                refined_nested = list(tmp_pool.map(_refine_min_chunk_mp, chunk_payloads))
        else:
            refined_nested = [_refine_min_chunk_mp(p) for p in chunk_payloads]

        refined_all = [rec for sub in refined_nested for rec in sub]
        # Process threshold candidates first per (ch, J), then ascending m2, deduplicating within 1e-3
        refined_all.sort(key=lambda r: (r["channel"], r["J"], not r["is_threshold"], r["m2"]))
        found_by_chJ: Dict[Tuple[str, int], List[float]] = {}
        for rec in refined_all:
            ch, J, m2_v = rec["channel"], int(rec["J"]), float(rec["m2"])
            _, nrm_arr = _eval_batch_1ch_f64(ch, np.array([m2_v]), J)
            val_mp = float(rec["dot_60"]) / float(nrm_arr[0])
            if rec["is_threshold"]:
                if abs(val_mp) >= tol_cand:
                    continue
            else:
                if val_mp > tol_cand:
                    continue
            seen = found_by_chJ.setdefault((ch, J), [])
            if any(abs(m2_v - fm) / max(1.0, m2_v) <= 1e-3 for fm in seen):
                continue
            seen.append(m2_v)
            zeros.append({
                "channel": ch,
                "J": J,
                "m2": m2_v,
                "val_mp": val_mp,
                "is_negative_dip": bool(val_mp < 0.0),
                "is_threshold": bool(rec["is_threshold"]),
                "theta_null_deg": rec["theta_null_deg"],
            })

    # Impact-parameter dual profile at float64 (normalized consistently with ctx["psd_norms"])
    b_prof_out: Dict[str, Any] = {}
    b_zeros: List[Dict[str, Any]] = []
    if store_profiles:
        b_arr = np.unique(np.concatenate([np.linspace(0.0, 25.0, 80), np.linspace(25.0, 120.0, 60), np.geomspace(120.0, 500.0, 40)]))
        from scipy.special import j0 as sp_j0, jv as sp_jv
        J0_mat = sp_j0(b_arr[:, None] * ctx["p_fine_f"][None, :])
        J4_mat = sp_jv(4, b_arr[:, None] * ctx["p_fine_f"][None, :])
        J8_mat = sp_jv(8, b_arr[:, None] * ctx["p_fine_f"][None, :])
        p4ff = ctx["p_fine_f"] ** 4
        Mb1 = (J0_mat * ctx["meas_fine_f"][None, :]) @ ctx["Phi_base_fine_f"].T
        Mb2 = (J8_mat * (2.0 / (p4ff * p4ff))[None, :] * ctx["meas_fine_f"][None, :]) @ ctx["Phi_p9_fine_f"].T
        Mb3 = (J4_mat * (2.0 / p4ff)[None, :] * ctx["meas_fine_f"][None, :]) @ ctx["Phi_p5_fine_f"].T
        Mb4 = 2.0 * Mb1
        sl = ctx["sl"]
        c1v = c_np[sl["c1"]]; c2v = c_np[sl["c2"]]; c3v = c_np[sl["c3"]]; c4v = c_np[sl["c4"]]
        A_b = Mb1 @ c1v + Mb4 @ c4v
        B_b = Mb1 @ c1v + Mb2 @ c2v
        C_b = Mb3 @ c3v
        nrm_2x2 = np.maximum.reduce([
            np.linalg.norm(np.hstack([Mb1, Mb4]), axis=1),
            np.linalg.norm(np.hstack([Mb1, Mb2]), axis=1),
            np.linalg.norm(Mb3, axis=1),
            np.full(len(b_arr), 1e-12),
        ])
        lam_b = 0.5 * (A_b + B_b - np.sqrt((A_b - B_b) ** 2 + C_b * C_b)) / nrm_2x2
        b0m = (Mb1 @ c1v - Mb4 @ c4v) / np.maximum(np.linalg.norm(np.hstack([Mb1, Mb4]), axis=1), 1e-12)
        b4m = (Mb1 @ c1v - Mb2 @ c2v) / np.maximum(np.linalg.norm(np.hstack([Mb1, Mb2]), axis=1), 1e-12)
        for ch_b, arr_b in (("b_2x2", lam_b), ("b_0-", b0m), ("b_4-", b4m)):
            for i_b in range(1, len(b_arr) - 1):
                if arr_b[i_b] <= arr_b[i_b - 1] and arr_b[i_b] <= arr_b[i_b + 1] and arr_b[i_b] < 5e-4:
                    b_zeros.append({"channel": ch_b, "b": float(b_arr[i_b]), "val_f64": float(arr_b[i_b])})
        b_prof_out = {"b": b_arr.tolist(), "lam_2x2": lam_b.tolist(), "val_0m": b0m.tolist(), "val_4m": b4m.tolist(), "b_zeros": b_zeros}

    zeros.sort(key=lambda z: (z["J"], z["m2"]))
    return {"zeros": zeros, "b_zeros": b_zeros, "profiles_m2": profiles_out, "profiles_b": b_prof_out}


# ---------------------------------------------------------------------------
# Quantitative Classification & Budget Analysis (Deliverable 3)
# ---------------------------------------------------------------------------


def classify_extremal_spectrum(
    ctx: Dict[str, Any],
    primal: Dict[str, Any],
    dual_zeros: Dict[str, Any],
    res: Dict[str, Any],
) -> Dict[str, Any]:
    """Compute threshold/eikonal budgets, Regge trajectory fits, & match metrics."""
    states = primal["all_states"]
    clusters = primal["clusters"]
    total_wt = primal["total_norm_weight"]
    g0 = max(1e-12, abs(res["g0"]))
    a3sq_val = float(res.get("a3_sq", 0.0))
    has_a3sq = a3sq_val > 1e-6

    def _bucket(st: Dict[str, Any]) -> str:
        rg = st["regime"]
        if rg == "discrete":
            return "threshold_m2_lt_1p25" if st["m2"] < 1.25 else "intermediate_m2"
        if rg in ("r2", "b_space") or st["channel"].startswith("binf") or st["channel"].startswith("ray_Jinf"):
            return "large_b_eikonal"
        return "forward_asymptotic"

    buckets = ("threshold_m2_lt_1p25", "intermediate_m2", "large_b_eikonal", "forward_asymptotic")
    wt_bud = {b: 0.0 for b in buckets}
    pole_bud = {b: 0.0 for b in buckets}
    g0_bud = {b: 0.0 for b in buckets}
    db3_raw_bud = {b: 0.0 for b in buckets}
    wt_lt1p05 = 0.0
    wt_lt1p25 = 0.0
    wt_lt2p0 = 0.0

    for st in states:
        bk = _bucket(st)
        wt_bud[bk] += st["weight_frac"]
        pole_bud[bk] += st["pole_share"]
        g0_bud[bk] += st["cf3_contrib"] / g0
        db3_raw_bud[bk] += st["db3_contrib"]
        if st["regime"] == "discrete":
            if st["m2"] < 1.05:
                wt_lt1p05 += st["weight_frac"]
            if st["m2"] < 1.25:
                wt_lt1p25 += st["weight_frac"]
            if st["m2"] < 2.0:
                wt_lt2p0 += st["weight_frac"]
    db3_bud = {b: db3_raw_bud[b] / a3sq_val for b in buckets} if has_a3sq else None

    # Discrete sector share + Primal <-> dual zero cross-match among active pole/discrete clusters
    max_disc_wt = max((c["weight_norm"] for c in clusters), default=1.0)
    disc_wt_tot = max(1e-30, sum(c["weight_norm"] for c in clusters))
    disc_wt_lt1p25 = sum(c["weight_norm"] for c in clusters if c["m2_peak"] < 1.25) / disc_wt_tot
    sig_clusters = [c for c in clusters if abs(c["pole_share"]) >= 1e-3 or c["weight_norm"] >= 1e-2 * max_disc_wt]
    zlist = dual_zeros["zeros"]
    n_matched = 0
    for c in sig_clusters:
        ch = c["channel"]; J = c["J"]; m2p = c["m2_peak"]
        ok = any(z["channel"] == ch and z["J"] == J and abs(z["m2"] - m2p) / max(1.0, m2p) <= 0.16 for z in zlist)
        if ok:
            n_matched += 1
    match_frac = float(n_matched / len(sig_clusters)) if sig_clusters else 0.0

    # Leading Regge curve J(m2_dom) across discrete J >= 2
    by_J: Dict[int, List[Dict[str, Any]]] = {}
    for c in clusters:
        if c["J"] >= 2 and (abs(c["pole_share"]) >= 5e-4 or c["weight_norm"] >= 5e-3 * max_disc_wt):
            by_J.setdefault(c["J"], []).append(c)

    regge_pts: List[Dict[str, Any]] = []
    for J in sorted(by_J.keys()):
        dom = max(by_J[J], key=lambda c: (abs(c["pole_share"]), c["weight_norm"]))
        regge_pts.append({"J": J, "m2_dom": dom["m2_peak"], "channel": dom["channel"], "weight_frac": dom["weight_frac"], "pole_share": dom["pole_share"], "b_eff": dom["b_eff"]})

    linear_fit = None
    power_fit = None
    b_eff_stats = None
    if len(regge_pts) >= 3:
        m2s = np.array([p["m2_dom"] for p in regge_pts])
        Js = np.array([float(p["J"]) for p in regge_pts])
        # Linear J = a0 + ap * m^2
        if float(np.std(m2s)) > 1e-6:
            X1 = np.vstack([np.ones_like(m2s), m2s]).T
            beta1, _, _, _ = np.linalg.lstsq(X1, Js, rcond=None)
            pred1 = X1 @ beta1
            ss_tot = float(np.sum((Js - np.mean(Js)) ** 2))
            r2_lin = float(1.0 - np.sum((Js - pred1) ** 2) / max(1e-12, ss_tot))
            linear_fit = {"alpha_0": float(beta1[0]), "alpha_prime": float(beta1[1]), "r2": r2_lin}
            # Power-law log(J) = log(c) + gamma * log(m2)
            lm = np.log(np.maximum(m2s, 1.0001)); lj = np.log(Js)
            if float(np.std(lm)) > 1e-6:
                X2 = np.vstack([np.ones_like(lm), lm]).T
                beta2, _, _, _ = np.linalg.lstsq(X2, lj, rcond=None)
                pred2 = X2 @ beta2
                ss_tot_l = float(np.sum((lj - np.mean(lj)) ** 2))
                r2_pow = float(1.0 - np.sum((lj - pred2) ** 2) / max(1e-12, ss_tot_l))
                power_fit = {"coeff": float(math.exp(beta2[0])), "gamma": float(beta2[1]), "r2": r2_pow}
        beffs = np.array([p["b_eff"] for p in regge_pts])
        b_eff_stats = {
            "median": float(np.median(beffs)),
            "iqr": float(np.percentile(beffs, 75) - np.percentile(beffs, 25)),
            "min": float(np.min(beffs)),
            "max": float(np.max(beffs)),
        }

    # Automated classification verdict based on quantitative metrics
    f_lb = pole_bud["large_b_eikonal"]
    f_th_pole = pole_bud["threshold_m2_lt_1p25"]
    g_pow = power_fit["gamma"] if power_fit else None
    r2_l = linear_fit["r2"] if linear_fit else 0.0
    if wt_lt1p25 > 0.60 or f_th_pole > 0.60:
        verdict = "threshold_pileup"
    elif g_pow is not None and abs(g_pow - 0.5) < 0.25 and f_lb > 0.25 and (r2_l < 0.85 or power_fit["r2"] >= r2_l - 0.02):
        verdict = "fixed_b_eikonal_plus_threshold"
    elif r2_l > 0.90 and g_pow is not None and g_pow > 0.75 and wt_lt1p25 < 0.25:
        verdict = "linear_regge_like"
    elif f_th_pole > 0.20 and f_lb > 0.20:
        verdict = "hybrid_threshold_plus_fixed_b_eikonal"
    else:
        verdict = "dispersive_continuum_plus_threshold_accumulation"

    return {
        "verdict": verdict,
        "f_thresh_1p05_wt": float(wt_lt1p05),
        "f_thresh_1p25_wt": float(wt_lt1p25),
        "f_thresh_2p00_wt": float(wt_lt2p0),
        "f_thresh_1p25_disc_wt": float(disc_wt_lt1p25),
        "f_thresh_1p25_pole": float(pole_bud["threshold_m2_lt_1p25"]),
        "weight_budget": wt_bud,
        "pole_budget": pole_bud,
        "g0_budget": g0_bud,
        "a3sq_budget": db3_bud,
        "db3_raw_budget": db3_raw_bud,
        "primal_dual_match_frac": match_frac,
        "n_sig_clusters": len(sig_clusters),
        "n_dual_zeros": len(zlist),
        "regge_pts": regge_pts,
        "linear_regge_fit": linear_fit,
        "power_regge_fit": power_fit,
        "b_eff_stats": b_eff_stats,
    }


def _compact_corner_record(res: Dict[str, Any], primal: Dict[str, Any], dual_z: Dict[str, Any], cls: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "status": res["status"],
        "objective": res["objective"],
        "corner": res["corner"],
        "exclusion": res.get("exclusion"),
        "g0": res["g0"],
        "f0": res["f0"],
        "a3": res["a3"],
        "a3_sq": res["a3_sq"],
        "db3_rel_err": res.get("db3_rel_err", 0.0),
        "dual_val": res["dual_val"],
        "rel_dual_gap": res["rel_dual_gap"],
        "min_eig_f64": res["min_eig_f64"],
        "n_cuts_added": res.get("n_cuts_added", 0),
        "mp_audit": res.get("mp_audit"),
        "n_active_states": primal["n_active_states"],
        "n_clusters": primal["n_clusters"],
        "top_clusters": primal["clusters"][:30],
        "b_states_top": primal["b_states_top"][:10],
        "r2_states_top": primal["r2_states_top"][:10],
        "asym_states": primal["asym_states"],
        "efm_zeros_mp": dual_z["zeros"],
        "b_zeros": dual_z.get("b_zeros", []),
        "profiles_m2": dual_z.get("profiles_m2", {}),
        "profiles_b": dual_z.get("profiles_b", {}),
        "classification": cls,
    }


# ---------------------------------------------------------------------------
# Main Runner (Parts 1, 2, 3 with Incremental Persistence)
# ---------------------------------------------------------------------------


def main() -> None:
    t_start = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    m2_cut_scan = np.geomspace(1.005, 180.0, 72)

    results: Dict[str, Any] = {
        "metadata": {
            "p_ir": 0.01,
            "units": "8*pi*G=1, M_gap=1",
            "prior_5706406_exp1a_pmax085_R10": {
                "g0_max_std": 963.064,
                "a3sq_max_std": 21.723,
                "a3sq_max_pg_gap4": 9.379,
                "a3sq_max_no_j0": 5.355,
                "f0_max_std": 320.311,
            },
            "prior_5706406_exp1b_k_zero_drift_R10": {
                "k_zero_1_g0": 7.084, "k_zero_2_g0": 18.671, "k_zero_3_g0": 35.815,
                "k_zero_1_f0": 2.822, "k_zero_2_f0": 5.963, "k_zero_3_f0": 9.463,
            },
            "lit_2201_06602_susy_pmax0995_pir001": {
                "eq_4_5_analytic": 43.144, "lp_pmax085_R10": 43.739, "lp_pmax0995_R10": 35.640,
            },
        },
        "part1_zero_truncation_and_islands": {},
        "part2_extremal_spectra": {},
        "part2b_mesh_refinement": {},
        "part2c_exclusion_carving": {},
        "part3_classification_summary": {},
    }

    def _save() -> None:
        results["metadata"]["elapsed_sec"] = round(time.time() - t_start, 2)
        OUT_JSON.write_text(json.dumps(results, indent=2))

    # =========================================================================
    # PART 1: p_max=0.85 -> 0.995 sweeps across SUSY, MHV, Coupled + 2D Islands
    # =========================================================================
    print("\n=== PART 1: p_max=0.85 -> 0.995 Sweeps & Non-SUSY 2D Islands ===", flush=True)
    p1: Dict[str, Any] = {"pmax_sweeps": {}, "benchmark_containment": {}, "islands_a3sq_g0_R10": {}, "islands_f0_g0_R10": {}}

    # 1A. SUSY baseline & MHV sweeps (pmax in 0.85, 0.995; R in 8, 10, 12)
    for pmax in (0.85, 0.995):
        pk = f"pmax_{pmax:.3f}".replace(".", "p")
        p1["pmax_sweeps"][pk] = {"susy": {}, "mhv": {}, "coupled": {}}
        R_list = (10,) if pmax == 0.85 else (8, 10, 12)
        for R in R_list:
            rk = f"R{R}"
            # SUSY
            ctx_s = build_context(mode=MODE_SUSY, R=R, p_max_f=pmax, p_ir_f=0.01)
            r_s_std = solve_lp_highs(ctx_s, "g0_max", corner="std")
            r_s_noj0 = solve_lp_highs(ctx_s, "g0_max", corner="no_j0")
            p1["pmax_sweeps"][pk]["susy"][rk] = {
                "g0_max_std": r_s_std["g0"], "g0_max_no_j0": r_s_noj0["g0"],
                "rel_gap": r_s_std["rel_dual_gap"], "min_eig_f64": r_s_std["min_eig_f64"],
            }
            print(f"[SUSY {pk} {rk}] g0_std={r_s_std['g0']:.4f}, g0_noj0={r_s_noj0['g0']:.4f}", flush=True)

            # MHV exact (zero truncation)
            ctx_m = build_context(mode=MODE_MHV, R=R, p_max_f=pmax, p_ir_f=0.01)
            m_std = solve_lp_highs(ctx_m, "g0_max", a3=0.0, corner="std")
            m_a3_std = solve_lp_highs(ctx_m, "a3sq_max", corner="std")
            m_a3_gap4 = solve_lp_highs(ctx_m, "a3sq_max", corner="pg_gap4")
            m_a3_noj0 = solve_lp_highs(ctx_m, "a3sq_max", corner="no_j0")
            m_f0_std = solve_lp_highs(ctx_m, "f0_max", a3=0.0, corner="std")
            p1["pmax_sweeps"][pk]["mhv"][rk] = {
                "g0_max_a3_0": m_std["g0"], "a3sq_max_std": m_a3_std["a3_sq"],
                "a3sq_max_pg_gap4": m_a3_gap4["a3_sq"], "a3sq_max_no_j0": m_a3_noj0["a3_sq"],
                "f0_max_a3_0": m_f0_std["f0"],
            }
            print(
                f"[MHV {pk} {rk}] g0={m_std['g0']:.4f} f0={m_f0_std['f0']:.4f} "
                f"a3^2(std/gap4/noj0)=({m_a3_std['a3_sq']:.4f}/{m_a3_gap4['a3_sq']:.4f}/{m_a3_noj0['a3_sq']:.4f})",
                flush=True,
            )

    # Build coupled contexts once for pmax=0.85 R=10 and pmax=0.995 R in (8, 10, 12)
    ctx_c_085_R10 = build_context(mode=MODE_COUPLED, R=10, p_max_f=0.85, p_ir_f=0.01)
    coupled_ctxs: Dict[int, Dict[str, Any]] = {}
    for R in (8, 10, 12):
        coupled_ctxs[R] = build_context(mode=MODE_COUPLED, R=R, p_max_f=0.995, p_ir_f=0.01)

    ctx10 = coupled_ctxs[10]
    spawn_ctx = multiprocessing.get_context("spawn")

    # Helper converting parallel pure-numpy solution -> full audited + cut-checked corner dict
    def _finish_corner_from_raw(
        ctx: Dict[str, Any],
        corner: str,
        objective: str,
        raw_sol: Dict[str, Any],
        a3_hint: Optional[float] = None,
        audit_mp: bool = True,
        check_cuts: bool = True,
    ) -> Dict[str, Any]:
        db3_gate: Optional[float] = 0.015 if ctx["nvar"] <= 66 else None
        a3_base = float(raw_sol.get("a3", a3_hint if a3_hint is not None else 0.0))
        if (not raw_sol["feasible"]) or (db3_gate is not None and raw_sol.get("db3_rel_err", 0.0) > db3_gate):
            attempts = [(eps, db3_gate) for eps in (2e-3, 5e-3, 1.5e-2, 3e-2)] + [(3e-2, None), (0.0, None)]
            for eps, gate in attempts:
                a3_try = max(0.0, a3_base - eps) if eps > 0.0 else 0.0
                r_try = solve_coupled_socp_clarabel(
                    ctx,
                    objective=objective,
                    a3=a3_try,
                    corner=corner,
                    max_cuts=(1 if check_cuts else 0),
                    m2_scan=(m2_cut_scan if check_cuts else None),
                    audit_mp=audit_mp,
                    max_db3_err=gate,
                )
                if r_try["feasible"]:
                    return r_try
            return solve_coupled_socp_clarabel(
                ctx, objective=objective, a3=0.0, corner=corner, max_cuts=0, audit_mp=audit_mp
            )
        sc_m, psd_m = build_corner_masks(ctx, corner)
        M_sc_act = ctx["M_sc_raw"][sc_m]
        sc_metas_act = [m for k, m in enumerate(ctx["sc_metas"]) if sc_m[k]]
        M_0p_act = ctx["M_0p_raw"][psd_m]
        M_4p_act = ctx["M_4p_raw"][psd_m]
        M_04_act = ctx["M_04_raw"][psd_m]
        psd_metas_act = [m for k, m in enumerate(ctx["psd_metas"]) if psd_m[k]]
        sc_norms_act = np.maximum(np.linalg.norm(M_sc_act, axis=1), 1e-12)
        n_psd = len(M_0p_act)
        psd_norms_act = (
            np.maximum.reduce([
                np.linalg.norm(M_0p_act, axis=1), np.linalg.norm(M_4p_act, axis=1),
                np.linalg.norm(M_04_act, axis=1), np.full(n_psd, 1e-12),
            ])
            if n_psd else np.zeros(0)
        )
        c_raw, f64_stats = _orient_dual(
            raw_sol["y_s"], raw_sol["inv_c"], M_sc_act, sc_norms_act, M_0p_act, M_4p_act, M_04_act, psd_norms_act
        )
        # Check out-of-grid cutting planes ONCE; re-solve with max_cuts=1 only if violation < -5e-5
        if check_cuts:
            ssc, sscm, s0p, s4p, s04, _ = ctx["eval_batch_f64"](m2_cut_scan, ctx["j_even"], ctx["j_odd"], apply_j0_gap=True)
            need_cuts = False
            if len(ssc):
                nrm_c = np.maximum(np.linalg.norm(ssc, axis=1), 1e-12)
                vals_c = (ssc @ c_raw) / nrm_c
                for ib_c, vc in enumerate(vals_c):
                    if vc < -5e-5:
                        mb = sscm[ib_c]
                        if corner == "pg_gap4" and mb[0] in ("h0+", "h0-") and mb[2] == 0 and mb[1] < 4.0 - 1e-9:
                            continue
                        if corner == "no_j0" and mb[0] in ("h0+", "h0-") and mb[2] == 0:
                            continue
                        need_cuts = True
                        break
            if (not need_cuts) and len(s0p):
                nrm_p = np.maximum.reduce([np.linalg.norm(s0p, axis=1), np.linalg.norm(s4p, axis=1), np.linalg.norm(s04, axis=1), np.full(len(s0p), 1e-12)])
                Ac = s0p @ c_raw; Bc = s4p @ c_raw; C2c = s04 @ c_raw
                if float(np.min(0.5 * (Ac + Bc - np.sqrt((Ac - Bc) ** 2 + C2c * C2c)) / nrm_p)) < -5e-5:
                    need_cuts = True
            if need_cuts:
                attempts = [(eps, db3_gate) for eps in (0.0, 2e-3, 5e-3, 1.5e-2, 3e-2)] + [(3e-2, None)]
                for eps, gate in attempts:
                    r_try = solve_coupled_socp_clarabel(
                        ctx,
                        objective=objective,
                        a3=max(0.0, a3_base - eps),
                        corner=corner,
                        max_cuts=1,
                        m2_scan=m2_cut_scan,
                        audit_mp=audit_mp,
                        max_db3_err=gate,
                    )
                    if r_try["feasible"]:
                        return r_try
        rhs_const = ctx["v_pole_f"] + raw_sol["a3"] * ctx["v_a3_f"] + raw_sol["a3_sq"] * ctx["v_a3sq_f"]
        t_vec = ctx["v_g0_f"] if objective in ("g0_max", "g0_min") else ctx["v_f0_f"]
        denom = float(c_raw @ t_vec)
        dual_val = float(-(c_raw @ rhs_const) / denom) if abs(denom) > 1e-18 else float("nan")
        rel_dual_gap = abs(raw_sol["obj_val"] - dual_val) / max(1.0, abs(raw_sol["obj_val"])) if not math.isnan(dual_val) else float("nan")
        mp_audit = (
            eval_active_mp_critical(
                ctx, c_raw, sc_metas_act, M_sc_act, sc_norms_act, psd_metas_act, M_0p_act, M_4p_act, M_04_act, psd_norms_act
            )
            if audit_mp
            else None
        )
        return {
            "status": raw_sol["status"], "feasible": True, "objective": objective, "corner": corner, "exclusion": None,
            "g0": raw_sol["g0"], "f0": raw_sol["f0"], "a3": raw_sol["a3"], "a3_sq": raw_sol["a3_sq"],
            "db3_rel_err": raw_sol.get("db3_rel_err", 0.0),
            "obj_val": raw_sol["obj_val"], "dual_val": dual_val, "rel_dual_gap": rel_dual_gap,
            "min_eig_f64": f64_stats["min_eig_f64"], "n_cuts_added": 0, "mp_audit": mp_audit,
            "c_raw": c_raw, "w_raw": raw_sol["w_raw"], "u_raw": raw_sol["u_raw"], "v_raw": raw_sol["v_raw"], "r_raw": raw_sol["r_raw"],
            "active_sc_metas": sc_metas_act, "active_psd_metas": psd_metas_act,
            "active_M_sc_raw": M_sc_act, "active_M_0p_raw": M_0p_act, "active_M_4p_raw": M_4p_act, "active_M_04_raw": M_04_act,
            "active_sc_norms": sc_norms_act, "active_psd_norms": psd_norms_act,
        }

    with ProcessPoolExecutor(max_workers=6, mp_context=spawn_ctx) as pool:
        # Coupled pmax=0.85 R=10 sweep (parallelized)
        eqs_85_corners: Dict[str, Dict[str, Any]] = {}
        for corner in ("std", "pg_gap4", "no_j0"):
            sc_m, psd_m = build_corner_masks(ctx_c_085_R10, corner)
            eqs_85_corners[corner] = equilibrate_system(
                ctx_c_085_R10,
                M_sc_raw_in=ctx_c_085_R10["M_sc_raw"][sc_m],
                M_0p_raw_in=ctx_c_085_R10["M_0p_raw"][psd_m],
                M_4p_raw_in=ctx_c_085_R10["M_4p_raw"][psd_m],
                M_04_raw_in=ctx_c_085_R10["M_04_raw"][psd_m],
            )
        f85_g0 = pool.submit(_solve_clarabel_pure_np, _pack_eqs_payload(eqs_85_corners["std"], "g0_max", a3=0.0, meta_tag="85_g0"))
        f85_f0 = pool.submit(_solve_clarabel_pure_np, _pack_eqs_payload(eqs_85_corners["std"], "f0_max", a3=0.0, meta_tag="85_f0"))
        f85_a3_list = [pool.submit(_solve_a3_max_worker, (eqs_85_corners[c], c)) for c in ("std", "pg_gap4", "no_j0")]
        a3_85_map = {f.result()["tag"]: float(f.result()["a3_max"]) for f in f85_a3_list}
        f85_a3_std_c = pool.submit(
            _solve_clarabel_pure_np,
            _pack_eqs_payload(eqs_85_corners["std"], "g0_max", a3=max(0.0, a3_85_map["std"] - 2e-3), meta_tag="85_a3_std"),
        )
        r_c85_g0 = _finish_corner_from_raw(ctx_c_085_R10, "std", "g0_max", f85_g0.result(), audit_mp=False, check_cuts=True)
        r_c85_f0 = _finish_corner_from_raw(ctx_c_085_R10, "std", "f0_max", f85_f0.result(), audit_mp=False, check_cuts=True)
        a3_85_std = a3_85_map["std"]
        r_c85_a3_std = _finish_corner_from_raw(
            ctx_c_085_R10, "std", "g0_max", f85_a3_std_c.result(), a3_hint=max(0.0, a3_85_std - 2e-3), audit_mp=False, check_cuts=True
        )
        eff_85_std = a3_85_std if abs(r_c85_a3_std["a3"] - a3_85_std) <= 2.5e-3 else r_c85_a3_std["a3"]
        a3_85_gap4 = a3_85_map["pg_gap4"]
        a3_85_noj0 = a3_85_map["no_j0"]
        p1["pmax_sweeps"]["pmax_0p850"]["coupled"]["R10"] = {
            "g0_max_a3_0_std": r_c85_g0["g0"], "f0_max_a3_0_std": r_c85_f0["f0"],
            "a3_max_std": eff_85_std, "a3sq_max_std": eff_85_std ** 2,
            "a3sq_max_pg_gap4": a3_85_gap4 ** 2, "a3sq_max_no_j0": a3_85_noj0 ** 2,
        }
        print(f"[COUPLED pmax=0.85 R10] g0={r_c85_g0['g0']:.4f} f0={r_c85_f0['f0']:.4f} a3sq={eff_85_std**2:.4f} -> {a3_85_gap4**2:.4f} -> {a3_85_noj0**2:.4f}", flush=True)

        # Benchmark containment at R=10, p_max=0.995
        eqs_R10_corners: Dict[str, Dict[str, Any]] = {}
        for corner in ("std", "pg_gap4", "no_j0"):
            sc_m, psd_m = build_corner_masks(ctx10, corner)
            eqs_R10_corners[corner] = equilibrate_system(
                ctx10,
                M_sc_raw_in=ctx10["M_sc_raw"][sc_m],
                M_0p_raw_in=ctx10["M_0p_raw"][psd_m],
                M_4p_raw_in=ctx10["M_4p_raw"][psd_m],
                M_04_raw_in=ctx10["M_04_raw"][psd_m],
            )

        vs_g0 = float(2 * mp.zeta(3))
        hs_g0 = float(2 * mp.zeta(3) + 1)
        bs_g0 = float(2 * mp.zeta(3) + 3)
        bench_models = (
            ("typeII_VS", 0.0, 0.0, vs_g0),
            ("heterotic_a3_0", 0.0, 0.0, hs_g0),
            ("bosonic_tach_sub", 1.0, 0.0, bs_g0),
        )
        bench_jobs = [
            _pack_eqs_payload(eqs_R10_corners[c], "feasibility", a3=a3v, g0_fixed=g0v, f0_fixed=f0v, meta_tag=(tag, c))
            for tag, a3v, f0v, g0v in bench_models
            for c in ("std", "pg_gap4", "no_j0")
        ]
        res_bench = list(pool.map(_solve_clarabel_pure_np, bench_jobs))
        bench_map = {r["meta_tag"]: r["feasible"] for r in res_bench}
        for tag, a3v, f0v, g0v in bench_models:
            p1["benchmark_containment"][tag] = {
                "g0": g0v, "a3": a3v, "f0": f0v,
                "feasible_std": bench_map[(tag, "std")],
                "feasible_pg_gap4": bench_map[(tag, "pg_gap4")],
                "feasible_no_j0": bench_map[(tag, "no_j0")],
            }

        # Lower & upper 2D (a3^2, g0) islands across corners at R=10, p_max=0.995
        res_a3_r10 = list(pool.map(_solve_a3_max_worker, [(eqs_R10_corners[c], c) for c in ("std", "pg_gap4", "no_j0")]))
        a3_max_R10: Dict[str, float] = {r["tag"]: float(r["a3_max"]) for r in res_a3_r10}
        a3_corner_jobs = [
            _pack_eqs_payload(eqs_R10_corners[c], "g0_max", a3=max(0.0, a3_max_R10[c] - 2e-3), meta_tag=c)
            for c in ("std", "pg_gap4", "no_j0")
        ]
        island_a3_jobs: List[Dict[str, Any]] = []
        grid_a3_by_corner: Dict[str, np.ndarray] = {}
        for corner in ("std", "pg_gap4", "no_j0"):
            grid_a3 = np.linspace(0.0, 0.995 * a3_max_R10[corner], 8)
            grid_a3_by_corner[corner] = grid_a3
            eqs_c = eqs_R10_corners[corner]
            for idx_s, av in enumerate(grid_a3):
                island_a3_jobs.append(_pack_eqs_payload(eqs_c, "g0_max", a3=float(av), meta_tag=("a3_isl", corner, idx_s, "max")))
                island_a3_jobs.append(_pack_eqs_payload(eqs_c, "g0_min", a3=float(av), meta_tag=("a3_isl", corner, idx_s, "min")))

        res_isl_a3 = list(pool.map(_solve_clarabel_pure_np, a3_corner_jobs + island_a3_jobs))
        a3_raw_r10 = {r["meta_tag"]: r for r in res_isl_a3[:3]}
        isl_a3_lookup = {r["meta_tag"]: r for r in res_isl_a3[3:]}
        for corner in ("std", "pg_gap4", "no_j0"):
            grid_a3 = grid_a3_by_corner[corner]
            pts = []
            for idx_s, av in enumerate(grid_a3):
                ru = isl_a3_lookup[("a3_isl", corner, idx_s, "max")]
                rl = isl_a3_lookup[("a3_isl", corner, idx_s, "min")]
                pts.append({
                    "a3": float(av), "a3_sq": float(av * av),
                    "g0_max": ru["g0"] if ru["feasible"] else None,
                    "g0_min": rl["g0"] if rl["feasible"] else None,
                    "f0_at_g0max": ru["f0"] if ru["feasible"] else None,
                })
            a3m = a3_max_R10[corner]
            p1["islands_a3sq_g0_R10"][corner] = {"a3_max": a3m, "a3_sq_max": a3m * a3m, "slices": pts}
            print(f"[ISLAND (a3^2, g0) R10 {corner}] a3_max={a3m:.4f} (a3^2={a3m**2:.4f}), g0_max(0)={pts[0]['g0_max']:.4f}, g0_min(a3_max)={pts[-1]['g0_min']:.4f}", flush=True)

        # 2D (f0, g0) islands at a3=0 and a3=0.5*a3_max(std) at R=10, p_max=0.995
        eqs_std10 = eqs_R10_corners["std"]
        f0_edge_jobs = [
            _pack_eqs_payload(eqs_std10, obj, a3=av, meta_tag=(tag, obj))
            for tag, av in (("a3_0", 0.0), ("a3_half", 0.5 * a3_max_R10["std"]))
            for obj in ("f0_max", "f0_min")
        ]
        res_f0_edges = list(pool.map(_solve_clarabel_pure_np, f0_edge_jobs))
        f0_edge_map = {r["meta_tag"]: r["f0"] for r in res_f0_edges}

        f0_jobs: List[Dict[str, Any]] = []
        f0_meta_grid: Dict[str, Tuple[float, float, float, np.ndarray]] = {}
        for tag, av in (("a3_0", 0.0), ("a3_half", 0.5 * a3_max_R10["std"])):
            fmin_v, fmax_v = f0_edge_map[(tag, "f0_min")], f0_edge_map[(tag, "f0_max")]
            f0_vals = np.linspace(0.98 * fmin_v, 0.98 * fmax_v, 7)
            f0_meta_grid[tag] = (av, fmin_v, fmax_v, f0_vals)
            for idx_f, fv in enumerate(f0_vals):
                f0_jobs.append(_pack_eqs_payload(eqs_std10, "g0_max", a3=av, f0_fixed=float(fv), meta_tag=("f0_isl", tag, idx_f, "max")))
                f0_jobs.append(_pack_eqs_payload(eqs_std10, "g0_min", a3=av, f0_fixed=float(fv), meta_tag=("f0_isl", tag, idx_f, "min")))

        res_isl_f0 = list(pool.map(_solve_clarabel_pure_np, f0_jobs))
        isl_f0_lookup = {r["meta_tag"]: r for r in res_isl_f0}
        for tag in ("a3_0", "a3_half"):
            av, fmin_v, fmax_v, f0_vals = f0_meta_grid[tag]
            fpts = []
            for idx_f, fv in enumerate(f0_vals):
                ru = isl_f0_lookup[("f0_isl", tag, idx_f, "max")]
                rl = isl_f0_lookup[("f0_isl", tag, idx_f, "min")]
                fpts.append({
                    "f0": float(fv),
                    "g0_max": ru["g0"] if ru["feasible"] else None,
                    "g0_min": rl["g0"] if rl["feasible"] else None,
                })
            p1["islands_f0_g0_R10"][tag] = {"a3": av, "f0_min": fmin_v, "f0_max": fmax_v, "slices": fpts}
            print(f"[ISLAND (f0, g0) R10 {tag}] f0 in [{fmin_v:.4f}, {fmax_v:.4f}]", flush=True)

        results["part1_zero_truncation_and_islands"] = p1
        _save()

        # =========================================================================
        # PART 2: Exact Extremal Spectrum Extraction Across R in {8, 10, 12}
        # =========================================================================
        print("\n=== PART 2: Primal + Dual Continuous Extremal Spectra (R=8, 10, 12) ===", flush=True)
        p2: Dict[str, Any] = {}
        p3_summary: Dict[str, Any] = {}

        for R in (8, 10, 12):
            rk = f"R{R}"
            ctx = coupled_ctxs[R]
            p2[rk] = {}
            p3_summary[rk] = {}
            sweep_rec: Dict[str, Any] = {}

            eqs_R: Dict[str, Dict[str, Any]] = {}
            for corner in ("std", "pg_gap4", "no_j0"):
                if R == 10:
                    eqs_R[corner] = eqs_R10_corners[corner]
                else:
                    sc_m, psd_m = build_corner_masks(ctx, corner)
                    eqs_R[corner] = equilibrate_system(
                        ctx,
                        M_sc_raw_in=ctx["M_sc_raw"][sc_m],
                        M_0p_raw_in=ctx["M_0p_raw"][psd_m],
                        M_4p_raw_in=ctx["M_4p_raw"][psd_m],
                        M_04_raw_in=ctx["M_04_raw"][psd_m],
                    )

            jobs_fixed = [
                _pack_eqs_payload(eqs_R[c], "g0_max", a3=0.0, meta_tag=(c, "g0_max"))
                for c in ("std", "pg_gap4", "no_j0")
            ] + [_pack_eqs_payload(eqs_R["std"], "f0_max", a3=0.0, meta_tag=("std", "f0_max"))]

            futs_fixed = [pool.submit(_solve_clarabel_pure_np, jb) for jb in jobs_fixed]
            if R != 10:
                if R == 12:
                    futs_a3m = [pool.submit(_solve_a3_max_worker, (eqs_R[c], c, a3_max_R10[c])) for c in ("std", "pg_gap4", "no_j0")]
                else:
                    futs_a3m = [pool.submit(_solve_a3_max_worker, (eqs_R[c], c)) for c in ("std", "pg_gap4", "no_j0")]
                a3m_res_list = [f.result() for f in futs_a3m]
                a3m_R = {x["tag"]: float(x["a3_max"]) for x in a3m_res_list}
                futs_a3_c = [
                    pool.submit(_solve_clarabel_pure_np, _pack_eqs_payload(eqs_R[c], "g0_max", a3=max(0.0, a3m_R[c] - 2e-3), meta_tag=c))
                    for c in ("std", "pg_gap4", "no_j0")
                ]
                raw_a3_map = {f.result()["meta_tag"]: f.result() for f in futs_a3_c}
            else:
                a3m_R = a3_max_R10
                raw_a3_map = a3_raw_r10
            raw_fixed_map = {f.result()["meta_tag"]: f.result() for f in futs_fixed}

            for corner in ("std", "pg_gap4", "no_j0"):
                r_g0 = _finish_corner_from_raw(ctx, corner, "g0_max", raw_fixed_map[(corner, "g0_max")])
                pr_g0 = extract_primal_spectrum(ctx, r_g0)
                dz_g0 = efm_zeros_mp(ctx, r_g0["c_raw"], corner=corner, store_profiles=(R == 10), pool=pool)
                cl_g0 = classify_extremal_spectrum(ctx, pr_g0, dz_g0, r_g0)
                key_g0 = f"{corner}_max_g0"
                p2[rk][key_g0] = _compact_corner_record(r_g0, pr_g0, dz_g0, cl_g0)
                p3_summary[rk][key_g0] = cl_g0
                print(
                    f"[{rk} {key_g0}] g0={r_g0['g0']:.5f} gap={r_g0['rel_dual_gap']:.2e} mp_min={r_g0['mp_audit']['min_eig_mp_critical']:.2e} "
                    f"clusters={pr_g0['n_clusters']} zeros={len(dz_g0['zeros'])} match={cl_g0['primal_dual_match_frac']:.2f} "
                    f"f_th(1.25)={cl_g0['f_thresh_1p25_wt']:.3f} verdict={cl_g0['verdict']}",
                    flush=True,
                )

                a3m = a3m_R[corner]
                a3_corner_hint = max(0.0, a3m - 2e-3)
                r_a3 = _finish_corner_from_raw(ctx, corner, "g0_max", raw_a3_map[corner], a3_hint=a3_corner_hint)
                pr_a3 = extract_primal_spectrum(ctx, r_a3)
                dz_a3 = efm_zeros_mp(ctx, r_a3["c_raw"], corner=corner, store_profiles=(R == 10), pool=pool)
                cl_a3 = classify_extremal_spectrum(ctx, pr_a3, dz_a3, r_a3)
                key_a3 = f"{corner}_max_a3sq"
                rec_a3 = _compact_corner_record(r_a3, pr_a3, dz_a3, cl_a3)
                eff_a3m = a3m if abs(r_a3["a3"] - a3m) <= 2.5e-3 else r_a3["a3"]
                rec_a3["a3_bisect_max"] = eff_a3m
                rec_a3["a3_sq_bisect_max"] = eff_a3m * eff_a3m
                p2[rk][key_a3] = rec_a3
                p3_summary[rk][key_a3] = cl_a3
                print(
                    f"[{rk} {key_a3}] a3^2_max={eff_a3m**2:.5f} g0_edge={r_a3['g0']:.4f} gap={r_a3['rel_dual_gap']:.2e} "
                    f"mp_min={r_a3['mp_audit']['min_eig_mp_critical']:.2e} zeros={len(dz_a3['zeros'])} "
                    f"match={cl_a3['primal_dual_match_frac']:.2f} f_th(1.25)={cl_a3['f_thresh_1p25_wt']:.3f} verdict={cl_a3['verdict']}",
                    flush=True,
                )

                sweep_rec[f"g0_max_{corner}"] = r_g0["g0"]
                sweep_rec[f"a3_max_{corner}"] = eff_a3m
                sweep_rec[f"a3sq_max_{corner}"] = eff_a3m * eff_a3m

            r_f0 = _finish_corner_from_raw(ctx, "std", "f0_max", raw_fixed_map[("std", "f0_max")])
            pr_f0 = extract_primal_spectrum(ctx, r_f0)
            dz_f0 = efm_zeros_mp(ctx, r_f0["c_raw"], corner="std", store_profiles=(R == 10), pool=pool)
            cl_f0 = classify_extremal_spectrum(ctx, pr_f0, dz_f0, r_f0)
            p2[rk]["std_max_f0"] = _compact_corner_record(r_f0, pr_f0, dz_f0, cl_f0)
            p3_summary[rk]["std_max_f0"] = cl_f0
            sweep_rec["f0_max_std"] = r_f0["f0"]
            p1["pmax_sweeps"]["pmax_0p995"]["coupled"][rk] = sweep_rec
            print(
                f"[{rk} std_max_f0] f0={r_f0['f0']:.5f} g0={r_f0['g0']:.4f} gap={r_f0['rel_dual_gap']:.2e} "
                f"zeros={len(dz_f0['zeros'])} match={cl_f0['primal_dual_match_frac']:.2f}",
                flush=True,
            )
            results["part1_zero_truncation_and_islands"] = p1
            results["part2_extremal_spectra"] = p2
            results["part3_classification_summary"] = p3_summary
            _save()

        # =========================================================================
        # PART 2B: R=10 Mesh Refinement Stability Check (n_m2 in {60, 120, 240})
        # =========================================================================
        print("\n=== PART 2B: Mesh Refinement Check (R=10, n_m2 in {60, 120, 240}) ===", flush=True)
        mesh_out: Dict[str, Any] = {}
        ctxs_nm: Dict[int, Dict[str, Any]] = {}
        eqs_nm_std: Dict[int, Dict[str, Any]] = {}
        eqs_nm_noj0: Dict[int, Dict[str, Any]] = {}
        for nm2 in (60, 120, 240):
            c_nm = build_context(mode=MODE_COUPLED, R=10, p_max_f=0.995, p_ir_f=0.01, n_m2=nm2)
            ctxs_nm[nm2] = c_nm
            sm, pm = build_corner_masks(c_nm, "std")
            eqs_nm_std[nm2] = equilibrate_system(
                c_nm, M_sc_raw_in=c_nm["M_sc_raw"][sm], M_0p_raw_in=c_nm["M_0p_raw"][pm],
                M_4p_raw_in=c_nm["M_4p_raw"][pm], M_04_raw_in=c_nm["M_04_raw"][pm],
            )
            sm_j, pm_j = build_corner_masks(c_nm, "no_j0")
            eqs_nm_noj0[nm2] = equilibrate_system(
                c_nm, M_sc_raw_in=c_nm["M_sc_raw"][sm_j], M_0p_raw_in=c_nm["M_0p_raw"][pm_j],
                M_4p_raw_in=c_nm["M_4p_raw"][pm_j], M_04_raw_in=c_nm["M_04_raw"][pm_j],
            )

        futs_nm_g0 = {nm2: pool.submit(_solve_clarabel_pure_np, _pack_eqs_payload(eqs_nm_std[nm2], "g0_max", a3=0.0, meta_tag=nm2)) for nm2 in (60, 120, 240)}
        futs_nm_a3m = {nm2: pool.submit(_solve_a3_max_worker, (eqs_nm_noj0[nm2], nm2)) for nm2 in (60, 120, 240)}
        a3m_nm_map = {nm2: float(fut.result()["a3_max"]) for nm2, fut in futs_nm_a3m.items()}
        futs_nm_noj0_c = {
            nm2: pool.submit(_solve_clarabel_pure_np, _pack_eqs_payload(eqs_nm_noj0[nm2], "g0_max", a3=max(0.0, a3m_nm_map[nm2] - 2e-3), meta_tag=nm2))
            for nm2 in (60, 120, 240)
        }
        for nm2 in (60, 120, 240):
            rm_g0 = _finish_corner_from_raw(ctxs_nm[nm2], "std", "g0_max", futs_nm_g0[nm2].result(), audit_mp=False, check_cuts=False)
            prm = extract_primal_spectrum(ctxs_nm[nm2], rm_g0)
            a3m_nm = a3m_nm_map[nm2]
            rm_noj0 = _finish_corner_from_raw(
                ctxs_nm[nm2], "no_j0", "g0_max", futs_nm_noj0_c[nm2].result(),
                a3_hint=max(0.0, a3m_nm - 2e-3), audit_mp=False, check_cuts=False,
            )
            pr_nj = extract_primal_spectrum(ctxs_nm[nm2], rm_noj0)
            mesh_out[f"nm2_{nm2}"] = {
                "n_m2": nm2,
                "g0_max_std": rm_g0["g0"],
                "std_top_clusters": prm["clusters"][:10],
                "a3sq_max_no_j0": a3m_nm * a3m_nm,
                "noj0_top_clusters": pr_nj["clusters"][:10],
            }
            print(f"[MESH nm2={nm2}] std g0={rm_g0['g0']:.5f}, no_j0 a3^2_max={a3m_nm**2:.5f}", flush=True)
        results["part2b_mesh_refinement"] = mesh_out
        _save()

        # =========================================================================
        # PART 2C: AKR Spurious-State Exclusion Carving Tests (R=10, parallel)
        # =========================================================================
        print("\n=== PART 2C: AKR Exclusion Carving (R=10) ===", flush=True)
        exclusions = ("excl_thresh_j0", "excl_thresh_j2_j4", "excl_thresh_all", "excl_highJ_lowM", "excl_above_vs", "excl_interm", "excl_large_b")
        carving_out: Dict[str, Any] = {ex: {} for ex in exclusions}
        base_g0 = {c: p1["pmax_sweeps"]["pmax_0p995"]["coupled"]["R10"][f"g0_max_{c}"] for c in ("std", "pg_gap4", "no_j0")}
        base_a3_std = p1["pmax_sweeps"]["pmax_0p995"]["coupled"]["R10"]["a3sq_max_std"]

        carve_g0_jobs: List[Dict[str, Any]] = []
        carve_a3_jobs: List[Tuple[Dict[str, Any], str]] = []
        for ex in exclusions:
            for corner in ("std", "pg_gap4", "no_j0"):
                sc_m, psd_m = build_corner_masks(ctx10, corner, ex)
                eqs_ex = equilibrate_system(
                    ctx10,
                    M_sc_raw_in=ctx10["M_sc_raw"][sc_m],
                    M_0p_raw_in=ctx10["M_0p_raw"][psd_m],
                    M_4p_raw_in=ctx10["M_4p_raw"][psd_m],
                    M_04_raw_in=ctx10["M_04_raw"][psd_m],
                )
                carve_g0_jobs.append(_pack_eqs_payload(eqs_ex, "g0_max", a3=0.0, meta_tag=(ex, corner)))
                if corner == "std":
                    carve_a3_jobs.append((eqs_ex, ex))

        res_carve_g0 = list(pool.map(_solve_clarabel_pure_np, carve_g0_jobs))
        res_carve_a3 = list(pool.map(_solve_a3_max_worker, carve_a3_jobs))

        for rc in res_carve_g0:
            ex, corner = rc["meta_tag"]
            g0c = rc["g0"] if rc["feasible"] else None
            drop_pct = 100.0 * (base_g0[corner] - g0c) / base_g0[corner] if g0c is not None else None
            carving_out[ex][f"g0_max_{corner}"] = {"g0": g0c, "drop_pct": drop_pct, "feasible": rc["feasible"]}

        a3_carve_map = {ra["tag"]: ra for ra in res_carve_a3}
        for ex in exclusions:
            ra = a3_carve_map[ex]
            a3sq_ex = ra["a3_sq"]
            carving_out[ex]["a3sq_max_std"] = {
                "a3_sq": a3sq_ex,
                "drop_pct": (100.0 * (base_a3_std - a3sq_ex) / base_a3_std) if a3sq_ex is not None else None,
                "feasible": ra["feasible"],
            }
            def _fmt(v: Optional[float]) -> str:
                return f"{v:.2f}%" if v is not None else "INFEAS"
            print(
                f"[CARVE {ex}] drop std_g0={_fmt(carving_out[ex]['g0_max_std']['drop_pct'])} "
                f"gap4_g0={_fmt(carving_out[ex]['g0_max_pg_gap4']['drop_pct'])} "
                f"noj0_g0={_fmt(carving_out[ex]['g0_max_no_j0']['drop_pct'])} "
                f"std_a3sq={_fmt(carving_out[ex]['a3sq_max_std']['drop_pct'])}",
                flush=True,
            )

        results["part2c_exclusion_carving"] = carving_out
    append_decision(
        "Step4_Execution",
        "Primal Clarabel SOCP + Continuous 60-digit efm_zeros_mp across R=8..12 & exclusions",
        "Extracted full coupled extremal spectra on std, pg_gap4, and no_j0 corners plus AKR exclusion tests",
        (
            f"pmax=0.995 R=10: g0_std={p1['pmax_sweeps']['pmax_0p995']['coupled']['R10']['g0_max_std']:.3f}, "
            f"a3sq(std/gap4/noj0)=({p1['pmax_sweeps']['pmax_0p995']['coupled']['R10']['a3sq_max_std']:.3f}/"
            f"{p1['pmax_sweeps']['pmax_0p995']['coupled']['R10']['a3sq_max_pg_gap4']:.3f}/"
            f"{p1['pmax_sweeps']['pmax_0p995']['coupled']['R10']['a3sq_max_no_j0']:.3f})"
        ),
        "verified",
    )
    _save()
    print(f"\n[DONE solve_islands_and_spectra.py in {results['metadata']['elapsed_sec']}s -> {OUT_JSON}]", flush=True)


if __name__ == "__main__":
    main()
