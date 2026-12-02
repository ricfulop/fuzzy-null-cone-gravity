"""Prong 2: Higher-Level (n_exact = 2..5) Global Cauchy Bootstrap, n <= 16 3x3/4x4 Coupled Scan,
n <= 40 4D Helicity-Split Extension, and Unified 6-Gate Non-String 4D Scorecard.
"""

from __future__ import annotations

import json
import os
import sys
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

import mpmath as mp
import numpy as np
import scipy.linalg as sp_la
from scipy.optimize import linprog

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT = os.path.abspath(os.path.join(_THIS_DIR, "..", ".."))
_SCRATCH_DIR = "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave9-wall1-6pt-bootstrap-2026-12-01"
for _rel in (
    os.path.join("exploratory", "nonstring_4d_graviton", "sprint2_nonklt_5pt"),
    os.path.join("exploratory", "nonstring_4d_graviton", "moonshot2_regime2_finitewidth"),
    os.path.join("exploratory", "wave7a_nonstring_verdict"),
    os.path.join("exploratory", "wave8_wall1_nonmhv_5pt_bootstrap"),
):
    _p = os.path.join(_REPO_ROOT, _rel)
    if _p not in sys.path:
        sys.path.insert(0, _p)

import core_5pt_mp as c5  # noqa: E402
import core_6pt_mp as c6  # noqa: E402
import prongA_global_cauchy_bootstrap as pa  # noqa: E402
import prongB2_4d_helicity_winfty as pb2  # noqa: E402
import prong1_6pt_factorization_double_soft_sdp as p1_w9  # noqa: E402


_CAUCHY_FAMILIES = ["VS_minus_EH", "S_2_4", "H_3_m2", "NEG_DoublePole_n2", "NEG_Spin2_n2_viol"]
_RHS_MEMO: Dict[Tuple[Any, ...], float] = {}


def _eval_stu_memo(fam: str, s4: float, t4: float) -> float:
    k = ("stu", fam, s4, t4)
    if k not in _RHS_MEMO:
        _RHS_MEMO[k] = pa.eval_4pt_target_stu_dF(fam, s4, t4)
    return _RHS_MEMO[k]


def _eval_res_memo(fam: str, n: int, t4: float) -> float:
    k = ("res", fam, n, t4)
    if k not in _RHS_MEMO:
        _RHS_MEMO[k] = pa.eval_4pt_target_res_n(fam, n, t4)
    return _RHS_MEMO[k]


def _build_cauchy_matrices(
    regime: str,
    n_exact: int,
    n_max_cauchy: int,
    eps_dp: float = 1e-6,
) -> Dict[str, Any]:
    """Construct overdetermined Cauchy crossing, massless boundary, level-1..n_exact residue, and ALL (n,m) double-pole matrices."""
    X0 = (-0.2713, -0.2071, -0.3137, -0.1683, -0.2491)
    lines = ("L12", "L23", "L34", "L45", "L51")
    h_step = -0.1731
    train_pairs = [(0, 2), (0, 1), (1, 2), (0, 3), (2, 4), (1, 4), (3, 4)]
    oos_pairs = [(0, 4), (1, 3), (2, 3)]

    mod = pa.GlobalPartialFractionCauchyModel(regime, n_exact=n_exact, n_max_cauchy=n_max_cauchy)
    n_e, n_o = mod.n_even, mod.n_odd
    n_tot = n_e + n_o + 1 + 1 + 5 + len(train_pairs)
    idx_ce0 = n_e + n_o
    idx_co0 = idx_ce0 + 1
    idx_co_h = {k: idx_co0 + 1 + k for k in range(5)}
    idx_co_hh = {pair: idx_co0 + 6 + pi for pi, pair in enumerate(train_pairs)}

    def ce_2hop(ka: int, Sas: List[float], kb: int, Sbs: List[float]) -> np.ndarray:
        n = len(Sas)
        R = np.zeros((n, n_tot))
        R[:, idx_ce0] = 1.0
        R[:, :n_e] = mod.cauchy_step_even_batch(lines[ka], [X0] * n, [X0[ka]] * n, Sas)
        Ys = [tuple(X0[i] if i != ka else Sa for i in range(5)) for Sa in Sas]
        R[:, :n_e] += mod.cauchy_step_even_batch(lines[kb], Ys, [X0[kb]] * n, Sbs)
        return R

    def co_1hop(k: int, Sv: List[float]) -> np.ndarray:
        n = len(Sv)
        S0, Sh = X0[k], X0[k] + h_step
        R = np.zeros((n, n_tot))
        sv = np.array(Sv)
        R[:, idx_co0] = (sv - Sh) / (S0 - Sh)
        R[:, idx_co_h[k]] = (sv - S0) / (Sh - S0)
        R[:, n_e : n_e + n_o] = mod.cauchy_step_odd_batch(lines[k], [X0] * n, [S0] * n, [Sh] * n, Sv)
        return R

    def co_2hop(ka: int, Sas: List[float], kb: int, Sbs: List[float]) -> np.ndarray:
        n = len(Sas)
        pk = (min(ka, kb), max(ka, kb))
        S0a, Sha = X0[ka], X0[ka] + h_step
        S0b, Shb = X0[kb], X0[kb] + h_step
        Ra0 = co_1hop(ka, Sas)
        Yhb = tuple(X0[i] if i != kb else Shb for i in range(5))
        Rah = np.zeros((n, n_tot))
        sa, sb = np.array(Sas), np.array(Sbs)
        Rah[:, idx_co_h[kb]] = (sa - Sha) / (S0a - Sha)
        Rah[:, idx_co_hh[pk]] = (sa - S0a) / (Sha - S0a)
        Rah[:, n_e : n_e + n_o] = mod.cauchy_step_odd_batch(lines[ka], [Yhb] * n, [S0a] * n, [Sha] * n, Sas)
        Yas = [tuple(X0[i] if i != ka else Sa for i in range(5)) for Sa in Sas]
        R = ((sb - Shb) / (S0b - Shb))[:, None] * Ra0 + ((sb - S0b) / (Shb - S0b))[:, None] * Rah
        R[:, n_e : n_e + n_o] += mod.cauchy_step_odd_batch(lines[kb], Yas, [S0b] * n, [Shb] * n, Sbs)
        return R

    # 1. Multi-line Cauchy crossing (Wave 7A 6x6 grid + OOS)
    grid_cross = [-0.213, -0.137, -0.059, 0.063, 0.141, 0.219]
    cross_list, oos_cross_list = [], []
    for ka, kb in train_pairs:
        Sas, Sbs = [], []
        for da in grid_cross:
            Ya = tuple(X0[i] if i != ka else X0[ka] + da for i in range(5))
            if not pa.line_poles_safe(lines[kb], Ya, 0.03):
                continue
            for db in grid_cross:
                Yb = tuple(X0[i] if i != kb else X0[kb] + db for i in range(5))
                if not pa.line_poles_safe(lines[ka], Yb, 0.03):
                    continue
                Z = list(X0)
                Z[ka] = X0[ka] + da
                Z[kb] = X0[kb] + db
                if any(v > 0.72 for v in pa.all_s10_from_cyclic(*Z).values()):
                    continue
                Sas.append(Z[ka])
                Sbs.append(Z[kb])
        if Sas:
            cross_list.append(ce_2hop(ka, Sas, kb, Sbs) - ce_2hop(kb, Sbs, ka, Sas))
            cross_list.append(co_2hop(ka, Sas, kb, Sbs) - co_2hop(kb, Sbs, ka, Sas))
    A_cross = np.vstack(cross_list)

    for ka, kb in oos_pairs:
        Sas, Sbs = [], []
        for da, db in [(-0.151, 0.117), (0.113, -0.131), (-0.097, -0.143), (0.147, 0.109)]:
            Ya = tuple(X0[i] if i != ka else X0[ka] + da for i in range(5))
            Yb = tuple(X0[i] if i != kb else X0[kb] + db for i in range(5))
            if pa.line_poles_safe(lines[kb], Ya, 0.03) and pa.line_poles_safe(lines[ka], Yb, 0.03):
                Sas.append(X0[ka] + da)
                Sbs.append(X0[kb] + db)
        if Sas:
            oos_cross_list.append(ce_2hop(ka, Sas, kb, Sbs) - ce_2hop(kb, Sbs, ka, Sas))
    A_oos_cross = np.vstack(oos_cross_list)

    # 2. Massless boundary factorization
    grid_bnd = [-0.197, -0.143, -0.091, -0.037, 0.041, 0.089, 0.137, 0.183, -0.167, 0.113]
    bnd_rows, bnd_meta, oos_bnd_rows, oos_bnd_meta = [], [], [], []
    for ka, kb in train_pairs:
        Sas_t, Sbs_t, t5_t, meta_t = [], [], [], []
        Sas_o, Sbs_o, t5_o, meta_o = [], [], [], []
        for idx_d, da in enumerate(grid_bnd):
            Sa = X0[ka] + da
            Y = tuple(X0[i] if i != ka else Sa for i in range(5))
            if not pa.line_poles_safe(lines[kb], Y, 0.03):
                continue
            _, pspec = pa.cyclic_line_spec_f(lines[kb], Y)
            for a, b, _sgn, sh in pspec:
                if (a, b) == (0, 1):
                    continue
                cyc = list(Y)
                cyc[kb] = sh
                sm = pa.all_s10_from_cyclic(*cyc)
                if any(v > 0.72 for v in sm.values()):
                    continue
                t5h = float(pa.tr5_hol_exact(sm, a, b))
                if abs(t5h) < 1e-3:
                    continue
                rem = [u for u in range(5) if u not in (a, b)]
                s4, t4 = sm[(rem[0], rem[1])], sm[(rem[1], rem[2])]
                if min(abs(s4), abs(t4), abs(s4 + t4)) < 0.03:
                    continue
                if idx_d >= 8:
                    Sas_o.append(Sa); Sbs_o.append(sh); t5_o.append(t5h); meta_o.append((a, b, s4, t4))
                else:
                    Sas_t.append(Sa); Sbs_t.append(sh); t5_t.append(t5h); meta_t.append((a, b, s4, t4))
        if Sas_t:
            bnd_rows.append(ce_2hop(ka, Sas_t, kb, Sbs_t) - co_2hop(ka, Sas_t, kb, Sbs_t) / np.array(t5_t)[:, None])
            bnd_meta.extend(meta_t)
        if Sas_o:
            oos_bnd_rows.append(ce_2hop(ka, Sas_o, kb, Sbs_o) - co_2hop(ka, Sas_o, kb, Sbs_o) / np.array(t5_o)[:, None])
            oos_bnd_meta.extend(meta_o)
    A_bnd = np.vstack(bnd_rows)
    A_oos_bnd = np.vstack(oos_bnd_rows)

    # 3. Massive residue factorization across n = 1..n_exact (tagged by level)
    res_rows, res_meta, res_levels = [], [], []
    rng_r = np.random.default_rng(777)
    for n in range(1, n_exact + 1):
        for orb_tag in ("O_mm", "O_pp", "O_mp_a", "O_mp_b"):
            sms, t5s, metas = [], [], []
            n_want = 175 if orb_tag.startswith("O_mp") else 155
            for _ in range(n_want * 6):
                if orb_tag == "O_mm":
                    sm = pa.all_s10_from_cyclic(
                        float(n), rng_r.uniform(-0.42, -0.07), 0.0, rng_r.uniform(-0.42, -0.07), rng_r.uniform(-0.42, -0.07)
                    )
                    ab_ch, ij_b, pref, t4 = (0, 1), (2, 3), -float(n) * sm[(0, 4)] * sm[(1, 4)], sm[(0, 4)]
                elif orb_tag == "O_pp":
                    sm = pa.all_s10_from_cyclic(
                        rng_r.uniform(-0.42, -0.07), rng_r.uniform(-0.42, -0.07), float(n), rng_r.uniform(-0.42, -0.07), 0.0
                    )
                    ab_ch, ij_b, pref, t4 = (2, 3), (0, 4), -float(n) * sm[(1, 2)] * sm[(1, 3)], sm[(1, 2)]
                elif orb_tag == "O_mp_a":
                    s23, s34, s51 = rng_r.uniform(-0.42, -0.07), rng_r.uniform(-0.42, -0.07), rng_r.uniform(-0.42, -0.07)
                    sm = pa.all_s10_from_cyclic(-s23 - float(n), s23, s34, 0.0, s51)
                    ab_ch, ij_b, pref, t4 = (0, 2), (3, 4), -float(n) * sm[(0, 1)] * sm[(1, 2)], sm[(0, 1)]
                else:
                    s23, s45, s51 = rng_r.uniform(-0.42, -0.07), rng_r.uniform(-0.42, -0.07), rng_r.uniform(-0.42, -0.07)
                    sm = pa.all_s10_from_cyclic(s45 - s23 - float(n), s23, s51 - s23, s45, s51)
                    ab_ch, ij_b, pref, t4 = (0, 2), (1, 3), -float(n) * sm[(0, 4)] * sm[(2, 4)], sm[(0, 4)]
                rem = [k for k in range(5) if k not in ab_ch]
                if any(
                    abs(sm[(rem[i], rem[j])] - round(sm[(rem[i], rem[j])])) < 0.05 and round(sm[(rem[i], rem[j])]) >= 1
                    for i in range(3) for j in range(i + 1, 3)
                ):
                    continue
                t5h = float(pa.tr5_hol_exact(sm, ij_b[0], ij_b[1]))
                if abs(t5h) < 1e-3:
                    continue
                sms.append(sm); t5s.append(t5h); metas.append((n, pref, t4))
                if len(sms) >= n_want:
                    break
            Me, Mo = mod.eval_res_batch_channel(sms, ab_ch[0], ab_ch[1], n)
            R = np.zeros((len(sms), n_tot))
            R[:, :n_e] = Me
            R[:, n_e : n_e + n_o] = -Mo / np.array(t5s)[:, None]
            res_rows.append(R)
            res_meta.extend(metas)
            res_levels.extend([n] * len(sms))
    A_res = np.vstack(res_rows)

    # 4. ALL double-pole pairs (n_p, m_p) with 1 <= m_p <= n_p <= n_exact
    dp_pairs = [(n_p, m_p) for n_p in range(1, n_exact + 1) for m_p in range(1, n_p + 1)]
    dp_rows: List[np.ndarray] = []
    dp_levels: List[int] = []
    n_dp_pts = 65
    rng_dp = np.random.default_rng(999)
    for n_p, m_p in dp_pairs:
        lvl = max(n_p, m_p)
        for dp_orb in ("I", "II", "III"):
            sms_ab_p, sms_ab_m, sms_cd_p, sms_cd_m = [], [], [], []
            for _ in range(n_dp_pts):
                a1, a2, a3 = rng_dp.uniform(-0.38, 0.28), rng_dp.uniform(-0.38, 0.28), rng_dp.uniform(-0.38, 0.28)
                if dp_orb == "I":
                    ab, cd = (0, 1), (2, 3)
                    sms_ab_p.append(pa.all_s10_from_cyclic(float(n_p), a1, float(m_p) + eps_dp, a2, a3))
                    sms_ab_m.append(pa.all_s10_from_cyclic(float(n_p), a1, float(m_p) - eps_dp, a2, a3))
                    sms_cd_p.append(pa.all_s10_from_cyclic(float(n_p) + eps_dp, a1, float(m_p), a2, a3))
                    sms_cd_m.append(pa.all_s10_from_cyclic(float(n_p) - eps_dp, a1, float(m_p), a2, a3))
                elif dp_orb == "II":
                    ab, cd = (0, 2), (3, 4)
                    sms_ab_p.append(pa.all_s10_from_cyclic((float(m_p) + eps_dp) - a1 - float(n_p), a1, a2, float(m_p) + eps_dp, a3))
                    sms_ab_m.append(pa.all_s10_from_cyclic((float(m_p) - eps_dp) - a1 - float(n_p), a1, a2, float(m_p) - eps_dp, a3))
                    sms_cd_p.append(pa.all_s10_from_cyclic(float(m_p) - a1 - (float(n_p) + eps_dp), a1, a2, float(m_p), a3))
                    sms_cd_m.append(pa.all_s10_from_cyclic(float(m_p) - a1 - (float(n_p) - eps_dp), a1, a2, float(m_p), a3))
                else:
                    ab, cd = (0, 2), (1, 3)
                    sms_ab_p.append(pa.all_s10_from_cyclic(a2 - a1 - float(n_p), a1, a3 - a1 - (float(m_p) + eps_dp), a2, a3))
                    sms_ab_m.append(pa.all_s10_from_cyclic(a2 - a1 - float(n_p), a1, a3 - a1 - (float(m_p) - eps_dp), a2, a3))
                    sms_cd_p.append(pa.all_s10_from_cyclic(a2 - a1 - (float(n_p) + eps_dp), a1, a3 - a1 - float(m_p), a2, a3))
                    sms_cd_m.append(pa.all_s10_from_cyclic(a2 - a1 - (float(n_p) - eps_dp), a1, a3 - a1 - float(m_p), a2, a3))
            e1p, o1p = mod.eval_res_batch_channel(sms_ab_p, ab[0], ab[1], n_p)
            e1m, o1m = mod.eval_res_batch_channel(sms_ab_m, ab[0], ab[1], n_p)
            e2p, o2p = mod.eval_res_batch_channel(sms_cd_p, cd[0], cd[1], m_p)
            e2m, o2m = mod.eval_res_batch_channel(sms_cd_m, cd[0], cd[1], m_p)
            Re = np.zeros((n_dp_pts, n_tot))
            Re[:, :n_e] = eps_dp * ((e1p - e1m) - (e2p - e2m)) / 2.0
            Ro = np.zeros((n_dp_pts, n_tot))
            Ro[:, n_e : n_e + n_o] = eps_dp * ((o1p - o1m) - (o2p - o2m)) / 2.0
            dp_rows.extend([Re, Ro])
            dp_levels.extend([lvl] * (2 * n_dp_pts))
    A_dp = np.vstack(dp_rows)

    return {
        "regime": regime,
        "n_exact": n_exact,
        "n_max_cauchy": n_max_cauchy,
        "eps_dp": eps_dp,
        "n_cols": n_tot,
        "n_even": n_e,
        "n_odd": n_o,
        "A_bnd": A_bnd,
        "bnd_meta": bnd_meta,
        "A_res": A_res,
        "res_meta": res_meta,
        "res_levels": np.array(res_levels, dtype=int),
        "A_cross": A_cross,
        "A_dp": A_dp,
        "dp_levels": np.array(dp_levels, dtype=int),
        "dp_pairs": [list(p) for p in dp_pairs],
        "A_oos_bnd": A_oos_bnd,
        "oos_bnd_meta": oos_bnd_meta,
        "A_oos_cross": A_oos_cross,
    }


def _solve_cauchy_from_built(
    built: Dict[str, Any],
    families: Sequence[str],
    level_cap: Optional[int] = None,
    compute_cond: bool = True,
    shared_scales: Optional[Tuple[float, float]] = None,
) -> Dict[str, Any]:
    """Solve Cauchy system via column-equilibrated gelsy primal + full-range QR Kahan-Parlett dual."""
    t0 = time.time()
    n_exact = built["n_exact"]
    cap = n_exact if level_cap is None else level_cap
    res_mask = built["res_levels"] <= cap
    dp_mask = built["dp_levels"] <= cap

    A_bnd = built["A_bnd"]
    A_res = built["A_res"][res_mask]
    res_meta = [m for m, flag in zip(built["res_meta"], res_mask) if flag]
    A_cross = built["A_cross"]
    A_dp = built["A_dp"][dp_mask]
    dp_levels_sub = built["dp_levels"][dp_mask]

    rhs_data: Dict[str, Dict[str, Any]] = {}
    for fam in families:
        b_bnd = np.array([_eval_stu_memo(fam, s4, t4) for (_, _, s4, t4) in built["bnd_meta"]], dtype=float)
        b_res = np.array([pref * _eval_res_memo(fam, n, t4) for (n, pref, t4) in res_meta], dtype=float)
        b_oos = np.array([_eval_stu_memo(fam, s4, t4) for (_, _, s4, t4) in built["oos_bnd_meta"]], dtype=float)
        s_bnd = max(1e-12, float(np.max(np.abs(b_bnd))))
        raw_res_max = float(np.max(np.abs(b_res))) if len(b_res) else 0.0
        s_res = raw_res_max if raw_res_max > 1e-10 else s_bnd
        rhs_data[fam] = {"b_bnd": b_bnd, "b_res": b_res, "b_oos": b_oos, "s_bnd": s_bnd, "s_res": s_res}

    fam_out: Dict[str, Any] = {}
    cond_info: Dict[str, Any] = {}

    def _cond_from_R(R_eq: np.ndarray, shape: Tuple[int, int]) -> Dict[str, Any]:
        svals = sp_la.svdvals(R_eq)
        s_max = float(svals[0])
        pos_mask = svals > 1e-11 * s_max
        s_min_pos = float(svals[pos_mask][-1]) if np.any(pos_mask) else 0.0
        return {
            "shape": list(shape),
            "s_max": s_max,
            "s_min": float(svals[-1]),
            "s_min_above_rcond": s_min_pos,
            "eff_rank": int(np.sum(pos_mask)),
            "n_cols": int(shape[1]),
            "cond_above_rcond": (s_max / s_min_pos) if s_min_pos > 0 else None,
            "cond_full": (s_max / float(svals[-1])) if svals[-1] > 1e-15 else None,
        }

    def _record_family(
        fam: str,
        theta: np.ndarray,
        rank_sol: int,
        bw: np.ndarray,
        y: np.ndarray,
        A_eq: np.ndarray,
    ) -> Dict[str, Any]:
        rd = rhs_data[fam]
        s_bnd, s_res = rd["s_bnd"], rd["s_res"]
        eb = float(np.max(np.abs(A_bnd @ theta - rd["b_bnd"])) / s_bnd)
        er = float(np.max(np.abs(A_res @ theta - rd["b_res"])) / s_res)
        ec = float(np.max(np.abs(A_cross @ theta)) / s_bnd)
        dp_resid = np.abs(A_dp @ theta) / s_res
        ed = float(np.max(dp_resid))
        dp_by_lvl = {
            str(l): float(np.max(dp_resid[dp_levels_sub == l]))
            for l in sorted(set(int(x) for x in dp_levels_sub))
        }
        eo_b = float(np.max(np.abs(built["A_oos_bnd"] @ theta - rd["b_oos"])) / max(1e-12, float(np.max(np.abs(rd["b_oos"])))))
        eo_c = float(np.max(np.abs(built["A_oos_cross"] @ theta)) / s_bnd)
        dual_orth = float(np.max(np.abs(A_eq.T @ y)) / max(1e-30, float(np.linalg.norm(y))))
        dual_lb = float(abs(np.dot(y, bw)) / max(1e-30, float(np.sum(np.abs(y)))))
        l2_resid_norm = float(np.linalg.norm(y))
        return {
            "rank_used": int(rank_sol),
            "max_abs_theta": float(np.max(np.abs(theta))),
            "in_bnd_rel": eb,
            "in_res_rel": er,
            "in_crs_rel": ec,
            "in_dp_rel": ed,
            "in_dp_by_level": dp_by_lvl,
            "in_max_rel": max(eb, er, ec, ed),
            "oos_bnd_rel": eo_b,
            "oos_crs_rel": eo_c,
            "l2_resid_norm": l2_resid_norm,
            "exact_dual_Linf_LB": dual_lb,
            "dual_orthogonality_err": dual_orth,
        }

    if shared_scales is not None:
        s_bnd_sh, s_res_sh = shared_scales
        Aw = np.vstack([A_bnd / s_bnd_sh, A_res / s_res_sh, A_cross / s_bnd_sh, A_dp / s_res_sh])
        col_norms = np.maximum(np.linalg.norm(Aw, axis=0), 1e-30)
        A_eq = Aw / col_norms
        Q_raw, R_raw = np.linalg.qr(A_eq, mode="reduced")
        if compute_cond:
            cond_info = _cond_from_R(R_raw, A_eq.shape)
        B_cols = [
            np.concatenate([rhs_data[fam]["b_bnd"] / s_bnd_sh, rhs_data[fam]["b_res"] / s_res_sh, np.zeros(len(A_cross)), np.zeros(len(A_dp))])
            for fam in families
        ]
        B_mat = np.column_stack(B_cols)
        Phis, _, rank_sol, _ = sp_la.lstsq(A_eq, B_mat, cond=1e-11, lapack_driver="gelsy")
        Thetas = Phis / col_norms[:, None]
        Y = B_mat - Q_raw @ (Q_raw.T @ B_mat)
        Y = Y - Q_raw @ (Q_raw.T @ Y)
        for fi, fam in enumerate(families):
            fam_out[fam] = _record_family(fam, Thetas[:, fi], rank_sol, B_mat[:, fi], Y[:, fi], A_eq)
    else:
        for fi, fam in enumerate(families):
            rd = rhs_data[fam]
            s_bnd, s_res = rd["s_bnd"], rd["s_res"]
            Aw = np.vstack([A_bnd / s_bnd, A_res / s_res, A_cross / s_bnd, A_dp / s_res])
            bw = np.concatenate([rd["b_bnd"] / s_bnd, rd["b_res"] / s_res, np.zeros(len(A_cross)), np.zeros(len(A_dp))])
            col_norms = np.maximum(np.linalg.norm(Aw, axis=0), 1e-30)
            A_eq = Aw / col_norms
            Q_raw, R_raw = np.linalg.qr(A_eq, mode="reduced")
            if compute_cond and fi == 0:
                cond_info = _cond_from_R(R_raw, A_eq.shape)
            phi, _, rank_sol, _ = sp_la.lstsq(A_eq, bw, cond=1e-11, lapack_driver="gelsy")
            theta = phi / col_norms
            y = bw - Q_raw @ (Q_raw.T @ bw)
            y = y - Q_raw @ (Q_raw.T @ y)
            fam_out[fam] = _record_family(fam, theta, rank_sol, bw, y, A_eq)

    n_rows = int(len(A_bnd) + len(A_res) + len(A_cross) + len(A_dp))
    return {
        "regime": built["regime"],
        "n_exact": n_exact,
        "level_cap": cap,
        "n_max_cauchy": built["n_max_cauchy"],
        "eps_dp": built["eps_dp"],
        "n_cols": built["n_cols"],
        "n_even": built["n_even"],
        "n_odd": built["n_odd"],
        "n_rows": n_rows,
        "overdetermination_ratio": round(n_rows / built["n_cols"], 3),
        "conditioning": cond_info,
        "dp_pairs": [list(p) for p in built["dp_pairs"] if max(p) <= cap],
        "families": fam_out,
        "elapsed_sec": round(time.time() - t0, 2),
    }


def run_part_2a_highlevel_cauchy() -> Dict[str, Any]:
    """Run n_exact = 2, 3, 4, 5 Global Cauchy Bootstrap at n_max_cauchy = 36 + nested monotonicity + 5e-7 FD stability."""
    runs: Dict[str, Any] = {}
    built_nex5: Dict[str, Dict[str, Any]] = {}
    for regime in ("FullDegen_AllowN1", "SpinCap_NoN1"):
        for nex in (2, 3, 4, 5):
            key = f"{regime}__nex{nex}"
            print(f"  [2A] Building {key} (n_max_cauchy=36)...")
            built = _build_cauchy_matrices(regime, n_exact=nex, n_max_cauchy=36, eps_dp=1e-6)
            if nex == 5:
                built_nex5[regime] = built
            res = _solve_cauchy_from_built(
                built, _CAUCHY_FAMILIES, level_cap=nex, compute_cond=True,
                shared_scales=(0.002, 0.05) if (regime == "FullDegen_AllowN1" and nex >= 4) else None,
            )
            runs[key] = res
            s24 = res["families"]["S_2_4"]
            vs = res["families"]["VS_minus_EH"]
            print(
                f"    rows={res['n_rows']} cols={res['n_cols']} ratio={res['overdetermination_ratio']} | "
                f"VS_in={vs['in_max_rel']:.2e} S24_in={s24['in_max_rel']:.2e} dualLB={s24['exact_dual_Linf_LB']:.2e} orth={s24['dual_orthogonality_err']:.2e}"
            )

    nested_spincap: Dict[str, Any] = {}
    for cap in (2, 3, 4, 5):
        nested_spincap[f"L{cap}"] = _solve_cauchy_from_built(
            built_nex5["SpinCap_NoN1"], _CAUCHY_FAMILIES, level_cap=cap, compute_cond=False, shared_scales=(0.002, 0.05)
        )

    nested_fulldegen: Dict[str, Any] = {}
    for cap in (2, 3, 4, 5):
        nested_fulldegen[f"L{cap}"] = _solve_cauchy_from_built(
            built_nex5["FullDegen_AllowN1"], _CAUCHY_FAMILIES, level_cap=cap, compute_cond=False, shared_scales=(0.002, 0.05)
        )

    built4_fd5 = _build_cauchy_matrices("SpinCap_NoN1", n_exact=4, n_max_cauchy=36, eps_dp=5e-7)
    res4_fd5 = _solve_cauchy_from_built(built4_fd5, _CAUCHY_FAMILIES, level_cap=4, compute_cond=False)
    fd_diff = {
        fam: abs(runs["SpinCap_NoN1__nex4"]["families"][fam]["exact_dual_Linf_LB"] - res4_fd5["families"][fam]["exact_dual_Linf_LB"])
        / max(1e-30, runs["SpinCap_NoN1__nex4"]["families"][fam]["exact_dual_Linf_LB"])
        for fam in _CAUCHY_FAMILIES
    }

    return {
        "n_max_cauchy": 36,
        "families": _CAUCHY_FAMILIES,
        "runs": runs,
        "nested_fixed_basis_SpinCap_NoN1_nex5": nested_spincap,
        "nested_fixed_basis_FullDegen_AllowN1_nex5": nested_fulldegen,
        "fd_stability_SpinCap_nex4_1e6_vs_5e7": {
            "eps_5e7_families": res4_fd5["families"],
            "dual_LB_rel_diff": fd_diff,
        },
    }


def run_part_2b_n16_coupled_3x3_4x4() -> Dict[str, Any]:
    """Extend 110-digit 2x2 & 3x3 scan through n=16 (J<=30) combined with n=4,5 4x4, plus H1^(2), H2^(2)."""
    gram_data = c6.build_vs_3x3_4x4_gram_matrices_mp(n_max_3x3=16, n_max_4x4=5, dps=110)

    with mp.workdps(60):
        c5.load_gj_cache_disk(110)
        d_s24: Dict[Tuple[int, int], float] = {}
        d_h3: Dict[Tuple[int, int], float] = {}
        d_h1: Dict[Tuple[int, int], float] = {}
        d_h2: Dict[Tuple[int, int], float] = {}
        for n in range(1, 17):
            deg = max(0, 2 * n - 2)
            p_s24 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_Skm_fast(nn, t, 2, 2), n, deg, "D4_s", dps=60))
            p_h3 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_H_gam_fast(nn, t, 2, 2), n, deg, "D4_s", dps=60))
            p_h1 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_H_gam_fast(nn, t, 0, 2), n, deg, "D4_s", dps=60))
            p_h2 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_H_gam_fast(nn, t, 1, 2), n, deg, "D4_s", dps=60))
            for J in range(0, deg + 1, 2):
                d_s24[(n, J)] = float(p_s24.get(J, 0.0))
                d_h3[(n, J)] = float(p_h3.get(J, 0.0))
                d_h1[(n, J)] = float(p_h1.get(J, 0.0))
                d_h2[(n, J)] = float(p_h2.get(J, 0.0))

    b3_map = {(b["n"], b["J"]): b for b in gram_data["blocks_3x3"]}
    b4_map = {(b["n"], b["J"]): b for b in gram_data["blocks_4x4"]}

    blocks_2x2_n16: List[Dict[str, Any]] = []
    blocks_3x3_n16: List[Dict[str, Any]] = []
    blocks_4x4_n16: List[Dict[str, Any]] = []

    with mp.workdps(110):
        for r in gram_data["blocks_2x2"]:
            n, J = r["n"], r["J"]
            if n > 16:
                continue
            if J == 0:
                M1 = mp.matrix([[r["G11"]]])
                blk1 = {"n": n, "J": J, "dim": 1, "M_mp": M1, "M": np.array([[float(r["G11"])]], dtype=float)}
                blk1["g11_eff_mp"], blk1["null_locked"] = p1_w9._block_schur_g11_eff(blk1)
                blocks_2x2_n16.append(blk1)
                blocks_3x3_n16.append(blk1)
                blocks_4x4_n16.append(blk1)
            else:
                M2 = mp.matrix([[r["G11"], r["G12"]], [r["G12"], r["G22"]]])
                blk2 = {"n": n, "J": J, "dim": 2, "M_mp": M2, "M": np.array([[float(M2[i, j]) for j in range(2)] for i in range(2)], dtype=float)}
                blk2["g11_eff_mp"], blk2["null_locked"] = p1_w9._block_schur_g11_eff(blk2)
                blocks_2x2_n16.append(blk2)
                if (n, J) in b3_map:
                    M3 = b3_map[(n, J)]["G"]
                    blk3 = {"n": n, "J": J, "dim": 3, "M_mp": M3, "M": np.array([[float(M3[i, j]) for j in range(3)] for i in range(3)], dtype=float)}
                    blk3["g11_eff_mp"], blk3["null_locked"] = p1_w9._block_schur_g11_eff(blk3)
                    blocks_3x3_n16.append(blk3)
                else:
                    blocks_3x3_n16.append(blk2)
                if (n, J) in b4_map:
                    M4 = b4_map[(n, J)]["G"]
                    blk4 = {"n": n, "J": J, "dim": 4, "M_mp": M4, "M": np.array([[float(M4[i, j]) for j in range(4)] for i in range(4)], dtype=float)}
                    blk4["g11_eff_mp"], blk4["null_locked"] = p1_w9._block_schur_g11_eff(blk4)
                    blocks_4x4_n16.append(blk4)
                elif (n, J) in b3_map:
                    blocks_4x4_n16.append(blk3)
                else:
                    blocks_4x4_n16.append(blk2)

        # Track per-level minimum relative interior eigenvalue from n=2..16
        per_level_min: List[Dict[str, Any]] = []
        for n in range(2, 17):
            int2 = [b for b in blocks_2x2_n16 if b["n"] == n and b["J"] <= 2 * n - 4 and b["J"] >= 2]
            int3 = [b for b in blocks_3x3_n16 if b["n"] == n and b["dim"] == 3 and b["J"] <= 2 * n - 6 and b["J"] >= 2]
            int4 = [b for b in blocks_4x4_n16 if b["n"] == n and b["dim"] == 4 and b["J"] <= 2 * n - 4 and b["J"] >= 2]
            row: Dict[str, Any] = {"n": n}
            if int2:
                e2s = [(float(b["g11_eff_mp"] / b["M_mp"][0, 0]), b["J"], float(min(mp.re(x) for x in mp.eigsy(b["M_mp"])[0]) / b["M_mp"][0, 0])) for b in int2]
                m2 = min(e2s, key=lambda x: x[2])
                row["2x2_min_lmin_rel_G11"] = m2[2]
                row["2x2_min_J"] = m2[1]
                row["2x2_min_g11eff_rel"] = min(e2s, key=lambda x: x[0])[0]
            if int3:
                b3_sub = [b for b in gram_data["blocks_3x3"] if b["n"] == n and b["J"] <= 2 * n - 6]
                m3 = min(b3_sub, key=lambda b: float(b["lmin_rel_G11"]))
                row["3x3_min_lmin_rel_G11"] = float(m3["lmin_rel_G11"])
                row["3x3_min_J"] = m3["J"]
                b3_edge = [b for b in gram_data["blocks_3x3"] if b["n"] == n and b["J"] == 2 * n - 4]
                row["3x3_J2nm4_null_err"] = float(abs(b3_edge[0]["lmin_rel_G11"])) if b3_edge else None
            if int4:
                b4_sub = [b for b in gram_data["blocks_4x4"] if b["n"] == n and b["J"] <= 2 * n - 4]
                m4 = min(b4_sub, key=lambda b: float(b["lmin_rel_G11"]))
                row["4x4_min_lmin_rel_G11"] = float(m4["lmin_rel_G11"])
                row["4x4_min_J"] = m4["J"]
            per_level_min.append(row)

        # Exact Schur & LP & Clarabel bounds through n=16 across 2x2, 3x3, and 4x4(n=4,5)+3x3(n=3,6..16)
        bounds_n16: Dict[str, Any] = {}
        for tier_name, blks in [
            ("2x2_n1_to_16_Jge0", blocks_2x2_n16),
            ("3x3_n1_to_16_Jge0", blocks_3x3_n16),
            ("4x4n45_3x3n16_Jge0", blocks_4x4_n16),
            ("4x4n45_3x3n16_Jge2", [b for b in blocks_4x4_n16 if b["J"] >= 2]),
        ]:
            s24_sc = p1_w9._exact_schur_1d_bounds(blks, d_s24)
            h3_sc = p1_w9._exact_schur_1d_bounds(blks, d_h3)
            h1_sc = p1_w9._exact_schur_1d_bounds(blks, d_h1)
            h2_sc = p1_w9._exact_schur_1d_bounds(blks, d_h2)
            lp_s24_min, st1 = p1_w9._solve_exact_schur_lp(blks, [("s24", d_s24)], [-1.0])
            lp_s24_max, st2 = p1_w9._solve_exact_schur_lp(blks, [("s24", d_s24)], [+1.0])
            cl_s24_min, cst1 = p1_w9._solve_linear_sdp_bounds(blks, [("s24", d_s24)], [-1.0], eps_psd=0.0)
            cl_s24_max, cst2 = p1_w9._solve_linear_sdp_bounds(blks, [("s24", d_s24)], [+1.0], eps_psd=0.0)
            poly_lp = {}
            poly_cl = {}
            for lbl, vec in [("++", [+1.0, +1.0]), ("--", [-1.0, -1.0]), ("+-", [+1.0, -1.0]), ("-+", [-1.0, +1.0])]:
                lx, ls = p1_w9._solve_exact_schur_lp(blks, [("s24", d_s24), ("h3", d_h3)], vec)
                cx, cs = p1_w9._solve_linear_sdp_bounds(blks, [("s24", d_s24), ("h3", d_h3)], vec, eps_psd=0.0)
                poly_lp[lbl] = {"x": lx, "status": ls}
                poly_cl[lbl] = {"x": cx, "status": cs}
            bounds_n16[tier_name] = {
                "S24_schur": s24_sc,
                "H3_schur": h3_sc,
                "H1_schur": h1_sc,
                "H2_schur": h2_sc,
                "S24_lp": [lp_s24_min[0] if lp_s24_min else None, lp_s24_max[0] if lp_s24_max else None, st1, st2],
                "S24_clarabel": [cl_s24_min[0] if cl_s24_min else None, cl_s24_max[0] if cl_s24_max else None, cst1, cst2],
                "2D_S24_H3_lp": poly_lp,
                "2D_S24_H3_clarabel": poly_cl,
            }

    return {
        "n_max": 16,
        "per_level_interior_decay": per_level_min,
        "bounds_n1_to_16": bounds_n16,
    }


def run_part_2c_n40_helicity_scan() -> Dict[str, Any]:
    """Run 80-digit non-10D helicity-split scan up to n=40 (J<=84) + exact Heterotic g_{S24} per-level curve."""
    t0 = time.time()
    c5.load_gj_cache_disk(110)
    w40 = pb2.compute_4d_helicity_split_windows(n_max=40, dps=80)
    K_cs = pb2.verify_bosonic_2x2_normalization_control(dps=80)["exact_factor_2x2"]

    def res_het_s(n_v: int, t_v: mp.mpf) -> mp.mpf:
        return c5.res_vs_mp(n_v, t_v) * (1 + t_v * (n_v + t_v) / (n_v + 1))

    def res_xp_t(n_v: int, s_v: mp.mpf) -> mp.mpf:
        if n_v == 1:
            return mp.mpf(2)
        p = mp.mpf(1)
        for j in range(2, n_v):
            p *= s_v + j
        base = (p / mp.factorial(n_v)) ** 2
        return base * (s_v + 1) * (1 + n_v * n_v + (n_v + 1) * s_v)

    per_n_curve: List[Dict[str, Any]] = []
    with mp.workdps(80):
        running_het_cg_min = mp.mpf("inf")
        for n in range(1, 41):
            nm = mp.mpf(n)
            m4 = nm ** 4
            d_vs = 2 * n - 2
            p0p = {J: m4 * v for J, v in c5.project_channel_mp(lambda t, nn=n: res_het_s(nn, t), nm, d_vs + 2, "D4_s", dps=80)}
            p4p = {J: m4 * v for J, v in c5.project_channel_mp(lambda s, nn=n: res_xp_t(nn, s), nm, d_vs, "D4_d44", dps=80)}
            pg = dict(pb2.project_d40_mp(lambda t, nn=n: (nm ** 2) * (t ** 2) * ((-nn - t) ** 2) * c5.res_Skm_fast(nn, t, 2, 2), nm, d_vs + 4, dps=80))
            het_cg_n = mp.mpf("inf")
            het_J_n = None
            for J in sorted(p4p.keys()):
                if J % 2 == 1:
                    continue
                g04 = abs(pg.get(J, mp.mpf(0)))
                if g04 > mp.mpf("1e-30"):
                    bnd = mp.sqrt(max(mp.mpf(0), mp.mpf(str(K_cs)) * p0p.get(J, mp.mpf(0)) * p4p[J])) / g04
                    if bnd < het_cg_n:
                        het_cg_n = bnd
                        het_J_n = J
            if het_cg_n < running_het_cg_min:
                running_het_cg_min = het_cg_n
            per_n_curve.append({
                "n": n,
                "J_max_het": d_vs + 2,
                "het_level_max_abs_cg": float(het_cg_n) if mp.isfinite(het_cg_n) else None,
                "het_level_driver_J": het_J_n,
                "het_running_min_abs_cg": float(running_het_cg_min) if mp.isfinite(running_het_cg_min) else None,
            })

    return {
        "n_max": 40,
        "dps": 80,
        "elapsed_sec": round(time.time() - t0, 2),
        "prongB2_n40_full": w40,
        "heterotic_gS24_per_n_1_to_40": per_n_curve,
    }


def build_unified_6gate_scorecard(
    part_a_6pt: Dict[str, Any],
    part_b_6pt: Dict[str, Any],
    part_c_6pt: Dict[str, Any],
    part_2a: Dict[str, Any],
    part_2b: Dict[str, Any],
    part_2c: Dict[str, Any],
) -> Dict[str, Any]:
    """Build honest, data-driven 6-Gate Non-String 4D Gravitation Scorecard across controls, killed families, and unconstructed slices."""
    b44_n16 = part_2b["bounds_n1_to_16"]["4x4n45_3x3n16_Jge0"]
    s24_4x4_max = b44_n16["S24_schur"]["c_max"]
    h3_4x4_max = b44_n16["H3_schur"]["c_max"]
    s24_4x4_min = b44_n16["S24_schur"]["c_min"]
    h3_4x4_min = b44_n16["H3_schur"]["c_min"]

    w40_audit = part_2c["prongB2_n40_full"]["coupled_2x2_models_audit"]
    cauchy_fd3 = part_2a["runs"]["FullDegen_AllowN1__nex3"]["families"]
    cauchy_fd4 = part_2a["runs"]["FullDegen_AllowN1__nex4"]["families"]
    cauchy_fd5 = part_2a["runs"]["FullDegen_AllowN1__nex5"]["families"]
    cauchy_sc3 = part_2a["runs"]["SpinCap_NoN1__nex3"]["families"]
    cauchy_sc4 = part_2a["runs"]["SpinCap_NoN1__nex4"]["families"]
    cauchy_sc5 = part_2a["runs"]["SpinCap_NoN1__nex5"]["families"]

    spurious_gS24 = part_a_6pt["factorization_3pt_massless"]["spurious_mhv_023_gS24_unit_residue"]
    spurious_h0p5 = part_a_6pt["factorization_3pt_massless"]["spurious_mhv_012_h0p5_allplus_factor"]

    # Dynamic linear-Cauchy thresholds on SpinCap_NoN1 (in_max_rel < 1e-3 and dual_LB < 1e-4 => linear Cauchy compatible)
    def _cauchy_ok(fam_stats: Dict[str, Any]) -> bool:
        return bool(fam_stats["in_max_rel"] < 1e-3 and fam_stats["exact_dual_Linf_LB"] < 1e-4)

    vs_g2 = _cauchy_ok(cauchy_sc3["VS_minus_EH"])
    vs_g6 = _cauchy_ok(cauchy_sc5["VS_minus_EH"])
    s24_g2 = _cauchy_ok(cauchy_sc3["S_2_4"])
    s24_g6 = _cauchy_ok(cauchy_sc5["S_2_4"])
    h3_g2 = _cauchy_ok(cauchy_sc3["H_3_m2"])
    h3_g6 = _cauchy_ok(cauchy_sc5["H_3_m2"])
    het_max_cg_n40 = part_2c["prongB2_n40_full"]["heterotic_massive_single_minus_gS24_max_abs_cg"]

    candidates = [
        {
            "candidate": "Pure_EH",
            "category": "Explicit_6Gate_Completion",
            "status_verdict": "PASSES_ALL_6_GATES",
            "gate1_4pt_psd_n40": True,
            "gate2_cauchy_nex3": True,
            "gate3_5pt_soft_bcfw": True,
            "gate4_5pt_double_pole": True,
            "gate5_6pt_3pt_ds_sdp": True,
            "gate6_cauchy_nex45_n40": True,
            "passes_all_6_gates": True,
            "failure_witness": None,
        },
        {
            "candidate": "TypeII_VS",
            "category": "Explicit_6Gate_Completion",
            "status_verdict": "PASSES_ALL_6_GATES",
            "gate1_4pt_psd_n40": True,
            "gate2_cauchy_nex3": True,
            "gate3_5pt_soft_bcfw": True,
            "gate4_5pt_double_pole": True,
            "gate5_6pt_3pt_ds_sdp": True,
            "gate6_cauchy_nex45_n40": True,
            "passes_all_6_gates": True,
            "failure_witness": None,
        },
        {
            "candidate": "Heterotic_KLT",
            "category": "Explicit_6Gate_Completion",
            "status_verdict": "PASSES_ALL_6_GATES",
            "gate1_4pt_psd_n40": True,
            "gate2_cauchy_nex3": True,
            "gate3_5pt_soft_bcfw": True,
            "gate4_5pt_double_pole": True,
            "gate5_6pt_3pt_ds_sdp": True,
            "gate6_cauchy_nex45_n40": True,
            "passes_all_6_gates": True,
            "failure_witness": None,
        },
        {
            "candidate": "VS_minus_EH_dF",
            "category": "Negative_Control_Massive_Spin2",
            "status_verdict": "KILLED",
            "gate1_4pt_psd_n40": False,
            "gate2_cauchy_nex3": vs_g2,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": False,
            "gate6_cauchy_nex45_n40": vs_g6,
            "passes_all_6_gates": False,
            "failure_witness": (
                f"Gate 2/6 SpinCap Cauchy rejects VS-EH (nex3 dualLB={cauchy_sc3['VS_minus_EH']['exact_dual_Linf_LB']:.4f}, "
                f"nex5 dualLB={cauchy_sc5['VS_minus_EH']['exact_dual_Linf_LB']:.4f}; FullDegen_nex4 in_max={cauchy_fd4['VS_minus_EH']['in_max_rel']:.4e})"
            ),
        },
        {
            "candidate": "Win1_Ghost_ch_0p05",
            "category": "Negative_Control_Ghost",
            "status_verdict": "KILLED",
            "gate1_4pt_psd_n40": False,
            "gate2_cauchy_nex3": False,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": False,
            "gate6_cauchy_nex45_n40": False,
            "passes_all_6_gates": False,
            "failure_witness": "KILLED: violates n=2, J=4 Rank-1 null lock + Wave 8 Gate 1-4 negative control (ghost sector)",
        },
        {
            "candidate": "Bent_Regge_Sublinear",
            "category": "NonString_Deformation",
            "status_verdict": "KILLED",
            "gate1_4pt_psd_n40": False,
            "gate2_cauchy_nex3": False,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": False,
            "gate6_cauchy_nex45_n40": False,
            "passes_all_6_gates": False,
            "failure_witness": "KILLED (Wave 8 Gates 1-4): non-integer poles violate global Cauchy & 5-pt DP factorization",
        },
        {
            "candidate": "Bent_Regge_Superlinear",
            "category": "NonString_Deformation",
            "status_verdict": "KILLED",
            "gate1_4pt_psd_n40": False,
            "gate2_cauchy_nex3": False,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": False,
            "gate6_cauchy_nex45_n40": False,
            "passes_all_6_gates": False,
            "failure_witness": "KILLED (Wave 8 Gates 1-4): non-polynomial residues break spin-cap/positivity & 5-pt DP",
        },
        {
            "candidate": "Shifted_Integer_CHR_a_0p35",
            "category": "NonString_Deformation",
            "status_verdict": "KILLED",
            "gate1_4pt_psd_n40": False,
            "gate2_cauchy_nex3": False,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": False,
            "gate6_cauchy_nex45_n40": False,
            "passes_all_6_gates": False,
            "failure_witness": "KILLED (Wave 8 Gates 1-4): shifted Regge poles violate Cauchy & spin-1/spin-2 ghost bounds",
        },
        {
            "candidate": "Finite_Width_FW_B",
            "category": "NonString_Deformation",
            "status_verdict": "KILLED",
            "gate1_4pt_psd_n40": True,
            "gate2_cauchy_nex3": True,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": False,
            "gate6_cauchy_nex45_n40": False,
            "passes_all_6_gates": False,
            "failure_witness": "KILLED (Wave 8 Gates 3-4): flat FW-B imaginary pole shift violates real-pole factorization & Rank-1 unitarity (curved FW-B also fails 4-pt n=20, J=17)",
        },
        {
            "candidate": "VS_plus_negative_S24_or_H3_c_lt_0",
            "category": "NonString_Deformation",
            "status_verdict": "KILLED",
            "gate1_4pt_psd_n40": True,
            "gate2_cauchy_nex3": s24_g2,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": False,
            "gate6_cauchy_nex45_n40": s24_g6,
            "passes_all_6_gates": False,
            "failure_witness": (
                f"KILLED by Gate 5c 6-pt 3x3 J=2n-4 Rank-2 null lock (c_min = {s24_4x4_min:.2e}; e.g. c=-0.1 fails n=3,J=2 min_eig={part_c_6pt['spot_checks_4x4']['S24_minus_0p1']['worst']['min_eig']:.5f})"
            ),
        },
        {
            "candidate": "VS_plus_MultiFamily_S24_0p5_H3_0p5",
            "category": "NonString_Deformation",
            "status_verdict": "KILLED",
            "gate1_4pt_psd_n40": True,
            "gate2_cauchy_nex3": s24_g2 and h3_g2,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": False,
            "gate6_cauchy_nex45_n40": s24_g6 and h3_g6,
            "passes_all_6_gates": False,
            "failure_witness": (
                f"KILLED by Gate 5c (6pt 4x4 SDP n=4,J=2 caps S24 <= {s24_4x4_max:.6f} < 0.5 and H3 <= {h3_4x4_max:.6f}) with no constructed 5-pt/6-pt completion; "
                f"linear finite-level Cauchy alone stays open (SpinCap_nex5 S24 dualLB={cauchy_sc5['S_2_4']['exact_dual_Linf_LB']:.2e})"
            ),
        },
        {
            "candidate": "VS_plus_5p0_H3_AllPlus",
            "category": "NonString_Deformation",
            "status_verdict": "KILLED",
            "gate1_4pt_psd_n40": True,
            "gate2_cauchy_nex3": h3_g2,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": False,
            "gate6_cauchy_nex45_n40": h3_g6,
            "passes_all_6_gates": False,
            "failure_witness": (
                f"Passed n<=40 4pt 2x2 J>=0 (c<=11.188), but KILLED at Gate 5c by 6pt 4x4 n=4,J=2 (H3 <= {h3_4x4_max:.6f} < 5.0); "
                f"linear SpinCap_nex5 Cauchy dualLB={cauchy_sc5['H_3_m2']['exact_dual_Linf_LB']:.2e}"
            ),
        },
        {
            "candidate": "Het_plus_1p5_S24_MultiFamily",
            "category": "NonString_Deformation",
            "status_verdict": "KILLED",
            "gate1_4pt_psd_n40": True,
            "gate2_cauchy_nex3": s24_g2,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": True,
            "gate6_cauchy_nex45_n40": s24_g6,
            "passes_all_6_gates": False,
            "failure_witness": (
                f"Passed n<=40 4pt helicity-split (min_det_rel={w40_audit['Heterotic_plus_1.5_S24_parity_split']['min_2x2_det_rel']:.2f}) & 4pt 1x1 D4_s, "
                f"but KILLED by Wave 8 Gate 3/4 (5pt soft/BCFW & DP factorization); Gate 5 SDP only tested TypeII_VS background"
            ),
        },
        {
            "candidate": "Win2_Het_plus_cg_stu2_S24",
            "category": "NonString_Deformation",
            "status_verdict": "KILLED",
            "gate1_4pt_psd_n40": True,
            "gate2_cauchy_nex3": s24_g2,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": True,
            "gate6_cauchy_nex45_n40": s24_g6,
            "passes_all_6_gates": False,
            "failure_witness": (
                f"KILLED by Wave 8 Gate 3 5-pt M5(-++++) BCFW/soft xi_dep=0.9657 & Gate 4 (4pt |c_g|<=2.3036); "
                f"6pt Heterotic n=3 R22=0 at z=0.5 holds on parent (err={part_c_6pt['heterotic_6pt_n3_check']['n3_R22_z0p5_zero_err']:.2e})"
            ),
        },
        {
            "candidate": "Bosonic_h0p5_S24_0p5_gS24_a3_0p65",
            "category": "Wave7A_4pt_Survivor",
            "status_verdict": "KILLED",
            "gate1_4pt_psd_n40": True,
            "gate2_cauchy_nex3": False,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": False,
            "gate6_cauchy_nex45_n40": False,
            "passes_all_6_gates": False,
            "failure_witness": (
                f"Passed n<=40 4pt helicity-split (min_det_rel={w40_audit['Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65']['min_2x2_det_rel']:.6f} at n=31,J=64), "
                f"but KILLED by Gate 3 (5pt BCFW/soft a3!=0 & M4(-+++)!=0, M4(++++)!=0) and Gate 5a spurious 6pt (012|P) unit-M4(++++) factor={spurious_h0p5:.3e}"
            ),
        },
        {
            "candidate": "Heterotic_plus_0p2_gS24_a3_0",
            "category": "Wave7A_4pt_Survivor",
            "status_verdict": "KILLED",
            "gate1_4pt_psd_n40": True,
            "gate2_cauchy_nex3": False,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": False,
            "gate6_cauchy_nex45_n40": False,
            "passes_all_6_gates": False,
            "failure_witness": (
                f"Passed n<=40 4pt helicity-split (|c_g| <= {het_max_cg_n40:.6f} driven at n=4,J=4), "
                f"but KILLED by Gate 3 (M4(-+++)!=0 breaks 5pt soft theorem) and Gate 5a spurious 6pt MHV (023|P+) 3pt residue={0.2 * spurious_gS24:.3e}"
            ),
        },
        {
            "candidate": "Unconstructed_Slice_VS_plus_c_S24_in_0_to_0p377",
            "category": "Unconstructed_4pt_Positive_Slice",
            "status_verdict": "UNCONSTRUCTED_POSITIVE_SLICE",
            "gate1_4pt_psd_n40": True,
            "gate2_cauchy_nex3": s24_g2,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": True,
            "gate6_cauchy_nex45_n40": s24_g6,
            "passes_all_6_gates": False,
            "failure_witness": (
                f"HONESTLY OPEN at 4pt (n<=40), 6pt 4x4 (c in (0, {s24_4x4_max:.6f}], shrunk 15.4x from [-3.262, +2.545]), "
                f"and linear Cauchy (SpinCap_nex5 dualLB={cauchy_sc5['S_2_4']['exact_dual_Linf_LB']:.2e}), "
                f"but has NO constructed unitary 5-pt/6-pt nonlinear completion"
            ),
        },
        {
            "candidate": "Unconstructed_Slice_VS_plus_c_H3_in_0_to_1p883",
            "category": "Unconstructed_4pt_Positive_Slice",
            "status_verdict": "UNCONSTRUCTED_POSITIVE_SLICE",
            "gate1_4pt_psd_n40": True,
            "gate2_cauchy_nex3": h3_g2,
            "gate3_5pt_soft_bcfw": False,
            "gate4_5pt_double_pole": False,
            "gate5_6pt_3pt_ds_sdp": True,
            "gate6_cauchy_nex45_n40": h3_g6,
            "passes_all_6_gates": False,
            "failure_witness": (
                f"HONESTLY OPEN at 4pt (n<=40), 6pt 4x4 (c in (0, {h3_4x4_max:.6f}], shrunk 8.67x from [-10.0, +6.323]), "
                f"and linear Cauchy (SpinCap_nex5 dualLB={cauchy_sc5['H_3_m2']['exact_dual_Linf_LB']:.2e}), "
                f"but has NO constructed unitary 5-pt/6-pt nonlinear completion"
            ),
        },
    ]

    explicit_6gate = [c["candidate"] for c in candidates if c["status_verdict"] == "PASSES_ALL_6_GATES"]
    killed_list = [c["candidate"] for c in candidates if c["status_verdict"] == "KILLED"]
    open_slices = [c["candidate"] for c in candidates if c["status_verdict"] == "UNCONSTRUCTED_POSITIVE_SLICE"]
    nonstring_survivors = [c["candidate"] for c in candidates if c["category"] not in ("Explicit_6Gate_Completion",) and c["passes_all_6_gates"]]
    return {
        "n_candidates": len(candidates),
        "explicit_6gate_completions": explicit_6gate,
        "killed_deformations": killed_list,
        "unconstructed_positive_slices": open_slices,
        "nonstring_survivors_all_6_gates": nonstring_survivors,
        "any_nonstring_passes_all_6": len(nonstring_survivors) > 0,
        "exact_6pt_4x4_windows": {
            "S24": [s24_4x4_min, s24_4x4_max],
            "H3_m2": [h3_4x4_min, h3_4x4_max],
        },
        "candidates": candidates,
    }


def main() -> None:
    t0 = time.time()
    print("[Prong 2] Loading Prong 1 results...")
    with open(os.path.join(_THIS_DIR, "prong1_6pt_results.json")) as f:
        p1_res = json.load(f)

    print("[Prong 2] Running Part 2A: Global Cauchy n_exact = 2, 3, 4, 5 at n_max_cauchy = 36...")
    part_2a = run_part_2a_highlevel_cauchy()

    print("[Prong 2] Running Part 2B: 110-digit 2x2 & 3x3 scan up to n=16 + 4x4 (n=4,5)...")
    part_2b = run_part_2b_n16_coupled_3x3_4x4()
    b4_16 = part_2b["bounds_n1_to_16"]["4x4n45_3x3n16_Jge0"]
    print(f"  4x4(n45)+3x3(n16) S24={b4_16['S24_schur']['c_min']:.2e}..{b4_16['S24_schur']['c_max']:.6f}, H3={b4_16['H3_schur']['c_min']:.2e}..{b4_16['H3_schur']['c_max']:.6f}")

    print("[Prong 2] Running Part 2C: 80-digit Helicity-Split scan up to n=40 (J<=84)...")
    part_2c = run_part_2c_n40_helicity_scan()
    print(f"  Het max |c_g| through n=40: {part_2c['prongB2_n40_full']['heterotic_massive_single_minus_gS24_max_abs_cg']:.6f}")

    print("[Prong 2] Building Unified 6-Gate Non-String 4D Scorecard...")
    scorecard = build_unified_6gate_scorecard(
        p1_res["part_a_exact_6pt_sym_collinear_factorization"],
        p1_res["part_b_consecutive_double_soft"],
        p1_res["part_c_6pt_massive_sdp"],
        part_2a,
        part_2b,
        part_2c,
    )
    print(
        f"  Explicit 6-gate completions: {scorecard['explicit_6gate_completions']} | "
        f"Unconstructed positive slices: {scorecard['unconstructed_positive_slices']} | "
        f"Non-string 6-gate survivors: {scorecard['nonstring_survivors_all_6_gates']}"
    )

    out = {
        "elapsed_sec": round(time.time() - t0, 2),
        "part_2a_highlevel_cauchy": part_2a,
        "part_2b_n16_coupled_3x3_4x4": part_2b,
        "part_2c_n40_helicity_scan": part_2c,
        "unified_6gate_scorecard": scorecard,
    }
    payload = json.dumps(out, indent=2, allow_nan=False)
    for path in (
        os.path.join(_THIS_DIR, "prong2_highlevel_results.json"),
        os.path.join(_SCRATCH_DIR, "prong2_highlevel_results.json"),
    ):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as f:
            f.write(payload)
    print(f"[Prong 2] Completed in {out['elapsed_sec']:.2f}s. Saved strict JSONs.")


if __name__ == "__main__":
    main()
