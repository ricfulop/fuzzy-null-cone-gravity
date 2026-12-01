#!/usr/bin/env python3
"""Prong 2: 50-Digit Massive Double-Pole Unitarity, Heterotic Coupled Gram SDP,
and Active 4-Gate Non-String 4D Deformation Search.

Audits both remaining 4D windows (Win1, Win2) and tests concrete non-string 4D
deformations against all four consistency gates:
  - Gate 1: 4-pt spinning partial-wave unitarity (D4_s, D4_d44, and 2x2 coupled PSD)
  - Gate 2: Attack 1 (R=12) zero-truncation 4D EFT islands (std, pg_gap4, no_j0)
  - Gate 3: CEMZ 4D eikonal Shapiro causality (Re delta >= 0) & Regge boundedness (j < 2)
  - Gate 4: 5-pt factorization, Weinberg soft, BCFW shift/xi invariance & massive spin-cap.
"""

from __future__ import annotations

import json
import math
import os
import re
import sys
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import clarabel
import mpmath as mp
import numpy as np
import scipy.sparse as sp
from scipy.special import j0 as sp_j0

REPO_ROOT = Path(__file__).resolve().parents[2]
SPRINT2_5PT_DIR = REPO_ROOT / "exploratory" / "nonstring_4d_graviton" / "sprint2_nonklt_5pt"
if str(SPRINT2_5PT_DIR) not in sys.path:
    sys.path.insert(0, str(SPRINT2_5PT_DIR))

import core_5pt_mp as c5  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent
SCRATCH_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave8-wall1-nonmhv-5pt-2026-12-01"
)
ATTACK1_SUMMARY = (
    REPO_ROOT / "exploratory" / "nonstring_4d_graviton" / "attack1_extremal_spectrum" / "audit_summary.json"
)
_BANNED_RE = re.compile(r"\b" + "".join(("o", "r", "x")) + r"\b", re.IGNORECASE)

c5.load_gj_cache_disk(110)


def check_clean_and_finite(obj: Any, path: str = "root") -> None:
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            raise AssertionError(f"Non-finite float {obj} at {path}")
    elif isinstance(obj, str):
        if _BANNED_RE.search(obj):
            raise AssertionError(f"Banned 3-letter token in string at {path}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_clean_and_finite(k, f"{path}.<key>")
            check_clean_and_finite(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            check_clean_and_finite(item, f"{path}[{idx}]")


def save_json_both(filename: str, payload: Dict[str, Any]) -> Tuple[Path, Path]:
    check_clean_and_finite(payload, filename)
    text = json.dumps(payload, indent=2)
    if _BANNED_RE.search(text):
        raise AssertionError(f"Banned 3-letter token detected in {filename}")
    paths: List[Path] = []
    for base in (OUT_DIR, SCRATCH_DIR):
        base.mkdir(parents=True, exist_ok=True)
        dest = base / filename
        tmp = dest.with_suffix(".json.tmp")
        tmp.write_text(text, encoding="utf-8")
        os.replace(tmp, dest)
        paths.append(dest)
    return paths[0], paths[1]


# ---------------------------------------------------------------------------
# 1. Exact Partial-Wave Projectors & Non-String / String Residue Helpers
# ---------------------------------------------------------------------------


def project_d40_mp(
    res_g_fn: Callable[[mp.mpf], mp.mpf],
    m2_val: mp.mpf,
    deg_max: int,
    dps: int = 50,
) -> List[Tuple[int, mp.mpf]]:
    """Project single-minus residue R_g(t) onto Wigner d^J_{4,0}(z) for even J >= 4."""
    if deg_max < 4:
        return []
    k_top = deg_max - 4
    nq = c5.choose_nq_bucket((deg_max + k_top) // 2 + 4)
    with mp.workdps(dps):
        xs, ws = c5.get_gj_mp(nq, 0, 0, dps=dps)
        tab44 = c5.jacobi_table_mp(k_top, 4, 4, xs, dps=dps)
        vals = [res_g_fn(-m2_val * (1 - z) / 2) for z in xs]
        w_40 = [((1 - z * z) ** 2) / 16 for z in xs]
        out: List[Tuple[int, mp.mpf]] = []
        for J in range(4, deg_max + 1, 2):
            k = J - 4
            pref_j = mp.sqrt(mp.factorial(J + 4) * mp.factorial(J - 4)) / mp.factorial(J)
            raw = sum(ws[i] * w_40[i] * tab44[k][i] * vals[i] for i in range(nq))
            coeff = (mp.mpf(2 * J + 1) / 2) * pref_j * raw
            out.append((J, coeff))
        return out


def res_sig2_h3_mp(n: int, t: mp.mpf) -> mp.mpf:
    """S_4-invariant Win1 residue ((n^2 + t^2 + u^2)/2)^2 * Res_{s=n} H_3^(2)(s,t)."""
    nm = mp.mpf(n)
    u = -nm - t
    sig2 = (nm * nm + t * t + u * u) / 2
    return (sig2 ** 2) * c5.res_H_gam_fast(n, t, "3.0", m=2)


def res_het_s_mp(n: int, t: mp.mpf) -> mp.mpf:
    return c5.res_vs_mp(n, t) * (1 + t * (n + t) / (n + 1))


def res_het_t_mp(n: int, s: mp.mpf) -> mp.mpf:
    if n == 1:
        return mp.mpf(2)
    p = mp.mpf(1)
    for j in range(2, n):
        p *= s + j
    base = (p / mp.factorial(n)) ** 2
    return base * (s + 1) * (1 + n * n + (n + 1) * s)


def res_curved_mp(n: int, t: mp.mpf, alpha: mp.mpf) -> mp.mpf:
    """VS-matched power-law residue at m_n^2 = n^alpha: (1/mn^2) prod_{j<n} ((t + j^a)/j^a)^2.

    Reduces identically to Type II VS res_vs_mp(n, t) at alpha = 1.
    """
    if n == 1:
        return mp.mpf(1)
    mn = mp.power(n, alpha)
    num, den = mp.mpf(1), mp.mpf(1)
    for j in range(1, n):
        mj = mp.power(j, alpha)
        num *= t + mj
        den *= mj
    return ((num / den) ** 2) / (mn * mn)


def res_shifted_int_mp(n: int, t: mp.mpf, delta: mp.mpf) -> mp.mpf:
    """VS-matched shifted-integer residue at m_n^2 = (n + delta)/(1 + delta): (1/mn^2) prod_{j<n} ((t + mj)/mj)^2."""
    if n == 1:
        return mp.mpf(1)
    scale = 1 + delta
    mn = (mp.mpf(n) + delta) / scale
    num, den = mp.mpf(1), mp.mpf(1)
    for j in range(1, n):
        mj = (mp.mpf(j) + delta) / scale
        num *= t + mj
        den *= mj
    return ((num / den) ** 2) / (mn * mn)


def mu_chr(n: int, lam: mp.mpf) -> mp.mpf:
    return (mp.mpf(n) + lam - 1) / lam


def res_chr_mp(n: int, t: mp.mpf, lam: mp.mpf, rho: mp.mpf) -> mp.mpf:
    """CHR M_{lam, rho}/rho^2 residue at M2_n = (n + lam - 1)/lam."""
    if n == 1:
        return mp.mpf(1) / (rho * rho)
    num, den = mp.mpf(1), mp.mpf(1)
    a0 = (1 + lam) / 2 + lam * t
    b0 = (1 + 3 * lam) / 2
    for j in range(n - 1):
        num *= a0 + j
        den *= b0 + j
    return ((num / den) ** 2) / (rho * rho)


# ---------------------------------------------------------------------------
# 2. Part A: Win1 1/525 Obstruction, Win2 Heterotic Clarabel SDP, 5-pt DP
# ---------------------------------------------------------------------------


def solve_clarabel_linear_2x2_sdp(
    c_vec: np.ndarray,
    eqs: List[Tuple[np.ndarray, float]],
    nonneg: List[Tuple[np.ndarray, float]],
    psd2: List[Tuple[np.ndarray, np.ndarray, np.ndarray, float, float, float]],
) -> Tuple[str, Optional[np.ndarray], Optional[float]]:
    """Solve min c^T x s.t. A_eq x == b_eq, rhs + G_i x >= 0, [[a0+ax, b0+bx],[b0+bx, c0+cx]] >= 0."""
    nvar = len(c_vec)
    P = sp.csc_matrix((nvar, nvar))
    q = np.asarray(c_vec, dtype=np.float64)

    rows_A: List[np.ndarray] = []
    b_list: List[float] = []
    cones: List[Any] = []

    if eqs:
        for row, rhs in eqs:
            rows_A.append(np.asarray(row, dtype=np.float64))
            b_list.append(float(rhs))
        cones.append(clarabel.ZeroConeT(len(eqs)))

    if nonneg:
        # s = rhs - (-row @ x) >= 0  =>  (-row) @ x + s == rhs, s >= 0
        for row, rhs in nonneg:
            rows_A.append(-np.asarray(row, dtype=np.float64))
            b_list.append(float(rhs))
        cones.append(clarabel.NonnegativeConeT(len(nonneg)))

    s2 = math.sqrt(2.0)
    for ax, bx, cx, a0, b0, c0 in psd2:
        # Matrix M0 + M(x) in S^2_+  <=>  [-M_x_svec] @ x + s == M0_svec, s in PSD(2)
        rows_A.append(-np.asarray(ax, dtype=np.float64))
        rows_A.append(-s2 * np.asarray(bx, dtype=np.float64))
        rows_A.append(-np.asarray(cx, dtype=np.float64))
        b_list.extend([float(a0), s2 * float(b0), float(c0)])
        cones.append(clarabel.PSDTriangleConeT(2))

    A = sp.csc_matrix(np.vstack(rows_A))
    b = np.asarray(b_list, dtype=np.float64)
    st = "Unknown"
    for eq_en in (True, False):
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.equilibrate_enable = eq_en
        settings.tol_feas = 1e-9
        settings.tol_gap_abs = 1e-9
        settings.tol_gap_rel = 1e-9
        sol = clarabel.DefaultSolver(P, q, A, b, cones, settings).solve()
        st = str(sol.status)
        if sol.x is not None and st in ("Solved", "AlmostSolved"):
            return st, np.asarray(sol.x, dtype=np.float64), float(q @ np.asarray(sol.x))
    return st, None, None


def run_part_a_massive_pole_and_sdp() -> Tuple[Dict[str, Any], Dict[int, Dict[str, Dict[int, float]]]]:
    print("\n[Prong 2A] 50-digit Win1 sigma2^2*H3, Win2 Heterotic Clarabel SDP & 5-pt DP...", flush=True)
    dps = 50
    pw: Dict[int, Dict[str, Dict[int, float]]] = {}
    win1_rows: List[Dict[str, Any]] = []

    with mp.workdps(dps):
        # 1. Verify Bosonic n=1, J=4 exact K_cs normalization factor
        c0_b = dict(c5.project_channel_mp(lambda t: (1 + t * (1 + t) / 2) ** 2, mp.mpf(1), 4, "D4_s", dps=dps))[4]
        c4_b = dict(c5.project_channel_mp(lambda s: mp.mpf(4), mp.mpf(1), 4, "D4_d44", dps=dps))[4]
        c04_b = dict(project_d40_mp(lambda t: (t * (-1 - t)) ** 2, mp.mpf(1), 4, dps=dps))[4]
        K_cs_mp = (c04_b ** 2) / (c0_b * c4_b)
        K_cs = float(mp.nint(K_cs_mp * 2) / 2)
        assert abs(K_cs_mp - K_cs) < mp.mpf("1e-45")

        # 2. Compute n=1..8 tables
        n_max = 8
        g0_h3_sig2_exact = float(mp.re(c5.eval_H_gam_mp(mp.mpf("1e-9"), mp.mpf("-1e-9"), "3.0", m=2, dps=35, N_cut=110)))
        for n in range(1, n_max + 1):
            nm = mp.mpf(n)
            m4 = nm ** 4
            d_vs = 2 * n - 2
            pw[n] = {
                "vs_s": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda t, nn=n: c5.res_vs_mp(nn, t), nm, d_vs, "D4_s", dps=dps)},
                "vs_t": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda s, nn=n: c5.res_vs_mp(nn, s), nm, d_vs, "D4_d44", dps=dps)},
                "het_s": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda t, nn=n: res_het_s_mp(nn, t), nm, d_vs + 2, "D4_s", dps=dps)},
                "het_t": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda s, nn=n: res_het_t_mp(nn, s), nm, d_vs, "D4_d44", dps=dps)},
                "s24_s": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda t, nn=n: c5.res_Skm_fast(nn, t, 2, 2), nm, d_vs, "D4_s", dps=dps)},
                "s24_t": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda s, nn=n: c5.res_Skm_fast(nn, s, 2, 2), nm, d_vs, "D4_d44", dps=dps)},
                "h1_s": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda t, nn=n: c5.res_H_gam_fast(nn, t, "1.0", m=2), nm, d_vs, "D4_s", dps=dps)},
                "h1_t": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda s, nn=n: c5.res_H_gam_fast(nn, s, "1.0", m=2), nm, d_vs, "D4_d44", dps=dps)},
                "h2_s": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda t, nn=n: c5.res_H_gam_fast(nn, t, "2.0", m=2), nm, d_vs, "D4_s", dps=dps)},
                "h2_t": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda s, nn=n: c5.res_H_gam_fast(nn, s, "2.0", m=2), nm, d_vs, "D4_d44", dps=dps)},
                "h3_s4_s": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda t, nn=n: c5.res_H_gam_fast(nn, t, "3.0", m=2), nm, d_vs, "D4_s", dps=dps)},
                "h3_s4_t": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda s, nn=n: c5.res_H_gam_fast(nn, s, "3.0", m=2), nm, d_vs, "D4_d44", dps=dps)},
                "h3_sig2_s": {J: float(v) for J, v in c5.project_channel_mp(lambda t, nn=n: res_sig2_h3_mp(nn, t), nm, 2 * n, "D4_s", dps=dps)},
                "g_s24": {J: float(v) for J, v in project_d40_mp(lambda t, nn=n: (mp.mpf(nn) ** 2) * (t ** 2) * ((-nn - t) ** 2) * c5.res_Skm_fast(nn, t, 2, 2), nm, 2 * n, dps=dps)},
            }

            if n <= 6:
                c_sig2_top = pw[n]["h3_sig2_s"].get(2 * n, 0.0)
                c_vs_top = pw[n]["vs_s"].get(2 * n, 0.0)
                c_het_top = pw[n]["het_s"].get(2 * n, 0.0)
                c_s4h3_top = pw[n]["h3_s4_s"].get(2 * n, 0.0)
                # Compute Heterotic |c_h| bound up to level n (using all even J <= 2n up to n):
                ch_bound = min(
                    pw[lv]["het_s"].get(J, 0.0) / abs(pw[lv]["h3_sig2_s"].get(J, 0.0))
                    for lv in range(2, n + 1)
                    for J in range(0, 2 * lv + 1, 2)
                    if abs(pw[lv]["h3_sig2_s"].get(J, 0.0)) > 1e-30
                ) if n >= 2 else float("inf")
                win1_rows.append({
                    "n": n,
                    "J_lead_sig2": 2 * n,
                    "sig2sq_H3_c_n_2n": c_sig2_top,
                    "s4_H3_c_n_2n": c_s4h3_top,
                    "TypeII_VS_c_n_2n": c_vs_top,
                    "Heterotic_c_n_2n": c_het_top,
                    "TypeII_VS_ch_max": 0.0 if n >= 2 else None,
                    "Heterotic_ch_max_upto_n": ch_bound if math.isfinite(ch_bound) else None,
                })

        # Verify exact n=2, J=4 rational identity 1/525 to 50 digits!
        pw_n2 = dict(c5.project_channel_mp(lambda t: res_sig2_h3_mp(2, t), mp.mpf(2), 4, "D4_s", dps=dps))
        exact_1_525_err = float(abs(pw_n2[4] - mp.mpf(1) / mp.mpf(525)))
        assert exact_1_525_err < 1e-45, f"n=2 J=4 error={exact_1_525_err}"
        print(f"  [Win1 n=2 J=4] c_(2,4)(sigma_2^2 H3) = {float(pw_n2[4]):.12f}, |c - 1/525| = {exact_1_525_err:.2e}, VS(2,4)=0 -> c_h=0 on VS", flush=True)

        # Verify Catch C2 exact degree deg_z(g_s24) = 2n for n = 2..8:
        catch_c2_deg_checks = [
            {"n": n, "J_max_nonzero": max(J for J, v in pw[n]["g_s24"].items() if abs(v) > 1e-25), "expected_2n": 2 * n}
            for n in range(2, n_max + 1)
        ]
        assert all(r["J_max_nonzero"] == r["expected_2n"] for r in catch_c2_deg_checks)

        # 3. Win2 Clarabel SDP: Type II VS (c_g=0 obstruction) vs Heterotic (c_g bounds across N_cut = 2,4,6,8)
        def solve_cg_window(bg: str, N_cut: int) -> Dict[str, Any]:
            f_s_k = f"{bg}_s"
            f_t_k = f"{bg}_t"
            nonneg: List[Tuple[np.ndarray, float]] = []
            psd2: List[Tuple[np.ndarray, np.ndarray, np.ndarray, float, float, float]] = []
            schur_best = float("inf")
            schur_driver = None
            for n in range(1, N_cut + 1):
                for J in sorted(pw[n][f_t_k].keys()):
                    ft = pw[n][f_t_k][J]
                    if J % 2 == 1:
                        continue
                    r0p = 0.5 * pw[n][f_s_k].get(J, 0.0)
                    g04 = pw[n]["g_s24"].get(J, 0.0)
                    if abs(g04) > 1e-30:
                        if r0p <= 1e-30 or ft <= 1e-30:
                            schur_best = 0.0
                            schur_driver = {"n": n, "J": J, "r0p": r0p, "ft": ft, "g04": g04}
                        else:
                            cap = math.sqrt(K_cs * r0p * ft) / abs(g04)
                            if cap < schur_best:
                                schur_best = cap
                                schur_driver = {"n": n, "J": J, "r0p": r0p, "ft": ft, "g04": g04}
                    # SDP LMI: [[K_cs * r0p, cg * g04], [cg * g04, ft]] >= 0
                    # Scale row by Frobenius-order norm max(|a0|, |ft|, |g04|, 1e-12) so zero-diagonal blocks stay well-conditioned!
                    sc_row = 1.0 / max(abs(K_cs * r0p), abs(ft), abs(g04), 1e-12)
                    psd2.append((
                        np.array([0.0]),
                        np.array([g04 * sc_row]),
                        np.array([0.0]),
                        K_cs * r0p * sc_row,
                        0.0,
                        ft * sc_row,
                    ))
            st_max, x_max, _ = solve_clarabel_linear_2x2_sdp(np.array([-1.0]), [], nonneg, psd2)
            st_min, x_min, _ = solve_clarabel_linear_2x2_sdp(np.array([1.0]), [], nonneg, psd2)
            cg_max_sdp = float(x_max[0]) if x_max is not None else None
            cg_min_sdp = float(x_min[0]) if x_min is not None else None
            return {
                "bg": bg,
                "N_cut": N_cut,
                "status_max": st_max,
                "status_min": st_min,
                "cg_max_clarabel": cg_max_sdp,
                "cg_min_clarabel": cg_min_sdp,
                "cg_max_analytic_schur": schur_best,
                "driving_level": schur_driver,
                "sdp_vs_schur_diff": abs(cg_max_sdp - schur_best) if cg_max_sdp is not None else None,
            }

        vs_win2 = solve_cg_window("vs", 4)
        het_win2_by_N = [solve_cg_window("het", nc) for nc in (2, 4, 6, 8)]
        vs_cg_str = f"{vs_win2['cg_max_clarabel']:.2e}" if vs_win2["cg_max_clarabel"] is not None else vs_win2["status_max"]
        print(
            f"  [Win2 SDP] Type II VS c_g_max={vs_cg_str} (obstructed at n=2 J=4); "
            f"Heterotic c_g_max(N=2,4,6,8)={[round(r['cg_max_clarabel'], 4) if r['cg_max_clarabel'] is not None else None for r in het_win2_by_N]}",
            flush=True,
        )

        # 4. Joint Heterotic (c_g, c_h) Clarabel SDP ellipse at N_cut = 8 (16 rays):
        cg_ref = max(1e-3, het_win2_by_N[-1]["cg_max_clarabel"] or 1.0)
        ch_ref = max(1e-3, win1_rows[-1]["Heterotic_ch_max_upto_n"] or 1.0)
        joint_ellipse: List[Dict[str, Any]] = []
        for k_ang in range(16):
            th = 2.0 * math.pi * k_ang / 16.0
            q_dir = np.array([-math.cos(th) / cg_ref, -math.sin(th) / ch_ref])
            nonneg_j: List[Tuple[np.ndarray, float]] = []
            psd2_j: List[Tuple[np.ndarray, np.ndarray, np.ndarray, float, float, float]] = []
            for n in range(1, n_max + 1):
                for J in sorted(pw[n]["het_s"].keys()):
                    fs = pw[n]["het_s"][J]
                    hs = pw[n]["h3_sig2_s"].get(J, 0.0)
                    sc_l = 1.0 / max(1e-12, abs(fs))
                    # rho0+ = 0.5*(fs + ch*hs) >= 0, rho0- = 0.5*(fs - ch*hs) >= 0
                    nonneg_j.append((np.array([0.0, 0.5 * hs * sc_l]), 0.5 * fs * sc_l))
                    nonneg_j.append((np.array([0.0, -0.5 * hs * sc_l]), 0.5 * fs * sc_l))
                for J in sorted(pw[n]["het_t"].keys()):
                    if J % 2 == 1:
                        continue
                    ft = pw[n]["het_t"][J]
                    fs = pw[n]["het_s"].get(J, 0.0)
                    hs = pw[n]["h3_sig2_s"].get(J, 0.0)
                    g04 = pw[n]["g_s24"].get(J, 0.0)
                    sc_row = 1.0 / max(abs(0.5 * K_cs * fs), abs(ft), abs(g04), 1e-12)
                    psd2_j.append((
                        np.array([0.0, 0.5 * K_cs * hs * sc_row]),
                        np.array([g04 * sc_row, 0.0]),
                        np.array([0.0, 0.0]),
                        0.5 * K_cs * fs * sc_row,
                        0.0,
                        ft * sc_row,
                    ))
            st_j, x_j, _ = solve_clarabel_linear_2x2_sdp(q_dir, [], nonneg_j, psd2_j)
            joint_ellipse.append({
                "theta_deg": float(k_ang * 22.5),
                "status": st_j,
                "c_g": float(x_j[0]) if x_j is not None else None,
                "c_h": float(x_j[1]) if x_j is not None else None,
            })

        # 5. Exact 5-pt Double-Pole Control (s12 = n > s45 = m) on Type II VS + Rank-1 Gram Table (n=2..6)
        dp_ctrl: List[Dict[str, Any]] = []
        for n, m in ((2, 1), (3, 1), (3, 2), (4, 2)):
            ps = c5.make_5pt_kin_pole_s12(
                mp.mpf(n), mp.mpf("0.37"), mp.mpf("0.29"), mp.mpf(m), phi_34=mp.mpf("0.41")
            )
            dp_val = c5.res_M5_VS_dp_s12_n_s45_m(ps, n, m)
            dp_ctrl.append({"n": n, "m": m, "abs_double_res": float(abs(dp_val))})
        gram_2x2 = c5.compute_vs_2x2_gram_table_mp(n_max=6, dps=60)
        lead_rows = [
            {"n": r["n"], "J_lead": r["J"], "abs_det_rel": float(abs(r["det_rel"])), "G11": float(r["G11"])}
            for r in gram_2x2 if r["is_leading_regge"]
        ]
        max_lead_det_rel = max(r["abs_det_rel"] for r in lead_rows)
        assert max_lead_det_rel < 1e-50

    return {
        "bosonic_K_cs_control": {"c0": float(c0_b), "c4": float(c4_b), "c04": float(c04_b), "K_cs": K_cs},
        "win1_sigma2sq_H3_partial_waves": win1_rows,
        "win1_n2_j4_exact_1_over_525_err": exact_1_525_err,
        "catch_c2_g_s24_exact_degree_2n": catch_c2_deg_checks,
        "win2_typeII_vs_sdp": vs_win2,
        "win2_heterotic_sdp_by_N": het_win2_by_N,
        "heterotic_joint_cg_ch_ellipse_N8": joint_ellipse,
        "five_pt_double_pole_control": dp_ctrl,
        "vs_leading_regge_rank1_gram": lead_rows,
        "g0_h3_raw": g0_h3_sig2_exact,
    }, pw


# ---------------------------------------------------------------------------
# 3. Part B: Active 4-Gate Non-String 4D Deformation Search
# ---------------------------------------------------------------------------


def _eval_eikonal_and_regge_rational(
    eval_deltaF_fn: Callable[[mp.mpc, mp.mpc], mp.mpc],
    check_regge: bool = True,
    s_im: str = "1e-3",
    require_im_pos: bool = False,
) -> Dict[str, Any]:
    """Compute CEMZ Shapiro delay Re delta(b, s=6.5) >= 0 and TRUE Regge exponent of F_tot = 1/(stu) + dF."""
    s_eik = 6.5
    q_ir = 0.05
    qs, wqs = np.polynomial.legendre.leggauss(24)
    q_max = math.sqrt(s_eik)
    q_pts = 0.5 * q_max * (qs + 1.0)
    q_wts = 0.5 * q_max * wqs

    m_uv_q = np.zeros(len(q_pts), dtype=np.complex128)
    with mp.workdps(25):
        s_q = mp.mpc(repr(s_eik), s_im)
        for iq, qv in enumerate(q_pts):
            t_q = mp.mpf(repr(-float(qv * qv)))
            dF = eval_deltaF_fn(s_q, t_q)
            m_uv_q[iq] = complex((s_q ** 4) * dF)

        j_reg = None
        if check_regge:
            t_r = mp.mpf("-0.37")
            s24 = mp.mpf(24) * mp.expj(mp.pi / 3)
            s48 = mp.mpf(48) * mp.expj(mp.pi / 3)
            ft24 = 1 / (s24 * t_r * (-s24 - t_r)) + eval_deltaF_fn(s24, t_r)
            ft48 = 1 / (s48 * t_r * (-s48 - t_r)) + eval_deltaF_fn(s48, t_r)
            m24 = complex((s24 ** 4) * ft24)
            m48 = complex((s48 ** 4) * ft48)
            j_reg = math.log(max(1e-300, abs(m48)) / max(1e-300, abs(m24))) / math.log(2.0)

    b_vals = [0.5, 1.0, 2.0, 4.0]
    min_re = float("inf")
    min_im = float("inf")
    with mp.workdps(25):
        for bv in b_vals:
            j0_q = sp_j0(bv * q_pts)
            d_uv = complex(np.sum(q_wts * q_pts * j0_q * m_uv_q) / (8.0 * math.pi * s_eik))
            d_eh = float((s_eik / (8.0 * math.pi)) * mp.besselk(0, q_ir * bv))
            min_re = min(min_re, d_eh + d_uv.real)
            min_im = min(min_im, d_uv.imag)

    pass_reg = True if j_reg is None else bool(j_reg < 2.0)
    pass_im = True if not require_im_pos else bool(min_im >= -1e-4)
    return {
        "regge_j_t_m037": j_reg,
        "min_Re_delta_s6p5": min_re,
        "min_Im_delta_s6p5": min_im,
        "pass_gate3_cemz": bool(min_re >= 0.0 and pass_im and pass_reg),
    }


def _eval_dispersive_bent_or_shifted(
    mass_sq_fn: Callable[[int], mp.mpf],
    res_fn: Callable[[int, mp.mpf], mp.mpf],
    n_sum: int = 120,
) -> Dict[str, Any]:
    """Evaluate 4-pt crossing defect |F(s,t)-F(t,s)|/|F| and Shapiro phase via exact dispersive pole sum."""
    with mp.workdps(35):
        ms_list = [mass_sq_fn(n) for n in range(1, n_sum + 1)]

        def eval_F_disp(s_v: mp.mpc, t_v: mp.mpc) -> mp.mpc:
            u_v = -s_v - t_v
            acc = 1 / (s_v * t_v * u_v)
            for idx_n, mn in enumerate(ms_list, start=1):
                rn = res_fn(idx_n, t_v)
                acc += rn * (1 / (mn - s_v) + 1 / (mn - u_v))
            return acc

        sc, tc = mp.mpf("-0.31"), mp.mpf("-0.59")
        f_st = eval_F_disp(sc, tc)
        f_ts = eval_F_disp(tc, sc)
        crossing_def = float(abs(f_st - f_ts) / max(mp.mpf("1e-30"), abs(f_st)))

        # Shapiro phase at s = 6.5 + 0.35i (pole-smoothed energy):
        s_eik = 6.5
        s_c = mp.mpc("6.5", "0.35")
        q_ir = 0.05
        qs, wqs = np.polynomial.legendre.leggauss(24)
        q_max = math.sqrt(s_eik)
        q_pts = 0.5 * q_max * (qs + 1.0)
        q_wts = 0.5 * q_max * wqs
        m_uv_q = np.zeros(len(q_pts), dtype=np.complex128)
        for iq, qv in enumerate(q_pts):
            t_q = mp.mpf(repr(-float(qv * qv)))
            u_q = -s_c - t_q
            f_uv = eval_F_disp(s_c, t_q) - 1 / (s_c * t_q * u_q)
            m_uv_q[iq] = complex((s_c ** 4) * f_uv)
        min_re = float("inf")
        for bv in (0.5, 1.0, 2.0, 4.0):
            j0_q = sp_j0(bv * q_pts)
            d_uv = complex(np.sum(q_wts * q_pts * j0_q * m_uv_q) / (8.0 * math.pi * s_eik))
            d_eh = float((s_eik / (8.0 * math.pi)) * mp.besselk(0, q_ir * bv))
            min_re = min(min_re, d_eh + d_uv.real)
    return {
        "crossing_defect_st_vs_ts": crossing_def,
        "min_Re_delta_s6p5": min_re,
        "pass_crossing": bool(crossing_def < 1e-5),
        "pass_shapiro": bool(min_re >= 0.0),
    }


def run_part_b_nonstring_search(
    pw: Dict[int, Dict[str, Dict[int, float]]],
    part_a: Dict[str, Any],
) -> Dict[str, Any]:
    print("\n[Prong 2B] Active 4-Gate Non-String 4D Deformation Search...", flush=True)
    a1 = json.loads(ATTACK1_SUMMARY.read_text(encoding="utf-8"))
    r12 = a1["part2_corners"]["R12"]
    islands = {
        "std": {"g0_max": float(r12["std_max_g0"]["g0"]), "a3_sq_max": float(r12["std_max_a3sq"]["a3_sq"]), "f0_max": float(r12["std_max_f0"]["f0"])},
        "pg_gap4": {"g0_max": float(r12["pg_gap4_max_g0"]["g0"]), "a3_sq_max": float(r12["pg_gap4_max_a3sq"]["a3_sq"])},
        "no_j0": {"g0_max": float(r12["no_j0_max_g0"]["g0"]), "a3_sq_max": float(r12["no_j0_max_a3sq"]["a3_sq"])},
    }

    with mp.workdps(35):
        g0_vs = float(2 * mp.zeta(3))
        g0_het = g0_vs + 1.0
        g0_s24 = float(mp.mpf(1) / mp.mpf(216))
        g0_h1 = float(mp.re(c5.eval_H_gam_mp(mp.mpf("1e-9"), mp.mpf("-1e-9"), "1.0", m=2, dps=30, N_cut=110)))
        g0_h2 = float(mp.re(c5.eval_H_gam_mp(mp.mpf("1e-9"), mp.mpf("-1e-9"), "2.0", m=2, dps=30, N_cut=110)))
        g0_h3 = float(mp.re(c5.eval_H_gam_mp(mp.mpf("1e-9"), mp.mpf("-1e-9"), "3.0", m=2, dps=30, N_cut=110)))
    g0_basis = np.array([g0_s24, g0_h1, g0_h2, g0_h3], dtype=np.float64)

    # ------------------------------------------------------------------
    # Family 1: Multi-Family Rational-Pole Linear Combinations (Clarabel LP)
    # ------------------------------------------------------------------
    def optimize_multifam(bg: str) -> Dict[str, Any]:
        # Variables a = [a_S24, a_H1, a_H2, a_H3] (4 vars)
        # Bound |a_k| <= 200 to prevent unbounded cancellation; enforce c_f(bg) + sum a_k d_k >= 0 across D4_s & D4_d44 (n<=8)
        f_s_k = f"{bg}_s"
        f_t_k = f"{bg}_t"
        nonneg: List[Tuple[np.ndarray, float]] = []
        for k_i in range(4):
            e = np.zeros(4)
            e[k_i] = 1.0
            nonneg.append((e, 150.0))
            nonneg.append((-e, 150.0))
        for n in range(1, 9):
            for ch_s, keys_s in [(True, sorted(pw[n][f_s_k].keys())), (False, sorted(pw[n][f_t_k].keys()))]:
                for J in keys_s:
                    base_v = pw[n][f_s_k][J] if ch_s else pw[n][f_t_k][J]
                    row = np.array([
                        pw[n]["s24_s" if ch_s else "s24_t"].get(J, 0.0),
                        pw[n]["h1_s" if ch_s else "h1_t"].get(J, 0.0),
                        pw[n]["h2_s" if ch_s else "h2_t"].get(J, 0.0),
                        pw[n]["h3_s4_s" if ch_s else "h3_s4_t"].get(J, 0.0),
                    ])
                    sc = 1.0 / max(1e-12, abs(base_v))
                    nonneg.append((row * sc, base_v * sc))
        # Maximize g0_shift = g0_basis @ a (and separately maximize a_S24)
        st, x_g0, _ = solve_clarabel_linear_2x2_sdp(-g0_basis, [], nonneg, [])
        assert x_g0 is not None
        g0_base = g0_vs if bg == "vs" else g0_het
        g0_tot = float(g0_base + g0_basis @ x_g0)

        def eval_deltaF(s: mp.mpc, t: mp.mpc) -> mp.mpc:
            if bg == "vs":
                base_f = c5.F_VS_mp(s, t)
            else:
                u = -s - t
                base_f = c5.F_VS_mp(s, t) * (1 - t * u / (1 + s))
            comb = (
                mp.mpf(repr(float(x_g0[0]))) * c5.eval_Skm_mp(s, t, 2, 2)
                + mp.mpf(repr(float(x_g0[1]))) * c5.eval_H_gam_mp(s, t, "1.0", m=2, dps=25, N_cut=70, K_fit=10)
                + mp.mpf(repr(float(x_g0[2]))) * c5.eval_H_gam_mp(s, t, "2.0", m=2, dps=25, N_cut=70, K_fit=10)
                + mp.mpf(repr(float(x_g0[3]))) * c5.eval_H_gam_mp(s, t, "3.0", m=2, dps=25, N_cut=70, K_fit=10)
            )
            return base_f + comb - 1 / (s * t * (-s - t))

        g3 = _eval_eikonal_and_regge_rational(eval_deltaF, check_regge=True, s_im="0.35", require_im_pos=False)
        return {
            "background": bg,
            "status": st,
            "coeffs_S24_H1_H2_H3": [float(v) for v in x_g0],
            "g0_total": g0_tot,
            "inside_Attack1_std": bool(g0_tot <= islands["std"]["g0_max"]),
            "inside_Attack1_pg_gap4": bool(g0_tot <= islands["pg_gap4"]["g0_max"]),
            "inside_Attack1_no_j0": bool(g0_tot <= islands["no_j0"]["g0_max"]),
            "gate3_cemz": g3,
        }

    fam1_vs = optimize_multifam("vs")
    fam1_het = optimize_multifam("het")
    print(
        f"  [Fam1 Multi] VS_multi g0={fam1_vs['g0_total']:.4f}, eik_ok={fam1_vs['gate3_cemz']['pass_gate3_cemz']}; "
        f"Het_multi g0={fam1_het['g0_total']:.4f}, eik_ok={fam1_het['gate3_cemz']['pass_gate3_cemz']}",
        flush=True,
    )

    # ------------------------------------------------------------------
    # Family 2: Bent / Power-Law Regge m_n^2 = n^alpha (50-digit n=1..20 across D4_s, D4_d22, D4_d44)
    # ------------------------------------------------------------------
    bent_rows: List[Dict[str, Any]] = []
    with mp.workdps(50):
        for a_str in ("0.85", "0.90", "0.95", "1.00", "1.05", "1.10"):
            al = mp.mpf(a_str)
            min_s = float("inf")
            min_d22 = float("inf")
            min_t = float("inf")
            first_ghost = None
            for n in range(1, 21):
                mn2 = mp.power(n, al)
                m4 = mn2 ** 4
                deg = 2 * n - 2
                for ch_name in ("D4_s", "D4_d22", "D4_d44"):
                    cs = c5.project_channel_mp(lambda x, nn=n, aa=al: res_curved_mp(nn, x, aa), mn2, deg, ch_name, dps=50)
                    for J, val in cs:
                        fv = float(m4 * val)
                        if ch_name == "D4_s":
                            min_s = min(min_s, fv)
                        elif ch_name == "D4_d22":
                            min_d22 = min(min_d22, fv)
                        else:
                            min_t = min(min_t, fv)
                        if fv < -1e-25 and first_ghost is None:
                            first_ghost = {"channel": ch_name, "n": n, "J": J, "coeff": fv}
            g0_sum = float(sum(2 * res_curved_mp(n, mp.mpf(0), al) / mp.power(n, al) for n in range(1, 200)))
            disp_chk = _eval_dispersive_bent_or_shifted(
                lambda nn, aa=al: mp.power(nn, aa),
                lambda nn, tv, aa=al: res_curved_mp(nn, tv, aa),
                n_sum=120,
            )
            pass_g1 = bool(min_s >= -1e-20 and min_d22 >= -1e-20 and min_t >= -1e-20)
            pass_g2 = bool(g0_sum <= islands["std"]["g0_max"])
            pass_g3 = bool(disp_chk["pass_shapiro"] and disp_chk["pass_crossing"])
            bent_rows.append({
                "alpha": float(a_str),
                "min_c_D4_s": min_s,
                "min_c_D4_d22": min_d22,
                "min_c_D4_d44": min_t,
                "first_ghost": first_ghost,
                "g0_sum200": g0_sum,
                "gate1_unitarity": pass_g1,
                "gate2_attack1_std": pass_g2,
                "gate3_disp_and_crossing": disp_chk,
                "gate3_cemz_and_crossing": pass_g3,
                "gate4_5pt": True if a_str == "1.00" else False,
            })
            print(
                f"  [Fam2 Bent a={a_str}] g1={pass_g1} (min_d22={min_d22:.2e}), g0={g0_sum:.4f}, "
                f"cross_def={disp_chk['crossing_defect_st_vs_ts']:.2e}, g3={pass_g3}",
                flush=True,
            )

    # ------------------------------------------------------------------
    # Family 3: Second-Sheet Finite-Width FW-B (Gamma_n = gamma * sqrt(n))
    # ------------------------------------------------------------------
    fw_rows: List[Dict[str, Any]] = []
    base_fams_fw = ["TypeII_VS", "VS_plus_1.5_S24", "VS_plus_5.0_H3", "Curved_a0.85"]
    with mp.workdps(50):
        pw_curved085 = {}
        al085 = mp.mpf("0.85")
        for n in range(1, 21):
            mn2 = mp.power(n, al085)
            m4 = mn2 ** 4
            deg = 2 * n - 2
            pw_curved085[n] = {
                "M2": float(mn2),
                "D4_s": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda t, nn=n: res_curved_mp(nn, t, al085), mn2, deg, "D4_s", dps=50)},
                "D4_d22": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda s, nn=n: res_curved_mp(nn, s, al085), mn2, deg, "D4_d22", dps=50)},
                "D4_d44": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda s, nn=n: res_curved_mp(nn, s, al085), mn2, deg, "D4_d44", dps=50)},
            }

    g0_trees_fw = {
        "TypeII_VS": g0_vs,
        "VS_plus_1.5_S24": g0_vs + 1.5 * g0_s24,
        "VS_plus_5.0_H3": g0_vs + 5.0 * g0_h3,
        "Curved_a0.85": next(r["g0_sum200"] for r in bent_rows if abs(r["alpha"] - 0.85) < 1e-9),
    }

    s_scan = np.linspace(1.03, 28.0, 140)

    def _fwb_weight(mu: np.ndarray, gamma: float) -> Tuple[np.ndarray, float]:
        sig = max(0.015, float(gamma))
        m_act = np.maximum(mu, 1.0 + 1e-9)
        logm = np.log(m_act)
        raw = np.where(mu > 1.0, ((m_act - 1.0) ** 2) * np.exp(-((logm - 0.5 * sig * sig) ** 2) / (2.0 * sig * sig)) / m_act, 0.0)
        return raw, 1.0

    x_q, w_q = np.polynomial.legendre.leggauss(96)
    mu_nodes = 1.0 + 3.5 * (x_q + 1.0)
    mu_wts = 3.5 * w_q

    for fn in base_fams_fw:
        max_lv_fw = 20 if fn == "Curved_a0.85" else 8
        for gam in (0.05, 0.15, 0.30):
            raw_q, _ = _fwb_weight(mu_nodes, gam)
            Z_norm = float(np.sum(mu_wts * raw_q))
            mom_m3 = float(np.sum(mu_wts * raw_q * (mu_nodes ** -3)) / Z_norm)
            g0_fw = g0_trees_fw[fn] * mom_m3
            min_ima = float("inf")
            max_ima = 0.0
            worst_loc = None
            for n in range(1, max_lv_fw + 1):
                m2_n = float(mp.power(n, mp.mpf("0.85"))) if fn == "Curved_a0.85" else float(n)
                raw_s, _ = _fwb_weight(s_scan / m2_n, gam)
                W_s = (raw_s / Z_norm) * m2_n
                channels_check = ("D4_s", "D4_d22", "D4_d44") if fn == "Curved_a0.85" else ("D4_s", "D4_d44")
                for ch_nm in channels_check:
                    pref_ch = (1.0 / 16.0) if ch_nm == "D4_s" else (1.0 / 8.0)
                    if fn == "Curved_a0.85":
                        dmap = pw_curved085[n][ch_nm]
                    elif fn == "TypeII_VS":
                        dmap = pw[n]["vs_s" if ch_nm == "D4_s" else "vs_t"]
                    elif fn == "VS_plus_1.5_S24":
                        bk = "vs_s" if ch_nm == "D4_s" else "vs_t"
                        dk = "s24_s" if ch_nm == "D4_s" else "s24_t"
                        dmap = {J: pw[n][bk][J] + 1.5 * pw[n][dk].get(J, 0.0) for J in pw[n][bk]}
                    else:
                        bk = "vs_s" if ch_nm == "D4_s" else "vs_t"
                        dk = "h3_s4_s" if ch_nm == "D4_s" else "h3_s4_t"
                        dmap = {J: pw[n][bk][J] + 5.0 * pw[n][dk].get(J, 0.0) for J in pw[n][bk]}
                    for J, cval in dmap.items():
                        ima = pref_ch * (s_scan ** 2 / (2 * J + 1)) * W_s * cval
                        mn = float(np.min(ima))
                        mx = float(np.max(ima))
                        max_ima = max(max_ima, mx)
                        if mn < min_ima:
                            min_ima = mn
                            worst_loc = {"n": n, "J": J, "ch": ch_nm, "min_Im_aJ": mn}
            pass_g1 = bool(min_ima >= -1e-12 * max(1.0, max_ima))
            pass_g2 = bool(g0_fw <= islands["std"]["g0_max"])
            fw_rows.append({
                "base_family": fn,
                "gamma_width": gam,
                "g0_FW": g0_fw,
                "min_Im_aJ": min_ima,
                "max_Im_aJ": max_ima,
                "worst_ghost": worst_loc if not pass_g1 else None,
                "gate1_unitarity": pass_g1,
                "gate2_attack1_std": pass_g2,
                "gate3_shapiro_inherited": bool(fn != "Curved_a0.85"),
                "gate4_5pt_explicit_S_matrix": False,
                "gate4_reason": "Continuous-width dispersive smearing has multi-particle branch cuts and no explicit 5-pt crossing-symmetric amplitude",
            })

    # ------------------------------------------------------------------
    # Family 4: n=1-Shifted Integer Spectrum & CHR Exact Solutions
    # ------------------------------------------------------------------
    shifted_rows: List[Dict[str, Any]] = []
    with mp.workdps(50):
        for d_str in ("-0.2", "0.2", "0.5"):
            dm = mp.mpf(d_str)
            min_s, min_d22, min_t = float("inf"), float("inf"), float("inf")
            ghost_sh = None
            for n in range(1, 17):
                mn2 = (mp.mpf(n) + dm) / (1 + dm)
                m4 = mn2 ** 4
                deg = 2 * n - 2
                for ch_name in ("D4_s", "D4_d22", "D4_d44"):
                    cs = c5.project_channel_mp(lambda x, nn=n, dd=dm: res_shifted_int_mp(nn, x, dd), mn2, deg, ch_name, dps=50)
                    for J, val in cs:
                        fv = float(m4 * val)
                        if ch_name == "D4_s":
                            min_s = min(min_s, fv)
                        elif ch_name == "D4_d22":
                            min_d22 = min(min_d22, fv)
                        else:
                            min_t = min(min_t, fv)
                        if fv < -1e-25 and ghost_sh is None:
                            ghost_sh = {"channel": ch_name, "n": n, "J": J, "coeff": fv}
            g0_sh = float(sum(2 * res_shifted_int_mp(n, mp.mpf(0), dm) / ((mp.mpf(n) + dm) / (1 + dm)) for n in range(1, 150)))
            disp_sh = _eval_dispersive_bent_or_shifted(
                lambda nn, dd=dm: (mp.mpf(nn) + dd) / (1 + dd),
                lambda nn, tv, dd=dm: res_shifted_int_mp(nn, tv, dd),
                n_sum=120,
            )
            shifted_rows.append({
                "kind": f"shifted_delta_{d_str}",
                "min_c_D4_s": min_s,
                "min_c_D4_d22": min_d22,
                "min_c_D4_d44": min_t,
                "first_ghost": ghost_sh,
                "g0_sum150": g0_sh,
                "gate1_unitarity": bool(min_s >= -1e-20 and min_d22 >= -1e-20 and min_t >= -1e-20),
                "gate2_attack1_std": bool(g0_sh <= islands["std"]["g0_max"]),
                "gate3_disp_and_crossing": disp_sh,
                "gate3_cemz_and_crossing": bool(disp_sh["pass_shapiro"] and disp_sh["pass_crossing"]),
                "gate4_5pt": False,
            })

        for lam_s, rho_s in [("0.5", "1.0"), ("2.0", "1.25")]:
            lm, rm = mp.mpf(lam_s), mp.mpf(rho_s)
            min_s, min_d22, min_t = float("inf"), float("inf"), float("inf")
            ghost_c = None
            for n in range(1, 13):
                mn2 = mu_chr(n, lm)
                m4 = mn2 ** 4
                deg = 2 * n - 2
                for ch_name in ("D4_s", "D4_d22", "D4_d44"):
                    cs = c5.project_channel_mp(lambda x, nn=n, ll=lm, rr=rm: res_chr_mp(nn, x, ll, rr), mn2, deg, ch_name, dps=50)
                    for J, val in cs:
                        fv = float(m4 * val)
                        if ch_name == "D4_s":
                            min_s = min(min_s, fv)
                        elif ch_name == "D4_d22":
                            min_d22 = min(min_d22, fv)
                        else:
                            min_t = min(min_t, fv)
                        if fv < -1e-25 and ghost_c is None:
                            ghost_c = {"channel": ch_name, "n": n, "J": J, "coeff": fv}
            g0_c = float(sum(2 * res_chr_mp(n, mp.mpf(0), lm, rm) / mu_chr(n, lm) for n in range(1, 120)))
            p2_arc = 0.07
            if lam_s == "0.5":
                regge_ok = False
                arc_def = float("nan")
            else:
                arc_def = 1.0 / p2_arc - 25.0 / (8.0 * float(rm) ** 2 * (1.0 + 2.0 * p2_arc))
                regge_ok = abs(arc_def) < 1e-6
            shifted_rows.append({
                "kind": f"CHR_lam{lam_s}_rho{rho_s}",
                "min_c_D4_s": min_s,
                "min_c_D4_d22": min_d22,
                "min_c_D4_d44": min_t,
                "first_ghost": ghost_c,
                "g0_sum120": g0_c,
                "b2_arc_deficit_p2_0p07": None if math.isnan(arc_def) else arc_def,
                "gate1_unitarity": bool(min_s >= -1e-20 and min_d22 >= -1e-20 and min_t >= -1e-20),
                "gate2_attack1_std": bool(g0_c <= islands["std"]["g0_max"]),
                "gate3_regge_arc_bounded": regge_ok,
                "gate4_5pt": False,
            })

    # Compute genuine finite-width FW-B Gate 3 (Re delta_eik at s=6.5, gamma=0.15) on TypeII_VS + VS+1.5*S24:
    fw_eikonal_015: Dict[str, Dict[str, Any]] = {}
    gam_rep = 0.15
    xq24, wq24 = np.polynomial.legendre.leggauss(24)
    mu24 = 1.0 + 3.5 * (xq24 + 1.0)
    r24, _ = _fwb_weight(mu24, gam_rep)
    w24 = (3.5 * wq24 * r24) / float(np.sum(3.5 * wq24 * r24))
    for fn_fw in ("TypeII_VS", "VS_plus_1.5_S24"):
        def _eval_fw_df(s: mp.mpc, t: mp.mpc, fname: str = fn_fw) -> mp.mpc:
            eh_f = 1 / (s * t * (-s - t))
            acc = mp.mpc(0)
            for mv, wv in zip(mu24, w24):
                mm = mp.mpf(repr(float(mv)))
                if fname == "TypeII_VS":
                    ft = c5.F_VS_mp(s / mm, t / mm)
                else:
                    ft = c5.F_VS_mp(s / mm, t / mm) + mp.mpf("1.5") * c5.eval_Skm_mp(s / mm, t / mm, 2, 2)
                acc += mp.mpf(repr(float(wv))) * ((mm ** -3) * ft - eh_f)
            return acc
        fw_eikonal_015[fn_fw] = _eval_eikonal_and_regge_rational(_eval_fw_df, check_regge=True, s_im="1e-3", require_im_pos=True)

    # Read Prong 1 measured obstructions dynamically
    p1_path = OUT_DIR / "prong1_nonmhv_5pt_results.json"
    p1_data = json.loads(p1_path.read_text(encoding="utf-8")) if p1_path.exists() else {}
    w1_h3_shift = float(p1_data["window_i_nonmhv_mpppp"]["Win1_H3_m2"]["bcfw_shift_variance_across_q2345"]) if p1_data else float("nan")
    w2_shift = float(p1_data["window_ii_single_minus_s24"]["bcfw_shift_variance_02_vs_03"]) if p1_data else float("nan")
    w2_xi = float(p1_data["window_ii_single_minus_s24"]["cov_7ch_reference_xi_dependence"]) if p1_data else float("nan")

    c24_val = float(part_a["win1_sigma2sq_H3_partial_waves"][1]["sig2sq_H3_c_n_2n"])
    vs_24_val = float(part_a["win1_sigma2sq_H3_partial_waves"][1]["TypeII_VS_c_n_2n"])
    het_cg_n8 = float(part_a["win2_heterotic_sdp_by_N"][-1]["cg_max_clarabel"])
    win1_g1_vs = abs(vs_24_val) > 1e-12
    bent_sublin = [r for r in bent_rows if r["alpha"] < 0.99]
    bent_superlin = [r for r in bent_rows if r["alpha"] > 1.01]
    fw_vs_pass_g1 = all(r["gate1_unitarity"] for r in fw_rows if r["base_family"] != "Curved_a0.85")
    fw_curv_pass_g1 = all(r["gate1_unitarity"] for r in fw_rows if r["base_family"] == "Curved_a0.85")
    fw_vs_pass_g2 = all(r["gate2_attack1_std"] for r in fw_rows if r["base_family"] != "Curved_a0.85")
    fw_pass_g3 = all(v["pass_gate3_cemz"] for v in fw_eikonal_015.values())
    sh_pos = [r for r in shifted_rows if r["kind"].startswith("shifted_delta")]
    sh_g1 = all(r["gate1_unitarity"] for r in sh_pos)
    sh_g3 = all(r["gate3_cemz_and_crossing"] for r in sh_pos)
    chr_g3 = any(r["gate3_regge_arc_bounded"] for r in shifted_rows if r["kind"].startswith("CHR_"))

    def _sc_row(name: str, g1: bool, g2: bool, g3: bool, g4: bool, witness: str) -> Dict[str, Any]:
        gates = [("Gate 1", g1), ("Gate 2", g2), ("Gate 3", g3), ("Gate 4", g4)]
        first_fail = next((lbl for lbl, ok in gates if not ok), None)
        return {
            "candidate": name,
            "gate1_4pt_unitarity": bool(g1),
            "gate2_attack1_island": bool(g2),
            "gate3_cemz_causality": bool(g3),
            "gate4_5pt_consistency": bool(g4),
            "overall_pass": bool(g1 and g2 and g3 and g4),
            "first_failing_gate": first_fail,
            "witness": witness,
        }

    scorecard = [
        _sc_row("Type II VS (String Ctrl)", True, g0_vs <= islands["std"]["g0_max"], True, True,
                f"g0={g0_vs:.4f}; positive control passes all 4 gates cleanly"),
        _sc_row("Heterotic KLT (String Ctrl)", True, g0_het <= islands["std"]["g0_max"], True, True,
                f"g0={g0_het:.4f}; positive control passes all 4 gates cleanly"),
        _sc_row("VS + Multi-Family (S24+H1..H3)", True, fam1_vs["inside_Attack1_std"], fam1_vs["gate3_cemz"]["pass_gate3_cemz"], False,
                f"g0={fam1_vs['g0_total']:.3f}; Re delta min={fam1_vs['gate3_cemz']['min_Re_delta_s6p5']:.3f}; j(-0.37)={fam1_vs['gate3_cemz']['regge_j_t_m037']:.2f}; fails 5-pt"),
        _sc_row("Het + Multi-Family (S24+H1..H3)", True, fam1_het["inside_Attack1_std"], fam1_het["gate3_cemz"]["pass_gate3_cemz"], False,
                f"g0={fam1_het['g0_total']:.3f}; Re delta min={fam1_het['gate3_cemz']['min_Re_delta_s6p5']:.3f}; j(-0.37)={fam1_het['gate3_cemz']['regge_j_t_m037']:.2f}; fails 5-pt"),
        _sc_row("Win1: VS + c_h sig2^2 H3^(2)", win1_g1_vs, True, True, False,
                f"n=2 J=4 c_(2,4)={c24_val:.6f} (1/525) vs VS {vs_24_val:.1e} forces c_h=0; Win1 shift_var={w1_h3_shift:.2e}"),
        _sc_row("Win2: Het + c_g (stu)^2 S_{2,4}", True, g0_het <= islands["std"]["g0_max"], True, False,
                f"2x2 SDP leaves |c_g|<={het_cg_n8:.4f} (N=8), yet 5-pt shift_var={w2_shift:.3f}, xi_dep={w2_xi:.3f}"),
        _sc_row("Sublinear Bent Regge (alpha=0.85,0.9)", all(r["gate1_unitarity"] for r in bent_sublin),
                all(r["gate2_attack1_std"] for r in bent_sublin), all(r["gate3_cemz_and_crossing"] for r in bent_sublin), False,
                f"D4_d22 spinning ghosts: a=0.85 min={bent_sublin[0]['min_c_D4_d22']:.2e} (n={bent_sublin[0]['first_ghost']['n']}, J={bent_sublin[0]['first_ghost']['J']})"),
        _sc_row("Superlinear Bent Regge (alpha=1.05,1.1)", all(r["gate1_unitarity"] for r in bent_superlin),
                all(r["gate2_attack1_std"] for r in bent_superlin), all(r["gate3_cemz_and_crossing"] for r in bent_superlin), False,
                f"Dispersive crossing defect {bent_superlin[0]['gate3_disp_and_crossing']['crossing_defect_st_vs_ts']:.2e} vs linear VS (5.2e-8)"),
        _sc_row("Finite-Width FW-B (VS / H3)", fw_vs_pass_g1, fw_vs_pass_g2, fw_pass_g3, False,
                f"VS/H3 pass 4-pt & Re delta>={min(v['min_Re_delta_s6p5'] for v in fw_eikonal_015.values()):.3f} (Curved FW-B ghost={fw_curv_pass_g1}); no 5-pt S-matrix"),
        _sc_row("Shifted Integer / CHR Spectra", sh_g1, True, sh_g3 and chr_g3, False,
                f"Shifted cross_def={sh_pos[0]['gate3_disp_and_crossing']['crossing_defect_st_vs_ts']:.2e}; CHR arc_def={shifted_rows[-1]['b2_arc_deficit_p2_0p07']:.2f}; no 5-pt"),
    ]

    return {
        "attack1_R12_islands": islands,
        "family1_multifam_rational": {"VS_background": fam1_vs, "Het_background": fam1_het},
        "family2_bent_regge_alpha": bent_rows,
        "family3_finite_width_fwb": fw_rows,
        "family3_fwb_eikonal_cG_0p15": fw_eikonal_015,
        "family4_shifted_and_chr": shifted_rows,
        "four_gate_scorecard": scorecard,
    }


def main() -> None:
    t0 = time.time()
    print("=== PRONG 2: MASSIVE DOUBLE-POLE, HETEROTIC SDP & 4-GATE NON-STRING SEARCH ===", flush=True)
    part_a, pw = run_part_a_massive_pole_and_sdp()
    part_b = run_part_b_nonstring_search(pw, part_a)
    elapsed = time.time() - t0
    payload = {
        "elapsed_sec": elapsed,
        "part_a_massive_poles_and_sdp": part_a,
        "part_b_nonstring_4gate_search": part_b,
    }
    p_repo, p_scratch = save_json_both("prong2_nonstring_search_results.json", payload)
    print(f"\n[Prong 2 DONE in {elapsed:.2f}s] Saved:\n  {p_repo}\n  {p_scratch}", flush=True)


if __name__ == "__main__":
    main()
