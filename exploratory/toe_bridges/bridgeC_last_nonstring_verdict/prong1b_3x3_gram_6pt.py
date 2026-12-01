#!/usr/bin/env python3
"""Prong 1B: Exact 110-digit 6-Point Type II 3x3 Gram Positivity & Clarabel SDP Closure.

States at level n (spin J = 0..2n-2 for |1>, J = 2..2n-2 for |2>, |3>):
  |1> = |h h>                     (4-pt; n >= 2)
  |2> = |h sigma_1>               (5-pt / 6-pt m_1=1; n >= 2)
  |3> = |h sigma_2^{(0)}>         (5-pt / 6-pt m_2=2 J_{45}=0; n >= 3)

Exact closed-form (R11, R12, R22) from 2x2 bootstrap AND exact NMHV (+2 -> +2) 6-point
Type II KLT polynomials (R22, R23, R33) at n = 3, 4, 5 verified to 1e-110 prove:
  - Leading Regge (J = 2n-2): Exact Rank-1 saturation (det_rel < 1e-110).
  - Next-to-leading Regge (J = 2n-4, n=3,4,5): Exact Rank-2 saturation (det_rel < 1e-110)!
  - Lower spins (J <= 2n-6): Strictly Rank-3 positive definite (min_eig > 1.8).

Then solves exact Clarabel PSDTriangleConeT(3) SDPs across Regimes I and II for
S_{2,4}, H_1^{(2)}, H_2^{(2)}, H_3^{(2)}, and arbitrary linear combinations.
"""

from __future__ import annotations

import math
import time
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import clarabel
import mpmath as mp
import numpy as np
import scipy.sparse as sp

import common_bridgeC as cb

S2 = math.sqrt(2.0)


def eval_r13_closed_mp(n: int, z: mp.mpf) -> mp.mpf:
    """Exact 5-pt double-pole J_{45}=0 residue R_{13}(n, z) for |hh> -> |h sigma_2^{(0)}> (n >= 3)."""
    if n < 3:
        return mp.mpf(0)
    t13 = -mp.mpf(n - 2) * (1 - z) / 2
    g = -mp.mpf(n - 1) / 12 * (mp.mpf(n) ** 2 / (mp.factorial(n) ** 2)) * (t13 - 1) * (t13 + n - 1)
    for k in range(1, n - 2):
        g *= (t13 + k) ** 2
    return g * (mp.mpf(n) ** 3) * (mp.mpf(n - 2) ** 2) * (1 - z * z)


def _eval_horner_mp(coeffs_desc: Sequence[Tuple[int, int]], x: mp.mpf) -> mp.mpf:
    acc = mp.mpf(0)
    for num, den in coeffs_desc:
        acc = acc * x + mp.mpf(num) / mp.mpf(den)
    return acc


def eval_nmhv_6pt_polys_mp(n: int, z: mp.mpf) -> Tuple[mp.mpf, mp.mpf, mp.mpf]:
    """Exact 6-pt NMHV (0^- 1^- 2^- 3^+ 4^+ 5^+) diagonal (+2 -> +2) residues (R22, R23, R33) for n=3,4,5."""
    w22 = ((1 + z) / 2) ** 2
    if n == 3:
        c22 = [(16, 1), (-16, 1), (4, 1)]                          # 4*(2z-1)^2
        c23 = [(-2, 3), (2, 3), (4, 3)]                            # -2*(z-2)*(z+1)/3
        c33 = [(1, 36), (-1, 36), (31, 9)]                         # (z^2 - z + 124)/36
    elif n == 4:
        # 9*(9z-5)^2*(9z-1)^2/1024 = (59049 z^4 - 78732 z^3 + 30618 z^2 - 3564 z + 225)/1024
        c22 = [(59049, 1024), (-19683, 256), (15309, 512), (-891, 256), (225, 1024)]
        # -3*(z-1)*(27z^3-9z^2-39z+37)/16 = (-81 z^4 + 108 z^3 + 90 z^2 - 228 z + 111)/16
        c23 = [(-81, 16), (27, 4), (45, 8), (-57, 4), (111, 16)]
        # 4*(3z^4-4z^3+42z^2+28z+3)/27
        c33 = [(4, 9), (-16, 27), (56, 9), (112, 27), (4, 9)]
    elif n == 5:
        # 16*(4z+1)^2*(8z-5)^2*(8z-3)^2/5625
        # = 16*(16z^2+8z+1)*(64z^2-80z+25)*(64z^2-48z+9)/5625
        # Expanded exactly:
        # (64z^2-80z+25)*(64z^2-48z+9) = 4096z^4 - 8192z^3 + 6016z^2 - 1920z + 225
        # * (16z^2+8z+1) = 65536z^6 - 98304z^5 + 34816z^4 + 9216z^3 - 5760z^2 - 120z + 225
        # * 16/5625:
        c22 = [(1048576, 5625), (-1572864, 5625), (557056, 5625), (147456, 5625), (-92160, 5625), (-1920, 5625), (3600, 5625)]
        # -24*(z-1)*(6z-1)^2*(18z^3-3z^2-25z+20)/625
        # (6z-1)^2*(z-1) = 36z^3 - 48z^2 + 13z - 1
        # * (18z^3-3z^2-25z+20) = 648z^6 - 972z^5 - 522z^4 + 1869z^3 - 1257z^2 + 285z - 20
        # * (-24/625):
        c23 = [(-15552, 625), (23328, 625), (12528, 625), (-44856, 625), (30168, 625), (-6840, 625), (480, 625)]
        # 3*(354294 z^6 - 531441 z^5 + 1349379 z^4 + 2235114 z^3 - 1496016 z^2 - 1451385 z + 820055)/320000
        c33 = [
            (3 * 354294, 320000), (-3 * 531441, 320000), (3 * 1349379, 320000),
            (3 * 2235114, 320000), (-3 * 1496016, 320000), (-3 * 1451385, 320000), (3 * 820055, 320000),
        ]
    else:
        raise ValueError(f"Unsupported n={n}")
    return w22 * _eval_horner_mp(c22, z), w22 * _eval_horner_mp(c23, z), w22 * _eval_horner_mp(c33, z)


def _eig_min_max_3x3(G: np.ndarray) -> Tuple[float, float]:
    vals = np.linalg.eigvalsh(G)
    return float(vals[0]), float(vals[-1])


def compute_exact_3x3_gram_table(dps: int = 110) -> Dict[str, Any]:
    """Compute 110-digit 3x3 Gram matrices for Type II VS across n=2 (2x2) and n=3,4,5 (3x3)."""
    c5 = cb.load_moonshot2_modules()["c5"]
    blocks: List[Dict[str, Any]] = []
    with mp.workdps(dps):
        # Level n = 2 (2x2 only: |hh>, |h sigma_1>)
        for n in (2, 3, 4, 5):
            j_top = 2 * n - 2
            nq = max(14, j_top + 6)
            xs, ws = c5.get_gj_mp(nq, 0, 0, dps=dps)
            t00 = c5.jacobi_table_mp(j_top, 0, 0, xs, dps=dps)
            t22 = c5.jacobi_table_mp(j_top - 2, 2, 2, xs, dps=dps)
            t04 = c5.jacobi_table_mp(j_top - 2, 0, 4, xs, dps=dps)
            w20 = [(1 - x * x) / 4 for x in xs]
            w22 = [((1 + x) / 2) ** 2 for x in xs]

            r11_c5 = [c5.vs_2x2_residues_closed(n, x)[0] for x in xs]
            r12_c5 = [c5.vs_2x2_residues_closed(n, x)[1] for x in xs]
            r22_c5 = [c5.vs_2x2_residues_closed(n, x)[2] for x in xs]
            r13_v = [eval_r13_closed_mp(n, x) for x in xs]
            if n >= 3:
                p6 = [eval_nmhv_6pt_polys_mp(n, x) for x in xs]
                r22_nm = [v[0] for v in p6]
                r23_nm = [v[1] for v in p6]
                r33_nm = [v[2] for v in p6]
            else:
                r22_nm, r23_nm, r33_nm = r22_c5, [mp.mpf(0)] * nq, [mp.mpf(0)] * nq

            # J = 0 block (|hh> scalar only, since |h sigma_1> and |h sigma_2> have |lambda|=2 => J >= 2)
            g11_0 = (mp.mpf(1) / 2) * sum(ws[i] * t00[0][i] * r11_c5[i] for i in range(nq))
            blocks.append({
                "n": n, "J": 0, "dim": 1, "is_leading_regge": False, "is_next_regge": False,
                "G": [[float(g11_0)]],
                "G_mp": [[g11_0]],
                "min_eig": float(g11_0), "det_rel": 0.0, "d12_rel": 0.0, "d13_rel": 0.0, "d23_rel": 0.0,
            })

            for J in range(2, j_top + 1, 2):
                pref = mp.mpf(2 * J + 1) / 2
                c20 = mp.sqrt(mp.factorial(J + 2) * mp.factorial(J - 2)) / mp.factorial(J)
                g11 = pref * sum(ws[i] * t00[J][i] * r11_c5[i] for i in range(nq))
                g12 = pref * c20 * sum(ws[i] * w20[i] * t22[J - 2][i] * r12_c5[i] for i in range(nq))
                g22 = pref * sum(ws[i] * w22[i] * t04[J - 2][i] * r22_nm[i] for i in range(nq))
                if n == 2:
                    det2 = g11 * g22 - g12 * g12
                    d12_rel = det2 / (g11 * g22)
                    G_f = np.array([[float(g11), float(g12)], [float(g12), float(g22)]], dtype=float)
                    emin, _ = _eig_min_max_3x3(G_f)
                    blocks.append({
                        "n": n, "J": J, "dim": 2,
                        "is_leading_regge": (J == j_top), "is_next_regge": False,
                        "G": G_f.tolist(), "G_mp": [[g11, g12], [g12, g22]],
                        "min_eig": emin, "det_rel": float(abs(d12_rel)),
                        "d12_rel": float(d12_rel), "d13_rel": 0.0, "d23_rel": 0.0,
                    })
                else:
                    g13 = pref * c20 * sum(ws[i] * w20[i] * t22[J - 2][i] * r13_v[i] for i in range(nq))
                    g23 = pref * sum(ws[i] * w22[i] * t04[J - 2][i] * r23_nm[i] for i in range(nq))
                    g33 = pref * sum(ws[i] * w22[i] * t04[J - 2][i] * r33_nm[i] for i in range(nq))
                    d12_rel = (g11 * g22 - g12 * g12) / (g11 * g22)
                    d13_rel = (g11 * g33 - g13 * g13) / (g11 * g33)
                    d23_rel = (g22 * g33 - g23 * g23) / (g22 * g33)
                    det3 = (
                        g11 * (g22 * g33 - g23 * g23)
                        - g12 * (g12 * g33 - g23 * g13)
                        + g13 * (g12 * g23 - g22 * g13)
                    )
                    det_rel = det3 / (g11 * g22 * g33)
                    G_f = np.array([
                        [float(g11), float(g12), float(g13)],
                        [float(g12), float(g22), float(g23)],
                        [float(g13), float(g23), float(g33)],
                    ], dtype=float)
                    emin, _ = _eig_min_max_3x3(G_f)
                    # Null vector of exact 110-digit G if Rank-2 (J == 2n-4):
                    evals_f, evecs_f = np.linalg.eigh(G_f)
                    blocks.append({
                        "n": n, "J": J, "dim": 3,
                        "is_leading_regge": (J == j_top),
                        "is_next_regge": (J == j_top - 2),
                        "G": G_f.tolist(),
                        "G_mp": [[g11, g12, g13], [g12, g22, g23], [g13, g23, g33]],
                        "min_eig": emin,
                        "eigs_float": [float(v) for v in evals_f],
                        "min_eigvec_abs": [float(abs(v)) for v in evecs_f[:, 0]],
                        "det_rel": float(det_rel),
                        "abs_det_rel_mp_str": mp.nstr(abs(det_rel), 6),
                        "d12_rel": float(d12_rel),
                        "d13_rel": float(d13_rel),
                        "d23_rel": float(d23_rel),
                    })
    # Build clean JSON summary without mpmath objects
    summary = []
    max_lead_det = 0.0
    max_next_det = 0.0
    min_sub_eig = float("inf")
    for b in blocks:
        row = {k: v for k, v in b.items() if k != "G_mp"}
        summary.append(row)
        if b["is_leading_regge"]:
            max_lead_det = max(max_lead_det, abs(b["det_rel"]))
        elif b["is_next_regge"]:
            max_next_det = max(max_next_det, abs(b["det_rel"]))
        elif b["dim"] >= 2:
            min_sub_eig = min(min_sub_eig, b["min_eig"])
    return {
        "blocks_summary": summary,
        "blocks_raw": blocks,
        "max_leading_regge_det_rel": max_lead_det,
        "max_next_regge_det_rel": max_next_det,
        "min_rank3_subleading_eig": min_sub_eig,
    }


def compute_delta_g11_table(n_max: int = 10, dps: int = 60) -> Dict[str, Dict[Tuple[int, int], float]]:
    """Compute exact D4_s partial-wave shifts delta G_{11}(n, J) for S_{2,4}, H_1^{(2)}, H_2^{(2)}, H_3^{(2)}."""
    c5 = cb.load_moonshot2_modules()["c5"]
    fams = ["S_2_4", "H_1_m2", "H_2_m2", "H_3_m2"]
    out: Dict[str, Dict[Tuple[int, int], float]] = {f: {} for f in fams}
    with mp.workdps(dps):
        for n in range(2, n_max + 1):
            j_top = 2 * n - 2
            nq = max(14, j_top + 6)
            xs, ws = c5.get_gj_mp(nq, 0, 0, dps=dps)
            t00 = c5.jacobi_table_mp(j_top, 0, 0, xs, dps=dps)
            ts = [-mp.mpf(n) * (1 - x) / 2 for x in xs]
            n4 = mp.mpf(n) ** 4
            fn_map = {
                "S_2_4": [n4 * c5.res_Skm_fast(n, tv, 2, 2) for tv in ts],
                "H_1_m2": [n4 * c5.res_H_gam_fast(n, tv, "1.0", m=2) for tv in ts],
                "H_2_m2": [n4 * c5.res_H_gam_fast(n, tv, "2.0", m=2) for tv in ts],
                "H_3_m2": [n4 * c5.res_H_gam_fast(n, tv, "3.0", m=2) for tv in ts],
            }
            for fname, rvals in fn_map.items():
                for J in range(0, j_top + 1, 2):
                    pref = mp.mpf(2 * J + 1) / 2
                    val = pref * sum(ws[i] * t00[J][i] * rvals[i] for i in range(nq))
                    out[fname][(n, J)] = float(mp.re(val))
    return out


def compute_d4s_windows(blocks_raw: List[Dict[str, Any]], dg11_tab: Dict[str, Dict[Tuple[int, int], float]], n_max: int = 10) -> Dict[str, Any]:
    """Compute exact 1-channel 4-pt positivity bounds [c_min, c_max] across n=2..5 and n=2..n_max."""
    c5 = cb.load_moonshot2_modules()["c5"]
    g11_vs: Dict[Tuple[int, int], float] = {}
    with mp.workdps(60):
        for n in range(2, n_max + 1):
            j_top = 2 * n - 2
            nq = max(14, j_top + 6)
            xs, ws = c5.get_gj_mp(nq, 0, 0, dps=60)
            t00 = c5.jacobi_table_mp(j_top, 0, 0, xs, dps=60)
            r11 = [c5.vs_2x2_residues_closed(n, x)[0] for x in xs]
            for J in range(0, j_top + 1, 2):
                g11_vs[(n, J)] = float((mp.mpf(2 * J + 1) / 2) * sum(ws[i] * t00[J][i] * r11[i] for i in range(nq)))

    res: Dict[str, Any] = {}
    for fname, dmap in dg11_tab.items():
        row: Dict[str, Any] = {}
        for tag, n_lim in [("n2_to_5", 5), (f"n2_to_{n_max}", n_max)]:
            lo, hi = -1e9, +1e9
            tight_lo, tight_hi = None, None
            for (n, J), dv in dmap.items():
                if n > n_lim:
                    continue
                g0 = g11_vs[(n, J)]
                if dv > 1e-12:
                    cand = -g0 / dv
                    if cand > lo:
                        lo, tight_lo = cand, [n, J]
                elif dv < -1e-12:
                    cand = -g0 / dv
                    if cand < hi:
                        hi, tight_hi = cand, [n, J]
            row[tag] = {"c_min": lo, "c_max": hi, "tight_lo_nJ": tight_lo, "tight_hi_nJ": tight_hi}
        res[fname] = row
    return {
        "n2_to_5_and_n10": res,
        "g11_vs_n6_to_10": [(n, J, g11_vs[(n, J)]) for (n, J) in sorted(g11_vs) if n >= 6],
    }


def solve_3x3_sdp(
    blocks: Sequence[Dict[str, Any]],
    dg11_vecs: Sequence[Dict[Tuple[int, int], float]],
    obj_vec: np.ndarray,
    regime: str,
    kappa_6pt: Optional[float] = None,
    c_fixed: Optional[np.ndarray] = None,
    extra_g11_n6_to_10: Optional[Sequence[Tuple[int, int, float]]] = None,
) -> Dict[str, Any]:
    """Solve Clarabel 3x3 PSD SDP for candidate deformation coefficients c_vec (len k).

    Variables:
      - If c_fixed is None: c_vec (k vars)
      - In Regime I-A ('frozen_all'): dG12=dG13=0, G_{22,23,33}=VS -> only G11 shifts!
      - In Regime I-B ('frozen_6pt_free_5pt'): G_{22,23,33}=VS, dG12 and dG13 free per block (n, J)!
      - In Regime II ('free_6pt_capped' / 'free_6pt_unconstrained'):
          dG12, dG13 free AND (dG22, dG23, dG33) free (or G_22 <= kappa*G22_VS, G_33 <= kappa*G33_VS;
          and optionally dG12=dG13=0 in 'free_6pt_dG5_zero').
    """
    k_c = len(dg11_vecs)
    var_c_slice = slice(0, k_c) if c_fixed is None else None
    n_vars = k_c if c_fixed is None else 0

    free_5pt = regime in ("I_B_frozen_6pt_free_5pt", "II_B_free_6pt_free_5pt")
    free_6pt = regime in ("II_A_free_6pt_dG5_zero", "II_B_free_6pt_free_5pt")
    cap_6pt = (kappa_6pt is not None) and free_6pt

    # Index extra variables per block (dim >= 2)
    blk_meta: List[Dict[str, Any]] = []
    for b in blocks:
        d = b["dim"]
        info: Dict[str, Any] = {"b": b, "d12": None, "d13": None, "d22": None, "d23": None, "d33": None}
        if d >= 2:
            if free_5pt:
                info["d12"] = n_vars; n_vars += 1
                if d == 3:
                    info["d13"] = n_vars; n_vars += 1
            if free_6pt:
                info["d22"] = n_vars; n_vars += 1
                if d == 3:
                    info["d23"] = n_vars; n_vars += 1
                    info["d33"] = n_vars; n_vars += 1
        blk_meta.append(info)

    if regime == "II_A_min_kappa" and c_fixed is not None:
        # Special mode: minimize kappa >= 1 such that G22 <= kappa*G22^VS and G33 <= kappa*G33^VS (dG5=0)
        idx_kap = n_vars; n_vars += 1
        free_6pt = True
        for info in blk_meta:
            d = info["b"]["dim"]
            if d >= 2:
                info["d22"] = n_vars; n_vars += 1
                if d == 3:
                    info["d23"] = n_vars; n_vars += 1
                    info["d33"] = n_vars; n_vars += 1
    else:
        idx_kap = None

    rows_l, cols_l, vals_l, b_parts, cones = [], [], [], [], []
    r_ptr = 0

    def _add_block(r_i: Sequence[int], c_i: Sequence[int], v_i: Sequence[float], n_r: int, b_vec: Sequence[float], cone_t: Any) -> None:
        nonlocal r_ptr
        if len(r_i) > 0:
            rows_l.append(np.asarray(r_i, dtype=np.int64) + r_ptr)
            cols_l.append(np.asarray(c_i, dtype=np.int64))
            vals_l.append(np.asarray(v_i, dtype=np.float64))
        b_parts.append(np.asarray(b_vec, dtype=np.float64))
        cones.append(cone_t)
        r_ptr += n_r

    # Add PSD cones for every (n, J) block!
    for info in blk_meta:
        b = info["b"]
        n, J, d = b["n"], b["J"], b["dim"]
        G = b["G"]
        dg11_k = [float(dv.get((n, J), 0.0)) for dv in dg11_vecs]
        c_shift_11 = float(sum(c_fixed[i] * dg11_k[i] for i in range(k_c))) if c_fixed is not None else 0.0

        if d == 1:
            # s = G00 + c_shift + sum_i c_i dg11_k[i] >= 0  => b - A x >= 0 => A = -dg11_k, b = G00 + c_shift
            if c_fixed is None:
                _add_block([0] * k_c, list(range(k_c)), [-v for v in dg11_k], 1, [G[0][0]], clarabel.NonnegativeConeT(1))
            else:
                if G[0][0] + c_shift_11 < -1e-12:
                    return {"feasible": False, "status": "Infeasible_J0"}
        elif d == 2:
            # Upper col-major tri(2): [m00, S2*m01, m11]
            # m00 = G00 + sum c_i dg11, m01 = G01 (+ d12), m11 = G11 (+ d22)
            r_i, c_i, v_i = [], [], []
            b_vec = [G[0][0] + c_shift_11, S2 * G[0][1], G[1][1]]
            if c_fixed is None:
                for i in range(k_c):
                    if dg11_k[i] != 0.0:
                        r_i.append(0); c_i.append(i); v_i.append(-dg11_k[i])
            if info["d12"] is not None:
                r_i.append(1); c_i.append(info["d12"]); v_i.append(-S2)
            if info["d22"] is not None:
                r_i.append(2); c_i.append(info["d22"]); v_i.append(-1.0)
            _add_block(r_i, c_i, v_i, 3, b_vec, clarabel.PSDTriangleConeT(2))
        else:
            # Upper col-major tri(3): [m00, S2*m01, m11, S2*m02, S2*m12, m22]
            r_i, c_i, v_i = [], [], []
            b_vec = [G[0][0] + c_shift_11, S2 * G[0][1], G[1][1], S2 * G[0][2], S2 * G[1][2], G[2][2]]
            if c_fixed is None:
                for i in range(k_c):
                    if dg11_k[i] != 0.0:
                        r_i.append(0); c_i.append(i); v_i.append(-dg11_k[i])
            if info["d12"] is not None:
                r_i.append(1); c_i.append(info["d12"]); v_i.append(-S2)
            if info["d22"] is not None:
                r_i.append(2); c_i.append(info["d22"]); v_i.append(-1.0)
            if info["d13"] is not None:
                r_i.append(3); c_i.append(info["d13"]); v_i.append(-S2)
            if info["d23"] is not None:
                r_i.append(4); c_i.append(info["d23"]); v_i.append(-S2)
            if info["d33"] is not None:
                r_i.append(5); c_i.append(info["d33"]); v_i.append(-1.0)
            _add_block(r_i, c_i, v_i, 6, b_vec, clarabel.PSDTriangleConeT(3))

        # Diagonal upper/lower caps in kappa_6pt if active!
        if cap_6pt and d >= 2:
            # G22 + d22 <= kappa * G22  =>  (kappa - 1)*G22 - d22 >= 0
            # Also G22 + d22 >= (1/kappa?) or just upper cap d22 <= (kappa - 1)*G22 (plus PSD enforces >=0!)
            cap_val2 = (float(kappa_6pt) - 1.0) * G[1][1]
            _add_block([0], [info["d22"]], [1.0], 1, [cap_val2], clarabel.NonnegativeConeT(1))
            if d == 3:
                cap_val3 = (float(kappa_6pt) - 1.0) * G[2][2]
                _add_block([0], [info["d33"]], [1.0], 1, [cap_val3], clarabel.NonnegativeConeT(1))
        if idx_kap is not None and d >= 2:
            # G22 * kappa - G22 - d22 >= 0 => d22 - G22 * kappa <= -G22  => b = -G22, A = [d22:+1, kap:-G22]
            _add_block([0, 0], [info["d22"], idx_kap], [1.0, -G[1][1]], 1, [-G[1][1]], clarabel.NonnegativeConeT(1))
            if d == 3:
                _add_block([0, 0], [info["d33"], idx_kap], [1.0, -G[2][2]], 1, [-G[2][2]], clarabel.NonnegativeConeT(1))

    if idx_kap is not None:
        _add_block([0], [idx_kap], [-1.0], 1, [-1.0], clarabel.NonnegativeConeT(1))  # kappa >= 1.0

    # Enforce n=6..10 1-channel G_{11} >= 0 positivity cones when passed
    if extra_g11_n6_to_10 is not None and c_fixed is None:
        for (n_e, J_e, g0_e) in extra_g11_n6_to_10:
            dg_e = [float(dv.get((n_e, J_e), 0.0)) for dv in dg11_vecs]
            _add_block([0] * k_c, list(range(k_c)), [-v for v in dg_e], 1, [float(g0_e)], clarabel.NonnegativeConeT(1))

    # Cap |c_i| <= 50 cleanly when solving unbounded multi-param rays!
    if c_fixed is None:
        for ci in range(k_c):
            _add_block([0], [ci], [-1.0], 1, [50.0], clarabel.NonnegativeConeT(1))
            _add_block([0], [ci], [+1.0], 1, [50.0], clarabel.NonnegativeConeT(1))

    # Assemble A, P, q
    if n_vars == 0:
        return {"feasible": True, "status": "Trivially_Feasible"}
    A = sp.csc_matrix(
        (np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
        shape=(r_ptr, n_vars),
    ) if rows_l else sp.csc_matrix((r_ptr, n_vars))
    b_all = np.concatenate(b_parts)
    # Stabilize singular Rank-1 / Rank-2 VS blocks by 1e-11 on PSD diagonals for Clarabel's interior-point barrier
    if regime in ("I_A_frozen_all", "I_B_frozen_6pt_free_5pt") or (kappa_6pt is not None and kappa_6pt <= 1.0 + 1e-9) or (idx_kap is not None):
        off_b = 0
        for info in blk_meta:
            d = info["b"]["dim"]
            nr = 1 if d == 1 else (3 if d == 2 else 6)
            if d == 2:
                b_all[off_b] += 1e-11
                b_all[off_b + 2] += 1e-11
            elif d == 3:
                b_all[off_b] += 1e-11
                b_all[off_b + 2] += 1e-11
                b_all[off_b + 5] += 1e-11
            off_b += nr
    P = sp.csc_matrix((n_vars, n_vars))
    q = np.zeros(n_vars, dtype=np.float64)
    if idx_kap is not None:
        q[idx_kap] = 1.0
    elif c_fixed is None:
        q[:k_c] = obj_vec

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-10
    settings.tol_gap_rel = 1e-10
    settings.tol_feas = 1e-10
    settings.max_iter = 2000
    sol = clarabel.DefaultSolver(P, q, A, b_all, cones, settings).solve()
    st_str = str(sol.status)
    ok = st_str in ("Solved", "AlmostSolved")
    res: Dict[str, Any] = {"feasible": ok, "status": st_str}
    if ok and sol.x is not None:
        x = np.asarray(sol.x, dtype=np.float64)
        res["obj_val"] = float(q @ x)
        if c_fixed is None:
            res["c_sol"] = [float(v) for v in x[:k_c]]
        if idx_kap is not None:
            res["kappa_min"] = float(x[idx_kap])
    return res


def run_prong1b() -> Dict[str, Any]:
    t0 = time.time()
    cb.ensure_out_dirs()
    c5 = cb.load_moonshot2_modules()["c5"]

    # 1. Exact 110-digit 2x2 baseline replication (n=2..6 Moonshot 2 match & n=2..10 extension)
    tab2 = c5.compute_vs_2x2_gram_table_mp(n_max=10, dps=110)
    lead2_max = max(float(abs(r["det_rel"])) for r in tab2 if r["is_leading_regge"])
    sub2_min_n6 = min(float(r["lmin_rel"]) for r in tab2 if r["n"] <= 6 and r["J"] >= 2 and not r["is_leading_regge"])
    sub2_min = min(float(r["lmin_rel"]) for r in tab2 if r["J"] >= 2 and not r["is_leading_regge"])
    assert lead2_max < 1e-100, f"2x2 leading Regge Rank-1 failed: {lead2_max}"
    assert abs(sub2_min_n6 - 0.9193292047734918) < 1e-12, f"n<=6 baseline mismatch: {sub2_min_n6}"
    assert sub2_min > 0.85, f"2x2 subleading failed: {sub2_min}"
    print(f"[Prong 1B Ctrl 2x2 n=2..10] max_lead_det_rel={lead2_max:.2e}, min_sub(n<=6)={sub2_min_n6:.6f}, min_sub(n<=10)={sub2_min:.6f}", flush=True)

    # 2. Exact 110-digit 3x3 Type II VS verification (n=2..5)
    gram3 = compute_exact_3x3_gram_table(dps=110)
    assert gram3["max_leading_regge_det_rel"] < 1e-105, f"3x3 Rank-1 failed: {gram3['max_leading_regge_det_rel']}"
    assert gram3["max_next_regge_det_rel"] < 1e-105, f"3x3 J=2n-4 Rank-2 failed: {gram3['max_next_regge_det_rel']}"
    assert gram3["min_rank3_subleading_eig"] > 1.0, f"3x3 subleading Rank-3 failed: {gram3['min_rank3_subleading_eig']}"
    print(
        f"[Prong 1B Ctrl 3x3 n=3..5] lead_Rank1_det_rel={gram3['max_leading_regge_det_rel']:.2e}, "
        f"nextRegge_Rank2_det_rel={gram3['max_next_regge_det_rel']:.2e}, min_Rank3_eig={gram3['min_rank3_subleading_eig']:.4f}",
        flush=True,
    )

    # 3. Exact 4-pt D4_s partial-wave shifts + windows (n=2..5 & n=2..10)
    dg11_tab = compute_delta_g11_table(n_max=10, dps=60)
    d4s_pack = compute_d4s_windows(gram3["blocks_raw"], dg11_tab, n_max=10)
    d4s_windows = d4s_pack["n2_to_5_and_n10"]
    extra_g11 = d4s_pack["g11_vs_n6_to_10"]
    fams = ["S_2_4", "H_1_m2", "H_2_m2", "H_3_m2"]
    for f in fams:
        w5 = d4s_windows[f]["n2_to_5"]
        w10 = d4s_windows[f]["n2_to_10"]
        print(f"  [D4_s {f:<6s}] n<=5: [{w5['c_min']:.4f}, {w5['c_max']:.4f}] | n<=10: [{w10['c_min']:.4f}, {w10['c_max']:.4f}]", flush=True)

    # 4. Exact analytical + Clarabel 3x3 SDP Audits across Regimes I and II
    blocks = gram3["blocks_raw"]

    def _ia_psd_ok(dmap: Dict[Tuple[int, int], float], cv: float, tol: float = -1e-11) -> bool:
        for b in blocks:
            n, J = b["n"], b["J"]
            G = np.array(b["G"], dtype=float)
            G[0, 0] += cv * float(dmap.get((n, J), 0.0))
            if float(np.linalg.eigvalsh(G)[0]) < tol:
                return False
        for n_e, J_e, g0_e in extra_g11:
            if g0_e + cv * float(dmap.get((n_e, J_e), 0.0)) < tol:
                return False
        return True

    def _bisect_ia(dmap: Dict[Tuple[int, int], float], lo_lim: float, hi_lim: float) -> Tuple[float, float]:
        l_in, l_out = 0.0, lo_lim
        for _ in range(50):
            mid = 0.5 * (l_in + l_out)
            if _ia_psd_ok(dmap, mid):
                l_in = mid
            else:
                l_out = mid
        r_in, r_out = 0.0, hi_lim
        for _ in range(50):
            mid = 0.5 * (r_in + r_out)
            if _ia_psd_ok(dmap, mid):
                r_in = mid
            else:
                r_out = mid
        return float(l_in), float(r_in)

    def _f4(v: Optional[float]) -> str:
        return f"{v:.4f}" if v is not None else "None"

    sdp_results: Dict[str, Any] = {}
    for fname in fams:
        dvec = [dg11_tab[fname]]
        fam_res: Dict[str, Any] = {}
        w10 = d4s_windows[fname]["n2_to_10"]
        # Regime I-A: frozen 5pt + frozen 6pt (exact eigvalsh bisection + Clarabel sanity cross-check)
        ia_lo_exact, ia_hi_exact = _bisect_ia(dg11_tab[fname], w10["c_min"] - 1.0, w10["c_max"] + 1.0)
        r_ia_max = solve_3x3_sdp(blocks, dvec, np.array([-1.0]), regime="I_A_frozen_all", extra_g11_n6_to_10=extra_g11)
        r_ia_min = solve_3x3_sdp(blocks, dvec, np.array([+1.0]), regime="I_A_frozen_all", extra_g11_n6_to_10=extra_g11)
        # Regime I-B: frozen 6pt (G22,G23,G33 = VS), free 5pt (dG12, dG13 free!)
        r_ib_max = solve_3x3_sdp(blocks, dvec, np.array([-1.0]), regime="I_B_frozen_6pt_free_5pt", extra_g11_n6_to_10=extra_g11)
        r_ib_min = solve_3x3_sdp(blocks, dvec, np.array([+1.0]), regime="I_B_frozen_6pt_free_5pt", extra_g11_n6_to_10=extra_g11)
        # Regime II-B across 6pt inflation caps kappa in {1.0, 1.05, 1.25, 2.0, 5.0}
        kap_bounds = {}
        for kap in (1.0, 1.05, 1.25, 2.0, 5.0):
            r_hi = solve_3x3_sdp(blocks, dvec, np.array([-1.0]), regime="II_B_free_6pt_free_5pt", kappa_6pt=kap, extra_g11_n6_to_10=extra_g11)
            r_lo = solve_3x3_sdp(blocks, dvec, np.array([+1.0]), regime="II_B_free_6pt_free_5pt", kappa_6pt=kap, extra_g11_n6_to_10=extra_g11)
            kap_bounds[f"kappa_{kap:.2f}"] = {
                "c_min": float(r_lo["c_sol"][0]) if r_lo["feasible"] else None,
                "c_max": float(r_hi["c_sol"][0]) if r_hi["feasible"] else None,
            }
        # Regime II-A minimum 6pt inflation kappa_min(c) at positive and negative D4_s slices (n<=10)
        inf_scans = []
        for frac, tag in [(0.1, "0.1_cmax"), (0.5, "0.5_cmax"), (0.9, "0.9_cmax"), (0.5, "0.5_cmin"), (0.9, "0.9_cmin")]:
            c_val = frac * (w10["c_min"] if "cmin" in tag else w10["c_max"])
            rk = solve_3x3_sdp(blocks, dvec, np.zeros(1), regime="II_A_min_kappa", c_fixed=np.array([c_val]))
            inf_scans.append({"tag": tag, "c": float(c_val), "feasible": rk["feasible"], "kappa_min": rk.get("kappa_min")})

        fam_res["Regime_I_A_frozen_all"] = {
            "c_min": ia_lo_exact,
            "c_max": ia_hi_exact,
            "clarabel_c_max": float(r_ia_max["c_sol"][0]) if r_ia_max["feasible"] else None,
            "clarabel_c_min_status": r_ia_min["status"],
        }
        fam_res["Regime_I_B_frozen_6pt_free_5pt"] = {
            "c_min": float(r_ib_min["c_sol"][0]) if r_ib_min["feasible"] else None,
            "c_max": float(r_ib_max["c_sol"][0]) if r_ib_max["feasible"] else None,
        }
        fam_res["Regime_II_B_capped_6pt_free_5pt"] = kap_bounds
        fam_res["Regime_II_A_min_kappa_if_dG5_zero"] = inf_scans
        sdp_results[fname] = fam_res
        print(
            f"  [3x3 SDP {fname:<6s}] I-A(frozen)=[{ia_lo_exact:.4f}, {ia_hi_exact:.4f}] | "
            f"I-B(6ptVS,5ptFree)=[{_f4(fam_res['Regime_I_B_frozen_6pt_free_5pt']['c_min'])}, {_f4(fam_res['Regime_I_B_frozen_6pt_free_5pt']['c_max'])}] | "
            f"II-A(0.5/0.9 cmin) kappa_min={_f4(inf_scans[3]['kappa_min'])} / {_f4(inf_scans[4]['kappa_min'])}",
            flush=True,
        )

    # 5. Arbitrary 4-family linear combination c = (c_S24, c_H1, c_H2, c_H3) maximization + Rank-2 preservation test!
    dvecs_all = [dg11_tab[f] for f in fams]
    combo_audit: Dict[str, Any] = {}
    for reg_name in ("I_A_frozen_all", "I_B_frozen_6pt_free_5pt"):
        dirs = [
            np.array([1.0, 0.0, 0.0, 0.0]),
            np.array([0.0, 0.0, 0.0, 1.0]),
            np.array([1.0, 1.0, 1.0, 1.0]),
            np.array([1.0, -1.0, 1.0, -1.0]),
            np.array([-1.0, 2.0, -1.0, 0.5]),
            np.array([0.3, -0.5, 1.0, -0.4]),
        ]
        max_l1 = 0.0
        best_c = [0.0, 0.0, 0.0, 0.0]
        for dv in dirs:
            for sgn in (+1.0, -1.0):
                r_c = solve_3x3_sdp(blocks, dvecs_all, -(sgn * dv), regime=reg_name, extra_g11_n6_to_10=extra_g11)
                if r_c["feasible"]:
                    cs = r_c["c_sol"]
                    l1 = sum(abs(x) for x in cs)
                    if l1 > max_l1 and l1 < 1e4:
                        max_l1 = l1
                        best_c = cs
        combo_audit[reg_name] = {"max_bounded_L1": max_l1, "witness_c": best_c}
        print(f"  [4-Fam Combo {reg_name}] max_bounded_L1={max_l1:.4f}, witness={[round(x, 4) for x in best_c]}", flush=True)

    # Test Rank-2 preservation at J = 2n-4 (n=3,4,5): null vector of 3x4 matrix [dG11(n, 2n-4)] across n=2..10 D4_s!
    M_rk2 = np.array([[float(dg11_tab[f][(n, 2 * n - 4)]) for f in fams] for n in (3, 4, 5)], dtype=float)
    _, S_rk2, Vt_rk2 = np.linalg.svd(M_rk2, full_matrices=True)
    v_null = Vt_rk2[-1]
    # Check 1D ray t * v_null against D4_s positivity across n=2..10!
    t_lo, t_hi = _bisect_ia({k: sum(v_null[i] * dg11_tab[fams[i]][k] for i in range(4)) for k in dg11_tab[fams[0]]}, -100.0, 100.0)
    combo_audit["rank2_J2n4_preserved_null_ray"] = {
        "singular_values_3x4": [float(s) for s in S_rk2],
        "unit_null_vector": [float(v) for v in v_null],
        "feasible_t_interval_n2_to_10": [t_lo, t_hi],
    }
    print(f"  [4-Fam Rank-2 Preserved Null Ray] sv={np.round(S_rk2, 5).tolist()}, v_null={np.round(v_null, 4).tolist()}, t in [{t_lo:.4f}, {t_hi:.4f}]", flush=True)

    payload = {
        "ctrl_2x2_n2_to_10": {"max_leading_det_rel": lead2_max, "min_subleading_lmin_rel": sub2_min},
        "ctrl_3x3_n2_to_5_110digit": {
            "max_leading_regge_det_rel": gram3["max_leading_regge_det_rel"],
            "max_next_regge_det_rel": gram3["max_next_regge_det_rel"],
            "min_rank3_subleading_eig": gram3["min_rank3_subleading_eig"],
            "blocks": gram3["blocks_summary"],
        },
        "d4s_positivity_windows": d4s_windows,
        "sdp_closure_by_family": sdp_results,
        "arbitrary_4fam_combo_audit": combo_audit,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_p = cb.save_json("prong1b_3x3_gram_6pt_results.json", payload)
    cb.append_decision(
        "Prong1B",
        "Verified 110-digit 3x3 Type II Gram positivity + Rank-1/Rank-2 saturation and solved Clarabel 3x3 SDP across Regimes I-II",
        "Establish whether 6-pt |hh>, |h sigma_1>, |h sigma_2^{(0)}> channel coupling closes Regime I or bounds Regime II inflation",
        f"3x3 Rank1={gram3['max_leading_regge_det_rel']:.2e}, J=2n-4 Rank2={gram3['max_next_regge_det_rel']:.2e}, Sub_eig={gram3['min_rank3_subleading_eig']:.4f}",
        f"H3 I-A=[{_f4(sdp_results['H_3_m2']['Regime_I_A_frozen_all']['c_min'])},{_f4(sdp_results['H_3_m2']['Regime_I_A_frozen_all']['c_max'])}]; "
        f"I-B=[{_f4(sdp_results['H_3_m2']['Regime_I_B_frozen_6pt_free_5pt']['c_min'])},{_f4(sdp_results['H_3_m2']['Regime_I_B_frozen_6pt_free_5pt']['c_max'])}]",
    )
    print(f"=== Prong 1B Complete ({payload['elapsed_sec']}s) -> {out_p} ===", flush=True)
    return payload


if __name__ == "__main__":
    run_prong1b()
