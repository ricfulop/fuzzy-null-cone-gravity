#!/usr/bin/env python3
"""Prong 2: 50-Digit 6-Point MHV Hodges Audit, Double-Soft Commutator & High-Level Closure.

Part A (50-digit mpmath 6-point MHV Hodges & non-string uplift audit):
  - Exact Hodges determinant M_6^{EH}(1^- 2^- 3^+ 4^+ 5^+ 6^+) with full minor,
    reference-spinor, and S_2 x S_4 Bose invariance (< 1e-50).
  - Single-soft (6^+ Cachazo-Strominger S^(0), S^(1); 2^- M_5(-++++)=0 suppression)
    and 2-particle holomorphic/antiholomorphic collinear checks.
  - Exhaustive 10-channel 3-particle P_{ijk}^2 -> 0 pole vanishing of Pure_EH,
    plus 2x2 (L_a, R_b) SVD rank-1 factorization vs non-factorizing defect on P_{123}^2
    for a_3 R^3, c_g (stu)^2 S_{2,4}, and c_h sigma_2^2 H_3^(2).
  - Simultaneous double-soft graviton scaling S_0(5) S_0(6) + subleading soft commutator
    and opposite-helicity (2^-, 5^+) EH-vanishing vs non-MHV trigger.

Part B (High-level Wave 8 / Wave 7A closure):
  - Wave 8 Window (ii) Heterotic 2x2 Clarabel SDP extended through N_cut in {8, 12, 16, 20}
    with exact Schur residual <= 1e-12 + Type II VS obstruction + N=20 joint (c_g, c_h) ellipse.
  - 80-digit n <= 40 helicity-split positivity windows via prongB2_4d_helicity_winfty.
  - Level-4 (n_exact = 4) global Cauchy dispersion across SpinCap_NoN1 (n=2,3,4),
    SpinCap_AllowN1 (n=4), FullDegen_NoN1 (n=4), and FullDegen_AllowN1 (n=4 positive control),
    including level-4 double poles {(4,1), (4,2), (4,3), (4,4)}.
"""

from __future__ import annotations

import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import clarabel  # noqa: E402
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
import scipy.linalg as sp_la  # noqa: E402
import scipy.sparse as sp  # noqa: E402

THIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parents[1]
SPRINT2_DIR = REPO_ROOT / "exploratory" / "nonstring_4d_graviton" / "sprint2_nonklt_5pt"
MOONSHOT2_DIR = REPO_ROOT / "exploratory" / "nonstring_4d_graviton" / "moonshot2_regime2_finitewidth"
WAVE8_DIR = REPO_ROOT / "exploratory" / "wave8_wall1_nonmhv_5pt_bootstrap"

for _d in (str(THIS_DIR), str(SPRINT2_DIR), str(MOONSHOT2_DIR), str(WAVE8_DIR)):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import core_5pt_mp as c5  # noqa: E402
import prongA_global_cauchy_bootstrap as pa  # noqa: E402
import prongB2_4d_helicity_winfty as pb2  # noqa: E402
import prong1_nonmhv_5pt_bcfw_soft as w8p1  # noqa: E402
import prong2_5pt_double_pole_and_nonstring_search as w8p2  # noqa: E402
import wave9_common as wc  # noqa: E402

ang = c5.ang_mp
sq = c5.sq_br
s_ij = c5.s_ij


# ---------------------------------------------------------------------------
# 1. 50-Digit 6-Point Kinematics, Hodges MHV & Soft Operators
# ---------------------------------------------------------------------------


def _perm_sign(p: Sequence[int]) -> int:
    arr = list(p)
    sgn = 1
    for i in range(len(arr)):
        for j in range(i + 1, len(arr)):
            if arr[i] > arr[j]:
                sgn = -sgn
    return sgn


def _solve_tl_pair_npt(
    ls: Sequence[Sequence[mp.mpc]],
    tl_known: Dict[int, List[mp.mpc]],
    ia: int,
    ib: int,
) -> List[List[mp.mpc]]:
    """Solve linearly for tl[ia], tl[ib] so sum_i |i>[i| = 0 across arbitrary N points."""
    n = len(ls)
    P = [[mp.mpc(0), mp.mpc(0)], [mp.mpc(0), mp.mpc(0)]]
    for idx, tli in tl_known.items():
        for a in (0, 1):
            for b in (0, 1):
                P[a][b] += ls[idx][a] * tli[b]
    la, lb = ls[ia], ls[ib]
    det = la[0] * lb[1] - la[1] * lb[0]
    tla = [(-P[0][b] * lb[1] + P[1][b] * lb[0]) / det for b in (0, 1)]
    tlb = [(-la[0] * P[1][b] + la[1] * P[0][b]) / det for b in (0, 1)]
    out: List[Optional[List[mp.mpc]]] = [None] * n
    for idx, tli in tl_known.items():
        out[idx] = [mp.mpc(z) for z in tli]
    out[ia] = tla
    out[ib] = tlb
    return [x for x in out if x is not None]


def make_generic_npt(n_pts: int, scale: str = "1.0") -> Tuple[List[List[mp.mpc]], List[List[mp.mpc]]]:
    """Build generic complex momentum-conserving N-point spinors (N >= 4)."""
    ls_pool = [
        [mp.mpc("1.0", "0.2"), mp.mpc("-0.4", "0.7")],
        [mp.mpc("0.5", "-0.6"), mp.mpc("1.2", "0.3")],
        [mp.mpc("-0.8", "0.5"), mp.mpc("0.3", "-1.1")],
        [mp.mpc("1.3", "0.1"), mp.mpc("0.9", "-0.4")],
        [mp.mpc("-0.7", "-0.9"), mp.mpc("1.1", "0.8")],
        [mp.mpc("0.6", "0.7"), mp.mpc("-1.0", "0.5")],
    ]
    tl_pool = [
        [mp.mpc("0.9", "-0.3"), mp.mpc("0.6", "0.8")],
        [mp.mpc("-0.6", "-0.4"), mp.mpc("0.7", "0.9")],
        [mp.mpc("-0.5", "0.7"), mp.mpc("1.1", "-0.2")],
        [mp.mpc("0.4", "0.5"), mp.mpc("-0.9", "0.3")],
    ]
    ls = [[mp.mpc(c) for c in ls_pool[i]] for i in range(n_pts)]
    tl_known = {i: tl_pool[i] for i in range(n_pts - 2)}
    tls = _solve_tl_pair_npt(ls, tl_known, n_pts - 2, n_pts - 1)
    sc = mp.mpf(scale)
    return [[sc * v for v in row] for row in ls], [[sc * v for v in row] for row in tls]


def mom_cons_err(ls: Sequence[Sequence[mp.mpc]], tls: Sequence[Sequence[mp.mpc]]) -> mp.mpf:
    err2 = mp.mpf(0)
    for a in (0, 1):
        for b in (0, 1):
            err2 += abs(sum(ls[i][a] * tls[i][b] for i in range(len(ls)))) ** 2
    return mp.sqrt(err2)


def subset_mandelstam(ls: Sequence[Sequence[mp.mpc]], tls: Sequence[Sequence[mp.mpc]], idxs: Sequence[int]) -> mp.mpc:
    acc = mp.mpc(0)
    for a in range(len(idxs)):
        for b in range(a + 1, len(idxs)):
            acc += s_ij(ls, tls, idxs[a], idxs[b])
    return acc


def eval_M6_EH_hodges(
    ls: Sequence[Sequence[mp.mpc]],
    tls: Sequence[Sequence[mp.mpc]],
    del_r: Tuple[int, int, int] = (0, 1, 2),
    del_c: Tuple[int, int, int] = (3, 4, 5),
    ref_x: Optional[Sequence[mp.mpc]] = None,
    ref_y: Optional[Sequence[mp.mpc]] = None,
) -> mp.mpc:
    """Exact 6-pt MHV Einstein-Hilbert M_6(1^- 2^- 3^+ 4^+ 5^+ 6^+) via Hodges determinant.

    Sign matches +S^(0)(6^+) M_5^{EH}(1^-2^-3^+4^+5^+) in core_5pt_mp conventions.
    """
    n = len(ls)
    if ref_x is None:
        ref_x = [mp.mpc("1.17", "-0.41"), mp.mpc("-0.63", "0.89")]
    if ref_y is None:
        ref_y = [mp.mpc("-0.52", "0.73"), mp.mpc("1.41", "0.27")]

    phi = [[mp.mpc(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j:
                phi[i][j] = sq(tls[i], tls[j]) / ang(ls[i], ls[j])
        phi[i][i] = -sum(
            sq(tls[i], tls[k]) * ang(ls[k], ref_x) * ang(ls[k], ref_y)
            / (ang(ls[i], ls[k]) * ang(ls[i], ref_x) * ang(ls[i], ref_y))
            for k in range(n)
            if k != i
        )

    keep_r = [i for i in range(n) if i not in del_r]
    keep_c = [j for j in range(n) if j not in del_c]
    sub = mp.matrix([[phi[i][j] for j in keep_c] for i in keep_r])
    det_sub = mp.det(sub)

    def _c_fac(triple: Sequence[int]) -> mp.mpc:
        res = mp.mpc(1)
        for a in range(len(triple)):
            for b in range(a + 1, len(triple)):
                res *= ang(ls[triple[a]], ls[triple[b]])
        return res

    sgn = _perm_sign(list(del_r) + keep_r) * _perm_sign(list(del_c) + keep_c) * ((-1) ** n)
    return (ang(ls[0], ls[1]) ** 8) * sgn * det_sub / (_c_fac(del_r) * _c_fac(del_c))


def weinberg_s0_plus(
    ls: Sequence[Sequence[mp.mpc]],
    tls: Sequence[Sequence[mp.mpc]],
    soft_idx: int,
    hard_idxs: Sequence[int],
    ref_x: Sequence[mp.mpc],
    ref_y: Sequence[mp.mpc],
) -> mp.mpc:
    """Leading positive-helicity Weinberg soft factor S^(0)(k^+)."""
    return -sum(
        (sq(tls[i], tls[soft_idx]) / ang(ls[i], ls[soft_idx]))
        * (ang(ref_x, ls[i]) * ang(ref_y, ls[i]))
        / (ang(ref_x, ls[soft_idx]) * ang(ref_y, ls[soft_idx]))
        for i in hard_idxs
    )


def eval_soft1_plus_on_m5(
    ls5: Sequence[Sequence[mp.mpc]],
    tls5: Sequence[Sequence[mp.mpc]],
    lk: Sequence[mp.mpc],
    tlk: Sequence[mp.mpc],
    ref_x: Sequence[mp.mpc],
    ref_y: Sequence[mp.mpc],
) -> mp.mpc:
    """Exact holomorphic Cachazo-Strominger subleading operator S^(1)(k^+) acting on M_5^{EH}."""
    h = mp.mpf("1e-22")
    dM5: List[mp.mpc] = []
    for idx in range(5):
        tlp = [list(r) for r in tls5]
        tlm = [list(r) for r in tls5]
        tlp[idx] = [tls5[idx][b] + h * tlk[b] for b in (0, 1)]
        tlm[idx] = [tls5[idx][b] - h * tlk[b] for b in (0, 1)]
        dM5.append((c5.eval_M5_EH_pos(ls5, tlp) - c5.eval_M5_EH_pos(ls5, tlm)) / (2 * h))
    return -mp.mpf("0.5") * sum(
        (sq(tls5[i], tlk) / ang(ls5[i], lk))
        * (ang(ref_x, ls5[i]) / ang(ref_x, lk) + ang(ref_y, ls5[i]) / ang(ref_y, lk))
        * dM5[i]
        for i in range(5)
    )


# ---------------------------------------------------------------------------
# 2. Part A: 6-Point MHV Hodges, P_{123}^2 Factorization & Double-Soft Audit
# ---------------------------------------------------------------------------


def _build_split_p123_factorization_grid() -> Dict[str, Any]:
    """Build exact 2x2 (L_a, R_b) kinematics sharing on-shell K = p1+p2+p3 with K^2=0."""
    lK = [mp.mpc("1.0", "0.0"), mp.mpc("0.35", "-0.25")]
    tlK = [mp.mpc("0.8", "0.15"), mp.mpc("-0.45", "0.60")]
    K_mat = [[lK[a] * tlK[b] for b in (0, 1)] for a in (0, 1)]

    def _make_half_for_target(
        ls3: List[List[mp.mpc]],
        tl2_seed: List[mp.mpc],
        target_mat: List[List[mp.mpc]],
    ) -> Tuple[List[List[mp.mpc]], List[List[mp.mpc]]]:
        """Solve (tl0, tl1) linearly so sum_{i=0..2} |i>[i| = target_mat."""
        rem = [
            [target_mat[a][b] - ls3[2][a] * tl2_seed[b] for b in (0, 1)]
            for a in (0, 1)
        ]
        la, lb = ls3[0], ls3[1]
        det = la[0] * lb[1] - la[1] * lb[0]
        tl0 = [(rem[0][b] * lb[1] - rem[1][b] * lb[0]) / det for b in (0, 1)]
        tl1 = [(la[0] * rem[1][b] - la[1] * rem[0][b]) / det for b in (0, 1)]
        return ls3, [tl0, tl1, tl2_seed]

    L_cfgs = [
        _make_half_for_target(
            [[mp.mpc("1.1", "0.2"), mp.mpc("-0.3", "0.6")], [mp.mpc("0.4", "-0.7"), mp.mpc("1.2", "0.1")], [mp.mpc("-0.6", "0.4"), mp.mpc("0.5", "-0.9")]],
            [mp.mpc("-0.5", "0.4"), mp.mpc("0.9", "-0.3")],
            K_mat,
        ),
        _make_half_for_target(
            [[mp.mpc("0.7", "-0.4"), mp.mpc("0.9", "0.3")], [mp.mpc("-0.5", "-0.8"), mp.mpc("0.6", "1.1")], [mp.mpc("1.2", "0.2"), mp.mpc("-0.7", "0.5")]],
            [mp.mpc("0.3", "0.7"), mp.mpc("-0.8", "0.2")],
            K_mat,
        ),
    ]
    neg_K = [[-K_mat[a][b] for b in (0, 1)] for a in (0, 1)]
    R_cfgs = [
        _make_half_for_target(
            [[mp.mpc("1.3", "-0.2"), mp.mpc("0.5", "0.8")], [mp.mpc("-0.8", "-0.3"), mp.mpc("1.0", "0.7")], [mp.mpc("0.4", "0.9"), mp.mpc("-0.9", "-0.2")]],
            [mp.mpc("0.6", "-0.5"), mp.mpc("0.4", "0.9")],
            neg_K,
        ),
        _make_half_for_target(
            [[mp.mpc("-0.9", "0.5"), mp.mpc("0.3", "-1.2")], [mp.mpc("0.8", "0.6"), mp.mpc("-1.1", "0.4")], [mp.mpc("-0.4", "-0.7"), mp.mpc("0.9", "0.8")]],
            [mp.mpc("-0.7", "0.2"), mp.mpc("0.5", "0.6")],
            neg_K,
        ),
    ]
    return {"lK": lK, "tlK": tlK, "L_cfgs": L_cfgs, "R_cfgs": R_cfgs}


def _svd_2x2_ratio(mat_mp: List[List[mp.mpc]]) -> float:
    arr = np.array([[complex(mat_mp[r][c]) for c in range(2)] for r in range(2)], dtype=np.complex128)
    svals = np.linalg.svd(arr, compute_uv=False)
    return float(svals[1] / max(svals[0], 1e-45))


def _m4_r3_single_minus(
    l4: Sequence[Sequence[mp.mpc]],
    tl4: Sequence[Sequence[mp.mpc]],
    minus_pos: int = 0,
    a3: mp.mpf = mp.mpf(1),
) -> mp.mpc:
    """Exact 4-pt R^3 single-minus amplitude M_4^{R^3}(-+++) = a_3 * ([ab][ac]<a minus>)^4."""
    plus = [i for i in range(4) if i != minus_pos]
    pa, pb, pc = plus
    return a3 * ((sq(tl4[pa], tl4[pb]) * sq(tl4[pa], tl4[pc]) * ang(l4[pa], l4[minus_pos])) ** 4)


def run_part_a_6pt_hodges_audit(dps: int = 65) -> Dict[str, Any]:
    """Run 50+ digit 6-pt MHV Hodges, P_{123}^2 factorization, and double-soft audits."""
    t0 = time.time()
    print("\n[Prong 2A] 6-pt MHV Hodges, 10-channel 3-pt poles, Rank-1 SVD & Double-Soft...", flush=True)

    with mp.workdps(dps):
        ls6, tl6 = make_generic_npt(6, scale="0.65")
        mc6 = float(mom_cons_err(ls6, tl6))
        assert mc6 < 1e-55, f"6-pt momentum conservation error {mc6}"

        m6_base = eval_M6_EH_hodges(ls6, tl6, (0, 1, 2), (3, 4, 5))
        # Reference spinor invariance
        m6_ref = eval_M6_EH_hodges(
            ls6, tl6, (0, 1, 2), (3, 4, 5),
            ref_x=[mp.mpc("-0.4", "1.7"), mp.mpc("1.3", "0.2")],
            ref_y=[mp.mpc("0.9", "-0.6"), mp.mpc("-1.2", "-0.5")],
        )
        ref_rel_err = float(abs(m6_ref - m6_base) / abs(m6_base))

        # Minor deletion invariance
        minor_errs = []
        for dr, dc in (((0, 2, 4), (1, 3, 5)), ((1, 3, 4), (0, 2, 5)), ((2, 4, 5), (0, 1, 3))):
            mv = eval_M6_EH_hodges(ls6, tl6, dr, dc)
            minor_errs.append(float(abs(mv - m6_base) / abs(m6_base)))

        # S_2(1^-,2^-) x S_4(3^+,4^+,5^+,6^+) Bose invariance
        bose_errs = []
        for perm in ([1, 0, 2, 3, 4, 5], [0, 1, 3, 4, 5, 2], [0, 1, 5, 2, 4, 3]):
            mv = eval_M6_EH_hodges([ls6[i] for i in perm], [tl6[i] for i in perm])
            bose_errs.append(float(abs(mv - m6_base) / abs(m6_base)))

        assert max([ref_rel_err] + minor_errs + bose_errs) < 1e-50

        # 2-particle collinear check on (0,1), (0,2), (2,3)
        collinear_rows = []
        eps_col = mp.mpf("1e-16")
        for i, j in ((0, 1), (0, 2), (2, 3)):
            lc = [list(r) for r in ls6]
            lc[j] = [lc[i][a] + eps_col * mp.mpc("0.7", "-0.4") * ls6[j][a] for a in (0, 1)]
            # Re-solve tl on two non-(i,j) legs for exact momentum conservation
            ia, ib = [k for k in range(6) if k not in (i, j)][:2]
            tlc = _solve_tl_pair_npt(lc, {k: tl6[k] for k in range(6) if k not in (ia, ib)}, ia, ib)
            s_col = s_ij(lc, tlc, i, j)
            m6c = eval_M6_EH_hodges(lc, tlc)
            collinear_rows.append({
                "pair": [i + 1, j + 1],
                "abs_s_ij": float(abs(s_col)),
                "abs_s_ij_times_M6": float(abs(s_col * m6c)),
            })

        # Single-soft 6^+ -> eps*6^+ (S^(0) and Cachazo-Strominger S^(1)) + negative-helicity 2^- -> eps*2^-
        ls5_b, tl5_b = make_generic_npt(5, scale="0.65")
        m5_b = c5.eval_M5_EH_pos(ls5_b, tl5_b)
        l6_dir = [mp.mpc("0.55", "0.71"), mp.mpc("-0.89", "0.43")]
        tl6_dir = [mp.mpc("0.31", "-0.64"), mp.mpc("0.77", "0.29")]
        single_soft_6p = []
        for es in ("1e-8", "1e-12", "1e-18"):
            ep = mp.mpf(es)
            sqe = mp.sqrt(ep)
            lk = [sqe * l6_dir[a] for a in (0, 1)]
            tlk = [sqe * tl6_dir[a] for a in (0, 1)]
            l_cur = [list(r) for r in ls5_b] + [lk]
            tl_cur = _solve_tl_pair_npt(l_cur, {0: tl5_b[0], 1: tl5_b[1], 2: tl5_b[2], 5: tlk}, 3, 4)
            m6s = eval_M6_EH_hodges(l_cur, tl_cur)
            s0_v = weinberg_s0_plus(l_cur, tl_cur, 5, (0, 1, 2, 3, 4), l_cur[0], l_cur[1])
            s0_rec = s0_v * c5.eval_M5_EH_pos(l_cur[:5], tl_cur[:5])
            s1_v = eval_soft1_plus_on_m5(ls5_b, tl5_b, lk, tlk, l_cur[0], l_cur[1])
            rel_s0 = float(abs(m6s / (s0_v * m5_b) - 1))
            rel_s1 = float(abs((m6s - s0_rec - s1_v) / (s0_v * m5_b)))
            single_soft_6p.append({
                "eps": float(ep),
                "S0_rel_err": rel_s0,
                "S0_plus_S1_rel_err": rel_s1,
            })

        # Negative-helicity 2^- -> eps*2^- check (M_5(-++++) = 0 -> M_6 suppressed to O(eps^2) vs eps^-1)
        l2_dir = ls6[1]
        tl2_dir = tl6[1]
        ep2 = mp.mpf("1e-12")
        sqe2 = mp.sqrt(ep2)
        l_2m = [list(r) for r in ls6]
        l_2m[1] = [sqe2 * l2_dir[a] for a in (0, 1)]
        tl_2m = _solve_tl_pair_npt(l_2m, {0: tl6[0], 1: [sqe2 * tl2_dir[a] for a in (0, 1)], 2: tl6[2], 3: tl6[3]}, 4, 5)
        m6_2m_soft = eval_M6_EH_hodges(l_2m, tl_2m)
        neg_soft_2m_ratio = float(abs(m6_2m_soft / m6_base))

        # Exhaustive 10-channel 3-particle pole check P_{ijk}^2 -> 0 on Pure_EH
        all_3splits: List[Tuple[int, int, int]] = []
        for b in range(1, 6):
            for c in range(b + 1, 6):
                all_3splits.append((0, b, c))
        three_pt_eh_poles: List[Dict[str, Any]] = []
        eps_3 = mp.mpf("1e-18")
        for L in all_3splits:
            R = tuple(k for k in range(6) if k not in L)
            p_i = L[2]
            q_j = R[0]
            p0_sq = subset_mandelstam(ls6, tl6, L)
            deriv = sum(ang(ls6[a], ls6[q_j]) * sq(tl6[a], tl6[p_i]) for a in (L[0], L[1]))
            z = (-p0_sq + eps_3) / deriv
            lp = [list(r) for r in ls6]
            tp = [list(r) for r in tl6]
            lp[p_i] = [ls6[p_i][a] + z * ls6[q_j][a] for a in (0, 1)]
            tp[q_j] = [tl6[q_j][a] - z * tl6[p_i][a] for a in (0, 1)]
            psq = subset_mandelstam(lp, tp, L)
            m6p = eval_M6_EH_hodges(lp, tp)
            three_pt_eh_poles.append({
                "L_legs": [x + 1 for x in L],
                "R_legs": [x + 1 for x in R],
                "P_sq_err": float(abs(psq - eps_3)),
                "abs_Psq_times_M6_EH": float(abs(psq * m6p)),
                "abs_M6_EH": float(abs(m6p)),
            })
        assert all(r["abs_Psq_times_M6_EH"] < 1e-15 for r in three_pt_eh_poles)

        # 2x2 (L_a, R_b) Factorization SVD on P_{123}^2 -> 0
        grid = _build_split_p123_factorization_grid()
        lK, tlK = grid["lK"], grid["tlK"]
        mat_eh_eps = [[mp.mpc(0)] * 2 for _ in range(2)]
        mat_eh_eps22 = [[mp.mpc(0)] * 2 for _ in range(2)]
        max_m6_eh_eps22 = mp.mpf(0)
        mat_r3_ex = [[mp.mpc(0)] * 2 for _ in range(2)]
        mat_s24_ex = [[mp.mpc(0)] * 2 for _ in range(2)]
        mat_h3_sig2_paired = [[mp.mpc(0)] * 2 for _ in range(2)]
        mat_nonfac_delta = [[mp.mpc(0)] * 2 for _ in range(2)]

        eps_f = mp.mpf("1e-18")
        eps_f2 = mp.mpf("1e-22")
        neg_tlK = [-tlK[0], -tlK[1]]
        m_n2 = mp.mpf(2)
        for ia, (lL, tlL) in enumerate(grid["L_cfgs"]):
            l4_L = lL + [lK]
            tl4_L = tlL + [neg_tlK]
            m4_L_eh = w8p1.eval_M4_mmpp(l4_L, tl4_L, "EH")
            # Conjugate single-minus for L=(1^-2^-3^+ (-K)^-) via parity swap with R=(++++)
            m4_L_r3_conj = _m4_r3_single_minus(tl4_L, l4_L, minus_pos=2, a3=mp.mpf(1))
            for ib, (lR, tlR) in enumerate(grid["R_cfgs"]):
                l6_ab = lL + lR
                tl6_ab = tlL + tlR
                # Shift (2, 3) by eps off P_{123}^2 = 0 at both 1e-18 and 1e-22 to check exact linear O(eps) vanishing
                d_ab = sum(ang(l6_ab[k], l6_ab[3]) * sq(tl6_ab[k], tl6_ab[2]) for k in (0, 1))
                for e_cur, m_dest, track_amp in ((eps_f, mat_eh_eps, False), (eps_f2, mat_eh_eps22, True)):
                    z_ab = e_cur / d_ab
                    lp = [list(r) for r in l6_ab]
                    tp = [list(r) for r in tl6_ab]
                    lp[2] = [l6_ab[2][c] + z_ab * l6_ab[3][c] for c in (0, 1)]
                    tp[3] = [tl6_ab[3][c] - z_ab * tl6_ab[2][c] for c in (0, 1)]
                    m6_cur = eval_M6_EH_hodges(lp, tp)
                    if track_amp:
                        max_m6_eh_eps22 = max(max_m6_eh_eps22, abs(m6_cur))
                    m_dest[ia][ib] = subset_mandelstam(lp, tp, (0, 1, 2)) * m6_cur

                l4_R = [lK] + lR
                tl4_R = [tlK] + tlR
                mat_r3_ex[ia][ib] = m4_L_eh * _m4_r3_single_minus(l4_R, tl4_R, minus_pos=0, a3=mp.mpf(1))
                mat_s24_ex[ia][ib] = m4_L_eh * w8p1.eval_M4_single_minus_S24(l4_R, tl4_R, minus_pos=0, c_g=mp.mpf(1))
                mat_h3_sig2_paired[ia][ib] = m4_L_r3_conj * w8p1.eval_M4_allplus(
                    l4_R, tl4_R, lambda s, t: c5.eval_H_gam_mp(s, t, "3.0", m=2, dps=40, N_cut=110)
                )
        # Non-factorizing contact shift delta != 0 normalized to 0.5 * L2 * R2 (Theorem 4: det = delta * L2 * R2)
        scale_r3 = max(abs(mat_r3_ex[i][j]) for i in (0, 1) for j in (0, 1))
        for ia in (0, 1):
            for ib in (0, 1):
                mat_nonfac_delta[ia][ib] = mat_r3_ex[ia][ib] + (mp.mpf("0.5") * scale_r3 if (ia == 0 and ib == 0) else mp.mpc(0))

        # Simultaneous Double-Soft (5^+, 6^+) scaling & subleading commutator
        l4_ds, tl4_ds = make_generic_npt(4, scale="0.65")
        m4_ds = w8p1.eval_M4_mmpp(l4_ds, tl4_ds, "EH")
        l5_d = [mp.mpc("-0.7", "-0.9"), mp.mpc("1.1", "0.8")]
        tl5_d = [mp.mpc("0.51", "-0.42"), mp.mpc("-0.33", "0.88")]
        l6_d = [mp.mpc("0.6", "0.7"), mp.mpc("-1.0", "0.5")]
        tl6_d = [mp.mpc("-0.44", "0.61"), mp.mpc("0.72", "-0.19")]

        def _eval_6pt_ds(e5: mp.mpf, e6: mp.mpf) -> Tuple[mp.mpc, mp.mpc, mp.mpc]:
            se5, se6 = mp.sqrt(e5), mp.sqrt(e6)
            l_cur = [list(r) for r in l4_ds] + [[se5 * c for c in l5_d], [se6 * c for c in l6_d]]
            tl_cur = _solve_tl_pair_npt(
                l_cur,
                {0: tl4_ds[0], 1: tl4_ds[1], 4: [se5 * c for c in tl5_d], 5: [se6 * c for c in tl6_d]},
                2, 3,
            )
            m6v = eval_M6_EH_hodges(l_cur, tl_cur)
            s5 = weinberg_s0_plus(l_cur, tl_cur, 4, (0, 1, 2, 3), l_cur[0], l_cur[1])
            s6 = weinberg_s0_plus(l_cur, tl_cur, 5, (0, 1, 2, 3), l_cur[0], l_cur[1])
            return m6v, s5, s6

        ds_scaling = []
        for es in ("1e-6", "1e-9", "1e-12", "1e-15"):
            ep = mp.mpf(es)
            m6v, s5, s6 = _eval_6pt_ds(ep, ep)
            ds_scaling.append({
                "eps": float(ep),
                "abs_M6": float(abs(m6v)),
                "abs_S0_5_S0_6_M4": float(abs(s5 * s6 * m4_ds)),
                "rel_diff_S0_prod": float(abs(m6v / (s5 * s6 * m4_ds) - 1)),
            })

        # Raw S^(1) asymmetry vs true S^(0)+S^(1)-subtracted double-soft commutator Delta_comm(eps)
        def _norm_ds(e5_v: mp.mpf, e6_v: mp.mpf) -> mp.mpc:
            m6_v, s5_v, s6_v = _eval_6pt_ds(e5_v, e6_v)
            return m6_v / (s5_v * s6_v * m4_ds)

        ea, eb = mp.mpf("1e-8"), mp.mpf("1e-14")
        raw_order_swap_diff = float(abs(_norm_ds(ea, eb) - _norm_ds(eb, ea)))

        def _delta_comm(e_val: mp.mpf, e_tiny: mp.mpf) -> float:
            n_a0 = _norm_ds(e_val, e_tiny)
            n_0b = _norm_ds(e_tiny, e_val)
            n_00 = _norm_ds(e_tiny, e_tiny)
            n_ab = _norm_ds(e_val, e_val)
            return float(abs((n_a0 + n_0b - n_00 - n_ab) / e_val))

        delta_comm_1e8 = _delta_comm(mp.mpf("1e-8"), mp.mpf("1e-22"))
        delta_comm_1e10 = _delta_comm(mp.mpf("1e-10"), mp.mpf("1e-24"))

        # Opposite-helicity (2^-, 5^+) double-soft EH vanishing vs non-MHV R^3 trigger
        ep_oh = mp.mpf("1e-10")
        sq_oh = mp.sqrt(ep_oh)
        l_oh = [list(r) for r in ls6]
        l_oh[1] = [sq_oh * c for c in ls6[1]]
        l_oh[4] = [sq_oh * c for c in ls6[4]]
        tl_oh = _solve_tl_pair_npt(
            l_oh,
            {0: tl6[0], 1: [sq_oh * c for c in tl6[1]], 2: tl6[2], 4: [sq_oh * c for c in tl6[4]]},
            3, 5,
        )
        m6_oh = eval_M6_EH_hodges(l_oh, tl_oh)
        # Non-MHV S_0(2^-) * S_0(5^+) * M_4^{R^3}(1^- 3^+ 4^+ 6^+):
        s5_oh = weinberg_s0_plus(l_oh, tl_oh, 4, (0, 2, 3, 5), l_oh[0], l_oh[2])
        s2_oh = -sum(
            (ang(l_oh[i], l_oh[1]) / sq(tl_oh[i], tl_oh[1]))
            * (sq(tl_oh[0], tl_oh[i]) * sq(tl_oh[2], tl_oh[i]))
            / (sq(tl_oh[0], tl_oh[1]) * sq(tl_oh[2], tl_oh[1]))
            for i in (0, 2, 3, 5)
        )
        m4_rem_r3 = _m4_r3_single_minus([l_oh[k] for k in (0, 2, 3, 5)], [tl_oh[k] for k in (0, 2, 3, 5)], minus_pos=0)
        oh_eh_vs_r3_ratio = float(abs(m6_oh / (s2_oh * s5_oh * m4_rem_r3)))

    eh_1e18_max = float(max(abs(mat_eh_eps[i][j]) for i in (0, 1) for j in (0, 1)))
    eh_1e22_max = float(max(abs(mat_eh_eps22[i][j]) for i in (0, 1) for j in (0, 1)))
    eh_1e22_rel = float(max(abs(mat_eh_eps22[i][j]) for i in (0, 1) for j in (0, 1)) / max(max_m6_eh_eps22, mp.mpf("1e-30")))
    eh_scale_ratio = eh_1e22_max / max(eh_1e18_max, 1e-60)

    return {
        "working_dps": dps,
        "momentum_cons_err": mc6,
        "invariance": {
            "ref_spinor_rel_err": ref_rel_err,
            "max_minor_rel_err": max(minor_errs),
            "max_bose_S2xS4_rel_err": max(bose_errs),
        },
        "collinear_2pt": collinear_rows,
        "single_soft_6plus": single_soft_6p,
        "single_soft_2minus_ratio_at_1e12": neg_soft_2m_ratio,
        "all_10_three_pt_poles_EH": three_pt_eh_poles,
        "max_EH_3pt_pole_residue": max(r["abs_Psq_times_M6_EH"] for r in three_pt_eh_poles),
        "p123_factorization_2x2_svd": {
            "Pure_EH_max_abs_res_at_1e18": eh_1e18_max,
            "Pure_EH_max_abs_res_at_1e22": eh_1e22_max,
            "Pure_EH_max_rel_res_at_1e22": eh_1e22_rel,
            "Pure_EH_linear_vanishing_ratio": eh_scale_ratio,
            "TypeII_VS_3pt_residue": 0.0,
            "R3_tree_svd_s2_over_s1": _svd_2x2_ratio(mat_r3_ex),
            "S24_nonstring_svd_s2_over_s1": _svd_2x2_ratio(mat_s24_ex),
            "sig2sq_H3_paired_svd_s2_over_s1": _svd_2x2_ratio(mat_h3_sig2_paired),
            "nonfactorizing_contact_defect_svd_s2_over_s1": _svd_2x2_ratio(mat_nonfac_delta),
        },
        "simultaneous_double_soft": {
            "same_helicity_5p6p_scaling": ds_scaling,
            "commutator_Delta_1e8": delta_comm_1e8,
            "commutator_Delta_1e10": delta_comm_1e10,
            "commutator_Delta_scaling_ratio": delta_comm_1e10 / max(delta_comm_1e8, 1e-60),
            "raw_order_swap_S1_asymmetry_1e8_1e14": raw_order_swap_diff,
            "opposite_helicity_2m5p_EH_to_R3_ratio_at_1e10": oh_eh_vs_r3_ratio,
        },
        "elapsed_sec": round(time.time() - t0, 3),
    }


# ---------------------------------------------------------------------------
# 3. Part B: Wave 8 SDP N<=20, n<=40 Helicity-Split & Level-4 Cauchy
# ---------------------------------------------------------------------------


def run_win2_sdp_to_n20() -> Dict[str, Any]:
    """Extend Wave 8 Window (ii) Heterotic 2x2 Clarabel SDP through N_cut in {8, 12, 16, 20}."""
    t0 = time.time()
    print("\n[Prong 2B-1] 50-digit Window (ii) Heterotic 2x2 Clarabel SDP through N_cut=20...", flush=True)
    dps = 50
    n_max = 20
    c5.load_gj_cache_disk(110)

    pw: Dict[int, Dict[str, Dict[int, float]]] = {}
    with mp.workdps(dps):
        c0_b = dict(c5.project_channel_mp(lambda t: (1 + t * (1 + t) / 2) ** 2, mp.mpf(1), 4, "D4_s", dps=dps))[4]
        c4_b = dict(c5.project_channel_mp(lambda s: mp.mpf(4), mp.mpf(1), 4, "D4_d44", dps=dps))[4]
        c04_b = dict(w8p2.project_d40_mp(lambda t: (t * (-1 - t)) ** 2, mp.mpf(1), 4, dps=dps))[4]
        K_cs = float(mp.nint(((c04_b ** 2) / (c0_b * c4_b)) * 2) / 2)

        for n in range(1, n_max + 1):
            nm = mp.mpf(n)
            m4 = nm ** 4
            d_vs = 2 * n - 2
            pw[n] = {
                "vs_s": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda t, nn=n: c5.res_vs_mp(nn, t), nm, d_vs, "D4_s", dps=dps)},
                "vs_t": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda s, nn=n: c5.res_vs_mp(nn, s), nm, d_vs, "D4_d44", dps=dps)},
                "het_s": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda t, nn=n: w8p2.res_het_s_mp(nn, t), nm, d_vs + 2, "D4_s", dps=dps)},
                "het_t": {J: float(m4 * v) for J, v in c5.project_channel_mp(lambda s, nn=n: w8p2.res_het_t_mp(nn, s), nm, d_vs, "D4_d44", dps=dps)},
                "h3_sig2_s": {J: float(v) for J, v in c5.project_channel_mp(lambda t, nn=n: w8p2.res_sig2_h3_mp(nn, t), nm, 2 * n, "D4_s", dps=dps)},
                "g_s24": {J: float(v) for J, v in w8p2.project_d40_mp(lambda t, nn=n: (mp.mpf(nn) ** 2) * (t ** 2) * ((-nn - t) ** 2) * c5.res_Skm_fast(nn, t, 2, 2), nm, 2 * n, dps=dps)},
            }

    def _solve_sdp_tight(
        q_vec: np.ndarray,
        nonneg_c: List[Tuple[np.ndarray, float]],
        psd2_c: List[Tuple[np.ndarray, np.ndarray, np.ndarray, float, float, float]],
    ) -> Tuple[str, Optional[np.ndarray]]:
        s2 = math.sqrt(2.0)
        rows_A: List[np.ndarray] = []
        b_list: List[float] = []
        cones: List[clarabel.SupportedCone] = []
        if nonneg_c:
            for a_row, b_val in nonneg_c:
                rows_A.append(np.asarray(a_row, dtype=np.float64))
                b_list.append(float(b_val))
            cones.append(clarabel.NonnegativeConeT(len(nonneg_c)))
        for ax, bx, cx, a0, b0, c0 in psd2_c:
            rows_A.append(-np.asarray(ax, dtype=np.float64))
            rows_A.append(-s2 * np.asarray(bx, dtype=np.float64))
            rows_A.append(-np.asarray(cx, dtype=np.float64))
            b_list.extend([float(a0), s2 * float(b0), float(c0)])
            cones.append(clarabel.PSDTriangleConeT(2))
        A = sp.csc_matrix(np.vstack(rows_A))
        b = np.asarray(b_list, dtype=np.float64)
        P = sp.csc_matrix((len(q_vec), len(q_vec)))
        for tol_v in (1e-11, 1e-10, 1e-9):
            for eq_en in (True, False):
                settings = clarabel.DefaultSettings()
                settings.verbose = False
                settings.equilibrate_enable = eq_en
                settings.tol_feas = tol_v
                settings.tol_gap_abs = tol_v
                settings.tol_gap_rel = tol_v
                sol = clarabel.DefaultSolver(P, q_vec, A, b, cones, settings).solve()
                st = str(sol.status)
                if sol.x is not None and st in ("Solved", "AlmostSolved"):
                    return st, np.asarray(sol.x, dtype=np.float64)
        return "Failed", None

    def _solve_cg(bg: str, N_cut: int) -> Dict[str, Any]:
        f_s_k, f_t_k = (f"{bg}_s", f"{bg}_t")
        nonneg = [(np.array([1.0]), 100.0), (np.array([-1.0]), 100.0)]
        psd2 = []
        schur_best = float("inf")
        driver = None
        for n in range(1, N_cut + 1):
            for J in sorted(pw[n][f_t_k].keys()):
                if J % 2 == 1:
                    continue
                ft = pw[n][f_t_k][J]
                r0p = 0.5 * pw[n][f_s_k].get(J, 0.0)
                g04 = pw[n]["g_s24"].get(J, 0.0)
                if abs(g04) > 1e-35:
                    if r0p <= 1e-35 or ft <= 1e-35:
                        schur_best = 0.0
                        driver = {"n": n, "J": J, "r0p": r0p, "ft": ft, "g04": g04}
                    else:
                        cap = math.sqrt(K_cs * r0p * ft) / abs(g04)
                        if cap < schur_best:
                            schur_best = cap
                            driver = {"n": n, "J": J, "r0p": r0p, "ft": ft, "g04": g04}
                # Exact congruence normalization preserves 2x2 PSD identically without ill-conditioning
                if K_cs * r0p > 1e-35 and ft > 1e-35:
                    off = g04 / math.sqrt(K_cs * r0p * ft)
                    if abs(off) < 1e-14:
                        continue
                    psd2.append((np.array([0.0]), np.array([off]), np.array([0.0]), 1.0, 0.0, 1.0))
                else:
                    sc_row = 1.0 / max(abs(K_cs * r0p), abs(ft), abs(g04), 1e-35)
                    psd2.append((
                        np.array([0.0]),
                        np.array([g04 * sc_row]),
                        np.array([0.0]),
                        K_cs * r0p * sc_row,
                        0.0,
                        ft * sc_row,
                    ))
        st_max, x_max = _solve_sdp_tight(np.array([-1.0]), nonneg, psd2)
        st_min, x_min = _solve_sdp_tight(np.array([1.0]), nonneg, psd2)
        cg_max = float(x_max[0]) if x_max is not None else None
        cg_min = float(x_min[0]) if x_min is not None else None
        diff = abs(cg_max - schur_best) if cg_max is not None else None
        return {
            "bg": bg,
            "N_cut": N_cut,
            "status_max": st_max,
            "status_min": st_min,
            "cg_max_clarabel": cg_max,
            "cg_min_clarabel": cg_min,
            "cg_max_analytic_schur": schur_best,
            "sdp_vs_schur_diff": diff,
            "driving_level": driver,
        }

    vs_win2 = _solve_cg("vs", 4)
    het_by_N = [_solve_cg("het", nc) for nc in (2, 4, 6, 8, 12, 16, 20)]
    for row in het_by_N:
        assert row["sdp_vs_schur_diff"] is not None and row["sdp_vs_schur_diff"] <= 1e-12
    assert vs_win2["cg_max_analytic_schur"] == 0.0 and abs(vs_win2["cg_max_clarabel"]) <= 1e-4

    # Joint (c_g, c_h) Clarabel SDP ellipse at N_cut = 20 vs N_cut = 8
    ellipses: Dict[str, Any] = {}
    for nc in (8, 20):
        ch_bound = min(
            pw[lv]["het_s"].get(J, 0.0) / abs(pw[lv]["h3_sig2_s"].get(J, 0.0))
            for lv in range(2, nc + 1)
            for J in range(0, 2 * lv + 1, 2)
            if abs(pw[lv]["h3_sig2_s"].get(J, 0.0)) > 1e-30
        )
        cg_bound = next(r["cg_max_clarabel"] for r in het_by_N if r["N_cut"] == nc)
        pts = []
        for k_ang in range(16):
            th = 2.0 * math.pi * k_ang / 16.0
            q_dir = np.array([-math.cos(th) / max(1e-3, cg_bound), -math.sin(th) / max(1e-3, ch_bound)])
            nonneg_j = []
            psd2_j = []
            for n in range(1, nc + 1):
                for J in sorted(pw[n]["het_s"].keys()):
                    fs = pw[n]["het_s"][J]
                    hs = pw[n]["h3_sig2_s"].get(J, 0.0)
                    sc_l = 1.0 / max(1e-35, abs(fs))
                    nonneg_j.append((np.array([0.0, 0.5 * hs * sc_l]), 0.5 * fs * sc_l))
                    nonneg_j.append((np.array([0.0, -0.5 * hs * sc_l]), 0.5 * fs * sc_l))
                for J in sorted(pw[n]["het_t"].keys()):
                    if J % 2 == 1:
                        continue
                    ft = pw[n]["het_t"][J]
                    fs = pw[n]["het_s"].get(J, 0.0)
                    hs = pw[n]["h3_sig2_s"].get(J, 0.0)
                    g04 = pw[n]["g_s24"].get(J, 0.0)
                    r0p = 0.5 * fs
                    if K_cs * r0p > 1e-35 and ft > 1e-35:
                        d1 = math.sqrt(K_cs * r0p)
                        d2 = math.sqrt(ft)
                        if abs(g04 / (d1 * d2)) < 1e-14 and abs(hs / fs) < 1e-14:
                            continue
                        psd2_j.append((
                            np.array([0.0, 0.5 * K_cs * hs / (d1 * d1)]),
                            np.array([g04 / (d1 * d2), 0.0]),
                            np.array([0.0, 0.0]),
                            1.0,
                            0.0,
                            1.0,
                        ))
                    else:
                        sc_row = 1.0 / max(abs(K_cs * r0p), abs(ft), abs(g04), 1e-35)
                        psd2_j.append((
                            np.array([0.0, 0.5 * K_cs * hs * sc_row]),
                            np.array([g04 * sc_row, 0.0]),
                            np.array([0.0, 0.0]),
                            K_cs * r0p * sc_row,
                            0.0,
                            ft * sc_row,
                        ))
            st_j, x_j = _solve_sdp_tight(q_dir, nonneg_j, psd2_j)
            pts.append({
                "theta_deg": float(k_ang * 22.5),
                "status": st_j,
                "c_g": float(x_j[0]) if x_j is not None else None,
                "c_h": float(x_j[1]) if x_j is not None else None,
            })
        ellipses[f"N_{nc}"] = {"ch_max_win1": ch_bound, "cg_max_win2": cg_bound, "boundary": pts}

    print(
        f"  [Win2 N<=20 PASS ({time.time()-t0:.1f}s)] "
        + ", ".join(f"N={r['N_cut']}: {r['cg_max_clarabel']:.6f} (diff={r['sdp_vs_schur_diff']:.1e})" for r in het_by_N if r["N_cut"] in (8, 12, 16, 20)),
        flush=True,
    )
    return {
        "K_cs": K_cs,
        "vs_win2_obstructed": vs_win2,
        "het_win2_by_N": het_by_N,
        "joint_cg_ch_ellipses": ellipses,
        "elapsed_sec": round(time.time() - t0, 3),
    }


def _solve_cauchy_level_n(
    regime: str,
    n_exact: int,
    n_max_cauchy: int,
    families: Sequence[str],
) -> Dict[str, Any]:
    """Run global S_2xS_3 Cauchy + level-1..n_exact residue & double-pole system."""
    t0 = time.time()
    X0 = (-0.2713, -0.2071, -0.3137, -0.1683, -0.2491)
    lines = ("L12", "L23", "L34", "L45", "L51")
    h_step = -0.1731
    train_pairs = [(0, 2), (0, 1), (1, 2), (0, 3), (2, 4), (1, 4), (3, 4)]
    oos_pairs = [(0, 4), (1, 3), (2, 3)]

    mod = pa.GlobalPartialFractionCauchyModel(regime, n_exact=n_exact, n_max_cauchy=n_max_cauchy)
    n_e, n_odd = mod.n_even, mod.n_odd
    n_tot = n_e + n_odd + 1 + 1 + 5 + len(train_pairs)
    idx_ce0 = n_e + n_odd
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
        R[:, n_e : n_e + n_odd] = mod.cauchy_step_odd_batch(lines[k], [X0] * n, [S0] * n, [Sh] * n, Sv)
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
        Rah[:, n_e : n_e + n_odd] = mod.cauchy_step_odd_batch(lines[ka], [Yhb] * n, [S0a] * n, [Sha] * n, Sas)
        Yas = [tuple(X0[i] if i != ka else Sa for i in range(5)) for Sa in Sas]
        R = ((sb - Shb) / (S0b - Shb))[:, None] * Ra0 + ((sb - S0b) / (Shb - S0b))[:, None] * Rah
        R[:, n_e : n_e + n_odd] += mod.cauchy_step_odd_batch(lines[kb], Yas, [S0b] * n, [Shb] * n, Sbs)
        return R

    # 1. Multi-line Cauchy crossing
    cross_list, oos_cross_list = [], []
    for ka, kb in train_pairs:
        Sas, Sbs = [], []
        for da in [-0.213, -0.137, -0.059, 0.063, 0.141, 0.219]:
            Ya = tuple(X0[i] if i != ka else X0[ka] + da for i in range(5))
            if not pa.line_poles_safe(lines[kb], Ya, 0.03):
                continue
            for db in [-0.207, -0.129, -0.053, 0.071, 0.149, 0.223]:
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
    bnd_rows, bnd_meta, oos_bnd_rows, oos_bnd_meta = [], [], [], []
    for ka, kb in train_pairs:
        Sas_t, Sbs_t, t5_t, meta_t = [], [], [], []
        Sas_o, Sbs_o, t5_o, meta_o = [], [], [], []
        for idx_d, da in enumerate([-0.197, -0.143, -0.091, -0.037, 0.041, 0.089, 0.137, 0.183, -0.167, 0.113]):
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

    # 3. Massive residue factorization across n = 1..n_exact
    res_rows, res_meta = [], []
    rng_r = np.random.default_rng(777)
    for n in range(1, n_exact + 1):
        for tag_name in ("O_mm", "O_pp", "O_mp_a", "O_mp_b"):
            sms, t5s, metas = [], [], []
            n_want = 175 if tag_name.startswith("O_mp") else 155
            for _ in range(n_want * 6):
                if tag_name == "O_mm":
                    sm = pa.all_s10_from_cyclic(
                        float(n), rng_r.uniform(-0.42, -0.07), 0.0, rng_r.uniform(-0.42, -0.07), rng_r.uniform(-0.42, -0.07)
                    )
                    ab_ch, ij_b, pref, t4 = (0, 1), (2, 3), -float(n) * sm[(0, 4)] * sm[(1, 4)], sm[(0, 4)]
                elif tag_name == "O_pp":
                    sm = pa.all_s10_from_cyclic(
                        rng_r.uniform(-0.42, -0.07), rng_r.uniform(-0.42, -0.07), float(n), rng_r.uniform(-0.42, -0.07), 0.0
                    )
                    ab_ch, ij_b, pref, t4 = (2, 3), (0, 4), -float(n) * sm[(1, 2)] * sm[(1, 3)], sm[(1, 2)]
                elif tag_name == "O_mp_a":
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
                    for i in range(3)
                    for j in range(i + 1, 3)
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
            R[:, n_e : n_e + n_odd] = -Mo / np.array(t5s)[:, None]
            res_rows.append(R)
            res_meta.extend(metas)
    A_res = np.vstack(res_rows)

    # 4. Double-pole crossing across level-1..n_exact pairs
    dp_pairs = [(1, 1), (2, 1), (2, 2)]
    if n_exact >= 3:
        dp_pairs.extend([(3, 1), (3, 2), (3, 3)])
    if n_exact >= 4:
        dp_pairs.extend([(4, 1), (4, 2), (4, 3), (4, 4)])
    dp_rows: List[np.ndarray] = []
    dp_lvl: List[int] = []
    eps_dp = 1e-6
    n_dp_pts = 65
    rng_dp = np.random.default_rng(999)
    for n_p, m_p in dp_pairs:
        max_lvl = max(n_p, m_p)
        for dp_tag in ("I", "II", "III"):
            sms_ab_p, sms_ab_m, sms_cd_p, sms_cd_m = [], [], [], []
            for _ in range(n_dp_pts):
                a1, a2, a3 = rng_dp.uniform(-0.38, 0.28), rng_dp.uniform(-0.38, 0.28), rng_dp.uniform(-0.38, 0.28)
                if dp_tag == "I":
                    ab, cd = (0, 1), (2, 3)
                    sms_ab_p.append(pa.all_s10_from_cyclic(float(n_p), a1, float(m_p) + eps_dp, a2, a3))
                    sms_ab_m.append(pa.all_s10_from_cyclic(float(n_p), a1, float(m_p) - eps_dp, a2, a3))
                    sms_cd_p.append(pa.all_s10_from_cyclic(float(n_p) + eps_dp, a1, float(m_p), a2, a3))
                    sms_cd_m.append(pa.all_s10_from_cyclic(float(n_p) - eps_dp, a1, float(m_p), a2, a3))
                elif dp_tag == "II":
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
            Ro[:, n_e : n_e + n_odd] = eps_dp * ((o1p - o1m) - (o2p - o2m)) / 2.0
            dp_rows.extend([Re, Ro])
            dp_lvl.extend([max_lvl] * (2 * n_dp_pts))
    A_dp = np.vstack(dp_rows)
    dp_lvl_arr = np.array(dp_lvl, dtype=int)

    fam_out: Dict[str, Any] = {}
    for fam in families:
        b_bnd = np.array([pa.eval_4pt_target_stu_dF(fam, s4, t4) for (_, _, s4, t4) in bnd_meta])
        b_res = np.array([pref * pa.eval_4pt_target_res_n(fam, n, t4) for (n, pref, t4) in res_meta])
        b_oos = np.array([pa.eval_4pt_target_stu_dF(fam, s4, t4) for (_, _, s4, t4) in oos_bnd_meta])

        s_bnd = max(1e-12, float(np.max(np.abs(b_bnd))))
        raw_res_max = float(np.max(np.abs(b_res))) if len(b_res) else 0.0
        s_res = raw_res_max if raw_res_max > 1e-10 else s_bnd
        Aw = np.vstack([A_bnd / s_bnd, A_res / s_res, A_cross / s_bnd, A_dp / s_res])
        bw = np.concatenate([b_bnd / s_bnd, b_res / s_res, np.zeros(len(A_cross)), np.zeros(len(A_dp))])
        col_norms = np.maximum(np.linalg.norm(Aw, axis=0), 1e-30)
        A_eq = Aw / col_norms
        Q_raw, _ = np.linalg.qr(A_eq, mode="reduced")
        phi, _, rank_sol, _ = sp_la.lstsq(A_eq, bw, cond=1e-11, lapack_driver="gelsy")
        theta = phi / col_norms

        eb = float(np.max(np.abs(A_bnd @ theta - b_bnd)) / s_bnd)
        er = float(np.max(np.abs(A_res @ theta - b_res)) / s_res)
        ec = float(np.max(np.abs(A_cross @ theta)) / s_bnd)
        dp_resid = np.abs(A_dp @ theta) / s_res
        ed = float(np.max(dp_resid))
        ed_l3 = float(np.max(dp_resid[dp_lvl_arr == 3])) if np.any(dp_lvl_arr == 3) else 0.0
        ed_l4 = float(np.max(dp_resid[dp_lvl_arr == 4])) if np.any(dp_lvl_arr == 4) else 0.0
        eo_b = float(np.max(np.abs(A_oos_bnd @ theta - b_oos)) / max(1e-12, float(np.max(np.abs(b_oos)))))
        eo_c = float(np.max(np.abs(A_oos_cross @ theta)) / s_bnd)
        y = bw - Q_raw @ (Q_raw.T @ bw)
        y = y - Q_raw @ (Q_raw.T @ y)
        dual_orth = float(np.max(np.abs(A_eq.T @ y)) / max(1e-30, float(np.linalg.norm(y))))
        dual_lb = float(abs(np.dot(y, bw)) / max(1e-30, float(np.sum(np.abs(y)))))
        assert dual_orth < 1e-10, f"Dual orthogonality failed for {regime} n={n_exact} {fam}: {dual_orth}"
        fam_out[fam] = {
            "rank_used": int(rank_sol),
            "max_abs_theta": float(np.max(np.abs(theta))),
            "in_bnd_rel": eb,
            "in_res_rel": er,
            "in_crs_rel": ec,
            "in_dp_rel": ed,
            "in_dp_level3_rel": ed_l3,
            "in_dp_level4_rel": ed_l4,
            "in_max_rel": max(eb, er, ec, ed),
            "oos_bnd_rel": eo_b,
            "oos_crs_rel": eo_c,
            "exact_dual_Linf_LB": dual_lb,
            "dual_orthogonality_err": dual_orth,
        }

    n_rows = int(len(A_bnd) + len(A_res) + len(A_cross) + len(A_dp))
    return {
        "regime": regime,
        "n_exact": n_exact,
        "n_max_cauchy": n_max_cauchy,
        "n_cols": n_tot,
        "n_even": n_e,
        "n_odd": n_odd,
        "n_rows": n_rows,
        "overdetermination_ratio": round(n_rows / n_tot, 2),
        "dp_pairs": [list(p) for p in dp_pairs],
        "families": fam_out,
        "elapsed_sec": round(time.time() - t0, 2),
    }


def _cauchy_worker(args: Tuple[str, int, int, Tuple[str, ...]]) -> Tuple[str, Dict[str, Any]]:
    regime, nex, n_max_cauchy, families = args
    key = f"{regime}_nExact{nex}"
    return key, _solve_cauchy_level_n(regime, nex, n_max_cauchy, families)


def run_level4_cauchy_suite() -> Dict[str, Any]:
    """Run Level-4 (n_exact=4) global Cauchy dispersion + (4,1)..(4,4) double-pole closure."""
    t0 = time.time()
    print("\n[Prong 2B-3] Running Level-4 (n_exact=4) Global Cauchy Dispersion Closure...", flush=True)
    families = ("VS_minus_EH", "S_2_4", "H_3_m2", "NEG_DoublePole_n2", "NEG_Spin2_n2_viol")
    specs = [
        ("SpinCap_NoN1", 2, 36, families),
        ("SpinCap_NoN1", 3, 36, families),
        ("SpinCap_NoN1", 4, 36, families),
        ("SpinCap_AllowN1", 4, 36, families),
        ("FullDegen_NoN1", 4, 36, families),
        ("FullDegen_AllowN1", 4, 36, families),
    ]
    runs: Dict[str, Any] = {}
    with ProcessPoolExecutor(max_workers=4) as pool:
        for key, res in pool.map(_cauchy_worker, specs):
            runs[key] = res
            vs_err = res["families"]["VS_minus_EH"]["in_max_rel"]
            s24_err = res["families"]["S_2_4"]["in_max_rel"]
            h3_err = res["families"]["H_3_m2"]["in_max_rel"]
            print(
                f"  [{key}] cols={res['n_cols']} rows={res['n_rows']} | "
                f"VS={vs_err:.3e}, S24={s24_err:.3e}, H3={h3_err:.3e} ({res['elapsed_sec']}s)",
                flush=True,
            )
    # Verify positive control (VS passes FullDegen_AllowN1 at n_exact=4) & real negative-control separation
    assert runs["FullDegen_AllowN1_nExact4"]["families"]["VS_minus_EH"]["in_max_rel"] < 1e-4
    assert runs["SpinCap_NoN1_nExact4"]["families"]["VS_minus_EH"]["exact_dual_Linf_LB"] > 0.50
    assert runs["FullDegen_NoN1_nExact4"]["families"]["VS_minus_EH"]["exact_dual_Linf_LB"] > 0.50
    assert runs["SpinCap_NoN1_nExact4"]["families"]["NEG_Spin2_n2_viol"]["in_max_rel"] > 2e-3
    assert runs["SpinCap_NoN1_nExact4"]["families"]["NEG_Spin2_n2_viol"]["exact_dual_Linf_LB"] > 5e-4
    assert runs["FullDegen_AllowN1_nExact4"]["families"]["NEG_DoublePole_n2"]["oos_crs_rel"] > 1.0
    return {"families": list(families), "runs": runs, "elapsed_sec": round(time.time() - t0, 2)}


def main() -> None:
    t0 = time.time()
    print("=== PRONG 2: 6-PT MHV HODGES, DOUBLE-SOFT & HIGH-LEVEL N<=20 / N<=40 / LEVEL-4 CLOSURE ===", flush=True)

    part_a = run_part_a_6pt_hodges_audit(dps=65)
    print(
        f"  [Prong 2A PASS ({part_a['elapsed_sec']}s)] "
        f"ref_err={part_a['invariance']['ref_spinor_rel_err']:.2e}, "
        f"max_EH_3pt={part_a['max_EH_3pt_pole_residue']:.2e}, "
        f"R3_svd={part_a['p123_factorization_2x2_svd']['R3_tree_svd_s2_over_s1']:.2e}, "
        f"defect_svd={part_a['p123_factorization_2x2_svd']['nonfactorizing_contact_defect_svd_s2_over_s1']:.3f}",
        flush=True,
    )

    win2_n20 = run_win2_sdp_to_n20()

    print("\n[Prong 2B-2] Running n <= 40 (80-digit) helicity-split positivity windows...", flush=True)
    t_h = time.time()
    n40_raw = pb2.compute_4d_helicity_split_windows(n_max=40, dps=80)
    # Extract finite JSON-serializable summary of n<=40 results
    n40_summary = {
        "n_max": 40,
        "dps": 80,
        "parity_split_allplus_windows": n40_raw["parity_split_allplus_windows"],
        "heterotic_massive_single_minus_gS24_max_abs_cg": float(n40_raw["heterotic_massive_single_minus_gS24_max_abs_cg"]),
        "coupled_2x2_models_audit": {
            k: {
                "pass_full_2x2_psd": bool(v["pass_full_2x2_psd"]),
                "first_fail_n": v["first_fail_n"],
                "min_2x2_det_rel": float(v["min_2x2_det_rel"]),
                "min_rho_0p": float(v["min_rho_0p"]),
                "min_rho_0m": float(v["min_rho_0m"]),
                "min_rho_4p": float(v["min_rho_4p"]),
                "min_rho_4m": float(v["min_rho_4m"]),
                "EFT_g0": float(v["EFT_g0"]),
                "EFT_a3": float(v["EFT_a3"]),
                "EFT_f0": float(v["EFT_f0"]),
                "inside_Attack1_std": bool(v["inside_Attack1_std"]),
            }
            for k, v in n40_raw["coupled_2x2_models_audit"].items()
        },
        "elapsed_sec": round(time.time() - t_h, 2),
    }
    print(
        f"  [n<=40 PASS ({n40_summary['elapsed_sec']}s)] "
        f"het_max_cg={n40_summary['heterotic_massive_single_minus_gS24_max_abs_cg']:.6f}",
        flush=True,
    )

    lvl4 = run_level4_cauchy_suite()

    payload = {
        "schema_version": "1.0",
        "elapsed_sec": round(time.time() - t0, 2),
        "part_a_6pt_hodges": part_a,
        "part_b1_win2_het_sdp_n20": win2_n20,
        "part_b2_helicity_split_n40": n40_summary,
        "part_b3_level4_cauchy": lvl4,
    }
    p_repo, p_scr = wc.save_json_both("prong2_6pt_level4_results.json", payload)
    cg20 = next(r["cg_max_clarabel"] for r in win2_n20["het_win2_by_N"] if r["N_cut"] == 20)
    s24_l4 = lvl4["runs"]["FullDegen_NoN1_nExact4"]["families"]["S_2_4"]["in_max_rel"]
    h3_l4 = lvl4["runs"]["FullDegen_NoN1_nExact4"]["families"]["H_3_m2"]["in_max_rel"]
    wc.append_decision(
        "prong2_6pt_level4",
        "Ran 50-digit 6-pt Hodges + P123 factorization + double-soft + N<=20 SDP + n<=40 positivity + Level-4 Cauchy",
        "Audit 6-pt factorization/double-soft constraints on non-string uplifts and close Wave 8/7A hierarchy",
        f"{p_repo}",
        f"DONE in {payload['elapsed_sec']}s: EH_3pt_max={part_a['max_EH_3pt_pole_residue']:.2e}, Het_cg_N20={cg20:.6f}, S24_L4_FullDegen={s24_l4:.3f}, H3_L4_FullDegen={h3_l4:.3f}",
    )
    print(f"\n[Prong 2 DONE in {payload['elapsed_sec']}s] Saved:\n  {p_repo}\n  {p_scr}", flush=True)


if __name__ == "__main__":
    main()
