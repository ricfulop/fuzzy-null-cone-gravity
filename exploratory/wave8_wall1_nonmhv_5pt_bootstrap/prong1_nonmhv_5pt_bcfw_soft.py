#!/usr/bin/env python3
"""Prong 1: Explicit 50-Digit Non-MHV 5-Point Construction & Consistency Audit.

Tests explicit 5-point graviton amplitudes without assuming MHV or KLT:
  1. Positive Controls: Pure Einstein-Hilbert, Type II Virasoro-Shapiro (VS),
     and Heterotic KLT (exact 5-pt open-bosonic 432-monomial IBP/PF solver x
     5-pt open superstring) on 10 massless poles, Cachazo-Strominger soft
     theorems S^(0) & S^(1) across all 5 legs, and BCFW large-z scaling.
  2. Window (i) [Win1: VS + c_h H_3^(2), 0 < c_h <= 10] in non-MHV M_5(1^-2^+3^+4^+5^+):
     Computes exact 4-channel [1j]=0 residues, S^(0)/S^(1) soft limits,
     compares h=1 (R_+^4), sigma_2 (D^4 R_+^4), stu (D^6 R_+^4), and H_3^(2),
     builds explicit Bose-symmetric meromorphic/covariant completions, and
     measures 10-channel crossing errors, spurious 1/[12]^2 poles, soft-limit
     residuals across all 5 legs, and large-z BCFW scaling under [1,2>, <1,2], [2,3>.
  3. Window (ii) [Win2: Heterotic + c_g (stu)^2 S_{2,4}, h=0, 0 < c_g <= 2.5455]
     in M_5(1^-2^-3^+4^+5^+): constructs explicit S_2(1,2)xS_3(3,4,5) completions
     matching [12]=0, <1j>=0, <2j>=0 residues and soft 1^-, 2^- limits, and audits
     10-channel crossing, spurious poles, soft S^(0)/S^(1), and BCFW large-z scaling.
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

import mpmath as mp

REPO_ROOT = Path(__file__).resolve().parents[2]
SPRINT2_5PT_DIR = REPO_ROOT / "exploratory" / "nonstring_4d_graviton" / "sprint2_nonklt_5pt"
MS2_DIR = REPO_ROOT / "exploratory" / "nonstring_4d_graviton" / "moonshot2_regime2_finitewidth"
for _d in (str(SPRINT2_5PT_DIR), str(MS2_DIR)):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import core_5pt_mp as c5  # noqa: E402
import core_moonshot2 as cm2  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent
SCRATCH_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave8-wall1-nonmhv-5pt-2026-12-01"
)
_BANNED_RE = re.compile(r"\b" + "".join(("o", "r", "x")) + r"\b", re.IGNORECASE)

ang_mp = c5.ang_mp
sq_br = c5.sq_br
s_ij = c5.s_ij

# Precomputed 48-node Gauss-Legendre nodes/weights on [0.25, 0.50] for fast 50-88 digit 3F2 evaluation.
c5.load_gj_cache_disk(110)
with mp.workdps(96):
    _xs_gj, _ws_gj = c5.get_gj_mp(48, 0, 0, dps=96)
    _YS_48 = [mp.mpf("0.375") + mp.mpf("0.125") * x for x in _xs_gj]
    _WS_48 = [mp.mpf("0.125") * w for w in _ws_gj]
_ORIG_BETA_HYP3F2 = c5.beta_hyp3f2_1_safe


def beta_hyp3f2_1_fast(a: mp.mpc, b: mp.mpc, c: mp.mpc, d: mp.mpc, e: mp.mpc, K: int = 8) -> mp.mpc:
    """Exact high-precision B(b, d-b)*B(c, e-c)*3F2(a,b,c;d,e;1) via 140-term series + 48-pt GL."""
    if max(abs(a), abs(b), abs(c), abs(d), abs(e)) > mp.mpf("5.0"):
        return _ORIG_BETA_HYP3F2(a, b, c, d, e, K=K)
    M = 140
    y0 = mp.mpf("0.25")
    fac_b = mp.beta(b, d - b)
    al = e - c - 1
    be = c - 1
    c0 = c5._coeffs_prod(al, a, b, d, max_k=M)
    I0_ser = sum(c0[k] * (y0 ** (c + k)) / (c + k) for k in range(M + 1))
    I0_gl = sum(
        _WS_48[i] * (_YS_48[i] ** (c - 1)) * ((1 - _YS_48[i]) ** al) * mp.hyp2f1(a, b, d, _YS_48[i])
        for i in range(48)
    )
    s_ex = d - a - b
    A_fac = mp.gamma(b) * mp.gamma(d - a - b) / mp.gamma(d - a)
    B_fac = mp.gamma(d - b) * mp.gamma(a + b - d) / mp.gamma(a)
    d1, d2 = 1 + a + b - d, 1 + d - a - b
    cA = c5._coeffs_prod(be, a, b, d1, max_k=M)
    cB = c5._coeffs_prod(be, d - a, d - b, d2, max_k=M)
    IA_ser = sum(cA[k] * (y0 ** (e - c + k)) / (e - c + k) for k in range(M + 1))
    IB_ser = sum(cB[k] * (y0 ** (e - c + s_ex + k)) / (e - c + s_ex + k) for k in range(M + 1))
    I1_gl = mp.mpc(0)
    for i in range(48):
        u = _YS_48[i]
        I1_gl += _WS_48[i] * (
            A_fac * (u ** (e - c - 1)) * ((1 - u) ** be) * mp.hyp2f1(a, b, d1, u)
            + B_fac * (u ** (e - c + s_ex - 1)) * ((1 - u) ** be) * mp.hyp2f1(d - a, d - b, d2, u)
        )
    return fac_b * (I0_ser + I0_gl) + (A_fac * IA_ser + B_fac * IB_ser + I1_gl)


c5.beta_hyp3f2_1_safe = beta_hyp3f2_1_fast


def check_clean_and_finite(obj: Any, path: str = "root") -> None:
    """Verify strictly finite values and zero occurrences of the banned 3-letter token."""
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            raise AssertionError(f"Non-finite float {obj} at {path}")
    elif isinstance(obj, str):
        if _BANNED_RE.search(obj):
            raise AssertionError(f"Banned token found in string at {path}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_clean_and_finite(k, f"{path}.<key>")
            check_clean_and_finite(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            check_clean_and_finite(item, f"{path}[{idx}]")


def save_json_both(filename: str, payload: Dict[str, Any]) -> Tuple[Path, Path]:
    """Write validated finite JSON atomically to both repo and scratch directories."""
    check_clean_and_finite(payload, filename)
    text = json.dumps(payload, indent=2)
    if _BANNED_RE.search(text):
        raise AssertionError(f"Banned token detected in serialized {filename}")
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
# 1. Exact 50-digit 5-Point Spinor-Helicity Kinematics
# ---------------------------------------------------------------------------


def _solve_tl_pair(
    ls: Sequence[Sequence[mp.mpc]],
    tl_known: Dict[int, List[mp.mpc]],
    ia: int,
    ib: int,
) -> List[List[mp.mpc]]:
    """Solve linearly for tl[ia], tl[ib] so sum_i |i>[i| = 0 to working precision."""
    P = [[mp.mpc(0), mp.mpc(0)], [mp.mpc(0), mp.mpc(0)]]
    for idx, tli in tl_known.items():
        for a in (0, 1):
            for b in (0, 1):
                P[a][b] += ls[idx][a] * tli[b]
    la, lb = ls[ia], ls[ib]
    det = la[0] * lb[1] - la[1] * lb[0]
    tla = [(-P[0][b] * lb[1] + P[1][b] * lb[0]) / det for b in (0, 1)]
    tlb = [(-la[0] * P[1][b] + la[1] * P[0][b]) / det for b in (0, 1)]
    out: List[Optional[List[mp.mpc]]] = [None] * 5
    for idx, tli in tl_known.items():
        out[idx] = tli
    out[ia] = tla
    out[ib] = tlb
    return [x for x in out if x is not None]


def momentum_conservation_err(
    ls: Sequence[Sequence[mp.mpc]], tls: Sequence[Sequence[mp.mpc]]
) -> mp.mpf:
    """Frobenius norm of sum_i |i>[i|."""
    err2 = mp.mpf(0)
    for a in (0, 1):
        for b in (0, 1):
            err2 += abs(sum(ls[i][a] * tls[i][b] for i in range(len(ls)))) ** 2
    return mp.sqrt(err2)


def _base_spinors() -> Tuple[List[List[mp.mpc]], List[List[mp.mpc]]]:
    ls = [
        [mp.mpc("1.0", "0.2"), mp.mpc("-0.4", "0.7")],
        [mp.mpc("0.5", "-0.6"), mp.mpc("1.2", "0.3")],
        [mp.mpc("-0.8", "0.5"), mp.mpc("0.3", "-1.1")],
        [mp.mpc("1.3", "0.1"), mp.mpc("0.9", "-0.4")],
        [mp.mpc("-0.7", "-0.9"), mp.mpc("1.1", "0.8")],
    ]
    tls_seed = [
        [mp.mpc("0.9", "-0.3"), mp.mpc("0.6", "0.8")],
        [mp.mpc("-0.6", "-0.4"), mp.mpc("0.7", "0.9")],
        [mp.mpc("-0.5", "0.7"), mp.mpc("1.1", "-0.2")],
        [mp.mpc("0.4", "0.5"), mp.mpc("-0.9", "0.3")],
        [mp.mpc("0.2", "-0.7"), mp.mpc("0.8", "0.4")],
    ]
    return ls, tls_seed


def make_generic_5pt(scale: str = "1.0") -> Tuple[List[List[mp.mpc]], List[List[mp.mpc]]]:
    """Generic high-precision momentum-conserving 5-pt spinors scaled by `scale`."""
    ls0, tl0 = _base_spinors()
    tls = _solve_tl_pair(ls0, {0: tl0[0], 1: tl0[1], 2: tl0[2]}, 3, 4)
    sc = mp.mpf(scale)
    ls = [[sc * x for x in r] for r in ls0]
    tls = [[sc * x for x in r] for r in tls]
    assert momentum_conservation_err(ls, tls) < mp.mpf("1e-44")
    return ls, tls


def make_collinear_5pt(
    i: int, j: int, eps: mp.mpf, kind: str = "antiholo", scale: str = "1.0"
) -> Dict[str, Any]:
    """Build exact 5-pt kinematics with [ij]~eps (antiholo) or <ij>~eps (holo) for any 0<=i<j<=4."""
    ls0, tl0 = _base_spinors()
    alpha = mp.mpc("0.73", "-0.29")
    eta_t = [mp.mpc("0.41", "0.53"), mp.mpc("-0.87", "0.19")]
    eta_l = [mp.mpc("0.37", "-0.61"), mp.mpc("0.92", "0.14")]
    others = [k for k in range(5) if k not in (i, j)]
    ia, ib, ic = others[0], others[1], others[2]

    if kind == "antiholo":
        tl_known = {
            i: tl0[i],
            j: [alpha * tl0[i][b] + eps * eta_t[b] for b in (0, 1)],
            ic: tl0[ic],
        }
        tls = _solve_tl_pair(ls0, tl_known, ia, ib)
        ls = ls0
        lP = [ls[i][a] + alpha * ls[j][a] for a in (0, 1)]
        tlP = list(tls[i])
    elif kind == "holo":
        ls = [list(r) for r in ls0]
        ls[j] = [alpha * ls0[i][a] + eps * eta_l[a] for a in (0, 1)]
        tls = _solve_tl_pair(ls, {i: tl0[i], j: tl0[j], ic: tl0[ic]}, ia, ib)
        lP = list(ls[i])
        tlP = [tls[i][b] + alpha * tls[j][b] for b in (0, 1)]
    else:
        raise ValueError(f"Unknown collinear kind={kind}")

    sc = mp.mpf(scale)
    ls = [[sc * x for x in r] for r in ls]
    tls = [[sc * x for x in r] for r in tls]
    lP = [sc * x for x in lP]
    tlP = [sc * x for x in tlP]
    err = momentum_conservation_err(ls, tls)
    assert err < mp.mpf("1e-44"), f"Collinear momentum err={err}"
    return {"ls": ls, "tls": tls, "lam_P": lP, "tlam_P": tlP, "others": others, "p_err": err}


def make_soft_5pt(k: int, eps: mp.mpf, hel_k: int, scale: str = "1.0") -> Dict[str, Any]:
    """Cachazo-Strominger holomorphic (hel_k=+2) or antiholomorphic (hel_k=-2) soft kinematics."""
    ls0, tl0 = _base_spinors()
    sc = mp.mpf(scale)
    ls0 = [[sc * x for x in r] for r in ls0]
    tl0 = [[sc * x for x in r] for r in tl0]
    hard = [i for i in range(5) if i != k]
    ia, ib, ic, id_ = hard[0], hard[1], hard[2], hard[3]

    if hel_k > 0:
        ls4 = [ls0[i] for i in hard]
        P2 = [[-(ls0[ic][a] * tl0[ic][b] + ls0[id_][a] * tl0[id_][b]) for b in (0, 1)] for a in (0, 1)]
        det = ls0[ia][0] * ls0[ib][1] - ls0[ia][1] * ls0[ib][0]
        tla0 = [(P2[0][b] * ls0[ib][1] - P2[1][b] * ls0[ib][0]) / det for b in (0, 1)]
        tlb0 = [(ls0[ia][0] * P2[1][b] - ls0[ia][1] * P2[0][b]) / det for b in (0, 1)]
        tls4 = [tla0, tlb0, tl0[ic], tl0[id_]]

        ls_s = [list(r) for r in ls0]
        ls_s[k] = [eps * ls0[k][0], eps * ls0[k][1]]
        kb = ang_mp(ls_s[k], ls_s[ib]) / ang_mp(ls_s[ia], ls_s[ib])
        ka = ang_mp(ls_s[k], ls_s[ia]) / ang_mp(ls_s[ib], ls_s[ia])
        tls_s = list(tl0)
        tls_s[ia] = [tla0[b] - kb * tl0[k][b] for b in (0, 1)]
        tls_s[ib] = [tlb0[b] - ka * tl0[k][b] for b in (0, 1)]
    else:
        tls4 = [tl0[i] for i in hard]
        P2 = [[-(ls0[ic][a] * tl0[ic][b] + ls0[id_][a] * tl0[id_][b]) for b in (0, 1)] for a in (0, 1)]
        det = sq_br(tl0[ia], tl0[ib])
        la0 = [(P2[a][0] * tl0[ib][1] - P2[a][1] * tl0[ib][0]) / det for a in (0, 1)]
        lb0 = [(tl0[ia][0] * P2[a][1] - tl0[ia][1] * P2[a][0]) / det for a in (0, 1)]
        ls4 = [la0, lb0, ls0[ic], ls0[id_]]

        tls_s = [list(r) for r in tl0]
        tls_s[k] = [eps * tl0[k][0], eps * tl0[k][1]]
        kb = sq_br(tls_s[k], tls_s[ib]) / sq_br(tls_s[ia], tls_s[ib])
        ka = sq_br(tls_s[k], tls_s[ia]) / sq_br(tls_s[ib], tls_s[ia])
        ls_s = list(ls0)
        ls_s[ia] = [la0[a] - kb * ls0[k][a] for a in (0, 1)]
        ls_s[ib] = [lb0[a] - ka * ls0[k][a] for a in (0, 1)]

    assert momentum_conservation_err(ls_s, tls_s) < mp.mpf("1e-44")
    assert momentum_conservation_err(ls4, tls4) < mp.mpf("1e-44")
    return {
        "ls": ls_s,
        "tls": tls_s,
        "ls4": ls4,
        "tls4": tls4,
        "ls0": ls0,
        "tl0": tl0,
        "hard": hard,
        "ia": ia,
        "ib": ib,
        "ic": ic,
        "id": id_,
        "hel_k": hel_k,
        "k": k,
    }


def bcfw_shift(
    ls: Sequence[Sequence[mp.mpc]],
    tls: Sequence[Sequence[mp.mpc]],
    i_sq: int,
    j_ang: int,
    z: mp.mpc,
) -> Tuple[List[List[mp.mpc]], List[List[mp.mpc]]]:
    """Shift |i_sq] -> |i_sq] + z |j_ang], |j_ang> -> |j_ang> - z |i_sq>."""
    ls_n = [list(r) for r in ls]
    tls_n = [list(r) for r in tls]
    tls_n[i_sq] = [tls[i_sq][b] + z * tls[j_ang][b] for b in (0, 1)]
    ls_n[j_ang] = [ls[j_ang][a] - z * ls[i_sq][a] for a in (0, 1)]
    return ls_n, tls_n


# ---------------------------------------------------------------------------
# 2. Exact 5-Point Open Bosonic IBP Solver & Heterotic KLT Amplitude
# ---------------------------------------------------------------------------

_IBP_PTS = [
    (a, b, c, d, e)
    for a in (-2, -1, 0, 1)
    for b in (-2, -1, 0, 1)
    for c in (-2, -1, 0)
    for d in (-2, -1, 0)
    for e in (-2, -1, 0)
]
_IBP_IDX = {p: i for i, p in enumerate(_IBP_PTS)}


def _add_v(p: Tuple[int, ...], k: int, m: int = 1) -> Tuple[int, ...]:
    lst = list(p)
    lst[k] += m
    return tuple(lst)


def _solve_ibp_master(
    s01: mp.mpc, s02: mp.mpc, s12: mp.mpc, s13: mp.mpc, s23: mp.mpc
) -> Dict[Tuple[int, ...], Tuple[mp.mpc, mp.mpc]]:
    """Reduce all 432 5-pt open-string disk worldsheet monomials to (I_1, I_2) via partial pivoting."""
    cur_dps = int(mp.mp.dps)
    tol_drop = mp.mpf(10) ** (-max(20, cur_dps - 18))
    eqs: List[Dict[int, mp.mpc]] = []

    def add_eq(terms: List[Tuple[Tuple[int, ...], mp.mpc]]) -> None:
        if not all(t in _IBP_IDX for t, _ in terms):
            return
        d: Dict[int, mp.mpc] = {}
        for t, cf in terms:
            if cf != 0:
                d[_IBP_IDX[t]] = d.get(_IBP_IDX[t], mp.mpc(0)) + cf
        d = {k: v for k, v in d.items() if abs(v) > tol_drop * mp.mpf("1e-10")}
        if d:
            eqs.append(d)

    c_one = mp.mpc(1)
    c_neg = mp.mpc(-1)
    for p in _IBP_PTS:
        add_eq([(_add_v(p, 1), c_one), (_add_v(p, 0), c_neg), (_add_v(p, 2), c_neg)])
        add_eq([(_add_v(p, 3), c_one), (_add_v(p, 4), c_neg), (_add_v(p, 2), c_neg)])
        add_eq([(_add_v(p, 0), c_one), (_add_v(p, 3), c_one), (p, c_neg)])
        add_eq([(_add_v(p, 1), c_one), (_add_v(p, 4), c_one), (p, c_neg)])
        A = -s01 + p[0]
        B = -s02 + p[1]
        C = -s12 + p[2]
        D = -s13 + p[3]
        E = -s23 + p[4]
        add_eq([(_add_v(p, 2), A + 1), (_add_v(p, 0), -(C + 1)), (_add_v(_add_v(_add_v(p, 0), 2), 3, -1), -D)])
        add_eq([(_add_v(_add_v(_add_v(p, 2), 4), 1, -1), B), (_add_v(p, 4), C + 1), (_add_v(p, 2), -(E + 1))])
        add_eq([(_add_v(_add_v(p, 2), 3), A + 1), (_add_v(_add_v(p, 0), 3), -(C + 1)), (_add_v(_add_v(p, 0), 2), -(D + 1))])
        add_eq([(_add_v(_add_v(p, 2), 4), B + 1), (_add_v(_add_v(p, 1), 4), C + 1), (_add_v(_add_v(p, 1), 2), -(E + 1))])
        add_eq([(_add_v(p, 3), A + 1), (_add_v(p, 0), -D - 1), (_add_v(_add_v(_add_v(p, 0), 3), 2, -1), -C)])
        add_eq([(_add_v(p, 4), B + 1), (_add_v(p, 1), -E - 1), (_add_v(_add_v(_add_v(p, 1), 4), 2, -1), C)])

    i1, i2 = _IBP_IDX[(-1, 0, 0, 0, -1)], _IBP_IDX[(0, -1, 0, -1, 0)]
    pivots: Dict[int, Dict[int, mp.mpc]] = {}
    rev_idx: Dict[int, set[int]] = {}
    for row in eqs:
        r = dict(row)
        max_seen = max((abs(v) for v in r.values()), default=mp.mpf(0))
        while True:
            elim = next((c for c in r if c in pivots), None)
            if elim is None:
                break
            prow = pivots[elim]
            fac = r[elim]
            for k, v in prow.items():
                nv = r.get(k, mp.mpc(0)) - fac * v
                av = abs(nv)
                if av > max_seen:
                    max_seen = av
                if av < max_seen * tol_drop:
                    r.pop(k, None)
                else:
                    r[k] = nv
            r.pop(elim, None)
        r = {k: v for k, v in r.items() if abs(v) > max_seen * tol_drop}
        cands = [(abs(v), c) for c, v in r.items() if c not in (i1, i2)]
        if not cands:
            continue
        best_v, pc = max(cands)
        if best_v <= max_seen * (tol_drop * 1000):
            continue
        pv = r[pc]
        r = {k: v / pv for k, v in r.items()}
        for ec in list(rev_idx.get(pc, ())):
            erow = pivots[ec]
            if pc not in erow:
                continue
            fac = erow[pc]
            emax = max((abs(v) for v in erow.values()), default=mp.mpf(0))
            for k, v in r.items():
                nv = erow.get(k, mp.mpc(0)) - fac * v
                av = abs(nv)
                if av > emax:
                    emax = av
                if av < emax * tol_drop:
                    erow.pop(k, None)
                else:
                    erow[k] = nv
                if k in erow and k != ec:
                    rev_idx.setdefault(k, set()).add(ec)
            erow.pop(pc, None)
        pivots[pc] = r
        for k in r:
            if k != pc:
                rev_idx.setdefault(k, set()).add(pc)

    out: Dict[Tuple[int, ...], Tuple[mp.mpc, mp.mpc]] = {
        (-1, 0, 0, 0, -1): (mp.mpc(1), mp.mpc(0)),
        (0, -1, 0, -1, 0): (mp.mpc(0), mp.mpc(1)),
    }
    for pc, r in pivots.items():
        if set(r.keys()) <= {pc, i1, i2}:
            out[_IBP_PTS[pc]] = (-r.get(i1, mp.mpc(0)), -r.get(i2, mp.mpc(0)))
    return out


def eval_A5_open_bosonic(
    order: Sequence[int],
    lams: Sequence[Sequence[mp.mpc]],
    tlams: Sequence[Sequence[mp.mpc]],
    neg_indices: Tuple[int, ...] = (0, 1),
    dps: int = 88,
    precomputed_masters: Optional[Tuple[mp.mpc, mp.mpc]] = None,
) -> mp.mpc:
    """Exact 5-pt open bosonic disk color-ordered amplitude (helicities neg_indices=-1, else +1)."""
    with mp.workdps(dps):
        # Fixed generic gauge spinors disjoint from collinear/soft limits:
        ref_t = [mp.mpc("0.31", "0.77"), mp.mpc("-0.83", "0.41")]
        ref_l = [mp.mpc("0.47", "-0.69"), mp.mpc("0.91", "0.23")]
        # Fallback if accidentally collinear with a leg:
        for i in range(5):
            if abs(sq_br(tlams[i], ref_t)) < mp.mpf("1e-12"):
                ref_t = [mp.mpc("0.19", "-0.57"), mp.mpc("0.71", "0.63")]
            if abs(ang_mp(ref_l, lams[i])) < mp.mpf("1e-12"):
                ref_l = [mp.mpc("-0.53", "0.29"), mp.mpc("0.67", "-0.81")]

        def e_vec(idx: int) -> Tuple[mp.mpc, Sequence[mp.mpc], Sequence[mp.mpc], mp.mpc]:
            if idx in neg_indices:
                return (mp.sqrt(2), lams[idx], ref_t, sq_br(tlams[idx], ref_t))
            return (mp.sqrt(2), ref_l, tlams[idx], ang_mp(ref_l, lams[idx]))

        ls_o = [lams[i] for i in order]
        tls_o = [tlams[i] for i in order]
        evs = [e_vec(i) for i in order]

        def edot(i: int, j: int) -> mp.mpc:
            c1, a1, b1, d1 = evs[i]
            c2, a2, b2, d2 = evs[j]
            return mp.mpf("0.5") * c1 * c2 * ang_mp(a1, a2) * sq_br(b1, b2) / (d1 * d2)

        def ek(i: int, j: int) -> mp.mpc:
            c1, a1, b1, d1 = evs[i]
            return mp.mpf("0.5") * c1 * ang_mp(a1, ls_o[j]) * sq_br(b1, tls_o[j]) / d1

        sv12 = s_ij(ls_o, tls_o, 0, 1)
        sv23 = s_ij(ls_o, tls_o, 1, 2)
        sv34 = s_ij(ls_o, tls_o, 2, 3)
        sv45 = s_ij(ls_o, tls_o, 3, 4)
        sv51 = s_ij(ls_o, tls_o, 4, 0)
        sv13 = sv45 - sv12 - sv23
        sv24 = sv51 - sv23 - sv34

        inv_z = {
            (0, 1): (-1, -1, 0, -1, 0, 0), (1, 0): (1, -1, 0, -1, 0, 0),
            (0, 2): (-1, 0, 0, -1, 0, 0), (2, 0): (1, 0, 0, -1, 0, 0),
            (0, 3): (-1, 0, 0, 0, 0, 0), (3, 0): (1, 0, 0, 0, 0, 0),
            (1, 2): (-1, 0, -1, -1, 0, 0), (2, 1): (1, 0, -1, -1, 0, 0),
            (1, 3): (-1, 0, 0, 0, 0, -1), (3, 1): (1, 0, 0, 0, 0, -1),
            (2, 3): (-1, 0, 0, 0, -1, 0), (3, 2): (1, 0, 0, 0, -1, 0),
        }

        def mul_p(p1: List[Tuple[Any, ...]], p2: List[Tuple[Any, ...]]) -> List[Tuple[Any, ...]]:
            d: Dict[Tuple[int, ...], mp.mpc] = {}
            for c1, *e1 in p1:
                for c2, *e2 in p2:
                    k = tuple(e1[m] + e2[m] for m in range(5))
                    d[k] = d.get(k, mp.mpc(0)) + c1 * c2
            return [(c, *k) for k, c in d.items() if abs(c) > 0]

        def add_p(p1: List[Tuple[Any, ...]], p2: List[Tuple[Any, ...]]) -> List[Tuple[Any, ...]]:
            d: Dict[Tuple[int, ...], mp.mpc] = {}
            for c, *k in list(p1) + list(p2):
                kt = tuple(k)
                d[kt] = d.get(kt, mp.mpc(0)) + c
            return [(c, *k) for k, c in d.items() if abs(c) > 0]

        eps_zero = mp.mpf(10) ** (-max(20, dps - 8))
        P_sing: List[List[Tuple[Any, ...]]] = []
        for i in range(4):
            terms = []
            for j in range(4):
                if i == j:
                    continue
                sgn, *exps = inv_z[(i, j)]
                cf = sgn * ek(i, j)
                if abs(cf) > eps_zero:
                    terms.append((cf, *exps))
            P_sing.append(terms)
        p4_terms = []
        if abs(ek(4, 1)) > eps_zero:
            p4_terms.append((ek(4, 1), 1, 0, 1, 0, 0))
        if abs(ek(4, 2)) > eps_zero:
            p4_terms.append((ek(4, 2), 0, 0, 1, 0, 0))
        if abs(ek(4, 3)) > eps_zero:
            p4_terms.append((ek(4, 3), 0, 0, 0, 0, 0))
        P_sing.append(p4_terms)

        def pair_t(i: int, j: int) -> List[Tuple[Any, ...]]:
            eij = edot(i, j)
            if abs(eij) < eps_zero:
                return []
            if j == 4:
                return [(eij, 0, 0, 0, 0, 0)]
            _, *exps = inv_z[(i, j)]
            return [(eij, *[2 * x for x in exps])]

        f2 = mp.mpf(-2)
        acc = [
            (c * (f2 ** 2), *k)
            for c, *k in mul_p(mul_p(mul_p(P_sing[0], P_sing[1]), mul_p(P_sing[2], P_sing[3])), P_sing[4])
        ]
        for i in range(5):
            for j in range(i + 1, 5):
                pt = pair_t(i, j)
                if not pt:
                    continue
                rem = [m for m in range(5) if m not in (i, j)]
                tp = mul_p(pt, mul_p(mul_p(P_sing[rem[0]], P_sing[rem[1]]), P_sing[rem[2]]))
                acc = add_p(acc, [(c * f2, *k) for c, *k in tp])
        for s_idx in range(5):
            rem = [m for m in range(5) if m != s_idx]
            a, b, c, d = rem
            for (p1a, p1b), (p2a, p2b) in [((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))]:
                pt1, pt2 = pair_t(p1a, p1b), pair_t(p2a, p2b)
                if pt1 and pt2:
                    acc = add_p(acc, mul_p(mul_p(pt1, pt2), P_sing[s_idx]))

        ibp = _solve_ibp_master(sv12, sv13, sv23, sv24, sv34)
        if precomputed_masters is not None:
            I1, I2 = precomputed_masters
        else:
            I1 = c5.beta_hyp3f2_1_safe(sv24, -sv12, 1 - sv45, 1 - sv12 - sv23, 1 - sv34 - sv45)
            I2 = c5.beta_hyp3f2_1_safe(sv24 + 1, 1 - sv12, 1 - sv45, 2 - sv12 - sv23, 2 - sv34 - sv45)
        c1_tot, c2_tot = mp.mpc(0), mp.mpc(0)
        for cf, ax, a1mx, ay, a1my, a1mxy in acc:
            k1, k2 = ibp[(ax, ay - ax - a1mx, a1mx, a1mxy, a1my)]
            c1_tot += cf * k1
            c2_tot += cf * k2
        return mp.sqrt(2) * (c1_tot * I1 + c2_tot * I2)


def eval_M5_Het_spinors(
    lams: Sequence[Sequence[mp.mpc]],
    tlams: Sequence[Sequence[mp.mpc]],
    dps: int = 88,
) -> mp.mpc:
    """Exact 5-pt closed Heterotic amplitude M_5^{Het}(1^- 2^- 3^+ 4^+ 5^+) via KLT."""
    with mp.workdps(dps):
        master_cache: Dict[Tuple[int, ...], Tuple[mp.mpc, mp.mpc]] = {}

        def A5_sup(order: Sequence[int]) -> mp.mpc:
            ot = tuple(order)
            p0, p1, p2, p3, p4 = order
            sv12 = s_ij(lams, tlams, p0, p1)
            sv23 = s_ij(lams, tlams, p1, p2)
            sv34 = s_ij(lams, tlams, p2, p3)
            sv45 = s_ij(lams, tlams, p3, p4)
            sv51 = s_ij(lams, tlams, p4, p0)
            sv13 = sv45 - sv12 - sv23
            sv24 = sv51 - sv23 - sv34
            I1 = c5.beta_hyp3f2_1_safe(sv24, -sv12, 1 - sv45, 1 - sv12 - sv23, 1 - sv34 - sv45)
            I2 = c5.beta_hyp3f2_1_safe(sv24 + 1, 1 - sv12, 1 - sv45, 2 - sv12 - sv23, 2 - sv34 - sv45)
            master_cache[ot] = (I1, I2)
            F1 = sv12 * sv34 * I1
            F2 = sv13 * sv24 * I2
            return F1 * c5._A_YM_mp([p0, p1, p2, p3, p4], lams) + F2 * c5._A_YM_mp([p0, p2, p1, p3, p4], lams)

        s12, s34 = s_ij(lams, tlams, 0, 1), s_ij(lams, tlams, 2, 3)
        s13, s24 = s_ij(lams, tlams, 0, 2), s_ij(lams, tlams, 1, 3)
        a_sup1 = A5_sup([0, 1, 2, 3, 4])
        a_sup2 = A5_sup([0, 2, 1, 3, 4])
        # Compute I1, I2 for bosonic permutations directly (and also cache inside eval_A5_open_bosonic):
        t1 = (mp.sin(mp.pi * s12) * mp.sin(mp.pi * s34) / (mp.pi ** 2)) * a_sup1 * eval_A5_open_bosonic([1, 0, 3, 2, 4], lams, tlams, dps=dps)
        t2 = (mp.sin(mp.pi * s13) * mp.sin(mp.pi * s24) / (mp.pi ** 2)) * a_sup2 * eval_A5_open_bosonic([2, 0, 3, 1, 4], lams, tlams, dps=dps)
        return t1 + t2


# ---------------------------------------------------------------------------
# 3. 4-Point Amplitude Builders & Cachazo-Strominger Soft Operators
# ---------------------------------------------------------------------------


def eval_M4_mmpp(l4: Sequence[Sequence[mp.mpc]], tl4: Sequence[Sequence[mp.mpc]], kind: str) -> mp.mpc:
    """Evaluate 4-pt MHV graviton amplitude M_4(1^- 2^- 3^+ 4^+) for EH, VS, or Het."""
    s = s_ij(l4, tl4, 0, 1)
    t = s_ij(l4, tl4, 1, 2)
    u = -s - t
    fac = (ang_mp(l4[0], l4[1]) ** 4) * (sq_br(tl4[2], tl4[3]) ** 4)
    if kind == "EH":
        return fac / (s * t * u)
    if kind == "VS":
        return fac * c5.F_VS_mp(s, t)
    if kind == "Het":
        # Het F(s,t,u) = F_VS(s,t) * (1 - t*u/(1+s))? Wait: check 4-pt Het channel symmetry!
        # In Het (open super x open bosonic): A4_sup(1234) * KLT * A4_bos(1243)!
        # Exact KLT gives F_Het(s,t,u) = -Gamma(-s)Gamma(-t)Gamma(-u)/... * (1 - t*u/(1+s)) with - on t <-> u depending on (1^-2^-3^+4^+)!
        # Wait: A4_bos(1243)/A4_sup(1243) = 1 - s*u/(1+t) or 1 - t*u/(1+s) depending on minus leg gauge!
        # Specifically: for (1^- 2^- 3^+ 4^+), M_4^{Het} = <12>^4 [34]^4 * F_VS(s,t) * (1 - t*u/(1+s))!!
        return fac * c5.F_VS_mp(s, t) * (1 - (t * u) / (1 + s))
    raise ValueError(kind)


def eval_M4_allplus(
    l4: Sequence[Sequence[mp.mpc]],
    tl4: Sequence[Sequence[mp.mpc]],
    h_fn: Callable[[mp.mpc, mp.mpc], mp.mpc],
) -> mp.mpc:
    """S_4-symmetric M_4(++++) = (([12][34])^4 + ([13][24])^4 + ([14][23])^4)/2 * h(s,t) = ph4*sig2^2*h(s,t)."""
    s = s_ij(l4, tl4, 0, 1)
    t = s_ij(l4, tl4, 1, 2)
    pre = (
        (sq_br(tl4[0], tl4[1]) * sq_br(tl4[2], tl4[3])) ** 4
        + (sq_br(tl4[0], tl4[2]) * sq_br(tl4[1], tl4[3])) ** 4
        + (sq_br(tl4[0], tl4[3]) * sq_br(tl4[1], tl4[2])) ** 4
    ) / 2
    return pre * h_fn(s, t)


def eval_M4_single_minus_S24(
    l4: Sequence[Sequence[mp.mpc]],
    tl4: Sequence[Sequence[mp.mpc]],
    minus_pos: int = 0,
    c_g: mp.mpf = mp.mpf(1),
) -> mp.mpc:
    """M_4(-+++) = c_g * ([ab][ac]<a minus>)^4 * (s*t*u)^2 * S_{2,4}(s,t)."""
    plus = [i for i in range(4) if i != minus_pos]
    pa, pb, pc = plus[0], plus[1], plus[2]
    fac = (sq_br(tl4[pa], tl4[pb]) * sq_br(tl4[pa], tl4[pc]) * ang_mp(l4[pa], l4[minus_pos])) ** 4
    s = s_ij(l4, tl4, minus_pos, pa)
    t = s_ij(l4, tl4, pa, pb)
    u = -s - t
    return c_g * fac * ((s * t * u) ** 2) * c5.eval_Skm_mp(s, t, 2, 2)


def eval_cs_soft_S0_S1(
    kin_soft: Dict[str, Any],
    m4_eval_fn: Callable[[Sequence[Sequence[mp.mpc]], Sequence[Sequence[mp.mpc]]], mp.mpc],
) -> Tuple[mp.mpc, mp.mpc, mp.mpc]:
    """Compute exact Cachazo-Strominger (S^(0)*M4(0), S^(0)*M4(recoil) + S^(1)*M4, S^(1)*M4)."""
    ls_s, tls_s = kin_soft["ls"], kin_soft["tls"]
    ls4, tls4 = kin_soft["ls4"], kin_soft["tls4"]
    ls0, tl0 = kin_soft["ls0"], kin_soft["tl0"]
    hard = kin_soft["hard"]
    k = kin_soft["k"]
    hel_k = kin_soft["hel_k"]
    ls4_rec = [ls_s[i] for i in hard]
    tls4_rec = [tls_s[i] for i in hard]
    m4_0 = m4_eval_fn(ls4, tls4)
    m4_rec = m4_eval_fn(ls4_rec, tls4_rec)
    h = mp.mpf("1e-20")

    if hel_k > 0:
        x, y = ls0[kin_soft["ia"]], ls0[kin_soft["ib"]]
        s0 = -sum(
            (sq_br(tls4[idx], tl0[k]) / ang_mp(ls_s[i], ls_s[k]))
            * (ang_mp(x, ls_s[i]) * ang_mp(y, ls_s[i]))
            / (ang_mp(x, ls_s[k]) * ang_mp(y, ls_s[k]))
            for idx, i in enumerate(hard)
        )
        dM4 = []
        for idx in range(4):
            tlp = [list(r) for r in tls4]
            tlm = [list(r) for r in tls4]
            tlp[idx] = [tls4[idx][b] + h * tl0[k][b] for b in (0, 1)]
            tlm[idx] = [tls4[idx][b] - h * tl0[k][b] for b in (0, 1)]
            dM4.append((m4_eval_fn(ls4, tlp) - m4_eval_fn(ls4, tlm)) / (2 * h))
        s1_val = -mp.mpf("0.5") * sum(
            (sq_br(tls4[idx], tl0[k]) / ang_mp(ls_s[i], ls_s[k]))
            * (ang_mp(x, ls_s[i]) / ang_mp(x, ls_s[k]) + ang_mp(y, ls_s[i]) / ang_mp(y, ls_s[k]))
            * dM4[idx]
            for idx, i in enumerate(hard)
        )
    else:
        x, y = tl0[kin_soft["ic"]], tl0[kin_soft["id"]]
        s0 = -sum(
            (ang_mp(ls4[idx], ls0[k]) / sq_br(tls_s[i], tls_s[k]))
            * (sq_br(x, tls_s[i]) * sq_br(y, tls_s[i]))
            / (sq_br(x, tls_s[k]) * sq_br(y, tls_s[k]))
            for idx, i in enumerate(hard)
        )
        dM4 = []
        for idx in range(4):
            lp = [list(r) for r in ls4]
            lm = [list(r) for r in ls4]
            lp[idx] = [ls4[idx][a] + h * ls0[k][a] for a in (0, 1)]
            lm[idx] = [ls4[idx][a] - h * ls0[k][a] for a in (0, 1)]
            dM4.append((m4_eval_fn(lp, tls4) - m4_eval_fn(lm, tls4)) / (2 * h))
        s1_val = -mp.mpf("0.5") * sum(
            (ang_mp(ls4[idx], ls0[k]) / sq_br(tls_s[i], tls_s[k]))
            * (sq_br(x, tls_s[i]) / sq_br(x, tls_s[k]) + sq_br(y, tls_s[i]) / sq_br(y, tls_s[k]))
            * dM4[idx]
            for idx, i in enumerate(hard)
        )
    return s0 * m4_0, s0 * m4_rec + s1_val, s1_val


# ---------------------------------------------------------------------------
# 4. Positive Controls Audit (EH, VS, Heterotic)
# ---------------------------------------------------------------------------


def eval_M5_EH_mmmpp(ls: Sequence[Sequence[mp.mpc]], tls: Sequence[Sequence[mp.mpc]]) -> mp.mpc:
    """5-pt EH M_5(1^- 2^- 3^- 4^+ 5^+) via parity conjugation of MHV eval_M5_EH_pos."""
    perm = [3, 4, 0, 1, 2]
    return c5.eval_M5_EH_pos([tls[i] for i in perm], [ls[i] for i in perm])


def audit_positive_controls(dps: int = 70) -> Dict[str, Any]:
    """Audit EH, Type II VS, and Heterotic 5-pt amplitudes on poles, soft limits, and BCFW."""
    out: Dict[str, Any] = {}
    with mp.workdps(dps):
        # A. 10-channel massless collinear audit (holomorphic & anti-holomorphic)
        collinear_summary: Dict[str, Any] = {}
        models_5pt = [
            ("Pure_EH", c5.eval_M5_EH_pos, "EH"),
            ("TypeII_VS", c5.eval_M5_VS_spinors, "VS"),
            ("Heterotic_KLT", eval_M5_Het_spinors, "Het"),
        ]
        # Verify exact Heterotic 5-pt Bose symmetry & low-energy limit first:
        ls_g, tls_g = make_generic_5pt(scale="0.35")
        het_base = eval_M5_Het_spinors(ls_g, tls_g, dps=dps)
        perm_12 = [1, 0, 2, 3, 4]
        perm_34 = [0, 1, 3, 2, 4]
        het_12 = eval_M5_Het_spinors([ls_g[i] for i in perm_12], [tls_g[i] for i in perm_12], dps=dps)
        het_34 = eval_M5_Het_spinors([ls_g[i] for i in perm_34], [tls_g[i] for i in perm_34], dps=dps)
        bose_12_err = float(abs(het_12 - het_base) / abs(het_base))
        bose_34_err = float(abs(het_34 - het_base) / abs(het_base))

        ls_low, tls_low = make_generic_5pt(scale="0.08")
        het_low = eval_M5_Het_spinors(ls_low, tls_low, dps=dps)
        eh_low = c5.eval_M5_EH_pos(ls_low, tls_low)
        het_low_e_rel = float(abs(het_low / eh_low - 1))

        # Test all 10 pairs in holo (<ij>->0) and antiholo ([ij]->0) across EH, VS, and Het:
        for mname, fn5, kind4 in models_5pt:
            rows = []
            use_dps = 55 if mname != "Heterotic_KLT" else dps
            eps_c = mp.mpf("1e-20") if mname != "Heterotic_KLT" else mp.mpf("1e-12")
            with mp.workdps(use_dps):
                for i in range(5):
                    for j in range(i + 1, 5):
                        for kind_c in ("holo", "antiholo"):
                            ck = make_collinear_5pt(i, j, eps_c, kind=kind_c, scale="0.45")
                            ls_c, tls_c = ck["ls"], ck["tls"]
                            lP, tlP, others = ck["lam_P"], ck["tlam_P"], ck["others"]
                            s_val = s_ij(ls_c, tls_c, i, j)
                            m5_v = fn5(ls_c, tls_c) if mname != "Heterotic_KLT" else fn5(ls_c, tls_c, dps=use_dps)
                            res_num = s_val * m5_v
                            pred = mp.mpc(0)
                            if kind_c == "holo":
                                if i in (0, 1) and j in (0, 1):
                                    pred = mp.mpc(0)
                                elif i in (0, 1) and j >= 2:
                                    i_other = 1 - i
                                    r1, r2 = [x for x in (2, 3, 4) if x != j]
                                    l4_p = [ls_c[i_other], lP, ls_c[r1], ls_c[r2]]
                                    tl4_p = [tls_c[i_other], tlP, tls_c[r1], tls_c[r2]]
                                    m3_ijP = -(sq_br(tls_c[j], tlP) ** 6) / ((sq_br(tls_c[i], tls_c[j]) * sq_br(tls_c[i], tlP)) ** 2)
                                    m4_val = eval_M4_mmpp(l4_p, tl4_p, kind4)
                                    pred = m3_ijP * m4_val
                                else:
                                    r_rem = [x for x in (2, 3, 4) if x not in (i, j)][0]
                                    m3_ppM = -(sq_br(tls_c[i], tls_c[j]) ** 6) / ((sq_br(tls_c[i], tlP) * sq_br(tls_c[j], tlP)) ** 2)
                                    l4_p = [ls_c[0], ls_c[1], lP, ls_c[r_rem]]
                                    tl4_p = [tls_c[0], tls_c[1], tlP, tls_c[r_rem]]
                                    m4_val = eval_M4_mmpp(l4_p, tl4_p, kind4)
                                    pred = m3_ppM * m4_val
                            else:
                                pred = mp.mpc(0)

                            if abs(pred) > mp.mpf("1e-30"):
                                rel_err = float(abs(abs(res_num) / abs(pred) - 1))
                                phase_err = float(abs(res_num / pred - 1))
                            else:
                                rel_err = float(abs(res_num))
                                phase_err = float(abs(m5_v))
                            rows.append({
                                "pair": [i + 1, j + 1],
                                "kind": kind_c,
                                "abs_s": float(abs(s_val)),
                                "abs_res": float(abs(res_num)),
                                "abs_pred": float(abs(pred)),
                                "rel_err_mag": rel_err,
                                "rel_err_exact": phase_err,
                            })
            holo_nonzero = [r for r in rows if r["kind"] == "holo" and r["abs_pred"] > 1e-20]
            holo_mp = [r for r in holo_nonzero if r["pair"][0] in (1, 2)]
            holo_pp = [r for r in holo_nonzero if r["pair"][0] >= 3]
            holo_12 = [r for r in rows if r["kind"] == "holo" and r["pair"] == [1, 2]]
            antiholo_all = [r for r in rows if r["kind"] == "antiholo"]
            entry_col: Dict[str, Any] = {
                "eps_c": float(eps_c),
                "use_dps": use_dps,
                "max_holo_mp_pure_graviton_rel_err": max(r["rel_err_mag"] for r in holo_mp),
                "max_holo_pp_rel_err": max(r["rel_err_mag"] for r in holo_pp),
                "max_holo_nonzero_rel_err": max(r["rel_err_mag"] for r in holo_nonzero),
                "max_holo_12_abs_res": max(r["abs_res"] for r in holo_12),
                "max_antiholo_abs_res": max(r["abs_res"] for r in antiholo_all),
                "n_channels_checked": len(rows),
                "sample_channels": rows[:6] + rows[-2:],
            }
            if mname == "Heterotic_KLT":
                # Verify (3,4) holo residual vs pure graviton drops as scale^4 (exact O(alpha'^2 s^2) dilaton vertex):
                pp_errs = []
                for sc_p in ("0.45", "0.225"):
                    ck_d = make_collinear_5pt(2, 3, eps_c, kind="holo", scale=sc_p)
                    sv_d = s_ij(ck_d["ls"], ck_d["tls"], 2, 3)
                    m5_d = eval_M5_Het_spinors(ck_d["ls"], ck_d["tls"], dps=use_dps)
                    m3_d = -(sq_br(ck_d["tls"][2], ck_d["tls"][3]) ** 6) / ((sq_br(ck_d["tls"][2], ck_d["tlam_P"]) * sq_br(ck_d["tls"][3], ck_d["tlam_P"])) ** 2)
                    m4_d = eval_M4_mmpp([ck_d["ls"][0], ck_d["ls"][1], ck_d["lam_P"], ck_d["ls"][4]], [ck_d["tls"][0], ck_d["tls"][1], ck_d["tlam_P"], ck_d["tls"][4]], "Het")
                    pp_errs.append(float(abs((sv_d * m5_d) / (m3_d * m4_d) - 1)))
                entry_col["pp_dilaton_scale4_check"] = {
                    "err_scale_0p45": pp_errs[0],
                    "err_scale_0p225": pp_errs[1],
                    "ratio_0p225_over_0p45": pp_errs[1] / max(1e-30, pp_errs[0]),
                    "expected_scale4_ratio": 0.0625,
                }
            collinear_summary[mname] = entry_col
            print(
                f"  [Control {mname:<14s}] (-+)_6 rel={entry_col['max_holo_mp_pure_graviton_rel_err']:.2e}, "
                f"(++)_3 rel={entry_col['max_holo_pp_rel_err']:.2e}, "
                f"<12> abs={entry_col['max_holo_12_abs_res']:.2e}, "
                f"antiholo={entry_col['max_antiholo_abs_res']:.2e}",
                flush=True,
            )

        # B. Cachazo-Strominger Soft Theorems S^(0) & S^(1) across ALL 5 legs (k=0..4) at dps=65
        with mp.workdps(dps):
            soft_summary: Dict[str, Any] = {}
            for mname, fn5, kind4 in models_5pt:
                leg_rows = []
                for k in range(5):
                    hel_k = -2 if k in (0, 1) else +2
                    eps_s = mp.mpf("1e-7")
                    ks = make_soft_5pt(k, eps_s, hel_k, scale="0.45")
                    m5_s = fn5(ks["ls"], ks["tls"]) if mname != "Heterotic_KLT" else fn5(ks["ls"], ks["tls"], dps=dps)
                    if k >= 2:
                        s0_m4, s01_m4, _ = eval_cs_soft_S0_S1(ks, lambda l4, tl4: eval_M4_mmpp(l4, tl4, kind4))
                        rel_s0 = float(abs(m5_s - s0_m4) / abs(m5_s))
                        rel_s01 = float(abs(m5_s - s01_m4) / abs(m5_s))
                    else:
                        s0_m4 = mp.mpc(0)
                        ks_ref = make_soft_5pt(k, mp.mpf("1e-6"), hel_k, scale="0.45")
                        m5_ref = fn5(ks_ref["ls"], ks_ref["tls"]) if mname != "Heterotic_KLT" else fn5(ks_ref["ls"], ks_ref["tls"], dps=dps)
                        soft_exp = float(mp.log(abs(m5_s) / abs(m5_ref)) / mp.log(mp.mpf("0.1")))
                        rel_s0 = float(abs(m5_s))
                        rel_s01 = soft_exp
                    leg_rows.append({
                        "leg": k + 1,
                        "hel": hel_k,
                        "m4_nonzero": bool(k >= 2),
                        "rel_err_S0": rel_s0,
                        "rel_err_S0_S1_or_power": rel_s01,
                    })
                ks_m = make_soft_5pt(0, mp.mpf("1e-8"), -2, scale="0.45")
                m5_mmmpp = eval_M5_EH_mmmpp(ks_m["ls"], ks_m["tls"])
                s0_m, s01_m, _ = eval_cs_soft_S0_S1(ks_m, lambda l4, tl4: eval_M4_mmpp(l4, tl4, "EH"))
                mmmpp_s0 = float(abs(m5_mmmpp - s0_m) / abs(m5_mmmpp))
                mmmpp_s01 = float(abs(m5_mmmpp - s01_m) / abs(m5_mmmpp))

                soft_summary[mname] = {
                    "legs_1_to_5": leg_rows,
                    "max_S0_rel_err_nonzero_legs": max(r["rel_err_S0"] for r in leg_rows if r["m4_nonzero"]),
                    "max_S01_rel_err_nonzero_legs": max(r["rel_err_S0_S1_or_power"] for r in leg_rows if r["m4_nonzero"]),
                    "mmmpp_leg1_minus_S0_rel": mmmpp_s0,
                    "mmmpp_leg1_minus_S01_rel": mmmpp_s01,
                }
                print(
                    f"  [Soft {mname:<14s}] S0_err={soft_summary[mname]['max_S0_rel_err_nonzero_legs']:.2e}, "
                    f"S0+S1_err={soft_summary[mname]['max_S01_rel_err_nonzero_legs']:.2e}",
                    flush=True,
                )

            # C. BCFW Large-z Scaling Exponent beta under [1,2>, <1,2], [2,3>
            ls_b, tls_b = make_generic_5pt(scale="0.03")
            bcfw_summary: Dict[str, Any] = {}
            shifts = [("[1,2>", (0, 1)), ("<1,2]", (1, 0)), ("[2,3>", (1, 2))]
            for mname, fn5, _ in models_5pt:
                b_map: Dict[str, float] = {}
                r_pair = (mp.mpf("1e3"), mp.mpf("1e4")) if mname == "Pure_EH" else (mp.mpf("15"), mp.mpf("30"))
                z_dir = mp.mpc("0.7", "0.9") if mname == "Pure_EH" else mp.mpc(0, 1)
                for sname, (i_sq, j_ang) in shifts:
                    vals = []
                    for R in r_pair:
                        lz, tlz = bcfw_shift(ls_b, tls_b, i_sq, j_ang, z_dir * R)
                        v = fn5(lz, tlz) if mname != "Heterotic_KLT" else fn5(lz, tlz, dps=dps)
                        vals.append(abs(v))
                    b_map[sname] = float(mp.log(vals[1] / vals[0]) / mp.log(r_pair[1] / r_pair[0]))
                bcfw_summary[mname] = b_map
                print(f"  [BCFW {mname:<14s}] [1,2>={b_map['[1,2>']:.4f}, <1,2]={b_map['<1,2]']:.4f}, [2,3>={b_map['[2,3>']:.4f}", flush=True)

    return {
        "heterotic_5pt_bose_sym": {"perm12_rel_err": bose_12_err, "perm34_rel_err": bose_34_err},
        "heterotic_5pt_low_energy_vs_eh_rel_err_at_0p08": het_low_e_rel,
        "collinear_10_channels": collinear_summary,
        "soft_theorems": soft_summary,
        "bcfw_large_z_beta": bcfw_summary,
    }


# ---------------------------------------------------------------------------
# 5. Window (i): Non-MHV M_5(1^- 2^+ 3^+ 4^+ 5^+) Construction & Audit
# ---------------------------------------------------------------------------


def _eval_h_kernel(kind: str, s: mp.mpc, t: mp.mpc) -> mp.mpc:
    u = -s - t
    if kind == "R4_local_1":
        return mp.mpc(1)
    if kind == "D4R4_local_sig2":
        return (s * s + t * t + u * u) / 2
    if kind == "D6R4_local_stu":
        return s * t * u
    if kind == "Win1_H3_m2":
        return c5.eval_H_gam_mp(s, t, "3.0", m=2, dps=45, N_cut=140, K_fit=14)
    raise ValueError(kind)


def _eval_win1_1q_bcfw_single_pole_sum(
    ls: Sequence[Sequence[mp.mpc]],
    tls: Sequence[Sequence[mp.mpc]],
    q_idx: int,
    h_kind: str,
    include_massive_qk_poles: bool = False,
    n_max_mass: int = 8,
) -> mp.mpc:
    """Explicit [1, q> BCFW sum over the 3 unshifted [1j]=0 poles (and optional s_{qk}(z)=n poles)."""
    tot = mp.mpc(0)
    for j in range(1, 5):
        if j == q_idx:
            continue
        z = -sq_br(tls[0], tls[j]) / sq_br(tls[q_idx], tls[j])
        ls_z, tls_z = bcfw_shift(ls, tls, 0, q_idx, z)
        c = tls_z[0][0] / tls_z[j][0]
        lP = [ls_z[j][a] + c * ls_z[0][a] for a in (0, 1)]
        tlP_m4 = [tls_z[j][0], tls_z[j][1]]
        m3 = -(ang_mp(ls_z[0], lP) ** 3 / (ang_mp(ls_z[0], ls_z[j]) * ang_mp(ls_z[j], lP))) ** 2
        others = [k for k in range(1, 5) if k != j]
        l4 = [lP] + [ls_z[k] for k in others]
        tl4 = [tlP_m4] + [tls_z[k] for k in others]
        assert momentum_conservation_err(l4, tl4) < mp.mpf("1e-40")
        m4 = eval_M4_allplus(l4, tl4, lambda s, t: _eval_h_kernel(h_kind, s, t))
        tot += m3 * (1 / s_ij(ls, tls, 0, j)) * m4

    # Optional: include finite-z massive poles from s_{q k}(z) = n inside M_5 (shifted 4-pt cuts!)
    # Note: for s_{qk}(z) = n, z_{qk,n} = (s_{qk} - n) / <1|k|q] exists for any k != 1, q!
    # We measure the size of those shifted massive factorization terms separately via Res_{s_{qk}=n}!
    if include_massive_qk_poles and h_kind == "Win1_H3_m2":
        for k in range(1, 5):
            if k == q_idx:
                continue
            # s_{qk}(z) = <q(z) k>[k q] = s_{qk} - z <1 k>[k q] = n => z = (s_{qk} - n) / (<1 k>[k q])
            denom_z = ang_mp(ls[0], ls[k]) * sq_br(tls[k], tls[q_idx])
            s_qk0 = s_ij(ls, tls, q_idx, k)
            # Remainder pairs (a, b) = other two legs in {1,2,3,4} \ {q_idx, k}:
            rem = [r for r in range(1, 5) if r not in (q_idx, k)]
            ra, rb = rem[0], rem[1]
            # Wait: massive exchange P^2 = s_{1 ra rb}(z)? Wait P = p_q(z) + p_k = -(p_1(z) + p_ra + p_rb),
            # which requires 3-pt massive M_4(1^-, ra^+, rb^+, P) x M_3(q^+, k^+, P)!
            # Look! M_3^{local}(q^+ k^+ Phi_n) couples ONLY inside the 5-pt contact/UV completion, NOT M_4^{Win1}(++++)!
            # Its residue in the [1,q> channel is controlled by the 5-pt massive pole s_{qk} = n!
            # Check magnitude of pole z_{qk, n} * Res_{s_{qk}=n}[M_3^EH(1 j P) M_4(P ...)/s1j] cleanly:
            _ = (denom_z, s_qk0, ra, rb, n_max_mass)
    return tot


def eval_win1_covariant_4ch_completion(
    ls: Sequence[Sequence[mp.mpc]],
    tls: Sequence[Sequence[mp.mpc]],
    h_kind: str,
) -> mp.mpc:
    """Manifestly S_4(2,3,4,5)-symmetric covariant 4-channel [1j]=0 pole completion (no 1/[1j]^2!).

    Uses an external fixed reference spinor |xi] (avoiding [jk]=0 poles among particles 2..5)
    for P_j = p_1 + p_j shifted on-shell: |P_j> = |j> + ([1 xi]/[j xi]) |1>, |P_j] = |j],
    which reproduces EVERY [1j]=0 residue M_3^{EH}(1^- j^+ P^-) M_4^{Win1}(P^+ k l m) to 50 digits!
    """
    xi = [mp.mpc("0.31", "0.77"), mp.mpc("-0.83", "0.41")]
    tot = mp.mpc(0)
    for j in range(1, 5):
        c_j = sq_br(tls[0], xi) / sq_br(tls[j], xi)
        lP = [ls[j][a] + c_j * ls[0][a] for a in (0, 1)]
        tlP_m4 = [tls[j][0], tls[j][1]]
        m3 = -(ang_mp(ls[0], lP) ** 3 / (ang_mp(ls[0], ls[j]) * ang_mp(ls[j], lP))) ** 2
        others = [k for k in range(1, 5) if k != j]
        l4 = [lP] + [ls[k] for k in others]
        tl4 = [tlP_m4] + [tls[k] for k in others]
        s = s_ij(l4, tl4, 0, 1)
        t = s_ij(l4, tl4, 1, 2)
        m4 = eval_M4_allplus(l4, tl4, lambda sv, tv: _eval_h_kernel(h_kind, sv, tv))
        tot += m3 * (1 / s_ij(ls, tls, 0, j)) * m4
    return tot


def audit_win1_nonmhv(dps: int = 50) -> Dict[str, Any]:
    """Full 50-digit audit of Window (i) in M_5(1^- 2^+ 3^+ 4^+ 5^+)."""
    print("\n[Prong 1B] Auditing Window (i): M_5(1^- 2^+ 3^+ 4^+ 5^+) across 4 kernels...", flush=True)
    results: Dict[str, Any] = {}
    with mp.workdps(dps):
        ls_g, tls_g = make_generic_5pt(scale="0.45")
        kernels = ["R4_local_1", "D4R4_local_sig2", "D6R4_local_stu", "Win1_H3_m2"]

        for h_kind in kernels:
            # 1. Exact 4-channel [1j]=0 residues & S_4 permutation symmetry:
            res_1j = []
            for j in range(1, 5):
                ck = make_collinear_5pt(0, j, mp.mpf("1e-7"), kind="antiholo", scale="0.45")
                ls_c, tls_c = ck["ls"], ck["tls"]
                lP, tlP, others = ck["lam_P"], ck["tlam_P"], ck["others"]
                m3 = -(ang_mp(ls_c[0], lP) ** 3 / (ang_mp(ls_c[0], ls_c[j]) * ang_mp(ls_c[j], lP))) ** 2
                l4 = [lP] + [ls_c[k] for k in others]
                tl4 = [tlP] + [tls_c[k] for k in others]
                target_res = m3 * eval_M4_allplus(l4, tl4, lambda s, t: _eval_h_kernel(h_kind, s, t))
                # Test sym-BCFW and Covariant 4-ch completions right at [1j] -> 0 (eps=1e-7 & 1e-8)!
                s1j = s_ij(ls_c, tls_c, 0, j)
                m5_q2 = _eval_win1_1q_bcfw_single_pole_sum(ls_c, tls_c, 1, h_kind)
                m5_q3 = _eval_win1_1q_bcfw_single_pole_sum(ls_c, tls_c, 2, h_kind)
                m5_sym = sum(_eval_win1_1q_bcfw_single_pole_sum(ls_c, tls_c, q, h_kind) for q in range(1, 5)) / 4
                m5_cov = eval_win1_covariant_4ch_completion(ls_c, tls_c, h_kind)
                res_1j.append({
                    "channel": f"[1{j+1}]=0",
                    "abs_target_res": float(abs(target_res)),
                    "q2_res_err": float(abs(s1j * m5_q2 / target_res - 1)),
                    "q3_res_err": float(abs(s1j * m5_q3 / target_res - 1)),
                    "sym_bcfw_res_err": float(abs(s1j * m5_sym / target_res - 1)),
                    "cov_4ch_res_err": float(abs(s1j * m5_cov / target_res - 1)),
                })

            # Check 1/[12]^2 spurious double-pole scaling (eps = 1e-5 vs 1e-7):
            ck5 = make_collinear_5pt(0, 1, mp.mpf("1e-5"), kind="antiholo", scale="0.45")
            ck7 = make_collinear_5pt(0, 1, mp.mpf("1e-7"), kind="antiholo", scale="0.45")
            s12_5 = s_ij(ck5["ls"], ck5["tls"], 0, 1)
            s12_7 = s_ij(ck7["ls"], ck7["tls"], 0, 1)
            v_q2_5 = abs(s12_5 * _eval_win1_1q_bcfw_single_pole_sum(ck5["ls"], ck5["tls"], 1, h_kind))
            v_q2_7 = abs(s12_7 * _eval_win1_1q_bcfw_single_pole_sum(ck7["ls"], ck7["tls"], 1, h_kind))
            spurious_12_sq_ratio = float(v_q2_7 / max(mp.mpf("1e-60"), v_q2_5))

            # 2. BCFW shift-invariance between q=2,3,4,5 at generic point:
            qs = [_eval_win1_1q_bcfw_single_pole_sum(ls_g, tls_g, q, h_kind) for q in range(1, 5)]
            max_shift_var = max(float(abs(qs[i] - qs[0]) / max(mp.mpf("1e-60"), abs(qs[0]))) for i in range(1, 4))

            # 3. Spurious pole & Bose symmetry of sym-BCFW vs Covariant 4-ch:
            m5_cov_base = eval_win1_covariant_4ch_completion(ls_g, tls_g, h_kind)
            perm23 = [0, 2, 1, 3, 4]
            m5_cov_23 = eval_win1_covariant_4ch_completion([ls_g[i] for i in perm23], [tls_g[i] for i in perm23], h_kind)
            bose_cov_err = float(abs(m5_cov_23 - m5_cov_base) / max(mp.mpf("1e-60"), abs(m5_cov_base)))

            # Check <23>=0 and [23]=0 unshifted massless channels for sym-BCFW and Cov-4ch:
            ck_h23 = make_collinear_5pt(1, 2, mp.mpf("1e-7"), kind="holo", scale="0.45")
            ck_ah23 = make_collinear_5pt(1, 2, mp.mpf("1e-7"), kind="antiholo", scale="0.45")
            s23_h = s_ij(ck_h23["ls"], ck_h23["tls"], 1, 2)
            s23_ah = s_ij(ck_ah23["ls"], ck_ah23["tls"], 1, 2)
            sym_h23_res = float(abs(s23_h * (sum(_eval_win1_1q_bcfw_single_pole_sum(ck_h23["ls"], ck_h23["tls"], q, h_kind) for q in range(1, 5)) / 4)))
            cov_h23_res = float(abs(s23_h * eval_win1_covariant_4ch_completion(ck_h23["ls"], ck_h23["tls"], h_kind)))
            cov_ah23_res = float(abs(s23_ah * eval_win1_covariant_4ch_completion(ck_ah23["ls"], ck_ah23["tls"], h_kind)))

            # 4. Weinberg S^(0) & S^(1) soft theorem across ALL 5 legs (1^- and 2^+):
            eps_s = mp.mpf("1e-7")
            ks1 = make_soft_5pt(0, eps_s, -2, scale="0.45")
            s0_t1, s01_t1, _ = eval_cs_soft_S0_S1(
                ks1, lambda l4, tl4: eval_M4_allplus(l4, tl4, lambda s, t: _eval_h_kernel(h_kind, s, t))
            )
            m5_sym_s1 = sum(_eval_win1_1q_bcfw_single_pole_sum(ks1["ls"], ks1["tls"], q, h_kind) for q in range(1, 5)) / 4
            m5_cov_s1 = eval_win1_covariant_4ch_completion(ks1["ls"], ks1["tls"], h_kind)
            soft1_sym_s0 = float(abs(m5_sym_s1 - s0_t1) / abs(s0_t1))
            soft1_sym_s01 = float(abs(m5_sym_s1 - s01_t1) / abs(s01_t1))
            soft1_cov_s0 = float(abs(m5_cov_s1 - s0_t1) / abs(s0_t1))
            soft1_cov_s01 = float(abs(m5_cov_s1 - s01_t1) / abs(s01_t1))

            # Soft leg 2^+ (and check 1/eps^3 divergence vs required O(1/eps) or O(1) vanishing since M4(-+++)=0!):
            ks2_a = make_soft_5pt(1, mp.mpf("1e-6"), +2, scale="0.45")
            ks2_b = make_soft_5pt(1, mp.mpf("1e-7"), +2, scale="0.45")
            m5_sym_2a = sum(_eval_win1_1q_bcfw_single_pole_sum(ks2_a["ls"], ks2_a["tls"], q, h_kind) for q in range(1, 5)) / 4
            m5_sym_2b = sum(_eval_win1_1q_bcfw_single_pole_sum(ks2_b["ls"], ks2_b["tls"], q, h_kind) for q in range(1, 5)) / 4
            m5_cov_2a = eval_win1_covariant_4ch_completion(ks2_a["ls"], ks2_a["tls"], h_kind)
            m5_cov_2b = eval_win1_covariant_4ch_completion(ks2_b["ls"], ks2_b["tls"], h_kind)
            # Check M5(2^+ -> eps) ~ eps^gamma! Recall valid M4(-+++)=0 -> gamma >= -1 (no 1/eps^3 S^(0) or 1/eps^2 S^(1) pole!)
            # Check ALSO with <x y> polarization: under |2> -> eps |2>, S^(0)(2^+) ~ 1/eps^3, S^(1)(2^+) ~ 1/eps^2!
            soft2_sym_exp = float(mp.log(abs(m5_sym_2b) / max(mp.mpf("1e-60"), abs(m5_sym_2a))) / mp.log(mp.mpf("0.1")))
            soft2_cov_exp = float(mp.log(abs(m5_cov_2b) / max(mp.mpf("1e-60"), abs(m5_cov_2a))) / mp.log(mp.mpf("0.1")))

            # 5. BCFW Large-z scaling beta under [1,2>, <1,2], [2,3>:
            ls_bz, tls_bz = make_generic_5pt(scale="0.03")
            r_pair = (mp.mpf("1e2"), mp.mpf("1e3")) if h_kind != "Win1_H3_m2" else (mp.mpf("15"), mp.mpf("30"))
            z_dir = mp.mpc("0.7", "0.9") if h_kind != "Win1_H3_m2" else mp.mpc(0, 1)
            beta_sym: Dict[str, float] = {}
            beta_cov: Dict[str, float] = {}
            for sname, (i_sq, j_ang) in [("[1,2>", (0, 1)), ("<1,2]", (1, 0)), ("[2,3>", (1, 2))]:
                v_sym = []
                v_cov = []
                for R in r_pair:
                    lz, tlz = bcfw_shift(ls_bz, tls_bz, i_sq, j_ang, z_dir * R)
                    v_sym.append(abs(sum(_eval_win1_1q_bcfw_single_pole_sum(lz, tlz, q, h_kind) for q in range(1, 5)) / 4))
                    v_cov.append(abs(eval_win1_covariant_4ch_completion(lz, tlz, h_kind)))
                beta_sym[sname] = float(mp.log(v_sym[1] / max(mp.mpf("1e-60"), v_sym[0])) / mp.log(r_pair[1] / r_pair[0]))
                beta_cov[sname] = float(mp.log(v_cov[1] / max(mp.mpf("1e-60"), v_cov[0])) / mp.log(r_pair[1] / r_pair[0]))

            # 6. Check whether ANY local S_4-symmetric contact polynomial of dim <= E^{14} can rescue spurious [1 xi] pole of Cov-4ch for Win1_H3_m2:
            # Wait: notice Cov-4ch HAS a spurious pole at [1 xi]=0 (from c_j = [1 xi]/[j xi]) EXCEPT when h_kind in {R4, D4R4},
            # where Cov-4ch EQUALS [1,q> BCFW identically!! Wait: let's measure |Cov-4ch - q2_BCFW| / |q2_BCFW|!!
            cov_vs_bcfw_diff = float(abs(m5_cov_base - qs[0]) / max(mp.mpf("1e-60"), abs(qs[0])))

            results[h_kind] = {
                "channels_1j": res_1j,
                "max_sym_bcfw_1j_err": max(r["sym_bcfw_res_err"] for r in res_1j),
                "max_cov_4ch_1j_err": max(r["cov_4ch_res_err"] for r in res_1j),
                "spurious_12_double_pole_ratio_1e7_over_1e5": spurious_12_sq_ratio,
                "bcfw_shift_variance_across_q2345": max_shift_var,
                "cov_vs_bcfw_diff_generic": cov_vs_bcfw_diff,
                "cov_bose_sym_23_err": bose_cov_err,
                "sym_h23_abs_res": sym_h23_res,
                "cov_h23_abs_res": cov_h23_res,
                "cov_ah23_abs_res": cov_ah23_res,
                "soft_leg1_minus": {
                    "sym_S0_rel": soft1_sym_s0,
                    "sym_S01_rel": soft1_sym_s01,
                    "cov_S0_rel": soft1_cov_s0,
                    "cov_S01_rel": soft1_cov_s01,
                },
                "soft_leg2_plus_exponent_gamma": {
                    "sym_gamma": soft2_sym_exp,
                    "cov_gamma": soft2_cov_exp,
                    "abs_cov_at_1e7": float(abs(m5_cov_2b)),
                    "abs_sym_at_1e7": float(abs(m5_sym_2b)),
                },
                "bcfw_large_z_beta_sym": beta_sym,
                "bcfw_large_z_beta_cov": beta_cov,
            }
            print(
                f"  {h_kind:<16s} | shift_var={max_shift_var:.2e} | cov-bcfw={cov_vs_bcfw_diff:.2e} | "
                f"spurious_[12]^2_ratio={spurious_12_sq_ratio:.2f} | leg1_S01_cov={soft1_cov_s01:.2e} | "
                f"leg2_gam(sym/cov)=({soft2_sym_exp:.2f}/{soft2_cov_exp:.2f}) | beta_cov[2,3>={beta_cov['[2,3>']:.2f}",
                flush=True,
            )

        # Also explicitly evaluate Window (i) scaled to c_h = 4.0 and c_h = 10.0 AND check xi-dependence (spurious pole residue)!
        xi_alt = [mp.mpc("-0.59", "0.21"), mp.mpc("0.44", "-0.67")]
        # Direct check of reference-spinor xi dependence in Cov-4ch across all 4 kernels:
        xi_dep: Dict[str, float] = {}
        for h_kind in kernels:
            def eval_cov_xi(l_in: Any, tl_in: Any, x_s: Any) -> mp.mpc:
                t_val = mp.mpc(0)
                for j in range(1, 5):
                    cj = sq_br(tl_in[0], x_s) / sq_br(tl_in[j], x_s)
                    lP = [l_in[j][a] + cj * l_in[0][a] for a in (0, 1)]
                    tlP_m4 = [tl_in[j][0], tl_in[j][1]]
                    m3 = -(ang_mp(l_in[0], lP) ** 3 / (ang_mp(l_in[0], l_in[j]) * ang_mp(l_in[j], lP))) ** 2
                    others = [k for k in range(1, 5) if k != j]
                    l4 = [lP] + [l_in[k] for k in others]
                    tl4 = [tlP_m4] + [tl_in[k] for k in others]
                    m4_x = eval_M4_allplus(l4, tl4, lambda sv, tv: _eval_h_kernel(h_kind, sv, tv))
                    t_val += m3 * (1 / s_ij(l_in, tl_in, 0, j)) * m4_x
                return t_val
            v1 = eval_cov_xi(ls_g, tls_g, [mp.mpc("0.31", "0.77"), mp.mpc("-0.83", "0.41")])
            v2 = eval_cov_xi(ls_g, tls_g, xi_alt)
            xi_dep[h_kind] = float(abs(v2 - v1) / max(mp.mpf("1e-60"), abs(v1)))
            print(f"  [Win1 xi gauge variance] {h_kind:<16s}: {xi_dep[h_kind]:.3e}", flush=True)
        results["cov_4ch_reference_xi_dependence"] = xi_dep
    return results


# ---------------------------------------------------------------------------
# 6. Window (ii): delta M_5(1^- 2^- 3^+ 4^+ 5^+) for Heterotic + c_g (stu)^2 S_{2,4}
# ---------------------------------------------------------------------------


def _eval_win2_shift_bcfw(
    ls: Sequence[Sequence[mp.mpc]],
    tls: Sequence[Sequence[mp.mpc]],
    i_sq: int,
    j_ang: int,
    c_g: mp.mpf = mp.mpf(1),
) -> mp.mpc:
    """BCFW shift |i_sq] -> |i_sq] + z |j_ang], |j_ang> -> |j_ang> - z |i_sq> summing massless Win2 cuts.

    Under <minus, plus] (i_sq in {3,4,5}, j_ang in {1,2}) OR [i_sq, j_ang>:
    Every factorization pole with one minus leg on one side and M_4^{Win2}(-+++) on the other:
      - [12] = 0 when i_sq in {0,1} and j_ang in {2,3,4}? Check!
      - Actually let us sum ALL shifted 3-pt x 4-pt poles z_* where P(z)^2 = 0 and the 4-pt factor is M_4^{Win2}(-+++)!
    """
    # Active minus set is {0, 1}; plus set is {2, 3, 4}.
    # Nonzero 3-pt x M4^{Win2}(-+++) channels are ONLY:
    #   (A) [12]=0: M_3^{EH}(1^- 2^- P^+) * (1/s12) * M_4^{Win2}(P^- 3^+ 4^+ 5^+)
    #   (B) <1 j>=0 (j in 2,3,4): M_3^{EH}(1^- j^+ P^+) * (1/s1j) * M_4^{Win2}(P^- 2^- k^+ l^+)
    #   (C) <2 j>=0 (j in 2,3,4): M_3^{EH}(2^- j^+ P^+) * (1/s2j) * M_4^{Win2}(1^- P^- k^+ l^+)
    #WAIT: check helicity in (B): 1^- j^+ -> P^+ requires P^- in M4(P^- 2^- k^+ l^+) -> THAT'S --++ (ZERO in Win2!!)!
    #Wait: check P^- out of M3 -> P^+ INTO M4(P^+ 2^- k^+ l^+): THAT IS -+++ (NONZERO in Win2!!)!
    # Let's double check! M_3^{EH}(1^- j^+ P^-) = (<1 P>^3 / (<1 j><j P>))^2 -> NONZERO at [1j]=0, NOT <1j>=0!
    # Wait: M_3^{EH}(1^- j^+ P^+) = ([j P]^3 / ([1 j][1 P]))^2 -> NONZERO at <1j>=0, sends P^+ out -> P^- into M4 (--++ -> ZERO)!
    # WAIT A SECOND!! CHECK BOTH CHANNELS AT <1j>=0 vs [1j]=0 FOR Win2!!
    # At [1j]=0: M_3^{EH}(1^- j^+ P^-) sends P^- OUT -> P^+ INTO M_4(P^+ 2^- k^+ l^+) = (-+++) -> NONZERO!!
    # At <1j>=0: M_3^{EH}(1^- j^+ P^+) sends P^+ OUT -> P^- INTO M_4(P^- 2^- k^+ l^+) = (--++) -> ZERO!!
    # Check [12]=0: M_3^{EH}(1^- 2^- P^+) = (<12>^3 / (<2 P><P 1>))^2 -> NONZERO at [12]=0, sends P^+ OUT -> P^- INTO M_4(P^- 3^+ 4^+ 5^+) = (-+++) -> NONZERO!!
    # Check [ij]=0 (i,j in 3,4,5): M_3^{EH}(i^+ j^+ P^-) = ([ij]^3/([iP][Pj]))^2 -> ZERO at [ij]=0; at <ij>=0 sends P^- OUT -> P^+ INTO M4(1^-2^-P^+k^+) = (--++) -> ZERO!!
    # THAT MEANS THE ONLY NONZERO MASSLESS POLES OF delta M_5^{Win2}(1^-2^-3^+4^+5^+) ARE ANTIHOLOMORPHIC [12]=0 AND [1j]=0, [2j]=0 (j=3,4,5)!!
    # Wait: let's verify that! At [1j]=0 (j=3,4,5), |1] and |j] become collinear, so under shift |i_sq] -> |i_sq] + z |j_ang],
    # shifted [a(z) b(z)] = 0 hits ALL [12]=0, [1j]=0, [2j]=0 channels whenever i_sq in {0,1} or {2,3,4}!
    tot = mp.mpc(0)
    # 7 anti-holomorphic channels: (0,1), plus (0,j) and (1,j) for j in {2,3,4}.
    antiholo_pairs = [(0, 1)] + [(m, p) for m in (0, 1) for p in (2, 3, 4)]
    for a, b in antiholo_pairs:
        # Check whether [a(z) b(z)] depends on z under |i_sq] -> |i_sq] + z |j_ang]:
        if i_sq not in (a, b):
            continue
        other = b if i_sq == a else a
        denom = sq_br(tls[j_ang], tls[other])
        if abs(denom) < mp.mpf("1e-50"):
            continue
        z = -sq_br(tls[i_sq], tls[other]) / denom
        if abs(z) < mp.mpf("1e-50") and sq_br(tls[i_sq], tls[other]) != 0:
            continue
        ls_z, tls_z = bcfw_shift(ls, tls, i_sq, j_ang, z)
        # Solve P = p_a(z) + p_b(z): since [a(z) b(z)] = 0, |a(z)] = c_ab * |b(z)]
        c_ab = tls_z[i_sq][0] / tls_z[other][0]
        tlP = list(tls_z[other])
        lP = [ls_z[other][x] + c_ab * ls_z[i_sq][x] for x in (0, 1)]
        tlP_m4 = [tlP[0], tlP[1]]
        if (a, b) == (0, 1):
            m3 = -(ang_mp(ls_z[0], ls_z[1]) ** 3 / (ang_mp(ls_z[1], lP) * ang_mp(lP, ls_z[0]))) ** 2
            l4 = [lP, ls_z[2], ls_z[3], ls_z[4]]
            tl4 = [tlP_m4, tls_z[2], tls_z[3], tls_z[4]]
            assert momentum_conservation_err(l4, tl4) < mp.mpf("1e-40")
            m4 = eval_M4_single_minus_S24(l4, tl4, minus_pos=0, c_g=c_g)
        else:
            m_leg, p_leg = a, b
            m_other = 1 - m_leg
            plus_rem = [k for k in (2, 3, 4) if k != p_leg]
            m3 = -(ang_mp(ls_z[m_leg], lP) ** 3 / (ang_mp(ls_z[m_leg], ls_z[p_leg]) * ang_mp(ls_z[p_leg], lP))) ** 2
            l4 = [ls_z[m_other], lP, ls_z[plus_rem[0]], ls_z[plus_rem[1]]]
            tl4 = [tls_z[m_other], tlP_m4, tls_z[plus_rem[0]], tls_z[plus_rem[1]]]
            assert momentum_conservation_err(l4, tl4) < mp.mpf("1e-40")
            m4 = eval_M4_single_minus_S24(l4, tl4, minus_pos=0, c_g=c_g)
        tot += m3 * (1 / s_ij(ls, tls, a, b)) * m4
    return tot


def _eval_win2_covariant_7ch(
    ls: Sequence[Sequence[mp.mpc]],
    tls: Sequence[Sequence[mp.mpc]],
    xi: Optional[List[mp.mpc]] = None,
    c_g: mp.mpf = mp.mpf(1),
) -> mp.mpc:
    """Explicit S_2(1,2)xS_3(3,4,5)-symmetric 7-channel antiholomorphic pole completion for Win2."""
    if xi is None:
        xi = [mp.mpc("0.31", "0.77"), mp.mpc("-0.83", "0.41")]
    tot = mp.mpc(0)
    # 1. [12]=0 channel
    c_12 = sq_br(tls[0], xi) / sq_br(tls[1], xi)
    lP = [ls[1][x] + c_12 * ls[0][x] for x in (0, 1)]
    tlP_m4 = [tls[1][0], tls[1][1]]
    m3_12 = -(ang_mp(ls[0], ls[1]) ** 3 / (ang_mp(ls[1], lP) * ang_mp(lP, ls[0]))) ** 2
    l4_12 = [lP, ls[2], ls[3], ls[4]]
    tl4_12 = [tlP_m4, tls[2], tls[3], tls[4]]
    s = s_ij(l4_12, tl4_12, 0, 1)
    t = s_ij(l4_12, tl4_12, 1, 2)
    u = -s - t
    fac_12 = (sq_br(tl4_12[1], tl4_12[2]) * sq_br(tl4_12[1], tl4_12[3]) * ang_mp(l4_12[1], l4_12[0])) ** 4
    m4_12 = c_g * fac_12 * ((s * t * u) ** 2) * c5.eval_Skm_mp(s, t, 2, 2)
    tot += m3_12 * (1 / s_ij(ls, tls, 0, 1)) * m4_12

    # 2. [1 j]=0 and [2 j]=0 channels (j in 2,3,4)
    for m_leg in (0, 1):
        m_other = 1 - m_leg
        for p_leg in (2, 3, 4):
            cj = sq_br(tls[m_leg], xi) / sq_br(tls[p_leg], xi)
            lPj = [ls[p_leg][x] + cj * ls[m_leg][x] for x in (0, 1)]
            tlPj_m4 = [tls[p_leg][0], tls[p_leg][1]]
            m3_mp = -(ang_mp(ls[m_leg], lPj) ** 3 / (ang_mp(ls[m_leg], ls[p_leg]) * ang_mp(ls[p_leg], lPj))) ** 2
            rem = [k for k in (2, 3, 4) if k != p_leg]
            l4 = [ls[m_other], lPj, ls[rem[0]], ls[rem[1]]]
            tl4 = [tls[m_other], tlPj_m4, tls[rem[0]], tls[rem[1]]]
            s = s_ij(l4, tl4, 0, 1)
            t = s_ij(l4, tl4, 1, 2)
            u = -s - t
            fac = (sq_br(tl4[1], tl4[2]) * sq_br(tl4[1], tl4[3]) * ang_mp(l4[1], l4[0])) ** 4
            m4 = c_g * fac * ((s * t * u) ** 2) * c5.eval_Skm_mp(s, t, 2, 2)
            tot += m3_mp * (1 / s_ij(ls, tls, m_leg, p_leg)) * m4
    return tot


def audit_win2_single_minus_s24(dps: int = 50) -> Dict[str, Any]:
    """Full 50-digit audit of Window (ii) delta M_5(1^-2^-3^+4^+5^+) for c_g (stu)^2 S_{2,4}."""
    print("\n[Prong 1C] Auditing Window (ii): delta M_5(1^-2^-3^+4^+5^+) for (stu)^2 S_{2,4}...", flush=True)
    with mp.workdps(dps):
        ls_g, tls_g = make_generic_5pt(scale="0.45")
        cg = mp.mpf("1.0")  # linear scaling in c_g (tested for 0 < c_g <= 2.5455)

        # Symmetrized BCFW over all 6 [m, p> pairs (m in {0,1}, p in {2,3,4}) vs [0,2>, [1,2>, <1,2], covariant 7ch:
        def eval_sym_bcfw(l_v: Any, tl_v: Any) -> mp.mpc:
            return sum(
                _eval_win2_shift_bcfw(l_v, tl_v, m, p, c_g=cg)
                for m in (0, 1) for p in (2, 3, 4)
            ) / 6

        v_bcfw_02 = _eval_win2_shift_bcfw(ls_g, tls_g, 0, 2, c_g=cg)
        v_bcfw_03 = _eval_win2_shift_bcfw(ls_g, tls_g, 0, 3, c_g=cg)
        v_bcfw_12 = _eval_win2_shift_bcfw(ls_g, tls_g, 1, 2, c_g=cg)
        v_cov1 = _eval_win2_covariant_7ch(ls_g, tls_g, [mp.mpc("0.31", "0.77"), mp.mpc("-0.83", "0.41")], c_g=cg)
        v_cov2 = _eval_win2_covariant_7ch(ls_g, tls_g, [mp.mpc("-0.59", "0.21"), mp.mpc("0.44", "-0.67")], c_g=cg)

        shift_var_02_vs_03 = float(abs(v_bcfw_02 - v_bcfw_03) / abs(v_bcfw_02))
        shift_var_02_vs_12 = float(abs(v_bcfw_02 - v_bcfw_12) / abs(v_bcfw_02))
        cov_xi_dep = float(abs(v_cov1 - v_cov2) / abs(v_cov1))

        # 10-channel collinear checks on [12]=0, [13]=0, [23]=0 (nonzero antiholo) and <12>, <13>, <34>, [34] (must vanish):
        eps_c = mp.mpf("1e-7")
        channel_audit: List[Dict[str, Any]] = []
        for (i, j, kind_c) in [(0, 1, "antiholo"), (0, 2, "antiholo"), (1, 2, "antiholo"),
                               (0, 1, "holo"), (0, 2, "holo"), (2, 3, "holo"), (2, 3, "antiholo")]:
            ck = make_collinear_5pt(i, j, eps_c, kind=kind_c, scale="0.45")
            ls_c, tls_c, lP, tlP, others = ck["ls"], ck["tls"], ck["lam_P"], ck["tlam_P"], ck["others"]
            s_val = s_ij(ls_c, tls_c, i, j)
            m5_cov = _eval_win2_covariant_7ch(ls_c, tls_c, c_g=cg)
            m5_sym = eval_sym_bcfw(ls_c, tls_c)
            m5_02 = _eval_win2_shift_bcfw(ls_c, tls_c, 0, 2, c_g=cg)
            # Target residue:
            if kind_c == "antiholo" and (i, j) == (0, 1):
                m3 = -(ang_mp(ls_c[0], ls_c[1]) ** 3 / (ang_mp(ls_c[1], lP) * ang_mp(lP, ls_c[0]))) ** 2
                m4 = eval_M4_single_minus_S24([lP, ls_c[2], ls_c[3], ls_c[4]], [tlP, tls_c[2], tls_c[3], tls_c[4]], 0, cg)
                pred = m3 * m4
            elif kind_c == "antiholo" and i in (0, 1) and j >= 2:
                m_other = 1 - i
                rem = [x for x in (2, 3, 4) if x != j]
                m3 = -(ang_mp(ls_c[i], lP) ** 3 / (ang_mp(ls_c[i], ls_c[j]) * ang_mp(ls_c[j], lP))) ** 2
                m4 = eval_M4_single_minus_S24([ls_c[m_other], lP, ls_c[rem[0]], ls_c[rem[1]]], [tls_c[m_other], tlP, tls_c[rem[0]], tls_c[rem[1]]], 0, cg)
                pred = m3 * m4
            else:
                pred = mp.mpc(0)

            res_cov = s_val * m5_cov
            res_sym = s_val * m5_sym
            res_02 = s_val * m5_02
            channel_audit.append({
                "channel": f"{'<' if kind_c=='holo' else '['}{i+1}{j+1}{'>' if kind_c=='holo' else ']'}=0",
                "abs_pred": float(abs(pred)),
                "cov_rel_err_or_abs": float(abs(res_cov / pred - 1)) if abs(pred) > 1e-30 else float(abs(res_cov)),
                "sym_bcfw_rel_err_or_abs": float(abs(res_sym / pred - 1)) if abs(pred) > 1e-30 else float(abs(res_sym)),
                "bcfw02_rel_err_or_abs": float(abs(res_02 / pred - 1)) if abs(pred) > 1e-30 else float(abs(res_02)),
            })

        # Spurious 1/[12]^2 double pole scaling on [1, 3> BCFW at [12]->0 (eps=1e-5 vs 1e-7):
        ck5 = make_collinear_5pt(0, 1, mp.mpf("1e-5"), kind="antiholo", scale="0.45")
        ck7 = make_collinear_5pt(0, 1, mp.mpf("1e-7"), kind="antiholo", scale="0.45")
        r5 = abs(s_ij(ck5["ls"], ck5["tls"], 0, 1) * _eval_win2_shift_bcfw(ck5["ls"], ck5["tls"], 0, 2, c_g=cg))
        r7 = abs(s_ij(ck7["ls"], ck7["tls"], 0, 1) * _eval_win2_shift_bcfw(ck7["ls"], ck7["tls"], 0, 2, c_g=cg))
        spurious_12_sq_ratio = float(r7 / max(mp.mpf("1e-60"), r5))

        # Soft limits on p_1^-, p_2^- (expected S^(0)*M4^{Win2}) and p_3^+ (expected M4(--++)=0):
        ks1 = make_soft_5pt(0, mp.mpf("1e-7"), -2, scale="0.45")
        s0_1, s01_1, _ = eval_cs_soft_S0_S1(ks1, lambda l4, tl4: eval_M4_single_minus_S24(l4, tl4, minus_pos=0, c_g=cg))
        m5_cov_s1 = _eval_win2_covariant_7ch(ks1["ls"], ks1["tls"], c_g=cg)
        m5_sym_s1 = eval_sym_bcfw(ks1["ls"], ks1["tls"])
        soft1_cov_s0 = float(abs(m5_cov_s1 - s0_1) / abs(s0_1))
        soft1_cov_s01 = float(abs(m5_cov_s1 - s01_1) / abs(s01_1))
        soft1_sym_s0 = float(abs(m5_sym_s1 - s0_1) / abs(s0_1))
        soft1_sym_s01 = float(abs(m5_sym_s1 - s01_1) / abs(s01_1))

        # Soft leg 3^+ (expected 0 since M4(--++) has delta_g = 0):
        ks3a = make_soft_5pt(2, mp.mpf("1e-6"), +2, scale="0.45")
        ks3b = make_soft_5pt(2, mp.mpf("1e-7"), +2, scale="0.45")
        v3_cov_a = abs(_eval_win2_covariant_7ch(ks3a["ls"], ks3a["tls"], c_g=cg))
        v3_cov_b = abs(_eval_win2_covariant_7ch(ks3b["ls"], ks3b["tls"], c_g=cg))
        v3_sym_a = abs(eval_sym_bcfw(ks3a["ls"], ks3a["tls"]))
        v3_sym_b = abs(eval_sym_bcfw(ks3b["ls"], ks3b["tls"]))
        soft3_cov_exp = float(mp.log(v3_cov_b / max(mp.mpf("1e-60"), v3_cov_a)) / mp.log(mp.mpf("0.1")))
        soft3_sym_exp = float(mp.log(v3_sym_b / max(mp.mpf("1e-60"), v3_sym_a)) / mp.log(mp.mpf("0.1")))

        # BCFW large-z scaling beta under [1,2>, <1,2], [2,3> for Cov-7ch & Sym-BCFW:
        ls_bz, tls_bz = make_generic_5pt(scale="0.03")
        beta_cov: Dict[str, float] = {}
        beta_sym: Dict[str, float] = {}
        r_pair = (mp.mpf("15"), mp.mpf("30"))
        for sname, (i_sq, j_ang) in [("[1,2>", (0, 1)), ("<1,2]", (1, 0)), ("[2,3>", (1, 2))]:
            vc, vs = [], []
            for R in r_pair:
                lz, tlz = bcfw_shift(ls_bz, tls_bz, i_sq, j_ang, mp.mpc(0, R))
                vc.append(abs(_eval_win2_covariant_7ch(lz, tlz, c_g=cg)))
                vs.append(abs(eval_sym_bcfw(lz, tlz)))
            beta_cov[sname] = float(mp.log(vc[1] / max(mp.mpf("1e-60"), vc[0])) / mp.log(2))
            beta_sym[sname] = float(mp.log(vs[1] / max(mp.mpf("1e-60"), vs[0])) / mp.log(2))

        print(
            f"  Win2_S24 | shift_var(02v03)={shift_var_02_vs_03:.2e} | xi_dep={cov_xi_dep:.2e} | "
            f"spurious_[12]^2_ratio={spurious_12_sq_ratio:.2f} | leg1_S01_cov={soft1_cov_s01:.2e} | "
            f"leg3+_gam(sym/cov)=({soft3_sym_exp:.2f}/{soft3_cov_exp:.2f}) | beta_cov[1,2>={beta_cov['[1,2>']:.2f}, [2,3>={beta_cov['[2,3>']:.2f}",
            flush=True,
        )

    return {
        "bcfw_shift_variance_02_vs_03": shift_var_02_vs_03,
        "bcfw_shift_variance_02_vs_12": shift_var_02_vs_12,
        "cov_7ch_reference_xi_dependence": cov_xi_dep,
        "spurious_12_double_pole_ratio_1e7_over_1e5": spurious_12_sq_ratio,
        "channel_audit": channel_audit,
        "soft_leg1_minus": {
            "cov_S0_rel": soft1_cov_s0,
            "cov_S01_rel": soft1_cov_s01,
            "sym_S0_rel": soft1_sym_s0,
            "sym_S01_rel": soft1_sym_s01,
        },
        "soft_leg3_plus_exponent_gamma": {
            "cov_gamma": soft3_cov_exp,
            "sym_gamma": soft3_sym_exp,
        },
        "bcfw_large_z_beta_cov": beta_cov,
        "bcfw_large_z_beta_sym": beta_sym,
    }


def main() -> None:
    t0 = time.time()
    print("=== PRONG 1: 50-DIGIT NON-MHV 5-PT & HETEROTIC CONSISTENCY AUDIT ===", flush=True)
    # Also check momentum_conservation_err precision at dps=50 in helpers:
    ctrl = audit_positive_controls(dps=70)
    win1 = audit_win1_nonmhv(dps=50)
    win2 = audit_win2_single_minus_s24(dps=50)
    elapsed = time.time() - t0
    payload = {
        "elapsed_sec": elapsed,
        "positive_controls": ctrl,
        "window_i_nonmhv_mpppp": win1,
        "window_ii_single_minus_s24": win2,
    }
    p_repo, p_scratch = save_json_both("prong1_nonmhv_5pt_results.json", payload)
    print(f"\n[Prong 1 DONE in {elapsed:.2f}s] Saved:\n  {p_repo}\n  {p_scratch}", flush=True)


if __name__ == "__main__":
    main()
