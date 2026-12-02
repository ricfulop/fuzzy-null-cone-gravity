"""Exact 65/110-digit 6-point 4D spinor-helicity, Hodges/KLT, double-soft,
and worldsheet triple-pole residue engine for Wave 9 Wall 1.
"""

from __future__ import annotations

import concurrent.futures
import itertools
import json
import multiprocessing
import os
import sys
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import mpmath as mp

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT = os.path.abspath(os.path.join(_THIS_DIR, "..", ".."))
for _rel in (
    os.path.join("exploratory", "nonstring_4d_graviton", "sprint2_nonklt_5pt"),
    os.path.join("exploratory", "nonstring_4d_graviton", "moonshot2_regime2_finitewidth"),
    os.path.join("exploratory", "wave8_wall1_nonmhv_5pt_bootstrap"),
    os.path.join("exploratory", "toe_bridges", "bridgeC_last_nonstring_verdict"),
):
    _p = os.path.join(_REPO_ROOT, _rel)
    if _p not in sys.path:
        sys.path.insert(0, _p)

import core_5pt_mp as c5  # noqa: E402
import prong1_nonmhv_5pt_bcfw_soft as p1_w8  # noqa: E402
import prong1b_3x3_gram_6pt as b1b  # noqa: E402

c5.beta_hyp3f2_1_safe = p1_w8.beta_hyp3f2_1_fast

spinor_mp = c5.spinor_mp
ang_mp = c5.ang_mp
sq_br = c5.sq_br
s_ij = c5.s_ij


def vec_from_spinors(lam: Sequence[mp.mpc], tlam: Sequence[mp.mpc]) -> List[mp.mpc]:
    """Reconstruct 4-vector p^mu with p.q = (1/2)<pq>[pq] matching spinor_mp."""
    p00 = lam[0] * tlam[0]
    p01 = lam[0] * tlam[1]
    p10 = lam[1] * tlam[0]
    p11 = lam[1] * tlam[1]
    return [
        (p00 + p11) / 2,
        (p01 + p10) / 2,
        (p10 - p01) / (2j),
        (p00 - p11) / 2,
    ]


def md(a: Sequence[mp.mpc], b: Sequence[mp.mpc]) -> mp.mpc:
    """Minkowski (+,-,-,-) inner product."""
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def momentum_conservation_err_npt(
    lams: Sequence[Sequence[mp.mpc]],
    tlams: Sequence[Sequence[mp.mpc]],
) -> mp.mpf:
    """Max component of sum_i |i>[i|."""
    err = mp.mpf(0)
    for a in (0, 1):
        for b in (0, 1):
            tot = sum(lams[i][a] * tlams[i][b] for i in range(len(lams)))
            if abs(tot) > err:
                err = abs(tot)
    return err


def massless_err_6pt(
    lams: Sequence[Sequence[mp.mpc]],
    tlams: Sequence[Sequence[mp.mpc]],
) -> mp.mpf:
    """Max |p_i^2| over all external legs."""
    err = mp.mpf(0)
    for i in range(len(lams)):
        v = vec_from_spinors(lams[i], tlams[i])
        m2 = abs(md(v, v))
        if m2 > err:
            err = m2
    return err


def _solve_tl_pair_n(
    ls: Sequence[Sequence[mp.mpc]],
    tl_known: Dict[int, List[mp.mpc]],
    ia: int,
    ib: int,
) -> List[List[mp.mpc]]:
    """Solve linearly for tlams[ia], tlams[ib] so sum_i |i>[i| = 0."""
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
        out[idx] = [mp.mpc(x) for x in tli]
    out[ia] = tla
    out[ib] = tlb
    return [x for x in out if x is not None]


def _solve_lam_pair_n(
    tls: Sequence[Sequence[mp.mpc]],
    lam_known: Dict[int, List[mp.mpc]],
    ia: int,
    ib: int,
) -> List[List[mp.mpc]]:
    """Solve linearly for lams[ia], lams[ib] so sum_i |i>[i| = 0."""
    n = len(tls)
    P = [[mp.mpc(0), mp.mpc(0)], [mp.mpc(0), mp.mpc(0)]]
    for idx, li in lam_known.items():
        for a in (0, 1):
            for b in (0, 1):
                P[a][b] += li[a] * tls[idx][b]
    tla, tlb = tls[ia], tls[ib]
    det = sq_br(tla, tlb)
    la = [(-P[a][0] * tlb[1] + P[a][1] * tlb[0]) / det for a in (0, 1)]
    lb = [(-tla[0] * P[a][1] + tla[1] * P[a][0]) / det for a in (0, 1)]
    out: List[Optional[List[mp.mpc]]] = [None] * n
    for idx, li in lam_known.items():
        out[idx] = [mp.mpc(x) for x in li]
    out[ia] = la
    out[ib] = lb
    return [x for x in out if x is not None]


def _base_spinors_6pt(seed: int = 0) -> Tuple[List[List[mp.mpc]], List[List[mp.mpc]]]:
    """Deterministic generic well-conditioned 6-point spinors before solving last pair."""
    if seed == 0:
        ls0 = [
            [mp.mpc("1.13", "0.21"), mp.mpc("0.31", "-0.73")],
            [mp.mpc("-0.83", "0.51"), mp.mpc("1.21", "0.13")],
            [mp.mpc("0.61", "-0.89"), mp.mpc("0.43", "1.09")],
            [mp.mpc("1.31", "0.59"), mp.mpc("-0.53", "0.89")],
            [mp.mpc("-0.43", "-0.79"), mp.mpc("0.91", "1.27")],
            [mp.mpc("0.71", "0.33"), mp.mpc("-1.09", "-0.23")],
        ]
        tl0 = [
            [mp.mpc("0.89", "-0.41"), mp.mpc("0.23", "0.81")],
            [mp.mpc("-0.51", "1.09"), mp.mpc("0.73", "-0.31")],
            [mp.mpc("1.19", "0.13"), mp.mpc("-0.61", "0.53")],
            [mp.mpc("0.31", "0.93"), mp.mpc("1.03", "-0.69")],
            [mp.mpc("-0.77", "0.49"), mp.mpc("0.41", "0.87")],
            [mp.mpc("0.59", "-0.67"), mp.mpc("-0.83", "0.37")],
        ]
        return ls0, tl0
    ls0 = [
        [
            mp.mpc(str(0.7 + 0.19 * ((i + 1) * (seed + 2) % 7)), str(-0.4 + 0.23 * ((i + 3) * (seed + 1) % 5))),
            mp.mpc(str(-0.5 + 0.27 * ((i + 2) * (seed + 3) % 7)), str(0.6 - 0.17 * ((i + 4) * (seed + 1) % 7))),
        ]
        for i in range(6)
    ]
    tl0 = [
        [
            mp.mpc(str(-0.6 + 0.21 * ((i + 2) * (seed + 1) % 7)), str(0.5 - 0.19 * ((i + 5) * (seed + 2) % 5))),
            mp.mpc(str(0.8 - 0.13 * ((i + 1) * (seed + 4) % 7)), str(-0.3 + 0.29 * ((i + 3) * (seed + 2) % 7))),
        ]
        for i in range(6)
    ]
    return ls0, tl0


def _mom_tol() -> mp.mpf:
    return mp.mpf(10) ** (-(mp.mp.dps - 8))


def make_generic_6pt(scale: str = "1.0", seed: int = 0) -> Tuple[List[List[mp.mpc]], List[List[mp.mpc]]]:
    """Generic momentum-conserving 6-point spinors scaled by `scale`."""
    ls0, tl0 = _base_spinors_6pt(seed=seed)
    tls = _solve_tl_pair_n(ls0, {0: tl0[0], 1: tl0[1], 2: tl0[2], 3: tl0[3]}, 4, 5)
    sc = mp.mpf(scale)
    ls = [[sc * x for x in r] for r in ls0]
    tls = [[sc * x for x in r] for r in tls]
    assert momentum_conservation_err_npt(ls, tls) < _mom_tol()
    return ls, tls


def make_collinear_6pt(
    i: int, j: int, eps: mp.mpf, kind: str = "antiholo", scale: str = "1.0"
) -> Dict[str, Any]:
    """Exact 6-pt kinematics with [ij]~eps (antiholo) or <ij>~eps (holo) for 0<=i<j<=5."""
    ls0, tl0 = _base_spinors_6pt(0)
    alpha = mp.mpc("0.73", "-0.29")
    eta_t = [mp.mpc("0.41", "0.53"), mp.mpc("-0.87", "0.19")]
    eta_l = [mp.mpc("0.37", "-0.61"), mp.mpc("0.92", "0.14")]
    others = [k for k in range(6) if k not in (i, j)]
    ia, ib, ic, id_ = others[0], others[1], others[2], others[3]
    if kind == "antiholo":
        tl_known = {
            i: tl0[i],
            j: [alpha * tl0[i][b] + eps * eta_t[b] for b in (0, 1)],
            ic: tl0[ic],
            id_: tl0[id_],
        }
        tls = _solve_tl_pair_n(ls0, tl_known, ia, ib)
        ls = ls0
        lP = [ls[i][a] + alpha * ls[j][a] for a in (0, 1)]
        tlP = list(tls[i])
    elif kind == "holo":
        ls = [list(r) for r in ls0]
        ls[j] = [alpha * ls0[i][a] + eps * eta_l[a] for a in (0, 1)]
        tls = _solve_tl_pair_n(ls, {i: tl0[i], j: tl0[j], ic: tl0[ic], id_: tl0[id_]}, ia, ib)
        lP = list(ls[i])
        tlP = [tls[i][b] + alpha * tls[j][b] for b in (0, 1)]
    else:
        raise ValueError(f"Unknown collinear kind={kind}")
    sc = mp.mpf(scale)
    ls = [[sc * x for x in r] for r in ls]
    tls = [[sc * x for x in r] for r in tls]
    lP = [sc * x for x in lP]
    tlP = [sc * x for x in tlP]
    err = momentum_conservation_err_npt(ls, tls)
    assert err < _mom_tol(), f"Collinear 6pt momentum err={err}"
    return {"ls": ls, "tls": tls, "lam_P": lP, "tlam_P": tlP, "others": others, "p_err": err}


def make_3pt_factor_6pt(
    triplet: Tuple[int, int, int],
    eps: mp.mpf,
    scale: str = "1.0",
) -> Dict[str, Any]:
    """Exact 6-pt kinematics with s_{ijk} = eps -> 0 (clean massless 3-particle pole)."""
    a, b, c = triplet
    others = [i for i in range(6) if i not in triplet]
    d, e, f = others[0], others[1], others[2]
    ls0, tl0 = _base_spinors_6pt(0)
    ls = [list(r) for r in ls0]

    s_ab = s_ij(ls, tl0, a, b)
    A = ang_mp(ls[a], ls[c]) * (-tl0[a][1]) + ang_mp(ls[b], ls[c]) * (-tl0[b][1])
    B = ang_mp(ls[a], ls[c]) * tl0[a][0] + ang_mp(ls[b], ls[c]) * tl0[b][0]
    tl_c1 = tl0[c][1]
    tl_c0 = (eps - s_ab - B * tl_c1) / A
    tl_known = {a: tl0[a], b: tl0[b], c: [tl_c0, tl_c1], d: tl0[d]}
    tls = _solve_tl_pair_n(ls, tl_known, e, f)

    sc = mp.mpf(scale)
    ls = [[sc * x for x in r] for r in ls]
    tls = [[sc * x for x in r] for r in tls]
    err = momentum_conservation_err_npt(ls, tls)
    assert err < _mom_tol(), f"3pt factor momentum err={err}"

    # Reconstruct rank-1 intermediate momentum -P_L + P_L decomposition where sum_L |i>[i| = P_L -> -|P>[P|:
    # Notice outgoing from left triplet L=(a,b,c) means sum_{i in L} |i>[i| + |-P>[P| = 0 -> P_4L = -P_L = |(-lP)>[tlP|!
    # Wait: keep P_out_L = |lP>[tlP| = -sum_{i in L} |i>[i| so sum_{L} + P_out_L = 0,
    # and on right side -P_out_L = |-lP>[tlP| = -sum_{j in R} |j>[j|!
    P_mat = [
        [sum(ls[i][mu] * tls[i][nu] for i in triplet) for nu in (0, 1)]
        for mu in (0, 1)
    ]
    # Note: P_L + P_4 = 0 -> P_4 = -P_L = (-lP_base, tlP_base), and (-P_4) = (+lP_base, tlP_base)
    if abs(P_mat[0][0]) >= abs(P_mat[1][1]):
        lP = [mp.sqrt(P_mat[0][0]), P_mat[1][0] / mp.sqrt(P_mat[0][0])]
        tlP = [mp.sqrt(P_mat[0][0]), P_mat[0][1] / mp.sqrt(P_mat[0][0])]
    else:
        lP = [P_mat[0][1] / mp.sqrt(P_mat[1][1]), mp.sqrt(P_mat[1][1])]
        tlP = [P_mat[1][0] / mp.sqrt(P_mat[1][1]), mp.sqrt(P_mat[1][1])]

    # Left 4-pt: legs [a, b, c, P_out_L] where P_out_L = -P_L -> spinor (-lP, tlP)
    lsL_4 = [ls[a], ls[b], ls[c], [-x for x in lP]]
    tlsL_4 = _solve_tl_pair_n(lsL_4, {0: tls[a], 1: tls[b]}, 2, 3)

    # Right 4-pt: legs [P_in_R, d, e, f] where P_in_R = +P_L -> spinor (+lP, tlP)
    lsR_4 = [list(lP), ls[d], ls[e], ls[f]]
    tlsR_4 = _solve_tl_pair_n(lsR_4, {2: tls[e], 3: tls[f]}, 0, 1)

    s_tri = s_ij(ls, tls, a, b) + s_ij(ls, tls, a, c) + s_ij(ls, tls, b, c)
    return {
        "ls": ls,
        "tls": tls,
        "triplet": triplet,
        "others": tuple(others),
        "s_triplet": s_tri,
        "lam_P": lP,
        "tlam_P": tlP,
        "lsL": lsL_4,
        "tlsL": tlsL_4,
        "lsR": lsR_4,
        "tlsR": tlsR_4,
        "p_err": err,
    }


def make_double_soft_6pt(
    k1: int,
    k2: int,
    eps1: mp.mpf,
    eps2: mp.mpf,
    hel1: int,
    hel2: int,
    scale: str = "1.0",
) -> Dict[str, Any]:
    """Build exact 6-pt consecutive double-soft kinematics (k1 -> eps1, k2 -> eps2)."""
    assert k1 != k2
    ls0, tl0 = _base_spinors_6pt(0)
    sc = mp.mpf(scale)
    ls0 = [[sc * x for x in r] for r in ls0]
    tl0 = [[sc * x for x in r] for r in tl0]
    hard = [i for i in range(6) if i not in (k1, k2)]
    ia, ib, ic, id_ = hard[0], hard[1], hard[2], hard[3]

    ls4 = [list(ls0[i]) for i in hard]
    tls4 = _solve_tl_pair_n(ls4, {2: tl0[ic], 3: tl0[id_]}, 0, 1)
    assert momentum_conservation_err_npt(ls4, tls4) < _mom_tol()

    ls_s = [list(r) for r in ls0]
    tls_s = [list(tls4[hard.index(i)]) if i in hard else list(tl0[i]) for i in range(6)]
    if hel1 > 0:
        ls_s[k1] = [eps1 * x for x in ls0[k1]]
    else:
        tls_s[k1] = [eps1 * x for x in tl0[k1]]
    if hel2 > 0:
        ls_s[k2] = [eps2 * x for x in ls0[k2]]
    else:
        tls_s[k2] = [eps2 * x for x in tl0[k2]]

    tls_s = _solve_tl_pair_n(ls_s, {ic: tls4[2], id_: tls4[3], k1: tls_s[k1], k2: tls_s[k2]}, ia, ib)
    err6 = momentum_conservation_err_npt(ls_s, tls_s)
    assert err6 < _mom_tol(), f"Double soft 6pt err={err6}"

    idx5_no1 = [i for i in range(6) if i != k1]
    ls_5_no1 = [list(ls_s[i]) for i in idx5_no1]
    k2_in_51 = idx5_no1.index(k2)
    ia_1, ib_1, ic_1, id_1 = [idx5_no1.index(x) for x in (ia, ib, ic, id_)]
    tls_5_no1 = _solve_tl_pair_n(ls_5_no1, {ic_1: tls4[2], id_1: tls4[3], k2_in_51: tls_s[k2]}, ia_1, ib_1)

    idx5_no2 = [i for i in range(6) if i != k2]
    ls_5_no2 = [list(ls_s[i]) for i in idx5_no2]
    k1_in_52 = idx5_no2.index(k1)
    ia_2, ib_2, ic_2, id_2 = [idx5_no2.index(x) for x in (ia, ib, ic, id_)]
    tls_5_no2 = _solve_tl_pair_n(ls_5_no2, {ic_2: tls4[2], id_2: tls4[3], k1_in_52: tls_s[k1]}, ia_2, ib_2)

    return {
        "ls": ls_s,
        "tls": tls_s,
        "ls4": ls4,
        "tls4": tls4,
        "ls0": ls0,
        "tl0": tl0,
        "ls5_no1": ls_5_no1,
        "tls5_no1": tls_5_no1,
        "idx5_no1": idx5_no1,
        "ls5_no2": ls_5_no2,
        "tls5_no2": tls_5_no2,
        "idx5_no2": idx5_no2,
        "hard": hard,
        "ia": ia,
        "ib": ib,
        "ic": ic,
        "id": id_,
        "k1": k1,
        "k2": k2,
        "hel1": hel1,
        "hel2": hel2,
        "eps1": eps1,
        "eps2": eps2,
    }


def pol_vec_mp(
    i: int,
    hel: int,
    lams: Sequence[Sequence[mp.mpc]],
    tlams: Sequence[Sequence[mp.mpc]],
    ref_l: Sequence[mp.mpc],
    ref_tl: Sequence[mp.mpc],
) -> List[mp.mpc]:
    """Spin-1 gluon polarization 4-vector matching vec_from_spinors & 2^(n-2)*BG=PT."""
    if hel > 0:
        den = ang_mp(ref_l, lams[i]) * mp.sqrt(2)
        return [x / den for x in vec_from_spinors(ref_l, tlams[i])]
    den = sq_br(tlams[i], ref_tl) * mp.sqrt(2)
    return [x / den for x in vec_from_spinors(lams[i], ref_tl)]


def bg_ym_mp(
    order: Sequence[int],
    hels: Sequence[int],
    lams: Sequence[Sequence[mp.mpc]],
    tlams: Sequence[Sequence[mp.mpc]],
    ref_l: Optional[Sequence[mp.mpc]] = None,
    ref_tl: Optional[Sequence[mp.mpc]] = None,
) -> mp.mpc:
    """Color-ordered n-point Yang-Mills tree amplitude via Berends-Giele recursion."""
    n = len(order)
    if ref_l is None:
        ref_l = [mp.mpc("1.13", "0.47"), mp.mpc("-0.61", "0.83")]
    if ref_tl is None:
        ref_tl = [mp.mpc("0.79", "-0.31"), mp.mpc("0.53", "1.07")]
    ks = [vec_from_spinors(lams[i], tlams[i]) for i in order]
    es = [pol_vec_mp(i, hels[i], lams, tlams, ref_l, ref_tl) for i in order]
    J: Dict[Tuple[int, int], List[mp.mpc]] = {(a, a): es[a] for a in range(n - 1)}
    P: Dict[Tuple[int, int], List[mp.mpc]] = {(a, a): ks[a] for a in range(n - 1)}

    def vadd(u: List[mp.mpc], v: List[mp.mpc]) -> List[mp.mpc]:
        return [u[m] + v[m] for m in range(4)]

    def vsub(u: List[mp.mpc], v: List[mp.mpc]) -> List[mp.mpc]:
        return [u[m] - v[m] for m in range(4)]

    def vscale(c: mp.mpc, u: List[mp.mpc]) -> List[mp.mpc]:
        return [c * u[m] for m in range(4)]

    def V3(J1: List[mp.mpc], P1: List[mp.mpc], J2: List[mp.mpc], P2: List[mp.mpc]) -> List[mp.mpc]:
        d12 = md(J1, J2)
        p12_diff = vsub(P1, P2)
        c1 = md(vadd(vscale(mp.mpc(2), P2), P1), J1)
        c2 = md(vadd(vscale(mp.mpc(2), P1), P2), J2)
        return [d12 * p12_diff[m] + c1 * J2[m] - c2 * J1[m] for m in range(4)]

    def V4(J1: List[mp.mpc], J2: List[mp.mpc], J3: List[mp.mpc]) -> List[mp.mpc]:
        d13 = md(J1, J3)
        d12 = md(J1, J2)
        d23 = md(J2, J3)
        return [2 * d13 * J2[m] - d12 * J3[m] - d23 * J1[m] for m in range(4)]

    for length in range(2, n):
        for i in range(n - length):
            j = i + length - 1
            Pij = vadd(P[(i, j - 1)], ks[j])
            P[(i, j)] = Pij
            cur = [mp.mpc(0)] * 4
            for k in range(i, j):
                cur = vadd(cur, V3(J[(i, k)], P[(i, k)], J[(k + 1, j)], P[(k + 1, j)]))
            for k in range(i, j - 1):
                for l in range(k + 1, j):
                    cur = vadd(cur, V4(J[(i, k)], J[(k + 1, l)], J[(l + 1, j)]))
            if length < n - 1:
                inv_s = 1 / md(Pij, Pij)
                J[(i, j)] = [cur[m] * inv_s for m in range(4)]
            else:
                J[(i, j)] = cur

    scale = mp.mpf(2) ** (mp.mpf(n) / 2 + 1)
    return scale * md(J[(0, n - 2)], es[n - 1])


def parke_taylor_mhv(
    order: Sequence[int],
    minus_pair: Tuple[int, int],
    lams: Sequence[Sequence[mp.mpc]],
) -> mp.mpc:
    """MHV Parke-Taylor YM amplitude <a b>^4 / prod <o_k o_{k+1}>."""
    a, b = minus_pair
    num = ang_mp(lams[a], lams[b]) ** 4
    den = mp.mpc(1)
    n = len(order)
    for k in range(n):
        den *= ang_mp(lams[order[k]], lams[order[(k + 1) % n]])
    return num / den


def hodges_6pt_mhv(
    lams: Sequence[Sequence[mp.mpc]],
    tlams: Sequence[Sequence[mp.mpc]],
    minus_pair: Tuple[int, int] = (0, 1),
    drop: Tuple[int, int, int] = (0, 1, 2),
) -> mp.mpc:
    """Exact 6-point MHV Einstein-Hilbert amplitude via Hodges determinant."""
    x = [mp.mpc("1.73", "0.31"), mp.mpc("-0.91", "1.13")]
    y = [mp.mpc("0.41", "-1.21"), mp.mpc("1.31", "0.71")]
    Phi = mp.zeros(6, 6)
    for i in range(6):
        diag = mp.mpc(0)
        for j in range(6):
            if i == j:
                continue
            val = sq_br(tlams[i], tlams[j]) / ang_mp(lams[i], lams[j])
            Phi[i, j] = val
            diag -= (
                val
                * ang_mp(lams[j], x)
                * ang_mp(lams[j], y)
                / (ang_mp(lams[i], x) * ang_mp(lams[i], y))
            )
        Phi[i, i] = diag
    keep = [k for k in range(6) if k not in drop]
    sub = mp.matrix([[Phi[r, c] for c in keep] for r in keep])
    d0, d1, d2 = drop
    c_drop = 1 / (ang_mp(lams[d0], lams[d1]) * ang_mp(lams[d1], lams[d2]) * ang_mp(lams[d2], lams[d0]))
    a, b = minus_pair
    return (ang_mp(lams[a], lams[b]) ** 8) * (c_drop ** 2) * mp.det(sub)


def s_klt_kernel(
    alpha: Sequence[int],
    beta: Sequence[int],
    s_fn: Callable[[int, int], mp.mpc],
    base_leg: int = 1,
    cmp: str = "<",
) -> mp.mpc:
    """Field-theory KLT momentum kernel S[alpha | beta]_{base_leg}."""
    pos_b = {leg: idx for idx, leg in enumerate(beta)}
    res = mp.mpc(1)
    for t, it in enumerate(alpha):
        val = s_fn(base_leg, it)
        for q in range(t):
            iq = alpha[q]
            if (pos_b[iq] > pos_b[it]) if cmp == ">" else (pos_b[iq] < pos_b[it]):
                val += s_fn(iq, it)
        res *= val
    return res


def klt_6pt_eh(
    hels: Sequence[int],
    lams: Sequence[Sequence[mp.mpc]],
    tlams: Sequence[Sequence[mp.mpc]],
) -> mp.mpc:
    """Exact 6-point Einstein-Hilbert amplitude for any helicity sector via 6-pt KLT."""
    def s_fn(i: int, j: int) -> mp.mpc:
        return s_ij(lams, tlams, i, j)

    n_minus = sum(1 for h in hels if h < 0)
    if n_minus < 2 or n_minus > 4:
        return mp.mpc(0)
    perms = list(itertools.permutations([0, 2, 4]))
    if n_minus == 2:
        minus_pair = tuple(i for i, h in enumerate(hels) if h < 0)
        AL = {a: parke_taylor_mhv([1] + list(a) + [5, 3], minus_pair, lams) for a in perms}
        AR = {b: parke_taylor_mhv([1] + list(b) + [3, 5], minus_pair, lams) for b in perms}
    else:
        AL = {a: bg_ym_mp([1] + list(a) + [5, 3], hels, lams, tlams) for a in perms}
        AR = {b: bg_ym_mp([1] + list(b) + [3, 5], hels, lams, tlams) for b in perms}
    return sum(
        AL[a] * s_klt_kernel(a, b, s_fn, base_leg=1, cmp="<") * AR[b]
        for a in perms
        for b in perms
    )


def eval_soft_operator_npt(
    ls_soft: Sequence[Sequence[mp.mpc]],
    tls_soft: Sequence[Sequence[mp.mpc]],
    ls_hard: Sequence[Sequence[mp.mpc]],
    tls_hard: Sequence[Sequence[mp.mpc]],
    hard_indices: Sequence[int],
    k_soft: int,
    hel_k: int,
    m_hard_fn: Callable[[Sequence[Sequence[mp.mpc]], Sequence[Sequence[mp.mpc]]], mp.mpc],
    ref_x_idx: int,
    ref_y_idx: int,
    ls0_ref: Sequence[Sequence[mp.mpc]],
    tl0_ref: Sequence[Sequence[mp.mpc]],
    h_fd: mp.mpf = mp.mpf("1e-22"),
    ls_hard_rec: Optional[Sequence[Sequence[mp.mpc]]] = None,
    tls_hard_rec: Optional[Sequence[Sequence[mp.mpc]]] = None,
) -> Tuple[mp.mpc, mp.mpc, mp.mpc]:
    """Exact Weinberg S^(0) and Cachazo-Strominger S^(1) soft graviton operator."""
    m_h0 = m_hard_fn(ls_hard, tls_hard)
    m_h_rec = m_h0 if (ls_hard_rec is None or tls_hard_rec is None) else m_hard_fn(ls_hard_rec, tls_hard_rec)
    lk = ls_soft[k_soft]
    tlk = tls_soft[k_soft]

    if hel_k > 0:
        x = ls0_ref[ref_x_idx]
        y = ls0_ref[ref_y_idx]
        s0 = -sum(
            (sq_br(tls_hard[idx], tlk) / ang_mp(ls_hard[idx], lk))
            * (ang_mp(x, ls_hard[idx]) * ang_mp(y, ls_hard[idx]))
            / (ang_mp(x, lk) * ang_mp(y, lk))
            for idx in range(len(hard_indices))
        )
        dM = []
        for idx in range(len(hard_indices)):
            tlp = [list(r) for r in tls_hard]
            tlm = [list(r) for r in tls_hard]
            tlp[idx] = [tls_hard[idx][b] + h_fd * tlk[b] for b in (0, 1)]
            tlm[idx] = [tls_hard[idx][b] - h_fd * tlk[b] for b in (0, 1)]
            dM.append((m_hard_fn(ls_hard, tlp) - m_hard_fn(ls_hard, tlm)) / (2 * h_fd))
        s1 = -mp.mpf("0.5") * sum(
            (sq_br(tls_hard[idx], tlk) / ang_mp(ls_hard[idx], lk))
            * (ang_mp(x, ls_hard[idx]) / ang_mp(x, lk) + ang_mp(y, ls_hard[idx]) / ang_mp(y, lk))
            * dM[idx]
            for idx in range(len(hard_indices))
        )
    else:
        x = tl0_ref[ref_x_idx]
        y = tl0_ref[ref_y_idx]
        s0 = -sum(
            (ang_mp(ls_hard[idx], lk) / sq_br(tls_hard[idx], tlk))
            * (sq_br(x, tls_hard[idx]) * sq_br(y, tls_hard[idx]))
            / (sq_br(x, tlk) * sq_br(y, tlk))
            for idx in range(len(hard_indices))
        )
        dM = []
        for idx in range(len(hard_indices)):
            lp = [list(r) for r in ls_hard]
            lm = [list(r) for r in ls_hard]
            lp[idx] = [ls_hard[idx][a] + h_fd * lk[a] for a in (0, 1)]
            lm[idx] = [ls_hard[idx][a] - h_fd * lk[a] for a in (0, 1)]
            dM.append((m_hard_fn(lp, tls_hard) - m_hard_fn(lm, tls_hard)) / (2 * h_fd))
        s1 = -mp.mpf("0.5") * sum(
            (ang_mp(ls_hard[idx], lk) / sq_br(tls_hard[idx], tlk))
            * (sq_br(x, tls_hard[idx]) / sq_br(x, tlk) + sq_br(y, tls_hard[idx]) / sq_br(y, tlk))
            * dM[idx]
            for idx in range(len(hard_indices))
        )
    return s0 * m_h0, s0 * m_h_rec + s1, s1


def eval_r22_nm_closed_mp(n: int, z: mp.mpf) -> mp.mpf:
    """Exact closed-form 6-pt NMHV |h sigma_1> diagonal residue R_{22}(n, z) (n >= 3)."""
    if n < 3:
        return mp.mpf(0)
    w22 = ((1 + z) / 2) ** 2
    s03 = -(mp.mpf(n - 1) ** 2) / (2 * mp.mpf(n)) * (1 - z)
    poly = mp.mpf(n - 1) * (1 + mp.mpf(n) * s03 / (n - 2))
    for k in range(1, n - 2):
        poly *= (1 + s03 / k)
    return w22 * (poly * poly)


eval_r13_closed_mp = b1b.eval_r13_closed_mp


def _binom_1m_series(alpha: mp.mpc | mp.mpf, deg: int) -> List[mp.mpc]:
    c = [mp.mpc(0)] * (deg + 1)
    c[0] = mp.mpc(1)
    if alpha == 0:
        return c
    for k in range(1, deg + 1):
        c[k] = c[k - 1] * (k - 1 - alpha) / k
    return c


def precompute_pt_basis_6pt(d1: int, d2: int, d3: int) -> Tuple[Any, Any, Dict[Tuple[int, ...], List[Tuple[int, int, int, mp.mpf]]]]:
    """Precompute sparse nonzero monomials [u1^i u2^j u3^l] for all 6 PT(1, b, 5, 3) orders."""
    kmax = min(d1, d2)
    cmax = d1 + d2 + d3 + 2
    comb = [[mp.mpf(1)] * (cmax + 1) for _ in range(cmax + 1)]
    for a in range(1, cmax + 1):
        for b in range(1, a):
            comb[a][b] = comb[a - 1][b - 1] + comb[a - 1][b]

    def diff_poly_1d(a: int, b: int) -> Tuple[int, int, int, int, List[Tuple[int, int, int, mp.mpf]]]:
        swap = 1
        if (a, b) in [(2, 1), (0, 1), (0, 2), (4, 1), (4, 2), (4, 0), (5, 1), (5, 2), (5, 0), (5, 4)]:
            a, b = b, a
            swap = -1
        p1, p2, p3 = 0, 0, 0
        terms: List[Tuple[int, int, int, mp.mpf]] = []
        if (a, b) == (1, 2):
            p1, p2 = -1, -1
            terms = [(0, 0, 0, mp.mpf(1))]
        elif (a, b) == (1, 0):
            p2 = -1
            terms = [(0, 0, 0, mp.mpf(1))]
        elif (a, b) == (1, 4):
            terms = [(0, l, 0, mp.mpf(1)) for l in range(d3 + 1)]
        elif (a, b) == (1, 5):
            terms = [(0, 0, 0, mp.mpf(1))]
        elif (a, b) == (2, 0):
            p2 = -1
            terms = [(i, 0, 0, mp.mpf(1)) for i in range(d1 + 1)]
        elif (a, b) == (2, 4):
            for l in range(d3 + 1):
                for k in range(kmax + 1):
                    terms.append((k, l, k, comb[k + l][k]))
        elif (a, b) == (2, 5):
            terms = [(k, 0, k, mp.mpf(1)) for k in range(kmax + 1)]
        elif (a, b) == (0, 4):
            for l in range(d3 + 1):
                for j in range(d2 + 1):
                    terms.append((0, l, j, comb[j + l][l]))
        elif (a, b) == (0, 5):
            terms = [(0, 0, j, mp.mpf(1)) for j in range(d2 + 1)]
        elif (a, b) == (4, 5):
            p3 = -1
            terms = [(0, 0, 0, mp.mpf(1))]
        else:
            raise ValueError((a, b))
        return p1, p2, p3, -swap, terms

    perms = list(itertools.permutations([0, 2, 4]))
    df_cache: Dict[Tuple[int, int], Any] = {}
    pt_sparse: Dict[Tuple[int, ...], List[Tuple[int, int, int, mp.mpf]]] = {}
    for b in perms:
        pairs = [(1, b[0]), (b[0], b[1]), (b[1], b[2]), (b[2], 5)]
        p1_s, p2_s, p3_s, sgn = 1, 2, 1, 1
        cur = [[[mp.mpf(0)] * (d2 + 1) for _ in range(d3 + 1)] for _ in range(d1 + 1)]
        cur[0][0][0] = mp.mpf(1)
        for pair in pairs:
            if pair not in df_cache:
                df_cache[pair] = diff_poly_1d(*pair)
            dp1, dp2, dp3, dsgn, dterms = df_cache[pair]
            p1_s += dp1
            p2_s += dp2
            p3_s += dp3
            sgn *= dsgn
            if len(dterms) == 1 and dterms[0][:3] == (0, 0, 0):
                continue
            nxt = [[[mp.mpf(0)] * (d2 + 1) for _ in range(d3 + 1)] for _ in range(d1 + 1)]
            for i in range(d1 + 1):
                for l in range(d3 + 1):
                    for j in range(d2 + 1):
                        v = cur[i][l][j]
                        if not v:
                            continue
                        for di, dl, dj, dc in dterms:
                            if i + di <= d1 and l + dl <= d3 and j + dj <= d2:
                                nxt[i + di][l + dl][j + dj] += v * dc
            cur = nxt
        nz_list: List[Tuple[int, int, int, mp.mpf]] = []
        for i in range(d1 + 1 - p1_s):
            for l in range(d3 + 1 - p3_s):
                for j in range(d2 + 1 - p2_s):
                    val = sgn * cur[i][l][j]
                    if val:
                        nz_list.append((d1 - (i + p1_s), d3 - (l + p3_s), d2 - (j + p2_s), val))
        pt_sparse[b] = nz_list
    return perms, comb, pt_sparse


def build_6pt_triple_kin(
    n_val: int,
    m1_val: int,
    m2_val: int,
    z_val: mp.mpf,
    c12: mp.mpf,
    ph12: mp.mpf,
    c45: mp.mpf,
    ph45: mp.mpf,
) -> List[List[mp.mpf]]:
    """Construct exact 6-pt kinematics on s_{12}=m1, s_{012}=n, s_{45}=m2 with angle cos th = z."""
    n = mp.mpf(n_val)
    m1 = mp.mpf(m1_val)
    m2 = mp.mpf(m2_val)
    z = mp.mpf(z_val)
    sn = mp.sqrt(n)
    sth = mp.sqrt(1 - z * z)
    E0 = (n - m1) / (2 * sn)
    E12 = (n + m1) / (2 * sn)
    E3 = (n - m2) / (2 * sn)
    E45 = (n + m2) / (2 * sn)
    p0 = [E0, mp.mpf(0), mp.mpf(0), E0]
    p3 = [-E3, -E3 * sth, mp.mpf(0), -E3 * z]

    hr1 = mp.sqrt(m1) / 2
    s12 = mp.sqrt(1 - c12 * c12)
    gam1 = E12 / mp.sqrt(m1)
    bgam1 = E0 / mp.sqrt(m1)
    q1z = hr1 * c12
    E1 = gam1 * hr1 + bgam1 * q1z
    pz1 = bgam1 * hr1 + gam1 * q1z
    p1 = [E1, hr1 * s12 * mp.cos(ph12), hr1 * s12 * mp.sin(ph12), -pz1]
    E2 = gam1 * hr1 - bgam1 * q1z
    pz2 = bgam1 * hr1 - gam1 * q1z
    p2 = [E2, -hr1 * s12 * mp.cos(ph12), -hr1 * s12 * mp.sin(ph12), -pz2]

    hr2 = mp.sqrt(m2) / 2
    s45 = mp.sqrt(1 - c45 * c45)
    gam2 = E45 / mp.sqrt(m2)
    bgam2 = E3 / mp.sqrt(m2)
    q4z = hr2 * c45
    E4p = gam2 * hr2 + bgam2 * q4z
    p4p = bgam2 * hr2 + gam2 * q4z
    qx4 = hr2 * s45 * mp.cos(ph45)
    qy4 = hr2 * s45 * mp.sin(ph45)
    p4 = [-E4p, -(p4p * (-sth) + qx4 * z), -qy4, -(p4p * (-z) + qx4 * (-sth))]
    E5p = gam2 * hr2 - bgam2 * q4z
    p5p = bgam2 * hr2 - gam2 * q4z
    p5 = [-E5p, -(p5p * (-sth) - qx4 * z), qy4, -(p5p * (-z) - qx4 * (-sth))]
    return [p0, p1, p2, p3, p4, p5]


def eval_6pt_vs_triple_point(
    n_val: int,
    m1_val: int,
    m2_val: int,
    z_val: mp.mpf,
    c12: mp.mpf,
    ph12: mp.mpf,
    c45: mp.mpf,
    ph45: mp.mpf,
    pre: Tuple[Any, Any, Any],
) -> mp.mpc:
    """Exact phase-stripped NMHV (0^- 1^- 2^- 3^+ 4^+ 5^+) Type II VS triple-pole integrand."""
    perms, comb, pt_sparse = pre
    d1, d2, d3 = m1_val, n_val, m2_val
    kmax = min(d1, d2)
    ps = build_6pt_triple_kin(n_val, m1_val, m2_val, z_val, c12, ph12, c45, ph45)
    sp = [spinor_mp(p) for p in ps]
    lams = [x[0] for x in sp]
    tlams = [x[1] for x in sp]
    smat = [[s_ij(lams, tlams, i, j) if i < j else mp.mpc(0) for j in range(6)] for i in range(6)]
    for i in range(6):
        for j in range(i):
            smat[i][j] = smat[j][i]

    def s_fn(i: int, j: int) -> mp.mpc:
        return smat[i][j]

    hels = [-1, -1, -1, +1, +1, +1]
    su1_02 = _binom_1m_series(-smat[0][2], d1)
    su3_14 = _binom_1m_series(-smat[1][4], d3)
    c04 = _binom_1m_series(-smat[0][4], d3)
    u3_part = [[mp.mpc(0)] * (d2 + 1) for _ in range(d3 + 1)]
    for l0 in range(d3 + 1):
        u2_ser = _binom_1m_series(-smat[0][5] - smat[0][4] - l0, d2)
        c_l0 = c04[l0]
        for l1 in range(d3 + 1 - l0):
            w = c_l0 * su3_14[l1]
            row = u3_part[l0 + l1]
            for j in range(d2 + 1):
                row[j] += w * u2_ser[j]
    su12 = _binom_1m_series(-smat[2][5], kmax)
    c24_base = _binom_1m_series(-smat[2][4], kmax + d3)
    t_kl = [[mp.mpc(0)] * (d3 + 1) for _ in range(kmax + 1)]
    for k0 in range(kmax + 1):
        for k1 in range(kmax + 1 - k0):
            for l in range(d3 + 1):
                t_kl[k0 + k1][l] += su12[k0] * comb[k1 + l][k1] * c24_base[k1 + l]
    KN = [[[mp.mpc(0)] * (d2 + 1) for _ in range(d3 + 1)] for _ in range(d1 + 1)]
    for i0 in range(d1 + 1):
        s_i0 = su1_02[i0]
        for k in range(kmax + 1 - i0):
            i_tot = i0 + k
            for l0 in range(d3 + 1):
                w = s_i0 * t_kl[k][l0]
                if not w:
                    continue
                for l1 in range(d3 + 1 - l0):
                    row_u3 = u3_part[l1]
                    tgt = KN[i_tot][l0 + l1]
                    for j in range(d2 + 1 - k):
                        tgt[j + k] += w * row_u3[j]

    AL = {a: bg_ym_mp([1] + list(a) + [3, 5], hels, lams, tlams) for a in perms}
    coeff = mp.mpc(0)
    for b in perms:
        nb = sum(AL[a] * s_klt_kernel(a, b, s_fn, base_leg=1, cmp="<") for a in perms)
        dot_b = sum(val * KN[ri][rl][rj] for ri, rl, rj, val in pt_sparse[b])
        coeff += nb * dot_b

    ang0_P_3 = mp.sqrt(n_val) * (lams[0][0] * tlams[3][0] + lams[0][1] * tlams[3][1])
    w22 = ((1 + z_val) / 2) ** 2
    u_ph = (
        (ang_mp(lams[1], lams[2]) ** 4 / (mp.mpf(m1_val) ** 2))
        * (sq_br(tlams[4], tlams[5]) ** 4 / (mp.mpf(m2_val) ** 2))
        * (ang0_P_3 ** 4 / ((mp.mpf(n_val - m1_val) ** 2) * (mp.mpf(n_val - m2_val) ** 2)))
    )
    return (coeff * coeff) / u_ph * w22


def _scalar_quadrature_12_45(m_val: int) -> List[Tuple[mp.mpf, int, mp.mpf]]:
    if m_val == 1:
        return [(mp.mpf("0.2"), 0, mp.mpf(1))]
    if m_val == 2:
        xs2 = [-1 / mp.sqrt(3), 1 / mp.sqrt(3)]
        return [(c, k, mp.mpf(1) / 6) for c in xs2 for k in range(3)]
    if m_val == 3:
        xs3 = [-mp.sqrt(mp.mpf(3) / 5), mp.mpf(0), mp.sqrt(mp.mpf(3) / 5)]
        ws3 = [mp.mpf(5) / 18, mp.mpf(8) / 18, mp.mpf(5) / 18]
        return [(c, k, w / 5) for c, w in zip(xs3, ws3) for k in range(5)]
    raise ValueError(f"Unsupported m_val={m_val}")


def eval_6pt_vs_scalar_proj(
    n_val: int,
    m1_val: int,
    m2_val: int,
    z_val: mp.mpf,
    pre: Optional[Tuple[Any, Any, Any]] = None,
) -> mp.mpf:
    """Exact J_{12}=0, J_{45}=0 scalar-projected Type II VS triple-pole residue R_{m1+1, m2+1}(n, z)."""
    if pre is None:
        pre = precompute_pt_basis_6pt(m1_val, n_val, m2_val)
    p1 = 1 if m1_val == 1 else (3 if m1_val == 2 else 5)
    p2 = 1 if m2_val == 1 else (3 if m2_val == 2 else 5)
    q1 = _scalar_quadrature_12_45(m1_val)
    q2 = _scalar_quadrature_12_45(m2_val)
    seen = set()
    tot = mp.mpf(0)
    for c1, k1, w1 in q1:
        for c2, k2, w2 in q2:
            if (c1, k1, c2, k2) in seen:
                continue
            k1_conj = (-k1) % p1
            k2_conj = (-k2) % p2
            pair = (c1, k1_conj, c2, k2_conj)
            ph1 = mp.mpf("0.5") if m1_val == 1 else (2 * mp.pi * k1 / p1)
            ph2 = mp.mpf("1.1") if m2_val == 1 else (2 * mp.pi * k2 / p2)
            can_conj = m1_val >= 2 and m2_val >= 2 and pair != (c1, k1, c2, k2)
            val = mp.re(eval_6pt_vs_triple_point(n_val, m1_val, m2_val, z_val, c1, ph1, c2, ph2, pre))
            if can_conj:
                seen.add((c1, k1, c2, k2))
                seen.add(pair)
                tot += 2 * w1 * w2 * val
            else:
                seen.add((c1, k1, c2, k2))
                tot += w1 * w2 * val
    return tot


def eval_3cluster_6pt_vs_point(
    n1: int,
    n2: int,
    n3: int,
    c01: mp.mpf,
    p01: mp.mpf,
    c23: mp.mpf,
    p23: mp.mpf,
    c45: mp.mpf,
    p45: mp.mpf,
) -> mp.mpc:
    """Evaluate exact 6-pt Type II VS triple-pole (s_{01}=n1, s_{23}=n2, s_{45}=n3) on MHV 0^-1^-2^+3^+4^+5^+."""
    n1f, n2f, n3f = mp.mpf(n1), mp.mpf(n2), mp.mpf(n3)
    sn3 = mp.sqrt(n3f)
    E01 = (n3f + n1f - n2f) / (2 * sn3)
    E23 = (n3f + n2f - n1f) / (2 * sn3)
    lam = n1f * n1f + n2f * n2f + n3f * n3f - 2 * (n1f * n2f + n2f * n3f + n3f * n1f)
    pcm = mp.sqrt(mp.mpc(lam)) / (2 * sn3)

    def split_pair(P_en: mp.mpc, P_pz: mp.mpc, m2: mp.mpf, cth: mp.mpf, phi: mp.mpf) -> Tuple[List[mp.mpc], List[mp.mpc]]:
        rm = mp.sqrt(m2)
        gam = P_en / rm
        bgam = P_pz / rm
        hr = rm / 2
        sth = mp.sqrt(1 - cth * cth)
        qz = hr * cth
        Ea = gam * hr + bgam * qz
        pza = bgam * hr + gam * qz
        Eb = gam * hr - bgam * qz
        pzb = bgam * hr - gam * qz
        px = hr * sth * mp.cos(phi)
        py = hr * sth * mp.sin(phi)
        return [Ea, px, py, pza], [Eb, -px, -py, pzb]

    p0, p1 = split_pair(E01, pcm, n1f, c01, p01)
    p2, p3 = split_pair(E23, -pcm, n2f, c23, p23)
    q4, q5 = split_pair(sn3, mp.mpc(0), n3f, c45, p45)
    p4 = [-x for x in q4]
    p5 = [-x for x in q5]
    ps = [p0, p1, p2, p3, p4, p5]
    sp = [spinor_mp(p) for p in ps]
    lams = [x[0] for x in sp]
    tlams = [x[1] for x in sp]
    smat = [[s_ij(lams, tlams, i, j) if i < j else mp.mpc(0) for j in range(6)] for i in range(6)]
    for i in range(6):
        for j in range(i):
            smat[i][j] = smat[j][i]

    def s_fn(i: int, j: int) -> mp.mpc:
        return smat[i][j]

    d1, d2, d3 = n1, n2, n3
    D = d1 + d2 + d3 + 1

    def poly3_mul(A: Any, B: Any) -> Any:
        C = [[[mp.mpc(0)] * (d3 + 1) for _ in range(d2 + 1)] for _ in range(d1 + 1)]
        for i1 in range(d1 + 1):
            for j1 in range(d2 + 1):
                for k1 in range(d3 + 1):
                    va = A[i1][j1][k1]
                    if not va:
                        continue
                    for i2 in range(d1 + 1 - i1):
                        for j2 in range(d2 + 1 - j1):
                            for k2 in range(d3 + 1 - k1):
                                C[i1 + i2][j1 + j2][k1 + k2] += va * B[i2][j2][k2]
        return C

    def inv_lin(c0: mp.mpc, a1: mp.mpc, a2: mp.mpc, a3: mp.mpc) -> Any:
        X = [[[mp.mpc(0)] * (d3 + 1) for _ in range(d2 + 1)] for _ in range(d1 + 1)]
        if d1 >= 1:
            X[1][0][0] = -a1 / c0
        if d2 >= 1:
            X[0][1][0] = -a2 / c0
        if d3 >= 1:
            X[0][0][1] = -a3 / c0
        res = [[[mp.mpc(0)] * (d3 + 1) for _ in range(d2 + 1)] for _ in range(d1 + 1)]
        cur = [[[mp.mpc(0)] * (d3 + 1) for _ in range(d2 + 1)] for _ in range(d1 + 1)]
        cur[0][0][0] = 1 / c0
        res[0][0][0] = 1 / c0
        for _ in range(1, D + 1):
            cur = poly3_mul(cur, X)
            any_nz = False
            for i in range(d1 + 1):
                for j in range(d2 + 1):
                    for l in range(d3 + 1):
                        v = cur[i][j][l]
                        if v:
                            res[i][j][l] += v
                            any_nz = True
            if not any_nz:
                break
        return res

    def pow_lin(c0: mp.mpc, a1: mp.mpc, a2: mp.mpc, a3: mp.mpc, alpha: mp.mpc) -> Any:
        X = [[[mp.mpc(0)] * (d3 + 1) for _ in range(d2 + 1)] for _ in range(d1 + 1)]
        if d1 >= 1:
            X[1][0][0] = a1 / c0
        if d2 >= 1:
            X[0][1][0] = a2 / c0
        if d3 >= 1:
            X[0][0][1] = a3 / c0
        res = [[[mp.mpc(0)] * (d3 + 1) for _ in range(d2 + 1)] for _ in range(d1 + 1)]
        cur = [[[mp.mpc(0)] * (d3 + 1) for _ in range(d2 + 1)] for _ in range(d1 + 1)]
        base = c0 ** alpha
        cur[0][0][0] = base
        res[0][0][0] = base
        if alpha == 0:
            return res
        for k in range(1, D + 1):
            cur = poly3_mul(cur, X)
            fac = (alpha - (k - 1)) / k
            any_nz = False
            for i in range(d1 + 1):
                for j in range(d2 + 1):
                    for l in range(d3 + 1):
                        v = cur[i][j][l] * fac
                        cur[i][j][l] = v
                        if v:
                            res[i][j][l] += v
                            any_nz = True
            if not any_nz:
                break
        return res

    lin_pairs = [
        (0, 2, mp.mpf(1), 0, 0, 0),
        (0, 3, mp.mpf(1), 0, 1, 0),
        (0, 4, mp.mpf(1), 0, 0, 0),
        (0, 5, mp.mpf(1), 0, 0, -1),
        (1, 2, mp.mpf(1), -1, 0, 0),
        (1, 3, mp.mpf(1), -1, 1, 0),
        (1, 4, mp.mpf(1), 1, 0, 0),
        (1, 5, mp.mpf(1), 1, 0, -1),
        (2, 4, mp.mpf(2), 0, 0, 0),
        (2, 5, mp.mpf(2), 0, 0, -1),
        (3, 4, mp.mpf(2), 0, 1, 0),
        (3, 5, mp.mpf(2), 0, 1, -1),
    ]
    KN = [[[mp.mpc(0)] * (d3 + 1) for _ in range(d2 + 1)] for _ in range(d1 + 1)]
    KN[0][0][0] = mp.mpc(1)
    for i, j, c0, a1, a2, a3 in lin_pairs:
        if c0 == 1 and a1 == 0 and a2 == 0 and a3 == 0:
            continue
        KN = poly3_mul(KN, pow_lin(c0, mp.mpf(a1), mp.mpf(a2), mp.mpf(a3), -s_fn(i, j)))

    z_lin = {
        0: (mp.mpf(0), 0, 0, 0),
        1: (mp.mpf(0), 1, 0, 0),
        2: (mp.mpf(1), 0, 0, 0),
        3: (mp.mpf(1), 0, 1, 0),
        4: (mp.mpf(-1), 0, 0, 0),
        5: (mp.mpf(-1), 0, 0, 1),
    }

    def inv_diff_3(a: int, b: int) -> Tuple[int, int, int, Any]:
        c0 = z_lin[a][0] - z_lin[b][0]
        a1 = z_lin[a][1] - z_lin[b][1]
        a2 = z_lin[a][2] - z_lin[b][2]
        a3 = z_lin[a][3] - z_lin[b][3]
        if (a, b) in [(0, 1), (1, 0)]:
            res = [[[mp.mpc(0)] * (d3 + 1) for _ in range(d2 + 1)] for _ in range(d1 + 1)]
            res[0][0][0] = mp.mpc(-1 if a == 0 else 1)
            return -1, 0, 0, res
        if (a, b) in [(2, 3), (3, 2)]:
            res = [[[mp.mpc(0)] * (d3 + 1) for _ in range(d2 + 1)] for _ in range(d1 + 1)]
            res[0][0][0] = mp.mpc(-1 if a == 2 else 1)
            return 0, -1, 0, res
        if (a, b) in [(4, 5), (5, 4)]:
            res = [[[mp.mpc(0)] * (d3 + 1) for _ in range(d2 + 1)] for _ in range(d1 + 1)]
            res[0][0][0] = mp.mpc(-1 if a == 4 else 1)
            return 0, 0, -1, res
        return 0, 0, 0, inv_lin(c0, mp.mpf(a1), mp.mpf(a2), mp.mpf(a3))

    perms = list(itertools.permutations([1, 3, 5]))
    AL = {a: parke_taylor_mhv([0] + list(a) + [4, 2], (0, 1), lams) for a in perms}
    Itot = [[[mp.mpc(0)] * (d3 + 1) for _ in range(d2 + 1)] for _ in range(d1 + 1)]
    for b in perms:
        nb = sum(AL[a] * s_klt_kernel(a, b, s_fn, base_leg=0, cmp="<") for a in perms)
        cyc = [0] + list(b) + [2, 4]
        p1_s, p2_s, p3_s = 1, 1, 1
        poly_pt = [[[mp.mpc(0)] * (d3 + 1) for _ in range(d2 + 1)] for _ in range(d1 + 1)]
        poly_pt[0][0][0] = mp.mpc(2) * nb
        for idx in range(6):
            dp1, dp2, dp3, dser = inv_diff_3(cyc[idx], cyc[(idx + 1) % 6])
            p1_s += dp1
            p2_s += dp2
            p3_s += dp3
            if dp1 == 0 and dp2 == 0 and dp3 == 0:
                poly_pt = poly3_mul(poly_pt, dser)
            elif dser[0][0][0] != 1:
                for i in range(d1 + 1):
                    for j in range(d2 + 1):
                        for l in range(d3 + 1):
                            poly_pt[i][j][l] *= dser[0][0][0]
        for i in range(d1 + 1 - p1_s):
            for j in range(d2 + 1 - p2_s):
                for l in range(d3 + 1 - p3_s):
                    Itot[i + p1_s][j + p2_s][l + p3_s] += poly_pt[i][j][l]

    Itot_KN = poly3_mul(Itot, KN)
    coeff = Itot_KN[n1][n2][n3]
    ph = (ang_mp(lams[0], lams[1]) ** 4) * (sq_br(tlams[2], tlams[3]) ** 4) * (sq_br(tlams[4], tlams[5]) ** 4)
    return (coeff * coeff) / ph


def eval_6pt_het_triple_point(
    n_val: int,
    m1_val: int,
    m2_val: int,
    z_val: mp.mpf,
    c12: mp.mpf,
    ph12: mp.mpf,
    c45: mp.mpf,
    ph45: mp.mpf,
    pre: Tuple[Any, Any, Any],
) -> mp.mpc:
    """Exact phase-stripped NMHV (0^- 1^- 2^- 3^+ 4^+ 5^+) Heterotic KLT triple-pole integrand."""
    perms, comb, pt_sparse = pre
    d1, d2, d3 = m1_val, n_val, m2_val
    ps = build_6pt_triple_kin(n_val, m1_val, m2_val, z_val, c12, ph12, c45, ph45)
    sp = [spinor_mp(p) for p in ps]
    lams = [x[0] for x in sp]
    tlams = [x[1] for x in sp]
    smat = [[s_ij(lams, tlams, i, j) if i < j else mp.mpc(0) for j in range(6)] for i in range(6)]
    for i in range(6):
        for j in range(i):
            smat[i][j] = smat[j][i]

    def s_fn(i: int, j: int) -> mp.mpc:
        return smat[i][j]

    hels = [-1, -1, -1, +1, +1, +1]
    D1, D2, D3 = d1 + 1, d2 + 1, d3 + 1
    kmax_b = min(D1, D2)
    cmax_b = D1 + D2 + D3 + 2
    comb_b = [[mp.mpf(1)] * (cmax_b + 1) for _ in range(cmax_b + 1)]
    for a in range(1, cmax_b + 1):
        for b in range(1, a):
            comb_b[a][b] = comb_b[a - 1][b - 1] + comb_b[a - 1][b]

    su1_02 = _binom_1m_series(-smat[0][2], D1)
    su3_14 = _binom_1m_series(-smat[1][4], D3)
    c04 = _binom_1m_series(-smat[0][4], D3)
    u3_part = [[mp.mpc(0)] * (D2 + 1) for _ in range(D3 + 1)]
    for l0 in range(D3 + 1):
        u2_ser = _binom_1m_series(-smat[0][5] - smat[0][4] - l0, D2)
        c_l0 = c04[l0]
        for l1 in range(D3 + 1 - l0):
            w = c_l0 * su3_14[l1]
            row = u3_part[l0 + l1]
            for j in range(D2 + 1):
                row[j] += w * u2_ser[j]
    su12 = _binom_1m_series(-smat[2][5], kmax_b)
    c24_base = _binom_1m_series(-smat[2][4], kmax_b + D3)
    t_kl = [[mp.mpc(0)] * (D3 + 1) for _ in range(kmax_b + 1)]
    for k0 in range(kmax_b + 1):
        for k1 in range(kmax_b + 1 - k0):
            for l in range(D3 + 1):
                t_kl[k0 + k1][l] += su12[k0] * comb_b[k1 + l][k1] * c24_base[k1 + l]
    KN_ext = [[[mp.mpc(0)] * (D2 + 1) for _ in range(D3 + 1)] for _ in range(D1 + 1)]
    for i0 in range(D1 + 1):
        s_i0 = su1_02[i0]
        for k in range(kmax_b + 1 - i0):
            i_tot = i0 + k
            for l0 in range(D3 + 1):
                w = s_i0 * t_kl[k][l0]
                if not w:
                    continue
                for l1 in range(D3 + 1 - l0):
                    row_u3 = u3_part[l1]
                    tgt = KN_ext[i_tot][l0 + l1]
                    for j in range(D2 + 1 - k):
                        tgt[j + k] += w * row_u3[j]

    AL = {a: bg_ym_mp([1] + list(a) + [3, 5], hels, lams, tlams) for a in perms}
    coeff_sup = mp.mpc(0)
    for b in perms:
        nb = sum(AL[a] * s_klt_kernel(a, b, s_fn, base_leg=1, cmp="<") for a in perms)
        dot_b = sum(val * KN_ext[ri][rl][rj] for ri, rl, rj, val in pt_sparse[b])
        coeff_sup += nb * dot_b

    ks = [vec_from_spinors(lams[i], tlams[i]) for i in range(6)]
    es = [pol_vec_mp(i, hels[i], lams, tlams, lams[0], tlams[5]) for i in range(6)]

    def pmul(A: Any, B: Any) -> Any:
        C = [[[mp.mpc(0)] * (D2 + 1) for _ in range(D3 + 1)] for _ in range(D1 + 1)]
        for i1 in range(D1 + 1):
            for l1 in range(D3 + 1):
                for j1 in range(D2 + 1):
                    v = A[i1][l1][j1]
                    if not v:
                        continue
                    for i2 in range(D1 + 1 - i1):
                        for l2 in range(D3 + 1 - l1):
                            for j2 in range(D2 + 1 - j1):
                                C[i1 + i2][l1 + l2][j1 + j2] += v * B[i2][l2][j2]
        return C

    def make_inv_ij(i: int, j: int) -> Tuple[int, int, int, Any]:
        if i > j:
            p1, p3, p2, arr = make_inv_ij(j, i)
            out = [[[-arr[a][b][c] for c in range(D2 + 1)] for b in range(D3 + 1)] for a in range(D1 + 1)]
            return p1, p3, p2, out
        arr = [[[mp.mpc(0)] * (D2 + 1) for _ in range(D3 + 1)] for _ in range(D1 + 1)]
        if (i, j) == (1, 2):
            arr[0][0][0] = mp.mpc(-1)
            return -1, 0, -1, arr
        if (i, j) == (0, 1):
            arr[0][0][0] = mp.mpc(1)
            return 0, 0, -1, arr
        if (i, j) == (0, 2):
            for a in range(D1 + 1):
                arr[a][0][0] = mp.mpc(1)
            return 0, 0, -1, arr
        if (i, j) == (1, 4):
            for b in range(D3 + 1):
                arr[0][b][0] = mp.mpc(-1)
            return 0, 0, 0, arr
        if (i, j) == (1, 5):
            arr[0][0][0] = mp.mpc(-1)
            return 0, 0, 0, arr
        if (i, j) == (2, 4):
            for b in range(D3 + 1):
                for k in range(kmax_b + 1):
                    arr[k][b][k] = -comb_b[b + k][k]
            return 0, 0, 0, arr
        if (i, j) == (2, 5):
            for k in range(kmax_b + 1):
                arr[k][0][k] = mp.mpc(-1)
            return 0, 0, 0, arr
        if (i, j) == (0, 4):
            for b in range(D3 + 1):
                for c in range(D2 + 1):
                    arr[0][b][c] = -comb_b[b + c][b]
            return 0, 0, 0, arr
        if (i, j) == (0, 5):
            for c in range(D2 + 1):
                arr[0][0][c] = mp.mpc(-1)
            return 0, 0, 0, arr
        if (i, j) == (4, 5):
            arr[0][0][0] = mp.mpc(-1)
            return 0, -1, 0, arr
        raise ValueError((i, j))

    def build_C_shifted(idx: int) -> Tuple[int, int, int, Any]:
        sh = {0: (0, 0, -1), 1: (-1, 0, -1), 2: (-1, 0, -1), 4: (0, -1, 0), 5: (0, -1, 0), 3: (0, 0, 0)}[idx]
        acc = [[[mp.mpc(0)] * (D2 + 1) for _ in range(D3 + 1)] for _ in range(D1 + 1)]
        if idx == 3:
            acc[0][0][0] += 2 * (md(ks[4], es[3]) + md(ks[5], es[3]))
            if D3 >= 1:
                acc[0][1][0] += -2 * md(ks[4], es[3])
            if D2 >= 1:
                acc[0][0][1] += 2 * md(ks[0], es[3])
            if D1 >= 1 and D2 >= 1:
                acc[1][0][1] += 2 * md(ks[2], es[3])
            return 0, 0, 0, acc
        for j in (0, 1, 2, 4, 5):
            if j == idx:
                continue
            coef = 2 * md(ks[j], es[idx])
            if not coef:
                continue
            p1, p3, p2, arr = make_inv_ij(idx, j)
            dp1, dp3, dp2 = p1 - sh[0], p3 - sh[1], p2 - sh[2]
            for a in range(D1 + 1 - dp1):
                for b in range(D3 + 1 - dp3):
                    for c in range(D2 + 1 - dp2):
                        acc[a + dp1][b + dp3][c + dp2] += coef * arr[a][b][c]
        return sh[0], sh[1], sh[2], acc

    Cs = {i: build_C_shifted(i) for i in range(6)}

    def build_W_shifted(i: int, j: int) -> Tuple[int, int, int, Any]:
        coef = -2 * md(es[i], es[j])
        if j == 3:
            acc = [[[mp.mpc(0)] * (D2 + 1) for _ in range(D3 + 1)] for _ in range(D1 + 1)]
            acc[0][0][0] = coef
            return 0, 0, 0, acc
        p1, p3, p2, arr = make_inv_ij(i, j)
        sq = pmul(arr, arr)
        for a in range(D1 + 1):
            for b in range(D3 + 1):
                for c in range(D2 + 1):
                    sq[a][b][c] *= coef
        return 2 * p1, 2 * p3, 2 * p2, sq

    Ws = {
        (1, 3): build_W_shifted(1, 3),
        (1, 4): build_W_shifted(1, 4),
        (2, 3): build_W_shifted(2, 3),
        (2, 4): build_W_shifted(2, 4),
    }

    I_bos_ext = [[[mp.mpc(0)] * (D2 + 1) for _ in range(D3 + 1)] for _ in range(D1 + 1)]

    def add_prod(factors: Sequence[Tuple[int, int, int, Any]]) -> None:
        p1 = 2 + sum(f[0] for f in factors)
        p3 = 2 + sum(f[1] for f in factors)
        p2 = 3 + sum(f[2] for f in factors)
        cur = factors[0][3]
        for f in factors[1:]:
            cur = pmul(cur, f[3])
        for a in range(D1 + 1 - p1):
            for b in range(D3 + 1 - p3):
                for c in range(D2 + 1 - p2):
                    I_bos_ext[a + p1][b + p3][c + p2] += cur[a][b][c]

    add_prod([Cs[0], Cs[1], Cs[2], Cs[3], Cs[4], Cs[5]])
    add_prod([Ws[(1, 3)], Cs[0], Cs[2], Cs[4], Cs[5]])
    add_prod([Ws[(1, 4)], Cs[0], Cs[2], Cs[3], Cs[5]])
    add_prod([Ws[(2, 3)], Cs[0], Cs[1], Cs[4], Cs[5]])
    add_prod([Ws[(2, 4)], Cs[0], Cs[1], Cs[3], Cs[5]])
    add_prod([Ws[(1, 3)], Ws[(2, 4)], Cs[0], Cs[5]])
    add_prod([Ws[(1, 4)], Ws[(2, 3)], Cs[0], Cs[5]])

    coeff_bos = mp.mpc(0)
    for a in range(D1 + 1):
        for b in range(D3 + 1):
            row_b = I_bos_ext[a][b]
            row_kn = KN_ext[D1 - a][D3 - b]
            for c in range(D2 + 1):
                v = row_b[c]
                if v:
                    coeff_bos += v * row_kn[D2 - c]

    # Exact relative normalization factor vs superstring verified at 4pt (4) and 6pt tree residue
    ang0_P_3 = mp.sqrt(n_val) * (lams[0][0] * tlams[3][0] + lams[0][1] * tlams[3][1])
    w22 = ((1 + z_val) / 2) ** 2
    u_ph = (
        (ang_mp(lams[1], lams[2]) ** 4 / (mp.mpf(m1_val) ** 2))
        * (sq_br(tlams[4], tlams[5]) ** 4 / (mp.mpf(m2_val) ** 2))
        * (ang0_P_3 ** 4 / ((mp.mpf(n_val - m1_val) ** 2) * (mp.mpf(n_val - m2_val) ** 2)))
    )
    return 8 * (coeff_sup * coeff_bos) / u_ph * w22


def _make_5pt_ps_nm(n_val: int, m_val: int, z_val: mp.mpf, c34: mp.mpf, ph34: mp.mpf) -> List[List[mp.mpf]]:
    n = mp.mpf(n_val)
    m = mp.mpf(m_val)
    z = mp.mpf(z_val)
    sn = mp.sqrt(n)
    sth = mp.sqrt(1 - z * z)
    p0 = [sn / 2, mp.mpf(0), mp.mpf(0), sn / 2]
    p1 = [sn / 2, mp.mpf(0), mp.mpf(0), -sn / 2]
    E2 = (n - m) / (2 * sn)
    E34 = (n + m) / (2 * sn)
    p2 = [-E2, -E2 * sth, mp.mpf(0), -E2 * z]
    hr = mp.sqrt(m) / 2
    s34 = mp.sqrt(1 - c34 * c34)
    gam = E34 / mp.sqrt(m)
    bgam = E2 / mp.sqrt(m)
    qz = hr * c34
    E3p = gam * hr + bgam * qz
    p3p = bgam * hr + gam * qz
    qx = hr * s34 * mp.cos(ph34)
    qy = hr * s34 * mp.sin(ph34)
    p3 = [-E3p, -(p3p * (-sth) + qx * z), -qy, -(p3p * (-z) + qx * (-sth))]
    E4p = gam * hr - bgam * qz
    p4p = bgam * hr - gam * qz
    p4 = [-E4p, -(p4p * (-sth) - qx * z), qy, -(p4p * (-z) - qx * (-sth))]
    return [p0, p1, p2, p3, p4]


def eval_5pt_r1m_over_1mz2(n_val: int, m_val: int, z_val: mp.mpf) -> mp.mpf:
    """Exact 5-pt J_{45}=0 residue R_{1, m+1}(n, z) / (1 - z^2) for m >= 1."""
    if m_val == 1:
        pts = [(mp.mpf("0.2"), mp.mpf("0.5"), mp.mpf(1))]
    elif m_val == 2:
        xs2 = [-1 / mp.sqrt(3), 1 / mp.sqrt(3)]
        phis3 = [2 * mp.pi * k / 3 for k in range(3)]
        pts = [(c, p, mp.mpf(1) / 6) for c in xs2 for p in phis3]
    elif m_val == 3:
        s30 = mp.sqrt(30)
        r1 = mp.sqrt((15 - 2 * s30) / 35)
        r2 = mp.sqrt((15 + 2 * s30) / 35)
        xs_q = [-r2, -r1, r1, r2]
        w1 = (18 + s30) / 72
        w2 = (18 - s30) / 72
        ws_q = [w2, w1, w1, w2]
        ph0 = mp.mpf("0.173109")
        phis5 = [ph0 + 2 * mp.pi * k / 5 for k in range(5)]
        pts = [(c, p, w / 5) for c, w in zip(xs_q, ws_q) for p in phis5]
    else:
        raise ValueError(f"Unsupported m_val={m_val}")

    tot = mp.mpc(0)
    for c34, ph34, w in pts:
        ps = _make_5pt_ps_nm(n_val, m_val, z_val, c34, ph34)
        sp_ = [spinor_mp(p) for p in ps]
        ls = [x[0] for x in sp_]
        tl = [x[1] for x in sp_]
        raw = c5.res_M5_VS_dp_s12_n_s45_m(ps, n_val, m_val)
        fac = (
            (ang_mp(ls[0], ls[1]) ** 4)
            * (sq_br(tl[3], tl[4]) ** 4)
            * ((sq_br(tl[2], tl[0]) * sq_br(tl[2], tl[1]) / sq_br(tl[0], tl[1])) ** 2)
        )
        tot += w * (raw / fac)
    scale = (mp.mpf(n_val) / 4) * (mp.mpf(m_val) ** 2) * (mp.mpf(n_val - m_val) ** 2)
    return mp.re(tot) * scale


def _cheb_nodes_mp(k: int) -> List[mp.mpf]:
    return [mp.cos(mp.pi * (2 * j + 1) / (2 * k)) for j in range(k)]


def _barycentric_weights(xs: Sequence[mp.mpf]) -> List[mp.mpf]:
    k = len(xs)
    ws = []
    for j in range(k):
        prod = mp.mpf(1)
        for m in range(k):
            if m != j:
                prod *= xs[j] - xs[m]
        ws.append(1 / prod)
    return ws


def barycentric_eval_mp(xs: Sequence[mp.mpf], ys: Sequence[mp.mpf], ws: Sequence[mp.mpf], x: mp.mpf) -> mp.mpf:
    num = mp.mpf(0)
    den = mp.mpf(0)
    for xj, yj, wj in zip(xs, ys, ws):
        diff = x - xj
        if abs(diff) < mp.mpf(10) ** (-(mp.mp.dps - 5)):
            return yj
        t = wj / diff
        num += t * yj
        den += t
    return num / den


def _worker_vs_point(args: Tuple[str, int, int, int, str, int]) -> Tuple[str, int, int, int, str, str]:
    kind, n_val, m1, m2, z_str, dps_work = args
    with mp.workdps(dps_work):
        z = mp.mpf(z_str)
        if kind == "6pt":
            pre = precompute_pt_basis_6pt(m1, n_val, m2)
            val = eval_6pt_vs_scalar_proj(n_val, m1, m2, z, pre=pre) / (((1 + z) / 2) ** 2)
        elif kind == "5pt":
            val = eval_5pt_r1m_over_1mz2(n_val, m2, z)
        else:
            raise ValueError(kind)
        return kind, n_val, m1, m2, z_str, mp.nstr(val, dps_work - 2)


def compute_or_load_vs_3x3_4x4_cache(
    n_max_3x3: int = 16,
    n_max_4x4: int = 5,
    dps: int = 115,
    cache_path: Optional[str] = None,
) -> Dict[str, Any]:
    """Compute or load 110+-digit Chebyshev node tables for R23, R33 (n<=n_max_3x3) and R14..R44 (n<=n_max_4x4)."""
    if cache_path is None:
        cache_path = os.path.join(_THIS_DIR, "cache_vs_6pt_110dps.json")
    data: Dict[str, Any] = {"dps": dps, "3x3": {}, "4x4": {}}
    if os.path.exists(cache_path):
        with open(cache_path, "r") as f:
            loaded = json.load(f)
        if loaded.get("dps", 0) >= dps:
            data = loaded

    with mp.workdps(dps):
        tasks: List[Tuple[str, int, int, int, str, int]] = []
        # Queue missing 3x3 entries (R23=(1,2), R33=(2,2)) for n=3..n_max_3x3
        for n in range(3, n_max_3x3 + 1):
            ns = str(n)
            k = 2 * n - 3
            nodes = _cheb_nodes_mp(k)
            z_strs = [mp.nstr(z, dps - 2) for z in nodes] + ["0.37"]
            if ns not in data["3x3"]:
                data["3x3"][ns] = {"k": k, "z_cheb": z_strs[:-1], "z_oos": "0.37", "R23": None, "R33": None}
            for m1, m2, key in [(1, 2, "R23"), (2, 2, "R33")]:
                if data["3x3"][ns].get(key) is None:
                    for zs in z_strs:
                        tasks.append(("6pt", n, m1, m2, zs, dps))

        # Queue missing 4x4 entries (R14 (5pt m=3), R24=(1,3), R34=(2,3), R44=(3,3)) for n=4..n_max_4x4
        for n in range(4, n_max_4x4 + 1):
            ns = str(n)
            k = 2 * n - 3
            nodes = _cheb_nodes_mp(k)
            z_strs = [mp.nstr(z, dps - 2) for z in nodes] + ["0.37"]
            if ns not in data["4x4"]:
                data["4x4"][ns] = {"k": k, "z_cheb": z_strs[:-1], "z_oos": "0.37", "R14": None, "R24": None, "R34": None, "R44": None}
            if data["4x4"][ns].get("R14") is None:
                for zs in z_strs:
                    tasks.append(("5pt", n, 0, 3, zs, dps))
            for m1, m2, key in [(1, 3, "R24"), (2, 3, "R34"), (3, 3, "R44")]:
                if data["4x4"][ns].get(key) is None:
                    for zs in z_strs:
                        tasks.append(("6pt", n, m1, m2, zs, dps))

        if tasks:
            n_workers = min(12, max(1, (os.cpu_count() or 4) - 2))
            results: Dict[Tuple[str, int, int, int, str], str] = {}
            ctx = multiprocessing.get_context("fork")
            with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as ex:
                for kind, nv, m1, m2, zs, vstr in ex.map(_worker_vs_point, tasks):
                    results[(kind, nv, m1, m2, zs)] = vstr

            for n in range(3, n_max_3x3 + 1):
                ns = str(n)
                entry = data["3x3"][ns]
                z_cheb = entry["z_cheb"]
                xs_mp = [mp.mpf(s) for s in z_cheb]
                ws_mp = _barycentric_weights(xs_mp)
                for m1, m2, key in [(1, 2, "R23"), (2, 2, "R33")]:
                    if entry.get(key) is None:
                        vals = [results[("6pt", n, m1, m2, zs)] for zs in z_cheb]
                        oos_exact = mp.mpf(results[("6pt", n, m1, m2, "0.37")])
                        oos_interp = barycentric_eval_mp(xs_mp, [mp.mpf(v) for v in vals], ws_mp, mp.mpf("0.37"))
                        oos_err = abs(oos_exact - oos_interp) / max(mp.mpf(1), abs(oos_exact))
                        assert oos_err < mp.mpf("1e-100"), f"3x3 cache OOS err={oos_err} at n={n} {key}"
                        entry[key] = {"vals": vals, "oos_exact": mp.nstr(oos_exact, dps - 2), "oos_rel_err": float(oos_err)}

            for n in range(4, n_max_4x4 + 1):
                ns = str(n)
                entry = data["4x4"][ns]
                z_cheb = entry["z_cheb"]
                xs_mp = [mp.mpf(s) for s in z_cheb]
                ws_mp = _barycentric_weights(xs_mp)
                if entry.get("R14") is None:
                    vals = [results[("5pt", n, 0, 3, zs)] for zs in z_cheb]
                    oos_exact = mp.mpf(results[("5pt", n, 0, 3, "0.37")])
                    oos_interp = barycentric_eval_mp(xs_mp, [mp.mpf(v) for v in vals], ws_mp, mp.mpf("0.37"))
                    oos_err = abs(oos_exact - oos_interp) / max(mp.mpf(1), abs(oos_exact))
                    assert oos_err < mp.mpf("1e-100"), f"4x4 R14 OOS err={oos_err} at n={n}"
                    entry["R14"] = {"vals": vals, "oos_exact": mp.nstr(oos_exact, dps - 2), "oos_rel_err": float(oos_err)}
                for m1, m2, key in [(1, 3, "R24"), (2, 3, "R34"), (3, 3, "R44")]:
                    if entry.get(key) is None:
                        vals = [results[("6pt", n, m1, m2, zs)] for zs in z_cheb]
                        oos_exact = mp.mpf(results[("6pt", n, m1, m2, "0.37")])
                        oos_interp = barycentric_eval_mp(xs_mp, [mp.mpf(v) for v in vals], ws_mp, mp.mpf("0.37"))
                        oos_err = abs(oos_exact - oos_interp) / max(mp.mpf(1), abs(oos_exact))
                        assert oos_err < mp.mpf("1e-100"), f"4x4 cache OOS err={oos_err} at n={n} {key}"
                        entry[key] = {"vals": vals, "oos_exact": mp.nstr(oos_exact, dps - 2), "oos_rel_err": float(oos_err)}

            with open(cache_path, "w") as f:
                f.write(json.dumps(data, indent=2, allow_nan=False))
    return data


def build_vs_3x3_4x4_gram_matrices_mp(
    n_max_3x3: int = 16,
    n_max_4x4: int = 5,
    dps: int = 110,
    cache_path: Optional[str] = None,
) -> Dict[str, Any]:
    """Compute exact 110-digit 3x3 (n=3..n_max_3x3) and 4x4 (n=4..n_max_4x4) Type II VS Gram blocks."""
    cache = compute_or_load_vs_3x3_4x4_cache(n_max_3x3=n_max_3x3, n_max_4x4=n_max_4x4, dps=max(dps + 25, 135), cache_path=cache_path)
    with mp.workdps(dps):
        c5.load_gj_cache_disk(110)
        g2x2_list = c5.compute_vs_2x2_gram_table_mp(n_max_3x3, dps=dps)
        by_nJ = {(r["n"], r["J"]): r for r in g2x2_list}

        nq_use = 64  # Integrates polynomials of deg <= 2*64-1 = 127 exact (max deg at n=16 is 56!)
        xs04, ws04 = c5.get_gj_mp(nq_use, 0, 4, dps)
        xs22, ws22 = c5.get_gj_mp(nq_use, 2, 2, dps)
        deg_j_max = 2 * n_max_3x3
        jac04 = c5.jacobi_table_mp(deg_j_max, 0, 4, xs04, dps)
        jac22 = c5.jacobi_table_mp(deg_j_max, 2, 2, xs22, dps)
        nrm22_tab = {k: sum(ws22[i] * jac22[k][i] ** 2 for i in range(len(xs22))) for k in range(deg_j_max + 1)}

        def proj_d20_arr(vals_on_xs22: Sequence[mp.mpf], J: int) -> mp.mpf:
            k = J - 2
            val = sum(ws22[i] * vals_on_xs22[i] * jac22[k][i] for i in range(len(xs22)))
            return mp.sqrt(mp.mpf(2 * J + 1) / (2 * nrm22_tab[k])) * val

        def proj_d22_arr(vals_on_xs04: Sequence[mp.mpf], J: int) -> mp.mpf:
            k = J - 2
            norm = mp.mpf(32) / (2 * k + 5)
            return sum(ws04[i] * vals_on_xs04[i] * jac04[k][i] for i in range(len(xs04))) / norm

        blocks_3x3: List[Dict[str, Any]] = []
        blocks_4x4: List[Dict[str, Any]] = []
        for n in range(3, n_max_3x3 + 1):
            ns = str(n)
            e3 = cache["3x3"][ns]
            xs_c = [mp.mpf(s) for s in e3["z_cheb"]]
            ws_c = _barycentric_weights(xs_c)
            y23_c = [mp.mpf(s) for s in e3["R23"]["vals"]]
            y33_c = [mp.mpf(s) for s in e3["R33"]["vals"]]

            r22_04 = [eval_r22_nm_closed_mp(n, x) / (((1 + x) / 2) ** 2) for x in xs04]
            r23_04 = [barycentric_eval_mp(xs_c, y23_c, ws_c, x) for x in xs04]
            r33_04 = [barycentric_eval_mp(xs_c, y33_c, ws_c, x) for x in xs04]
            r13_22 = [eval_r13_closed_mp(n, x) / (1 - x * x) for x in xs22]
            r12_22 = [c5.vs_2x2_residues_closed(n, x)[1] / (1 - x * x) for x in xs22]

            if n <= n_max_4x4 and ns in cache["4x4"]:
                e4 = cache["4x4"][ns]
                xs_c4 = [mp.mpf(s) for s in e4["z_cheb"]]
                ws_c4 = _barycentric_weights(xs_c4)
                r14_22 = [barycentric_eval_mp(xs_c4, [mp.mpf(s) for s in e4["R14"]["vals"]], ws_c4, x) for x in xs22]
                r24_04 = [barycentric_eval_mp(xs_c4, [mp.mpf(s) for s in e4["R24"]["vals"]], ws_c4, x) for x in xs04]
                r34_04 = [barycentric_eval_mp(xs_c4, [mp.mpf(s) for s in e4["R34"]["vals"]], ws_c4, x) for x in xs04]
                r44_04 = [barycentric_eval_mp(xs_c4, [mp.mpf(s) for s in e4["R44"]["vals"]], ws_c4, x) for x in xs04]

            for J in range(2, 2 * n - 1, 2):
                r2 = by_nJ[(n, J)]
                g11, g12 = r2["G11"], r2["G12"]
                g12_chk = proj_d20_arr(r12_22, J)
                sgn12 = mp.sign(g12 / g12_chk)
                g22 = proj_d22_arr(r22_04, J)
                g23 = proj_d22_arr(r23_04, J)
                g33 = proj_d22_arr(r33_04, J)
                g13 = sgn12 * proj_d20_arr(r13_22, J)
                M3 = mp.matrix([[g11, g12, g13], [g12, g22, g23], [g13, g23, g33]])
                eigs3 = sorted([mp.re(x) for x in mp.eigsy(M3)[0]])
                blocks_3x3.append({
                    "n": n, "J": J, "G": M3, "eigs": eigs3,
                    "lmin": eigs3[0], "lmin_rel_G11": eigs3[0] / g11,
                })
                if n <= n_max_4x4 and ns in cache["4x4"]:
                    g14 = sgn12 * proj_d20_arr(r14_22, J)
                    g24 = proj_d22_arr(r24_04, J)
                    g34 = proj_d22_arr(r34_04, J)
                    g44 = proj_d22_arr(r44_04, J)
                    M4 = mp.matrix([
                        [g11, g12, g13, g14],
                        [g12, g22, g23, g24],
                        [g13, g23, g33, g34],
                        [g14, g24, g34, g44],
                    ])
                    eigs4 = sorted([mp.re(x) for x in mp.eigsy(M4)[0]])
                    blocks_4x4.append({
                        "n": n, "J": J, "G": M4, "eigs": eigs4,
                        "lmin": eigs4[0], "lmin_rel_G11": eigs4[0] / g11,
                    })
        return {"cache": cache, "blocks_2x2": g2x2_list, "blocks_3x3": blocks_3x3, "blocks_4x4": blocks_4x4}
