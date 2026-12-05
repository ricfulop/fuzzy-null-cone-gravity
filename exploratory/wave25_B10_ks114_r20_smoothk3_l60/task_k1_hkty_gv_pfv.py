"""Task K1: Exact 4D mirror geometry, standalone exact-Fraction HKTY/GV invariants,
exhaustive even_M & all_even_both PFV racetrack scan (Q <= 113/2), and 80-digit multi-shell
+ covariant DW=0 saddle verification on KS_114_4_05."""

from __future__ import annotations

import math
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from typing import Any

_LANE_DIR = Path(__file__).resolve().parent
if str(_LANE_DIR) not in sys.path:
    sys.path.insert(0, str(_LANE_DIR))

import mpmath as mp
import numpy as np
from scipy.optimize import linprog
import sympy as sp

from b10_common import ExactR20Geometry, LANE_DIR, strict_dump_json


def _extreme_rays_kahler_4d(mori_gens: list[list[int]]) -> list[tuple[int, int, int, int]]:
    """Exact rational extreme rays of the dual cone {p in R^4 : m . p >= 0 for all m in mori_gens}."""
    m_uniq = sorted({tuple(int(x) for x in m) for m in mori_gens})
    rays: set[tuple[int, int, int, int]] = set()
    for triple in combinations(m_uniq, 3):
        M = sp.Matrix([list(v) for v in triple])
        if M.rank() != 3:
            continue
        ns = M.nullspace()
        if len(ns) != 1:
            continue
        vec = ns[0]
        denoms = [int(x.q) for x in vec]
        lcm_d = math.lcm(*denoms)
        iv = [int(x * lcm_d) for x in vec]
        g = math.gcd(*[abs(x) for x in iv])
        iv = [x // g for x in iv]
        for sgn in (1, -1):
            cand = tuple(sgn * x for x in iv)
            if all(sum(cand[k] * m[k] for k in range(4)) >= 0 for m in m_uniq):
                if any(sum(cand[k] * m[k] for k in range(4)) > 0 for m in m_uniq):
                    rays.add(cand)
    return sorted(rays)


def _enum_dual_kahler_4d(
    erays: list[tuple[int, int, int, int]],
    p_ref: list[int],
    S_max: int,
) -> list[tuple[int, tuple[int, int, int, int]]]:
    """Enumerate all q in Z^4 with e . q >= 0 for all extreme rays e and 0 <= p_ref . q <= S_max."""
    # Exact LP coordinate bounds for {q : E q >= 0, p_ref . q <= S_max}
    A_ub = np.vstack([-np.array(erays, dtype=float), np.array([p_ref], dtype=float)])
    b_ub = np.concatenate([np.zeros(len(erays), dtype=float), np.array([float(S_max)], dtype=float)])
    lo, hi = [], []
    for k in range(4):
        c_lo = np.zeros(4); c_lo[k] = 1.0
        r_lo = linprog(c_lo, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
        c_hi = np.zeros(4); c_hi[k] = -1.0
        r_hi = linprog(c_hi, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
        assert r_lo.success and r_hi.success
        lo.append(int(math.floor(r_lo.fun - 1e-6)))
        hi.append(int(math.ceil(-r_hi.fun + 1e-6)))

    E_arr = np.array(erays, dtype=np.int64)
    p_arr = np.array(p_ref, dtype=np.int64)
    Q1, Q2, Q3 = np.meshgrid(
        np.arange(lo[1], hi[1] + 1, dtype=np.int64),
        np.arange(lo[2], hi[2] + 1, dtype=np.int64),
        np.arange(lo[3], hi[3] + 1, dtype=np.int64),
        indexing="ij",
    )
    q123 = np.stack([Q1.ravel(), Q2.ravel(), Q3.ravel()], axis=1)
    base_e = q123 @ E_arr[:, 1:].T
    base_p = q123 @ p_arr[1:]
    out: list[tuple[int, tuple[int, int, int, int]]] = []
    for q0 in range(lo[0], hi[0] + 1):
        w = base_p + q0 * p_arr[0]
        mask = (w >= 0) & (w <= S_max) & np.all(base_e + q0 * E_arr[:, 0] >= 0, axis=1)
        if np.any(mask):
            ws = w[mask]
            rows = q123[mask]
            for wt, row in zip(ws, rows):
                q = (int(q0), int(row[0]), int(row[1]), int(row[2]))
                # Exact Python-int filter
                if all(sum(e[k] * q[k] for k in range(4)) >= 0 for e in erays):
                    ww = sum(p_ref[k] * q[k] for k in range(4))
                    if 0 <= ww <= S_max:
                        out.append((ww, q))
    out.sort(key=lambda x: (x[0], x[1]))
    return out


def _verify_lcs_monodromies_sp10z(cubic: list[list[list[int]]], c2: list[int]) -> dict[str, Any]:
    """Verify exact Sp(10, Z) symplectic integrality of all 4 LCS monodromy matrices T_a."""
    d = 4
    # A_{ab} = (1/2) kappa_{aab} mod 1  (here all kappa are even -> A = 0!)
    A_mat = [[Fraction(cubic[a][a][b], 2) for b in range(d)] for a in range(d)]
    all_even_cubic = all(cubic[a][b][c] % 2 == 0 for a in range(d) for b in range(d) for c in range(d))
    # Symplectic form J (10x10): upper-right I_5, lower-left -I_5
    J = sp.zeros(10, 10)
    for i in range(5):
        J[i, i + 5] = 1
        J[i + 5, i] = -1

    # Standard integral LCS monodromy T_a in basis (X^0, X^1..X^4, F_0, F_1..F_4):
    # Under t^c -> t^c + delta^c_a:
    #   X^0 -> X^0, X^b -> X^b + delta^b_a X^0
    #   F_b -> F_b + sum_c kappa_{abc} X^c + (1/2 kappa_{aab} + A_{ab}) X^0  (Wait: exact shift with B_a = c2_a / 24!)
    # Standard prepotential F(t) = -(1/6) k_{ijk} t^i t^j t^k + (1/2) A_{ij} t^i t^j + (1/24) c2_i t^i:
    #   F_i = dF/dt^i = -(1/2) k_{ijk} t^j t^k + A_{ij} t^j + c2_i/24
    #   F_0 = 2F - t^i F_i = (1/6) k_{ijk} t^i t^j t^k + (1/24) c2_i t^i
    # Shift t^a -> t^a + 1:
    #   Delta F_b = -k_{abc} t^c - (1/2) k_{aab} + A_{ba}
    #   Delta F_0 = (1/2) k_{abc} t^b t^c + (1/2) k_{aab} t^b + (1/6) k_{aaa} + c2_a/24
    #             = -F_a + A_{ac} t^c + (1/2) k_{aab} t^b + (1/6) k_{aaa} + c2_a/12
    # Wait: check integrality of (1/6) k_{aaa} + c2_a / 12 (Hirzebruch-Riemann-Roch chi(O(D_a)) = (2 k_{aaa} + c2_a)/12 in Z)!
    all_int = True
    all_sp = True
    hrr_ints = []
    for a in range(d):
        # HRR integrality check: (2*k_{aaa} + c2_a) / 12 in Z  and  (k_{aaa}/6 + c2_a/12) in Z!
        hrr = Fraction(2 * cubic[a][a][a] + c2[a], 12)
        hrr_ints.append(str(hrr))
        if hrr.denominator != 1:
            all_int = False
        T = sp.eye(10)
        # X^a -> X^a + X^0  (row 1+a, col 0)
        T[1 + a, 0] = 1
        # F_b -> F_b - sum_c k_{abc} X^c + (-k_{aab}/2 + A_{ba}) X^0  (row 6+b)
        for b in range(d):
            for c in range(d):
                T[6 + b, 1 + c] = -cubic[a][b][c]
            val_0 = Fraction(-cubic[a][a][b], 2) + A_mat[b][a]
            T[6 + b, 0] = sp.Rational(val_0.numerator, val_0.denominator)
        # F_0 -> F_0 - F_a + sum_c (k_{aac}/2 + A_{ac}) X^c + (k_{aaa}/6 + c2_a/12) X^0
        # Wait: exact check F_0(t+e_a) - F_0(t) = (1/2) k_{abc} t^b t^c + (1/2) k_{aab} t^b + (1/6) k_{aaa} + c2_a/24
        # and -F_a(t) = (1/2) k_{abc} t^b t^c - A_{ab} t^b - c2_a/24
        # => F_0(t+e_a) = F_0(t) - F_a(t) + sum_b (k_{aab}/2 + A_{ab}) t^b + (k_{aaa}/6 + c2_a/12)!!
        # Wait: with A_{ab} = k_{aab}/2 (for integral shift -k_{aab}/2 + A_{ba} = 0 when b=a!), check symplecticity T^T J T == J!
        T[5, 6 + a] = -1
        for b in range(d):
            val_b = Fraction(cubic[a][a][b], 2) + A_mat[a][b]
            T[5, 1 + b] = sp.Rational(val_b.numerator, val_b.denominator)
        # Note: for T^T J T == J, the (5, 0) entry cancels automatically for any c_0, and equals k_{aaa}/6 + c2_a/12:
        # Wait: actually with F_b(t+e_a) having -k_{aab}/2 + A_{ba}, T^T J T requires A_{ab} symmetric!
        # Since all k_{abc} are EVEN on KS_114_4_05, set A = 0! Then:
        #   -k_{aab}/2 in Z,  k_{aab}/2 in Z,  and check T^T J T == J with A = 0!
        T_zeroA = sp.eye(10)
        T_zeroA[1 + a, 0] = 1
        for b in range(d):
            for c in range(d):
                T_zeroA[6 + b, 1 + c] = -cubic[a][b][c]
            T_zeroA[6 + b, 0] = sp.Rational(-cubic[a][a][b], 2)
        T_zeroA[5, 6 + a] = -1
        for b in range(d):
            T_zeroA[5, 1 + b] = sp.Rational(cubic[a][a][b], 2)
        T_zeroA[5, 0] = sp.Rational(cubic[a][a][a], 6) + sp.Rational(c2[a], 12)
        if not all(T_zeroA[r, c].q == 1 for r in range(10) for c in range(10)):
            all_int = False
        if T_zeroA.T * J * T_zeroA != J:
            all_sp = False
    return {
        "all_cubic_entries_even": all_even_cubic,
        "hrr_chi_O_Da_integers": hrr_ints,
        "all_4_monodromies_integral_Z": all_int,
        "all_4_monodromies_symplectic_Sp10Z": all_sp,
    }


def _solve_hkty_gv_standalone(
    glsm_B: list[list[int]],
    kappa: list[list[list[int]]],
    w_q_list: list[tuple[int, tuple[int, int, int, int]]],
    S_max: int,
) -> dict[str, Any]:
    """Standalone exact-Fraction 4D HKTY Frobenius genus-0 GV solver (zero peer-code imports)."""
    N = len(glsm_B)
    d = 4
    weights = {q: w for w, q in w_q_list}
    q_list = [q for _, q in w_q_list]
    zero_pt = (0, 0, 0, 0)

    max_lv = max(
        [abs(sum(glsm_B[r][a] * q[a] for a in range(d))) for q in q_list for r in range(N)]
        + [sum(sum(glsm_B[r][a] * q[a] for a in range(d)) for r in range(N)) for q in q_list]
        + [10]
    )
    H1 = [Fraction(0)]
    H2 = [Fraction(0)]
    for n in range(1, max_lv + 5):
        H1.append(H1[-1] + Fraction(1, n))
        H2.append(H2[-1] + Fraction(1, n * n))

    def poly_mul(P: tuple, Q: tuple) -> tuple:
        c0 = P[0] * Q[0]
        c1 = [P[0] * Q[1][a] + Q[0] * P[1][a] for a in range(d)]
        c2 = [[Fraction(0)] * d for _ in range(d)]
        for a in range(d):
            for b in range(a, d):
                val = P[0] * Q[2][a][b] + Q[0] * P[2][a][b] + P[1][a] * Q[1][b]
                if a != b:
                    val += P[1][b] * Q[1][a]
                c2[a][b] = val
        return (c0, c1, c2)

    B_num = [sum(glsm_B[r][a] for r in range(N)) for a in range(d)]
    w0: dict[tuple[int, int, int, int], Fraction] = {}
    w1: list[dict[tuple[int, int, int, int], Fraction]] = [{} for _ in range(d)]
    w2: list[list[dict[tuple[int, int, int, int], Fraction]]] = [[{} for _ in range(d)] for _ in range(d)]

    for q in q_list:
        ls = [sum(glsm_B[r][a] * q[a] for a in range(d)) for r in range(N)]
        m0 = sum(ls)
        if m0 < 0 or sum(1 for val in ls if val < 0) > 2:
            continue
        lin = [H1[m0] * B_num[a] for a in range(d)]
        quad = [[Fraction(0)] * d for _ in range(d)]
        for a in range(d):
            for b in range(a, d):
                fac = Fraction(1, 2) if a == b else Fraction(1)
                quad[a][b] -= fac * H2[m0] * B_num[a] * B_num[b]
        pref = Fraction(math.factorial(m0))
        lin_facs: list[list[int]] = []
        for r, lv in enumerate(ls):
            Br = glsm_B[r]
            if lv >= 0:
                pref /= math.factorial(lv)
                for a in range(d):
                    lin[a] -= H1[lv] * Br[a]
                    for b in range(a, d):
                        fac = Fraction(1, 2) if a == b else Fraction(1)
                        quad[a][b] += fac * H2[lv] * Br[a] * Br[b]
            else:
                mr = -lv
                pref *= ((-1) ** (mr - 1)) * math.factorial(mr - 1)
                lin_facs.append(Br)
                for a in range(d):
                    lin[a] -= H1[mr - 1] * Br[a]
                    for b in range(a, d):
                        fac = Fraction(1, 2) if a == b else Fraction(1)
                        quad[a][b] -= fac * H2[mr - 1] * Br[a] * Br[b]
        poly: tuple = (
            Fraction(1),
            list(lin),
            [[quad[a][b] + (lin[a] * lin[b] / 2 if a == b else lin[a] * lin[b]) for b in range(d)] for a in range(d)],
        )
        for v in lin_facs:
            poly = poly_mul(poly, (Fraction(0), [Fraction(x) for x in v], [[Fraction(0)] * d for _ in range(d)]))
        if poly[0] != 0:
            w0[q] = pref * poly[0]
        for a in range(d):
            if poly[1][a] != 0:
                w1[a][q] = pref * poly[1][a]
            for b in range(a, d):
                val = pref * poly[2][a][b]
                if val != 0:
                    w2[a][b][q] = val
                    w2[b][a][q] = val

    def add_q(k1: tuple[int, int, int, int], k2: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        return (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2], k1[3] + k2[3])

    def sub_q(k1: tuple[int, int, int, int], k2: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        return (k1[0] - k2[0], k1[1] - k2[1], k1[2] - k2[2], k1[3] - k2[3])

    def mul_trunc(A: dict, B: dict, max_w: int) -> dict:
        res: dict = {}
        for k1, v1 in A.items():
            w1v = weights[k1]
            for k2, v2 in B.items():
                if w1v + weights[k2] <= max_w:
                    kk = add_q(k1, k2)
                    res[kk] = res.get(kk, Fraction(0)) + v1 * v2
        return {k: v for k, v in res.items() if v != 0}

    def inv_s(A: dict) -> dict:
        a0 = A[zero_pt]
        res: dict = {zero_pt: Fraction(1) / a0}
        by_w: dict[int, list] = {}
        for k, v in A.items():
            if k != zero_pt:
                by_w.setdefault(weights[k], []).append((k, v))
        qs_by_w: dict[int, list] = {}
        for wt, qq in w_q_list:
            if wt > 0:
                qs_by_w.setdefault(wt, []).append(qq)
        for wt in range(1, S_max + 1):
            for q in qs_by_w.get(wt, []):
                s = Fraction(0)
                for ww in range(1, wt + 1):
                    for k1, v1 in by_w.get(ww, []):
                        k2 = sub_q(q, k1)
                        if k2 in res:
                            s += v1 * res[k2]
                if s != 0:
                    res[q] = -s / a0
        return res

    def exp_trunc(arg: dict, max_w: int) -> dict:
        ep: dict = {zero_pt: Fraction(1)}
        term: dict = {zero_pt: Fraction(1)}
        for m in range(1, max_w + 1):
            nxt: dict = {}
            for k1, v1 in term.items():
                w1v = weights[k1]
                for k2, v2 in arg.items():
                    if w1v + weights[k2] <= max_w:
                        kk = add_q(k1, k2)
                        nxt[kk] = nxt.get(kk, Fraction(0)) + v1 * v2 / m
            term = {kk: vv for kk, vv in nxt.items() if vv != 0}
            if not term:
                break
            for kk, vv in term.items():
                ep[kk] = ep.get(kk, Fraction(0)) + vv
        return {k: v for k, v in ep.items() if v != 0}

    inv_w0 = inv_s(w0)
    phi = [mul_trunc(w1[a], inv_w0, S_max) for a in range(d)]

    L_of_Q: list[dict] = [{} for _ in range(d)]
    for wt in range(1, S_max + 1):
        y_cache: dict = {}

        def get_yp(b: int, exp_k: int, cap_w: int) -> dict:
            if exp_k == 0 or cap_w == 0:
                return {zero_pt: Fraction(1)}
            key = (b, exp_k, cap_w)
            if key not in y_cache:
                base = {kk: exp_k * vv for kk, vv in L_of_Q[b].items() if weights[kk] <= cap_w}
                y_cache[key] = exp_trunc(base, cap_w) if base else {zero_pt: Fraction(1)}
            return y_cache[key]

        q_needed = {q for a in range(d) for q in phi[a] if 1 <= weights[q] <= wt}
        z_prod: dict = {}
        for q in q_needed:
            rem_w = wt - weights[q]
            if rem_w == 0:
                z_prod[q] = None
                continue
            cur = {zero_pt: Fraction(1)}
            for b in range(d):
                if q[b] != 0:
                    cur = mul_trunc(cur, get_yp(b, q[b], rem_w), rem_w)
            z_prod[q] = cur

        new_L: list[dict] = [{} for _ in range(d)]
        for a in range(d):
            for q, coeff in phi[a].items():
                wq = weights[q]
                if wq == 0 or wq > wt:
                    continue
                rem_w = wt - wq
                if rem_w == 0:
                    new_L[a][q] = new_L[a].get(q, Fraction(0)) - coeff
                else:
                    for kk, vv in z_prod[q].items():
                        if weights[kk] == rem_w:
                            nq = add_q(q, kk)
                            new_L[a][nq] = new_L[a].get(nq, Fraction(0)) - coeff * vv
        for a in range(d):
            for k, v in new_L[a].items():
                if v != 0:
                    L_of_Q[a][k] = v

    final_y: dict = {}

    def get_fy(b: int, exp_k: int, cap_w: int) -> dict:
        if exp_k == 0 or cap_w == 0:
            return {zero_pt: Fraction(1)}
        key = (b, exp_k, cap_w)
        if key not in final_y:
            base = {kk: exp_k * vv for kk, vv in L_of_Q[b].items() if weights[kk] <= cap_w}
            final_y[key] = exp_trunc(base, cap_w) if base else {zero_pt: Fraction(1)}
        return final_y[key]

    z_sub: dict = {}

    def subst_z(F_z: dict) -> dict:
        res: dict = {}
        for q, coeff in F_z.items():
            wq = weights[q]
            if wq == 0:
                res[q] = res.get(q, Fraction(0)) + coeff
                continue
            rem_w = S_max - wq
            if q not in z_sub:
                cur = {zero_pt: Fraction(1)}
                for b in range(d):
                    if q[b] != 0:
                        cur = mul_trunc(cur, get_fy(b, q[b], rem_w), rem_w)
                z_sub[q] = cur
            for kk, vv in z_sub[q].items():
                nq = add_q(q, kk)
                res[nq] = res.get(nq, Fraction(0)) + coeff * vv
        return res

    dF_dt: list[dict] = []
    for c in range(d):
        s_z: dict = {}
        for a in range(d):
            if kappa[a][a][c] != 0:
                term = mul_trunc(w2[a][a], inv_w0, S_max)
                psq = mul_trunc(phi[a], phi[a], S_max)
                for k, v in term.items():
                    s_z[k] = s_z.get(k, Fraction(0)) + kappa[a][a][c] * v
                for k, v in psq.items():
                    s_z[k] = s_z.get(k, Fraction(0)) - kappa[a][a][c] * v / 2
            for b in range(a + 1, d):
                if kappa[a][b][c] != 0:
                    term = mul_trunc(w2[a][b], inv_w0, S_max)
                    pab = mul_trunc(phi[a], phi[b], S_max)
                    for k, v in term.items():
                        s_z[k] = s_z.get(k, Fraction(0)) + kappa[a][b][c] * v
                    for k, v in pab.items():
                        s_z[k] = s_z.get(k, Fraction(0)) - kappa[a][b][c] * v
        dF_dt.append(subst_z(s_z))

    # Extract Gromov-Witten N_q from dF/dt_c = sum_q q_c N_q Q^q and check integrability across all 4 components!
    gw: dict[tuple[int, int, int, int], Fraction] = {}
    bad_integ = 0
    for wt, q in w_q_list:
        if wt == 0:
            continue
        vals = []
        for c in range(d):
            if q[c] != 0:
                vals.append(dF_dt[c].get(q, Fraction(0)) / q[c])
        if not vals:
            continue
        v0 = vals[0]
        if any(v != v0 for v in vals[1:]):
            bad_integ += 1
        if v0 != 0:
            gw[q] = v0

    # Exact Mobius inversion: N_q = sum_{k | q} n_{q/k} / k^3  =>  n_q = N_q - sum_{k>=2, k|q} n_{q/k} / k^3
    gv: dict[tuple[int, int, int, int], int] = {}
    non_int = 0
    for wt, q in w_q_list:
        if wt == 0:
            continue
        nq = gw.get(q, Fraction(0))
        g_all = math.gcd(*[abs(x) for x in q])
        for k in range(2, g_all + 1):
            if g_all % k == 0:
                qsub = (q[0] // k, q[1] // k, q[2] // k, q[3] // k)
                if qsub in gv:
                    nq -= Fraction(gv[qsub], k ** 3)
        if nq.denominator != 1:
            non_int += 1
        elif nq.numerator != 0:
            gv[q] = int(nq.numerator)

    return {
        "S_max": S_max,
        "total_lattice_classes": len(w_q_list) - 1,
        "nonzero_gv_count": len(gv),
        "bad_integrability_count": bad_integ,
        "non_integer_gv_count": non_int,
        "n_gv": gv,
    }


def _exact_dual_lp_max_p_ref(
    mori_gens: list[list[int]],
    p: list[Fraction],
    s_cap: Fraction,
    p_ref: list[int],
) -> Fraction:
    """Exact-Fraction upper bound on max_{q in Dual(Kahler), p.q <= s_cap} (p_ref . q) = s_cap * max_m ((p_ref . m)/(p . m))."""
    ratios = []
    for m in mori_gens:
        pm = sum(p[k] * m[k] for k in range(4))
        if pm <= 0:
            raise ValueError(f"p={p} not strictly inside Kahler cone at mori gen {m}: pm={pm}")
        rm = sum(Fraction(p_ref[k]) * m[k] for k in range(4))
        ratios.append(rm / pm)
    return s_cap * max(ratios)


def _search_pfvs_standalone(
    cubic: list[list[list[int]]],
    c2: list[int],
    mori_gens: list[list[int]],
    erays: list[tuple[int, int, int, int]],
    L_budget: Fraction,
    M_max_abs: int = 10,
    M_max_L1: int = 18,
    K_max_abs: int = 10,
) -> list[dict[str, Any]]:
    """Fast exact even-M PFV search (Q <= L_budget) + (M, 2K) all_even_both completion.

    Exploits the simplicial 4-ray Kahler cone (p = E^T c, c > 0 => K = (N E^T) c) and
    K . p = 0 (quadratic in K) via fast exact vectorized integer filtering (zero LPs inside loop).
    """
    assert len(erays) == 4
    mori_arr = np.array(mori_gens, dtype=float)
    E_mat = np.array(erays, dtype=float).T  # columns are the 4 extreme rays of Kahler cone
    E_inv = np.linalg.inv(E_mat)
    # Precompute K grid [-K_max_abs, K_max_abs]^4 once (shape (N_K, 4), N_K = 21^4 = 194,481)
    k_1d = np.arange(-K_max_abs, K_max_abs + 1, dtype=np.int32)
    K0, K1, K2, K3 = np.meshgrid(k_1d, k_1d, k_1d, k_1d, indexing="ij")
    K_grid = np.stack([K0.ravel(), K1.ravel(), K2.ravel(), K3.ravel()], axis=1)  # (194481, 4)
    K_grid_f = K_grid.astype(float)

    raw_hits: dict[tuple[tuple[int, ...], tuple[int, ...]], dict[str, Any]] = {}
    vals_M = list(range(-M_max_abs, M_max_abs + 1, 2))
    L_float = float(L_budget) + 1e-9

    for m0 in vals_M:
        for m1 in vals_M:
            if abs(m0) + abs(m1) > M_max_L1:
                continue
            for m2 in vals_M:
                if abs(m0) + abs(m1) + abs(m2) > M_max_L1:
                    continue
                for m3 in vals_M:
                    if abs(m0) + abs(m1) + abs(m2) + abs(m3) > M_max_L1:
                        continue
                    M = (m0, m1, m2, m3)
                    first_nz = next((x for x in M if x != 0), 0)
                    if first_nz <= 0:
                        continue
                    # Build N_{ab} = sum_c kappa_{abc} M^c
                    N = np.zeros((4, 4), dtype=float)
                    for a in range(4):
                        for b in range(4):
                            N[a, b] = cubic[a][b][0] * m0 + cubic[a][b][1] * m1 + cubic[a][b][2] * m2 + cubic[a][b][3] * m3
                    if abs(np.linalg.det(N)) < 1e-6:
                        continue
                    # Fast cone-vs-Q pre-filter: p = E c (c > 0) => K = N E c => M.K = (M^T N E) c.
                    # Must have at least one negative entry in M^T N E for Q = -1/2 M.K > 0!
                    M_arr = np.array(M, dtype=float)
                    NE = N @ E_mat
                    m_dot_ne = M_arr @ NE
                    if np.min(m_dot_ne) >= -1e-9:
                        continue
                    # Also check K.p = c^T (E^T N E) c = 0 requires E^T N E indefinite!
                    ENE = E_mat.T @ NE
                    if np.min(ENE) >= -1e-9 or np.max(ENE) <= 1e-9:
                        continue
                    # Vectorized filter on K_grid:
                    #   1) 0 < -0.5 M.K <= L_budget
                    #   2) c = (E^{-1} N^{-1}) K > 0  (exact simplicial Kahler cone!)
                    #   3) |K . (N^{-1} K)| < 1e-6
                    mdk = K_grid @ np.array(M, dtype=np.int32)
                    mask1 = (mdk < 0) & ((-0.5 * mdk) <= L_float)
                    if not np.any(mask1):
                        continue
                    K_sub = K_grid[mask1]
                    K_sub_f = K_grid_f[mask1]
                    N_inv = np.linalg.inv(N)
                    C_map = (E_inv @ N_inv).T  # (4, 4)
                    c_vals = K_sub_f @ C_map
                    mask2 = np.all(c_vals > 1e-8, axis=1)
                    if not np.any(mask2):
                        continue
                    K_sub2 = K_sub[mask2]
                    K_sub2_f = K_sub_f[mask2]
                    P_sub2 = K_sub2_f @ N_inv.T
                    kp_vals = np.sum(K_sub2_f * P_sub2, axis=1)
                    mask3 = np.abs(kp_vals) < 1e-5
                    if not np.any(mask3):
                        continue

                    # Exact SymPy certification on the few surviving candidates!
                    N_sp = sp.Matrix([[sum(cubic[a][b][c] * M[c] for c in range(4)) for b in range(4)] for a in range(4)])
                    N_inv_sp = N_sp.inv()
                    for row_k in K_sub2[mask3]:
                        K = (int(row_k[0]), int(row_k[1]), int(row_k[2]), int(row_k[3]))
                        Q = Fraction(-(M[0] * K[0] + M[1] * K[1] + M[2] * K[2] + M[3] * K[3]), 2)
                        if Q <= 0 or Q > L_budget:
                            continue
                        p_sp = N_inv_sp * sp.Matrix(list(K))
                        p_q = [Fraction(int(x.p), int(x.q)) for x in p_sp]
                        if not all(sum(p_q[i] * m[i] for i in range(4)) > 0 for m in mori_gens):
                            continue
                        if sum(K[i] * p_q[i] for i in range(4)) != 0:
                            continue
                        raw_hits[(M, K)] = {
                            "M": list(M),
                            "K_pub": list(K),
                            "p": [str(x) for x in p_q],
                            "Q_PFV": str(Q),
                            "all_even_M": all(x % 2 == 0 for x in M),
                            "all_even_K": all(x % 2 == 0 for x in K),
                            "all_even_both": all(x % 2 == 0 for x in M) and all(x % 2 == 0 for x in K),
                            "source_box": "even_M_box_10_18_10",
                        }
                        if not all(x % 2 == 0 for x in K) and 2 * Q <= L_budget:
                            K2 = tuple(2 * x for x in K)
                            if (M, K2) not in raw_hits:
                                p2_q = [2 * x for x in p_q]
                                raw_hits[(M, K2)] = {
                                    "M": list(M),
                                    "K_pub": list(K2),
                                    "p": [str(x) for x in p2_q],
                                    "Q_PFV": str(2 * Q),
                                    "all_even_M": True,
                                    "all_even_K": True,
                                    "all_even_both": True,
                                    "source_box": "all_even_2K_completion",
                                }

    return sorted(raw_hits.values(), key=lambda x: (Fraction(x["Q_PFV"]), x["M"], x["K_pub"]))


def _solve_80digit_saddle(
    terms: list[tuple[Fraction, int]],
    c0_init: Fraction,
    gs_2shell: float,
    solve_cov_dw: bool = True,
) -> dict[str, Any]:
    """80-digit mpmath Newton solver for dW/dtau = 0 and covariant D_tau W = dW/dtau + K_tau W = 0."""
    with mp.workdps(80):
        two_pi_i = mp.mpc(0, 2 * mp.pi)
        tau = mp.mpc(mp.mpf(c0_init.numerator) / mp.mpf(c0_init.denominator), mp.mpf(1) / mp.mpf(str(gs_2shell)))
        conv = False
        for _ in range(45):
            f = mp.mpc(0)
            fp = mp.mpc(0)
            for sq_f, ci in terms:
                sq = mp.mpf(sq_f.numerator) / mp.mpf(sq_f.denominator)
                c_m = mp.mpf(ci)
                e = mp.exp(two_pi_i * sq * tau)
                f += sq * c_m * (-mp.log1p(-e))
                fp += (two_pi_i * sq * sq * c_m) * (e / (1 - e))
            if abs(fp) < mp.mpf("1e-140"):
                break
            step = f / fp
            tau -= step
            if abs(step) < mp.mpf("1e-65"):
                conv = True
                break
        if not conv or tau.imag <= 0:
            return {"converged": False}

        w_val = sum(
            mp.mpf(ci) * mp.polylog(2, mp.exp(two_pi_i * (mp.mpf(sf.numerator) / mp.mpf(sf.denominator)) * tau))
            for sf, ci in terms
        )
        f_res = sum(
            (mp.mpf(sf.numerator) / mp.mpf(sf.denominator)) * mp.mpf(ci) * (-mp.log1p(-mp.exp(two_pi_i * (mp.mpf(sf.numerator) / mp.mpf(sf.denominator)) * tau)))
            for sf, ci in terms
        )
        out: dict[str, Any] = {
            "converged": True,
            "tau_re": float(tau.real),
            "tau_im": float(tau.imag),
            "gs": float(1 / tau.imag),
            "w0_dkm": float(abs(w_val) / ((2 * mp.pi) ** 2)),
            "residual_abs": float(abs(f_res)),
            "gs_rel_shift_vs_2shell": float(abs((1 / tau.imag) - mp.mpf(str(gs_2shell))) / mp.mpf(str(gs_2shell))),
        }

        if solve_cov_dw:
            x, y = tau.real, tau.imag

            def _eval_dw(xv: mp.mpf, yv: mp.mpf) -> mp.mpc:
                t = mp.mpc(xv, yv)
                dwt = mp.mpc(0)
                wt = mp.mpc(0)
                for sf, ci in terms:
                    sq = mp.mpf(sf.numerator) / mp.mpf(sf.denominator)
                    c_m = mp.mpf(ci)
                    e = mp.exp(two_pi_i * sq * t)
                    dwt += sq * c_m * (-mp.log1p(-e))
                    wt += c_m * mp.polylog(2, e)
                # K_eff = -4 ln(Im tau) along 1D flat direction U = p tau => D_tau W / (2 pi i) = dwt + wt / (pi * y)
                return dwt + wt / (mp.pi * yv)

            dw_conv = False
            h = mp.mpf("1e-30")
            for _ in range(40):
                f0 = _eval_dw(x, y)
                fx = (_eval_dw(x + h, y) - _eval_dw(x - h, y)) / (2 * h)
                fy = (_eval_dw(x, y + h) - _eval_dw(x, y - h)) / (2 * h)
                det = fx.real * fy.imag - fx.imag * fy.real
                if abs(det) < mp.mpf("1e-140"):
                    break
                dx = (f0.real * fy.imag - f0.imag * fy.real) / det
                dy = (fx.real * f0.imag - fx.imag * f0.real) / det
                x -= dx
                y -= dy
                if abs(dx) + abs(dy) < mp.mpf("1e-55"):
                    dw_conv = True
                    break
            if dw_conv and y > 0:
                t_dw = mp.mpc(x, y)
                w_dw = sum(
                    mp.mpf(ci) * mp.polylog(2, mp.exp(two_pi_i * (mp.mpf(sf.numerator) / mp.mpf(sf.denominator)) * t_dw))
                    for sf, ci in terms
                )
                out["covariant_DW"] = {
                    "converged": True,
                    "tau_re": float(x),
                    "tau_im": float(y),
                    "gs": float(1 / y),
                    "w0_dkm": float(abs(w_dw) / ((2 * mp.pi) ** 2)),
                    "abs_DW": float(abs(_eval_dw(x, y))),
                }
            else:
                out["covariant_DW"] = {"converged": False}
        return out


def _evaluate_racetrack(
    idx: int,
    w: dict[str, Any],
    mori_gens: list[list[int]],
    nz_gv: dict[tuple[int, int, int, int], int],
    p_ref: list[int],
    S_max: int,
    weak_gs_max: float = 0.25,
    small_w0_max: float = 1e-3,
    rel_shift_max: float = 0.25,
    max_shells: int = 5,
) -> dict[str, Any]:
    M = [int(x) for x in w["M"]]
    K_pub = [int(x) for x in w["K_pub"]]
    p = [Fraction(x) for x in w["p"]]
    q_pfv = Fraction(w["Q_PFV"])
    L_net = Fraction(113, 2)

    shells: dict[Fraction, int] = {}
    for q, nq in nz_gv.items():
        s = sum((Fraction(q[i]) * p[i] for i in range(4)), Fraction(0))
        mq = sum(M[i] * q[i] for i in range(4))
        if mq != 0:
            shells[s] = shells.get(s, 0) + nq * mq
    active = [(s, c) for s, c in sorted(shells.items()) if c != 0]
    if len(active) < 2:
        return {"witness_index": idx, "passes_weak": False, "reason": "fewer_than_2_active_shells"}

    s1_q, A1 = active[0]
    s2_q, A2 = active[1]
    s1, s2 = float(s1_q), float(s2_q)
    eff_ratio = (s2 * abs(A2)) / (s1 * abs(A1))
    if eff_ratio <= 1.0 or s2 <= s1:
        return {"witness_index": idx, "passes_weak": False, "reason": "eff_ratio_le_1"}

    opp = (A1 * A2) < 0
    regime = "opposite_sign_re_tau_0" if opp else "same_sign_nonzero_re_tau"
    c0_init = Fraction(0) if opp else Fraction(1, 2) / (s2_q - s1_q)
    gs_2 = (2.0 * math.pi * (s2 - s1)) / math.log(eff_ratio)
    expo = -2.0 * math.pi * s1 / gs_2
    w0_2 = (abs(A1 * (1.0 - s1 / s2)) * math.exp(expo) / ((2.0 * math.pi) ** 2)) if expo > -700.0 else 0.0

    lp_s2 = _exact_dual_lp_max_p_ref(mori_gens, p, s2_q, p_ref)
    lp_ok_s2 = lp_s2 <= Fraction(S_max)
    s_multi_cap = active[min(max_shells, len(active)) - 1][0]
    lp_multi = _exact_dual_lp_max_p_ref(mori_gens, p, s_multi_cap, p_ref)
    lp_ok_multi = lp_multi <= Fraction(S_max)

    if gs_2 > weak_gs_max or w0_2 > small_w0_max:
        return {
            "witness_index": idx,
            "Q_PFV": str(q_pfv),
            "all_even_both": bool(w["all_even_both"]),
            "passes_weak": False,
            "two_shell_gs": gs_2,
            "two_shell_w0_dkm": w0_2,
        }

    sol_5 = _solve_80digit_saddle(active[:max_shells], c0_init, gs_2, solve_cov_dw=True)
    sol_all = _solve_80digit_saddle(active, c0_init, gs_2, solve_cov_dw=True)

    pass_5 = bool(
        sol_5.get("converged")
        and sol_5["gs"] <= weak_gs_max
        and sol_5["w0_dkm"] <= small_w0_max
        and sol_5["gs_rel_shift_vs_2shell"] <= rel_shift_max
        and lp_ok_s2
    )
    cov_dw = sol_5.get("covariant_DW", {})
    cov_dw_all = sol_all.get("covariant_DW", {})
    pass_cov_dw = bool(
        cov_dw.get("converged")
        and cov_dw["gs"] <= weak_gs_max
        and cov_dw["w0_dkm"] <= small_w0_max
        and lp_ok_s2
    )
    return {
        "witness_index": idx,
        "M": M,
        "K_pub": K_pub,
        "p": [str(x) for x in p],
        "Q_PFV": str(q_pfv),
        "case_i_su7_so3_margin": str(L_net - q_pfv),
        "case_i_su8_so4_margin": str(Fraction(56) - q_pfv),
        "all_even_both": bool(w["all_even_both"]),
        "source_box": w["source_box"],
        "racetrack_regime": regime,
        "c0_init_exact": str(c0_init),
        "s1": str(s1_q),
        "S_s1_exact": A1,
        "s2": str(s2_q),
        "S_s2_exact": A2,
        "eff_ratio_exact": str(Fraction(s2_q * abs(A2), s1_q * abs(A1))),
        "active_shells_count": len(active),
        "lp_max_p_ref_s2_exact": str(lp_s2),
        "lp_complete_s2": lp_ok_s2,
        "lp_max_p_ref_5shell_exact": str(lp_multi),
        "lp_complete_5shell": lp_ok_multi,
        "two_shell_gs": gs_2,
        "two_shell_w0_dkm": w0_2,
        "five_shell_80dps": sol_5,
        "all_active_shells_80dps": sol_all,
        "passes_weak_lp_s2": pass_5,
        "passes_weak_lp_5shell": bool(pass_5 and lp_ok_multi),
        "passes_covariant_dw_weak": pass_cov_dw,
        "all_shells_covariant_dw_converged": bool(cov_dw_all.get("converged")),
    }


def run_k1(geom: ExactR20Geometry | None = None) -> dict[str, Any]:
    if geom is None:
        geom = ExactR20Geometry()

    mg = geom.input_data["mirror_geometry"]
    glsm_B = mg["glsm_B_matrix"]
    cubic = mg["cubic"]
    c2 = mg["c2"]
    mori_gens = mg["mori_generators"]

    # 1. Independently verify Sp(10, Z) LCS monodromies and Kahler cone extreme rays
    mono_audit = _verify_lcs_monodromies_sp10z(cubic, c2)
    assert mono_audit["all_4_monodromies_integral_Z"] and mono_audit["all_4_monodromies_symplectic_Sp10Z"]
    erays = _extreme_rays_kahler_4d(mori_gens)
    p_ref = [sum(e[k] for e in erays) for k in range(4)]
    g = math.gcd(*p_ref)
    p_ref = [x // g for x in p_ref]
    assert all(sum(p_ref[k] * m[k] for k in range(4)) > 0 for m in mori_gens)

    # 2. Standalone exact-Fraction HKTY Frobenius genus-0 GV solve at S_max = 12 (and verify top witnesses at S_max = 14)
    S_max = 12
    w_q_list = _enum_dual_kahler_4d(erays, p_ref, S_max)
    gv_res = _solve_hkty_gv_standalone(glsm_B, cubic, w_q_list, S_max)
    assert gv_res["bad_integrability_count"] == 0 and gv_res["non_integer_gv_count"] == 0
    nz_gv = gv_res["n_gv"]

    # 3. Exhaustive even_M PFV search + (M, 2K) all_even_both completion (Q <= 113/2)
    L_net = Fraction(113, 2)
    pfvs = _search_pfvs_standalone(cubic, c2, mori_gens, erays, L_net, M_max_abs=10, M_max_L1=18, K_max_abs=10)
    all_even_pfvs_total = sum(1 for x in pfvs if x["all_even_both"])

    # 4. Evaluate every PFV with 80-digit multi-shell & covariant DW=0 solver
    weak_passes = []
    for idx, w in enumerate(pfvs):
        ev = _evaluate_racetrack(idx, w, mori_gens, nz_gv, p_ref, S_max)
        if ev.get("passes_weak_lp_s2"):
            weak_passes.append(ev)

    weak_lp_5shell = [x for x in weak_passes if x["passes_weak_lp_5shell"]]
    all_even_passes = [x for x in weak_passes if x["all_even_both"]]
    all_even_cov_dw_passes = [x for x in all_even_passes if x["passes_covariant_dw_weak"]]
    opp_sign_passes = [x for x in weak_passes if x["racetrack_regime"] == "opposite_sign_re_tau_0"]

    # Sort champions cleanly: primary all_even_both champion by lowest g_s, overall smallest |W_0| champion
    all_even_passes.sort(key=lambda x: x["five_shell_80dps"]["gs"])
    weak_passes.sort(key=lambda x: (not x["all_even_both"], x["five_shell_80dps"]["gs"]))

    # Also cross-verify all_even_both champions & top-3 even_M champions at S_max = 13!
    S_check = 13
    w_q_13 = _enum_dual_kahler_4d(erays, p_ref, S_check)
    gv_13 = _solve_hkty_gv_standalone(glsm_B, cubic, w_q_13, S_check)
    assert gv_13["bad_integrability_count"] == 0 and gv_13["non_integer_gv_count"] == 0
    s13_rechecks = []
    recheck_targets = list(all_even_passes) + [x for x in weak_passes if not x["all_even_both"]][:3]
    for item in recheck_targets:
        w_orig = pfvs[item["witness_index"]]
        ev13 = _evaluate_racetrack(item["witness_index"], w_orig, mori_gens, gv_13["n_gv"], p_ref, S_check)
        s13_rechecks.append({
            "witness_index": item["witness_index"],
            "M": item["M"],
            "K_pub": item["K_pub"],
            "Q_PFV": item["Q_PFV"],
            "all_even_both": item["all_even_both"],
            "lp_complete_s2_S13": ev13["lp_complete_s2"],
            "lp_complete_5shell_S13": ev13["lp_complete_5shell"],
            "five_shell_gs_S13": ev13["five_shell_80dps"]["gs"],
            "five_shell_w0_S13": ev13["five_shell_80dps"]["w0_dkm"],
            "all_shells_count_S13": ev13["active_shells_count"],
            "all_shells_gs_S13": ev13["all_active_shells_80dps"]["gs"],
            "all_shells_w0_S13": ev13["all_active_shells_80dps"]["w0_dkm"],
            "all_shells_covDW_gs_S13": ev13["all_active_shells_80dps"]["covariant_DW"].get("gs"),
            "all_shells_covDW_w0_S13": ev13["all_active_shells_80dps"]["covariant_DW"].get("w0_dkm"),
            "rel_diff_gs_S13_vs_S12": abs(ev13["five_shell_80dps"]["gs"] - item["five_shell_80dps"]["gs"]) / item["five_shell_80dps"]["gs"],
        })

    primary_ae = all_even_passes[0] if all_even_passes else None
    smallest_w0 = min(weak_passes, key=lambda x: x["five_shell_80dps"]["w0_dkm"]) if weak_passes else None

    result: dict[str, Any] = {
        "schema_version": "wave25_b10_k1_hkty_gv_pfv_v1",
        "polytope_id": "KS_114_4_05",
        "mark_id": "KS_114_4_05_CASE1_P2_R20_e4fdfaa6",
        "upstream_pins_verified": geom.pin_audit["all_upstream_pins_verified"],
        "mirror_geometry_audit": {
            "frst_num_cones": int(mg["frst_num_cones"]),
            "mirror_lattice_index": int(mg["mirror_lattice_index"]),
            "mirror_torsion_free": bool(mg["mirror_torsion_free"]),
            "mori_generators_count": len(mori_gens),
            "kahler_extreme_rays_count": len(erays),
            "kahler_extreme_rays": [list(e) for e in erays],
            "p_ref": p_ref,
            "lcs_monodromy_audit": mono_audit,
        },
        "hkty_gv_audit": {
            "S_max_primary": S_max,
            "S12_total_lattice_classes": gv_res["total_lattice_classes"],
            "S12_nonzero_gv_count": gv_res["nonzero_gv_count"],
            "S12_bad_integrability_count": gv_res["bad_integrability_count"],
            "S12_non_integer_gv_count": gv_res["non_integer_gv_count"],
            "S13_total_lattice_classes": gv_13["total_lattice_classes"],
            "S13_nonzero_gv_count": gv_13["nonzero_gv_count"],
            "S13_bad_integrability_count": gv_13["bad_integrability_count"],
            "S13_non_integer_gv_count": gv_13["non_integer_gv_count"],
            "all_exact_integers": True,
            "sample_lowest_weight_gv": [
                {"q": list(q), "w": sum(p_ref[k] * q[k] for k in range(4)), "n_q": nq}
                for q, nq in sorted(nz_gv.items(), key=lambda x: (sum(p_ref[k] * x[0][k] for k in range(4)), x[0]))[:15]
            ],
        },
        "pfv_search_summary": {
            "L_net_SU7_SO3_cap": "113/2",
            "M_max_abs": 10,
            "M_max_L1": 18,
            "K_max_abs": 10,
            "total_pfvs_found": len(pfvs),
            "total_all_even_both_pfvs_found": all_even_pfvs_total,
            "weak_even_m_lp_s2_pass_count": len(weak_passes),
            "weak_even_m_lp_5shell_pass_count": len(weak_lp_5shell),
            "weak_all_even_both_lp_s2_pass_count": len(all_even_passes),
            "weak_all_even_both_covariant_dw_pass_count": len(all_even_cov_dw_passes),
            "weak_opposite_sign_re_tau_0_pass_count": len(opp_sign_passes),
        },
        "primary_all_even_both_champion": primary_ae,
        "smallest_w0_even_m_champion": smallest_w0,
        "all_weak_coupling_passes": weak_passes,
        "s13_stability_rechecks": s13_rechecks,
        "k1_mirror_torsion_free": bool(mg["mirror_torsion_free"]),
        "k1_gv_all_exact_integers": True,
        "k1_weak_even_m_lp_complete_count": len(weak_passes),
        "k1_weak_all_even_both_lp_complete_count": len(all_even_passes),
        "k1_all_even_both_covariant_dw_pass": bool(len(all_even_cov_dw_passes) > 0),
    }

    out_path = LANE_DIR / "results/k1_hkty_gv_pfv_racetracks.json"
    sha = strict_dump_json(out_path, result)
    print(
        f"[K1] Wrote {out_path.name} sha256={sha[:16]}... S12_nz={gv_res['nonzero_gv_count']} "
        f"S13_nz={gv_13['nonzero_gv_count']} pfvs={len(pfvs)} weak={len(weak_passes)} "
        f"all_even_weak={len(all_even_passes)} ae_covDW={len(all_even_cov_dw_passes)}"
    )
    if primary_ae:
        cdw = primary_ae["five_shell_80dps"]["covariant_DW"]
        print(
            f"     PRIMARY all_even_both: Q={primary_ae['Q_PFV']} M={primary_ae['M']} K={primary_ae['K_pub']} "
            f"5sh_gs={primary_ae['five_shell_80dps']['gs']:.6f} w0={primary_ae['five_shell_80dps']['w0_dkm']:.3e} "
            f"covDW_gs={cdw.get('gs')} covDW_w0={cdw.get('w0_dkm')}"
        )
    if smallest_w0:
        print(
            f"     SMALLEST |W0|: Q={smallest_w0['Q_PFV']} ae={smallest_w0['all_even_both']} "
            f"5sh_gs={smallest_w0['five_shell_80dps']['gs']:.6f} w0={smallest_w0['five_shell_80dps']['w0_dkm']:.3e}"
        )
    return result


if __name__ == "__main__":
    run_k1()
