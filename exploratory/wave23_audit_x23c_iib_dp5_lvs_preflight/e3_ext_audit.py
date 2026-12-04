"""Probe 3 (main): E3-D7 charged zero modes on S = D3, D4 for Model I of arXiv:2106.11964.

Exact statements computed here (all integer arithmetic):
  A. bare O(1) E3 (sheaf O_S) vs the SO(8) stack of Eq. (4.26): covering Ext^1 = Ext^2 = 8,
     for EVERY tachyon map with that domain and codomain (no spectral-sequence differential);
  B. the D7 line restricted to C = S n D5 is exactly trivial (explicit nowhere-zero monomials);
  C. every first-order D7-D7 open-string deformation is a tachyon deformation with the same
     domain/codomain (no H^1-type class), so A covers all D7 open-string VEVs;
  D. odd-flux O(1) E3 (sheaf O_S(f), f one of the 24 roots of the odd lattice D4(-1)):
     Ext^* = 0 for every tachyon map; FW-integral, orientifold-invariant, rigid;
  E. Sp(1) branch (Eqs. 4.35-4.39), rank-2 E3 with E = Omega_S: covering Ext^1 = Ext^2 = 20
     for every tachyon map, on an intersection curve of genus 25.
"""

from fractions import Fraction
from itertools import product
import json
from math import comb
from pathlib import Path
import random

import sympy as sp

from geometry_audit import L_CLASS, Q, column, invariant_member, space, cohomology_on_X
from toric_core import les_kernel, les_quotient

HERE = Path(__file__).resolve().parent
F = Fraction


# ----- cohomology on S = (2,2) complete intersection in P^4 ---------------------------
def p4(k):
    h = [0] * 5
    if k >= 0:
        h[0] = comb(k + 4, 4)
    if k <= -5:
        h[4] = comb(-k - 1, 4)
    return h


def dp5_even(k):
    """h^p(O_S(kH)) via 0 -> O(k-4) -> O(k-2)^2 -> O(k) -> O_S(k) -> 0 on P^4 (k >= 0),
    and Serre duality h^p(O_S(k)) = h^{2-p}(O_S(-1-k)) for k < 0 (K_S = O_S(-1))."""
    if k < 0:
        return dp5_even(-1 - k)[::-1]
    a, b, c = p4(k - 4), [2 * x for x in p4(k - 2)], p4(k)
    K = les_quotient(a, b)
    if K is None:
        raise ValueError("ambiguous Koszul step")
    if k == 2:  # H^0(K) = span(q1, q2) injects into H^0(O(2)): rank-2 map
        assert K[0] == 2 and all(x == 0 for x in K[1:])
        return [c[0] - 2, 0, 0]
    S = les_quotient(K, c)
    if S is None:
        if K[0] and c[0]:  # multiplication by the two independent quadrics is injective
            out = [c[0] - K[0]] + [c[p] + K[p + 1] for p in range(1, 4)]
            return out[:3]
        raise ValueError("ambiguous Koszul step")
    assert all(x == 0 for x in S[3:])
    return S[:3]


# ----- lattice of a degree-4 del Pezzo: H^2 = Z h + Z e1..e5, diag(1,-1,...,-1) ------------
KS = (-3, 1, 1, 1, 1, 1)  # coefficients on (h, e1..e5) with x = a h + sum c_i e_i


def dot(x, y):
    return x[0] * y[0] - sum(x[i] * y[i] for i in range(1, 6))


def conic_classes():
    """All x with x.x = 0, -K.x = 2. Cauchy-Schwarz forces a in {1,2}, |b_i| <= 2."""
    out = []
    for a in range(-3, 4):
        for c in product(range(-3, 4), repeat=5):
            x = (a,) + c
            if dot(x, x) == 0 and -dot(KS, x) == 2:
                out.append(x)
    return out


def odd_lattice_roots(A):
    B = tuple(-k - a for k, a in zip(KS, A))
    roots = []
    for x in product(range(-2, 3), repeat=6):
        if dot(x, x) == -2 and dot(x, KS) == 0 and dot(x, A) == 0:
            roots.append(x)
    return B, roots


def small_degree_line_bundle(Lc):
    """Exact h^p(O_S(L)) when -4 <= L.H <= 0 using ampleness of H = -K and Riemann-Roch."""
    H = tuple(-k for k in KS)
    deg = dot(Lc, H)
    assert -4 <= deg <= 0
    zero = all(v == 0 for v in Lc)
    h0 = 1 if zero else 0  # an effective nonzero divisor has positive H-degree
    KL = tuple(k - l for k, l in zip(KS, Lc))
    h2 = 1 if all(v == 0 for v in KL) else 0  # (K-L).H = -4 - deg <= 0
    chi = 1 + F(dot(Lc, tuple(l - k for l, k in zip(Lc, KS))), 2)
    h1 = h0 + h2 - chi
    assert h1 >= 0 and h1.denominator == 1
    return [h0, int(h1), h2]


def hyper(hA, hB):
    """Hypercohomology of a two-term complex A -> B (A in degree -1) when no map can be nonzero."""
    forced = all(not (x and y) for x, y in zip(hA, hB))
    n = len(hA)
    return forced, {q: hB[q] + (hA[q + 1] if q + 1 < n else 0) for q in range(-1, n)
                    if (hB[q] if q >= 0 else 0) + (hA[q + 1] if q + 1 < n else 0)}


def ext_e3_d7(M, dom_degrees, cod_degrees):
    """Ext^k(i_* O_S(M), G) = H^{k-1}(S, O(-M) x Li^*G x O_S(S)) for G = [dom -> cod]."""
    H = tuple(-k for k in KS)
    def twist(k):  # O_S(kH - M - H) : restricted line, minus E3 sheaf, times O_S(S) = O_S(-H)
        return tuple((k - 1) * h - m for h, m in zip(H, M))
    hA = [sum(x) for x in zip(*[small_degree_line_bundle(twist(k)) for k in dom_degrees])]
    hB = [sum(x) for x in zip(*[small_degree_line_bundle(twist(k)) for k in cod_degrees])]
    forced, hh = hyper(hA, hB)
    ext = {k: hh.get(k - 1, 0) for k in range(0, 4)}
    return {"h_source": hA, "h_target": hB, "map_independent": forced,
            "ext_dims_0_to_3": [ext[k] for k in range(4)]}


# ----- restrictions of ambient line bundles to the slices -------------------------------
DOMAIN_SO8 = [(-1, 0, -1, -1)] * 4 + [(0, 0, 0, 0)] * 4      # O(-D_b + D_2), O
CODOMAIN_SO8 = [(1, 1, 0, 0)] * 4 + [(2, 1, 1, 1)] * 4       # O(D_b - D_3 - D_4), O(D_5)
RESTRICT = {3: lambda q: q[0] - q[2], 4: lambda q: q[0] - q[3]}
NONZERO_ON_SLICE = {3: (2, 4, 8), 4: (2, 3, 7)}


def trivializing_monomial(S, weight):
    """Nonnegative exponents on the SR-forced nonzero coordinates realizing `weight`."""
    coords = NONZERO_ON_SLICE[S]
    for exps in product(range(0, 4), repeat=3):
        w = tuple(sum(e * Q[a][c - 1] for e, c in zip(exps, coords)) for a in range(4))
        if w == tuple(weight):
            return {"x%d" % c: e for c, e in zip(coords, exps) if e}
    return None


def curve_bundles(S):
    out = []
    for cod in sorted(set(CODOMAIN_SO8)):
        w = tuple(c + s for c, s in zip(cod, column(S - 1)))  # D7 line times O(S), on C
        out.append({"D7_line_weight": list(cod), "times_O_S": list(w),
                    "restriction_degree": RESTRICT[S](w), "monomial": trivializing_monomial(S, w)})
    return out


# ----- D7-D7 open-string classes on D5 ----------------------------------------------------
def d5_line_cohomology(Y, M):
    """h^p(O_{D5}(M)) from 0 -> O_X(M - D5) -> O_X(M) -> O_{D5}(M) -> 0."""
    D5 = column(4)
    hA, _ = cohomology_on_X(Y, tuple(m - d for m, d in zip(M, D5)))
    hB, _ = cohomology_on_X(Y, tuple(M))
    if hA is None or hB is None:
        return None, hA, hB
    out = les_quotient(hA, hB)
    if out is None and all(not (hA[p] and hB[p]) for p in range(3)):
        # Only H^3(A) -> H^3(B) can be nonzero. It is Serre dual to multiplication by x5,
        # H^0(O_X(-M)) -> H^0(O_X(D5 - M)), which is injective; hence it is surjective.
        out = [hB[0] + hA[1], hB[1] + hA[2], hB[2] + hA[3] - hB[3]]
    return (out[:3] if out else None), hA, hB


def d7_deformations(Y):
    diffs = {"0": (0, 0, 0, 0), "+(Db-D2)": (1, 0, 1, 1), "-(Db-D2)": (-1, 0, -1, -1)}
    D5 = column(4)
    rows = {}
    for name, M in diffs.items():
        hD5, hA, hB = d5_line_cohomology(Y, M)
        hXM, _ = cohomology_on_X(Y, M)
        rows[name] = {"h_D5_M": hD5, "h_X_M": hXM, "h_X_M_minus_D5": hA,
                      "h_D5_M_plus_D5": d5_line_cohomology(Y, tuple(m + d for m, d in zip(M, D5)))[0]}
    no_h1 = all(r["h_D5_M"] is not None and r["h_D5_M"][1] == 0 for r in rows.values())
    lift = all(r["h_X_M"] is not None and r["h_X_M"][1] == 0 for r in rows.values())
    # Deformations of the two-term complex G = [dom -> cod] itself:
    # Ext^1(G,G) <- H^0(Hom(dom,cod)) + H^1(End dom + End cod) + H^2(Hom(cod,dom)).
    doms, cods = sorted(set(DOMAIN_SO8)), sorted(set(CODOMAIN_SO8))
    def h(q):
        return cohomology_on_X(Y, tuple(q))[0]
    bundle_h1 = {"%s-%s" % (a, b): h([x - y for x, y in zip(a, b)])[1]
                 for grp in (doms, cods) for a in grp for b in grp}
    back_h2 = {"%s-%s" % (d, c): h([x - y for x, y in zip(d, c)])[2] for d in doms for c in cods}
    only_maps = all(v == 0 for v in bundle_h1.values()) and all(v == 0 for v in back_h2.values())
    return {"classes": rows, "no_H1_type_D7_D7_class": no_h1,
            "every_H0_class_is_an_ambient_tachyon_entry": lift,
            "complex_deformations": {"h1_End_dom_and_End_cod": bundle_h1, "h2_Hom_cod_dom": back_h2,
                                     "Ext1_GG_is_map_deformations_only": only_maps}}


# ----- Sp(1) branch: T_S(1) on a dP5 slice via the P^4 normal-bundle sequence ---------------
PRIME = 2147483647


def rank_mod_p(rows, p=PRIME):
    rows = [[x % p for x in r] for r in rows]
    rank, ncol = 0, len(rows[0]) if rows else 0
    for col in range(ncol):
        piv = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][col], p - 2, p)
        rows[rank] = [(x * inv) % p for x in rows[rank]]
        for i in range(len(rows)):
            if i != rank and rows[i][col]:
                f = rows[i][col]
                rows[i] = [(x - f * y) % p for x, y in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def tangent_twist_cohomology(quadrics, vars_):
    """h^0, h^1 of T_S(1) for S = {q1 = q2 = 0} in P^4 (exact lower bound on rank mod p)."""
    mons2 = sorted(sp.itermonomials(vars_, 2, 2), key=sp.default_sort_key)
    mons3 = sorted(sp.itermonomials(vars_, 3, 3), key=sp.default_sort_key)
    idx3 = {m: i for i, m in enumerate(mons3)}
    cols = []
    grads = [[sp.diff(q, v) for v in vars_] for q in quadrics]
    for i in range(5):
        for m in mons2:
            vec = [0] * (2 * len(mons3))
            for j, g in enumerate(grads):
                poly = sp.Poly(sp.expand(m * g[i]), *vars_)
                for monom, coeff in poly.terms():
                    mono = sp.Mul(*[v ** e for v, e in zip(vars_, monom)])
                    vec[j * len(mons3) + idx3[mono]] = int(coeff)
            cols.append(vec)
    ideal_cols = []
    for j, q in product(range(2), quadrics):
        for v in vars_:
            vec = [0] * (2 * len(mons3))
            poly = sp.Poly(sp.expand(v * q), *vars_)
            for monom, coeff in poly.terms():
                mono = sp.Mul(*[w ** e for w, e in zip(vars_, monom)])
                vec[j * len(mons3) + idx3[mono]] = int(coeff)
            ideal_cols.append(vec)
    r_ideal = rank_mod_p(ideal_cols)
    r_all = rank_mod_p(cols + ideal_cols)
    phi_rank = r_all - r_ideal
    target = 2 * dp5_even(3)[0]
    source = 5 * dp5_even(2)[0] - dp5_even(1)[0]
    return {"H0_TP4(1)|S": source, "H0_O_S(3)^2": target, "rank_phi_mod_p_lower_bound": phi_rank,
            "ideal_rank_check": r_ideal, "h0_T_S(1)": source - phi_rank, "h1_T_S(1)": target - phi_rank,
            "certified": phi_rank == target and r_ideal == 20}


def sp1_branch(slice_quadrics):
    # D7 stack on 4 D5 with T: O(-2D5 -+ F) -> O(2D5 -+ F), F = m_b D_b + m_2 D_2 restricts to 0.
    out = {}
    for name, (quads, vars_) in slice_quadrics.items():
        t = tangent_twist_cohomology(quads, vars_)
        h0, h1 = t["h0_T_S(1)"], t["h1_T_S(1)"]
        hB = [2 * h0, 2 * h1, 0]         # T_S(1)^2  (E^vee x O(2H) x O_S(S))
        hA = [0, 2 * h1, 2 * h0]         # Omega_S(-2)^2 = (T_S(1)^2)^vee x K: Serre dual
        forced, hh = hyper(hA, hB)
        ext = [hh.get(k - 1, 0) for k in range(4)]
        out[name] = {"tangent": t, "h_source": hA, "h_target": hB, "map_independent": forced,
                     "ext_dims_0_to_3": ext}
    # intersection curve C' = S n {P = 0} in |4H|, adjunction with K_S = -H, H^2 = 4
    genus = 1 + (16 * 4 - 4 * 4) // 2
    out["intersection_curve_genus"] = genus
    out["chi_Evee_H_formula"] = "chi(E^vee(H)) = 16 + ch2(E) for rank 2, c1(E) = K_S + odd"
    out["ch2_Omega_S"] = F(4, 2) - 8  # c1^2/2 - c2 with c1 = K, K^2 = 4, c2(T_S) = 8
    out["chi_End_T_S"] = 4 - (4 * 8 - 4)  # 4 chi(O_S) - (4 c2 - c1^2)
    out["ext1_E_E_lower_bound"] = 1 - out["chi_End_T_S"]  # ext^1 >= h^0 - chi >= 1 + 24
    return out


def compute():
    Y = space()
    xs, _, polys = invariant_member(Y)
    H = tuple(-k for k in KS)
    zero = (0,) * 6
    # A. bare E3, SO(8) stack
    bare = {}
    for S in (3, 4):
        dom = [RESTRICT[S](q) for q in DOMAIN_SO8]
        cod = [RESTRICT[S](q) for q in CODOMAIN_SO8]
        bare["D%d" % S] = dict(ext_e3_d7(zero, dom, cod), domain_degrees=dom, codomain_degrees=cod,
                               curve_bundles=curve_bundles(S))
    # cross-check small_degree_line_bundle with Koszul for even classes
    koszul = {k: dp5_even(k) for k in range(-3, 4)}
    assert small_degree_line_bundle(zero) == koszul[0]
    assert small_degree_line_bundle(tuple(-h for h in H)) == koszul[-1]
    # D. odd-flux E3: lattice data and Ext for every root
    conics = conic_classes()
    A = (1, -1, 0, 0, 0, 0)          # h - e1 ; any conic class is Weyl-equivalent
    B, roots = odd_lattice_roots(A)
    all_conics_give_24 = all(len(odd_lattice_roots(c)[1]) == 24 for c in conics)
    basis = [(0, 0, 1, -1, 0, 0), (0, 0, 0, 1, -1, 0), (0, 0, 0, 0, 1, -1), (1, -1, -1, -1, 0, 0)]
    gram = sp.Matrix(4, 4, lambda i, j: dot(basis[i], basis[j]))
    minors = [sp.Matrix([[A[i], A[j]], [B[i], B[j]]]).det() for i in range(6) for j in range(i + 1, 6)]
    saturated = sp.gcd_list([int(m) for m in minors]) == 1
    odd_results = []
    for f in roots:
        r = {}
        for S in (3, 4):
            dom = [RESTRICT[S](q) for q in DOMAIN_SO8]
            cod = [RESTRICT[S](q) for q in CODOMAIN_SO8]
            r["D%d" % S] = ext_e3_d7(f, dom, cod)["ext_dims_0_to_3"]
        sigma_dual = tuple(fi for fi in f)  # sigma^*(O(f)^vee) = O(-sigma^* f) = O(f): f is odd
        image = tuple(s + k + h for s, k, h in zip(sigma_dual, KS, H))  # x K_S x O(2B|_S), 2B|_S = H
        hf = small_degree_line_bundle(f)
        on_curve = small_degree_line_bundle(tuple(k + fi for k, fi in zip(KS, f)))[1] if hf == [0, 0, 0] else None
        odd_results.append({"root": list(f), "ext": r, "f2": dot(f, f), "fH": dot(f, H),
                            "fA": dot(f, A), "fB": dot(f, B), "orientifold_image_equals_self": image == f,
                            "h_O_S_f": hf, "h0_O_C_f": on_curve})
    odd = {"n_conic_classes": len(conics), "A": list(A), "B": list(B), "A.B": dot(A, B),
           "A+B_equals_minus_K": tuple(a + b for a, b in zip(A, B)) == H,
           "every_conic_gives_24_roots": all_conics_give_24, "n_roots": len(roots),
           "root_lattice_gram_det": int(gram.det()), "AB_sublattice_saturated": saturated,
           "lefschetz_h2_plus_minus": [2, 4],
           "all_roots_ext_zero": all(all(x == 0 for v in o["ext"].values() for x in v) for o in odd_results),
           "rigid_ext1_E_E": small_degree_line_bundle(zero)[1] + small_degree_line_bundle(KS)[0],
           "roots": odd_results,
           "extra_action_over_2pi": "-(1/2) int f^2 / g_s = 1/g_s (DBI normalization; see report)"}
    # C. D7-D7 classes
    d7 = d7_deformations(Y)
    # E. Sp(1) branch on both slices
    def slice_quads(x_zero, gauge_one):
        sub = {xs[x_zero - 1]: 0}
        sub.update({xs[g - 1]: 1 for g in gauge_one})
        vars_ = [xs[i - 1] for i in range(1, 10) if i != x_zero and i not in gauge_one]
        return [sp.expand(p.subs(sub)) for p in polys], vars_
    sp1 = sp1_branch({"D3": slice_quads(3, [2, 4, 8]), "D4": slice_quads(4, [2, 3, 7])})
    return {"dp5_koszul": {str(k): v for k, v in koszul.items()}, "bare_E3_SO8": bare,
            "odd_flux_E3": odd, "d7_deformations": d7, "sp1_rank2_E3": sp1}


def _clean(obj):
    if isinstance(obj, dict):
        return {str(k): _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    if isinstance(obj, Fraction):
        return int(obj) if obj.denominator == 1 else str(obj)
    if isinstance(obj, sp.Integer):
        return int(obj)
    return obj


def main():
    out = _clean(compute())
    (HERE / "outputs" / "e3_ext_audit.json").write_text(
        json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    return out


if __name__ == "__main__":
    res = main()
    print(json.dumps({k: res["bare_E3_SO8"][k]["ext_dims_0_to_3"] for k in res["bare_E3_SO8"]}))
    print(json.dumps({k: v for k, v in res["odd_flux_E3"].items() if k != "roots"}))
    print(json.dumps(res["d7_deformations"]))
    print(json.dumps(res["sp1_rank2_E3"])[:2000])
