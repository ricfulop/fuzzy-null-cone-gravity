"""Exact h^0 of toric line bundles on the explicit smooth matter curves (Task 3).

For C = V(f1, f2) in P39 (f1 in |d1 Kbar|, f2 in |d2 Kbar|) and L = O_C(D):
  1. pick k >= 0 with D' = D + k Kbar such that the Koszul terms satisfy
     H^1(F1) = H^1(F2) = H^2(F2) = 0, F1 = O(D'-d1K) + O(D'-d2K), F2 = O(D'-(d1+d2)K)
     (checked with the exact toric cohomology engine); then
     H^0(C, O(D')) = H^0(B, D') / (f1 H^0(D'-d1K) + f2 H^0(D'-d2K));
  2. let e be an explicit section of k Kbar (product of k seeded K-sections) and
     Z = V(e) on C, a divisor in the torus (checked: dim A_Z = k Kbar.C);
  3. H^0(C, L) = ker( H^0(C, O(D')) -> A_Z = F[t^+-]/(f1, f2, e) ), so
     h^0(C, L) = #P_{D'} - rank(ev) - dim W.
Over GF(p) the result is an upper bound for the QQ value by semicontinuity (the curve
is a flat complete intersection over Z_(p) with smooth special fibre, certified in
smoothness_check.py); both primes 32003 and 1000003 are run.  Matching lower bounds come
from explicit sections (curve_sections.py).  The direct QQ route works but is slow for
k > 0 (coefficient growth); only its k = 0 entry is kept (decision D15).

Run under: uv run --isolated --no-project --with passagemath-singular python curve_cohomology.py
"""
from __future__ import annotations

import json
import random
import sys
import time
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True

import instance  # noqa: E402
import p39_base as pb  # noqa: E402
import toric_cohomology as T  # noqa: E402
import toric_core as tc  # noqa: E402
from smoothness_check import PH_terms, PR_terms, add_terms, mul_terms, scale_terms, sec_terms  # noqa: E402
from sage.all__sagemath_singular import GF, QQ, PolynomialRing, matrix  # noqa: E402

CURVES = {
    "(3,2)_1/6": (("s3", 1), ("s9", 1)),
    "(3b,1)_-2/3": (("s5", 1), ("s9", 1)),
    "(1,1)_1": (("s1", 1), ("s5", 1)),
    "(1,2)_-1/2": (("s3", 1), ("PH", 3)),
    "(3b,1)_1/3": (("s9", 1), ("PR", 3)),
}


def terms_of(name):
    if name == "PH":
        return PH_terms()
    if name == "PR":
        return PR_terms()
    return sec_terms(name)


def polytope_points(a):
    """Lattice points of P_a = {m : <m, v_r> >= -a_r}; the box is the exact vertex bound."""
    bound, bounded = T._vertices_bound(list(a), 0)
    assert bounded
    B = int(bound) + 1
    pts = []
    for m in product(range(-B, B + 1), repeat=3):
        if all(tc.dot(m, v) >= -ai for v, ai in zip(pb.RAYS, a)):
            pts.append(m)
    return pts


def choose_k(a, d1, d2, kmax=8):
    for k in range(0, kmax + 1):
        Dp = [x + k for x in a]
        F1a = T.cohomology([x - d1 for x in Dp])
        F1b = T.cohomology([x - d2 for x in Dp])
        F2 = T.cohomology([x - d1 - d2 for x in Dp])
        if F1a[1] == 0 and F1b[1] == 0 and F2[1] == 0 and F2[2] == 0:
            return k, {"H(D')": T.cohomology(Dp), "H(F1a)": F1a, "H(F1b)": F1b, "H(F2)": F2}
    raise RuntimeError("no admissible twist")


def degree_on_curve(a, d1, d2):
    Dp = tc.p_add(*[pb.D(i, c) for i, c in enumerate(a, start=1) if c]) if any(a) else {}
    K = pb.Kbar()
    if not Dp:
        return 0
    return int(pb.integrate(tc.p_mul(Dp, tc.p_mul(K, K))) * d1 * d2)


def genus(d1, d2):
    # 2g - 2 = (K_B + d1 K + d2 K) d1 K d2 K = (d1 + d2 - 1) d1 d2 Kbar^3
    return (d1 + d2 - 1) * d1 * d2 * 18 // 2 + 1


def h0_on_curve(curve, a, field, seed=7, want_sections=False):
    (n1, d1), (n2, d2) = CURVES[curve]
    k, coh = choose_k(a, d1, d2)
    Dp = [x + k for x in a]
    pts = polytope_points(Dp)
    idx = {m: i for i, m in enumerate(pts)}
    f1 = terms_of(n1)
    f2 = terms_of(n2)
    # W = f1 H0(D'-d1 K) + f2 H0(D'-d2 K) in the monomial basis of P_{D'}
    rows = []
    for f, d in ((f1, d1), (f2, d2)):
        for m in polytope_points([x - d for x in Dp]):
            row = {}
            for mm, c in f:
                t = tuple(x + y for x, y in zip(m, mm))
                row[idx[t]] = row.get(idx[t], 0) + c
            rows.append(row)
    Wmat = matrix(field, len(rows), len(pts), {(r, c): v for r, row in enumerate(rows) for c, v in row.items()})
    dimW = Wmat.rank()
    h0_Dp = len(pts) - dimW
    # explicit section e of k Kbar: product of k K-sections with coefficients from random.Random(seed)
    # (nonzero integers in [-5, 5], one per Delta_M point in sorted order)
    rng = random.Random(seed)
    Mp = instance.m_points()
    e = [((0, 0, 0), 1)]
    for _ in range(k):
        g = [(tuple(m), rng.choice([c for c in range(-5, 6) if c])) for m in Mp]
        e = mul_terms(e, g)
    # torus ring
    R = PolynomialRing(field, "a,b,c,w", order="degrevlex")
    a_, b_, c_, w_ = R.gens()

    def to_poly(terms):
        shift = max(0, -min(min(m) for m, _ in terms))
        out = R(0)
        for m, cc in terms:
            out += cc * a_ ** (m[0] + shift) * b_ ** (m[1] + shift) * c_ ** (m[2] + shift)
        return out

    I = R.ideal([to_poly(f1), to_poly(f2), to_poly(e), w_ * a_ * b_ * c_ - 1])
    gb = I.groebner_basis()
    dimZ = I.vector_space_dimension()
    expected_Z = k * degree_on_curve([1] * 11, d1, d2) if k else 0
    # normal forms of the monomials t^m, m in P_{D'}
    kb = [R(x) for x in I.normal_basis()]
    kbidx = {x: i for i, x in enumerate(kb)}
    ev_rows = []
    for m in pts:
        s = max(0, -min(m))
        mon = a_ ** (m[0] + s) * b_ ** (m[1] + s) * c_ ** (m[2] + s) * w_ ** s
        nf = mon.reduce(gb)
        row = [0] * len(kb)
        for coeff, mono in zip(nf.coefficients(), nf.monomials()):
            row[kbidx[mono]] = coeff
        ev_rows.append(row)
    if kb:
        E = matrix(field, ev_rows)
        r = E.rank()
    else:
        E = None
        r = 0
    h0 = len(pts) - r - dimW
    sections = None
    if want_sections:
        # explicit sections: ker(ev) modulo W, as coefficient vectors on the monomials t^m, m in P_{D'};
        # the section of L = D' - Z is (sum_m c_m t^m) / e
        ker = E.left_kernel().basis_matrix() if E is not None else matrix.identity(field, len(pts))
        Wb = Wmat.row_space().basis_matrix() if dimW else matrix(field, 0, len(pts))
        chosen = []
        cur = Wb
        for row in ker.rows():
            test = cur.stack(row) if cur.nrows() else matrix(field, [row])
            if test.rank() > cur.rank():
                chosen.append(row)
                cur = test
            if len(chosen) == h0:
                break
        assert len(chosen) == h0
        sections = [{"monomials": [list(pts[i]) for i in range(len(pts)) if row[i]],
                     "coefficients": [str(row[i]) for i in range(len(pts)) if row[i]]} for row in chosen]
    deg = degree_on_curve(a, d1, d2)
    g = genus(d1, d2)
    return {
        "curve": curve,
        "divisor": a,
        "field": str(field),
        "twist_k": k,
        "toric_cohomology_checks": coh,
        "n_sections_B_Dprime": len(pts),
        "dim_W": int(dimW),
        "h0_C_Dprime": int(h0_Dp),
        "riemann_roch_h0_C_Dprime": deg + k * degree_on_curve([1] * 11, d1, d2) + 1 - g,
        "dim_A_Z": int(dimZ),
        "expected_deg_Z": expected_Z,
        "Z_in_torus": int(dimZ) == expected_Z,
        "rank_eval": int(r),
        "h0": int(h0),
        "degree": deg,
        "genus": g,
        "chi": deg + 1 - g,
        "h1": int(h0) - (deg + 1 - g),
        "sections": sections,
        "e_section_terms": len(e),
    }


def candidates():
    """Toric line bundles on a genus-10 curve C (a = D6|_C, f = D1|_C, t = a - 2f).

    On C the divisors D2, D4, D5, D7, D8, D9, D10 restrict to zero (degree 0, C not inside them),
    so the toric linear equivalences m = e1, e2, e3 restrict to
        f ~ D3|_C,   D11|_C ~ 2a - 2f,   3 (D11 - D6)|_C ~ 0,
    hence Kbar|_C = K_C ~ 3a, t = a - 2f = D11 - D6 is 3-torsion, and the toric cube roots of
    2 K_C are 2D6 ~ 4f + 2t, D6 + D11 ~ 4f, 2D11 ~ 4f + t.  The toric theta characteristic is
    3a - 3f ~ 3f.  Computed here: the torsion test t (h0 = 1 iff t trivial), the consistency
    check 3D6 - Kbar ~ 0, the three cube roots, 4D1 (~ D6 + D11), 3D1 and D6."""
    v = T.divisor_vector
    three_d6_minus_kbar = [-1] * 11
    three_d6_minus_kbar[5] += 3
    return {
        "O": [0] * 11,
        "3D6-Kbar": three_d6_minus_kbar,
        "D6-2D1": v(D6=1, D1=-2),
        "D11-D6": v(D11=1, D6=-1),
        "2D1-D6": v(D6=-1, D1=2),
        "2D6": v(D6=2),
        "D6+D11": v(D6=1, D11=1),
        "2D11": v(D11=2),
        "4D1": v(D1=4),
        "3D1": v(D1=3),
        "D6": v(D6=1),
    }


OUT = HERE / "data" / "curve_cohomology_genus10.json"
GENUS10 = ["(3,2)_1/6", "(3b,1)_-2/3", "(1,1)_1"]


def main(fields):
    t0 = time.time()
    out = json.loads(OUT.read_text()) if OUT.exists() else {"method": __doc__.strip().splitlines()[0], "results": []}
    done = {(r["curve"], r["name"], r["field"]) for r in out["results"]}
    F = {"GF32003": GF(32003), "GF1000003": GF(1000003), "QQ": QQ}
    for fname in fields:
        for curve in GENUS10:
            for name, a in candidates().items():
                if (curve, name, str(F[fname])) in done:
                    continue
                res = h0_on_curve(curve, a, F[fname], want_sections=(fname == "QQ"))
                res["name"] = name
                out["results"].append(res)
                OUT.write_text(json.dumps(out, indent=1, allow_nan=False, default=str) + "\n")
                print(curve, name, fname, "h0 =", res["h0"], "h1 =", res["h1"], "Z in torus", res["Z_in_torus"],
                      "RR", res["h0_C_Dprime"] == res["riemann_roch_h0_C_Dprime"], round(time.time() - t0, 1), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] or ["GF32003", "GF1000003"])
