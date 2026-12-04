"""Task 1 exact geometry certificates for the generic Gamma-invariant tetraquadric.

Run (Singular via passagemath):
  uv run --isolated --no-project --with passagemath-singular==10.8.15 python -I -B geometry_checks.py
Writes results/geometry_checks.json.

Certificates:
  * smoothness: in each of the 16 affine charts of (P1)^4 the ideal (f, grad f) has Groebner basis {1}
    over GF(p) for the good primes p in SMOOTH_PRIMES (no singular point of the reduction over the
    algebraic closure of GF(p)).  Since X is projective over Z_(p), the image in Spec Z_(p) of the
    closed non-smooth locus is closed; a closed subset missing the closed point is empty, so the
    generic fibre X_QQ is smooth.  (A direct QQ Groebner run stalled on coefficient growth.);
  * freeness: f is nonzero at all 48 fixed points of the three non-identity elements of Gamma
    (exact Gaussian-integer arithmetic, pure Python);
  * Mori/Kahler cone witness: for each i, the coefficients of the three quadratic monomials in the
    i-th P1 vanish simultaneously on a zero-dimensional scheme of length 48 in the remaining (P1)^3
    (affine chart count over GF(p)); each such point gives a whole fibre P1 inside X of class e_i.
"""
from __future__ import annotations

import json
import os
import sys
from itertools import product

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from tetraquadric import random_invariant_poly  # noqa: E402

SEED = 20261203
SMOOTH_PRIMES = (32003, 1000003)


def fixed_points():
    """Fixed points on P1 (as Gaussian-integer pairs) of g1=diag(1,-1), g2=swap, g12=[[0,1],[-1,0]]."""
    return {
        "g1": [((1, 0), (0, 0)), ((0, 0), (1, 0))],
        "g2": [((1, 0), (1, 0)), ((1, 0), (-1, 0))],
        "g12": [((1, 0), (0, 1)), ((1, 0), (0, -1))],
    }


def gmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def gpow(a, e):
    r = (1, 0)
    for _ in range(e):
        r = gmul(r, a)
    return r


def eval_poly_gauss(poly, pt):
    tot = (0, 0)
    for mono, c in poly.items():
        term = (c, 0)
        for (e0, e1), (x0, x1) in zip(mono, pt):
            term = gmul(term, gpow(x0, e0))
            term = gmul(term, gpow(x1, e1))
        tot = (tot[0] + term[0], tot[1] + term[1])
    return tot


def freeness(poly):
    out = {}
    ok = True
    for g, pts in fixed_points().items():
        vals = []
        for combo in product(pts, repeat=4):
            v = eval_poly_gauss(poly, combo)
            vals.append(v)
            if v == (0, 0):
                ok = False
        out[g] = {"n_fixed_points_on_A": len(vals), "min_abs2": min(a * a + b * b for a, b in vals)}
    out["free"] = ok
    return out


def singular_checks(poly, prime):
    from sage.all__sagemath_singular import GF, PolynomialRing

    QQ = GF(prime)
    names = [f"x{i}{j}" for i in range(4) for j in range(2)]
    R = PolynomialRing(QQ, names)
    X = R.gens()
    f = R(0)
    for mono, c in poly.items():
        term = R(c)
        for i, (e0, e1) in enumerate(mono):
            term *= X[2 * i] ** e0 * X[2 * i + 1] ** e1
        f += term
    charts = []
    smooth = True
    for choice in product((0, 1), repeat=4):
        # set x_{i,choice_i} = 1, keep the other coordinate as affine variable
        sub = {}
        aff = []
        for i, ch in enumerate(choice):
            sub[X[2 * i + ch]] = R(1)
            aff.append(X[2 * i + (1 - ch)])
        g = f.subs(sub)
        gens = [g] + [g.derivative(v) for v in aff]
        S = PolynomialRing(QQ, [str(v) for v in aff])
        I = S.ideal([S(h) for h in gens])
        gb = I.groebner_basis()
        is_unit = (len(gb) == 1 and gb[0] == S(1))
        smooth = smooth and is_unit
        charts.append({"chart": list(choice), "groebner_is_one": bool(is_unit)})
    # Mori witnesses: fibre curves of the projection forgetting factor i
    fibres = []
    for i in range(4):
        others = [r for r in range(4) if r != i]
        x0, x1 = X[2 * i], X[2 * i + 1]
        coeffs = []
        for (a, b) in ((2, 0), (1, 1), (0, 2)):
            cpoly = R(0)
            for mono, c in poly.items():
                if mono[i] == (a, b):
                    term = R(c)
                    for r in others:
                        e0, e1 = mono[r]
                        term *= X[2 * r] ** e0 * X[2 * r + 1] ** e1
                    cpoly += term
            coeffs.append(cpoly)
        sub = {X[2 * r]: R(1) for r in others}
        aff = [X[2 * r + 1] for r in others]
        S = PolynomialRing(QQ, [str(v) for v in aff])
        I = S.ideal([S(h.subs(sub)) for h in coeffs])
        dim = I.dimension()
        vd = I.vector_space_dimension() if dim == 0 else None
        fibres.append({"factor": i + 1, "ideal_dim": int(dim), "affine_length": int(vd) if vd is not None else None})
    return {"smooth": bool(smooth), "charts": charts, "mori_fibres": fibres}


def main():
    poly, coeffs = random_invariant_poly(SEED)
    out = {
        "seed": SEED,
        "invariant_coefficients": coeffs,
        "n_terms": len(poly),
        "freeness": freeness(poly),
    }
    out["singular"] = {str(p): singular_checks(poly, p) for p in SMOOTH_PRIMES}
    out["smooth_all_primes"] = all(v["smooth"] for v in out["singular"].values())
    path = os.path.join(HERE, "results", "geometry_checks.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True, allow_nan=False)
    print(json.dumps({"free": out["freeness"]["free"], "smooth": out["smooth_all_primes"],
                      "fibres": {p: v["mori_fibres"] for p, v in out["singular"].items()}}))


if __name__ == "__main__":
    main()
