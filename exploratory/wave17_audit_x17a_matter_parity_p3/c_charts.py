"""Chart-by-chart certificate for 17A's graph surface C on 17A's explicit instance.

Inputs are DATA read from 17A's committed handoff (25897e0, path
exploratory/wave17_track17a_matter_parity_p3/p3_geometry_handoff.json, copied
to inputs/p3_geometry_handoff_17A.json): rays, maximal cones and the integer
coefficient table.  All algebra below is new code for this audit.

For every maximal cone without z (A lies in z != 0) the affine chart is C^6 in
the cone's coordinates.  With J = (Q, p0, x, g), g = y f1 f2 - s l, we certify
over QQ:
  (1) P lies in J                       (C is contained in Y, scheme-theoretically)
  (2) J is prime of dimension 2 or J = (1)
  (3) V(J) is smooth (J + 4x4 Jacobian minors = (1))
  (4) Y is smooth along C (J + 2x2 minors of Jac(Q,P) = (1))
  (5) J + (v) for v in {f1, f0, y, e0}: radical, with the expected base image
and the tuned identities d9 = -d8 l - w m + p0 L9, d10 = l m + p0 L10.
Writes c_charts.json.
"""
import json
import sys
from itertools import combinations
from math import prod
from pathlib import Path

from sage.all__sagemath_singular import QQ, PolynomialRing, matrix

from ambient_twist import MONOMIALS, load  # noqa: F401  (pure-Python data access)

HERE = Path(__file__).resolve().parent
def base_poly(ring, coeff, w, a, b, c):
    return sum(ring(cf) * w**e[0] * a**e[1] * b**e[2] * c**e[3] for e, cf in coeff.items())


def tuned_identities(coeffs, obs):
    R = PolynomialRing(QQ, ["w", "a", "b", "c"])
    w, a, b, c = R.gens()
    lin = lambda t: t[0] * w + t[1] * a + t[2] * b + t[3] * c
    p0, ell, m = lin(obs["plane"]), lin(obs["ell"]), lin(obs["m"])
    L9, L10 = lin(obs["L9"]), lin(obs["L10"])
    d = {i: base_poly(R, cf, w, a, b, c) for i, cf in coeffs.items()}
    return {"d9_tuned": d[9] == -d[8] * ell - w * m + p0 * L9,
            "d10_tuned": d[10] == ell * m + p0 * L10,
            "quadratic_vanishes_on_plane": ((d[8] * ell**2 + d[9] * ell + d[10] * w) % p0) == 0,
            "special_point": [0, 1, -2, 1]}


def chart(cone, coeffs, obs, w2=None):
    names = sorted(cone)
    R = PolynomialRing(QQ, names, order="degrevlex")
    gens = dict(zip(names, R.gens()))
    v = lambda n: gens.get(n, R.one())
    w = v("f0") * v("f1") * v("f2")
    a, b, c = v("a"), v("b"), v("c")
    lin = lambda t: t[0] * w + t[1] * a + t[2] * b + t[3] * c
    d = {i: base_poly(R, cf, w, a, b, c) for i, cf in coeffs.items()}
    W2 = w * a + a**2 + b * c if w2 is None else base_poly(R, w2, w, a, b, c)
    Q = v("e0") * v("e1") - v("z") * W2
    P = sum(d[i] * prod(v(n) for n in mono.split()) * (v("z") if "e0" not in mono.split() else 1)
            for i, mono in MONOMIALS.items())
    g = v("y") * v("f1") * v("f2") - v("s") * lin(obs["ell"])
    J = R.ideal([Q, lin(obs["plane"]), v("x"), g])
    out = {"cone": names}
    if J.dimension() < 0:
        out["meets_C"] = False
        out["P_in_J"] = True
        return out
    out["meets_C"] = True
    out["P_in_J"] = P.reduce(J.groebner_basis()) == 0
    out["dimension"] = int(J.dimension())
    primes = J.minimal_associated_primes()
    out["prime"] = len(primes) == 1 and J.radical() == J
    jac = matrix(R, [[f.derivative(t) for t in R.gens()] for f in J.gens()])
    out["C_smooth"] = (J + R.ideal(jac.minors(4))).dimension() < 0
    jy = matrix(R, [[f.derivative(t) for t in R.gens()] for f in (Q, P)])
    out["Y_smooth_along_C"] = (J + R.ideal(jy.minors(2))).dimension() < 0
    curves = {}
    for name in ("f1", "f0", "y", "e0"):
        if name not in gens:
            continue
        K = J + R.ideal([gens[name]])
        if K.dimension() < 0:
            continue
        comps = K.minimal_associated_primes()
        base_img = []
        for pr in comps:
            # image in the base: eliminate fibre coordinates
            fib = [gens[n] for n in names if n not in ("a", "b", "c", "f0", "f1", "f2")]
            el = pr.elimination_ideal(fib) if fib else pr
            base_img.append(str(el.gens()))
        curves[name] = {"dimension": int(K.dimension()), "components": len(comps),
                        "radical": K.radical() == K, "base_image": base_img}
    out["curves"] = curves
    return out


def main():
    amb, coeffs, obs = load()
    cones = [c for c in amb["maximal_cones"] if "z" not in c]
    res = {"tuned": tuned_identities(coeffs, obs), "charts": []}
    print(res["tuned"], flush=True)
    for cone in cones:
        r = chart(cone, coeffs, obs)
        res["charts"].append(r)
        print(json.dumps(r), flush=True)
    (HERE / "c_charts.json").write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
