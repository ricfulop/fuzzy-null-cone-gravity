"""Independent smoothness spot-check of 17A's fourfold on a subset of charts.

Method (deliberately different from 17A's charts.py): no linear elimination of Q
and no forced-zero overlap trick; on each chart the full ideal
(Q, P, all 2x2 minors of Jac(Q, P)) is tested for being the unit ideal over
GF(65521), a prime 17A did not use.  The fourfold is 17A's explicit instance
(handoff coefficients, tuned d9, d10).  Because the ambient toric variety is
proper over Z and the equations have integer coefficients, an empty singular
scheme modulo p on charts covering Y implies Y_Q is smooth there.
Usage: smooth_subset.py [chart indices...]; writes smooth_subset.json.
"""
import json
import sys
import time
from math import prod
from pathlib import Path

from sage.all__sagemath_singular import GF, PolynomialRing, matrix

from c_charts import MONOMIALS, base_poly, load

HERE = Path(__file__).resolve().parent
PRIME = 65521


def chart_unit(cone, coeffs, w2=None):
    names = sorted(cone)
    R = PolynomialRing(GF(PRIME), names, order="degrevlex")
    gens = dict(zip(names, R.gens()))
    v = lambda n: gens.get(n, R.one())
    w = v("f0") * v("f1") * v("f2")
    a, b, c = v("a"), v("b"), v("c")
    d = {i: base_poly(R, cf, w, a, b, c) for i, cf in coeffs.items()}
    W2 = w * a + a**2 + b * c if w2 is None else base_poly(R, w2, w, a, b, c)
    Q = v("e0") * v("e1") - W2
    P = sum(d[i] * prod(v(n) for n in mono.split()) for i, mono in MONOMIALS.items())
    jac = matrix(R, [[f.derivative(t) for t in R.gens()] for f in (Q, P)])
    gb = R.ideal([Q, P, *jac.minors(2)]).groebner_basis()
    return len(gb) == 1 and gb[0] == 1


def main(idx):
    amb, coeffs, _ = load()
    cones = [c for c in amb["maximal_cones"] if "z" not in c]
    out = []
    for i in idx:
        t0 = time.time()
        u = chart_unit(cones[i], coeffs)
        out.append({"index": i, "cone": sorted(cones[i]), "unit": bool(u),
                    "seconds": round(time.time() - t0, 1)})
        print(json.dumps(out[-1]), flush=True)
    res = {"prime": PRIME, "charts_total_z_free": len(cones), "checked": out}
    (HERE / "smooth_subset.json").write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main([int(a) for a in sys.argv[1:]] or list(range(39)))
