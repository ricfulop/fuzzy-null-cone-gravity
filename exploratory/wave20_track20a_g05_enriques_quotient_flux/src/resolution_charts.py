"""Local smoothness of the blow-up sequence used in euler.py.

Local model over C^3 (coordinates e0, p, q), fibre chart w = 1:
  F = y^2 + b5 x y + b3 e0^2 y - x^3 - b4 e0 x^2 - b2 e0^3 x   (a6 = 0)
with b5, b4, b3, b2 fixed affine-linear integer forms in (e0, p, q) (generic:
every codimension-2 and codimension-3 enhancement locus of the U(1)-restricted
SU(5) model is present in the chart).  The blow-ups of SEQ_SU5_U1 are applied
chart by chart; the proper transform must be divisible by exactly the stated
power of the exceptional coordinate, and every final chart must be smooth
(checked over two primes in smooth_singular.py).

This does NOT model G05's special coefficients: at G05's four base points all
of z, a_j vanish, which is outside this generic local model (see geometry.py).
"""
import sympy as sp

from common import write_json

x, y, e0, p, q = sp.symbols("x y e0 p q")


def local_model():
    b5 = 3 + 2 * e0 - p + 5 * q
    b4 = -2 + e0 + 4 * p - 3 * q
    b3 = 7 - 3 * e0 + 2 * p + q
    b2 = -5 + 4 * e0 - 2 * p + 3 * q
    # constants make the generic point generic; enhancement loci are where the
    # forms vanish, which happens inside the chart
    return sp.expand(y**2 + b5 * x * y + b3 * e0**2 * y - x**3 - b4 * e0 * x**2 - b2 * e0**3 * x)


SEQ = [(("x", "y", "e0"), 2), (("y", "e1"), 1), (("x", "e2"), 1), (("y", "e3"), 1), (("x", "y"), 1)]


def charts():
    F = local_model()
    start = {"values": {"x": x, "y": y, "e0": e0}, "eq": F, "vars": [x, y, e0, p, q], "path": []}
    cur = [start]
    mult_log = []
    for k, (names, mult) in enumerate(SEQ):
        nxt = []
        for ch in cur:
            vals = ch["values"]
            if any(vals.get(nm, 1) == 1 for nm in names):
                nxt.append(ch)
                continue
            for j, nj in enumerate(names):
                Ek = sp.Symbol("e%d" % (k + 1))
                sub = {}
                for i, ni in enumerate(names):
                    sub[vals[ni]] = Ek if i == j else Ek * vals[ni]
                eq = sp.expand(ch["eq"].xreplace(sub))
                quo, rem = sp.div(eq, Ek**mult, Ek)
                assert rem == 0, "proper transform not divisible"
                quo = sp.expand(quo)
                # exact multiplicity: quo must not be divisible by Ek again
                _, rem2 = sp.div(quo, Ek, Ek)
                mult_log.append(rem2 != 0)
                newvals = dict(vals)
                old = vals[nj]
                newvals[nj] = 1
                newvals["e%d" % (k + 1)] = Ek
                newvars = [Ek if v == old else v for v in ch["vars"]]
                nxt.append({"values": newvals, "eq": quo, "vars": newvars,
                            "path": ch["path"] + ["%d%s" % (k + 1, nj)]})
        cur = nxt
    return cur, all(mult_log)


def main():
    final, exact_mult = charts()
    systems = []
    for i, ch in enumerate(final):
        F = ch["eq"]
        vs = ch["vars"]
        systems.append({"name": "chart_%02d_%s" % (i, "-".join(ch["path"])),
                        "vars": [str(v) for v in vs],
                        "polys": [str(F)] + [str(sp.diff(F, v)) for v in vs], "test": "unit"})
    write_json("resolution_systems.json", {"u1_restricted_local_model": systems})
    info = {"n_final_charts": len(final), "multiplicities_exact": bool(exact_mult),
            "sequence": [[list(nm), m] for nm, m in SEQ]}
    write_json("t1_resolution_info.json", info)
    return info


if __name__ == "__main__":
    print(main())
