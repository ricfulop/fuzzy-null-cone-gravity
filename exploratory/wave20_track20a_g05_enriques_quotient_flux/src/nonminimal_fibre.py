"""Leading-order local model at G05's (4,6,12) points and the fibre of the
SEQ_SU5_U1 blow-up sequence over them (input to the X19B point-fibre screen).

At each base point (u0 = eps v0, m1 = m2 = 0, n = 1, s = +-1) of the skew
system, z and every a_j vanish to order exactly 1 (geometry.py), and the linear
parts of (z, a5, a4, a3, a2) have rank 3 (checked below).  Keeping only those
linear parts gives a model that is weighted homogeneous (base coordinates
weight 1, x weight 2, y weight 3): the leading-order structure of W4 at the
point.  We shift x -> x + z^2, y -> y + z^3 (tau to the origin), apply the
blow-ups of euler.SEQ_SU5_U1 chart by chart, and hand Singular, per chart:
  * the dimension of the fibre over the base point, V(F, e0_orig, p, q);
  * whether the chart is smooth along that fibre.
A two-dimensional fibre component is what the X19B screen tests.  The result is
for this leading-order model and this resolution sequence only (label MODEL).
"""
import sympy as sp

from common import write_json
import model as M
from geometry import lam, t

x, y, e0, p, q = sp.symbols("x y e0 p q")
SEQ = [(("x", "y", "e0"), 2), (("y", "e1"), 1), (("x", "e2"), 1), (("y", "e3"), 1), (("x", "y"), 1)]


def leading_model(eps, member_name="generic"):
    mem = M.member(member_name)
    sub = {M.u0: 1, M.v0: eps + lam * t, M.n: 1, M.m1: lam * M.m1, M.m2: lam * M.m2}
    lin = {k: sp.Poly(sp.expand(mem[k].xreplace(sub)), lam).coeff_monomial(lam)
           for k in ("z", "a5", "a4", "a3", "a2", "a0")}
    J = sp.Matrix([[sp.diff(lin[k], v) for v in (t, M.m1, M.m2)] for k in ("z", "a5", "a4", "a3", "a2")])
    rank = J.rank()
    # coordinates: e0 = z_lin, and the two remaining base coordinates p, q
    zl = lin["z"]
    solve_var = next(v for v in (M.m1, t, M.m2) if sp.diff(zl, v) != 0)
    others = [v for v in (t, M.m1, M.m2) if v != solve_var]
    sol = sp.solve(sp.Eq(zl, e0), solve_var)[0]
    ren = {others[0]: p, others[1]: q}
    a = {k: sp.expand(lin[k].subs(solve_var, sol).xreplace(ren)) for k in ("a5", "a4", "a3", "a2", "a0")}
    # clear denominators by the isomorphic linear rescaling (e0, p, q) -> d (e0, p, q);
    # then z = d e0 and the Tate coefficients scale accordingly (integral input for Singular)
    d = sp.ilcm(*[sp.fraction(c)[1] for v in a.values() for c in sp.Poly(v, e0, p, q).coeffs()])
    if d != 1:
        sc = {e0: d * e0, p: d * p, q: d * q}
        a = {k: sp.expand(v.xreplace(sc)) for k, v in a.items()}
        zexpr = d * e0
    else:
        zexpr = e0
    zz = zexpr
    F = (-y**2 + x**3 + a["a5"] * x * y + a["a4"] * zz * x**2 + a["a3"] * zz**2 * y
         + a["a2"] * zz**3 * x + a["a0"] * zz**5)
    Fs = sp.expand(F.xreplace({x: x + zz**2, y: y + zz**3}))
    const = sp.expand(Fs.subs({x: 0, y: 0}))
    return Fs, rank, const, {k: str(v) for k, v in a.items()}, int(d)


def blowups(F):
    start = {"values": {"x": x, "y": y, "e0": e0}, "eq": F, "vars": [x, y, e0, p, q],
             "path": [], "orig_e0": e0}
    cur = [start]
    exact = []
    for k, (names, mult) in enumerate(SEQ):
        nxt = []
        for ch in cur:
            vals = ch["values"]
            if any(vals.get(nm, 1) == 1 for nm in names):
                nxt.append(ch)
                continue
            for j, nj in enumerate(names):
                Ek = sp.Symbol("e%d" % (k + 1))
                sub = {vals[ni]: (Ek if i == j else Ek * vals[ni]) for i, ni in enumerate(names)}
                eq = sp.expand(ch["eq"].xreplace(sub))
                quo, rem = sp.div(eq, Ek**mult, Ek)
                assert rem == 0, "proper transform not divisible"
                quo = sp.expand(quo)
                _, rem2 = sp.div(quo, Ek, Ek)
                exact.append(rem2 != 0)
                newvals = dict(vals)
                old = vals[nj]
                newvals[nj] = 1
                newvals["e%d" % (k + 1)] = Ek
                newvars = [Ek if v == old else v for v in ch["vars"]]
                nxt.append({"values": newvals, "eq": quo, "vars": newvars,
                            "path": ch["path"] + ["%d%s" % (k + 1, nj)],
                            "orig_e0": sp.expand(ch["orig_e0"].xreplace(sub))})
        cur = nxt
    return cur, all(exact)


def main():
    systems = {}
    info = {}
    for eps in (1, -1):
        Fs, rank, const, coeffs, dd = leading_model(eps)
        final, exact = blowups(Fs)
        key = "eps%+d" % eps
        info[key] = {"linear_part_rank": int(rank), "shifted_constant_term_zero": const == 0,
                     "linear_coefficients": coeffs, "rescaling_d": dd, "n_final_charts": len(final),
                     "multiplicities_exact": bool(exact)}
        rows = []
        for i, ch in enumerate(final):
            Fc = ch["eq"]
            vs = ch["vars"]
            rows.append({"name": "chart_%02d_%s" % (i, "-".join(ch["path"])),
                         "vars": [str(v) for v in vs],
                         "polys": [str(Fc)] + [str(sp.diff(Fc, v)) for v in vs],
                         "fibre": [str(ch["orig_e0"]), "p", "q"],
                         "test": "fibre"})
        systems["nonminimal_" + key] = rows
    write_json("nonminimal_systems.json", systems)
    write_json("t2_nonminimal_model.json", info)
    return info


if __name__ == "__main__":
    print(main())
