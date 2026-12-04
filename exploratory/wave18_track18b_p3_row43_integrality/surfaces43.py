"""Chart-by-chart QQ certificates for the explicit surfaces of Track 18B (passagemath-singular).

PROVENANCE: chart logic adapted from Audit X17A, commit 1ab4db9,
exploratory/wave17_audit_x17a_matter_parity_p3/c_charts.py:chart (affine chart
C^6 per z-free maximal cone, ideal membership of P, Jacobian-minor smoothness).
Track 18B changes: twelve surfaces on two members, the split identities and
the forced-zero bookkeeping are new.

For every surface S = V(g1, g2, g3, g4) (generators listed in SPECS) and every
z-free maximal cone (A = {Q = 0} lies in z != 0) we certify over QQ:
  (1) Q and P lie in J = (g1..g4): S is contained in Y scheme-theoretically;
  (2) dim V(J) = 2 or V(J) is empty on the chart: the intersection is proper,
      so the cycle of V(J) has pushforward class g1 g2 g3 g4 in the Chow ring;
  (3) J + (4x4 minors of Jac(g1..g4)) = (1): V(J) is a smooth complete
      intersection (in particular reduced), which licenses c(N_{S/Y}).
(1) and (2) alone ("in_Y_proper") already make the class integral on Y.
For each split pair we certify (union generators) = J_S cap J_S' on every chart:
the cycle of the union (a divisor-product cycle or a fibral surface over the
line) is exactly S + S'.
Usage: surfaces43.py [names...]; writes surfaces43.json (saved after every surface).
"""
import json
import sys
import time
from math import prod
from pathlib import Path

from sage.all__sagemath_singular import QQ, PolynomialRing, matrix

from members43 import LINE, member
from toric43 import MONOMIALS, build_fan

HERE = Path(__file__).resolve().parent

# name -> (member, generator expressions); evaluated in the chart by gens()
SPECS = {
    "C_x": ("tun", ["Q", "p0", "x", "y*f1*f2 - ell*s"]),
    "C_x_sheet2": ("tun", ["Q", "p0", "x", "d8*y - m*f0*s"]),
    "C_t": ("tun", ["Q", "pt", "t", "y - lam*f0*s"]),
    "C_t_sheet2": ("tun", ["Q", "pt", "t", "d1*y + (lam*d1 + d2)*f0*s"]),
    "C_s": ("tun", ["Q", "ps", "s", "e0*x - mu*z*f2*t"]),
    "C_s_sheet2": ("tun", ["Q", "ps", "s", "d1*x - mu*d8*e1*f2*t"]),
    "C_y": ("tun", ["Q", "py", "y", "e0*f0*f1*x - d10*z*t"]),
    "C_y_sheet2": ("tun", ["Q", "py", "y", "d3*x - e1*f2*t"]),
    "E1_line": ("gen", ["e1", "L1", "L2", "P"]),
    "E0_line": ("gen", ["e0", "L1", "L2", "P"]),
    "S32_xline": ("gen", ["Q", "f1", "d6*x + d9*e1*f2*t", "d7*x + d10*e1*f2*t"]),
    "S32_yline": ("gen", ["Q", "f1", "d6*y + d7*f0*s", "d9*y + d10*f0*s"]),
    # section surfaces inside the fibral divisors over the line l of W2 (new in 18B)
    "E1s_section": ("e1s", ["e1", "L1", "L2", "s"]),
    "E1s_residual": ("e1s", ["e1", "L1", "L2", "e0*f0*f1*x*(d2*y + d3*f0*s) + z*t*(d6*y + d7*f0*s)"]),
    "E0y_section": ("e0y", ["e0", "L1", "L2", "y"]),
    "E0y_residual": ("e0y", ["e0", "L1", "L2", "x*(d5*f1*f2*y + d6*s) + e1*f2*t*(d8*f1*f2*y + d9*s)"]),
}
# (S, S', member, generators of the union): V(union) = S + S' as ideals, chart by chart
SPLITS = [
    ("C_x", "C_x_sheet2", "tun", ["Q", "P", "p0", "x"]),
    ("C_t", "C_t_sheet2", "tun", ["Q", "P", "pt", "t"]),
    ("C_s", "C_s_sheet2", "tun", ["Q", "P", "ps", "s"]),
    ("C_y", "C_y_sheet2", "tun", ["Q", "P", "py", "y"]),
    ("E1_line", "E0_line", "gen", ["Q", "P", "L1", "L2"]),
    ("E1s_section", "E1s_residual", "e1s", ["e1", "L1", "L2", "P"]),
    ("E0y_section", "E0y_residual", "e0y", ["e0", "L1", "L2", "P"]),
]


def base_poly(ring, coeff, base):
    return sum(ring(c) * prod(u ** k for u, k in zip(base, e)) for e, c in coeff.items())


def chart_env(ring, cone, mem):
    gens = ring.gens()
    coords = dict(zip(cone, gens))
    v = lambda n: coords.get(n, ring.one())
    w = v("f0") * v("f1") * v("f2")
    base = (w, v("a"), v("b"), v("c"))
    lin = lambda t: sum(ring(k) * u for k, u in zip(t, base))
    W2 = base_poly(ring, mem["W2"], base)
    d = {i: base_poly(ring, p, base) for i, p in mem["d"].items()}
    env = {n: v(n) for n in ("a", "b", "c", "f0", "f1", "f2", "e0", "e1", "z", "x", "t", "y", "s")}
    env["Q"] = v("e0") * v("e1") - v("z") * W2
    env["P"] = sum(d[i] * prod(v(n) for n in m.split()) * (1 if "e0" in m.split() else v("z"))
                   for i, m in MONOMIALS.items())
    env.update({f"d{i}": p for i, p in d.items()})
    env["L1"], env["L2"] = lin(LINE[0]), lin(LINE[1])
    if "planes" in mem:
        for k, t in mem["planes"].items():
            env[k] = lin(t)
        gd = mem["graph_data"]
        env["ell"] = lin(gd["ell"])
        env["m"], env["lam"], env["mu"] = ring(gd["m"]), ring(gd["lam"]), ring(gd["mu"])
    return env


def evaluate(expr, env):
    return eval(expr, {"__builtins__": {}}, env)


def certify_surface(name, cones):
    mem_name, exprs = SPECS[name]
    mem = member(mem_name)
    ring = PolynomialRing(QQ, [f"u{i}" for i in range(6)], order="degrevlex")
    charts = []
    for cone in cones:
        t0 = time.time()
        env = chart_env(ring, cone, mem)
        g = [ring(evaluate(e, env)) for e in exprs]
        J = ring.ideal(g)
        gb = J.groebner_basis()
        rec = {"cone": list(cone)}
        if list(gb) == [1]:
            rec.update(meets=False)
        else:
            jac = matrix(ring, [[h.derivative(u) for u in ring.gens()] for h in g])
            rec.update(meets=True,
                       Q_in_J=env["Q"].reduce(gb) == 0,
                       P_in_J=env["P"].reduce(gb) == 0,
                       dimension=int(J.dimension()),
                       smooth_ci=list((J + ring.ideal(jac.minors(4))).groebner_basis()) == [1])
        rec["seconds"] = round(time.time() - t0, 2)
        charts.append(rec)
    met = [c for c in charts if c["meets"]]
    in_y = bool(met) and all(c["Q_in_J"] and c["P_in_J"] and c["dimension"] == 2 for c in met)
    smooth = bool(met) and all(c["smooth_ci"] for c in met)
    return {"member": mem_name, "generators": exprs, "n_charts_met": len(met),
            "in_Y_proper": in_y, "smooth": smooth, "certified": in_y and smooth, "charts": charts}


def certify_split(spec, cones):
    s1, s2, mem_name, union = spec
    mem = member(mem_name)
    ring = PolynomialRing(QQ, [f"u{i}" for i in range(6)], order="degrevlex")
    ok = True
    for cone in cones:
        env = chart_env(ring, cone, mem)
        J1 = ring.ideal([ring(evaluate(e, env)) for e in SPECS[s1][1]])
        J2 = ring.ideal([ring(evaluate(e, env)) for e in SPECS[s2][1]])
        K = ring.ideal([ring(evaluate(e, env)) for e in union])
        ok = ok and (K == J1.intersection(J2))
    return {"surfaces": [s1, s2], "member": mem_name, "union_generators": union,
            "identity_holds": bool(ok)}


def main(names):
    rays, cones = build_fan()
    zfree = sorted(tuple(sorted(c)) for c in cones if "z" not in c)
    out_path = HERE / "surfaces43.json"
    res = json.loads(out_path.read_text()) if out_path.exists() else {}
    res.setdefault("surfaces", {})
    res.setdefault("splits", {})
    res["n_z_free_charts"] = len(zfree)
    for name in names:
        if name in SPECS:
            t0 = time.time()
            res["surfaces"][name] = certify_surface(name, zfree)
            res["surfaces"][name]["seconds"] = round(time.time() - t0, 1)
            print(name, res["surfaces"][name]["certified"], res["surfaces"][name]["n_charts_met"],
                  res["surfaces"][name]["seconds"], flush=True)
        else:
            spec = next(s for s in SPLITS if f"{s[0]}+{s[1]}" == name)
            t0 = time.time()
            res["splits"][name] = certify_split(spec, zfree)
            print(name, res["splits"][name]["identity_holds"], round(time.time() - t0, 1), flush=True)
        out_path.write_text(json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    args = sys.argv[1:] or list(SPECS) + [f"{s[0]}+{s[1]}" for s in SPLITS]
    main(args)
