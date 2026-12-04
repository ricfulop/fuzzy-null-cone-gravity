"""The smooth toric 6-fold V containing the resolved fourfold Y4 (Track 22D, Task 2-3).

V = P(O + L^2 + L^3) over the lifted base X~ (frozen lift L1, L2 or L3), followed by the seven
Appendix B star subdivisions (x,y,s|e1), (y,e1|e2), (x,e2|e3), (y,e3|e4), (e2,e3|e5),
(e2,e4|e6), (e4,e5|e7) with s = zA. Base rays v are lifted to (v, -2 l, -3 l) with
L = -K_B = D_zA + D_u6 + D_u4 + D_u5 + D_u3 pulled back to X~ (l on a new ray is the sum over
its face, i.e. the pullback); fibre rays x = (0,1,0), y = (0,0,1), z = (0,-1,-1). Then
[z] = H, [x] = H + 2L, [y] = H + 3L and
    W = y^2 z - x^3 - zA^3 f3 x z^2 - zA^5 g5 z^3        (class 3H + 6L),
    B~ = pullback of the proper transform of B under the base lift.
Y4 = B~ n W^ where W^ is the proper transform under the fibre blowups. Generic sections are the
seeded integer members of members.py transported by exact monomial transforms.
"""
from __future__ import annotations

import base
import members
from toric import Fan

FIBRE_STEPS = [(("x", "y", "zA"), "e1"), (("y", "e1"), "e2"), (("x", "e2"), "e3"), (("y", "e3"), "e4"),
               (("e2", "e3"), "e5"), (("e2", "e4"), "e6"), (("e4", "e5"), "e7")]
L_COEFF = {"zA": 1, "u6": 1, "u4": 1, "u5": 1, "u3": 1}


def build_v(lift="L1"):
    xt = base.fan_lift(lift)
    lv = {n: L_COEFF.get(n, 0) for n in base.NAMES_X}
    for face, new in base.lift_steps(lift):
        lv[new] = sum(lv[f] for f in face)
    rays, names = [], []
    for v, n in zip(xt.rays, xt.names):
        rays.append(tuple(v) + (-2 * lv[n], -3 * lv[n]))
        names.append(n)
    rays += [(0, 0, 0, 0, 1, 0), (0, 0, 0, 0, 0, 1), (0, 0, 0, 0, -1, -1)]
    names += ["x", "y", "z"]
    ix, iy, iz = len(rays) - 3, len(rays) - 2, len(rays) - 1
    cones = []
    for c in xt.cones:
        for pair in ((ix, iy), (ix, iz), (iy, iz)):
            cones.append(set(c) | set(pair))
    v0 = Fan(rays, cones, names)
    v0.check_smooth()
    v0.check_complete()
    v = v0
    for face, new in FIBRE_STEPS:
        v = v.star_subdivide(face, new)
    v.check_smooth()
    v.check_complete()
    return v, xt, lv


def _embed(monos_x, xt_names, v_names, extra=None):
    """Exponent dicts on the V Cox ring from exponent tuples on X~ (plus fibre exponents)."""
    out = []
    for e in monos_x:
        d = dict(zip(xt_names, e))
        if extra:
            for k, val in extra.items():
                d[k] = d.get(k, 0) + val
        out.append(d)
    return out


def _apply_fibre_steps(dicts):
    mults = []
    for face, new in FIBRE_STEPS:
        for d in dicts:
            d[new] = sum(d.get(f, 0) for f in face)
        m = min(d[new] for d in dicts)
        for d in dicts:
            d[new] -= m
        mults.append(m)
    return mults


def y4_equations(lift="L1", seed=22041):
    """Integer term lists of B~ and W^ on the Cox ring of V, with the transform multiplicities."""
    v, xt, lv = build_v(lift)
    fx = base.fan_x()
    mem = members.random_member(seed, fx)
    steps = base.lift_steps(lift)
    # base lift: B proper, f3, g5 total
    bmon, bmult, bnames = base.transform_monomials(fx, steps, [e for _, e in mem["B"]], proper=True)
    fmon, fmult, _ = base.transform_monomials(fx, steps, [e for _, e in mem["f3"]], proper=False)
    gmon, gmult, _ = base.transform_monomials(fx, steps, [e for _, e in mem["g5"]], proper=False)
    assert bnames == xt.names
    bco = [c for c, _ in mem["B"]]
    fco = [c for c, _ in mem["f3"]]
    gco = [c for c, _ in mem["g5"]]
    # B~ in V: pullback (fibre blowups do not contain B~'s generic point -> multiplicity 0)
    bd = _embed(bmon, xt.names, v.names)
    mb = _apply_fibre_steps(bd)
    # W in V before fibre blowups
    wd, wco = [], []
    wd.append({"y": 2, "z": 1}); wco.append(1)
    wd.append({"x": 3}); wco.append(-1)
    for c, d in zip(fco, _embed(fmon, xt.names, v.names, {"zA": 3, "x": 1, "z": 2})):
        wd.append(d); wco.append(-c)
    for c, d in zip(gco, _embed(gmon, xt.names, v.names, {"zA": 5, "z": 3})):
        wd.append(d); wco.append(-c)
    mw = _apply_fibre_steps(wd)
    names = v.names
    to_t = lambda d: tuple(d.get(n, 0) for n in names)
    B_terms = list(zip(bco, map(to_t, bd)))
    W_terms = list(zip(wco, map(to_t, wd)))
    return {"V": v, "Xt": xt, "l": lv, "B": B_terms, "W": W_terms,
            "base_lift_mult_B": bmult, "fibre_mult_B": mb, "fibre_mult_W": mw}


if __name__ == "__main__":
    for L in ("L1", "L2", "L3", "L1+", "L2+", "L3+"):
        d = y4_equations(L)
        v = d["V"]
        print(L, "V rays", len(v.rays), "cones", len(v.cones), "B terms", len(d["B"]), "W terms", len(d["W"]),
              "mult B base", d["base_lift_mult_B"], "fibre B", d["fibre_mult_B"], "fibre W", d["fibre_mult_W"])
        cb = {v.monomial_class(e) for _, e in d["B"]}
        cw = {v.monomial_class(e) for _, e in d["W"]}
        print("  homogeneous:", len(cb) == 1, len(cw) == 1)
