"""The Li-Taylor ambient X (arXiv:2401.00040 Table 1), the base B, and the frozen class of
crepant base lifts (Track 22D). Independent toric implementation.

Cox coordinates of X (ray order of Table 1):
  u1 F_E1+F_F, u2 F_E2+F_F, u3 F_F, u4 F_E1, u5 F_E2, u6 F_sigma, u7 F_sigma+F_E1+F_E2+F_F,
  zA = sigma_A (ray (0,0,0,-1)), wA = sigma_A + 4F_sigma + 3F_E1 (ray (0,0,0,1)).
"""
from __future__ import annotations

import itertools

from toric import Fan

RAYS_X = [(1, 0, 0, 0), (0, 1, 0, 0), (-1, -1, -1, 0), (-1, 0, -1, -3), (0, -1, -1, 0),
          (0, 0, -1, -4), (0, 0, 1, 0), (0, 0, 0, -1), (0, 0, 0, 1)]
NAMES_X = ["u1", "u2", "u3", "u4", "u5", "u6", "u7", "zA", "wA"]
DP2_CYCLE = ["u1", "u2", "u4", "u3", "u5"]      # cyclic order of the dP2 rays


def fan_x():
    """X: P1-bundle over the P1-bundle A over dP2. 20 maximal cones built from the product
    structure, then checked smooth and complete independently."""
    idx = {n: i for i, n in enumerate(NAMES_X)}
    cones = []
    for k in range(5):
        a, b = DP2_CYCLE[k], DP2_CYCLE[(k + 1) % 5]
        for s in ("u6", "u7"):
            for t in ("zA", "wA"):
                cones.append({idx[a], idx[b], idx[s], idx[t]})
    fan = Fan(RAYS_X, cones, NAMES_X)
    fan.check_smooth()
    fan.check_complete()
    return fan


# Classes in the paper's basis, as toric representatives on X.
SIGMA_A = {"zA": 1}
F_SIGMA, F_E1, F_E2, F_F = {"u6": 1}, {"u4": 1}, {"u5": 1}, {"u3": 1}


def lin(fan, *terms):
    """Combine (coeff, {name: coeff}) terms into an index dict on `fan`."""
    out = {}
    for c, d in terms:
        for k, v in d.items():
            i = fan.index(k)
            out[i] = out.get(i, 0) + c * v
    return {k: v for k, v in out.items() if v}


def class_B(fan):
    return lin(fan, (1, SIGMA_A), (5, F_SIGMA), (5, F_E1), (2, F_E2), (3, F_F))


def class_L(fan):
    """-K_B as an ambient class: sigma_A + F_sigma + F_E1 + F_E2 + F_F."""
    return lin(fan, (1, SIGMA_A), (1, F_SIGMA), (1, F_E1), (1, F_E2), (1, F_F))


def class_f3(fan):
    """-4K_B - 3 Sigma = sigma_A + 4(F_sigma+F_E1+F_E2+F_F)."""
    return lin(fan, (1, SIGMA_A), (4, F_SIGMA), (4, F_E1), (4, F_E2), (4, F_F))


def class_g5(fan):
    """-6K_B - 5 Sigma = sigma_A + 6(F_sigma+F_E1+F_E2+F_F)."""
    return lin(fan, (1, SIGMA_A), (6, F_SIGMA), (6, F_E1), (6, F_E2), (6, F_F))


# ---------------------------------------------------------------------- the frozen lift class
# Base blowups (star subdivisions of X along toric surfaces inside {wA = 0}):
#   r1 = wA + u6 (first A2 step), r2 = wA + r1 (second A2 step), r3 = wA + u4 (A1 step).
# The three admissible orders give the three triangulations of the triangle (wA, u6, u4)
# that use r1, r2, r3 (decisions.tsv L002). Each order is a sequence of blowups.
LIFT_ORDERS = {
    "L1": [(("wA", "u6"), "r1"), (("wA", "r1"), "r2"), (("wA", "u4"), "r3")],
    "L2": [(("wA", "u4"), "r3"), (("wA", "u6"), "r1"), (("wA", "r1"), "r2")],
    "L3": [(("wA", "u6"), "r1"), (("wA", "u4"), "r3"), (("wA", "r1"), "r2")],
}


# AMD001 (appended after the gate, decisions.tsv): every frozen lift leaves four forced
# ordinary double points of B~ (one over Gamma3 n C_R on {wA = r2 = 0}, two over Gamma2 n C_R on
# {wA = r3 = 0}, one over Gamma3 n Gamma2 on {wA = r2 = r3 = 0}; J1 in task2_smooth.py). The amended lift
# "Lk+" appends two crepant small-resolution steps along the toric surfaces {wA = r2 = 0} and
# {wA = r3 = 0}: r4 = wA + r2, r5 = wA + r3.
AMD_EXTRA = [(("wA", "r2"), "r4"), (("wA", "r3"), "r5")]


def lift_steps(name):
    if name.endswith("+"):
        return LIFT_ORDERS[name[:-1]] + AMD_EXTRA
    return LIFT_ORDERS[name]


def fan_lift(name):
    fan = fan_x()
    for face, new in lift_steps(name):
        fan = fan.star_subdivide(face, new)
    fan.check_smooth()
    fan.check_complete()
    return fan


def triangle_cones(fan):
    """The 3-cones of the subdivided triangle (wA, u6, u4) and its images (for the freeze)."""
    want = {fan.index(n) for n in ("wA", "u6", "u4", "r1", "r2", "r3") if n in fan.names}
    out = set()
    for c in fan.cones:
        s = c & want
        if len(s) == 3:
            out.add(tuple(sorted(fan.names[i] for i in s)))
    return sorted(out)


# ---------------------------------------------------------------------- monomial transforms
def transform_monomials(coarse, fine_steps, monos, proper=True):
    """Push Cox monomials of `coarse` through star subdivisions `fine_steps` (list of
    (face_names, new_name)). Each subdivision substitutes u -> u * e for u in the face; the
    proper transform then divides by the largest common power of e. Returns (monos, mults)."""
    names = list(coarse.names)
    cur = [dict(zip(names, m)) for m in monos]
    mults = []
    for face, new in fine_steps:
        for d in cur:
            d[new] = sum(d.get(f, 0) for f in face)
        m = min(d[new] for d in cur) if cur else 0
        if proper:
            for d in cur:
                d[new] -= m
        mults.append(m)
        names.append(new)
    return [tuple(d.get(n, 0) for n in names) for d in cur], mults, names


if __name__ == "__main__":
    fx = fan_x()
    print("X cones", len(fx.cones))
    for L in LIFT_ORDERS:
        f = fan_lift(L)
        print(L, len(f.rays), len(f.cones), triangle_cones(f))
