"""Enumerate the circuits of 17A's ray configuration and test them against C.

A bistellar flip (toric flop) on a circuit Z = Z+ u Z- replaces the cones
containing one side by cones containing the other; the two toric varieties are
isomorphic away from the orbit closures V(Z+) and V(Z-).  On the graph surface
C the coordinates t, e1, f2 (SR generators xt, xe1, xf2 with x = 0 on C) and z
(Q = e0 e1 on z = 0 with SR e0 z, e1 z) never vanish.  A circuit side that
contains one of them therefore has an orbit closure disjoint from C.  This
script lists every circuit (minimal linearly dependent subset of rays), both
signed sides, whether each side is a cone of 17A's fan, and whether it
contains a coordinate that is a unit on C.  Pure Python, exact integers.
Writes flop_circuits.json.
"""
import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
UNITS_ON_C = {"t", "e1", "f2", "z"}


def rank(vecs):
    m = [[Fraction(x) for x in v] for v in vecs]
    r = 0
    cols = len(m[0]) if m else 0
    for c in range(cols):
        piv = next((i for i in range(r, len(m)) if m[i][c] != 0), None)
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        for i in range(len(m)):
            if i != r and m[i][c] != 0:
                f = m[i][c] / m[r][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        r += 1
    return r


def kernel_vector(vecs):
    """Integer relation sum k_i v_i = 0 for a circuit (1-dimensional kernel)."""
    n = len(vecs)
    dim = len(vecs[0])
    # solve A k = 0 with A columns = vecs
    a = [[Fraction(vecs[j][i]) for j in range(n)] for i in range(dim)]
    pivots = []
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, dim) if a[i][c] != 0), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        a[r] = [x / a[r][c] for x in a[r]]
        for i in range(dim):
            if i != r and a[i][c] != 0:
                f = a[i][c]
                a[i] = [x - f * y for x, y in zip(a[i], a[r])]
        pivots.append(c)
        r += 1
    free = [c for c in range(n) if c not in pivots]
    assert len(free) == 1
    k = [Fraction(0)] * n
    k[free[0]] = Fraction(1)
    for i, c in enumerate(pivots):
        k[c] = -a[i][free[0]]
    den = 1
    for x in k:
        den = den * x.denominator // __import__("math").gcd(den, x.denominator)
    k = [int(x * den) for x in k]
    g = 0
    for x in k:
        g = __import__("math").gcd(g, abs(x))
    return [x // g for x in k]


def main():
    h = json.loads((HERE / "inputs" / "p3_geometry_handoff_17A.json").read_text())
    rays = h["ambient"]["rays"]
    cones = [frozenset(c) for c in h["ambient"]["maximal_cones"]]
    faces = set()
    for c in cones:
        for k in range(len(c) + 1):
            faces.update(frozenset(s) for s in combinations(sorted(c), k))
    names = sorted(rays)
    circuits = []
    for k in range(2, 8):
        for sub in combinations(names, k):
            vecs = [rays[n] for n in sub]
            if rank(vecs) != k - 1:
                continue
            if any(rank([rays[n] for n in s]) != k - 1 for s in combinations(sub, k - 1)):
                continue
            rel = kernel_vector(vecs)
            plus = {n: c for n, c in zip(sub, rel) if c > 0}
            minus = {n: -c for n, c in zip(sub, rel) if c < 0}
            sides = []
            for side in (plus, minus):
                s = frozenset(side)
                sides.append({"rays": dict(sorted(side.items())), "is_cone": s in faces,
                              "contains_unit_on_C": bool(s & UNITS_ON_C)})
            circuits.append({"support": list(sub), "sides": sides})
    sr = [frozenset(g) for g in h["ambient"]["stanley_reisner"]]
    proj = {n: tuple(v[:3]) for n, v in rays.items()}

    def breaks_fibration(side):
        # a cone containing a, b, c and an f-ray maps onto all of the base fan
        return len({proj[n] for n in side if any(proj[n])}) >= 4

    def avoids_c(side):
        # V(side) misses C if side has a unit on C or contains an original SR set
        s = frozenset(side)
        return bool(s & UNITS_ON_C) or any(g <= s for g in sr)

    two_sided = []
    for c in circuits:
        sides = [set(s["rays"]) for s in c["sides"]]
        if min(len(s) for s in sides) < 2:
            continue
        two_sided.append({"support": c["support"],
                          "sides": [sorted(s) for s in sides],
                          "one_side_is_cone_now": any(s["is_cone"] for s in c["sides"]),
                          "breaks_fibration": any(breaks_fibration(s) for s in sides),
                          "both_sides_avoid_C": all(avoids_c(s) for s in sides)})
    flips = [c for c in circuits if any(s["is_cone"] for s in c["sides"])]
    risky = [c for c in flips if any(s["is_cone"] and not s["contains_unit_on_C"] for s in c["sides"])]
    preserving = [c for c in two_sided if not c["breaks_fibration"]]
    out = {"n_rays": len(names), "n_circuits": len(circuits),
           "n_circuits_with_a_cone_side": len(flips),
           "two_sided_circuits": two_sided,
           "n_fibration_preserving_two_sided": len(preserving),
           "fibration_preserving_flipped_now": [c["sides"] for c in preserving
                                                if c["one_side_is_cone_now"]],
           "all_fibration_preserving_sides_avoid_C": all(c["both_sides_avoid_C"] for c in preserving),
           "cone_sides_without_unit_on_C": risky,
           "circuits_with_cone_side": flips}
    (HERE / "flop_circuits.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(len(circuits), len(two_sided), len(preserving), out["all_fibration_preserving_sides_avoid_C"])
    for c in preserving:
        print(c)


if __name__ == "__main__":
    main()
