"""Toric phases adjacent to the row-43 fan: circuits, valid bistellar flips (pure Python).

PROVENANCE: the circuit enumeration and the fibration test follow Audit X17A,
commit 1ab4db9, exploratory/wave17_audit_x17a_matter_parity_p3/flop_circuits.py
(minimal dependent subsets, signed sides, projection to the base fan).  New in
Track 18B: the bistellar flip itself with its link-condition check, the
smoothness/completeness check of every flipped fan (toric43.check_fan), and the
test whether the flop locus V(Z+) u V(Z-) can meet the obstruction surface
S = {e1 = L1 = L2 = s = 0}.  Writes phases43.json; geometry in each phase is
recomputed by phase_geometry43.py.
"""
import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

from toric43 import build_fan, check_fan, stanley_reisner

HERE = Path(__file__).resolve().parent
# coordinates that never vanish on S: e1 = 0 forces x, z != 0 (SR e1 x, e1 z);
# s = 0 forces y, f1, f2 != 0 (SR s y, f1 s, f2 s)
UNITS_ON_S = {"x", "z", "y", "f1", "f2"}


def rank(vecs):
    m = [[Fraction(a) for a in v] for v in vecs]
    r = 0
    for c in range(len(m[0]) if m else 0):
        p = next((i for i in range(r, len(m)) if m[i][c]), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        for i in range(len(m)):
            if i != r and m[i][c]:
                f = m[i][c] / m[r][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        r += 1
    return r


def kernel_vector(vecs):
    """Integer relation sum c_i v_i = 0 for a circuit (rank = len - 1)."""
    n = len(vecs)
    for drop in range(n):
        sub = [v for i, v in enumerate(vecs) if i != drop]
        if rank(sub) == n - 1:
            break
    # solve sum_{i != drop} c_i v_i = -v_drop
    cols = [list(v) for i, v in enumerate(vecs) if i != drop]
    dim = len(vecs[0])
    aug = [[Fraction(cols[j][k]) for j in range(n - 1)] + [Fraction(-vecs[drop][k])] for k in range(dim)]
    piv = []
    r = 0
    for c in range(n - 1):
        p = next((i for i in range(r, dim) if aug[i][c]), None)
        if p is None:
            continue
        aug[r], aug[p] = aug[p], aug[r]
        aug[r] = [x / aug[r][c] for x in aug[r]]
        for i in range(dim):
            if i != r and aug[i][c]:
                f = aug[i][c]
                aug[i] = [x - f * y for x, y in zip(aug[i], aug[r])]
        piv.append(c)
        r += 1
    sol = [Fraction(0)] * (n - 1)
    for i, c in enumerate(piv):
        sol[c] = aug[i][n - 1]
    coeffs = sol[:drop] + [Fraction(1)] + sol[drop:]
    den = 1
    for c in coeffs:
        den = den * c.denominator // __import__("math").gcd(den, c.denominator)
    return [int(c * den) for c in coeffs]


def circuits(rays):
    names = sorted(rays)
    out = []
    for k in range(2, 8):
        for sub in combinations(names, k):
            vecs = [rays[n] for n in sub]
            if rank(vecs) != k - 1:
                continue
            if any(rank([rays[n] for n in s]) != k - 1 for s in combinations(sub, k - 1)):
                continue
            rel = kernel_vector(vecs)
            plus = frozenset(n for n, c in zip(sub, rel) if c > 0)
            minus = frozenset(n for n, c in zip(sub, rel) if c < 0)
            out.append((plus, minus))
    return out


def flip(cones, plus, minus):
    """Bistellar flip removing the face `plus`; None if the link condition fails."""
    star = [c for c in cones if plus <= c]
    if not star:
        return None
    links = set()
    for c in star:
        rest = c - plus
        if not (rest & minus) or len(minus - rest) != 1:
            return None
        links.add(rest - minus)
    expected = {plus | (minus - {j}) | L for j in minus for L in links}
    if set(star) != expected:
        return None
    new = [c for c in cones if not plus <= c]
    new += [minus | (plus - {i}) | L for i in plus for L in links]
    return new


def main():
    rays, cones = build_fan()
    cones = [frozenset(c) for c in cones]
    sr = [frozenset(g) for g in stanley_reisner(rays, cones)]
    proj = {n: tuple(v[:3]) for n, v in rays.items()}

    def breaks_fibration(side):
        return len({proj[n] for n in side if any(proj[n])}) >= 4

    def avoids_S(side):
        return bool(side & UNITS_ON_S) or any(g <= side for g in sr)

    phases = []
    for plus, minus in circuits(rays):
        for a, b in ((plus, minus), (minus, plus)):
            if min(len(a), len(b)) < 2:
                continue
            new = flip(cones, a, b)
            if new is None:
                continue
            try:
                ok = check_fan(rays, new)
            except AssertionError:
                ok = False
            phases.append({"remove": sorted(a), "insert": sorted(b), "valid_smooth_complete": ok,
                           "n_cones": len(new), "breaks_fibration": breaks_fibration(a) or breaks_fibration(b),
                           "flop_locus_avoids_S": avoids_S(a) and avoids_S(b),
                           "cones": sorted(sorted(c) for c in new)})
    out = {"n_circuits": len(circuits(rays)), "n_valid_flips": sum(p["valid_smooth_complete"] for p in phases),
           "phases": phases}
    (HERE / "phases43.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    for p in phases:
        print(p["remove"], "->", p["insert"], p["valid_smooth_complete"], p["n_cones"],
              "breaks" if p["breaks_fibration"] else "fibred", "avoids S" if p["flop_locus_avoids_S"] else "MEETS S?")


if __name__ == "__main__":
    main()
