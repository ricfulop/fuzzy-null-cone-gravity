# Provenance: verbatim copy of f82aad1:exploratory/wave21_track21c_rigid_e7_proton_safety/e7.py (Wave 21 Track 21C, read with git show; this line added).
"""E7 weights in the labelling of arXiv:2401.00040 Fig. 1 (chain 1-2-3-4-5-6, node 7 on node 3).

Weights are generated from scratch (Weyl orbit of the 56 highest weight, root system by
reflection closure) and expressed as b-vectors with beta = -b_i alpha_i (paper convention).
SM data: SU(3) on nodes 1,2, SU(2) on node 7, Y = 5 b3/6 - b4. Exact rational arithmetic.
"""
from __future__ import annotations

from fractions import Fraction as Fr

EDGES = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (3, 7)]
C = [[0] * 7 for _ in range(7)]
for i in range(7):
    C[i][i] = 2
for i, j in EDGES:
    C[i - 1][j - 1] = C[j - 1][i - 1] = -1


def _inv(m):
    n = len(m)
    a = [[Fr(x) for x in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(m)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        pv = a[c][c]
        a[c] = [x / pv for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [row[n:] for row in a]


CINV = _inv(C)


def dynkin_to_b(a):
    """beta = sum_i c_i alpha_i with c = C^{-1} a; paper's b = -c."""
    return tuple(-sum(CINV[i][j] * a[j] for j in range(7)) for i in range(7))


def b_to_dynkin(b):
    return tuple(-sum(C[i][j] * Fr(b[j]) for j in range(7)) for i in range(7))


def reflect(a, i):
    """Simple reflection s_i on Dynkin labels: a -> a - a_i * (row i of C)."""
    ai = a[i]
    return tuple(a[j] - ai * C[i][j] for j in range(7))


def orbit(hw):
    seen = {tuple(hw)}
    frontier = [tuple(hw)]
    while frontier:
        nxt = []
        for w in frontier:
            for i in range(7):
                if w[i] != 0:
                    r = reflect(w, i)
                    if r not in seen:
                        seen.add(r)
                        nxt.append(r)
        frontier = nxt
    return sorted(seen)


def weights_56():
    hw = [0] * 7
    hw[5] = 1          # fundamental weight of node 6 (end of the length-3 arm)
    w = orbit(hw)
    assert len(w) == 56
    return w


def weights_133():
    hw = [0] * 7
    hw[0] = 1          # highest root = fundamental weight of node 1 (length-2 arm end)
    roots = orbit(hw)
    assert len(roots) == 126
    return roots + [tuple([0] * 7)] * 7


def sm_data(a):
    """(SU(3) Dynkin (a1,a2), SU(2) label a7, Y, (b4,b5,b6)) for a weight with Dynkin labels a."""
    b = dynkin_to_b(a)
    y = Fr(5, 6) * b[2] - b[3]
    return (a[0], a[1]), a[6], y, (b[3], b[4], b[5])


def sm_rep_name(weights):
    """Group weights by (b4,b5,b6, Y) and identify SU(3) x SU(2) content by dimension."""
    groups = {}
    for a in weights:
        su3, su2, y, b456 = sm_data(a)
        groups.setdefault((b456, y), []).append(a)
    out = {}
    for key, ws in groups.items():
        out[key] = len(ws)
    return out


def decompose(weights):
    """Return {(b456, Y, rep_label): count of irreps} using highest weights of SU(3)xSU(2)."""
    remaining = list(weights)
    reps = {}
    while remaining:
        # pick the weight maximal in the SU(3)xSU(2) dominance (largest a1+a2 then a7)
        best = None
        for a in remaining:
            su3, su2, y, b456 = sm_data(a)
            if su3[0] >= 0 and su3[1] >= 0 and su2 >= 0:
                key = (b456, y)
                score = (su3[0] + su3[1], su2, su3[0])
                if best is None or score > best[0]:
                    best = (score, a)
        a = best[1]
        su3, su2, y, b456 = sm_data(a)
        dim3 = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8}[tuple(int(x) for x in su3)]
        lab3 = {(0, 0): "1", (1, 0): "3", (0, 1): "3b", (1, 1): "8"}[tuple(int(x) for x in su3)]
        dim2 = int(su2) + 1
        lab = f"({lab3},{dim2})"
        # remove the irrep's weights: same (b456, Y) with matching SU(3)xSU(2) multiset
        members = _irrep_weights(su3, su2)
        for (d1, d2), d7 in members:
            tgt = None
            for w in remaining:
                s3, s2, yy, bb = sm_data(w)
                if bb == b456 and yy == y and (s3[0], s3[1]) == (d1, d2) and s2 == d7:
                    tgt = w
                    break
            assert tgt is not None, (lab, b456, y)
            remaining.remove(tgt)
        reps[(b456, y, lab)] = reps.get((b456, y, lab), 0) + 1
        assert dim3 * dim2 == len(members)
    return reps


def _irrep_weights(su3, su2):
    su3 = tuple(int(x) for x in su3)
    su2 = int(su2)
    s3 = {(0, 0): [(0, 0)], (1, 0): [(1, 0), (-1, 1), (0, -1)], (0, 1): [(0, 1), (1, -1), (-1, 0)],
          (1, 1): [(1, 1), (-1, 2), (2, -1), (0, 0), (0, 0), (1, -2), (-2, 1), (-1, -1)]}[su3]
    s2 = list(range(su2, -su2 - 1, -2))
    return [(x, y) for x in s3 for y in s2]


def fmt(q):
    q = Fr(q)
    return str(q.numerator) if q.denominator == 1 else f"{q.numerator}/{q.denominator}"


if __name__ == "__main__":
    for name, ws, sign in (("56", weights_56(), 1), ("133", weights_133(), 1)):
        reps = decompose(ws)
        print(name, sum(reps.values()), "irreps")
        for (b, y, lab), n in sorted(reps.items(), key=lambda kv: (kv[0][2], kv[0][1], kv[0][0])):
            print("  ", lab, fmt(y), tuple(fmt(x) for x in b), "x", n)
