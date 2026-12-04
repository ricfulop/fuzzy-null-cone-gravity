"""Pure-Python toric fan utilities shared by the audit scripts (no Sage).

det_int: exact Bareiss determinant; check_fan: unimodularity plus the
closed-pseudomanifold / opposite-sign wall test; stanley_reisner: minimal
non-faces of a simplicial fan.
"""
from itertools import combinations


def det_int(m):
    """Exact integer determinant by fraction-free Bareiss elimination."""
    m = [list(r) for r in m]
    n = len(m)
    sign, prev = 1, 1
    for k in range(n - 1):
        if m[k][k] == 0:
            swap = next((i for i in range(k + 1, n) if m[i][k] != 0), None)
            if swap is None:
                return 0
            m[k], m[swap] = m[swap], m[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
        prev = m[k][k]
    return sign * m[n - 1][n - 1]


def check_fan(rays, cones):
    """Unimodularity plus closed-pseudomanifold test on the walls."""
    dim = len(next(iter(rays.values())))
    for c in cones:
        assert abs(det_int([rays[r] for r in sorted(c)])) == 1, c
    walls = {}
    for c in cones:
        for r in c:
            walls.setdefault(c - {r}, []).append(r)
    for wall, opp in walls.items():
        assert len(opp) == 2, (wall, opp)
        # opposite sides: the two determinants with the wall have opposite sign
        base = sorted(wall)
        d1 = det_int([rays[r] for r in base] + [rays[opp[0]]])
        d2 = det_int([rays[r] for r in base] + [rays[opp[1]]])
        assert d1 * d2 < 0, wall
    return dim


def stanley_reisner(rays, cones):
    names = sorted(rays)
    faces = set()
    for c in cones:
        for k in range(len(c) + 1):
            faces.update(map(frozenset, combinations(sorted(c), k)))
    gens = []
    for k in range(2, len(next(iter(cones))) + 2):
        for sub in map(frozenset, combinations(names, k)):
            if sub in faces or any(g <= sub for g in gens):
                continue
            if all(frozenset(s) in faces for s in combinations(sorted(sub), k - 1)):
                gens.append(sub)
    return sorted((tuple(sorted(g)) for g in gens))
