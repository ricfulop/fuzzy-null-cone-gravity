"""Audit X19B: the toric ambient of the Y31 model over P^3, built from scratch.

The ambient is a tower of projective-line bundles over P^3 followed by three
star subdivisions (blow-ups of torus-invariant codimension-two strata).  The
model itself is the one fixed by Audit X18B (commit e83de7e, file fan.py):
the twist vector on the last base ray and the subdivision order are taken
from that model description, but every line of code here is written for this
audit.  ``x18b_fan_snapshot.json`` records the X18B output so that a test can
confirm that both constructions describe the same fan.

Row = (n2, n3, s7, s9).  If n3 != 1 the cubic or quadric W3 is non-toric and is
lifted by a second bundle coordinate pair (f0, v); the ambient is then
seven-dimensional.  If n3 == 1 the base ray f0 is the toric hyperplane W3.
"""
from fractions import Fraction
from itertools import combinations, product

ROW33 = (1, 3, 7, 3)
ROW43 = (3, 1, 5, 1)
ROW38 = (1, 2, 5, 3)
ROW44 = (2, 1, 5, 2)
ROW39 = (3, 1, 5, 2)


def _unit(i, n):
    return tuple(1 if j == i else 0 for j in range(n))


def _add(u, w):
    return tuple(p + q for p, q in zip(u, w))


def build_fan(row):
    """Return (rays, maximal cones) for the given Table 3.2 row."""
    n2, n3, s7, s9 = row
    lifted = n3 != 1
    n = 7 if lifted else 6
    rays = {}
    if lifted:
        base_names = ["a", "b", "c", "d"]
        pairs = [("e0", "z", -n2), ("f0", "v", -n3), ("x", "t", 4 - s9), ("y", "s", 4 - s7)]
    else:
        base_names = ["f0", "a", "b", "c"]
        pairs = [("e0", "z", -n2), ("x", "t", 4 - s9), ("y", "s", 4 - s7)]
    for i, name in enumerate(base_names[:3]):
        rays[name] = _unit(i, n)
    twist = [-1, -1, -1] + [tw for _, _, tw in pairs]
    rays[base_names[3]] = tuple(twist)
    for k, (pos, neg, _) in enumerate(pairs):
        rays[pos] = _unit(3 + k, n)
        rays[neg] = tuple(-c for c in _unit(3 + k, n))
    cones = []
    for base_cone in combinations(base_names, 3):
        for choice in product(*[(p, q) for p, q, _ in pairs]):
            cones.append(frozenset(base_cone) | frozenset(choice))
    # three star subdivisions, in this order
    for u, w, new in (("e0", "t", "e1"), ("f0", "y", "f1"), ("f1", "t", "f2")):
        rays[new] = _add(rays[u], rays[w])
        refined = []
        for cone in cones:
            if u in cone and w in cone:
                refined.append((cone - {u}) | {new})
                refined.append((cone - {w}) | {new})
            else:
                refined.append(cone)
        cones = refined
    return rays, sorted(tuple(sorted(c)) for c in cones)


def det(rows):
    """Exact determinant by Fraction Gaussian elimination."""
    m = [[Fraction(v) for v in r] for r in rows]
    size = len(m)
    sign = 1
    out = Fraction(1)
    for i in range(size):
        pivot = next((r for r in range(i, size) if m[r][i] != 0), None)
        if pivot is None:
            return Fraction(0)
        if pivot != i:
            m[i], m[pivot] = m[pivot], m[i]
            sign = -sign
        out *= m[i][i]
        for r in range(i + 1, size):
            f = m[r][i] / m[i][i]
            if f:
                m[r] = [a - f * b for a, b in zip(m[r], m[i])]
    return sign * out


def fan_checks(rays, cones):
    """Unimodularity, purity, and the closed-pseudomanifold condition."""
    dim = len(next(iter(rays.values())))
    unimodular = all(abs(det([rays[k] for k in c])) == 1 for c in cones)
    pure = all(len(c) == dim for c in cones)
    facets = {}
    for c in cones:
        for f in combinations(c, dim - 1):
            facets[f] = facets.get(f, 0) + 1
    closed = all(v == 2 for v in facets.values())
    return {"dimension": dim, "rays": len(rays), "maximal_cones": len(cones),
            "unimodular": unimodular, "pure": pure, "every_facet_in_two_cones": closed}


def faces(cones):
    out = set()
    for c in cones:
        for k in range(len(c) + 1):
            out.update(frozenset(f) for f in combinations(c, k))
    return out


def minimal_nonfaces(rays, cones):
    """Stanley-Reisner generators: minimal subsets of rays that span no cone."""
    fs = faces(cones)
    names = sorted(rays)
    out = []
    for k in range(2, len(cones[0]) + 2):
        for cand in combinations(names, k):
            s = frozenset(cand)
            if s in fs:
                continue
            if all(frozenset(sub) in fs for sub in combinations(cand, k - 1)):
                out.append(cand)
    return out


def linear_relations(rays):
    """Rows m_j: sum_rho <e_j^*, v_rho> D_rho = 0, as dicts ray -> coefficient."""
    dim = len(next(iter(rays.values())))
    return [{k: v[j] for k, v in rays.items() if v[j]} for j in range(dim)]
