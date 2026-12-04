"""Exact zero-winding heterotic mass shells and centralizer projections."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import isqrt, lcm


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def scale(k, a):
    return tuple(k * x for x in a)


def rational(a, d):
    return tuple(F(x, d) for x in a)


def zero(n):
    return (0,) * n


def e8_lattice(a):
    return (
        len(a) == 8 and sum(a) % 2 == 0
        and (all(x % 1 == 0 for x in a) or all(x % 1 == F(1, 2) for x in a))
    )


def gauge_lattice(a):
    return e8_lattice(a[:8]) and e8_lattice(a[8:])


def matching(order, shift, twist):
    return gauge_lattice(scale(order, shift)) and (order * (dot(shift, shift) - dot(twist, twist))) % 2 == 0


@lru_cache(maxsize=None)
def block_shell(shift, limit):
    """Return all shifted E8 lattice points with squared norm at most limit."""
    denominator = 2
    for x in shift:
        denominator = lcm(denominator, F(x).denominator)
    shifts = tuple(int(x * denominator) for x in shift)
    limit_scaled = int(limit * denominator**2)
    bound = isqrt(limit_scaled)
    result = []
    for parity in (0, denominator // 2):
        options = [
            [y for y in range(-bound, bound + 1) if (y - offset) % denominator == parity]
            for offset in shifts
        ]

        def visit(weight, norm, total):
            i = len(weight)
            if i == 8:
                if (total - sum(shifts)) % (2 * denominator) == 0:
                    result.append((rational(weight, denominator), F(norm, denominator**2)))
                return
            for y in options[i]:
                if norm + y**2 <= limit_scaled:
                    visit((*weight, y), norm + y**2, total + y)

        visit((), 0, 0)
    return tuple(result)


def shell(shift, norm):
    blocks = {}
    for b, n in block_shell(shift[8:], norm):
        blocks.setdefault(n, []).append(b)
    for a, n in block_shell(shift[:8], norm):
        for b in blocks.get(norm - n, ()):
            yield a + b


def root_system(holonomies):
    return tuple(p for p in shell(zero(16), F(2)) if all(dot(p, h) % 1 == 0 for h in holonomies))


def components(roots):
    remaining = set(roots)
    result = []
    while remaining:
        stack = [min(remaining)]
        group = []
        while stack:
            root = stack.pop()
            if root not in remaining:
                continue
            remaining.remove(root)
            group.append(root)
            stack.extend(r for r in remaining if dot(root, r))
        result.append(tuple(sorted(group)))
    return result


def irreps(weights, root_components):
    """All local matter here has multiplicity-one minuscule factors or singlets."""
    remaining = set(weights)
    orbits = []
    while remaining:
        start = min(remaining)
        orbit = {start}
        dimensions = []
        for roots in root_components:
            stack = [start]
            factor = {start}
            while stack:
                p = stack.pop()
                for r in roots:
                    image = add(p, scale(-dot(p, r), r))
                    if image not in factor:
                        factor.add(image)
                        stack.append(image)
            dimensions.append(len(factor))
            orbit = {add(p, add(q, scale(-1, start))) for p in orbit for q in factor}
        if not orbit <= remaining:
            raise ValueError("Projection did not produce a complete Weyl orbit")
        remaining -= orbit
        orbits.append((tuple(dimensions), tuple(sorted(orbit))))
    return orbits


def untwisted(twists, shifts, wilsons):
    """Scalar right-moving internal weights are -e_i in our chirality convention."""
    lattice_roots = shell(zero(16), F(2))
    states = [[], [], []]
    for p in lattice_roots:
        if any(dot(p, w) % 1 for w in wilsons):
            continue
        for i in range(3):
            if all((dot(p, s) + t[i]) % 1 == 0 for t, s in zip(twists, shifts, strict=True)):
                states[i].append(p)
    return states


def twisted(twist, shift, centralizer):
    """Rows are (shifted weight, oscillator plane and orientation, scalar H-momentum)."""
    eta = tuple(t % 1 for t in twist)
    dc = sum(e * (1 - e) / 2 for e in eta)
    target = 1 - 2 * dc
    rhs = []
    for signs in product((-1, 1), repeat=3):
        # Find unshifted half-integral q near -v, with q_0 = -1/2.
        q = tuple(-(t // 1) + F(s, 2) for t, s in zip(twist, signs, strict=True))
        if (sum(q) - F(1, 2)) % 2:
            continue
        qsh = add(q, twist)
        if dot(qsh, qsh) + F(1, 4) == target:
            rhs.append(add(qsh, (F(-1, 2),) * 3))
    if not rhs:
        return
    if len(rhs) != 1:
        raise ValueError("Unexpected right-moving chiral multiplicity")
    qsh = rhs[0]
    oscillators = [(None, 0, F(0))]
    for i, e in enumerate(eta):
        if e:
            oscillators.extend(((i, 1, e), (i, -1, 1 - e)))
    if any(2 * n <= 1 - dc for i, _, n in oscillators if i is not None):
        # In the Z3 benchmark two 1/3 oscillators can only accompany zero gauge norm.
        if next(shell(shift, F(0)), None) is not None:
            raise ValueError("Multiple oscillator sector outside these inputs")
    for plane, orientation, n_osc in oscillators:
        for p in shell(shift, 2 * (1 - dc - n_osc)):
            for t, s in centralizer:
                phase = dot(p, s) - dot(qsh, t) - (dot(shift, s) - dot(twist, t)) / 2
                if plane is not None:
                    phase += orientation * t[plane]
                if phase % 1:
                    break
            else:
                yield p, (plane, orientation), qsh


def benchmark(spec, bad=False):
    d = spec["denominator"]
    v = rational(spec["twist_numerators"], d)
    V = rational((1, 1, *zero(14)) if bad else spec["shift_numerators"], d)
    if not matching(3, V, v):
        return {"status": "FAIL", "reason": "order or level matching"}
    roots = components(root_system((V,)))
    unt = [
        Counter(dims for dims, _ in irreps(weights, roots))
        for weights in untwisted((v,), (V,), ())
    ]
    tw = Counter()
    for k in (1, 2):
        groups = {}
        for p, osc, _ in twisted(scale(k, v), scale(k, V), ((v, V),)):
            groups.setdefault(osc, []).append(p)
        for osc, weights in groups.items():
            for dims, _ in irreps(weights, roots):
                tw[(dims, osc[0] is not None)] += 27
    # Lexicographic root components are SU(3), E6, E8 for this embedding.
    expected_u = Counter({(3, 27, 1): 1})
    expected_t = Counter({((1, 27, 1), False): 27, ((3, 1, 1), True): 81})
    # For A2, the sign of the cubic weight invariant distinguishes 3 from 3bar.
    a2 = next(r for r in roots if len(r) == 6)
    axis = add(a2[0], a2[1])
    u_weights = untwisted((v,), (V,), ())[0]
    t_weights = [p for p, osc, _ in twisted(v, V, ((v, V),)) if osc[0] == 0]
    cubic_u = sum(dot(p, axis)**3 for p in u_weights)
    cubic_t = sum(dot(p, axis)**3 for p in t_weights)
    e6 = next(r for r in roots if len(r) == 72)
    t27 = [p for p, osc, _ in twisted(v, V, ((v, V),)) if osc[0] is None]
    e6_same_chirality = {
        tuple(dot(p, r) for r in e6) for p in u_weights
    } == {tuple(dot(p, r) for r in e6) for p in t27}
    # a2[0]+a2[1] lies on a Weyl chamber wall, so a nonzero cubic is expected.
    counts = [len(r) for r in roots]
    passed = (counts == [6, 72, 240] and unt == [expected_u] * 3 and tw == expected_t
              and cubic_u * cubic_t < 0 and e6_same_chirality)
    # The neutral torus moduli are the invariant Z_i x conjugate Z_j deformations.
    geom = sum((v[i] - v[j]) % 1 == 0 for i, j in product(range(3), repeat=2))
    return {
        "status": "PASS" if passed and geom == 9 else "FAIL",
        "root_counts": counts,
        "untwisted": [[(d, n) for d, n in sorted(c.items())] for c in unt],
        "twisted": [(d, osc, n) for (d, osc), n in sorted(tw.items())],
        "A2_cubic_signs": [int(cubic_u > 0) - int(cubic_u < 0), int(cubic_t > 0) - int(cubic_t < 0)],
        "E6_same_chirality": e6_same_chirality,
        "neutral_torus_moduli": geom,
        "dilaton": 1,
    }
