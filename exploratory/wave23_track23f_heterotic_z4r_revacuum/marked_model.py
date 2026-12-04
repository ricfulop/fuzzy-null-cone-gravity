"""Marked model's geometry, projections and exact group arithmetic."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product

from mass_shell import (
    add, components, dot, gauge_lattice, irreps, matching, rational,
    root_system, scale, twisted, untwisted, zero,
)


def embedding(spec):
    d = spec["denominator"]
    twists = tuple(rational(t, d) for t in spec["twists"])
    shifts = tuple(rational(v, d) for v in spec["shifts"])
    lines = dict(spec["wilson_lines"])
    for name, target in spec["wilson_identifications"].items():
        lines[name] = lines[target]
    wilsons = tuple(rational(lines[f"W{i}"], d) for i in range(1, 7))
    free = scale(F(1, 2), add(add(wilsons[1], wilsons[3]), wilsons[5]))
    return twists, shifts, wilsons, free


def linear(coefficients, vectors):
    return tuple(sum(x * y for x, y in zip(coefficients, col, strict=True)) for col in zip(*vectors))


def invariance(data):
    """Use freely acting conditions of arXiv:1007.0203, §5.1 and Appendix D."""
    twists, shifts, wilsons, free = data
    point = tuple(product((0, 1), repeat=2))[1:]
    sectors = [(linear(k, twists), linear(k, shifts)) for k in point]
    fixed_lines = [
        (t, s, tuple(w for i, w in enumerate(wilsons) if t[i // 2] % 1 == 0))
        for t, s in sectors
    ]
    residues = {
        "rotation_pairings": [
            (dot(s, b) - dot(t, a)) % 1
            for (t, s), (a, b) in combinations_with_replacement(sectors, 2)
        ],
        "wilson_pairings": [dot(w, u) % 1 for w, u in combinations_with_replacement(wilsons, 2)],
        "fixed_plane_pairings": [dot(s, w) % 1 for _, s, lines in fixed_lines for w in lines],
        "free_pairings": [dot(free, w) % 1 for w in wilsons],
        "free_level_2W_squared": 2 * dot(free, free) % 1,
    }
    local = []
    free_local = []
    for t, s in [(zero(3), zero(16)), *sectors]:
        for n in product((0, 1), repeat=6):
            V = add(s, linear(n, wilsons))
            local.append(matching(2, V, t))
            free_local.append(matching(4, add(V, free), t))
    orders = [gauge_lattice(scale(2, s)) for s in (*shifts, *wilsons)]
    order_free = next((i for i in (1, 2, 4) if gauge_lattice(scale(i, free))), None)
    checks = [x == 0 for items in residues.values() for x in (items if isinstance(items, list) else [items])]
    passed = all(orders + local + free_local + checks) and order_free == 4 and wilsons[1] == wilsons[3] == wilsons[5]
    return {
        "status": "PASS" if passed else "FAIL", "residues": residues,
        "free_embedding_order": order_free,
        "local_checks": len(local), "local_failures": local.count(False),
        "free_checks": len(free_local), "free_failures": free_local.count(False),
    }


def geometry(twists, shifts, wilsons, cover=False):
    """One representative per free orbit, with centralizer inherited on the cover."""
    for k, label in (((1, 0), "T10"), ((0, 1), "T01"), ((1, 1), "T11")):
        t = linear(k, twists)
        s = linear(k, shifts)
        flipped = tuple(i for i in range(6) if t[i // 2] % 1)
        first_even_direction = next(i for i in flipped if i % 2 == 1)
        fixed_w = [(zero(3), wilsons[i]) for i in range(6) if i not in flipped]
        for bits in product((0, 1), repeat=4):
            n = tuple(dict(zip(flipped, bits)).get(i, 0) for i in range(6))
            if not cover and n[first_even_direction]:
                continue
            sg = add(s, linear(n, wilsons))
            # An h with rotation a fixes the same point in every plane flipped by g.
            rotations = []
            for a, b in zip(twists, shifts, strict=True):
                nh = tuple(n[i] if a[i // 2] % 1 else 0 for i in range(6))
                rotations.append((a, add(b, linear(nh, wilsons))))
            yield label, n, t, sg, rotations + fixed_w


def raw_matter(data):
    twists, shifts, wilsons, free = data
    roots = components(root_system((*shifts, *wilsons, free)))
    # For the hidden A1s, use the paper's z, y order.
    visible = sorted([r for r in roots if any(r[0][:8])], key=len, reverse=True)
    hidden = sorted([r for r in roots if any(r[0][8:])], key=lambda r: (len(r), r), reverse=True)
    roots = visible + hidden
    for i, weights in enumerate(untwisted(twists, shifts, (*wilsons, free))):
        qsh = tuple(-int(j == i) for j in range(3))
        for dims, orbit in irreps(weights, roots):
            yield f"U{i+1}", zero(6), (None, 0), qsh, dims, orbit
    for label, n, t, sg, cent in geometry(twists, shifts, wilsons):
        groups = {}
        for p, osc, qsh in twisted(t, sg, cent):
            groups.setdefault((osc, qsh), []).append(p)
        for (osc, qsh), weights in sorted(groups.items(), key=str):
            for dims, orbit in irreps(weights, roots):
                yield label, n, osc, qsh, dims, orbit


def free_pair_replay(data):
    """Run the centralizer independently on both members of each free orbit."""
    cover = {}
    for label, n, t, sg, cent in geometry(*data[:3], cover=True):
        cover[label, n] = frozenset(twisted(t, sg, cent))
    compared = 0
    for label, n, t, _, _ in geometry(*data[:3]):
        mate = tuple(a ^ int(i % 2 == 1 and t[i // 2] % 1 != 0) for i, a in enumerate(n))
        if cover[label, n] != cover[label, mate]:
            raise ValueError(f"Free-pair mismatch at {label}, {n}")
        compared += 1
    return compared
