"""Certified mass-rank gate for a candidate box, using named leading dressings."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import prod

from algebra import coefficient_draw
from model import read
from solver import bound_on_box, cnorm, exact_eval

H = ([f"hb{i}" for i in range(1, 7)],
     [f"h{i}" for i in range(1, 7)] + [f"l{i}" for i in range(1, 4)])
T = ([f"delta{i}" for i in range(1, 4)],
     [f"deltab{i}" for i in range(1, 4)] + [f"db{i}" for i in range(1, 4)])


def phase_allows(model, left, right):
    assert all(len(set(model.lift[s][n])) == 1 for s in ("parity", "odd") for n in (left, right))
    p = (model.lift["parity"][left][0] + model.lift["parity"][right][0]) % 1
    r = (model.lift["odd"][left][0] + model.lift["odd"][right][0]) % 1
    return p == 0 and r == Q(1, 2)


def matching(rows, cols, edges, size):
    for rs in combinations(rows, size):
        for cs in combinations(cols, size):
            if any(all((r, c) in edges for r, c in zip(rs, p)) for p in permutations(cs)):
                yield rs, cs


def determinant(rs, cs, entries, dim):
    out = defaultdict(lambda: (Q(0), Q(0)))
    from solver import cmul

    for p in permutations(range(len(cs))):
        pairs = [(rs[i], cs[j]) for i, j in enumerate(p)]
        if any(pair not in entries for pair in pairs):
            continue
        phase = (-1)**sum(p[i] > p[j] for i in range(len(p)) for j in range(i+1, len(p)))
        coefficient = (Q(phase), Q(0))
        power = [0]*dim
        for pair in pairs:
            exp, scalar = entries[pair]
            coefficient = cmul(coefficient, scalar)
            power = [a+b for a,b in zip(power, exp)]
        key = tuple(power)
        a, b = out[key]
        out[key] = (a+coefficient[0], b+coefficient[1])
    return dict(out)


def verify_mass(model, quotient, reference, cert, seed):
    dressings = read("inputs/mass_dressings.json")
    choices = coefficient_draw(seed + 88803, len(dressings), 0)
    center = [tuple(map(Q, c)) for c in cert["center"]]
    varying = [j in cert["free"] for j in range(len(center))]
    radius = Q(cert["radius"])
    entries = {}
    for (edge, dressing), [co] in zip(sorted(dressings.items()), choices, strict=True):
        left, right = edge.split("/")
        dress = tuple(i for i,g in enumerate(model.active) for _ in range(dressing.get("*".join(g), 0)))
        model.charge_check((left, right), dress)
        powers = [sum(model.active[k].count(n) for k in dress) for n in model.names]
        sg = prod(model.on_chart(model.active[k])[0][2] for k in dress)
        scale = sg*prod(x**e for x,e in zip(reference,powers))/8
        p = tuple(powers[k] for k in quotient)+(0,)*(len(center)-len(quotient))
        entries[left,right] = entries[right,left] = (p, (scale*co[0],scale*co[1]))

    result = {}
    for label, block, size in (("doublets", H,5), ("triplets",T,3)):
        rs, cs = block
        upper = {(r,c) for r in rs for c in cs if phase_allows(model,r,c)}
        assert not next(matching(rs,cs,upper,size+1), None)
        allowed = upper & entries.keys()
        for minor_r, minor_c in matching(rs,cs,allowed,size):
            polynomial = determinant(minor_r,minor_c,entries,len(center))
            lower = cnorm(exact_eval(polynomial, center))
            variation = radius * sum(bound_on_box(
                {p[:j]+(p[j]-1,)+p[j+1:]:(a*p[j],b*p[j])
                 for p,(a,b) in polynomial.items() if p[j]},center,varying,radius)
                 for j in cert["free"])
            if lower > variation:
                result[label] = {"rank":size,"rows":minor_r,"cols":minor_c,
                                 "det_lower":float(lower-variation)}
                break
    return result
