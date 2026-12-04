"""Independent X22B calculations. Replay with: python3 -B reproduce.py [--geometry].
Geometry uses Singular over a prime and exact Gaussian integer evaluations.
"""
import argparse
import json
from itertools import combinations, product
from pathlib import Path

from sympy import I, Matrix, expand
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
CHARS = tuple(range(4))
ZERO = (0,) * 5
DIAG = (1,) * 5
PASS_MODELS = ("m1", "m2", "m4", "m5", "m7", "m8", "bcl_v0")


def read(path):
    return json.loads(path.read_text())


def write(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")


def add(*vectors):
    return tuple(map(sum, zip(*vectors)))


def scale(a, vec):
    return tuple(a * v for v in vec)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def unit(i):
    return tuple(int(i == j) for j in range(5))


def bundle_str(k):
    return ",".join(map(str, k))


def polynomial(data):
    return {tuple(pair[1] for pair in term["mono"]): term["c"]
            for term in data["terms"]}


def geometry(poly, prime=101):
    assert all(sum(e) % 2 == 0 and poly.get(tuple(2-x for x in e)) == c
               for e, c in poly.items())
    fixed = []
    for pair in (((1, 0), (0, 1)), ((1, 1), (1, -1)), ((1, I), (1, -I))):
        vals = []
        for pts in product(pair, repeat=4):
            v = sum(c * prod(a**(2-n) * b**n for (a, b), n in zip(pts, e)) for e, c in poly.items())
            v = expand(v)
            assert v != 0
            vals.append(str(v))
        fixed.append(vals)
    from sage.all__sagemath_singular import GF, PolynomialRing

    ring = PolynomialRing(GF(prime), names=("u", "v", "w", "z"))
    x = ring.gens()
    jacobians = []
    for chart in product((0, 1), repeat=4):
        f = sum(c * prod(z**(2-n if b else n) for z, n, b in zip(x, e, chart))
                for e, c in poly.items())
        gb = ring.ideal([f] + [f.derivative(z) for z in x]).groebner_basis()
        jacobians.append(list(gb) == [1])
    return {"fixed_values": fixed, "prime": prime, "jacobian_unit": jacobians}


def prod(xs):
    out = 1
    for x in xs:
        out *= x
    return out


def ambient(k):
    """Second-coordinate exponents of the two-chart Čech representatives."""
    if -1 in k:
        return None, []
    return sum(d < 0 for d in k), list(product(*[
        range(d+1) if d >= 0 else range(d+1, 0) for d in k]))


def characters(k, basis):
    """Orbit coordinates of character projectors, without a basis inversion."""
    out = [[] for _ in CHARS]
    if not basis:
        return out
    swap_sign = (-1)**sum(d < 0 for d in k)
    for e in basis:
        other = tuple(d-i for d, i in zip(k, e))
        if e > other:
            continue
        p = (sum(e) % 2)*2
        if other == e:
            out[p + (swap_sign < 0)].append((e, {e: 1}))
        else:
            for q in (0, 1):
                out[p+q].append((e, {e: 1, other: swap_sign * (-1)**q}))
    return out


def koszul(k, poly):
    """Restrict O(k) using 0 -> O(k-2) -> O(k) -> O_X(k) -> 0."""
    src = tuple(d-2 for d in k)
    a, aa = ambient(src)
    b, bb = ambient(k)
    eig_a, eig_b = characters(src, aa), characters(k, bb)
    h = [[0]*4 for _ in CHARS]
    for ch, (left, right) in enumerate(zip(eig_a, eig_b)):
        rank = 0
        if a == b and left and right:
            rows = [[sum(s * poly.get(tuple(i-j for i, j in zip(e, f)), 0)
                         for f, s in v.items()) for _, v in left] for e, _ in right]
            rank = DomainMatrix.from_Matrix(Matrix(rows)).rank()
        if right:
            assert 0 <= b <= 3 or len(right) == rank
            if b <= 3:
                h[ch][b] += len(right)-rank
        if left:
            assert a > 0 or len(left) == rank
            if a > 0:
                h[ch][a-1] += len(left)-rank
    return h


def sectors(ks):
    out = []
    for i, k in enumerate(ks):
        out.extend([("10", (i,), k, unit(i)), ("10b", (i,), scale(-1, k), scale(-1, unit(i)))])
    for i, j in combinations(range(5), 2):
        k, q = add(ks[i], ks[j]), add(unit(i), unit(j))
        out.extend([("5b", (i,j), k, q), ("5", (i,j), scale(-1, k), scale(-1, q))])
    for i, j in product(range(5), repeat=2):
        if i != j:
            out.append(("S", (i,j), add(ks[i], scale(-1, ks[j])), add(unit(i), scale(-1, unit(j)))))
    return out


def field_content(sects, table, ts, w):
    spectrum = {}
    for kind, indices, k, q in sects:
        lift = 0
        for i in indices:
            lift ^= ts[i]
        modes = {
            "10": [("Q", w), ("u", 0), ("e", 0)],
            "10b": [("Qb", w), ("ub", 0), ("eb", 0)],
            "5b": [("d", 0), ("D", w)],
            "5": [("T", 0), ("Hu", w)],
            "S": [("S", 0)],
        }[kind]
        for role, wilson in modes:
            count = table[k][lift ^ wilson][1]
            if count:
                spectrum[role, q] = count
    return spectrum


def c2(fields):
    totals = {role: sum(n for (r, q), n in fields.items() if r == role)
              for role, _ in fields}
    return {r: n for r, n in totals.items() if r != "S"} == {
        "Q": 3, "u": 3, "e": 3, "d": 3, "D": 4, "Hu": 1}


def spectrum(ks, table):
    sects = sectors(ks)
    out, nh2 = [], 0
    for a, b, c, d in product(CHARS, repeat=4):
        ts = (a, b, c, d, a ^ b ^ c ^ d)
        for w in (1, 2, 3):
            fields = field_content(sects, table, ts, w)
            if c2(fields):
                out.append((ts, w, fields))
            if not any(r == "T" for r, _ in fields) and sum(
                    n for (r, _), n in fields.items() if r == "Hu") == 2:
                nh2 += 1
    return out, nh2


def topology():
    """Chern expansion in the square-free Chow ring of (P1)^4."""
    def multiply(a, b):
        out = {}
        for i, x in a.items():
            for j, y in b.items():
                if i & j == 0:
                    out[i | j] = out.get(i | j, 0) + x*y
        return out

    t_a = {i:2**i.bit_count() for i in range(16)}
    normal_inverse = {i:(-2)**i.bit_count() * prod(range(1, i.bit_count()+1))
                      for i in range(16)}
    c = multiply(t_a, normal_inverse)
    integrals = [sum(2*v for i,v in c.items() if i.bit_count()==2 and i & (1<<j)==0)
                 for j in range(4)]
    euler = sum(2*v for i,v in c.items() if i.bit_count()==3)
    return {"upstairs_h11":4, "upstairs_h21":4-euler//2, "upstairs_chi":euler,
            "downstairs_h11":4, "downstairs_h21":4-euler//8, "downstairs_chi":euler//4,
            "c2_pairings_upstairs":integrals,
            "distinct_triple_upstairs":2, "distinct_triple_downstairs_rational":"1/2"}


def i3(k):
    return 2 * (sum(k) + sum(prod(triple) for triple in combinations(k, 3)))


def slope(t):
    return tuple(4 * sum(a*b for a,b in combinations(t[:i]+t[i+1:], 2)) for i in range(4))


def bundle_invariants(ks):
    from sympy import sqrt
    t = (1,)*4
    if any(dot(k, slope(t)) for k in ks):
        t = (1, 1, 2+sqrt(7), 2+sqrt(7))
    gap = [24 + 2*sum(a*b for k in ks for a,b in combinations(k[:i]+k[i+1:], 2)) for i in range(4)]
    # Downstairs J-pairings of each projected rational fibre are unit vectors.
    # Descended graph divisors with one common factor intersect with degrees
    # (1/2,1/2,1/2,3/2), up to permutation.
    from fractions import Fraction
    degrees = [Fraction(x,4) for x in gap]
    graph = [Fraction(0)]*4
    if any(x.denominator != 1 for x in degrees):
        graph = [Fraction(1,2)]*4
        graph[degrees.index(max(degrees))] += 1
    fibres = tuple(x-y for x,y in zip(degrees,graph))
    assert all(n.denominator==1 and n>=0 for n in fibres)
    return {"graph_degrees":list(map(str,graph)), "fibre_multiplicities":list(map(int,fibres)),
            "c1": add(*ks), "indices": [i3(k) for k in ks], "anomaly_gap_upstairs": gap,
            "slope_zero": all(expand(dot(k, slope(t))) == 0 for k in ks), "t": list(map(str,t))}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--geometry", action="store_true")
    opts = parser.parse_args()
    data = read(HERE/"inputs.json")
    poly = polynomial(data["polynomial"])
    if opts.geometry:
        result = geometry(poly)
        assert all(result["jacobian_unit"])
        write(HERE/"geometry.json", result)
    from selection_audit import analyse
    actual = analyse(data, poly)
    write(HERE/"recomputed.json", actual)
    from handoff import build

    write(HERE/"wave23_handoff.json", build())


if __name__ == "__main__":
    main()
