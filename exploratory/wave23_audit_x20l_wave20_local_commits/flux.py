"""Independent equivariant intersections for the canonical rem=(3,10) chamber."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import ceil, floor, prod
import json
from subprocess import check_output

from sympy import Matrix

from toric import add_ray, det, dot, elementary, localization, series_factor, solve3

BASE_REF = "47eea863d50ee55289a53c71a212776c29d65aab"
BASE_PATH = "exploratory/wave18_track18a_matter_parity_sage410/inputs/hit_bases.json"
P3 = {
    "name": "P3",
    "points": [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1)],
    "cones": list(combinations(range(4), 3)),
    "basis_rays": [3],
}
FIBRE = {"x": (1, 0), "y": (0, 1), "t": (-1, 0), "s": (0, -1)}
CHARACTERS = {i: (x, y) for i, (x, y) in zip(
    (1, 2, 3, 5, 6, 7, 8, 9, 10), product((1, 0, -1), repeat=2), strict=True)}
TOP2 = ((-1, 0), (0, 0))
TOP3 = ((-1, 1), (0, 0), (0, 1))


def chamber(removed=(3, 10)):
    rays = {i: (*v, 0, 0) for i, v in FIBRE.items()} | {
        "e0": (0, 0, 1, 0), "f0": (0, 0, 0, 1)
    }
    cycle = tuple(FIBRE)
    cones = [(a, b, "e0", "f0") for a, b in zip(cycle, cycle[1:] + cycle[:1], strict=True)]
    corners = {3: ("t", "y", "r3"), 8: ("x", "s", "r8"), 10: ("x", "y", "r10")}
    for index in removed:
        cones = add_ray(rays, cones, *corners[index])
    f1_edge = ("f0", "r3", "f1") if 3 in removed else ("f2", "t", "f1")
    for edge in [("e0", "t", "e1"), ("f0", "y", "f2"), f1_edge]:
        cones = add_ray(rays, cones, *edge)
    return rays, cones


def chart_values(rays, cones, k, w2, w3, twist_x, twist_y, uv):
    u, v = uv
    parameter = (u - twist_x, v - twist_y, w2, w3)
    for weights, euler in localization(rays, cones, parameter):
        yield weights, Q(w2 * w3, euler), sum(weights.values()) + k - w2 - w3


def linear(values, coeffs):
    return sum(values[i] * c for i, c in coeffs.items())


def shioda(charts, seed, zero="r3"):
    """Fix the Cartan and zero-section pairings using the intersection form."""
    basis = ("e1", "f1", "f2", "K")
    constraints = ("e1", "f1", "f2", zero)

    def pairing(left, right):
        return sum(linear(w, left) * linear(w, right) * y * wt for w, wt, y in charts)

    matrix = Matrix([[pairing({a: 1}, {b: 1}) for b in basis] for a in constraints])
    rhs = Matrix([-pairing({a: 1}, seed) for a in constraints])
    solution = matrix.inv() * rhs
    return seed | {i: Q(c) for i, c in zip(basis, solution, strict=True)}


@cache
def relative_data(uv=(10009, 30011)):
    rays, cones = chamber()
    seeds = ({"x": 1, "y": -1, "r3": -1}, {"r10": 1, "r3": -1})

    def corrections(k, seed):
        charts = [(w | {"K": 1}, wt, y)
                  for w, wt, y in chart_values(rays, cones, k, k, k, k, 0, uv)]
        return shioda(charts, seed)

    divisors = []
    for seed in seeds:
        at_one, at_two = corrections(1, seed), corrections(2, seed)
        assert all(at_one[i] == at_two[i] for i in at_one if i != "K")
        divisors.append(at_one | {"K": at_two["K"] - at_one["K"]})
    return rays, cones, *divisors


def base_data(base):
    rays = dict(enumerate(map(tuple, base["points"])))
    cones = list(map(tuple, base["cones"]))
    assert set().union(*map(set, cones)) == rays.keys()
    for face in {frozenset(pair) for cone in cones for pair in combinations(cone, 2)}:
        i, j = sorted(face)
        opposite = [next(iter(set(cone) - face)) for cone in cones if face <= set(cone)]
        assert len(opposite) == 2
        assert det([rays[i], rays[j], rays[opposite[0]]]) * det([rays[i], rays[j], rays[opposite[1]]]) == -1
    dual_vertices = {
        point for ids in combinations(rays, 3)
        if (point := solve3([rays[i] for i in ids], [-1]*3)) is not None
        and all(dot(point, ray) >= -1 for ray in rays.values())
    }
    bounds = [range(ceil(min(values)), floor(max(values)) + 1) for values in zip(*dual_vertices)]
    sections = sum(all(dot(point, ray) >= -1 for ray in rays.values()) for point in product(*bounds))
    bpf = all(solve3([rays[i] for i in cone], [-1]*3) in dual_vertices for cone in cones)
    return rays, cones, sections, bpf


def point_fibre():
    rays, cones, _, _ = relative_data()
    star = [tuple(i for i in cone if i not in ("e1", "f0"))
            for cone in cones if {"e1", "f0"} <= set(cone)]
    quotient = {i: (rays[i][0] + rays[i][2], rays[i][1]) for i in set().union(*map(set, star))}
    assert {i: sum(i in edge for edge in star) for i in quotient} == dict.fromkeys(quotient, 2)
    self_numbers = {}
    # Smooth surface fan has a wall relation v_left + v_right = -D_i^2 v_i.
    for i, ray in quotient.items():
        neighbors = [quotient[next(j for j in edge if j != i)] for edge in star if i in edge]
        axis = next(j for j, value in enumerate(ray) if value)
        self_numbers[i] = -Q(sum(v[axis] for v in neighbors), ray[axis])

    entries = []
    for w, euler in localization(quotient, star, (7, 29)):
        e1, f0 = -w["e0"], -w["f1"]
        ambient = [*w.values(), e1, f0]
        y = sum(ambient)
        c_y = series_factor([1, 0, 0], y, inverse=True)
        for d in ambient:
            c_y = series_factor(c_y, d)
        entries.append((w | {"e1": e1, "f0": f0, "Hx": w["t"] + w["f1"] + e1,
                              "Hy": w["s"], "R3": w["f1"], "r10": 0, "f2": 0, "K": 0}, euler, c_y[2], (e1-y)*(f0-y)))
    c2 = sum(Q(c, e) for _, e, c, _ in entries)

    def pair(a, b):
        return sum(Q(w.get(a, 0) * w.get(b, 0), e) for w, e, _, _ in entries)

    return {"rays": quotient, "star": sorted(map(sorted, star)), "self": self_numbers,
            "c2_dot_S": c2, "S_self": sum(Q(n, e) for _, e, _, n in entries)}, pair


def polynomial_support(removed):
    rays, _ = chamber(removed)
    results = {}
    for label, m in CHARACTERS.items():
        if label in removed:
            continue
        floor2 = min(dot(m, r) for r in TOP2)
        floor3 = min(dot(m, r) for r in TOP3)
        results[label] = {
            key: (1 + dot(m, ray[:2]) if not any(ray[2:]) else
                  dot(m, ray[:2]) - (floor2 if ray[2] else floor3))
            for key, ray in rays.items()
        }
    return results


def base_flux(base, uv=(10009, 30011), parameter=(11, 97, 619)):
    rays, cones, sections, bpf = base_data(base)
    base_charts = list(localization(rays, cones, parameter))
    assert sum(all(w[i]>0 for i in c) for c, (w, _) in zip(cones, base_charts, strict=True)) == 1
    k3 = sum(Q(sum(w.values())**3, e) for w, e in base_charts)
    c1c2 = sum(Q(sum(w.values()) * elementary(w.values(), 2), e)
                for w, e in base_charts)
    fib_rays, fib_cones, y_div, second = relative_data(uv)
    surface, pair_s = point_fibre()
    fib = ("Hx", "Hy", "R3", "r10", "e1", "f2", "f1")
    bd = tuple(base["basis_rays"])
    basis = tuple(combinations_with_replacement(bd + fib, 2))
    order = {i: j for j, i in enumerate(bd + fib)}

    def key(*factors):
        return tuple(sorted(factors, key=order.__getitem__))

    # Degree-zero fibre lift scaling and toric Chern character evaluation.
    evaluations = []
    for bw, e_base in base_charts:
        k = sum(bw.values())
        for fw, relative, hy in chart_values(fib_rays, fib_cones, k, k, k, k, 0, uv):
            chern = [1, 0, 0, 0, 0]
            for v in [*bw.values(), *fw.values()]:
                chern = series_factor(chern, v)
            for v in (k, k, hy):
                chern = series_factor(chern, v, inverse=True)
            assert chern[1] == 0
            w = bw | fw | {"K": k}
            w["Y"] = linear(w, y_div)
            w["P"] = linear(w, second) - w["Y"]
            w["Hx"] = w["t"] + w["r3"] + w["f1"] + w["e1"]
            w["Hy"] = w["s"]
            w["R3"] = w["r3"] + w["f1"]
            evaluations.append((w, relative / e_base, hy, chern))


    def integrate(factors=(), power_y=1, chern=0):
        return sum(prod(w[i] for i in factors) * wt * y**power_y * c[chern]
                   for w, wt, y, c in evaluations)

    @cache
    def degree(factors):
        return integrate(factors)

    gram = Matrix([[degree(key(*a, *b)) for b in basis] for a in basis])
    pivots = gram.rref()[1]
    independent = [basis[i] for i in pivots]

    def row(extras, power_y=1):
        return Matrix([[integrate((*c, *extras), power_y) for c in independent]])

    geometric = Matrix.vstack(*(row(pair) for pair in combinations_with_replacement(bd, 2)),
                              *(row((i, j)) for i in bd for j in ("r3", "e1", "f1", "f2", "Y")))
    y_rows = Matrix.vstack(*(row((i, "Y")) for i in bd))
    p_rows = Matrix.vstack(*(row((i, "P")) for i in bd))
    perp_rows = p_rows + Q(4,5)*y_rows
    kp = row(("K", "P"))
    q = row(("e1", "f1"))
    u = row(("f0", "t", "K"), power_y=0)
    s = Matrix([[pair_s(*c) for c in independent]])
    v_y = geometric.nullspace()
    v_anom = geometric.col_join(kp).nullspace()
    v_massless_p = geometric.col_join(p_rows).nullspace()
    assert all((4*q - kp + k3*s) * v == Matrix([0]) for v in v_y)
    assert all((q - u) * v == Matrix([0]) for v in v_anom)
    massless = v_massless_p[0]
    unit = massless / (q * massless)[0] * k3
    subgram = gram.extract(pivots, pivots)
    unit_sq = (unit.T * subgram * unit)[0]
    k_linear = Matrix([[sum(Q(w[i]*sum(w.values())**2, e) for w,e in base_charts) for i in bd]])
    k_pairing = Matrix([[sum(Q(w[i]*w[j]*sum(w.values()), e) for w,e in base_charts)
                         for j in bd] for i in bd])
    f_directions = subgram.inv() * perp_rows.T
    assert Matrix.hstack(unit, f_directions).rank() == len(v_y)
    assert geometric * f_directions == Matrix.zeros(geometric.rows, len(bd))
    assert kp * f_directions == -Q(4,5)*k_linear
    assert q * f_directions == -Q(1,5)*k_linear
    assert s * f_directions == Matrix.zeros(1, len(bd))
    assert f_directions.T * subgram * f_directions == -Q(4,5)*k_pairing
    f_orthogonal = Matrix.hstack(*k_linear.nullspace()) if len(bd)>1 else Matrix.zeros(len(bd), 0)
    restricted = f_orthogonal.T * k_pairing * f_orthogonal
    assert all((-restricted[:i,:i]).det() > 0 for i in range(1, len(bd)))
    shifted = Q(3, k3) * (s * unit)[0] + surface["c2_dot_S"]/2
    euler = integrate(chern=4)
    tadpole = euler/24 - Q(9, 2*k3**2) * unit_sq
    quadratic_pairings = [Q(3, k3) * sum(c*degree(key(*a, *b)) for a,c in zip(independent, unit, strict=True))
                          + integrate(b, chern=2)/2 for b in basis]
    c2_odd = [b for b in basis if integrate(b, chern=2) % 2]
    class_nonintegral = [list(b) for b, val in zip(basis, quadratic_pairings, strict=True)
                         if val.denominator != 1]
    return {
        "K3": k3, "c1c2": c1c2, "cones": len(cones), "h11": len(bd), "h0_K": sections, "K_BPF": bpf,
        "gram_rank": len(pivots), "dimensions_Y_anomaly_massless_P": list(map(len, (v_y, v_anom, v_massless_p))),
        "point_identity": True, "G_unit_dot_S": (s * unit)[0], "G_unit_sq": unit_sq,
        "G_unit": [[a, c] for a, c in zip(independent, unit, strict=True) if c],
        "pairing": shifted, "euler": euler, "tadpole_F0": tadpole,
        "nonintegral_quadratic_products_F0": class_nonintegral, "c2_odd_products": c2_odd,
        "F_K2_perp_negative_definite": True, "F_directions":len(bd),
    }


def read_bases(repo=None):
    from hashlib import sha256

    source = check_output(["git", "show", f"{BASE_REF}:{BASE_PATH}"], cwd=repo)
    assert sha256(source).hexdigest() == "1969e65b2e1694accdeb0a1b803c02b2b96a29c65dca5df2084fee666f53bbff"
    return [*json.loads(source), P3]
