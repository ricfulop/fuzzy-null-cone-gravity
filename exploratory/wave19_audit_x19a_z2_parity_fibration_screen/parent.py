"""C04 matter curves transverse to the non-abelian stacks."""
from itertools import product

import sympy as sp
from toric import LABELS, Y31, compact_fan, dot, generic_cartan, height

d = {i: sp.Symbol(f"d{i}") for i in LABELS}


def node_support(fan, nodes, node, removed=8):
    return [j for j, m in LABELS.items() if j != removed and
            dot(fan.rays[node][:2], m) == min(dot(fan.rays[t][:2], m) for t in nodes)]


def components(fan, node, support, y, extra, factor=None, dropped=()):
    """Use toric boundary valuations for Laurent factors and coordinate components."""
    boundary, intersection = fan.surface_matrix(node)
    nx, ny, _ = fan.rays[node]
    directions = [(x - z*nx, y - z*ny) for x, y, z in (fan.rays[a] for a in boundary)]
    valuations = [[dot(LABELS[i], direction) for i in support] for direction in directions]
    if factor is None:
        surviving = [j for j, i in enumerate(support) if i not in dropped]
        classes = [[min(row[j] for j in surviving) - min(row) for row in valuations]]
    else:
        classes = [[-min(dot(m, direction) for m in factor) for direction in directions]]
    product = intersection * sp.Matrix(classes[0])
    degrees = dict(zip(boundary, product))
    degrees[node] = -sum(degrees.get(i, 0) for i in boundary if fan.rays[i][2] == 1)
    q = sum(y[i]*v for i, v in degrees.items())
    qp = sum(extra[i]*v for i, v in degrees.items())
    return (q, qp, [degrees.get(i, 0) for i, ray in enumerate(fan.rays)
                    if ray[2] == 1 and ray[:2] != (0, 0)])


def run():
    z = sp.Symbol("z")
    rows = []
    toric_rows = []
    w = sp.Symbol("w_other")
    # The first four resultants use the vertical Laurent variable; f0 uses the horizontal one.
    for top, other, data in zip(Y31, reversed(Y31), (
        (
            ("e1", (1, 2, 3, 5, 6, 7), d[1]*z*z+d[2]*z+d[3], d[5]*z*z+d[6]*z+d[7], (0, 1)),
            ("e0", (5, 6, 7, 9, 10), d[9]*z+d[10], d[5]*z*z+d[6]*z+d[7], (0, 1)),
        ),
        (
            ("f2", (1, 2, 3, 6, 7), d[1]*z*z+d[2]*z+d[3], d[6]*z+d[7], (0, 1)),
            ("f0", (1, 5, 6, 9), d[1]*z+d[5], d[6]*z+d[9], (1, 0)),
            ("f1", (6, 7, 9, 10), d[6]*z+d[7], d[9]*z+d[10], (0, 1)),
        ),
    )):
        fan, nodes = compact_fan(top, 8)
        y = height(top, 8)["generator"]
        qseed = [1, 0, 0, 0, -1] + [0]*(len(fan.rays)-5)
        extra, _, _ = generic_cartan(fan, nodes, qseed)
        for node, (name, expected_support, a, b, segment) in zip(nodes, data):
            support = node_support(fan, nodes, node)
            assert tuple(support) == expected_support
            orders = {j: -min(dot(m, point) for point in other) for j, m in LABELS.items()}
            substitution = {symbol: symbol*w**orders[j] for j, symbol in d.items()}
            locus = sp.resultant(a.xreplace(substitution), b.xreplace(substitution), z)
            common = min(term[0][0] for term in sp.Poly(locus, w).terms())
            residual = sp.factor(locus/w**common)
            if name == "e0":
                assert sp.expand(residual.subs(w, 0) + d[9]*(d[10]*d[6]-d[7]*d[9])) == 0
            charge = components(fan, node, support, y, extra, ((0, 0), segment))
            rows.append({"node": name, "locus_away_from_other_stack": str(sp.factor(residual.subs(w, 1))),
                         "residual_locus": str(residual), "collision_power_removed": common,
                         "segment_component": charge})
            for j in support:
                drop = components(fan, node, support, y, extra, dropped=[j])
                if any(drop[2]) or any(drop[:2]):
                    toric_rows.append({"node": name, "dropped": j, "component": drop,
                                       "unit": j in {1, 2, 3, 5, 9, 10}})
    return {"resultants": rows, "coordinate_components": toric_rows,
            "split_loci": split_loci(rows), "F2_e0_cross_term": f2_mixed_term(),
            "singlet_elimination": singlets(),
            "selection": selection()}




def f2_mixed_term():
    """Restore d8 as a symbol to check the original source's e0 cross term."""
    z = sp.Symbol("z")
    left = d[8]*z*z+d[9]*z+d[10]
    right = d[5]*z*z+d[6]*z+d[7]
    result = sp.Poly(sp.resultant(left, right, z), *d.values())
    term = d[5]*d[7]*d[8]*d[10]
    return str(result.coeff_monomial(term)*term)

def split_loci(rows):
    """At the canonical point d1,d2,d3 are units, so their roots are constant."""
    r1, r2, w = sp.symbols("r1 r2 w_other")
    substitute = {d[2]: -d[1]*(r1+r2), d[3]: d[1]*r1*r2}
    factors = {
        "e1": [d[5]*w*r*r+d[6]*r+d[7] for r in (r1, r2)],
        "f2": [d[6]*r+d[7] for r in (r1, r2)],
    }
    for row in rows:
        node = row["node"]
        if node in factors:
            polynomial = sp.sympify(row["residual_locus"]).subs(substitute)
            power = 2 if node == "e1" else 1
            assert sp.expand(polynomial-d[1]**power*sp.prod(factors[node])) == 0
    return {name: [str(expr) for expr in pair] for name, pair in factors.items()}

def singlets():
    """On the complement of the gauge stacks, b1,b5,b9,b10 are units."""
    b = {i: sp.Symbol(f"b{i}") for i in LABELS}
    u, v = sp.symbols("u v")
    poly = sum(b[i]*u**(x+1)*v**(y+1) for i,(x,y) in LABELS.items() if i != 8)
    assert sp.expand(poly.subs(u, 0) - b[9]*v-b[10]) == 0
    divisors = [(u, -b[5]/b[1], v, (1, 0)), (v, -b[10]/b[9], u, (1, 1))]
    return [{"factor_variable": str(x), "root": str(root), "e_charge": charge,
             "equations": [str(sp.factor(expr)) for expr in sp.Poly(poly.subs(x, root), y).all_coeffs() if expr != 0]}
            for x, root, y, charge in divisors]


def selection():
    """Generic parent, three-family diagonal selection and a single Higgs pair."""
    # Conjugate the f1 and f0 segment components for u^c and the even d^c.
    q, up = sp.Rational(-1, 3), sp.Rational(-2, 3)
    rows = []
    for down, lepton, electron, hu, hd in product(
            (sp.Rational(1, 3), sp.Rational(-2, 3)), (0, -1), (0, 1), (0, 1), (0, -1)):
        if lepton == hd:
            continue
        ops = {"up": q+up+hu, "down": q+down+hd, "electron": lepton+electron+hd,
               "mu": hu+hd, "LQD": lepton+q+down, "LLE": 2*lepton+electron,
               "UDD": up+2*down}
        rows.append({"q_prime": [q, up, down, lepton, electron, hu, hd], "operators": ops})
    dangerous = ("LQD", "LLE", "UDD")
    preserved = [r for r in rows if r["operators"]["up"] == 0
                 and all(r["operators"][op] != 0 for op in dangerous)]
    full = [r for r in preserved if all(r["operators"][op] == 0
                                       for op in ("mu", "electron", "down"))]
    return {"charge_order": ["Q", "uc", "dc", "L", "ec", "Hu", "Hd"],
            "up_allowed_rpv_forbidden_by_continuous_charge": preserved,
            "also_down_lepton_mu": full}
