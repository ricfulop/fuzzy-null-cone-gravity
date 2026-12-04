"""Exact operator charges for the frozen holomorphic matter basis."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import gcd

from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

# Negative legs denote conjugates for nonholomorphic operators in this basis.
FAMILIES = {
    "QLd": ("Q L d", "4W"), "LLe": ("L L e", "4W"), "udd": ("u d d", "4W"),
    "LHu": ("L Hu", "4W"), "QQQL": ("Q Q Q L", "5W"),
    "uude": ("u u d e", "5W"), "QQQHd": ("Q Q Q Hd", "5W"),
    "QueHd": ("Q u e Hd", "5W"), "LH_uLH_u": ("L Hu L Hu", "5W"),
    "LHuHdHu": ("L Hu Hd Hu", "5W"), "NN": ("N N", "Majorana"),
    "udK": ("u -d e", "5K"), "HH_eK": ("-Hu Hd e", "5K"),
    "QQdK": ("Q Q -d", "5K"),
    "duql": ("-d -u Q L", "6"), "qque": ("Q Q -u -e", "6"),
    "qqql": ("Q Q Q L", "6"), "duue": ("-d -u -u -e", "6"),
    "qqdN": ("Q Q -d -N", "6"), "uddN": ("-u -d -d -N", "6"),
    "Yu": ("Q u Hu", "C3"), "Yd": ("Q d Hd", "C3"),
}
SM_6Y = {"Q": 1, "u": -4, "d": 2, "L": -3, "e": 6, "N": 0, "Hu": 3, "Hd": -3}
ONE = (1,) * 5
ZERO = (0,) * 5


def add(*vectors):
    return tuple(map(sum, zip(*vectors)))


def times(k, vector):
    return tuple(k * x for x in vector)


def role_set(fields, operator, family):
    legs = operator.split()
    bases = [leg.lstrip("-") for leg in legs]
    charges = set()
    for indices in product(*(range(len(fields.get(base, ()))) for base in bases)):
        if family in {"LLe", "udd", "uude", "QQQL", "QQQHd"}:
            antisym = {"LLe": (0, 1), "udd": (1, 2), "uude": (0, 1),
                       "QQQL": (0, 1, 2), "QQQHd": (0, 1, 2)}
            if len({indices[i] for i in antisym[family]}) == 1:
                continue
        charges.add(add(*(times(-1 if leg.startswith("-") else 1, fields[base][i])
                          for leg, base, i in zip(legs, bases, indices))))
    return sorted(charges)


def light_fields(sheet):
    raw = sheet["representative"]["fields"]
    triplets = {tuple(f["charge"]): f["mult"] for f in raw
                if f["kind"] == "5b" and f["component"] == "T"}
    fields = {}
    for f in raw:
        kind, role, charge, n = f["kind"], f["component"], tuple(f["charge"]), f["mult"]
        if kind == "5b" and role == "T":
            role = "d"
        elif kind == "5" and role == "D":
            role = "Hu"
        elif kind == "5b" and role == "D":
            lepton_slots = min(n, triplets.get(charge, 0))
            fields.setdefault("L", []).extend([charge] * lepton_slots)
            role, n = "Hd", n - lepton_slots
        fields.setdefault(role, []).extend([charge] * n)
    return fields


def min_insertions(charge, roots, signed):
    """Two independent roots in the marked supports. Solve over exact integers."""
    quotient = sum(charge) // 5
    if 5 * quotient != sum(charge):
        return None
    mat = Matrix(roots).T
    wanted = Matrix([quotient - q for q in charge])
    try:
        powers = mat.gauss_jordan_solve(wanted)[0]
    except ValueError:
        return None
    if any(not p.is_Integer or (p < 0 and not signed) for p in powers):
        return None
    return int(sum(abs(p) for p in powers))


def tetra_rules(sheet):
    fields = light_fields(sheet)
    units = [tuple(int(j == i) for j in range(5)) for i in range(5)]
    roots = [add(units[i], times(-1, units[j])) for i, j in sheet["support_root_pairs_0_based"]]
    xyz = list(zip(*sheet["degrees"]))
    halfsum = tuple(int(sum(k) // 2) for k in sheet["degrees"])
    anomaly = add(*(times(weight, q) for role, weight in (("Q", 2), ("u", 1), ("d", 1))
                    for q in fields[role]))
    basis = hermite_normal_form(Matrix([ONE, *xyz, halfsum, anomaly, *roots]).T)
    inverse = basis.inv()
    lattice_index = abs(int(basis.det()))
    assert sheet["remnant_cartan_smith"] == [lattice_index]
    theta = sheet["theta"]
    results = {}
    for family, (operator, dim) in FAMILIES.items():
        charges = role_set(fields, operator, family)
        if not charges:
            continue
        allowed = [q for q in charges if all(p.is_Integer for p in inverse * Matrix(q))]
        insertion_orders = [min_insertions(q, roots, signed=dim in {"5K", "6"}) for q in allowed]
        finite = [n for n in insertion_orders if n is not None]
        results[family] = {
            "theta_charges": sorted(set(sum(a*b for a,b in zip(theta,q)) for q in charges)),
            "charge_vectors": charges, "allowed_by_full_lattice": allowed,
            "min_vev_insertions": min(finite, default=None),
            "perturbative_charge_vectors": sum(n is not None for n in insertion_orders),
        }
    return results


def bhop_rules(sheet):
    charge_map = {key: [(q,)] * sheet["light"][key] for key, q in sheet["q3BL"].items()}
    results = {}
    for family, (operator, kind) in FAMILIES.items():
        y = sum(SM_6Y[leg.lstrip("-")] * (-1 if leg.startswith("-") else 1)
                for leg in operator.split())
        assert y == 0
        charge, = (q for q, in role_set(charge_map, operator, family))
        signed = kind in {"5K", "6"}
        vev_charge = sheet["q3BL"]["N"]
        insertion = None
        if charge % vev_charge == 0 and (charge <= 0 or signed):
            insertion = abs(charge // vev_charge)
        results[family] = {"6Y": y, "3BL": charge, "min_vev_insertions": insertion,
                           "allowed_by_BminusL_remnant": charge % vev_charge == 0}
    return results


def bhop_gauge_trace(sheet):
    """Charge traces over chiral multiplets with gauge and family dimensions."""
    dims = {"Q": 6, "u": 3, "d": 3, "L": 2, "e": 1, "N": 1, "Hu": 2, "Hd": 2}
    return sum(sheet["q6Y"][key] * sheet["q3BL"][key] * d * sheet["light"][key]
               for key, d in dims.items())


def tetra_gauge_trace(sheet):
    fields = light_fields(sheet)
    dims = {"Q": 6, "u": 3, "d": 3, "L": 2, "e": 1, "Hu": 2, "Hd": 2}
    return sum(SM_6Y[key] * d * sum(a*b for a,b in zip(q, sheet["theta"]))
               for key, d in dims.items() for q in fields[key])


def bhop_broken_roots(sheet):
    y = [-2, -2, -2, 3, 3]
    bl = [-2, -2, -2, 0, 0]
    vector = sheet["wilson"]["vector"]
    w = [vector["T"]] * 3 + [vector["Hu"]] * 2
    multiplicities = Counter()
    for i, j in combinations(range(5), 2):
        for s, t in product((-1, 1), repeat=2):
            character = tuple((s*a + t*b) % 3 for a, b in zip(w[i], w[j]))
            if character != (0, 0):
                multiplicities[s*y[i] + t*y[j], s*bl[i] + t*bl[j], character] += 1
    return [{"6Y": y6, "3BL": x3, "wilson": ab, "multiplicity": n}
            for (y6, x3, ab), n in sorted(multiplicities.items())]


def check_hypercharge(generator):
    return gcd(*generator) == 1 and sum(generator) == 0 and sum(q*q for q in generator) == 30
