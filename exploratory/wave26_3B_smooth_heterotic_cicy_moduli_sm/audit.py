"""Recompute geometry, equivariant spectrum and obstruction inputs."""

import hashlib
import json
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

from cohomology import add, line_cohomology, rank, swap
from verdict import grade, link4_released


ROOT = Path(__file__).resolve().parent
DEGREES = (
    (-1, 0, 0, 1), (-1, -3, 2, 2), (0, 1, -1, 0),
    (1, 1, 0, -2), (1, 1, -1, -1),
)
THETA = (-4, 1, 6, 1, -4)
UNITS = tuple(tuple(int(i == j) for i in range(5)) for j in range(5))
WILSON = {"Q": "01", "u": "00", "e": "00", "d": "00", "L": "01",
          "H_u": "01", "H_d": "01", "T_u": "00", "T_d": "00"}


PINNED_INPUTS = {
    "geometry_evidence.json": "38969c9fb4e3e8282052d7b85baf7452c9871edc358930fe5798493b4a31633b",
    "polynomial.json": "02a2aafe9f7280ae843ca06e3fd7445a885162c7f5a9514b9fb9c0553435ed2e",
}


def load(name):
    data = (ROOT / name).read_bytes()
    expected = PINNED_INPUTS.get(name)
    if expected is not None and hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"Pinned geometry input changed: {name}")
    return json.loads(data)


def neg(vec):
    return tuple(-x for x in vec)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def fixed_point_values(polynomial):
    fixed_on_p1 = {
        "g1": ((1, 0), (0, 1)),
        "g2": ((1, 1), (1, -1)),
        "g12": ((1, 1j), (1, -1j)),
    }
    from math import prod

    # Gaussian-integer coordinates and bounded coefficients make these small
    # integer operations exact in binary64, including both complex components.
    return {
        g: [
            sum(c * prod(x**a * y**b for (x, y), (a, b) in zip(pt, mono, strict=True))
                for mono, c in polynomial.items())
            for pt in product(points, repeat=4)
        ]
        for g, points in fixed_on_p1.items()
    }


def chern_and_slopes(polynomial):
    cols = tuple(zip(*DEGREES))
    c1 = [sum(col) for col in cols]
    # c(TX)=prod_i(1+2J_i)/(1+2 sum_i J_i), in the ambient ring.
    d = lambda i, j, k: 2 if len({i, j, k}) == 3 else 0
    c2_tx = [sum(4 * d(i, j, k) for i, j in combinations(range(4), 2)) for k in range(4)]
    c2_v = [
        -sum(v[i] * v[j] * d(i, j, k) for v in DEGREES
             for i, j in combinations(range(4), 2))
        for k in range(4)
    ]
    deficit = [a - b for a, b in zip(c2_tx, c2_v, strict=True)]
    points = fixed_point_values(polynomial)
    evidence = load("geometry_evidence.json")
    inherited_charts = {
        prime: len(check["charts"])
        for prime, check in evidence["singular"].items()
        if all(row["groebner_is_one"] for row in check["charts"])
    }
    assert set(inherited_charts.values()) == {16}
    assert all(all(values) for values in points.values())
    assert all(polynomial.get(swap(m)) == c and sum(b for _, b in m) % 2 == 0
               for m, c in polynomial.items())
    assert c1 == [0] * 4
    assert all(sum(v) % 2 == 0 for v in DEGREES)
    assert rank(DEGREES) == 3
    assert all(sum(v) == 0 for v in DEGREES)
    assert all(x >= 0 and x % 4 == 0 for x in deficit)
    assert sum(THETA) == 0 and all(dot(THETA, col) == 0 for col in cols)
    return {
        "fixed_points_excluded": sum(map(len, points.values())),
        "inherited_smoothness_charts": inherited_charts,
        "c1_cover": c1,
        "c2_tangent_cover_pairings": c2_tx,
        "c2_visible_cover_pairings": c2_v,
        "c2_hidden_cover_pairings": [0] * 4,
        "brane_pullback_curve_coefficients": deficit,
        "brane_curve_orbit_multiplicities": [x // 4 for x in deficit],
        "slope_rank": rank(DEGREES),
        "slope_ray": [1, 1, 1, 1],
        "volume_cover_on_unit_ray": 8,
        "volume_quotient_on_unit_ray": 2,
        "unbroken_visible_u1_generator": list(THETA),
        "hodge_quotient": [4, 20],
    }


def spectrum(polynomial):
    single = {i + 1: line_cohomology(v, polynomial) for i, v in enumerate(DEGREES)}
    wedge = {
        (a + 1, b + 1): line_cohomology(add(DEGREES[a], DEGREES[b]), polynomial)
        for a, b in combinations(range(5), 2)
    }
    dual_wedge = {
        (a + 1, b + 1): line_cohomology(neg(add(DEGREES[a], DEGREES[b])), polynomial)
        for a, b in combinations(range(5), 2)
    }
    end = {
        (a + 1, b + 1): line_cohomology(add(la, neg(lb)), polynomial)
        for a, la in enumerate(DEGREES) for b, lb in enumerate(DEGREES) if a != b
    }
    trivial = line_cohomology((0, 0, 0, 0), polynomial)
    matter10 = {a: h for a, h in single.items() if h["00"][1]}
    matter5 = {ab: h for ab, h in wedge.items() if h["00"][1]}
    higgs_down = {ab: h for ab, h in wedge.items() if h["01"][1] > h["00"][1]}
    higgs_up = {ab: h for ab, h in dual_wedge.items() if h["01"][1]}
    singlets = {f"{a}{b}": h["00"][1] for (a, b), h in end.items() if h["00"][1]}
    physical = {
        field: sum(h[WILSON[field]][1] for h in single.values())
        for field in ("Q", "u", "e")
    } | {
        "d": sum(h[WILSON["d"]][1] for h in wedge.values()),
        "L": sum(h[WILSON["L"]][1] for h in matter5.values()),
        "H_d": sum(h[WILSON["H_d"]][1] for h in higgs_down.values()),
        "H_u": sum(h[WILSON["H_u"]][1] for h in higgs_up.values()),
        "T_d": sum(h[WILSON["T_d"]][1] for h in higgs_down.values()),
        "T_u": sum(h[WILSON["T_u"]][1] for h in dual_wedge.values()),
    }
    assert all(h[c][2] == 0 for h in single.values() for c in h)
    assert set(matter10) == {2, 4} and set(matter5) == {(2, 5), (4, 5)}
    assert set(higgs_up) == set(higgs_down) == {(2, 4)}
    assert physical == {"Q": 3, "u": 3, "e": 3, "d": 3, "L": 3,
                        "H_u": 1, "H_d": 1, "T_u": 0, "T_d": 0}
    return {
        "h_V_cover": [sum(row[q] for h in single.values() for row in h.values())
                       for q in range(4)],
        "h_V_quotient": [sum(h["00"][q] for h in single.values()) for q in range(4)],
        "physical_multiplicities": physical,
        "h_endV_quotient_1": sum(singlets.values()) + 5 * trivial["00"][1],
        "h_diagonal_EndV_quotient_2": 5 * trivial["00"][2],
        "singlets": singlets,
        "line_cohomologies": single,
        "wedge_cohomologies": {f"{a}{b}": h for (a, b), h in wedge.items()},
        "dual_wedge_cohomologies": {f"{a}{b}": h for (a, b), h in dual_wedge.items()},
        "off_diagonal_cohomologies": {f"{a}{b}": h for (a, b), h in end.items()},
    }


def operators(singlets):
    _, e2, _, e4, e5 = UNITS
    tens = (e2, e4)
    fives = (add(e2, e5), add(e4, e5))
    hu = neg(add(e2, e4))
    charges = {
        label: add(UNITS[int(label[0]) - 1], neg(UNITS[int(label[1]) - 1]))
        for label in singlets
    }
    assert all(dot(q, THETA) % 2 == 1 for q in (*tens, *fives, *charges.values()))
    assert dot(hu, THETA) % 2 == 0
    d4 = [add(a, add(b, c)) for a, b, c in product(tens, fives, fives)]
    d5 = [add(add(a, b), add(c, d)) for a, b, c, d in product(tens, tens, tens, fives)]
    lhu = [add(q, hu) for q in fives]
    assert all(q[0] <= 0 for q in charges.values())
    assert all(q[0] == 0 and sum(q) == 5 for q in d4 + d5)
    assert all(sum(q) == 0 and any(q) for q in lhu)
    assert add(lhu[1], charges["25"]) == (0,) * 5
    # Chiral charges of the complete SM families and singlets. The Higgs
    # pair is vectorlike under both the SM and the surviving U(1).
    weighted = [(30, dot(e2, THETA)), (15, dot(add(e2, e5), THETA))]
    weighted += [(n, dot(charges[label], THETA)) for label, n in singlets.items()]
    anomalies = {
        "gravitational": sum(n * q for n, q in weighted),
        "cubic": sum(n * q**3 for n, q in weighted),
        "SU5_mixed_twice_dynkin_index": 3 * (3 * dot(e2, THETA) + dot(add(e2, e5), THETA)),
    }
    assert all(value == 0 for value in anomalies.values())
    return {
        "unbroken_u1_anomalies": anomalies,
        "matter_parity_action": [x % 2 for x in THETA],
        "perturbative_trilinear_charge_assignments_forbidden": len(d4),
        "perturbative_quartic_charge_assignments_forbidden": len(d5),
        "arbitrary_perturbative_singlet_insertions_for_trilinear_and_quartic": "forbidden",
        "bare_LHu_charge_assignments_forbidden": len(lhu),
        "allowed_if_odd_singlet_condenses": "S25 L45 H_u",
        "nonperturbative_proton_rate": None,
    }


def calculate():
    polynomial = {
        tuple(map(tuple, term["mono"])): term["c"] for term in load("polynomial.json")["terms"]
    }
    geo = chern_and_slopes(polynomial)
    spec = spectrum(polynomial)
    proton = operators(spec["singlets"])
    hypercharge = (Fraction(-1, 3),) * 3 + (Fraction(1, 2),) * 2
    level = 2 * dot(hypercharge, hypercharge)
    gates = {
        "exact_spectrum": "pass",
        "effective_bianchi": "pass",
        "interior_slope_stability": "pass",
        "no_extra_visible_u1": "fail",
        "matter_parity_and_proton_safety": "unverified",
        "coupled_stabilization": "fail",
        "weak_coupling_and_large_volume": "unverified",
    }
    return {
        "geometry": geo,
        "spectrum": spec,
        "operator_audit": proton,
        "hypercharge_level": str(level),
        "moduli": {
            "visible_atiyah_rank": 0,
            "complex_structure_directions_unlifted_by_visible_atiyah_map": 20,
            "charged_infinitesimal_bundle_deformations": spec["h_endV_quotient_1"],
            "hidden_simple_factors_for_trivial_bundle": 1,
            "physical_ST_axions_at_least": 5 - geo["slope_rank"],
            "single_condensate_ST_axion_block": [[0, 0], [0, 0]],
            "vacuum_hessian": None,
            "g_s": None,
            "vacuum_volume": None,
        },
        "gates": gates,
        "verdict": grade(gates),
        "link4": {
            "released": link4_released(gates),
            "physical_scales": None,
            "fabricated_proxy_spectrum_used": False,
        },
    }
