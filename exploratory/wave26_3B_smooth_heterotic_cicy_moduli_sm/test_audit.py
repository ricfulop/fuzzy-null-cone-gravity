"""Cross-check the exact audit and its frozen release conditions."""

import json
from itertools import combinations

from audit import DEGREES, THETA, add, calculate, dot, load
from cohomology import line_cohomology
from reproduce import reject_constant, unique_object, verify_frozen
from verdict import grade, link4_released


def test_frozen():
    assert verify_frozen() == 3


def test_branch_evidence():
    result = calculate()
    assert result["verdict"] == "OBSTRUCTED"
    assert result["link4"] == {
        "released": False, "physical_scales": None, "fabricated_proxy_spectrum_used": False,
    }
    assert grade(result["gates"] | {
        "no_extra_visible_u1": "pass", "coupled_stabilization": "pass",
    }) == "HOLD"
    assert not link4_released(result["gates"])


def test_geometry_and_gauge():
    geo = calculate()["geometry"]
    assert geo["fixed_points_excluded"] == 48
    assert geo["inherited_smoothness_charts"] == {"1000003": 16, "32003": 16}
    assert geo["brane_curve_orbit_multiplicities"] == [0, 4, 1, 3]
    assert [v + 4 * n for v, n in zip(geo["c2_visible_cover_pairings"],
                                     geo["brane_curve_orbit_multiplicities"], strict=True)] == [24] * 4
    assert all(dot(THETA, col) == 0 for col in zip(*DEGREES))
    assert sum(THETA) == 0
    assert geo["slope_rank"] == 3


def test_spectrum_and_higgs_characters():
    spectrum = calculate()["spectrum"]
    assert spectrum["h_V_cover"] == [0, 12, 0, 0]
    assert spectrum["h_V_quotient"] == [0, 3, 0, 0]
    for sector in ["wedge_cohomologies", "dual_wedge_cohomologies"]:
        assert [x[1] for x in spectrum[sector]["24"].values()] == [0, 1, 1, 1]
    assert spectrum["singlets"] == {"21": 3, "23": 5, "25": 3, "41": 3, "43": 1}


def test_koszul_euler_and_free_lefschetz():
    poly = {tuple(map(tuple, e["mono"])): e["c"] for e in load("polynomial.json")["terms"]}
    for i in range(5):
        charges = [DEGREES[i]]
        charges += [add(DEGREES[i], DEGREES[j]) for j in range(i + 1, 5)]
        for k in charges:
            table = line_cohomology(k, poly)
            e3 = sum(a * b * c for a, b, c in combinations(k, 3))
            cover_euler = 2 * (sum(k) + e3)
            for row in table.values():
                assert 4 * (row[0] - row[1] + row[2] - row[3]) == cover_euler


def test_operator_and_stabilization_bounds():
    result = calculate()
    operators = result["operator_audit"]
    assert operators["unbroken_u1_anomalies"] == dict.fromkeys(
        ["gravitational", "cubic", "SU5_mixed_twice_dynkin_index"], 0
    )
    assert operators["matter_parity_action"] == [0, 1, 0, 1, 0]
    assert operators["nonperturbative_proton_rate"] is None
    assert operators["perturbative_trilinear_charge_assignments_forbidden"] == 8
    assert operators["perturbative_quartic_charge_assignments_forbidden"] == 16
    assert result["moduli"]["visible_atiyah_rank"] == 0
    assert result["moduli"]["single_condensate_ST_axion_block"] == [[0, 0], [0, 0]]
    assert result["moduli"]["vacuum_hessian"] is None
    assert result["hypercharge_level"] == "5/3"


def test_json_intake():
    for malformed in ('{"x": NaN}', '{"x": Infinity}', '{"x": 2, "x": 3}'):
        try:
            json.loads(malformed, parse_constant=reject_constant, object_pairs_hook=unique_object)
        except ValueError:
            continue
        raise AssertionError("Invalid JSON accepted")
