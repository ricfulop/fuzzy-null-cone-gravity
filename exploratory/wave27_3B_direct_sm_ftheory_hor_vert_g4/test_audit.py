"""Regression coverage for the lattice, low-rank Kähler screen and deliverables."""
from fractions import Fraction
import json

import pytest

from figure import render
from reproduce import HERE, results
from verify_lean import verify


@pytest.fixture(scope="module")
def audit():
    return results()


@pytest.mark.parametrize("top", [31, 32])
def test_shifted_lattice_and_glue(audit, top):
    a = next(row for row in audit["gluing"] if row["top"] == top)
    assert (a["rank"], a["discriminant"], a["x_order"], a["2x_order"]) == (
        14, 8190720, 9480, 4740,
    )
    assert a["d3_vertical"] == "13429/395"
    assert a["wu_defect_vertical"] == "-74258/395"
    assert a["half_integral_total_complement_excluded"]
    assert not a["x_integral_on_every_wu_compatible_saturation"]
    pieces = a["primary_discriminant"]
    assert [pieces[str(p)]["x_class_order"] for p in (2, 3, 5, 79)] == [8, 3, 5, 79]
    assert [pieces[str(p)]["isotropic_elements_with_nonintegral_x_pairing"]
            for p in (2, 3, 5, 79)] == [8, 12, 0, 0]
    defects = sum(Fraction(j["x_characteristic_defect_mod_2"]) for j in pieces.values())
    assert defects % 2 == Fraction(2, 395)
    ns = [Fraction(a["d3_vertical"]) - Fraction(q)
          for q in a["allowed_charge_addends_if_self_dual"]]
    assert ns == list(range(34))


def test_stabilization_and_geometry(audit):
    rows = audit["stabilization"]
    assert [r["real_hessian_dimension_kahler"] for r in rows] == [4, 6]
    assert [r["ungauged_flat_axion_lower_bound"] for r in rows] == [1, 1]
    assert [r["smooth_generic_cover_euler"] for r in rows] == [-260, -224]
    assert [r["sen_limit_combination_generic_cover"] for r in rows] == [-36, -32]
    assert all(r["actual_top_xi"] is None for r in rows)
    assert {r["joining_line_degree"] for r in audit["two_point_nef_checks"]} == {-7, -5, -4, -3}


def test_scoring_withheld_without_proxy(audit):
    assert audit["verdict"] == "SCOPED_OBSTRUCTION"
    assert audit["link_1"] == audit["link_4"] == "WITHHELD"
    assert audit["fabricated_proxy_spectrum_used"] is False
    assert audit["dark_radiation"]["candidate_delta_neff"] is None


def test_strict_json_replay(audit):
    canonical = json.dumps(audit, indent=2, sort_keys=True, allow_nan=False) + "\n"
    assert canonical == (HERE / "results.json").read_text()


def test_deterministic_arial_figures(audit):
    for fmt, content in render(audit).items():
        assert content == (HERE / f"summary.{fmt}").read_bytes()


def test_lean_certificate_and_mutations():
    theorems, killed, axioms = verify()
    assert theorems == 10 and killed == 9
    assert "Classical.choice" not in axioms
