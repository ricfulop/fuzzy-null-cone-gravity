import pytest

from verdict import grade

GEM = {
    "order3_replayed": True,
    "order4_coefficients_validated": True,
    "all_six_dimensions_audited": True,
}
GRAVITY = {
    "on_shell_stable_background": True,
    "full_reduced_operator_verified": True,
    "positive_newton_coefficient": True,
    "sourced_scalar_vector_ghost_absent": True,
    "tt_pole_residues": [1.0, 1.0],
    "ward_relative_residual": 1e-10,
    "minimum_higher_spin_m_over_H": 10.0,
}
SELECT = {"same_background_dynamically_selected": True}


@pytest.mark.parametrize(("evidence", "expected"), [
    ({}, "HOLD"),
    (GEM, "GEM-ONLY"),
    (GRAVITY, "GRAVITY-ONLY"),
    (GEM | GRAVITY, "GEM-AND-GRAVITY"),
    (GEM | GRAVITY | SELECT, "LINK2-FULL-PASS"),
])
def test_reachability(evidence, expected):
    result = grade(evidence)
    assert result == {
        "verdict": expected, "link2_full_pass_granted": expected == "LINK2-FULL-PASS",
    }


@pytest.mark.parametrize(("key", "bad", "expected"), [
    ("order3_replayed", 1, "GRAVITY-ONLY"),
    ("order4_coefficients_validated", False, "GRAVITY-ONLY"),
    ("all_six_dimensions_audited", None, "GRAVITY-ONLY"),
    ("on_shell_stable_background", False, "GEM-ONLY"),
    ("full_reduced_operator_verified", False, "GEM-ONLY"),
    ("positive_newton_coefficient", -1, "GEM-ONLY"),
    ("sourced_scalar_vector_ghost_absent", False, "GEM-ONLY"),
    ("tt_pole_residues", [1, -1], "GEM-ONLY"),
    ("tt_pole_residues", [1, 1, 1], "GEM-ONLY"),
    ("ward_relative_residual", float("nan"), "GEM-ONLY"),
    ("ward_relative_residual", 1.01e-10, "GEM-ONLY"),
    ("minimum_higher_spin_m_over_H", 9.99, "GEM-ONLY"),
    ("minimum_higher_spin_m_over_H", float("inf"), "GEM-ONLY"),
    ("same_background_dynamically_selected", "true", "GEM-AND-GRAVITY"),
])
def test_live_grade_flip(key, bad, expected):
    complete = GEM | GRAVITY | SELECT
    assert grade(complete)["link2_full_pass_granted"]
    assert grade(complete | {key: bad}) == {
        "verdict": expected, "link2_full_pass_granted": False,
    }


def test_fail_closed_and_exact_branch():
    assert grade(GEM | {"order3_replayed": "true"})["verdict"] == "HOLD"
    assert grade(GRAVITY | {"ward_relative_residual": False})["verdict"] == "HOLD"
    evidence = GRAVITY | {"minimum_higher_spin_m_over_H": None}
    assert grade(evidence)["verdict"] == "HOLD"
    assert grade(evidence | {"exact_higher_spin_decoupling": True})["verdict"] == "GRAVITY-ONLY"
