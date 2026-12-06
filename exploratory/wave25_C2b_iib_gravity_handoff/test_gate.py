import copy
import json
from decimal import Decimal
from pathlib import Path

import pytest

import reproduce


GATE = reproduce.read_json(reproduce.GATE_PATH)
BASE = GATE["controls"]["matched_single_attractive_inside_window"]["candidate"]


def test_frozen_controls_are_reachable_and_correct():
    handoff = reproduce.build_handoff()
    assert all(row["matches_expected"] for row in handoff["controls"].values())
    assert set(row["actual"]["verdict"] for row in handoff["controls"].values()) == {
        "PUBLISHED_SINGLE_YUKAWA_EXCLUSION",
        "NO_EXCLUSION_FROM_THIS_RULE",
        "TEMPLATE_CHECK_REQUIRED",
    }
    assert handoff["new_prospective_tests"] == 0
    assert handoff["vacuum_level_gate5_credit"] is False


def test_matched_single_attractive_spin_two_inside_entire_window_is_excluded():
    assert reproduce.classify(copy.deepcopy(BASE))["verdict"] == "PUBLISHED_SINGLE_YUKAWA_EXCLUSION"


def test_likelihood_convention_is_explicit_and_pinned_to_abs_alpha():
    handoff = reproduce.build_handoff()
    assert handoff["likelihood_convention"] == "abs_alpha"
    assert handoff["single_yukawa_limit"]["comparison_quantity"] == "abs_alpha"
    assert handoff["single_yukawa_limit"]["construction"] == "gaussian_window_2sigma"
    assert handoff["single_yukawa_limit"]["signed_alpha_min_inclusive"] == "1"


def test_published_confidence_label_is_separate_from_gaussian_coverage():
    limit = reproduce.build_handoff()["single_yukawa_limit"]
    assert limit["published_confidence_percent"] == 95
    assert limit["gaussian_2sigma_coverage_percent"] == 95.45


def test_handoff_pins_apparatus_channels_and_fit_domain():
    handoff = reproduce.build_handoff()
    assert handoff["apparatus_coverage"]["torque_channels"] == ["18ω", "54ω", "120ω"]
    assert handoff["apparatus_coverage"]["fitted_separations_um"] == ["52", "3000"]
    assert handoff["apparatus_coverage"]["fitted_yukawa_range_um"] == ["5", "9000"]


def test_signed_positive_convention_cannot_use_absolute_alpha_crossing():
    case = copy.deepcopy(BASE)
    case["matched_response"]["likelihood_convention"] = "signed_positive"
    assert reproduce.classify(case)["verdict"] == "TEMPLATE_CHECK_REQUIRED"


@pytest.mark.parametrize("construction", [None, "profile_dchi2_6p17", "other_abs_alpha"])
def test_response_must_pin_the_exact_likelihood_construction(construction):
    case = copy.deepcopy(BASE)
    if construction is None:
        case["matched_response"].pop("construction")
    else:
        case["matched_response"]["construction"] = construction
    assert reproduce.classify(case)["verdict"] == "TEMPLATE_CHECK_REQUIRED"


def test_candidate_id_must_be_present_and_nonempty():
    for value in (None, "", "  "):
        case = copy.deepcopy(BASE)
        case["candidate_id"] = value
        assert reproduce.classify(case)["verdict"] == "INVALID"


def test_boolean_schema_version_is_not_integer_two():
    case = copy.deepcopy(BASE)
    case["schema_version"] = True
    assert reproduce.classify(case)["verdict"] == "INVALID"
    case["schema_version"] = 1
    assert reproduce.classify(case)["verdict"] == "INVALID"


@pytest.mark.parametrize(
    "mutation",
    [
        lambda case: case.pop("frame_provenance"),
        lambda case: case.update({"frame_provenance": {"status": "verified"}}),
        lambda case: case["frame_provenance"].update({"mass_energy_frame": "Einstein"}),
        lambda case: case["modes"][0].pop("visible_matter_overlap"),
        lambda case: case["modes"][0]["visible_matter_overlap"].pop("profile_provenance"),
        lambda case: case.update({"other_light_forces_complete": False}),
        lambda case: case["omitted_mode_bound"].update({"status": "unresolved"}),
        lambda case: case["matched_response"].update({"status": "unresolved"}),
        lambda case: case["matched_response"].update({"kind": "full_tower"}),
        lambda case: case["matched_response"].update({"likelihood_convention": "signed_positive"}),
        lambda case: case["matched_response"].update({"construction": "profile_dchi2_6p17"}),
        lambda case: case["modes"].append(copy.deepcopy(case["modes"][0])),
        lambda case: case["omitted_mode_bound"]["coverage"].update({"fitted_yukawa_range_um": [38.6, 100]}),
        lambda case: case["omitted_mode_bound"]["coverage"].update({"torque_channels": []}),
        lambda case: case["omitted_mode_bound"]["coverage"].update({"fitted_separations_um": [52, 100]}),
        lambda case: case["omitted_mode_bound"]["coverage"].update({"torque_channels": ["unrelated"]}),
        lambda case: case["omitted_mode_bound"]["coverage"].update({"response_fit_id": "unrelated-fit"}),
        lambda case: case["matched_response"].update({"torque_channels": ["unrelated"]}),
        lambda case: case["matched_response"].update({"response_fit_id": "unrelated-fit"}),
    ],
)
def test_missing_or_unresolved_physics_routes_to_template(mutation):
    case = copy.deepcopy(BASE)
    mutation(case)
    assert reproduce.classify(case)["verdict"] == "TEMPLATE_CHECK_REQUIRED"


@pytest.mark.parametrize("alpha", [[-1.0, -1.0], [-100.0, -50.0], [-1.0, 0.9], [0.0, 0.5], [-0.5, 2.0]])
def test_repulsive_or_sign_uncertain_interval_requires_template(alpha):
    case = copy.deepcopy(BASE)
    case["modes"][0]["alpha_gn_signed"] = alpha
    assert reproduce.classify(case)["verdict"] == "TEMPLATE_CHECK_REQUIRED"


@pytest.mark.parametrize(
    "alpha,mass",
    [
        ([0.5, 0.9], [4.0, 4.8]),
        ([1.0, 1.2], [4.0, 5.2]),
        ([1.0, 1.2], [1.8, 2.0]),
    ],
)
def test_positive_strength_or_range_outside_entire_box_does_not_exclude(alpha, mass):
    case = copy.deepcopy(BASE)
    case["modes"][0]["alpha_gn_signed"] = alpha
    case["modes"][0]["mass_mev"] = mass
    assert reproduce.classify(case)["verdict"] == "NO_EXCLUSION_FROM_THIS_RULE"


def test_exact_decimal_boundary_inclusive_and_rounding_witness():
    at_boundary = copy.deepcopy(BASE)
    at_boundary["modes"][0]["mass_mev"] = ["1.973269804", "4.8"]
    exact_result = reproduce.classify(at_boundary)
    assert exact_result["verdict"] == "PUBLISHED_SINGLE_YUKAWA_EXCLUSION"
    assert exact_result["lambda_window_checks"]["upper_inclusive_pass"] is True
    assert Decimal(exact_result["lambda_um"][1]) == Decimal("100")

    just_outside = copy.deepcopy(BASE)
    just_outside["modes"][0]["mass_mev"] = ["1.9732698039999999999999999999", "4.8"]
    rounded_witness = reproduce.classify(just_outside)
    assert rounded_witness["verdict"] == "NO_EXCLUSION_FROM_THIS_RULE"
    assert rounded_witness["lambda_window_checks"]["upper_inclusive_pass"] is False
    assert Decimal(rounded_witness["lambda_um"][1]) > Decimal("100")


def test_raw_json_float_tokens_are_retained_as_decimal(tmp_path):
    path = tmp_path / "exact-input.json"
    path.write_text('{"mass_mev":1.9732698039999999999999999999}', encoding="utf-8")
    loaded = reproduce.read_json(path)
    assert type(loaded["mass_mev"]) is Decimal
    assert str(loaded["mass_mev"]) == "1.9732698039999999999999999999"


def test_geometry_only_and_kk_scale_only_are_not_exclusions():
    assert reproduce.classify({"schema_version": 2, "candidate_id": "g", "stabilized_background_id": "g"})["verdict"] == "TEMPLATE_CHECK_REQUIRED"


def test_any_other_light_force_requires_joint_response():
    case = copy.deepcopy(BASE)
    case["other_light_forces"] = [{"spin": 0, "mass_mev": [0.001, 0.002], "alpha_gn_signed": [0.01, 0.02]}]
    assert reproduce.classify(case)["verdict"] == "TEMPLATE_CHECK_REQUIRED"


def test_120_um_omitted_mode_is_inside_the_fitted_scan_but_outside_decision_window():
    decision_window = [38.6, 100]
    fitted_scan = [5, 9000]
    omitted_mode_lambda = 120
    assert decision_window[1] < omitted_mode_lambda < fitted_scan[1]
    case = copy.deepcopy(BASE)
    case["omitted_mode_bound"]["coverage"]["fitted_yukawa_range_um"] = decision_window
    assert reproduce.classify(case)["verdict"] == "TEMPLATE_CHECK_REQUIRED"


def test_reversed_and_nonfinite_intervals_are_invalid():
    case = copy.deepcopy(BASE)
    case["modes"][0]["mass_mev"] = [4.8, 4.0]
    with pytest.raises(ValueError):
        reproduce.classify(case)
    case = copy.deepcopy(BASE)
    case["modes"][0]["mass_mev"] = [4.0, float("nan")]
    with pytest.raises(ValueError):
        reproduce.classify(case)


def test_rfc8259_reader_rejects_duplicate_keys_and_nan(tmp_path):
    duplicate = tmp_path / "duplicate.json"
    duplicate.write_text('{"x":1,"x":2}', encoding="utf-8")
    with pytest.raises(ValueError, match="duplicate"):
        reproduce.read_json(duplicate)
    nonfinite = tmp_path / "nonfinite.json"
    nonfinite.write_text('{"x":NaN}', encoding="utf-8")
    with pytest.raises(ValueError, match="non-RFC-8259"):
        reproduce.read_json(nonfinite)


def test_handoff_matches_replay_and_rejects_every_leaf_tamper(tmp_path):
    canonical = reproduce.json_bytes(reproduce.build_handoff())
    handoff_path = tmp_path / "handoff.json"
    handoff_path.write_bytes(canonical)
    reproduce.verify_handoff(handoff_path)
    original = json.loads(canonical)

    def leaves(value, path=()):
        if isinstance(value, dict):
            for key, child in value.items():
                yield from leaves(child, path + (key,))
        elif isinstance(value, list):
            for index, child in enumerate(value):
                yield from leaves(child, path + (index,))
        else:
            yield path

    for path in leaves(original):
        mutant = copy.deepcopy(original)
        target = mutant
        for key in path[:-1]:
            target = target[key]
        leaf = target[path[-1]]
        target[path[-1]] = "tampered" if leaf != "tampered" else "tampered-again"
        handoff_path.write_bytes(reproduce.json_bytes(mutant))
        with pytest.raises(ValueError, match="canonical replay"):
            reproduce.verify_handoff(handoff_path)


def test_reproduce_entrypoint_replays_checked_in_handoff():
    assert Path(reproduce.HANDOFF_PATH).exists()
    reproduce.verify_handoff()
