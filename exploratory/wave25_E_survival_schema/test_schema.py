"""Mutation tests for the conservative Wave 25 filter contract."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from validate import CORRIDOR_IDS, _comparison_outcome, strict_json_loads, validate_document, validate_file


HERE = Path(__file__).resolve().parent


def synthetic_candidate() -> dict:
    corridors = []
    for corridor_id in sorted(CORRIDOR_IDS):
        evidence_id = f"synthetic-source:{corridor_id}"
        bound_label = f"synthetic:{corridor_id}"
        out_of_scope = corridor_id == "short_range_gravity"
        corridors.append(
            {
                "corridor_id": corridor_id,
                "owner": "synthetic-test-only",
                "version": "synthetic-1",
                "required": True,
                "applicability": "out_of_scope" if out_of_scope else "in_scope",
                "status": "not_applicable" if out_of_scope else "compatible",
                "scope": "Synthetic numeric fixture; no physics claim.",
                **({"scope_reason": "Synthetic fixture omits the short-range template."} if out_of_scope else {}),
                "checks": [
                    {
                        "check_id": "synthetic-bound",
                        "purpose": "current_exclusion",
                        "status": "not_applicable" if out_of_scope else "compatible",
                        "description": "Synthetic condition lhs <= rhs.",
                        "assumptions": ["test fixture only"],
                        **({"comparison": {
                            "lhs": 1.0,
                            "operator": "<=",
                            "rhs": 2.0,
                            "unit": "arbitrary-test-units",
                            "interpretation": "Synthetic acceptance bound only.",
                            "quantity": "synthetic_measure",
                            "threshold_label": bound_label,
                            "candidate_label": bound_label,
                        }} if not out_of_scope else {}),
                        "evidence_ids": [evidence_id],
                    }
                ],
                "evidence": [
                    {
                        "kind": "internal_derivation",
                        "identifier": evidence_id,
                        "locator": "unit-test fixture",
                        "claim": "Synthetic source marker; not observational evidence.",
                    }
                ],
            }
        )
    return {
        "schema_version": 3,
        "candidate": {
            "candidate_id": "SYNTHETIC-ONLY",
            "model_class": "test-fixture",
            "class_scope": "Synthetic fixture used only to exercise the schema.",
            "parameters": {
                "x": 1,
                "short_range_alpha": 1.0,
                "short_range_lambda_um": 40.0,
                "axiverse_scope_verified": True,
                "m_a_eV": 1.0e-20,
                "f_pert_GeV": 1.0e16,
            },
            "parameter_set_sha256": "a" * 64,
        },
        "protocol": {
            "assessment_date": "2026-12-04",
            "assessor": "test",
            "errata_snapshot": "1-68",
            "source_commit": "f1d4b6d",
        },
        "corridors": corridors,
        "aggregate": {
            "status": "survives_day0",
            "rule_version": "3.1.0",
            "required_corridors": sorted(CORRIDOR_IDS),
        },
        "limitations": ["Synthetic fixture only; no physics claim."],
    }


def test_staged_template_is_unresolved_not_a_pass() -> None:
    validate_file(HERE / "template.json")


def test_synthetic_complete_candidate_reaches_day0_pass() -> None:
    validate_document(synthetic_candidate())


def test_schema_version_is_integer_v3() -> None:
    document = synthetic_candidate()
    document["schema_version"] = "3"
    with pytest.raises(ValueError, match="schema validation failed"):
        validate_document(document)


def test_future_test_priority_does_not_exclude_or_change_day0_result() -> None:
    document = synthetic_candidate()
    row = document["corridors"][0]
    row["checks"].append(
        {
            "check_id": "synthetic-future-sensitivity",
            "purpose": "future_sensitivity",
            "status": "projected_test_priority",
            "description": "Synthetic model falls within a future experiment reference reach.",
            "assumptions": ["test fixture only"],
            "comparison": {
                "lhs": 1.0,
                "operator": "<=",
                "rhs": 2.0,
                "unit": "arbitrary-test-units",
                "interpretation": "Synthetic future test-priority condition only.",
                "quantity": "synthetic_measure",
                "threshold_label": "synthetic-future-bound",
                "candidate_label": "synthetic-future-bound",
            },
            "evidence_ids": [row["evidence"][0]["identifier"]],
        }
    )
    validate_document(document)


@pytest.mark.parametrize(
    "lambda_um, alpha, label, threshold, expected",
    [
        (40.0, 1.0, "abs_alpha", 0.877, "incompatible"),
        (40.0, 1.0, "signed_positive", 1.06, "compatible"),
        (45.0, 0.6, "abs_alpha", 0.585, "incompatible"),
        (45.0, 0.6, "signed_positive", 0.699, "compatible"),
    ],
)
def test_short_range_likelihood_label_changes_bound_outcome(
    lambda_um: float, alpha: float, label: str, threshold: float, expected: str
) -> None:
    comparison = {
        "lhs": alpha,
        "operator": "<=",
        "rhs": threshold,
        "unit": "dimensionless",
        "interpretation": "Candidate alpha must not exceed the matching labelled bound.",
        "quantity": "alpha",
        "threshold_label": label,
        "candidate_label": label,
    }
    outcome = _comparison_outcome(comparison)
    assert outcome == ("violated" if expected == "incompatible" else "satisfied")


def _install_yukawa_box(document: dict, status: str) -> dict:
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    row["applicability"] = "in_scope"
    row.pop("scope_reason", None)
    row["status"] = "incompatible" if status == "incompatible" else "unresolved"
    check = row["checks"][0]
    check.pop("comparison", None)
    check["status"] = status
    match_evidence_id = "synthetic-short-range-match"
    template_evidence_id = "synthetic-short-range-template"
    row["evidence"].append(
        {
            "kind": "internal_derivation",
            "identifier": match_evidence_id,
            "locator": "unit-test fixture",
            "claim": "Synthetic apparatus and response match record for this candidate only.",
        }
    )
    row["evidence"].append(
        {
            "kind": "internal_derivation",
            "identifier": template_evidence_id,
            "locator": "unit-test fixture",
            "claim": "Synthetic single-attractive-Yukawa model declaration for this candidate only.",
        }
    )
    document["candidate"]["short_range_template"] = {
        "template_id": "single_attractive_yukawa",
        "term_count": 1,
        "evidence_id": template_evidence_id,
    }
    check["evidence_ids"] = [row["evidence"][0]["identifier"], match_evidence_id, template_evidence_id]
    if status == "unresolved":
        check["unresolved_reason"] = "interval_straddle"
    else:
        check.pop("unresolved_reason", None)
    check["box_exclusion"] = {
        "reference_id": "lee_2020_single_yukawa_v3",
        "reference_sha256": "9e5620a9d70c9f97fa1594f16aaa251b32ea079bb8091a175383f14ac6dd3b06",
        "experiment": "lee_2020",
        "construction": "gaussian_window_2sigma",
        "likelihood_convention": "abs_alpha",
        "candidate_sign_convention": "positive_is_attractive",
        "apparatus_match": "matched",
        "candidate_model_id": document["candidate"]["candidate_id"],
        "candidate_template_id": "single_attractive_yukawa",
        "match_evidence_id": match_evidence_id,
    }
    if status == "incompatible":
        document["aggregate"]["status"] = "excluded"
        document["aggregate"]["exclusion_reasons"] = [f"{row['corridor_id']}/{check['check_id']}"]
    else:
        document["aggregate"]["status"] = "unresolved"
        document["aggregate"].pop("exclusion_reasons", None)
    return row


@pytest.mark.parametrize(
    "alpha, lambda_um, expected",
    [
        (1.0, {"lower": 38.601, "upper": 100.0}, "incompatible"),
        (1.0, {"lower": 100.0, "upper": 100.0}, "incompatible"),
        (5.0, {"lower": 20.0, "upper": 20.0}, "open_not_excluded_by_bounded_window"),
        (5.0, {"lower": 20.0, "upper": 38.6}, "open_not_excluded_by_bounded_window"),
        (1.0, {"lower": 38.6, "upper": 38.6}, "open_not_excluded_by_bounded_window"),
        (5.0, {"lower": 38.6, "upper": 50.0}, "unresolved"),
        (1.0, {"lower": 100.0, "upper": 120.0}, "unresolved"),
        (1.0, {"lower": 100.001, "upper": 120.0}, "open_not_excluded_by_bounded_window"),
        (0.01, {"lower": 50.0, "upper": 50.0}, "open_not_excluded_by_bounded_window"),
        ({"lower": 0.99, "upper": 1.0}, {"lower": 50.0, "upper": 50.0}, "unresolved"),
        ({"lower": 1.0, "upper": 2.0}, {"lower": 50.0, "upper": 50.0}, "incompatible"),
        ({"lower": 0.99, "upper": 2.0}, {"lower": 38.6, "upper": 120.0}, "unresolved"),
    ],
)
def test_short_range_exclusion_requires_the_whole_yukawa_box(alpha: object, lambda_um: object, expected: str) -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = alpha
    document["candidate"]["parameters"]["short_range_lambda_um"] = lambda_um
    row = _install_yukawa_box(document, expected)
    row["checks"][0]["status"] = expected
    validate_document(document)


def test_short_range_reference_metadata_cannot_be_spoofed() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = 1.0
    document["candidate"]["parameters"]["short_range_lambda_um"] = {"lower": 40.0, "upper": 50.0}
    row = _install_yukawa_box(document, "incompatible")
    row["checks"][0]["box_exclusion"]["construction"] = "profile_dchi2_6p17"
    with pytest.raises(ValueError, match="box outcome must be unresolved"):
        validate_document(document)


def test_short_range_box_without_complete_prediction_stays_unresolved() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_lambda_um"] = None
    row = _install_yukawa_box(document, "unresolved")
    row["checks"][0]["unresolved_reason"] = "missing_prediction"
    validate_document(document)


def test_short_range_unmatched_apparatus_cannot_exclude_a_candidate() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = 5.0
    document["candidate"]["parameters"]["short_range_lambda_um"] = 50.0
    row = _install_yukawa_box(document, "incompatible")
    row["checks"][0]["box_exclusion"]["apparatus_match"] = "unmatched"
    row["checks"][0]["box_exclusion"].pop("match_evidence_id")
    with pytest.raises(ValueError, match="box outcome must be unresolved"):
        validate_document(document)


@pytest.mark.parametrize("template_mutation", ["missing", "multimode", "term_list"])
def test_short_range_exclusion_requires_candidate_single_term_template(template_mutation: str) -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = 1.0
    document["candidate"]["parameters"]["short_range_lambda_um"] = 40.0
    row = _install_yukawa_box(document, "incompatible")
    if template_mutation == "missing":
        document["candidate"].pop("short_range_template")
    elif template_mutation == "multimode":
        document["candidate"]["short_range_template"].update(
            {"template_id": "multiple_yukawa_terms", "term_count": 2}
        )
        row["checks"][0]["box_exclusion"]["candidate_template_id"] = "multiple_yukawa_terms"
    else:
        document["candidate"]["parameters"]["short_range_yukawa_terms"] = ["mode-1", "mode-2"]
    with pytest.raises(ValueError, match="box outcome must be unresolved"):
        validate_document(document)


@pytest.mark.parametrize("lambda_um", [-50.0, 0.0, {"lower": -1.0, "upper": 50.0}])
def test_short_range_nonpositive_wavelength_stays_unresolved(lambda_um: object) -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = 2.0
    document["candidate"]["parameters"]["short_range_lambda_um"] = lambda_um
    row = _install_yukawa_box(document, "unresolved")
    row["checks"][0]["unresolved_reason"] = "invalid_candidate_input"
    validate_document(document)


@pytest.mark.parametrize("status", ["compatible", "incompatible"])
@pytest.mark.parametrize("input_mutation", ["missing_scope", "nonbool_scope", "missing_pair"])
def test_axiverse_decisive_status_requires_verified_stabilized_inputs(status: str, input_mutation: str) -> None:
    document = synthetic_candidate()
    parameters = document["candidate"]["parameters"]
    if input_mutation == "missing_scope":
        parameters.pop("axiverse_scope_verified")
    elif input_mutation == "nonbool_scope":
        parameters["axiverse_scope_verified"] = 1
    else:
        parameters.pop("m_a_eV")
        parameters.pop("f_pert_GeV")
    row = next(c for c in document["corridors"] if c["corridor_id"] == "axiverse_fa_and_superradiance")
    check = row["checks"][0]
    if status == "incompatible":
        row["status"] = "incompatible"
        check["status"] = "incompatible"
        check["comparison"]["lhs"] = 3.0
        document["aggregate"]["status"] = "excluded"
        document["aggregate"]["exclusion_reasons"] = [f"{row['corridor_id']}/{check['check_id']}"]
    with pytest.raises(ValueError, match="decisive status requires axiverse_scope_verified"):
        validate_document(document)


def test_raw_json_short_range_contacts_preserve_decimal_precision() -> None:
    alpha_document = synthetic_candidate()
    alpha_document["candidate"]["parameters"]["short_range_alpha"] = 0.5
    alpha_document["candidate"]["parameters"]["short_range_lambda_um"] = 50.0
    _install_yukawa_box(alpha_document, "open_not_excluded_by_bounded_window")
    alpha_payload = json.dumps(alpha_document, separators=(",", ":"))
    alpha_payload = alpha_payload.replace('"short_range_alpha":0.5', '"short_range_alpha":0.99999999999999999')
    validate_document(strict_json_loads(alpha_payload))

    lambda_document = synthetic_candidate()
    lambda_document["candidate"]["parameters"]["short_range_alpha"] = 1.0
    lambda_document["candidate"]["parameters"]["short_range_lambda_um"] = 100.1
    _install_yukawa_box(lambda_document, "open_not_excluded_by_bounded_window")
    lambda_payload = json.dumps(lambda_document, separators=(",", ":"))
    lambda_payload = lambda_payload.replace('"short_range_lambda_um":100.1', '"short_range_lambda_um":100.000000000000001')
    validate_document(strict_json_loads(lambda_payload))


def test_owner_raw_json_boundary_fixtures_match_box_statuses() -> None:
    fixture_path = HERE / "short_range_raw_json_fixtures.json"
    fixtures = strict_json_loads(fixture_path.read_text(encoding="utf-8"))
    status_map = {
        "contained": "incompatible",
        "partial_overlap": "unresolved",
        "disjoint": "open_not_excluded_by_bounded_window",
    }
    assert len(fixtures["cases"]) == 7
    for case in fixtures["cases"]:
        candidate_box = strict_json_loads(case["raw_case"])
        assert candidate_box["model"] == "single_yukawa"
        alpha_low, alpha_high = candidate_box["alpha"]
        lambda_low, lambda_high = candidate_box["range_um"]
        document = synthetic_candidate()
        document["candidate"]["parameters"]["short_range_alpha"] = {
            "lower": alpha_low,
            "upper": alpha_high,
        }
        document["candidate"]["parameters"]["short_range_lambda_um"] = {
            "lower": lambda_low,
            "upper": lambda_high,
        }
        expected_status = status_map[case["box_relation"]]
        row = _install_yukawa_box(document, expected_status)
        row["checks"][0]["status"] = expected_status
        if expected_status == "unresolved":
            row["checks"][0]["unresolved_reason"] = "interval_straddle"
        validate_document(document)


def test_calcite_twelve_box_fixtures_match_registered_rule() -> None:
    fixture_path = HERE / "short_range_box_fixtures.json"
    fixtures = strict_json_loads(fixture_path.read_text(encoding="utf-8"))
    status_map = {
        "contained": "incompatible",
        "partial_overlap": "unresolved",
        "disjoint": "open_not_excluded_by_bounded_window",
    }
    assert len(fixtures["cases"]) == 12
    for case in fixtures["cases"]:
        alpha_low, alpha_high = case["alpha"]
        lambda_low, lambda_high = case["range_um"]
        document = synthetic_candidate()
        document["candidate"]["parameters"]["short_range_alpha"] = {
            "lower": alpha_low,
            "upper": alpha_high,
        }
        document["candidate"]["parameters"]["short_range_lambda_um"] = {
            "lower": lambda_low,
            "upper": lambda_high,
        }
        expected_status = status_map[case["expected"]]
        row = _install_yukawa_box(document, expected_status)
        row["checks"][0]["status"] = expected_status
        if expected_status == "unresolved":
            row["checks"][0]["unresolved_reason"] = "interval_straddle"
        validate_document(document)


def test_short_range_label_mismatch_is_rejected() -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    row["applicability"] = "in_scope"
    row["status"] = "unresolved"
    check = row["checks"][0]
    check["status"] = "unresolved"
    check["unresolved_reason"] = "template_scope"
    check["comparison"] = {
        "lhs": 1.0,
        "operator": "<=",
        "rhs": 0.877,
        "unit": "dimensionless",
        "interpretation": "Synthetic label-mismatch fixture.",
        "quantity": "alpha",
        "threshold_label": "abs_alpha",
        "candidate_label": "signed_positive",
    }
    with pytest.raises(ValueError, match="labels must match"):
        validate_document(document)


def test_unlabeled_bound_is_rejected() -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    check = row["checks"][0]
    check["comparison"] = {
        "lhs": 1.0,
        "operator": "<=",
        "rhs": 0.877,
        "unit": "dimensionless",
        "interpretation": "Synthetic unlabeled-bound fixture.",
        "quantity": "alpha",
        "candidate_label": "abs_alpha",
    }
    with pytest.raises(ValueError, match="schema validation failed"):
        validate_document(document)


def test_short_range_negative_alpha_stays_unresolved_without_exception() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = -1.0
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    row["applicability"] = "unknown"
    row["status"] = "unresolved"
    row["checks"][0]["status"] = "unresolved"
    row["checks"][0]["unresolved_reason"] = "template_scope"
    row["checks"][0].pop("comparison", None)
    document["aggregate"]["status"] = "unresolved"
    validate_document(document)

    row["applicability"] = "in_scope"
    row["status"] = "compatible"
    check = row["checks"][0]
    check["status"] = "compatible"
    check["comparison"] = {
        "lhs": 1.0,
        "operator": "<=",
        "rhs": 2.0,
        "unit": "dimensionless",
        "interpretation": "Synthetic bound mutation.",
        "quantity": "alpha",
        "threshold_label": "abs_alpha",
        "candidate_label": "abs_alpha",
    }
    with pytest.raises(ValueError, match="non-positive or sign-uncertain"):
        validate_document(document)


@pytest.mark.parametrize(
    "interval, expected",
    [
        ({"lower": 6.0e33, "upper": 7.0e33}, "compatible"),
        ({"lower": 5.0e33, "upper": 5.8e33}, "incompatible"),
        ({"lower": 5.0e33, "upper": 5.9e33}, "unresolved"),
        ({"lower": 5.9e33, "upper": 5.9e33}, "unresolved"),
        ({"lower": 5.0e33, "upper": 6.0e33}, "unresolved"),
    ],
)
def test_proton_lifetime_interval_uses_both_endpoints(interval: dict, expected: str) -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "proton_decay")
    row["status"] = expected
    check = row["checks"][0]
    check["check_id"] = "current_sk_p_to_nubar_k_partial_lifetime"
    check["status"] = expected
    if expected == "unresolved":
        check["unresolved_reason"] = "boundary_equality" if interval["upper"] == 5.9e33 else "interval_straddle"
    check["comparison"] = {
        "lhs": interval,
        "operator": ">",
        "rhs": 5.9e33,
        "unit": "years",
        "interpretation": "The full candidate partial-lifetime interval must exceed the current lower limit.",
        "quantity": "partial_lifetime_tau_over_B",
        "threshold_label": "superk_90cl_p_to_nu_bar_K_plus",
        "candidate_label": "superk_90cl_p_to_nu_bar_K_plus",
    }
    if expected == "incompatible":
        document["aggregate"]["status"] = "excluded"
        document["aggregate"]["exclusion_reasons"] = [f"{row['corridor_id']}/{check['check_id']}"]
    elif expected == "unresolved":
        document["aggregate"]["status"] = "unresolved"
    validate_document(document)


def test_reversed_candidate_interval_is_rejected() -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "proton_decay")
    row["status"] = "unresolved"
    check = row["checks"][0]
    check["status"] = "unresolved"
    check["unresolved_reason"] = "missing_prediction"
    check["comparison"] = {
        "lhs": {"lower": 7.0e33, "upper": 5.0e33},
        "operator": ">",
        "rhs": 5.9e33,
        "unit": "years",
        "interpretation": "Malformed interval mutation.",
        "quantity": "partial_lifetime_tau_over_B",
        "threshold_label": "superk_90cl_p_to_nu_bar_K_plus",
        "candidate_label": "superk_90cl_p_to_nu_bar_K_plus",
    }
    document["aggregate"]["status"] = "unresolved"
    with pytest.raises(ValueError, match="lower bound exceeds upper bound"):
        validate_document(document)


def test_known_threshold_without_candidate_prediction_stays_unresolved() -> None:
    document = json.loads((HERE / "template.json").read_text(encoding="utf-8"))
    row = document["corridors"][0]
    row["applicability"] = "in_scope"
    row["scope"] = "The two proton channels apply, but the candidate prediction is absent."
    row["evidence"].append(
        {
            "kind": "peer_artifact",
            "identifier": "synthetic-current-limit-source",
            "locator": "unit-test fixture",
            "claim": "Synthetic threshold source; no proton lifetime prediction is supplied.",
        }
    )
    check = row["checks"][0]
    check["evidence_ids"] = ["synthetic-current-limit-source"]
    check["comparison"] = {
        "lhs": None,
        "operator": ">",
        "rhs": 2.4e34,
        "unit": "years",
        "interpretation": "Candidate partial lifetime must exceed the current lower limit.",
        "quantity": "partial_lifetime_tau_over_B",
        "threshold_label": "superk_90cl_p_to_e_plus_pi0",
    }
    validate_document(document)


def test_thermal_contact_with_strict_ceiling_stays_unresolved() -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "thermal_axiverse_delta_neff")
    row["status"] = "unresolved"
    check = row["checks"][0]
    check["status"] = "unresolved"
    check["unresolved_reason"] = "boundary_equality"
    check["comparison"] = {
        "lhs": 0.17,
        "operator": ">",
        "rhs": 0.17,
        "unit": "delta_N_eff",
        "interpretation": "Thermal contribution must strictly exceed the ceiling to exclude.",
        "quantity": "delta_N_eff",
        "threshold_label": "act_dr6_95_positive_excess_ceiling",
        "candidate_label": "act_dr6_95_positive_excess_ceiling",
    }
    document["aggregate"]["status"] = "unresolved"
    validate_document(document)


def test_rule_coverage_gap_does_not_become_day0_compatibility() -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    document["candidate"]["parameters"]["short_range_alpha"] = 0.5
    document["candidate"]["parameters"]["short_range_lambda_um"] = 120.0
    row = _install_yukawa_box(document, "open_not_excluded_by_bounded_window")
    check = row["checks"][0]
    check["status"] = "open_not_excluded_by_bounded_window"
    validate_document(document)

    row["status"] = "compatible"
    document["aggregate"]["status"] = "survives_day0"
    with pytest.raises(ValueError, match="compatible corridor needs"):
        validate_document(document)


def test_mutation_missing_required_evidence_is_rejected() -> None:
    document = synthetic_candidate()
    document["corridors"][0]["checks"][0].pop("evidence_ids")
    with pytest.raises(ValueError, match="schema validation failed"):
        validate_document(document)


def test_mutation_cannot_mark_a_corridor_optional() -> None:
    document = synthetic_candidate()
    document["corridors"][0]["required"] = False
    with pytest.raises(ValueError, match="schema validation failed"):
        validate_document(document)


def test_mutation_duplicate_corridor_is_rejected() -> None:
    document = synthetic_candidate()
    document["corridors"][1]["corridor_id"] = document["corridors"][0]["corridor_id"]
    with pytest.raises(ValueError, match="exactly once"):
        validate_document(document)


def test_mutation_unresolved_rows_cannot_claim_survival() -> None:
    document = json.loads((HERE / "template.json").read_text(encoding="utf-8"))
    document["aggregate"]["status"] = "survives_day0"
    with pytest.raises(ValueError, match="must be unresolved"):
        validate_document(document)


def test_mutation_unresolved_check_cannot_hide_failed_comparison() -> None:
    document = synthetic_candidate()
    check = document["corridors"][0]["checks"][0]
    check["status"] = "unresolved"
    check["unresolved_reason"] = "boundary_equality"
    check["comparison"]["lhs"] = 3.0
    with pytest.raises(ValueError, match="semantic validation failed"):
        validate_document(document)


def test_supported_failed_corridor_produces_excluded_result() -> None:
    document = synthetic_candidate()
    row = document["corridors"][0]
    row["status"] = "incompatible"
    check = row["checks"][0]
    check["status"] = "incompatible"
    check["comparison"]["lhs"] = 3.0
    document["aggregate"]["status"] = "excluded"
    document["aggregate"]["exclusion_reasons"] = [f"{row['corridor_id']}/{check['check_id']}"]
    validate_document(document)


def test_mutation_unresolved_evidence_reference_is_rejected() -> None:
    document = synthetic_candidate()
    document["corridors"][0]["checks"][0]["evidence_ids"] = ["missing-source"]
    with pytest.raises(ValueError, match="must resolve"):
        validate_document(document)


def test_mutation_unsupported_corridor_identifier_is_rejected() -> None:
    document = synthetic_candidate()
    document["corridors"][0]["corridor_id"] = "unregistered_corridor"
    with pytest.raises(ValueError, match="schema validation failed"):
        validate_document(document)


@pytest.mark.parametrize(
    "payload, message",
    [
        ('{"x": 1, "x": 2}', "duplicate JSON object key"),
        ('{"x": NaN}', "non-RFC-8259 numeric token"),
    ],
)
def test_rfc8259_parser_rejects_python_json_extensions(payload: str, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        strict_json_loads(payload)
