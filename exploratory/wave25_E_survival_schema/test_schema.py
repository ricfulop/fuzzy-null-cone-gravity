"""Mutation tests for the conservative Wave 25 filter contract."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from validate import CORRIDOR_IDS, strict_json_loads, validate_document, validate_file


HERE = Path(__file__).resolve().parent


def synthetic_candidate() -> dict:
    corridors = []
    for corridor_id in sorted(CORRIDOR_IDS):
        evidence_id = f"synthetic-source:{corridor_id}"
        bound_label = "abs_alpha" if corridor_id == "short_range_gravity" else f"synthetic:{corridor_id}"
        corridors.append(
            {
                "corridor_id": corridor_id,
                "owner": "synthetic-test-only",
                "version": "synthetic-1",
                "required": True,
                "applicability": "in_scope",
                "status": "compatible",
                "scope": "Synthetic numeric fixture; no physics claim.",
                "checks": [
                    {
                        "check_id": "synthetic-bound",
                        "purpose": "current_exclusion",
                        "status": "compatible",
                        "description": "Synthetic condition lhs <= rhs.",
                        "assumptions": ["test fixture only"],
                        "comparison": {
                            "lhs": 1.0,
                            "operator": "<=",
                            "rhs": 2.0,
                            "unit": "arbitrary-test-units",
                            "interpretation": "Synthetic acceptance bound only.",
                            "quantity": "synthetic_measure",
                            "threshold_label": bound_label,
                            "candidate_label": bound_label,
                        },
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
        "schema_version": "1.0.0",
        "candidate": {
            "candidate_id": "SYNTHETIC-ONLY",
            "model_class": "test-fixture",
            "class_scope": "Synthetic fixture used only to exercise the schema.",
            "parameters": {"x": 1, "short_range_alpha": 1.0, "short_range_lambda_um": 40.0},
            "parameter_set_sha256": "a" * 64,
        },
        "protocol": {
            "assessment_date": "2026-12-04",
            "assessor": "test",
            "errata_snapshot": "1-67",
            "source_commit": "f1d4b6d",
        },
        "corridors": corridors,
        "aggregate": {
            "status": "survives_day0",
            "rule_version": "1.0.0",
            "required_corridors": sorted(CORRIDOR_IDS),
        },
        "limitations": ["Synthetic fixture only; no physics claim."],
    }


def test_staged_template_is_unresolved_not_a_pass() -> None:
    validate_file(HERE / "template.json")


def test_synthetic_complete_candidate_reaches_day0_pass() -> None:
    validate_document(synthetic_candidate())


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
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = alpha
    document["candidate"]["parameters"]["short_range_lambda_um"] = lambda_um
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    row["status"] = expected
    check = row["checks"][0]
    check["status"] = expected
    check["check_id"] = f"{label}_alpha_at_{lambda_um:g}_um"
    check["description"] = "Synthetic convention fixture; no new observational limit."
    check["comparison"] = {
        "lhs": alpha,
        "operator": "<=",
        "rhs": threshold,
        "unit": "dimensionless",
        "interpretation": "Candidate alpha must not exceed the matching labelled bound.",
        "quantity": "alpha",
        "threshold_label": label,
        "candidate_label": label,
    }
    if expected == "incompatible":
        document["aggregate"]["status"] = "excluded"
        document["aggregate"]["exclusion_reasons"] = [f"{row['corridor_id']}/{check['check_id']}"]
    validate_document(document)


def test_short_range_label_mismatch_is_rejected() -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    row["checks"][0]["comparison"]["candidate_label"] = "signed_positive"
    with pytest.raises(ValueError, match="labels must match"):
        validate_document(document)


def test_unlabeled_bound_is_rejected() -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    row["checks"][0]["comparison"].pop("threshold_label")
    with pytest.raises(ValueError, match="schema validation failed"):
        validate_document(document)


def test_short_range_negative_alpha_stays_unresolved_without_exception() -> None:
    document = synthetic_candidate()
    document["candidate"]["parameters"]["short_range_alpha"] = -1.0
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    row["applicability"] = "unknown"
    row["status"] = "unresolved"
    row["checks"][0]["status"] = "unresolved"
    row["checks"][0].pop("comparison")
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
        ({"lower": 5.0e33, "upper": 5.9e33}, "incompatible"),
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


def test_rule_coverage_gap_does_not_become_day0_compatibility() -> None:
    document = synthetic_candidate()
    row = next(c for c in document["corridors"] if c["corridor_id"] == "short_range_gravity")
    row["status"] = "unresolved"
    check = row["checks"][0]
    check["status"] = "open_not_excluded_by_bounded_window"
    check.pop("comparison")
    document["aggregate"]["status"] = "unresolved"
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
