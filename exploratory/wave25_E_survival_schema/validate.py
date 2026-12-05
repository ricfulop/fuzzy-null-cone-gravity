"""Syntax and fail-closed semantic checks for the Wave 25 Day-0 filter."""

from __future__ import annotations

import json
import math
from decimal import Decimal
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator, FormatChecker


HERE = Path(__file__).resolve().parent
SCHEMA_PATH = HERE / "schema.json"
CORRIDOR_IDS = {
    "proton_decay",
    "primordial_r_and_axion_isocurvature",
    "thermal_axiverse_delta_neff",
    "axiverse_fa_and_superradiance",
    "bao_and_neutrino_mass",
    "short_range_gravity",
}


def load_schema() -> dict[str, Any]:
    schema = strict_json_loads(SCHEMA_PATH.read_text(encoding="utf-8"))
    Draft202012Validator.check_schema(schema)
    return schema


def strict_json_loads(text: str) -> Any:
    """Parse RFC-8259 JSON while rejecting Python's NaN and duplicate-key extensions."""
    def reject_constant(value: str) -> None:
        raise ValueError(f"non-RFC-8259 numeric token: {value}")

    def reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        result: dict[str, Any] = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate JSON object key: {key}")
            result[key] = value
        return result

    return json.loads(
        text,
        parse_float=Decimal,
        parse_constant=reject_constant,
        object_pairs_hook=reject_duplicate_keys,
    )


def _contains_nonfinite(value: Any) -> bool:
    if isinstance(value, float):
        return not math.isfinite(value)
    if isinstance(value, Decimal):
        return not value.is_finite()
    if isinstance(value, dict):
        return any(_contains_nonfinite(item) for item in value.values())
    if isinstance(value, list):
        return any(_contains_nonfinite(item) for item in value)
    return False


def _comparison_outcome(comparison: dict[str, Any]) -> str:
    """Return satisfied, violated, or unresolved for a scalar or bounded interval."""
    lhs = comparison["lhs"]
    operator = comparison["operator"]
    rhs = comparison["rhs"]
    if operator in {"in", "not_in"} and rhs[0] > rhs[1]:
        raise ValueError("comparison range lower bound exceeds upper bound")
    if lhs is None:
        return "unresolved"

    def scalar_outcome(value: float) -> str:
        if operator == "<":
            holds = value < rhs
            if value == rhs:
                return "unresolved"
        elif operator == "<=":
            holds = value <= rhs
        elif operator == "=":
            holds = math.isclose(value, rhs, rel_tol=1e-12, abs_tol=0.0)
        elif operator == ">=":
            holds = value >= rhs
        elif operator == ">":
            holds = value > rhs
            if value == rhs:
                return "unresolved"
        elif operator == "in":
            holds = rhs[0] <= value <= rhs[1]
        elif operator == "not_in":
            holds = not rhs[0] <= value <= rhs[1]
        else:
            raise ValueError(f"unsupported comparison operator: {operator}")
        return "satisfied" if holds else "violated"

    if isinstance(lhs, (int, float, Decimal)) and not isinstance(lhs, bool):
        return scalar_outcome(lhs)

    lower, upper = lhs["lower"], lhs["upper"]
    if lower is None and upper is None:
        raise ValueError("candidate interval must have at least one finite endpoint")
    if lower is not None and upper is not None and lower > upper:
        raise ValueError("candidate interval lower bound exceeds upper bound")

    if operator == "<":
        if upper is not None and upper < rhs:
            return "satisfied"
        if lower is not None and lower > rhs:
            return "violated"
    elif operator == "<=":
        if upper is not None and upper <= rhs:
            return "satisfied"
        if lower is not None and lower > rhs:
            return "violated"
    elif operator == ">":
        if lower is not None and lower > rhs:
            return "satisfied"
        if upper is not None and upper < rhs:
            return "violated"
    elif operator == ">=":
        if lower is not None and lower >= rhs:
            return "satisfied"
        if upper is not None and upper < rhs:
            return "violated"
    elif operator == "=":
        if lower is not None and upper is not None and lower == upper and math.isclose(lower, rhs, rel_tol=1e-12, abs_tol=0.0):
            return "satisfied"
        if (upper is not None and upper < rhs) or (lower is not None and lower > rhs):
            return "violated"
    elif operator == "in":
        if lower is not None and upper is not None and lower >= rhs[0] and upper <= rhs[1]:
            return "satisfied"
        if (upper is not None and upper < rhs[0]) or (lower is not None and lower > rhs[1]):
            return "violated"
    elif operator == "not_in":
        if (upper is not None and upper < rhs[0]) or (lower is not None and lower > rhs[1]):
            return "satisfied"
        if lower is not None and upper is not None and lower >= rhs[0] and upper <= rhs[1]:
            return "violated"
    else:
        raise ValueError(f"unsupported comparison operator: {operator}")
    return "unresolved"


def _same_numeric_value(left: Any, right: Any) -> bool:
    if isinstance(left, bool) or isinstance(right, bool):
        return left is right
    if isinstance(left, dict) and isinstance(right, dict):
        return set(left) == set(right) and all(_same_numeric_value(left[key], right[key]) for key in left)
    if left is None or right is None:
        return left is right
    if (
        isinstance(left, (int, float, Decimal))
        and not isinstance(left, bool)
        and isinstance(right, (int, float, Decimal))
        and not isinstance(right, bool)
    ):
        if isinstance(left, Decimal) or isinstance(right, Decimal):
            try:
                return Decimal(str(left)) == Decimal(str(right))
            except Exception:
                return False
        return math.isclose(left, right, rel_tol=1e-12, abs_tol=0.0)
    return False


def _is_finite_number(value: Any) -> bool:
    if isinstance(value, bool):
        return False
    if isinstance(value, Decimal):
        return value.is_finite()
    return isinstance(value, (int, float)) and math.isfinite(value)


def _numeric_interval(value: Any) -> tuple[Decimal | None, Decimal | None] | None:
    """Return a validated closed scalar/interval, or None for missing/malformed data."""
    if isinstance(value, bool):
        return None
    if _is_finite_number(value):
        exact = value if isinstance(value, Decimal) else Decimal(str(value))
        return exact, exact
    if (
        isinstance(value, dict)
        and set(value) == {"lower", "upper"}
        and all(endpoint is None or _is_finite_number(endpoint) for endpoint in value.values())
    ):
        lower, upper = value["lower"], value["upper"]
        lower = None if lower is None else (lower if isinstance(lower, Decimal) else Decimal(str(lower)))
        upper = None if upper is None else (upper if isinstance(upper, Decimal) else Decimal(str(upper)))
        if lower is None and upper is None:
            return None
        if lower is not None and upper is not None and lower > upper:
            return None
        return lower, upper
    return None


def _positive_finite_interval(value: Any) -> bool:
    interval = _numeric_interval(value)
    return (
        interval is not None
        and interval[0] is not None
        and interval[1] is not None
        and interval[0] > 0
    )


def _nonnegative_finite_interval(value: Any) -> bool:
    interval = _numeric_interval(value)
    return (
        interval is not None
        and interval[0] is not None
        and interval[1] is not None
        and interval[0] >= 0
    )


def _has_supported_axiverse_pair(parameters: dict[str, Any]) -> bool:
    return (
        _positive_finite_interval(parameters.get("tau_a"))
        and _positive_finite_interval(parameters.get("instanton_prefactor_GeV"))
    ) or (
        _positive_finite_interval(parameters.get("m_a_eV"))
        and _positive_finite_interval(parameters.get("f_pert_GeV"))
    ) or (
        _positive_finite_interval(parameters.get("f_a_GeV"))
        and parameters.get("is_qcd_axion") is True
    ) or (
        _positive_finite_interval(parameters.get("m_a_eV"))
        and _nonnegative_finite_interval(parameters.get("omega_a_h2"))
    )


def _load_short_range_reference() -> dict[str, Any]:
    return strict_json_loads((HERE / "short_range_reference.json").read_text(encoding="utf-8"))


def _semantic_errors(document: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    short_reference = _load_short_range_reference()
    short_rule = short_reference["rule"]
    corridors = document["corridors"]
    ids = [corridor["corridor_id"] for corridor in corridors]
    if set(ids) != CORRIDOR_IDS or len(ids) != len(CORRIDOR_IDS):
        errors.append("corridors must contain each of the six supported IDs exactly once")

    required_ids = {corridor["corridor_id"] for corridor in corridors if corridor["required"]}
    if required_ids != CORRIDOR_IDS or len(corridors) != len(CORRIDOR_IDS):
        errors.append("all six supported corridors must be required")
    declared_required = document["aggregate"]["required_corridors"]
    if len(declared_required) != len(set(declared_required)) or set(declared_required) != required_ids:
        errors.append("aggregate.required_corridors must exactly match required corridor rows")

    for corridor in corridors:
        cid = corridor["corridor_id"]
        applicability = corridor["applicability"]
        status = corridor["status"]
        checks = corridor["checks"]
        source_id_list = [source["identifier"] for source in corridor["evidence"]]
        source_ids = set(source_id_list)
        source_by_id = {source["identifier"]: source for source in corridor["evidence"]}
        if len(source_id_list) != len(source_ids):
            errors.append(f"{cid}: evidence identifiers must be unique within a corridor")
        check_statuses = [check["status"] for check in checks]

        if cid == "axiverse_fa_and_superradiance" and status in {"compatible", "incompatible"}:
            parameters = document["candidate"]["parameters"]
            if (
                parameters.get("axiverse_scope_verified") is not True
                or not _has_supported_axiverse_pair(parameters)
            ):
                errors.append(
                    f"{cid}: decisive status requires axiverse_scope_verified=true and a supported stabilized input pair"
                )

        check_ids = [check["check_id"] for check in checks]
        if len(check_ids) != len(set(check_ids)):
            errors.append(f"{cid}: check_id values must be unique within a corridor")

        for check in checks:
            check_id = check["check_id"]
            check_status = check["status"]
            purpose = check["purpose"]
            if any(source_id not in source_ids for source_id in check.get("evidence_ids", [])):
                errors.append(f"{cid}/{check_id}: evidence_ids must resolve to corridor evidence")
            comparison = check.get("comparison")
            box_exclusion = check.get("box_exclusion")
            if comparison:
                threshold_label = comparison["threshold_label"]
                lhs = comparison["lhs"]
                if lhs is not None and comparison.get("candidate_label") != threshold_label:
                    errors.append(f"{cid}/{check_id}: candidate and threshold labels must match")
                if cid == "short_range_gravity" and threshold_label not in {"abs_alpha", "signed_positive"}:
                    errors.append(f"{cid}/{check_id}: short-range bound needs abs_alpha or signed_positive label")
                if cid == "short_range_gravity" and purpose == "current_exclusion":
                    errors.append(f"{cid}/{check_id}: a standalone comparison cannot decide the conjunctive Yukawa box")
                if check_status in {"compatible", "incompatible", "projected_test_priority", "beyond_projected_sensitivity"}:
                    outcome = _comparison_outcome(comparison)
                    expected_outcome = (
                        "satisfied"
                        if check_status in {"compatible", "projected_test_priority"}
                        else "violated"
                    )
                    if outcome != expected_outcome:
                        errors.append(f"{cid}/{check_id}: recorded comparison outcome is {outcome}, not {expected_outcome}")
                elif check_status == "unresolved" and _comparison_outcome(comparison) != "unresolved":
                    errors.append(f"{cid}/{check_id}: unresolved check has a decisive comparison outcome")
                elif check_status == "not_applicable":
                    errors.append(f"{cid}/{check_id}: not_applicable check cannot carry a decision comparison")
            if check_status == "open_not_excluded_by_bounded_window" and (
                cid != "short_range_gravity" or purpose != "current_exclusion"
            ):
                errors.append(f"{cid}/{check_id}: bounded-window open status is only valid for a current short-range check")
            if box_exclusion is not None:
                if cid != "short_range_gravity" or purpose != "current_exclusion":
                    errors.append(f"{cid}/{check_id}: Yukawa box rule is only valid for current short-range checks")
                if comparison is not None:
                    errors.append(f"{cid}/{check_id}: a Yukawa box rule cannot also carry a standalone comparison")
                if check_status not in {"incompatible", "unresolved", "open_not_excluded_by_bounded_window"}:
                    errors.append(f"{cid}/{check_id}: Yukawa box rule cannot establish compatibility")
                alpha_interval = _numeric_interval(document["candidate"]["parameters"].get("short_range_alpha"))
                lambda_interval = _numeric_interval(document["candidate"]["parameters"].get("short_range_lambda_um"))
                candidate_template = document["candidate"].get("short_range_template")
                expected_box_status = "unresolved"
                reason = "template_scope"
                reference_matches = (
                    box_exclusion.get("reference_id") == short_reference["reference_id"]
                    and box_exclusion.get("reference_sha256") == short_reference["source_handoff_sha256"]
                    and box_exclusion.get("experiment") == short_rule["experiment"]
                    and box_exclusion.get("construction") == short_rule["construction"]
                    and box_exclusion.get("likelihood_convention") == short_rule["likelihood_convention"]
                    and box_exclusion.get("candidate_sign_convention") == short_rule["candidate_sign_convention"]
                )
                match_evidence_id = box_exclusion.get("match_evidence_id")
                matched_record = source_by_id.get(match_evidence_id)
                template_evidence_id = (
                    candidate_template.get("evidence_id") if isinstance(candidate_template, dict) else None
                )
                template_evidence = source_by_id.get(template_evidence_id)
                term_list = document["candidate"]["parameters"].get("short_range_yukawa_terms")
                candidate_template_matches = (
                    isinstance(candidate_template, dict)
                    and candidate_template.get("template_id") == "single_attractive_yukawa"
                    and type(candidate_template.get("term_count")) is int
                    and candidate_template.get("term_count") == 1
                    and template_evidence is not None
                    and template_evidence_id in check.get("evidence_ids", [])
                    and box_exclusion.get("candidate_template_id") == candidate_template.get("template_id")
                    and (
                        "short_range_yukawa_terms" not in document["candidate"]["parameters"]
                        or (isinstance(term_list, list) and len(term_list) == 1)
                    )
                )
                has_candidate_match_evidence = (
                    box_exclusion.get("apparatus_match") == "matched"
                    and box_exclusion.get("candidate_model_id") == document["candidate"]["candidate_id"]
                    and match_evidence_id in check.get("evidence_ids", [])
                    and matched_record is not None
                )
                if (
                    applicability == "in_scope"
                    and reference_matches
                    and has_candidate_match_evidence
                    and candidate_template_matches
                ):
                    if alpha_interval is None or lambda_interval is None:
                        reason = "missing_prediction"
                    else:
                        alpha_lower, alpha_upper = alpha_interval
                        lambda_lower, lambda_upper = lambda_interval
                        if lambda_lower is None:
                            reason = "partial_coverage"
                        elif lambda_lower <= 0:
                            reason = "invalid_candidate_input"
                        elif alpha_lower is None or alpha_lower <= 0:
                            reason = "template_scope"
                        else:
                            alpha_min = Decimal(str(short_rule["alpha_at_least"]))
                            lambda_min = Decimal(str(short_rule["lambda_strictly_above_um"]))
                            lambda_max = Decimal(str(short_rule["lambda_upper_um"]))
                            alpha_contained = alpha_lower >= alpha_min
                            lambda_contained = (
                                lambda_lower is not None
                                and lambda_upper is not None
                                and lambda_lower > lambda_min
                                and lambda_upper <= lambda_max
                            )
                            alpha_disjoint = alpha_upper is not None and alpha_upper < alpha_min
                            lambda_disjoint = (
                                (lambda_upper is not None and lambda_upper <= lambda_min)
                                or (lambda_lower is not None and lambda_lower > lambda_max)
                            )
                            if alpha_disjoint or lambda_disjoint:
                                expected_box_status = "open_not_excluded_by_bounded_window"
                                reason = ""
                            elif alpha_contained and lambda_contained:
                                expected_box_status = "incompatible"
                                reason = ""
                            else:
                                reason = (
                                    "partial_coverage"
                                    if lambda_lower is None or lambda_upper is None
                                    else "interval_straddle"
                                )
                elif reference_matches and box_exclusion.get("apparatus_match") == "matched" and not has_candidate_match_evidence:
                    reason = "missing_match_evidence"
                elif reference_matches and has_candidate_match_evidence and not candidate_template_matches:
                    reason = "template_scope"
                if check_status != expected_box_status:
                    errors.append(f"{cid}/{check_id}: box outcome must be {expected_box_status}")
                if expected_box_status == "unresolved" and check.get("unresolved_reason") != reason:
                    errors.append(f"{cid}/{check_id}: unresolved_reason must be {reason} for this box rule")
            elif cid == "short_range_gravity" and purpose == "current_exclusion" and check_status in {
                "compatible",
                "incompatible",
                "open_not_excluded_by_bounded_window",
            }:
                errors.append(f"{cid}/{check_id}: a decisive short-range result requires the conjunctive Yukawa box rule")

        if applicability == "out_of_scope" and status != "not_applicable":
            errors.append(f"{cid}: out-of-scope corridor must be not_applicable")
        elif applicability == "out_of_scope" and any(s != "not_applicable" for s in check_statuses):
            errors.append(f"{cid}: out-of-scope corridor checks must all be not_applicable")
        elif applicability == "unknown" and status != "unresolved":
            errors.append(f"{cid}: unknown applicability must remain unresolved")
        elif applicability == "unknown" and any(s != "unresolved" for s in check_statuses):
            errors.append(f"{cid}: checks must remain unresolved while applicability is unknown")
        elif applicability == "in_scope":
            gate_checks = [check for check in checks if check["purpose"] == "current_exclusion"]
            gate_statuses = [check["status"] for check in gate_checks]
            if status == "compatible" and (
                not gate_checks
                or not any(s == "compatible" for s in gate_statuses)
                or any(s not in {"compatible", "not_applicable"} for s in gate_statuses)
                or not source_ids
            ):
                errors.append(f"{cid}: compatible corridor needs current gate checks, each resolved compatible or not_applicable, and evidence")
            if status == "incompatible" and (
                "incompatible" not in gate_statuses or not source_ids
            ):
                errors.append(f"{cid}: incompatible corridor needs a failed current gate check and evidence")
            if status == "unresolved" and "incompatible" in gate_statuses:
                errors.append(f"{cid}: a supported incompatible check cannot be hidden by unresolved status")
            if status == "unresolved" and gate_statuses and any(s == "compatible" for s in gate_statuses) and all(s in {"compatible", "not_applicable"} for s in gate_statuses):
                errors.append(f"{cid}: fully resolved current gate checks cannot remain unresolved")
            if status == "unresolved" and not gate_checks:
                errors.append(f"{cid}: at least one current exclusion check is required")
            if status == "not_applicable":
                errors.append(f"{cid}: in-scope corridor cannot be not_applicable")

    short_range = next(row for row in corridors if row["corridor_id"] == "short_range_gravity")
    short_box_checks = [check for check in short_range["checks"] if "box_exclusion" in check]
    if len(short_box_checks) > 1:
        errors.append("short_range_gravity: the current Yukawa box may be evaluated only once")
    short_alpha = document["candidate"]["parameters"].get("short_range_alpha")
    alpha_bound_checks = [
        check
        for check in short_range["checks"]
        if check.get("purpose") == "current_exclusion"
        and check.get("comparison", {}).get("quantity") == "alpha"
        and check.get("comparison", {}).get("lhs") is not None
    ]
    if alpha_bound_checks and short_alpha is None:
        errors.append("decisive alpha bounds require candidate.parameters.short_range_alpha")
    if short_alpha is not None:
        alpha_interval = _numeric_interval(short_alpha)
        if alpha_interval is None:
            errors.append("short_range_alpha must be a number or a lower/upper interval")
            alpha_lower = None
            alpha_upper = None
        else:
            alpha_lower, alpha_upper = alpha_interval
        if alpha_bound_checks and alpha_lower is not None and alpha_lower > 0:
            for check in alpha_bound_checks:
                if not _same_numeric_value(check["comparison"]["lhs"], short_alpha):
                    errors.append(f"{check['check_id']}: compared alpha must match the candidate alpha input")
        if alpha_lower is None or alpha_lower <= 0:
            if short_range["status"] != "unresolved":
                errors.append("non-positive or sign-uncertain alpha requires an unresolved short-range template check")
            if any(check["status"] not in {"unresolved", "not_applicable"} for check in short_range["checks"]):
                errors.append("non-positive or sign-uncertain alpha cannot receive a Yukawa verdict")

    required_rows = [row for row in corridors if row["required"]]
    failed = [
        f"{row['corridor_id']}/{check['check_id']}"
        for row in required_rows
        if row["applicability"] == "in_scope"
        for check in row["checks"]
        if check["purpose"] == "current_exclusion" and check["status"] == "incompatible"
    ]
    if failed:
        expected_status = "excluded"
    elif required_rows and all(
        (row["applicability"] == "in_scope" and row["status"] == "compatible")
        or (row["applicability"] == "out_of_scope" and row["status"] == "not_applicable")
        for row in required_rows
    ) and any(row["applicability"] == "in_scope" for row in required_rows):
        expected_status = "survives_day0"
    else:
        expected_status = "unresolved"

    aggregate = document["aggregate"]
    if aggregate["status"] != expected_status:
        errors.append(f"aggregate.status must be {expected_status} from its corridor rows")
    if expected_status == "excluded":
        if aggregate.get("exclusion_reasons") != failed:
            errors.append("aggregate.exclusion_reasons must list every required failed check in order")
    elif "exclusion_reasons" in aggregate:
        errors.append("aggregate.exclusion_reasons is only valid for an excluded candidate")
    return errors


def validate_document(document: dict[str, Any]) -> None:
    """Raise ValueError unless JSON shape and fail-closed decision logic both pass."""
    if _contains_nonfinite(document):
        raise ValueError("document contains a non-finite number, which RFC-8259 JSON forbids")
    validator = Draft202012Validator(load_schema(), format_checker=FormatChecker())
    schema_errors = sorted(validator.iter_errors(document), key=lambda e: list(map(str, e.path)))
    if schema_errors:
        details = "; ".join(
            f"/{'/'.join(map(str, error.path))}: {error.message}" for error in schema_errors
        )
        raise ValueError(f"schema validation failed: {details}")
    semantic_errors = _semantic_errors(document)
    if semantic_errors:
        raise ValueError("semantic validation failed: " + "; ".join(semantic_errors))


def validate_file(path: str | Path) -> None:
    validate_document(strict_json_loads(Path(path).read_text(encoding="utf-8")))


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("document", type=Path)
    args = parser.parse_args()
    validate_file(args.document)
    print(f"valid: {args.document}")
