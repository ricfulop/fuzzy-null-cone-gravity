"""Syntax and fail-closed semantic checks for the Wave 25 Day-0 filter."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator, FormatChecker


HERE = Path(__file__).resolve().parent
SCHEMA_PATH = HERE / "schema.json"
CORRIDOR_IDS = {
    "proton_decay",
    "primordial_r_and_axion_isocurvature",
    "thermal_axiverse_delta_neff",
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

    return json.loads(text, parse_constant=reject_constant, object_pairs_hook=reject_duplicate_keys)


def _contains_nonfinite(value: Any) -> bool:
    if isinstance(value, float):
        return not math.isfinite(value)
    if isinstance(value, dict):
        return any(_contains_nonfinite(item) for item in value.values())
    if isinstance(value, list):
        return any(_contains_nonfinite(item) for item in value)
    return False


def _comparison_holds(comparison: dict[str, Any]) -> bool:
    lhs = comparison["lhs"]
    operator = comparison["operator"]
    rhs = comparison["rhs"]
    if operator == "<":
        return lhs < rhs
    if operator == "<=":
        return lhs <= rhs
    if operator == "=":
        return math.isclose(lhs, rhs, rel_tol=1e-12, abs_tol=0.0)
    if operator == ">=":
        return lhs >= rhs
    if operator == ">":
        return lhs > rhs
    if operator == "in":
        if rhs[0] > rhs[1]:
            raise ValueError("comparison range lower bound exceeds upper bound")
        return rhs[0] <= lhs <= rhs[1]
    if operator == "not_in":
        if rhs[0] > rhs[1]:
            raise ValueError("comparison range lower bound exceeds upper bound")
        return not rhs[0] <= lhs <= rhs[1]
    raise ValueError(f"unsupported comparison operator: {operator}")


def _semantic_errors(document: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    corridors = document["corridors"]
    ids = [corridor["corridor_id"] for corridor in corridors]
    if set(ids) != CORRIDOR_IDS or len(ids) != len(CORRIDOR_IDS):
        errors.append("corridors must contain each of the five supported IDs exactly once")

    required_ids = {corridor["corridor_id"] for corridor in corridors if corridor["required"]}
    if not required_ids:
        errors.append("at least one corridor must be required")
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
        if len(source_id_list) != len(source_ids):
            errors.append(f"{cid}: evidence identifiers must be unique within a corridor")
        check_statuses = [check["status"] for check in checks]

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
            if check_status in {"compatible", "incompatible", "projected_test_priority", "beyond_projected_sensitivity"}:
                holds = bool(comparison) and _comparison_holds(comparison)
                positive_status = (
                    "compatible" if purpose == "current_exclusion" else "projected_test_priority"
                )
                if holds != (check_status == positive_status):
                    errors.append(f"{cid}/{check_id}: recorded comparison does not support {check_status}")
            elif check_status == "unresolved" and comparison and comparison["lhs"] is not None:
                errors.append(f"{cid}/{check_id}: unresolved check may only carry a threshold with no candidate value")
            elif check_status == "not_applicable" and comparison:
                errors.append(f"{cid}/{check_id}: not_applicable check cannot carry a decision comparison")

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
