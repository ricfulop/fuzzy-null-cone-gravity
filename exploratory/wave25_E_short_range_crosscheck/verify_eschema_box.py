"""Check the E-Schema v3 short-range box rule against the fixtures and probes.

Read-only. The schema's validate.py is imported from the pinned source mirror
with bytecode off, so nothing is written there. Each candidate document is built
from the pinned template and written as raw JSON, so the fixture digits reach
the validator unchanged. The text is read back with the schema's own strict
loader. calcite's v4 classify runs on the same inputs for comparison.
"""

import hashlib
import importlib.util
import json
import sys
from copy import deepcopy
from decimal import Decimal
from functools import lru_cache
from pathlib import Path

from verify_v4_straddle import calcite_v4, fixture_cases, gate_inputs

sys.dont_write_bytecode = True

ARTIFACTS = Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
SCHEMA_DIR = ARTIFACTS / "wave25_E_survival_schema" / "source"
V3_DIR = ARTIFACTS / "wave25-E-short-range-gravity-v3-2026-12-04"

PINS = {
    SCHEMA_DIR / "validate.py": "8d9d397b7e69ef915094fc6b8d7f4858eea2e430c72f9d0373d201ce311c2d3f",
    SCHEMA_DIR / "schema.json": "c117d7df439d3aac5577687b59e658fcb6fd0d236f32ebf5a01da41ccaccfcf3",
    SCHEMA_DIR / "short_range_reference.json": "a8515df4f707a51d55883d385dc7ba6d98cd7d2e824df647400a15db524fca71",
    SCHEMA_DIR / "template.json": "89b3bd6c1c6119dd1a11dcf7313dde4decbb126ada8ab666d18f97cc36df11da",
}

STATUSES = ("incompatible", "unresolved", "open_not_excluded_by_bounded_window")

# Fixture disposition -> E-Schema check status.
ESCHEMA_FOR_DISPOSITION = {
    "contained": "incompatible",
    "partial_overlap": "unresolved",
    "disjoint": "open_not_excluded_by_bounded_window",
}

# (id, alpha bounds, range bounds, E-Schema status, unresolved reason). The
# four probes are the ones basalt cited in #718. The range of the first two is
# my choice, since the board named only the alpha or range value that moves.
BASALT_PROBES = (
    (
        "basalt_alpha_just_below_one",
        ("0.999999999999999999999", "0.999999999999999999999"),
        ("50", "50"),
        "open_not_excluded_by_bounded_window",
        None,
    ),
    (
        "basalt_lambda_just_above_100",
        ("1", "1"),
        ("100.0000000000000000001", "120"),
        "open_not_excluded_by_bounded_window",
        None,
    ),
    (
        "basalt_lambda_epsilon_above_38_6",
        ("1", "1"),
        ("38.60000000000000000001", "50"),
        "incompatible",
        None,
    ),
    (
        "basalt_repulsive_alpha",
        ("-5", "-5"),
        ("50", "50"),
        "unresolved",
        "template_scope",
    ),
)

# E-Schema outcome -> the label calcite's classify returns for the same box.
# calcite raises ValueError for a non-positive alpha; the schema records that
# as unresolved with reason template_scope, which is the consumer mapping.
CALCITE_LABEL_FOR = {
    ("incompatible", None): "PUBLISHED_SINGLE_YUKAWA_EXCLUSION",
    ("unresolved", "interval_straddle"): "UNRESOLVED_BOX_STRADDLE",
    ("open_not_excluded_by_bounded_window", None): "NO_EXCLUSION_FROM_THIS_RULE",
    ("unresolved", "template_scope"): "ValueError",
}

PARAMS_PLACEHOLDER = "@@PARAMS@@"


def sha256_of(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pinned(path):
    if sha256_of(path) != PINS[path]:
        raise ValueError(f"{path} differs from the pinned version")
    return path


@lru_cache(maxsize=None)
def schema_module():
    for path in PINS:
        pinned(path)
    spec = importlib.util.spec_from_file_location(
        "eschema_v3_validate", SCHEMA_DIR / "validate.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@lru_cache(maxsize=None)
def template():
    text = pinned(SCHEMA_DIR / "template.json").read_text(encoding="utf-8")
    return schema_module().strict_json_loads(text)


@lru_cache(maxsize=None)
def reference():
    text = pinned(SCHEMA_DIR / "short_range_reference.json").read_text(encoding="utf-8")
    return schema_module().strict_json_loads(text)


def reference_check():
    """The reference's pins and rule numbers, against the v3 handoff and gate."""
    ref = reference()
    rule = ref["rule"]
    gate = schema_module().strict_json_loads(
        (V3_DIR / "design_gate.json").read_text(encoding="utf-8")
    )
    inputs = gate["inputs"]
    return {
        "handoff_sha256": sha256_of(V3_DIR / "handoff.json") == ref["source_handoff_sha256"],
        "gate_sha256": sha256_of(V3_DIR / "design_gate.json") == ref["source_gate_sha256"],
        "alpha_at_least": Decimal(str(rule["alpha_at_least"]))
        == Decimal(str(inputs["single_yukawa_unit_coupling"])),
        "lambda_strictly_above_um": Decimal(str(rule["lambda_strictly_above_um"]))
        == Decimal(str(inputs["lee_single_yukawa_unit_coupling_min_range_um"])),
        "lambda_upper_um": Decimal(str(rule["lambda_upper_um"]))
        == Decimal(str(inputs["single_yukawa_use_upper_um"])),
    }


def parameters_text(alpha, lam):
    return (
        '{"short_range_alpha":{"lower":%s,"upper":%s},'
        '"short_range_lambda_um":{"lower":%s,"upper":%s}}'
        % (alpha[0], alpha[1], lam[0], lam[1])
    )


def reason_for(case):
    """template_scope for a non-positive alpha, interval_straddle otherwise."""
    return "template_scope" if Decimal(case["alpha"][0]) <= 0 else "interval_straddle"


def document_text(case, status):
    """The candidate document for one case with one check status, as raw JSON."""
    ref = reference()
    rule = ref["rule"]
    doc = deepcopy(template())
    doc["candidate"]["candidate_id"] = f"FIXTURE-{case['id']}"
    doc["candidate"]["model_class"] = "single-Yukawa box fixture"
    doc["candidate"]["class_scope"] = (
        "Synthetic box-fixture candidate. The apparatus match is a fixture stub, "
        "not a physics claim."
    )
    doc["candidate"]["parameters"] = PARAMS_PLACEHOLDER
    row = next(c for c in doc["corridors"] if c["corridor_id"] == "short_range_gravity")
    row["applicability"] = "in_scope"
    row["status"] = "incompatible" if status == "incompatible" else "unresolved"
    row["scope"] = "Box-fixture check only; no physics claim."
    row.pop("scope_reason", None)
    row["evidence"] = [
        {
            "kind": "peer_artifact",
            "identifier": "lee-2020-v3-reference",
            "locator": "artifacts/wave25-E-short-range-gravity-v3-2026-12-04/handoff.json",
            "claim": "Pinned Lee v3 single-Yukawa reference tuple.",
        },
        {
            "kind": "internal_derivation",
            "identifier": "fixture-match-stub",
            "locator": "box-fixture stub",
            "claim": "Fixture-only apparatus match for this candidate; no physics claim.",
        },
    ]
    check = {
        "check_id": "box_fixture",
        "purpose": "current_exclusion",
        "status": status,
        "description": "Yukawa box rule applied to a box fixture.",
        "assumptions": ["box fixture only"],
        "evidence_ids": ["lee-2020-v3-reference", "fixture-match-stub"],
        "box_exclusion": {
            "reference_id": ref["reference_id"],
            "reference_sha256": ref["source_handoff_sha256"],
            "experiment": rule["experiment"],
            "construction": rule["construction"],
            "likelihood_convention": rule["likelihood_convention"],
            "candidate_sign_convention": rule["candidate_sign_convention"],
            "apparatus_match": "matched",
            "candidate_model_id": doc["candidate"]["candidate_id"],
            "match_evidence_id": "fixture-match-stub",
        },
    }
    if status == "unresolved":
        check["unresolved_reason"] = reason_for(case)
    row["checks"] = [check]
    if status == "incompatible":
        doc["aggregate"]["status"] = "excluded"
        doc["aggregate"]["exclusion_reasons"] = ["short_range_gravity/box_fixture"]
    else:
        doc["aggregate"]["status"] = "unresolved"
        doc["aggregate"].pop("exclusion_reasons", None)
    text = json.dumps(doc, separators=(",", ":"))
    return text.replace(json.dumps(PARAMS_PLACEHOLDER), parameters_text(case["alpha"], case["lam"]))


def verdict(text):
    """(accepted, message) from the schema's own strict loader and validator."""
    module = schema_module()
    try:
        module.validate_document(module.strict_json_loads(text))
    except ValueError as error:
        return False, str(error)
    return True, ""


def make_case(case_id, alpha, lam, status):
    case = {"id": case_id, "alpha": alpha, "lam": lam, "status": status}
    case["reason"] = reason_for(case) if status == "unresolved" else None
    return case


def all_cases():
    cases = []
    for case in fixture_cases(Decimal):
        status = ESCHEMA_FOR_DISPOSITION[case["expected"]]
        cases.append(
            make_case(
                case["id"],
                [str(v) for v in case["alpha"]],
                [str(v) for v in case["range_um"]],
                status,
            )
        )
    for case_id, alpha, lam, status, _reason in BASALT_PROBES:
        cases.append(make_case(case_id, list(alpha), list(lam), status))
    return cases


def evaluate(case):
    accepted, message = verdict(document_text(case, case["status"]))
    rejected = {}
    for other in STATUSES:
        if other == case["status"]:
            continue
        ok, msg = verdict(document_text(case, other))
        rejected[other] = (not ok) and (f"box outcome must be {case['status']}" in msg)
    return {"accepted": accepted, "message": message, "rejected": rejected}


def calcite_label(case):
    row = {
        "model": "single_yukawa",
        "range_um": [Decimal(x) for x in case["lam"]],
        "alpha": [Decimal(x) for x in case["alpha"]],
    }
    try:
        return calcite_v4().classify(row, gate_inputs())
    except ValueError:
        return "ValueError"


def agrees_with_calcite(case):
    return CALCITE_LABEL_FOR[(case["status"], case["reason"])] == calcite_label(case)


def float_loader_control():
    """The box-edge document read with plain floats instead of the strict loader."""
    case = make_case("float_control", ["1", "1"], ["38.60000000000000000001", "50"], "incompatible")
    doc_as_float = json.loads(document_text(case, "incompatible"))
    try:
        schema_module().validate_document(doc_as_float)
    except ValueError as error:
        return str(error)
    return "accepted"


def main():
    cases = all_cases()
    print(f"{'case':34s} {'E-Schema':38s} {'calcite v4':34s} accept  reject-other  agree")
    all_ok = True
    for case in cases:
        result = evaluate(case)
        label = case["status"] + (f" ({case['reason']})" if case["reason"] else "")
        rejects = all(result["rejected"].values())
        agree = agrees_with_calcite(case)
        ok = result["accepted"] and rejects and agree
        all_ok &= ok
        print(
            f"{case['id']:34s} {label:38s} {calcite_label(case):34s} "
            f"{str(result['accepted']):7s} {str(rejects):12s} {agree}"
        )
        if not result["accepted"]:
            print(f"  NOT ACCEPTED: {result['message']}")
    pins = reference_check()
    all_ok &= all(pins.values())
    print(f"reference pins and rule numbers match the v3 handoff and gate: {all(pins.values())}")
    print(
        f"cases: {len(cases)}; all accepted, all other statuses rejected, all agree, "
        f"reference matches: {all_ok}"
    )
    print(f"float-loader control: {float_loader_control()}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
