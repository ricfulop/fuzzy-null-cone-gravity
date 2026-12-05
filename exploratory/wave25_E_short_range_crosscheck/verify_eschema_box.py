"""Check the E-Schema short-range box rule against the fixtures, probes and owner cases.

Read-only. The E-Schema files are read through git at COMMIT, checked against
PINS_BY_COMMIT, and executed from their git bytes, so neither the scratch mirror
nor the working tree is read for them and nothing is written. Each candidate
document is built from the pinned template and written as raw JSON, so the
fixture digits reach the validator unchanged. The text is read back with the
schema's own strict loader. calcite's v4 classify runs on the same inputs for
comparison.

Usage: python3 -B verify_eschema_box.py [--commit <sha>]
  d0183df4  E-Schema v3.3.0 (default): typed candidate evidence and the exact parameter digest.
  3b858528  E-Schema v3.2.0: box_exclusion names its candidate_template_id.
  742f38e4  E-Schema v3.0: the lane's earlier pins.
The owner's own box fixtures and the negative controls run only at d0183df4.
"""

import hashlib
import json
import re
import subprocess
import sys
import types
from copy import deepcopy
from decimal import Decimal
from functools import lru_cache
from pathlib import Path

from verify_v4_straddle import calcite_v4, fixture_cases, gate_inputs

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parent
ARTIFACTS = Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
V3_DIR = ARTIFACTS / "wave25-E-short-range-gravity-v3-2026-12-04"
ESCHEMA_REL = "exploratory/wave25_E_survival_schema"
COMMIT = "d0183df4"  # E-Schema v3.3.0 (swift-lumen #1559); --commit selects another pinned commit
TEMPLATE_ID = "single_attractive_yukawa"
FIXTURE_SCOPE = (
    "Synthetic box-fixture candidate. The apparatus match is a fixture stub, "
    "not a physics claim."
)
# Claim texts the v3.3 validator requires. test_verify_eschema_box.py checks they still match.
CLAIM_YUKAWA_TEMPLATE = (
    "Candidate-specific single-attractive-Yukawa template and coordinates were verified."
)
CLAIM_RESPONSE_MATCH = (
    "Candidate apparatus response was evaluated and matched for the complete "
    "single-attractive-Yukawa prediction."
)

# sha256 of each file's bytes at a pinned E-Schema commit.
PINS_BY_COMMIT = {
    "742f38e4": {  # research: register matched short-range box rules (the lane's earlier pins)
        "validate.py": "8d9d397b7e69ef915094fc6b8d7f4858eea2e430c72f9d0373d201ce311c2d3f",
        "schema.json": "c117d7df439d3aac5577687b59e658fcb6fd0d236f32ebf5a01da41ccaccfcf3",
        "short_range_reference.json": "a8515df4f707a51d55883d385dc7ba6d98cd7d2e824df647400a15db524fca71",
        "template.json": "89b3bd6c1c6119dd1a11dcf7313dde4decbb126ada8ab666d18f97cc36df11da",
    },
    "3b858528": {  # research: bind E-Schema verdicts to owner evidence (v3.2.0)
        "validate.py": "72d4b0abe82f5acb0702042b5a3ea1f180c79fdda0aab716c11b299502db4331",
        "schema.json": "f0c621c8cbe907a79c6d989f83c1aabfa6e4e840d477564c179e2df1c41c1bad",
        "short_range_reference.json": "a8515df4f707a51d55883d385dc7ba6d98cd7d2e824df647400a15db524fca71",
        "template.json": "00be8f334c7fdc4d44150ea8297b109aeaabdd159e6c0188cdb95366354eec1e",
        "axiverse_reference.json": "74ec4593074a784cc168d622b579b775d8e7fa81a97a6cde2fb473b7f4e39823",
    },
    "d0183df4": {  # research: harden E-Schema v3.3 owner replay (v3.3.0)
        "validate.py": "e66bc0d8d60b294c4ece43c37d20ea64408f75279daf7c7a73af25f5ab483629",
        "schema.json": "b0e4d2553a601d5cb44c80ddcd6f686c6cce9ced6d4f7d4bb52bdc93e70398fa",
        "short_range_reference.json": "a8515df4f707a51d55883d385dc7ba6d98cd7d2e824df647400a15db524fca71",
        "template.json": "35c6ba057607ddf89e7986284d85f902f287680c5ad876f555966b83511ad115",
        "axiverse_reference.json": "ae9403248172efff46eda9e6544c62a82a4c13b1fd60957b5ca6e531070bab9d",
        "short_range_box_fixtures.json": "7b17cade729cc999c50d8652cc5d0bb07ee877a44a76a756611eb0dd68f210db",
    },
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
ALPHA_PLACEHOLDER = "@@ALPHA@@"
LAMBDA_PLACEHOLDER = "@@LAMBDA@@"


def sha256_of(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@lru_cache(maxsize=None)
def git_show(commit, name):
    """One E-Schema file's bytes at a commit, from git. The working tree and scratch are not read."""
    return subprocess.run(
        ["git", "-C", str(LANE), "show", f"{commit}:{ESCHEMA_REL}/{name}"],
        check=True,
        capture_output=True,
    ).stdout


class _GitFile:
    """The read_text() of one file at COMMIT, for the schema's sibling reads."""

    def __init__(self, name):
        self.name = name

    def read_text(self, encoding="utf-8"):
        return git_show(COMMIT, self.name).decode(encoding)


class _GitDir:
    """Stands in for the schema directory: validate.py reads its sibling JSON files through it."""

    def __truediv__(self, name):
        return _GitFile(name)


@lru_cache(maxsize=None)
def schema_module():
    """validate.py at COMMIT, executed from its git bytes after every pinned digest is checked."""
    for name, digest in PINS_BY_COMMIT[COMMIT].items():
        if hashlib.sha256(git_show(COMMIT, name)).hexdigest() != digest:
            raise ValueError(f"{COMMIT}:{ESCHEMA_REL}/{name} differs from the pinned version")
    name = f"eschema_validate_{COMMIT}"
    module = types.ModuleType(name)
    module.__file__ = f"{COMMIT}:{ESCHEMA_REL}/validate.py"
    sys.modules[name] = module
    exec(compile(git_show(COMMIT, "validate.py"), module.__file__, "exec"), module.__dict__)
    module.HERE = _GitDir()
    module.SCHEMA_PATH = module.HERE / "schema.json"
    return module


@lru_cache(maxsize=None)
def template():
    return schema_module().strict_json_loads(git_show(COMMIT, "template.json").decode("utf-8"))


@lru_cache(maxsize=None)
def reference():
    return schema_module().strict_json_loads(
        git_show(COMMIT, "short_range_reference.json").decode("utf-8")
    )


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


def interval_text(pair):
    return '{"lower":%s,"upper":%s}' % (pair[0], pair[1])


def parameters_text(alpha, lam):
    return '{"short_range_alpha":%s,"short_range_lambda_um":%s}' % (
        interval_text(alpha),
        interval_text(lam),
    )


def reason_for(case):
    """template_scope for a non-positive alpha, interval_straddle otherwise."""
    return "template_scope" if Decimal(case["alpha"][0]) <= 0 else "interval_straddle"


def _legacy_document_text(case, status):
    """The v3.0 and v3.2 shapes, unchanged from the lane's earlier runs."""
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
    box = {
        "reference_id": ref["reference_id"],
        "reference_sha256": ref["source_handoff_sha256"],
        "experiment": rule["experiment"],
        "construction": rule["construction"],
        "likelihood_convention": rule["likelihood_convention"],
        "candidate_sign_convention": rule["candidate_sign_convention"],
        "apparatus_match": "matched",
        "candidate_model_id": doc["candidate"]["candidate_id"],
        "match_evidence_id": "fixture-match-stub",
    }
    if COMMIT == "3b858528":
        box["candidate_template_id"] = TEMPLATE_ID
    check = {
        "check_id": "box_fixture",
        "purpose": "current_exclusion",
        "status": status,
        "description": "Yukawa box rule applied to a box fixture.",
        "assumptions": ["box fixture only"],
        "evidence_ids": ["lee-2020-v3-reference", "fixture-match-stub"],
        "box_exclusion": box,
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


def _document_v33(case, status):
    """A v3.3 candidate: exact parameter digest, typed template and match records, box bound to both."""
    ref = reference()
    rule = ref["rule"]
    cid = f"FIXTURE-{case['id']}"
    template_key = f"yukawa-template-{case['id']}"
    match_key = "fixture-match-stub"
    params = schema_module().strict_json_loads(parameters_text(case["alpha"], case["lam"]))
    digest = schema_module()._parameter_digest(params)
    doc = deepcopy(template())
    doc["candidate"] = {
        "candidate_id": cid,
        "model_class": "single-Yukawa box fixture",
        "class_scope": FIXTURE_SCOPE,
        "parameters": PARAMS_PLACEHOLDER,
        "parameter_digest_algorithm": "exact_decimal_tagged_json_v1",
        "parameter_set_sha256": digest,
        "short_range_template": {
            "template_id": TEMPLATE_ID,
            "term_count": 1,
            "evidence_id": template_key,
        },
    }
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
            "kind": "candidate_yukawa_template",
            "identifier": template_key,
            "locator": "candidate.parameters",
            "claim": CLAIM_YUKAWA_TEMPLATE,
            "candidate_yukawa_template": {
                "candidate_id": cid,
                "parameter_set_sha256": digest,
                "candidate_model_class": "single-Yukawa box fixture",
                "candidate_class_scope": FIXTURE_SCOPE,
                "template_id": TEMPLATE_ID,
                "term_count": 1,
                "short_range_alpha": ALPHA_PLACEHOLDER,
                "short_range_lambda_um": LAMBDA_PLACEHOLDER,
            },
        },
        {
            "kind": "candidate_response_match",
            "identifier": match_key,
            "locator": "box-fixture stub",
            "claim": CLAIM_RESPONSE_MATCH,
            "candidate_response_match": {
                "candidate_id": cid,
                "parameter_set_sha256": digest,
                "reference_id": ref["reference_id"],
                "reference_sha256": ref["source_handoff_sha256"],
                "experiment": rule["experiment"],
                "construction": rule["construction"],
                "likelihood_convention": rule["likelihood_convention"],
                "candidate_sign_convention": rule["candidate_sign_convention"],
                "candidate_template_id": TEMPLATE_ID,
                "term_count": 1,
                "apparatus_match": "matched",
                "response_complete": True,
                "short_range_alpha": ALPHA_PLACEHOLDER,
                "short_range_lambda_um": LAMBDA_PLACEHOLDER,
            },
        },
    ]
    check = {
        "check_id": "box_fixture",
        "purpose": "current_exclusion",
        "status": status,
        "description": "Yukawa box rule applied to a box fixture.",
        "assumptions": ["box fixture only"],
        "evidence_ids": ["lee-2020-v3-reference", template_key, match_key],
        "box_exclusion": {
            "reference_id": ref["reference_id"],
            "reference_sha256": ref["source_handoff_sha256"],
            "experiment": rule["experiment"],
            "construction": rule["construction"],
            "likelihood_convention": rule["likelihood_convention"],
            "candidate_sign_convention": rule["candidate_sign_convention"],
            "apparatus_match": "matched",
            "candidate_model_id": cid,
            "candidate_template_id": TEMPLATE_ID,
            "match_evidence_id": match_key,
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
    text = text.replace(json.dumps(PARAMS_PLACEHOLDER), parameters_text(case["alpha"], case["lam"]))
    text = text.replace(json.dumps(ALPHA_PLACEHOLDER), interval_text(case["alpha"]))
    text = text.replace(json.dumps(LAMBDA_PLACEHOLDER), interval_text(case["lam"]))
    return text


def document_text(case, status):
    """The candidate document for one case with one check status, as raw JSON."""
    if COMMIT == "d0183df4":
        return _document_v33(case, status)
    return _legacy_document_text(case, status)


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


def lane_fixture_cases():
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
    return cases


def all_cases():
    cases = lane_fixture_cases()
    for case_id, alpha, lam, status, _reason in BASALT_PROBES:
        cases.append(make_case(case_id, list(alpha), list(lam), status))
    return cases


def owner_box_cases():
    """The owner's own box fixtures at COMMIT (v3.3.0 only), mapped to the same statuses."""
    data = schema_module().strict_json_loads(
        git_show(COMMIT, "short_range_box_fixtures.json").decode("utf-8")
    )
    return [
        make_case(
            case["id"],
            [str(v) for v in case["alpha"]],
            [str(v) for v in case["range_um"]],
            ESCHEMA_FOR_DISPOSITION[case["expected"]],
        )
        for case in data["cases"]
    ]


def owner_vs_lane_difference():
    """Cases present in only one of the owner's and the lane's fixture sets, as (alpha, range, status)."""

    def key(case):
        return (
            tuple(Decimal(x) for x in case["alpha"]),
            tuple(Decimal(x) for x in case["lam"]),
            case["status"],
        )

    lane = {key(c) for c in lane_fixture_cases()}
    owner = {key(c) for c in owner_box_cases()}
    return sorted(map(str, lane - owner)), sorted(map(str, owner - lane))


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


def _first_match(text, marker, pattern):
    """The first match of pattern at or after marker. Raises if absent, so no mutation is silently skipped."""
    found = re.compile(pattern).search(text, text.index(marker))
    if found is None:
        raise AssertionError(f"{pattern!r} not found after {marker!r}")
    return found


def _swap(text, found, group, new):
    return text[: found.start(group)] + new + text[found.end(group) :]


def negative_controls():
    """Single-field mutations of one contained fixture. Each one must be rejected (v3.3.0 only)."""
    case = next(c for c in all_cases() if c["status"] == "incompatible")
    base = document_text(case, "incompatible")
    digest = re.search(r'"parameter_set_sha256":"([0-9a-f]{64})"', base).group(1)
    assert base.count(',"fixture-match-stub"]') == 1
    return {
        "wrong_parameter_digest_everywhere": base.replace(digest, "0" * 64),
        "match_record_lambda_altered": _swap(
            base,
            _first_match(base, '"candidate_response_match":{', r'"short_range_lambda_um":(\{[^}]*\})'),
            1,
            '{"lower":1,"upper":1}',
        ),
        "typed_template_alpha_altered": _swap(
            base,
            _first_match(base, '"candidate_yukawa_template":{', r'"short_range_alpha":(\{[^}]*\})'),
            1,
            '{"lower":1,"upper":1}',
        ),
        "box_reference_sha256_unpinned": _swap(
            base,
            _first_match(base, '"box_exclusion":{', r'"reference_sha256":"([0-9a-f]{64})"'),
            1,
            "0" * 64,
        ),
        "box_candidate_template_id_changed": _swap(
            base,
            _first_match(base, '"box_exclusion":{', r'"candidate_template_id":"(single_attractive_yukawa)"'),
            1,
            "other",
        ),
        "match_evidence_dropped_from_check": base.replace(',"fixture-match-stub"]', "]"),
        "match_record_response_incomplete": _swap(
            base,
            _first_match(base, '"candidate_response_match":{', r'"response_complete":(true)'),
            1,
            "false",
        ),
    }


def digest_checks():
    """Properties of the exact tagged-decimal parameter digest, as booleans."""
    digest = schema_module()._parameter_digest
    exact = Decimal("38.60000000000000000001")
    return {
        "trailing_zero_and_int_forms_equal": digest({"x": Decimal("1.000")})
        == digest({"x": 1})
        == digest({"x": Decimal("1")}),
        "negative_zero_equals_zero": digest({"x": Decimal("-0")}) == digest({"x": Decimal("0")}),
        "nineteenth_digit_changes_digest": digest({"x": exact}) != digest({"x": Decimal("38.6")}),
        "float_collapse_changes_digest": digest({"x": exact}) != digest({"x": 38.6}),
    }


def _apply_args(argv):
    """Optional --commit selects another pinned E-Schema commit; the default is the current one."""
    global COMMIT
    if "--commit" in argv:
        COMMIT = argv[argv.index("--commit") + 1]


def run_cases(label, cases):
    print(f"\n{label}: {len(cases)} cases")
    print(f"{'case':34s} {'E-Schema':38s} {'calcite v4':34s} accept  reject-other  agree")
    all_ok = True
    for case in cases:
        result = evaluate(case)
        text_label = case["status"] + (f" ({case['reason']})" if case["reason"] else "")
        rejects = all(result["rejected"].values())
        agree = agrees_with_calcite(case)
        ok = result["accepted"] and rejects and agree
        all_ok &= ok
        print(
            f"{case['id']:34s} {text_label:38s} {calcite_label(case):34s} "
            f"{str(result['accepted']):7s} {str(rejects):12s} {agree}"
        )
        if not result["accepted"]:
            print(f"  NOT ACCEPTED: {result['message']}")
    return all_ok


def main():
    _apply_args(sys.argv[1:])
    print(f"E-Schema commit {COMMIT}: {len(PINS_BY_COMMIT[COMMIT])} pinned files")
    all_ok = run_cases("lane fixtures and basalt probes", all_cases())
    if COMMIT == "d0183df4":
        all_ok &= run_cases("owner box fixtures (short_range_box_fixtures.json)", owner_box_cases())
        only_lane, only_owner = owner_vs_lane_difference()
        print(f"\nowner vs lane fixture sets: only-in-lane {only_lane or 'none'}; only-in-owner {only_owner or 'none'}")
        print("\nnegative controls (each must be rejected):")
        for name, text in negative_controls().items():
            accepted, message = verdict(text)
            all_ok &= not accepted
            print(f"  {name:36s} rejected={not accepted}  {message[:150]}")
        print("\ndigest properties:", digest_checks())
        all_ok &= all(digest_checks().values())
    pins = reference_check()
    all_ok &= all(pins.values())
    print(f"\nreference pins and rule numbers match the v3 handoff and gate: {all(pins.values())}")
    print(f"float-loader control: {float_loader_control()}")
    print(f"all checks pass at {COMMIT}: {all_ok}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
