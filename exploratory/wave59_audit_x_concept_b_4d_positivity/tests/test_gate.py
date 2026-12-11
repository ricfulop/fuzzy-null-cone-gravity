"""Frozen Task-0 gate, AST zero-import, and live evidence tamper tests."""
import ast
from copy import deepcopy
import json
import math
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import verdict


def _no_duplicate_keys(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError("duplicate key: " + key)
        out[key] = value
    return out


def _no_nonfinite_constant(token):
    raise ValueError("nonfinite constant: " + token)


def _finite_float(raw):
    val = float(raw)
    if not math.isfinite(val):
        raise ValueError("nonfinite float: " + raw)
    return val


def parse_strict_json(raw):
    return json.loads(
        raw,
        object_pairs_hook=_no_duplicate_keys,
        parse_constant=_no_nonfinite_constant,
        parse_float=_finite_float,
    )


def baseline_evidence():
    metrics = {key: 0.5 * (lo + hi) for key, (lo, hi) in verdict.RANGES.items()}
    counts = dict(verdict.TARGET_COUNTS)
    counts.update(verdict.MIN_COUNTS)
    counts.update(
        {
            "tamper_rejected": verdict.MIN_COUNTS["tamper_cases"],
            "tamper_accepted": 0,
            "target_lean_mutations_killed": verdict.TARGET_COUNTS["target_lean_theorems"],
            "audit_lean_mutations_killed": verdict.MIN_COUNTS["audit_lean_theorems"],
            "audit_lean_axioms": 0,
            "audit_lean_warnings": 0,
        }
    )
    flags = {key: True for key in verdict.CORE_FLAGS}
    flags.update({key: False for key in verdict.QUALIFICATION_FLAGS})
    tamper = [
        {"case": f"case_{idx:02d}", "stage": "verdict", "accepted": False}
        for idx in range(counts["tamper_cases"])
    ]
    return {
        "schema_version": verdict.SCHEMA_VERSION,
        "track": verdict.TRACK,
        "baseline": verdict.BASELINE,
        "target_verdict": verdict.TARGET_VERDICT,
        "regulators": list(verdict.REGULATORS),
        "budget": {key: 0 for key in verdict.BUDGET_KEYS},
        "counts": counts,
        "metrics": metrics,
        "flags": flags,
        "adversarial": {
            "ir_regulated_upper_g4_ratio_max_min": 0.0,
            "eikonal_plus_disc_pole_recovery_pct": 0.0,
            "pure_h0_disc_eikonal_x4_positive": True,
            "higher_moment_c2_sensitivity": 0.0,
            "subquadratic_arc_c2_halfwidth": 0.0,
        },
        "tamper": tamper,
        "evidence_sha256": "a" * 64,
    }


def test_verdict_zero_import_ast():
    source = (ROOT / "verdict.py").read_text()
    tree = ast.parse(source, filename="verdict.py")
    forbidden_names = {
        "__import__", "open", "eval", "exec", "compile",
        "globals", "locals", "getattr", "setattr", "delattr", "vars",
    }
    assert not any(isinstance(node, (ast.Import, ast.ImportFrom)) for node in ast.walk(tree))
    used_names = {node.id for node in ast.walk(tree) if isinstance(node, ast.Name)}
    assert not (used_names & forbidden_names)


def test_independent_zero_target_import_ast():
    forbidden_roots = {
        "wave59_concept_b_4d_graviton_positivity",
        "physics",
        "audit",
    }
    forbidden_loaders = {"__import__", "import_module", "exec_module", "eval", "exec"}
    for path in sorted(ROOT.rglob("*.py")):
        tree = ast.parse(path.read_text(), filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    assert alias.name.split(".")[0] not in forbidden_roots
                    assert "wave59_concept_b" not in alias.name
            elif isinstance(node, ast.ImportFrom):
                assert node.level == 0
                mod = node.module or ""
                assert mod.split(".")[0] not in forbidden_roots
                assert "wave59_concept_b" not in mod
            elif isinstance(node, ast.Name):
                assert node.id not in forbidden_loaders
            elif isinstance(node, ast.Attribute):
                assert node.attr not in forbidden_loaders


def test_design_gate_matches_verdict():
    gate = parse_strict_json((ROOT / "design_gate.json").read_bytes())
    assert gate["schema_version"] == verdict.SCHEMA_VERSION
    assert gate["track"] == verdict.TRACK
    assert gate["baseline"] == verdict.BASELINE
    assert gate["target"]["verdict"] == verdict.TARGET_VERDICT
    assert tuple(gate["regulators"]) == verdict.REGULATORS
    assert set(gate["budget"]) == set(verdict.BUDGET_KEYS)
    assert all(v == 0 for v in gate["budget"].values())
    assert gate["minima"] == verdict.MIN_COUNTS
    assert gate["target"]["pytest_passed"] == verdict.TARGET_COUNTS["target_pytest_passed"]
    assert gate["target"]["files_per_copy"] == verdict.TARGET_COUNTS["target_files_per_copy"]
    assert gate["target"]["lean_theorems"] == verdict.TARGET_COUNTS["target_lean_theorems"]
    assert gate["target"]["pins"] == verdict.TARGET_COUNTS["target_pins_verified"]
    assert gate["target"]["pin_declarations"] == verdict.TARGET_COUNTS["target_pin_declarations"]
    assert gate["target"]["black_disc_controls"] == verdict.TARGET_COUNTS["black_disc_controls"]
    assert set(gate["ranges"]) == set(verdict.RANGES)
    for key, pair in gate["ranges"].items():
        assert tuple(pair) == verdict.RANGES[key]


def test_all_three_verdicts_and_immutability():
    doc = baseline_evidence()
    snapshot = deepcopy(doc)
    assert verdict.classify(doc)["verdict"] == verdict.CONFIRMED
    assert doc == snapshot

    amended_tamper = deepcopy(doc)
    amended_tamper["counts"]["tamper_rejected"] -= 1
    amended_tamper["counts"]["tamper_accepted"] = 1
    amended_tamper["tamper"][0]["accepted"] = True
    out = verdict.classify(amended_tamper)
    assert out["verdict"] == verdict.AMENDED
    assert "tamper:verdict:case_00" in out["details"]

    amended_scope = deepcopy(doc)
    amended_scope["flags"]["eikonal_disc_crossing_qualification"] = True
    assert verdict.classify(amended_scope)["verdict"] == verdict.AMENDED

    refuted_metric = deepcopy(doc)
    refuted_metric["metrics"]["vs_g4"] = 2.0
    out_ref = verdict.classify(refuted_metric)
    assert out_ref["verdict"] == verdict.REFUTED
    assert out_ref["reason"] == "scoped gates failed"
    assert "metric:vs_g4" in out_ref["details"]

    refuted_flag = deepcopy(doc)
    refuted_flag["flags"]["all_b_f0_obstruction_holds"] = False
    assert verdict.classify(refuted_flag)["verdict"] == verdict.REFUTED


@pytest.mark.parametrize(
    "path,value",
    [
        (("schema_version",), True),
        (("schema_version",), 2),
        (("track",), "OTHER"),
        (("baseline",), "0" * 40),
        (("target_verdict",), "WRONG"),
        (("regulators", 3), "R3"),
        (("evidence_sha256",), "g" * 64),
        (("evidence_sha256",), "a" * 63),
        (("budget", "paid_usd"), 1),
        (("budget", "spark"), True),
        (("budget", "cloud_gpu"), 1),
        (("budget", "paid_api"), 1),
        (("budget", "vbm_writes"), 1),
        (("counts", "audit_lean_axioms"), 1),
        (("counts", "audit_lean_warnings"), 1),
        (("counts", "target_lean_mutations_killed"), 28),
        (("counts", "audit_lean_mutations_killed"), 25),
        (("counts", "tamper_accepted"), 1),
        (("counts", "tamper_cases"), True),
        (("counts", "figures_rendered"), -1),
        (("metrics", "vs_g4"), float("nan")),
        (("metrics", "vs_g4"), float("inf")),
        (("metrics", "vs_g4"), float("-inf")),
        (("metrics", "vs_g4"), "2.404113806319"),
        (("metrics", "mp_kernel_max_error"), -1e-15),
        (("metrics", "cut_max_rel_error"), -1e-15),
        (("metrics", "cut_j0_optical_rel_error"), -1e-40),
        (("flags", "target_replay_pass"), 1),
        (("flags", "regulators_distinct"), "true"),
        (("flags", "upper_dual_ir_basis_qualification"), True),
        (("adversarial", "ir_regulated_upper_g4_ratio_max_min"), -0.1),
        (("adversarial", "eikonal_plus_disc_pole_recovery_pct"), 250.0),
        (("adversarial", "pure_h0_disc_eikonal_x4_positive"), 1),
        (("adversarial", "higher_moment_c2_sensitivity"), -1.0),
        (("adversarial", "subquadratic_arc_c2_halfwidth"), float("inf")),
        (("tamper", 0, "stage"), "unknown"),
        (("tamper", 0, "case"), "BadCase"),
        (("tamper", 0, "accepted"), 0),
        (("tamper", 1, "case"), "case_00"),
    ],
)
def test_invalid_evidence_fail_closed(path, value):
    doc = baseline_evidence()
    cursor = doc
    for key in path[:-1]:
        cursor = cursor[key]
    cursor[path[-1]] = value
    with pytest.raises(ValueError):
        verdict.evaluate(doc)
    res = verdict.classify(doc)
    assert res["verdict"] == verdict.REFUTED
    assert res["reason"] == "invalid evidence"


@pytest.mark.parametrize("extra", [False, True])
def test_shape_tamper_fail_closed(extra):
    doc = baseline_evidence()
    if extra:
        doc["metrics"]["extra_field"] = 0.0
    else:
        del doc["metrics"]["vs_g4"]
    res = verdict.classify(doc)
    assert res["verdict"] == verdict.REFUTED
    assert res["reason"] == "invalid evidence"


@pytest.mark.parametrize(
    "mutator",
    [
        lambda raw: raw.replace('"schema_version": 1', '"schema_version": 1, "schema_version": 1'),
        lambda raw: raw.replace('"higher_moment_c2_sensitivity": 0.0', '"higher_moment_c2_sensitivity": NaN'),
        lambda raw: raw.replace('"higher_moment_c2_sensitivity": 0.0', '"higher_moment_c2_sensitivity": Infinity'),
        lambda raw: raw[:-1],
    ],
)
def test_strict_json_parser_rejects_malformed(mutator):
    raw = json.dumps(baseline_evidence(), sort_keys=True)
    bad = mutator(raw)
    assert bad != raw
    with pytest.raises(ValueError):
        parse_strict_json(bad)
