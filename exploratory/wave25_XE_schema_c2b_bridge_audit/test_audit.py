"""Full verification, mutation, reference-spec, Lean, hygiene, and exhaustive leaf tamper tests for X-E-Schema-C2bBridge."""

from __future__ import annotations

import copy
import json
from pathlib import Path
import sys
import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import reference_spec as ref
import reproduce as rep
import verdict as v


def _load(name: str):
    return v.strict_json_loads((HERE / name).read_text(encoding="utf-8"))


def test_required_artifacts_exist_and_strict_rfc8259():
    for name in (
        "design_gate.json",
        "results.json",
        "handoff.json",
        "findings.tsv",
        "lean_status.json",
        "decisions.tsv",
        "report.md",
        "AuditLink4Bridge.lean",
    ):
        p = HERE / name
        assert p.is_file(), f"Missing artifact: {name}"
        if name.endswith(".json"):
            data = v.strict_json_loads(p.read_text(encoding="utf-8"))
            json.dumps(data, allow_nan=False)


def test_verdict_consistency_and_major_findings_reproduced():
    gate = v.load_gate()
    res = _load("results.json")
    h = _load("handoff.json")
    lean = _load("lean_status.json")

    recomp = v.compute_verdict(h["grades"], gate)
    assert h["verdict"] == recomp["verdict"] == "AUDIT_AMENDED_MAJOR"
    assert h["target_A_eschema_verdict"] == recomp["target_A_eschema_verdict"] == "AUDIT_AMENDED_MAJOR"
    assert h["target_B_c2b_gravity_verdict"] == recomp["target_B_c2b_gravity_verdict"] == "AUDIT_AMENDED_MAJOR"
    assert res["verdict_summary"]["verdict"] == h["verdict"]

    hm = h["headline_metrics"]
    assert hm["p1_target_A_own_pytest_pass"] is True
    assert hm["p1_target_B_own_pytest_pass"] is True
    assert hm["p1_target_A_mirror_missing_count"] == 6
    assert hm["p1_target_B_mirror_pycache_count"] >= 1

    # P2 reproducible semantic bypasses + positive controls
    assert hm["p2_bounded_window_violated_bypass"] is True
    assert hm["p2_quantity_abs_alpha_bypass"] is True
    assert hm["p2_separate_checks_false_exclusion"] is True
    assert res["P2_eschema_adversarial_semantics"]["P2E_future_sensitivity_noninterference_ok"] is True
    assert all(res["P2_eschema_adversarial_semantics"]["P2D_controls_rejected"].values())

    # P3 reproducible bugs + live C2b fail-closed wiring
    assert hm["p3_repulsive_alpha_fail_open_count"] == 5
    assert hm["p3_decimal28_boundary_false_exclusion"] is True
    assert hm["p3_unphysical_overlap_accepted"] is True
    assert hm["p3_live_c2b_877dc38_fail_closed"] is True

    # P4 cross-lane alignment gaps
    assert hm["p4_target_A_missing_axiverse_fa_slot"] is True
    assert hm["p4_missing_calcite_v3_construction_labels"] is True
    assert res["P4_cross_lane_contract_alignment"]["target_A_handoff_audit_has_dune_1p3e34_fix"] is True

    # P5 independent reference spec
    assert hm["p5_total_reference_vectors"] == 250
    assert hm["p5_interval_exact_matches"] == 125
    assert hm["p5_srg_positive_exact_matches"] == 100
    assert hm["p5_srg_nonpos_divergences"] == 25

    # P6 Lean 4.36.0 pure-Init
    assert lean["passed"] is True
    assert lean["warnings_count"] == 0
    assert lean["sorry_count"] == 0
    assert lean["native_decide_count"] == 0
    assert not lean["disallowed_axioms"]
    assert lean["theorem_count"] == 13
    assert hm["p6_lean_mutations_rejected"] == 5


def test_independent_reference_spec_edge_mutations():
    # Exact rational interval operator edge checks
    assert ref.eval_interval_exact({"lower": 0.1, "upper": 0.3}, "<", 0.2) == "unresolved"
    assert ref.eval_interval_exact({"lower": 0.0, "upper": 0.1}, "<", 0.2) == "satisfied"
    assert ref.eval_interval_exact({"lower": 0.2, "upper": 0.5}, "<", 0.2) == "violated"
    assert ref.eval_interval_exact({"lower": 38.7, "upper": 100.0}, "in", [38.6, 100.0]) == "satisfied"
    assert ref.eval_interval_exact({"lower": 200.0, "upper": 300.0}, "not_in", [38.6, 100.0]) == "satisfied"
    with pytest.raises(ValueError):
        ref.eval_interval_exact(True, "<", 1.0)
    with pytest.raises(ValueError):
        ref.eval_interval_exact(float("nan"), "<", 1.0)
    with pytest.raises(ValueError):
        ref.eval_interval_exact({"lower": 5.0, "upper": 1.0}, "<", 2.0)

    # Aggregate future-sensitivity non-interference
    c_base = [
        {
            "corridor_id": "proton_decay",
            "required": True,
            "applicability": "in_scope",
            "status": "compatible",
            "checks": [
                {"check_id": "sk", "purpose": "current_exclusion", "status": "compatible"},
                {"check_id": "hk", "purpose": "future_sensitivity", "status": "incompatible"},
            ],
        }
    ]
    assert ref.reference_aggregate_status(c_base) == ("survives_day0", [])


def _iter_leaves(obj, prefix=()):
    if isinstance(obj, dict):
        for k, val in obj.items():
            yield from _iter_leaves(val, prefix + (k,))
    elif isinstance(obj, list):
        for idx, val in enumerate(obj):
            yield from _iter_leaves(val, prefix + (idx,))
    else:
        yield prefix, obj


def _set_leaf(obj, path, value):
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = value


def test_exhaustive_handoff_leaf_tamper_detection():
    raw = (HERE / "handoff.json").read_text(encoding="utf-8")
    data = v.strict_json_loads(raw)
    leaves = list(_iter_leaves(data))
    assert len(leaves) >= 35
    for path, orig in leaves:
        tampered = copy.deepcopy(data)
        if isinstance(orig, bool):
            nv = not orig
        elif isinstance(orig, int):
            nv = orig + 1
        elif isinstance(orig, float):
            nv = (orig * 1.01) if abs(orig) > 1e-100 else 0.123456
        elif orig is None:
            nv = "TAMPERED"
        else:
            nv = str(orig) + "_TAMPERED"
        _set_leaf(tampered, path, nv)
        assert rep.canonical_json(tampered) != raw, f"Tamper escaped at {path}"


def test_hygiene_report_decisions_and_banned_token():
    banned = bytes((111, 114, 120)).decode("ascii")
    for p in HERE.rglob("*"):
        if not p.is_file() or p.suffix in (".pyc", ".png", ".pdf"):
            continue
        raw = p.read_bytes()
        for idx, b in enumerate(raw):
            assert not ((b < 32 and b not in (9, 10, 13)) or b == 127), f"Control byte {hex(b)} at {p.name}:{idx}"
        assert banned not in raw.decode("utf-8").casefold(), f"Banned token in {p.name}"

    for tsv_name in ("decisions.tsv", "findings.tsv"):
        rows = [r for r in (HERE / tsv_name).read_text(encoding="utf-8").splitlines() if r.strip()]
        assert len(rows) == len(set(rows)), f"Duplicate rows in {tsv_name}"

    rep_txt = (HERE / "report.md").read_text(encoding="utf-8")
    assert "## Honest Open Limits" in rep_txt
    assert "AUDIT_AMENDED_MAJOR" in rep_txt
    assert "VERIFIED_PASS" in rep_txt
    assert "MAJOR" in rep_txt
    assert "MINOR" in rep_txt
    assert "Certified" in rep_txt
