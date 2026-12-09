"""Frozen Task-0 tests of the W47-XEIKONAL design gate and verdict reducer."""
from __future__ import annotations

import copy
import importlib.util
import json
import math
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parents[1]
GATE_PATH = LANE / "design_gate.json"


def _load_verdict_module():
    spec = importlib.util.spec_from_file_location("w47_xeikonal_verdict", LANE / "verdict.py")
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


V = _load_verdict_module()


def _reject(token):
    raise ValueError(token)


@pytest.fixture(scope="module")
def gate():
    return json.loads(GATE_PATH.read_text(encoding="utf-8"), parse_constant=_reject)


def _clean_inputs(gate):
    return {
        "schema_version": V.INPUT_SCHEMA,
        "audited_final_commit": gate["audited"]["final_commit"],
        "scope_invariants": {k: True for k in gate["scope_invariants"]},
        "refute_triggers": {k: False for k in gate["triggers"]["refute"]},
        "amend_triggers": {k: False for k in gate["triggers"]["amend"]},
        "notes": {k: False for k in gate["triggers"]["notes"]},
    }


def test_gate_is_strict_json_and_names_audited_commits(gate):
    assert gate["track_id"] == "W47-XEIKONAL"
    assert gate["verdict_rules"]["outcomes"] == ["VERIFIED_PASS", "AMENDED", "REFUTED"]
    aud = gate["audited"]
    assert aud["track_id"] == "W46-EIKONAL-BRIDGE"
    assert aud["task0_freeze_commit"].startswith("6994be7c")
    assert aud["final_commit"].startswith("f84ba1e7")
    assert aud["merged_main_commit"].startswith("56500fcf")
    assert aud["author_base_commit"].startswith("a3877c2a")
    assert gate["git_baseline"]["base_commit"] == aud["merged_main_commit"]
    assert aud["expected_counts"] == {
        "lane_files": 31, "mirror_files": 31, "pytest_passed": 34, "lean_theorems": 38, "lean_mutations": 20,
    }
    assert aud["committed_verdict"] == "EIKONAL_UNITARY_BRIDGE_VERIFIED"
    assert len(gate["git_baseline"]["quarantined_non_ancestors"]) == 3
    json.dumps(gate, allow_nan=False)


def test_gate_trigger_families_are_disjoint_and_prefixed(gate):
    t = gate["triggers"]
    assert all(k.startswith("R.") for k in t["refute"])
    assert all(k.startswith("A.") for k in t["amend"])
    assert all(k.startswith("N.") for k in t["notes"])
    assert all(k.startswith("S.") for k in gate["scope_invariants"])
    assert set(t["refute"]) == {"R.custody_breach", "R.replay_breach", "R.frozen_verdict_flip"}
    assert len(t["amend"]) == 8 and len(t["notes"]) == 8 and len(gate["scope_invariants"]) == 8


def test_gate_input_sets_and_repairs_are_pinned(gate):
    assert set(gate["input_sets"]) == {"F1", "F2", "F3", "F4"}
    assert "F1, F2 or F3" in gate["triggers"]["refute"]["R.frozen_verdict_flip"]
    assert "F4" in gate["triggers"]["amend"]["A.ceiling_horizon_conditional_bridge"]
    rep = gate["repair_rule"]["prefactor_replacements"]
    assert set(rep) == {"gpsi_12", "gpsi_32", "gg_to_psi_pm", "psipsi_pp", "psipsi_pm"}
    assert "sign -1" in rep["gg_to_psi_pm"]
    assert gate["repair_rule"]["no_other_repairs"] is True


def test_gate_dense_grid_and_ceiling_are_finite(gate):
    dense = gate["probes"]["P2_dense"]
    b = dense["b_over_Rs"]
    assert b[0] == 1.0 and b[1] == 1.001 and b[2] == 1.01 and b[-1] == 10.0
    assert b == sorted(b) and len(set(b)) == len(b)
    assert dense["rungs_GeV"] == [3.29e15, 1e16, 1e17, 4.01e17]
    p3 = gate["probes"]["P3_tightened_ceiling"]
    assert abs(p3["lambda_SM48_GeV"] / gate["units_and_conventions"]["M_P_GeV"] - p3["lambda_SM48_over_M_P"]) < 1e-12
    assert all(math.isfinite(x) for x in b + dense["rungs_GeV"])


def test_all_false_is_verified_pass(gate):
    out = V.evaluate(_clean_inputs(gate), gate)
    assert out["verdict"] == "VERIFIED_PASS"
    assert out["refute_triggers_fired"] == [] and out["amend_triggers_fired"] == []


@pytest.mark.parametrize("which", ["R.custody_breach", "R.replay_breach", "R.frozen_verdict_flip"])
def test_any_refute_trigger_refutes(gate, which):
    inp = _clean_inputs(gate)
    inp["refute_triggers"][which] = True
    out = V.evaluate(inp, gate)
    assert out["verdict"] == "REFUTED" and out["refute_triggers_fired"] == [which]


def test_each_amend_trigger_alone_amends(gate):
    for key in gate["triggers"]["amend"]:
        inp = _clean_inputs(gate)
        inp["amend_triggers"][key] = True
        out = V.evaluate(inp, gate)
        assert out["verdict"] == "AMENDED", key
        assert out["amend_triggers_fired"] == [key]


def test_refute_dominates_amend(gate):
    inp = _clean_inputs(gate)
    for key in inp["amend_triggers"]:
        inp["amend_triggers"][key] = True
    inp["refute_triggers"]["R.replay_breach"] = True
    assert V.evaluate(inp, gate)["verdict"] == "REFUTED"


def test_notes_never_change_verdict(gate):
    inp = _clean_inputs(gate)
    for key in inp["notes"]:
        inp["notes"][key] = True
    out = V.evaluate(inp, gate)
    assert out["verdict"] == "VERIFIED_PASS"
    assert out["notes_raised"] == sorted(gate["triggers"]["notes"])


@pytest.mark.parametrize("section", ["scope_invariants", "refute_triggers", "amend_triggers", "notes"])
def test_missing_or_extra_key_raises(gate, section):
    inp = _clean_inputs(gate)
    first = sorted(inp[section])[0]
    del inp[section][first]
    with pytest.raises(V.IncompleteAuditError):
        V.evaluate(inp, gate)
    inp = _clean_inputs(gate)
    inp[section]["X.unlisted"] = False
    with pytest.raises(V.IncompleteAuditError):
        V.evaluate(inp, gate)


@pytest.mark.parametrize("bad", [1, 0, None, "true", 1.0])
def test_non_boolean_values_raise(gate, bad):
    inp = _clean_inputs(gate)
    inp["refute_triggers"]["R.replay_breach"] = bad
    with pytest.raises(V.IncompleteAuditError):
        V.evaluate(inp, gate)


def test_failed_scope_invariant_emits_no_verdict(gate):
    for key in gate["scope_invariants"]:
        inp = _clean_inputs(gate)
        inp["scope_invariants"][key] = False
        with pytest.raises(V.IncompleteAuditError):
            V.evaluate(inp, gate)


def test_wrong_commit_or_schema_raises(gate):
    inp = _clean_inputs(gate)
    inp["audited_final_commit"] = "0" * 40
    with pytest.raises(V.IncompleteAuditError):
        V.evaluate(inp, gate)
    inp = _clean_inputs(gate)
    inp["schema_version"] = "other"
    with pytest.raises(V.IncompleteAuditError):
        V.evaluate(inp, gate)
    inp = _clean_inputs(gate)
    inp["extra_top"] = {}
    with pytest.raises(V.IncompleteAuditError):
        V.evaluate(inp, gate)


def test_gate_outcome_tampering_is_rejected(gate):
    g = copy.deepcopy(gate)
    g["verdict_rules"]["outcomes"] = ["VERIFIED_PASS", "REFUTED"]
    with pytest.raises(V.IncompleteAuditError):
        V.evaluate(_clean_inputs(gate), g)


def test_reducer_is_deterministic_and_strict_json(gate, tmp_path):
    inp = _clean_inputs(gate)
    inp["amend_triggers"]["A.report_number_mismatch"] = True
    a = V.dump_strict_json(V.evaluate(inp, gate))
    b = V.dump_strict_json(V.evaluate(copy.deepcopy(inp), gate))
    assert a == b
    p = tmp_path / "in.json"
    p.write_text('{"x": NaN}', encoding="utf-8")
    with pytest.raises(ValueError):
        V.load_strict_json(p)
