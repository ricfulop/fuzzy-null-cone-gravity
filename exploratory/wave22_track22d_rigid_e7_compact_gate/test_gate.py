"""Design-gate tests (Task 0): reachability of every verdict label on synthetic inputs
(erratum 33) and integrity of the frozen gate files. Run:
    pytest -p no:cacheprovider -W error -v
"""
from __future__ import annotations

import csv
import json
import shutil
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import verdict as V  # noqa: E402


@pytest.fixture(scope="session", autouse=True)
def _clean_bytecode():
    yield
    for p in HERE.rglob("__pycache__"):
        shutil.rmtree(p, ignore_errors=True)
    for p in HERE.rglob("*.pyc"):
        p.unlink(missing_ok=True)


def all_pass():
    d = {k: "PASS" for k in V.ALL_CHECKS}
    d[V.Z4_CHECK] = "EXACT"
    return d


# ------------------------------------------------------------------ reachability (erratum 33)
def test_reachability_tier_a_pass():
    assert V.lift_verdict(all_pass())[0] == "TIER-A-PASS"


def test_reachability_tier_a_conditional():
    d = all_pass()
    d["C08_shifted_quantization"] = "OPEN"
    d[V.Z4_CHECK] = "CONDITIONAL"
    d[V.GAUGE_CHECK] = "OPEN"
    lab, cond, _ = V.lift_verdict(d)
    assert lab == "TIER-A-CONDITIONAL"
    assert cond == ["C08_shifted_quantization", V.Z4_CHECK, V.GAUGE_CHECK]


def test_reachability_stop():
    d = all_pass()
    d["C08_shifted_quantization"] = "FAIL"
    assert V.lift_verdict(d)[0] == "STOP"
    assert V.lift_verdict(all_pass(), charge_rule_pass=False)[0] == "STOP"
    d = all_pass()
    d[V.Z4_CHECK] = "BROKEN"
    assert V.lift_verdict(d)[2] == [V.Z4_CHECK]


def test_reachability_open():
    d = all_pass()
    d["C04_Y4_smooth"] = "OPEN"
    lab, cond, _ = V.lift_verdict(d)
    assert lab == "OPEN" and cond == ["C04_Y4_smooth"]


def test_stop_dominates_open():
    d = all_pass()
    d["C04_Y4_smooth"] = "OPEN"
    d["C07_ND3_nonneg_integer"] = "FAIL"
    assert V.lift_verdict(d)[0] == "STOP"


def test_illegal_status_rejected():
    d = all_pass()
    d["C01_base_lift_smooth"] = "MAYBE"
    with pytest.raises(ValueError):
        V.lift_verdict(d)


def test_coset_best_over_lifts():
    per = {"L1": ("STOP", [], ["x"]), "L2": ("TIER-A-CONDITIONAL", ["y"], []), "L3": ("OPEN", ["z"], [])}
    assert V.coset_verdict(per) == ("TIER-A-CONDITIONAL", "L2")
    per = {k: ("STOP", [], ["x"]) for k in ("L1", "L2", "L3")}
    assert V.coset_verdict(per)[0] == "STOP"


def test_c2_all_labels():
    assert V.c2_verdict(True, "PASS", "ALL_LIFTED_COMPUTED") == "PASS"
    assert V.c2_verdict(True, "PASS", "CERTIFIED_MASSLESS") == "FAIL"
    assert V.c2_verdict(True, "OPEN", "UNDETERMINED") == "OPEN"
    assert V.c2_verdict(False, "PASS", "ALL_LIFTED_COMPUTED") == "FAIL"


def test_second_strike_and_recommendation():
    assert V.second_strike(["STOP", "STOP"]) is True
    assert V.second_strike(["STOP", "TIER-A-CONDITIONAL"]) is False
    assert V.second_strike(["STOP", "STOP"], ["OPEN"]) is False
    assert V.second_strike([]) is False
    assert V.recommendation(["STOP", "STOP"]) == "KILL"
    assert V.recommendation(["TIER-A-PASS", "STOP"]) == "PASS"
    assert V.recommendation(["TIER-A-CONDITIONAL", "STOP"]) == "HOLD"


def test_z4_all_labels():
    assert V.z4_verdict(True, True, [], True) == "EXACT"
    assert V.z4_verdict(True, True, [], False) == "CONDITIONAL"
    assert V.z4_verdict(True, False, [], False) == "OPEN"
    assert V.z4_verdict(True, True, [2], True) == "BROKEN"
    assert V.z4_verdict(True, True, [1], True) == "BROKEN"
    assert V.z4_verdict(True, True, [4, 8], True) == "EXACT"


def test_mu_window_all_labels():
    assert V.mu_window_verdict(30.0, 30.0) == "IN-WINDOW-EXACT"
    assert V.mu_window_verdict(50.0, 300.0) == "ABOVE-WINDOW"
    assert V.mu_window_verdict(1.0, 10.0) == "BELOW-WINDOW"
    assert V.mu_window_verdict(5.15, 311.97) == "BRACKET-OVERLAPS-WINDOW"


# ------------------------------------------------------------------ gate file integrity
def test_decisions_tsv_rows_unique():
    with (HERE / "decisions.tsv").open(encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    header, body = rows[0], rows[1:]
    assert header == ["id", "section", "item", "frozen_value", "source", "status"]
    assert all(len(r) == 6 for r in body)
    ids = [r[0] for r in body]
    assert len(ids) == len(set(ids))
    assert len({tuple(r) for r in body}) == len(body)


def test_design_gate_json_strict_and_consistent():
    txt = (HERE / "design_gate.json").read_text(encoding="utf-8")
    g = json.loads(txt, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
    assert g["base_commit"] == "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
    assert g["lift_class"]["primary"] == "L1"
    assert set(g["lift_class"]["lifts"]) == {"L1", "L2", "L3"}
    assert g["checks"]["C07_ND3_nonneg_integer"]["frozen_half_squares"] == {"P0": 32, "B45": 45, "C45": 45}
    assert g["verdict_rules"]["V007_mu_window"] == [22.39, 41.7]
    assert g["conditional_falsifier_tests_added"] == 0
    for lab in V.LABELS:
        assert lab in g["reachability"]
