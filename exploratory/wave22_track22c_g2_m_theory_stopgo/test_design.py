import json
from pathlib import Path

from screen import verdict


def test_go_is_reachable_with_d_open():
    criteria = json.loads(Path(__file__).with_name("criteria.json").read_text())
    witness = criteria["reachability_erratum_33"]
    assert verdict([witness["synthetic_input"]], search_closed=True) == witness["expected"] == "GO"


def test_clauses_cannot_be_pooled_across_candidates():
    rows = [{"a": True, "b": False, "c": True}, {"a": False, "b": True, "c": True}]
    assert verdict(rows, search_closed=True) == "OPEN"


def test_bounded_stop_and_materially_incomplete_open():
    rows = [{"a": False, "b": False, "c": False}]
    assert verdict(rows, search_closed=True) == "STOP"
    assert verdict(rows, search_closed=False) == "OPEN"
