"""Tests for the cross-check, the handoff tamper checks, the Lean status, and the lane hygiene.

Offline. Mutation tests change a copy of the table or of the handoff and require
the check to fail. The headline test pins the numbers committed in this lane.
"""

from __future__ import annotations

import copy
import json
import os
from pathlib import Path

import numpy as np
import pytest

import census_stage0 as cs
import crosscheck_external as xc
import handoff as hf

HERE = Path(cs.HERE)


def _load(path) -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle)


def _committed_table() -> np.ndarray:
    return cs.table_from_pairs(_load(HERE / "census_hodge_pairs.json"))


def _committed_rows():
    return xc.read_alltoric(xc.ALLTORIC)


def _failed(checks) -> set:
    return {c["name"] for c in checks if not c["pass"]}


# ---- external cross-check ------------------------------------------------------------


def test_pinned_external_inputs_have_their_sha256():
    assert xc.sha256_file(xc.ALLTORIC) == xc.ALLTORIC_SHA256
    assert xc.sha256_file(xc.X23G) == xc.X23G_SHA256


def test_published_list_has_30108_rows_and_the_expected_header():
    rows, header = _committed_rows()
    assert len(rows) == 30108
    assert header == ["#spec=30108"]


def test_committed_cross_check_passes_every_check():
    doc = _load(HERE / "crosscheck_external.json")
    assert doc["decision"] == "PASS"
    assert all(c["pass"] for c in doc["checks"])
    assert len(doc["checks"]) == 13


def test_census_pair_set_equals_the_published_list():
    rows, _ = _committed_rows()
    census = xc.census_pairs(_committed_table())
    published = {(a, b) for a, b, _ in rows}
    assert census == published
    assert len(census) == 30108


def test_tail_counts_are_exact_on_a_toy_table():
    table = np.zeros((cs.SIDE, cs.SIDE), dtype=np.int64)
    table[2, 277] = 1  # gap 275, h11 = 2: included
    table[2, 276] = 1  # gap 274: excluded
    table[1, 300] = 1  # h11 = 1: excluded
    table[3, 400] = 5  # gap 397, h11 = 3: included with five rows
    tail = xc.tail_counts(table, min_h11=2, min_gap=275)
    assert tail == {"distinct_pairs": 2, "rows": 6}


def test_mutation_dropping_the_seed_pair_breaks_the_set_equality():
    table = _committed_table().copy()
    table[93, 5] = 0
    rows, header = _committed_rows()
    doc = xc.build_document(table, rows, header, _load(xc.X23G))
    assert doc["decision"] == "HOLD"
    assert "published_list_pair_set_equal" in _failed(doc["checks"])


def test_mutation_adding_a_witness_row_breaks_the_tail_polytope_count():
    table = _committed_table().copy()
    table[11, 491] += 1  # the witness pair gains a row, so the tail count is 430, not 429
    rows, header = _committed_rows()
    doc = xc.build_document(table, rows, header, _load(xc.X23G))
    assert "x23g_tail_polytope_rows" in _failed(doc["checks"])


def test_mutation_changing_a_23g_pin_is_detected():
    rows, header = _committed_rows()
    x23g = copy.deepcopy(_load(xc.X23G))
    x23g["hodge_pairs"] = 113
    doc = xc.build_document(_committed_table(), rows, header, x23g)
    assert "x23g_record_matches_pins" in _failed(doc["checks"])


def test_mutation_breaking_a_chi_identity_is_detected():
    rows, header = _committed_rows()
    rows = list(rows)
    a, b, c = rows[0]
    rows[0] = (a, b, c + 2)
    doc = xc.build_document(_committed_table(), rows, header, _load(xc.X23G))
    assert "published_chi_equals_2_h11_minus_h12" in _failed(doc["checks"])


def test_mutation_dropping_a_board_cgi_row_is_detected():
    table = _committed_table().copy()
    table[45, 3] = 1  # board post 63 needs two rows at (45, 3)
    rows, header = _committed_rows()
    doc = xc.build_document(table, rows, header, _load(xc.X23G))
    assert "board_cgi_probe_rows_45_3" in _failed(doc["checks"])


def test_mutation_dropping_a_cohort_pair_is_detected():
    table = _committed_table().copy()
    table[69, 3] = 0
    rows, header = _committed_rows()
    doc = xc.build_document(table, rows, header, _load(xc.X23G))
    assert "route_b_cohort_rows_69_3" in _failed(doc["checks"])


# ---- headline numbers of this lane ----------------------------------------------------


def test_headline_numbers_are_the_committed_ones():
    doc = _load(HERE / "census_stage0.json")
    assert doc["decision"] == "PASS"
    assert doc["total_rows"] == 473800776
    assert doc["checks"]["C1_distinct_hodge_pairs"]["observed"] == 30108
    assert doc["checks"]["C2_positive_control_seed_93_5"]["observed_rows"] == 133
    assert doc["checks"]["C3_positive_control_mirror_quintic"]["observed_rows"] == {"(101,1)": 1, "(1,101)": 1}
    primary = doc["windows"]["primary"]
    assert (primary["h11_min"], primary["h12_max"]) == (2, 5)
    assert primary["rows"] == 6472
    assert primary["distinct_pairs"] == 265
    assert primary["parity"]["odd_sum_rows"] == 622


def test_committed_census_pairs_sum_to_the_catalogue_total():
    pairs = _load(HERE / "census_hodge_pairs.json")["pairs"]
    assert sum(p[2] for p in pairs) == 473800776
    assert len(pairs) == 30108


# ---- handoff tamper checks -------------------------------------------------------------


def test_handoff_verifies_as_committed():
    assert hf.verify() == []


def test_build_is_reproducible_byte_for_byte(tmp_path):
    out = tmp_path / "wave25_B_handoff.json"
    hf.build(str(out))
    assert out.read_bytes() == (HERE / "wave25_B_handoff.json").read_bytes()


def _tampered(tmp_path, mutate) -> list:
    doc = _load(HERE / "wave25_B_handoff.json")
    mutate(doc)
    path = tmp_path / "tampered.json"
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(doc, handle, indent=1, allow_nan=False)
    return hf.verify(str(path))


def test_tampering_total_rows_in_the_handoff_is_detected(tmp_path):
    problems = _tampered(tmp_path, lambda d: d["headline"].__setitem__("total_rows", 473800775))
    assert any("headline fields differ" in p and "total_rows" in p for p in problems)


def test_tampering_the_primary_window_is_detected(tmp_path):
    problems = _tampered(tmp_path, lambda d: d["headline"]["primary_window"].__setitem__("rows", 6473))
    assert any("primary_window" in p for p in problems)


def test_tampering_the_replay_decision_is_detected(tmp_path):
    problems = _tampered(tmp_path, lambda d: d["headline"].__setitem__("b2_replay_checks_failed", 1))
    assert any("b2_replay_checks_failed" in p for p in problems)


def test_tampering_a_pinned_sha256_is_detected(tmp_path):
    def flip(doc):
        digest = doc["pinned_sha256"]["census_stage0.json"]
        doc["pinned_sha256"]["census_stage0.json"] = ("0" if digest[0] != "0" else "1") + digest[1:]

    problems = _tampered(tmp_path, flip)
    assert problems == ["sha256 changed: census_stage0.json"]


def test_dropping_a_pinned_file_from_the_handoff_is_detected(tmp_path):
    problems = _tampered(tmp_path, lambda d: d["pinned_sha256"].pop("inputs/alltoric.spec.gz"))
    assert "pinned file list differs from PINNED_FILES" in problems


# ---- Lean and gate ---------------------------------------------------------------------


def test_lean_status_is_committed_and_green():
    status = _load(HERE / "lean" / "lean_status.json")
    assert status["checks"]["compiles"] is True
    assert status["checks"]["no_sorry"] is True
    assert status["checks"]["no_native_decide"] is True
    assert status["checks"]["no_warning_text"] is True
    assert status["checks"]["axioms_subset"] is True
    assert status["mutants_killed"] == 3 == len(status["mutants"])
    assert status["checks"]["axioms_cover_all_theorems"] is True
    assert len(status["theorems"]) == 5 and set(status["axioms"]) == set(status["theorems"])
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for name, axioms in status["axioms"].items():
        assert set(axioms) <= allowed, name


def test_lean_source_has_no_sorry_or_native_decide():
    text = (HERE / "lean" / "FiCapArithmetic.lean").read_text(encoding="utf-8")
    assert "sorry" not in text
    assert "native_decide" not in text


def test_decision_log_rows_are_unique():
    lines = (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    header, rows = lines[0].split("\t"), [ln.split("\t") for ln in lines[1:] if ln.strip()]
    assert header[0] == "id"
    ids = [r[0] for r in rows]
    assert len(ids) == len(set(ids))
    assert all(len(r) == len(header) for r in rows)


def test_gate_amendments_do_not_change_thresholds():
    gate = _load(HERE / "design_gate.json")
    assert gate["status"] == "FROZEN_BEFORE_ANY_SWEEP"
    assert all(a["threshold_changed"] is False for a in gate["gate_amendments"])
    assert [a["id"] for a in gate["gate_amendments"]] == ["A1", "A2", "A3"]
    assert gate["primary_window"]["h12_max"] == 5
    assert gate["primary_window"]["h11_min"] == 2


def test_census_gate_constant_matches_the_catalogue_total():
    assert cs.KS_TOTAL_ROWS == 473800776
