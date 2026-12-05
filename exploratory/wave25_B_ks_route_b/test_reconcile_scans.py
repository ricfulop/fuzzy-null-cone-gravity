"""Tests for the B1 and B2 scan reconciliation against the census (lane B3).

Offline. The headline tests pin the counts. The mutation tests change a copy of an input and
require the reconciliation to move. The tamper test changes a copy of the committed output and
requires the check to fail.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

import census_stage0 as cs
import reconcile_scans as rc
import replay_b2_stage1 as rb

HERE = Path(rc.HERE)


def _committed() -> dict:
    return rb._strict_load(str(HERE / "scan_reconciliation.json"))


def _partial_keys(doc) -> list:
    return [(p["h11"], p["h21"]) for p in doc["b1"]["pairs_partially_scanned"]]


# ---- pinned inputs ------------------------------------------------------------------


def test_pinned_inputs_match_their_pins():
    assert rb.sha256_file(rc.B1_TABLE) == rc.B1_TABLE_SHA256
    assert rb.sha256_file(rc.B2_EXPORT) == rb.EXPECTED_INPUT_SHA256
    assert rb.git_blob_sha1(rc.B2_EXPORT) == rb.EXPECTED_GIT_BLOB


def test_primary_window_matches_the_census_and_the_gate():
    assert rc.PRIMARY_WINDOW == cs.PRIMARY_WINDOW


# ---- headline numbers -----------------------------------------------------------------


def test_b1_headline_counts():
    b1 = rc.build()["b1"]
    assert (b1["rows"], b1["pairs"], b1["favorable_true"]) == (164, 38, 84)
    assert b1["h21_values"] == [2, 3, 4]
    assert b1["pairs_absent_from_census"] == []
    assert b1["census_rows_at_its_pairs"] == 225
    assert b1["pairs_fully_scanned"] == 33
    assert [(p["h11"], p["h21"], p["scanned"], p["census_rows"]) for p in b1["pairs_partially_scanned"]] == [
        (52, 4, 15, 35), (56, 4, 15, 17), (58, 4, 14, 39), (69, 3, 15, 18), (75, 3, 15, 26)]
    assert b1["rows_off_benchmark_L"] == []
    assert b1["rows_inside_primary_window"] == 164


def test_universe_coverage_and_the_absent_h21_4_block():
    u = rc.build()["universe"]
    assert (u["pairs"], u["rows"]) == (59, 715)
    assert (u["b1_pairs_inside"], u["b1_rows_inside"]) == (38, 164)
    assert u["b1_pairs_outside"] == []
    absent = u["pairs_absent_from_b1"]
    assert len(absent) == 21
    assert all(h21 == 4 for _, h21, _ in absent)
    assert sum(rows for _, _, rows in absent) == 490
    assert [60, 4, 31] in absent and [61, 4, 11] in absent


def test_b2_scan_against_the_census():
    b2 = rc.build()["b2"]
    assert len(b2["polytopes"]) == 9
    assert [(p["h11"], p["h21"], p["scanned"], p["census_rows"], p["present_in_b1"]) for p in b2["pairs"]] == [
        (60, 4, 4, 31, False), (61, 4, 4, 11, False), (69, 3, 1, 18, True)]
    assert b2["champions_found"] == ["ks_h60_4_a4c5f7b3b568", "ks_h61_4_2f7f7313ad51"]
    assert b2["census_rows_at_its_pairs"] == 60
    assert b2["rows_outside_b1_pairs"] == 8
    assert all(p["L_matches_benchmark"] for p in b2["polytopes"])
    assert all(p["L_convention_assumes_h21_plus_0"] for p in b2["polytopes"])


def test_primary_window_coverage_bounds():
    w = rc.build()["primary_window"]
    assert (w["census_rows"], w["census_pairs"]) == (6472, 265)
    assert (w["b1_rows"], w["b2_rows"]) == (164, 9)
    assert (w["distinct_scanned_lower"], w["distinct_scanned_upper"]) == (172, 173)


# ---- mutation tests --------------------------------------------------------------------


def test_mutation_dropping_a_b1_row_moves_the_count():
    rows = rc.read_b1_rows()[1:]
    doc = rc.build(b1_rows=rows)
    assert doc["b1"]["rows"] == 163
    assert doc["primary_window"]["b1_rows"] == 163
    assert doc != rc.build()


def test_mutation_moving_a_census_row_changes_the_partial_list():
    census = dict(rc.read_census_table())
    census[(52, 4)] += 1
    doc = rc.build(census=census)
    assert (52, 4) in _partial_keys(doc)
    entry = [p for p in doc["b1"]["pairs_partially_scanned"] if (p["h11"], p["h21"]) == (52, 4)][0]
    assert entry["census_rows"] == 36


def test_mutation_giving_b1_a_row_at_the_champion_pair_closes_the_gap():
    base = rc.read_b1_rows()
    extra = dict(base[0], polytope_id="MUT_60_4", h11="60", h21="4", L_budget="33")
    doc = rc.build(b1_rows=base + [extra])
    assert doc["b2"]["rows_outside_b1_pairs"] == 4  # only the (61, 4) rows remain outside
    present = [p["present_in_b1"] for p in doc["b2"]["pairs"] if (p["h11"], p["h21"]) == (60, 4)]
    assert present == [True]


def test_mutation_changing_a_b1_L_is_flagged():
    rows = copy.deepcopy(rc.read_b1_rows())
    rows[0]["L_budget"] = "34"
    doc = rc.build(b1_rows=rows)
    assert doc["b1"]["rows_off_benchmark_L"] == [rows[0]["polytope_id"]]


def test_mutation_changing_a_b2_L_is_flagged():
    polys = copy.deepcopy(rc.read_b2_polytopes())
    polys[0]["L_budget"] = "34"
    doc = rc.build(b2_polys=polys)
    entry = next(e for e in doc["b2"]["polytopes"] if e["id"] == polys[0]["id"])
    assert entry["L_matches_benchmark"] is False


# ---- committed output: reproducible, strict, tamper-evident -----------------------------


def test_committed_reconciliation_recomputes_from_its_inputs():
    assert rc.verify() == []


def test_build_is_reproducible_byte_for_byte(tmp_path):
    out = tmp_path / "scan_reconciliation.json"
    rc.write(str(out))
    assert out.read_bytes() == (HERE / "scan_reconciliation.json").read_bytes()


def test_committed_reconciliation_is_strict_json_with_its_schema():
    assert _committed()["schema"] == "wave25_B_scan_reconciliation/1"


def test_tampering_the_committed_output_is_detected(tmp_path):
    doc = _committed()
    doc["b1"]["rows"] = 165
    path = tmp_path / "tampered.json"
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(doc, handle, indent=1, sort_keys=True, allow_nan=False)
    assert rc.verify(str(path)) != []


# ---- the frozen B1 caps reproduce the B1 scan ---------------------------------------------


def _b1_counts() -> dict:
    counts: dict = {}
    for row in rc.read_b1_rows():
        key = (int(row["h11"]), int(row["h21"]))
        counts[key] = counts.get(key, 0) + 1
    return counts


def test_frozen_b1_caps_reproduce_the_b1_scan():
    predicted = rc.predict_b1_counts(rc.read_census_table())
    assert predicted == _b1_counts()
    assert sum(predicted.values()) == 164
    assert rc.build()["b1"]["frozen_caps"]["mismatched_pairs"] == []


def test_mutation_a_tighter_cap_breaks_the_reproduction():
    census = rc.read_census_table()
    counts = _b1_counts()
    assert rc.predict_b1_counts(census, pair_cap=14) != counts
    assert rc.predict_b1_counts(census, h21_cap=79) != counts


# ---- the Lefschetz split beside the benchmark L (audit X07) ----------------------------


def _b2_entry(doc: dict, pid: str) -> dict:
    return next(e for e in doc["b2"]["polytopes"] if e["id"] == pid)


def test_b2_entries_carry_the_sourced_split_beside_the_benchmark():
    doc = rc.build()
    champion = _b2_entry(doc, "ks_h60_4_a4c5f7b3b568")
    assert (champion["L_budget"], champion["h21_plus_exact"], champion["L_true_exact"]) == ("33", 1, "32")
    second = _b2_entry(doc, "ks_h61_4_2f7f7313ad51")
    assert second["L_budget"] == "67/2"
    assert (second["h21_plus_exact"], second["h21_plus_lower_bound"], second["L_true_upper_bound"]) == (
        None, 2, "63/2")
    assert all(e["L_true_upper_bound"] is not None for e in doc["b2"]["polytopes"])


def test_b1_rows_record_no_split():
    doc = rc.build()
    assert doc["b1"]["L_split"]["h21_plus_column_in_b1_table"] is False
    assert doc["b1"]["L_split"]["rows_with_h21_plus_recorded"] == 0


def test_the_split_follows_the_handoff():
    handoff = copy.deepcopy(rb._strict_load(rb.HANDOFF))
    handoff["b1_orientifold_updates"]["ks_h60_4_a4c5f7b3b568"]["h21_plus_B1_sign_flip"] = 0
    doc = rc.build(handoff=handoff)
    assert _b2_entry(doc, "ks_h60_4_a4c5f7b3b568")["L_true_exact"] == "33"


def test_the_handoff_pin_is_recorded_and_matches():
    assert rc.build()["inputs"]["b2_handoff"]["pin_matches"] is True


# ---- scope beside the split (board #818) and strict input readers (board #765) ----------


def test_b2_entries_carry_the_scope_beside_the_split():
    doc = rc.build()
    champion = _b2_entry(doc, "ks_h60_4_a4c5f7b3b568")
    assert "h21_plus = 0 benchmark" in champion["L_scope"]
    assert "L_true = 32 at h21_plus = 1" in champion["L_scope"]
    assert champion["all_even_net_margin_at_benchmark"] == "73/4"
    assert champion["all_even_net_margin_at_L_true"] == "69/4"
    assert champion["handoff_lcs_status"] == "NON_LCS_psi0_projected_out"
    assert "not an LCS-admissible PFV result" in champion["net_margin_scope"]
    second = _b2_entry(doc, "ks_h61_4_2f7f7313ad51")
    assert "L_true <= 63/2 from h21_plus >= 2" in second["L_scope"]
    assert second["handoff_lcs_status"] is None
    assert second["handoff_sign_flip_status"] == "OBSTRUCTED_all_13_hit_O5_curves"
    assert second["all_even_net_margin_at_benchmark"] == "91/4"
    assert second["all_even_net_margin_at_L_true"] is None
    assert second["net_margin_scope"] is None


def test_the_scope_follows_the_handoff_status():
    handoff = copy.deepcopy(rb._strict_load(rb.HANDOFF))
    handoff["b1_orientifold_updates"]["ks_h60_4_a4c5f7b3b568"]["moritz_eq465_lcs_status"] = "LCS_CERTIFIED_MUTANT"
    entry = _b2_entry(rc.build(handoff=handoff), "ks_h60_4_a4c5f7b3b568")
    assert entry["handoff_lcs_status"] == "LCS_CERTIFIED_MUTANT"
    assert "the sign flip is LCS_CERTIFIED_MUTANT" in entry["net_margin_scope"]


def test_handoff_promotion_rows_agree_with_the_export_benchmark():
    rows = [e["handoff_row_L_benchmark_equals_L_budget"] for e in rc.build()["b2"]["polytopes"]]
    assert sum(1 for r in rows if r is not None) == 6
    assert all(r is True for r in rows if r is not None)


def test_input_readers_refuse_non_rfc8259_constants(tmp_path):
    path = tmp_path / "nan_constant.json"
    path.write_text('{"pairs": [], "polytopes": [], "x": NaN}', encoding="utf-8")
    with pytest.raises(ValueError):
        rc.read_census_table(str(path))
    with pytest.raises(ValueError):
        rc.read_b2_polytopes(str(path))
