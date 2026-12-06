"""Tests for the B1 and B2 scan reconciliation against the census (lane B3).

Offline. The headline tests pin the counts. The mutation tests change a copy of an input and
require the reconciliation to move. The tamper test changes a copy of the committed output and
requires the check to fail.
"""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import pytest

import census_stage0 as cs
import reconcile_scans as rc
import replay_b2_stage1 as rb
import strict_json as sj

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


# ---- prism's B1 v2 handoff against the census and the B1 table (board #968) --------------


def _b1v2(doc: dict, pid: str) -> dict:
    return next(e for e in doc["b1_v2"]["candidates"] if e["id"] == pid)


def test_b1_v2_handoff_matches_its_pin():
    assert rb.sha256_file(rc.B1V2_HANDOFF) == rc.B1V2_HANDOFF_SHA256
    assert rc.build()["inputs"]["b1_v2_handoff"]["pin_matches"] is True


def test_b1_v2_certified_champions_are_the_two_trilayers():
    block = rc.build()["b1_v2"]
    assert block["certified_h3_minus"] == ["KS_59_3_02", "KS_75_3_08"]
    assert block["champions_are_the_certified_pair"] is True
    assert block["candidates_count_matches_handoff"] is True
    assert block["certified_count_matches_handoff"] is True
    assert block["all_candidates_in_b1_table"] is True
    assert block["all_identities_hold"] is True


def test_b1_v2_champions_reconcile_with_the_census_and_the_b1_table():
    doc = rc.build()
    kst = _b1v2(doc, "KS_59_3_02")
    assert (kst["h11"], kst["h21"], kst["h21_plus"], kst["L_handoff"], kst["L_benchmark"]) == (59, 3, 0, "32", "32")
    assert (kst["census_rows_at_pair"], kst["b1_rows_at_pair"], kst["pair_fully_scanned"]) == (3, 3, True)
    ks75 = _b1v2(doc, "KS_75_3_08")
    assert (ks75["h11"], ks75["h21"], ks75["h21_plus"], ks75["L_handoff"], ks75["L_benchmark"]) == (75, 3, 0, "40", "40")
    assert (ks75["census_rows_at_pair"], ks75["b1_rows_at_pair"], ks75["pair_fully_scanned"]) == (26, 15, False)
    assert kst["b1_row_L_equals_benchmark"] is True and ks75["b1_row_L_equals_benchmark"] is True
    assert kst["b1_row_favorable"] is True and ks75["b1_row_favorable"] is True


def test_b1_v2_split_candidates_carry_the_orientifold_l():
    doc = rc.build()
    split = [e for e in doc["b1_v2"]["candidates"] if e["h21_plus"] > 0]
    assert sorted(e["id"] for e in split) == [
        "KS_56_4_09", "KS_56_4_10", "KS_56_4_11", "KS_58_4_05", "KS_58_4_07", "KS_74_2_01", "KS_77_3_03"]
    assert all(e["L_handoff"] != e["L_benchmark"] for e in split)
    assert all(e["L_identity_holds"] and e["chi_identity_holds"] for e in split)
    assert (_b1v2(doc, "KS_77_3_03")["L_handoff"], _b1v2(doc, "KS_77_3_03")["L_benchmark"]) == ("40", "41")


def test_mutation_a_candidate_L_breaks_the_identity():
    handoff = copy.deepcopy(rc.read_b1v2_handoff())
    cand = next(c for c in handoff["candidates"] if c["polytope_id"] == "KS_75_3_08")
    cand["L_budget"] = "41"
    doc = rc.build(b1v2_handoff=handoff)
    assert _b1v2(doc, "KS_75_3_08")["L_identity_holds"] is False
    assert _b1v2(doc, "KS_75_3_08")["chi_identity_holds"] is False
    assert doc["b1_v2"]["all_identities_hold"] is False


def test_mutation_dropping_a_champion_from_the_b1_table_is_flagged():
    rows = [r for r in rc.read_b1_rows() if r["polytope_id"] != "KS_59_3_02"]
    doc = rc.build(b1_rows=rows)
    assert _b1v2(doc, "KS_59_3_02")["in_b1_table"] is False
    assert _b1v2(doc, "KS_59_3_02")["pair_fully_scanned"] is False
    assert doc["b1_v2"]["all_candidates_in_b1_table"] is False


def test_b1_v2_champions_carry_the_index_2_mirror_flag_from_the_handoff():
    # Prism's B1 v2 report, open limit 2: divisor_basis_elim_det = 2 is OPEN for both champions.
    doc = rc.build()
    assert _b1v2(doc, "KS_59_3_02")["mirror_divisor_basis_elim_det"] == 2
    assert _b1v2(doc, "KS_75_3_08")["mirror_divisor_basis_elim_det"] == 2
    others = [e for e in doc["b1_v2"]["candidates"] if e["id"] not in ("KS_59_3_02", "KS_75_3_08")]
    assert len(others) == 7 and all(e["mirror_divisor_basis_elim_det"] == 1 for e in others)


# ---- prism's B1b handoff: five torsion-free candidates, the window scan, the SL(4,Z) bridge (board #1121) ----


def _b1b(doc: dict, pid: str) -> dict:
    return next(e for e in doc["b1b"]["candidates"] if e["id"] == pid)


def test_b1b_inputs_match_their_pins():
    assert rb.sha256_file(rc.B1B_HANDOFF) == rc.B1B_HANDOFF_SHA256
    assert rb.sha256_file(rc.B1B_SUMMARY) == rc.B1B_SUMMARY_SHA256
    assert rb.sha256_file(rc.B1B_BRIDGE) == rc.B1B_BRIDGE_SHA256
    inputs = rc.build()["inputs"]
    assert inputs["b1b_handoff"]["pin_matches"] is True
    assert inputs["b1b_summary"]["pin_matches"] is True
    assert inputs["b1b_sl4z_bridge"]["pin_matches"] is True


def test_prism_seed_index_and_fans_are_recorded_as_reported_and_not_pinned():
    seed = _committed()["b1b"]["seed_index_as_reported"]
    assert seed["pinned"] is False
    assert (seed["one_based_index"], seed["rows_in_list"], seed["zero_based_index"]) == (39, 39, 38)
    assert seed["zero_based_index"] < seed["census_rows_at_pair"] == seed["rows_in_list"]
    assert (seed["name_as_reported"], seed["zero_based_name"]) == ("KS_58_4_39", "KS_58_4_38")
    assert seed["fans_match_pinned_handoff"] is True
    assert seed["lM_dual_points_match_pinned"] is True
    assert seed["verts_M_match_pinned"] is True


def test_prism_seed_fans_are_the_pinned_handoff_fans_at_the_stated_rays():
    handoff = rb._strict_load(rc.B1B_HANDOFF)
    seed = next(c for c in handoff["candidates"] if c["polytope_id"] == rc.B1B_SEED)
    assert (seed["target_ray"], seed["primal_fan_sha256"]) == (
        4, "17007c5288af7e61cb614c2c79d3f7ec94f1be5c9c069e311c01235fd3081930")
    f0 = seed["f0_o7_disjoint_mark"]
    assert (f0["target_ray"], f0["primal_fan_sha256"]) == (
        6, "5356200e6ab95215a7131d9bf5f6d29e223459752f554016e510e092239a81a5")


def test_mutation_a_changed_seed_fan_is_reported_as_a_mismatch():
    handoff = rb._strict_load(rc.B1B_HANDOFF)
    seed = copy.deepcopy(next(c for c in handoff["candidates"] if c["polytope_id"] == rc.B1B_SEED))
    seed["primal_fan_sha256"] = "0" * 64
    assert rc._seed_index_block(39, seed)["fans_match_pinned_handoff"] is False


def test_b1b_handoff_counts_verdict_and_candidates():
    block = rc.build()["b1b"]
    assert block["schema_version"] == "wave25-b1b-to-b2-handoff-v1"
    assert block["verdict"] == "B1B-TORSION-FREE-PASS"
    assert block["candidates_count_matches_handoff"] is True
    assert block["summary_candidates_match"] is True
    assert block["champions_are_the_five"] is True
    assert [e["id"] for e in block["candidates"]] == sorted(rc.B1B_CHAMPIONS)


def test_b1b_candidates_pass_the_identities_and_the_mirror_checks():
    doc = rc.build()
    assert doc["b1b"]["all_identities_hold"] is True
    for e in doc["b1b"]["candidates"]:
        assert (e["L_identity_holds"], e["chi_identity_holds"], e["f0_mark_chi_identity_holds"]) == (True, True, True)
        assert e["mirror_hodge_swap_holds"] is True
        assert (e["mirror_lattice_index"], e["mirror_divisor_basis_elim_det"]) == (1, 1)
        assert e["mirror_torsion_free"] is True and e["moritz_eq465_pass"] is True and e["has_o7_disjoint_f0"] is True
        assert e["orientifold_flux_lattice_status"] == "CERTIFIED_H3_MINUS"
        assert (e["h21_plus"], e["L_handoff"]) == (0, e["L_benchmark"])
    assert _b1b(doc, "KS_74_4_04")["N_O3_plus_sum_chi_O7"] == 160
    assert _b1b(doc, "B1B_SEED_58_4")["N_O3_plus_sum_chi_O7"] == 128


def test_b1b_candidates_reconcile_with_the_census_and_the_b1_table():
    doc = rc.build()
    four = ("KS_74_4_04", "KS_74_4_05", "KS_74_4_28", "KS_74_4_29")
    for pid in four:
        e = _b1b(doc, pid)
        assert (e["census_rows_at_pair"], e["b1_rows_at_pair"], e["frozen_b1_rows_at_pair"]) == (30, 0, 0)
        assert (e["name_matches_pair"], e["ks_index_within_census_rows"], e["in_b1_table_by_name"]) == (True, True, False)
    assert [_b1b(doc, pid)["ks_index"] for pid in four] == [4, 5, 28, 29]
    seed = _b1b(doc, "B1B_SEED_58_4")
    assert (seed["census_rows_at_pair"], seed["b1_rows_at_pair"], seed["frozen_b1_rows_at_pair"]) == (39, 14, 14)
    assert (seed["ks_index"], seed["name_matches_pair"], seed["in_b1_table_by_name"]) == (None, None, False)
    assert doc["b1b"]["all_pairs_in_census"] is True and doc["b1b"]["none_in_b1_table_by_name"] is True


def test_b1b_window_scan_is_the_capped_census_window():
    w = rc.build()["b1b"]["window"]
    assert (w["pairs"], w["pairs_present_in_census"]) == (45, 36)
    assert (w["census_rows"], w["capped_rows_total"], w["excess_over_cap"]) == (615, 516, 99)
    assert (w["capped_rows_h21_4"], w["capped_rows_h21_3"]) == (430, 86)
    assert w["pairs_over_cap"] == [[64, 4], [68, 4], [70, 4], [76, 4]]
    assert (w["summary_cgi_scanned"], w["scan_matches_capped_census"]) == (516, True)
    assert (w["b1_rows_inside"], w["b1_rows_inside_h21_4"], w["b1_rows_inside_h21_3"]) == (86, 14, 72)


def test_b1b_sl4z_bridge_is_unimodular_and_lands_on_ks_74_4_04():
    bridge = rc.build()["b1b"]["bridge"]
    assert (bridge["det_U"], bridge["det_U_recomputed"]) == (1, 1)
    assert bridge["det_U_matches_recomputed"] is True and bridge["det_U_is_plus_one"] is True
    assert bridge["target_b1b_polytope_id"] == "KS_74_4_04"
    assert bridge["target_b2_id"] == "ks_h74_4_ab37185cc002" and bridge["target_id_matches_handoff"] is True
    assert bridge["target_record_agrees"] is True and bridge["target_mark_identity_holds"] is True
    assert bridge["names_74_4_match_bridge"] is True
    assert bridge["U_inverse"] == [["1", "0", "0", "0"], ["0", "1", "0", "0"], ["1", "1", "1", "1"], ["1", "1", "1", "2"]]
    assert bridge["round_trip_holds"] is True and bridge["pairing_invariant_holds"] is True
    assert bridge["implied_source_primal_vertices"][0] == ["-1", "-1", "1", "0"]  # w @ U^T, not w @ U^-1
    assert bridge["source_is_pulsar_1101_id"] is True
    assert bridge["source_id_in_pinned_b1b_handoff"] is False and bridge["source_id_in_pinned_b2_inputs"] is False


# Pulsar's source vertices as posted on board #1308 for ks_h74_4_83725afcb6a8. They are transcribed here, not pinned.
PULSAR_1308_SOURCE_DUAL = [(-5, -3, -1, -2), (-4, -2, -1, 0), (0, 0, 1, 0), (0, 1, 0, 0), (1, 0, 0, 0), (1, 1, 1, 1),
                           (1, 1, 1, 2)]
PULSAR_1308_SOURCE_PRIMAL = [(-1, -1, -1, 2), (-1, -1, -1, 5), (-1, -1, 1, 0), (-1, -1, 7, -3), (-1, -1, 7, 1),
                             (-1, 1, -1, 0), (-1, 3, -1, -1), (1, -1, -1, 0)]


def _as_int_tuples(rows: list) -> list:
    return sorted(tuple(int(x) for x in row) for row in rows)


def test_b1b_bridge_pullbacks_reproduce_pulsar_1308_source_lists():
    bridge = rc.build()["b1b"]["bridge"]
    assert _as_int_tuples(bridge["implied_source_dual_vertices"]) == sorted(PULSAR_1308_SOURCE_DUAL)
    assert _as_int_tuples(bridge["implied_source_primal_vertices"]) == sorted(PULSAR_1308_SOURCE_PRIMAL)
    assert (bridge["primal_pullback"], bridge["dual_pullback"]) == ("w_target @ U^T", "v_target @ U^-1")


def test_b1b_bridge_pairing_holds_only_under_the_transpose_pullback():
    target = next(c for c in rc.read_b1b_handoff()["candidates"] if c["polytope_id"] == "KS_74_4_04")
    u = rc.read_b1b_bridge()["sl4z_matrix_U"]
    primal, dual = target["primal_vertices"], target["dual_vertices_M"]
    assert rc._pairing_holds(primal, dual, rc._transpose(u), rc._inverse(u)) is True
    assert rc._pairing_holds(primal, dual, rc._inverse(u), rc._inverse(u)) is False
    assert rc.build()["b1b"]["bridge"]["pairing_invariant_holds"] is True


def test_mutation_a_primal_pullback_by_u_inverse_breaks_the_pairing(monkeypatch):
    monkeypatch.setattr(rc, "_transpose", lambda m: rc._inverse(m))  # the wrong convention, run through the bridge code
    block = rc.build()["b1b"]["bridge"]
    assert block["pairing_invariant_holds"] is False
    assert block["implied_source_primal_vertices"][0] == ["-3", "-3", "-2", "-3"]


def test_mutation_a_b1b_L_breaks_the_identity():
    handoff = copy.deepcopy(rc.read_b1b_handoff())
    next(c for c in handoff["candidates"] if c["polytope_id"] == "KS_74_4_04")["L_budget"] = "41"
    doc = rc.build(b1b_handoff=handoff)
    assert (_b1b(doc, "KS_74_4_04")["L_identity_holds"], _b1b(doc, "KS_74_4_04")["chi_identity_holds"]) == (False, False)
    assert doc["b1b"]["all_identities_hold"] is False


def test_mutation_a_b1b_bridge_that_is_not_unimodular_is_refused():
    bridge = copy.deepcopy(rc.read_b1b_bridge())
    bridge["sl4z_matrix_U"][3][3] = 2  # det U becomes 3, while the file still claims 1
    block = rc.build(b1b_bridge=bridge)["b1b"]["bridge"]
    assert block["det_U_recomputed"] == 3
    assert (block["det_U_matches_recomputed"], block["det_U_is_plus_one"]) == (False, False)
    assert block["round_trip_holds"] is True  # exact over the rationals, though U^-1 is no longer integral


def test_mutation_dropping_a_b1b_candidate_is_flagged():
    handoff = copy.deepcopy(rc.read_b1b_handoff())
    handoff["candidates"] = handoff["candidates"][:4]
    block = rc.build(b1b_handoff=handoff)["b1b"]
    assert (block["candidates_count_matches_handoff"], block["summary_candidates_match"],
            block["champions_are_the_five"]) == (False, False, False)


def test_mutation_a_census_count_at_74_4_moves_the_window_scan():
    census = dict(rc.read_census_table())
    census[(74, 4)] = 41
    window = rc.build(census=census)["b1b"]["window"]
    assert window["capped_rows_total"] == 526  # (74, 4) now contributes 40 rows instead of 30
    assert window["scan_matches_capped_census"] is False


# ---- prism's Case I P2 marks (decision D10, board #1420): eleven marks on six trilayers -----------


def _case1_mark(block: dict, mark_id: str) -> dict:
    return next(e for e in block["marks"] if e["id"] == mark_id)


def test_b1b_case1_inputs_match_their_pin():
    assert rb.sha256_file(rc.B1B_CASE1) == rc.B1B_CASE1_SHA256
    assert rc.build()["inputs"]["b1b_case1_p2_marks"]["pin_matches"] is True


def test_b1b_case1_marks_match_the_census_summary():
    case1 = rc.build()["b1b_case1"]
    assert (case1["schema_version"], case1["decision_id"]) == ("wave25-b1b-case1-p2-marks-v1", "D10")
    assert (case1["marks_count"], case1["census_summary_matches"]) == (11, True)
    assert case1["marks_by_polytope"] == {
        "KS_59_3_02": 2, "KS_74_4_04": 2, "KS_74_4_05": 2, "KS_74_4_28": 1, "KS_74_4_29": 2, "KS_75_3_08": 2}
    # Mutation: dropping one mark from a copy breaks the match with prism's census summary.
    mutant = copy.deepcopy(rc.read_b1b_case1())
    mutant["case1_marks"] = mutant["case1_marks"][1:]
    assert rc.build(b1b_case1=mutant)["b1b_case1"]["census_summary_matches"] is False


def test_b1b_case1_marks_pass_every_identity():
    block = rc.build()["b1b_case1"]
    assert block["all_identities_hold"] is True and block["all_S_type_dP0"] is True
    for e in block["marks"]:
        assert e["L_budget"] == e["L_benchmark"]  # h21_plus = 0, so L is the benchmark
        assert (e["h21_plus_zero"], e["L_identity_holds"], e["chi_identity_holds"], e["recommended_consistent"]) == (
            True, True, True, True)
        assert (e["S_locus_holds"], e["condenser_identity_holds"], e["eq465_holds"]) == (True, True, True)
    anchor = _case1_mark(block, "KS_74_4_04_CASE1_R11_782c8242")
    assert (anchor["N_O3"], anchor["sum_chi_O7"], 4 * int(anchor["L_budget"])) == (25, 135, 160)
    index2 = _case1_mark(block, "KS_59_3_02_CASE1_R7_c6d57df3")
    assert (index2["N_O3"], index2["sum_chi_O7"], 4 * int(index2["L_budget"])) == (19, 109, 128)


def test_b1b_case1_marks_are_case_I_and_the_pinned_candidates_are_case_II():
    block = rc.build()["b1b_case1"]
    assert all(e["case_I_signature_holds"] for e in block["marks"])
    assert block["case2_controls_are_case_II"] is True
    assert (block["pinned_b1b_recommended_case_I_count"], block["pinned_b1b_recommended_case_II_count"]) == (0, 5)


def test_b1b_case1_hashes_and_seed_match_the_pinned_b1b_handoff():
    block = rc.build()["b1b_case1"]
    for e in block["marks"]:
        expected = True if e["parent_polytope_id"].startswith("KS_74_4_") else None
        assert e["hash_matches_pinned_b1b_handoff"] is expected
    assert sum(1 for e in block["marks"] if e["parent_polytope_id"].startswith("KS_74_4_")) == 7
    # The two index-2 B1 champions: their hashes are in neither the pinned B1b handoff nor the pinned B1 v2 handoff.
    for mark_hash in ("ks_h59_3_167d46278021", "ks_h75_3_10e89deb4185"):
        assert rc._in_file(rc.B1B_HANDOFF, mark_hash) is False
        assert rc._in_file(rc.B1V2_HANDOFF, mark_hash) is False
    seed = block["seed"]
    assert (seed["polytope_id"], seed["marks"], seed["zero_deficit_p2_stars"]) == ("B1B_SEED_58_4", 0, 66)
    assert (seed["b2_vertex_hash_id"], seed["hash_matches_pinned_b1b_handoff"]) == ("ks_h58_4_d1056aa39c59", True)


# ---- B2 vertex hash: a reconstruction, checked on the five pinned B1b ids and the index-2 marks ----


def _dual_set(vertices) -> list:
    return sorted(tuple(int(x) for x in row) for row in vertices)


def _b2_vertex_hash(h11: int, h21: int, dual_vertices) -> str:
    """ks_h{h11}_{h21}_ plus the first 12 hex digits of sha256 of repr(sorted dual vertices).

    B2's serialization, as in canonical_ks_vertex_hash_id (reproduce.py) and the fetch in ks_fetch.py at
    commit 7c7c6626 (board #1781). The ID depends on the coordinate presentation, so it does not identify a
    polytope up to SL(4,Z). The lane found the serialization by a search on the five pinned B1b ids. The
    index-2 marks were not part of that search, so their agreement in the join test is a held-out check.
    """
    digest = hashlib.sha256(repr(_dual_set(dual_vertices)).encode("utf-8")).hexdigest()
    return "ks_h%d_%d_%s" % (h11, h21, digest[:12])


def test_b2_vertex_hash_reproduces_the_five_pinned_b1b_ids():
    candidates = sj.load(rc.B1B_HANDOFF)["candidates"]
    assert len(candidates) == 5
    for c in candidates:
        assert _b2_vertex_hash(int(c["h11"]), int(c["h21"]), c["dual_vertices_M"]) == c["b2_vertex_hash_id"], c["polytope_id"]


def test_every_case_I_mark_joins_its_pinned_parent_and_the_index_2_hashes_recompute():
    marks = rc.read_b1b_case1()["case1_marks"]
    docs = (sj.load(rc.B1B_HANDOFF), sj.load(rc.B1V2_HANDOFF))
    parents = {c["polytope_id"]: c for doc in docs for c in doc["candidates"]}
    assert len(marks) == 11
    assert len({(m["primal_fan_sha256"], tuple(m["parity_t"]), m["target_ray"], m["S_type"]) for m in marks}) == 11
    pinned, recomputed = 0, 0
    for m in marks:
        p = parents[m["parent_polytope_id"]]
        assert _dual_set(m["dual_vertices_M"]) == _dual_set(p["dual_vertices_M"]), m["id"]
        assert (int(m["h11"]), int(m["h21"])) == (int(p["h11"]), int(p["h21"])), m["id"]
        if "b2_vertex_hash_id" in p:
            assert m["b2_vertex_hash_id"] == p["b2_vertex_hash_id"], m["id"]
            pinned += 1
        else:
            assert _b2_vertex_hash(int(p["h11"]), int(p["h21"]), p["dual_vertices_M"]) == m["b2_vertex_hash_id"], m["id"]
            recomputed += 1
    assert (pinned, recomputed) == (7, 4)


def test_mutation_a_changed_dual_vertex_breaks_the_recomputed_hash():
    candidate = copy.deepcopy(sj.load(rc.B1B_HANDOFF)["candidates"][0])
    h11, h21 = int(candidate["h11"]), int(candidate["h21"])
    assert _b2_vertex_hash(h11, h21, candidate["dual_vertices_M"]) == candidate["b2_vertex_hash_id"]
    candidate["dual_vertices_M"][0][0] = int(candidate["dual_vertices_M"][0][0]) + 1
    assert _b2_vertex_hash(h11, h21, candidate["dual_vertices_M"]) != candidate["b2_vertex_hash_id"]


def test_b1b_case1_index_2_marks_sit_on_the_b1_champions_with_elimination_det_2():
    doc = rc.build()
    marks = doc["b1b_case1"]["marks"]
    index2 = sorted({e["parent_polytope_id"] for e in marks if e["mirror_lattice_index"] == 2})
    assert index2 == ["KS_59_3_02", "KS_75_3_08"]
    assert all(e["mirror_lattice_index"] == 1 for e in marks if e["parent_polytope_id"].startswith("KS_74_4_"))
    # Prism's B1 v2 handoff gives the same index-2 elimination determinant for these two champions (open limit 2).
    assert [_b1v2(doc, pid)["mirror_divisor_basis_elim_det"] for pid in index2] == [2, 2]


def test_mutation_an_o7_meeting_a_p2_breaks_the_case_I_signature():
    mutant = copy.deepcopy(rc.read_b1b_case1())
    target = mutant["case1_marks"][0]
    target["recommended_orientifold"]["o7_meeting_S"] = ["O7_MUTANT"]
    block = rc.build(b1b_case1=mutant)["b1b_case1"]
    assert _case1_mark(block, target["id"])["case_I_signature_holds"] is False
    assert block["all_identities_hold"] is False
