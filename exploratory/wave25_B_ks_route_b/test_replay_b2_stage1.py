"""Tests for the B3 replay of the B2 Stage 1 export (pulsar, commit e0375d0).

Every test is offline. Mutation tests edit a copy of the export in tmp_path and
require the replay to fail. The input pins are checked against the constants in
replay_b2_stage1.py, which were taken from git hash-object of the e0375d0 blob.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import replay_b2_stage1 as rb

HERE = Path(rb.HERE)
INPUT = Path(rb.INPUT)
EXPECTED_CHECKS = 1122
EXPECTED_NOT_REPLAYED = 22


def _load(path: Path) -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle)


def _write(path: Path, data: dict) -> Path:
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(data, handle, indent=1, allow_nan=False)
    return path


def test_replay_passes_on_the_pulsar_export():
    result = rb.replay(str(INPUT))
    assert result["checks_failed"] == 0
    assert result["checks_passed"] == result["checks_total"] == EXPECTED_CHECKS
    assert result["decision"] == "IDENTITIES_REPLAYED_PARTIAL"
    assert len(result["not_replayed"]) == EXPECTED_NOT_REPLAYED


def test_input_pins_match_the_e0375d0_blob():
    assert rb.sha256_file(str(INPUT)) == rb.EXPECTED_INPUT_SHA256
    assert rb.git_blob_sha1(str(INPUT)) == rb.EXPECTED_GIT_BLOB


def test_changing_one_byte_of_the_input_is_refused(tmp_path):
    data = INPUT.read_bytes()
    altered = data.replace(b'"B2-PFV-FOUND"', b'"B2-PFV-FOUNC"', 1)
    assert altered != data
    path = tmp_path / "altered.json"
    path.write_bytes(altered)
    result = rb.replay(str(path))
    failed = {f["name"] for f in result["failed"]}
    assert "input is the pinned copy of the e0375d0 export (sha256)" in failed
    assert "input is the pinned git blob of the e0375d0 export" in failed


def test_mutation_changing_a_control_vector_breaks_the_Q_identity(tmp_path):
    data = _load(INPUT)
    data["controls"]["positive_dkmmr"]["M"][0] = 1  # M . K_pub changes by K_pub[0]
    result = rb.replay(str(_write(tmp_path / "mut_M.json", data)))
    assert result["checks_failed"] > 0
    assert any("DKMMR control: Q_PFV" in f["name"] for f in result["failed"])


def test_mutation_changing_a_flat_direction_breaks_K_dot_p(tmp_path):
    data = _load(INPUT)
    new_k0 = -data["controls"]["positive_dkmmr"]["K_std"][0] + 1
    data["controls"]["positive_dkmmr"]["K_std"][0] = new_k0
    data["controls"]["positive_dkmmr"]["K_pub"][0] = -new_k0
    result = rb.replay(str(_write(tmp_path / "mut_K.json", data)))
    assert result["checks_failed"] > 0
    assert any("K_std.p = 0" in f["name"] for f in result["failed"])


def test_mutation_changing_a_polytope_budget_breaks_L(tmp_path):
    data = _load(INPUT)
    data["polytopes"][0]["L_budget"] = "38"  # the correct value for h11 = 69, h21 = 3 is 37
    result = rb.replay(str(_write(tmp_path / "mut_L.json", data)))
    assert any("L = (2 + h11 + h21)/2" in f["name"] for f in result["failed"])


def test_mutation_changing_the_min_Q_summary_breaks_the_margin(tmp_path):
    data = _load(INPUT)
    data["polytopes"][0]["pfv_summary"]["max_margin_L_minus_Q"] = "20"  # should be 37 - 18 = 19
    result = rb.replay(str(_write(tmp_path / "mut_margin.json", data)))
    assert any("max margin equals L - min_Q_PFV" in f["name"] for f in result["failed"])


def test_mutation_dropping_a_certified_pfv_breaks_the_total(tmp_path):
    data = _load(INPUT)
    data["polytopes"][3]["certified_pfv_count"] = 247  # 248 -> 247
    result = rb.replay(str(_write(tmp_path / "mut_total.json", data)))
    assert any(f["name"] == "total certified PFVs = 409" for f in result["failed"])


def test_mutation_accepting_the_L50_control_breaks_the_regression(tmp_path):
    data = _load(INPUT)
    data["controls"]["regression_orome_L50"]["L_budget"] = "51"  # would accept Q = 51
    result = rb.replay(str(_write(tmp_path / "mut_reg.json", data)))
    assert any("regression_orome_L50" in f["name"] for f in result["failed"])


def test_committed_replay_output_matches_a_fresh_replay():
    committed = _load(HERE / "b2_stage1_replay.json")
    fresh = rb.replay(str(INPUT))
    assert committed["input_sha256"] == fresh["input_sha256"]
    assert committed["checks_total"] == fresh["checks_total"] == EXPECTED_CHECKS
    assert committed["checks_failed"] == fresh["checks_failed"] == 0
    assert committed["decision"] == fresh["decision"]


def test_committed_replay_output_is_strict_json():
    def refuse(constant):
        raise ValueError("non-RFC-8259 constant %s" % constant)

    with open(HERE / "b2_stage1_replay.json", "r", encoding="utf-8") as handle:
        json.load(handle, parse_constant=refuse)


def test_fraction_parser_rejects_booleans_and_floats():
    with pytest.raises(TypeError):
        rb._frac(True)
    with pytest.raises(TypeError):
        rb._frac(0.5)
    assert rb._frac("67/2") == rb.Fraction(67, 2)


# ---- the Lefschetz split and the strict integer parser (audit X07, X08) -------------------

CHAMPION = "ks_h60_4_a4c5f7b3b568"
SECOND = "ks_h61_4_2f7f7313ad51"


def _polytope(data: dict, pid: str) -> dict:
    return next(p for p in data["polytopes"] if p["id"] == pid)


def test_handoff_pins_match_the_79f0d31_copy():
    assert rb.sha256_file(rb.HANDOFF) == rb.EXPECTED_HANDOFF_SHA256
    assert rb.git_blob_sha1(rb.HANDOFF) == rb.EXPECTED_HANDOFF_GIT_BLOB


def test_changing_one_byte_of_the_handoff_is_refused(tmp_path):
    data = Path(rb.HANDOFF).read_bytes()
    altered = data.replace(b'"B2-PFV-FOUND"', b'"B2-PFV-FOUNC"', 1)
    assert altered != data
    path = tmp_path / "altered_handoff.json"
    path.write_bytes(altered)
    result = rb.replay(str(INPUT), handoff_path=str(path))
    failed = {f["name"] for f in result["failed"]}
    assert "handoff is the pinned copy of the 79f0d31 handoff (sha256)" in failed


def test_split_gives_L32_for_the_champion_and_a_bound_63_2_for_the_second():
    split = rb.lefschetz_split(_load(INPUT)["polytopes"], _load(rb.HANDOFF))
    assert split[CHAMPION]["h21_plus_exact"] == 1
    assert split[CHAMPION]["L_true_exact"] == "32"
    assert split[CHAMPION]["L_true_upper_bound"] == "32"
    assert split[SECOND]["h21_plus_exact"] is None
    assert split[SECOND]["h21_plus_lower_bound"] == 2
    assert split[SECOND]["L_true_upper_bound"] == "63/2"
    others = [pid for pid in split if pid not in (CHAMPION, SECOND)]
    assert others and all(split[pid]["h21_plus_lower_bound"] == 0 and split[pid]["L_true_exact"] is None
                          for pid in others)


def test_every_exported_PFV_of_the_two_champions_is_admissible_under_the_split():
    data = _load(INPUT)
    split = rb.lefschetz_split(data["polytopes"], _load(rb.HANDOFF))
    for pid in (CHAMPION, SECOND):
        upper = rb._frac(split[pid]["L_true_upper_bound"])
        for rec in _polytope(data, pid)["top_pfv_by_lowest_Q"] + _polytope(data, pid)["top_pfv_by_cone_margin"]:
            assert rb._q(rec) <= upper, pid


def test_mutation_h21_plus_of_zero_breaks_the_split(tmp_path):
    handoff = _load(rb.HANDOFF)
    handoff["b1_orientifold_updates"][CHAMPION]["h21_plus_B1_sign_flip"] = 0
    path = _write(tmp_path / "handoff_h0.json", handoff)
    result = rb.replay(str(INPUT), handoff_path=str(path))
    assert any("L_true = L_budget - h21_plus" in f["name"] for f in result["failed"])


def test_mutation_a_wrong_net_margin_at_L_true_is_flagged(tmp_path):
    handoff = _load(rb.HANDOFF)
    handoff["b1_orientifold_updates"][CHAMPION]["adjusted_all_even_net_margin_at_L32"] = "73/4"
    path = _write(tmp_path / "handoff_margin.json", handoff)
    result = rb.replay(str(INPUT), handoff_path=str(path))
    assert any("net margin at L_true" in f["name"] for f in result["failed"])


def test_mutation_boolean_in_a_control_vector_is_refused(tmp_path):
    data = _load(INPUT)
    data["controls"]["positive_dkmmr"]["M"][0] = True
    with pytest.raises(TypeError):
        rb.replay(str(_write(tmp_path / "mut_bool.json", data)))


def test_mutation_cone_entry_outside_the_search_box_is_flagged(tmp_path):
    data = _load(INPUT)
    _polytope(data, CHAMPION)["search_box"]["M_max_abs"] = 0  # every nonzero cone entry leaves the box
    result = rb.replay(str(_write(tmp_path / "mut_box.json", data)))
    assert any(f["name"].startswith("%s cone[0]: |M_i| <= M_max_abs" % CHAMPION) for f in result["failed"])


def test_integer_parser_refuses_booleans_and_floats_and_accepts_integer_strings():
    with pytest.raises(TypeError):
        rb._int(True)
    with pytest.raises(TypeError):
        rb._int(1.0)
    with pytest.raises(TypeError):
        rb._int("1.5")
    assert rb._int("-12") == -12
    assert rb._int(7) == 7
