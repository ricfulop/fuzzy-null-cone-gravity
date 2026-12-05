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
EXPECTED_CHECKS = 1023
EXPECTED_NOT_REPLAYED = 19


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
