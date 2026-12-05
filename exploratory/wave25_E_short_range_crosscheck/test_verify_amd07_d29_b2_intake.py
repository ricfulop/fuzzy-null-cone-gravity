"""Pins for verify_amd07_d29_b2_intake: D29 B2 intake checks against frozen matrix e8927e35.

Current facts are pinned directly. Each D29 requirement the frozen function does not enforce is an
xfail(strict=True): a ship commit that implements it makes the test XPASS, which fails the suite until the
marker is removed and the probe is re-pinned at that commit.
"""

import ast
import pathlib

import pytest

import verify_amd07_d29_b2_intake as probe

GAP = "D29 requirement not enforced at matrix e8927e35 (_evaluate_b2_moritz_trilayers)"
GATE_SHA = "93481a493c6f70190436f3c4332e25ce3e244cb10c70bc1ba60fe3fdd37b7c42"
CLASSIFIER_SHA = "e37a1945e40d58078deebb9e7a5655c4e46fe4d543c342e195196c79d3454e69"
PINNED_GATE = "e8a5632959c6b5b429e49e127b158a62ad6b553a68852393c6653b1ac22b93d0"
PINNED_CLASSIFIER = "e8ba7b61faa771604b40e1cb80de76cb6a53dd4fcefa4e1a2e9a901ab3dc88e7"


@pytest.fixture(scope="module")
def report():
    return probe.build_report()


def cases(report, prefix):
    return [c for c in report["cases"] if c["name"].startswith(prefix)]


def unmet(report, prefix):
    return [c["name"] for c in cases(report, prefix) if not c["met"]]


def test_probe_is_pinned_to_the_freeze_commit():
    assert probe.MATRIX_COMMIT == "e8927e35"
    assert probe.MATRIX_DIR == "exploratory/wave25_E_link4_inverse_filter_matrix"


def test_frozen_sources_and_live_inputs_pinned(report):
    assert report["pins"]["design_gate_sha256"] == GATE_SHA
    assert report["pins"]["classifier_sha256"] == CLASSIFIER_SHA
    assert report["pins"]["b1_handoff_sha256"] == probe.B1_SHA256
    assert report["pins"]["b1b_handoff_sha256"] == probe.B1B_SHA256


def test_reproduce_pins_do_not_match_the_frozen_bytes(report):
    # Stale since the freeze: build_all() compares these two constants before it reads any data.
    rp = report["reproduce_pins"]
    assert rp["expected_gate_sha256"] == PINNED_GATE
    assert rp["expected_classifier_sha256"] == PINNED_CLASSIFIER
    assert rp["gate_pin_matches"] is False
    assert rp["classifier_pin_matches"] is False


def test_baseline_trilayer_row_accepted_with_live_counts(report):
    b = report["baseline"]
    assert b["status"] == "accepted"
    assert (b["marks_evaluated"], b["trilayer_pfv_appearances"], b["trilayer_distinct_flux"]) == (1, 2, 2)
    assert b["reconciled"] is True


def test_r5_top_level_native_bool_control_is_enforced(report):
    controls = cases(report, "R5_")
    assert len(controls) == 2
    assert all(c["met"] for c in controls)
    assert all("native bool" in c["outcome"]["message"] for c in controls)


def test_every_unmet_case_is_a_real_acceptance_not_a_probe_artefact(report):
    # A gap only means something if the defective input came back accepted, not rejected or errored.
    assert report["probe_errors"] == []
    assert {c["status"] for c in report["cases"] if not c["met"]} == {"accepted"}
    assert len(report["unmet"]) == 15


def test_live_census_b1(report):
    c = report["census"]["B1"]
    assert c["marks_evaluated"] == 9
    assert c["passing_witnesses"] == 72
    assert c["trilayer_pfv_appearances"] == 72
    assert c["trilayer_distinct_flux"] == 72
    assert c["distinct_mark_geometry_tuples"] == 9
    assert c["identical_5tuple_groups"] == []
    assert c["nested_o7_consistent_with_top"] is True
    assert c["upstream_dedup_merges"] == 0
    assert c["witness_components_not_native_int"] == 0
    assert c["witness_vectors_off_h21_minus"] == 0


def test_live_census_b1b(report):
    c = report["census"]["B1b"]
    assert c["marks_evaluated"] == 10
    assert c["passing_witnesses"] == 64
    assert c["trilayer_pfv_appearances"] == 64
    assert c["trilayer_distinct_flux"] == 32
    assert c["distinct_mark_geometry_tuples"] == 10
    assert c["identical_5tuple_groups"] == []
    assert c["nested_o7_consistent_with_top"] is True
    assert c["upstream_dedup_merges"] == 1
    assert c["witness_components_not_native_int"] == 0
    assert c["witness_vectors_off_h21_minus"] == 0


@pytest.mark.xfail(strict=True, reason=GAP)
def test_d29_r1_o7_consistency_rejects_asymmetric_and_string_flags(report):
    assert unmet(report, "R1_") == []


@pytest.mark.xfail(strict=True, reason=GAP)
def test_d29_r2_identical_records_merge_once(report):
    assert unmet(report, "R2_identical") == []


@pytest.mark.xfail(strict=True, reason=GAP)
def test_d29_r2_conflicting_duplicates_rejected(report):
    assert unmet(report, "R2_conflicting") == []


@pytest.mark.xfail(strict=True, reason=GAP)
def test_d29_r3_witness_components_strict_native_int(report):
    assert unmet(report, "R3_") == []


@pytest.mark.xfail(strict=True, reason=GAP)
def test_d29_r4_witness_vectors_length_equals_h21_minus(report):
    assert unmet(report, "R4_") == []


@pytest.mark.xfail(strict=True, reason="reading of D29, not an explicit item: malformed witness entries rejected")
def test_r3b_malformed_witness_entry_rejected(report):
    assert unmet(report, "R3b_") == []


def test_probe_is_read_only_and_reads_sources_from_git():
    src = pathlib.Path(probe.__file__).read_text(encoding="utf-8")
    calls = {
        n.func.attr
        for n in ast.walk(ast.parse(src))
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
    }
    assert not calls & {"write_text", "write_bytes", "unlink", "rmtree", "mkdir", "touch", "rename", "remove"}
    assert '"show"' in src
