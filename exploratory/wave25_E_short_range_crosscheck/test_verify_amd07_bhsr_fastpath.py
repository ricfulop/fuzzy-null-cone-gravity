"""Checks of the AMD-07 BHSR fast path against the frozen owner (verify_amd07_bhsr_fastpath)."""

import json

import pytest

import verify_amd07_bhsr_fastpath as probe

PINS = {
    "owner_verdict_sha256": "ffd5783cc0cdd5a2ea4d44e7257ac67fced3383b3589a4beaf49e52cde3aafc2",
    "owner_gate_sha256": "b01857af259bd12ed67b08492c5b3ba8b603afdcd0c855a3af1cff7559709268",
    "matrix_classifier_sha256": "e37a1945e40d58078deebb9e7a5655c4e46fe4d543c342e195196c79d3454e69",
}
CONTROL_STATUSES = ["EXCLUDED_95", "WITHIN_SCREEN", "OPEN", "OPEN", "OPEN", "WITHIN_SCREEN"]


@pytest.fixture(scope="module")
def modules():
    owner = probe.load_source("owner_verdict_7887dd4", probe.OWNER_COMMIT, probe.OWNER_VERDICT)
    matrix = probe.load_source("matrix_classifier_e8927e35", probe.MATRIX_COMMIT, probe.MATRIX_CLASSIFIER)
    gate = json.loads(probe.git_show(probe.OWNER_COMMIT, probe.OWNER_GATE).decode("utf-8"))
    return owner, matrix, gate


@pytest.fixture(scope="module")
def report(modules):
    owner, matrix, gate = modules
    return {
        "controls": probe.run_controls(owner, gate, matrix),
        "sweep": probe.run_sweep(owner, gate, matrix, probe.SWEEP_N, probe.SWEEP_SEED),
        "boundary": probe.run_boundary(owner, gate, matrix),
    }


def test_sources_are_the_pinned_bytes():
    got = {
        "owner_verdict_sha256": probe.sha256(probe.git_show(probe.OWNER_COMMIT, probe.OWNER_VERDICT)),
        "owner_gate_sha256": probe.sha256(probe.git_show(probe.OWNER_COMMIT, probe.OWNER_GATE)),
        "matrix_classifier_sha256": probe.sha256(probe.git_show(probe.MATRIX_COMMIT, probe.MATRIX_CLASSIFIER)),
    }
    assert got == PINS


def test_krypton_controls_match_the_owner_and_the_reported_statuses(report):
    pairs = [(row["owner"], row["matrix_raw"]) for row in report["controls"]]
    assert pairs == [(status, status) for status in CONTROL_STATUSES]


def test_fast_path_never_disagrees_with_the_owner_on_the_sweep(report):
    sweep = report["sweep"]
    assert sweep["fast_path"] > 0
    assert sweep["fast_owner_within_screen"] == sweep["fast_path"]
    assert sweep["fast_mismatch_count"] == 0
    assert sweep["geometry_nonfast_agree"] == sweep["geometry_nonfast"]
    assert sweep["nonfast_mismatch_count"] == 0


def test_boundary_solves_converge_agree_and_switch_at_the_threshold(report):
    rows = report["boundary"]
    assert all(row["solve_ok"] for row in rows)
    assert all(row["owner"] == row["matrix_raw"] for row in rows)
    assert all(row["matrix_fast_path"] == (row["eps"] < 0) for row in rows)
