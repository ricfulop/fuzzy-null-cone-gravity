"""Frozen Task-0 gate and verdict classifier tests for Wave 36 Track W36-C."""

from __future__ import annotations

import hashlib
import json
import pathlib
import subprocess

import pytest

from verdict import (
    QUARANTINED_COMMITS,
    VALID_VERDICTS,
    classify_verdict,
    validate_governance,
)

TRACK_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
DESIGN_GATE_PATH = TRACK_DIR / "design_gate.json"


def _base_governance() -> dict[str, object]:
    return {
        "fabricated_proxy_spectrum_used": False,
        "link1_global_verdict": "LINK1-CONDITIONAL",
        "link1_full_pass": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate5_credit": "OPEN",
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "quarantine_exit_codes": {sha: 1 for sha in QUARANTINED_COMMITS},
    }


def _base_evidence(**overrides: object) -> dict[str, object]:
    ev: dict[str, object] = {
        "governance": _base_governance(),
        "p1_dirichlet_scalar_functional_reproduced": True,
        "p1_boundary_assumptions_obstructed_for_asymptotic_flat_4d": False,
        "p2_spinning_crossing_gram_psd_closed": False,
        "p2_spinning_boundary_or_crossing_obstructed": False,
        "p3_ads4_cft3_dispersive_bounds_verified": True,
        "p3_ads4_unconditional_n6_and_flat_ds_chiral_sm_closed": False,
        "p3_ads4_limit_obstructed_for_flat_ds_chiral_sm": False,
        "p4_wave25_link1_floor_verified": True,
        "open_construction_gaps_remain": True,
    }
    ev.update(overrides)
    return ev


def test_design_gate_schema_and_strict_json() -> None:
    raw = DESIGN_GATE_PATH.read_text(encoding="utf-8")
    data = json.loads(raw)
    reserialized = json.dumps(data, allow_nan=False)
    assert json.loads(reserialized) == data
    assert data["track"] == "W36-C"
    assert (
        data["branch"]
        == "research/wave36-C-ir-finite-4d-gravity-ads4-boundary-bootstrap-n6-2026-12-07"
    )
    assert data["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert tuple(data["verdict_enum"]) == VALID_VERDICTS
    assert tuple(data["quarantined_commits"]) == QUARANTINED_COMMITS
    assert data["governance"]["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert data["governance"]["link1_full_pass"] is False
    assert data["governance"]["link3_full_pass"] is False
    assert data["governance"]["link4_day0_pass"] is False
    assert data["governance"]["gate5_credit"] == "OPEN"
    assert data["governance"]["fabricated_proxy_spectrum_used"] is False
    assert data["governance"]["remote_cloud_spend_usd"] == 0
    assert data["governance"]["tracked_cloud_runs"] == 0


def test_pinned_wave25_files_live_sha256() -> None:
    gate = json.loads(DESIGN_GATE_PATH.read_text(encoding="utf-8"))
    pinned = gate["pillars"]["P4_wave25_link1_floor_crosscheck_and_lean"]["pinned_wave25_files"]
    assert len(pinned) == 5
    for label, entry in pinned.items():
        fpath = REPO_ROOT / entry["path"]
        assert fpath.is_file(), f"Missing pinned Wave 25 file {label}: {fpath}"
        digest = hashlib.sha256(fpath.read_bytes()).hexdigest()
        assert digest == entry["sha256"], f"SHA-256 mismatch for {label}"


def test_quarantine_ancestors_excluded_live() -> None:
    for sha in QUARANTINED_COMMITS:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=REPO_ROOT,
            check=False,
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 1, f"Quarantined commit {sha} unexpectedly returned {proc.returncode}"


def test_verdict_constructive_dirichlet_route() -> None:
    res = classify_verdict(
        _base_evidence(
            p1_dirichlet_scalar_functional_reproduced=True,
            p1_boundary_assumptions_obstructed_for_asymptotic_flat_4d=False,
            p2_spinning_crossing_gram_psd_closed=True,
            p2_spinning_boundary_or_crossing_obstructed=False,
            p3_ads4_limit_obstructed_for_flat_ds_chiral_sm=True,
            open_construction_gaps_remain=False,
        )
    )
    assert res["verdict"] == "CONSTRUCTIVE_IR_FINITE_4D_BOUND_OR_N6_BREAKTHROUGH"
    assert res["dirichlet_route_breakthrough"] is True
    assert res["l1_open_03_status"] == "CLOSED_BY_DIRICHLET_SLAB_SPINNING_BOUND"


def test_verdict_constructive_ads4_route() -> None:
    res = classify_verdict(
        _base_evidence(
            p1_boundary_assumptions_obstructed_for_asymptotic_flat_4d=True,
            p2_spinning_boundary_or_crossing_obstructed=True,
            p3_ads4_cft3_dispersive_bounds_verified=True,
            p3_ads4_unconditional_n6_and_flat_ds_chiral_sm_closed=True,
            p3_ads4_limit_obstructed_for_flat_ds_chiral_sm=False,
            open_construction_gaps_remain=False,
        )
    )
    assert res["verdict"] == "CONSTRUCTIVE_IR_FINITE_4D_BOUND_OR_N6_BREAKTHROUGH"
    assert res["ads4_route_breakthrough"] is True
    assert res["n6_higher_spin_status"] == "UNCONDITIONALLY_CLOSED_IN_4D"


def test_verdict_scoped_obstruction_both_routes() -> None:
    res = classify_verdict(
        _base_evidence(
            p1_dirichlet_scalar_functional_reproduced=True,
            p1_boundary_assumptions_obstructed_for_asymptotic_flat_4d=True,
            p2_spinning_crossing_gram_psd_closed=False,
            p2_spinning_boundary_or_crossing_obstructed=True,
            p3_ads4_cft3_dispersive_bounds_verified=True,
            p3_ads4_unconditional_n6_and_flat_ds_chiral_sm_closed=False,
            p3_ads4_limit_obstructed_for_flat_ds_chiral_sm=True,
            open_construction_gaps_remain=True,
        )
    )
    assert res["verdict"] == "SCOPED_OBSTRUCTION_BOUNDARY_OR_ADS4_LIMIT"
    assert res["dirichlet_route_obstructed"] is True
    assert res["ads4_route_obstructed"] is True
    assert len(res["obstruction_reasons"]) == 3


def test_verdict_hold_open_gap_when_one_route_unobstructed() -> None:
    res = classify_verdict(
        _base_evidence(
            p1_boundary_assumptions_obstructed_for_asymptotic_flat_4d=False,
            p2_spinning_boundary_or_crossing_obstructed=False,
            p2_spinning_crossing_gram_psd_closed=False,
            p3_ads4_limit_obstructed_for_flat_ds_chiral_sm=True,
            open_construction_gaps_remain=True,
        )
    )
    assert res["verdict"] == "HOLD_EXACT_OPEN_GAP"
    assert res["dirichlet_route_obstructed"] is False
    assert res["ads4_route_obstructed"] is True


@pytest.mark.parametrize(
    ("bad_key", "bad_value"),
    [
        ("fabricated_proxy_spectrum_used", True),
        ("link1_global_verdict", "LINK1-PASS"),
        ("link1_full_pass", True),
        ("link3_full_pass", True),
        ("link4_day0_pass", True),
        ("gate5_credit", "CLOSED"),
        ("remote_cloud_spend_usd", 1),
        ("tracked_cloud_runs", 1),
    ],
)
def test_governance_mutations_fail_closed(bad_key: str, bad_value: object) -> None:
    gov = _base_governance()
    gov[bad_key] = bad_value
    with pytest.raises(ValueError):
        validate_governance(gov)


def test_quarantine_mutation_fails_closed() -> None:
    gov = _base_governance()
    q = dict(gov["quarantine_exit_codes"])  # type: ignore[arg-type]
    q[QUARANTINED_COMMITS[0]] = 0
    gov["quarantine_exit_codes"] = q
    with pytest.raises(ValueError):
        validate_governance(gov)


def test_unverified_wave25_floor_fails_closed() -> None:
    with pytest.raises(ValueError):
        classify_verdict(_base_evidence(p4_wave25_link1_floor_verified=False))


def test_non_bool_flag_fails_closed() -> None:
    with pytest.raises(TypeError):
        classify_verdict(_base_evidence(p1_dirichlet_scalar_functional_reproduced=1))
