"""Frozen Task-0 tests for the Wave 51 Track 10 audit reducer (W51-XUNIFIED-DESERT-COSMO-R4).

These tests pin the reducer's fail-closed behaviour, class precedence, type strictness, file
binding and the pre-registered tamper, repair, stress and coverage lists. They use synthetic
measurements only, so they hold before any probe has run.
"""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
import sys

import pytest

LANE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(LANE))
import verdict as V  # noqa: E402

GATE = V.GATE
CRITERIA = GATE["criteria"]
PRECEDENCE = ("integrity", "core", "noncore")


# ---------------------------------------------------------------- independent helpers

def _num(x) -> bool:
    return type(x) in (int, float) and x == x and x not in (float("inf"), float("-inf"))


def _holds(value, op, thr) -> bool:
    """Independent re-statement of the frozen operator semantics."""
    if op == "==":
        if type(thr) is bool:
            return type(value) is bool and value is thr
        if type(thr) is str:
            return type(value) is str and value == thr
        return _num(value) and value == thr
    if not _num(value):
        return False
    return {"<": value < thr, "<=": value <= thr, ">": value > thr, ">=": value >= thr}[op]


def _constraints(key):
    return [c for c in CRITERIA if c["key"] == key]


def _passing_value(key):
    cons = _constraints(key)
    for c in cons:
        if c["op"] == "==":
            return c["threshold"]
    cands = []
    for c in cons:
        t = c["threshold"]
        step = max(abs(t) * 1e-3, 1e-12)
        cands += [t, t - step, t + step]
    for v in cands:
        if all(_holds(v, c["op"], c["threshold"]) for c in cons):
            return v
    raise AssertionError(f"no passing value for {key}")


def _failing_value(crit):
    t, op = crit["threshold"], crit["op"]
    if op == "==":
        if type(t) is bool:
            return not t
        if type(t) is str:
            return t[::-1] if t[::-1] != t else t + "x"
        return t + 1
    step = max(abs(t) * 0.5, 1.0)
    return {"<": t, "<=": t + step, ">": t, ">=": t - step}[op]


def _all_pass_sources():
    sources = {name: {"schema": 1, "baseline": GATE["baseline"], "measurements": {}} for name in GATE["sources"]}
    for c in CRITERIA:
        sources[c["source"]]["measurements"][c["key"]] = _passing_value(c["key"])
    return sources


def _expected(sources):
    failed = {cls: False for cls in PRECEDENCE}
    for c in CRITERIA:
        v = sources[c["source"]]["measurements"][c["key"]]
        if not _holds(v, c["op"], c["threshold"]):
            failed[c["class"]] = True
    if failed["integrity"]:
        return V.INVALID
    if failed["core"]:
        return V.REFUTED
    if failed["noncore"]:
        return V.AMENDED
    return V.VERIFIED


def _write_lane(root: Path, sources: dict) -> None:
    (root / "results").mkdir(parents=True, exist_ok=True)
    files = {}
    for name, rel in GATE["sources"].items():
        p = root / rel
        p.write_text(json.dumps(sources[name], sort_keys=True, allow_nan=False) + "\n")
        files[rel] = hashlib.sha256(p.read_bytes()).hexdigest()
    (root / GATE["manifest"]).write_text(
        json.dumps({"baseline": GATE["baseline"], "files": files}, sort_keys=True) + "\n"
    )


# ---------------------------------------------------------------- gate structure and pins

def test_gate_structure_is_valid():
    V.check_gate_structure(GATE)
    assert GATE["verdicts"] == ["VERIFIED", "AMENDED", "REFUTED", "INVALID_AUDIT_FAIL_CLOSED"]
    assert (V.VERIFIED, V.AMENDED, V.REFUTED, V.INVALID) == tuple(GATE["verdicts"])
    assert len({c["id"] for c in CRITERIA}) == len(CRITERIA)
    assert {c["class"] for c in CRITERIA} == set(PRECEDENCE)


def test_pins_are_exact():
    assert GATE["baseline"] == "13da79c2f7c572b31acecbc4225a4e1188e9d71d"
    assert GATE["forbidden_ancestors"] == [
        "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
        "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
        "417c8bef2b3726c30a28f50eb7ae417347029945",
        "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
    ]
    pins = GATE["audited_pins"]
    assert pins["task0_freeze_commit"] == "d043a9f26fcc56253c08c4cd8d038c9758664973"
    assert pins["amd01_gate"]["BOUNDS_SHA256"] == "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
    art = pins["artifact_sha256"]
    assert art["results/spark_boxes.json"] == "1b824a0f647ec81f105561a952e4e7d8d75ae1253d08f788c37c476373c6d5ec"
    assert art["results/spark_controls.json"] == "67ab156b59b8ab5b17479c7b76904c1c56065ffe05fd1d96bd2acdedd25a7c72"
    assert GATE["audited_claim"] == "UNIFIED_DESERT_COSMO_R4_UNCONDITIONAL_CLOSURE"


def _threshold(cid):
    return next(c["threshold"] for c in CRITERIA if c["id"] == cid)


def test_preregistered_lists_match_integrity_counts():
    assert len(GATE["track7_tampers"]) == 4 == _threshold("I_track7_vectors_run")
    assert len(GATE["escalated_tampers"]) == 18 == _threshold("I_escalated_vectors_run")
    assert list(GATE["repair_sets"]) == ["F0", "F1", "F2", "F3", "F123"]
    assert len(GATE["repair_sets"]) == _threshold("I_repair_sets_run")
    grid = GATE["stress_grid_fragmented"]
    n = len(grid["rate_normalization_2to2"]) * len(grid["phase_space_2to2"]) * len(grid["statistics_2to2"])
    assert n == grid["count"] == 24 == _threshold("I_stress_variants_solved")
    assert len(GATE["reheating_regimes"]) == 9 == _threshold("I_regimes_solved")
    assert len(GATE["oracle_phases"]) == 8 == _threshold("I_oracle_phases_covered")
    assert len(GATE["rungs"]) == 9 == _threshold("I_wilson_rungs")
    assert len(GATE["wilson_channels"]) == 7 == _threshold("I_wilson_channels")


def test_core_set_is_the_preregistered_physics_set():
    core = {c["id"] for c in CRITERIA if c["class"] == "core"}
    assert core == {
        "B_gauge_b1_max_abs_err", "B_gauge_b2_max_abs_err", "B_threshold_sequence_errors",
        "B_threshold_handoff_errors", "B_oracle_1loop_max_rel_err", "B_boxes_pass_2sigma",
        "B_boxes_pass_3sigma", "B_angular_min_lower_bound", "B_backward_sm_min_lambda_H",
        "B_charm_fcnc_ratio", "B_vl_tau_max_s",
        "C_reheat_min_T_over_MPhi1", "C_stress_min_T_frag_over_MPhi1", "C_walls_min_Tann_over_Tdom",
        "C_walls_formation_precedes_annihilation", "C_lepto_max_sigma_offset", "C_lepto_max_rel_spread",
        "C_gauge_min_rate_over_H_total", "C_neff_3gen_worst_case_planck95",
        "D_flavor_top_phi_abs_max", "D_amd_1x_admissible", "D_amd_2x_admissible",
        "D_amd_controls_native_match", "D_repair_F123_closure",
    }
    counts = {cls: sum(1 for c in CRITERIA if c["class"] == cls) for cls in PRECEDENCE}
    assert counts == {"integrity": 37, "core": 24, "noncore": 35}


def test_spark_guardrails_are_frozen():
    sp = GATE["spark"]
    assert sp["host"] == "spark-0808" and "address" not in sp
    assert sp["max_workers"] == 3 == _threshold("I_spark_workers")
    assert sp["thread_caps"] == {"OPENBLAS_NUM_THREADS": "2", "OMP_NUM_THREADS": "2"}
    assert sp["min_mem_available_KiB"] == 4 * 1024 * 1024 == _threshold("I_spark_mem_available_KiB")
    assert sp["max_rss_KiB"] == 2441406 == _threshold("I_spark_peak_rss_KiB")
    assert 2441406 * 1024 <= 2_500_000_000
    assert sp["max_snapshot_gzip_bytes"] == 2_500_000 == _threshold("I_spark_snapshot_gzip_bytes")
    assert sp["snapshot_base"] == GATE["forbidden_ancestors"][3]


# ---------------------------------------------------------------- reducer behaviour

def test_all_pass_is_verified():
    out = V.evaluate(_all_pass_sources())
    assert out["verdict"] == V.VERIFIED
    assert all(not ids for ids in out["failed"].values())


@pytest.mark.parametrize("crit", CRITERIA, ids=[c["id"] for c in CRITERIA])
def test_single_failure_follows_precedence(crit):
    src = _all_pass_sources()
    src[crit["source"]]["measurements"][crit["key"]] = _failing_value(crit)
    expected = _expected(src)
    assert expected == {"integrity": V.INVALID, "core": V.REFUTED, "noncore": V.AMENDED}[crit["class"]] or (
        crit["class"] == "noncore" and expected == V.REFUTED
    )
    assert V.evaluate(src)["verdict"] == expected
    assert crit["id"] in V.evaluate(src)["failed"][crit["class"]]


@pytest.mark.parametrize("crit", [c for c in CRITERIA if c["op"] != "=="], ids=lambda c: c["id"])
def test_numeric_boundary_semantics(crit):
    src = _all_pass_sources()
    others = [c for c in _constraints(crit["key"]) if c["id"] != crit["id"]]
    t = crit["threshold"]
    src[crit["source"]]["measurements"][crit["key"]] = t
    out = V.evaluate(src)
    at_threshold_passes = crit["op"] in ("<=", ">=")
    assert out["outcomes"][crit["id"]]["pass"] is at_threshold_passes
    for c in others:
        assert out["outcomes"][c["id"]]["pass"] is _holds(t, c["op"], c["threshold"])


def test_core_dominates_noncore_and_integrity_dominates_core():
    src = _all_pass_sources()
    nc = next(c for c in CRITERIA if c["class"] == "noncore" and len(_constraints(c["key"])) == 1)
    co = next(c for c in CRITERIA if c["class"] == "core" and len(_constraints(c["key"])) == 1)
    it = next(c for c in CRITERIA if c["class"] == "integrity")
    src[nc["source"]]["measurements"][nc["key"]] = _failing_value(nc)
    assert V.evaluate(src)["verdict"] == V.AMENDED
    src[co["source"]]["measurements"][co["key"]] = _failing_value(co)
    assert V.evaluate(src)["verdict"] == V.REFUTED
    src[it["source"]]["measurements"][it["key"]] = _failing_value(it)
    assert V.evaluate(src)["verdict"] == V.INVALID


@pytest.mark.parametrize("key", sorted({c["key"] for c in CRITERIA}))
def test_missing_measurement_fails_closed(key, tmp_path):
    src = _all_pass_sources()
    name = next(c["source"] for c in CRITERIA if c["key"] == key)
    del src[name]["measurements"][key]
    _write_lane(tmp_path, src)
    out = V.reduce_dir(tmp_path)
    assert out["verdict"] == V.INVALID and "missing measurement" in out["incomplete"]


@pytest.mark.parametrize("bad", [True, "1", None, [1], {"v": 1}])
def test_numeric_type_strictness(bad, tmp_path):
    src = _all_pass_sources()
    crit = next(c for c in CRITERIA if c["op"] in ("<", "<=", ">", ">="))
    src[crit["source"]]["measurements"][crit["key"]] = bad
    _write_lane(tmp_path, src)
    assert V.reduce_dir(tmp_path)["verdict"] == V.INVALID


@pytest.mark.parametrize("bad", [1, "true", None])
def test_bool_type_strictness(bad, tmp_path):
    src = _all_pass_sources()
    crit = next(c for c in CRITERIA if type(c["threshold"]) is bool)
    src[crit["source"]]["measurements"][crit["key"]] = bad
    _write_lane(tmp_path, src)
    assert V.reduce_dir(tmp_path)["verdict"] == V.INVALID


def test_string_type_strictness(tmp_path):
    src = _all_pass_sources()
    crit = next(c for c in CRITERIA if type(c["threshold"]) is str)
    src[crit["source"]]["measurements"][crit["key"]] = 13
    _write_lane(tmp_path, src)
    assert V.reduce_dir(tmp_path)["verdict"] == V.INVALID


def test_numeric_equality_rejects_bool(tmp_path):
    src = _all_pass_sources()
    crit = next(c for c in CRITERIA if c["op"] == "==" and type(c["threshold"]) is int and c["threshold"] == 0)
    src[crit["source"]]["measurements"][crit["key"]] = False
    _write_lane(tmp_path, src)
    assert V.reduce_dir(tmp_path)["verdict"] == V.INVALID


# ---------------------------------------------------------------- file binding

def test_file_round_trip_verified(tmp_path):
    _write_lane(tmp_path, _all_pass_sources())
    assert V.reduce_dir(tmp_path)["verdict"] == V.VERIFIED


def test_manifest_digest_mismatch_fails_closed(tmp_path):
    _write_lane(tmp_path, _all_pass_sources())
    p = tmp_path / GATE["sources"]["probe_c"]
    obj = json.loads(p.read_text())
    obj["note"] = "edited after manifest"
    p.write_text(json.dumps(obj, sort_keys=True) + "\n")
    out = V.reduce_dir(tmp_path)
    assert out["verdict"] == V.INVALID and "digest" in out["incomplete"]


@pytest.mark.parametrize("field,value", [("baseline", "0" * 40), ("schema", 2)])
def test_wrong_binding_fails_closed(field, value, tmp_path):
    src = _all_pass_sources()
    src["probe_d"][field] = value
    _write_lane(tmp_path, src)
    assert V.reduce_dir(tmp_path)["verdict"] == V.INVALID


def test_missing_source_and_extra_manifest_entry_fail_closed(tmp_path):
    _write_lane(tmp_path, _all_pass_sources())
    man_path = tmp_path / GATE["manifest"]
    man = json.loads(man_path.read_text())
    man["files"]["results/extra.json"] = "0" * 64
    man_path.write_text(json.dumps(man, sort_keys=True) + "\n")
    assert V.reduce_dir(tmp_path)["verdict"] == V.INVALID
    _write_lane(tmp_path, _all_pass_sources())
    (tmp_path / GATE["sources"]["lean"]).unlink()
    assert V.reduce_dir(tmp_path)["verdict"] == V.INVALID


def test_nonfinite_json_constant_fails_closed(tmp_path):
    _write_lane(tmp_path, _all_pass_sources())
    p = tmp_path / GATE["sources"]["probe_b"]
    text = p.read_text().replace('"B_angular_min_lower_bound": ', '"B_angular_min_lower_bound": NaN, "unused": ', 1)
    p.write_text(text)
    man_path = tmp_path / GATE["manifest"]
    man = json.loads(man_path.read_text())
    man["files"][GATE["sources"]["probe_b"]] = hashlib.sha256(p.read_bytes()).hexdigest()
    man_path.write_text(json.dumps(man, sort_keys=True) + "\n")
    assert V.reduce_dir(tmp_path)["verdict"] == V.INVALID


def test_manifest_baseline_mismatch_fails_closed(tmp_path):
    _write_lane(tmp_path, _all_pass_sources())
    man_path = tmp_path / GATE["manifest"]
    man = json.loads(man_path.read_text())
    man["baseline"] = "f" * 40
    man_path.write_text(json.dumps(man, sort_keys=True) + "\n")
    assert V.reduce_dir(tmp_path)["verdict"] == V.INVALID


def test_malformed_gate_fails_closed():
    bad = copy.deepcopy(GATE)
    bad["criteria"].append(copy.deepcopy(bad["criteria"][0]))
    with pytest.raises(V.Incomplete):
        V.check_gate_structure(bad)
    bad = copy.deepcopy(GATE)
    bad["criteria"][0]["op"] = "!="
    with pytest.raises(V.Incomplete):
        V.check_gate_structure(bad)
    bad = copy.deepcopy(GATE)
    bad["criteria"][-1]["class"] = "advisory"
    with pytest.raises(V.Incomplete):
        V.check_gate_structure(bad)
