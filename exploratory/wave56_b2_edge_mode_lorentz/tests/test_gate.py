"""Frozen Task-0 fail-closed gate tests (>= 15 negative tamper fixtures) for Wave 56 Track 1."""
from __future__ import annotations

from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("wave56_b2_frozen_gate", ROOT / "verdict.py")
assert SPEC is not None and SPEC.loader is not None
GATE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(GATE)


def _dummy_digests() -> dict[str, str]:
    return {k: sha256(k.encode("ascii")).hexdigest() for k in GATE.DIGEST_FILES}


def base_partial_evidence() -> dict:
    """Synthetic evidence exercising the PARTIAL_ESCAPE_WITH_BOUNDARY_COST branch."""
    return {
        "schema": "ncqg_wave56_b2_edge_mode_lorentz_v1",
        "schema_version": 1,
        "track": "W56-B2-EDGE-MODE-LORENTZ",
        "baseline_commit": "7cadd47d194db240cd3fbf5269311d3fa31ad5a0",
        "custody": dict.fromkeys(GATE.DESIGN["custody_keys"], "pass"),
        "pillars": dict.fromkeys(GATE.DESIGN["pillar_keys"], "pass"),
        "metrics": {
            "inv1_baseline": {
                "dimension": 480,
                "gauss_violations": 0,
                "flux0_dim": 256,
                "flux1_dim": 224,
                "stress_norm": 8.788626737872,
                "t_even_norm": 8.5,
                "t_odd_norm": 2.0,
                "t_even_max_sector_norm": 8.5,
            },
            "e1_edge_modes": {
                "t_even_norm_floor_min_ratio": 1.0,
                "t_even_qcorner_violating_deform_ratio": 1.0,
                "t_odd_same_sector_norm_ratio": 1.0,
                "t_odd_covariant_edge_rotboost_rel": 1e-14,
                "t_odd_covariant_edge_boostboost_rel": 1.0,
                "u1_control_t_even_floor_ratio": 1.0,
                "u1_control_t_odd_covariant_rotboost_rel": 1e-14,
            },
            "e2_matter_covariant": {
                "scalar_active_LM_full_shell_ratio": 1.0,
                "entangling_full_shell_ratio": 1.0,
                "entangling_interior_edge_amplification_min": 1.0,
                "vector_rotboost_max_rel": 1e-14,
                "vector_hermitian_trunc_boostboost_rel": 0.5,
                "vector_nonhermitian_coboundary_all15_rel": 1e-14,
                "vector_nonhermitian_noncoboundary_boostboost_rel": 1.0,
            },
            "e3a_clock_1d": {
                "commutator_interior_err": 0.0,
                "commutator_boundary_spike_ratio": 1.0,
                "full_op_norm_at_K128_over_lamT": 128.0,
                "headroom_single_rel_min_rel": 1e-10,
                "so3_breaking_norm": 1.0,
                "so3_exact_fixed_axis_floor_ratio": 1.0,
            },
            "e3b_clock_3d_covariant": {
                "so3_closure_err": 1e-15,
                "hermiticity_err": 0.0,
                "headroom_all15_max_rel": 1e-9,
                "headroom_exp_decay_ratio": 1e-7,
                "full_op_norm_max_rel": 16.0,
                "fixed_axis_scalar_so3_exact_floor_ratio": 1.0,
            },
        },
        "counts": {
            "lean_theorems": 24,
            "lean_mutations_killed": 24,
            "lean_axioms": 0,
            "lean_imports": 0,
            "lean_sorry": 0,
            "lean_warnings": 0,
            "gigalean_pins_checked": 3,
            "gigalean_sorry_total": 0,
            "gigalean_axiom_total": 0,
            "gigalean_vbm_writes": 0,
            "figures_rendered": 3,
            "figure_raster_images_total": 0,
            "gate_tamper_fixtures_total": 18,
            "gate_tamper_fixtures_rejected": 18,
            "paid_compute_usd_cents": 0,
            "spark_jobs_launched": 0,
        },
        "digests": _dummy_digests(),
    }


def _write_matching_tree(tmp_path: Path, ev: dict) -> Path:
    for dkey, rel in GATE.DIGEST_FILES.items():
        p = tmp_path / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        payload = f"fixture:{dkey}\n".encode("ascii")
        p.write_bytes(payload)
        ev["digests"][dkey] = sha256(payload).hexdigest()
    ev_path = tmp_path / "results" / "evidence.json"
    ev_path.parent.mkdir(parents=True, exist_ok=True)
    ev_path.write_bytes(GATE.dump_json(ev))
    return ev_path


def test_three_positive_verdict_tiers(tmp_path):
    # Tier 1: PARTIAL_ESCAPE_WITH_BOUNDARY_COST
    ev_part = base_partial_evidence()
    ev_path = _write_matching_tree(tmp_path / "partial", ev_part)
    assert GATE.classify(ev_part, base_dir=tmp_path / "partial") == "PARTIAL_ESCAPE_WITH_BOUNDARY_COST"
    cli = subprocess.check_output(
        [sys.executable, "-B", str(ROOT / "verdict.py"), str(ev_path)], text=True
    )
    assert cli.strip() == "PARTIAL_ESCAPE_WITH_BOUNDARY_COST"

    # Tier 2: EDGE_MODE_LORENTZ_ESCAPE_VERIFIED (no boundary spike & fixed-axis scalar closed)
    ev_esc = base_partial_evidence()
    ev_esc["metrics"]["e3b_clock_3d_covariant"]["full_op_norm_max_rel"] = 1e-9
    ev_esc["metrics"]["e3b_clock_3d_covariant"]["fixed_axis_scalar_so3_exact_floor_ratio"] = 1e-9
    _write_matching_tree(tmp_path / "escape", ev_esc)
    assert GATE.classify(ev_esc, base_dir=tmp_path / "escape") == "EDGE_MODE_LORENTZ_ESCAPE_VERIFIED"

    # Tier 3: OBSTRUCTED_NONFACTORIZED_NO_GO (every mechanism retains O(1) obstruction)
    ev_obs = base_partial_evidence()
    ev_obs["metrics"]["e1_edge_modes"]["t_odd_covariant_edge_rotboost_rel"] = 1.0
    ev_obs["metrics"]["e2_matter_covariant"]["vector_rotboost_max_rel"] = 1.0
    ev_obs["metrics"]["e3a_clock_1d"]["headroom_single_rel_min_rel"] = 1.0
    ev_obs["metrics"]["e3b_clock_3d_covariant"]["headroom_all15_max_rel"] = 1.0
    _write_matching_tree(tmp_path / "obstructed", ev_obs)
    assert GATE.classify(ev_obs, base_dir=tmp_path / "obstructed") == "OBSTRUCTED_NONFACTORIZED_NO_GO"


def _build_negative_tamper_fixtures(tmp_path: Path) -> list[tuple[str, str]]:
    """Return 20 distinct fail-closed tamper fixtures returning (fixture_id, cli_verdict)."""
    fixtures: list[tuple[str, str]] = []

    def run_json_fixture(fid: str, raw_bytes: bytes, *, use_base_dir: Path | None = None) -> None:
        fpath = tmp_path / f"{fid}.json"
        fpath.write_bytes(raw_bytes)
        cmd = [sys.executable, "-B", str(ROOT / "verdict.py"), str(fpath)]
        if use_base_dir is None:
            cmd.append("--schema-only")
        else:
            cmd.extend(["--base-dir", str(use_base_dir)])
        out = subprocess.check_output(cmd, text=True).strip()
        fixtures.append((fid, out))

    def run_mutated_dict(fid: str, mutator) -> None:
        ev = base_partial_evidence()
        mutator(ev)
        run_json_fixture(fid, json.dumps(ev, allow_nan=True).encode("utf-8"))

    # T01: bool injected into int count field
    run_mutated_dict("T01_bool_in_int_count", lambda e: e["counts"].__setitem__("lean_axioms", False))
    # T02: bool injected into float metric field
    run_mutated_dict(
        "T02_bool_in_float_metric",
        lambda e: e["metrics"]["e1_edge_modes"].__setitem__("t_even_norm_floor_min_ratio", True),
    )
    # T03: NaN in numeric metric field
    run_mutated_dict(
        "T03_nan_metric",
        lambda e: e["metrics"]["e2_matter_covariant"].__setitem__("vector_rotboost_max_rel", float("nan")),
    )
    # T04: +Infinity in numeric metric field
    run_mutated_dict(
        "T04_inf_metric",
        lambda e: e["metrics"]["e3b_clock_3d_covariant"].__setitem__("full_op_norm_max_rel", float("inf")),
    )
    # T05: binary64 overflow literal (1e309) in raw JSON
    raw_t05 = GATE.dump_json(base_partial_evidence()).replace(b"16.0", b"1e309", 1)
    run_json_fixture("T05_binary64_overflow_1e309", raw_t05)
    # T06: negative norm in metric field
    run_mutated_dict(
        "T06_negative_norm",
        lambda e: e["metrics"]["e3b_clock_3d_covariant"].__setitem__("so3_closure_err", -1e-16),
    )
    # T07: negative count field
    run_mutated_dict("T07_negative_count", lambda e: e["counts"].__setitem__("lean_warnings", -1))
    # T08: undeclared top-level key
    run_mutated_dict("T08_extra_top_key", lambda e: e.__setitem__("injected_top", 1))
    # T09: undeclared nested metric key
    run_mutated_dict(
        "T09_extra_nested_metric_key",
        lambda e: e["metrics"]["e1_edge_modes"].__setitem__("hidden_escape", 0.0),
    )
    # T10: duplicate JSON key at raw byte boundary
    raw_t10 = GATE.dump_json(base_partial_evidence()).replace(
        b'"schema_version": 1,', b'"schema_version": 1, "schema_version": 1,', 1
    )
    run_json_fixture("T10_duplicate_json_key", raw_t10)
    # T11: unicode-escaped duplicate JSON key
    raw_t11 = GATE.dump_json(base_partial_evidence()).replace(
        b'"lean_axioms": 0,', b'"\\u006cean_axioms": 99, "lean_axioms": 0,', 1
    )
    run_json_fixture("T11_escaped_duplicate_key", raw_t11)
    # T12: missing digest key
    run_mutated_dict("T12_missing_digest_key", lambda e: e["digests"].pop("lean_source_sha256"))
    # T13: malformed non-64-hex digest value
    run_mutated_dict(
        "T13_malformed_digest_hex", lambda e: e["digests"].__setitem__("e1_results_sha256", "not-a-sha256")
    )
    # T14: on-disk file SHA-256 mismatch
    ev_t14 = base_partial_evidence()
    tree_t14 = tmp_path / "tree_t14"
    _write_matching_tree(tree_t14, ev_t14)
    (tree_t14 / "results" / "e1_edge_modes.json").write_bytes(b"tampered-after-signing\n")
    run_json_fixture("T14_disk_digest_mismatch", GATE.dump_json(ev_t14), use_base_dir=tree_t14)
    # T15: missing on-disk evidence file
    ev_t15 = base_partial_evidence()
    tree_t15 = tmp_path / "tree_t15"
    _write_matching_tree(tree_t15, ev_t15)
    (tree_t15 / "lean" / "Wave56B2EdgeModeLorentz.lean").unlink()
    run_json_fixture("T15_missing_disk_source_file", GATE.dump_json(ev_t15), use_base_dir=tree_t15)
    # T16: nonzero GigaLean VBM writes
    run_mutated_dict("T16_nonzero_vbm_writes", lambda e: e["counts"].__setitem__("gigalean_vbm_writes", 1))
    # T17: unkilled Lean mutation
    run_mutated_dict(
        "T17_unkilled_lean_mutation", lambda e: e["counts"].__setitem__("lean_mutations_killed", 23)
    )
    # T18: custody status unresolved/fail
    run_mutated_dict(
        "T18_custody_fail", lambda e: e["custody"].__setitem__("forbidden_ancestors_absent", "fail")
    )
    # T19: nonzero Spark launch or paid spend
    run_mutated_dict("T19_spark_launch_disallowed", lambda e: e["counts"].__setitem__("spark_jobs_launched", 1))
    # T20: INV-1 flux sector dimension sum mismatch
    run_mutated_dict(
        "T20_inv1_flux_dim_mismatch",
        lambda e: e["metrics"]["inv1_baseline"].__setitem__("flux0_dim", 240),
    )
    return fixtures


def test_twenty_fail_closed_tamper_fixtures(tmp_path):
    results = _build_negative_tamper_fixtures(tmp_path)
    assert len(results) >= 15
    assert len(results) == 20
    for fid, verdict in results:
        assert verdict == "INVALID_FAIL_CLOSED", f"{fid} returned {verdict}"


def test_in_process_bool_and_nonfinite_rejection():
    ev = base_partial_evidence()
    ev["schema_version"] = True
    assert GATE.classify(ev) == "INVALID_FAIL_CLOSED"

    ev2 = base_partial_evidence()
    ev2["metrics"]["inv1_baseline"]["dimension"] = 480.0
    assert GATE.classify(ev2) == "INVALID_FAIL_CLOSED"

    ev3 = base_partial_evidence()
    ev3["counts"]["figure_raster_images_total"] = 1
    assert GATE.classify(ev3) == "INVALID_FAIL_CLOSED"

    ev4 = base_partial_evidence()
    ev4["metrics"]["e3a_clock_1d"]["commutator_boundary_spike_ratio"] = 0.0
    assert GATE.classify(ev4) == "INVALID_FAIL_CLOSED"


def test_task0_hygiene():
    GATE.hygiene(ROOT)
    for rel in GATE.DESIGN["frozen_files"]:
        assert (ROOT / rel).is_file(), f"missing frozen file: {rel}"
