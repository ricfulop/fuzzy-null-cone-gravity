"""Comprehensive verification, input-mutation, and 100% handoff-leaf tamper suite for Wave 25 X-C2a."""

from __future__ import annotations

import copy
from pathlib import Path
import subprocess
from typing import Any

import pytest

from audit_k2_anomalies import analyze_spectrum_anomalies
from audit_k3_parity import analyze_model_k3
from audit_k4_dilaton import verify_f2_holomorphic_meson_protection_and_gauge_invariance, verify_single_condensate_runaway
from figures import PDF_PATH, PNG_PATH
from lean_verify import LEAN_FILE, STANDARD_AXIOMS
from reproduce import (
    FROZEN_GATE_SHA256,
    GATE_PATH,
    HANDOFF_PATH,
    canonical_json_bytes,
    validate_handoff,
    verify_pdf_arial_only,
)
from spectra import (
    F1_RADII_SQ,
    F1_SPECTRUM,
    F1_U1_BASIS,
    F2_RADII_SQ,
    F2_SPECTRUM,
    F2_U1_BASIS,
    MatterRow,
    load_strict_json,
    sha256_bytes,
    sha256_file,
)
from verdict import reduce_verdict

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _walk_scalar_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[Any, ...]]:
    """Return paths to every scalar leaf inside nested dict/list structures."""
    paths: list[tuple[Any, ...]] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            paths.extend(_walk_scalar_leaf_paths(v, prefix + (k,)))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            paths.extend(_walk_scalar_leaf_paths(v, prefix + (idx,)))
    else:
        paths.append(prefix)
    return paths


def _mutate_leaf(root: Any, path: tuple[Any, ...]) -> None:
    cur = root
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if isinstance(val, bool):
        cur[last] = not val
    elif isinstance(val, int):
        cur[last] = val + 1
    elif isinstance(val, float):
        cur[last] = val + 0.12345
    elif isinstance(val, str):
        cur[last] = val + "_tampered"
    elif val is None:
        cur[last] = "non_null_tamper"
    else:
        raise TypeError(f"Unexpected leaf type {type(val)} at {path}")


def test_frozen_design_gate_immutability_pin():
    assert sha256_file(GATE_PATH) == FROZEN_GATE_SHA256


def test_git_provenance_and_quarantine_exclusion():
    gate = load_strict_json(GATE_PATH)
    rc_base = subprocess.run(
        ["git", "merge-base", "--is-ancestor", gate["baseline_commit"], "HEAD"],
        cwd=REPO_ROOT,
        check=False,
    ).returncode
    assert rc_base == 0
    for q in gate["quarantined_commits"]:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", q, "HEAD"],
            cwd=REPO_ROOT,
            check=False,
        ).returncode
        assert rc == 1, f"Quarantined commit {q} found in ancestry!"


def test_all_probe_json_files_and_handoff_are_strict_and_consistent():
    k1 = load_strict_json(HERE / "k1_c2a_g0_audit.json")
    k2 = load_strict_json(HERE / "k2_gs_anomalies.json")
    k3 = load_strict_json(HERE / "k3_dflat_parity.json")
    k4 = load_strict_json(HERE / "k4_dilaton_stabilization.json")
    k5 = load_strict_json(HERE / "lean_status.json")
    handoff = load_strict_json(HANDOFF_PATH)

    validate_handoff(handoff)
    payload = handoff["payload"]

    assert k1["grade"] == "PASS_CONDITIONAL"
    assert k1["all_pinned_sha256_match"] is True
    assert k1["quarantine_clean"] is True
    assert k1["isolated_pytest_replay"]["returncode"] == 0

    assert k2["grade"] == "VERIFIED_PASS"
    assert k3["grade"] == "OBSTRUCTED_SCOPED"
    assert k4["grade"] == "OBSTRUCTED_SCOPED"
    assert k5["grade"] == "VERIFIED_PASS"

    assert payload["overall_verdict"] == "SCOPED_OBSTRUCTION"
    assert payload["probe_grades"]["K6_repro_hygiene"] == "VERIFIED_PASS"
    assert payload["guardrails"]["remote_spend_usd"] == 0
    assert payload["guardrails"]["gpu_runs"] == 0
    assert payload["guardrails"]["heavy_local_jobs"] == 0
    assert payload["guardrails"]["dfp_class3_excluded"] is True

    # Verify every artifact SHA-256 recorded in handoff matches on-disk files
    for rel_path, expected_hash in payload["artifact_sha256"].items():
        disk_path = HERE / rel_path
        assert disk_path.is_file(), f"Missing artifact {rel_path}"
        assert sha256_file(disk_path) == expected_hash


def test_handoff_100_percent_leaf_tamper_detection():
    handoff = load_strict_json(HANDOFF_PATH)
    validate_handoff(handoff)
    leaf_paths = _walk_scalar_leaf_paths(handoff["payload"])
    assert len(leaf_paths) >= 40

    for path in leaf_paths:
        tampered = copy.deepcopy(handoff)
        _mutate_leaf(tampered["payload"], path)
        with pytest.raises(ValueError, match="SHA-256 mismatch"):
            validate_handoff(tampered)

    # Also verify semantic invariants even if attacker recomputes payload_sha256
    for field, bad_val, match_msg in [
        (("design_gate_sha256",), "0" * 64, "frozen gate pin"),
        (("overall_verdict",), "C1_C2_PATH_OPEN_UNOBSTRUCTED", "reduced SCOPED_OBSTRUCTION"),
    ]:
        tampered = copy.deepcopy(handoff)
        cur = tampered["payload"]
        for k in field[:-1]:
            cur = cur[k]
        cur[field[-1]] = bad_val
        tampered["payload_sha256"] = sha256_bytes(canonical_json_bytes(tampered["payload"]))
        with pytest.raises(ValueError, match=match_msg):
            validate_handoff(tampered)


def test_k2_input_mutation_breaks_gs_universality():
    # Mutating a single U(1)_3 charge of S0 in F2 from -6 to -5 must immediately break linear & cubic GS universality
    mutated_f2 = tuple(
        MatterRow(r.name, r.sector, r.multiplicity, r.hid_rep, r.su5_rep, (0, 0, -5, 0))
        if r.name == "S0"
        else r
        for r in F2_SPECTRUM
    )
    res = analyze_spectrum_anomalies(
        "F2_mut", mutated_f2, F2_RADII_SQ, 3, (1, 1), ("SU(2)_a", "SU(2)_b"), F2_U1_BASIS
    )
    assert res["linear_gs_universality_exact"] is False
    assert res["cubic_gs_universality_ratio_2_exact"] is False

    # Mutating one F1 charge breaks F1 cubic universality
    mutated_f1 = tuple(
        MatterRow(r.name, r.sector, r.multiplicity, r.hid_rep, r.su5_rep, (5, 0, 0, 0))
        if r.name == "SU_6"
        else r
        for r in F1_SPECTRUM
    )
    res1 = analyze_spectrum_anomalies(
        "F1_mut", mutated_f1, F1_RADII_SQ, 3, (1,), ("SU(3)_hid",), F1_U1_BASIS
    )
    assert res1["linear_gs_universality_exact"] is False
    assert res1["cubic_gs_universality_ratio_2_exact"] is False


def test_k3_input_mutation_with_synthetic_126_like_even_qchi_singlet():
    # Adding a synthetic SO(10) 126-like singlet with Q = (0, 4, 0, 0) => Q_X = 20 => Q_chi = +10 (EVEN!)
    # must flip has_even_qchi_126_like_scalar to True!
    syn_f2 = F2_SPECTRUM + (MatterRow("SYN_126", "U", 1, "(1,1)", "1", (0, 4, 0, 0)),)
    res = analyze_model_k3("F2_syn", syn_f2, F2_U1_BASIS, (0, 5, 0, 1), 2, {})
    assert res["so10_u1_chi_theorem"]["all_nonzero_singlets_qchi_odd"] is False
    assert res["so10_u1_chi_theorem"]["has_even_qchi_126_like_scalar"] is True


def test_k4_analytic_invariants():
    run = verify_single_condensate_runaway()
    assert run["local_minima_count_on_positive_reals"] == 0
    assert run["critical_point_type"] == "UNSTABLE_GLOBAL_MAXIMUM"

    hol = verify_f2_holomorphic_meson_protection_and_gauge_invariance()
    assert hol["hb_t2_unliftable_by_any_holomorphic_singlet_monomial"] is True
    assert hol["required_5q3_minus_q4"] == 30
    assert hol["instanton_u1_3_gauge_invariance"]["both_nonperturbative_superpotentials_exact_U1_invariant"] is True


def test_k5_lean_status_and_file_hygiene():
    k5 = load_strict_json(HERE / "lean_status.json")
    assert k5["grade"] == "VERIFIED_PASS"
    assert k5["pure_init_zero_imports"] is True
    assert k5["forbidden_word_hits"] == []
    assert k5["warning_count"] == 0
    assert k5["theorem_count"] == 24
    assert k5["axioms_audited_count"] == 24
    assert k5["standard_axioms_only"] is True
    assert set(k5["axioms_used"]).issubset(STANDARD_AXIOMS)
    assert k5["mutation_count"] == 8
    assert k5["mutations_rejected"] == 8
    assert k5["all_mutations_rejected"] is True
    assert k5["lean_file_sha256"] == sha256_file(LEAN_FILE)


def test_k6_figure_arial_only_and_folder_hygiene():
    assert PNG_PATH.is_file() and PNG_PATH.stat().st_size > 50_000
    assert PDF_PATH.is_file() and PDF_PATH.stat().st_size > 15_000
    fonts = verify_pdf_arial_only(PDF_PATH)
    assert fonts["arial_only_verified"] is True
    assert set(fonts["fonts_detected"]).issubset({"ArialMT", "Arial-BoldMT"})

    # Check zero banned 3-letter token and zero control bytes in all text files
    for p in sorted(HERE.rglob("*")):
        if not p.is_file():
            continue
        if p.suffix.lower() in {".png", ".pdf", ".pyc"} or "__pycache__" in p.parts:
            continue
        raw = p.read_bytes()
        for idx, b in enumerate(raw):
            assert b >= 32 or b in (9, 10, 13), f"Control byte {b} at offset {idx} in {p.name}"
        text = raw.decode("utf-8")
        assert BANNED_TOKEN not in text.lower(), f"Banned token found in {p.name}"

    # Check decisions.tsv has no duplicate lines
    dec_lines = [ln for ln in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(dec_lines) == len(set(dec_lines)), "Duplicate rows in decisions.tsv"

    # Check report.md ends with ## Honest Open Limits section
    report_text = (HERE / "report.md").read_text(encoding="utf-8")
    assert "\n## Honest Open Limits\n" in report_text
    last_h2 = [ln for ln in report_text.splitlines() if ln.startswith("## ")][-1]
    assert last_h2 == "## Honest Open Limits"


def test_verdict_reducer_grade_flip_coverage():
    actual = {
        "K1_c2a_g0_audit": "PASS_CONDITIONAL",
        "K2_full_spectrum_gs_anomalies": "VERIFIED_PASS",
        "K3_c2_dflat_matter_parity": "OBSTRUCTED_SCOPED",
        "K4_c1_dilaton_stabilization": "OBSTRUCTED_SCOPED",
        "K5_lean_formalization": "VERIFIED_PASS",
        "K6_repro_hygiene": "VERIFIED_PASS",
    }
    assert reduce_verdict(actual) == "SCOPED_OBSTRUCTION"
    flip_k3 = {**actual, "K3_c2_dflat_matter_parity": "PASS_CONDITIONAL"}
    assert reduce_verdict(flip_k3) == "CONDITIONAL_C1_C2_OPEN"
    flip_fail = {**actual, "K2_full_spectrum_gs_anomalies": "FAIL"}
    assert reduce_verdict(flip_fail) == "FAIL_AUDIT"
