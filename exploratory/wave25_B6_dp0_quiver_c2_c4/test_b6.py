"""Verification, input-mutation, and 100% handoff-leaf tamper suite for Wave 25 B6."""

from __future__ import annotations

import copy
from pathlib import Path
import subprocess
from typing import Any

import pytest

from audit_q2_dp0_quivers import analyze_case_i_dp0_rpv_and_runaway, analyze_case_ii_pure_d3_and_so8_flavor
from audit_q3_escapes import analyze_dp1_orientifolds, analyze_f0_orientifolds, analyze_h11_minus_exchanged_dp0
from b6_common import (
    FROZEN_GATE_SHA256,
    GATE_PATH,
    HERE,
    REPO_ROOT,
    canonical_json_bytes,
    load_strict_json,
    sha256_bytes,
    sha256_file,
)
from figures import PDF_PATH, PNG_PATH
from lean_verify import LEAN_FILE, STANDARD_AXIOMS
from reproduce import HANDOFF_PATH, validate_handoff, verify_pdf_arial_only
from verdict import reduce_verdict

BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _walk_scalar_leaves(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[Any, ...]]:
    out: list[tuple[Any, ...]] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            out.extend(_walk_scalar_leaves(v, prefix + (k,)))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            out.extend(_walk_scalar_leaves(v, prefix + (i,)))
    else:
        out.append(prefix)
    return out


def _mutate_leaf(root: Any, path: tuple[Any, ...]) -> None:
    cur = root
    for k in path[:-1]:
        cur = cur[k]
    last = path[-1]
    val = cur[last]
    if isinstance(val, bool):
        cur[last] = not val
    elif isinstance(val, int):
        cur[last] = val + 1
    elif isinstance(val, float):
        cur[last] = val + 0.25
    elif isinstance(val, str):
        cur[last] = val + "_tampered"
    else:
        cur[last] = "tampered"


def test_frozen_design_gate_sha256_pin():
    assert sha256_file(GATE_PATH) == FROZEN_GATE_SHA256


def test_git_provenance_and_quarantine():
    gate = load_strict_json(GATE_PATH)
    assert (
        subprocess.run(
            ["git", "merge-base", "--is-ancestor", gate["baseline_commit"], "HEAD"],
            cwd=REPO_ROOT,
            check=False,
        ).returncode
        == 0
    )
    for q in gate["quarantined_commits"]:
        assert (
            subprocess.run(
                ["git", "merge-base", "--is-ancestor", q, "HEAD"],
                cwd=REPO_ROOT,
                check=False,
            ).returncode
            == 1
        )


def test_all_probe_outputs_and_handoff_consistent():
    q1 = load_strict_json(HERE / "q1_involution_classification.json")
    q2 = load_strict_json(HERE / "q2_dp0_quivers.json")
    q3 = load_strict_json(HERE / "q3_escape_hatches.json")
    q4 = load_strict_json(HERE / "q4_freed_witten_torsion.json")
    q5 = load_strict_json(HERE / "lean_status.json")
    handoff = load_strict_json(HANDOFF_PATH)

    validate_handoff(handoff)
    payload = handoff["payload"]

    assert q1["grade"] == "VERIFIED_PASS"
    assert q1["all_pinned_inputs_matched"] is True
    assert q1["summary"]["case_i_s_is_o7_true_count"] == 0
    assert q1["summary"]["case_ii_s_is_o7_false_o7_hitting_S_count"] == 11

    assert q2["grade"] == "OBSTRUCTED_SCOPED"
    assert q3["grade"] == "PASS_CONDITIONAL"
    assert q4["grade"] == "PASS_CONDITIONAL"
    assert q5["grade"] == "VERIFIED_PASS"

    assert payload["overall_verdict"] == "CONDITIONAL_ESCAPE_HATCH_OPEN"
    assert payload["probe_grades"]["Q6_repro_hygiene"] == "VERIFIED_PASS"
    assert payload["guardrails"]["remote_spend_usd"] == 0
    assert payload["guardrails"]["gpu_runs"] == 0
    assert payload["guardrails"]["heavy_local_jobs"] == 0

    for rel, expected in payload["artifact_sha256"].items():
        p = HERE / rel
        assert p.is_file(), f"Missing artifact {rel}"
        assert sha256_file(p) == expected


def test_handoff_100_percent_leaf_tamper_detection():
    handoff = load_strict_json(HANDOFF_PATH)
    validate_handoff(handoff)
    leaves = _walk_scalar_leaves(handoff["payload"])
    assert len(leaves) >= 40

    for path in leaves:
        tampered = copy.deepcopy(handoff)
        _mutate_leaf(tampered["payload"], path)
        with pytest.raises(ValueError, match="SHA-256 mismatch"):
            validate_handoff(tampered)

    # Rehashed semantic tampering must still fail closed
    for field, bad_val, match_msg in [
        ("design_gate_sha256", "0" * 64, "frozen gate pin"),
        ("overall_verdict", "C2_C4_PATH_OPEN_UNOBSTRUCTED", "reduced CONDITIONAL_ESCAPE_HATCH_OPEN"),
    ]:
        tampered = copy.deepcopy(handoff)
        tampered["payload"][field] = bad_val
        tampered["payload_sha256"] = sha256_bytes(canonical_json_bytes(tampered["payload"]))
        with pytest.raises(ValueError, match=match_msg):
            validate_handoff(tampered)


def test_q2_q3_mathematical_invariants():
    c2 = analyze_case_ii_pure_d3_and_so8_flavor()
    assert c2["pure_d3_solutions_in_N_N0_0_to_24"]["SO_projection_3_N_minus_N0_plus_4"] == 0
    assert c2["pure_d3_solutions_in_N_N0_0_to_24"]["USp_projection_3_N_minus_N0_minus_4"] == 0
    assert c2["b2_su7_so3_anomalous_in_case_ii"]["anomaly_SO_branch"] == 16
    assert c2["b2_su7_so3_anomalous_in_case_ii"]["anomaly_USp_branch"] == 8
    assert c2["so8_flavor_cancellation"]["every_N_ge_2_has_chiral_symmetric_exotic"] is True

    c1 = analyze_case_i_dp0_rpv_and_runaway()
    assert c1["N5_SU5_model"]["tree_level_dim4_rpv_O1"] is True
    assert c1["N7_SU7_x_SO3_model"]["branching_SU7_to_SU5_x_SU2X_x_U1X"]["rpv_operator_5bar_5bar_10_u1x_charge"] == 0

    f0 = analyze_f0_orientifolds()
    assert f0["universal_mod2_3_family_obstruction"] is True
    dp1 = analyze_dp1_orientifolds()
    assert dp1["N5_SU5_tree_level_rpv_O1"] is True
    ex = analyze_h11_minus_exchanged_dp0()
    assert ex["left_right_2_3_2"]["all_4_dim4_rpv_forbidden_by_U1_BL"] is True
    assert ex["left_right_2_3_2"]["symmetric_tensor_exotics"] == 0


def test_q5_lean_status_and_file_hygiene():
    q5 = load_strict_json(HERE / "lean_status.json")
    assert q5["grade"] == "VERIFIED_PASS"
    assert q5["pure_init_zero_imports"] is True
    assert q5["forbidden_word_hits"] == []
    assert q5["warning_count"] == 0
    assert q5["theorem_count"] == 22
    assert q5["axioms_audited_count"] == 22
    assert q5["standard_axioms_only"] is True
    assert set(q5["axioms_used"]).issubset(STANDARD_AXIOMS)
    assert q5["mutation_count"] == 8
    assert q5["mutations_rejected"] == 8
    assert q5["all_mutations_rejected"] is True
    assert q5["lean_file_sha256"] == sha256_file(LEAN_FILE)


def test_q6_figure_arial_only_and_hygiene():
    assert PNG_PATH.is_file() and PNG_PATH.stat().st_size > 50_000
    assert PDF_PATH.is_file() and PDF_PATH.stat().st_size > 15_000
    fonts = verify_pdf_arial_only(PDF_PATH)
    assert fonts["arial_only_verified"] is True
    assert set(fonts["fonts_detected"]).issubset({"ArialMT", "Arial-BoldMT"})

    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or p.suffix in {".png", ".pdf", ".pyc"} or "__pycache__" in p.parts:
            continue
        raw = p.read_bytes()
        for b in raw:
            assert b >= 32 or b in (9, 10, 13), f"Control byte {b} in {p.name}"
        assert BANNED_TOKEN not in raw.decode("utf-8").lower(), f"Banned token in {p.name}"

    dec_lines = [ln for ln in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(dec_lines) == len(set(dec_lines))

    report = (HERE / "report.md").read_text(encoding="utf-8")
    assert "\n## Honest Open Limits\n" in report
    assert [ln for ln in report.splitlines() if ln.startswith("## ")][-1] == "## Honest Open Limits"


def test_verdict_flips():
    actual = {
        "Q1_b1_b2_local_involution_classification": "VERIFIED_PASS",
        "Q2_dp0_caseII_and_caseI_quiver_c2_c4": "OBSTRUCTED_SCOPED",
        "Q3_dp1_f0_and_h11minus_escape_hatches": "PASS_CONDITIONAL",
        "Q4_freed_witten_and_br2_torsion_check": "PASS_CONDITIONAL",
        "Q5_lean_formalization": "VERIFIED_PASS",
        "Q6_repro_hygiene": "VERIFIED_PASS",
    }
    assert reduce_verdict(actual) == "CONDITIONAL_ESCAPE_HATCH_OPEN"
    assert reduce_verdict({**actual, "Q3_dp1_f0_and_h11minus_escape_hatches": "OBSTRUCTED_SCOPED"}) == "SCOPED_DP0_QUIVER_OBSTRUCTION"
    assert reduce_verdict({**actual, "Q1_b1_b2_local_involution_classification": "FAIL"}) == "FAIL_AUDIT"
