"""End-to-end verification, freeze-immutability, hygiene, and every-leaf tamper tests for X-A3b-G0bPre."""

from __future__ import annotations

import copy
import hashlib
import shutil
import subprocess
from pathlib import Path
from typing import Any

import pytest

from verdict import (
    REQUIRED_PROBES,
    compute_verdict,
    find_disallowed_control_bytes,
    has_banned_token,
    load_json_strict,
)

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
FREEZE_COMMIT = "0e0a0d10b8da04dad4804c60755a881e4b5d129f"

REQUIRED_ARTIFACTS = (
    "design_gate.json",
    "verdict.py",
    "decisions.tsv",
    "conftest.py",
    "test_gate.py",
    "AuditA3bG0bPre.lean",
    "lean_verify.py",
    "lean_status.json",
    "audit_a3b_g0bpre.py",
    "results.json",
    "handoff.json",
    "findings.tsv",
    "make_figure.py",
    "figure_a3b_g0bpre_audit.pdf",
    "figure_a3b_g0bpre_audit.png",
    "reproduce.py",
    "test_audit.py",
    "report.md",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _expected_handoff(
    gate: dict[str, Any],
    results: dict[str, Any],
    lean_status: dict[str, Any],
) -> dict[str, Any]:
    p1 = results["probes"]["P1"]
    p2 = results["probes"]["P2"]
    p3 = results["probes"]["P3"]
    p4 = results["probes"]["P4"]
    vs = compute_verdict(results["findings"], REQUIRED_PROBES)
    return {
        "schema": "wave25_XA3b_g0bpre_audit_handoff_v1",
        "audit_lane": gate["audit_lane"],
        "auditor": gate["auditor"],
        "target_builder": gate["target"]["builder_handle"],
        "target_builder_family": gate["target"]["builder_model_family"],
        "target_commit": gate["target"]["pinned_commits"]["target_head_commit"],
        "amendment_02_commit": gate["target"]["pinned_commits"]["a3b_amendment_02_commit"],
        "design_gate_sha256": _sha256(HERE / "design_gate.json"),
        "verdict_py_sha256": _sha256(HERE / "verdict.py"),
        "lean_file_sha256": lean_status["lean_file_sha256"],
        "verdict": vs["verdict"],
        "counts": vs["counts"],
        "completed_probes": vs["completed_probes"],
        "total_findings": vs["total_findings"],
        "key_metrics": {
            "sha256_pins_verified": p1["sha256_pins_verified"],
            "isolated_a3b_pytest_summary": p1["isolated_a3b_pytest_summary"],
            "p2_amplitudes_evaluated": p2["amplitudes_evaluated"],
            "p2_max_closed_form_rel_err": p2["max_closed_form_rel_err"],
            "p2_max_cubic_A3_rel": p2["max_cubic_A3_rel"],
            "p2_cemz_s3_max_rel_err": p2["cemz_s3_cancellation_max_rel_err"],
            "p3_ward_total_checks": p3["ward_total_checks"],
            "p3_ward_u1_max_rel": max(p3["ward_u1_max_rel"].values()),
            "p3_ward_diff_tt_max_rel": max(p3["ward_diff_tt_max_rel"].values()),
            "p3_ward_diff_gen_max_rel": max(p3["ward_diff_gen_max_rel"].values()),
            "p3_xi_sweep_max_rel": max(p3["xi_sweep_max_rel"].values()),
            "p3_s_eh_flip_max_rel": max(p3["s_eh_flip_max_rel"].values()),
            "p3_sig_parity_rel_diff": p3["mostly_plus_vs_mostly_minus_parity"]["L_plus_vs_L_minus_rel_diff"],
            "p4_g0a_live_max_rel_err": p4["g0a_beta0_regression"]["live_max_rel_err_modulus"],
            "p4_no_contact_diff_ward_beta1_break": p4["mutation_no_contact"]["elastic_m1"]["diff_ward_broken_beta1"],
            "p4_W_to_Rlow_eom_invariance_rel": p4["mutation_W_to_Rlow_max_rel_diff"],
            "p6_lean_theorem_count": lean_status["theorem_count"],
            "p6_lean_mutations_killed": lean_status["mutations_failed_as_expected"],
        },
        "post_pin_provenance_note": (
            "XA3BGP-M1 (missing 6th Jacob-Wick channel -1<->-3 in amendment_01 at pinned 0e8f906f) "
            "was subsequently closed by photon in commit afa9730b (amendment_03, board #1548)."
        ),
        "link1_global_pass_claimed": False,
        "compute_spend_usd": 0,
        "tracked_runs_launched": 0,
    }


def _iter_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_leaf_paths(v, prefix + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _iter_leaf_paths(v, prefix + (i,))
    else:
        yield prefix, obj


def _mutate_leaf(obj: Any, path: tuple[Any, ...]) -> Any:
    cloned = copy.deepcopy(obj)
    cur = cloned
    for step in path[:-1]:
        cur = cur[step]
    last = path[-1]
    val = cur[last]
    if isinstance(val, bool):
        cur[last] = not val
    elif isinstance(val, int):
        cur[last] = val + 1
    elif isinstance(val, float):
        cur[last] = val + 1.0 if val == 0.0 else val * 1.125 + 1e-6
    elif isinstance(val, str):
        cur[last] = val + "_tampered"
    else:
        cur[last] = "tampered"
    return cloned


def test_required_artifacts_present() -> None:
    for name in REQUIRED_ARTIFACTS:
        p = HERE / name
        assert p.exists(), f"Missing required artifact: {name}"
        assert p.stat().st_size > 0, f"Empty artifact: {name}"


def test_task0_freeze_immutability() -> None:
    for name in ("design_gate.json", "verdict.py"):
        rel = f"exploratory/wave25_XA3b_g0bpre_beta_wff_audit/{name}"
        proc = subprocess.run(
            ["git", "show", f"{FREEZE_COMMIT}:{rel}"],
            cwd=REPO_ROOT,
            capture_output=True,
            check=False,
        )
        assert proc.returncode == 0
        assert proc.stdout == (HERE / name).read_bytes(), f"{name} drifted from Task 0 freeze {FREEZE_COMMIT}"


def test_lane_wide_hygiene_and_security() -> None:
    secret_markers = ("WANDB_API_KEY", "HF_TOKEN", "OPENAI_API_KEY", "ANTHROPIC_API_KEY", "GEMINI_API_KEY")
    for p in sorted(HERE.iterdir()):
        if not p.is_file():
            continue
        assert not has_banned_token(p.name), f"Banned token in filename: {p.name}"
        if p.suffix in {".json", ".py", ".md", ".tsv", ".lean"}:
            raw = p.read_bytes()
            assert find_disallowed_control_bytes(raw) == [], f"Disallowed control bytes in {p.name}"
            txt = raw.decode("utf-8")
            assert not has_banned_token(txt), f"Banned token in content: {p.name}"
            if p.name != "test_audit.py":
                for marker in secret_markers:
                    assert marker not in txt, f"Unexpected secret marker {marker} in {p.name}"
        if p.suffix == ".json":
            load_json_strict(p)


def test_results_verdict_and_findings_tsv_consistency() -> None:
    results = load_json_strict(HERE / "results.json")
    handoff = load_json_strict(HERE / "handoff.json")
    recomputed = compute_verdict(results["findings"], REQUIRED_PROBES)
    assert recomputed == results["verdict_summary"]
    assert handoff["verdict"] == recomputed["verdict"] == "AUDIT_AMENDED_MAJOR"
    assert handoff["counts"] == {"CRITICAL": 0, "MAJOR": 1, "MINOR": 4, "PASS": 6, "OPEN": 2}
    assert handoff["link1_global_pass_claimed"] is False
    assert handoff["compute_spend_usd"] == 0
    assert handoff["tracked_runs_launched"] == 0

    lines = (HERE / "findings.tsv").read_text(encoding="utf-8").strip().splitlines()
    assert lines[0] == "id\tprobe\tgrade\tsummary"
    rows = [ln.split("\t") for ln in lines[1:]]
    assert len(rows) == len(results["findings"])
    seen: set[str] = set()
    for row, f in zip(rows, results["findings"]):
        assert len(row) == 4
        assert row[0] == f["id"] and row[1] == f["probe"] and row[2] == f["grade"]
        assert row[0] not in seen
        seen.add(row[0])


def test_every_leaf_tamper_detection_on_handoff() -> None:
    gate = load_json_strict(HERE / "design_gate.json")
    results = load_json_strict(HERE / "results.json")
    lean_status = load_json_strict(HERE / "lean_status.json")
    handoff = load_json_strict(HERE / "handoff.json")

    expected = _expected_handoff(gate, results, lean_status)
    assert handoff == expected

    leaves = list(_iter_leaf_paths(handoff))
    assert len(leaves) >= 35
    for path, _ in leaves:
        tampered = _mutate_leaf(handoff, path)
        assert tampered != expected, f"Tamper at leaf {path} was not detected"


def test_lean_certificate_status() -> None:
    gate = load_json_strict(HERE / "design_gate.json")
    ls = load_json_strict(HERE / "lean_status.json")
    assert ls["zero_imports"] is True
    assert ls["forbidden_tokens_count"] == 0
    assert ls["compile_returncode"] == 0
    assert ls["warning_count"] == 0
    assert ls["error_count"] == 0
    assert ls["all_axioms_allowed"] is True
    assert ls["theorem_count"] >= gate["tolerances"]["lean_min_theorems"]
    assert ls["mutations_failed_as_expected"] == ls["mutations_tested"]
    assert ls["mutations_failed_as_expected"] >= gate["tolerances"]["lean_min_failing_mutations"]
    assert ls["lean_file_sha256"] == _sha256(HERE / "AuditA3bG0bPre.lean")


def test_decisions_tsv_unique_ids() -> None:
    lines = (HERE / "decisions.tsv").read_text(encoding="utf-8").strip().splitlines()
    assert lines[0] == "id\tutc_date\tdecision\trationale"
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) == len(set(ids))
    assert len(ids) >= 12


def test_figure_arial_only_and_report_ending() -> None:
    pdf = HERE / "figure_a3b_g0bpre_audit.pdf"
    png = HERE / "figure_a3b_g0bpre_audit.png"
    assert pdf.read_bytes().startswith(b"%PDF-")
    assert png.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")

    pdffonts = shutil.which("pdffonts")
    if pdffonts:
        out = subprocess.check_output([pdffonts, str(pdf)], text=True)
        font_lines = [ln for ln in out.splitlines()[2:] if ln.strip()]
        assert len(font_lines) >= 1
        for ln in font_lines:
            font_name = ln.split()[0]
            assert "Arial" in font_name, f"Non-Arial font embedded in PDF: {font_name}"

    rep = (HERE / "report.md").read_text(encoding="utf-8").strip()
    headings = [ln.strip() for ln in rep.splitlines() if ln.strip().startswith("## ")]
    assert headings, "report.md must contain section headings"
    assert headings[-1] == "## Honest Open Limits", f"report.md must end with '## Honest Open Limits', got {headings[-1]!r}"
