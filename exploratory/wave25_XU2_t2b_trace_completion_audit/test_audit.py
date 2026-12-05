"""End-to-end verification, freeze-immutability, hygiene, and every-leaf tamper tests for X-U2-T2b."""

from __future__ import annotations

import copy
import hashlib
import shutil
import subprocess
from pathlib import Path
from typing import Any

from verdict import (
    REQUIRED_PROBES,
    compute_verdict,
    find_disallowed_control_bytes,
    has_banned_token,
    load_json_strict,
)

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
FREEZE_COMMIT = "9c658d5058aa410c3f4115ccef9eced29dc90ca8"

REQUIRED_ARTIFACTS = (
    "design_gate.json",
    "verdict.py",
    "decisions.tsv",
    "conftest.py",
    "test_gate.py",
    "AuditU2T2b.lean",
    "lean_verify.py",
    "lean_status.json",
    "audit_u2t2b.py",
    "results.json",
    "handoff.json",
    "findings.tsv",
    "make_figure.py",
    "figure_u2t2b_audit.pdf",
    "figure_u2t2b_audit.png",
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
    p5 = results["probes"]["P5"]
    vs = compute_verdict(results["findings"], REQUIRED_PROBES)
    return {
        "schema": "wave25_XU2_t2b_audit_handoff_v1",
        "audit_lane": gate["audit_lane"],
        "auditor": gate["auditor"],
        "target_builder": gate["target"]["builder_handle"],
        "target_builder_family": gate["target"]["builder_model_family"],
        "target_commit": gate["target"]["pinned_commits"]["target_head_commit"],
        "u2t2b_latest_code_commit": gate["target"]["pinned_commits"]["u2t2b_latest_code_commit"],
        "design_gate_sha256": _sha256(HERE / "design_gate.json"),
        "verdict_py_sha256": _sha256(HERE / "verdict.py"),
        "lean_file_sha256": lean_status["lean_file_sha256"],
        "verdict": vs["verdict"],
        "counts": vs["counts"],
        "completed_probes": vs["completed_probes"],
        "total_findings": vs["total_findings"],
        "key_metrics": {
            "sha256_pins_verified": p1["sha256_pins_verified"],
            "isolated_u2t2b_pytest_summary": p1["isolated_u2t2b_pytest_summary"],
            "p2_max_scratch_diff_65dps": p2["max_scratch_diff"],
            "p2_max_analytic_rf_rc_err_65dps": p2["max_analytic_rf_rc_err"],
            "p2_max_analytic_rg_err_65dps": p2["max_analytic_rg_err"],
            "p2_fresh_grav_ward_65dps": p2["max_fresh_grav_ward"],
            "p2_fresh_phot_ward_65dps": p2["max_fresh_phot_ward"],
            "p2_fresh_tt_diff_65dps": p2["max_fresh_tt_diff"],
            "p3_cond_exact": p3["cond_exact"],
            "p3_cond_rel_diff": p3["cond_rel_diff"],
            "p3_fit_residual_norm": p3["fit_residual_norm"],
            "p3_offshell_rf_plus_rc_norm": p3["offshell_rf_plus_rc_norm"],
            "p4_mutations_passed": sum(1 for v in p4["mutations"].values() if v["matched_expectation"]),
            "p5_byte_identical_regen": p5["byte_identical_results_regen"] and p5["byte_identical_sidecar_regen"],
            "p6_lean_theorem_count": lean_status["theorem_count"],
            "p6_lean_classical_choice_used": lean_status["classical_choice_used"],
            "p6_lean_mutations_killed": lean_status["mutations_failed_as_expected"],
        },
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
        rel = f"exploratory/wave25_XU2_t2b_trace_completion_audit/{name}"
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
    assert handoff["verdict"] == recomputed["verdict"] == "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
    assert handoff["counts"] == {"CRITICAL": 0, "MAJOR": 0, "MINOR": 4, "PASS": 6, "OPEN": 2}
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
    assert ls["classical_choice_used"] is False
    assert ls["theorem_count"] >= gate["tolerances"]["lean_min_theorems"]
    assert ls["mutations_failed_as_expected"] == ls["mutations_tested"]
    assert ls["mutations_failed_as_expected"] >= gate["tolerances"]["lean_min_failing_mutations"]
    assert ls["lean_file_sha256"] == _sha256(HERE / "AuditU2T2b.lean")


def test_decisions_tsv_unique_ids() -> None:
    lines = (HERE / "decisions.tsv").read_text(encoding="utf-8").strip().splitlines()
    assert lines[0] == "id\tutc_date\tdecision\trationale"
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) == len(set(ids))
    assert len(ids) >= 12


def test_figure_arial_only_and_report_ending() -> None:
    pdf = HERE / "figure_u2t2b_audit.pdf"
    png = HERE / "figure_u2t2b_audit.png"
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
