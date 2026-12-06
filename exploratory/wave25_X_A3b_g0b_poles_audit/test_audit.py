"""Strict pytest suite for X25-A3B-G0B-POLES cross-family audit."""
from __future__ import annotations

import copy
import pathlib
import subprocess
import sys

import pytest

import audit_verify as AV

HERE = pathlib.Path(__file__).resolve().parent
PDF_PATH = HERE / "figures" / "fig1_a3b_g0b_poles_audit.pdf"
PNG_PATH = HERE / "figures" / "fig1_a3b_g0b_poles_audit.png"


def test_design_gate_strict_json_and_pins():
    gate = AV.load_gate()
    assert gate["audit_id"] == "X25-A3B-G0B-POLES"
    assert gate["target"]["pinned_file_count"] == 95
    assert len(gate["target"]["pinned_sha256"]) == 95
    assert gate["guardrails"]["zero_target_code_imports_for_verdicts"] is True
    assert gate["guardrails"]["remote_spend_usd"] == 0
    assert gate["guardrails"]["tracked_runs_launched"] == 0


def test_dynamic_four_class_verdict_reachability():
    assert AV.compute_verdict([])["verdict"] == "CONFIRMED-EXACT"
    assert AV.compute_verdict([{"severity": "MINOR"}])["verdict"] == "CONFIRMED-WITH-MINOR-NOTES"
    assert AV.compute_verdict([{"severity": "MINOR"}, {"severity": "MAJOR"}])["verdict"] == "AMENDED-WITH-MAJOR-CORRECTIONS"
    assert AV.compute_verdict([{"severity": "MINOR"}, {"severity": "MAJOR"}, {"severity": "CRITICAL"}])["verdict"] == "AMENDED-WITH-CRITICAL-CORRECTIONS"
    with pytest.raises(ValueError):
        AV.compute_verdict([{"severity": "UNKNOWN"}])


def test_strict_json_loader_rejects_malformed():
    with pytest.raises(ValueError):
        AV.strict_json_loads('{"x": NaN}')
    with pytest.raises(ValueError):
        AV.strict_json_loads('{"x": Infinity}')
    with pytest.raises(ValueError):
        AV.strict_json_loads('{"a": 1, "a": 2}')


def test_zero_import_60d_spinor_bcfw_engine():
    p2 = AV.run_p2_zero_import_60d_spinor_bcfw()
    assert p2["all_60d_identities_pass"] is True
    assert p2["kinematics_tested"] == 6
    s11 = p2["seed11_exact"]
    assert s11["momentum_conservation_zero"] is True
    assert (s11["s12"], s11["s13"], s11["s14"]) == (-270, 990, -720)
    assert s11["graviton_mm_rel_gap"] == "-3/11"
    assert s11["graviton_pp_rel_gap"] == "-3/11"
    assert s11["photon_rel_gap"] == "-11/3"


def test_committed_results_and_handoff_consistency():
    results = AV.strict_json_loads(AV.RESULTS_PATH.read_text(encoding="ascii"))
    handoff = AV.strict_json_loads(AV.HANDOFF_PATH.read_text(encoding="ascii"))
    assert handoff["verdict"] == "CONFIRMED-WITH-MINOR-NOTES"
    assert results["verdict"]["verdict"] == handoff["verdict"]
    assert handoff["counts"]["critical"] == 0
    assert handoff["counts"]["major"] == 0
    assert handoff["counts"]["minor"] == 2
    assert handoff["finding_ids"] == ["G0B-F01", "G0B-F02"]
    assert handoff["audit_results_sha256"] == AV.sha256_bytes(AV.RESULTS_PATH.read_bytes())
    assert handoff["design_gate_sha256"] == AV.sha256_bytes(AV.GATE_PATH.read_bytes())
    assert handoff["lean_file_sha256"] == AV.sha256_bytes(AV.LEAN_PATH.read_bytes())
    assert handoff["link1_full_pass_claimed"] is False
    assert handoff["full_gravitational_consistency_claimed"] is False


def test_handoff_every_leaf_tamper_changes_hash():
    base_bytes = AV.HANDOFF_PATH.read_bytes()
    base_sha = AV.sha256_bytes(base_bytes)
    base_obj = AV.strict_json_loads(base_bytes.decode("ascii"))

    def collect_leaf_paths(obj, prefix=()):
        if isinstance(obj, dict):
            for k, v in obj.items():
                yield from collect_leaf_paths(v, prefix + (k,))
        elif isinstance(obj, list):
            for i, v in enumerate(obj):
                yield from collect_leaf_paths(v, prefix + (i,))
        else:
            yield prefix

    leaves = list(collect_leaf_paths(base_obj))
    assert len(leaves) >= 20
    for path in leaves:
        mut = copy.deepcopy(base_obj)
        cur = mut
        for step in path[:-1]:
            cur = cur[step]
        last = path[-1]
        val = cur[last]
        if isinstance(val, bool):
            cur[last] = not val
        elif isinstance(val, int):
            cur[last] = val + 1
        elif isinstance(val, str):
            cur[last] = val + "_tamper"
        else:
            raise AssertionError(f"unexpected leaf type at {path}: {type(val)}")
        assert AV.sha256_bytes(AV.canonical_json_bytes(mut)) != base_sha


def test_reproduce_check_byte_identical():
    r = subprocess.run(
        [sys.executable, "-I", "-B", str(HERE / "reproduce.py"), "--check"],
        cwd=HERE,
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stdout + r.stderr
    assert "REPRODUCE_CHECK_BYTE_IDENTICAL" in r.stdout


def test_lean_24_pure_init_zero_classical_choice_and_7_mutations():
    p5 = AV.run_p5_lean_verification()
    assert p5["warning_free"] is True
    assert p5["import_count"] == 0
    assert p5["forbidden_tokens"] == []
    assert p5["theorem_count"] == 24
    assert p5["axiom_free_theorem_count"] >= 9
    assert p5["zero_classical_choice"] is True
    assert p5["axioms_allowed_only"] is True
    assert len(p5["mutations"]) == 7
    assert p5["all_mutations_killed"] is True


def test_figures_exist_and_pdf_uses_arial_only():
    assert PNG_PATH.is_file() and PNG_PATH.stat().st_size > 50_000
    assert PDF_PATH.is_file() and PDF_PATH.stat().st_size > 10_000
    pdffonts = pathlib.Path("/opt/homebrew/bin/pdffonts")
    if pdffonts.is_file():
        out = subprocess.check_output([str(pdffonts), str(PDF_PATH)], text=True)
        lines = [ln for ln in out.splitlines()[2:] if ln.strip()]
        assert len(lines) >= 1
        for ln in lines:
            assert "Arial" in ln, f"Non-Arial font embedded in PDF: {ln}"


def test_hygiene_zero_banned_tokens_or_control_bytes():
    banned = AV.BANNED_TOKEN.encode("ascii")
    for p in HERE.rglob("*"):
        if p.is_file() and "__pycache__" not in p.parts:
            raw = p.read_bytes()
            if p.suffix in (".py", ".json", ".md", ".tsv", ".lean"):
                assert banned not in raw.lower(), f"banned token in {p}"
                assert not any((b < 32 and b not in (9, 10, 13)) or b == 127 for b in raw), f"control byte in {p}"
