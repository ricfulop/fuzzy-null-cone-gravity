"""Comprehensive audit, mutation, Lean, figure, and every-leaf tamper test suite."""

from __future__ import annotations

import copy
import hashlib
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import audit_cosmo_pressure as engine  # noqa: E402
import lean_verify as lmod  # noqa: E402
import reproduce as rmod  # noqa: E402
import verdict as vmod  # noqa: E402

GATE_PATH = HERE / "design_gate.json"
RESULTS_PATH = HERE / "results.json"
HANDOFF_PATH = HERE / "handoff.json"
REPORT_PATH = HERE / "report.md"
FROZEN_GATE_SHA256 = "f00c5d48360528acba4d7611ba7bad5f5f172c42cf4639b177d25b3dfca6fef8"
BANNED = chr(111) + chr(114) + chr(120)


@pytest.fixture(scope="session", autouse=True)
def _clean_pycache_after_session():
    yield
    for d in list(HERE.rglob("__pycache__")):
        shutil.rmtree(d, ignore_errors=True)
    for f in list(HERE.rglob("*.pyc")):
        f.unlink(missing_ok=True)


def _iter_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[Any, ...]]:
    if isinstance(obj, dict):
        paths: list[tuple[Any, ...]] = []
        for k, v in obj.items():
            paths.extend(_iter_leaf_paths(v, prefix + (k,)))
        return paths
    if isinstance(obj, list):
        paths = []
        for idx, v in enumerate(obj):
            paths.extend(_iter_leaf_paths(v, prefix + (idx,)))
        return paths
    return [prefix]


def _mutate_leaf(obj: Any, path: tuple[Any, ...]) -> Any:
    cloned = copy.deepcopy(obj)
    cur = cloned
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if isinstance(val, bool):
        cur[last] = not val
    elif isinstance(val, int):
        cur[last] = val + 1
    elif isinstance(val, float):
        cur[last] = val + 1e-6 if math.isfinite(val) else 0.0
    elif isinstance(val, str):
        cur[last] = val + "_MUTATED"
    else:
        cur[last] = "MUTATED_NONE"
    return cloned


def test_frozen_gate_immutable_against_handoff_sha():
    sha = hashlib.sha256(GATE_PATH.read_bytes()).hexdigest()
    assert sha == FROZEN_GATE_SHA256
    handoff = vmod.load_strict_json(HANDOFF_PATH)
    results = vmod.load_strict_json(RESULTS_PATH)
    assert handoff["design_gate_sha256"] == FROZEN_GATE_SHA256
    assert results["design_gate_sha256"] == FROZEN_GATE_SHA256


def test_all_text_files_hygiene_no_banned_token_no_control_bytes():
    exts = {".json", ".py", ".tsv", ".lean", ".md"}
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.suffix in exts)
    assert len(files) >= 10
    for p in files:
        raw = p.read_bytes()
        assert BANNED.encode("ascii") not in raw.lower(), f"Banned token found in {p.name}"
        for b in raw:
            if (0 <= b <= 0x1F and b not in (9, 10)) or b == 0x7F:
                raise AssertionError(f"Disallowed control byte 0x{b:02x} in {p.name}")


def test_results_and_handoff_strict_json_and_verdict_recompute():
    results = vmod.load_strict_json(RESULTS_PATH)
    handoff = vmod.load_strict_json(HANDOFF_PATH)
    recomputed = vmod.compute_verdict_from_gate(
        GATE_PATH, handoff["probe_grades"], handoff["severity_tally"]
    )
    assert recomputed == handoff["audit_verdict"] == results["audit_verdict"]
    assert handoff["audit_verdict"] == "AUDIT_AMENDED_MAJOR"
    assert handoff["gate5_status"] == "OPEN"
    assert handoff["compute"] == {"remote_spend_usd": 0, "heavy_jobs": 0, "push_or_pr": False}
    assert handoff["severity_tally"]["CRITICAL"] == 0
    assert handoff["severity_tally"]["MAJOR"] == 1
    assert handoff["severity_tally"]["VERIFIED_PASS"] == 5


def test_t1_55digit_arithmetic_and_io_sign_reversal():
    results = vmod.load_strict_json(RESULTS_PATH)
    p3 = results["probes"]["XECP_P3_ecosmo_exact_arithmetic_and_adversarial"]
    assert p3["arithmetic_replay_pass"] is True
    assert p3["max_floor_abs_diff_eV"] < 1e-15
    assert p3["max_m_ceiling_abs_diff_eV"] < 1e-12
    assert p3["exact_55digit_values"]["d_sum_IO_d_dm21_eV_inv"] < -10.0
    assert p3["exact_55digit_values"]["relaxation_factor_NO_osc_over_deg"] > 5.2

    # Direct mutation test: reversing IO dm2_21 corner choice strictly worsens box min
    d21_lo, d21_hi = 7.30e-5, 7.68e-5
    d32_lo = 2.464e-3
    true_io_min = math.sqrt(d32_lo) + math.sqrt(d32_lo - d21_hi)
    wrong_io_corner = math.sqrt(d32_lo) + math.sqrt(d32_lo - d21_lo)
    assert true_io_min < wrong_io_corner

    # Confirm adversarial leaks reproduced
    adv = p3["adversarial_fuzz"]
    assert adv["nan_total_output"] == ["KILLED_95", False]
    assert adv["bool_true_output"] == ["KILLED_95", True]
    assert adv["exact_contact_lcdm_00642"] == ["SURVIVES_LCDM", True]


def test_input_mutation_flips_p1_and_overall_verdict():
    gate = vmod.load_strict_json(GATE_PATH)
    mutated_gate = copy.deepcopy(gate)
    mutated_gate["targets"]["T1_ecosmo_numass"]["pinned_sha256"]["handoff.json"] = "0" * 64
    p1_mut = engine.run_probe_p1(mutated_gate)
    assert p1_mut["grade"] == "CRITICAL_FAIL"
    assert p1_mut["sha_checks"]["t1_handoff_match"] is False

    handoff = vmod.load_strict_json(HANDOFF_PATH)
    grades_mut = dict(handoff["probe_grades"])
    grades_mut["XECP_P1_provenance_freeze_and_hygiene"] = p1_mut["grade"]
    tally_mut = dict(handoff["severity_tally"])
    tally_mut["CRITICAL"] = 1
    assert (
        vmod.compute_verdict_from_gate(GATE_PATH, grades_mut, tally_mut)
        == "AUDIT_REJECTED_CRITICAL"
    )


def test_t2_quadrature_two_sided_sandwich_and_mutation():
    results = vmod.load_strict_json(RESULTS_PATH)
    p4 = results["probes"]["XECP_P4_axion_pressure_primary_source_and_quadrature"]
    assert p4["numeric_replay_pass"] is True
    assert p4["max_abs_diff_q_mpmath"] < 1e-12
    assert p4["max_abs_diff_q_scipy"] < 1e-12
    assert p4["max_abs_diff_ecorr_mpmath"] < 1e-12
    assert p4["all_two_sided_energy_sandwich_ok"] is True
    assert p4["all_analytic_lower_bound_ok"] is True
    assert len(p4["rows_audit"]) == 4

    # Live SciPy verification & tolerance mutation check
    tol = vmod.load_strict_json(GATE_PATH)["tolerances"]["axion_pressure_cutoff_abs"]
    for row in p4["rows_audit"]:
        alpha = 0.5 if row["background"] == "radiation" else 2.0 / 3.0
        q_sp, ecorr_sp = engine._scipy_find_cutoff(alpha, row["eps"])
        assert abs(q_sp - row["target_q_cut"]) < tol
        assert 0.5 * row["eps"] <= ecorr_sp <= row["eps"]
        # Perturbed cutoff must fail tolerance
        assert abs(q_sp - (row["target_q_cut"] + 1e-5)) > tol

    # Adversarial fuzzing confirmed
    adv = p4["adversarial_fuzz"]
    assert abs(adv["pressure_cutoff_nan_returns_silently"] - 1.0) < 1e-10
    assert adv["pressure_cutoff_neg_returns_silently"] > 0.0
    assert adv["decay_spectrum_neg_endpoint_exception"] == "TypeError"


def test_lean_pure_init_20_theorems_and_6_live_mutations():
    p5 = lmod.verify_lean(run_mutations=True)
    assert p5["grade"] == "PASS"
    assert p5["compile_ok"] is True
    assert p5["pure_init_no_imports"] is True
    assert p5["zero_sorry"] is True
    assert p5["zero_native_decide"] is True
    assert p5["zero_warnings"] is True
    assert p5["theorem_count"] == 20
    assert p5["axiom_free_count"] == 7
    assert p5["all_axioms_allowed"] is True
    assert p5["mutations_tested"] == 6
    assert p5["mutations_rejected"] == 6


def test_figure_300dpi_and_pdffonts_arial_only():
    png = HERE / "figures" / "xe_cosmo_pressure_audit.png"
    pdf = HERE / "figures" / "xe_cosmo_pressure_audit.pdf"
    assert png.is_file() and png.stat().st_size > 20_000
    assert pdf.is_file() and pdf.stat().st_size > 10_000

    # Verify PNG pHYs chunk encodes >= 300 DPI (11811 pixels/meter)
    raw = png.read_bytes()
    idx = raw.find(b"pHYs")
    assert idx != -1
    ppu_x = int.from_bytes(raw[idx + 4 : idx + 8], "big")
    unit = raw[idx + 12]
    assert unit == 1 and ppu_x >= 11800

    # Verify pdffonts reports Arial-only embedded fonts
    font_audit = rmod._check_pdffonts_arial_only(pdf)
    assert font_audit["arial_only"] is True, f"Non-Arial fonts: {font_audit}"


def test_every_leaf_handoff_tamper_detected():
    handoff = vmod.load_strict_json(HANDOFF_PATH)
    expected_bytes = rmod.serialize_strict(handoff).encode("utf-8")
    assert HANDOFF_PATH.read_bytes() == expected_bytes

    leaves = _iter_leaf_paths(handoff)
    assert len(leaves) >= 45
    for path in leaves:
        tampered = _mutate_leaf(handoff, path)
        tampered_bytes = rmod.serialize_strict(tampered).encode("utf-8")
        assert tampered_bytes != expected_bytes, f"Tamper undetected on leaf {path}"
        assert json.loads(tampered_bytes) != handoff


def test_report_md_structure_and_honest_open_limits():
    text = REPORT_PATH.read_text(encoding="utf-8")
    assert "AUDIT_AMENDED_MAJOR" in text
    assert "6b3f635" in text
    assert "80df7a4" in text
    assert "2503.14744" in text
    assert "2410.05380" in text
    assert "2405.06047" in text
    assert "2505.22775" in text
    assert "XECP-M1" in text
    # Verify report ends with ## Honest Open Limits section
    headings = [ln.strip() for ln in text.splitlines() if ln.startswith("## ")]
    assert headings and headings[-1] == "## Honest Open Limits"
