"""Tests for Probes P1-P4 (provenance, independent recompute, variance stress, Lean, figures)."""
from __future__ import annotations

import json
import math
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import audit_p1_p3 as ap  # noqa: E402
import verdict  # noqa: E402


def _strict(path: Path) -> dict:
    def bad(v):
        raise ValueError(f"non-JSON constant {v}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=bad)


@pytest.fixture(scope="module")
def p1_p3():
    return _strict(ROOT / "results" / "audit_p1_p3.json")


@pytest.fixture(scope="module")
def lean_res():
    return _strict(ROOT / "results" / "lean_status.json")


def test_p1_provenance_and_target_replay(p1_p3):
    p1 = p1_p3["P1"]
    assert p1["gate_immutable"] is True
    assert p1["no_results_at_freeze"] is True
    assert all(p1["quarantine_clean"].values())
    assert all(v["match"] for v in p1["input_sha256_checks"].values())
    assert p1["banned_hits"] == []
    assert p1["control_byte_hits"] == []
    assert p1["bad_json"] == []
    assert p1["target_pytest_pass"] is True
    assert p1["erratum51_findings"]["design_gate_pilot_overall_prose_omits_stress_and_su3"] is True
    assert p1["grade"] == "AMENDED"


def test_p2_independent_recompute_exact(p1_p3):
    p2 = p1_p3["P2"]
    assert p2["grade"] == "VERIFIED_PASS"
    assert p2["mismatches"] == []
    assert p2["max_rel_diff"] < 1e-12
    assert p2["alternatives"]["pilot_14_30_setting"]["D_law_dense_cubic"]["n_post_burn"] == 363
    assert p2["alternatives"]["pilot_14_30_setting"]["D_law_dense_cubic"]["tau_star_qualify"] is None


def test_p3_worst_case_variance_flips_20min_pilot(p1_p3):
    p3 = p1_p3["P3"]
    assert p3["grade"] == "AMENDED"
    assert p3["flips_20min_dense_to_marginal_under_sdmax"] is True
    assert p3["pilot_20min_under_sdmax"]["dense_7_15_snr_assumed_sd"] > 5.0
    assert p3["pilot_20min_under_sdmax"]["dense_7_15_snr_sdmax"] < 5.0
    assert p3["pilot_20min_under_sdmax"]["dense_7_15_verdict_sdmax"] == "MARGINAL"
    assert p3["pilot_40min_single_setting_under_sdmax"]["dense_7_15_snr"] > 5.0
    assert p3["pilot_40min_single_setting_under_sdmax"]["dense_7_15_verdict_sdmax"] == "QUALIFIES"


def test_p4_lean_pure_init_and_mutations(lean_res):
    assert lean_res["lean_version"] == "4.36.0"
    assert lean_res["pure_init"] is True
    assert lean_res["sorry_count"] == 0
    assert lean_res["warning_count"] == 0
    assert lean_res["theorem_count"] >= 16
    assert lean_res["all_mutations_rejected"] is True
    assert len(lean_res["mutations"]) >= 4


def test_mutation_input_change_detected():
    gate = _strict(ROOT / "design_gate.json")
    # Mutate expected sha256 of calibration.json and verify P1 catches it as FAIL
    mutated = json.loads(json.dumps(gate))
    mutated["pinned_24i_inputs"]["files"]["calibration.json"] = "0" * 64
    p1_mut = ap.run_p1_provenance_and_hygiene(mutated)
    assert p1_mut["grade"] == "FAIL"


def test_verdict_from_measured_probes(p1_p3, lean_res):
    grades = {
        "P1_provenance_and_hygiene": p1_p3["P1"]["grade"],
        "P2_independent_ladder_recompute": p1_p3["P2"]["grade"],
        "P3_stress_and_variance_physics": p1_p3["P3"]["grade"],
        "P4_lean_formalization": "VERIFIED_PASS" if lean_res["all_mutations_rejected"] else "FAIL",
        "P5_spark_su5_throughput": "OPEN",
    }
    v = verdict.compute_verdict(grades)
    assert v["overall_verdict"] == "CONFIRMED-WITH-AMENDMENTS"


def test_figure_pdffonts_arial_only():
    pdf = ROOT / "figures" / "xd1_su5_readiness_audit.pdf"
    png = ROOT / "figures" / "xd1_su5_readiness_audit.png"
    assert pdf.is_file() and png.is_file()
    res = subprocess.run(["/opt/homebrew/bin/pdffonts", str(pdf)], capture_output=True, text=True, check=True)
    lines = res.stdout.strip().splitlines()[2:]
    assert len(lines) >= 1
    for ln in lines:
        font = ln.split()[0]
        stripped = font.split("+", 1)[1] if "+" in font else font
        assert stripped in ("ArialMT", "Arial-BoldMT"), f"Disallowed font {font}"
