"""Comprehensive verification, mutation, and every-leaf tamper tests for Wave 25 X-A1-Rtail."""
from __future__ import annotations

import copy
import csv
import json
import subprocess
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

import pytest

from reproduce import (
    ALLOWED_PDF_FONTS,
    FIGURES,
    FINDINGS_PATH,
    HANDOFF_PATH,
    HERE,
    RESULTS,
    build_handoff_dict,
    check_pdf_fonts,
    check_provenance,
    validate_handoff,
)

REPO_ROOT = HERE.parent.parent


def test_r1_hmrv_28p0033_refuted_and_repaired_ladder_certified_0_to_inf() -> None:
    r1 = json.loads((RESULTS / "r1_cinf_global_arb_audit.json").read_text(encoding="utf-8"))
    assert r1["exact_reduction_check"]["b1_to_b4_oscillatory_cancelled_identically"] is True
    assert r1["exact_reduction_check"]["net_J0_max_power"] == -4
    assert r1["exact_reduction_check"]["net_J1_max_power"] == -5

    ref = r1["hmrv_28p0033_refutation"]
    assert ref["certified_positive_all_b"] is False
    assert ref["n_negative_troughs_found"] == 5
    assert ref["all_negative_troughs_missed_by_0p25_grid"] is True
    assert ref["global_min_cinf_b3"] < -1.35e-4
    assert 28.003314 < ref["global_c1_crit"] < 28.003315
    wit = ref["rational_witness_b_30861_over_100"]
    assert wit["strictly_negative"] is True
    assert wit["arb_vs_mpmath_diff"] < 1e-18

    # All 5 repaired / upper-ladder values certified strictly positive on ALL [0, infinity)
    certs = r1["global_positive_certificates_0_to_inf"]
    for c1_str in ("28.0034", "28.01", "28.1", "29", "30"):
        c = certs[c1_str]
        assert c["certified_positive_all_b"] is True
        assert c["tail_uniform_lower_bound_cinf_b3"] > 0.0
        assert c["min_taylor_cinf_lb_0_20"] > 0.0
        assert c["min_certified_cinf_b3_20_bcut"] > 0.0

    # Sub-threshold controls independently confirmed strictly negative
    for c1_str in ("28", "28.001", "28.002"):
        ctrl = r1["subthreshold_controls"][c1_str]
        assert ctrl["strictly_negative_at_f87_first_neg"] is True
        assert ctrl["strictly_negative_at_308p61"] is True


def test_r2_finite_l_refutes_approaches_from_above_and_finite_spin_witness() -> None:
    r2 = json.loads((RESULTS / "r2_finite_l_asymptotics.json").read_text(encoding="utf-8"))
    assert Fraction(r2["exact_mu4_at_28p0033"]) == Fraction(-979967, 27720000)

    b10 = r2["b10_exact_rational_verification"]
    assert b10["refutes_approaches_from_above_conjecture"] is True
    assert b10["C2_Ig1_b10"] < -1.0
    assert b10["C2_Ig2_b10"] < -0.4
    for row in b10["finite_l_checks"]:
        assert row["Ig1_strictly_below_Cinf"] is True
        assert row["Ig2_strictly_below_Cinf"] is True
        assert 0.99 < row["nu2_delta_Ig1_over_C2_Ig1"] < 1.01
        assert 0.99 < row["nu2_delta_Ig2_over_C2_Ig2"] < 1.01

    fw = r2["finite_spin_negative_witness_hmrv_28p0033"]
    assert fw["ell"] == 60000
    assert fw["strictly_negative_at_finite_spin"] is True
    assert fw["direct_40digit_Ig1_times_b3"] < -8.0e-5
    assert fw["relative_agreement_direct_vs_asymptotic"] < 1e-3

    # Verify C2_Ig2 < 0 at ALL 10 scanned b values (including b=289.75 and 308.6146)
    prof = r2["b_profile_c2_c4_overshoot"]
    assert len(prof) == 10
    assert sum(1 for row in prof if row["C2_Ig1_b3"] < 0) == 8
    assert sum(1 for row in prof if row["C2_Ig2_b3"] < 0) == 10


def test_r3_lean_status_and_6_mutations() -> None:
    lean = json.loads((RESULTS / "lean_status.json").read_text(encoding="utf-8"))
    assert lean["lean_version"] == "4.36.0"
    assert lean["imports"] == ["Init"]
    assert lean["returncode"] == 0
    assert lean["warnings"] == 0
    assert lean["sorry_count"] == 0
    assert lean["native_decide_count"] == 0
    assert lean["theorem_count"] == 19
    assert lean["axioms_subset_allowed"] is True
    assert set(lean["used_axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert lean["mutations_total"] == 6
    assert lean["mutations_rejected"] == 6


def test_r4_figure_arial_only_provenance_and_reproduce_check() -> None:
    png_path = FIGURES / "xa1_rtail_audit_summary.png"
    pdf_path = FIGURES / "xa1_rtail_audit_summary.pdf"
    assert png_path.exists() and png_path.stat().st_size > 10_000
    assert pdf_path.exists() and pdf_path.stat().st_size > 5_000
    pdf_audit = check_pdf_fonts(pdf_path)
    assert pdf_audit["arial_only_pass"] is True
    assert set(pdf_audit["stripped_base_fonts"]) <= ALLOWED_PDF_FONTS

    prov = check_provenance()
    assert prov["all_commits_clean_and_non_quarantined"] is True
    assert prov["cipher_chronology_chain_valid"] is True

    with FINDINGS_PATH.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    sevs = [r["severity"] for r in rows]
    assert sevs.count("CRITICAL") == 1
    assert sevs.count("MAJOR") == 1

    res = subprocess.run(
        [sys.executable, "-B", "reproduce.py", "--check"],
        cwd=str(HERE),
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, f"reproduce.py --check failed:\n{res.stdout}\n{res.stderr}"
    assert "AUDIT_REFUTED_CRITICAL" in res.stdout


def test_handoff_every_scalar_leaf_tamper_rejected() -> None:
    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    expected = build_handoff_dict()
    validate_handoff(handoff, expected=expected)
    assert handoff["verdict_summary"]["overall_verdict"] == "AUDIT_REFUTED_CRITICAL"

    leaf_paths: list[tuple[Any, ...]] = []

    def _collect(obj: Any, prefix: tuple[Any, ...]) -> None:
        if isinstance(obj, dict):
            for k, v in obj.items():
                _collect(v, prefix + (k,))
        elif isinstance(obj, list):
            for i, v in enumerate(obj):
                _collect(v, prefix + (i,))
        else:
            leaf_paths.append(prefix)

    _collect(handoff, ())
    assert len(leaf_paths) >= 45

    for path in leaf_paths:
        tampered = copy.deepcopy(handoff)
        parent = tampered
        for key in path[:-1]:
            parent = parent[key]
        last = path[-1]
        orig = parent[last]
        if isinstance(orig, bool):
            parent[last] = not orig
        elif isinstance(orig, int):
            parent[last] = orig + 1
        elif isinstance(orig, float):
            parent[last] = orig + 1.25 if orig == 0.0 else orig * 1.01 + 1e-9
        elif isinstance(orig, str):
            parent[last] = orig + "_TAMPERED"
        else:
            parent[last] = "TAMPERED"
        with pytest.raises(ValueError, match="Handoff integrity mismatch"):
            validate_handoff(tampered, expected=expected)


def test_frozen_gate_untouched_since_freeze_commit() -> None:
    diff = subprocess.check_output(
        [
            "git",
            "diff",
            "ef650e894dadb1a1607958e7770f2624e10cf335",
            "--",
            "exploratory/wave25_XA1_rtail_audit/design_gate.json",
            "exploratory/wave25_XA1_rtail_audit/verdict.py",
        ],
        cwd=str(REPO_ROOT),
        text=True,
    )
    assert diff == "", f"Frozen gate files were modified:\n{diff}"
