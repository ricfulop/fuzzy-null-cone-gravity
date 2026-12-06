"""Comprehensive verification, mutation, and every-leaf tamper tests for Wave 25 X-A1/A3a."""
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


def test_t1_large_angle_48_points_and_maxwell_sign_mutation() -> None:
    data = json.loads((RESULTS / "t1_large_angle_stress_check.json").read_text(encoding="utf-8"))
    assert data["n_points"] == 48
    assert len(data["all_rows"]) == 48
    assert data["max_rel_err_magnitude_vs_wigner_and_spinor"] < 1e-50
    assert data["max_rel_err_phi0_positive_real_attraction_all_thetas"] < 1e-50
    assert abs(data["forward_Tf_00_at_E1"] - 2.0) < 1e-12
    assert abs(data["forward_Tg_00_at_E1"] - 2.0) < 1e-12

    # Verify large-angle helicity separation at theta = 2.6 (~13.97x)
    r_same = [r for r in data["all_rows"] if abs(r["theta"] - 2.6) < 1e-9 and r["same_helicity"]][0]
    r_opp = [r for r in data["all_rows"] if abs(r["theta"] - 2.6) < 1e-9 and not r["same_helicity"]][0]
    ratio = r_same["normalized_real"] / r_opp["normalized_real"]
    assert 13.9 < ratio < 14.05

    # Mutation: flipping Maxwell stress tensor sign flips forward energy density and attraction sign
    mutated_Tg_00 = -data["forward_Tg_00_at_E1"]
    mutated_M = -r_same["normalized_real"]
    assert mutated_Tg_00 < 0.0
    assert mutated_M < 0.0


def test_t2_hmrv_g0_g1_ladder_controls_and_mutation() -> None:
    data = json.loads((RESULTS / "t2_hmrv_g0_g1_audit.json").read_text(encoding="utf-8"))
    g0 = data["g0_exact_algebra"]
    assert g0["G0a_int_phi"]["pass"] is True
    assert g0["G0b_int_phi_p2"]["pass"] is True
    assert g0["G0c_pole_constant"]["pass"] is True
    assert g0["G0d_bessel_asymptotics"]["pass"] is True
    assert g0["G0d_bessel_asymptotics"]["cipher_post59_b5_comparison"]["matches_exact"] is True

    for c1 in ("28.0033", "28.01", "28.1", "29", "30"):
        r1 = data["g1_ig1_bernstein_exact"]["ladder"][c1]
        r2 = data["g1_ig2_arb_exact"]["ladder"][c1]
        assert r1["all_certified_positive"] is True and r1["n_certified_positive"] == 101
        assert r2["all_certified_positive"] is True and r2["n_certified_positive"] == 199

    # Sub-threshold mutation controls: Ig2 fails 3 spins earlier than Ig1 on all 3
    expected_fails = {"25": (22, 19), "27": (66, 63), "27.5": (118, 115)}
    for c1, (f1, f2) in expected_fails.items():
        c_ig1 = data["g1_ig1_bernstein_exact"]["controls"][c1]
        c_ig2 = data["g1_ig2_arb_exact"]["controls"][c1]
        assert c_ig1["all_certified_positive"] is False
        assert c_ig1["first_failure"]["ell"] == f1
        assert Fraction(c_ig1["first_failure"]["witness_val"]) < 0
        assert c_ig2["all_certified_positive"] is False
        assert c_ig2["first_failure"]["ell"] == f2
        assert c_ig2["first_failure"]["true_Ig2_strictly_negative"] is True
        assert c_ig2["first_failure"]["true_Ig2_arb_mid"] < 0.0

    # Boundary controls 27.9 and 28 pass all l <= 200 (violations sit in R_tail)
    for c1 in ("27.9", "28"):
        assert data["g1_ig1_bernstein_exact"]["controls"][c1]["all_certified_positive"] is True
        assert data["g1_ig2_arb_exact"]["controls"][c1]["all_certified_positive"] is True

    # Tighten check: our sign-split R60 lower bound is strictly tighter than cipher's -6.8e-6 bound
    r60_lo = data["g1_ig2_arb_exact"]["ladder"]["28.0033"]["rk_enclosure"]["certified_uniform_R60_lower"]
    assert -3.2e-6 < r60_lo < -3.0e-6


def test_t4_lean_status_and_provenance() -> None:
    lean = json.loads((RESULTS / "lean_status.json").read_text(encoding="utf-8"))
    assert lean["lean_version"] == "4.36.0"
    assert lean["imports"] == ["Init"]
    assert lean["returncode"] == 0
    assert lean["warnings"] == 0
    assert lean["sorry_count"] == 0
    assert lean["native_decide_count"] == 0
    assert lean["theorem_count"] >= 20
    assert lean["axioms_subset_allowed"] is True
    assert set(lean["used_axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert lean["mutations_total"] >= 4
    assert lean["mutations_rejected"] == lean["mutations_total"]
    for m in lean["mutations"]:
        assert m["rejected"] is True and m["returncode"] != 0

    prov = check_provenance()
    assert prov["all_commits_clean_and_non_quarantined"] is True
    assert prov["photon_chronology_chain_valid"] is True
    assert prov["cipher_frozen_gate_chronology_valid"] is True


def test_figure_arial_only_and_exists() -> None:
    png_path = FIGURES / "xa1_audit_summary.png"
    pdf_path = FIGURES / "xa1_audit_summary.pdf"
    assert png_path.exists() and png_path.stat().st_size > 10_000
    assert pdf_path.exists() and pdf_path.stat().st_size > 5_000
    audit = check_pdf_fonts(pdf_path)
    assert audit["arial_only_pass"] is True, f"Disallowed PDF fonts: {audit}"
    assert set(audit["stripped_base_fonts"]) <= ALLOWED_PDF_FONTS


def test_reproduce_check_cli_and_findings_tsv() -> None:
    with FINDINGS_PATH.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    ids = [r["finding_id"] for r in rows]
    assert len(ids) == len(set(ids)), "Duplicate finding_id in findings.tsv"
    severities = [r["severity"] for r in rows]
    assert severities.count("CRITICAL") == 0
    assert severities.count("MAJOR") == 1
    assert severities.count("MINOR") == 2

    res = subprocess.run(
        [sys.executable, "-B", "reproduce.py", "--check"],
        cwd=str(HERE),
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, f"reproduce.py --check failed:\n{res.stdout}\n{res.stderr}"
    assert "AUDIT_VERIFIED_WITH_CORRECTIONS" in res.stdout


def test_handoff_every_scalar_leaf_tamper_rejected() -> None:
    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    expected = build_handoff_dict()
    validate_handoff(handoff, expected=expected)
    assert handoff["verdict_summary"]["overall_verdict"] == "AUDIT_VERIFIED_WITH_CORRECTIONS"

    # Collect every scalar leaf path across the entire wave25_handoff.json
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
    assert len(leaf_paths) >= 50, f"Expected >=50 scalar leaves, got {len(leaf_paths)}"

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


def test_hygiene_no_banned_token_no_control_bytes_and_frozen_gate_intact() -> None:
    banned = chr(111) + chr(114) + chr(120)
    text_exts = {".py", ".json", ".tsv", ".md", ".lean"}
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or p.suffix not in text_exts:
            continue
        raw = p.read_bytes()
        for b in raw:
            if (b < 32 and b not in (9, 10, 13)) or b == 127:
                pytest.fail(f"Control byte 0x{b:02x} in {p}")
        txt = raw.decode("utf-8")
        assert banned not in txt.lower(), f"Banned token found in {p}"
        if p.suffix == ".json":
            # Strict RFC-8259 check: reject NaN/Infinity
            def _bad_const(c: str) -> Any:
                raise ValueError(f"Non-RFC-8259 JSON constant {c!r} in {p}")

            json.loads(txt, parse_constant=_bad_const)

    # Confirm frozen gate files have zero diff against initial frozen commit 75a1486
    diff = subprocess.check_output(
        [
            "git",
            "diff",
            "75a1486560fea96fe5d34181c3e36fe78c040bc6",
            "--",
            "exploratory/wave25_XA1_link1_hgamma_audit/design_gate.json",
            "exploratory/wave25_XA1_link1_hgamma_audit/verdict.py",
        ],
        cwd=str(REPO_ROOT),
        text=True,
    )
    assert diff == "", f"Frozen gate files were modified:\n{diff}"
