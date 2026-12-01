#!/usr/bin/env python3
"""Unit and scientific verification tests for Wave 7C Bridge B & C audit."""

from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

CODE_DIR = Path(__file__).resolve().parent
if str(CODE_DIR) not in sys.path:
    sys.path.insert(0, str(CODE_DIR))

import audit_bridge_bc_lab as w7c  # noqa: E402

SCRATCH_DIR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave7c-bridge-bc-audit-2026-12-01")


def _strip_lean_comments(src: str) -> str:
    no_block = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    return "\n".join(line.split("--", 1)[0] for line in no_block.splitlines())


def test_wave7c_lean_theorems_compile_cleanly() -> None:
    """Both repo and scratch copies of wave7c_bridge_bc_theorems.lean compile with 0 sorry & 0 warnings."""
    repo_lean = CODE_DIR / "wave7c_bridge_bc_theorems.lean"
    scratch_lean = SCRATCH_DIR / "wave7c_bridge_bc_theorems.lean"
    assert repo_lean.exists() and scratch_lean.exists()
    repo_txt = repo_lean.read_text(encoding="utf-8")
    assert repo_txt == scratch_lean.read_text(encoding="utf-8")
    assert not re.search(r"\bsorry\b", _strip_lean_comments(repo_txt))
    for path in (repo_lean, scratch_lean):
        res = subprocess.run(["/Users/ricfulop/.elan/bin/lean", str(path)], capture_output=True, text=True, check=False)
        assert res.returncode == 0, f"Lean failed on {path}:\n{res.stdout}\n{res.stderr}"
        assert "sorryAx" not in res.stdout
        assert "warning" not in res.stderr.lower() and "warning" not in res.stdout.lower()


def test_zero_nans_and_zero_banned_tokens_across_bridge_bc_and_wave7c() -> None:
    """Ensure 0 non-finite floats and 0 banned 3-letter CLI tokens across Bridge B, Bridge C, and Wave 7C."""
    payload = w7c.run_wave7c_audit()
    assert payload["total_nonfinite_across_bridge_bc"] == 0
    assert payload["total_banned_tokens_across_bridge_bc"] == 0
    for py_path in sorted(CODE_DIR.glob("*.py")):
        nf, ban = w7c.audit_payload(py_path.read_text(encoding="utf-8"), path=py_path.name)
        assert nf == 0 and ban == 0
    nf_l, ban_l = w7c.audit_payload((CODE_DIR / "wave7c_bridge_bc_theorems.lean").read_text(encoding="utf-8"), path="lean")
    assert nf_l == 0 and ban_l == 0


def test_catch_c2_polynomial_degrees_and_catch_c3_spinor_identity() -> None:
    """Prove Catch C2 (deg((stu)^2 S24) == deg(f_Het) = 2n > 2n-2) & Catch C3 ([45]/<P3> & 2 sum s^4) at >=40 digits."""
    c2 = w7c.run_catch_c2_degree_audit(dps=45)
    assert c2["all_levels_match"] is True
    for n in (2, 3, 4, 5):
        row = c2["levels"][f"n={n}"]
        assert row["deg_f_VS"] == 2 * n - 2
        assert row["deg_f_Het"] == 2 * n
        assert row["deg_gS24"] == 2 * n
        assert row["next_diff_rel_gs24"] < 1e-40

    c3 = w7c.run_catch_c3_spinor_identity_audit(dps=45)
    assert c3["verified_finite_limit"] is True
    assert c3["max_spinor_rel_err"] < 1e-35
    assert c3["max_poly_rel_err"] < 1e-35


def test_unified_scorecard_and_arial_pdf() -> None:
    """Confirm unified scorecard discriminators (controls vs Win1/2/3 & NegCtrl) and Arial-only figure fonts."""
    data = json.loads((SCRATCH_DIR / "results_wave7c_bridge_bc_audit.json").read_text(encoding="utf-8"))
    by_m = {r["model"]: r for r in data["unified_nonstring_scorecard"]}
    assert len(by_m) == 10
    for ctrl in ("Ctrl_VS_typeII", "Ctrl_VS_heterotic"):
        assert by_m[ctrl]["bridgeC_2A_cemz_eps1"] is True
        assert by_m[ctrl]["bridgeC_2A_fwb"] is True
        assert by_m[ctrl]["bridgeC_2B_no_j0"] is True
        assert by_m[ctrl]["bridgeC_2C_5pt_mhv_pole_free"] is True

    # Catch C4 genuine 4-pt exclusions:
    for bad4 in ("Win1_Literal_VS_5H3_0.6_4H3", "Win2_Het_Literal_h0.5_0.2gS24", "Win3_Bosonic_ReggeSafe_a3_0.65", "Win3_Bosonic_Literal_a3_0.65", "NegCtrl_GR_R3_a3_0.65"):
        assert by_m[bad4]["bridgeC_2A_cemz_eps1"] is False
        assert by_m[bad4]["bridgeC_2B_no_j0"] is False

    # Regge-safe moderate Win1 & Win2_h0 pass 4-pt CEMZ + no_j0 + SM pert, separated by Het sat / 5-pt MHV:
    for rmod in ("Win1_ReggeSafe_VS_5H3_4H3", "Win2_Het_0.5gS24_h0"):
        assert by_m[rmod]["bridgeC_2A_cemz_eps1"] is True
        assert by_m[rmod]["bridgeC_2B_no_j0"] is True
        assert by_m[rmod]["bridgeB_M3_sm_pert"] is True
        assert by_m[rmod]["bridgeB_M3_het_sat_survives"] is False
        assert by_m[rmod]["bridgeC_2C_5pt_mhv_pole_free"] is False

    assert by_m["Win1_ReggeSafe_20H3"]["wave7a_4pt_n28"] is False
    assert by_m["Win1_ReggeSafe_20H3"]["bridgeC_2A_fwb"] is False

    pdf_p = SCRATCH_DIR / "figures" / "fig1_wave7c_unified_nonstring_verdict.pdf"
    assert pdf_p.exists()
    f_out = subprocess.run(["/opt/homebrew/bin/pdffonts", str(pdf_p)], capture_output=True, text=True, check=True).stdout
    font_lines = [ln for ln in f_out.splitlines()[2:] if ln.strip()]
    assert len(font_lines) >= 1
    assert all("Arial" in ln for ln in font_lines), f"Non-Arial font found:\n{f_out}"
