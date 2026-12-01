#!/usr/bin/env python3
"""Automated end-to-end verification suite for Moonshot 2 artifacts, controls, fonts, and repo hygiene."""

from __future__ import annotations

import csv
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any

from core_moonshot2 import OUT_DIR, REPO_ROOT, log_decision

FIG_DIR = OUT_DIR / "figures"
PDFFONTS = "/opt/homebrew/bin/pdffonts"


def _check_no_nan(obj: Any, path: str = "root") -> None:
    if isinstance(obj, float):
        if math.isnan(obj):
            raise AssertionError(f"NaN found at {path}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _check_no_nan(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _check_no_nan(v, f"{path}[{i}]")


def verify_all() -> None:
    checks: list[tuple[str, str]] = []

    # 1. Load & verify all 4 JSON artifacts
    u1 = json.loads((OUT_DIR / "unitA1_W_basis_positive_control.json").read_text())
    pa = json.loads((OUT_DIR / "prongA_cauchy_bootstrap_results.json").read_text())
    b1 = json.loads((OUT_DIR / "prongB1_finite_width_results.json").read_text())
    b2 = json.loads((OUT_DIR / "prongB2_4d_helicity_winfty_results.json").read_text())
    for name, data in (("unitA1", u1), ("prongA", pa), ("prongB1", b1), ("prongB2", b2)):
        _check_no_nan(data, name)
    checks.append(("JSON artifacts loaded & NaN-free", "PASS (4/4)"))

    # 2. Prong A Positive Controls
    assert u1["eh_exact_W_tr5_identity_max_err"] < 1e-35
    for ln in ("L12", "L34", "L23"):
        assert u1["vs_minus_eh_multiline_cauchy"]["lines"][ln]["tail_extrap_Ce_rel_err"] < 1e-3
        assert u1["vs_minus_eh_multiline_cauchy"]["lines"][ln]["tail_extrap_Co_rel_err"] < 1e-3
    checks.append(("Unit A1 W_{12|345} EH & multi-line Cauchy control", f"PASS (EH={u1['eh_exact_W_tr5_identity_max_err']:.2e})"))

    dr = pa["exp_A1_double_residue_and_1D_cauchy"]["double_residue_polynomial_control"]
    max_dr_err = 0.0
    for orb, pairs in dr.items():
        for nm, rec in pairs.items():
            assert rec["Ce_FullDegen_OOS"] < 1e-10, f"{orb} {nm} Ce failed <1e-10: {rec['Ce_FullDegen_OOS']}"
            assert rec["Co_FullDegen_OOS"] < 1e-10, f"{orb} {nm} Co failed <1e-10: {rec['Co_FullDegen_OOS']}"
            assert rec["Ce_SpinCap_OOS"] > 0.30, f"{orb} {nm} SpinCap did not reject VS"
            max_dr_err = max(max_dr_err, rec["Ce_FullDegen_OOS"], rec["Co_FullDegen_OOS"])
    checks.append(("Exp A1 exact double-residue polynomial gate (<1e-10)", f"PASS (max={max_dr_err:.2e})"))

    k2 = pa["exp_A2_level2_minimal_K2_theorem"]
    assert k2["s3_345_bose_rel_err"] < 1e-30
    assert k2["massless_s34_0_rel_err"] < 1e-18
    assert k2["m1_pole_residual"] < 1e-18 and k2["m3_pole_residual"] < 1e-18
    assert k2["K2_double_residue_D22_SpinCap_Ce_OOS"] < 1e-12
    assert k2["K2_double_residue_D22_SpinCap_Co_OOS"] < 1e-12
    checks.append(("Exp A2 exact level-2 minimal K_2 theorem", f"PASS (D22 Ce={k2['K2_double_residue_D22_SpinCap_Ce_OOS']:.2e})"))

    regs = pa["exp_A3_global_multi_line_cauchy_bootstrap"]["regimes"]
    vs_fd = regs["FullDegen_AllowN1"]["families"]["VS_minus_EH"]
    vs_sc = regs["SpinCap_NoN1"]["families"]["VS_minus_EH"]
    neg_dp = regs["SpinCap_NoN1"]["families"]["NEG_DoublePole_n2"]
    neg_sp = regs["SpinCap_NoN1"]["families"]["NEG_Spin2_n2_viol"]
    assert vs_fd["in_max_rel"] < 1e-3 and vs_fd["oos_bnd_rel"] < 1e-3
    assert vs_sc["exact_dual_Linf_LB"] > 0.50
    assert neg_dp["exact_dual_Linf_LB"] > 0.30
    assert neg_sp["exact_dual_Linf_LB"] > 5e-3
    checks.append(("Exp A3 global Cauchy positive & negative controls", f"PASS (VS FullDegen={vs_fd['in_max_rel']:.2e}, OOS={vs_fd['oos_bnd_rel']:.2e})"))

    # 3. Prong B1 Positive Controls & Findings
    assert b1["mechanism_FW_B_crossing_symmetric_smearing"]["gate0_pw_formula_parity_rel_err"]["J=0"] < 1e-13
    assert b1["mechanism_FW_B_crossing_symmetric_smearing"]["gate0_pw_formula_parity_rel_err"]["J=2"] < 1e-13
    fwc_h = b1["mechanism_FW_C_gravitational_herglotz_width"]["herglotz_self_energy_verification"]
    assert fwc_h["zero_physical_sheet_poles"] is True
    assert abs(fwc_h["uhp_winding_number_D1"]) < 1e-10
    for fam in ("TypeII_VS", "VS_plus_1.5_S24", "VS_plus_5.0_H3"):
        g = b1["mechanism_FW_B_crossing_symmetric_smearing"]["fw_b_gates_2_4_5_rep_cG_015"][fam]
        assert g["gate2_pass_alpha_lt_2"] and g["gate4_disp_closure_rel_err"] < 1e-4 and g["gate5_pass_shapiro_and_absorption"]
    for fam in ("Coon_q085", "Curved_n085"):
        sw = b1["mechanism_FW_B_crossing_symmetric_smearing"]["fw_b_7family_unitarity_and_eft_sweep"][fam]["sweep"]
        assert all(r["has_spinning_ghost"] for r in sw)
    checks.append(("Prong B1 FW-A/B/C 5-gate audit & Herglotz winding", f"PASS (winding={fwc_h['uhp_winding_number_D1']:.2e})"))

    # 4. Prong B2 Positive Controls & Findings
    e1 = b2["exp_B2_1_coupled_3helicity_2x2_psd"]
    assert e1["bosonic_2x2_normalization_control"]["ratio_err_from_exact_factor"] < 1e-75
    assert e1["coupled_2x2_models_audit"]["Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65"]["pass_full_2x2_psd"] is True
    assert e1["coupled_2x2_models_audit"]["Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65"]["inside_Attack1_std"] is True
    assert e1["coupled_2x2_models_audit"]["Heterotic_plus_0.2_gS24_a3_0"]["pass_full_2x2_psd"] is True
    assert e1["coupled_2x2_models_audit"]["VS_plus_gS24_a3_0_OBSTRUCTED"]["pass_full_2x2_psd"] is False
    assert b2["exp_B2_2_winfty_celestial_algebra"]["pure_w1inf_exact_zero"] is True
    assert abs(b2["exp_B2_3_5pt_s12_antiholo_pole"]["pole_1_over_sq12_scaling_ratio_100x"] - 100.0) < 1e-2
    checks.append(("Prong B2 80-digit 2x2 PSD, w_{1+infty}, 5-pt [12]=0 pole", f"PASS (Rank1={e1['bosonic_2x2_normalization_control']['ratio_err_from_exact_factor']:.2e})"))

    # 5. Figures existence + strict Arial-only pdffonts verification
    stems = [
        "fig1_prongA_positive_control_and_K2",
        "fig2_prongA_global_cauchy_bootstrap",
        "fig3_prongB1_finite_width_5gate_audit",
        "fig4_prongB2_4d_helicity_winfty",
    ]
    for stem in stems:
        for ext in ("png", "pdf", "svg"):
            p = FIG_DIR / f"{stem}.{ext}"
            assert p.exists() and p.stat().st_size > 1000, f"Missing or tiny figure: {p}"
        out = subprocess.check_output([PDFFONTS, str(FIG_DIR / f"{stem}.pdf")], text=True)
        lines = [ln.strip() for ln in out.splitlines()[2:] if ln.strip()]
        assert lines, f"No fonts found in {stem}.pdf"
        for ln in lines:
            font_name = ln.split()[0]
            assert "Arial" in font_name, f"Non-Arial font in {stem}.pdf: {ln}"
            assert "Type 3" not in ln, f"Type 3 font in {stem}.pdf: {ln}"
    checks.append(("4 figures (PNG/PDF/SVG) & Arial-only pdffonts", "PASS (4/4 PDFs 100% Arial)"))

    # 6. decisions.tsv schema check
    d_path = OUT_DIR / "decisions.tsv"
    assert d_path.exists()
    with d_path.open() as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    assert len(rows) >= 5 and rows[0] == ["ts", "phase", "decision", "why", "evidence", "result"]
    for idx, row in enumerate(rows[1:], start=2):
        assert len(row) == 6, f"decisions.tsv line {idx} has {len(row)} columns"
    checks.append(("decisions.tsv audit trail", f"PASS ({len(rows) - 1} entries)"))

    # 7. Repo hygiene: paper1/ and paper2/ untouched vs a0f5669
    diff_out = subprocess.check_output(
        ["git", "diff", "--stat", "a0f5669", "--", "paper1/", "paper2/"],
        cwd=str(REPO_ROOT),
        text=True,
    ).strip()
    assert diff_out == "", f"paper1/ or paper2/ modified!\n{diff_out}"
    checks.append(("Repo hygiene (paper1/ & paper2/ untouched)", "PASS"))

    print("=== MOONSHOT 2 VERIFICATION SUMMARY ===")
    for name, status in checks:
        print(f"  [OK] {name:52s} : {status}")
    log_decision(
        phase="Verification",
        decision="Ran automated verify_moonshot2.py across all JSONs, positive/negative controls, Arial-only PDFs, decisions.tsv, and repo hygiene",
        why="Mandatory end-to-end verification before writing final report and committing",
        evidence=str(REPO_ROOT / "exploratory/nonstring_4d_graviton/moonshot2_regime2_finitewidth/verify_moonshot2.py"),
        result=f"ALL {len(checks)}/{len(checks)} CHECKS PASSED",
    )


if __name__ == "__main__":
    verify_all()
    sys.exit(0)
