#!/usr/bin/env python3
"""Verification test suite for Wave 8 Track W1 (Wall 1: Non-MHV 5-pt & Non-String 4D Search)."""

from __future__ import annotations

import json
import math
import re
import subprocess
from pathlib import Path
from typing import Any

import pytest

REPO_DIR = Path(__file__).resolve().parent
SCRATCH_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave8-wall1-nonmhv-5pt-2026-12-01"
)
LEAN_BIN = Path("/Users/ricfulop/.elan/bin/lean")
PDFFONTS_BIN = Path("/opt/homebrew/bin/pdffonts")


def _reject_nonfinite(token: str) -> Any:
    raise ValueError(f"Non-finite JSON constant encountered: {token}")


def _assert_all_finite(obj: Any, path: str = "root") -> None:
    if isinstance(obj, float):
        assert math.isfinite(obj), f"Non-finite float at {path}: {obj}"
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _assert_all_finite(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            _assert_all_finite(v, f"{path}[{idx}]")


def _load_strict_json(path: Path) -> dict[str, Any]:
    raw = path.read_text(encoding="utf-8")
    data = json.loads(raw, parse_constant=_reject_nonfinite)
    _assert_all_finite(data, path.name)
    return data


def test_no_banned_token_anywhere() -> None:
    banned = ("o" + "r" + "x").lower()
    exts = {".py", ".json", ".lean", ".md", ".tsv", ".svg"}
    for base in (REPO_DIR, SCRATCH_DIR):
        if not base.exists():
            continue
        for p in base.rglob("*"):
            if p.is_file() and p.suffix.lower() in exts:
                text = p.read_text(encoding="utf-8", errors="replace").lower()
                assert banned not in text, f"Forbidden 3-letter token found in {p}"


def test_json_artifacts_strictly_finite_and_mirrored() -> None:
    for fname in ("prong1_nonmhv_5pt_results.json", "prong2_nonstring_search_results.json"):
        rp = REPO_DIR / fname
        sp = SCRATCH_DIR / fname
        assert rp.exists(), f"Missing repo artifact: {rp}"
        assert sp.exists(), f"Missing scratch mirror artifact: {sp}"
        dr = _load_strict_json(rp)
        ds = _load_strict_json(sp)
        assert set(dr.keys()) == set(ds.keys())


def test_prong1_positive_controls_and_heterotic_klt() -> None:
    d = _load_strict_json(REPO_DIR / "prong1_nonmhv_5pt_results.json")
    pc = d["positive_controls"]
    assert pc["heterotic_5pt_bose_sym"]["perm12_rel_err"] < 1e-45
    assert pc["heterotic_5pt_bose_sym"]["perm34_rel_err"] < 1e-45
    assert pc["heterotic_5pt_low_energy_vs_eh_rel_err_at_0p08"] < 1e-7

    col = pc["collinear_10_channels"]
    for m in ("Pure_EH", "TypeII_VS", "Heterotic_KLT"):
        assert col[m]["max_holo_mp_pure_graviton_rel_err"] < 1e-10
        assert col[m]["max_holo_12_abs_res"] < 1e-60
        assert col[m]["max_antiholo_abs_res"] < 1e-14

    dil = col["Heterotic_KLT"]["pp_dilaton_scale4_check"]
    assert abs(dil["ratio_0p225_over_0p45"] - 1.0 / 256.0) / (1.0 / 256.0) < 0.05

    soft = pc["soft_theorems"]
    for m in ("Pure_EH", "TypeII_VS", "Heterotic_KLT"):
        assert soft[m]["max_S0_rel_err_nonzero_legs"] < 1e-6
        assert soft[m]["max_S01_rel_err_nonzero_legs"] < 1e-10


def test_prong1_nonmhv_win1_and_win2_obstructions() -> None:
    d = _load_strict_json(REPO_DIR / "prong1_nonmhv_5pt_results.json")
    w1 = d["window_i_nonmhv_mpppp"]
    assert w1["R4_local_1"]["bcfw_shift_variance_across_q2345"] < 1e-40
    assert w1["R4_local_1"]["soft_leg1_minus"]["cov_S01_rel"] < 1e-30
    assert w1["cov_4ch_reference_xi_dependence"]["R4_local_1"] < 1e-40
    assert w1["D4R4_local_sig2"]["bcfw_shift_variance_across_q2345"] < 1e-40

    assert w1["Win1_H3_m2"]["bcfw_shift_variance_across_q2345"] > 1e-6
    assert w1["cov_4ch_reference_xi_dependence"]["Win1_H3_m2"] > 1e-3

    w2 = d["window_ii_single_minus_s24"]
    assert w2["bcfw_shift_variance_02_vs_03"] > 0.5
    assert w2["cov_7ch_reference_xi_dependence"] > 0.5
    assert w2["soft_leg1_minus"]["cov_S01_rel"] < 1e-4


def test_prong2_massive_poles_heterotic_sdp_and_nonstring_search() -> None:
    d = _load_strict_json(REPO_DIR / "prong2_nonstring_search_results.json")
    pa = d["part_a_massive_poles_and_sdp"]
    assert pa["bosonic_K_cs_control"]["K_cs"] == 1.0
    assert pa["win1_n2_j4_exact_1_over_525_err"] < 1e-45
    assert abs(pa["win1_sigma2sq_H3_partial_waves"][1]["sig2sq_H3_c_n_2n"] - 1.0 / 525.0) < 1e-12
    assert pa["win1_sigma2sq_H3_partial_waves"][1]["TypeII_VS_c_n_2n"] == 0.0
    assert pa["win1_sigma2sq_H3_partial_waves"][1]["TypeII_VS_ch_max"] == 0.0

    for deg_row in pa["catch_c2_g_s24_exact_degree_2n"]:
        assert deg_row["J_max_nonzero"] == deg_row["expected_2n"]

    assert pa["win2_typeII_vs_sdp"]["cg_max_clarabel"] < 1e-6
    het_n8 = pa["win2_heterotic_sdp_by_N"][-1]
    assert het_n8["N_cut"] == 8
    assert het_n8["status_max"] == "Solved"
    assert het_n8["sdp_vs_schur_diff"] < 1e-9
    assert len(pa["heterotic_joint_cg_ch_ellipse_N8"]) == 16
    assert len(pa["five_pt_double_pole_control"]) == 4

    pb = d["part_b_nonstring_4gate_search"]
    bent = {round(r["alpha"], 2): r for r in pb["family2_bent_regge_alpha"]}
    assert bent[0.85]["gate1_unitarity"] is False
    assert bent[0.90]["gate1_unitarity"] is False
    assert bent[1.00]["gate1_unitarity"] is True
    assert bent[1.00]["gate3_disp_and_crossing"]["crossing_defect_st_vs_ts"] < 1e-6
    assert bent[1.05]["gate3_disp_and_crossing"]["crossing_defect_st_vs_ts"] > 5e-4

    sc = pb["four_gate_scorecard"]
    pass_cands = [r["candidate"] for r in sc if r["overall_pass"]]
    assert pass_cands == ["Type II VS (String Ctrl)", "Heterotic KLT (String Ctrl)"]


def test_lean4_compiles_with_standard_axioms() -> None:
    lean_file = REPO_DIR / "wall1_nonmhv_5pt_theorems.lean"
    assert lean_file.exists()
    content = lean_file.read_text(encoding="utf-8")
    stripped = re.sub(r"/-.*?-/", "", content, flags=re.S)
    stripped = "\n".join(line.split("--", 1)[0] for line in stripped.splitlines())
    assert not re.search(r"\bsorry\b", stripped)
    if not LEAN_BIN.exists():
        pytest.skip("Lean binary not found")
    res = subprocess.run([str(LEAN_BIN), str(lean_file)], capture_output=True, text=True, check=False)
    assert res.returncode == 0, f"Lean failed:\n{res.stdout}\n{res.stderr}"
    assert "sorryAx" not in res.stdout
    assert "warning:" not in (res.stdout + res.stderr).lower()
    allowed_axioms = {"", "propext", "Classical.choice", "Quot.sound"}
    axiom_lines = [
        ln for ln in res.stdout.splitlines()
        if "depends on axioms:" in ln or "does not depend on any axioms" in ln
    ]
    assert len(axiom_lines) >= 9
    for ln in axiom_lines:
        if "does not depend on any axioms" in ln:
            continue
        _, rhs = ln.split("depends on axioms:", 1)
        rhs = rhs.strip().strip("[]")
        used = {x.strip() for x in rhs.split(",") if x.strip()}
        assert used.issubset(allowed_axioms), f"Non-standard axioms in: {ln}"


def test_figures_exist_and_arial_only_pdfs() -> None:
    stems = ("fig1_nonmhv_5pt_bcfw_and_soft", "fig2_double_pole_unitarity_and_nonstring_search")
    for stem in stems:
        for ext in ("png", "pdf", "svg"):
            p_repo = REPO_DIR / "figures" / f"{stem}.{ext}"
            p_scr = SCRATCH_DIR / "figures" / f"{stem}.{ext}"
            assert p_repo.exists() and p_repo.stat().st_size > 1024, f"Missing/empty figure {p_repo}"
            assert p_scr.exists() and p_scr.stat().st_size > 1024, f"Missing/empty scratch figure {p_scr}"
        if PDFFONTS_BIN.exists():
            pdf_path = REPO_DIR / "figures" / f"{stem}.pdf"
            out = subprocess.run([str(PDFFONTS_BIN), str(pdf_path)], capture_output=True, text=True, check=True).stdout
            lines = [ln for ln in out.splitlines() if ln.strip()]
            assert len(lines) >= 3, f"Unexpected pdffonts output for {pdf_path}:\n{out}"
            for font_ln in lines[2:]:
                font_name = font_ln.split()[0]
                assert "Arial" in font_name, f"Non-Arial font in {pdf_path}: {font_ln}"
