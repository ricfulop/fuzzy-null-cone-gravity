#!/usr/bin/env python3
"""Verification test suite for Wave 8 Track W2 (Wall 2: Non-String Matrix Gravity)."""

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
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave8-wall2-matrix-gravity-2026-12-01"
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
    for fname in ("prong1_largeN_sdp_results.json", "prong2_clm_lorentzian_results.json"):
        rp = REPO_DIR / fname
        sp = SCRATCH_DIR / fname
        assert rp.exists(), f"Missing repo artifact: {rp}"
        assert sp.exists(), f"Missing scratch mirror artifact: {sp}"
        d_repo = _load_strict_json(rp)
        d_scratch = _load_strict_json(sp)
        assert set(d_repo.keys()) == set(d_scratch.keys())


def test_prong1_bipz_calibration() -> None:
    d = _load_strict_json(REPO_DIR / "prong1_largeN_sdp_results.json")
    pc1 = d["positive_control_1_bipz"]
    for well_key in ("single_well_m2_+1", "double_well_m2_-1"):
        w = pc1[well_key]
        br = w["brackets"]
        widths = []
        for L in ("L4", "L6", "L8", "L10", "L12", "L16", "L20", "L24"):
            b = br[L]
            assert b["exact_t2_inside"] is True, f"{well_key} {L} missed exact t2"
            assert b["exact_t4_inside"] is True, f"{well_key} {L} missed exact t4"
            assert b["t2_min"] <= w["exact_bipz"]["t2"] <= b["t2_max"]
            widths.append(b["t2_width"])
        for a, b in zip(widths, widths[1:]):
            assert b <= a + 1e-12, f"{well_key} non-monotonic width: {a} -> {b}"
        assert br["L8"]["t2_width"] < 0.30
        assert br["L24"]["t2_midpoint_err"] < 5e-4


def test_prong1_ym2_virial_and_massless_phase() -> None:
    d = _load_strict_json(REPO_DIR / "prong1_largeN_sdp_results.json")
    pc2 = d["positive_control_2_ym2"]
    assert pc2["scans"]["m2_0.0"]["L6"]["bounded"] is False
    assert pc2["scans"]["m2_0.0"]["L8"]["bounded"] is False

    for mk in ("m2_2.0", "m2_1.0", "m2_0.5", "m2_0.1"):
        sc = pc2["scans"][mk]
        assert sc["L6"]["bounded"] is True and sc["L8"]["bounded"] is True
        w6 = sc["L6"]["t2_max"] - sc["L6"]["t2_min"]
        w8 = sc["L8"]["t2_max"] - sc["L8"]["t2_min"]
        assert w8 < w6
        assert sc["L8"]["t2_min"] >= sc["L6"]["t2_min"] - 1e-7
        assert sc["L8"]["t2_max"] <= sc["L6"]["t2_max"] + 1e-7

    hmc24 = pc2["finite_N_hmc"]["m2_0.5_N24"]
    assert abs(hmc24["virial_lhs"] - 2.0) < 0.02
    l8_05 = pc2["scans"]["m2_0.5"]["L8"]
    assert l8_05["t2_min"] <= hmc24["t2_mean"] <= l8_05["t2_max"]


def test_prong1_core_soD_split_myers_and_negatives() -> None:
    d = _load_strict_json(REPO_DIR / "prong1_largeN_sdp_results.json")
    core = d["core_soD_comparison"]
    for D_key in ("D4", "D6", "D10"):
        l8_m0 = core[D_key]["m2_0.0"]["L8"]
        l8_m1 = core[D_key]["m2_1.0"]["L8"]
        assert l8_m0["bounded"] is True
        assert l8_m1["bounded"] is True
        hmc = core[D_key]["hmc_N12_m2_1.0"]
        assert l8_m1["t2_min"] - 1e-3 <= hmc["t2_mean"] <= l8_m1["t2_max"] + 1e-3

    # Split SO(3) x SO(D-3) L8 Shor-McCormick bounds overlap with isotropic SO(D)
    for sk in ("D4_d3", "D6_d3", "D10_d3"):
        sm = d["core_anisotropic_split"][sk]["iso_m1.0"]["L8_shor_mccormick"]
        assert sm["t2_E"]["min"] < sm["t2_E"]["max"]
        assert sm["t2_I"]["min"] < sm["t2_I"]["max"]

    # Anisotropic mass skews t2_E / t2_I > 1 strictly above 1
    aniso = d["core_anisotropic_split"]["D4_d3"]["aniso_0.2_2.0"]["L6"]
    assert aniso["anisotropy_ratio_t2E_over_t2I"]["min"] > 1.05

    # Myers flux breaks M3 <-> -M3 symmetry
    myers = d["core_d4_myers"]["m2_1.0"]["alpha_0.3"]
    assert abs(myers["M3"]["min"]) > abs(myers["M3"]["max"])

    # Negative controls: every broken constraint must fail feasibility
    neg = d["negative_controls"]
    for key in ("negative_t2_moment_violation", "cauchy_schwarz_t2sq_gt_t4_violation", "broken_cyclicity_constraint"):
        assert neg[key]["passed"] is True
        assert neg[key]["status"] != "Solved"


def test_prong2_calibrations_and_nns_audit() -> None:
    d = _load_strict_json(REPO_DIR / "prong2_clm_lorentzian_results.json")
    cal = d["calibrations"]

    # Wick D=4 calibration vs exact reweighted HMC
    for key, rec in cal["wick_ym_d4"].items():
        cl = rec["clm"]
        rw = rec["reweighted_hmc"]
        assert isinstance(cl["CLM_TRUSTED"], bool)
        assert cl["CLM_STATUS"] == ("CLM_TRUSTED" if cl["CLM_TRUSTED"] else "CLM_UNTRUSTED_DRIFT_TAIL")
        if cl["CLM_TRUSTED"]:
            diff = abs(cl["holomorphic_moments"]["t2"]["re_mean"] - rw["t2"]["re_mean"])
            se = math.hypot(cl["holomorphic_moments"]["t2"]["re_se"], rw["t2"]["re_se"])
            assert diff <= max(3.5 * se, 0.03), f"Wick {key} mismatch: CLM={cl['holomorphic_moments']['t2']['re_mean']}, RW={rw['t2']['re_mean']}"

    # Complex-flux Myers calibration
    for key, rec in cal["myers_cplx_d4"].items():
        cl = rec["clm"]
        rw = rec["reweighted_hmc"]
        if cl["CLM_TRUSTED"]:
            diff_m3 = abs(cl["holomorphic_moments"]["M3"]["re_mean"] - rw["M3"]["re_mean"])
            se_m3 = math.hypot(cl["holomorphic_moments"]["M3"]["re_se"], rw["M3"]["re_se"])
            assert diff_m3 <= max(3.0 * se_m3, 0.05), f"Myers {key} M3 mismatch: {diff_m3} (se={se_m3})"

    # NT D=4 trusted calibration vs exact reweighted HMC
    trusted_nt_cal = 0
    for key, rec in cal["nt_lorentzian_d4"].items():
        cl = rec["clm"]
        rw = rec["reweighted_hmc"]
        if cl["CLM_TRUSTED"]:
            trusted_nt_cal += 1
        if cl["CLM_TRUSTED"] and rw is not None:
            diff_t0 = abs(cl["holomorphic_moments"]["t0"]["re_mean"] - rw["t0"]["re_mean"])
            se_t0 = math.hypot(cl["holomorphic_moments"]["t0"]["re_se"], rw["t0"]["re_se"])
            assert diff_t0 <= max(4.0 * se_t0, 0.06), f"NT {key} t0 mismatch"
    assert trusted_nt_cal >= 3

    # All sweep ensembles must satisfy NNS consistency rule
    n_trusted_sweep = 0
    for Dk, d_dict in d["lorentzian_sweep"].items():
        for ek, rec in d_dict.items():
            assert "CLM_TRUSTED" in rec and "CLM_STATUS" in rec
            if not rec.get("diverged", False):
                nns_ok = (rec["nns"]["exp_decay"] or rec["nns"]["p_drift"] > 3.0) and rec["N_herm"]["bounded"]
                assert rec["CLM_TRUSTED"] == bool(nns_ok), f"Inconsistent trust tag in {Dk}.{ek}"
            if rec["CLM_TRUSTED"]:
                n_trusted_sweep += 1
                assert math.isfinite(rec["spatial_inertia_herm"]["anisotropy_l1_over_lLast"])
                assert math.isfinite(rec["causality_locality"]["w_band_over_N_mean"])
                assert math.isfinite(rec["spin2_vs_spin0"]["m2_over_m0_susceptibility"])
    assert n_trusted_sweep >= 12


def test_lean4_compiles_with_standard_axioms() -> None:
    lean_file = REPO_DIR / "wall2_matrix_gravity_theorems.lean"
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
    axiom_lines = [ln for ln in res.stdout.splitlines() if "depends on axioms:" in ln]
    assert len(axiom_lines) >= 7
    for ln in axiom_lines:
        _, rhs = ln.split("depends on axioms:", 1)
        rhs = rhs.strip().strip("[]")
        used = {x.strip() for x in rhs.split(",") if x.strip()}
        assert used.issubset(allowed_axioms), f"Non-standard axioms in: {ln}"


def test_figures_exist_and_arial_only_pdfs() -> None:
    stems = ("fig1_largeN_sdp_bootstrap", "fig2_lorentzian_clm_causality_and_spin2")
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
