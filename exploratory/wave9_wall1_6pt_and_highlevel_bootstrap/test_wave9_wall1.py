"""Comprehensive verification suite for Wave 9 Wall 1 (6-pt, n_exact=2..5 Cauchy, n<=40 scan, Lean 4, Arial PDFs)."""

from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
from typing import Any, Dict

import numpy as np
import pytest

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_SCRATCH_DIR = "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave9-wall1-6pt-bootstrap-2026-12-01"
_LEAN_BIN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
_PDFFONTS_BIN = "/opt/homebrew/bin/pdffonts"
_BANNED_TOK = ("o" + "r" + "x")


def _assert_all_finite(obj: Any) -> None:
    if isinstance(obj, float):
        assert math.isfinite(obj), f"Non-finite float found: {obj}"
    elif isinstance(obj, dict):
        for v in obj.values():
            _assert_all_finite(v)
    elif isinstance(obj, list):
        for v in obj:
            _assert_all_finite(v)


def _load_json(name: str) -> Dict[str, Any]:
    path = os.path.join(_THIS_DIR, name)
    with open(path, "r") as f:
        raw = f.read()
    assert "NaN" not in raw and "Infinity" not in raw
    data = json.loads(raw)
    _assert_all_finite(data)
    return data


def test_prong1_exact_6pt_and_double_soft() -> None:
    p1 = _load_json("prong1_6pt_results.json")
    pa = p1["part_a_exact_6pt_sym_collinear_factorization"]
    assert pa["momentum_conservation_err"] < 1e-55
    assert pa["massless_err"] < 1e-55
    assert pa["hodges_drop_diff"] < 1e-50
    assert pa["hodges_vs_klt_diff"] < 1e-50
    assert pa["bg_ym_n5_rel_err"] < 1e-50
    assert pa["bg_ym_n6_rel_err"] < 1e-50
    assert pa["nmhv_bg_gauge_err"] < 1e-45
    assert pa["perm_symmetry_S2xS4_48_max_err"] < 1e-50

    coll = pa["collinear_summary"]
    assert coll["total_checks"] == 30
    assert coll["holo_nonzero_pole_count"] == 14
    assert coll["holo_nonzero_max_split_rel_err"] < 1e-18

    fac = pa["factorization_3pt_massless"]
    assert fac["mhv_012_s_times_M6_EH"] < 1e-19
    assert fac["mhv_023_s_times_M6_EH"] < 1e-19
    assert fac["nmhv_013_P_plus_channel_rel_err"] < 1e-16
    assert fac["spurious_mhv_023_gS24_unit_residue"] > 1e6
    assert fac["spurious_mhv_012_h0p5_allplus_factor"] > 1e8

    pb = p1["part_b_consecutive_double_soft"]
    pp = pb["same_helicity_5p_6p_MHV"]
    mp_d = pb["mixed_helicity_5m_6p_NMHV"]
    assert pp["orderA_eps4_1e4_eps5_1e14_CS_S01_M5_rel_err"] < 1e-22
    assert pp["orderB_eps4_1e14_eps5_1e4_CS_S01_M5_rel_err"] < 1e-22
    assert pp["commutator_S0_S5p_S6p_rel"] == 0.0
    assert pp["commutator_Delta_1e8"] < 1e-7
    assert pp["ratio_nonlinearity_1e8"] < 1e-7
    assert pp["commutes"] is True

    assert mp_d["orderA_5p_softest_CS_S01_M5_rel_err"] < 1e-20
    assert mp_d["commutator_S0_only_S5m_S6p_rel"] == 0.0
    assert mp_d["commutator_Delta_1e8"] > 0.5
    assert mp_d["ratio_nonlinearity_1e8"] > 0.2
    assert mp_d["noncommuting_subleading"] is True


def test_prong1_3x3_4x4_lp_clarabel_and_bridgeC() -> None:
    p1 = _load_json("prong1_6pt_results.json")
    pc = p1["part_c_6pt_massive_sdp"]

    b = pc["bounds_2x2_3x3_4x4"]
    for tier, v in b.items():
        assert v["S24_lp"][2:] == ["Optimal", "Optimal"], f"{tier} S24 LP status"
        assert v["H3_lp"][2:] == ["Optimal", "Optimal"], f"{tier} H3 LP status"
        assert v["S24_clarabel"][2:] == ["Solved", "Solved"], f"{tier} S24 Clarabel status"
        assert v["H3_clarabel"][2:] == ["Solved", "Solved"], f"{tier} H3 Clarabel status"
        assert abs(v["S24_lp"][0] - v["S24_exact_schur"]["c_min"]) < 1e-8
        assert abs(v["S24_lp"][1] - v["S24_exact_schur"]["c_max"]) < 1e-8
        assert abs(v["S24_clarabel"][1] - v["S24_exact_schur"]["c_max"]) < 1e-8
        for dk in ("++", "--", "+-", "-+"):
            assert v["2D_extremes_lp"][dk]["status"] == "Optimal"
            assert v["2D_extremes_clarabel"][dk]["status"] == "Solved"
            svec = np.array([1.0 if dk[0] == "+" else -1.0, 1.0 if dk[1] == "+" else -1.0])
            lobj = float(svec @ np.array(v["2D_extremes_lp"][dk]["x"]))
            cobj = float(svec @ np.array(v["2D_extremes_clarabel"][dk]["x"]))
            assert abs(lobj - cobj) < 1e-6, f"{tier} {dk} obj mismatch: LP={lobj} vs CL={cobj}"
            if tier.startswith("4x4"):
                assert np.allclose(v["2D_extremes_lp"][dk]["x"], v["2D_extremes_clarabel"][dk]["x"], atol=1e-6)

    # 3x3 null-lock kills c < 0; 4x4 n=4,J=2 caps S24 <= 0.377079 and H3 <= 1.883052
    assert abs(b["3x3_n1_to_8_Jge0"]["S24_exact_schur"]["c_min"]) < 1e-12
    assert abs(b["4x4_n1_to_8_Jge0"]["S24_exact_schur"]["c_max"] - 0.3770788480303119) < 1e-9
    assert abs(b["4x4_n1_to_8_Jge0"]["H3_exact_schur"]["c_max"] - 1.8830521355054086) < 1e-9
    assert pc["spot_checks_4x4"]["S24_minus_0p1"]["pass"] is False
    assert pc["spot_checks_4x4"]["S24_plus_1p0"]["pass"] is False
    assert pc["spot_checks_4x4"]["S24_plus_0p01"]["pass"] is True

    bc = pc["bridgeC_polynomial_verification"]
    assert bc["bridgeC_c_lt_0_closure_verified_under_exact_polys"] is True
    assert bc["corrected_n3_to_8_J2nm4_null_locked_count"] == 6
    assert bc["eval_z0p37"][0]["R22_rel_diff"] < 1e-50
    assert bc["eval_z0p37"][1]["R22_rel_diff"] > 0.5  # n=4 R22 Bridge C discrepancy
    assert bc["eval_z0p37"][2]["R22_rel_diff"] > 50.0  # n=5 R22 Bridge C discrepancy
    assert bc["eval_z0p37"][2]["R23_rel_diff"] > 0.3  # n=5 R23 Bridge C discrepancy

    tc = pc["three_cluster_vs_cascades"]
    assert abs(tc["s01_1_s23_1_s45_1"]["re"] - 1.0) < 1e-12
    assert tc["s01_1_s23_1_s45_1"]["im_err"] < 1e-45
    assert tc["s01_1_s23_1_s45_5"]["im_err"] < 1e-45
    assert pc["heterotic_6pt_n3_check"]["n3_R22_z0p5_zero_err"] < 1e-50


def test_prong2_cauchy_n40_and_scorecard() -> None:
    p2 = _load_json("prong2_highlevel_results.json")
    p2a = p2["part_2a_highlevel_cauchy"]
    assert p2a["n_max_cauchy"] == 36

    for regime in ("FullDegen_AllowN1", "SpinCap_NoN1"):
        for nex in (2, 3, 4, 5):
            r = p2a["runs"][f"{regime}__nex{nex}"]
            assert r["overdetermination_ratio"] > 1.7
            assert len(r["dp_pairs"]) == (nex * (nex + 1)) // 2
            for fam, fs in r["families"].items():
                assert fs["dual_orthogonality_err"] < 1e-12, f"{regime}__nex{nex} {fam} orth={fs['dual_orthogonality_err']}"

    assert p2a["runs"]["FullDegen_AllowN1__nex5"]["families"]["VS_minus_EH"]["in_max_rel"] < 2e-5
    assert p2a["runs"]["SpinCap_NoN1__nex5"]["families"]["VS_minus_EH"]["exact_dual_Linf_LB"] > 0.70

    # Nested monotonicity L2 <= L3 <= L4 <= L5 across all 5 families
    for key in ("nested_fixed_basis_SpinCap_NoN1_nex5", "nested_fixed_basis_FullDegen_AllowN1_nex5"):
        nst = p2a[key]
        for fam in p2a["families"]:
            vals = [nst[f"L{k}"]["families"][fam]["l2_resid_norm"] for k in (2, 3, 4, 5)]
            assert all(vals[i] <= vals[i + 1] + 1e-12 for i in range(3)), f"{key} {fam} not monotone: {vals}"

    for fam, diff in p2a["fd_stability_SpinCap_nex4_1e6_vs_5e7"]["dual_LB_rel_diff"].items():
        assert diff < 0.01, f"FD instability on {fam}: {diff}"

    p2b = p2["part_2b_n16_coupled_3x3_4x4"]
    dec = p2b["per_level_interior_decay"]
    assert dec[-1]["n"] == 16
    assert dec[-1]["3x3_min_lmin_rel_G11"] > 0.05
    for row in dec:
        if "3x3_J2nm4_null_err" in row and row["3x3_J2nm4_null_err"] is not None:
            assert row["3x3_J2nm4_null_err"] < 1e-90

    b16 = p2b["bounds_n1_to_16"]["4x4n45_3x3n16_Jge0"]
    assert abs(b16["S24_schur"]["c_max"] - 0.3770788480303119) < 1e-9
    assert abs(b16["H3_schur"]["c_max"] - 1.8830521355054086) < 1e-9
    assert b16["S24_clarabel"][2:] == ["Solved", "Solved"]

    p2c = p2["part_2c_n40_helicity_scan"]
    assert p2c["n_max"] == 40
    assert abs(p2c["prongB2_n40_full"]["heterotic_massive_single_minus_gS24_max_abs_cg"] - 3.2578284316612165) < 1e-10
    assert abs(p2c["heterotic_gS24_per_n_1_to_40"][3]["het_level_max_abs_cg"] - 3.2578284316612165) < 1e-10
    bos_n40 = p2c["prongB2_n40_full"]["coupled_2x2_models_audit"]["Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65"]
    assert bos_n40["pass_full_2x2_psd"] is True
    assert bos_n40["worst_2x2_block"]["n"] == 31
    assert abs(bos_n40["min_2x2_det_rel"] - 0.2793176972281448) < 1e-10

    sc = p2["unified_6gate_scorecard"]
    assert sc["any_nonstring_passes_all_6"] is False
    assert sc["nonstring_survivors_all_6_gates"] == []
    assert sc["explicit_6gate_completions"] == ["Pure_EH", "TypeII_VS", "Heterotic_KLT"]
    assert len(sc["unconstructed_positive_slices"]) == 2


def test_lean4_theorems_offline_clean() -> None:
    lean_file = os.path.join(_THIS_DIR, "wall1_wave9_6pt_highlevel_theorems.lean")
    with open(lean_file, "r") as f:
        txt = f.read()
    import re
    txt_nocomments = re.sub(r"/-.*?-/", "", txt, flags=re.DOTALL)
    txt_nocomments = "\n".join(ln.split("--")[0] for ln in txt_nocomments.splitlines())
    assert "sorry" not in txt_nocomments
    assert "import Mathlib" not in txt_nocomments
    env = dict(os.environ, ELAN_OFFLINE="1")
    proc = subprocess.run([_LEAN_BIN, lean_file], capture_output=True, text=True, env=env, timeout=60)
    assert proc.returncode == 0, f"Lean failed: {proc.stderr}\n{proc.stdout}"
    assert proc.stdout.strip() == "" and proc.stderr.strip() == "", f"Lean warnings/output: {proc.stdout} {proc.stderr}"


def test_figures_arial_only_and_parity_and_hygiene() -> None:
    stems = [
        "fig1_wave9_6pt_channel_bounds_and_double_soft",
        "fig2_wave9_highlevel_cauchy_and_n40_asymptotics",
        "fig3_wave9_unified_6gate_scorecard",
    ]
    for st in stems:
        for ext in ("pdf", "png", "svg"):
            p_repo = os.path.join(_THIS_DIR, "figures", f"{st}.{ext}")
            p_scr = os.path.join(_SCRATCH_DIR, "figures", f"{st}.{ext}")
            assert os.path.exists(p_repo) and os.path.getsize(p_repo) > 1000
            assert os.path.exists(p_scr)
            with open(p_repo, "rb") as fr, open(p_scr, "rb") as fs:
                h_r = hashlib.sha256(fr.read()).hexdigest()
                h_s = hashlib.sha256(fs.read()).hexdigest()
                assert h_r == h_s, f"Figure parity mismatch for {st}.{ext}"
        p_pdf = os.path.join(_THIS_DIR, "figures", f"{st}.pdf")
        out = subprocess.check_output([_PDFFONTS_BIN, p_pdf], text=True)
        font_lines = [ln for ln in out.splitlines()[2:] if ln.strip()]
        assert len(font_lines) >= 1
        for fl in font_lines:
            assert "Arial" in fl, f"Non-Arial font in {st}.pdf: {fl}"

    # Mirror & hygiene checks on all text/JSON deliverables
    for fname in ("prong1_6pt_results.json", "prong2_highlevel_results.json", "wall1_wave9_6pt_highlevel_theorems.lean", "report.md", "decisions.tsv"):
        p_r = os.path.join(_THIS_DIR, fname)
        p_s = os.path.join(_SCRATCH_DIR, fname)
        assert os.path.exists(p_r) and os.path.exists(p_s), f"Missing {fname} in repo or scratch"
        with open(p_r, "rb") as fr, open(p_s, "rb") as fs:
            h_r = hashlib.sha256(fr.read()).hexdigest()
            h_s = hashlib.sha256(fs.read()).hexdigest()
            assert h_r == h_s, f"Parity mismatch for {fname}"

    # Verify zero banned 3-letter token across repo and scratch deliverables
    for root in (_THIS_DIR, _SCRATCH_DIR):
        for dirpath, _, filenames in os.walk(root):
            for fn in filenames:
                if fn.endswith((".py", ".json", ".lean", ".md", ".tsv", ".svg")):
                    fp = os.path.join(dirpath, fn)
                    with open(fp, "r", errors="ignore") as fh:
                        content = fh.read().lower()
                    assert _BANNED_TOK not in content, f"Banned token found in {fp}"

    # Ensure report.md uses repo-relative links (no file:// or ephemeral worktrees)
    with open(os.path.join(_THIS_DIR, "report.md"), "r") as f:
        rep = f.read()
    assert "file://" not in rep and "worktrees/" not in rep
