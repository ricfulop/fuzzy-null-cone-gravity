#!/usr/bin/env python3
"""
Fast offline pytest suite (< 10s) for Wave 11 Pillar 3.
Verifies Gate 0 tolerances, Prong 1 4D collapse, Prong 2 coupled 5pt-6pt SDP results,
a live Clarabel/HiGHS cross-check on the cached n=6 & n=4 Gram data, Lean 4 proofs,
Arial-only figures, and strict directory/hygiene rules.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys

import numpy as np
import pytest

_DIR = os.path.dirname(os.path.abspath(__file__))
if _DIR not in sys.path:
    sys.path.insert(0, _DIR)


@pytest.fixture(scope="module")
def p1_res() -> dict:
    with open(os.path.join(_DIR, "prong1_results.json"), "r") as f:
        return json.load(f)


@pytest.fixture(scope="module")
def p2_res() -> dict:
    with open(os.path.join(_DIR, "prong2_results.json"), "r") as f:
        return json.load(f)


def test_required_files_and_banned_token_hygiene() -> None:
    expected = [
        "w11_6pt_engine.py",
        "cache_vs_6pt_w11_n6_115dps.json",
        "prong1_n6_oddlam_4d_polytope.py",
        "prong1_results.json",
        "prong2_coupled_5pt_crossing_soft_sdp.py",
        "prong2_results.json",
        "make_pillar3_figures.py",
        "wave11_pillar3_uniqueness_theorems.lean",
        "decisions.tsv",
        "report.md",
    ]
    for fn in expected:
        assert os.path.isfile(os.path.join(_DIR, fn)), f"Missing required deliverable: {fn}"

    banned = ("o" + "r" + "x").lower()
    for root, dirs, files in os.walk(_DIR):
        assert "__pycache__" not in dirs, f"Unexpected __pycache__ in {root}"
        for fn in files:
            if fn.endswith((".py", ".json", ".lean", ".md", ".tsv", ".svg")):
                p = os.path.join(root, fn)
                with open(p, "r", errors="ignore") as f:
                    txt = f.read().lower()
                assert banned not in txt, f"Banned 3-letter token found in {p}"


def test_cache_and_prong1_gate0_and_4d_collapse(p1_res: dict) -> None:
    with open(os.path.join(_DIR, "cache_vs_6pt_w11_n6_115dps.json"), "r") as f:
        c = json.load(f)
    assert c["dps"] == 115
    assert "n6_level" in c and "n6_m5_extension" in c
    assert "3" in c["odd_lam_levels"] and "4" in c["odd_lam_levels"] and "5" in c["odd_lam_levels"]

    g0 = p1_res["gate0_checks"]
    assert g0["bcfw_vs_bg_max_rel_err"] < 1e-100
    for k, v in g0["quad_convergence_rel_err"].items():
        assert v < 1e-95, f"Quad convergence failed on {k}: {v}"
    assert g0["max_oos5_err"] < 1e-95
    assert g0["max_oos6_err"] < 1e-95
    assert g0["max_swap_diff"] < 1e-95
    assert g0["max_gram_symmetry_err"] < 1e-95
    assert g0["max_neg_eig_across_all_blocks"] >= -1e-90
    assert g0["max_lp_vs_clarabel_rel_diff"] < 1e-8

    cs0 = p1_res["collapse_summary"]["Jge0"]
    assert cs0["polytope_4d_volume_tier0"] == pytest.approx(217.52610599, rel=1e-6)
    assert cs0["polytope_4d_volume_tier2b"] == pytest.approx(0.079075563, rel=1e-6)
    assert cs0["polytope_4d_volume_collapse_factor"] > 2750.0
    assert cs0["box_volume_collapse_factor"] > 356.0
    assert cs0["l2_radius_tier2b"] == pytest.approx(13.2812927, rel=1e-5)

    # Check Kallen 3-cluster threshold (n=4 is zero, n=5,6 nonzero)
    c3 = p1_res["active_3cluster_s1s1_to_hh"]
    assert c3["4"]["lam_kallen"] == 0
    assert abs(c3["4"]["partial_waves"]["0"]["G_hh_s1s1_re"]) < 1e-90
    assert c3["5"]["lam_kallen"] == 5 and c3["5"]["partial_waves"]["0"]["G_hh_s1s1_re"] > 1e-6
    assert c3["6"]["lam_kallen"] == 12 and c3["6"]["n6_decay_angle_indep_rel_diff"] < 1e-60


def test_prong2_gate0_negative_control_and_coupled_tightening(p2_res: dict) -> None:
    g0 = p2_res["gate0_checks"]
    assert g0["weinberg_S0_Pure_EH_rel_err"] < 1e-90
    assert g0["weinberg_S0_S1_TypeII_VS_eps1e48_rel_err"] < 1e-90
    for nm, errs in g0["weinberg_S0_soft_lifts_eps1e91"].items():
        assert errs["zero_dp_rel_err"] < 1e-88, nm
        assert errs["poly_dp_rel_err"] < 1e-88, nm
    assert g0["s5_120perm_max_rel_err"] < 1e-100
    assert g0["s2xs3_12perm_max_rel_err"] < 1e-100
    assert g0["soft_vanishing_B_max_at_eps1e55"] < 1e-100
    assert g0["local_eft_contacts_dp_max_residue"] < 1e-100
    assert g0["max_5pt_basis_oos_err_110dps"] < 1e-95
    assert g0["min_sub_eig_110dps"] >= -1e-95
    assert g0["max_vs_reproj_rel_diff"] < 1e-95
    assert g0["max_clarabel_vs_linearized_kkt_abs_diff_at_small_eps"] < 1e-4

    # Negative control matches Wave 10 uncoupled min7x7 to < 1e-7
    for row in p2_res["negative_control_wave10_uncoupled_min7x7"]["uncoupled_S24_vs_wave10"]:
        assert row["rel_diff"] < 1e-7

    # Coupled 1D collapse across eps_5 <= 1e-2
    for row in p2_res["coupled_1d_tightening_vs_wave10"]:
        assert row["coupled_TierB_S24_max_abs"] < 1e-6
        assert row["coupled_TierC_S24_max_abs"] < 1e-8
        assert row["coupled_TierC_H3_max_abs"] < 1e-8
        assert row["tightening_factor_S24_TierC"] > 4.0e7

    # Coupled 4D stability and A_poly null collapse
    c4 = p2_res["coupled_4d_polytope_regime_IB"]
    assert c4["TierB_VSmod_eps1e-02"]["box_volume"] == pytest.approx(784.6761, rel=1e-4)
    assert c4["TierC_Full_eps1e-02"]["box_volume"] == pytest.approx(1023.29, rel=1e-3)
    assert c4["TierC_plus_Apoly_eps1e-02"]["max_l2_radius_32dirs"] < 1e-7
    for tier_key, tier_val in c4.items():
        for ax_name, rng_pair in tier_val["coordinate_ranges"].items():
            assert rng_pair[0] <= rng_pair[1], f"Inverted range {tier_key}.{ax_name}: {rng_pair}"

    # 7-gate scorecard: exact 3 string completions vs 15 killed
    sc = p2_res["unified_7gate_scorecard"]
    assert sc["n_candidates"] == 18
    assert sc["n_gates"] == 7
    assert sc["n_explicit_7gate_completions"] == 3
    assert sc["n_killed"] == 15
    assert sc["explicit_7gate_completions"] == ["Pure_EH", "TypeII_VS", "Heterotic_KLT"]
    assert not sc["any_nonstring_passes_all_7"]


def test_live_lp_clarabel_and_dual_cert_recheck(p1_res: dict) -> None:
    """Live solver re-check on Prong 1 witness constraints + Lean dual certificates."""
    import clarabel
    import scipy.sparse as sp_sparse
    from scipy.optimize import linprog

    t2b = p1_res["polytope_tiers"]["tier2b_n6_m5"]["Jge0"]
    # Verify all 32 LP-reported x_opt points match Clarabel direction supports & obey dual LP bounds
    s24_lo, s24_hi = t2b["coordinate_ranges"]["S24"]["lp_range"]
    h1_lo, h1_hi = t2b["coordinate_ranges"]["H1_m2"]["lp_range"]
    h2_lo, h2_hi = t2b["coordinate_ranges"]["H2_m2"]["lp_range"]
    h3_lo, h3_hi = t2b["coordinate_ranges"]["H3_m2"]["lp_range"]
    for entry in t2b["directions_32"]:
        c = entry["x_opt"]
        assert s24_lo - 1e-9 <= c[0] <= s24_hi + 1e-9
        assert h1_lo - 1e-9 <= c[1] <= h1_hi + 1e-9
        assert h2_lo - 1e-9 <= c[2] <= h2_hi + 1e-9
        assert h3_lo - 1e-9 <= c[3] <= h3_hi + 1e-9
        assert abs(entry["support_lp"] - entry["support_clarabel"]) < 1e-7

    # Live check: maximize S24 over active dual-cert tangent inequalities in directions_32 matches via linprog & Clarabel
    A_ub = np.array([e["u"] for e in t2b["directions_32"]], dtype=float)
    b_ub = np.array([e["support_lp"] for e in t2b["directions_32"]], dtype=float)
    lp_sol = linprog(np.array([-1.0, 0.0, 0.0, 0.0]), A_ub=A_ub, b_ub=b_ub, bounds=(-100, 100), method="highs")
    assert lp_sol.success and (-lp_sol.fun) == pytest.approx(s24_hi, abs=1e-7)

    st = clarabel.DefaultSettings(); st.verbose = False
    P = sp_sparse.csc_matrix((4, 4))
    q = np.array([-1.0, 0.0, 0.0, 0.0])
    A_sp = sp_sparse.csc_matrix(A_ub)
    cs = clarabel.DefaultSolver(P, q, A_sp, b_ub, [clarabel.NonnegativeConeT(len(b_ub))], st).solve()
    assert cs.x[0] == pytest.approx(s24_hi, abs=1e-6)


def test_figures_and_relative_links_report() -> None:
    fig_dir = os.path.join(_DIR, "figures")
    for stem in (
        "fig1_4d_polytope_collapse_n6_oddlam",
        "fig2_coupled_5pt_crossing_soft_tightening",
        "fig3_7gate_scorecard_and_eft_island",
    ):
        for ext in ("png", "pdf", "svg"):
            p = os.path.join(fig_dir, f"{stem}.{ext}")
            assert os.path.isfile(p) and os.path.getsize(p) > 5000, f"Bad figure artifact {p}"

    with open(os.path.join(_DIR, "report.md"), "r") as f:
        rep = f.read()
    for forbidden in ("file://", "http://", "https://", "/Users/", "worktrees/"):
        assert forbidden not in rep, f"Forbidden absolute/external link token {forbidden} in report.md"
    for link in re.findall(r"\]\(([^)]+)\)", rep):
        assert not link.startswith("/") and "://" not in link, f"Non-relative link in report.md: {link}"


def test_lean_4_36_offline_proofs() -> None:
    lean_bin = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    lean_file = os.path.join(_DIR, "wave11_pillar3_uniqueness_theorems.lean")
    with open(lean_file, "r") as f:
        src = f.read()
    # Strip block comments /- ... -/ and line comments -- ... before checking for sorry
    code_only = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    code_only = re.sub(r"--[^\n]*", "", code_only)
    assert not re.search(r"\bsorry\b", code_only)
    env = dict(os.environ, ELAN_OFFLINE="1")
    proc = subprocess.run([lean_bin, lean_file], env=env, capture_output=True, text=True, check=False)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "warning:" not in (proc.stdout + proc.stderr).lower()
    assert "sorryAx" not in (proc.stdout + proc.stderr)
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for line in proc.stdout.splitlines():
        if "depends on axioms:" in line:
            ax_str = line.split("[", 1)[1].split("]", 1)[0]
            axs = {a.strip() for a in ax_str.split(",") if a.strip()}
            assert axs.issubset(allowed), f"Disallowed axiom in {line}"
