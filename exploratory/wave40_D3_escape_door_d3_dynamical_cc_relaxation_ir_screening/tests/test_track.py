"""Integration, physics, verification, and hygiene test suite for Wave 40 Track W40-D3.

Does NOT modify the frozen Task-0 gate tests (test_gate.py / conftest.py).
Verifies live JSON results, independent zero-local-import cross-check, Pure-Init
Lean 4.36.0 certificate + live mutations, Arial-only 300-dpi figures, strict
RFC-8259 JSON compliance, zero banned acronyms, zero home-path leaks, and
quarantine non-ancestor exit codes.
"""

from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

from common import ARTIFACTS_DIR, REPO_ROOT, RESULTS_DIR, TRACK_DIR
import verdict

BANNED_TOKEN = "o" + "r" + "x"
HOME_LEAK_RE = re.compile(
    ("/" + "Us" + "ers/") + "|" + ("/" + "ho" + "me/") + "|" + ("C:\\\\" + "Us" + "ers\\\\")
)


def _load_strict_json(path: Path) -> dict:
    def _reject_const(val: str) -> None:
        raise ValueError(f"Non-RFC-8259 JSON constant {val!r} in {path}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def test_all_json_outputs_exist_and_strict_rfc8259() -> None:
    expected = (
        "p1_results.json",
        "p2_results.json",
        "p3_results.json",
        "crosscheck_independent.json",
        "lean_verification.json",
        "figure_audit.json",
        "final_verdict.json",
    )
    for fname in expected:
        data = _load_strict_json(RESULTS_DIR / fname)
        assert isinstance(data, dict)
        assert (ARTIFACTS_DIR / "results" / fname).read_bytes() == (RESULTS_DIR / fname).read_bytes()


def test_pillar1_ir_screening_and_nbreak_obstructions() -> None:
    p1 = _load_strict_json(RESULTS_DIR / "p1_results.json")
    assert p1["p1_ir_screening_and_nbreak_verified"] is True
    assert 109.8 <= p1["flrw_entropy_growth"]["flrw_horizon_entropy_growth_dex"] <= 109.9

    for row in p1["epoch_screening_table"]:
        assert row["dex_TW16_past_N_break"] > 7.0
        assert row["log10_TW96_drho_frac_at_N_break"] < -16.0

    br = p1["branchina_2609_29979_audit"]
    assert br["v3_withdrawn_by_authors"] is True
    assert br["hypothetical_BBN_Delta_Neff"] > 1.0
    assert br["violates_BBN_and_late_w_even_if_unwithdrawn"] is True

    ff = p1["fab_four_2603_23263_audit"]
    assert ff["indiscriminate_matter_radiation_screening_admitted"] is True
    assert ff["derivative_couplings_V1_V2_V4_obstructed_by_GW170817"] is True


def test_pillar2_membrane_sol_and_bounce_obstructions() -> None:
    p2 = _load_strict_json(RESULTS_DIR / "p2_results.json")
    assert p2["p2_membrane_sol_and_bounce_verified"] is True

    kw = p2["kaloper_westphal_audit"]
    assert kw["no_stall_T_RH_BBN_deficit_dex"] < -9.0
    assert kw["log10_S_bounce_EW"] > 67.0
    assert kw["any_tension_clears_all_three_local_bounds"] is False

    sol = p2["sol_2105_08617_audit"]
    assert sol["T_RH_below_T_QCD"] is True
    assert sol["T_RH_below_T_EW"] is True
    assert sol["T_RH_max_MeV"] < 25.0
    assert sol["log10_dphi_EW_over_MP"] > 54.0
    assert sol["dex_N_eq_past_N_break_at_f_eq_MP"] > 50.0

    gkr = p2["bounce_relaxation_audit"]["gkr_1902_06793"]
    assert gkr["stage2_strict_B10_max_GeV"] < 400.0
    assert gkr["stage2_relaxed_B11_max_TeV"] < 400.0
    assert gkr["stage2_relaxed_rho_shortfall_vs_MP4_dex"] < -50.0


def test_pillar3_causal_timing_ppn_and_wave25_floor() -> None:
    p3 = _load_strict_json(RESULTS_DIR / "p3_results.json")
    assert p3["p3_causal_timing_weinberg_ppn_verified"] is True
    assert p3["p4_wave25_link1_floor_verified"] is True

    ew = p3["causal_timeline"]["EWSB_159p5GeV"]
    qcd = p3["causal_timeline"]["QCD_155MeV"]
    assert 54.6 <= ew["dex_above_rhoLambda"] <= 54.7
    assert 43.75 <= qcd["dex_above_rhoLambda"] <= 43.85
    assert ew["log10_ell_H_over_ell_Lambda"] < -28.0
    assert qcd["log10_ell_H_over_ell_Lambda"] < -22.0

    ff = p3["fifth_force_ppn_exclusion_plane"]
    assert ff["grid_joint_survivor_points"] == 0
    assert ff["cassini_beta_max_massless"] < 0.0035
    assert ff["lee_2020_dex_above_H0"] > 30.0
    assert ff["chameleon_1208_4612_dex_below_horizon"] < -3.6

    w25 = p3["wave25_link1_floor"]
    assert w25["all_5_sha256_matched"] is True
    assert w25["all_3_schemes_strict_hierarchy"] is True
    assert w25["wave25_link1_floor_verified"] is True


def test_pillar4_independent_crosscheck_and_pure_init_lean() -> None:
    xc = _load_strict_json(RESULTS_DIR / "crosscheck_independent.json")
    assert xc["all_passed"] is True
    assert xc["ast_audit"]["ast_zero_local_imports"] is True
    assert xc["checks_passed"] == xc["checks_total"] >= 20
    assert xc["max_rel_err"] < 1e-12

    ln = _load_strict_json(RESULTS_DIR / "lean_verification.json")
    assert ln["all_passed"] is True
    assert ln["pure_init_only"] is True
    assert ln["external_imports"] == []
    assert ln["forbidden_tokens_found"] == []
    assert ln["forbidden_axioms_used"] == []
    assert ln["classical_choice_used"] is False
    assert ln["theorem_count"] >= 14
    assert ln["mutations_rejected"] == ln["mutations_total"] >= 10
    assert ln["primary_lake_build_exit_code"] == 0


def test_figures_arial_only_and_final_verdict() -> None:
    fa = _load_strict_json(RESULTS_DIR / "figure_audit.json")
    assert fa["dpi"] == 300
    assert fa["font_family"] == "Arial"
    assert fa["palette"] == "Okabe-Ito"
    assert fa["all_pdfs_arial_only_embedded"] is True
    assert len(fa["figures"]) >= 2
    for fig in fa["figures"]:
        assert (ARTIFACTS_DIR / "figures" / fig["png"]).is_file()
        assert (ARTIFACTS_DIR / "figures" / fig["pdf"]).is_file()

    fv = _load_strict_json(RESULTS_DIR / "final_verdict.json")
    assert fv["verdict"] == "SCOPED_OBSTRUCTION_DOOR_D3_CLOSED"
    assert fv["breach_count"] == 0
    assert fv["open_gap_count"] == 0
    assert fv["closed_count"] == 8
    assert fv["governance"]["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert fv["governance"]["gate5_credit"] == "OPEN"
    assert fv["governance"]["fabricated_proxy_spectrum_used"] is False


def test_quarantine_non_ancestors_and_hygiene_clean() -> None:
    for sha in verdict.QUARANTINED_COMMITS:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 1, f"Quarantined commit {sha} became ancestor of HEAD!"

    # Zero banned 3-letter acronym and zero home-path leaks across all text files in track & artifacts
    text_exts = {".py", ".json", ".md", ".lean", ".toml", ".txt", ""}
    for root in (TRACK_DIR, ARTIFACTS_DIR):
        for p in root.rglob("*"):
            if not p.is_file():
                continue
            if ".lake" in p.parts or "__pycache__" in p.parts:
                continue
            if p.suffix.lower() not in text_exts and p.name != "SHA256SUMS":
                continue
            txt = p.read_text(encoding="utf-8", errors="strict")
            # Ignore intentional dynamic construction ("o" + "r" + "x") in this test file only
            assert BANNED_TOKEN not in txt.lower(), f"Banned acronym leaked in {p}"
            assert not HOME_LEAK_RE.search(txt), f"Home path leaked in {p}"
