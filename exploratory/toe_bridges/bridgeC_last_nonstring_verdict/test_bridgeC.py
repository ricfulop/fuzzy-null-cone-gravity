#!/usr/bin/env python3
"""Verification test suite for Bridge C: Definitive Verdict on Last Non-String 4D Graviton Frontier.

Runs without cvxpy/highspy runtime dependencies by verifying live Moonshot 2 / 5-pt
controls plus structural, mathematical, zero-NaN, and font/token audits over all
Bridge C JSON artifacts and source files.
"""

from __future__ import annotations

import json
import re
from typing import Any, Dict

import common_bridgeC as cb


REQUIRED_JSONS = (
    "prong1a_multilevel_cauchy_results.json",
    "prong1b_3x3_gram_6pt_results.json",
    "prong2a_cemz_shockwave_results.json",
    "prong2b_bh_greyzone_compat_results.json",
    "prong2c_5pt_antiholo_crossing_results.json",
)


def _load(name: str) -> Dict[str, Any]:
    path = cb.OUT_DIR / name
    assert path.exists(), f"Missing output artifact: {path}"
    data = json.loads(path.read_text(encoding="utf-8"))
    cb.assert_no_nan(data, name)
    return data


def test_moonshot2_baseline_controls() -> None:
    """Replicate Moonshot 2 controls: VS_typeII, VS_heterotic, Bosonic Rank-1 (2.32e-80), EH W*tr5."""
    ctrl = cb.verify_moonshot2_baseline_controls(dps=80)
    assert ctrl["Bosonic_n1_J4_Rank1"]["ratio_err_from_exact_factor"] < 1e-75
    assert abs(ctrl["VS_typeII_g0"] - 2.4041138063191885) < 1e-12
    assert abs(ctrl["VS_heterotic_g0"] - 3.4041138063191885) < 1e-12
    assert ctrl["VS_2x2_max_leading_Regge_det_rel"] < 1e-95
    assert ctrl["VS_2x2_min_subleading_lmin_rel"] > 0.85
    assert ctrl["Heterotic_n1_to_6_min_pw"] >= -1e-14
    assert ctrl["W12_345_EH_identity_rel_err"] < 1e-35


def test_zero_nans_and_clean_tokens_everywhere() -> None:
    """Verify zero NaNs/Infs across all JSONs and zero occurrences of the banned 3-letter token."""
    pat = re.compile(r"\b" + "".join(("o", "r", "x")) + r"\b", re.IGNORECASE)
    for fn in REQUIRED_JSONS:
        _load(fn)
    assert cb.DECISIONS_TSV.exists()
    tsv_text = cb.DECISIONS_TSV.read_text(encoding="utf-8")
    assert not pat.search(tsv_text), "Banned token found in decisions.tsv"
    for p in cb.CODE_DIR.rglob("*"):
        if p.is_file() and p.suffix in (".py", ".md", ".tsv", ".json"):
            assert not pat.search(p.read_text(encoding="utf-8")), f"Banned token in {p}"


def test_prong1a_positive_control_spincap_and_regime2_survival() -> None:
    """Prong 1A passes VS-EH < 1e-3 on n=4,5 FullDegen_AllowN1, rejects SpinCap & negative controls, and proves SpinCap_NoN1 survival of S_{2,4}, H_1..H_3."""
    d1a = _load("prong1a_multilevel_cauchy_results.json")

    for lvl_key in ("n_exact=4", "n_exact=5"):
        assert lvl_key in d1a["levels"], f"Missing {lvl_key}"
        regs = d1a["levels"][lvl_key]["regimes"]

        fd_vs = regs["FullDegen_AllowN1"]["families"]["VS_minus_EH"]
        rc12 = fd_vs["by_rcond"]["rc_1e-12"]
        rc10 = fd_vs["by_rcond"]["rc_1e-10"]
        assert rc12["overall_max_rel"] < 1e-3
        assert rc12["ho_bnd_rel"] < 1e-3
        assert rc12["ho_res_rel"]["4"] < 1e-3
        assert rc10["ho_res_rel"]["4"] < 1e-3
        if lvl_key == "n_exact=5":
            assert rc12["ho_res_rel"]["5"] < 1e-3
            assert rc10["ho_res_rel"]["5"] < 1e-3

        # SpinCap J <= 2n-4 and NoN1 MUST reject VS - EH decisively
        sc_vs = regs["SpinCap_AllowN1"]["families"]["VS_minus_EH"]
        assert sc_vs["by_rcond"]["rc_1e-10"]["overall_max_rel"] > 2e-2
        assert sc_vs["dual_Linf_LB_w"] > 1e-3
        non1_vs = regs["FullDegen_NoN1"]["families"]["VS_minus_EH"]
        assert non1_vs["dual_Linf_LB_w"] > 0.2

        # Hardened negative controls MUST be decisively rejected
        for neg_f in ("NEG_DoublePole_n2", "NEG_DoublePole_n4"):
            neg_ent = regs["FullDegen_AllowN1"]["families"][neg_f]
            assert neg_ent["dual_Linf_LB_w"] > 1e-4
        assert regs["SpinCap_NoN1"]["families"]["NEG_Spin2_n2_viol"]["dual_Linf_LB_w"] > 1e-4

        # S_{2,4}, H_1, H_2, H_3, Combo_Opt genuinely survive SpinCap_NoN1 on held-out n=4, 5 at n_exact=5
        if lvl_key == "n_exact=5":
            sc_no1 = regs["SpinCap_NoN1"]
            for fam in ("S_2_4", "H_1_m2", "H_2_m2", "H_3_m2"):
                ent = sc_no1["families"][fam]
                assert ent["dual_Linf_LB_w"] < 1e-7
                assert ent["by_rcond"]["rc_1e-12"]["overall_max_rel"] < 1e-3
            assert sc_no1["combos"]["Combo_Opt_S24_H123"]["by_rcond"]["rc_1e-12"]["overall_max_rel"] < 1e-3


def test_prong1b_3x3_gram_6pt_invariants() -> None:
    """Prong 1B: 110-digit leading Rank-1, next-to-leading Rank-2, Regime I-A c<0 closure."""
    d1b = _load("prong1b_3x3_gram_6pt_results.json")
    c2 = d1b["ctrl_2x2_n2_to_10"]
    assert c2["max_leading_det_rel"] < 1e-100
    assert c2["min_subleading_lmin_rel"] > 0.85

    c3 = d1b["ctrl_3x3_n2_to_5_110digit"]
    assert c3["max_leading_regge_det_rel"] < 1e-100
    assert c3["max_next_regge_det_rel"] < 1e-100
    assert c3["min_rank3_subleading_eig"] > 1.2

    for fam in ("S_2_4", "H_1_m2", "H_2_m2", "H_3_m2"):
        ia = d1b["sdp_closure_by_family"][fam]["Regime_I_A_frozen_all"]
        assert ia["c_min"] >= -1e-7, f"Regime I-A failed to close c<0 for {fam}: {ia['c_min']}"
        assert ia["c_max"] > 2.5


def test_prong2a_cemz_shockwave_invariants() -> None:
    """Prong 2A: 192 vs 256 Hankel check, string controls pass, GR+R3 & Bosonic Win3 & literals fail."""
    d2a = _load("prong2a_cemz_shockwave_results.json")
    assert d2a["hankel_192_vs_256_aliasing_rel_err"] < 1e-10

    eps1 = d2a["models_eps1p0"]
    assert eps1["Ctrl_VS_typeII"]["pass_cemz_phase_causality"] is True
    assert eps1["Ctrl_VS_heterotic"]["pass_cemz_phase_causality"] is True
    assert eps1["NegCtrl_Pure_GR_plus_R3_a3_0.65"]["pass_cemz_phase_causality"] is False
    assert eps1["NegCtrl_Pure_GR_plus_R3_a3_0.65"]["min_lmin_4x4_re_over_s"] < -10.0

    assert eps1["Win3_Bosonic_ReggeSafe_a3_0.65"]["pass_cemz_phase_causality"] is False
    assert eps1["Win3_Bosonic_ReggeSafe_a3_0.65"]["min_lmin_4x4_re_over_s"] < -1e-2

    for lk in ("Win1_Literal_VS_5H3_0.6_4H3", "Win2_Het_Literal_0.2gS24_h0.5", "Win3_Bosonic_Literal_a3_0.65"):
        assert eps1[lk]["pass_cemz_phase_causality"] is False

    fwb = d2a["fw_b_cGamma_0p15_suite"]
    assert fwb["Ctrl_VS_typeII"]["pass_fwb_all_b"] is True
    assert fwb["Ctrl_VS_heterotic"]["pass_fwb_all_b"] is True
    assert fwb["Win1_ReggeSafe_10H3"]["pass_fwb_all_b"] is True
    assert fwb["Win1_ReggeSafe_20H3"]["pass_fwb_all_b"] is False
    assert fwb["Win2_Het_0.5gS24_h0"]["pass_fwb_all_b"] is True
    assert fwb["Win3_Bosonic_ReggeSafe_a3_0.65"]["pass_fwb_all_b"] is False


def test_prong2b_bh_greyzone_compat_invariants() -> None:
    """Prong 2B: Attack 1 corners exclude Win3 Bosonic; Moonshot 1 rho_max=1.0 caps at 0.352 M_Pl."""
    d2b = _load("prong2b_bh_greyzone_compat_results.json")
    audit = d2b["attack1_model_audit"]

    for ok_key in ("Ctrl_VS_typeII", "Ctrl_VS_heterotic", "Win1_PureAllPlus_VS_10H3", "Win1_ReggeSafe_VS_5H3_4H3", "Win2_Het_0.5gS24_h0"):
        assert all(audit[ok_key]["inside_island"].values()), f"{ok_key} fell outside Attack 1!"

    assert audit["NegCtrl_GR_R3_a3_0.65"]["inside_island"] == {"std": False, "pg_gap4": False, "no_j0": False}
    assert audit["Win3_Bosonic_ReggeSafe_a3_0.65"]["inside_island"]["pg_gap4"] is False
    assert audit["Win3_Bosonic_ReggeSafe_a3_0.65"]["inside_island"]["no_j0"] is False

    ceil = d2b["attack2_pinned_bh_ceilings"]
    for mk in ("Ctrl_VS_typeII", "Win1_VS_5H3", "Win2_Het_gS24", "Win3_Bosonic_a3_0.65"):
        assert 0.34 < ceil[mk]["rho_1.0"]["M_max_over_MPl_std"] < 0.36
    assert ceil["Win3_Bosonic_a3_0.65"]["rho_2.0"]["M_max_over_MPl_std"] < ceil["Ctrl_VS_typeII"]["rho_2.0"]["M_max_over_MPl_std"]


def test_prong2c_5pt_antiholo_crossing_invariants() -> None:
    """Prong 2C: EH & VS have no 1/[12] pole; ALL 3 non-10D windows force 1/[12] poles in 5-pt."""
    d2c = _load("prong2c_5pt_antiholo_crossing_results.json")
    assert abs(d2c["antiholo_12_controls"]["eh_10x_pole_ratio"] - 1.0) < 1e-4
    assert abs(d2c["antiholo_12_controls"]["vs_10x_pole_ratio"] - 1.0) < 1e-4
    assert abs(d2c["holo_34_controls"]["eh_10x_pole_ratio"] - 10.0) < 0.05
    assert abs(d2c["holo_34_controls"]["vs_10x_pole_ratio"] - 10.0) < 0.05
    assert d2c["holo_12_zero_check"]["eh_10x_pole_ratio"] < 2e-7
    assert d2c["holo_12_zero_check"]["vs_10x_pole_ratio"] < 2e-7

    fac = d2c["factorization_residue_at_12_eq_0"]
    for zero_k in ("Ctrl_Pure_EH", "Ctrl_VS_typeII", "Ctrl_VS_heterotic"):
        assert fac[zero_k]["forces_12_pole_in_mmppp"] is False
        assert fac[zero_k]["forces_12_pole_in_mpppp"] is False

    assert fac["Win1_ReggeSafe_VS_5H3_c4"]["forces_12_pole_in_mpppp"] is True
    assert fac["Win2_Het_0.5gS24_h0"]["forces_12_pole_in_mmppp"] is True
    assert fac["Win3_Bosonic_ReggeSafe_a3_0.65"]["forces_12_pole_in_mmppp"] is True
    assert fac["Win3_Bosonic_ReggeSafe_a3_0.65"]["forces_12_pole_in_mpppp"] is True

    spin_chk = d2c["massive_subpole_spin_check"]
    for n, nk in ((2, "n=2"), (3, "n=3"), (4, "n=4")):
        assert spin_chk[nk]["scalar_deg_z_S24_stu2"] == 2 * n
        assert spin_chk[nk]["scalar_deg_z_Het"] == 2 * n
        assert spin_chk[nk]["het_allowed_Jmax_0p"] == 2 * n
        assert spin_chk[nk]["scalar_deg_z_VS"] == 2 * n - 2
        assert spin_chk[nk]["vs_allowed_Jmax_0p"] == 2 * n - 2
        assert spin_chk[nk]["gs24_exceeds_vs_scalar_deg"] is True
        assert spin_chk[nk]["gs24_exceeds_het_scalar_deg"] is False
        assert spin_chk[nk]["scalar_deg_z_S24_stu2"] == spin_chk[nk]["vs_allowed_Jmax_0p"] + 2


def test_report_catch_c1_and_c2_scope_and_spin_cap() -> None:
    """Verify report.md applies Wave 7C Catch C1 (MHV/KLT vs non-MHV UV) and Catch C2 (Het deg_z=2n)."""
    rep_txt = (cb.CODE_DIR / "report.md").read_text(encoding="utf-8")
    assert "MHV/KLT" in rep_txt
    assert "unconditional 4D non-MHV UV no-go" in rep_txt
    assert "scalar_deg_z_Het = 2n" in rep_txt
    assert "het_allowed_Jmax_0p = 2n" in rep_txt
    assert "gs24_exceeds_het_scalar_deg = False" in rep_txt
    assert "2n - 2" in rep_txt or "2n-2" in rep_txt
    pat = re.compile(r"\b" + "".join(("o", "r", "x")) + r"\b", re.IGNORECASE)
    assert not pat.search(rep_txt)


def test_arial_only_figures_present() -> None:
    """Verify all 4 figure triplets exist and embed Arial-only fonts via pdffonts."""
    stems = (
        "fig1_multilevel_cauchy_n2_to_n5",
        "fig2_3x3_gram_6pt_sdp_closure",
        "fig3_cemz_shockwave_causality",
        "fig4_bh_greyzone_and_5pt_crossing",
    )
    for st in stems:
        for ext in ("png", "pdf", "svg"):
            p = cb.FIG_DIR / f"{st}.{ext}"
            assert p.exists() and p.stat().st_size > 1000, f"Missing figure {p}"
        audit = cb.verify_pdf_arial_only(cb.FIG_DIR / f"{st}.pdf")
        assert audit["arial_only"] is True
