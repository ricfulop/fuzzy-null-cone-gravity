"""Comprehensive pytest verification suite for Wave 47 Track 3 (W47-DESERT-COMPLETE)."""
from __future__ import annotations

import json
import math
import re
from fractions import Fraction as Q
from pathlib import Path

import pytest
from flint import arb, ctx

from hygiene import pdf_streams, run_check
from pillar_c3 import KEYS9, hat_to_phys, load_w26_1r2_gate, one_loop_field_threshold_phys, phys_to_hat
from rge_core import (
    ANCHOR_20P5,
    ANCHOR_100P5,
    BASE_WEIGHT,
    MP,
    PI,
    SM_B,
    SMG,
    YUK_SF,
    YUK_SS,
    matter_shift,
    ps_gauge_coeffs,
    species_ceilings,
    superk_proton_floor,
)
from verdict import FULL, PARTIAL, verdict

HERE = Path(__file__).resolve().parent
RESULTS = json.loads((HERE / "results.json").read_text(encoding="utf-8"))
LEAN_STATUS = json.loads((HERE / "lean_status.json").read_text(encoding="utf-8"))


def test_frozen_verdict_and_no_pooling() -> None:
    assert RESULTS["verdict"] == FULL
    assert verdict(
        RESULTS["candidates"],
        RESULTS["global_checks"],
        RESULTS["exact_nogo_proven"],
        RESULTS["controls_resolved"],
    ) == FULL
    # Both C1a_N1 and C1a_N2 pass all 5 architecture requirements individually; Pati-Salam fails
    assert all(RESULTS["candidates"]["C1a_N1_unbroken_Z3lep"].values())
    assert all(RESULTS["candidates"]["C1a_N2_broken_Z3lep_flavon"].values())
    assert not all(RESULTS["candidates"]["C1b_PatiSalam"].values())
    assert all(RESULTS["global_checks"].values())

    # Tamper probe: flipping one requirement on BOTH N1 and N2 must demote to PARTIAL
    tampered = {k: dict(v) for k, v in RESULTS["candidates"].items()}
    tampered["C1a_N1_unbroken_Z3lep"]["live_w261r2_1loop_threshold_matched_admissible"] = False
    tampered["C1a_N2_broken_Z3lep_flavon"]["live_w261r2_1loop_threshold_matched_admissible"] = False
    assert verdict(tampered, RESULTS["global_checks"], False, True) == PARTIAL


def test_exact_2loop_vacpol_and_group_theory_coefficients() -> None:
    # Exact Luo-Wang-Xiao Eq. (35) Weyl fermion and real scalar vacuum-polarization matrices
    assert abs(YUK_SF[0, 0] - 29.0 / 90.0) < 1e-15
    assert abs(YUK_SF[1, 0] - (-1.0 / 90.0)) < 1e-15  # Fixed sign vs W46 sm.py:66
    assert abs(YUK_SF[2, 0] - 11.0 / 10.0) < 1e-15
    assert abs(YUK_SS[0, 0] - 2.0 / 9.0) < 1e-15
    assert abs(YUK_SS[1, 0] - 7.0 / 180.0) < 1e-15

    # Exact 2(Q+D) 1-loop shifts: Delta b = (4/5, 4, 4) -> Delta(b2 - b3) = 0, b3_tot = -3 < 0
    db, _, sf, _ = matter_shift(((3, 2, Q(1, 6), 2), (3, 1, Q(-1, 3), 2)))
    assert abs(db[0] - 0.8) < 1e-14
    assert abs(db[1] - 4.0) < 1e-14
    assert abs(db[2] - 4.0) < 1e-14
    assert abs((db[1] - db[2])) < 1e-14
    assert SM_B[2] + db[2] == pytest.approx(-3.0, abs=1e-14)
    # Total Weyl S_2(F) for 2Q+2D = (6/5, 6, 6)
    assert sf == pytest.approx([1.2, 6.0, 6.0], abs=1e-14)


def test_c1a_joint_benchmarks_unification_stability_and_ceilings() -> None:
    # Pure SM baseline reproduces Wave 46 central zero (~3.408e10 GeV)
    sm0 = RESULTS["C1"]["sm_baseline"]["0"]
    assert abs(sm0["first_quartic_zero_GeV"] / 3.4079906674e10 - 1.0) < 1e-8
    assert sm0["lH_at_MP"] < -0.01

    # Both C1a_N1 and C1a_N2 satisfy EVERY C1 requirement simultaneously
    for key, expected_W in (("C1a_N1_benchmark", 410), ("C1a_N2_benchmark", 404)):
        b = RESULTS["C1"][key]
        u = b["unification"]
        sp = b["species"]
        assert sp["W"] == expected_W
        assert u["found"] is True
        assert u["max_inv_alpha_residual"] < 1e-10
        assert u["M_U_GeV"] >= max(1.11e16, superk_proton_floor(u["alpha_U"]))
        assert u["M_U_GeV"] < sp["ceiling_alpha20p5_GeV"]
        assert u["M_U_GeV"] < sp["ceiling_alpha100p5_GeV"]
        assert u["lH_min_central"] > 0.02
        assert u["lH_at_MP"] > 0.05
        assert u["alpha_U"] < 0.05
        assert u["max_alpha_to_MP"] < 0.15  # Max occurs at alpha_s(m_t) ~ 0.108 << 1
        assert u["max_quart_to_MP"] < 1.0
        assert u["perturbative_to_MP"] is True
        assert b["stress_tests"]["all_top_2sigma_stable_perturbative"] is True
        assert b["stress_tests"]["all_higgs_1sigma_stable_perturbative"] is True
        assert b["rtol_1e10_vs_1e12_MU_rel_diff"] < 1e-9
        assert b["passes_all_C1_criteria"] is True

        # Cross-check species ceiling against independent 200-bit Arb calculation
        ctx.prec = 200
        a100 = arb(str(ANCHOR_100P5.numerator)) / arb(str(ANCHOR_100P5.denominator))
        ceil_arb = a100 * (arb(BASE_WEIGHT) / arb(expected_W)).sqrt()
        assert arb(str(u["M_U_GeV"])) < ceil_arb


def test_c1b_pati_salam_audit_complete() -> None:
    ps = RESULTS["C1"]["C1b_pati_salam"]
    assert len(ps["spectra"]) == 7
    assert ps["any_realistic_pati_salam_passes_all"] is False
    # PS1 (W46 spectrum) breaches BOTH M_PS < 1e10 and tightened alpha_max=100.5 ceiling
    ps1 = ps["spectra"]["PS1_W46_10R_126C"]
    assert ps1["species"]["W"] == 580
    assert ps1["M_PS_GeV"] < 1.0e10
    assert ps1["M_U_GeV"] > ps1["species"]["ceiling_alpha100p5_GeV"]
    # PS2a bare fails Higgs stability below M_PS and realistic y_t != y_b
    ps2a = ps["spectra"]["PS2a_min_PhiR_DelR"]
    assert ps2a["lH_below_MPS_central"] < 0.0
    assert ps2a["splits_mt_mb"] is False
    # Exact 1-loop betas of PS1 and PS2a
    b1_ps1, _, _, _ = ps_gauge_coeffs([
        ([0.0, 0.75, 0.75], [0.0, 1.0, 1.0], 4),
        ([4.0, 0.75, 0.75], [32.0, 30.0, 30.0], 120),
        ([4.5, 0.0, 2.0], [18.0, 0.0, 40.0], 60),
    ])
    assert b1_ps1 == pytest.approx([-7.0 / 3.0, 11.0 / 6.0, 17.0 / 2.0], abs=1e-14)


def test_c2_neutrino_fork_both_options_resolved() -> None:
    c2 = RESULTS["C2"]
    assert c2["both_options_resolved"] is True

    # Option N1: Unbroken Z_3^lep Dirac leptogenesis
    n1 = c2["option_N1_unbroken_Z3lep_dirac"]["benchmark"]
    assert n1["Z3_lep_unbroken"] is True
    assert n1["U1_BminusL_unbroken"] is True
    assert n1["dim6_proton_decay_exact_zero"] is True
    assert n1["m_beta_beta_eV"] == 0.0
    assert n1["cpt_sum_eps"] == 0.0
    assert 6.08e-10 <= n1["eta_B"] <= 6.16e-10
    assert n1["Delta_Neff_integrated"] <= 0.17
    assert n1["Delta_Neff_full_thermal_cap_g171"] <= 0.17
    assert n1["Gamma_LR_over_H_at_TEW"] < 1e-9
    assert n1["ode_rtol_1e10_vs_1e12_rel_diff"] < 1e-6
    assert n1["passes_N1_criteria"] is True

    # Option N2: Broken Z_3^lep flavon residual Z_3^B x Z_2^{B-L} + Type-I seesaw thermal leptogenesis
    n2 = c2["option_N2_broken_Z3lep_flavon_seesaw"]
    op = n2["operator_enumeration"]
    r1 = op["regime_1_INV1_full_U1BL_x_Z3lep"]
    assert r1["dim4_majorana_yukawa_allowed"] is True
    assert r1["dim5_weinberg_postvev_allowed"] is True
    assert r1["count_dB_nonzero_dim_le_9"] == 0
    assert r1["count_dB1_dim6_proton_decay"] == 0
    assert r1["count_dB2_dim9_nnbar_oscillation"] == 0
    # Contrast regime: Z_3^lep alone DOES suffer dim-7 -> dim-6 proton decay collapse
    assert op["regime_2_Z3lep_only_no_U1BL"]["count_dim7_collapsing_to_eff_dim6_proton"] > 0
    assert op["regime_3_U1BL_only_no_Z3lep"]["count_dim6_proton_decay_allowed"] > 0

    b2 = n2["thermal_leptogenesis_benchmark"]
    assert b2["seesaw_matrix_rel_err"] < 1e-13
    assert 6.08e-10 <= b2["eta_B"] <= 6.16e-10
    assert b2["ode_rtol_1e10_vs_1e12_rel_diff"] < 1e-6
    assert b2["m_beta_beta_range_eV"][1] > 0.0
    assert n2["passes_N2_all_criteria"] is True


def test_c3_live_w261r2_matching_and_dimensional_faithfulness() -> None:
    c3 = RESULTS["C3"]
    assert c3["both_joint_architectures_admissible"] is True
    assert c3["gate_provenance"]["amd01_verdict"] == "PATCH_VERIFIED"
    assert c3["negative_controls"]["all_negative_controls_rejected"] is True

    # Verify round-trip unit conversion identity phys <-> hat
    sample = {k: 1.25e-20 * (i + 1) if k not in ("c_hh", "c_R2") else 0.0 for i, k in enumerate(KEYS9)}
    rt = hat_to_phys(phys_to_hat(sample, SMG), SMG)
    for k in KEYS9:
        if sample[k] == 0.0:
            assert rt[k] == 0.0
        else:
            assert abs(rt[k] / sample[k] - 1.0) < 1e-14

    # Verify 1-loop Euler-Heisenberg positivity for both complex scalar and Dirac fermion
    for spin, ratio in (("complex_scalar", 3.0 / 11.0), ("dirac_fermion", 3.0 / 11.0)):
        sh = one_loop_field_threshold_phys(
            {"spin": spin, "n_real_dof": 4, "sum_Nc_Q2": 1.0, "sum_Nc_Q4": 1.0, "db1_1L": (0.1, 0.2, 0.0)},
            1.0e12,
            (0.03, 0.03, 0.03),
        )
        assert sh["g_2"] > 0.0
        assert abs(abs(sh["f_2"]) / sh["g_2"] - ratio) < 1e-14
        assert sh["c_hh"] == 0.0
        assert sh["c_R2"] == 0.0
        assert sh["c_4psi"] > 0.0

    # Live re-score check directly against read-only W26-1R2 gate
    gate, bounds, _ = load_w26_1r2_gate()
    for arch in ("C1a_N1", "C1a_N2"):
        rec = c3[arch]
        assert rec["strict_c_hh_zero"] is True
        assert rec["strict_c_R2_zero"] is True
        assert rec["passes_C3_criteria"] is True
        uv_mu = rec["uv_scale_matching"]["M_U"]
        for mech, sc in uv_mu["live_scores_by_uv_baseline"].items():
            assert sc["hat_couplings"]["c_hh"] == 0.0
            assert sc["hat_couplings"]["c_R2"] == 0.0
            assert sc["dual_unit_consistent"] is True
            assert sc["dimensionless_M"]["status"] == "ADMISSIBLE"
            assert sc["physical_GeV"]["status"] == "ADMISSIBLE"
            assert sc["delta_min_coupled_margin_from_1loop"] > 0.0
        # Live spot-check one payload on uv_eft_gate directly
        hat = uv_mu["live_scores_by_uv_baseline"]["mech_b_sm48_pole_free"]["hat_couplings"]
        live = gate.evaluate_uv_vacuum(
            {
                "M_s": str(uv_mu["M_eff_GeV"]),
                "M_KK": str(uv_mu["M_eff_GeV"]),
                "M_P_GeV": str(int(MP)),
                "units": "dimensionless_M",
                "m_IR_over_M": "1/1000000",
                **{k: ("0" if hat[k] == 0.0 else repr(hat[k])) for k in KEYS9},
            },
            bounds=bounds,
        )
        assert live["status"] == "ADMISSIBLE" and live["validation_errors"] == []


def test_lean_certificate_arial_pdfs_and_hygiene() -> None:
    assert LEAN_STATUS["version"] == "4.36.0"
    assert LEAN_STATUS["theorems"] == 22
    assert LEAN_STATUS["import_statements"] == 0
    assert LEAN_STATUS["sorry"] == 0
    assert LEAN_STATUS["warnings"] == 0
    assert LEAN_STATUS["mutations_killed"] == 22
    assert LEAN_STATUS["mutations_total"] == 22
    assert LEAN_STATUS["all_mutations_rejected"] is True

    # Verify every committed PDF embeds Arial only and has decodable streams
    for pdf_name in ("fig1_c1_unification_stability.pdf", "fig2_c2_c3_neutrinos_w261r2.pdf"):
        raw = (HERE / "figures" / pdf_name).read_bytes()
        streams, findings = pdf_streams(raw)
        assert len(streams) > 0 and not findings
        fonts = sorted(set(re.findall(rb"/BaseFont\s*/([A-Za-z0-9_+.-]+)", raw)))
        assert fonts, f"No BaseFont entries found in {pdf_name}"
        for f in fonts:
            assert b"arial" in f.lower(), f"Non-Arial font in {pdf_name}: {f!r}"

    # Report must exist and both lane + byte-identical mirror must pass full hygiene checks
    assert (HERE / "report.md").is_file()
    hy = run_check(check_mirror=True)
    assert hy["clean"] is True, f"Hygiene / mirror findings: {hy}"
