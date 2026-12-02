#!/usr/bin/env python3
"""Behavioral physics, algebraic, Lean, font, and hygiene tests for Wave 9 Route 3."""

from __future__ import annotations

import json
import math
import re
import subprocess
from pathlib import Path

import sys
import pytest

WORK_DIR = Path(__file__).resolve().parent
if str(WORK_DIR) not in sys.path:
    sys.path.insert(0, str(WORK_DIR))

import prong1_regulator_to_bootstrap_map as p1  # noqa: E402
import prong2_finite_rank_4pt_loop_prototype as p2  # noqa: E402
PRONG1_JSON = WORK_DIR / "prong1_regulator_bootstrap_results.json"
PRONG2_JSON = WORK_DIR / "prong2_finite_rank_loop_results.json"
LEAN_FILE = WORK_DIR / "wave9_diamond_bootstrap_theorems.lean"
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
LEAN_BIN = Path("/Users/ricfulop/.elan/bin/lean")


def _load_json(path: Path) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    p1._assert_finite_json(data)
    return data


def test_prong1_regulator_a_pv_dimensional_and_wrong_sign_audit() -> None:
    data = _load_json(PRONG1_JSON)
    reg_a = data["regulator_A_covariant_6ghost_PV"]

    # Live recomputation parity check against saved JSON
    targets_live = p1.load_bootstrap_targets()
    reg_a_live = p1.build_regulator_a_pv(targets_live)
    assert math.isclose(reg_a_live["c4_g0_PV"], reg_a["c4_g0_PV"], rel_tol=1e-12)
    assert math.isclose(reg_a_live["c2_a3_PV"], reg_a["c2_a3_PV"], rel_tol=1e-12)

    assert reg_a["sum_c_r"] == -1
    assert reg_a["c2_a3_PV"] < 0.0
    assert reg_a["a3_gap_at_2M_PV_constant"] < 0.0
    assert reg_a["c4_g0_PV"] < 0.0
    assert reg_a["valid_fixed_MPl_std_domain_x_min"] == 0.5
    assert reg_a["max_abs_g0_on_valid_eft_domain"] < 1.2
    assert reg_a["valid_domain_never_crosses_attack1_mag_bounds"] is True
    assert reg_a["wrong_sign_residue_audit"]["first_ghost_weight_c1"] < 0.0
    assert reg_a["wrong_sign_residue_audit"]["compatible_with_unitary_bootstrap_island"] is False

    c2 = reg_a["c2_a3_PV"]
    c4 = reg_a["c4_g0_PV"]
    for pt in reg_a["trajectory"]:
        x = pt["M_PV_over_MPl_std"]
        assert pt["g0_fixed_MPl_std_extrapolated"] < 0.0
        assert pt["a3_fixed_MPl_std_extrapolated"] < 0.0
        assert math.isclose(pt["a3_fixed_MPl_std_extrapolated"] * (x**2), c2, rel_tol=1e-12)
        assert math.isclose(pt["g0_fixed_MPl_std_extrapolated"] * (x**4), c4, rel_tol=1e-12)
        if x >= 0.5 - 1e-12:
            assert pt["valid_eft_at_MPl_std"] is True
            assert pt["g0_valid_at_MPl_std"] is not None
            assert pt["a3_valid_at_MPl_std"] is not None
        else:
            assert pt["valid_eft_at_MPl_std"] is False
            assert pt["g0_valid_at_MPl_std"] is None
            assert pt["a3_valid_at_MPl_std"] is None
        assert pt["signed_positivity_pass"] is False
        assert pt["abs_f0_le_abs_g0"] is True
        assert pt["mag_inside_no_j0_g0_valid_domain"] is True


def test_prong1_regulator_b_bridge_a_and_wave7b_smooth_ramp() -> None:
    data = _load_json(PRONG1_JSON)
    reg_b = data["regulator_B_brown_york_uq_smooth"]
    reg_b_live = p1.build_regulator_b_bridge_a_smooth(p1.load_bootstrap_targets())
    assert math.isclose(reg_b_live["gamma_SU2_inf"], reg_b["gamma_SU2_inf"], rel_tol=1e-12)
    assert reg_b["wave7b_and_bridgeA_published_bench"]["j_max_8_Delta12_16_source_report"].endswith("bridgeA_ds_p2_p4/report.md")

    # Barbero-Immirzi U_q(sl_2)_infty self-consistency
    gamma0 = reg_b["gamma_SU2_inf"]
    assert math.isclose(gamma0, 0.2740668582, rel_tol=1e-8)

    sweep = reg_b["c_eff_sweep_at_vs128_VS_cross"]
    c_effs = [r["c_eff"] for r in sweep]
    m_p2s = [r["M_corr_P2_MPl_std"] for r in sweep]
    assert c_effs == sorted(c_effs)
    assert all(m_p2s[i] < m_p2s[i + 1] for i in range(len(m_p2s) - 1))
    assert math.isclose(sweep[-1]["M_corr_P2_MPl_std"], 7.38516, rel_tol=1e-4)
    assert math.isclose(sweep[-1]["k_BY_P2"], 782.23, rel_tol=1e-3)

    # Wave 7B smooth ramp shift shrinks strictly with Delta
    ramps = reg_b["smooth_ramp_factors"]
    factors = [r["effective_mean_cutoff_factor"] for r in ramps]
    assert factors == sorted(factors, reverse=True)
    assert 0.75 < factors[-1] < factors[0] == 1.0

    # Baseline vs128_VS_cross satisfies Attack 1 bounds via microscopic M_gap <= 0.3565 while M_corr^P2 > 1
    vs_pt = reg_b["coupling_reference_points"][0]
    assert vs_pt["g0_inside_no_j0"] is True
    assert vs_pt["M_gap_sub_elastic_ceil"] is True
    assert vs_pt["M_corr_exceeds_MPl_std"] is True


def test_prong1_regulator_c_fuzzy_spin_deficits_and_non_equivalence() -> None:
    data = _load_json(PRONG1_JSON)
    reg_a = data["regulator_A_covariant_6ghost_PV"]
    reg_b = data["regulator_B_brown_york_uq_smooth"]
    reg_c = data["regulator_C_paper1_fuzzy_N"]
    reg_c_live = p1.build_regulator_c_fuzzy(p1.load_bootstrap_targets())
    assert len(reg_c_live["trajectory"]) == len(reg_c["trajectory"])

    # Distinct regulator labels & structural separation
    labels = {reg_a["regulator_label"], reg_b["regulator_label"], reg_c["regulator_label"]}
    assert len(labels) == 3

    traj = reg_c["trajectory"]
    # Universal Moonshot 1 J_max <= 12 exclusion maps to N <= 13
    for row, row_live in zip(traj, reg_c_live["trajectory"]):
        assert row["J_max_kinematic"] == row["N_fuzzy"] - 1
        assert row["passes_moonshot1_universal_J12_floor"] == (row["N_fuzzy"] >= 14)
        assert row["passes_moonshot1_R12_J16_floor"] == (row["N_fuzzy"] >= 18)
        assert row["paper1_SFG_g0_grav_pole_deficit"] == 1.0
        assert math.isclose(row_live["GN0.35_grey_weighted_l1_deficit"], row["GN0.35_grey_weighted_l1_deficit"], rel_tol=1e-12)

    # Missing greyzone weight decreases monotonically as N grows
    def_gn35 = [r["GN0.35_grey_weighted_l1_deficit"] for r in traj]
    def_gn10 = [r["GN0.10_grey_weighted_l1_deficit"] for r in traj]
    def_vs = [r["vs_spectral_deficit_above_J_max"] for r in traj]
    assert all(def_gn35[i] >= def_gn35[i + 1] - 1e-12 for i in range(len(def_gn35) - 1))
    assert all(def_gn10[i] >= def_gn10[i + 1] - 1e-12 for i in range(len(def_gn10) - 1))
    assert all(def_vs[i] >= def_vs[i + 1] - 1e-12 for i in range(len(def_vs) - 1))

    row13 = next(r for r in traj if r["N_fuzzy"] == 13)
    row17 = next(r for r in traj if r["N_fuzzy"] == 17)
    row25 = next(r for r in traj if r["N_fuzzy"] == 25)
    assert 0.30 < row13["GN0.35_grey_weighted_l1_deficit"] < 0.38
    assert 0.04 < row17["GN0.35_grey_weighted_l1_deficit"] < 0.08
    assert row25["GN0.35_grey_weighted_l1_deficit"] == 0.0
    assert row25["GN0.10_grey_weighted_l1_deficit"] == 0.0


def test_prong2_mixed_moments_gram_psd_and_axial_4pt_convergence() -> None:
    data = _load_json(PRONG2_JSON)
    p2a = data["part2A_exterior_mixed_moments"]
    p2b = data["part2B_axial_4pt_frequency_loop"]

    # Live regression tests on Prong 2 routines, including zero external frequency omega_r = 0.0
    mod12 = p2.build_finite_rank_mode_tower(12)
    zero_freqs = (0.5, 0.0, -0.2, -0.3)
    fac_zero = p2.eval_factorized_4pt_axial(mod12, zero_freqs)
    dir_zero = p2.eval_direct_nu_loop(mod12, zero_freqs, quad_order=128)
    assert abs(fac_zero["L4_T6_plus_P53"] - dir_zero) / abs(fac_zero["L4_T6_plus_P53"]) < 1e-13

    ext_live = p2.audit_exterior_mixed_moments([4, 8, 12, 16])
    assert math.isclose(ext_live["master_I0"], p2a["master_I0"], rel_tol=1e-12)
    assert math.isclose(ext_live["owen_swap_identity_abs_err"], p2a["owen_swap_identity_abs_err"], rel_tol=1e-6, abs_tol=1e-75)
    assert "N -> max(2, N//2)" in p2a["projected_gram_note"] or "N/2" in p2a["projected_gram_note"]
    assert "synthetic" in p2b["synthetic_couplings_note"].lower()

    assert p2a["owen_swap_identity_abs_err"] < 1e-75
    assert p2a["max_moment_rel_err_n_m4_to_10"] < 1e-65
    assert p2a["mills_m4_m5_brackets_I2"] is True
    assert p2a["gamma_minus1_total_derivative_vanishes"] is True
    assert p2a["gamma_minus1_generic_nonzero"] != "0"

    assert p2a["midpoint_convergence_exponent"] > 1.7
    assert p2a["simpson_convergence_exponent"] > 3.7
    assert p2a["richardson_simpson_abs_err"] < p2a["mode_scan"][-1]["simpson_abs_err"]

    # Gram strict PSD & Cauchy minor interlacing across N_modes in {4,8,12,16,24,32}
    scan_a = p2a["mode_scan"]
    assert [r["N_modes"] for r in scan_a] == [4, 8, 12, 16, 24, 32]
    l_mins = [r["gram_lambda_min_mp80"] for r in scan_a]
    assert all(ev > 0.0 for ev in l_mins)
    assert all(r["projected_gram_lambda_min_mp80"] > 0.0 for r in scan_a)
    assert all(l_mins[i] >= l_mins[i + 1] * (1.0 - 1e-12) for i in range(len(l_mins) - 1))

    # Axial 4-pt factorization matches direct ordered-partition nu integration to < 1e-13
    assert math.isclose(p2b["exact_e1"], 0.0, abs_tol=1e-15)
    assert math.isclose(p2b["exact_e2"], -237.0 / 400.0, rel_tol=1e-14)
    assert math.isclose(p2b["exact_e4"], 99.0 / 2500.0, rel_tol=1e-14)
    assert p2b["max_factorized_vs_direct_nu_rel_diff"] < 1e-13
    assert p2b["convergence_exponent_p_N12_to_N32"] > 2.0
    assert p2b["richardson_rel_err_vs_N2048"] < 0.2 * p2b["mode_scan"][-1]["rel_err_vs_N2048_ref"]
    assert all(r["gram_kinetic_lambda_min"] > 0.0 for r in p2b["mode_scan"])


def test_pdf_fonts_arial_only_and_lean_builds_cleanly() -> None:
    for pdf_name in (
        "fig1_causal_diamond_on_bootstrap_island.pdf",
        "fig2_finite_rank_4pt_loop_convergence.pdf",
    ):
        proc = subprocess.run(
            [str(PDF_FONTS_BIN), str(WORK_DIR / pdf_name)],
            check=True,
            capture_output=True,
            text=True,
        )
        lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
        fonts = [ln.split()[0] for ln in lines[2:] if ln.split()]
        assert fonts, f"No fonts found in {pdf_name}"
        assert all("Arial" in f for f in fonts), f"Non-Arial font in {pdf_name}: {fonts}"

    lean_proc = subprocess.run(
        [str(LEAN_BIN), str(LEAN_FILE)],
        check=False,
        capture_output=True,
        text=True,
    )
    assert lean_proc.returncode == 0, lean_proc.stdout + lean_proc.stderr
    assert "sorryAx" not in lean_proc.stdout
    assert "warning:" not in (lean_proc.stdout + lean_proc.stderr)


def test_zero_banned_token_across_all_wave9_route3_deliverables() -> None:
    banned_tok = "".join(("o", "r", "x"))
    pat = re.compile(rf"\b{banned_tok}\b", re.IGNORECASE)
    for path in sorted(WORK_DIR.iterdir()):
        if path.suffix.lower() in (".png", ".pdf"):
            continue
        if path.is_file():
            text = path.read_text(encoding="utf-8", errors="ignore")
            assert not pat.search(text), f"Banned token found in {path.name}"
