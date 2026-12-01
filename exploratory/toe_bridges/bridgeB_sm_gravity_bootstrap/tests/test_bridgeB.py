from __future__ import annotations

import math
from pathlib import Path
import sys

TESTS_DIR = Path(__file__).resolve().parent
BRIDGEB_DIR = TESTS_DIR.parent
if str(BRIDGEB_DIR) not in sys.path:
    sys.path.insert(0, str(BRIDGEB_DIR))

import common_bridgeB as cb
import sm_species_scale_sdp as m2
import verify_positive_controls_physics as vpc


def _load_required_json(name: str) -> dict:
    path = cb.OUT_DIR / name
    assert path.exists(), f"Missing output artifact {path}"
    data = cb.load_json(path)
    cb.check_no_nans(data, path=name)
    return data


def test_zero_nans_and_zero_banned_tokens_across_bridgeB() -> None:
    for name in (
        "positive_controls_physics.json",
        "mission1_wgc_bounds.json",
        "mission2_species_scale.json",
        "mission3_moonshot2_gauge.json",
    ):
        path = cb.OUT_DIR / name
        assert path.exists(), f"Missing {path}"
        cb.check_no_nans(cb.load_json(path), path=name)
        cb.assert_no_banned_tokens(path.read_text(encoding="utf-8"), context=name)

    for py_path in sorted(BRIDGEB_DIR.rglob("*.py")):
        cb.assert_no_banned_tokens(py_path.read_text(encoding="utf-8"), context=py_path.name)

    if cb.DECISIONS_TSV.exists():
        cb.assert_no_banned_tokens(cb.DECISIONS_TSV.read_text(encoding="utf-8"), context="decisions.tsv")


def test_rn_wgc_sympy_and_typeI_analytic_residues() -> None:
    rn = vpc.verify_rn_wgc_sympy()
    assert rn["verified_exact"] is True

    for n in (2, 4, 6):
        assert float(vpc.res_typeI_4g_s(n, 0.37)) == 0.0
    for n, t_val in ((1, 0.25), (3, -0.4), (5, 0.7)):
        expected = 2.0 / math.factorial(n)
        for k in range(1, n):
            expected *= t_val + k
        assert math.isclose(float(vpc.res_typeI_4g_s(n, t_val)), expected, rel_tol=1e-13, abs_tol=1e-15)


def test_mission1_controls_wgc_farkas_and_cutoffs() -> None:
    m1 = _load_required_json("mission1_wgc_bounds.json")
    assert float(m1["max_rel_dual_gap"]) < 1e-8

    pc = m1["positive_controls"]
    assert len(pc["projective_2203"]) == 2
    for row in pc["projective_2203"]:
        assert row["beta_free"]["feasible"] is True
        assert row["beta_zero"]["feasible"] is True
        assert row["beta_free"]["rel_dual_gap"] < 1e-8
        assert row["beta_zero"]["rel_dual_gap"] < 1e-8
        assert row["beta_free"]["g2_min_M2MP2"] < row["beta_zero"]["g2_min_M2MP2"]

    assert pc["n_coupled"] == 25
    assert pc["all_feasible"] is True
    assert float(pc["max_rel_dual_gap"]) < 1e-8
    for ctrl in pc["coupled_controls"]:
        assert ctrl["feasible"] is True
        assert float(ctrl["rel_dual_gap"]) < 1e-8

    by_pair = {(r["k2"], r["bh"]): r for r in m1["wgc_sweeps"]}
    for k2 in (0.05, 0.1, 0.25, 0.5):
        r_nobh = by_pair[(k2, False)]
        r_bh = by_pair[(k2, True)]
        assert r_nobh["feasible"] and r_bh["feasible"]
        assert r_bh["bounds"]["wgc_elec_min"] > r_nobh["bounds"]["wgc_elec_min"]
        assert r_bh["bounds"]["g2_min"] > r_nobh["bounds"]["g2_min"]
        for gap in r_bh["rel_dual_gaps"].values():
            assert gap < 1e-8

    assert len(m1["infeasible_certificates"]) == 60
    for cert in m1["infeasible_certificates"]:
        assert cert["farkas"]["verified"] is True
        assert float(cert["farkas"]["rel_AT_z"]) < 1e-10

    assert len(m1["boundary_2d_slices"]) == 4
    for sl in m1["boundary_2d_slices"]:
        assert sl["outside_test"]["feasible"] is False
        assert sl["outside_test"]["farkas_verified"] is True
        for pt in sl["curve"]:
            assert float(pt["rel_dual_gap"]) < 1e-8

    cuts = m1["k2_cutoffs"]
    assert math.isclose(cuts["no_bh"]["k2_max_feasible"], 0.67841796875, rel_tol=1e-9)
    assert math.isclose(cuts["bh"]["k2_max_feasible"], 0.67841796875, rel_tol=1e-9)
    assert cuts["no_bh"]["infeasible_cert"]["farkas"]["verified"] is True
    assert cuts["bh"]["infeasible_cert"]["farkas"]["verified"] is True

    conv = {(r["k2"], r["bh"], r["variant"]): r for r in m1["convergence_and_4x4_checks"]}
    assert len(conv) == 12
    for row in conv.values():
        assert float(row["max_rel_dual_gap"]) < 1e-8
    for k2 in (0.01, 0.5):
        for bh in (False, True):
            r4 = conv[(k2, bh, "4x4_j20_R4")]
            r3 = by_pair[(k2, bh)]
            assert math.isclose(r4["wgc_elec_min"], r3["bounds"]["wgc_elec_min"], rel_tol=1e-6, abs_tol=1e-7)
            assert math.isclose(r4["g2_min"], r3["bounds"]["g2_min"], rel_tol=1e-6, abs_tol=1e-7)


def test_mission2_parseval_sm_invariance_and_species_scaling() -> None:
    tab = m2.build_exact_2to2_inelastic_table(j_max=130, n_quad=220)
    pv = tab["parseval"]
    assert abs(pv["sc"]["rel_err"]) < 1e-8
    assert abs(pv["weyl"]["rel_err"]) < 1e-6
    assert abs(pv["vec"]["rel_err"]) < 3.5e-4

    assert 4 + 2 * 45 + 2 * 12 == 118
    assert 1 + 2 * 45 + 2 * 9 + 3 * 3 == 118
    assert 4 + 3 * 45 + 12 * 12 == 283
    assert (1 + 3) + 3 * 45 + 12 * (9 + 3) == 283

    m2_data = _load_required_json("mission2_species_scale.json")
    assert m2_data["n_errors"] == 0
    assert float(m2_data["max_rel_dual_gap"]) < 1e-8
    assert int(m2_data["n_farkas_certified_thresholds"]) >= 90

    ctrl = m2_data["positive_controls"]
    assert ctrl["sm_unbroken_vs_broken_invariance"]["N_sp_unbroken"] == 118
    assert ctrl["sm_unbroken_vs_broken_invariance"]["N_T_unbroken"] == 283
    assert abs(ctrl["pure_gr_a2_r8"]["M_over_MPl_std_max"] - 0.9801) < 3e-3
    assert abs(ctrl["pure_gr_a4_lp48"]["M_over_MPl_red_max"] - 2.6443) < 1e-2

    for key in ("a2_R8_uv_sm_stdBH", "a2_R10_irrs_sm_stdBH", "a2_R12_irrs_sm_stdBH", "a4_lp48_sm_stdBH", "a4_socp32_sm_stdBH"):
        rows = [r for r in m2_data["series"][key] if r.get("M_over_MPl_std_max") is not None]
        assert len(rows) >= 5, f"Insufficient resolved points for {key}: {len(rows)}"
        vals = [float(r["M_over_MPl_std_max"]) for r in rows]
        assert all(vals[i] >= vals[i + 1] for i in range(len(vals) - 1)), f"Non-monotone {key}: {vals}"

    fits = m2_data["scaling_fits"]
    assert abs(fits["bh_species_compton"]["p_exponent"] - 0.5) < 1e-9
    assert abs(fits["spin2_singlet_unitarity"]["p_exponent"] - 0.5) < 1e-9
    assert 0.18 < fits["a2_R8_uv_sm_stdBH"]["p_exponent"] < 0.26
    assert 0.20 < fits["a4_lp48_sm_stdBH"]["p_exponent"] < 0.26
    assert abs(fits["a4_lp48_sm_stdBH"]["p_tail_Nge50"] - 0.25) < 0.02

    sm_sum = m2_data["sm_n118_cutoff_summary"]
    bh_m = sm_sum["bh_species_compton"]["M_over_MPl_std"]
    assert abs(bh_m - math.sqrt(math.pi / 118.0)) < 1e-9
    for key in ("a2_R8_uv_sm_stdBH", "a2_R12_irrs_sm_stdBH", "a4_lp48_sm_stdBH", "a4_socp32_sm_stdBH"):
        assert sm_sum[key]["M_over_MPl_std"] < bh_m
        assert sm_sum[key]["ratio_to_M_GUT"] > 20.0


def test_mission3_moonshot2_gauge_bounds_and_dispersive_inclusion() -> None:
    m3 = _load_required_json("mission3_moonshot2_gauge.json")
    assert float(m3["max_rel_dual_gap"]) < 1e-8

    pc = m3["positive_controls"]
    assert pc["heterotic_n1_to_20_rank1_cs_max_err"] < 1e-13
    assert pc["heterotic_3x3_min_rel_eig"] >= -1e-13
    assert pc["typeI_4g_min_eig"] >= -1e-30

    by_name = {r["name"]: r for r in m3["model_audits"]}
    assert len(by_name) == 10
    for r in by_name.values():
        assert r["pure_gravity_passes"] is True
        assert r["preserves_under_typeI_U1_loop"] is True
        assert r["preserves_under_SM_Nv12_pert"] is True

    assert by_name["TypeII_VS"]["lambda_crit_fixed_het"] < 1e-4
    assert by_name["VS_plus_1.5_S24"]["lambda_crit_fixed_het"] < 1e-4
    assert by_name["Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65"]["lambda_crit_fixed_het"] >= 1.0 - 1e-5
    assert 0.70 < by_name["Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65"]["eta_crit_regge_sat"] < 0.73
    assert abs(by_name["Heterotic_plus_1.5_S24_parity_split"]["lambda_crit_fixed_het"] - math.sqrt(3.0) / 2.0) < 1e-4

    for pt in m3["window_curves"]["Heterotic_plus_cg_gS24_sat"]:
        assert abs(pt["cg_max"] - pt["analytic_schur_envelope"]) < 2e-4

    # Dispersive 3x3_plus_4h inclusion & c_RF2=5.0 Farkas exclusion
    assert len(m3["dispersive_3x3_plus_4h_checks"]) == 7
    for mod in m3["dispersive_3x3_plus_4h_checks"]:
        for krow in mod["results"]:
            assert krow["het_gauge_cRF0"]["feasible"] is True
            assert krow["typeI_gauge_cRF0"]["feasible"] is True
            assert krow["het_gauge_cRF0.5"]["feasible"] is True
            assert krow["het_gauge_cRF0"]["rel_dual_gap"] < 1e-8
            assert krow["het_gauge_cRF5.0"]["feasible"] is False
            assert krow["het_gauge_cRF5.0"]["farkas"]["verified"] is True
            assert krow["attack2_4h_check"]["feasible"] is True
            assert krow["attack2_4h_check"]["rel_dual_gap"] < 1e-8
