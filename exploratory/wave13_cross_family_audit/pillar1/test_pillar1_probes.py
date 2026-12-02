"""Pytest assertions for the Wave 13 cross-family audit of Wave 12 Pillar 1.

Reads probe_results_pillar1.json (produced by probes_pillar1.py) and performs a few cheap live
re-checks against the original Wave 12 code (imported read-only). Target runtime < 90 s.

    pytest -p no:cacheprovider -q test_pillar1_probes.py
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import probes_pillar1 as P  # noqa: E402

RESULTS = HERE / "probe_results_pillar1.json"


def _reject_constant(name: str) -> float:
    raise ValueError(f"non-finite JSON constant {name}")


@pytest.fixture(scope="module")
def res() -> dict:
    assert RESULTS.exists(), "run python3 probes_pillar1.py first"
    return json.loads(RESULTS.read_text(encoding="utf-8"), parse_constant=_reject_constant)


def test_results_json_strict_and_isolated(res: dict) -> None:
    assert res["meta"]["git_status_outside_audit_dir_after"] == []
    # the only non-finite values are the rs_min x1.5 variant, where r - r_+ underflows in double precision
    for path in res["meta"].get("non_finite_values_replaced_by_null", []):
        assert path.endswith("rs_min_x1.5"), path
    for name in P.PROBES:
        assert name in res, name


# ---------------------------------------------------------------- P1-M1 ergoregion supremum
def test_ergoregion_sup_is_one_not_09998(res: dict) -> None:
    rows = res["ergoregion_supremum"]["rows"]
    for r in rows:
        assert r["sup_product_dense"] > 0.99999, r          # supremum reaches 1 at omega = m Omega_H
        assert r["sup_product_dense"] <= 1.0 + 1e-6, r       # ... but does not exceed it
        assert r["wave12_style_grid_max"] < r["sup_product_dense"]
        assert r["stability_margin_s_times_TH"] < 1.0        # why it never exceeds 1
    stored = [r for r in rows if r["stored_json_max_loop_gain_Boltzmann"] is not None]
    for r in stored:
        assert r["wave12_style_grid_max"] == pytest.approx(r["stored_json_max_loop_gain_Boltzmann"], rel=1e-9)


def test_ergoregion_live_threshold_product() -> None:
    th = P.m1d.kerr_horizon_thermo(0.99)
    moh = th["two_Omega_H_M"]
    w = np.array([moh - 1e-6, moh, moh + 1e-6])
    sn = P.sn_chunked(0.99, w)
    prod = np.sqrt(sn["R_sq"]) * np.exp(-np.abs(w - moh) / (2.0 * th["T_H_M"]))
    assert float(np.max(prod)) > 0.9999


# ---------------------------------------------------------------- P1-V1 / P1-m Leaver
def test_leaver_values_correct_but_benchmarks_are_own_output(res: dict) -> None:
    lq = res["leaver_qnm"]
    assert lq["max_rel_diff_independent_vs_wave12"] < 1e-10
    assert lq["schwarzschild_rel_err_vs_literature_0p37367168_m0p08896232i"] < 1e-7
    assert lq["max_rel_diff_vs_bcw_fit"] < 0.03
    for r in lq["rows"]:
        if "benchmark_equals_wave12_output_rounded_8dp" in r:
            assert r["benchmark_equals_wave12_output_rounded_8dp"] is True
        assert r["depth250_vs_depth1000_rel"] < 1e-10


def test_leaver_benchmark_live_rounding() -> None:
    q = P.m1d.solve_leaver_kerr_qnm_220(0.68, complex(0.52, -0.08))
    b = P.m1d.BERTI_BENCHMARK_220[0.68]
    assert round(q["M_omega_real"], 8) == round(b.real, 8)
    assert round(q["M_omega_imag"], 8) == round(b.imag, 8)


# ---------------------------------------------------------------- P1-V2 SN convergence
def test_sn_converged_normalized_and_gain(res: dict) -> None:
    sn = res["sn_reflectivity_convergence"]
    for row in sn["convergence"]:
        vals = row["max_rel_change_by_variant"]
        finite = {k: v for k, v in vals.items() if v is not None}
        assert len(finite) >= 6, vals                         # only rs_min_x1.5 may underflow (chi = 0, 0.99)
        for k, v in finite.items():
            # all variants < 1e-4 relative; the largest (outer steps halved) acts on |R|^2 ~ 5e-9 at omega = 1
            assert v < 1e-4, (row["chi"], k, v)
            if k != "outer_steps_halved":
                assert v < 1e-8, (row["chi"], k, v)
    assert sn["gain_peak_chi099_h0.002_pct"] == pytest.approx(55.52, abs=0.02)
    for t in sn["threshold_normalization"]:
        assert abs(t["offset"]) < 1e-6
    assert sn["gain_peak_chi099"]["gain_pct"] == pytest.approx(55.52, abs=0.02)
    assert sn["chi0_SN_vs_RW_max_abs_Rsq_diff"] < 1e-8
    rb = {round(r["chi"], 2): r["R_B_at_omega220"] for r in sn["R_B_at_qnm"]}
    assert rb[0.0] == pytest.approx(0.009135, rel=1e-3)
    assert rb[0.68] == pytest.approx(0.1415, rel=1e-3)
    assert rb[0.99] == pytest.approx(0.8463, rel=1e-3)


# ---------------------------------------------------------------- P1-M left-reflection phase
def test_left_reflection_phase_assumption(res: dict) -> None:
    rows = {r["chi"]: r for r in res["left_reflection_phase"]["rows"]}
    assert rows[0.0]["phase_difference_span_rad"] < 1e-6
    assert rows[0.99]["phase_difference_span_rad"] > 0.5


# ---------------------------------------------------------------- P1-M cavity phase / wall
def test_cavity_phase_sensitivity(res: dict) -> None:
    rows = {r["chi"]: r for r in res["cavity_phase_sensitivity"]["rows"]}
    assert rows[0.99]["E_r35_max_over_min"] > 3.0
    assert rows[0.0]["E_r35_max_over_min"] < 1.01


def test_echo_energy_grid_converged(res: dict) -> None:
    rows = res["echo_grid_convergence"]["chi_0.99"]
    base, finest = rows[0], rows[-1]
    claims = res["echo_grid_convergence"]["wave12_claims_chi099"]
    assert base["E_Boltz_r35"] == pytest.approx(claims["r_wall_35M_Boltzmann"], rel=1e-6)
    assert finest["E_Boltz_r35"] == pytest.approx(base["E_Boltz_r35"], rel=0.02)
    assert finest["E_Boltz_r360"] == pytest.approx(base["E_Boltz_r360"], rel=0.02)


# ---------------------------------------------------------------- P1-M SNR critical spins
def test_snr_critical_spin_fragility(res: dict) -> None:
    tab = res["snr_critical_spin"]["critical_spin_table"]
    o5, et, lisa = tab["LIGO_O5_100Msun_400Mpc"], tab["ET_100Msun_400Mpc"], tab["LISA_1e6Msun_z1"]
    assert o5["wave12_grid_reinterp_thr5"] == pytest.approx(0.7530, abs=1e-3)
    assert o5["dense_base_thr8"] is None                    # O5 100 Msun never reaches SNR 8
    assert et["wave12_grid_reinterp_thr5"] == pytest.approx(0.1610, abs=1e-3)
    assert et["dense_base_thr5"] - 0.161 > 0.02              # linear interpolation on 0 -> 0.3 bias
    assert 5.0 < lisa["SNR_Boltz_chi0_base"] < 8.0           # chi_c = 0 only for threshold 5
    assert lisa["dense_base_thr8"] is not None and lisa["dense_base_thr8"] > 0.0
    assert lisa["dense_etaLyap_thr8"] is None                # Lyapunov clearance fails at threshold 8 (as coded)
    # normalization factors move the O5 critical spin over 0.52 .. 0.86
    assert o5["dense_base_x2.5_optimal_orientation_thr5"] < 0.55
    assert o5["dense_base_x0.707_epsrd_0p5pct_thr5"] > 0.85


def test_eta_c_interpolation_bias(res: dict) -> None:
    sweep = res["snr_critical_spin"]["eta_sweep_LISA_dense"]["0.98"]
    assert sweep["eta_c_dense"] < 2.458 - 0.1                # Wave 12 linear interpolation 2.107 -> 3.5 overestimates
    assert sweep["eta_c_dense"] > 2.1066                     # ... but the Lyapunov clearance survives at threshold 5


def test_lisa_sky_average_double_counting(res: dict) -> None:
    n = res["snr_normalization"]
    assert n["LISA_PSD_rel_diff_vs_Robson2019_eq13"] < 1e-3
    assert n["sky_averaging"]["SNR_underestimate_factor_LISA"] == pytest.approx(math.sqrt(5.0))
    assert n["eps_rd_default"] == 0.01
    assert n["labels"]["fig4_label_Msrc_1e6_z1_Mdet_2e6"] is True


# ---------------------------------------------------------------- P1-M TD vs FD per echo
def test_td_fd_totals_agree_but_per_echo_not(res: dict) -> None:
    pe = res["td_vs_fd"]["stored_per_echo"]
    for v in pe.values():
        assert v["tot_rel_pct"] < 3.0
        assert v["E3_FD_available"] is False
    assert pe["Uq_comb_Lyapunov_eta2p11"]["E2_TD_over_FD"] > 5.0
    assert pe["Uq_comb_Hawking_eta0p335"]["E2_rel_pct"] > 30.0
    long = res["td_vs_fd"]["long_run_tmax900"]
    assert all(v["tot_rel_pct"] < 1.0 for v in long.values())


def test_section2_lyapunov_conclusion_survives_lisa_fix(res: dict) -> None:
    s2 = res["section2_lisa_corrected"]
    assert s2["LISA_1000000"]["eta_c_R085_thr5_as_coded"] == pytest.approx(1.490, abs=1e-3)
    assert s2["ET_100"]["eta_c_R085_thr5_as_coded"] == pytest.approx(1.578, abs=1e-3)
    assert s2["LIGO_O5_100"]["eta_c_R085_thr5_as_coded"] == pytest.approx(0.888, abs=1e-3)
    assert s2["LISA_1000000"]["SNR_Boltz_corrected"] < 5.0
    for v in s2.values():
        assert v["eta_c_R085_thr5_corrected"] < v["eta_Lyap"]


# ---------------------------------------------------------------- bounce scaling
def test_bounce_scaling_is_dimensional(res: dict) -> None:
    b = res["bounce_scaling"]
    assert b["aos_Kmax_Delta_exponent"] == pytest.approx(-2.0, abs=0.01)
    assert b["mubar_Kmax_Delta_exponent"] == pytest.approx(-2.0, abs=0.05)
    assert max(r["rel_change"] for r in b["mubar_kmax_sampling"]) > 0.005
    ratios = {(r["scheme"], r["M"]): r["K_max_r_min6_over_48M2"] for r in b["lean_thm1_premise_ratio"]}
    assert all(v < 0.05 for (s, _), v in ratios.items() if s == "mubar")
    assert all(0.45 < v < 0.47 for (s, _), v in ratios.items() if s == "aos")
    assert b["mu0_hardcoded_divisor_5000"] is True


# ---------------------------------------------------------------- P1-C Page circuit
def test_page_purification_hardcoded_live() -> None:
    garbage = np.ones((2,) * 14, dtype=np.complex128) * 3.0
    assert P.m1c.entanglement_entropy_rad(garbage, 14) == 0.0


def test_page_release_fraction_closed_form(res: dict) -> None:
    pc = res["page_circuit"]
    assert pc["f_rel_min_circuit_closed_form"] == pytest.approx(pc["stored_f_rel_min_circuit"], rel=1e-14)
    assert pc["unreleased_fraction_10Msun_closed_form"] == pytest.approx(pc["stored_unreleased_10Msun"], rel=1e-12)
    assert pc["violation_iff_n_core_ge_3_by_arithmetic"] is True


# ---------------------------------------------------------------- Lean
def test_lean_audit_counterinstances_compile() -> None:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    p = subprocess.run([str(P.LEAN_BIN), str(HERE / P.LEAN_AUDIT_NAME)], capture_output=True, text=True, env=env, check=False)
    assert p.returncode == 0, p.stdout + p.stderr
    assert p.stdout.count("does not depend on any axioms") == 4


def test_lean_original_axioms(res: dict) -> None:
    ln = res["lean"]
    assert ln["original_exit"] == 0 and ln["original_has_sorry"] is False
    assert len(ln["original_axioms"]) == 7
    assert ln["thm2_assumes_r_bh_le_scale"] and ln["thm7_assumes_stability_hstab"]


# ---------------------------------------------------------------- Wave 12 tests read-only + hygiene
def test_wave12_pytest_was_readonly(res: dict) -> None:
    w = res["wave12_tests_readonly"]
    if "pytest_exit" not in w:
        pytest.skip("quick-mode results: Wave 12 pytest not executed")
    assert w["pytest_exit"] == 0
    assert w["git_status_changed_outside_audit_dir"] is False


def test_no_banned_token_in_audit_files() -> None:
    bad = "o" + "r" + "x"
    for p in HERE.iterdir():
        if p.is_file() and p.suffix in (".py", ".json", ".md", ".tsv", ".lean"):
            assert bad not in p.read_text(encoding="utf-8", errors="ignore").lower(), p.name
