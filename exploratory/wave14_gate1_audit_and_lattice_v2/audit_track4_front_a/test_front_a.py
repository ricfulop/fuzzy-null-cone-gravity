#!/usr/bin/env python3
"""Tests for the cross-family Front A sub-audit (Wave 14 Gate 1).

Two kinds of checks:
  * consistency of probes_front_a_results.json (strict JSON, banned token, key numbers), and
  * live recomputations that do not read stored flags: independent Leaver QNMs and spheroidal
    mixing, a re-run of the audited (2+1)D PDE with a better QNM extraction, the exact loop gain
    at the superradiant threshold, the injection identity on live GWOSC strain, Welch segment
    counting on the cached strain, and the Fisher / Rice / CLs arithmetic from the audited JSON.

Run:  python3 -m pytest -p no:cacheprovider -q test_front_a.py
"""

from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import csv  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import subprocess  # noqa: E402
import tempfile  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pytest  # noqa: E402
from scipy.stats import chi2  # noqa: E402

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import probes_front_a as pf  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)


@pytest.fixture(scope="module")
def probes() -> dict:
    raw = (HERE / "probes_front_a_results.json").read_text(encoding="utf-8")
    return json.loads(raw)


@pytest.fixture(scope="module")
def audited_json() -> dict:
    """Audited front_a_results.json read straight from the audited commit (read-only git show)."""
    out = subprocess.run(
        ["git", "-C", str(pf.REPO_ROOT), "show", f"{pf.AUDITED_COMMIT}:{pf.AUDITED_DIR_REL}/front_a_results.json"],
        capture_output=True, text=True, check=True,
    ).stdout
    return json.loads(out)


@pytest.fixture(scope="module")
def audited_modules():
    with tempfile.TemporaryDirectory(prefix="t4a_test_") as td:
        audited_dir = pf.prepare_audited_tree(Path(td))
        fa, ct, dl, m1d = pf.import_audited(audited_dir)
        yield fa, ct, dl, m1d
        for mod in ("front_a_kerr_teukolsky_gwosc", "common_track4", "dataset_loaders", "module1d_kerr_superradiant_echo_phase"):
            sys.modules.pop(mod, None)
        if str(audited_dir) in sys.path:
            sys.path.remove(str(audited_dir))


# ----------------------------------------------------------------------------- probes JSON


def test_probes_json_strict_and_clean(probes):
    txt = (HERE / "probes_front_a_results.json").read_text(encoding="utf-8")
    json.dumps(json.loads(txt), allow_nan=False)
    assert "NaN" not in txt and "Infinity" not in txt
    for p in HERE.iterdir():
        if p.is_file() and p.suffix in {".py", ".json", ".md", ".tsv"}:
            assert BANNED not in p.read_text(encoding="utf-8").lower(), p.name
    assert probes["audited_commit"] == "a0a5f68"


def test_probes_operator_qnm_and_mixing_numbers(probes):
    a = probes["A_operator_qnm_mixing"]
    assert a["A0_basis_check"]["min_correlation"] > 1.0 - 1e-12
    for row in a["A1b_radial_operator_sympy"].values():
        assert row["claimed_W"] < 1e-12 and row["wrong_W_control"] > 0.1
    for lab, rep_mix in (("GW150914", 0.0546), ("GW190521", 0.0569), ("GW190517_055101", 0.0817)):
        row = a["A3_qnm_and_spheroidal_mixing"][lab]
        assert row["independent_vs_audited_leaver_absdiff"] < 1e-12
        assert 0.70 < row["reported_over_true_spheroidal"] < 0.82  # reported "mixing" is 18-30 % low
        assert abs(row["reported_primary_l3_over_l2_mix"] - rep_mix) < 1e-4
    for chi in ("0.686", "0.72", "0.87"):
        r = a["A4_pde_live_rerun"][chi]
        best = min(v["rel_err_vs_independent_leaver"] for v in r["late_window_extractions"].values())
        assert best < 2e-5 < 5e-3 < r["audited_extraction_rel_err"]
        assert r["pde_vs_spheroidal_abs_ratio_diff"] < 5e-5
        assert r["pde_vs_spheroidal_phase_diff_rad"] < 2e-4
    rows = a["A5_resolution_vs_extraction"]["rows"]
    assert max(r["audited_extraction_rel_err"] for r in rows) - min(r["audited_extraction_rel_err"] for r in rows) < 3e-4


def test_probes_loop_gain_and_s0_controls(probes):
    for lab in ("GW150914", "GW190521", "GW190517_055101"):
        g = probes["A_loop_gain"][lab]
        assert g["loop_gain_at_threshold"] > 0.99999 > g["audited_reported_max_loop_boltzmann"]
        assert abs(g["audited_grid_max_loop_boltzmann_recomputed"] - g["audited_reported_max_loop_boltzmann"]) < 1e-9
    sch = probes["A_loop_gain"]["Schwarzschild_ref"]
    assert sch["loop"][0] > sch["loop"][-1] and abs(sch["loop"][-1] - sch["audited_reported"]) < 1e-6
    s0 = probes["A_s0_controls"]
    assert all(1.9 < o < 2.1 for o in s0["energy_flux"]["observed_orders"])
    assert abs(s0["robin_wall"]["ratio_090_over_050_robin0_baseline"] - 1.8) < 0.005


def test_probes_gwosc_numbers(probes):
    b = probes["B_gwosc"]
    for name, ev in b["events"].items():
        rep = ev["replication"]
        for key in ("snr_qnm_coh", "z_on_coh", "slope_z_per_RB"):
            assert abs(rep[key][0] - rep[key][1]) < 1e-9 * max(1.0, abs(rep[key][1]))
        w = ev["whitening"]
        assert w["n_segments_total"] == 21 and w["offsource_test_region_inside_psd_training_data"] is True
        assert 35.0 < w["nu_eff_left_right_combined"][2] < 45.0
        mc = w["gaussian_mc_H1psd"]
        assert mc["rms_in_sample_mean_std"][0] < math.sqrt(2.0) < mc["rms_code_psd_in_excluded_onsource_interval_mean_std"][0]
        inj = ev["injections"]
        assert abs(inj["snr8_slope_x0p5"]["noiseless_ratio"] - inj["snr8_slope_x2"]["noiseless_ratio"]) < 1e-12
        assert ev["primary_detection_background"]["empirical_p_value"] < 0.01
    gw = b["events"]["GW150914"]["injections"]["snr8_code_location"]
    assert abs(gw["predicted_abs_signal_plus_noise_at_injection"] - 5.56) < 0.05 and abs(gw["noisy_recovered"] - 5.6176) < 1e-3
    seeds = b["events"]["GW190517_055101"]["time_slides_seed_dependence"]["p_value_min_median_max"]
    assert seeds[2] / seeds[0] > 3.0
    comb = b["combined"]
    assert abs(comb["r0_recomputed_prior4"] - comb["r0_reported"]) < 1e-9
    assert abs(comb["kappa_recomputed_prior20"] - comb["kappa_reported"]) < 1e-9
    assert min(comb["implied_peak_reflectivity_at_2OmegaH_for_r0_bound"].values()) > 1.0
    assert comb["likelihood_ratio_kappa1_vs_kappa0"] < 2.0
    ct = probes["C_tests"]
    assert ct["front_a_asserts_reading_stored_json"] == 21 and ct["front_a_asserts_on_live_recomputation"] == 6
    assert ct["audited_slide_seed_is_process_dependent"] is True


def test_decisions_tsv_format():
    with open(HERE / "decisions_front_a.tsv", encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    assert rows[0] == ["timestamp", "component", "decision", "rationale", "artifact", "status"]
    body = [tuple(r) for r in rows[1:]]
    assert len(body) >= 6 and len(set(body)) == len(body)
    assert all(len(r) == 6 for r in body)


# ----------------------------------------------------------------------------- live recomputations


def test_live_independent_leaver_and_spheroidal_mixing(audited_json):
    """Independent Leaver + spectral spheroidal solver: literature anchors, audited Wave 12 values, true mixing."""
    mw09, _, _, _ = pf.leaver_qnm(0.9, guess=0.6716 - 0.0649j)
    assert abs(mw09 - complex(0.671614, -0.064869)) < 2e-6
    for lab, chi, g in (("GW150914", 0.686, 0.5265 - 0.0813j), ("GW190517_055101", 0.87, 0.6403 - 0.0692j)):
        mw, _, vec, res = pf.leaver_qnm(chi, guess=g)
        wf = audited_json["pde_2plus1d_waveforms"][lab]
        assert res < 1e-10
        assert abs(mw - complex(wf["M_omega_220_leaver_real"], wf["M_omega_220_leaver_imag"])) < 1e-10
        true_mix = abs(vec[3])
        assert true_mix - wf["primary_l3_over_l2_mode_mix"] > 0.014  # reported value is not the spheroidal coefficient
    assert audited_json["pde_2plus1d_waveforms"]["Schwarzschild_ref"]["primary_l3_over_l2_mode_mix"] < 1e-10


def test_live_audited_pde_rerun_qnm_floor_is_extraction(audited_modules):
    """Re-run the audited s=-2 PDE at chi=0.686: audited extraction gives ~0.64 %, late joint pencil gives < 1e-4."""
    fa = audited_modules[0]
    mw, _, vec, _ = pf.leaver_qnm(0.686, guess=0.5265 - 0.0813j)
    sol = fa.KerrTeukolsky2Plus1D(chi=0.686, s=-2, m=2, rs_min=-28.0, rs_max=104.0, drs_target=0.22, nth=10)
    res = sol.evolve_primary(t_max=128.0, rs_init=14.0, sigma_init=2.5, obs_rs=42.0, inner_bc="absorb")
    t, l2, l3 = res["t"], res["wf_l2"], res["wf_l3"]
    mq = (t >= 68.0) & (t <= 114.0)
    w_code = fa.matrix_pencil_qnm(t[mq][::2], l2[mq][::2], order=6)
    assert 0.005 < abs(w_code - mw) / abs(mw) < 0.008
    wj, ratio, _, _ = pf.joint_mode_ratio(t, l2, l3, 85.0, 125.0, 10, mw)
    assert abs(wj - mw) / abs(mw) < 1e-4
    assert abs(abs(ratio) - abs(vec[3])) < 5e-5
    assert abs(np.angle(ratio) - np.angle(vec[3])) < 2e-4


def test_live_loop_gain_equals_one_at_threshold(audited_modules):
    """|R_BH(2 Omega_H)| * R_B(2 Omega_H) = 1 with the audited SN solver, above the audited 0.9938 'stable' margin."""
    fa, ct, _, m1d = audited_modules
    w_th = ct.kerr_thermo(0.686)["two_Omega_H_M"]
    sn = m1d.compute_kerr_sn_scattering(0.686, np.array([w_th]), h_target=0.008)
    rb = abs(fa.kerr_reflectivity_law(np.array([w_th]), 0.686, law="boltzmann")[0])
    loop = abs(sn["R_BH_left"][0]) * rb
    assert rb == 1.0
    assert loop > 0.99999 > 0.9937551680370876


def test_live_injection_identity_and_noise_phasor(audited_modules):
    """GW150914 live: noiseless recovery ratio is independent of the calibration slope (true by construction);
    the reported noisy 5.62 equals |8 + z_noise| at the injection sample."""
    fa, ct, dl, _ = audited_modules
    spec = next(s for s in fa.EVENT_SPECS if s["name"] == "GW150914")
    bundle = fa.build_2plus1d_kerr_echo_waveforms(chi=spec["chi_f"], drs_target=0.22, nth=10)
    core = pf.event_core(fa, ct, dl, spec, bundle)
    idx0 = int((core["t_merger_rel"] - 7.5) * core["fs"])
    r1 = pf.inject(fa, core, 8.0, idx0, slope_scale=1.0)
    r2 = pf.inject(fa, core, 8.0, idx0, slope_scale=3.7)
    assert abs(r1["noiseless_ratio"] - 1.0) < 1e-4 and abs(r1["noiseless_ratio"] - r2["noiseless_ratio"]) < 1e-12
    assert abs(r1["noisy_recovered"] - 5.6176) < 1e-3
    zn = complex(*r1["noise_only_coherent_z_at_injection"])
    assert zn.real < -2.0 and abs(abs(8.0 + zn) - r1["noisy_recovered"]) < 0.1


def test_live_welch_segment_count_on_cached_strain(audited_modules):
    """21 averaged 2 s Hann segments (11 + 10), nu_eff ~ 40, test region inside the PSD training data."""
    _, _, dl, _ = audited_modules
    h1 = dl.load_gwosc_strain("GW150914", "H1")
    fs = 1.0 / h1["dt"]
    n = len(h1["strain"])
    tmr = h1["gps_merger"] - h1["gps_start"]
    nper = int(2 * fs)
    i_l0, i_l1 = int(fs), max(int(fs) + nper, int((tmr - 2.0) * fs))
    i_r0, i_r1 = min(n - int(fs) - nper, int((tmr + 4.0) * fs)), n - int(fs)
    k = (i_l1 - i_l0 - nper) // (nper // 2) + 1 + (i_r1 - i_r0 - nper) // (nper // 2) + 1
    assert k == 21
    assert i_l0 / fs - tmr < -13.0 and i_r1 / fs - tmr > 13.0  # |t| in [4, 13] s lies inside the training data


def test_live_fisher_rice_cls_from_audited_json(audited_json):
    evs = audited_json["live_gwosc_events"]
    ps = [e["on_source_boltzmann"]["empirical_p_value"] for e in evs]
    stat = -2.0 * sum(math.log(p) for p in ps)
    assert abs(stat - 5.2963) < 1e-3 and abs(chi2.sf(stat, 6) - 0.5064) < 1e-3
    zs = [e["on_source_boltzmann"]["max_snr_coherent_H1L1"] for e in evs]
    sl = [e["calibration"]["expected_coherent_snr_per_unit_RB"] for e in evs]
    rb = [e["calibration"]["wave12_predicted_R_B"] for e in evs]
    assert abs(pf.combined_ul(zs, sl, [1, 1, 1], 4.0) - 0.6425) < 1e-3
    assert abs(pf.combined_ul(zs, sl, rb, 20.0) - 4.596) < 2e-3
    assert abs(pf.combined_ul(zs, sl, rb, 2.0) - 1.875) < 5e-3  # prior-dependent below kappa ~ 5
    assert pf.cls_ul(zs, sl, rb) < 4.0
    assert pf.rice_ul(zs[2], sl[2], 1.0) > 0.9  # GW190517 'physical prior' column is prior-dominated
    assert all(0.6425 / r > 1.0 for r in rb)  # every 'excluded' r0 needs peak |R(2 Omega_H)| > 1
