"""Fast tests of the W1 (unimodular / WTDiff) and W4 (sequestering / k_dS) modules against the frozen reducer.

The DESI fits of W4 are not re-run here (about a minute); the reducer contract is exercised with a W4 result
whose "desi" block comes from single likelihood evaluations, and the crunch-field model is checked directly.
"""
from __future__ import annotations

import importlib.util
import json
import math
import multiprocessing as mp
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pytest

LANE = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import lane_common as LC  # noqa: E402
import w1_unimodular as W1  # noqa: E402
import w4_sequester as W4  # noqa: E402

_spec = importlib.util.spec_from_file_location("w49_verdict_for_module_tests", LANE / "verdict.py")
V = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(V)
GATE = V.load_gate()


@pytest.fixture(scope="module")
def r1() -> dict:
    res = W1.run("full", progress=None)
    json.dumps(res, allow_nan=False)          # plain json, as the Spark driver serialises
    return json.loads(LC.dumps_strict(res))


@pytest.fixture(scope="module")
def w4_core() -> dict:
    res = W4.run_part("core", "full", progress=None)
    json.dumps(res, allow_nan=False)
    return res


def quick_desi_part() -> dict:
    """Interface stand-in for the slow DESI part: single chi2 evaluations at fixed points, no fits."""
    lik = LC.DesiPlanck()
    om, h = LC.C["planck2018_omega_m"], LC.C["planck2018_h"]
    ref = lik.chi2(LC.e_cpl, om, h, (-0.75, -0.8))
    lcdm = lik.chi2(LC.e_lcdm, om, h, ())
    crunch = lik.chi2(W4.e_crunch, om, h, (0.4,))
    return {"inputs": W4._sha_inputs(W4.DESI_KEYS), "desi": {
        "variants": {"kdS_lattice_LCDM": {"delta_chi2": lcdm - ref, "q0": LC.q0_from_e(LC.e_lcdm, om, h, ())},
                     "linear_crunch_field": {"delta_chi2": crunch - ref, "q0": LC.q0_from_e(W4.e_crunch, om, h, (0.4,))}},
        "chi2_cpl_ref": ref}}


def test_interface_constants():
    assert (W1.MECHANISM, W1.RESULTS_NAME) == ("w1", "w1_unimodular.json")
    assert (W4.MECHANISM, W4.RESULTS_NAME) == ("w4", "w4_sequestering_kds.json")
    assert W1.parts("full") == ["core", "wtdiff", "w26"] and W4.parts("full") == ["core", "desi"]
    for name in ("w1_unimodular.json", "w4_sequestering_kds.json"):
        assert Path(GATE["results_files"]["w1" if name.startswith("w1") else "w4"]).name == name


def test_g_star_and_reheating():
    gs = W1.g_star_uv()
    assert gs["g_star"] == 185.0 and gs["g_star_SM"] == 106.75 and gs["desert_dof"] == 78.25
    assert gs["g_star_minus_SM_plus_desert"] == 0.0
    t = W1.t_rh_max()
    assert t == pytest.approx((90.0 / (math.pi ** 2 * 185.0)) ** 0.25 * math.sqrt(W1.h_inf() * LC.MP), rel=1e-14)
    grid = W1.t_rh_grid()
    assert len(grid) == 41 and grid[0] == 0.004 and grid[-1] == t


def test_post_inflation_rule():
    rungs = W1.rung_records()
    names = W1.post_inflation_rungs(W1.t_rh_max(), rungs)
    assert names == ["QCD_chiral_transition", "EW_breaking_SM", "Singlet_portal_S", "Axion_PQ_and_Phi1"]
    # with H_inf/(2 pi) = 0.159 GeV only the QCD rung is post-inflation at T_rh = 4 MeV; T_rh = 300 GeV adds EW
    assert W1.post_inflation_rungs(0.004, rungs, H_inf=1.0) == ["QCD_chiral_transition"]
    assert W1.post_inflation_rungs(300.0, rungs, H_inf=1.0) == ["QCD_chiral_transition", "EW_breaking_SM"]
    vev = {r["name"]: r["vev_GeV"] for r in rungs}
    assert vev["Singlet_portal_S"] == pytest.approx(1.0e10, rel=1e-14)
    assert vev["VL_2Q_plus_2D"] is None and vev["Dirac_mediator_Phi2"] is None


def test_anomaly_fractions_and_flrw():
    an = W1.anomaly_block()
    assert an["c_SM48"] == [73, 30] and an["a_SM48"] == [253, 90]
    assert an["c_UV"] == [137, 40] and an["a_UV"] == [407, 120]
    assert an["flrw_conservation_rel_residual"] < 1e-10
    # a wrong anomaly-fluid normalisation (rho = 4 a H^4/(8 pi^2)) must fail the same conservation control
    om, orr = 0.3153, LC.omega_r(0.6736)
    x = np.linspace(-5.0, 2.0, 101)
    e2 = W1._flrw_e2(x, om, orr)
    hdot = -2.0 * orr * np.exp(-4.0 * x) - 1.5 * om * np.exp(-3.0 * x)
    e4 = 24.0 * e2 * (hdot + e2)
    rho = 8.0 * e2 ** 2
    drho = np.imag(8.0 * W1._flrw_e2(x + 1e-20j, om, orr) ** 2) / 1e-20
    assert np.max(np.abs(-4.0 * rho - drho + e4) / np.abs(e4)) > 0.1


def test_wtdiff_structure():
    rng = np.random.default_rng(7)
    for _ in range(20):
        k = rng.standard_normal(4)
        for fam in ((1.0, 1.0, 1.0), (1.0, 0.5, 0.375), (1.0, 0.5, 0.5), (1.0, 0.6, 0.375)):
            km = W1.kinetic_matrix(k, *fam)
            assert np.abs(km - 2.0 * W1.lagrangian_hessian(k, fam)).max() < 1e-12 * np.abs(km).max()
        kw = W1.kinetic_matrix(k, 1.0, 0.5, 0.375)
        kx = W1.kinetic_matrix(k, 1.0, 0.5, 0.5)
        assert np.linalg.norm(kw @ W1.ETA_HAT) < 1e-13 * np.linalg.norm(kw, 2)
        # the delta change is rank one along the Weyl direction: K_wrong - K_WTDiff = -(1/8) k^2 |I><I|
        ident = W1.coords(np.eye(4))
        assert np.abs(kx - kw + 0.125 * (k @ k) * np.outer(ident, ident)).max() < 1e-12 * np.abs(kw).max()
        s = rng.standard_normal((4, 4))
        t = W1.coords(0.5 * (s + s.T) - np.trace(s) * np.eye(4) / 4.0)
        aw = t @ W1.pinv_sym(kw)[0] @ t
        ax = t @ W1.pinv_sym(kx)[0] @ t
        assert abs(aw - ax) <= 1e-10 * abs(aw)


def test_w1_full_against_reducer(r1):
    m = V.w1_metrics(r1, GATE)
    lab = V.w1_label(m, GATE)
    assert lab["post_inflation_rungs_at_T_rh_max"] == ["QCD_chiral_transition", "EW_breaking_SM", "Singlet_portal_S",
                                                       "Axion_PQ_and_Phi1"]
    assert 92.9 < lab["leak_log10_at_T_rh_max"] < 93.0 and 26.4 < lab["decades_decoupled"] < 26.6
    assert lab["w26_live_ok"] and lab["w26_controls_ok"]
    wt = r1["wtdiff"]
    assert wt["gr_control_max_rel_dev"] <= 1e-10 and wt["max_rel_dev_wtdiff_vs_gr"] <= 1e-10
    assert wt["wrong_coefficient_traceless_max_rel_dev"] < 1e-10           # the frozen statistic is delta-blind
    assert wt["zero_mode_count"]["WTDiff_n4"] == {"min": 4, "max": 4}
    assert wt["zero_mode_count"]["wrong_coefficient_control"] == {"min": 3, "max": 3}
    assert wt["gr_control_hessian_convention_max_rel_dev"] == pytest.approx(1.0, abs=1e-9)
    assert r1["w26"]["max_rel_margin_diff_vs_w48"] < 1e-9 and r1["w26"]["status_mismatches_vs_w48"] == 0
    assert r1["w26"]["negative_control_mismatches_vs_w48"] == 0
    assert m["anomaly_today_module_GeV4"] == pytest.approx(m["anomaly_today_reducer_GeV4"], rel=1e-12)
    for key in GATE["pinned_inputs"]:
        if key in r1["inputs"]:
            assert r1["inputs"][key] == GATE["pinned_inputs"][key]["sha256"]


def test_w4_core_against_reducer(r1, w4_core):
    r4 = json.loads(LC.dumps_strict(W4.assemble({"core": w4_core, "desi": quick_desi_part()}, "full")))
    m1 = V.w1_metrics(r1, GATE)
    m4 = V.w4_metrics(r4, GATE, m1)
    lab = V.w4_label(m4, GATE)
    assert lab["sequestered"] and lab["max_seq_log10"] < -10.0
    assert lab["traps_fired"]["graviton_loop"] and lab["traps_fired"]["eternal_inflation"]
    assert not lab["traps_fired"]["retrocausal"]
    assert not lab["kds_observable"]
    tr = r4["traps"]
    assert abs(math.log10(tr["eternal_inflation_P_zeta_max"])
               - V.eternal_inflation_log10_pmax(tr["lambda_S"], tr["xi_S"], 100.0)) < 1e-6
    assert 17.0 < tr["eternal_inflation_chi_at_P1_over_MP"] < 18.0
    assert r4["history"]["age_today_H0"] == pytest.approx(0.9503, abs=5e-4)
    for j in r4["jumps"]:
        assert j["log10_f_max_abs_diff_across_variants"] < 1.0


def test_crunch_field_limits():
    om, h = 0.31, 0.68
    z = np.linspace(0.0, 3.0, 31)
    assert np.max(np.abs(W4.e_crunch(z, om, h, (0.0,)) / LC.e_lcdm(z, om, h) - 1.0)) < 1e-12
    e = W4.e_crunch(np.array([0.0]), om, h, (0.4,))
    assert abs(e[0] - 1.0) < 1e-10
    assert W4.crunch_q0_analytic(om, h, 0.4) == pytest.approx(LC.q0_from_e(W4.e_crunch, om, h, (0.4,)), abs=1e-6)
    assert W4.e_crunch(z, om, h, (2.0,)) is None


def _spawned_core(lane: str) -> str:
    sys.dont_write_bytecode = True
    sys.path.insert(0, lane)
    import w1_unimodular as mod
    from lane_common import dumps_strict
    return dumps_strict(mod.run_part("core", "full", progress=None))


def test_run_part_in_spawned_process():
    with ProcessPoolExecutor(max_workers=1, mp_context=mp.get_context("spawn")) as ex:
        text = ex.submit(_spawned_core, str(LANE)).result(timeout=120)
    res = json.loads(text)
    assert res["H_inf_GeV"] == W1.h_inf() and len(res["rungs"]) == 6
