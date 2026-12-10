"""Live physics and cross-pillar anchor tests for Wave 50 Track 3A (W50-HORIZON-PAGE-5PT)."""
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parents[1]
REPO = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import figure_checks  # noqa: E402
import h1_horizon_page as h1_mod  # noqa: E402
import h2_5pt_cinf as h2_mod  # noqa: E402
import h3_scale_ledger as h3_mod  # noqa: E402
import verdict  # noqa: E402


def test_h3_live_scale_ledger_and_upstream_anchor():
    h3 = h3_mod.run()
    assert verdict._eval_h3(h3)["flags"]["h3_unified_scale_ledger"] is True
    w292 = h3["ledgers"]["W_292"]
    w411 = h3["ledgers"]["W_411"]
    assert math.isclose(w292["lambda_sp_GeV"] / w411["lambda_sp_GeV"], math.sqrt(411.0 / 292.0), rel_tol=1e-13)
    assert w411["A_min_planck"] > w292["A_min_planck"]
    assert math.isclose(w411["page_half_entropy_fraction"], 1.0 - 1.0 / (2.0 * math.sqrt(2.0)), rel_tol=1e-14)
    # Cross-check against pinned W49 e1.json species anchor when present in repo
    w49_e1 = REPO / "exploratory" / "wave49_cinf_eikonal_3pm_bridge" / "results" / "e1.json"
    if w49_e1.is_file():
        e1 = json.loads(w49_e1.read_text(encoding="utf-8"))
        # W49 e1 horizon 100.5 root_gev_250 (~4.73e16) sits within 1% of the exact W=292 anchor 4.76005e16 GeV
        assert math.isclose(w292["lambda_sp_GeV"], e1["species"]["horizons"]["100.5"]["root_gev_250"], rel_tol=0.01)


def test_h1_live_unitarity_gsl_ssa_and_theorem_a():
    thm = h1_mod._compute_theorem_a_boundary()
    assert thm["identity_residual_max"] < 1e-12
    assert thm["min_d_over_l"] >= 1.0

    cont = h1_mod._run_continuous_ii1_gsl()
    assert cont["cooled_Delta_A_over_4Gh"] < 0.0
    assert cont["cooled_Delta_S_gen"] > 0.0
    assert cont["abs_err_GSL_vs_continuous_II1"] < 1e-11
    assert cont["max_traciality_err"] < 1e-12

    glu = h1_mod._run_tripartite_gluing_ssa()
    assert glu["decoupled_additivity_err"] < 1e-12
    assert glu["strong_subadditivity_margin"] > 1e-4
    assert glu["G_q_k4_min_eig"] > 0.5
    assert glu["naive_metric_re_p0_min_eig"] < -0.01

    # Cross-check against pinned unified_cavity_ii1 audit summary when present
    ii1_path = REPO / "exploratory" / "unified_cavity_ii1" / "audit_summary.json"
    if ii1_path.is_file():
        ii1 = json.loads(ii1_path.read_text(encoding="utf-8"))
        assert ii1["headline_metrics"]["glued_k4_dim"] == glu["glued_dim"]


def test_h2_live_spinor_bcj_yms_and_multiregge():
    with localcontext() as ctx:
        ctx.prec = h2_mod.PREC
        l4, tl4, l5, tl5 = h2_mod._make_base_4pt_dec("0.45")
        lams, tlams = h2_mod._make_holo_soft_5pt(l4, tl4, l5, tl5, Decimal("1e-14"), split=False)
        assert h2_mod.momentum_conservation_err(lams, tlams) < 1e-50
        # Verify exact U(1) decoupling & fundamental BCJ relation on 5-pt YMS amplitude (both MHV and split)
        for split in (False, True):
            a_fn = lambda o: h2_mod._yms_5pt(o, lams, tlams, g_minus=0, g_plus=1, sc_trace=(2, 3, 4), split=split)
            # Fundamental BCJ: s_{12} A(1,2,3,4,5) + (s_{12}+s_{23}) A(1,3,2,4,5) + (s_{12}+s_{23}+s_{24}) A(1,3,4,2,5) = 0
            s = lambda i, j: h2_mod.sij(lams, tlams, i, j)
            bcj = (
                s(0, 1) * a_fn([0, 1, 2, 3, 4])
                + (s(0, 1) + s(1, 2)) * a_fn([0, 2, 1, 3, 4])
                + (s(0, 1) + s(1, 2) + s(1, 3)) * a_fn([0, 2, 3, 1, 4])
            )
            scale = abs(s(0, 1) * a_fn([0, 1, 2, 3, 4]))
            assert float(abs(bcj) / scale) < 1e-45

    mr = h2_mod._run_multiregge()
    for sec in ("hhhhh", "hhh_gg", "hhh_psipsi", "hh_g_psipsi"):
        for hel in ("mhv", "split"):
            assert mr[sec][hel]["cinf_regge_exponent"] < 1.95


def test_harvested_results_and_figures_when_present():
    res_dir = HERE / "results"
    if not (res_dir / "verdict.json").is_file():
        return
    h1 = json.loads((res_dir / "h1.json").read_text(encoding="utf-8"))
    h2 = json.loads((res_dir / "h2.json").read_text(encoding="utf-8"))
    h3 = json.loads((res_dir / "h3.json").read_text(encoding="utf-8"))
    v_saved = json.loads((res_dir / "verdict.json").read_text(encoding="utf-8"))
    v_live = verdict.evaluate(h1, h2, h3)
    assert v_live == v_saved
    assert v_live["verdict"] == "HORIZON_PAGE_5PT_BRIDGE_VERIFIED"
    assert v_live["failed"] == []

    if (HERE / "figures" / "fig1_horizon_page_h1.pdf").is_file():
        fig_rep = figure_checks.check()
        assert len(fig_rep) == 3
