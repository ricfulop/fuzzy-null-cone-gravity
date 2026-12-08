"""Independent physics, numerical, and live W26-1R2 gate verification tests for W44-SCATTER."""
from __future__ import annotations

import math
import sys
from fractions import Fraction as Q
from pathlib import Path

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402
import verdict as V  # noqa: E402


def _load_s1() -> dict:
    return C.read_json(C.RESULTS / "s1_gap_ghost_moments.json")


def _load_s2() -> dict:
    return C.read_json(C.RESULTS / "s2_spin2_photon_scattering.json")


def test_s1_laurent_identity_and_arb_certification() -> None:
    s1 = _load_s1()
    assert s1["pinned_inputs_ok"] is True
    assert s1["max_arb_laurent_rel"] < 1e-45
    assert s1["max_float_laurent_rel"] < 1e-12
    assert s1["max_sum_rule_rel"] < 1e-12
    assert s1["w43_fb_cross_check_max_rel"] < 1e-12
    flags = s1["gate_flags"]
    assert flags["S1.laurent_identity_certified"] is True
    assert flags["S1.direct_arb_poles_certified"] is True
    assert flags["S1.mps32_functional_evaluated"] is True
    assert flags["S1.ir_cut_weak_limit_evaluated"] is True
    assert flags["S1_DECOUPLES"] is False
    assert flags["S1_IR_AMPLIFICATION_OBSTRUCTION"] is True


def test_s1_exact_scaling_exponents_all_scale_maps() -> None:
    s1 = _load_s1()
    tm = s1["scale_maps"]["task_map"]
    mp = s1["scale_maps"]["fixed_MP"]
    smg = s1["scale_maps"]["fixed_Lambda_SMG"]

    # task_map: M_0 ~ A^-1, M_1 grows log, M_m ~ A^{3(m-1)} for m=2,3,4
    assert abs(tm["top4_log_log_slopes"]["0"] - (-1.0)) < 0.05
    assert tm["rows"][-1]["M_laurent"]["1"] > tm["rows"][0]["M_laurent"]["1"]
    for m in (2, 3, 4):
        assert abs(tm["top4_log_log_slopes"][str(m)] - 3.0 * (m - 1)) < 0.05

    # fixed_MP and fixed_Lambda_SMG: M_0 = const, M_1 grows log, M_m ~ A^{2(m-1)} for m=2,3,4
    for sdata in (mp, smg):
        assert abs(sdata["top4_log_log_slopes"]["0"]) < 1e-6
        assert sdata["rows"][-1]["M_laurent"]["1"] > sdata["rows"][0]["M_laurent"]["1"]
        for m in (2, 3, 4):
            assert abs(sdata["top4_log_log_slopes"][str(m)] - 2.0 * (m - 1)) < 0.05

    # First-level rigorous lower bound holds at every rung of every scale map
    for sdata in (tm, mp, smg):
        assert len(sdata["rows"]) == 10
        for row in sdata["rows"]:
            assert row["lower_bound_holds"] is True
            assert row["direct_float_all_certified"] is True
            # Verify exact Laurent recurrence M2 = P2 + P1^2 numerically
            p1 = row["P_lattice"]["1"]
            p2 = row["P_lattice"]["2"]
            m2 = row["M_laurent"]["2"]
            assert abs(m2 - (p2 + p1 * p1)) / m2 < 1e-13


def test_s1_mps32_and_ir_cut_weak_limit() -> None:
    s1 = _load_s1()
    moms = s1["mps32_phi_univ_moments"]
    assert moms["mu0"] == "1"
    assert moms["mu2"] == "221/1980"
    assert moms["mu4"] == "16/693"
    assert moms["mu6"] == "15/2288"
    assert moms["defects_at_1e-6"][:3] == ["0", "0", "0"]

    # Negative monotonic growth of MPS(3,2) J=2 ghost shift at top 4 rungs
    for sname in ("task_map", "fixed_MP", "fixed_Lambda_SMG"):
        sdata = s1["scale_maps"][sname]
        vals = [r["mps32_j2_hh_dimless"] for r in sdata["rows"][-4:]]
        assert all(v < 0.0 for v in vals)
        assert all(abs(vals[i + 1]) > abs(vals[i]) for i in range(3))
        # IR-truncated moments converge within 5% to wrong-sign continuum Stieltjes cut
        for m in range(5):
            assert sdata["ir_cut_top_vs_continuum_rel"][str(m)] < 0.05


def test_s2_optical_duals_and_finite_spin_nogo() -> None:
    s2 = _load_s2()
    assert s2["pinned_inputs_ok"] is True
    assert s2["amd01_accepted_ok"] is True
    od = s2["optical_duals"]
    assert od["symbolic_4_H_J_verified"] is True

    # W43-FUSION-A reproduction
    two = od["two_spin_w43_fusion_a"]
    assert two["reproduced_w43_fusion_a"] is True
    assert two["dual_trace_exact"] == "-625/18"
    assert two["max_absorption_floor_exact"] == "625/36"

    # Independent exact rational recomputation of 11-spin variance sum & minimax floors
    def harmonic(n: int) -> Q:
        return sum((Q(1, k) for k in range(1, n + 1)), Q(0))

    ds = [4 * harmonic(j) for j in range(0, 21, 2)]
    assert len(ds) == 11
    s1_d = sum(ds, Q(0))
    s2_d = sum((d * d for d in ds), Q(0))
    sum_floor = s2_d - (s1_d * s1_d) / 11
    minimax_floor = (ds[-1] * ds[-1]) / 4

    ms = od["multispin_J0_20"]
    assert ms["sum_absorption_floor_exact"] == f"{sum_floor.numerator}/{sum_floor.denominator}"
    assert ms["minimax_absorption_floor_exact"] == f"{minimax_floor.numerator}/{minimax_floor.denominator}"
    assert ms["sdp_verified"] is True
    assert ms["cvxpy_clarabel_sum_rel_err"] < 1e-8
    assert ms["cvxpy_clarabel_minimax_rel_err"] < 1e-8
    assert float(sum_floor) > 183.0 > 625.0 / 18.0
    assert float(minimax_floor) > 51.0 > 625.0 / 36.0

    # Finite-spin cutoff no-go certified for all J_max in 0..18
    nogo = od["finite_spin_cutoff_nogo"]
    assert nogo["all_cutoffs_infeasible"] is True
    assert all(r["strictly_infeasible"] is True for r in nogo["rows"])
    assert nogo["spin2_only_dual_trace"] == "-242/225"
    assert len(nogo["rows"]) == 10


def test_s2_three_mechanisms_and_live_w261r2_rescore() -> None:
    s2 = _load_s2()
    mechs = s2["mechanisms"]
    assert s2["mechanism_pass"] == {
        "mech_a_mandelstam_ds": False,
        "mech_b_regge_continuum": True,
        "mech_c_hybrid_finite_width": True,
    }
    assert s2["mechanism_pole_free_pass"] == {
        "mech_a_mandelstam_ds": False,
        "mech_b_regge_continuum": True,
        "mech_c_hybrid_finite_width": False,
    }

    # Mechanism (a) fails Regge softening and high-energy unitarity
    ma = mechs["mech_a_mandelstam_ds"]
    assert ma["checks"]["regge_softened_lt_s2"] is False
    assert ma["checks"]["coupled_unitarity_J0_20"] is False
    assert ma["regge_exp_measured"] >= 2.0
    assert ma["unitarity_min_eig_global"] < 0.0

    # Mechanism (b) pole-free continuum & Mechanism (c) hybrid pass all 8 gated checks
    for key in ("mech_b_regge_continuum", "mech_c_hybrid_finite_width"):
        m = mechs[key]
        assert m["crossing_max_residual"] <= 1e-12
        assert m["einstein_residue_max_rel_err"] <= 1e-10
        assert m["ir_b_max_04"] > 625.0 / 36.0
        assert m["ir_b_sum_020"] > 183.437
        assert m["unitarity_min_eig_global"] > 0.0
        assert m["regge_exp_measured"] < 2.0
        resp = m["w26_1r2_live_response"]
        assert resp["status"] == "ADMISSIBLE"
        assert resp["min_single_channel_margin"] > 0.0
        assert resp["min_coupled_margin"] > 0.0
        assert resp["failed_bounds"] == []

    # Independently re-invoke patched W26-1R2 uv_eft_gate.py LIVE on mech_b and mech_c
    sys.path.insert(0, str(C.W26_1R2_LANE))
    import uv_eft_gate as GATE  # noqa: PLC0415

    assert GATE.BOUNDS_SHA256 == "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
    for key in ("mech_b_regge_continuum", "mech_c_hybrid_finite_width"):
        m = mechs[key]
        resp = m["w26_1r2_live_response"]
        live = GATE.evaluate_uv_vacuum(m["w26_1r2_gate_input"])
        assert live["status"] == "ADMISSIBLE"
        assert math.isclose(
            live["min_single_channel_margin"],
            resp["min_single_channel_margin"],
            rel_tol=1e-12,
        )
        assert math.isclose(
            live["min_coupled_margin"],
            resp["min_coupled_margin"],
            rel_tol=1e-12,
        )


def test_s2_scans_and_cross_pillar_negative_control() -> None:
    s2 = _load_s2()
    scans = s2["scans"]
    # Beta boundary transitions ADMISSIBLE (10.0) -> REJECT_SINGLE_CHANNEL (10.4)
    beta_by_val = {r["beta_hat"]: r for r in scans["beta_scan_mech_c"]}
    assert beta_by_val[10.0]["status"] == "ADMISSIBLE"
    assert beta_by_val[10.4]["status"] == "REJECT_SINGLE_CHANNEL"
    assert "W26_1R_hgamma_beta2_univ" in beta_by_val[10.4]["failed_bounds"]

    # Coupled-SDP-only exclusion window on g2_hat in [-310, -280]
    g2_by_val = {r["g2_hat"]: r for r in scans["coupled_only_g2_scan"]}
    assert g2_by_val[-250.0]["status"] == "ADMISSIBLE"
    for g2v in (-280.0, -290.0, -300.0, -310.0):
        assert g2_by_val[g2v]["status"] == "REJECT_COUPLED_SDP"
        assert g2_by_val[g2v]["excluded_only_by_coupled_sdp"] is True
    assert g2_by_val[-320.0]["status"] == "REJECT_SINGLE_CHANNEL"

    # Secondary UV scale 1e16 GeV passes ADMISSIBLE
    assert scans["mech_b_at_1e16_GeV"]["status"] == "ADMISSIBLE"
    assert all(scans["mech_b_at_1e16_GeV"]["all_checks"].values())

    # S1 ghost shift negative control fails live W26-1R2 catastrophically
    nc = scans["s1_ghost_shift_live_w261r2_negative_control"]
    assert nc["status"] == "REJECT_SINGLE_CHANNEL"
    assert nc["min_single_channel_margin"] < -1e6
    assert nc["min_coupled_margin"] < -1e6
    assert len(nc["failed_bounds"]) >= 8


def test_final_verdict_matches_frozen_reducer() -> None:
    v_in = C.read_json(C.RESULTS / "verdict_inputs.json")
    v_disk = C.read_json(C.RESULTS / "verdict.json")
    v_live = V.evaluate(v_in)
    assert v_live == v_disk
    assert v_disk["verdict"] == "PARTIAL_S1_OR_S2_ONLY"
    assert v_disk["sub_verdict"] == "S2_POLE_FREE_CONTINUUM_W261R2_ADMISSIBLE_WITH_S1_IR_OBSTRUCTION"
    assert all(v_disk["scope_invariants"].values())
    assert all(v_disk["deliverables"].values())
    assert v_disk["flags"]["S1_IR_AMPLIFICATION_OBSTRUCTION"] is True
    assert v_disk["flags"]["S1_DECOUPLES"] is False
    assert v_disk["flags"]["S2_COMPLETION_PASS"] is True
    assert v_disk["flags"]["S2_POLE_FREE_CONTINUUM_PASS"] is True
    assert v_disk["flags"]["S2_FINITE_SPIN_CUTOFF_NOGO"] is True
