"""Verification tests for Wave 25 Lane A3g Units G1 (Arb All-Spin Positivity)
and G2 (Source-Bound 4D Flat-Space b_tilde_max Corridor)."""
from __future__ import annotations

import copy
from fractions import Fraction as Q
import json
import math
import pathlib

from flint import arb
import pytest

import a3g_g1_g2_arb as g12
from verdict import (
    EXACT_K55_ORTHO_MIN_UB,
    EXACT_K55_PURE_MIN_UB,
    EXPECTED_MIR_OVER_M,
    REQUIRED_CHANNELS,
    REQUIRED_MIR_SCHEMES,
    exact_delta_ir,
    grade_g1_allspin,
    grade_g2_bmax_corridor,
    parse_and_verify_dyadic_bound,
)

HERE = pathlib.Path(__file__).resolve().parent
G1_JSON = HERE / "results" / "g1_allspin_cert.json"
G2_JSON = HERE / "results" / "g2_bmax_corridor.json"


def _load_json(path: pathlib.Path) -> dict:
    assert path.exists(), f"Missing artifact: {path}"
    return json.loads(path.read_text(encoding="utf-8"))


def test_g1_artifact_grades_verified_pass_and_seam_bounds() -> None:
    d = _load_json(G1_JSON)
    assert d["unit"] == "G1_arb_allspin_uniform_certificate"
    seam = d["seam_k55_to_k56"]
    recomputed = grade_g1_allspin(
        channels=d["channels"],
        seam_k55_pure_lb=seam["seam_k55_pure_lb"],
        seam_k56_pure_lb=seam["seam_k56_pure_lb"],
        seam_k55_ortho_lb=seam["seam_k55_ortho_lb"],
        seam_k56_ortho_lb=seam["seam_k56_ortho_lb"],
        overtight_mutation_rejected=d["overtight_mutation_rejected"],
    )
    assert recomputed == "VERIFIED_PASS"
    assert d["grade"] == "VERIFIED_PASS"

    p55 = parse_and_verify_dyadic_bound(seam["seam_k55_pure_lb"], "lower", "p55")
    p56 = parse_and_verify_dyadic_bound(seam["seam_k56_pure_lb"], "lower", "p56")
    o55 = parse_and_verify_dyadic_bound(seam["seam_k55_ortho_lb"], "lower", "o55")
    o56 = parse_and_verify_dyadic_bound(seam["seam_k56_ortho_lb"], "lower", "o56")
    assert Q(0) < p55 <= EXACT_K55_PURE_MIN_UB and p56 > Q(0)
    assert Q(0) < o55 <= EXACT_K55_ORTHO_MIN_UB and o56 > Q(0)

    # Check every extra dyadic bound inside each channel
    for fname, beta in REQUIRED_CHANNELS:
        ch = d["channels"][f"{fname}__beta_{beta}"]
        assert parse_and_verify_dyadic_bound(ch["rho_max_ub"], "upper", "rho") > 0
        assert parse_and_verify_dyadic_bound(ch["tail_fac_lb"], "lower", "tf") > 0
        assert parse_and_verify_dyadic_bound(ch["min_J_reg1_lb"], "lower", "r1") > 0
        assert parse_and_verify_dyadic_bound(ch["min_Om3J_reg2_lb"], "lower", "r2") > 0
        assert ch["rep1_rep2_seam_overlap_verified"] is True


def test_g2_artifact_grades_verified_pass_and_a5_intake_contract() -> None:
    d = _load_json(G2_JSON)
    assert d["unit"] == "G2_flatspace_bmax_corridor"
    recomputed = grade_g2_bmax_corridor(
        a_eff_pure_lb=d["a_eff_pure_lb"],
        a_eff_ortho_lb=d["a_eff_ortho_lb"],
        schemes=d["schemes"],
        j0_4_counterexample_verified=d["j0_4_counterexample_verified"],
        coord_factor_exact_one_verified=d["coord_factor_exact_one_verified"],
    )
    assert recomputed == "VERIFIED_PASS"
    assert d["grade"] == "VERIFIED_PASS"

    # Low-b_tilde uniform positivity closure (0 gaps on b_tilde <= 4005)
    tc = d["tail_crossover"]
    assert tc["low_btilde_max_om_strictly_lt_2100"] is True
    assert tc["low_btilde_all_channels_clear_delta_ir_1e6"] is True
    d_ir_1e6 = exact_delta_ir(EXPECTED_MIR_OVER_M["1e-6"])
    for fname, beta in REQUIRED_CHANNELS:
        key = f"{fname}__beta_{beta}"
        fl_q = parse_and_verify_dyadic_bound(tc["low_btilde_floors"][key]["g_over_x3_floor_lb"], "lower", key)
        assert fl_q > d_ir_1e6

    # @pumice #4259 / @lumen #4266: exact Mb <= B - 1 raw cutoff and A5 intake safety
    intake = d["a5_pinned_pending_channel_intake"]
    assert intake["slot"] == "hpsi_u1_ir_control"
    for sc in REQUIRED_MIR_SCHEMES:
        row = d["schemes"][sc]
        b_bind = row["b_tilde_max_binding"]
        assert b_bind == min(row["b_tilde_max_pure"], row["b_tilde_max_ortho"])
        assert row["b_raw_Mb_max_binding"] == b_bind - 1
        assert intake["b_tilde_max_binding"][sc] == str(b_bind)
        assert intake["b_raw_Mb_max_binding"][sc] == str(b_bind - 1)
        assert g12.A5_RESCALE_FACTOR_EXACT * b_bind <= b_bind - 1
        assert b_bind > g12.A5_BINDING_R2_BTILDE[sc]
        assert row["b_raw_Mb_max_binding"] > g12.A5_BINDING_R2_BTILDE[sc]
        assert Q(b_bind) * EXPECTED_MIR_OVER_M[sc] < Q(1, 20)


def test_g1_g2_live_tamper_mutations_fail_closed() -> None:
    d1 = _load_json(G1_JSON)
    # Tamper 1: 1-ULP inward display_float on box_min_lb must raise ValueError
    bad1 = copy.deepcopy(d1)
    ch0 = bad1["channels"]["pure_positive_alpha_7_10__beta_3"]
    ch0["box_min_lb"]["display_float"] = math.nextafter(ch0["box_min_lb"]["display_float"], math.inf)
    with pytest.raises(ValueError, match="inward"):
        grade_g1_allspin(
            channels=bad1["channels"],
            seam_k55_pure_lb=bad1["seam_k55_to_k56"]["seam_k55_pure_lb"],
            seam_k56_pure_lb=bad1["seam_k55_to_k56"]["seam_k56_pure_lb"],
            seam_k55_ortho_lb=bad1["seam_k55_to_k56"]["seam_k55_ortho_lb"],
            seam_k56_ortho_lb=bad1["seam_k55_to_k56"]["seam_k56_ortho_lb"],
            overtight_mutation_rejected=bad1["overtight_mutation_rejected"],
        )

    # Tamper 2: integer-cube ceiling inflation (+1) and deflation (-1) must FAIL G2
    d2 = _load_json(G2_JSON)
    for delta in (+1, -1):
        bad2 = copy.deepcopy(d2)
        bad2["schemes"]["1e-6"]["b_tilde_max_pure"] += delta
        assert (
            grade_g2_bmax_corridor(
                a_eff_pure_lb=bad2["a_eff_pure_lb"],
                a_eff_ortho_lb=bad2["a_eff_ortho_lb"],
                schemes=bad2["schemes"],
                j0_4_counterexample_verified=bad2["j0_4_counterexample_verified"],
                coord_factor_exact_one_verified=bad2["coord_factor_exact_one_verified"],
            )
            == "FAIL"
        )


def test_live_rep1_rep2_seam_overlap_all_four_channels() -> None:
    specs = [
        ("pure_positive_alpha_7_10", 3, Q(7, 10), Q(1), Q(0)),
        ("pure_positive_alpha_7_10", 5, Q(7, 10), Q(1), Q(0)),
        ("ortho_c1_free_alpha_3_10", 3, Q(3, 10), Q(56, 29), Q(-1008, 29)),
        ("ortho_c1_free_alpha_3_10", 5, Q(3, 10), Q(56, 29), Q(-1008, 29)),
    ]
    for name, beta, al, a0, a1 in specs:
        ev = g12.ChannelEvaluator(name, beta, al, a0, a1)
        xctx = ev.x_context(Q(3, 4), Q(3, 4))
        p1, _ = ev.eval_rep1_phi_and_dphi(xctx, arb("0.5"), False)
        p2 = ev.eval_rep2_phi_ser(xctx, arb("0.5"), cap=4, nv=16)
        s1, r1, _ = ev.eval_rep1_SR_and_dR(xctx, Q(1, 2), Q(1, 2))
        s2 = p2[2] * 2 + xctx["c0_iv"] * (-arb("0.5").log())
        r2 = p2[3] * 6 - xctx["c0_iv"] / arb("0.5")
        assert p1.overlaps(p2[0])
        assert s1.overlaps(s2)
        assert r1.overlaps(r2)


def test_live_overtight_alpha_4_10_and_j0_4_counterexamples() -> None:
    ov = g12.verify_overtight_ortho_alpha_4_10()
    assert ov["strictly_negative_certified"] is True
    assert parse_and_verify_dyadic_bound(ov["J_5_om9_x1_ub"], "upper", "j9") < 0
    assert parse_and_verify_dyadic_bound(ov["G_5_k6_x1_ub"], "upper", "g56") < 0

    j0 = g12.verify_j0_4_counterexample()
    assert j0["j0_4_strictly_negative"] is True
    assert j0["exact_rational_upper_bound_s8"] == "-39407/99225"
    assert parse_and_verify_dyadic_bound(j0["j0_4_arb_ub"], "upper", "j0") < Q(-39407, 99225)


def test_live_pure_integer_jensen_second_moment_identity() -> None:
    """Verify @pumice #4308 / @lumen #4325 exact second moment E[u^2] = s^2 - beta*(beta - 2)
    and strict inverse-cube transfer sum gamma_r / u_r^3 > s^{-3} for beta in {3, 5}."""
    for beta in (3, 5):
        for kv in (0, 1, 55, 56, 200):
            c: dict[int, Q] = {0: Q(1)}
            for b in range(beta, 0, -1):
                nxt: dict[int, Q] = {}
                for r, v in c.items():
                    m = kv + r
                    nxt[r] = nxt.get(r, Q(0)) + v * Q(m + b, 2 * m + b + 1)
                    nxt[r + 1] = nxt.get(r + 1, Q(0)) + v * Q(m + 1, 2 * m + b + 1)
                c = nxt
            assert sum(c.values()) == Q(1)
            s = 2 * kv + beta + 1
            eu2 = sum(gr * ((2 * (kv + r) + 1) ** 2) for r, gr in c.items())
            assert eu2 == Q(s * s - beta * (beta - 2))
            inv_cube = sum(gr / Q((2 * (kv + r) + 1) ** 3) for r, gr in c.items())
            assert inv_cube > Q(1, s ** 3)
            # Check exact tangent lower bound (1 + 3*beta*(beta-2)/(2*s^2)) * s^{-3}
            tangent_lb = (Q(1) + Q(3 * beta * (beta - 2), 2 * s * s)) / Q(s ** 3)
            assert inv_cube >= tangent_lb


def test_rep1_a1_shifted_tail_majorant_5806() -> None:
    """Verify @pumice #5806 / @helix #5826/#5868 fix: for a1 != 0, every omitted term n >= N_SER
    is strictly dominated by the geometric majorant using ratio_base = max((n0+beta+1)/(n0+1), (n0+beta)/n0)/4."""
    from math import comb

    n0 = g12.N_SER
    for beta in (3, 5):
        al, a0, a1 = Q(3, 10), Q(56, 29), Q(-1008, 29)
        rep1 = g12.build_rep1_exact_polys(beta, al, a0, a1, n_ser=n0)
        ratio_base = max(Q(n0 + beta + 1, n0 + 1), Q(n0 + beta, n0)) * Q(1, 4)
        base_n0 = (
            Q(comb(n0 + beta - 1, n0) + comb(n0 + beta - 2, n0))
            + abs(al * a0) * Q(comb(n0 + beta, n0) + comb(n0 + beta - 1, n0))
            + abs(al * a1) * Q(comb(n0 - 1 + beta, n0 - 1) + comb(n0 - 1 + beta - 1, n0 - 1))
        )
        # Verify individual shifted terms n = n0..n0+15 satisfy exact term <= base_n0 * (ratio_base*4)^(n-n0)
        for n in range(n0, n0 + 16):
            exact_term = (
                Q(comb(n + beta - 1, n) + comb(n + beta - 2, n))
                + abs(al * a0) * Q(comb(n + beta, n) + comb(n + beta - 1, n))
                + abs(al * a1) * Q(comb(n - 1 + beta, n - 1) + comb(n - 1 + beta - 1, n - 1))
            )
            majorant = base_n0 * ((ratio_base * 4) ** (n - n0))
            assert exact_term <= majorant, f"Majorant breached at beta={beta}, n={n}"
        assert len(rep1["dtau_tail"]) == 5 and all(float(b) > 0 for b in rep1["dtau_tail"])

