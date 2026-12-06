"""End-to-end Unit G4 verification suite for Wave 25 Lane A3g.

Tests:
  1. Strictly read-only reproduce.py --check passes and writes 0 files.
  2. Live every-leaf tamper detection across 100% of leaves in a3g_handoff.json.
  3. Live fail-closed refusal on ALL 8 peer-requested derive-or-equal guards + J_0(4) bracket.
  4. Lightweight live G0 Abel recurrence & Mehler-Dirichlet Fubini spot-check (@swift-quasar #5053).
"""
from __future__ import annotations

import copy
from fractions import Fraction as Q
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

import mpmath as mp
import pytest

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import a3g_g0_identities as g0_mod  # noqa: E402
import reproduce as rep  # noqa: E402
import verdict  # noqa: E402


def _make_dyadic(exact: Q, direction: str) -> dict[str, Any]:
    """Build a valid lossless dyadic dict {man, exp, display_float} for an exact dyadic Fraction."""
    den = exact.denominator
    assert den & (den - 1) == 0, f"Denominator {den} is not a power of 2"
    exp = -(den.bit_length() - 1)
    man = exact.numerator
    f = float(exact)
    if direction == "lower":
        while not (Q(f) <= exact and Q(repr(f)) <= exact):
            f = math.nextafter(f, -math.inf)
    else:
        while not (Q(f) >= exact and Q(repr(f)) >= exact):
            f = math.nextafter(f, math.inf)
    return {"man": str(man), "exp": exp, "display_float": f}


def _collect_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[Any, ...]]:
    if isinstance(obj, dict):
        paths: list[tuple[Any, ...]] = []
        for k in sorted(obj.keys()):
            paths.extend(_collect_leaf_paths(obj[k], prefix + (k,)))
        return paths
    if isinstance(obj, list):
        paths = []
        for i, item in enumerate(obj):
            paths.extend(_collect_leaf_paths(item, prefix + (i,)))
        return paths
    return [prefix]


def _mutate_at_path(doc: Any, path: tuple[Any, ...]) -> Any:
    mut = copy.deepcopy(doc)
    cur = mut
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if type(val) is bool:
        cur[last] = not val
    elif type(val) is int:
        cur[last] = val + 1
    elif type(val) is float:
        cur[last] = val + 1.0 if val == 0.0 else val * 1.01
    elif type(val) is str:
        cur[last] = val + "_tampered"
    else:
        cur[last] = "tampered"
    return mut


def _copy_lane(tmp_path: Path) -> Path:
    dst = tmp_path / "a3g_copy"
    shutil.copytree(
        LANE_DIR,
        dst,
        ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"),
    )
    return dst


def test_readonly_reproduce_check_passes_and_writes_zero_files() -> None:
    def _snapshot(root: Path) -> dict[str, tuple[int, str]]:
        snap: dict[str, tuple[int, str]] = {}
        for p in sorted(root.rglob("*")):
            if p.is_dir() or "__pycache__" in p.parts or ".pytest_cache" in p.parts:
                continue
            rel = str(p.relative_to(root))
            snap[rel] = (p.stat().st_size, rep.sha256_file(p))
        return snap

    before = _snapshot(LANE_DIR)
    res = subprocess.run(
        [sys.executable, "-B", str(LANE_DIR / "reproduce.py"), "--check"],
        capture_output=True,
        text=True,
        check=False,
        timeout=60,
    )
    assert res.returncode == 0, f"reproduce.py --check failed: stdout={res.stdout}\nstderr={res.stderr}"
    assert "A3G REPRODUCE CHECK PASS" in res.stdout
    after = _snapshot(LANE_DIR)
    assert before == after, "reproduce.py --check modified or created files!"

    verified = rep.run_check(LANE_DIR)
    assert verified["overall_verdict"] == "A3G_CERTIFIED_ALLSPIN_BMAX"
    assert verified["link1_full_pass_granted"] is False
    assert all(g == "VERIFIED_PASS" for g in verified["unit_grades"].values())


def test_every_leaf_tamper_on_a3g_handoff_json(tmp_path: Path) -> None:
    """Mutate EVERY SINGLE LEAF of a3g_handoff.json and verify fail-closed refusal."""
    lane_copy = _copy_lane(tmp_path)
    handoff_path = lane_copy / "a3g_handoff.json"
    orig = rep.load_strict_json(handoff_path)
    rebuilt = rep.build_handoff_payload(lane_copy)
    assert orig == rebuilt

    leaves = _collect_leaf_paths(orig)
    assert len(leaves) >= 100, f"Expected >= 100 leaves in a3g_handoff.json, got {len(leaves)}"

    # Verify live reproduce.run_check rejects mutated on-disk handoff across every top-level section
    seen_sections: set[str] = set()
    for path in leaves:
        mut = _mutate_at_path(orig, path)
        handoff_path.write_text(json.dumps(mut, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        # Full on-disk reload + strict comparison on EVERY leaf
        loaded = rep.load_strict_json(handoff_path)
        assert loaded != rebuilt, f"Leaf tamper undetected at {path}"
        top = str(path[0])
        if top not in seen_sections:
            seen_sections.add(top)
            with pytest.raises(ValueError, match="does not match"):
                rep.run_check(lane_copy)

    # Restore clean handoff and verify run_check passes again
    handoff_path.write_text(json.dumps(orig, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    assert rep.run_check(lane_copy)["overall_verdict"] == "A3G_CERTIFIED_ALLSPIN_BMAX"
    assert len(seen_sections) == len(orig)


def test_all_eight_peer_guards_fail_closed_on_live_tamper() -> None:
    """Verify every one of the 8 peer-requested derive-or-equal guards fails closed on tamper."""
    gate = rep.load_strict_json(LANE_DIR / "design_gate.json")
    g0 = rep.load_strict_json(LANE_DIR / "results" / "g0_identities.json")
    g1 = rep.load_strict_json(LANE_DIR / "results" / "g1_allspin_cert.json")
    g2 = rep.load_strict_json(LANE_DIR / "results" / "g2_bmax_corridor.json")
    g3 = rep.load_strict_json(LANE_DIR / "results" / "g3_lean.json")

    # Baseline passes
    assert rep.verify_all_eight_peer_guards(gate, g0, g1, g2, g3)["all_eight_peer_guards_verified"] is True

    # Guard 1a (#5468/#5519): raw cutoff 16811 -> 16812
    g2_bad = copy.deepcopy(g2)
    g2_bad["schemes"]["1e-6"]["b_raw_Mb_max_binding"] = 16812
    with pytest.raises(ValueError, match="Guard 1"):
        rep.verify_all_eight_peer_guards(gate, g0, g1, g2_bad, g3)

    # Guard 1b: b_tilde_max_binding 16812 -> 18634
    g2_bad = copy.deepcopy(g2)
    g2_bad["schemes"]["1e-6"]["b_tilde_max_binding"] = 18634
    with pytest.raises(ValueError, match="Guard 1"):
        rep.verify_all_eight_peer_guards(gate, g0, g1, g2_bad, g3)

    # Guard 1c: intake string tampered
    g2_bad = copy.deepcopy(g2)
    g2_bad["a5_pinned_pending_channel_intake"]["b_raw_Mb_max_binding"]["1e-6"] = "16812"
    with pytest.raises(ValueError, match="Guard 1"):
        rep.verify_all_eight_peer_guards(gate, g0, g1, g2_bad, g3)

    # Guard 2a (#5521/#5534): omega_cut 123 -> 1
    g1_bad = copy.deepcopy(g1)
    g1_bad["channels"]["ortho_c1_free_alpha_3_10__beta_5"]["omega_cut"] = "1"
    with pytest.raises(ValueError, match="Guard 2"):
        rep.verify_all_eight_peer_guards(gate, g0, g1_bad, g2, g3)

    # Guard 2b (#5521/#5534): rho_max_ub inflated 1000x
    g1_bad = copy.deepcopy(g1)
    ch = g1_bad["channels"]["pure_positive_alpha_7_10__beta_3"]
    rho_orig = verdict.parse_and_verify_dyadic_bound(ch["rho_max_ub"], "upper", "rho")
    ch["rho_max_ub"] = _make_dyadic(rho_orig * 1024, "upper")
    with pytest.raises(ValueError, match="Guard 2"):
        rep.verify_all_eight_peer_guards(gate, g0, g1_bad, g2, g3)

    # Guard 2c (#5884/#5889): box_min_lb inflated above min_Om3J_reg2_lb / 28^3
    g1_bad = copy.deepcopy(g1)
    ch = g1_bad["channels"]["pure_positive_alpha_7_10__beta_3"]
    ch["box_min_lb"] = _make_dyadic(Q(1, 2 ** 18), "lower")  # 3.8e-6 > 1.01e-6
    with pytest.raises(ValueError, match="Guard 2"):
        rep.verify_all_eight_peer_guards(gate, g0, g1_bad, g2, g3)

    # Guard 3 (#5563/#5569/#5582): A_eff_pure slightly above G1-derived cap (still < 24/5 = 4.8)
    g2_bad = copy.deepcopy(g2)
    a_inflated = Q(479, 100)  # 4.79 > 4.7524 but < 4.8
    # Convert to dyadic slightly below 4.79 but > 4.76: 4.78125 = 153 / 32
    a_dy = Q(153, 32)
    g2_bad["a_eff_pure_lb"] = _make_dyadic(a_dy, "lower")
    # Update integer cubes so frozen verdict.py would pass, proving Guard 3 catches it!
    for sc in verdict.REQUIRED_MIR_SCHEMES:
        d_ir = verdict.exact_delta_ir(verdict.EXPECTED_MIR_OVER_M[sc])
        num, den = a_dy.numerator * d_ir.denominator, a_dy.denominator * d_ir.numerator
        lo, hi = 0, 1
        while (hi ** 3) * den < num:
            hi *= 2
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if (mid ** 3) * den < num:
                lo = mid
            else:
                hi = mid
        g2_bad["schemes"][sc]["b_tilde_max_pure"] = lo
    with pytest.raises(ValueError, match="Guard 3"):
        rep.verify_all_eight_peer_guards(gate, g0, g1, g2_bad, g3)

    # Guard 4 (#5569/#5577): A_eff_pure * 8 (even with matching cubes) breaches Guard 3/4
    g2_bad = copy.deepcopy(g2)
    a_big = Q(38, 1)  # ~8 * 4.75
    g2_bad["a_eff_pure_lb"] = _make_dyadic(a_big, "lower")
    for sc in verdict.REQUIRED_MIR_SCHEMES:
        d_ir = verdict.exact_delta_ir(verdict.EXPECTED_MIR_OVER_M[sc])
        num, den = a_big.numerator * d_ir.denominator, a_big.denominator * d_ir.numerator
        lo, hi = 0, 1
        while (hi ** 3) * den < num:
            hi *= 2
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if (mid ** 3) * den < num:
                lo = mid
            else:
                hi = mid
        g2_bad["schemes"][sc]["b_tilde_max_pure"] = lo
    with pytest.raises(ValueError, match="Guard [34]"):
        rep.verify_all_eight_peer_guards(gate, g0, g1, g2_bad, g3)

    # Guard 5 (#5705/#5725/#5802): tail_coeff_lb exceeds c0_floor * tail_fac_lb
    g1_bad = copy.deepcopy(g1)
    ch = g1_bad["channels"]["pure_positive_alpha_7_10__beta_3"]
    ch["tail_coeff_lb"] = _make_dyadic(Q(7, 8), "lower")  # 0.875 > 0.770
    with pytest.raises(ValueError, match="Guard 5"):
        rep.verify_all_eight_peer_guards(gate, g0, g1_bad, g2, g3)

    # Guard 6 (#5909/#5912): seam_k56_pure_lb doubled
    g1_bad = copy.deepcopy(g1)
    s56 = verdict.parse_and_verify_dyadic_bound(g1_bad["seam_k55_to_k56"]["seam_k56_pure_lb"], "lower", "s56")
    g1_bad["seam_k55_to_k56"]["seam_k56_pure_lb"] = _make_dyadic(s56 * 2, "lower")
    with pytest.raises(ValueError, match="Guard 6"):
        rep.verify_all_eight_peer_guards(gate, g0, g1_bad, g2, g3)

    # Guard 7a & 7b & 7c (#5919/#5925): tail_crossover constants & low_btilde_floor breach
    g2_bad = copy.deepcopy(g2)
    g2_bad["tail_crossover"]["b_tilde_tail"] = "1"
    with pytest.raises(ValueError, match="Guard 7"):
        rep.verify_all_eight_peer_guards(gate, g0, g1, g2_bad, g3)

    g2_bad = copy.deepcopy(g2)
    g2_bad["tail_crossover"]["omega_low_max"] = "100"
    with pytest.raises(ValueError, match="Guard 7"):
        rep.verify_all_eight_peer_guards(gate, g0, g1, g2_bad, g3)

    g2_bad = copy.deepcopy(g2)
    fl_orig = verdict.parse_and_verify_dyadic_bound(
        g2_bad["tail_crossover"]["low_btilde_floors"]["pure_positive_alpha_7_10__beta_5"]["g_over_x3_floor_lb"],
        "lower",
        "fl",
    )
    g2_bad["tail_crossover"]["low_btilde_floors"]["pure_positive_alpha_7_10__beta_5"]["g_over_x3_floor_lb"] = (
        _make_dyadic(fl_orig * 2, "lower")
    )
    with pytest.raises(ValueError, match="Guard 7"):
        rep.verify_all_eight_peer_guards(gate, g0, g1, g2_bad, g3)

    # Guard 8 (#6151/#6155): positive overtight dyadic while keeping overtight_mutation_rejected=True
    g1_bad = copy.deepcopy(g1)
    j_orig = verdict.parse_and_verify_dyadic_bound(
        g1_bad["overtight_negative_control"]["J_5_om9_x1_ub"], "upper", "j"
    )
    g1_bad["overtight_negative_control"]["J_5_om9_x1_ub"] = _make_dyadic(-j_orig, "upper")
    with pytest.raises(ValueError, match="Guard 8"):
        rep.verify_all_eight_peer_guards(gate, g0, g1_bad, g2, g3)

    # Companion J_0(4) tamper
    g2_bad = copy.deepcopy(g2)
    g2_bad["j0_4_counterexample"]["j0_4_arb_ub"] = _make_dyadic(Q(-1, 128), "upper")  # -0.0078 > -39407/99225
    with pytest.raises(ValueError, match="J_0\\(4\\)"):
        rep.verify_all_eight_peer_guards(gate, g0, g1, g2_bad, g3)


def test_g0_live_abel_and_mehler_fubini_spot_check_5053() -> None:
    """Lightweight live G0 spot-check (@swift-quasar #5053): independently verify 2-term Abel recurrence
    B_m(q) and Mehler-Dirichlet Fubini collapse to < 1e-30 at runtime."""
    mp.mp.dps = 35
    q = mp.mpf("0.21")
    s_max = mp.sqrt(mp.mpf("0.25") - q * q)
    tbl = g0_mod.abel_power_table_mp(6, q)
    for m in (0, 1, 4, 6):
        quad_v = mp.quad(lambda s, mm=m: (q * q + s * s) ** (mp.mpf(mm) / 2), [0, s_max])
        assert abs(tbl[m] - quad_v) / abs(tbl[m]) < mp.mpf("1e-32")

    # Live Mehler-Dirichlet Fubini spot-check for ortho (alpha=3/10, beta=5, l=5, x=0.5)
    x = mp.mpf("0.5")
    beta = 5
    al, a0, a1 = mp.mpf(3) / 10, mp.mpf(56) / 29, mp.mpf(-1008) / 29
    wc = g0_mod._w_poly_coeffs_mp(x, beta, al, a0, a1, n_max=55)
    th0 = 2 * mp.asin(mp.sqrt(x) / 2)
    sx = mp.sqrt(x)
    ell = 5

    def _w_beta(p: mp.mpf) -> mp.mpf:
        u = x * p * p
        return ((1 - 2 * p) ** 4) * (2 - u) / ((1 - u) ** beta) * (1 - al * (a0 + a1 * p * p) * x * x / (1 - u))

    lhs = mp.quad(lambda p: p * _w_beta(p) * mp.legendre(ell, 1 - 2 * x * p * p), [0, mp.mpf("0.5")])
    om = (mp.mpf(ell) + mp.mpf("0.5")) * th0

    def _a_ser(qv: mp.mpf) -> mp.mpf:
        bs = g0_mod.abel_power_table_mp(len(wc) - 1, qv)
        return mp.fsum(c * b for c, b in zip(wc, bs))

    rhs = (th0 / (mp.pi * sx)) * mp.quad(
        lambda tau: mp.cos(om * tau) * _a_ser(mp.sin(th0 * tau / 2) / sx),
        [0, mp.mpf("0.25"), mp.mpf("0.5"), 1],
    )
    assert abs(lhs - rhs) / abs(lhs) < mp.mpf("1e-30")
