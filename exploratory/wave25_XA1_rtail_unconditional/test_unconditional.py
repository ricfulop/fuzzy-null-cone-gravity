"""Comprehensive verification and 100% scalar-leaf handoff tamper tests for Wave 25 X-A1-Rtail-Unconditional."""
from __future__ import annotations

import copy
import json
import subprocess
from pathlib import Path
from typing import Any

import pytest

from reproduce import GATE_FREEZE_COMMIT, build_handoff_dict, validate_handoff

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS = HERE / "results"
HANDOFF_PATH = HERE / "wave25_handoff.json"


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def test_unconditional_rungs_28p01_to_30_certified_and_28p0033_refuted() -> None:
    d = _load(RESULTS / "rtail_unconditional_results.json")
    assert d["certified_C_J1_sup_sqrt_z_J1_ub"] < 0.85

    # 28.0033 MUST fail closed with strictly negative C_inf witness
    r0 = d["ladder_rungs"]["28.0033"]
    assert r0["certified_negative_witness"] is True
    assert r0["negative_witness"]["cinf_upper"] < 0.0
    assert r0["t3_high_l_small_x_ig1_certified"] is False
    assert r0["t3_high_l_small_x_ig2_certified"] is False

    # ALL FOUR passing rungs {28.01, 28.1, 29, 30} MUST certify ALL of T1, T2, T3 for BOTH Ig1 and Ig2!
    for label in ("28.01", "28.1", "29", "30"):
        r = d["ladder_rungs"][label]
        assert r["certified_negative_witness"] is False
        assert r["t1_low_l_large_m_ig1_certified"] is True
        assert r["t1_low_l_large_m_ig2_certified"] is True
        assert r["t2_high_l_large_x_ig1_certified"] is True
        assert r["t2_high_l_large_x_ig2_certified"] is True
        assert r["t3_high_l_small_x_ig1_certified"] is True
        assert r["t3_high_l_small_x_ig2_certified"] is True
        assert r["T1"]["ig1_certified_lb"] > 0.98
        assert r["T1"]["ig2_certified_lb"] > 0.98
        assert r["T2"]["ig1_min_margin_on_x0_to_1"] > 0.0
        assert r["T2"]["ig2_min_margin_on_x0_to_1"] > 0.0
        assert r["T3"]["tail_cinf_ge_Bcut"]["certified_positive_all_b_ge_Bcut"] is True
        assert r["T3"]["ig1"]["tail_W_ge_Bcut"]["certified_positive_all_b_ge_Bcut"] is True
        assert r["T3"]["ig2"]["tail_W_ge_Bcut"]["certified_positive_all_b_ge_Bcut"] is True


def test_t4_direct_finite_l_spotchecks_and_wigner_unitarity() -> None:
    d = _load(RESULTS / "rtail_unconditional_results.json")
    t4 = d["t4_crosscheck"]
    assert t4["spotcheck_count"] >= 15
    assert t4["all_direct_spotchecks_above_lower_bound"] is True
    assert t4["c1_28p0033_negative_control_detected"] is True
    assert t4["max_wigner_d_2_minus2_sampled"] <= 1.0 + 1e-12
    for row in t4["spotchecks"]:
        assert row["exact_exceeds_lb_and_lb_pos"] is True
        assert row["exact_quadrature"] > row["certified_analytic_lb"] > 0.0


def test_t5_lean_23_theorems_and_10_live_mutations() -> None:
    lean = _load(RESULTS / "lean_status.json")
    assert lean["returncode"] == 0
    assert lean["imports"] == ["Init"]
    assert lean["warnings"] == 0
    assert lean["sorry_count"] == 0
    assert lean["native_decide_count"] == 0
    assert lean["theorem_count"] >= 23
    assert lean["axioms_subset_allowed"] is True
    assert lean["mutations_total"] >= 10
    assert lean["mutations_rejected"] == lean["mutations_total"]
    for m in lean["mutations"]:
        assert m["rejected"] is True and m["returncode"] != 0


def test_continuum_28p0034_to_30_quadratic_discriminant_certified() -> None:
    c = _load(RESULTS / "continuum_28p0034_to_30.json")
    assert c["endpoint_28p0034_unconditional_certified"] is True
    assert c["endpoint_30_unconditional_certified"] is True
    assert c["continuum_28p0034_to_30_certified_all_l_all_m"] is True
    assert c["gap_above_c1_crit"] < 1e-4
    t3 = c["endpoint_28p0034_details"]["T3"]
    assert t3["ig1"]["certified"] is True
    assert t3["ig2"]["certified"] is True
    assert t3["ig2"]["finite_18_Bcut"]["min_disc_ratio_4AD_over_B2"] > 1e5
    assert t3["ig2"]["tail_quadratic_ge_Bcut"]["discriminant_ratio_4AD_over_B2"] > 1e9
    for ch in ("ig1", "ig2"):
        for band in ("finite_0_18", "finite_18_Bcut"):
            assert t3[ch][band]["min_full_expr_lb"] > 0.0
            assert t3[ch][band]["min_full_expr_lb"] <= t3[ch][band]["min_cinf_lb"]
    spots = c["direct_quadrature_spotchecks_28p0034"]
    assert len(spots) == 6
    assert all(s["strictly_positive"] and s["exact_quadrature"] > 0.0 for s in spots)


def test_p4_seam_equivalence_and_g1c_all_spin_ir_scheme() -> None:
    g = _load(RESULTS / "g1c_ir_and_seam.json")
    c = _load(RESULTS / "continuum_28p0034_to_30.json")
    s = g["seam_equivalence"]
    assert s["phi_coeffs_exact_match"] is True
    assert s["q1_at_x0_equals_1_all_checked"] is True
    assert s["q1_seam_exact_match"] is True
    assert s["q2_all_bracketed_by_p4_Q2cert_and_U"] is True
    assert s["max_wigner_d_2_2_sampled"] <= 1.0 + 1e-12

    g28 = g["g1c_all_spin_ir_scheme"]["28.01"]
    assert g28["tail_B_strictly_positive_both_channels"] is True
    s28 = g28["sensitivities"]
    assert s28["H0_over_me"]["b_max_exceeds_B_cut"] is True
    assert s28["H0_over_me"]["certified_b_max_heavy_side"] > 8.0e24
    assert s28["H0_over_me"]["certified_all_x_spin_ceiling_nu"] > 2.5e43
    assert s28["1e-10"]["certified_b_max_heavy_side"] > 7.5e5
    assert s28["1e-6"]["certified_b_max_heavy_side"] > 1.6e3

    # At c1 = 28.0034, verify full-expression finite-spin margin across [0, 18] & [18, 1500] (calcite #1464 fix)
    # and verify eps = 1e-6 fails closed (min_full_expr_lb ~ 4.11e-14 < delta_IR 1.40e-11)!
    g34 = g["g1c_all_spin_ir_scheme"]["28.0034"]
    assert g34["tail_B_strictly_positive_both_channels"] is True
    s34 = g34["sensitivities"]
    t3_34 = c["endpoint_28p0034_details"]["T3"]
    expected_min_34 = min(
        t3_34[ch][band]["min_full_expr_lb"]
        for ch in ("ig1", "ig2")
        for band in ("finite_0_18", "finite_18_Bcut")
    )
    assert s34["H0_over_me"]["min_finite_full_expr_0_Bcut_lb"] <= expected_min_34 + 1e-30
    assert s34["H0_over_me"]["min_finite_full_expr_0_Bcut_lb"] < t3_34["ig2"]["finite_18_Bcut"]["min_cinf_lb"]
    assert s34["H0_over_me"]["b_max_exceeds_B_cut"] is True
    assert s34["1e-10"]["b_max_exceeds_B_cut"] is True
    assert s34["1e-6"]["finite_0_Bcut_clears_delta_IR"] is False
    assert s34["1e-6"]["certified_b_max_heavy_side"] is None


def test_figure_arial_only_and_reproduce_check() -> None:
    audit = _load(RESULTS / "figure_font_audit.json")
    assert audit["arial_only_pass"] is True
    assert len(audit["stripped_base_fonts"]) >= 1
    assert all("Arial" in f for f in audit["stripped_base_fonts"])
    assert (HERE / "figures" / "xa1_rtail_unconditional_summary.png").exists()
    assert (HERE / "figures" / "xa1_rtail_unconditional_summary.pdf").exists()

    handoff = _load(HANDOFF_PATH)
    validate_handoff(handoff)
    assert handoff["verdict_summary"]["overall_verdict"] == "RTAIL_UNCONDITIONAL_CERTIFIED"
    assert handoff["verdict_summary"]["smallest_certified_c1"] == "28.01"
    assert handoff["verdict_summary"]["certified_ladder_rungs"] == ["28.01", "28.1", "29", "30"]
    assert handoff["scope_disclosure"]["link1_pass_claimed"] is False


def test_handoff_every_scalar_leaf_tamper_rejected() -> None:
    base = _load(HANDOFF_PATH)
    expected = build_handoff_dict()
    validate_handoff(base, expected)

    leaves: list[tuple[list[Any], Any]] = []

    def _collect(obj: Any, path: list[Any]) -> None:
        if isinstance(obj, dict):
            for k, v in obj.items():
                _collect(v, path + [k])
        elif isinstance(obj, list):
            for i, v in enumerate(obj):
                _collect(v, path + [i])
        else:
            leaves.append((path, obj))

    _collect(base, [])
    assert len(leaves) >= 40

    for path, val in leaves:
        tampered = copy.deepcopy(base)
        cur = tampered
        for key in path[:-1]:
            cur = cur[key]
        if isinstance(val, bool):
            cur[path[-1]] = not val
        elif isinstance(val, int):
            cur[path[-1]] = val + 1
        elif isinstance(val, float):
            cur[path[-1]] = val + 1.0 if val == 0.0 else val * 1.0001 + 1e-9
        elif isinstance(val, str):
            cur[path[-1]] = val + "_tampered"
        elif val is None:
            cur[path[-1]] = "tampered"
        else:
            raise AssertionError(f"Unexpected leaf type: {type(val)}")
        with pytest.raises(ValueError, match="Handoff integrity mismatch"):
            validate_handoff(tampered, expected)


def test_frozen_gate_untouched_since_freeze_commit() -> None:
    diff = subprocess.run(
        [
            "git", "diff", GATE_FREEZE_COMMIT, "--",
            "exploratory/wave25_XA1_rtail_unconditional/design_gate.json",
            "exploratory/wave25_XA1_rtail_unconditional/verdict.py",
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    assert diff.stdout == "", f"Frozen gate files modified since {GATE_FREEZE_COMMIT}:\n{diff.stdout}"
