"""Comprehensive Stage E1-E5 verification, 100% scalar-leaf handoff tamper, & frozen-gate immutability tests."""
from __future__ import annotations

import copy
import hashlib
import json
import math
import subprocess
from pathlib import Path
from typing import Any

import pytest

from reproduce import FROZEN_DESIGN_GATE_SHA256, build_handoff_dict, strict_json_load
from verdict import REQUIRED_RAYS, compute_verdict

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS = HERE / "results"
FIGURES = HERE / "figures"


def _iter_scalar_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()):
    """Yield (path_tuple, value) for EVERY scalar leaf (bool, int, float, str, None) in a nested JSON object."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_scalar_leaf_paths(v, prefix + (k,))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            yield from _iter_scalar_leaf_paths(v, prefix + (idx,))
    else:
        yield prefix, obj


def _mutate_at_path(root: Any, path: tuple[Any, ...]) -> Any:
    """Return a deep copy of root with the single scalar leaf at path mutated to a distinct value."""
    out = copy.deepcopy(root)
    cur = out
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if type(val) is bool:
        cur[last] = not val
    elif type(val) is int:
        cur[last] = val + 1
    elif type(val) is float:
        cur[last] = val * 1.0001 + 1e-12 if val != 0.0 else 1e-12
    elif type(val) is str:
        cur[last] = val + "_TAMPERED"
    elif val is None:
        cur[last] = 0
    else:
        raise TypeError(f"Unexpected leaf type {type(val)} at {path}")
    return out


def test_frozen_design_gate_byte_immutable_vs_task0_commit() -> None:
    gate_path = HERE / "design_gate.json"
    actual_sha = hashlib.sha256(gate_path.read_bytes()).hexdigest()
    assert actual_sha == FROZEN_DESIGN_GATE_SHA256
    if (REPO_ROOT / ".git").exists():
        raw_1699 = subprocess.run(
            ["git", "show", "169955e2:exploratory/wave25_XA1_ex2_beta_g2_cert/design_gate.json"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            check=True,
        ).stdout
        assert gate_path.read_bytes() == raw_1699, "design_gate.json diverged from frozen Task 0 commit 169955e2!"


def test_stage_e1_all_six_failure_classes_certified() -> None:
    e1 = strict_json_load(RESULTS / "e1_table2_audit.json")
    s = e1["summary"]
    flag_keys = (
        "all_5_sign_flip_refuted",
        "all_5_psi4_rounding_nonzero",
        "all_5_psi2_ne_mu1",
        "pi_direct_finite_l_neg_witness_after_sign_psi4_fix",
        "three_rays_neg_minusP2_at_x1",
        "two_rays_l2_x1_ig2_negative",
        "ray_7pi8_cinf_negative_witness",
    )
    assert all(s[k] is True for k in flag_keys), f"E1 flags not all True: {s}"
    # Direct finite-l negative witness on pi after sign + psi4 fix
    pi_wit = e1["rays"]["pi"]["extra_witnesses"]["bug3_direct_witness"]
    assert pi_wit["K1_after_sign_and_psi4_fix"] < -5e-7
    # Arb-certified negative C_inf trough on 7pi/8
    cinf_wit = e1["rays"]["7pi/8"]["extra_witnesses"]["bug6_cinf_witness"]
    assert cinf_wit["cinf_upper"] < -1e-11


def test_stage_e2_all_5_rays_unconditionally_certified_and_t4_pass() -> None:
    e2 = strict_json_load(RESULTS / "e2_allspin_certification.json")
    assert e2["L_cut"] == 200
    assert set(e2["rays"].keys()) == set(REQUIRED_RAYS)
    for r in REQUIRED_RAYS:
        row = e2["rays"][r]
        assert row["exact_psi2_eq_mu1"] is True
        assert row["exact_psi4_eq_0"] is True
        assert row["strictly_beats_hmrv_c1"] is True
        assert row["c1_eff_upper"] < row["hmrv_table2_c1"]
        assert row["rlow_ig1_certified"] is True
        assert row["rlow_ig2_certified"] is True
        assert row["t2_ig1_certified"] is True
        assert row["t2_ig2_certified"] is True
        assert row["t3_ig1_certified"] is True
        assert row["t3_ig2_certified"] is True
        assert row["T3"]["ig1"]["tail_ge_Bcut"]["discriminant_ratio_4AD_over_B2_at_Bcut"] > 1e6
        assert row["T3"]["ig2"]["tail_ge_Bcut"]["discriminant_ratio_4AD_over_B2_at_Bcut"] > 1e6
    t4 = e2["t4_spotchecks"]
    assert t4["spotcheck_count"] >= 25
    assert t4["all_spotchecks_above_certified_lb"] is True
    for s in t4["rows"]:
        assert s["exact_quadrature"] > s["certified_lb"] > 0.0


def test_stage_e3_g3_sm_upgrade_and_outward_rounded_ir_ceilings() -> None:
    e3 = strict_json_load(RESULTS / "e3_g3_sm_upgrade.json")
    assert all(e3["summary_flags"].values()), f"E3 flags failed: {e3['summary_flags']}"
    # Pin cross-check exactness
    assert e3["recomputation_crosscheck"]["g2_SM_lower_rel_err_vs_pinned"] < 1e-13
    assert e3["recomputation_crosscheck"]["beta2_M4_hi_rel_err_vs_pinned"] < 1e-13
    # Primary scale (M = m_e)
    prim = e3["scales"]["M_eq_me_primary"]
    b2_lo, b2_hi = prim["beta2_M4_interval"]
    assert 4.16e-11 < b2_lo < 4.17e-11
    assert 4.84e-11 < b2_hi < 4.85e-11
    n_cons = prim["g3_certified_pi2"]["N_SM_max_conservative_upper"]
    n_tight = prim["g3_certified_pi2"]["N_SM_max_tight_beta_hi_upper"]
    assert 1e48 < n_tight < n_cons < 2e48
    # Sharper pi ray > 2.4x vs Example 1 (28.01)
    cmp_pi = prim["g2_pi_ray_comparison"]
    assert cmp_pi["sharpening_factor_ex1_over_ex2_pi_lb"] > 2.5
    assert cmp_pi["reverse_sign_SM_excluded_at_betaSM"] is True
    # Route-specific outward-rounded IR ceilings at H0/m_e across all 5 rays
    for r in REQUIRED_RAYS:
        ir = e3["g1c_ir_cutoffs_H0_over_me"][r]
        assert ir["both_channels_ir_pass"] is True
        assert ir["min_b_hmrv_max_lb"] > 1e24
        assert ir["min_nu_all_x_ceiling_lb"] > 1e24
        for ch in ("ig1", "ig2"):
            c = ir["channels"][ch]
            assert c["t2_survives_all_l_to_infinity"] is True
            assert c["delta_IR_total_at_b_tilde_max_ub"] < c["certified_floor_at_b_tilde_max_lb"]
            # Route-specific factor for x0 = 1/10 is ~0.98268 (strictly distinct from Ex 1's 0.97596 at x0 = 1/8!)
            assert 0.982 < c["rho_coord_route_specific_lb"] < 0.983


def test_stage_e4_lean_pure_init_zero_warnings_and_mutations() -> None:
    e4 = strict_json_load(RESULTS / "lean_status.json")
    assert e4["returncode"] == 0
    assert e4["warnings"] == 0
    assert e4["sorry_count"] == 0
    assert e4["native_decide_count"] == 0
    assert e4["axiom_decl_count"] == 0
    assert e4["imports"] == ["Init"]
    assert e4["theorem_count"] >= 22
    assert e4["mutations_total"] >= 10
    assert e4["mutations_rejected"] == e4["mutations_total"]
    assert e4["allowed_axioms_subset"] is True
    assert set(e4["used_axioms"]).issubset({"Classical.choice", "Quot.sound", "propext"})


def test_stage_e5_figures_exist_and_arial_only() -> None:
    e5 = strict_json_load(RESULTS / "figure_font_audit.json")
    assert e5["all_arial_only_pass"] is True
    for name in ("fig1_table2_forensic_audit", "fig2_certified_g2_beta2_and_g3_species"):
        assert (FIGURES / f"{name}.png").exists()
        assert (FIGURES / f"{name}.pdf").exists()
        row = e5["figures"][name]
        assert row["arial_only_pass"] is True
        assert len(row["embedded_fonts"]) >= 1
        assert all("arial" in f.lower() for f in row["embedded_fonts"])


def test_handoff_matches_recomputed_and_100pct_scalar_leaf_tamper_rejected() -> None:
    handoff_path = HERE / "wave25_handoff.json"
    recorded = strict_json_load(handoff_path)
    recomputed = build_handoff_dict()
    assert recorded == recomputed
    assert recorded["verdict"]["overall_verdict"] == "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS"
    assert recorded["scope_disclosure"]["link1_pass_claimed"] is False
    assert recorded["scope_disclosure"]["full_gravitational_consistency_claimed"] is False
    assert recorded["budget"]["remote_spend_usd"] == 0
    assert recorded["budget"]["tracked_compute_runs"] == 0

    # Verify recomputed verdict from verdict_inputs matches recorded verdict identically:
    assert compute_verdict(recorded["verdict_inputs"]) == recorded["verdict"]

    # 100% EVERY-SCALAR-LEAF tamper test: mutating ANY single scalar leaf in wave25_handoff.json
    # MUST break exact equality against recomputed build_handoff_dict()!
    leaves = list(_iter_scalar_leaf_paths(recorded))
    assert len(leaves) >= 150, f"Expected >= 150 scalar leaves in handoff, got {len(leaves)}"
    for path, _val in leaves:
        tampered = _mutate_at_path(recorded, path)
        assert tampered != recomputed, f"Tampering leaf {path} was not detected!"
    # Also verify no NaN/Inf floats anywhere in handoff:
    for path, val in leaves:
        if type(val) is float:
            assert math.isfinite(val), f"Non-finite float at {path}: {val}"


def test_krypton_3552_result_to_verdict_binding_regressions() -> None:
    """Live regression tests closing BOTH @krypton #3552 binding findings (zero bool coercion + E3 replay)."""
    from reproduce import _validate_e2_binding, _validate_e3_deterministic_replay

    gate = strict_json_load(HERE / "design_gate.json")
    e2 = strict_json_load(RESULTS / "e2_allspin_certification.json")
    e3 = strict_json_load(RESULTS / "e3_g3_sm_upgrade.json")
    loaded_inputs = {
        fname: strict_json_load(HERE / "inputs" / fname)
        for fname in gate["pinned_sm_inputs"]
    }

    # Control: untouched artifacts pass strict binding
    _validate_e2_binding(gate, e2)
    _validate_e3_deterministic_replay(gate, e2, e3, loaded_inputs)

    # Finding #1 (@krypton #3552): zeroing E3 primary conservative N_SM_max in BOTH headline and nested
    # with summary_flags left True MUST fail closed!
    e3_zero = copy.deepcopy(e3)
    g3p = e3_zero["scales"]["M_eq_me_primary"]["g3_certified_pi2"]
    d_zero = {"man": "0", "exp": 0, "direction": "up", "float_outward": 0.0}
    g3p["N_SM_max_conservative_upper"] = 0.0
    g3p["N_SM_max_conservative_upper_dyadic"] = d_zero
    g3p["species_bounds"]["conservative_g2_total_beta_lo"]["N_SM_max_upper"] = 0.0
    g3p["species_bounds"]["conservative_g2_total_beta_lo"]["N_SM_max_upper_dyadic"] = d_zero
    with pytest.raises(ValueError, match="Deterministic replay mismatch"):
        _validate_e3_deterministic_replay(gate, e2, e3_zero, loaded_inputs)

    # Finding #2 (@krypton #3552): replacing E2 pi/2.t3_ig1_certified with string "false" MUST raise ValueError!
    e2_str = copy.deepcopy(e2)
    e2_str["rays"]["pi/2"]["t3_ig1_certified"] = "false"
    with pytest.raises(ValueError, match="Expected native bool"):
        _validate_e2_binding(gate, e2_str)

    # Also test string "false" inside nested T3 block:
    e2_str2 = copy.deepcopy(e2)
    e2_str2["rays"]["pi/2"]["T3"]["ig1"]["certified"] = "false"
    with pytest.raises(ValueError, match="Expected native bool"):
        _validate_e2_binding(gate, e2_str2)


def _dyadic_from_scaled_float(val: float, direction: str) -> dict[str, Any]:
    """Construct a valid directed dyadic dict from an exact binary64 float for tamper-control tests."""
    from fractions import Fraction as Q

    if val == 0.0:
        return {"man": "0", "exp": 0, "direction": direction, "float_outward": 0.0}
    m, e = math.frexp(val)
    man = int(round(m * (1 << 53)))
    exp = e - 53
    q = Q(man) * (Q(2) ** exp) if exp >= 0 else Q(man, 1 << (-exp))
    f = float(q)
    if direction == "up":
        while Q(f) < q or Q(repr(f)) < q:
            f = math.nextafter(f, math.inf)
    else:
        while Q(f) > q or Q(repr(f)) > q:
            f = math.nextafter(f, -math.inf)
    return {"man": str(man), "exp": exp, "direction": direction, "float_outward": f}


def test_d07_f01_f02_f07_remediated_constants_and_handoff_exports() -> None:
    """Verify D07 fixes F01/F02 (true channel-ODE LG constants, K_tot << 185), F07 (Bug #2 >> print rounding), & handoff exports."""
    e1 = strict_json_load(RESULTS / "e1_table2_audit.json")
    e2 = strict_json_load(RESULTS / "e2_allspin_certification.json")
    handoff = strict_json_load(HERE / "wave25_handoff.json")

    # F07: Bug #2 psi4 drift strictly exceeds verbatim print-rounding bound by 11.6x - 841.4x on all 5/5 rays
    ratios = [e1["rays"][r]["bug2_psi4_rounding"]["psi4_over_print_rounding_bound"] for r in REQUIRED_RAYS]
    assert all(e1["rays"][r]["bug2_psi4_rounding"]["exceeds_print_rounding_bound"] is True for r in REQUIRED_RAYS)
    assert min(ratios) > 11.6 and max(ratios) > 840.0

    # F01 & F02: True M_r_over_u_ub >= exact r/u(0) (7/240, 3367/240) and K_tot_ub <= 28.0 << 185 across all 10 channels
    for r in REQUIRED_RAYS:
        k1 = e2["rays"][r]["T3"]["ig1"]["K4_and_growth"]
        k2 = e2["rays"][r]["T3"]["ig2"]["K4_and_growth"]
        assert k1["M_r_over_u_ub"] >= 7.0 / 240.0 and k1["M_r_over_u_ub"] < 0.035
        assert k2["M_r_over_u_ub"] >= 3367.0 / 240.0 and k2["M_r_over_u_ub"] < 16.3
        assert 0.0 < k1["K_tot_ub"] < 28.0 and 0.0 < k2["K_tot_ub"] < 28.0

    # F03 & F06: Handoff explicitly exposes C_J1, exact partition endpoints, per-channel K_tot & components, and dyadics
    hm = handoff["headline_metrics"]
    assert hm["e2_certified_C_J1_ub"] > 0.8384
    assert hm["e2_partition"] == {
        "L_cut": 200,
        "ell_min": {"ig1": 202, "ig2": 201},
        "ell_parity": {"ig1": "even", "ig2": "all"},
        "x0_t2_t3_split": "1/10",
        "t3_b_bands": [[0, 18], [18, 500], [500, "inf"]],
        "B_cut": 500,
    }
    for r in REQUIRED_RAYS:
        for ch in ("ig1", "ig2"):
            tc = hm["e2_rays"][r]["t3_channels"][ch]
            assert tc["K_tot_ub"] < tc["K_tot_margin_lb"]
            assert tc["K_tot_ub"] >= tc["K_LG_ub"] + tc["K_Phi_ub"] + tc["K_Psi_ub"] - 1e-12


def test_d07_f03_f05_f06_all_audit_tamper_controls_rejected() -> None:
    """Live regression tests closing ALL 15 @cipher b41d2f50 & peer tamper controls (#5404/#5426/#5437/#5440/#5447/#5456/#5462/P5b/#3625)."""
    from reproduce import _validate_e2_binding, _validate_e3_deterministic_replay

    gate = strict_json_load(HERE / "design_gate.json")
    e2 = strict_json_load(RESULTS / "e2_allspin_certification.json")
    e3 = strict_json_load(RESULTS / "e3_g3_sm_upgrade.json")
    loaded_inputs = {
        fname: strict_json_load(HERE / "inputs" / fname)
        for fname in gate["pinned_sm_inputs"]
    }

    # 1. P5b: certified_C_J1_ub = 0.1
    m = copy.deepcopy(e2)
    d01 = _dyadic_from_scaled_float(0.1, "up")
    m["certified_C_J1_ub"] = d01["float_outward"]
    m["certified_C_J1_ub_dyadic"] = d01
    with pytest.raises(ValueError, match="certified_C_J1_ub"):
        _validate_e2_binding(gate, m)

    # 2. #5426(a): K_tot_ub = 0
    m = copy.deepcopy(e2)
    d0 = _dyadic_from_scaled_float(0.0, "up")
    m["rays"]["pi/2"]["T3"]["ig1"]["K4_and_growth"]["K_tot_ub"] = 0.0
    m["rays"]["pi/2"]["T3"]["ig1"]["K4_and_growth"]["K_tot_ub_dyadic"] = d0
    with pytest.raises(ValueError, match="K_tot_ub"):
        _validate_e2_binding(gate, m)

    # 3. #5426(b): K4_and_growth deleted
    m = copy.deepcopy(e2)
    del m["rays"]["pi/2"]["T3"]["ig1"]["K4_and_growth"]
    with pytest.raises(ValueError, match="missing K4_and_growth"):
        _validate_e2_binding(gate, m)

    # 4. K_tot_ub >= available margin at B_cut
    m = copy.deepcopy(e2)
    dbig = _dyadic_from_scaled_float(1e9, "up")
    m["rays"]["pi/2"]["T3"]["ig1"]["K4_and_growth"]["K_tot_ub"] = dbig["float_outward"]
    m["rays"]["pi/2"]["T3"]["ig1"]["K4_and_growth"]["K_tot_ub_dyadic"] = dbig
    with pytest.raises(ValueError, match="available margin"):
        _validate_e2_binding(gate, m)

    # 5. #5440: B_cut 500 -> 501 in tail_ge_Bcut
    m = copy.deepcopy(e2)
    m["rays"]["pi/2"]["T3"]["ig1"]["tail_ge_Bcut"]["B_cut"] = 501
    with pytest.raises(ValueError, match="B_cut join mismatch"):
        _validate_e2_binding(gate, m)

    # 6. #5456(a): B_cut 500 -> 1000 in tail_ge_Bcut
    m = copy.deepcopy(e2)
    m["rays"]["pi/2"]["T3"]["ig1"]["tail_ge_Bcut"]["B_cut"] = 1000
    with pytest.raises(ValueError, match="B_cut join mismatch"):
        _validate_e2_binding(gate, m)

    # 7. #5456(b): simultaneous B_cut = b_hi = 1000 across all channels without recomputing tail formula
    m = copy.deepcopy(e2)
    for r in REQUIRED_RAYS:
        for ch in ("ig1", "ig2"):
            m["rays"][r]["T3"][ch]["B_cut"] = 1000
            m["rays"][r]["T3"][ch]["finite_18_Bcut"]["b_hi"] = 1000
            m["rays"][r]["T3"][ch]["tail_ge_Bcut"]["B_cut"] = 1000
    with pytest.raises(ValueError, match="drifted from B_cut=1000"):
        _validate_e2_binding(gate, m)

    # 8. #5447: x0 1/10 -> 1/5
    m = copy.deepcopy(e2)
    m["rays"]["pi/2"]["T2"]["x0_ig1"] = "1/5"
    with pytest.raises(ValueError, match="x0 split mismatch"):
        _validate_e2_binding(gate, m)
    m = copy.deepcopy(e2)
    m["rays"]["pi/2"]["T3"]["ig1"]["x0"] = "1/5"
    with pytest.raises(ValueError, match="mismatches T2 x0"):
        _validate_e2_binding(gate, m)

    # 9 & 10. #5462: L_cut 200 -> 199 or True
    m = copy.deepcopy(e2)
    m["L_cut"] = 199
    with pytest.raises(ValueError, match="L_cut"):
        _validate_e2_binding(gate, m)
    m = copy.deepcopy(e2)
    m["L_cut"] = True
    with pytest.raises(ValueError, match="Expected native int"):
        _validate_e2_binding(gate, m)

    # 11. P5b: tail_ge_Bcut.c0_eff_quadratic_lb * 10 on pi
    m = copy.deepcopy(e2)
    tl = m["rays"]["pi"]["T3"]["ig1"]["tail_ge_Bcut"]
    d10 = _dyadic_from_scaled_float(tl["c0_eff_quadratic_lb"] * 10.0, "down")
    tl["c0_eff_quadratic_lb"] = d10["float_outward"]
    tl["c0_eff_quadratic_lb_dyadic"] = d10
    with pytest.raises(ValueError, match="c0_eff_quadratic_lb"):
        _validate_e2_binding(gate, m)

    # 12. F05: E3 c0_eff_quadratic_lb_from_e2 decoupled from E2
    m3 = copy.deepcopy(e3)
    c_pi = m3["g1c_ir_cutoffs_H0_over_me"]["pi"]["channels"]["ig1"]
    d10 = _dyadic_from_scaled_float(c_pi["c0_eff_quadratic_lb_from_e2"] * 10.0, "down")
    c_pi["c0_eff_quadratic_lb_from_e2"] = d10["float_outward"]
    c_pi["c0_eff_quadratic_lb_from_e2_dyadic"] = d10
    with pytest.raises(ValueError, match="mismatches E2 tail floor"):
        _validate_e3_deterministic_replay(gate, e2, m3, loaded_inputs)

    # 13. #5404: doubling pi b_hmrv_max_lb & nu_all_x_ceiling_lb
    m3 = copy.deepcopy(e3)
    ir_pi = m3["g1c_ir_cutoffs_H0_over_me"]["pi"]
    for ch in ("ig1", "ig2"):
        c = ir_pi["channels"][ch]
        d_bh = _dyadic_from_scaled_float(c["b_hmrv_max_lb"] * 2.0, "down")
        d_nu = _dyadic_from_scaled_float(c["nu_all_x_ceiling_lb"] * 2.0, "down")
        c["b_hmrv_max_lb"], c["b_hmrv_max_lb_dyadic"] = d_bh["float_outward"], d_bh
        c["nu_all_x_ceiling_lb"], c["nu_all_x_ceiling_lb_dyadic"] = d_nu["float_outward"], d_nu
    with pytest.raises(ValueError, match="b_hmrv_max_lb.*exceeds rho"):
        _validate_e3_deterministic_replay(gate, e2, m3, loaded_inputs)

    # 14a. #5437(a): doubling pi b_tilde_max_lb (along with b_hmrv & nu) caught immediately by exact I_0 replay!
    m3 = copy.deepcopy(e3)
    c = m3["g1c_ir_cutoffs_H0_over_me"]["pi"]["channels"]["ig1"]
    d_bt = _dyadic_from_scaled_float(c["b_tilde_max_lb"] * 2.0, "down")
    d_bh = _dyadic_from_scaled_float(c["b_hmrv_max_lb"] * 2.0, "down")
    d_nu = _dyadic_from_scaled_float(c["nu_all_x_ceiling_lb"] * 2.0, "down")
    c["b_tilde_max_lb"], c["b_tilde_max_lb_dyadic"] = d_bt["float_outward"], d_bt
    c["b_hmrv_max_lb"], c["b_hmrv_max_lb_dyadic"] = d_bh["float_outward"], d_bh
    c["nu_all_x_ceiling_lb"], c["nu_all_x_ceiling_lb_dyadic"] = d_nu["float_outward"], d_nu
    with pytest.raises(ValueError, match="i0_term_at_b_tilde_max_ub below exact bound"):
        _validate_e3_deterministic_replay(gate, e2, m3, loaded_inputs)

    # 14b. #5437(b): even if an attacker ALSO recomputes i0_term, delta_IR_total, and floor at 2*b_tilde,
    # the IR truncation inequality delta_IR < c0_eff / (2*b_tilde)^3 fails closed!
    m3 = copy.deepcopy(e3)
    c = m3["g1c_ir_cutoffs_H0_over_me"]["pi"]["channels"]["ig1"]
    d_bt = _dyadic_from_scaled_float(c["b_tilde_max_lb"] * 2.0, "down")
    d_bh = _dyadic_from_scaled_float(c["b_hmrv_max_lb"] * 2.0, "down")
    d_nu = _dyadic_from_scaled_float(c["nu_all_x_ceiling_lb"] * 2.0, "down")
    d_i0 = _dyadic_from_scaled_float(c["i0_term_at_b_tilde_max_ub"] * 20.0, "up")
    d_dt = _dyadic_from_scaled_float(c["delta_IR_graviton_ub"] + d_i0["float_outward"], "up")
    d_fl = _dyadic_from_scaled_float(c["certified_floor_at_b_tilde_max_lb"] / 9.0, "down")
    c["b_tilde_max_lb"], c["b_tilde_max_lb_dyadic"] = d_bt["float_outward"], d_bt
    c["b_hmrv_max_lb"], c["b_hmrv_max_lb_dyadic"] = d_bh["float_outward"], d_bh
    c["nu_all_x_ceiling_lb"], c["nu_all_x_ceiling_lb_dyadic"] = d_nu["float_outward"], d_nu
    c["i0_term_at_b_tilde_max_ub"], c["i0_term_at_b_tilde_max_ub_dyadic"] = d_i0["float_outward"], d_i0
    c["delta_IR_total_at_b_tilde_max_ub"], c["delta_IR_total_at_b_tilde_max_ub_dyadic"] = d_dt["float_outward"], d_dt
    c["certified_floor_at_b_tilde_max_lb"], c["certified_floor_at_b_tilde_max_lb_dyadic"] = d_fl["float_outward"], d_fl
    with pytest.raises(ValueError, match="IR truncation inequality violated"):
        _validate_e3_deterministic_replay(gate, e2, m3, loaded_inputs)

    # 15. F06 / #3579 / #3625: 1-ULP inward-rounded float_outward rejected immediately!
    m = copy.deepcopy(e2)
    tl2 = m["rays"]["pi/2"]["T3"]["ig2"]["tail_ge_Bcut"]
    f_inward = math.nextafter(tl2["c0_eff_quadratic_lb"], math.inf)
    tl2["c0_eff_quadratic_lb"] = f_inward
    tl2["c0_eff_quadratic_lb_dyadic"]["float_outward"] = f_inward
    with pytest.raises(ValueError, match="Inward-rounded lower float_outward"):
        _validate_e2_binding(gate, m)
