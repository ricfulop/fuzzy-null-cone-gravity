"""Fail-closed verdict grader for Wave 25 Lane A1c (Five-Sum-Rule Coupled 2x2 Matrix
Black Hole WGC & RN-WGC All-Spin Continuum Certification).

Hardened from Task 0:
  - Native type checks everywhere: `type(v) is bool`, `type(v) is int`, finite `float`.
  - Exact lossless dyadic validation (`{"man": str, "exp": int, "float_outward": float}`)
    checking BOTH binary64 `Fraction(f)` AND decimal-string `Fraction(repr(f))` lie
    strictly outward of `int(man) * 2**exp`.
  - Exact Lean import list (`imports == ["Init"]`), unique `used_axioms` subset check,
    zero warnings / sorry / native_decide, 100% live mutation rejection.
  - Strict honest-scope guard: fails closed to OBSTRUCTED if `link1_pass_claimed` or
    `link1_full_pass_granted` is ever True.
"""
from __future__ import annotations

import json
import math
import re
from fractions import Fraction
from pathlib import Path
from typing import Any

_INT_STR_RE = re.compile(r"^-?[0-9]+$")
_Q_STR_RE = re.compile(r"^-?[0-9]+(?:/[1-9][0-9]*)?$")


def _is_bool(v: Any) -> bool:
    return type(v) is bool


def _is_int(v: Any) -> bool:
    return type(v) is int


def _is_finite_float(v: Any) -> bool:
    return type(v) is float and math.isfinite(v)


def _is_nonempty_str(v: Any) -> bool:
    return type(v) is str and len(v) > 0


def _parse_exact_q(v: Any) -> Fraction | None:
    if type(v) is not str or not _Q_STR_RE.match(v):
        return None
    try:
        return Fraction(v)
    except Exception:
        return None


def _dyadic_to_fraction(entry: Any) -> tuple[Fraction | None, float | None, str | None]:
    """Validate `{"man": str, "exp": int, "float_outward": float}` strictly."""
    if not isinstance(entry, dict):
        return None, None, "dyadic_not_dict"
    man = entry.get("man")
    exp = entry.get("exp")
    fout = entry.get("float_outward")
    if type(man) is not str or not _INT_STR_RE.match(man):
        return None, None, "dyadic_bad_man"
    if not _is_int(exp) or abs(exp) > 100000:
        return None, None, "dyadic_bad_exp"
    if not _is_finite_float(fout):
        return None, None, "dyadic_bad_float_outward"
    m_int = int(man)
    if exp >= 0:
        q = Fraction(m_int << exp, 1)
    else:
        q = Fraction(m_int, 1 << (-exp))
    return q, fout, None


def check_dyadic_outward(
    entry: Any,
    direction: str,
    *,
    strict_gt: Fraction | None = None,
    ge: Fraction | None = None,
    strict_lt: Fraction | None = None,
    le: Fraction | None = None,
) -> tuple[bool, Fraction | None, str | None]:
    """Verify exact dyadic value and dual binary64 + decimal-string outward rounding."""
    q, fout, err = _dyadic_to_fraction(entry)
    if err is not None or q is None or fout is None:
        return False, None, err or "dyadic_invalid"
    f_bin = Fraction(fout)
    f_dec = Fraction(repr(fout))
    if direction == "lower":
        if not (f_bin <= q and f_dec <= q):
            return False, q, "inward_rounding_lower"
    elif direction == "upper":
        if not (f_bin >= q and f_dec >= q):
            return False, q, "inward_rounding_upper"
    else:
        return False, q, "bad_direction"
    if strict_gt is not None and not (q > strict_gt):
        return False, q, "failed_strict_gt"
    if ge is not None and not (q >= ge):
        return False, q, "failed_ge"
    if strict_lt is not None and not (q < strict_lt):
        return False, q, "failed_strict_lt"
    if le is not None and not (q <= le):
        return False, q, "failed_le"
    return True, q, None


def load_strict_json(path: Path) -> Any:
    """RFC-8259 strict JSON loader rejecting duplicate keys and NaN/Infinity."""
    def _no_dups(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k!r} in {path}")
            out[k] = v
        return out

    def _no_nan(tok: str) -> Any:
        raise ValueError(f"Non-standard JSON constant {tok!r} in {path}")

    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_no_dups,
        parse_constant=_no_nan,
    )


def grade_e1(e1: Any, gate: dict[str, Any]) -> tuple[str, list[str]]:
    reasons: list[str] = []
    if e1 is None:
        return "NOT_RUN", ["e1_missing"]
    if not isinstance(e1, dict):
        return "OBSTRUCTED", ["e1_not_dict"]
    th = gate["stage_thresholds"]["E1_five_sum_rule_algebra"]

    for key in (
        "all_five_sum_rules_zero_residual",
        "ibeta2_3_printed_double_pole_confirmed",
        "z2_x_z2_em_duality_verified",
        "tree_uv_completions_matched",
        "footnote16_sign_typo_recorded",
    ):
        v = e1.get(key)
        if not _is_bool(v) or v is not True:
            reasons.append(f"e1_{key}_not_true")

    ev = e1.get("spins_even_verified")
    od = e1.get("spins_odd_verified")
    if not (isinstance(ev, list) and all(_is_int(x) for x in ev) and ev == th["required_even_spins"]):
        reasons.append("e1_spins_even_mismatch")
    if not (isinstance(od, list) and all(_is_int(x) for x in od) and od == th["required_odd_spins"]):
        reasons.append("e1_spins_odd_mismatch")

    dp_rows = e1.get("ibeta2_3_double_pole_witnesses")
    req_pole_spins = [s for s in th["required_even_spins"] if s >= 2] + list(th["required_odd_spins"])
    if not isinstance(dp_rows, dict):
        reasons.append("e1_double_pole_witnesses_missing")
    else:
        for s in req_pole_spins:
            row = dp_rows.get(str(s))
            if not isinstance(row, dict):
                reasons.append(f"e1_pole_missing_l{s}")
                continue
            if row.get("printed_double_pole_coeff") != "1/2":
                reasons.append(f"e1_pole_coeff_bad_l{s}")
            fixed_poly = row.get("fixed_is_pure_polynomial_in_y")
            if not _is_bool(fixed_poly) or fixed_poly is not True:
                reasons.append(f"e1_fixed_not_poly_l{s}")
            zero_res = row.get("direct_derivation_zero_residual")
            if not _is_bool(zero_res) or zero_res is not True:
                reasons.append(f"e1_direct_resid_nonzero_l{s}")

    return ("CERTIFIED" if not reasons else "OBSTRUCTED"), reasons


def grade_e2(e2: Any, gate: dict[str, Any]) -> tuple[str, list[str]]:
    reasons: list[str] = []
    if e2 is None:
        return "NOT_RUN", ["e2_missing"]
    if not isinstance(e2, dict):
        return "OBSTRUCTED", ["e2_not_dict"]
    th = gate["stage_thresholds"]["E2_allspin_wgc_and_matrix_cert"]
    min_l_cut = th["min_l_cut"]
    max_x0 = Fraction(th["max_x0_rational"])
    min_t4 = th["min_t4_spot_checks_per_functional"]

    bmarks = e2.get("benchmarks")
    if not isinstance(bmarks, dict):
        return "OBSTRUCTED", ["e2_benchmarks_not_dict"]

    expected_keys = set(th["benchmarks"].keys())
    if set(bmarks.keys()) != expected_keys:
        reasons.append("e2_benchmark_key_set_mismatch")

    for name, bspec in th["benchmarks"].items():
        b = bmarks.get(name)
        if not isinstance(b, dict):
            reasons.append(f"e2_{name}_missing")
            continue

        for flag in (
            "all_spin_certified",
            "bug2_psi4_cancellation_exact",
            "bug3_psi2_cancellation_exact",
            "beta2_discard_exact",
            "r_low_certified",
            "t2_certified",
            "t3_certified",
            "t4_spot_checks_passed",
        ):
            v = b.get(flag)
            if not _is_bool(v) or v is not True:
                reasons.append(f"e2_{name}_{flag}_not_true")

        if bspec["f3_free_required"]:
            v = b.get("mu1_f_exact_zero")
            if not _is_bool(v) or v is not True:
                reasons.append(f"e2_{name}_mu1_f_not_exact_zero")
        if bspec["h3_free_required"]:
            v = b.get("mu1_h_exact_zero")
            if not _is_bool(v) or v is not True:
                reasons.append(f"e2_{name}_mu1_h_not_exact_zero")

        l_cut = b.get("l_cut")
        if not _is_int(l_cut) or l_cut < min_l_cut:
            reasons.append(f"e2_{name}_l_cut_invalid")
        x0_q = _parse_exact_q(b.get("x0_rational"))
        if x0_q is None or not (Fraction(0) < x0_q <= max_x0):
            reasons.append(f"e2_{name}_x0_invalid")

        t4_n = b.get("t4_spot_check_count")
        if not _is_int(t4_n) or t4_n < min_t4:
            reasons.append(f"e2_{name}_t4_count_too_small")

        # Exact rational c1_eff check + dyadic upper check
        c1_q = _parse_exact_q(b.get("c1_eff_exact_rational"))
        max_c1 = Fraction(bspec["max_c1_eff_rational"])
        if c1_q is None or not (Fraction(0) < c1_q <= max_c1):
            reasons.append(f"e2_{name}_c1_eff_out_of_bound")
        ok_c1d, q_c1d, err_c1d = check_dyadic_outward(b.get("c1_eff_dyadic_ub"), "upper", le=max_c1)
        if not ok_c1d or (c1_q is not None and q_c1d is not None and q_c1d < c1_q):
            reasons.append(f"e2_{name}_c1_eff_dyadic_{err_c1d or 'lt_exact'}")

        # Exact dyadic lower bounds (all strictly > 0, except l0_vm0 on exact duality boundary >= 0)
        ok_v0, _, err_v0 = check_dyadic_outward(b.get("l0_v0_min_lb"), "lower", strict_gt=Fraction(0))
        if not ok_v0:
            reasons.append(f"e2_{name}_l0_v0_{err_v0}")
        if bspec["exact_duality_boundary_l0_vm0"]:
            ok_vm0, _, err_vm0 = check_dyadic_outward(b.get("l0_vm0_min_lb"), "lower", ge=Fraction(0))
        else:
            ok_vm0, _, err_vm0 = check_dyadic_outward(b.get("l0_vm0_min_lb"), "lower", strict_gt=Fraction(0))
        if not ok_vm0:
            reasons.append(f"e2_{name}_l0_vm0_{err_vm0}")

        for dkey in ("r_low_min_scalar_lb", "t2_min_scalar_lb", "t3_min_scalar_lb", "large_b_scalar_floor_lb"):
            ok, _, err = check_dyadic_outward(b.get(dkey), "lower", strict_gt=Fraction(0))
            if not ok:
                reasons.append(f"e2_{name}_{dkey}_{err}")

        # Matrix PSD checks
        mat_flag = b.get("matrix_psd_certified")
        if bspec["matrix_psd_required"]:
            if not _is_bool(mat_flag) or mat_flag is not True:
                reasons.append(f"e2_{name}_matrix_psd_not_true")
            for dkey in ("r_low_min_det_lb", "t2_min_det_lb", "t3_min_det_lb", "large_b_det_coeff_lb"):
                ok, _, err = check_dyadic_outward(b.get(dkey), "lower", strict_gt=Fraction(0))
                if not ok:
                    reasons.append(f"e2_{name}_{dkey}_{err}")
        else:
            if not _is_bool(mat_flag):
                reasons.append(f"e2_{name}_matrix_psd_flag_not_bool")

    # Live adversarial matrix determinant failure control
    mc = e2.get("matrix_det_mutation_control")
    if not isinstance(mc, dict):
        reasons.append("e2_matrix_det_mutation_control_missing")
    else:
        cert = mc.get("certified")
        diag_pos = mc.get("diagonals_still_positive")
        rej = mc.get("rejected_as_expected")
        if not (_is_bool(cert) and cert is False):
            reasons.append("e2_mutation_control_not_rejected")
        if not (_is_bool(diag_pos) and diag_pos is True):
            reasons.append("e2_mutation_control_diagonals_not_pos")
        if not (_is_bool(rej) and rej is True):
            reasons.append("e2_mutation_control_flag_not_true")
        if mc.get("reason") != "matrix_det_nonpositive":
            reasons.append("e2_mutation_control_bad_reason")
        ok_det, _, err_det = check_dyadic_outward(mc.get("witness_det_ub"), "upper", strict_lt=Fraction(0))
        if not ok_det:
            reasons.append(f"e2_mutation_control_witness_det_{err_det}")

    return ("CERTIFIED" if not reasons else "OBSTRUCTED"), reasons


def grade_e3(e3: Any, gate: dict[str, Any]) -> tuple[str, list[str]]:
    reasons: list[str] = []
    if e3 is None:
        return "NOT_RUN", ["e3_missing"]
    if not isinstance(e3, dict):
        return "OBSTRUCTED", ["e3_not_dict"]
    th = gate["stage_thresholds"]["E3_sm_rn_wgc_and_ir_ceilings"]

    # Pinned SM input SHA verification
    in_shas = e3.get("pinned_sm_inputs_sha256")
    if not isinstance(in_shas, dict) or in_shas != gate["pinned_sm_inputs_sha256"]:
        reasons.append("e3_sm_input_sha_mismatch")

    max_rel = e3.get("max_sm_recomp_rel_err")
    if not _is_finite_float(max_rel) or max_rel < 0.0 or max_rel > th["max_sm_recomp_rel_err"]:
        reasons.append("e3_sm_recomp_drift")

    all_in = e3.get("all_sm_inside_all_benchmarks")
    if not _is_bool(all_in) or all_in is not True:
        reasons.append("e3_all_sm_inside_not_true")

    scales = e3.get("sm_scales")
    if not isinstance(scales, dict) or set(scales.keys()) != set(th["required_scales"]):
        reasons.append("e3_sm_scales_mismatch")
    else:
        bnames = set(gate["stage_thresholds"]["E2_allspin_wgc_and_matrix_cert"]["benchmarks"].keys())
        for sname in th["required_scales"]:
            srow = scales.get(sname)
            if not isinstance(srow, dict):
                reasons.append(f"e3_{sname}_not_dict")
                continue
            evals = srow.get("benchmark_evals")
            if not isinstance(evals, dict) or set(evals.keys()) != bnames:
                reasons.append(f"e3_{sname}_eval_keys_mismatch")
                continue
            for bname in bnames:
                erow = evals[bname]
                if not isinstance(erow, dict):
                    reasons.append(f"e3_{sname}_{bname}_not_dict")
                    continue
                ok_in = erow.get("all_corners_inside")
                if not _is_bool(ok_in) or ok_in is not True:
                    reasons.append(f"e3_{sname}_{bname}_not_inside")
                ok_lhs, _, err_lhs = check_dyadic_outward(erow.get("min_lhs_lb"), "lower", strict_gt=Fraction(0))
                if not ok_lhs:
                    reasons.append(f"e3_{sname}_{bname}_min_lhs_{err_lhs}")

    ir_tbl = e3.get("ir_impact_parameter_ceilings")
    if not isinstance(ir_tbl, dict) or set(ir_tbl.keys()) != set(th["required_a5_mir_schemes"]):
        reasons.append("e3_ir_schemes_mismatch")
    else:
        for sch in th["required_a5_mir_schemes"]:
            row = ir_tbl.get(sch)
            if not isinstance(row, dict):
                reasons.append(f"e3_ir_{sch}_not_dict")
                continue
            for dkey in ("b_tilde_max_lb", "b_phys_max_GeV_inv_lb"):
                ok, _, err = check_dyadic_outward(row.get(dkey), "lower", strict_gt=Fraction(0))
                if not ok:
                    reasons.append(f"e3_ir_{sch}_{dkey}_{err}")

    return ("CERTIFIED" if not reasons else "OBSTRUCTED"), reasons


def grade_e4(e4: Any, gate: dict[str, Any]) -> tuple[str, list[str]]:
    reasons: list[str] = []
    if e4 is None:
        return "NOT_RUN", ["e4_missing"]
    if not isinstance(e4, dict):
        return "OBSTRUCTED", ["e4_not_dict"]
    th = gate["stage_thresholds"]["E4_lean4_verification"]

    if e4.get("lean_version") != th["required_lean_version"]:
        reasons.append("e4_lean_version_mismatch")

    for flag in ("zero_warnings", "zero_sorry_or_admit", "zero_native_decide", "build_succeeded"):
        v = e4.get(flag)
        if not _is_bool(v) or v is not True:
            reasons.append(f"e4_{flag}_not_true")

    # Exact import list equality (closes duplicate-import smuggling!)
    imports = e4.get("imports")
    if not (isinstance(imports, list) and all(type(x) is str for x in imports) and imports == th["required_exact_imports"]):
        reasons.append("e4_imports_not_exact_init")

    # Unique used_axioms strictly subset of allowed_axioms
    axioms = e4.get("used_axioms")
    allowed = set(th["allowed_axioms"])
    if not (
        isinstance(axioms, list)
        and all(type(x) is str for x in axioms)
        and len(axioms) == len(set(axioms))
        and set(axioms) <= allowed
    ):
        reasons.append("e4_axioms_invalid")

    tc = e4.get("theorem_count")
    afc = e4.get("axiom_free_theorem_count")
    mt = e4.get("mutations_total")
    mr = e4.get("mutations_rejected")
    if not _is_int(tc) or tc < th["min_theorem_count"]:
        reasons.append("e4_theorem_count_low")
    if not _is_int(afc) or afc < th["min_axiom_free_theorem_count"] or (_is_int(tc) and afc > tc):
        reasons.append("e4_axiom_free_count_invalid")
    if not _is_int(mt) or mt < th["min_live_mutations"]:
        reasons.append("e4_mutations_total_low")
    if not _is_int(mr) or not _is_int(mt) or mr != mt:
        reasons.append("e4_mutations_not_all_rejected")

    return ("CERTIFIED" if not reasons else "OBSTRUCTED"), reasons


def grade_e5(e5: Any, gate: dict[str, Any]) -> tuple[str, list[str]]:
    reasons: list[str] = []
    if e5 is None:
        return "NOT_RUN", ["e5_missing"]
    if not isinstance(e5, dict):
        return "OBSTRUCTED", ["e5_not_dict"]
    th = gate["stage_thresholds"]["E5_packaging_and_honest_scope"]

    # Honest-scope guard: NEVER allow Link 1 full pass claim!
    l1_claim = e5.get("link1_pass_claimed")
    l1_grant = e5.get("link1_full_pass_granted")
    if not (_is_bool(l1_claim) and l1_claim is False):
        reasons.append("e5_link1_pass_claimed_must_be_false")
    if not (_is_bool(l1_grant) and l1_grant is False):
        reasons.append("e5_link1_full_pass_granted_must_be_false")

    for flag in (
        "figures_present_and_verified",
        "arial_only_pdf_fonts",
        "reproduce_check_passed",
        "leaf_tamper_100pct_caught",
        "zero_banned_tokens",
        "git_provenance_clean",
    ):
        v = e5.get(flag)
        if not _is_bool(v) or v is not True:
            reasons.append(f"e5_{flag}_not_true")

    figs = e5.get("verified_figures")
    if not (isinstance(figs, list) and sorted(figs) == sorted(th["required_figures"])):
        reasons.append("e5_figures_list_mismatch")

    return ("CERTIFIED" if not reasons else "OBSTRUCTED"), reasons


def compute_verdict(
    gate: dict[str, Any],
    *,
    e1: Any = None,
    e2: Any = None,
    e3: Any = None,
    e4: Any = None,
    e5: Any = None,
) -> dict[str, Any]:
    s1, r1 = grade_e1(e1, gate)
    s2, r2 = grade_e2(e2, gate)
    s3, r3 = grade_e3(e3, gate)
    s4, r4 = grade_e4(e4, gate)
    s5, r5 = grade_e5(e5, gate)

    statuses = {"E1": s1, "E2": s2, "E3": s3, "E4": s4, "E5": s5}
    reasons = {"E1": r1, "E2": r2, "E3": r3, "E4": r4, "E5": r5}
    vc = gate["verdict_classes"]

    vals = list(statuses.values())
    if all(v == "NOT_RUN" for v in vals):
        overall = vc["NOT_RUN"]
    elif any(v == "OBSTRUCTED" for v in vals):
        overall = vc["OBSTRUCTED"]
    elif all(v == "CERTIFIED" for v in vals):
        overall = vc["PASS"]
    else:
        overall = vc["PARTIAL"]

    return {
        "track_verdict": overall,
        "stage_statuses": statuses,
        "failure_reasons": reasons,
        "link1_pass_claimed": False,
        "link1_full_pass_granted": False,
    }
