"""Frozen fail-closed verdict engine for Wave 26 Track W26-1:
Link 1 Coupled Multi-Channel (hh, hgamma, gamma_gamma, hpsi) Dispersive Positivity SDP
(L1-OPEN-05), h-gamma G2-G3 Closure (L1-OPEN-01), and Link-3 UV-Matching Gate.

Hardened from Task-0 freeze (must remain byte-identical through final commit):
  - Native strict type checks everywhere (type(v) is bool, type(v) is int, finite float).
  - Strict RFC-8259 JSON loader rejecting duplicate keys and NaN/Infinity.
  - Lossless exact dyadic verification ({"man": str, "exp": int, "float_outward": float})
    enforcing dual binary64 Fraction(f) AND decimal Fraction(repr(f)) outward rounding.
  - Pure-Init Lean 4.36.0 audit enforcing ZERO Classical.choice, ZERO sorry/admit,
    ZERO native_decide, ZERO warnings, exact imports == ["Init"], >= 8 live mutations killed.
  - Honest scope invariant: fails closed to W26_1_OBSTRUCTED if link1_full_pass_claimed
    or link1_full_pass_granted is ever True.
  - All 5 verdict classes are strictly data-driven and reachable on concrete records.
"""
from __future__ import annotations

import json
import math
import re
from fractions import Fraction
from pathlib import Path
from typing import Any

STAGES = ("W1", "W2", "W3", "W4", "W5")
VERDICT_CLASSES = (
    "W26_1_COUPLED_MULTICHANNEL_CERTIFIED",
    "W26_1_PARTIAL_SINGLE_CHANNEL_ONLY",
    "W26_1_HGAMMA_OPEN",
    "W26_1_INCOMPLETE",
    "W26_1_OBSTRUCTED",
)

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


def parse_exact_q(v: Any) -> Fraction | None:
    """Parse exact rational string 'p' or 'p/q' (rejecting floats/bools/scientific notation)."""
    if type(v) is not str or not _Q_STR_RE.match(v):
        return None
    try:
        return Fraction(v)
    except Exception:
        return None


def load_strict_json(path: Path) -> Any:
    """Strict RFC-8259 JSON loader rejecting duplicate keys and NaN/Infinity."""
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


def dumps_strict_json(obj: Any) -> str:
    """Serialize strictly conforming RFC-8259 JSON with sorted keys."""
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False, ensure_ascii=True) + "\n"


def check_dyadic_outward(
    entry: Any,
    direction: str,
    *,
    strict_gt: Fraction | None = None,
    ge: Fraction | None = None,
    strict_lt: Fraction | None = None,
    le: Fraction | None = None,
) -> tuple[bool, Fraction | None, str | None]:
    """Validate lossless dyadic {'man': str, 'exp': int, 'float_outward': float}
    and check dual binary64 + decimal-string outward rounding."""
    if not isinstance(entry, dict):
        return False, None, "dyadic_not_dict"
    man = entry.get("man")
    exp = entry.get("exp")
    fout = entry.get("float_outward")
    if type(man) is not str or not _INT_STR_RE.match(man):
        return False, None, "dyadic_bad_man"
    if not _is_int(exp) or abs(exp) > 100000:
        return False, None, "dyadic_bad_exp"
    if not _is_finite_float(fout):
        return False, None, "dyadic_bad_float_outward"
    m_int = int(man)
    q = Fraction(m_int << exp, 1) if exp >= 0 else Fraction(m_int, 1 << (-exp))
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


def grade_w1(w1: Any, gate: dict[str, Any]) -> tuple[str, list[str]]:
    """W1: Close L1-OPEN-01 (A3b c1=84 cutoff band, all-spin h-gamma corridor, SM 1-loop I_1/I_3)."""
    if w1 is None:
        return "NOT_RUN", ["w1_missing"]
    if not isinstance(w1, dict):
        return "OBSTRUCTED", ["w1_not_dict"]
    if w1.get("obstruction_found") is True:
        return "OBSTRUCTED", ["w1_obstruction_flagged"]

    th = gate["stage_thresholds"]["W1_hgamma_g2_g3_and_sm_loops"]
    band_lo = parse_exact_q(th["a3b_undecided_band_lower"])
    band_hi = parse_exact_q(th["a3b_undecided_band_upper"])
    max_gap = parse_exact_q(th["max_resolved_gap_rational"])
    assert band_lo is not None and band_hi is not None and max_gap is not None

    obstructed_reasons: list[str] = []
    cond_reasons: list[str] = []

    eps_lb = parse_exact_q(w1.get("eps_cert_lb_rational"))
    eps_ub = parse_exact_q(w1.get("eps_refute_ub_rational"))
    if eps_lb is None or eps_ub is None:
        obstructed_reasons.append("w1_bad_eps_rationals")
    else:
        if not (band_lo < eps_lb < eps_ub < band_hi):
            obstructed_reasons.append("w1_eps_outside_a3b_undecided_band")
        elif (eps_ub - eps_lb) > max_gap:
            cond_reasons.append("w1_resolved_gap_too_wide")

    ok_wit, _, err_wit = check_dyadic_outward(
        w1.get("witness_i3_ub"), "upper", strict_lt=Fraction(0)
    )
    if not ok_wit:
        obstructed_reasons.append(f"w1_refutation_witness_invalid:{err_wit}")

    for bkey in (
        "a3b_c1_84_cutoff_resolved",
        "all_j_le_200_certified_at_eps_lb",
        "refutation_witness_j200_negative_at_eps_ub",
        "negative_control_overtight_rejected",
    ):
        v = w1.get(bkey)
        if not _is_bool(v) or v is not True:
            obstructed_reasons.append(f"w1_{bkey}_not_true")

    allspin = w1.get("allspin_continuum_eps0_certified")
    if not _is_bool(allspin):
        obstructed_reasons.append("w1_allspin_flag_not_bool")
    elif allspin is not True:
        cond_reasons.append("w1_allspin_continuum_not_certified")

    corridor = w1.get("hgamma_bmax_corridor")
    a5_caps = gate["conventions_and_constants"]["a5_binding_lumen_r2_caps_tilde"]
    if not isinstance(corridor, dict):
        obstructed_reasons.append("w1_corridor_missing")
    else:
        for sc in th["required_mir_schemes"]:
            row = corridor.get(sc)
            if not isinstance(row, dict):
                obstructed_reasons.append(f"w1_corridor_missing_{sc}")
                continue
            bt = row.get("b_tilde_max")
            br = row.get("b_raw_Mb_max")
            ex = row.get("exceeds_a5_lumen_r2")
            if not (_is_int(bt) and _is_int(br) and bt > 0 and 0 < br <= bt):
                obstructed_reasons.append(f"w1_corridor_bad_ints_{sc}")
            elif bt <= a5_caps[sc]:
                cond_reasons.append(f"w1_corridor_below_a5_cap_{sc}")
            if not (_is_bool(ex) and ex is True):
                cond_reasons.append(f"w1_corridor_exceeds_flag_false_{sc}")

    sm = w1.get("sm_1loop_hgamma_discontinuities")
    if not isinstance(sm, dict):
        obstructed_reasons.append("w1_sm_discontinuities_missing")
    else:
        for sk in (
            "erratum_e1_mostly_plus_signs_verified",
            "ward_identities_exact_zero",
            "dirac_i1_i3_match_u2t3_v3",
            "scalar_and_w_i1_i3_derived",
            "all_3_sm_rosters_inside_hgamma_corridor",
            "reverse_sign_beta_control_verified",
        ):
            v = sm.get(sk)
            if not _is_bool(v) or v is not True:
                obstructed_reasons.append(f"w1_sm_{sk}_not_true")
        rosters = sm.get("sm_rosters_checked")
        if not (isinstance(rosters, list) and sorted(rosters) == sorted(th["required_sm_rosters"])):
            obstructed_reasons.append("w1_sm_rosters_mismatch")
        spins_w = sm.get("ward_species_checked")
        if not (isinstance(spins_w, list) and sorted(spins_w) == sorted(th["required_spins_ward_checked"])):
            obstructed_reasons.append("w1_sm_ward_species_mismatch")

    if obstructed_reasons:
        return "OBSTRUCTED", obstructed_reasons + cond_reasons
    if cond_reasons:
        return "CONDITIONAL", cond_reasons
    return "CERTIFIED", []


def grade_w2(w2: Any, gate: dict[str, Any]) -> tuple[str, list[str]]:
    """W2: Close L1-OPEN-05 (True coupled multi-channel (hh, hgamma, gamma_gamma, hpsi) matrix-PSD SDP)."""
    if w2 is None:
        return "NOT_RUN", ["w2_missing"]
    if not isinstance(w2, dict):
        return "OBSTRUCTED", ["w2_not_dict"]
    if w2.get("obstruction_found") is True:
        return "OBSTRUCTED", ["w2_obstruction_flagged"]

    th = gate["stage_thresholds"]["W2_coupled_multichannel_sdp"]
    max_x0 = parse_exact_q(th["max_x0_rational"])
    min_imp = parse_exact_q(th["min_improvement_over_a5_pct"])
    assert max_x0 is not None and min_imp is not None

    obstructed_reasons: list[str] = []
    cond_reasons: list[str] = []

    ch = w2.get("coupled_channels_linked")
    if not (isinstance(ch, list) and sorted(ch) == sorted(th["required_channels"])):
        obstructed_reasons.append("w2_channels_mismatch")

    j_cut = w2.get("j_cut")
    if not _is_int(j_cut) or j_cut < th["min_j_cut"]:
        obstructed_reasons.append("w2_j_cut_too_small")

    x0 = parse_exact_q(w2.get("x0_rational"))
    if x0 is None or not (Fraction(0) < x0 <= max_x0):
        obstructed_reasons.append("w2_x0_invalid")

    allspin = w2.get("all_spin_continuum_certified")
    if not _is_bool(allspin):
        obstructed_reasons.append("w2_allspin_not_bool")
    elif allspin is not True:
        cond_reasons.append("w2_allspin_not_certified")

    sm_in = w2.get("sm_1loop_strictly_inside_coupled_sdp")
    sm_rej = w2.get("sm_violation_control_rejected")
    if not (_is_bool(sm_in) and sm_in is True):
        obstructed_reasons.append("w2_sm_not_inside_coupled_sdp")
    if not (_is_bool(sm_rej) and sm_rej is True):
        obstructed_reasons.append("w2_sm_violation_control_not_rejected")

    witnesses = w2.get("dual_matrix_psd_witnesses")
    if not isinstance(witnesses, dict):
        obstructed_reasons.append("w2_witnesses_missing")
    else:
        for wid in th["required_witness_ids"]:
            w = witnesses.get(wid)
            if not isinstance(w, dict):
                obstructed_reasons.append(f"w2_missing_witness_{wid}")
                continue
            ok_d, _, err_d = check_dyadic_outward(w.get("min_diag_lb"), "lower", strict_gt=Fraction(0))
            ok_m, _, err_m = check_dyadic_outward(w.get("min_psd_margin_lb"), "lower", strict_gt=Fraction(0))
            ok_t, _, err_t = check_dyadic_outward(w.get("tail_floor_lb"), "lower", strict_gt=Fraction(0))
            ok_e, _, err_e = check_dyadic_outward(
                w.get("tail_eps_ub"), "upper", ge=Fraction(0), strict_lt=Fraction(1)
            )
            if not ok_d:
                obstructed_reasons.append(f"w2_{wid}_bad_diag:{err_d}")
            if not ok_m:
                obstructed_reasons.append(f"w2_{wid}_bad_psd_margin:{err_m}")
            if not ok_t:
                obstructed_reasons.append(f"w2_{wid}_bad_tail_floor:{err_t}")
            if not ok_e:
                obstructed_reasons.append(f"w2_{wid}_bad_tail_eps:{err_e}")

            tighter = w.get("strictly_tighter_than_a5_cartesian")
            if not _is_bool(tighter):
                obstructed_reasons.append(f"w2_{wid}_tighter_not_bool")
            elif tighter is not True:
                cond_reasons.append(f"w2_{wid}_not_strictly_tighter_than_a5")

            ok_imp, q_imp, err_imp = check_dyadic_outward(
                w.get("improvement_over_a5_pct_lb"), "lower", ge=Fraction(0)
            )
            if not ok_imp or q_imp is None:
                obstructed_reasons.append(f"w2_{wid}_bad_improvement:{err_imp}")
            elif q_imp < min_imp:
                cond_reasons.append(f"w2_{wid}_improvement_below_threshold")

            mat_dim = w.get("max_matrix_block_dim")
            if not _is_int(mat_dim) or mat_dim < 2:
                obstructed_reasons.append(f"w2_{wid}_matrix_dim_lt_2")

    controls = w2.get("offdiag_psd_mutation_controls")
    if not isinstance(controls, list) or len(controls) < th["min_offdiag_mutation_controls"]:
        obstructed_reasons.append("w2_insufficient_offdiag_controls")
    else:
        for idx, c in enumerate(controls):
            if not isinstance(c, dict):
                obstructed_reasons.append(f"w2_control_{idx}_not_dict")
                continue
            dp = c.get("diagonals_positive")
            rj = c.get("rejected_as_expected")
            ok_det, _, err_det = check_dyadic_outward(
                c.get("witness_det_ub"), "upper", strict_lt=Fraction(0)
            )
            if not (_is_bool(dp) and dp is True):
                obstructed_reasons.append(f"w2_control_{idx}_diagonals_not_pos")
            if not (_is_bool(rj) and rj is True):
                obstructed_reasons.append(f"w2_control_{idx}_not_rejected")
            if not ok_det:
                obstructed_reasons.append(f"w2_control_{idx}_bad_det:{err_det}")

    if obstructed_reasons:
        return "OBSTRUCTED", obstructed_reasons + cond_reasons
    if cond_reasons:
        return "CONDITIONAL", cond_reasons
    return "CERTIFIED", []


def grade_w3(w3: Any, gate: dict[str, Any]) -> tuple[str, list[str]]:
    """W3: Turnkey Link-3 UV-matching evaluator (uv_eft_gate.py)."""
    if w3 is None:
        return "NOT_RUN", ["w3_missing"]
    if not isinstance(w3, dict):
        return "OBSTRUCTED", ["w3_not_dict"]
    if w3.get("obstruction_found") is True:
        return "OBSTRUCTED", ["w3_obstruction_flagged"]

    th = gate["stage_thresholds"]["W3_link3_uv_matching_gate"]
    obstructed_reasons: list[str] = []
    cond_reasons: list[str] = []

    passed = w3.get("test_cases_passed")
    total = w3.get("test_cases_total")
    if not (_is_int(passed) and _is_int(total) and total >= th["min_unit_cases"] and passed == total):
        obstructed_reasons.append("w3_unit_cases_incomplete_or_failed")

    for k in (
        "evaluator_module_tested",
        "fail_closed_invalid_inputs_rejected",
        "honest_open_assumptions_reported",
    ):
        v = w3.get(k)
        if not (_is_bool(v) and v is True):
            obstructed_reasons.append(f"w3_{k}_not_true")

    excl = w3.get("coupled_strictly_excludes_cartesian_survivor")
    if not _is_bool(excl):
        obstructed_reasons.append("w3_coupled_excludes_not_bool")
    elif excl is not True:
        cond_reasons.append("w3_no_coupled_exclusive_rejection_witness")

    if obstructed_reasons:
        return "OBSTRUCTED", obstructed_reasons + cond_reasons
    if cond_reasons:
        return "CONDITIONAL", cond_reasons
    return "CERTIFIED", []


def grade_w4(w4: Any, gate: dict[str, Any]) -> tuple[str, list[str]]:
    """W4: Pure-Init Lean 4.36.0 certificate (ZERO Classical.choice, >= 8 live mutations)."""
    if w4 is None:
        return "NOT_RUN", ["w4_missing"]
    if not isinstance(w4, dict):
        return "OBSTRUCTED", ["w4_not_dict"]

    th = gate["stage_thresholds"]["W4_lean4_certificate"]
    reasons: list[str] = []

    lver = w4.get("lean_version")
    if not _is_nonempty_str(lver) or th["required_lean_version_prefix"] not in lver:
        reasons.append("w4_lean_version_mismatch")

    imps = w4.get("imports")
    if imps != th["required_imports"]:
        reasons.append("w4_imports_not_pure_init")

    axioms = w4.get("used_axioms")
    if not (isinstance(axioms, list) and all(_is_nonempty_str(a) for a in axioms)):
        reasons.append("w4_used_axioms_invalid")
    else:
        if len(axioms) != len(set(axioms)):
            reasons.append("w4_duplicate_axioms")
        allowed = set(th["allowed_axioms"])
        forbidden = set(th["forbidden_axioms"])
        if any(a in forbidden for a in axioms):
            reasons.append("w4_forbidden_classical_choice_used")
        if not set(axioms).issubset(allowed):
            reasons.append("w4_disallowed_axioms_used")

    for bk in (
        "build_succeeded",
        "zero_warnings",
        "zero_sorry_or_admit",
        "zero_native_decide",
        "zero_classical_choice",
    ):
        v = w4.get(bk)
        if not (_is_bool(v) and v is True):
            reasons.append(f"w4_{bk}_not_true")

    tc = w4.get("theorem_count")
    af = w4.get("axiom_free_theorem_count")
    mt = w4.get("mutations_total")
    mr = w4.get("mutations_rejected")
    if not (_is_int(tc) and tc >= th["min_theorem_count"]):
        reasons.append("w4_theorem_count_low")
    if not (_is_int(af) and af >= th["min_axiom_free_theorems"]):
        reasons.append("w4_axiom_free_count_low")
    if not (_is_int(mt) and _is_int(mr) and mt >= th["min_live_mutations"] and mr == mt):
        reasons.append("w4_live_mutations_failed")

    if reasons:
        return "OBSTRUCTED", reasons
    return "CERTIFIED", []


def grade_w5(w5: Any, gate: dict[str, Any]) -> tuple[str, list[str]]:
    """W5: Figures, hygiene, upstream pins, git provenance, deterministic replay, and honest scope."""
    if w5 is None:
        return "NOT_RUN", ["w5_missing"]
    if not isinstance(w5, dict):
        return "OBSTRUCTED", ["w5_not_dict"]

    reasons: list[str] = []
    for bk in (
        "figures_present_and_verified",
        "figures_300dpi",
        "arial_only_pdf_fonts",
        "upstream_pins_verified",
        "frozen_task0_byte_identical",
        "zero_banned_tokens",
        "zero_host_paths",
        "strict_rfc8259_json",
        "zero_secrets",
        "reproduce_check_passed",
        "leaf_tamper_100pct_caught",
        "git_provenance_clean",
    ):
        v = w5.get(bk)
        if not (_is_bool(v) and v is True):
            reasons.append(f"w5_{bk}_not_true")

    spend = w5.get("compute_spend_usd")
    runs = w5.get("tracked_cloud_runs")
    if not (_is_int(spend) and spend == 0):
        reasons.append("w5_nonzero_remote_spend")
    if not (_is_int(runs) and runs == 0):
        reasons.append("w5_nonzero_tracked_runs")

    l1_claimed = w5.get("link1_full_pass_claimed")
    l1_granted = w5.get("link1_full_pass_granted")
    if not (_is_bool(l1_claimed) and l1_claimed is False):
        reasons.append("w5_link1_full_pass_claimed_must_be_false")
    if not (_is_bool(l1_granted) and l1_granted is False):
        reasons.append("w5_link1_full_pass_granted_must_be_false")

    if reasons:
        return "OBSTRUCTED", reasons
    return "CERTIFIED", []


def evaluate_all(payload: dict[str, Any], gate: dict[str, Any]) -> dict[str, Any]:
    """Compute per-stage grades and overall track verdict strictly from measured inputs."""
    if not isinstance(payload, dict):
        return {
            "track_verdict": "W26_1_OBSTRUCTED",
            "stage_statuses": {s: "OBSTRUCTED" for s in STAGES},
            "failure_reasons": {s: ["payload_not_dict"] for s in STAGES},
            "l1_open_01_closed": False,
            "l1_open_05_closed": False,
            "link1_full_pass_claimed": False,
            "link1_full_pass_granted": False,
        }

    # Top-level honest-scope guard
    top_l1_claimed = payload.get("link1_full_pass_claimed", False)
    top_l1_granted = payload.get("link1_full_pass_granted", False)
    scope_violation = not (
        _is_bool(top_l1_claimed)
        and top_l1_claimed is False
        and _is_bool(top_l1_granted)
        and top_l1_granted is False
    )

    graders = {
        "W1": grade_w1,
        "W2": grade_w2,
        "W3": grade_w3,
        "W4": grade_w4,
        "W5": grade_w5,
    }
    stage_statuses: dict[str, str] = {}
    failure_reasons: dict[str, list[str]] = {}
    for s in STAGES:
        st, rs = graders[s](payload.get(s), gate)
        stage_statuses[s] = st
        failure_reasons[s] = rs

    if scope_violation:
        failure_reasons["W5"] = list(failure_reasons["W5"]) + ["top_level_link1_scope_violation"]
        stage_statuses["W5"] = "OBSTRUCTED"

    statuses = list(stage_statuses.values())
    if any(st == "OBSTRUCTED" for st in statuses):
        verdict = "W26_1_OBSTRUCTED"
    elif all(st == "CERTIFIED" for st in statuses):
        verdict = "W26_1_COUPLED_MULTICHANNEL_CERTIFIED"
    elif stage_statuses["W1"] == "CERTIFIED" and stage_statuses["W2"] != "CERTIFIED":
        verdict = "W26_1_PARTIAL_SINGLE_CHANNEL_ONLY"
    elif stage_statuses["W2"] == "CERTIFIED" and stage_statuses["W1"] != "CERTIFIED":
        verdict = "W26_1_HGAMMA_OPEN"
    elif stage_statuses["W1"] == "CERTIFIED" and stage_statuses["W2"] == "CERTIFIED":
        # W1 & W2 certified, but one of W3/W4/W5 is CONDITIONAL or NOT_RUN
        if any(stage_statuses[s] == "NOT_RUN" for s in ("W3", "W4", "W5")):
            verdict = "W26_1_INCOMPLETE"
        else:
            verdict = "W26_1_PARTIAL_SINGLE_CHANNEL_ONLY"
    else:
        verdict = "W26_1_INCOMPLETE"

    return {
        "track_verdict": verdict,
        "stage_statuses": stage_statuses,
        "failure_reasons": failure_reasons,
        "l1_open_01_closed": (stage_statuses["W1"] == "CERTIFIED" and not scope_violation),
        "l1_open_05_closed": (stage_statuses["W2"] == "CERTIFIED" and not scope_violation),
        "link1_full_pass_claimed": False if not scope_violation else bool(top_l1_claimed),
        "link1_full_pass_granted": False if not scope_violation else bool(top_l1_granted),
    }
