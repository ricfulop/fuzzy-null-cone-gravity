"""Frozen grade-driven verdict engine for Wave 25 A1-Rtail-AllSpin.

Certifies the uniform non-asymptotic all-spin (forall l > 200, forall m >= M)
HMRV 2203.08164v2 Example 1 positivity theorem for BOTH Ig1 (even l >= 202)
and Ig2 (all l >= 201) across the four certified globally positive frozen
ladder rungs c1 in {28.01, 28.1, 29, 30}, closing F-OPEN-01 for Link 1 A1-loop.

Every verdict is computed strictly from measured per-gate dicts (Erratum 51).
Every declared verdict class is reachable on concrete inputs (Erratum 33).
No grades or outcomes are hard-coded. design_gate.json pins this file's sha256.
"""
from __future__ import annotations

from fractions import Fraction as Q

GATES = ("T1", "T2", "T3", "T4", "T5", "T6")
ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
MIN_LEAN_THEOREMS = 18
MIN_LEAN_MUTATIONS = 6
REQUIRED_RUNGS = ("2801/100", "281/10", "29", "30")


def _q(val) -> Q:
    if type(val) not in (str, int):
        raise ValueError(f"Exact rational must be str or int, got {type(val).__name__}")
    return Q(val)


def _res(grade: str, reason: str, details: dict | None = None) -> dict:
    out = {"grade": grade, "reason": reason}
    if details is not None:
        out["details"] = details
    return out


def grade_t1(m: dict | None) -> dict:
    """T1: Exact symbolic & analytic identities (mu_j < 0, A1/A2, SL-IBP, 5-term Ig2, k=2 Jacobi, phase-elim, monotone MD)."""
    if not isinstance(m, dict) or "checks" not in m:
        return _res("INCOMPLETE", "missing T1 measurement")
    ch = m["checks"]
    if ch.get("identity_contradiction") is True:
        return _res("OBSTRUCTED", "contradiction in algebraic or analytic R_tail identities")
    needed = (
        "mu_j_negative_for_all_j_ge_2",
        "a1_a2_lower_bounds_certified",
        "ig1_sturm_liouville_ibp_zero_boundary",
        "ig2_five_term_positive_legendre_identity",
        "ig2_k2_jacobi_legendre_reduction_exact",
        "phase_eliminating_r_alpha_v2_vanishes",
        "mehler_dirichlet_kernel_monotone_verified",
    )
    missing = [k for k in needed if ch.get(k) is not True]
    if missing:
        return _res("CONDITIONAL", f"unverified T1 checks: {missing}", {"missing": missing})
    return _res("CERTIFIED", "all algebraic and analytic R_tail proof identities certified")


def grade_t2(m: dict | None) -> dict:
    """T2: Global [0, inf) C_inf(b; c1) > 0 Arb certification on all 4 rungs + c1=28.0033 refutation witness."""
    if not isinstance(m, dict) or "per_rung" not in m:
        return _res("INCOMPLETE", "missing T2 measurement")
    pr = m["per_rung"]
    if not isinstance(pr, dict):
        return _res("INCOMPLETE", "per_rung must be a mapping")
    if m.get("claimed_positive_rung_negative_witness") is True:
        return _res("OBSTRUCTED", "negative C_inf witness found on a claimed-positive rung")
    missing = []
    for r in REQUIRED_RUNGS:
        row = pr.get(r)
        if not isinstance(row, dict) or row.get("global_positive_certified") is not True:
            missing.append(f"rung_{r}")
            continue
        if _q(row.get("min_C0_0_10_lower", "0")) <= 0 or _q(row.get("min_b3_C0_10_inf_lower", "0")) <= 0:
            missing.append(f"nonpositive_margin_{r}")
    if m.get("c1_280033_negative_witness_confirmed") is not True:
        missing.append("c1_280033_negative_witness_unconfirmed")
    if missing:
        return _res("CONDITIONAL", f"T2 C_inf certification incomplete: {missing}", {"missing": missing})
    return _res("CERTIFIED", "global [0, inf) C_inf(b; c1) > 0 certified on all 4 rungs and 28.0033 refuted")


def grade_t3(m: dict | None) -> dict:
    """T3: Region I large-x (x in [x_cut, 1], l > 200) uniform Arb positivity for Ig1 and Ig2."""
    if not isinstance(m, dict) or "per_rung" not in m:
        return _res("INCOMPLETE", "missing T3 measurement")
    pr = m["per_rung"]
    if not isinstance(pr, dict):
        return _res("INCOMPLETE", "per_rung must be a mapping")
    if m.get("region1_counterexample_found") is True:
        return _res("OBSTRUCTED", "Region I counterexample found")
    missing = []
    for r in REQUIRED_RUNGS:
        row = pr.get(r)
        if not isinstance(row, dict):
            missing.append(f"rung_{r}")
            continue
        if row.get("ig1_region1_certified") is not True or _q(row.get("ig1_min_margin_ratio_lower", "0")) <= Q(1):
            missing.append(f"ig1_region1_{r}")
        if row.get("ig2_region1_certified") is not True or _q(row.get("ig2_min_margin_ratio_lower", "0")) <= Q(1):
            missing.append(f"ig2_region1_{r}")
    if missing:
        return _res("CONDITIONAL", f"T3 Region I uniform certification incomplete: {missing}", {"missing": missing})
    return _res("CERTIFIED", "Region I (x in [x_cut, 1], forall l > 200) certified strictly positive for Ig1 and Ig2")


def grade_t4(m: dict | None) -> dict:
    """T4: Region II small-x (x in (0, x_cut], l > 200) uniform finite-alpha Arb proof + direct finite-l spot checks."""
    if not isinstance(m, dict) or "per_rung" not in m:
        return _res("INCOMPLETE", "missing T4 measurement")
    pr = m["per_rung"]
    if not isinstance(pr, dict):
        return _res("INCOMPLETE", "per_rung must be a mapping")
    if m.get("region2_counterexample_found") is True or m.get("spot_check_bound_violated") is True:
        return _res("OBSTRUCTED", "Region II counterexample or analytic lower bound violated by direct evaluation")
    missing = []
    for r in REQUIRED_RUNGS:
        row = pr.get(r)
        if not isinstance(row, dict):
            missing.append(f"rung_{r}")
            continue
        if row.get("ig1_region2_certified") is not True or _q(row.get("ig1_min_margin_ratio_lower", "0")) <= Q(1):
            missing.append(f"ig1_region2_{r}")
        if row.get("ig2_region2_certified") is not True or _q(row.get("ig2_min_margin_ratio_lower", "0")) <= Q(1):
            missing.append(f"ig2_region2_{r}")
    spot_ok = m.get("direct_finite_l_spot_checks_passed", 0)
    spot_tot = m.get("direct_finite_l_spot_checks_total", 0)
    if type(spot_ok) is not int or type(spot_tot) is not int or spot_tot < 10 or spot_ok != spot_tot:
        missing.append("direct_finite_l_spot_checks_incomplete")
    if missing:
        return _res("CONDITIONAL", f"T4 Region II uniform certification incomplete: {missing}", {"missing": missing})
    return _res("CERTIFIED", "Region II (x in (0, x_cut], forall l > 200) certified strictly positive for Ig1 and Ig2")


def grade_t5(m: dict | None) -> dict:
    """T5: Pure-Init Lean 4.36.0 formalization (RtailAllSpin.lean) with live mutations."""
    if not isinstance(m, dict) or "compiled_ok" not in m:
        return _res("INCOMPLETE", "missing T5 measurement")
    if m.get("compiled_ok") is not True:
        return _res("OBSTRUCTED", "Lean 4.36.0 compilation failed")
    axioms = set(m.get("axioms_used", ()))
    if not axioms.issubset(ALLOWED_AXIOMS):
        return _res("OBSTRUCTED", f"disallowed Lean axioms: {sorted(axioms - ALLOWED_AXIOMS)}")
    if m.get("warnings") != 0 or m.get("sorry_count") != 0 or m.get("native_decide_count", 0) != 0:
        return _res("OBSTRUCTED", "Lean file has warnings, sorry, or native_decide")
    theorems = m.get("theorem_count", 0)
    killed = m.get("live_mutations_killed", 0)
    escaped = m.get("live_mutations_escaped", 0)
    if escaped > 0:
        return _res("CONDITIONAL", f"{escaped} Lean mutations escaped")
    if theorems < MIN_LEAN_THEOREMS or killed < MIN_LEAN_MUTATIONS:
        return _res(
            "CONDITIONAL",
            f"Lean coverage below threshold (theorems={theorems}, mutations_killed={killed})",
        )
    return _res("CERTIFIED", f"Lean 4.36.0 pure-Init clean ({theorems} theorems, {killed} mutations killed)")


def grade_t6(m: dict | None) -> dict:
    """T6: Hygiene, pytest, 300-dpi Arial figures, mirror diff, and every-leaf handoff tamper."""
    if not isinstance(m, dict) or "pytest_failed" not in m:
        return _res("INCOMPLETE", "missing T6 measurement")
    if m.get("pytest_failed", 1) != 0 or m.get("pytest_skipped", 1) != 0 or m.get("pytest_warnings", 1) != 0:
        return _res("OBSTRUCTED", "pytest failed, skipped, or emitted warnings")
    if m.get("banned_token_hits", 1) != 0 or m.get("control_byte_hits", 1) != 0:
        return _res("OBSTRUCTED", "banned token or control byte found")
    needed = (
        "rfc8259_json_strict",
        "figures_arial_only",
        "figures_300dpi",
        "mirror_diff_zero",
        "handoff_tamper_checked",
        "input_mutation_checked",
    )
    missing = [k for k in needed if m.get(k) is not True]
    if missing:
        return _res("CONDITIONAL", f"hygiene checks incomplete: {missing}", {"missing": missing})
    return _res("CERTIFIED", "all hygiene, pytest, figure, mirror, and tamper gates passed")


def evaluate_all(measurements: dict) -> dict:
    """Compute per-gate grades and overall all-spin R_tail verdict (Erratum-60 Link 1 stays CONDITIONAL)."""
    grades = {
        "T1": grade_t1(measurements.get("T1")),
        "T2": grade_t2(measurements.get("T2")),
        "T3": grade_t3(measurements.get("T3")),
        "T4": grade_t4(measurements.get("T4")),
        "T5": grade_t5(measurements.get("T5")),
        "T6": grade_t6(measurements.get("T6")),
    }
    vals = [grades[g]["grade"] for g in GATES]

    if any(v == "OBSTRUCTED" for v in vals):
        rtail_verdict = "RTAIL-OBSTRUCTED"
        g1_tail_status = "FAIL"
    elif "INCOMPLETE" in vals:
        rtail_verdict = "INCOMPLETE"
        g1_tail_status = "OPEN"
    elif all(v == "CERTIFIED" for v in vals):
        rtail_verdict = "RTAIL-ALLSPIN-CERTIFIED"
        g1_tail_status = "CERTIFIED"
    else:
        rtail_verdict = "RTAIL-PARTIAL-WINDOW"
        g1_tail_status = "CERTIFIED-FINITE"

    return {
        "grades": grades,
        "rtail_verdict": rtail_verdict,
        "g1_rtail_status": g1_tail_status,
        "link1_global_verdict": "LINK1-CONDITIONAL",
        "core_link_1_status": "PARTIAL",
    }
