"""Frozen grade-driven verdict engine for Wave 25 A4b.

Covers: SM W+- + full multi-threshold light-spectrum matching enclosure,
exact finite-m_IR perturbation and large-b breakdown bounds for HMRV G0/G1/G2,
Erratum-60 cross-channel SM admission contract, and pure-Init Lean 4.36.0 proofs.

Every verdict is computed strictly from measured per-gate dicts (Erratum 51).
Every declared verdict class is reachable on concrete inputs (Erratum 33).
No grades or outcomes are hard-coded. design_gate.json pins this file's sha256.
"""
from __future__ import annotations

from fractions import Fraction as Q

GATES = ("M1", "M2", "M3", "M4", "M5", "M6")
ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
MIN_LEAN_THEOREMS = 12
MIN_LEAN_MUTATIONS = 4
MAX_ARB_REL_WIDTH = Q(1, 1000)

REQUIRED_SM_CONTRACT_GUARDS = (
    "unit_match_M_2m",
    "graviton_pole_norm",
    "beta_factor2_guard",
    "w_boson_present",
    "m_ir_negativity_disclosed",
    "erratum60_7slot_registry",
)

REQUIRED_ERRATUM60_ROLES = (
    "sm_light_spectrum",
    "four_graviton_boxes",
    "graviton_photon_boxes",
    "graviton_fermion_boxes",
    "common_certificate",
    "l1d_matching_enclosure",
    "sm_positive_control",
)


def _q(val) -> Q:
    if type(val) not in (str, int):
        raise ValueError(f"Exact rational must be str or int, got {type(val).__name__}")
    return Q(val)


def _res(grade: str, reason: str, details: dict | None = None) -> dict:
    out = {"grade": grade, "reason": reason}
    if details is not None:
        out["details"] = details
    return out


def grade_m1(m: dict | None) -> dict:
    """M1: First-principles spin-0, spin-1/2, and W+- (R_xi) EH + curved-space a6 DH derivation."""
    if not isinstance(m, dict) or "checks" not in m:
        return _res("INCOMPLETE", "missing M1 measurement")
    ch = m["checks"]
    if ch.get("derivation_contradiction") is True:
        return _res("OBSTRUCTED", "contradiction in W+- EH or curved-spacetime a6 DH derivation")
    needed = (
        "schwinger_eh_exact",
        "heat_kernel_a6_dh_exact",
        "w_boson_c_ff_xi_independent",
        "hmrv_beta_reconciled",
        "unit_conversion_M_eq_2m_exact",
        "independent_dual_check_ok",
    )
    missing = [k for k in needed if ch.get(k) is not True]
    if missing:
        return _res("CONDITIONAL", f"unverified M1 checks: {missing}", {"missing": missing})
    return _res("CERTIFIED", "spin-0, spin-1/2, and W+- EH + a6 DH coefficients derived and reconciled")


def grade_m2(m: dict | None) -> dict:
    """M2: Full SM multi-threshold Arb enclosure (e..t + W+-, hadronic & MSbar->pole brackets)."""
    if not isinstance(m, dict) or "checks" not in m:
        return _res("INCOMPLETE", "missing M2 measurement")
    ch = m["checks"]
    if ch.get("sm_positive_control_violated") is True:
        return _res("OBSTRUCTED", "SM positive control violates certified HMRV dispersive corridor")
    needed = (
        "all_sm_thresholds_enclosed",
        "hadronic_bracket_rigorous",
        "pole_msbar_enclosed",
        "alpha_running_enclosed",
        "sm_positive_control_checked",
        "uv_agnostic_counterterm_separated",
    )
    missing = [k for k in needed if ch.get(k) is not True]
    if "max_exact_species_rel_width" not in m:
        missing.append("missing_max_exact_species_rel_width")
    else:
        if _q(m["max_exact_species_rel_width"]) > MAX_ARB_REL_WIDTH:
            missing.append("max_exact_species_rel_width_exceeded")
    if missing:
        return _res("CONDITIONAL", f"M2 SM threshold enclosure incomplete: {missing}", {"missing": missing})
    return _res("CERTIFIED", "full SM multi-threshold Arb enclosure and positive control certified")


def grade_m3(m: dict | None) -> dict:
    """M3: Exact finite-m_IR perturbation & large-b breakdown enclosure for HMRV G0/G1/G2."""
    if not isinstance(m, dict) or "checks" not in m:
        return _res("INCOMPLETE", "missing M3 measurement")
    ch = m["checks"]
    if ch.get("r_low_positivity_broken_at_H0") is True:
        return _res("OBSTRUCTED", "G1 R_low positivity broken at physical m_IR = H0")
    needed = (
        "low_energy_moments_exact",
        "r_low_margin_preserved",
        "b_crit_scaling_certified",
        "sign_flip_witness_verified",
        "negativity_amplitude_bounded",
        "finite_transfer_bridge_audited",
    )
    missing = [k for k in needed if ch.get(k) is not True]
    c1_count = m.get("c1_grid_count", 0)
    eps_count = m.get("epsilon_witness_count", 0)
    if type(c1_count) is not int or c1_count < 5:
        missing.append("c1_grid_count<5")
    if type(eps_count) is not int or eps_count < 3:
        missing.append("epsilon_witness_count<3")
    if missing:
        return _res("CONDITIONAL", f"M3 m_IR enclosure incomplete: {missing}", {"missing": missing})
    return _res("CERTIFIED", "finite-m_IR moment shifts, R_low safety, and b_crit breakdown certified")


def grade_m4(m: dict | None) -> dict:
    """M4: Erratum-60 cross-channel SM admission contract (c5_sm_contract_v1)."""
    if not isinstance(m, dict) or "guards" not in m:
        return _res("INCOMPLETE", "missing M4 measurement")
    mismatched = m.get("mismatched_count")
    crashed = m.get("crashed_count")
    if type(mismatched) is not int or type(crashed) is not int:
        return _res("INCOMPLETE", "mismatched_count and crashed_count must be integers")
    if mismatched > 0 or crashed > 0:
        return _res(
            "OBSTRUCTED",
            f"SM contract regression failures (mismatched={mismatched}, crashed={crashed})",
            {"mismatched": mismatched, "crashed": crashed},
        )
    guards = m["guards"]
    missing_guards = [k for k in REQUIRED_SM_CONTRACT_GUARDS if guards.get(k) is not True]
    if missing_guards:
        return _res("CONDITIONAL", f"unverified SM contract guards: {missing_guards}", {"missing_guards": missing_guards})
    if m.get("missing_w_returns_hold") is not True or m.get("unit_clash_returns_reject") is not True:
        return _res("OBSTRUCTED", "adversarial SM contract negative control failed")
    if m.get("production_link1_conditional") is not True:
        return _res("OBSTRUCTED", "production registry failed to remain LINK1-CONDITIONAL")
    return _res("CERTIFIED", "Erratum-60 cross-channel SM admission contract verified with 0 mismatches")


def grade_m5(m: dict | None) -> dict:
    """M5: Pure-Init Lean 4.36.0 formalization with live mutations."""
    if not isinstance(m, dict) or "compiled_ok" not in m:
        return _res("INCOMPLETE", "missing M5 measurement")
    if m.get("compiled_ok") is not True:
        return _res("OBSTRUCTED", "Lean 4.36.0 compilation failed")
    axioms = set(m.get("axioms_used", ()))
    if not axioms.issubset(ALLOWED_AXIOMS):
        return _res("OBSTRUCTED", f"disallowed Lean axioms: {sorted(axioms - ALLOWED_AXIOMS)}")
    if (
        m.get("warnings") != 0
        or m.get("sorry_count") != 0
        or m.get("native_decide_count", 0) != 0
    ):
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


def grade_m6(m: dict | None) -> dict:
    """M6: Hygiene, pytest, 300-dpi Arial figures, byte-identical mirror, tamper tests."""
    if not isinstance(m, dict) or "pytest_failed" not in m:
        return _res("INCOMPLETE", "missing M6 measurement")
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
    """Compute per-gate grades and overall A4b, C5-SM contract, and Link 1 verdicts."""
    grades = {
        "M1": grade_m1(measurements.get("M1")),
        "M2": grade_m2(measurements.get("M2")),
        "M3": grade_m3(measurements.get("M3")),
        "M4": grade_m4(measurements.get("M4")),
        "M5": grade_m5(measurements.get("M5")),
        "M6": grade_m6(measurements.get("M6")),
    }
    vals = [grades[g]["grade"] for g in GATES]

    if any(v == "OBSTRUCTED" for v in vals):
        a4b_verdict = "A4B-OBSTRUCTED"
    elif "INCOMPLETE" in vals:
        a4b_verdict = "INCOMPLETE"
    elif all(v == "CERTIFIED" for v in vals):
        a4b_verdict = "A4B-CERTIFIED-SM-MATCHING"
    else:
        a4b_verdict = "A4B-CONDITIONAL"

    c5_sm_ready = grades["M4"]["grade"] == "CERTIFIED" and grades["M6"]["grade"] == "CERTIFIED"
    c5_sm_verdict = "READY" if c5_sm_ready else "NOT-READY"

    sm_reg = measurements.get("link1_sm_approval_registry") or {}
    sm_all_approved = (
        isinstance(sm_reg, dict)
        and all(
            isinstance(sm_reg.get(r), dict)
            and sm_reg[r].get("status") == "APPROVED"
            and isinstance(sm_reg[r].get("sha256"), str)
            and len(sm_reg[r]["sha256"]) == 64
            for r in REQUIRED_ERRATUM60_ROLES
        )
    )
    if a4b_verdict == "A4B-OBSTRUCTED":
        link1_verdict = "LINK1-FAIL"
    elif a4b_verdict == "A4B-CERTIFIED-SM-MATCHING" and c5_sm_ready and sm_all_approved:
        link1_verdict = "LINK1-PASS"
    else:
        link1_verdict = "LINK1-CONDITIONAL"

    return {
        "grades": grades,
        "a4b_verdict": a4b_verdict,
        "c5_sm_contract_verdict": c5_sm_verdict,
        "link1_global_verdict": link1_verdict,
        "core_link_1_status": "PASS" if link1_verdict == "LINK1-PASS" else "PARTIAL",
    }
