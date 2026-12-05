"""Frozen grade-driven verdict engine for Wave 25 A5 (Common Cross-Channel Dispersive Certificate).

Evaluates Erratum-60 Slot 6 (`common_cross_channel_certificate`) across all four Core Link 1
scattering sectors (gamma-gamma, h-gamma, h-psi, h-h) under a single harmonized convention
((-,+,+,+) MTW, reduced M_P = M_Pl/sqrt(8*pi), kappa = 2/M_P, beta_g2_handoff_v2 sign) and
single common (M, m_IR, b_max, c1 = 28.01) scale.

Every verdict is computed strictly from measured per-gate dicts (Erratum 51).
Every declared verdict class is reachable on concrete inputs (Erratum 33).
No grades or outcomes are hard-coded; design_gate.json pins this file's SHA-256.
Link 1 global verdict stays LINK1-CONDITIONAL (link1_full_pass_granted = False) per Erratum 60.
"""
from __future__ import annotations

from fractions import Fraction as Q

GATES = ("C1", "C2", "C3", "C4", "C5", "C6")
ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
MIN_LEAN_THEOREMS = 20
MIN_LEAN_MUTATIONS = 6
REQUIRED_UPSTREAM_SLOTS = 10
REQUIRED_SM_SPECIES = ("complex_scalar", "dirac_fermion", "w_boson")
REQUIRED_MIR_SCHEMES = ("H0_over_me", "1e-10", "1e-6")


def _q(val) -> Q:
    if type(val) not in (str, int):
        raise ValueError(f"Exact rational must be str or int, got {type(val).__name__}")
    return Q(val)


def _res(grade: str, reason: str, details: dict | None = None) -> dict:
    out = {"grade": grade, "reason": reason}
    if details is not None:
        out["details"] = details
    return out


def grade_c1(m: dict | None) -> dict:
    """C1: Common convention harmonization & 10-artifact cross-lane SHA-256 provenance audit."""
    if not isinstance(m, dict) or "checks" not in m:
        return _res("INCOMPLETE", "missing C1 measurement")
    if m.get("convention_contradiction_found") is True:
        return _res("OBSTRUCTED", "contradiction detected in cross-channel sign/unit/Planck conventions")
    ch = m["checks"]
    if not isinstance(ch, dict):
        return _res("INCOMPLETE", "C1 checks must be a mapping")
    verified = m.get("upstream_pins_verified", 0)
    total = m.get("upstream_pins_total", 0)
    needed = (
        "mostly_plus_wick_sign_harmonized",
        "factor16_M_2m_consistent",
        "planck_8pi_consistent",
        "beta_v2_signs_locked",
        "zero_quarantine_ancestry",
    )
    missing = [k for k in needed if ch.get(k) is not True]
    if type(verified) is not int or type(total) is not int or total < REQUIRED_UPSTREAM_SLOTS or verified != total:
        missing.append("upstream_pins_incomplete")
    if missing:
        return _res("CONDITIONAL", f"C1 harmonization incomplete: {missing}", {"missing": missing})
    return _res("CERTIFIED", f"all {verified}/{total} Link 1 pins and common conventions harmonized")


def grade_c2(m: dict | None) -> dict:
    """C2: Exact 1-loop joint (gamma-gamma, h-gamma, h-h) block-PSD spectral matrix & Cauchy-Schwarz theorem."""
    if not isinstance(m, dict) or "per_species" not in m:
        return _res("INCOMPLETE", "missing C2 measurement")
    if m.get("psd_violation_found") is True:
        return _res("OBSTRUCTED", "1-loop joint block-PSD or Cauchy-Schwarz minor violated")
    ps = m["per_species"]
    if not isinstance(ps, dict):
        return _res("INCOMPLETE", "per_species must be a mapping")
    missing = []
    for sp in REQUIRED_SM_SPECIES:
        row = ps.get(sp)
        if not isinstance(row, dict) or row.get("block_psd_certified") is not True:
            missing.append(f"species_{sp}")
            continue
        if _q(row.get("cs_det_lower", "-1")) < 0:
            missing.append(f"neg_cs_det_{sp}")
        if _q(row.get("g2_exact", "0")) <= 0 or _q(row.get("g0_exact", "0")) <= 0:
            missing.append(f"nonpos_diag_{sp}")
    if m.get("sm_sum_block_psd_certified") is not True:
        missing.append("sm_sum_not_certified")
    if m.get("scale_coupling_invariance_verified") is not True:
        missing.append("scale_invariance_unverified")
    if missing:
        return _res("CONDITIONAL", f"C2 block-PSD incomplete: {missing}", {"missing": missing})
    return _res("CERTIFIED", "exact 1-loop joint (gg, hg, hh) block-PSD & Cauchy-Schwarz certified for all SM species and sum")


def grade_c3(m: dict | None) -> dict:
    """C3: Common-(M, m_IR, b_max, c1=28.01) smeared-in-b cross-channel corridor & RN WGC sign check."""
    if not isinstance(m, dict) or "per_mir_scheme" not in m:
        return _res("INCOMPLETE", "missing C3 measurement")
    if m.get("corridor_inconsistency_found") is True:
        return _res("OBSTRUCTED", "common-scale smeared cross-channel corridor failed positivity or consistency")
    pm = m["per_mir_scheme"]
    if not isinstance(pm, dict):
        return _res("INCOMPLETE", "per_mir_scheme must be a mapping")
    missing = []
    for sc in REQUIRED_MIR_SCHEMES:
        row = pm.get(sc)
        if not isinstance(row, dict) or row.get("common_bmax_certified") is not True:
            missing.append(f"scheme_{sc}")
            continue
        if _q(row.get("common_bmax_lower", "0")) <= 0:
            missing.append(f"nonpos_bmax_{sc}")
    if m.get("sm_positive_control_common_scale_pass") is not True:
        missing.append("sm_positive_control_unverified")
    if m.get("rn_wgc_mostly_plus_sign_verified") is not True:
        missing.append("rn_wgc_sign_unverified")
    if m.get("dual_rtail_agreement_verified") is not True:
        missing.append("dual_rtail_agreement_unverified")
    if missing:
        return _res("CONDITIONAL", f"C3 common corridor incomplete: {missing}", {"missing": missing})
    return _res("CERTIFIED", "common-(M, m_IR, b_max, c1=28.01) smeared corridor and RN-WGC sign certified across all schemes")


def grade_c4(m: dict | None) -> dict:
    """C4: Cross-channel adversarial mutation suite & honest Link 1 blocker ledger."""
    if not isinstance(m, dict) or "mutations_passed" not in m:
        return _res("INCOMPLETE", "missing C4 measurement")
    if m.get("mutation_escaped") is True or m.get("link1_pass_forged") is True:
        return _res("OBSTRUCTED", "adversarial cross-channel mutation escaped or LINK1-PASS was forged")
    passed = m.get("mutations_passed", 0)
    total = m.get("mutations_total", 0)
    missing = []
    if type(passed) is not int or type(total) is not int or total < 6 or passed != total:
        missing.append("mutation_battery_incomplete")
    if m.get("open_blockers_disclosed") is not True:
        missing.append("open_blockers_undisclosed")
    if m.get("erratum60_conditional_enforced") is not True:
        missing.append("erratum60_guard_missing")
    if missing:
        return _res("CONDITIONAL", f"C4 adversarial/gap ledger incomplete: {missing}", {"missing": missing})
    return _res("CERTIFIED", f"all {passed}/{total} cross-channel mutations killed and open Link 1 blockers disclosed")


def grade_c5(m: dict | None) -> dict:
    """C5: Pure-Init Lean 4.36.0 formalization (CommonCrossChannel.lean) with live mutations."""
    if not isinstance(m, dict) or "compiled_ok" not in m:
        return _res("INCOMPLETE", "missing C5 measurement")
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
        return _res("CONDITIONAL", f"Lean coverage below threshold (theorems={theorems}, mutations_killed={killed})")
    return _res("CERTIFIED", f"Lean 4.36.0 pure-Init clean ({theorems} theorems, {killed} mutations killed)")


def grade_c6(m: dict | None) -> dict:
    """C6: Hygiene, pytest, 300-dpi Arial figures, mirror diff, and every-leaf handoff tamper."""
    if not isinstance(m, dict) or "pytest_failed" not in m:
        return _res("INCOMPLETE", "missing C6 measurement")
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
        "security_hygiene_clean",
    )
    missing = [k for k in needed if m.get(k) is not True]
    if missing:
        return _res("CONDITIONAL", f"hygiene checks incomplete: {missing}", {"missing": missing})
    return _res("CERTIFIED", "all hygiene, pytest, figure, mirror, security, and tamper gates passed")


def evaluate_all(measurements: dict) -> dict:
    """Compute per-gate grades and overall A5 cross-channel slice verdict (Erratum 60 keeps Link 1 CONDITIONAL)."""
    grades = {
        "C1": grade_c1(measurements.get("C1")),
        "C2": grade_c2(measurements.get("C2")),
        "C3": grade_c3(measurements.get("C3")),
        "C4": grade_c4(measurements.get("C4")),
        "C5": grade_c5(measurements.get("C5")),
        "C6": grade_c6(measurements.get("C6")),
    }
    vals = [grades[g]["grade"] for g in GATES]

    if any(v == "OBSTRUCTED" for v in vals):
        a5_verdict = "A5-OBSTRUCTED"
        slot_status = "FAIL"
    elif "INCOMPLETE" in vals:
        a5_verdict = "A5-INCOMPLETE"
        slot_status = "OPEN"
    elif all(v == "CERTIFIED" for v in vals):
        a5_verdict = "A5-CERTIFIED-COMMON-SLICE"
        slot_status = "CERTIFIED-SLICE"
    else:
        a5_verdict = "A5-PARTIAL-CHANNELS"
        slot_status = "PARTIAL"

    return {
        "grades": grades,
        "a5_verdict": a5_verdict,
        "common_certificate_slot_status": slot_status,
        "link1_global_verdict": "LINK1-CONDITIONAL",
        "core_link_1_status": "PARTIAL",
        "link1_full_pass_granted": False,
    }
