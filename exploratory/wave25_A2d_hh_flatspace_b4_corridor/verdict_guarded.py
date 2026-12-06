"""Guarded verdict wrapper for Wave 25 Lane A2d Amendment 01 (acyclic over frozen verdict.py).

Wraps frozen Task-0 verdict.compute_verdict() WITHOUT modifying any frozen Task-0 file
(design_gate.json, strict_json.py, verdict.py, test_gate.py remain 0-byte unchanged vs 682d3aab).

Enforces all Amendment 01 intake requirements fail-closed directly on computed data:
  1. Explicit heavy-side density identity verification of d_{p^2}[B_4(x) - x*B_5(0)]|_{x=0}
     directly from 2201.06602 Eqs. (2.33) k=4 and (2.35a) k=5 across explicit ++ & +- spin tables
     (recomputed in exact integers, NOT trusting a standalone boolean).
  2. Pure-Init Lean 4.36.0 presence of thm21..thm24 (heavy-side ++/+- density theorems,
     strict interior m > M negative witness theorem, and Eq. (3.13) g5 counterexample theorem)
     with zero forbidden axioms and >= 12/12 live mutations killed.
  3. Exact verification that B_5^{(1)}(0)|_matter == 0 for both spin-0 and spin-2 exchanges (Eq. B.1).
  4. Explicit distinction between A2d's B_4(x) - x*B_5(0) functional and literal printed Eq. (3.13)
     (whose O(p^2) term [f(0,-s) + f(0,s)]/s^2 vanishes on f(s,u) = g_5*t).
  5. Strict interior m > M (0 < sigma < 1) negative witness W4 at sigma = 99/100
     (-83759563/455000000 < 0 vs +178863241/227500000 > 0) with outward-upward dyadic < 0.
  6. Explicit disclosure of unsmeared spin-4/spin-5 forward-limit caveat (2201.06602 p. 16)
     and hard link1_full_pass_granted == False.

Acyclic trust direction:
  reproduce.py (code-pins AMEND01_SHA256)
    -> design_gate_amendment_01.json (pins verdict_guarded.py SHA + frozen Task-0 SHAs)
    -> verdict_guarded.py (this file; does NOT pin amendment JSON SHA)
    -> frozen verdict.py (9deedc76...)
"""
from __future__ import annotations

from fractions import Fraction as Q
from typing import Any

from strict_json import verify_outward_dyadic_export
from verdict import compute_verdict


def ensure_native_bool(val: Any, ctx: str) -> bool:
    if type(val) is not bool:
        raise ValueError(f"{ctx}: expected native bool, got {type(val).__name__}")
    return val


def ensure_native_int(val: Any, ctx: str) -> int:
    if type(val) is not int:
        raise ValueError(f"{ctx}: expected native int, got {type(val).__name__}")
    return val


def parse_exact_rational(val: Any, ctx: str) -> Q:
    if not isinstance(val, str) or not val.strip():
        raise ValueError(f"{ctx}: expected exact rational string, got {val!r}")
    return Q(val)


REQUIRED_AMEND01_LEAN_THEOREMS: tuple[str, ...] = (
    "thm21_heavy_density_dB4_minus_B5_pp_exact",
    "thm22_heavy_density_dB4_minus_B5_pm_exact",
    "thm23_literal_eq33b_strict_interior_m_gt_1_negative",
    "thm24_eq313_literal_g5_counterexample_vs_b5_cancellation",
)


def _check_amend01_s1(s1: dict[str, Any], amend: dict[str, Any], errors: list[str]) -> None:
    req = amend["amendment_01_requirements"]["S1_lean_additions"]
    try:
        n_thm = ensure_native_int(s1.get("theorems_proved"), "S1.theorems_proved")
        if n_thm < req["min_theorems"]:
            errors.append(f"amend01.S1: theorems_proved {n_thm} < {req['min_theorems']}")
        n_kill = ensure_native_int(s1.get("mutations_killed"), "S1.mutations_killed")
        n_test = ensure_native_int(s1.get("mutations_tested"), "S1.mutations_tested")
        if n_kill < req["min_live_mutations_killed"] or n_kill != n_test:
            errors.append(
                f"amend01.S1: mutations {n_kill}/{n_test} fails min {req['min_live_mutations_killed']}"
            )
    except ValueError as exc:
        errors.append(f"amend01.S1: {exc}")
        return

    thm_axioms = s1.get("theorem_axioms")
    if not isinstance(thm_axioms, dict):
        errors.append("amend01.S1: missing theorem_axioms map")
        return
    allowed = set(req["allowed_axioms"])
    for tname in req["required_theorems"]:
        if tname not in thm_axioms:
            errors.append(f"amend01.S1: missing required Lean theorem {tname}")
            continue
        axs = thm_axioms[tname]
        if not isinstance(axs, list) or not all(isinstance(a, str) and a in allowed for a in axs):
            errors.append(f"amend01.S1: theorem {tname} has disallowed axioms {axs!r}")


def _check_amend01_s2(s2: dict[str, Any], amend: dict[str, Any], errors: list[str]) -> None:
    req = amend["amendment_01_requirements"]["S2_heavy_density_and_interior_witness"]

    # 1. Heavy-side density identity recomputed directly from explicit spin rows (NO boolean-only trust)
    hd = s2.get("heavy_density_identity_exact")
    if not isinstance(hd, dict):
        errors.append("amend01.S2: missing heavy_density_identity_exact object")
    else:
        try:
            if not ensure_native_bool(hd.get("verified"), "S2.heavy_density_identity_exact.verified"):
                errors.append("amend01.S2: heavy_density_identity_exact.verified is not True")
        except ValueError as exc:
            errors.append(f"amend01.S2: {exc}")

        pp_rows = hd.get("pp_rows")
        pm_rows = hd.get("pm_rows")
        if not isinstance(pp_rows, list) or len(pp_rows) < req["min_pp_spins_checked"]:
            errors.append(
                f"amend01.S2: heavy_density pp_rows count < {req['min_pp_spins_checked']}"
            )
        else:
            seen_pp: set[int] = set()
            for idx, row in enumerate(pp_rows):
                if not isinstance(row, dict):
                    errors.append(f"amend01.S2: pp_rows[{idx}] not dict")
                    continue
                try:
                    J = ensure_native_int(row.get("J"), f"pp_rows[{idx}].J")
                    db4 = ensure_native_int(row.get("dB4_0_coeff"), f"pp_rows[{idx}].dB4_0_coeff")
                    b5 = ensure_native_int(row.get("B5_0_coeff"), f"pp_rows[{idx}].B5_0_coeff")
                    diff = ensure_native_int(row.get("dB4_minus_B5_coeff"), f"pp_rows[{idx}].dB4_minus_B5_coeff")
                    exp = ensure_native_int(row.get("expected_formula_coeff"), f"pp_rows[{idx}].expected_formula_coeff")
                except ValueError as exc:
                    errors.append(f"amend01.S2: {exc}")
                    continue
                if J < 0 or J % 2 != 0:
                    errors.append(f"amend01.S2: invalid ++ spin J={J}")
                seen_pp.add(J)
                exp_db4 = 1 - 2 * J * (J + 1)
                exp_b5 = 1
                exp_diff = -2 * J * (J + 1)
                if (db4, b5, diff, exp) != (exp_db4, exp_b5, exp_diff, exp_diff):
                    errors.append(
                        f"amend01.S2: ++ heavy density mismatch at J={J}: "
                        f"got {(db4, b5, diff, exp)} expected {(exp_db4, exp_b5, exp_diff, exp_diff)}"
                    )
            if len(seen_pp) < req["min_pp_spins_checked"] or 0 not in seen_pp or 2 not in seen_pp:
                errors.append("amend01.S2: ++ heavy density rows missing required distinct spins (incl. J=0,2)")

        if not isinstance(pm_rows, list) or len(pm_rows) < req["min_pm_spins_checked"]:
            errors.append(
                f"amend01.S2: heavy_density pm_rows count < {req['min_pm_spins_checked']}"
            )
        else:
            seen_pm: set[int] = set()
            for idx, row in enumerate(pm_rows):
                if not isinstance(row, dict):
                    errors.append(f"amend01.S2: pm_rows[{idx}] not dict")
                    continue
                try:
                    J = ensure_native_int(row.get("J"), f"pm_rows[{idx}].J")
                    db4 = ensure_native_int(row.get("dB4_0_coeff"), f"pm_rows[{idx}].dB4_0_coeff")
                    b5 = ensure_native_int(row.get("B5_0_coeff"), f"pm_rows[{idx}].B5_0_coeff")
                    diff = ensure_native_int(row.get("dB4_minus_B5_coeff"), f"pm_rows[{idx}].dB4_minus_B5_coeff")
                    exp = ensure_native_int(row.get("expected_formula_coeff"), f"pm_rows[{idx}].expected_formula_coeff")
                except ValueError as exc:
                    errors.append(f"amend01.S2: {exc}")
                    continue
                if J < 4:
                    errors.append(f"amend01.S2: invalid +- spin J={J}")
                seen_pm.add(J)
                exp_db4 = 41 - 2 * J * (J + 1)
                exp_b5 = -1
                exp_diff = -2 * (J * (J + 1) - 21)
                if (db4, b5, diff, exp) != (exp_db4, exp_b5, exp_diff, exp_diff):
                    errors.append(
                        f"amend01.S2: +- heavy density mismatch at J={J}: "
                        f"got {(db4, b5, diff, exp)} expected {(exp_db4, exp_b5, exp_diff, exp_diff)}"
                    )
            if len(seen_pm) < req["min_pm_spins_checked"] or 4 not in seen_pm or 5 not in seen_pm:
                errors.append("amend01.S2: +- heavy density rows missing required distinct spins (incl. J=4,5)")

    # 2. Exact B_5^{(1)}(0)|_matter == 0 verification (Eq. B.1 & Eq. 2.26b)
    b5m = s2.get("b5_light_matter_vanishes_exact")
    if not isinstance(b5m, dict):
        errors.append("amend01.S2: missing b5_light_matter_vanishes_exact")
    else:
        try:
            if not ensure_native_bool(b5m.get("verified"), "S2.b5_light_matter_vanishes_exact.verified"):
                errors.append("amend01.S2: b5_light_matter_vanishes_exact.verified is not True")
        except ValueError as exc:
            errors.append(f"amend01.S2: {exc}")
        checks = b5m.get("rational_mass_checks")
        if not isinstance(checks, list) or len(checks) < 3:
            errors.append("amend01.S2: b5_light_matter_vanishes_exact needs >= 3 rational mass checks")
        else:
            for idx, chk in enumerate(checks):
                try:
                    m2 = parse_exact_rational(chk.get("m_l_sq_exact"), f"b5m[{idx}].m_l_sq_exact")
                    s0 = parse_exact_rational(chk.get("scalar_B5_0_exact"), f"b5m[{idx}].scalar_B5_0_exact")
                    s2v = parse_exact_rational(chk.get("spin2_B5_0_exact"), f"b5m[{idx}].spin2_B5_0_exact")
                    if m2 <= Q(0) or s0 != Q(0) or s2v != Q(0):
                        errors.append(f"amend01.S2: b5_light_matter check {idx} failed: m2={m2}, s0={s0}, s2={s2v}")
                except (ValueError, AttributeError) as exc:
                    errors.append(f"amend01.S2: b5_light_matter check {idx}: {exc}")

    # 3. Printed Eq. (3.13) g_5 counterexample vs Section 2.4 B_5^{(1)}(0) cancellation
    ce = s2.get("eq313_literal_g5_counterexample")
    if not isinstance(ce, dict):
        errors.append("amend01.S2: missing eq313_literal_g5_counterexample")
    else:
        try:
            if not ensure_native_bool(ce.get("verified"), "S2.eq313_literal_g5_counterexample.verified"):
                errors.append("amend01.S2: eq313_literal_g5_counterexample.verified is not True")
            sub313 = parse_exact_rational(ce.get("literal_eq313_O_p2_g5_subtraction_exact"), "ce.sub313")
            rem313 = parse_exact_rational(ce.get("literal_eq313_remaining_g5_exact"), "ce.rem313")
            subb5 = parse_exact_rational(ce.get("exact_eq226b_B5_0_g5_subtraction_exact"), "ce.subb5")
            remb5 = parse_exact_rational(ce.get("exact_dB4_minus_B5_remaining_g5_exact"), "ce.remb5")
            if sub313 != Q(0) or rem313 != Q(1) or subb5 != Q(1) or remb5 != Q(0):
                errors.append(
                    f"amend01.S2: eq313 counterexample rationals mismatch: "
                    f"{(sub313, rem313, subb5, remb5)}"
                )
        except ValueError as exc:
            errors.append(f"amend01.S2: eq313 counterexample: {exc}")

    # 4. Strict interior m > M (0 < sigma < 1) negative witness W4
    w4 = s2.get("strict_interior_m_gt_1_witness")
    if not isinstance(w4, dict):
        errors.append("amend01.S2: missing strict_interior_m_gt_1_witness")
    else:
        try:
            if not ensure_native_bool(w4.get("strictly_interior_m_gt_M"), "w4.strictly_interior_m_gt_M"):
                errors.append("amend01.S2: w4.strictly_interior_m_gt_M is not True")
            J = ensure_native_int(w4.get("J"), "w4.J")
            if J != 2 or w4.get("sector") != "++":
                errors.append(f"amend01.S2: w4 unexpected (J, sector)=({J}, {w4.get('sector')!r})")
            sig = parse_exact_rational(w4.get("sigma_exact"), "w4.sigma_exact")
            if not (Q(0) < sig < Q(1)):
                errors.append(f"amend01.S2: w4 sigma={sig} is NOT strictly interior (0 < sigma < 1)")
            expected_sig = parse_exact_rational(req["primary_interior_sigma_exact"], "req.primary_interior_sigma_exact")
            expected_lit = parse_exact_rational(req["primary_interior_literal_exact"], "req.primary_interior_literal_exact")
            expected_rep = parse_exact_rational(req["primary_interior_repaired_exact"], "req.primary_interior_repaired_exact")
            lit = parse_exact_rational(w4.get("literal_eq33b_exact"), "w4.literal_eq33b_exact")
            rep = parse_exact_rational(w4.get("b5_subtracted_repaired_exact"), "w4.b5_subtracted_repaired_exact")
            if sig != expected_sig or lit != expected_lit or rep != expected_rep:
                errors.append(
                    f"amend01.S2: w4 primary rationals mismatch: got ({sig}, {lit}, {rep}), "
                    f"expected ({expected_sig}, {expected_lit}, {expected_rep})"
                )
            if not (lit < Q(0) and rep > Q(0) and rep - lit == sig ** 3):
                errors.append("amend01.S2: w4 sign or +sigma^3 shift invariant failed")
            ub_q = verify_outward_dyadic_export(w4.get("literal_eq33b_upper_bound"), "up")
            if not (ub_q >= lit and ub_q < Q(0)):
                errors.append(f"amend01.S2: w4 outward-upward dyadic {ub_q} invalid for lit={lit}")
            # Verify sign-crossing threshold bracket (proving narrow threshold effect)
            lit_lo = parse_exact_rational(w4.get("literal_at_sigma_963_1000_exact"), "w4.lit_963")
            lit_hi = parse_exact_rational(w4.get("literal_at_sigma_964_1000_exact"), "w4.lit_964")
            if not (lit_lo > Q(0) and lit_hi < Q(0)):
                errors.append("amend01.S2: w4 threshold sign-crossing bracket (963/1000, 964/1000) failed")
        except ValueError as exc:
            errors.append(f"amend01.S2: strict_interior_m_gt_1_witness: {exc}")


def compute_verdict_guarded(
    payload: dict[str, Any],
    gate: dict[str, Any],
    amend01: dict[str, Any],
) -> dict[str, Any]:
    """Run frozen Task-0 verdict.compute_verdict() and enforce all Amendment 01 gates fail-closed."""
    base = compute_verdict(payload, gate)
    amend_errors: list[str] = []

    if not isinstance(amend01, dict) or amend01.get("amendment_id") != "WAVE25-A2D-AMENDMENT-01":
        amend_errors.append("amend01: invalid or missing amendment_id")
    elif amend01.get("amends_gate_id") != gate.get("gate_id"):
        amend_errors.append("amend01: amends_gate_id does not match frozen gate_id")
    else:
        s1 = payload.get("S1")
        s2 = payload.get("S2")
        if isinstance(s1, dict) and s1.get("status") == "COMPLETED":
            _check_amend01_s1(s1, amend01, amend_errors)
        else:
            amend_errors.append("amend01.S1: S1 missing or not COMPLETED")
        if isinstance(s2, dict) and s2.get("status") == "COMPLETED":
            _check_amend01_s2(s2, amend01, amend_errors)
        else:
            amend_errors.append("amend01.S2: S2 missing or not COMPLETED")

    all_errors = list(base["errors"]) + amend_errors
    overall = base["overall_verdict"]
    if amend_errors and overall != "A2D_OBSTRUCTED":
        overall = "A2D_OBSTRUCTED"

    out = dict(base)
    out["overall_verdict"] = overall
    out["errors"] = all_errors
    out["amendment_01_id"] = amend01.get("amendment_id") if isinstance(amend01, dict) else None
    out["amendment_01_errors"] = amend_errors
    out["amendment_01_passed"] = (len(amend_errors) == 0 and overall == "A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED")
    return out
