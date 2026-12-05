"""Acyclic Amendment 01 guarded verdict wrapper for Wave 25 Lane B9.

Preserves frozen Task-0 verdict.py (115b043f) untouched and adds strict
re-checks for:
  - exact w[2] phase relation (s2 - s1) * Re(tau)_2shell = (1/20) * 10 = 1/2
    alongside design_gate.json's w2_re_tau_exact = '1/2' phase-shift pin;
  - automatic primitivity of L_min -> Lambda_K3 via exhaustive 80-element
    discriminant check (exactly 2 isotropic elements: (0,0) and (0,20));
  - explicit 22x22 unimodular even K3 gluing (det = -1, all_even = True,
    |det(H22)| = 1/80) and constructive saturation by 4 mutually orthogonal
    norm-(-2) Freed-Witten fluxes (Gram = -2 I_4).
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any

from verdict import evaluate_verdict as evaluate_task0_verdict


EXPECTED_FOUR_GRAM = [
    [-2, 0, 0, 0],
    [0, -2, 0, 0],
    [0, 0, -2, 0],
    [0, 0, 0, -2],
]


def evaluate_guarded_verdict(
    summary: dict[str, Any],
    gate: dict[str, Any],
    amendment: dict[str, Any],
) -> dict[str, Any]:
    """Fail-closed guarded evaluation layering Amendment 01 over frozen Task-0 verdict.py."""
    base = evaluate_task0_verdict(summary, gate)
    extra_errors: list[str] = list(base.get("errors", []))

    if not isinstance(amendment, dict):
        extra_errors.append("amendment must be a dict")
    else:
        w2_clar = amendment.get("w2_re_tau_clarification", {})
        w3 = summary.get("W3_gauge_instanton_tadpole", {})
        w2 = summary.get("W2_nikulin_lattice", {})

        # 1. Verify exact w[2] phase identity (s2 - s1) * Re(tau)_2shell == 1/2,
        #    canonical renamed witness label, and solved 80-digit Re(tau) rows
        try:
            s1 = Fraction(w3.get("w2_s1_exact", ""))
            s2 = Fraction(w3.get("w2_s2_exact", ""))
            re_tau_2s = Fraction(w3.get("w2_two_shell_re_tau_exact", ""))
            phase = Fraction(w3.get("w2_re_tau_exact", ""))
            if s1 != Fraction(w2_clar["s1_exact"]):
                extra_errors.append(f"AMEND01 s1 mismatch: {s1}")
            if s2 != Fraction(w2_clar["s2_exact"]):
                extra_errors.append(f"AMEND01 s2 mismatch: {s2}")
            if re_tau_2s != Fraction(w2_clar["two_shell_re_tau_exact"]):
                extra_errors.append(f"AMEND01 Re(tau)_2shell mismatch: {re_tau_2s}")
            if (s2 - s1) * re_tau_2s != phase or phase != Fraction(1, 2):
                extra_errors.append(
                    f"AMEND01 phase identity failed: ({s2}-{s1})*{re_tau_2s} != {phase}"
                )
            if w3.get("w2_canonical_witness_label") != w2_clar["canonical_witness_label"]:
                extra_errors.append(
                    f"AMEND01 canonical witness label mismatch: {w3.get('w2_canonical_witness_label')!r}"
                )
            if w3.get("w2_five_shell_tau_re") != w2_clar["five_shell_tau_re"]:
                extra_errors.append(
                    f"AMEND01 five_shell_tau_re mismatch: {w3.get('w2_five_shell_tau_re')!r}"
                )
            if w3.get("w2_covariant_DW_tau_re") != w2_clar["covariant_DW_tau_re"]:
                extra_errors.append(
                    f"AMEND01 covariant_DW_tau_re mismatch: {w3.get('w2_covariant_DW_tau_re')!r}"
                )
        except (ValueError, ZeroDivisionError, KeyError, TypeError) as exc:
            extra_errors.append(f"AMEND01 w[2] phase check failed: {exc}")

        # 2. Verify automatic primitivity + explicit 22x22 K3 gluing + 4-flux saturation
        if w2.get("isotropic_elements_count") != 2:
            extra_errors.append("AMEND01 requires isotropic_elements_count == 2")
        if w2.get("unique_nontrivial_isotropic_equals_half_f_i10") is not True:
            extra_errors.append(
                "AMEND01 requires unique_nontrivial_isotropic_equals_half_f_i10 == True"
            )
        if w2.get("g_k3_det") != -1 or w2.get("g_k3_all_even") is not True:
            extra_errors.append("AMEND01 requires explicit 22x22 K3 gluing det=-1 and all_even=True")
        try:
            if abs(Fraction(w2.get("det_h22", ""))) != Fraction(1, 80):
                extra_errors.append("AMEND01 requires |det(H22)| == 1/80")
        except (ValueError, ZeroDivisionError, TypeError) as exc:
            extra_errors.append(f"AMEND01 det_h22 parse failed: {exc}")
        if w2.get("four_orthogonal_norm_minus2_gram") != EXPECTED_FOUR_GRAM:
            extra_errors.append("AMEND01 requires four_orthogonal_norm_minus2_gram == -2 I_4")

    if extra_errors:
        return {
            "verdict": "INCONCLUSIVE_OPEN",
            "task0_verdict": base.get("verdict"),
            "link3_full_pass_claimed": False,
            "whitney_viable": False,
            "nonambient_viable": False,
            "amendment_id": "AMEND01",
            "errors": extra_errors,
        }

    out = dict(base)
    out["task0_verdict"] = base["verdict"]
    out["amendment_id"] = "AMEND01"
    out["errors"] = []
    return out
