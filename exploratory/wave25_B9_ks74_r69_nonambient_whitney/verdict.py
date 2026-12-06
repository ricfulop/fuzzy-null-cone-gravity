"""Frozen Task-0 fail-closed verdict engine for Wave 25 Lane B9.

Evaluates whether KS_74_4_28 R69 w[2] admits a consistent non-ambient
Noether-Lefschetz flux and/or Whitney brane escape from the fluxless SO(8)
obstruction on D_96, without trusting raw boolean flags alone.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any


ALLOWED_WHITNEY_MODES = frozenset(
    {
        "FORCED_FACTORIZED",
        "BASE_LOCUS_PARTIAL_RECOMBINATION",
        "GENUINE_NONFACTORIZED_WHITNEY",
    }
)

ALLOWED_NIKULIN_STATUS = frozenset(
    {
        "EXISTS_ORTHOGONAL_GLUE",
        "OBSTRUCTED_NON_DUAL",
        "OBSTRUCTED_NO_NEGATIVE_VECTOR",
    }
)


def _is_native_int(val: Any) -> bool:
    return type(val) is int


def _parse_frac(val: Any, label: str, errors: list[str]) -> Fraction | None:
    if not isinstance(val, str) or not val.strip():
        errors.append(f"{label}: expected non-empty exact rational string, got {val!r}")
        return None
    try:
        return Fraction(val)
    except (ValueError, ZeroDivisionError) as exc:
        errors.append(f"{label}: invalid rational string {val!r}: {exc}")
        return None


def evaluate_verdict(summary: dict[str, Any], gate: dict[str, Any]) -> dict[str, Any]:
    """Fail-closed evaluation of Lane B9 evidence against frozen design_gate.json."""
    errors: list[str] = []

    if not isinstance(summary, dict) or not isinstance(gate, dict):
        return {
            "verdict": "INCONCLUSIVE_OPEN",
            "link3_full_pass_claimed": False,
            "whitney_viable": False,
            "nonambient_viable": False,
            "errors": ["summary and gate must be dicts"],
        }

    thresholds = gate.get("thresholds", {})
    policy = gate.get("compute_policy", {})
    pinned_gate = gate.get("pinned_inputs", {})
    target = gate.get("target_physics", {})

    # 1. Provenance & compute policy checks
    prov = summary.get("provenance", {})
    if not isinstance(prov, dict):
        errors.append("provenance section missing")
    else:
        if prov.get("remote_spend_usd") != 0 or not _is_native_int(
            prov.get("remote_spend_usd")
        ):
            errors.append("provenance.remote_spend_usd must be native int 0")
        if prov.get("tracked_runs_count") != 0 or not _is_native_int(
            prov.get("tracked_runs_count")
        ):
            errors.append("provenance.tracked_runs_count must be native int 0")
        if prov.get("link3_full_pass_claimed") is not False:
            errors.append("provenance.link3_full_pass_claimed must be False")
        if prov.get("max_cpu_threads_used", 99) > policy.get("max_cpu_threads", 1):
            errors.append("provenance.max_cpu_threads_used exceeds compute policy")

        observed_pins = prov.get("pinned_input_sha256", {})
        if not isinstance(observed_pins, dict):
            errors.append("provenance.pinned_input_sha256 missing")
        else:
            for key, spec in pinned_gate.items():
                expected_sha = spec["sha256"]
                if observed_pins.get(key) != expected_sha:
                    errors.append(
                        f"pinned input mismatch for {key}: "
                        f"got {observed_pins.get(key)!r}, expected {expected_sha!r}"
                    )

    # 2. Task W1: Exact Cox-ring Whitney factorization & base locus
    w1 = summary.get("W1_whitney_cox_ring", {})
    r69_whitney_mode: str | None = None
    delta_q_whitney: Fraction | None = None
    whitney_flux_d3: Fraction | None = None
    whitney_e3_clean = False
    whitney_fw_clean = False
    if not isinstance(w1, dict) or w1.get("status") != "COMPLETED":
        errors.append("W1_whitney_cox_ring not COMPLETED")
    else:
        r69_whitney_mode = w1.get("r69_whitney_mode")
        if r69_whitney_mode not in ALLOWED_WHITNEY_MODES:
            errors.append(f"W1 invalid r69_whitney_mode: {r69_whitney_mode!r}")

        monomial_counts = w1.get("r69_d96_h0_counts", {})
        req_degs = thresholds.get("min_whitney_degrees_checked", [1, 2, 4, 6, 8])
        if not isinstance(monomial_counts, dict):
            errors.append("W1 r69_d96_h0_counts missing")
        else:
            for deg in req_degs:
                val = monomial_counts.get(str(deg))
                if not _is_native_int(val) or val < 1:
                    errors.append(f"W1 missing or invalid h0 count for degree {deg}")

        delta_q_whitney = _parse_frac(
            w1.get("delta_q_d3_whitney_quotient"), "W1.delta_q_d3_whitney_quotient", errors
        )
        whitney_flux_d3 = _parse_frac(
            w1.get("whitney_min_flux_d3_quotient"),
            "W1.whitney_min_flux_d3_quotient",
            errors,
        )
        if r69_whitney_mode == "FORCED_FACTORIZED" and delta_q_whitney != Fraction(0):
            errors.append(
                "W1 inconsistency: FORCED_FACTORIZED must have delta_q_d3_whitney_quotient == '0'"
            )
        if whitney_flux_d3 is not None and whitney_flux_d3 < 0:
            errors.append("W1 whitney_min_flux_d3_quotient must be >= 0")

        whitney_e3_clean = w1.get("whitney_e3_clean") is True
        whitney_fw_clean = w1.get("whitney_fw_clean") is True
        if not isinstance(w1.get("whitney_e3_clean"), bool):
            errors.append("W1 whitney_e3_clean must be bool")
        if not isinstance(w1.get("whitney_fw_clean"), bool):
            errors.append("W1 whitney_fw_clean must be bool")

    # 3. Task W2: Exact H^2(D_96, Z) / K3 blowdown / Nikulin discriminant form
    w2 = summary.get("W2_nikulin_lattice", {})
    nikulin_status: str | None = None
    orth_min_neg_norm: Fraction | None = None
    if not isinstance(w2, dict) or w2.get("status") != "COMPLETED":
        errors.append("W2_nikulin_lattice not COMPLETED")
    else:
        for field, expected in [
            ("d96_ambient_rank", thresholds["d96_ambient_rank"]),
            ("d96_m1_count", thresholds["d96_m1_count"]),
            ("k3_min_ambient_rank", thresholds["k3_min_ambient_rank"]),
            ("k3_orth_rank", thresholds["k3_orth_rank"]),
        ]:
            val = w2.get(field)
            if not _is_native_int(val) or val != expected:
                errors.append(f"W2.{field}: got {val!r}, expected {expected!r}")

        if w2.get("k3_min_even_verified") is not True:
            errors.append("W2.k3_min_even_verified must be True")
        if w2.get("f_i10_primitive_verified") is not True:
            errors.append("W2.f_i10_primitive_verified must be True")
        if not isinstance(w2.get("f_i10_half_in_dual_amb"), bool):
            errors.append("W2.f_i10_half_in_dual_amb must be bool")

        nikulin_status = w2.get("nikulin_existence_status")
        if nikulin_status not in ALLOWED_NIKULIN_STATUS:
            errors.append(f"W2 invalid nikulin_existence_status: {nikulin_status!r}")

        if nikulin_status == "EXISTS_ORTHOGONAL_GLUE":
            if w2.get("f_i10_half_in_dual_amb") is not True:
                errors.append(
                    "W2 inconsistency: EXISTS_ORTHOGONAL_GLUE requires f_i10_half_in_dual_amb == True"
                )
            orth_min_neg_norm = _parse_frac(
                w2.get("orth_min_neg_norm_lower_bound"),
                "W2.orth_min_neg_norm_lower_bound",
                errors,
            )
            if orth_min_neg_norm is not None and orth_min_neg_norm <= 0:
                errors.append(
                    "W2.orth_min_neg_norm_lower_bound must be > 0 for orthogonal negative vector"
                )
        elif nikulin_status == "OBSTRUCTED_NON_DUAL":
            if w2.get("f_i10_half_in_dual_amb") is not False:
                errors.append(
                    "W2 inconsistency: OBSTRUCTED_NON_DUAL requires f_i10_half_in_dual_amb == False"
                )

    # 4. Task W3: Gauge-theoretic, instanton, & w[2] tadpole audit
    w3 = summary.get("W3_gauge_instanton_tadpole", {})
    w2_q_pfv: Fraction | None = None
    w2_l_net: Fraction | None = None
    min_flux_d3: Fraction | None = None
    nonambient_d_flat = False
    r69_rank_restored = False
    r69_e3_zero_chiral = False
    if not isinstance(w3, dict) or w3.get("status") != "COMPLETED":
        errors.append("W3_gauge_instanton_tadpole not COMPLETED")
    else:
        w2_q_pfv = _parse_frac(w3.get("w2_q_pfv_quotient"), "W3.w2_q_pfv_quotient", errors)
        w2_l_net = _parse_frac(
            w3.get("w2_case1_l_net_quotient"), "W3.w2_case1_l_net_quotient", errors
        )
        w2_headroom = _parse_frac(
            w3.get("w2_case1_headroom_quotient"), "W3.w2_case1_headroom_quotient", errors
        )
        w2_re_tau = _parse_frac(w3.get("w2_re_tau_exact"), "W3.w2_re_tau_exact", errors)

        if w2_q_pfv != Fraction(target["w2_q_pfv_quotient"]):
            errors.append("W3.w2_q_pfv_quotient mismatch against frozen target")
        if w2_l_net != Fraction(target["w2_case1_l_net_quotient"]):
            errors.append("W3.w2_case1_l_net_quotient mismatch against frozen target")
        if w2_headroom != Fraction(target["w2_case1_headroom_quotient"]):
            errors.append("W3.w2_case1_headroom_quotient mismatch against frozen target")
        if w2_q_pfv is not None and w2_l_net is not None and w2_headroom is not None:
            if w2_l_net - w2_q_pfv != w2_headroom:
                errors.append("W3 arithmetic mismatch: l_net - q_pfv != headroom")
        if w2_re_tau != Fraction(target["w2_re_tau_exact"]):
            errors.append("W3.w2_re_tau_exact must equal 1/2")

        rk = w3.get("r69_delta_nonzero_rank")
        e3_clean = w3.get("r69_rigid_e3_zero_chiral_count")
        o7_clean = w3.get("r69_rigid_o7_zero_chiral_count")
        if not _is_native_int(rk):
            errors.append("W3.r69_delta_nonzero_rank must be native int")
        if not _is_native_int(e3_clean):
            errors.append("W3.r69_rigid_e3_zero_chiral_count must be native int")
        if not _is_native_int(o7_clean):
            errors.append("W3.r69_rigid_o7_zero_chiral_count must be native int")

        r69_rank_restored = rk == thresholds["r69_full_bulk_rank"]
        r69_e3_zero_chiral = (
            e3_clean == thresholds["r69_rigid_e3_total"]
            and o7_clean == thresholds["r69_rigid_o7_total"]
        )

        if not isinstance(w3.get("d_term_flat_entire_kahler_cone"), bool):
            errors.append("W3.d_term_flat_entire_kahler_cone must be bool")
        nonambient_d_flat = w3.get("d_term_flat_entire_kahler_cone") is True

        # Cross-consistency between W2 and W3
        if nonambient_d_flat and nikulin_status != "EXISTS_ORTHOGONAL_GLUE":
            errors.append(
                "W2/W3 inconsistency: d_term_flat_entire_kahler_cone requires EXISTS_ORTHOGONAL_GLUE"
            )

        min_flux_d3 = _parse_frac(
            w3.get("min_nonambient_flux_d3_quotient"),
            "W3.min_nonambient_flux_d3_quotient",
            errors,
        )
        if min_flux_d3 is not None and min_flux_d3 < 0:
            errors.append("W3.min_nonambient_flux_d3_quotient must be >= 0")

    # 5. Task W4: Cross-geometry controls
    w4 = summary.get("W4_cross_geometry_controls", {})
    if not isinstance(w4, dict) or w4.get("status") != "COMPLETED":
        errors.append("W4_cross_geometry_controls not COMPLETED")
    else:
        ctrl_n = w4.get("controls_checked")
        if not _is_native_int(ctrl_n) or ctrl_n < thresholds["min_controls_checked"]:
            errors.append("W4.controls_checked below threshold")
        if w4.get("r11_d99_checked") is not True or w4.get("r13_d99_checked") is not True:
            errors.append("W4 must check both R11 and R13 D_99 controls")
        if w4.get("ks106_d140_checked") is not True:
            errors.append("W4 must check KS_106_4_17 D_140 smooth K3 control")
        if w4.get("ks106_k3_e3_count") != thresholds["ks106_k3_intersecting_e3_count"]:
            errors.append("W4.ks106_k3_e3_count mismatch (expected 19)")

    # 6. Task W5: Independent zero-import verification & Pure-Init Lean 4.36.0
    w5 = summary.get("W5_crosscheck_and_lean", {})
    if not isinstance(w5, dict) or w5.get("status") != "COMPLETED":
        errors.append("W5_crosscheck_and_lean not COMPLETED")
    else:
        if w5.get("zero_import_crosscheck_pass") is not True:
            errors.append("W5.zero_import_crosscheck_pass must be True")
        for key, min_val in [
            ("lean_theorems_proved", thresholds["min_lean_theorems"]),
            ("lean_live_mutations_rejected", thresholds["min_lean_live_mutations"]),
        ]:
            val = w5.get(key)
            if not _is_native_int(val) or val < min_val:
                errors.append(f"W5.{key} below threshold {min_val}: {val!r}")
        if w5.get("lean_live_mutations_rejected") != w5.get("lean_live_mutations_total"):
            errors.append("W5: not all Lean live mutations were rejected")
        for key, max_val in [
            ("lean_classical_choice_count", thresholds["max_lean_classical_choice"]),
            ("lean_warnings", thresholds["max_lean_warnings"]),
            ("lean_sorry_count", thresholds["max_lean_sorry"]),
        ]:
            val = w5.get(key)
            if not _is_native_int(val) or val > max_val:
                errors.append(f"W5.{key} exceeds max {max_val}: {val!r}")

    # 7. Task W6: Packaging, figure, & leaf-tamper custody
    w6 = summary.get("W6_packaging", {})
    if not isinstance(w6, dict) or w6.get("status") != "COMPLETED":
        errors.append("W6_packaging not COMPLETED")
    else:
        if w6.get("figure_dpi") != thresholds["figure_dpi"]:
            errors.append("W6.figure_dpi must equal 300")
        if w6.get("figure_arial_only") is not True:
            errors.append("W6.figure_arial_only must be True")
        if w6.get("banned_token_count") != thresholds["max_banned_tokens"]:
            errors.append("W6.banned_token_count must be 0")
        if w6.get("handoff_leaf_tamper_verified") is not True:
            errors.append("W6.handoff_leaf_tamper_verified must be True")

    if errors:
        return {
            "verdict": "INCONCLUSIVE_OPEN",
            "link3_full_pass_claimed": False,
            "whitney_viable": False,
            "nonambient_viable": False,
            "errors": errors,
        }

    assert w2_q_pfv is not None and w2_l_net is not None
    assert delta_q_whitney is not None and whitney_flux_d3 is not None
    assert min_flux_d3 is not None

    whitney_viable = (
        r69_whitney_mode in {"GENUINE_NONFACTORIZED_WHITNEY", "BASE_LOCUS_PARTIAL_RECOMBINATION"}
        and whitney_e3_clean
        and whitney_fw_clean
        and (w2_q_pfv + whitney_flux_d3 <= w2_l_net + delta_q_whitney)
    )

    nonambient_viable = (
        nikulin_status == "EXISTS_ORTHOGONAL_GLUE"
        and r69_rank_restored
        and r69_e3_zero_chiral
        and nonambient_d_flat
        and (w2_q_pfv + min_flux_d3 <= w2_l_net)
    )

    if whitney_viable:
        verdict = "NONAMBIENT_OR_WHITNEY_ESCAPE_VIABLE_CONDITIONAL"
    elif nonambient_viable and r69_whitney_mode in {
        "FORCED_FACTORIZED",
        "BASE_LOCUS_PARTIAL_RECOMBINATION",
    }:
        verdict = "WHITNEY_FORCED_FACTORIZED_NONAMBIENT_ONLY_CONDITIONAL"
    elif nonambient_viable:
        verdict = "NONAMBIENT_OR_WHITNEY_ESCAPE_VIABLE_CONDITIONAL"
    else:
        verdict = "ESCAPE_OBSTRUCTED_ON_R69_D96"

    return {
        "verdict": verdict,
        "link3_full_pass_claimed": False,
        "whitney_viable": whitney_viable,
        "nonambient_viable": nonambient_viable,
        "whitney_net_margin_quotient": str(
            (w2_l_net + delta_q_whitney) - (w2_q_pfv + whitney_flux_d3)
        ),
        "nonambient_net_margin_quotient": str(w2_l_net - (w2_q_pfv + min_flux_d3)),
        "errors": [],
    }
