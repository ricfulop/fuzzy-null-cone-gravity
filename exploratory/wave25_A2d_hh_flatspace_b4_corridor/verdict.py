"""Fail-closed verdict reducer for Wave 25 Lane A2d (4D Flat-Space hh R^3 & B_4 R^4 Corridor).

Frozen at Task 0 alongside design_gate.json. Enforces:
  - strict native Python bool / int checks (no truthiness coercion of "false", 1, 0, None)
  - exact list equality for Lean imports == ["Init"] and strict allowed-axiom set (no Classical.choice)
  - exact Fraction verification of literal vs improved 2201.06602 Eq. (3.3b) & Eq. (3.9) matter rationals
  - lossless dyadic + dual outward binary64 verification on every S3 Arb lower/upper enclosure
  - per-scheme independent verification of EVERY present functional/scheme BEFORE grading omissions
    (never skipping a present scheme on missing keys)
  - exact integer-cube inequality recomputation (n^3 <= A_eff / delta_ir_upper) and downward-floored
    display check (Q(floor) <= Q(exact), rel err <= 1e-5) for every exported ceiling
  - mandatory link1_full_pass_granted is False
"""
from __future__ import annotations

from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

from strict_json import load_json_strict, verify_outward_dyadic_export

HERE = Path(__file__).resolve().parent
REQUIRED_SCHEMES = ("H0_over_me", "1e-10", "1e-6")
REQUIRED_FUNCTIONALS = ("F_g3_imp", "F_g4_imp")
REQUIRED_SECTORS = ("++", "+-")


def _req_bool(obj: dict[str, Any], key: str, ctx: str, errors: list[str]) -> bool | None:
    if key not in obj:
        errors.append(f"{ctx}:missing:{key}")
        return None
    v = obj[key]
    if type(v) is not bool:
        errors.append(f"{ctx}:non_bool:{key}:{type(v).__name__}")
        return None
    return v


def _req_int(obj: dict[str, Any], key: str, ctx: str, errors: list[str]) -> int | None:
    if key not in obj:
        errors.append(f"{ctx}:missing:{key}")
        return None
    v = obj[key]
    if type(v) is not int:
        errors.append(f"{ctx}:non_int:{key}:{type(v).__name__}")
        return None
    return v


def _parse_q(val: Any, ctx: str, errors: list[str]) -> Q | None:
    if not isinstance(val, str) or not val.strip():
        errors.append(f"{ctx}:invalid_rational_str:{val!r}")
        return None
    try:
        return Q(val)
    except Exception as exc:
        errors.append(f"{ctx}:bad_rational:{val!r}:{exc}")
        return None


def _check_s1(s1: Any, gate: dict[str, Any], errors: list[str], incomplete: list[str]) -> bool:
    if not isinstance(s1, dict):
        incomplete.append("S1:missing_payload")
        return False
    status = s1.get("status")
    if status == "PENDING":
        incomplete.append("S1:pending")
        return False
    if status != "COMPLETED":
        errors.append(f"S1:invalid_status:{status!r}")
        return False
    req = gate["stage_requirements"]["S1_lean_formal_kernel"]
    n_thm = _req_int(s1, "theorems_proved", "S1", errors)
    n_mut_tot = _req_int(s1, "mutations_tested", "S1", errors)
    n_mut_kill = _req_int(s1, "mutations_killed", "S1", errors)
    n_warn = _req_int(s1, "compiler_warnings", "S1", errors)
    no_sorry = _req_bool(s1, "zero_sorry_and_native_decide", "S1", errors)
    imports = s1.get("imports")
    if imports != req["exact_imports"]:
        errors.append(f"S1:imports_mismatch:{imports!r}")
    axioms = s1.get("used_axioms")
    if not isinstance(axioms, list) or len(axioms) != len(set(axioms)):
        errors.append(f"S1:invalid_or_duplicate_axioms:{axioms!r}")
    else:
        allowed = set(req["allowed_axioms"])
        bad_ax = [a for a in axioms if a not in allowed]
        if bad_ax:
            errors.append(f"S1:disallowed_axioms:{bad_ax!r}")
    if n_thm is not None and n_thm < req["min_theorems"]:
        errors.append(f"S1:too_few_theorems:{n_thm}<{req['min_theorems']}")
    if n_mut_tot is not None and n_mut_kill is not None:
        if n_mut_kill != n_mut_tot or n_mut_kill < req["min_live_mutations_killed"]:
            errors.append(f"S1:mutations_not_all_killed:{n_mut_kill}/{n_mut_tot}")
    if n_warn is not None and n_warn > req["max_warnings"]:
        errors.append(f"S1:compiler_warnings:{n_warn}")
    if no_sorry is not True:
        errors.append("S1:sorry_or_native_decide_present")
    return not any(e.startswith("S1:") for e in errors)


def _check_s2(s2: Any, gate: dict[str, Any], errors: list[str], incomplete: list[str]) -> bool:
    if not isinstance(s2, dict):
        incomplete.append("S2:missing_payload")
        return False
    status = s2.get("status")
    if status == "PENDING":
        incomplete.append("S2:pending")
        return False
    if status != "COMPLETED":
        errors.append(f"S2:invalid_status:{status!r}")
        return False
    req = gate["stage_requirements"]["S2_exact_erratum_and_matter"]
    lit_q = _parse_q(s2.get("literal_F_g4_J2_m1_pp_exact"), "S2.lit", errors)
    imp_q = _parse_q(s2.get("improved_F_g4_J2_m1_pp_exact"), "S2.imp", errors)
    if lit_q is not None and lit_q != Q(req["literal_F_g4_J2_m1_pp_exact"]):
        errors.append(f"S2:literal_F_g4_mismatch:{lit_q}")
    if imp_q is not None and imp_q != Q(req["improved_F_g4_J2_m1_pp_exact"]):
        errors.append(f"S2:improved_F_g4_mismatch:{imp_q}")
    for flag in (
        "g5_cancellation_exact",
        "eq39_6of6_exact",
        "F_g3_matter_positive_on_unit_interval",
        "F_g4_matter_positive_on_unit_interval",
        "jacobi_9term_convex_verified",
    ):
        v = _req_bool(s2, flag, "S2", errors)
        if v is not True:
            errors.append(f"S2:flag_false:{flag}")
    return not any(e.startswith("S2:") for e in errors)


def _check_s3(s3: Any, gate: dict[str, Any], errors: list[str], incomplete: list[str]) -> tuple[bool, set[str], dict[str, Q]]:
    """Return (s3_ok, certified_functionals, certified_A_tail_by_functional)."""
    cert_funcs: set[str] = set()
    a_tail_map: dict[str, Q] = {}
    if not isinstance(s3, dict):
        incomplete.append("S3:missing_payload")
        return False, cert_funcs, a_tail_map
    status = s3.get("status")
    if status == "PENDING":
        incomplete.append("S3:pending")
        return False, cert_funcs, a_tail_map
    if status != "COMPLETED":
        errors.append(f"S3:invalid_status:{status!r}")
        return False, cert_funcs, a_tail_map
    req = gate["stage_requirements"]["S3_allspin_continuum_arb"]
    prec = _req_int(s3, "arb_prec_bits", "S3", errors)
    if prec is not None and prec < req["min_arb_prec_bits"]:
        errors.append(f"S3:prec_too_low:{prec}")

    funcs = s3.get("functionals")
    if not isinstance(funcs, dict):
        errors.append("S3:missing_functionals_dict")
        return False, cert_funcs, a_tail_map
    extra_f = sorted(set(funcs.keys()) - set(REQUIRED_FUNCTIONALS))
    if extra_f:
        errors.append(f"S3:unexpected_functionals:{extra_f}")

    # Check EVERY present functional completely before noting omissions
    for fn in REQUIRED_FUNCTIONALS:
        if fn not in funcs:
            continue
        fblk = funcs[fn]
        if not isinstance(fblk, dict):
            errors.append(f"S3.{fn}:not_dict")
            continue
        f_ok = True
        zero_gap = _req_bool(fblk, "zero_gap_3zone_partition_verified", f"S3.{fn}", errors)
        if zero_gap is not True:
            errors.append(f"S3.{fn}:partition_not_verified")
            f_ok = False
        # Check A_tail lower bound (dyadic + outward down)
        try:
            a_tail_q = verify_outward_dyadic_export(fblk["certified_A_tail_lb"], "down")
            if a_tail_q <= 0:
                errors.append(f"S3.{fn}:nonpositive_A_tail:{a_tail_q}")
                f_ok = False
            else:
                a_tail_map[fn] = a_tail_q
        except Exception as exc:
            errors.append(f"S3.{fn}:bad_A_tail_export:{exc}")
            f_ok = False
        # Check sectors ++ and +-
        sectors = fblk.get("sectors")
        if not isinstance(sectors, dict):
            errors.append(f"S3.{fn}:missing_sectors")
            f_ok = False
        else:
            extra_s = sorted(set(sectors.keys()) - set(REQUIRED_SECTORS))
            if extra_s:
                errors.append(f"S3.{fn}:unexpected_sectors:{extra_s}")
                f_ok = False
            for sec in REQUIRED_SECTORS:
                if sec not in sectors:
                    errors.append(f"S3.{fn}:missing_sector:{sec}")
                    f_ok = False
                    continue
                sblk = sectors[sec]
                if not isinstance(sblk, dict):
                    errors.append(f"S3.{fn}.{sec}:not_dict")
                    f_ok = False
                    continue
                for zflag in ("zone1_high_sigma_certified", "zone2_asymptotic_tail_certified", "zone3_compact_core_certified"):
                    zv = _req_bool(sblk, zflag, f"S3.{fn}.{sec}", errors)
                    if zv is not True:
                        errors.append(f"S3.{fn}.{sec}:zone_failed:{zflag}")
                        f_ok = False
                try:
                    min_m = verify_outward_dyadic_export(sblk["min_global_margin_lb"], "down")
                    if min_m <= 0:
                        errors.append(f"S3.{fn}.{sec}:nonpositive_margin:{min_m}")
                        f_ok = False
                except Exception as exc:
                    errors.append(f"S3.{fn}.{sec}:bad_margin_export:{exc}")
                    f_ok = False
                try:
                    min_b3 = verify_outward_dyadic_export(sblk["min_b3_weighted_lb"], "down")
                    if min_b3 <= 0:
                        errors.append(f"S3.{fn}.{sec}:nonpositive_b3_lb:{min_b3}")
                        f_ok = False
                except Exception as exc:
                    errors.append(f"S3.{fn}.{sec}:bad_b3_export:{exc}")
                    f_ok = False
        if f_ok:
            cert_funcs.add(fn)

    # Check over-threshold negative witnesses
    witnesses = s3.get("overthreshold_negative_witnesses")
    if not isinstance(witnesses, list) or len(witnesses) < req["min_overthreshold_negative_witnesses"]:
        errors.append("S3:insufficient_negative_witnesses")
    else:
        for i, w in enumerate(witnesses):
            if not isinstance(w, dict):
                errors.append(f"S3.witness[{i}]:not_dict")
                continue
            try:
                ub = verify_outward_dyadic_export(w["certified_upper_bound"], "up")
                if ub >= 0:
                    errors.append(f"S3.witness[{i}]:upper_bound_not_negative:{ub}")
            except Exception as exc:
                errors.append(f"S3.witness[{i}]:bad_upper_export:{exc}")

    return (not any(e.startswith("S3") for e in errors)) and (len(cert_funcs) == len(REQUIRED_FUNCTIONALS)), cert_funcs, a_tail_map


def _check_s4(
    s4: Any,
    gate: dict[str, Any],
    a_tail_map: dict[str, Q],
    errors: list[str],
    incomplete: list[str],
) -> tuple[bool, set[str]]:
    """Return (s4_all_ok, certified_functionals_in_s4). Always checks EVERY present entry."""
    cert_funcs_s4: set[str] = set()
    if not isinstance(s4, dict):
        incomplete.append("S4:missing_payload")
        return False, cert_funcs_s4
    status = s4.get("status")
    if status == "PENDING":
        incomplete.append("S4:pending")
        return False, cert_funcs_s4
    if status != "COMPLETED":
        errors.append(f"S4:invalid_status:{status!r}")
        return False, cert_funcs_s4

    scales = gate["shared_a5_c3_scales"]
    M_primary = Q(scales["common_M_primary_GeV"])
    amgm_ok = _req_bool(s4, "continuous_all_m_amgm_ir_cert_verified", "S4", errors)
    if amgm_ok is not True:
        errors.append("S4:amgm_ir_cert_false")

    funcs = s4.get("functionals")
    if not isinstance(funcs, dict):
        errors.append("S4:missing_functionals_dict")
        return False, cert_funcs_s4
    extra_f = sorted(set(funcs.keys()) - set(REQUIRED_FUNCTIONALS))
    if extra_f:
        errors.append(f"S4:unexpected_functionals:{extra_f}")

    for fn in REQUIRED_FUNCTIONALS:
        if fn not in funcs:
            continue
        fblk = funcs[fn]
        if not isinstance(fblk, dict):
            errors.append(f"S4.{fn}:not_dict")
            continue
        f_ok = True
        a_eff_q = _parse_q(fblk.get("A_eff_exact"), f"S4.{fn}.A_eff", errors)
        if a_eff_q is None or a_eff_q <= 0:
            errors.append(f"S4.{fn}:nonpositive_A_eff")
            f_ok = False
        elif fn in a_tail_map and a_eff_q > a_tail_map[fn]:
            errors.append(f"S4.{fn}:A_eff_exceeds_S3_A_tail:{a_eff_q}>{a_tail_map[fn]}")
            f_ok = False

        per_scheme = fblk.get("per_mir_scheme")
        if not isinstance(per_scheme, dict):
            errors.append(f"S4.{fn}:missing_per_mir_scheme")
            continue
        extra_sc = sorted(set(per_scheme.keys()) - set(REQUIRED_SCHEMES))
        if extra_sc:
            errors.append(f"S4.{fn}:unexpected_schemes:{extra_sc}")
            f_ok = False

        # Validate EVERY present scheme BEFORE checking completeness
        present_ok_schemes = 0
        for sc in REQUIRED_SCHEMES:
            if sc not in per_scheme:
                continue
            row = per_scheme[sc]
            if not isinstance(row, dict):
                errors.append(f"S4.{fn}.{sc}:not_dict")
                f_ok = False
                continue
            row_ok = True
            sc_gate = scales["schemes"][sc]
            mir_q = _parse_q(row.get("m_IR_over_M"), f"S4.{fn}.{sc}.m_IR_over_M", errors)
            if mir_q is None or mir_q != Q(sc_gate["m_IR_over_M"]):
                errors.append(f"S4.{fn}.{sc}:m_IR_over_M_mismatch")
                row_ok = False

            delta_ir_q = _parse_q(row.get("delta_ir_total_upper_exact"), f"S4.{fn}.{sc}.delta_ir", errors)
            b_lin_int = _req_int(row, "b_lin_max_int", f"S4.{fn}.{sc}", errors)
            b_tilde_int = _req_int(row, "b_tilde_max_int", f"S4.{fn}.{sc}", errors)
            phys_exact_q = _parse_q(row.get("physical_b_lin_max_GeV_inv_exact"), f"S4.{fn}.{sc}.phys_exact", errors)
            phys_floor_s = row.get("physical_b_lin_max_GeV_inv_floor")
            amgm_row_ok = _req_bool(row, "all_m_amgm_b3_suppressed", f"S4.{fn}.{sc}", errors)
            exceeds_a5 = _req_bool(row, "exceeds_a5_binding_lumen_cap", f"S4.{fn}.{sc}", errors)

            if amgm_row_ok is not True:
                errors.append(f"S4.{fn}.{sc}:amgm_b3_not_suppressed")
                row_ok = False
            if delta_ir_q is None or delta_ir_q <= 0:
                errors.append(f"S4.{fn}.{sc}:nonpositive_delta_ir")
                row_ok = False
            else:
                # Verify delta_ir_total_upper_exact >= psi2'(0) * (m_IR/M)^2 (strict physical floor)
                psi2_p0 = Q(gate["functionals_pinned"][fn]["expected_psi2_prime_0"])
                if mir_q is not None:
                    min_phys_ir = psi2_p0 * mir_q * mir_q
                    if delta_ir_q < min_phys_ir:
                        errors.append(f"S4.{fn}.{sc}:delta_ir_below_leading_B2:{delta_ir_q}<{min_phys_ir}")
                        row_ok = False

            if b_lin_int is None or b_lin_int <= 0:
                errors.append(f"S4.{fn}.{sc}:nonpositive_b_lin_int")
                row_ok = False
            elif a_eff_q is not None and delta_ir_q is not None and delta_ir_q > 0:
                # Exact integer-cube verification: b_lin_int^3 * delta_ir < A_eff
                if Q(b_lin_int ** 3) * delta_ir_q >= a_eff_q:
                    errors.append(f"S4.{fn}.{sc}:b_lin_cube_violates_A_eff:{b_lin_int}")
                    row_ok = False

            if b_tilde_int is None or b_tilde_int <= 0:
                errors.append(f"S4.{fn}.{sc}:nonpositive_b_tilde_int")
                row_ok = False
            elif b_lin_int is not None:
                # Geodesic b_tilde >= linear b_lin (2*(J+1/2)*asin(sqrt(sigma)) > 2*J*sqrt(sigma)),
                # so any conservative certified b_tilde_int <= b_lin_int is strictly valid, while
                # exceeding b_lin_int requires a separate angular proof (refused here).
                if b_tilde_int > b_lin_int:
                    errors.append(f"S4.{fn}.{sc}:b_tilde_exceeds_b_lin:{b_tilde_int}>{b_lin_int}")
                    row_ok = False

            if phys_exact_q is None or b_lin_int is None:
                row_ok = False
            else:
                expected_phys = Q(b_lin_int, 1) / M_primary
                if phys_exact_q != expected_phys:
                    errors.append(f"S4.{fn}.{sc}:phys_exact_mismatch")
                    row_ok = False
                if not isinstance(phys_floor_s, str):
                    errors.append(f"S4.{fn}.{sc}:missing_phys_floor")
                    row_ok = False
                else:
                    try:
                        q_fl = Q(Decimal(phys_floor_s))
                        if q_fl <= 0 or q_fl > phys_exact_q:
                            errors.append(f"S4.{fn}.{sc}:phys_floor_exceeds_exact:{phys_floor_s}")
                            row_ok = False
                        elif (phys_exact_q - q_fl) * 100000 > phys_exact_q:
                            errors.append(f"S4.{fn}.{sc}:phys_floor_too_loose:{phys_floor_s}")
                            row_ok = False
                    except Exception as exc:
                        errors.append(f"S4.{fn}.{sc}:bad_phys_floor:{exc}")
                        row_ok = False

            # Compare against pinned A5 C3 binding Lumen cap
            a5_bind = Q(sc_gate["a5_c3_binding_lumen_b_tilde"])
            actual_exceeds = (b_tilde_int is not None) and (Q(b_tilde_int, 1) > a5_bind)
            if exceeds_a5 is not actual_exceeds:
                errors.append(f"S4.{fn}.{sc}:exceeds_a5_flag_mismatch")
                row_ok = False
            if not actual_exceeds:
                errors.append(f"S4.{fn}.{sc}:below_a5_binding_cap")
                row_ok = False

            if row_ok:
                present_ok_schemes += 1
            else:
                f_ok = False

        if f_ok and present_ok_schemes == len(REQUIRED_SCHEMES):
            cert_funcs_s4.add(fn)
        elif present_ok_schemes < len(REQUIRED_SCHEMES):
            incomplete.append(f"S4.{fn}:missing_schemes:{len(REQUIRED_SCHEMES) - present_ok_schemes}")

    return (not any(e.startswith("S4") for e in errors)) and (len(cert_funcs_s4) == len(REQUIRED_FUNCTIONALS)), cert_funcs_s4


def compute_verdict(payload: dict[str, Any], gate: dict[str, Any] | None = None) -> dict[str, Any]:
    if gate is None:
        gate = load_json_strict(HERE / "design_gate.json")
    errors: list[str] = []
    incomplete: list[str] = []

    if not isinstance(payload, dict):
        return {
            "overall_verdict": "A2D_OBSTRUCTED",
            "link1_full_pass_granted": False,
            "errors": ["payload_not_dict"],
            "incomplete": [],
            "certified_functionals": [],
        }

    # Scope guardrail: link1_full_pass_granted must be strictly False
    l1_flag = _req_bool(payload, "link1_full_pass_granted", "root", errors)
    if l1_flag is not False:
        errors.append("root:link1_full_pass_granted_must_be_false")

    # Quarantine & provenance check: all 3 quarantined commits must have exact rc == 1
    prov = payload.get("provenance")
    if not isinstance(prov, dict):
        errors.append("provenance:missing")
    else:
        anc = _req_bool(prov, "origin_main_ancestor", "provenance", errors)
        if anc is not True:
            errors.append("provenance:origin_main_not_ancestor")
        q_rcs = prov.get("quarantine_merge_base_rcs")
        if not isinstance(q_rcs, dict):
            errors.append("provenance:missing_quarantine_rcs")
        else:
            for qc in gate["quarantined_commits_must_exit_1"]:
                rc = _req_int(q_rcs, qc, "provenance.quarantine", errors)
                if rc != 1:
                    errors.append(f"provenance:quarantine_rc_not_1:{qc}:{rc}")

    s1_ok = _check_s1(payload.get("S1"), gate, errors, incomplete)
    s2_ok = _check_s2(payload.get("S2"), gate, errors, incomplete)
    s3_ok, s3_funcs, a_tail_map = _check_s3(payload.get("S3"), gate, errors, incomplete)
    s4_ok, s4_funcs = _check_s4(payload.get("S4"), gate, a_tail_map, errors, incomplete)

    certified_funcs = sorted(s3_funcs & s4_funcs)

    if errors:
        verdict = "A2D_OBSTRUCTED"
    elif incomplete:
        # Check if at least one functional is fully certified across S1, S2, S3, S4 while another is absent
        if s1_ok and s2_ok and len(certified_funcs) >= 1 and not any(x.startswith(("S1:", "S2:")) for x in incomplete):
            verdict = "A2D_PARTIAL_FUNCTIONAL_CERTIFIED"
        else:
            verdict = "A2D_INCOMPLETE"
    elif s1_ok and s2_ok and s3_ok and s4_ok and set(certified_funcs) == set(REQUIRED_FUNCTIONALS):
        verdict = "A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED"
    elif s1_ok and s2_ok and len(certified_funcs) >= 1:
        verdict = "A2D_PARTIAL_FUNCTIONAL_CERTIFIED"
    else:
        verdict = "A2D_INCOMPLETE"

    return {
        "overall_verdict": verdict,
        "link1_full_pass_granted": False,
        "errors": errors,
        "incomplete": incomplete,
        "certified_functionals": certified_funcs,
        "stage_summary": {
            "S1": s1_ok,
            "S2": s2_ok,
            "S3": s3_ok,
            "S4": s4_ok,
        },
    }
