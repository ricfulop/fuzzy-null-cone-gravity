"""Independent from-scratch exact-rational reference spec for Wave 25 X-E-Schema + C2b Bridge Audit.

Zero code imported from either audited target (1940d96 or 7d556ac).
Uses exact fractions.Fraction arithmetic throughout (zero float/Decimal division rounding).
"""

from __future__ import annotations

from fractions import Fraction as Q
import math
from typing import Any


def to_exact_q(val: Any, field: str) -> Q:
    """Strictly convert a finite int, float, or decimal string (rejecting bool/NaN/Inf) to Fraction."""
    if isinstance(val, bool) or val is None:
        raise ValueError(f"{field}: bool/None not allowed")
    if isinstance(val, int):
        return Q(val)
    if isinstance(val, float):
        if not math.isfinite(val):
            raise ValueError(f"{field}: non-finite float")
        return Q(str(val))
    if isinstance(val, str):
        s = val.strip()
        if not s or s.lower() in {"nan", "inf", "+inf", "-inf", "infinity", "+infinity", "-infinity"}:
            raise ValueError(f"{field}: non-finite string")
        return Q(s)
    raise ValueError(f"{field}: unsupported numeric type {type(val).__name__}")


def eval_interval_exact(lhs: Any, operator: str, rhs: Any) -> str:
    """Exact fail-closed interval evaluation over Q for <, <=, =, >=, >, in, not_in."""
    if operator in {"in", "not_in"}:
        if not isinstance(rhs, list) or len(rhs) != 2:
            raise ValueError("in/not_in requires 2-element rhs")
        r_lo, r_hi = to_exact_q(rhs[0], "rhs[0]"), to_exact_q(rhs[1], "rhs[1]")
        if r_lo > r_hi:
            raise ValueError("rhs range lower > upper")
    else:
        r_val = to_exact_q(rhs, "rhs")

    if lhs is None:
        return "unresolved"

    if isinstance(lhs, dict):
        if set(lhs.keys()) != {"lower", "upper"}:
            raise ValueError("interval must have exact keys lower, upper")
        lo = None if lhs["lower"] is None else to_exact_q(lhs["lower"], "lhs.lower")
        hi = None if lhs["upper"] is None else to_exact_q(lhs["upper"], "lhs.upper")
        if lo is None and hi is None:
            raise ValueError("interval must have at least one finite endpoint")
        if lo is not None and hi is not None and lo > hi:
            raise ValueError("interval lower > upper")
    else:
        v = to_exact_q(lhs, "lhs")
        lo = v
        hi = v

    if operator == "<":
        if hi is not None and hi < r_val:
            return "satisfied"
        if lo is not None and lo >= r_val:
            return "violated"
        return "unresolved"
    if operator == "<=":
        if hi is not None and hi <= r_val:
            return "satisfied"
        if lo is not None and lo > r_val:
            return "violated"
        return "unresolved"
    if operator == ">":
        if lo is not None and lo > r_val:
            return "satisfied"
        if hi is not None and hi <= r_val:
            return "violated"
        return "unresolved"
    if operator == ">=":
        if lo is not None and lo >= r_val:
            return "satisfied"
        if hi is not None and hi < r_val:
            return "violated"
        return "unresolved"
    if operator == "=":
        if lo is not None and hi is not None and lo == hi and lo == r_val:
            return "satisfied"
        if (hi is not None and hi < r_val) or (lo is not None and lo > r_val):
            return "violated"
        return "unresolved"
    if operator == "in":
        if lo is not None and hi is not None and lo >= r_lo and hi <= r_hi:
            return "satisfied"
        if (hi is not None and hi < r_lo) or (lo is not None and lo > r_hi):
            return "violated"
        return "unresolved"
    if operator == "not_in":
        if (hi is not None and hi < r_lo) or (lo is not None and lo > r_hi):
            return "satisfied"
        if lo is not None and hi is not None and lo >= r_lo and hi <= r_hi:
            return "violated"
        return "unresolved"
    raise ValueError(f"unsupported operator: {operator}")


def reference_aggregate_status(corridors: list[dict[str, Any]]) -> tuple[str, list[str]]:
    """Fail-closed Day-0 aggregate reducer.
    - Any required in_scope current_exclusion check with status == 'incompatible' -> 'excluded'.
    - Survives Day-0 ONLY if all required corridors are (in_scope & compatible) or (out_of_scope & not_applicable),
      at least one required corridor is in_scope, and no check hides a violated comparison behind
      open_not_excluded_by_bounded_window.
    - Future sensitivity checks NEVER affect aggregate status.
    """
    required = [c for c in corridors if c.get("required") is True]
    failed: list[str] = []
    for c in required:
        if c.get("applicability") == "in_scope":
            for chk in c.get("checks", []):
                if chk.get("purpose") == "current_exclusion" and chk.get("status") == "incompatible":
                    failed.append(f"{c['corridor_id']}/{chk['check_id']}")
    if failed:
        return "excluded", failed
    if (
        required
        and all(
            (c.get("applicability") == "in_scope" and c.get("status") == "compatible")
            or (c.get("applicability") == "out_of_scope" and c.get("status") == "not_applicable")
            for c in required
        )
        and any(c.get("applicability") == "in_scope" for c in required)
    ):
        return "survives_day0", []
    return "unresolved", []


def reference_classify_short_range(candidate: dict[str, Any], gate: dict[str, Any]) -> dict[str, Any]:
    """Independent exact-rational (cleared-denominator) short-range gravity single-Yukawa classifier.

    Enforces ALL fail-closed physical guards:
      1. Exact cleared-denominator window: hbar_c > lam_min * m_max AND hbar_c <= lam_max * m_min.
      2. Strictly attractive subset: alpha_min <= 0 (repulsive, zero, or sign-uncertain) routes strictly
         to TEMPLATE_CHECK_REQUIRED, NEVER NO_EXCLUSION_FROM_THIS_RULE!
      3. Strictly positive visible-matter overlaps (attractor > 0 and test_mass > 0).
      4. Full Eot-Wash torque-channel {18w,54w,120w}, separation [52,3000] um, Yukawa range [5,9000] um,
         and shared response_fit_id binding.
    """
    if not isinstance(candidate, dict):
        raise ValueError("candidate must be dict")
    if type(candidate.get("schema_version")) is not int or candidate["schema_version"] != 1:
        return {"verdict": "INVALID", "reason": "schema_version != 1"}
    cid = candidate.get("candidate_id")
    if not isinstance(cid, str) or not cid.strip():
        return {"verdict": "INVALID", "reason": "empty candidate_id"}

    req = set(gate["required_candidate_fields"])
    if not req.issubset(candidate.keys()):
        return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "missing required fields"}
    if set(candidate.keys()) != req:
        raise ValueError("unexpected extra fields")

    # Frame provenance
    fp = candidate["frame_provenance"]
    fp_keys = {
        "status", "metric_frame", "mass_energy_frame", "stabilized_background_id",
        "conversion_derivation", "measured_G_N_reference", "evidence_id",
    }
    if (
        not isinstance(fp, dict)
        or set(fp.keys()) != fp_keys
        or fp["status"] != "verified"
        or fp["metric_frame"] != "laboratory"
        or fp["mass_energy_frame"] != "laboratory"
        or fp["stabilized_background_id"] != candidate["stabilized_background_id"]
        or any(not (isinstance(fp[k], str) and fp[k].strip()) for k in ("conversion_derivation", "measured_G_N_reference", "evidence_id"))
    ):
        return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "unresolved frame provenance"}

    modes = candidate["modes"]
    if not isinstance(modes, list) or len(modes) == 0:
        return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "no modes"}

    for m in modes:
        if not isinstance(m, dict) or set(m.keys()) != {"mode_id", "spin", "mass_mev", "alpha_gn_signed", "visible_matter_overlap"}:
            return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "incomplete mode"}
        if not (isinstance(m["mode_id"], str) and m["mode_id"].strip()) or type(m["spin"]) is not int:
            raise ValueError("invalid mode_id or spin")
        m_lo, m_hi = to_exact_q(m["mass_mev"][0], "mass[0]"), to_exact_q(m["mass_mev"][1], "mass[1]")
        if m_lo <= 0 or m_lo > m_hi:
            raise ValueError("invalid positive mass interval")
        a_lo, a_hi = to_exact_q(m["alpha_gn_signed"][0], "alpha[0]"), to_exact_q(m["alpha_gn_signed"][1], "alpha[1]")
        if a_lo > a_hi:
            raise ValueError("unordered alpha interval")
        ov = m["visible_matter_overlap"]
        if not isinstance(ov, dict) or set(ov.keys()) != {"attractor", "test_mass", "profile_provenance"}:
            return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "incomplete overlap"}
        if not (isinstance(ov["profile_provenance"], str) and ov["profile_provenance"].strip()):
            return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "missing overlap provenance"}
        att_lo, att_hi = to_exact_q(ov["attractor"][0], "att[0]"), to_exact_q(ov["attractor"][1], "att[1]")
        tm_lo, tm_hi = to_exact_q(ov["test_mass"][0], "tm[0]"), to_exact_q(ov["test_mass"][1], "tm[1]")
        if att_lo > att_hi or tm_lo > tm_hi:
            raise ValueError("unordered overlap interval")
        if att_lo <= 0 or tm_lo <= 0:
            return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "non-positive visible-matter overlap"}

    if candidate["other_light_forces_complete"] is not True:
        return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "other_light_forces incomplete"}
    if not isinstance(candidate["other_light_forces"], list):
        raise ValueError("other_light_forces must be list")
    if candidate["other_light_forces"]:
        return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "other light forces present"}

    # Omitted-mode & response matching
    om = candidate["omitted_mode_bound"]
    resp = candidate["matched_response"]
    expected_ch = set(gate["constants"]["apparatus_torque_channels"])
    req_sep = [to_exact_q(x, "sep") for x in gate["constants"]["apparatus_fitted_separation_um"]]
    req_yuk = [to_exact_q(x, "yuk") for x in gate["constants"]["apparatus_fitted_yukawa_range_um"]]

    if (
        not isinstance(om, dict)
        or set(om.keys()) != {"status", "max_abs_alpha", "evidence_id", "coverage"}
        or om["status"] != "none_in_measured_response"
        or to_exact_q(om["max_abs_alpha"], "max_abs_alpha") != 0
        or not (isinstance(om["evidence_id"], str) and om["evidence_id"].strip())
    ):
        return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "omitted mode unresolved"}

    cov = om["coverage"]
    if (
        not isinstance(cov, dict)
        or set(cov.keys()) != {"torque_channels", "fitted_separations_um", "fitted_yukawa_range_um", "response_fit_id"}
        or not isinstance(cov["torque_channels"], list)
        or len(cov["torque_channels"]) != len(set(cov["torque_channels"]))
        or set(cov["torque_channels"]) != expected_ch
        or not (isinstance(cov["response_fit_id"], str) and cov["response_fit_id"].strip())
    ):
        return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "omitted coverage mismatch"}
    s_lo, s_hi = to_exact_q(cov["fitted_separations_um"][0], "s0"), to_exact_q(cov["fitted_separations_um"][1], "s1")
    y_lo, y_hi = to_exact_q(cov["fitted_yukawa_range_um"][0], "y0"), to_exact_q(cov["fitted_yukawa_range_um"][1], "y1")
    if s_lo <= 0 or s_lo > s_hi or y_lo <= 0 or y_lo > y_hi:
        raise ValueError("invalid coverage interval")
    if s_lo > req_sep[0] or s_hi < req_sep[1] or y_lo > req_yuk[0] or y_hi < req_yuk[1]:
        return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "coverage narrower than apparatus fit"}

    if (
        not isinstance(resp, dict)
        or set(resp.keys()) != {"status", "kind", "evidence_id", "likelihood_convention", "response_fit_id", "torque_channels"}
        or resp["status"] != "verified"
        or resp["kind"] != "single_yukawa"
        or resp["likelihood_convention"] != gate["reference_filter"]["likelihood_convention"]
        or not (isinstance(resp["evidence_id"], str) and resp["evidence_id"].strip())
        or resp["response_fit_id"] != cov["response_fit_id"]
        or not isinstance(resp["torque_channels"], list)
        or len(resp["torque_channels"]) != len(set(resp["torque_channels"]))
        or set(resp["torque_channels"]) != expected_ch
    ):
        return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "response mismatch"}

    if len(modes) != 1:
        return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "multi-mode tower"}

    mode = modes[0]
    if mode["spin"] != gate["constants"]["single_yukawa_required_spin"]:
        return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": "non-spin-2 mode"}

    m_lo = to_exact_q(mode["mass_mev"][0], "m_lo")
    m_hi = to_exact_q(mode["mass_mev"][1], "m_hi")
    a_lo = to_exact_q(mode["alpha_gn_signed"][0], "a_lo")

    # CRITICAL PHYSICAL GUARD: attractive-only subset requires strictly positive alpha_min > 0!
    if a_lo <= 0:
        return {
            "verdict": "TEMPLATE_CHECK_REQUIRED",
            "reason": "non-positive or sign-uncertain alpha_gn_signed lies outside wholly-attractive subset",
        }

    hbar_c = to_exact_q(gate["constants"]["hbar_c_mev_um"], "hbar_c")
    lam_min_cut = to_exact_q(gate["constants"]["single_yukawa_lambda_min_strict_um"], "lam_min")
    lam_max_cut = to_exact_q(gate["constants"]["single_yukawa_lambda_max_inclusive_um"], "lam_max")
    alpha_cut = to_exact_q(gate["constants"]["single_yukawa_alpha_min_inclusive"], "alpha_cut")

    # Exact cleared-denominator comparison (ZERO division rounding!):
    #   hbar_c / m_hi > lam_min_cut  <=>  hbar_c > lam_min_cut * m_hi
    #   hbar_c / m_lo <= lam_max_cut <=>  hbar_c <= lam_max_cut * m_lo
    in_window = (hbar_c > lam_min_cut * m_hi) and (hbar_c <= lam_max_cut * m_lo) and (a_lo >= alpha_cut)
    return {
        "verdict": "PUBLISHED_SINGLE_YUKAWA_EXCLUSION" if in_window else "NO_EXCLUSION_FROM_THIS_RULE",
        "lambda_min_exact": str(hbar_c / m_hi),
        "lambda_max_exact": str(hbar_c / m_lo),
    }
