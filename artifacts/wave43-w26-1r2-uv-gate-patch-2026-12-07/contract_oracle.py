"""Independent validity oracle for the documented UV-gate input contract (design_gate.json).

It decides whether the patched gate must reject an input (FAIL_CLOSED_INVALID) or evaluate it.  It
shares no code with the gate: numbers are read by character scanning and decimal.Decimal instead of
regular expressions, and the normalised couplings are recomputed from explicit powers.

Contract (W26-1R uv_eft_gate.py lines 20-22 and report.md line 87, with the X26-1R corrections):
  * params is a dict or a dict subclass, read through its stored items; every key is an exact str
    from the allowed set; the eight required keys are present;
  * a number is an exact int of at most 600 bits, a finite exact float (read as its shortest
    round-trip decimal) or an exact str of at most 64 raw characters which, after trimming
    whitespace, is a decimal with |exponent| <= 1000 or a ratio of integers with a nonzero
    denominator; its magnitude is at most 10^150;
  * units is 'physical_GeV' (default) or 'dimensionless_M'; include_ir_const_c0 is an exact bool;
    M_P_GeV > 0; 0 < m_IR_over_M <= 1/100; M_s > 0, M_KK > 0 and min(M_s, M_KK) < M_P_GeV / 2;
  * every normalised coupling and every margin term is below 10^300 in magnitude.
"""
from __future__ import annotations

from decimal import Decimal
from fractions import Fraction as Q
from typing import Any

REQUIRED = ("M_s", "M_KK", "g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi")
OPTIONAL = ("c_R2F2", "c_hh", "c_4psi")
CONTROL = ("units", "M_P_GeV", "m_IR_over_M", "include_ir_const_c0")
ALLOWED = set(REQUIRED + OPTIONAL + CONTROL)
INPUT_LIMIT = Q(10) ** 150
TERM_LIMIT = Q(10) ** 300
DIGITS = set("0123456789")


def _digits(s: str) -> bool:
    return len(s) > 0 and all(ch in DIGITS for ch in s)


def read_number(value: Any) -> tuple[Q | None, str]:
    """(exact value, '') or (None, reason) under the documented number rules."""
    kind = type(value)
    if kind is int:
        if value.bit_length() > 600:
            return None, "int_bits"
        q = Q(value)
    elif kind is float:
        if value != value or value in (float("inf"), float("-inf")):
            return None, "non_finite"
        q = Q(Decimal(repr(value)))
    elif kind is str:
        if len(value) > 64:
            return None, "raw_length"
        s = value.strip()
        if not s:
            return None, "empty"
        if "/" in s:
            parts = s.split("/")
            if len(parts) != 2:
                return None, "syntax"
            num, den = parts
            body = num[1:] if num[:1] in ("+", "-") else num
            if not _digits(body) or not _digits(den):
                return None, "syntax"
            if int(den) == 0:
                return None, "zero_denominator"
            q = Q(int(num), int(den))
        else:
            sign, rest = (s[0], s[1:]) if s[0] in "+-" else ("", s)
            mant, exp_text = rest, None
            for marker in ("e", "E"):
                if marker in rest:
                    if exp_text is not None or rest.count(marker) != 1:
                        return None, "syntax"
                    mant, exp_text = rest.split(marker)
            if exp_text is not None:
                e_body = exp_text[1:] if exp_text[:1] in ("+", "-") else exp_text
                if not _digits(e_body):
                    return None, "syntax"
                if abs(int(exp_text)) > 1000:
                    return None, "exponent"
            int_part, dot, frac_part = mant.partition(".")
            if not (int_part or frac_part) or (int_part and not _digits(int_part)) or (frac_part and not _digits(frac_part)):
                return None, "syntax"
            if "." in frac_part:
                return None, "syntax"
            q = Q(Decimal(sign + (int_part or "0") + "." + (frac_part or "0") + ("e" + exp_text if exp_text else "")))
    else:
        return None, "type"
    if abs(q) > INPUT_LIMIT:
        return None, "input_magnitude"
    return q, ""


def validate(params: Any, M_P_default: Q) -> dict[str, Any]:
    """{'valid': bool, 'reasons': [...], 'snapshot': plain dict of the stored str items (or None)}."""
    reasons: list[str] = []
    if not issubclass(type(params), dict):
        return {"valid": False, "reasons": ["not_a_dict"], "snapshot": None}
    snap: dict[str, Any] = {}
    for k, v in dict.items(params):
        if type(k) is not str:
            reasons.append("key_type")
        elif k not in ALLOWED:
            reasons.append("unknown_key")
        else:
            snap[k] = v
    vals: dict[str, Q] = {}
    for k in REQUIRED + OPTIONAL:
        if k not in snap:
            if k in REQUIRED:
                reasons.append("missing:" + k)
            vals[k] = Q(0)
            continue
        q, why = read_number(snap[k])
        if q is None:
            reasons.append(f"{k}:{why}")
        else:
            vals[k] = q
    units = snap.get("units", "physical_GeV")
    if not (type(units) is str and units in ("physical_GeV", "dimensionless_M")):
        reasons.append("units")
    if "M_P_GeV" in snap:
        M_P, why = read_number(snap["M_P_GeV"])
        if M_P is None:
            reasons.append("M_P:" + why)
    else:
        M_P = M_P_default
    if M_P is not None and M_P <= 0:
        reasons.append("M_P:not_positive")
    if "m_IR_over_M" in snap:
        eps, why = read_number(snap["m_IR_over_M"])
        if eps is None:
            reasons.append("eps:" + why)
    else:
        eps = Q(1, 10 ** 6)
    if eps is not None and not (0 < eps <= Q(1, 100)):
        reasons.append("eps:range")
    c0 = snap.get("include_ir_const_c0", True)
    if type(c0) is not bool:
        reasons.append("c0_switch")
    if reasons:
        return {"valid": False, "reasons": reasons, "snapshot": snap}
    Ms, Mkk = vals["M_s"], vals["M_KK"]
    if Ms <= 0 or Mkk <= 0:
        return {"valid": False, "reasons": ["scale_not_positive"], "snapshot": snap}
    M = Ms if Ms < Mkk else Mkk
    if 2 * M >= M_P:
        return {"valid": False, "reasons": ["weak_coupling"], "snapshot": snap}
    if units == "physical_GeV":
        sc = {"g_2": M ** 2 * M_P ** 2, "f_2": M ** 2 * M_P ** 2, "g_3": M ** 4, "beta": M ** 2,
              "c_hpsi": M ** 6 * M_P ** 2, "c_R2F2": M ** 6 * M_P ** 2, "c_hh": M ** 2 * M_P ** 2,
              "c_4psi": M ** 2 * M_P ** 2}
    else:
        sc = dict.fromkeys(("g_2", "f_2", "g_3", "beta", "c_hpsi", "c_R2F2", "c_hh", "c_4psi"), Q(1))
    h = {k: vals[k] * s for k, s in sc.items()}
    terms = [h["g_2"], h["f_2"], h["beta"], h["beta"] ** 2, h["c_hh"], h["beta"] * h["g_3"], h["c_R2F2"],
             h["g_3"], h["c_4psi"], h["c_hpsi"]]
    over = [k for k, v in h.items() if abs(v) >= TERM_LIMIT] + [f"term{i}" for i, t in enumerate(terms)
                                                                if abs(t) >= TERM_LIMIT]
    if over:
        at_limit = any(abs(v) == TERM_LIMIT for v in list(h.values()) + terms)
        return {"valid": False, "reasons": ["term_magnitude" + ("_at_limit" if at_limit else "")], "snapshot": snap}
    return {"valid": True, "reasons": [], "snapshot": snap, "eps": eps}


def raw_length_only(value: Any) -> bool:
    """A str rejected only for its raw length: trimmed, it would fit in 64 characters."""
    return type(value) is str and len(value) > 64 and 0 < len(value.strip()) <= 64
