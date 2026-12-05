"""Strict RFC-8259 JSON loader and lossless dyadic/outward-float helpers for Wave 25 Lane A2d.

Enforces:
  - duplicate-key rejection (object_pairs_hook)
  - NaN / Infinity / -Infinity rejection (parse_constant)
  - binary64 overflow and nonzero-literal underflow-to-zero rejection (parse_float)
  - lone-surrogate and raw C0 control-character rejection
  - exact lossless dyadic representation {"man": decimal_str, "exp": int} = man * 2^exp
  - dual outward binary64 verification (BOTH Fraction(f) AND Fraction(repr(f)) outward of exact value)
"""
from __future__ import annotations

from decimal import Decimal
from fractions import Fraction as Q
import hashlib
import json
import math
from pathlib import Path
from typing import Any


def _no_dups_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k!r}")
        for ch in k:
            code = ord(ch)
            if 0xD800 <= code <= 0xDFFF:
                raise ValueError(f"Lone surrogate in JSON key: {k!r}")
            if code < 0x20:
                raise ValueError(f"Raw C0 control byte in JSON key: {k!r}")
        out[k] = v
    return out


def _reject_constant(token: str) -> Any:
    raise ValueError(f"Non-standard JSON constant rejected: {token!r}")


def _strict_parse_float(token: str) -> float:
    val = float(token)
    if not math.isfinite(val):
        raise ValueError(f"JSON number overflows binary64: {token!r}")
    dec = Decimal(token)
    if dec != 0 and val == 0.0:
        raise ValueError(f"Nonzero JSON number underflows to zero in binary64: {token!r}")
    return val


def _check_strings(obj: Any) -> None:
    if isinstance(obj, str):
        for ch in obj:
            code = ord(ch)
            if 0xD800 <= code <= 0xDFFF:
                raise ValueError("Lone surrogate in JSON string value")
            if code < 0x20 and ch not in ("\n", "\r", "\t"):
                raise ValueError(f"Raw C0 control byte U+{code:04X} in JSON string value")
    elif isinstance(obj, list):
        for item in obj:
            _check_strings(item)
    elif isinstance(obj, dict):
        for v in obj.values():
            _check_strings(v)


def loads_strict(raw_text: str) -> Any:
    for idx, ch in enumerate(raw_text):
        code = ord(ch)
        if 0xD800 <= code <= 0xDFFF:
            raise ValueError(f"Lone surrogate at offset {idx}")
        if code < 0x20 and ch not in ("\n", "\r", "\t"):
            raise ValueError(f"Raw C0 control byte U+{code:04X} at offset {idx}")
    obj = json.loads(
        raw_text,
        object_pairs_hook=_no_dups_hook,
        parse_constant=_reject_constant,
        parse_float=_strict_parse_float,
    )
    _check_strings(obj)
    return obj


def load_json_strict(path: Path) -> Any:
    return loads_strict(path.read_text(encoding="utf-8"))


def dumps_canonical(obj: Any) -> str:
    txt = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"
    loads_strict(txt)
    return txt


def write_json_strict(path: Path, obj: Any) -> str:
    txt = dumps_canonical(obj)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(txt, encoding="utf-8")
    return hashlib.sha256(txt.encode("utf-8")).hexdigest()


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dyadic_to_fraction(d: dict[str, Any]) -> Q:
    if not isinstance(d, dict) or set(d.keys()) != {"man", "exp"}:
        raise ValueError(f"Invalid dyadic object: {d!r}")
    man_s = d["man"]
    exp = d["exp"]
    if not isinstance(man_s, str) or type(exp) is not int:
        raise ValueError(f"Invalid dyadic field types: {d!r}")
    if not man_s or (man_s[0] == "-" and not man_s[1:].isdigit()) or (man_s[0] != "-" and not man_s.isdigit()):
        raise ValueError(f"Invalid dyadic mantissa integer string: {man_s!r}")
    man = int(man_s)
    if exp >= 0:
        return Q(man << exp, 1)
    return Q(man, 1 << (-exp))


def outward_float_from_fraction(exact_q: Q, direction: str) -> float:
    """Return binary64 float f such that BOTH Fraction(f) AND Fraction(repr(f)) lie strictly
    outward of exact_q ('down' => <= exact_q; 'up' => >= exact_q)."""
    if direction not in ("down", "up"):
        raise ValueError(f"Invalid rounding direction: {direction!r}")
    f = float(exact_q)
    if not math.isfinite(f):
        raise ValueError(f"Outward float overflow for {exact_q}")
    if direction == "down":
        while Q(f) > exact_q or Q(repr(f)) > exact_q:
            f = math.nextafter(f, -math.inf)
            if not math.isfinite(f):
                raise ValueError("Outward rounding down overflowed")
    else:
        while Q(f) < exact_q or Q(repr(f)) < exact_q:
            f = math.nextafter(f, math.inf)
            if not math.isfinite(f):
                raise ValueError("Outward rounding up overflowed")
    return f


def verify_outward_dyadic_export(entry: dict[str, Any], direction: str) -> Q:
    """Verify a lossless dyadic + dual-outward-float record and return its exact Fraction."""
    if not isinstance(entry, dict):
        raise ValueError("Expected dict for dyadic export")
    exact_q = dyadic_to_fraction(entry["dyadic"])
    disp = entry.get("float_outward")
    if type(disp) is not float or not math.isfinite(disp):
        raise ValueError(f"Invalid outward display float: {disp!r}")
    q_bin = Q(disp)
    q_dec = Q(repr(disp))
    if direction == "down":
        if q_bin > exact_q or q_dec > exact_q:
            raise ValueError(f"Inward lower-bound float rounding detected: {disp!r} > {exact_q}")
    elif direction == "up":
        if q_bin < exact_q or q_dec < exact_q:
            raise ValueError(f"Inward upper-bound float rounding detected: {disp!r} < {exact_q}")
    else:
        raise ValueError(f"Invalid direction: {direction!r}")
    return exact_q


def exact_floor_sci_from_fraction(val: Q, sig_digits: int = 7) -> str:
    """Pure-Fraction downward-floored scientific notation string s with Q(s) <= val."""
    if val <= 0:
        raise ValueError(f"Expected positive Fraction, got {val}")
    exp = int(math.floor(math.log10(float(val))))
    # Adjust exp exactly using integer powers of 10
    def _pow10(e: int) -> Q:
        return Q(10 ** e, 1) if e >= 0 else Q(1, 10 ** (-e))

    while val < _pow10(exp):
        exp -= 1
    while val >= _pow10(exp + 1):
        exp += 1
    scale = _pow10(exp - (sig_digits - 1))
    scaled = val / scale
    mant_int = scaled.numerator // scaled.denominator
    # Verify exact floor
    q_out = Q(mant_int) * scale
    if q_out > val:
        mant_int -= 1
        q_out = Q(mant_int) * scale
    assert q_out <= val
    s_digits = str(mant_int)
    if len(s_digits) == sig_digits + 1:
        exp += 1
        s_digits = s_digits[:-1]
    assert len(s_digits) == sig_digits
    s = f"{s_digits[0]}.{s_digits[1:]}e{exp:+03d}"
    assert Q(Decimal(s)) <= val
    return s
