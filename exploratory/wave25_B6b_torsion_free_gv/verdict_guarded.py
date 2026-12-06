"""Guarded RFC-8259 strict JSON loader and count-hierarchy verdict reducer for Wave 25 B6b-AMD-01.

Preserves frozen Task-0 verdict.py (5011e191) byte-identical while closing:
- XB6B-m3: enforces strict count-hierarchy invariants before delegating to verdict.compute_verdict;
- XB6B-m4: rejects duplicate keys, NaN/Infinity, lone UTF-16 surrogates, float overflow (1e400),
  nonzero-literal underflow to 0.0 (1e-400), and ASCII/C1 control bytes (0x00..0x1F except
  \\n/\\r/\\t, plus 0x7F..0x9F).
"""

from __future__ import annotations

import json
import math
import pathlib
from typing import Any

from verdict import VALID_OVERALL_VERDICTS, compute_verdict as _base_compute_verdict


def _reject_surrogates(val: Any, context: str = "") -> None:
    if isinstance(val, str):
        for idx, ch in enumerate(val):
            code = ord(ch)
            if 0xD800 <= code <= 0xDFFF:
                raise ValueError(f"Lone UTF-16 surrogate U+{code:04X} in {context or 'JSON'} at offset {idx}")
            if (code < 0x20 and ch not in ("\n", "\r", "\t")) or (0x7F <= code <= 0x9F):
                raise ValueError(f"Disallowed control character U+{code:04X} in {context or 'JSON'} at offset {idx}")
    elif isinstance(val, list):
        for item in val:
            _reject_surrogates(item, context)
    elif isinstance(val, dict):
        for k, v in val.items():
            _reject_surrogates(k, context)
            _reject_surrogates(v, context)


def _strict_pairs_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _strict_parse_float(token: str) -> float:
    val = float(token)
    if not math.isfinite(val):
        raise ValueError(f"Non-finite or overflowing JSON float literal: {token!r}")
    if val == 0.0:
        mantissa = token.lstrip("+-").split("e", 1)[0].split("E", 1)[0]
        if any(ch in "123456789" for ch in mantissa):
            raise ValueError(f"Underflowing nonzero JSON float literal to 0.0: {token!r}")
    return val


def loads_strict_json(raw_text: str, source_name: str = "<string>") -> Any:
    """Parse strict RFC-8259 JSON rejecting duplicates, NaN/Inf, overflow/underflow, surrogates, and control bytes."""
    for idx, ch in enumerate(raw_text):
        code = ord(ch)
        if 0xD800 <= code <= 0xDFFF:
            raise ValueError(f"Lone surrogate U+{code:04X} in {source_name}:{idx}")
        if (code < 0x20 and ch not in ("\n", "\r", "\t")) or (0x7F <= code <= 0x9F):
            raise ValueError(f"Disallowed control character U+{code:04X} in {source_name}:{idx}")

    def _bad_const(const_str: str) -> Any:
        raise ValueError(f"Non-RFC-8259 constant {const_str!r} in {source_name}")

    parsed = json.loads(
        raw_text,
        object_pairs_hook=_strict_pairs_hook,
        parse_constant=_bad_const,
        parse_float=_strict_parse_float,
    )
    _reject_surrogates(parsed, source_name)
    return parsed


def load_strict_json_file(path: pathlib.Path) -> Any:
    raw = path.read_bytes()
    for idx, b in enumerate(raw):
        if (b < 0x20 and b not in (0x0A, 0x0D, 0x09)) or b == 0x7F:
            raise ValueError(f"Disallowed raw byte 0x{b:02X} in {path}:{idx}")
    return loads_strict_json(raw.decode("utf-8"), str(path))


def compute_verdict_guarded(metrics: dict[str, object]) -> dict[str, object]:
    """Enforce count-hierarchy and partition invariants (XB6B-m3) on top of frozen verdict.py."""
    base_res = _base_compute_verdict(metrics)

    total_pfvs = metrics.get("total_pfvs_evaluated")
    exact_cnt = metrics.get("exact_hkty_weak_gs_small_w0_count")
    lp_cnt = metrics.get("lp_complete_pass_count")
    ms_cnt = metrics.get("multi_shell_stable_pass_count")
    opp_cnt = metrics.get("opposite_sign_weak_gs_small_w0_count")
    same_cnt = metrics.get("same_sign_nonzero_axion_weak_gs_small_w0_count")
    ms_s2_cnt = metrics.get("multi_shell_stable_lp_s2_pass_count")
    case_i_cnt = metrics.get("case_i_su7xso3_tadpole_compatible_pass_count")
    ch_28 = metrics.get("ks74_28_pass_count")
    ch_04n = metrics.get("ks74_04_native_16cone_pass_count")
    ch_04a = metrics.get("ks74_04_alt_15cone_pass_count")
    ch_05 = metrics.get("ks74_05_pass_count")

    extra_int_fields = (
        ("opposite_sign_weak_gs_small_w0_count", opp_cnt),
        ("same_sign_nonzero_axion_weak_gs_small_w0_count", same_cnt),
        ("multi_shell_stable_lp_s2_pass_count", ms_s2_cnt),
        ("case_i_su7xso3_tadpole_compatible_pass_count", case_i_cnt),
        ("ks74_28_pass_count", ch_28),
        ("ks74_04_native_16cone_pass_count", ch_04n),
        ("ks74_04_alt_15cone_pass_count", ch_04a),
        ("ks74_05_pass_count", ch_05),
    )
    for name, val in extra_int_fields:
        if type(val) is not int or val < 0:
            raise ValueError(f"{name} must be non-negative strict int, got {val!r}")

    # Strict hierarchy invariants (XB6B-m3)
    if not (0 <= ms_cnt <= ms_s2_cnt <= lp_cnt <= exact_cnt <= total_pfvs):  # type: ignore[operator]
        raise ValueError(
            "Count hierarchy violated: require 0 <= multi_shell_5sh <= multi_shell_s2 <= lp_complete <= exact <= total; "
            f"got ms5={ms_cnt}, ms_s2={ms_s2_cnt}, lp={lp_cnt}, exact={exact_cnt}, total={total_pfvs}"
        )
    if opp_cnt + same_cnt != exact_cnt:  # type: ignore[operator]
        raise ValueError(
            f"Regime partition mismatch: opp ({opp_cnt}) + same ({same_cnt}) != exact ({exact_cnt})"
        )
    if ch_28 + ch_04n + ch_04a + ch_05 != exact_cnt:  # type: ignore[operator]
        raise ValueError(
            f"Chamber pass sum ({ch_28}+{ch_04n}+{ch_04a}+{ch_05}) != exact ({exact_cnt})"
        )
    if not (0 <= case_i_cnt <= ms_s2_cnt):  # type: ignore[operator]
        raise ValueError(
            f"Case I compatible count ({case_i_cnt}) cannot exceed multi_shell_s2 ({ms_s2_cnt})"
        )

    return {
        "overall_verdict": base_res["overall_verdict"],
        "valid_verdicts": list(VALID_OVERALL_VERDICTS),
        "scope": (
            "Exact genus-0 HKTY Picard-Fuchs GV racetrack stabilization of tau (both opposite-sign Re(tau)=0 "
            "and same-sign Re(tau)=1/(2*(s2-s1)) nonzero-axion regimes) and torsion-free Br(X)=0 only; "
            "Kahler modulus stabilization, uplift, Case-I/flavor-D7 C2 SM quiver, and Link 4 Gate 5 remain OPEN."
        ),
        "metrics": dict(metrics),
    }
