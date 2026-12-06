"""Frozen Task 0 grade-driven verdict engine and strict hygiene validators for X-A1-G2G3."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Mapping, Sequence

VALID_GRADES = frozenset({"CRITICAL", "MAJOR", "MINOR", "PASS", "OPEN"})
REQUIRED_PROBES = ("P1", "P2", "P3", "P4", "P5", "P6")

VERDICT_INCOMPLETE = "AUDIT_INCOMPLETE"
VERDICT_CRITICAL = "AUDIT_REFUTED_CRITICAL"
VERDICT_MAJOR = "AUDIT_AMENDED_MAJOR"
VERDICT_MINOR = "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
VERDICT_CONFIRMED = "AUDIT_CONFIRMED"

ALL_VERDICTS = (
    VERDICT_INCOMPLETE,
    VERDICT_CRITICAL,
    VERDICT_MAJOR,
    VERDICT_MINOR,
    VERDICT_CONFIRMED,
)

# Construct the banned 3-letter token via code points so the literal never appears in source.
_BANNED_TOKEN = "".join(chr(c) for c in (111, 114, 120))


def has_banned_token(text: str) -> bool:
    """Return True if text contains the banned 3-letter token (case-insensitive)."""
    if not isinstance(text, str):
        raise TypeError("text must be a str")
    return _BANNED_TOKEN in text.lower()


def find_disallowed_control_bytes(raw: bytes) -> list[tuple[int, int]]:
    """Return list of (byte_offset, byte_value) for control bytes other than TAB/LF."""
    if not isinstance(raw, (bytes, bytearray)):
        raise TypeError("raw must be bytes")
    bad: list[tuple[int, int]] = []
    for idx, b in enumerate(raw):
        if (b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F:
            bad.append((idx, b))
    return bad


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON object key: {k!r}")
        out[k] = v
    return out


def _reject_nonstandard_constant(token: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {token!r}")


def _assert_finite_numbers(obj: Any, path: str = "$") -> None:
    if isinstance(obj, bool):
        return
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj!r}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _assert_finite_numbers(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _assert_finite_numbers(v, f"{path}[{i}]")


def load_json_strict(text_or_path: str | Path) -> Any:
    """Strictly parse RFC-8259 JSON, rejecting NaN/Infinity and duplicate object keys."""
    if isinstance(text_or_path, Path):
        raw_text = text_or_path.read_text(encoding="utf-8")
    elif isinstance(text_or_path, str):
        raw_text = text_or_path
    else:
        raise TypeError("text_or_path must be str or Path")
    parsed = json.loads(
        raw_text,
        object_pairs_hook=_reject_duplicate_keys,
        parse_constant=_reject_nonstandard_constant,
    )
    _assert_finite_numbers(parsed)
    return parsed


def dumps_json_strict(obj: Any, *, indent: int = 2) -> str:
    """Serialize to strict RFC-8259 JSON with allow_nan=False and trailing newline."""
    _assert_finite_numbers(obj)
    return json.dumps(obj, indent=indent, allow_nan=False) + "\n"


def validate_finding(item: Mapping[str, Any]) -> tuple[str, str, str]:
    """Validate a single finding record and return (id, probe, grade)."""
    if not isinstance(item, Mapping):
        raise TypeError("Finding must be a mapping")
    fid = item.get("id")
    probe = item.get("probe")
    grade = item.get("grade")
    if not isinstance(fid, str) or not fid.strip():
        raise ValueError(f"Invalid finding id: {fid!r}")
    if not isinstance(probe, str) or probe not in REQUIRED_PROBES:
        raise ValueError(f"Invalid finding probe {probe!r} for {fid!r}")
    if not isinstance(grade, str) or grade not in VALID_GRADES:
        raise ValueError(f"Invalid finding grade {grade!r} for {fid!r}")
    return fid, probe, grade


def compute_verdict(
    findings: Sequence[Mapping[str, Any]],
    completed_probes: Sequence[str],
    *,
    required_probes: Sequence[str] = REQUIRED_PROBES,
) -> dict[str, Any]:
    """Derive audit verdict purely from measured probe completion and finding grades.

    Precedence:
      1. AUDIT_INCOMPLETE if any required probe is missing from completed_probes
         or if any required probe has zero recorded findings.
      2. AUDIT_REFUTED_CRITICAL if >= 1 CRITICAL finding.
      3. AUDIT_AMENDED_MAJOR if >= 1 MAJOR finding (and 0 CRITICAL).
      4. AUDIT_CONFIRMED_WITH_MINOR_NOTES if >= 1 MINOR finding (and 0 CRITICAL/MAJOR).
      5. AUDIT_CONFIRMED if 0 CRITICAL/MAJOR/MINOR findings and >= 1 PASS finding.
    """
    if isinstance(completed_probes, (str, bytes)):
        raise TypeError("completed_probes must be a sequence of probe IDs, not str/bytes")
    req_set = set(required_probes)
    comp_list = list(completed_probes)
    for p in comp_list:
        if not isinstance(p, str) or p not in req_set:
            raise ValueError(f"Unknown probe in completed_probes: {p!r}")
    comp_set = set(comp_list)

    counts = {g: 0 for g in ("CRITICAL", "MAJOR", "MINOR", "PASS", "OPEN")}
    seen_ids: set[str] = set()
    probes_with_findings: set[str] = set()

    for item in findings:
        fid, probe, grade = validate_finding(item)
        if fid in seen_ids:
            raise ValueError(f"Duplicate finding id: {fid!r}")
        seen_ids.add(fid)
        counts[grade] += 1
        probes_with_findings.add(probe)

    missing_probes = sorted(req_set - comp_set)
    empty_probes = sorted(req_set - probes_with_findings)

    if missing_probes or empty_probes:
        verdict = VERDICT_INCOMPLETE
    elif counts["CRITICAL"] > 0:
        verdict = VERDICT_CRITICAL
    elif counts["MAJOR"] > 0:
        verdict = VERDICT_MAJOR
    elif counts["MINOR"] > 0:
        verdict = VERDICT_MINOR
    elif counts["PASS"] > 0:
        verdict = VERDICT_CONFIRMED
    else:
        verdict = VERDICT_INCOMPLETE

    return {
        "verdict": verdict,
        "counts": counts,
        "completed_probes": sorted(comp_set),
        "missing_probes": missing_probes,
        "empty_probes": empty_probes,
        "total_findings": len(seen_ids),
    }
