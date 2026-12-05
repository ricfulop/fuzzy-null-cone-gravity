"""Grade-driven verdict reducer and strict RFC-8259 JSON utilities for Wave 25 X-A1b4-U2T2."""
from __future__ import annotations

import json
from typing import Any, Mapping, Sequence

VALID_SEVERITIES = frozenset({"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"})
REQUIRED_PROBES = (
    "P1_provenance_quarantine_and_isolated_replays",
    "P2_a1b4_dual_signature_action_to_amplitude_audit",
    "P3_u2t2_full_diffeomorphism_ward_and_normalization_audit",
    "P4_u2t2_exact_factorization_and_u2t3_pre_run_gate_audit",
    "P5_pure_init_lean_formalization",
    "P6_figure_reproduce_tamper_and_mirror",
)
VALID_VERDICTS = frozenset({
    "AUDIT_VERIFIED_PASS",
    "AUDIT_VERIFIED_WITH_CORRECTIONS",
    "AUDIT_AMENDED_MAJOR",
    "AUDIT_REFUTED_CRITICAL",
    "AUDIT_BLOCKED",
})


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON object key: {k!r}")
        out[k] = v
    return out


def _reject_nonstandard_constant(token: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {token!r}")


def loads_strict_json(raw: str) -> Any:
    """Parse JSON strictly rejecting duplicate keys and NaN/Infinity constants."""
    return json.loads(
        raw,
        object_pairs_hook=_reject_duplicate_keys,
        parse_constant=_reject_nonstandard_constant,
    )


def dumps_strict_json(obj: Any) -> str:
    """Serialize canonical strict RFC-8259 JSON with sorted keys and allow_nan=False."""
    return json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n"


def reduce_audit_verdict(
    probe_status: Mapping[str, str],
    findings: Sequence[Mapping[str, Any]],
) -> dict[str, Any]:
    """Derive the overall audit verdict purely from probe completion and finding severities."""
    missing = [p for p in REQUIRED_PROBES if p not in probe_status]
    incomplete = [p for p in REQUIRED_PROBES if probe_status.get(p) != "COMPLETED"]

    counts = {sev: 0 for sev in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")}
    for idx, f in enumerate(findings):
        sev = f.get("severity")
        if sev not in VALID_SEVERITIES:
            raise ValueError(f"Finding {idx} has invalid severity: {sev!r}")
        counts[sev] += 1

    if missing or incomplete:
        verdict = "AUDIT_BLOCKED"
        rationale = f"Incomplete required probes: missing={missing}, incomplete={incomplete}"
    elif counts["CRITICAL"] > 0:
        verdict = "AUDIT_REFUTED_CRITICAL"
        rationale = f"{counts['CRITICAL']} CRITICAL finding(s) refute a headline target claim."
    elif counts["MAJOR"] > 0:
        verdict = "AUDIT_AMENDED_MAJOR"
        rationale = (
            f"0 CRITICAL and {counts['MAJOR']} MAJOR finding(s) require explicit amendment "
            f"({counts['MINOR']} MINOR, {counts['VERIFIED_PASS']} VERIFIED_PASS)."
        )
    elif counts["MINOR"] > 0:
        verdict = "AUDIT_VERIFIED_WITH_CORRECTIONS"
        rationale = (
            f"0 CRITICAL, 0 MAJOR, and {counts['MINOR']} MINOR finding(s) "
            f"({counts['VERIFIED_PASS']} VERIFIED_PASS)."
        )
    else:
        verdict = "AUDIT_VERIFIED_PASS"
        rationale = f"All {len(REQUIRED_PROBES)} probes completed with 0 defects."

    assert verdict in VALID_VERDICTS
    return {
        "verdict": verdict,
        "counts": counts,
        "missing_probes": missing,
        "incomplete_probes": incomplete,
        "rationale": rationale,
    }
