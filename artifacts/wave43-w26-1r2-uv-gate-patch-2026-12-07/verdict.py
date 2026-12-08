"""Frozen Task-0 verdict rules for Track W43-W26-1R2 (Wave 43).

This file is committed together with design_gate.json before the patched gate is run
against any X26-1, X26-1R, boundary-table or fuzz case, and is never modified
afterwards.  It maps a record of boolean checks to one of

    PATCH_REFUTED   any scope invariant not literally true, or any patch check literally false;
    PATCH_HOLD      otherwise, any patch check missing or non-boolean, any deliverable not
                    literally true, or any check name the design gate does not list;
    PATCH_VERIFIED  every scope invariant, patch check and deliverable literally true.

The check names are read from design_gate.json (scope_invariants, patch_checks,
deliverables).  A record is a JSON object {"checks": {name: bool, ...}}.

Usage:
    python verdict.py RECORD.json     print the verdict for a check record
    python verdict.py --selftest      exercise every rule on synthetic records
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
GATE_PATH = LANE / "design_gate.json"

VERDICTS = ("PATCH_REFUTED", "PATCH_HOLD", "PATCH_VERIFIED")


# ---------------------------------------------------------------------------
# Strict JSON (RFC 8259: no NaN or Infinity, no duplicate keys)
# ---------------------------------------------------------------------------
def _reject_constant(token: str) -> Any:
    raise ValueError(f"non-finite JSON constant {token!r}")


def _no_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key {key!r}")
        out[key] = value
    return out


def loads_strict_json(text: str) -> Any:
    return json.loads(text, parse_constant=_reject_constant, object_pairs_hook=_no_duplicates)


def load_strict_json(path: Path | str) -> Any:
    with open(path, "r", encoding="utf-8") as handle:
        return loads_strict_json(handle.read())


def dump_strict_json(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


# ---------------------------------------------------------------------------
# Frozen rules
# ---------------------------------------------------------------------------
def frozen_names(gate: dict[str, Any] | None = None) -> tuple[list[str], list[str], list[str]]:
    gate = load_strict_json(GATE_PATH) if gate is None else gate
    return list(gate["scope_invariants"]), list(gate["patch_checks"]), list(gate["deliverables"])


def evaluate(record: Any, gate: dict[str, Any] | None = None) -> dict[str, Any]:
    """Apply the frozen precedence.  Only the literal booleans True and False count."""
    scope, patch, deliverables = frozen_names(gate)
    checks = record.get("checks") if isinstance(record, dict) else None
    if not isinstance(checks, dict):
        checks = {}

    def literally(name: str, value: bool) -> bool:
        return name in checks and type(checks[name]) is bool and checks[name] is value

    scope_not_true = [k for k in scope if not literally(k, True)]
    patch_false = [k for k in patch if literally(k, False)]
    patch_open = [k for k in patch if not literally(k, True) and not literally(k, False)]
    deliverables_not_true = [k for k in deliverables if not literally(k, True)]
    known = set(scope) | set(patch) | set(deliverables)
    unknown = sorted(str(k) for k in checks if k not in known)
    if scope_not_true or patch_false:
        verdict = "PATCH_REFUTED"
    elif patch_open or deliverables_not_true or unknown:
        verdict = "PATCH_HOLD"
    else:
        verdict = "PATCH_VERIFIED"
    return {
        "verdict": verdict,
        "scope_invariants_not_true": scope_not_true,
        "patch_checks_false": patch_false,
        "patch_checks_missing_or_non_boolean": patch_open,
        "deliverables_not_true": deliverables_not_true,
        "unknown_checks": unknown,
    }


def decide(record: Any, gate: dict[str, Any] | None = None) -> str:
    return evaluate(record, gate)["verdict"]


# ---------------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------------
def selftest(gate: dict[str, Any] | None = None) -> list[str]:
    """Return the list of failed self-test cases (empty when every rule behaves as frozen)."""
    scope, patch, deliverables = frozen_names(gate)
    good = {k: True for k in scope + patch + deliverables}
    cases: list[tuple[str, dict[str, Any], str]] = [
        ("all_true", good, "PATCH_VERIFIED"),
        ("scope_false", good | {scope[0]: False}, "PATCH_REFUTED"),
        ("scope_missing", {k: v for k, v in good.items() if k != scope[-1]}, "PATCH_REFUTED"),
        ("scope_non_boolean", good | {scope[1]: 1}, "PATCH_REFUTED"),
        ("patch_false", good | {patch[0]: False}, "PATCH_REFUTED"),
        ("patch_false_beats_hold", good | {patch[1]: False, deliverables[0]: False}, "PATCH_REFUTED"),
        ("patch_missing", {k: v for k, v in good.items() if k != patch[-1]}, "PATCH_HOLD"),
        ("patch_non_boolean", good | {patch[2]: "true"}, "PATCH_HOLD"),
        ("patch_integer_one", good | {patch[3]: 1}, "PATCH_HOLD"),
        ("deliverable_false", good | {deliverables[0]: False}, "PATCH_HOLD"),
        ("deliverable_missing", {k: v for k, v in good.items() if k != deliverables[-1]}, "PATCH_HOLD"),
        ("deliverable_none", good | {deliverables[1]: None}, "PATCH_HOLD"),
        ("unknown_name", good | {"P.not_registered": True}, "PATCH_HOLD"),
    ]
    failed = [name for name, checks, want in cases if decide({"checks": checks}, gate) != want]
    for name, record, want in (("not_a_dict", [], "PATCH_REFUTED"), ("checks_not_a_dict", {"checks": []}, "PATCH_REFUTED")):
        if decide(record, gate) != want:
            failed.append(name)
    return failed


def main(argv: list[str]) -> int:
    if argv[:1] == ["--selftest"]:
        failed = selftest()
        print("selftest " + ("passed" if not failed else "FAILED: " + ", ".join(failed)))
        return 0 if not failed else 1
    if len(argv) != 1:
        print(__doc__)
        return 2
    print(decide(load_strict_json(argv[0])))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
