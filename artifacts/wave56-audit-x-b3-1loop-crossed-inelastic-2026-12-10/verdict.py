"""Frozen Task-0 fail-closed audit verifier for Wave 56 Track 2A (Schema v5 v4 guards)."""
from __future__ import annotations

import argparse
from decimal import Decimal, InvalidOperation
from hashlib import sha256
import json
import math
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
HEX64_RE = re.compile(r"^[a-f0-9]{64}$")
RFC8259_NUM_RE = re.compile(r"^-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?$")

VERIFIED = "VERIFIED"
AMENDED = "AMENDED"
REFUTED = "REFUTED"
INVALID = "INVALID_FAIL_CLOSED"


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def digest(blob: bytes) -> str:
    return sha256(blob).hexdigest()


def is_ascii_printable_key(key) -> bool:
    return type(key) is str and len(key) > 0 and key.isascii() and all(32 <= ord(c) <= 126 for c in key)


def _reject_constant(token: str):
    raise ValueError(f"non-finite JSON constant: {token}")


def scan_raw_json_numbers(text: str) -> None:
    require("\x00" not in text, "NUL byte in JSON input")
    require(not text.startswith("\ufeff"), "UTF-8 BOM disallowed in JSON input")
    n = len(text)
    i = 0
    while i < n:
        ch = text[i]
        if ch in " \t\r\n{}[],:":
            i += 1
            continue
        if ch == '"':
            i += 1
            while i < n:
                c = text[i]
                if c == "\\":
                    i += 2
                    continue
                if c == '"':
                    i += 1
                    break
                i += 1
            else:
                raise json.JSONDecodeError("unterminated string", text, i)
            continue
        start = i
        while i < n and text[i] not in ' \t\r\n{}[],:"':
            i += 1
        tok = text[start:i]
        if tok in ("true", "false", "null"):
            continue
        if tok in ("NaN", "Infinity", "-Infinity", "+Infinity", "+NaN", "-NaN"):
            raise ValueError("non-finite JSON number")
        if not RFC8259_NUM_RE.fullmatch(tok):
            raise json.JSONDecodeError(f"invalid JSON token: {tok!r}", text, start)
        if "." in tok or "e" in tok or "E" in tok:
            try:
                dec = Decimal(tok)
            except InvalidOperation as exc:
                raise ValueError("non-finite decimal token") from exc
            require(dec.is_finite(), "non-finite decimal token")
            try:
                fval = float(dec)
            except OverflowError as exc:
                raise ValueError("binary64 overflow in JSON number") from exc
            require(math.isfinite(fval), "binary64 overflow in JSON number")


def _unique_pairs(pairs):
    doc = {}
    for key, value in pairs:
        require(is_ascii_printable_key(key), f"non-ASCII or non-printable key: {key!r}")
        require(key not in doc, f"duplicate JSON key: {key}")
        doc[key] = value
    return doc


def _finite_tree(value) -> None:
    if isinstance(value, dict):
        for k, v in value.items():
            require(is_ascii_printable_key(k), f"invalid key: {k!r}")
            _finite_tree(v)
    elif isinstance(value, list):
        for item in value:
            _finite_tree(item)
    elif isinstance(value, Decimal):
        require(value.is_finite(), "non-finite decimal value")
        try:
            fval = float(value)
        except OverflowError as exc:
            raise ValueError("binary64 overflow") from exc
        require(math.isfinite(fval), "binary64 overflow")
    elif isinstance(value, float):
        require(math.isfinite(value), "non-finite float value")


def parse(blob: bytes | str):
    if isinstance(blob, (bytes, bytearray)):
        text = bytes(blob).decode("utf-8", errors="strict")
    elif isinstance(blob, str):
        text = blob
    else:
        raise ValueError(f"JSON input must be bytes or str, got {type(blob).__name__}")
    scan_raw_json_numbers(text)
    doc = json.loads(
        text,
        parse_float=Decimal,
        parse_int=int,
        parse_constant=_reject_constant,
        object_pairs_hook=_unique_pairs,
    )
    _finite_tree(doc)
    return doc


def hygiene(root: Path) -> None:
    forbidden_token = bytes((111, 114, 120))
    private_prefixes = (
        bytes((47, 85, 115, 101, 114, 115, 47)),
        bytes((47, 104, 111, 109, 101, 47)),
    )
    for path in sorted(root.rglob("*")):
        rel = path.relative_to(root).as_posix()
        require(not path.is_symlink(), f"unexpected symlink: {rel}")
        require("__pycache__" not in rel and not rel.endswith(".pyc"), f"bytecode cache present: {rel}")
        if not path.is_file():
            continue
        require(forbidden_token not in rel.lower().encode(), f"reserved token in filename: {rel}")
        if path.suffix.lower() in (".png", ".pdf"):
            continue
        raw = path.read_bytes()
        require(forbidden_token not in raw.lower(), f"reserved token in file: {rel}")
        for pref in private_prefixes:
            require(pref not in raw, f"private host path in file: {rel}")


DESIGN = parse((HERE / "design_gate.json").read_bytes())
TARGET_VERDICT = DESIGN["target"]["verdict"]
ALLOWED_TARGET_VERDICTS = frozenset(DESIGN["allowed_target_verdicts"])
MIN_COUNTS = DESIGN["minimum_counts"]
CUSTODY_KEYS = frozenset(DESIGN["custody_keys"])
VERIFICATION_KEYS = frozenset(DESIGN["verification_keys"])
DECISIVE_KEYS = frozenset(DESIGN["decisive_keys"])
COUNTERFACTUAL_KEYS = frozenset(DESIGN["counterfactual_keys"])
FLAG_KEYS = frozenset(DESIGN["flag_keys"])
COUNT_KEYS = frozenset(DESIGN["count_keys"])
METRIC_KEYS = frozenset(DESIGN["metric_keys"])
REQUIRED_DIGESTS = frozenset(DESIGN["required_artifact_digests"])

TOP_KEYS = frozenset({
    "schema_version",
    "custody",
    "verification",
    "decisive",
    "counterfactuals",
    "flags",
    "counts",
    "metrics",
    "artifact_digests",
})


def _exact_int(value, label: str, nonnegative: bool = True) -> int:
    require(type(value) is int, f"{label} must be exact int, got {type(value).__name__}")
    try:
        fval = float(value)
    except OverflowError as exc:
        raise ValueError(f"{label} overflows binary64") from exc
    require(math.isfinite(fval), f"{label} is not finite")
    require(not nonnegative or value >= 0, f"{label} must be nonnegative")
    return value


def _real_nonneg(value, label: str) -> Decimal:
    require(type(value) is not bool, f"{label} must be real number, got bool")
    if type(value) is Decimal:
        dec = value
    elif type(value) is int:
        dec = Decimal(value)
    elif type(value) is float:
        require(math.isfinite(value), f"{label} is not finite")
        dec = Decimal(repr(value))
    else:
        raise ValueError(f"{label} must be finite real number, got {type(value).__name__}")
    require(dec.is_finite(), f"{label} is not finite")
    try:
        fval = float(dec)
    except OverflowError as exc:
        raise ValueError(f"{label} overflows binary64") from exc
    require(math.isfinite(fval), f"{label} is not finite")
    require(dec >= 0, f"{label} must be nonnegative")
    return dec


def _check_mapping(record, expected_keys: frozenset[str], allowed_vals: frozenset[str], label: str) -> None:
    require(type(record) is dict and set(record) == expected_keys, f"{label} keys mismatch")
    for k, v in record.items():
        require(type(v) is str and v in allowed_vals, f"{label}.{k} invalid value: {v!r}")


def _check_digests(digests, root_dir: Path | None) -> None:
    require(type(digests) is dict and set(digests) == REQUIRED_DIGESTS, "artifact_digests keys mismatch")
    for rel, hex_val in digests.items():
        require(type(rel) is str and ".." not in Path(rel).parts and not Path(rel).is_absolute(),
                f"invalid digest path: {rel!r}")
        require(type(hex_val) is str and HEX64_RE.fullmatch(hex_val) is not None,
                f"invalid SHA-256 hex digest for {rel}: {hex_val!r}")
        if root_dir is not None:
            resolved_root = root_dir.resolve()
            target = (resolved_root / rel).resolve()
            require(resolved_root in target.parents and target.is_file(),
                    f"missing artifact for digest check: {rel}")
            actual = digest(target.read_bytes())
            require(actual == hex_val, f"SHA-256 mismatch for {rel}: expected {hex_val}, got {actual}")


def evaluate(doc, root_dir: Path | None = None) -> dict:
    require(type(doc) is dict and set(doc) == TOP_KEYS, "top-level evidence keys mismatch")
    schema_v = _exact_int(doc["schema_version"], "schema_version", nonnegative=True)
    require(schema_v == 1, f"unsupported schema_version: {schema_v}")

    custody = doc["custody"]
    verification = doc["verification"]
    decisive = doc["decisive"]
    counterfactuals = doc["counterfactuals"]
    flags = doc["flags"]
    counts = doc["counts"]
    metrics = doc["metrics"]
    artifact_digests = doc["artifact_digests"]

    _check_mapping(custody, CUSTODY_KEYS, frozenset({"pass", "fail", "unresolved"}), "custody")
    _check_mapping(verification, VERIFICATION_KEYS, frozenset({"pass", "fail", "unresolved"}), "verification")
    _check_mapping(decisive, DECISIVE_KEYS, frozenset({"witness", "clear", "unresolved"}), "decisive")
    _check_mapping(counterfactuals, COUNTERFACTUAL_KEYS, ALLOWED_TARGET_VERDICTS, "counterfactuals")

    require(type(flags) is dict and set(flags) == FLAG_KEYS, "flags keys mismatch")
    for k, v in flags.items():
        require(type(v) is bool, f"flags.{k} must be bool")

    require(type(counts) is dict and set(counts) == COUNT_KEYS, "counts keys mismatch")
    checked_counts = {k: _exact_int(counts[k], f"counts.{k}", nonnegative=True) for k in COUNT_KEYS}

    require(type(metrics) is dict and set(metrics) == METRIC_KEYS, "metrics keys mismatch")
    for k in METRIC_KEYS:
        _real_nonneg(metrics[k], f"metrics.{k}")

    _check_digests(artifact_digests, root_dir)

    require(checked_counts["gigalean_vbm_writes"] == 0, "nonzero gigalean_vbm_writes forbidden")
    require(checked_counts["paid_spend_usd"] == 0, "nonzero paid_spend_usd forbidden")
    require(
        checked_counts["tamper_fixtures_rejected"] + checked_counts["tamper_bypasses_found"]
        == checked_counts["tamper_fixtures_total"],
        "tamper fixture counts do not sum to total",
    )
    if checked_counts["tamper_bypasses_found"] > 0:
        require(flags["verifier_hardening_gap"], "tamper bypasses require verifier_hardening_gap=true")

    if verification["probe1_fresh_replay"] == "pass":
        require(
            checked_counts["target_pytest_passed"] >= MIN_COUNTS["target_pytest_passed"],
            "target_pytest_passed below minimum",
        )
    if verification["probe1_tamper_audit"] == "pass":
        require(
            checked_counts["tamper_fixtures_total"] >= MIN_COUNTS["tamper_fixtures_total"],
            "tamper_fixtures_total below minimum",
        )
    if verification["probe2_independent_rebuild"] == "pass":
        require(
            checked_counts["gamma_reflection_probes"] >= MIN_COUNTS["gamma_reflection_probes"]
            and checked_counts["anchors_rebuilt"] >= MIN_COUNTS["anchors_rebuilt"]
            and checked_counts["blocks_rebuilt"] >= MIN_COUNTS["blocks_rebuilt"],
            "probe2 rebuild counts below minimum",
        )
    if verification["probe4_audit_lean_cert"] == "pass":
        require(
            checked_counts["audit_lean_theorems"] >= MIN_COUNTS["audit_lean_theorems"]
            and checked_counts["audit_lean_mutations_killed"] == checked_counts["audit_lean_theorems"]
            and checked_counts["audit_lean_axioms"] == 0
            and checked_counts["audit_lean_imports"] == 0
            and checked_counts["audit_lean_sorry"] == 0
            and checked_counts["audit_lean_warnings"] == 0,
            "audit Lean certificate counts inconsistent with pass",
        )
    if verification["probe4_gigalean_pins"] == "pass":
        require(
            checked_counts["gigalean_pins_checked"] >= MIN_COUNTS["gigalean_pins_checked"],
            "gigalean_pins_checked below minimum",
        )
    if decisive["lean_or_pin_contradiction"] == "clear":
        require(
            checked_counts["target_lean_theorems"] >= MIN_COUNTS["target_lean_theorems"]
            and checked_counts["target_lean_mutations_killed"] == checked_counts["target_lean_theorems"],
            "target Lean counts inconsistent with clear lean_or_pin_contradiction",
        )
    if verification["probe5_figures"] == "pass":
        require(
            checked_counts["figures_rendered"] >= MIN_COUNTS["figures_rendered"],
            "figures_rendered below minimum",
        )

    cf_all_match = all(v == TARGET_VERDICT for v in counterfactuals.values())
    if not cf_all_match:
        require(
            decisive["counterfactual_verdict_flip"] == "witness",
            "counterfactual flip requires decisive.counterfactual_verdict_flip == witness",
        )
    else:
        require(
            decisive["counterfactual_verdict_flip"] != "witness",
            "counterfactual_verdict_flip == witness contradicts matching counterfactuals",
        )

    if any(v != "pass" for v in custody.values()):
        return {"verdict": INVALID, "reason": "custody gate not all pass"}

    if "witness" in decisive.values() or not cf_all_match:
        return {"verdict": REFUTED, "reason": "decisive contradiction witness established"}

    if (
        flags["verifier_hardening_gap"]
        or flags["scope_amendment_required"]
        or any(v != "pass" for v in verification.values())
        or any(v != "clear" for v in decisive.values())
    ):
        return {"verdict": AMENDED, "reason": "target verdict holds with hardening or scope amendment"}

    return {"verdict": VERIFIED, "reason": "all custody, verification, decisive, and scope checks clear"}


def classify_bytes(blob: bytes | str, root_dir: Path | None = None) -> dict:
    try:
        doc = parse(blob)
        return evaluate(doc, root_dir=root_dir)
    except (ValueError, TypeError, OverflowError, RecursionError, json.JSONDecodeError, UnicodeDecodeError, OSError) as exc:
        return {"verdict": INVALID, "error": str(exc)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--verify-digests", action="store_true")
    args = parser.parse_args()
    root_dir = HERE if args.verify_digests else None
    result = classify_bytes(args.evidence.read_bytes(), root_dir=root_dir)
    print(json.dumps(result, indent=2, sort_keys=True))
    if result["verdict"] == INVALID:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
