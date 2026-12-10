"""Frozen Task-0 reducer for Wave 51 Track 10 (W51-XUNIFIED-DESERT-COSMO-R4).

The reducer reads the probe result files named in design_gate.json, checks their binding
(schema, baseline, manifest digests), and evaluates every pre-registered criterion against
its frozen operator and threshold. It never trusts a pass/fail flag written by a probe: each
criterion compares a raw measurement with the frozen threshold.

Order of evaluation (design_gate.json rules.order):
  1. missing or malformed input -> INVALID_AUDIT_FAIL_CLOSED
  2. failed integrity criterion -> INVALID_AUDIT_FAIL_CLOSED
  3. failed core criterion      -> REFUTED
  4. failed noncore criterion   -> AMENDED
  5. otherwise                  -> VERIFIED
"""
from __future__ import annotations

import hashlib
import json
from math import isfinite
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
GATE = json.loads((HERE / "design_gate.json").read_text())
VERIFIED, AMENDED, REFUTED, INVALID = GATE["verdicts"]
CLASSES = ("integrity", "core", "noncore")
NUMERIC_OPS = ("<", "<=", ">", ">=")
OPS = NUMERIC_OPS + ("==",)


class Incomplete(ValueError):
    """Raised for any missing, malformed or unbound input."""


def _is_number(value) -> bool:
    return type(value) in (int, float) and isfinite(value)


def _reject_constant(token: str):
    raise Incomplete(f"non-finite JSON constant {token}")


def load_json(path: Path):
    try:
        text = path.read_text()
    except (FileNotFoundError, IsADirectoryError, PermissionError) as exc:
        raise Incomplete(f"missing file {path.name}") from exc
    try:
        return json.loads(text, parse_constant=_reject_constant)
    except json.JSONDecodeError as exc:
        raise Incomplete(f"unparseable JSON {path.name}") from exc


def check_gate_structure(gate: dict) -> None:
    """Fail closed if the frozen gate itself is malformed."""
    ids = [c.get("id") for c in gate["criteria"]]
    if len(ids) != len(set(ids)):
        raise Incomplete("duplicate criterion ids")
    for crit in gate["criteria"]:
        if set(crit) != {"id", "source", "key", "op", "threshold", "class"}:
            raise Incomplete(f"malformed criterion {crit.get('id')}")
        if crit["source"] not in gate["sources"]:
            raise Incomplete(f"unknown source in {crit['id']}")
        if crit["op"] not in OPS or crit["class"] not in CLASSES:
            raise Incomplete(f"bad op or class in {crit['id']}")
        thr = crit["threshold"]
        if crit["op"] in NUMERIC_OPS and not _is_number(thr):
            raise Incomplete(f"non-numeric threshold in {crit['id']}")
        if crit["op"] == "==" and not (_is_number(thr) or type(thr) in (bool, str)):
            raise Incomplete(f"bad equality threshold in {crit['id']}")


def compare(value, op: str, threshold) -> bool:
    """Apply a frozen operator. Raises Incomplete when the value has the wrong type."""
    if op in NUMERIC_OPS:
        if not _is_number(value):
            raise Incomplete("numeric criterion needs a finite int or float")
        if op == "<":
            return value < threshold
        if op == "<=":
            return value <= threshold
        if op == ">":
            return value > threshold
        return value >= threshold
    if op != "==":
        raise Incomplete(f"unknown operator {op}")
    if type(threshold) is bool:
        if type(value) is not bool:
            raise Incomplete("boolean criterion needs a bool")
        return value is threshold
    if type(threshold) is str:
        if type(value) is not str:
            raise Incomplete("string criterion needs a str")
        return value == threshold
    if not _is_number(value):
        raise Incomplete("numeric equality needs a finite int or float")
    return value == threshold


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_sources(root: Path) -> dict:
    """Load and bind every source file; raise Incomplete on any defect."""
    manifest = load_json(root / GATE["manifest"])
    if not isinstance(manifest, dict) or manifest.get("baseline") != GATE["baseline"]:
        raise Incomplete("manifest baseline mismatch")
    files = manifest.get("files")
    expected_paths = set(GATE["sources"].values())
    if not isinstance(files, dict) or set(files) != expected_paths:
        raise Incomplete("manifest does not list exactly the source files")
    sources = {}
    for name, rel in GATE["sources"].items():
        path = root / rel
        if not path.is_file():
            raise Incomplete(f"missing source {rel}")
        if files[rel] != _sha256(path):
            raise Incomplete(f"manifest digest mismatch for {rel}")
        obj = load_json(path)
        if not isinstance(obj, dict):
            raise Incomplete(f"source {rel} is not an object")
        if obj.get("schema") != 1 or obj.get("baseline") != GATE["baseline"]:
            raise Incomplete(f"source {rel} has wrong schema or baseline")
        if not isinstance(obj.get("measurements"), dict):
            raise Incomplete(f"source {rel} lacks measurements")
        sources[name] = obj
    return sources


def evaluate(sources: dict) -> dict:
    """Evaluate all criteria on already-loaded sources (dict name -> object)."""
    check_gate_structure(GATE)
    outcomes = {}
    failed = {cls: [] for cls in CLASSES}
    for crit in GATE["criteria"]:
        src = sources.get(crit["source"])
        if not isinstance(src, dict) or not isinstance(src.get("measurements"), dict):
            raise Incomplete(f"source {crit['source']} unavailable")
        meas = src["measurements"]
        if crit["key"] not in meas:
            raise Incomplete(f"missing measurement {crit['key']}")
        value = meas[crit["key"]]
        ok = compare(value, crit["op"], crit["threshold"])
        outcomes[crit["id"]] = {"class": crit["class"], "value": value, "pass": ok}
        if not ok:
            failed[crit["class"]].append(crit["id"])
    if failed["integrity"]:
        verdict = INVALID
    elif failed["core"]:
        verdict = REFUTED
    elif failed["noncore"]:
        verdict = AMENDED
    else:
        verdict = VERIFIED
    return {
        "verdict": verdict,
        "failed": {cls: sorted(ids) for cls, ids in failed.items()},
        "counts": {
            cls: {
                "total": sum(1 for c in GATE["criteria"] if c["class"] == cls),
                "failed": len(failed[cls]),
            }
            for cls in CLASSES
        },
        "outcomes": outcomes,
    }


def reduce_dir(root: Path) -> dict:
    """Fail-closed entry point over a lane directory."""
    try:
        return evaluate(load_sources(root))
    except Incomplete as exc:
        return {"verdict": INVALID, "incomplete": str(exc)}
    except (KeyError, TypeError, AttributeError, OverflowError) as exc:
        return {"verdict": INVALID, "incomplete": f"{type(exc).__name__}"}


def main(argv: list[str]) -> int:
    positional = [a for a in argv[1:] if not a.startswith("--")]
    root = Path(positional[0]).resolve() if positional else HERE
    result = reduce_dir(root)
    out = json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if "--write" in argv:
        (root / "results" / "verdict.json").write_text(out)
    print(result["verdict"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
