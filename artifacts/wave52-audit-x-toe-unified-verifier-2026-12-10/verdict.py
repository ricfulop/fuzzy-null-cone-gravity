"""Frozen Task-0 verdict reducer for Wave 52 Track 3 cross-family audit."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
GATE = json.loads((HERE / "design_gate.json").read_bytes())
TARGET_PASS = GATE["target_closure_verdict"]
TARGET_REJECT = GATE["target_reject_verdict"]
TARGET_REDUCER_SHA256 = GATE["target_frozen_sha256"]["verdict.py"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def finite_tree(value, *, no_null=False):
    if isinstance(value, dict):
        for item in value.values():
            finite_tree(item, no_null=no_null)
    elif isinstance(value, list):
        for item in value:
            finite_tree(item, no_null=no_null)
    elif isinstance(value, float):
        require(math.isfinite(value), "nonfinite value")
    elif value is None:
        require(not no_null, "null value")


def _unique_pairs(pairs):
    out = {}
    for key, value in pairs:
        require(key not in out, f"duplicate JSON key: {key}")
        out[key] = value
    return out


def parse(blob):
    value = json.loads(blob, object_pairs_hook=_unique_pairs)
    finite_tree(value)
    return value


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def digest(blob):
    return sha256(blob).hexdigest()


def hygiene(root):
    forbidden = [bytes(codes) for codes in GATE["forbidden_byte_sequences"]]
    for path in sorted(Path(root).rglob("*")):
        if path.is_file() and path.suffix.lower() not in {".png", ".pdf"}:
            raw = path.read_bytes().lower()
            require(not any(token in raw for token in forbidden), f"forbidden content in {path.name}")


def _valid_string_list(items, label):
    if type(items) is not list:
        raise ValueError(f"{label} must be a list")
    for item in items:
        if type(item) is not str or not item.strip():
            raise ValueError(f"{label} entries must be non-empty strings")
    return list(items)


def reduce(record):
    """Map complete audit evidence to VERIFIED, AMENDED, REFUTED, or None (fail closed)."""
    if not isinstance(record, dict):
        return {
            "verdict": None,
            "pending": ["record"],
            "physical_refutations": [],
            "amendments": [],
        }
    try:
        finite_tree(record)
        physical_refutations = _valid_string_list(record.get("physical_refutations", []), "physical_refutations")
        amendments = _valid_string_list(record.get("amendments", []), "amendments")
    except ValueError as exc:
        return {
            "verdict": None,
            "pending": [str(exc)],
            "physical_refutations": [],
            "amendments": [],
        }

    completed = record.get("completed", {})
    if not isinstance(completed, dict):
        completed = {}
    sets = record.get("repair_sets", {})
    if not isinstance(sets, dict):
        sets = {}

    pending = [name for name in GATE["required_probes"] if completed.get(name) is not True]

    f0 = sets.get("F0", {})
    f0_ok = (
        isinstance(f0, dict)
        and f0.get("physical_counterfactual_complete") is True
        and f0.get("reducer_sha256") == TARGET_REDUCER_SHA256
        and f0.get("verdict") == TARGET_PASS
    )
    if not f0_ok:
        pending.insert(0, "F0")

    reducer_physical_failures = []
    for name in sorted(GATE["repair_sets"], key=lambda k: int(k[1:])):
        if name == "F0":
            continue
        row = sets.get(name, {})
        if not isinstance(row, dict):
            pending.append(name)
            continue
        complete = row.get("physical_counterfactual_complete") is True
        sha_ok = row.get("reducer_sha256") == TARGET_REDUCER_SHA256
        outcome = row.get("verdict")
        phys_fail = row.get("physical_failure") is True
        if not complete or not sha_ok or outcome not in (TARGET_PASS, TARGET_REJECT):
            pending.append(name)
        elif outcome == TARGET_REJECT:
            if phys_fail:
                reducer_physical_failures.append(name)
            else:
                pending.append(name)

    all_physical_refutations = list(physical_refutations)
    for name in reducer_physical_failures:
        tag = f"counterfactual:{name}:reducer_physical_rejection"
        if tag not in all_physical_refutations:
            all_physical_refutations.append(tag)

    if f0_ok and all_physical_refutations:
        verdict = "REFUTED"
    elif pending:
        verdict = None
    else:
        verdict = "AMENDED" if amendments else "VERIFIED"

    return {
        "verdict": verdict,
        "pending": pending,
        "physical_refutations": all_physical_refutations,
        "reducer_physical_failures": reducer_physical_failures,
        "amendments": amendments,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    args = parser.parse_args()
    print(json.dumps(reduce(parse(args.record.read_bytes())), indent=2, sort_keys=True))
