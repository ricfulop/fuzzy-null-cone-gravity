"""Enclose the real first phase moment using exact rational arithmetic."""

import argparse
import hashlib
import json
import re
from fractions import Fraction
from pathlib import Path


FOLDER = Path(__file__).resolve().parent
GATE = FOLDER / "design_gate.json"
HANDOFF = FOLDER / "handoff.json"
RATIONAL = re.compile(r"-?[0-9]+(?:/[0-9]+)?")


def reject_constant(value):
    raise ValueError(f"Invalid JSON constant: {value}")


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key: {key}")
        result[key] = value
    return result


def decode_json(data):
    return json.loads(data, parse_constant=reject_constant, object_pairs_hook=unique_keys)


def encode_json(data):
    return json.dumps(data, indent=2, allow_nan=False) + "\n"


def exact(value):
    if type(value) is int:
        return Fraction(value)
    if isinstance(value, str) and RATIONAL.fullmatch(value):
        try:
            return Fraction(value)
        except ZeroDivisionError as exc:
            raise ValueError("A rational denominator must be positive") from exc
    raise ValueError(f"Expected a rational string or integer, got {value!r}")


def minimum_mean(rows):
    """Minimize over mass endpoints. Each row is (lower, upper, score)."""
    total_mass = sum(low for low, _, _ in rows)
    numerator = sum(low * score for low, _, score in rows)
    minimum = numerator / total_mass
    for low, high, score in sorted(rows, key=lambda row: row[2]):
        added_mass = high - low
        numerator += added_mass * score
        total_mass += added_mass
        minimum = min(minimum, numerator / total_mass)
    return minimum


def phase_interval(bins):
    if not isinstance(bins, list) or not bins:
        raise ValueError("Expected a nonempty list of bins")

    rows = []
    for row in bins:
        if not isinstance(row, list) or len(row) != 4:
            raise ValueError("Expected four rational bounds per bin")
        low, high, cosine_low, cosine_high = map(exact, row)
        if not 0 <= low <= high:
            raise ValueError("Invalid mass bounds")
        if not -1 <= cosine_low <= cosine_high <= 1:
            raise ValueError("Invalid cosine bounds")
        rows.append((low, high, cosine_low, cosine_high))
    if not sum(row[0] for row in rows) > 0:
        raise ValueError("The total lower mass bound must be positive")

    lower = minimum_mean([(low, high, a) for low, high, a, _ in rows])
    upper = -minimum_mean([(low, high, -b) for low, high, _, b in rows])
    if lower > 0:
        verdict = "POSITIVE"
    elif upper < 0:
        verdict = "NEGATIVE"
    else:
        verdict = "UNRESOLVED"
    return {"lower": str(lower), "upper": str(upper), "verdict": verdict}


def frozen_handoff():
    gate_bytes = GATE.read_bytes()
    gate = decode_json(gate_bytes)
    cases = [
        {"id": case["id"], **phase_interval(case["bins"])}
        for case in gate["frozen_cases"]
    ]
    return {
        "schema_version": gate["schema_version"],
        "design_gate_sha256": hashlib.sha256(gate_bytes).hexdigest(),
        "scope": gate["scope"],
        "cases": cases,
    }


def verify_handoff(payload):
    if payload != encode_json(frozen_handoff()):
        raise ValueError("Handoff differs from exact replay")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--input", type=Path, help="JSON array of four rational bounds per bin")
    mode.add_argument("--check", action="store_true", help="Verify the committed handoff")
    mode.add_argument("--write", action="store_true", help="Regenerate the frozen handoff")
    args = parser.parse_args()
    if args.input:
        print(encode_json(phase_interval(decode_json(args.input.read_bytes()))), end="")
    elif args.check:
        verify_handoff(HANDOFF.read_text(encoding="utf-8"))
        print("Handoff matches exact replay.")
    else:
        payload = encode_json(frozen_handoff())
        if args.write:
            HANDOFF.write_text(payload, encoding="utf-8")
        else:
            print(payload, end="")


if __name__ == "__main__":
    main()
