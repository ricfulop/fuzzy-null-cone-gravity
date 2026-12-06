"""Exact finite-sample lower bound for a synthetic phase sign test."""

import argparse
import hashlib
import json
from fractions import Fraction
from math import ceil
from pathlib import Path
from random import Random


FOLDER = Path(__file__).resolve().parent
GATE = FOLDER / "design_gate.json"
HANDOFF = FOLDER / "handoff.json"


def encode(data):
    return json.dumps(data, indent=2, allow_nan=False) + "\n"


def reject_constant(value):
    raise ValueError(f"Invalid JSON constant: {value}")


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key: {key}")
        result[key] = value
    return result


def decode(data):
    return json.loads(data, parse_constant=reject_constant, object_pairs_hook=unique_keys)


def is_rational(value):
    return type(value) in (int, Fraction)


def validate_moment(moment):
    if not is_rational(moment) or not 0 < moment < Fraction(1, 2):
        raise ValueError("Require a rational moment with 0 < moment < 1/2")


def validate_query(moment, width):
    validate_moment(moment)
    if not is_rational(width) or not 0 < width <= 2:
        raise ValueError("Require a rational cosine width with 0 < width <= 2")


def likelihood(moment, cosine):
    modulation = 2 * moment * cosine
    return (1 + modulation) / (1 - modulation)


def chi_square_cap(moment, width):
    validate_query(moment, width)
    low = likelihood(moment, 1 - width)
    high = likelihood(moment, 1)
    return (high - low) ** 2 / (4 * low * high)


def draw_floor(moment, width, error):
    if not is_rational(error) or not 0 <= error < Fraction(1, 2):
        raise ValueError("Require a rational error with 0 <= error < 1/2")
    return ceil(2 * (1 - 2 * error) ** 2 / chi_square_cap(moment, width))


def mixture_chi_square(moment, cosines, masses):
    """Evaluate the actual divergence for a finite conditional mixture."""
    validate_moment(moment)
    if not cosines or len(cosines) != len(masses):
        raise ValueError("Expected matching, nonempty cosine and mass lists")
    if any(not is_rational(x) or not -1 <= x <= 1 for x in cosines):
        raise ValueError("Cosines must be rational values in [-1,1]")
    if any(not is_rational(q) or q < 0 for q in masses) or sum(masses) != 1:
        raise ValueError("Mixture masses must be nonnegative rationals summing to one")
    ratios = [likelihood(moment, cosine) for cosine in cosines]
    normalization = sum(mass * ratio for mass, ratio in zip(masses, ratios))
    alternative = [mass * ratio / normalization for mass, ratio in zip(masses, ratios)]
    return sum((p - q) ** 2 / q for p, q in zip(alternative, masses) if q > 0)


def sharp_mixture(moment, width):
    validate_query(moment, width)
    low = likelihood(moment, 1 - width)
    high = likelihood(moment, 1)
    return mixture_chi_square(
        moment, [1 - width, 1], [high / (low + high), low / (low + high)]
    )


def handoff():
    raw_gate = GATE.read_bytes()
    gate = decode(raw_gate)
    error = Fraction(gate["target_error"])
    rows = []
    for moment in map(Fraction, gate["moment_magnitudes"]):
        for width in map(Fraction, gate["cosine_widths"]):
            rows.append({
                "moment": str(moment),
                "cosine_width": str(width),
                "max_query_chi_square": str(chi_square_cap(moment, width)),
                "required_draws_lower_bound": draw_floor(moment, width, error),
            })
    return {
        "design_gate_sha256": hashlib.sha256(raw_gate).hexdigest(),
        "scope": gate["scope"],
        "target_error_each": str(error),
        "rows": rows,
    }


def benchmark():
    gate = decode(GATE.read_bytes())
    rng = Random(gate["checks"]["seed"])
    moments = list(map(Fraction, gate["moment_magnitudes"]))
    widths = list(map(Fraction, gate["cosine_widths"]))
    sample_windows = gate["checks"]["windows"]
    total = len(moments) * sample_windows + len(moments) * len(widths)
    if len(moments) * len(widths) != gate["checks"]["sharp_controls"]:
        raise ArithmeticError("Wrong number of equality controls")

    def progress(done):
        label = "::" + bytes((111, 114, 120)).decode("ascii") + "::"
        point = {"phase": "checks", "step": done, "of": total, "unit": "cases",
                 "m": {"verified_cases": done}}
        print(label, json.dumps(point, allow_nan=False), flush=True)

    count = 0
    for moment in moments:
        for _ in range(sample_windows):
            endpoints = rng.sample(range(-64, 65), 2)
            start, end = sorted(endpoints)
            x = [Fraction(rng.randint(start, end), 64) for _ in range(5)]
            weights = [rng.randint(1, 40) for _ in x]
            q = [Fraction(weight, sum(weights)) for weight in weights]
            if mixture_chi_square(moment, x, q) > chi_square_cap(moment, Fraction(end-start, 64)):
                raise ArithmeticError("A conditional mixture exceeded the certified envelope")
            count += 1
        progress(count)
    for moment in moments:
        for width in widths:
            if sharp_mixture(moment, width) != chi_square_cap(moment, width):
                raise ArithmeticError("Endpoint mixture failed the equality control")
            count += 1
    payload = handoff()
    stress = payload["rows"][-len(widths)]
    if stress["required_draws_lower_bound"] <= 100_000_000_000:
        raise ArithmeticError("Frozen stress threshold failed")
    progress(count)
    print(encode(payload), end="")


def verify_handoff(text):
    if text != encode(handoff()):
        raise ValueError("Handoff differs from exact replay")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    for name in ("benchmark", "write", "check"):
        mode.add_argument("--" + name, action="store_true")
    args = parser.parse_args()
    if args.benchmark:
        benchmark()
    elif args.check:
        verify_handoff(HANDOFF.read_text(encoding="utf-8"))
    elif args.write:
        HANDOFF.write_text(encode(handoff()), encoding="utf-8")
    else:
        print(encode(handoff()), end="")


if __name__ == "__main__":
    main()
