"""Compute a sharp phase-mean interval under adjacent-bin mass constraints."""

import argparse
import hashlib
import json
from fractions import Fraction
from itertools import accumulate, product
from operator import mul
from pathlib import Path
from random import Random


FOLDER = Path(__file__).resolve().parent
GATE = FOLDER / "design_gate.json"
HANDOFF = FOLDER / "handoff.json"


def rational(value):
    if type(value) not in (str, int):
        raise ValueError("Rationals must be encoded as strings or integers")
    return Fraction(value)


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


def lower_endpoint(ratios, scores):
    """Minimize the normalized mean by exact fractional programming."""
    trial = Fraction(1)
    for _ in range(len(ratios) + 2):
        numerator, mass = scores[-1], Fraction(1)
        for (low, high), score in zip(reversed(ratios), reversed(scores[:-1])):
            selected = high if numerator < trial * mass else low
            numerator = score + selected * numerator
            mass = 1 + selected * mass
        new_trial = numerator / mass
        if new_trial == trial:
            return new_trial
        trial = new_trial
    raise ArithmeticError("A ratio endpoint switched more than once")


def describe(lower, upper):
    verdict = "UNRESOLVED"
    if lower > 0:
        verdict = "POSITIVE"
    elif upper < 0:
        verdict = "NEGATIVE"
    return {"lower": str(lower), "upper": str(upper), "verdict": verdict}


def certificate(ratios, cosines):
    if len(cosines) != len(ratios) + 1:
        raise ValueError("Every pair of neighboring bins needs one ratio interval")
    ratios = [tuple(map(rational, row)) for row in ratios]
    cosines = [tuple(map(rational, row)) for row in cosines]
    if any(not 0 < low <= high for low, high in ratios):
        raise ValueError("Mass ratios must have strictly positive ordered bounds")
    if any(not -1 <= low <= high <= 1 for low, high in cosines):
        raise ValueError("Cosine bounds must be ordered and inside [-1,1]")
    return describe(
        lower_endpoint(ratios, [low for low, _ in cosines]),
        -lower_endpoint(ratios, [-high for _, high in cosines]),
    )


def endpoint_box(mass_vertices, cosines):
    """Enumerate feasible mass vertices; used solely as a control."""
    low, high = zip(*(tuple(map(Fraction, interval)) for interval in cosines))
    values = [
        (sum(m * s for m, s in zip(masses, low)) / sum(masses),
         sum(m * s for m, s in zip(masses, high)) / sum(masses))
        for masses in mass_vertices
    ]
    return describe(min(lower for lower, _ in values), max(upper for _, upper in values))


def chain_oracle(ratios, cosines):
    numeric_ratios = [tuple(map(Fraction, row)) for row in ratios]
    return endpoint_box(
        (tuple(accumulate(point, mul, initial=Fraction(1))) for point in product(*numeric_ratios)),
        cosines,
    )


def marginal_box(ratios, cosines):
    if not ratios:
        return endpoint_box([(Fraction(1),)], cosines)
    lows, highs = zip(*(tuple(map(Fraction, row)) for row in ratios))
    mass_lower = accumulate(lows, mul, initial=Fraction(1))
    mass_upper = accumulate(highs, mul, initial=Fraction(1))
    return endpoint_box(product(*zip(mass_lower, mass_upper)), cosines)


def oracle_cases(settings):
    rng = Random(settings["seed"])
    for _ in range(settings["cases"]):
        bins = rng.randint(1, settings["max_bins"])
        ratios = [
            list(map(str, sorted(Fraction(rng.randint(1, 8), rng.randint(1, 8)) for _ in range(2))))
            for _ in range(bins - 1)
        ]
        cosines = [
            list(map(str, sorted(Fraction(rng.randint(-8, 8), 8) for _ in range(2))))
            for _ in range(bins)
        ]
        yield ratios, cosines


def handoff():
    raw_gate = GATE.read_bytes()
    gate = decode(raw_gate)
    control = gate["cases"][0]
    return {
        "design_gate_sha256": hashlib.sha256(raw_gate).hexdigest(),
        "scope": "Synthetic method controls only",
        "cases": [
            {"id": case["id"], **certificate(case["ratios"], case["cosines"])}
            for case in gate["cases"]
        ],
        "marginal_box_control": marginal_box(control["ratios"], control["cosines"]),
    }


def benchmark():
    gate = decode(GATE.read_bytes())
    count = 0
    total = gate["oracle"]["cases"]
    label = "::" + bytes((111, 114, 120)).decode("ascii") + "::"
    for ratios, cosines in oracle_cases(gate["oracle"]):
        actual = certificate(ratios, cosines)
        expected = chain_oracle(ratios, cosines)
        if actual != expected:
            raise ArithmeticError(f"Endpoint oracle mismatch at case {count + 1}")
        count += 1
        if count % 16 == 0 or count == total:
            progress = {"phase": "oracle", "step": count, "of": total, "unit": "cases",
                        "m": {"oracle_matches": count}}
            print(label, json.dumps(progress, allow_nan=False), flush=True)
    payload = handoff()
    for result, case in zip(payload["cases"], gate["cases"], strict=True):
        if result != {"id": case["id"], **case["expected"]}:
            raise ArithmeticError("Frozen certificate endpoint mismatch")
    if payload["marginal_box_control"] != gate["marginal_box_control"]:
        raise ArithmeticError("Frozen marginal box endpoint mismatch")
    print(encode(payload), end="")


def verify_handoff(payload):
    if payload != encode(handoff()):
        raise ValueError("Handoff differs from exact replay")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--benchmark", action="store_true")
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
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
