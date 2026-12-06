"""Synthetic sign discrimination from accept/reject counts."""
import json
import math
from fractions import Fraction
from pathlib import Path
import random

HERE = Path(__file__).resolve().parent
ERROR_CEILING = 0.05


def acceptance(epsilon, mean_cosine, sign, scale):
    return scale * (1 + sign * 2 * epsilon * mean_cosine) / (1 + 2 * epsilon)


def calibrated_control(epsilon, mean_cosine, proposals, scale):
    plus = acceptance(epsilon, mean_cosine, 1, scale)
    minus = acceptance(epsilon, mean_cosine, -1, scale)
    err_plus = -math.expm1(proposals * math.log(plus))
    err_minus = math.exp(proposals * math.log(minus))
    return {
        "proposals": proposals,
        "error_given_plus": err_plus,
        "error_given_minus": err_minus,
        "passed": max(err_plus, err_minus) <= ERROR_CEILING,
    }


def alias_control(epsilon, mean_cosine, minus_scale):
    # Rational identities hold for any value of c, including its binary approximation.
    c = Fraction.from_float(mean_cosine)
    plus_scale = minus_scale * (1 - 2 * epsilon * c) / (1 + 2 * epsilon * c)
    plus = acceptance(epsilon, c, 1, plus_scale)
    minus = acceptance(epsilon, c, -1, minus_scale)
    plus_float = acceptance(float(epsilon), mean_cosine, 1, float(plus_scale))
    minus_float = acceptance(float(epsilon), mean_cosine, -1, float(minus_scale))
    return {
        "plus_scale": float(plus_scale),
        "minus_scale": float(minus_scale),
        "acceptance_plus": plus_float,
        "acceptance_minus": minus_float,
        "float_absolute_gap": abs(plus_float - minus_float),
        "exact_alias": plus == minus,
    }


def paired_decision(positive_count, negative_count, rng):
    if positive_count == negative_count:
        return 1 if rng.getrandbits(1) else -1
    return 1 if positive_count > negative_count else -1


def one_sided_upper(errors, replications, confidence, family_size):
    radius = math.sqrt(math.log(family_size / (1 - confidence)) / (2 * replications))
    return min(1.0, errors / replications + radius)


def paired_rows(gate, epsilon, mean_cosine):
    sizes = gate["proposals_per_window"]
    scales = gate["scales"]
    replications = gate["replications_per_sign_and_setting"]
    family_size = 2 * len(sizes) * len(scales)
    rng = random.Random(gate["seed"])
    for proposals in sizes:
        for scale_text in scales:
            scale = float(Fraction(scale_text))
            for sign in (-1, 1):
                positive = acceptance(epsilon, mean_cosine, sign, scale)
                negative = acceptance(epsilon, -mean_cosine, sign, scale)
                errors = sum(
                    paired_decision(rng.binomialvariate(proposals, positive),
                                    rng.binomialvariate(proposals, negative), rng) != sign
                    for _ in range(replications)
                )
                upper = one_sided_upper(errors, replications, gate["simultaneous_confidence"],
                                        family_size)
                yield {
                    "proposals_per_window": proposals,
                    "scale": scale_text,
                    "true_sign": sign,
                    "replications": replications,
                    "error_count": errors,
                    "error_rate": errors / replications,
                    "error_upper": upper,
                }


def first_resolving_budget(rows, gate):
    for proposals in gate["proposals_per_window"]:
        bounds = {
            (row["scale"], row["true_sign"]): row["error_upper"] for row in rows
            if row["proposals_per_window"] == proposals
        }
        expected = {(scale, sign) for scale in gate["scales"] for sign in (-1, 1)}
        if bounds.keys() == expected and max(bounds.values()) <= ERROR_CEILING:
            return 2 * proposals
    return None


def no_json_constant(value):
    raise ValueError(f"Invalid JSON constant {value}")


def main():
    gate = json.loads((HERE / "design_gate.json").read_text(), parse_constant=no_json_constant)
    epsilon = Fraction(gate["epsilon"])
    angle = math.pi * float(frozen_factor(gate["proposal_windows"]["half_width_radians"]))
    mean_cosine = math.sin(angle) / angle
    calibrated = gate["calibrated_control"]
    simulated = gate["mirrored_window_control"]
    row_count = 2 * len(simulated["scales"]) * len(simulated["proposals_per_window"])
    rows = []
    print(f"SWEEP step=0 of={row_count}", flush=True)
    for row in paired_rows(simulated, float(epsilon), mean_cosine):
        rows.append(row)
        print(json.dumps({"kind": "mirrored_row", **row}, allow_nan=False), flush=True)
        print(f"SWEEP step={len(rows)} of={row_count}", flush=True)
    payload = {
        "scope": gate["scope"],
        "cosine_window_width": 1 - math.cos(angle),
        "calibrated_control": calibrated_control(
            float(epsilon), mean_cosine, calibrated["positive_window_proposal_count"],
            float(Fraction(calibrated["scale"]))
        ),
        "one_window_alias_control": alias_control(
            epsilon, mean_cosine, Fraction(gate["one_window_alias_control"]["minus_scale"])
        ),
        "mirrored_window_rows": rows,
        "minimum_resolving_total_proposals": first_resolving_budget(rows, simulated),
    }
    print(json.dumps({"kind": "handoff", "result": payload}, allow_nan=False), flush=True)
    print(
        f"RESULT calibrated={int(payload['calibrated_control']['passed'])} "
        f"alias={int(payload['one_window_alias_control']['exact_alias'])} "
        f"resolved_proposals={payload['minimum_resolving_total_proposals'] or 0}",
        flush=True,
    )


def frozen_factor(angle_label):
    prefix, separator, denominator = angle_label.partition("/")
    if prefix != "pi" or not separator or not denominator.isdecimal():
        raise ValueError("Expected a window half width of the form pi/n")
    return Fraction(1, int(denominator))


if __name__ == "__main__":
    main()
