"""Replay the frozen thermal-radiation screen or evaluate a candidate JSON file."""

import argparse
from decimal import Decimal
from fractions import Fraction
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent


def unique_keys(pairs):
    value = {}
    for key, item in pairs:
        if key in value:
            raise ValueError(f"duplicate JSON key: {key}")
        value[key] = item
    return value


def reject_constant(value):
    raise ValueError(f"non-RFC-8259 constant: {value}")


def read_json(path):
    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_float=Decimal,
        parse_constant=reject_constant,
        object_pairs_hook=unique_keys,
    )


def serialize(value):
    return json.dumps(value, allow_nan=False, indent=2, sort_keys=True) + "\n"


def cube_floor(value):
    low = 0
    high = 1 << ((value.bit_length() + 2) // 3)
    while high - low > 1:
        mid = (low + high) // 2
        if mid**3 <= value:
            low = mid
        else:
            high = mid
    return low


def scaled_scalar_bounds(entropy_dof, dilution, design):
    scale = 10 ** design["decimal_places"]
    entropy_ratio = Fraction(design["neutrino_decoupling_entropy_dof"]) / (
        entropy_dof * dilution
    )
    cube = (Fraction(4 * scale, 7) ** 3) * entropy_ratio**4
    lower = cube_floor(cube.numerator // cube.denominator)
    upper = lower if lower**3 == cube else lower + 1
    return lower, upper


def fixed_decimal(units, places):
    whole, fractional = divmod(units, 10**places)
    return f"{whole}.{fractional:0{places}d}"


def exact_decimal(value):
    return format(value, "f")


def require_handoff(path, expected):
    if path.read_bytes() != serialize(expected).encode("utf-8"):
        raise ValueError("handoff differs from deterministic replay")


def rational(value, name):
    if type(value) not in (int, Decimal):
        raise ValueError(f"{name} must be a JSON number")
    return Fraction(value)


def bounds(values, minimum, name):
    if not isinstance(values, list) or len(values) != 2:
        raise ValueError(f"{name} must contain lower and upper endpoints")
    lower, upper = (rational(value, name) for value in values)
    if not minimum <= lower <= upper:
        raise ValueError(f"{name} has invalid endpoints")
    return lower, upper


def evaluate(candidate, design):
    places = design["decimal_places"]
    scale = 10**places
    limit = Fraction(design["observed"]["upper"]) * scale
    if not isinstance(candidate.get("history_evidence"), str):
        raise ValueError("history_evidence must be a string")
    if type(candidate.get("scope_verified")) is not bool:
        raise ValueError("scope_verified must be a JSON boolean")
    if not candidate["scope_verified"] or not candidate["history_evidence"].strip():
        return {
            "decision": "OPEN",
            "delta_neff_lower": None,
            "delta_neff_upper": None,
            "reason": "Applicable thermal history and evidence required.",
        }

    groups = candidate["groups"]
    if not isinstance(groups, list):
        raise ValueError("groups must be a list")
    lower = 0
    upper = 0
    minimum_entropy = Fraction(design["neutrino_decoupling_entropy_dof"])
    for group in groups:
        count = group["count"]
        if type(count) is not int or count < 1:
            raise ValueError("each count must be a positive JSON integer")
        evidence = group.get("evidence")
        if not isinstance(evidence, str) or not evidence.strip():
            raise ValueError("each thermal group requires evidence")
        g_low, g_high = bounds(group["g_s"], minimum_entropy, "g_s")
        d_low, d_high = bounds(group["dilution"], 1, "dilution")
        group_floor, _ = scaled_scalar_bounds(g_high, d_high, design)
        _, group_ceil = scaled_scalar_bounds(g_low, d_low, design)
        lower += count * group_floor
        upper += count * group_ceil

    remainder = candidate.get("remainder_delta_neff_upper")
    if remainder is None:
        upper = None
    else:
        residual = rational(remainder, "remainder_delta_neff_upper") * scale
        if residual < 0:
            raise ValueError("remainder_delta_neff_upper cannot be negative")
        upper += -(-residual.numerator // residual.denominator)

    if lower > limit:
        decision = "TENSION_95"
        reason = "Lower endpoint exceeds the positive-excess limit."
    elif upper is not None and upper < limit:
        decision = "WITHIN_95_SCREEN"
        reason = "Upper endpoint is below the positive-excess limit."
    else:
        decision = "OPEN"
        reason = "Upper endpoint is unbounded or the interval meets the limit."
    return {
        "decision": decision,
        "delta_neff_lower": fixed_decimal(lower, places),
        "delta_neff_upper": None if upper is None else fixed_decimal(upper, places),
        "reason": reason,
    }


def first_count_above(threshold, scalar_floor, decimal_places):
    scaled_threshold = Fraction(threshold) * 10**decimal_places
    return int(scaled_threshold // scalar_floor) + 1


def replay(design, controls):
    places = design["decimal_places"]
    entropy = Fraction(design["sm_plateau_entropy_dof"])
    scalar_floor, scalar_ceil = scaled_scalar_bounds(entropy, 1, design)
    observed = design["observed"]
    forecast_rows = {}
    for scenario in design["forecast_scenarios"]:
        cuts = {}
        for name, multiplier in design["forecast_multipliers"].items():
            limit = scenario["sigma"] * multiplier
            cuts[name] = {
                "delta_neff_threshold": exact_decimal(limit),
                "first_certified_sm_plateau_count_above": first_count_above(
                    limit, scalar_floor, places
                ),
            }
        forecast_rows[scenario["id"]] = {
            "sigma": exact_decimal(scenario["sigma"]),
            "status": scenario["status"],
            "source": scenario["source"],
            "cuts": cuts,
        }
    if set(controls) != set(design["synthetic_controls"]):
        raise ValueError("synthetic inputs differ from the frozen list")
    return {
        "schema": design["schema"],
        "scope": design["scope"],
        "gate_5": design["gate_5"],
        "per_sm_plateau_scalar": {
            "delta_neff_lower": fixed_decimal(scalar_floor, places),
            "delta_neff_upper": fixed_decimal(scalar_ceil, places),
        },
        "observed": {
            "id": observed["id"],
            "source": observed["source"],
            "confidence": exact_decimal(observed["confidence"]),
            "delta_neff_upper": exact_decimal(observed["upper"]),
            "first_certified_sm_plateau_count_above": first_count_above(
                observed["upper"], scalar_floor, places
            ),
        },
        "forecasts": forecast_rows,
        "synthetic_controls": {
            name: evaluate(candidate, design) for name, candidate in controls.items()
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--candidate", type=Path, help="Evaluate one scoped candidate.")
    mode.add_argument("--write", action="store_true", help="Regenerate handoff.json.")
    mode.add_argument("--check", action="store_true", help="Compare the saved replay.")
    args = parser.parse_args()
    design = read_json(HERE / "design_gate.json")
    if args.candidate:
        print(serialize(evaluate(read_json(args.candidate), design)), end="")
        return
    controls = read_json(HERE / "synthetic_candidates.json")
    regenerated = replay(design, controls)
    saved = HERE / "handoff.json"
    if args.write:
        saved.write_text(serialize(regenerated), encoding="utf-8")
    elif args.check:
        try:
            require_handoff(saved, regenerated)
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc
        print("handoff matches deterministic replay")
    else:
        print(serialize(regenerated), end="")


if __name__ == "__main__":
    main()
