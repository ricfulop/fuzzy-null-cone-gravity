"""Reproduce the published-template screen and the flat-circle diagnostics."""

import argparse
import hashlib
import json
import math
from decimal import Decimal
from pathlib import Path


HERE = Path(__file__).resolve().parent
GATE = HERE / "design_gate.json"
HANDOFF = HERE / "handoff.json"


def _reject_constant(token):
    raise ValueError(f"Non-JSON constant: {token}")


def _unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Repeated JSON key: {key}")
        result[key] = value
    return result


def read_json(path, *, parse_float=float):
    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_float=parse_float,
        parse_constant=_reject_constant,
        object_pairs_hook=_unique_keys,
    )


def json_bytes(payload):
    return (json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def interval(row, key):
    bounds = row.get(key)
    error = f"{key} must contain two ordered, positive, finite numbers"
    if (
        not isinstance(bounds, list)
        or len(bounds) != 2
        or any(type(value) not in (int, float, Decimal) for value in bounds)
    ):
        raise ValueError(error)
    lower, upper = (Decimal(str(value)) for value in bounds)
    if not lower.is_finite() or not upper.is_finite() or not 0 < lower <= upper:
        raise ValueError(error)
    return lower, upper


def classify(row, inputs):
    if not isinstance(row, dict):
        raise ValueError("case must be a JSON object")
    model = row.get("model")
    if model == "unmatched":
        if set(row) != {"model"}:
            raise ValueError("unmatched accepts only the model field")
        return "TEMPLATE_CHECK_REQUIRED"

    fields = {"model", "range_um"}
    if model == "single_yukawa":
        fields.add("alpha")
    elif model not in ("flat_circle_first_shell", "flat_circle_full_tower"):
        raise ValueError("unknown model")
    if set(row) != fields:
        raise ValueError(f"{model} requires exactly {', '.join(sorted(fields))}")

    lower, upper = interval(row, "range_um")
    if model == "flat_circle_full_tower":
        return "TEMPLATE_CHECK_REQUIRED"
    if model == "single_yukawa":
        alpha_lower, alpha_upper = interval(row, "alpha")
        alpha_cut = Decimal(str(inputs["single_yukawa_unit_coupling"]))
        min_range = Decimal(str(inputs["lee_single_yukawa_unit_coupling_min_range_um"]))
        max_range = Decimal(str(inputs["single_yukawa_use_upper_um"]))
        if alpha_lower >= alpha_cut and min_range < lower and upper <= max_range:
            return "PUBLISHED_SINGLE_YUKAWA_EXCLUSION"
        if alpha_upper >= alpha_cut and min_range < upper and lower <= max_range:
            return "UNRESOLVED_BOX_STRADDLE"
    else:
        min_range = Decimal(str(inputs["lee_toroidal_min_range_um"]))
        max_range = Decimal(str(inputs["lee_closest_separation_um"]))
        if min_range < lower and upper < max_range:
            return "PUBLISHED_LEADING_MODE_EXCLUSION_ONLY"
        if min_range < upper and lower < max_range:
            return "UNRESOLVED_BOX_STRADDLE"
    return "NO_EXCLUSION_FROM_THIS_RULE"


def tail_ratios(x):
    """Point-source tail divided by the first KK shell at x = r/R."""
    q = math.exp(-x)
    one_minus_q = -math.expm1(-x)
    potential = q / one_minus_q
    force = potential + (x / (1 + x)) * q / one_minus_q**2
    return potential, force


def radius_for_force_tail(separation_um, target):
    lower_x, upper_x = 0.01, 100.0
    for _ in range(60):
        midpoint = (lower_x + upper_x) / 2
        if tail_ratios(midpoint)[1] > target:
            lower_x = midpoint
        else:
            upper_x = midpoint
    return separation_um / upper_x


def build_handoff():
    gate = read_json(GATE)
    inputs = gate["inputs"]
    separation = inputs["lee_closest_separation_um"]
    target = inputs["force_tail_fraction_max_for_diagnostic"]
    strength_num, strength_den = inputs["circle_first_shell_strength"]
    radii = [
        inputs["lee_toroidal_min_range_um"],
        inputs["lee_single_yukawa_unit_coupling_min_range_um"],
        separation,
    ]
    diagnostics = []
    for radius in radii:
        potential, force = tail_ratios(separation / radius)
        diagnostics.append(
            {
                "radius_um": radius,
                "potential_tail_over_first": round(potential, 12),
                "radial_force_tail_over_first": round(force, 12),
            }
        )
    return {
        "schema_version": 4,
        "design_gate_sha256": hashlib.sha256(GATE.read_bytes()).hexdigest(),
        "published_confidence_percent": gate["confidence_percent"],
        "published_sources": gate["sources"],
        "single_yukawa": {
            "likelihood_convention": "abs_alpha",
            "construction": "gaussian_window_2sigma",
            "gaussian_window_coverage_percent": round(100 * math.erf(math.sqrt(2)), 10),
            "candidate_alpha_sign_convention": "positive_is_attractive",
            "alpha_at_least": inputs["single_yukawa_unit_coupling"],
            "lambda_strictly_above_um": radii[1],
            "use_upper_um_inclusive": inputs["single_yukawa_use_upper_um"],
            "mass_crossing_mev": round(inputs["hbar_c_mev_um"] / radii[1], 12),
        },
        "flat_circle_first_shell": {
            "likelihood_convention": "other",
            "construction": "published_toroidal_leading_mode_interpretation",
            "likelihood_description": "published_toroidal_leading_mode_interpretation",
            "candidate_alpha_sign_convention": "positive_is_attractive",
            "alpha": [strength_num, strength_den],
            "radius_strictly_above_um": radii[0],
            "use_upper_um_exclusive": separation,
            "mass_crossing_mev": round(inputs["hbar_c_mev_um"] / radii[0], 12),
        },
        "point_source_diagnostics": {
            "separation_um": separation,
            "tail_ratios": diagnostics,
            "target_force_tail_over_first": target,
            "max_radius_um_for_target": round(radius_for_force_tail(separation, target), 12),
            "max_arc_half_width_over_radius_for_alpha_at_least_one": round(
                math.acos(math.sqrt(strength_den / strength_num)), 12
            ),
        },
        "control_verdicts": {
            name: classify(row, inputs) for name, row in gate["controls"].items()
        },
        "new_prospective_conditional_tests": 0,
        "vacuum_level_gate5_credit": False,
    }


def verify_handoff(path=HANDOFF):
    if path.read_bytes() != json_bytes(build_handoff()):
        raise ValueError("handoff differs from the canonical replay")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--write", action="store_true", help="regenerate the handoff")
    action.add_argument("--case", type=Path, help="classify a JSON case")
    args = parser.parse_args()
    if args.case is not None:
        verdict = classify(
            read_json(args.case, parse_float=Decimal),
            read_json(GATE, parse_float=Decimal)["inputs"],
        )
        print(json_bytes({"verdict": verdict}).decode(), end="")
    elif args.write:
        HANDOFF.write_bytes(json_bytes(build_handoff()))
    else:
        verify_handoff()
        print("Handoff replay matches")


if __name__ == "__main__":
    main()
