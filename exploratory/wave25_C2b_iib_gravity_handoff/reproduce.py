"""Validate a stabilized IIB candidate handoff against the frozen Eöt-Wash template rule."""

import argparse
import hashlib
import json
from decimal import Decimal, InvalidOperation, localcontext
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"
HANDOFF_PATH = HERE / "handoff.json"


def _reject_constant(token):
    raise ValueError(f"non-RFC-8259 JSON constant: {token}")


def _unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def read_json(path):
    return json.loads(
        Path(path).read_text(encoding="utf-8"),
        parse_constant=_reject_constant,
        parse_float=Decimal,
        object_pairs_hook=_unique_keys,
    )


def json_bytes(payload):
    return (json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def _decimal(value, field):
    if type(value) not in (int, float, str, Decimal):
        raise ValueError(f"{field} must be a finite JSON number")
    try:
        result = Decimal(str(value))
    except InvalidOperation as exc:
        raise ValueError(f"{field} must be a finite JSON number") from exc
    if not result.is_finite():
        raise ValueError(f"{field} must be a finite JSON number")
    return result


def _fraction(value, field):
    return Fraction(_decimal(value, field))


def _fraction_decimal(value):
    with localcontext() as context:
        context.prec = 50
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def interval(row, key, *, positive=False):
    bounds = row.get(key)
    if not isinstance(bounds, list) or len(bounds) != 2:
        raise ValueError(f"{key} must be a two-element interval")
    lower, upper = (_decimal(value, key) for value in bounds)
    if lower > upper or (positive and lower <= 0):
        raise ValueError(f"{key} must be ordered" + (" and positive" if positive else ""))
    return lower, upper


def _nonempty_text(row, key):
    return isinstance(row, dict) and isinstance(row.get(key), str) and bool(row[key].strip())


def _matches_channel_set(value, expected):
    return (
        isinstance(value, list)
        and bool(value)
        and all(isinstance(channel, str) and channel.strip() for channel in value)
        and len(value) == len(set(value))
        and set(value) == set(expected)
    )


def _template(reason):
    return {"verdict": "TEMPLATE_CHECK_REQUIRED", "reason": reason, "lambda_um": None}


def _invalid(reason):
    return {"verdict": "INVALID", "reason": reason, "lambda_um": None}


def classify(candidate, gate=None):
    gate = gate or read_json(GATE_PATH)
    if not isinstance(candidate, dict):
        raise ValueError("candidate must be a JSON object")
    if type(candidate.get("schema_version")) is not int or candidate["schema_version"] != 2:
        return _invalid("schema_version must be integer 2")
    if not _nonempty_text(candidate, "candidate_id"):
        return _invalid("candidate_id must be a nonempty string")

    required = set(gate["required_candidate_fields"])
    missing = sorted(required - set(candidate))
    if missing:
        return _template("missing required fields: " + ", ".join(missing))
    if set(candidate) != required:
        raise ValueError("candidate contains fields outside frozen schema version 2")

    frame = candidate["frame_provenance"]
    frame_fields = {
        "status",
        "metric_frame",
        "mass_energy_frame",
        "stabilized_background_id",
        "conversion_derivation",
        "measured_G_N_reference",
        "evidence_id",
    }
    if not isinstance(frame, dict) or set(frame) != frame_fields:
        return _template("frame provenance is incomplete")
    if (
        frame["status"] != "verified"
        or frame["metric_frame"] != "laboratory"
        or frame["mass_energy_frame"] != "laboratory"
        or frame["stabilized_background_id"] != candidate["stabilized_background_id"]
        or any(not _nonempty_text(frame, key) for key in ("conversion_derivation", "measured_G_N_reference", "evidence_id"))
    ):
        return _template("lab-frame conversion or normalization provenance is unresolved")

    if not isinstance(candidate["modes"], list) or not candidate["modes"]:
        return _template("no resolved lab-frame modes supplied")
    for mode in candidate["modes"]:
        if not isinstance(mode, dict) or set(mode) != {"mode_id", "spin", "mass_mev", "alpha_gn_signed", "visible_matter_overlap"}:
            return _template("mode record or signed coupling schema is incomplete")
        if not _nonempty_text(mode, "mode_id") or type(mode["spin"]) is not int:
            raise ValueError("mode_id and integer spin are required")
        interval(mode, "mass_mev", positive=True)
        interval(mode, "alpha_gn_signed")
        overlap = mode["visible_matter_overlap"]
        if not isinstance(overlap, dict) or set(overlap) != {"attractor", "test_mass", "profile_provenance"}:
            return _template("source-specific visible-matter overlap is incomplete")
        interval(overlap, "attractor")
        interval(overlap, "test_mass")
        if not _nonempty_text(overlap, "profile_provenance"):
            return _template("visible-matter profile provenance is missing")

    if candidate["other_light_forces_complete"] is not True:
        return _template("bounds on other light forces are incomplete")
    if not isinstance(candidate["other_light_forces"], list):
        raise ValueError("other_light_forces must be a JSON array")
    if candidate["other_light_forces"]:
        return _template("additional light forces require a joint response analysis")

    omitted = candidate["omitted_mode_bound"]
    if (
        not isinstance(omitted, dict)
        or set(omitted) != {"status", "max_abs_alpha", "evidence_id", "coverage"}
        or omitted.get("status") != "none_in_measured_response"
        or _decimal(omitted.get("max_abs_alpha"), "max_abs_alpha") != 0
        or not _nonempty_text(omitted, "evidence_id")
    ):
        return _template("omitted-mode contribution is unresolved")
    coverage = omitted["coverage"]
    coverage_fields = {"torque_channels", "fitted_separations_um", "fitted_yukawa_range_um", "response_fit_id"}
    if not isinstance(coverage, dict) or set(coverage) != coverage_fields:
        return _template("omitted-mode evidence lacks apparatus coverage")
    channels = coverage["torque_channels"]
    if (
        not _matches_channel_set(channels, gate["constants"]["apparatus_torque_channels"])
        or not _nonempty_text(coverage, "response_fit_id")
    ):
        return _template("omitted-mode evidence does not cover the declared Eot-Wash torque channels and response fit")
    separation_coverage = interval(coverage, "fitted_separations_um", positive=True)
    lambda_coverage = interval(coverage, "fitted_yukawa_range_um", positive=True)
    required_separations = tuple(Decimal(value) for value in gate["constants"]["apparatus_fitted_separation_um"])
    required_lambda_range = tuple(Decimal(value) for value in gate["constants"]["apparatus_fitted_yukawa_range_um"])
    if (
        separation_coverage[0] > required_separations[0]
        or separation_coverage[1] < required_separations[1]
        or lambda_coverage[0] > required_lambda_range[0]
        or lambda_coverage[1] < required_lambda_range[1]
    ):
        return _template("omitted-mode evidence does not cover all measured torque separations and fitted Yukawa ranges")

    response = candidate["matched_response"]
    if (
        not isinstance(response, dict)
        or set(response) != {"status", "kind", "evidence_id", "likelihood_convention", "construction", "response_fit_id", "torque_channels"}
        or response.get("status") != "verified"
        or response.get("kind") != "single_yukawa"
        or response.get("likelihood_convention") != gate["reference_filter"]["likelihood_convention"]
        or response.get("construction") != gate["reference_filter"]["construction"]
        or not _nonempty_text(response, "evidence_id")
        or not _nonempty_text(response, "response_fit_id")
        or not _matches_channel_set(response.get("torque_channels"), gate["constants"]["apparatus_torque_channels"])
    ):
        return _template("apparatus response is not matched to the pinned single-Yukawa likelihood construction")
    if (
        coverage["response_fit_id"] != response["response_fit_id"]
        or set(coverage["torque_channels"]) != set(response["torque_channels"])
    ):
        return _template("omitted-mode evidence and single-term response do not share the same fit ID and channel set")

    if len(candidate["modes"]) != 1:
        return _template("multi-mode spectrum requires a matched apparatus response")
    mode = candidate["modes"][0]
    if mode["spin"] != gate["constants"]["single_yukawa_required_spin"]:
        return _template("published single-Yukawa rule is not matched to a spin-2 mode")

    mass_min, mass_max = interval(mode, "mass_mev", positive=True)
    alpha_min, _ = interval(mode, "alpha_gn_signed")
    constants = gate["constants"]
    if alpha_min <= 0:
        return _template("signed coupling interval is repulsive or sign-uncertain for the attractive-only rule")

    hbar_c = _fraction(constants["hbar_c_mev_um"], "hbar_c_mev_um")
    mass_min_exact = _fraction(mass_min, "mass_mev")
    mass_max_exact = _fraction(mass_max, "mass_mev")
    lambda_min = hbar_c / mass_max_exact
    lambda_max = hbar_c / mass_min_exact
    lambda_min_cut = _fraction(constants["single_yukawa_lambda_min_strict_um"], "lambda_min")
    lambda_max_cut = _fraction(constants["single_yukawa_lambda_max_inclusive_um"], "lambda_max")
    alpha_min_cut = _decimal(constants["single_yukawa_alpha_min_inclusive"], "alpha_min")
    lambda_min_pass = lambda_min > lambda_min_cut
    lambda_max_pass = lambda_max <= lambda_max_cut
    if (
        lambda_min_pass
        and lambda_max_pass
        and alpha_min >= alpha_min_cut
    ):
        verdict = "PUBLISHED_SINGLE_YUKAWA_EXCLUSION"
        reason = "entire matched attractive spin-2 box lies inside the published single-term exclusion window"
    else:
        verdict = "NO_EXCLUSION_FROM_THIS_RULE"
        reason = "the entire parameter box does not satisfy the published single-term exclusion conditions"
    return {
        "verdict": verdict,
        "reason": reason,
        "lambda_um": [_fraction_decimal(lambda_min), _fraction_decimal(lambda_max)],
        "lambda_um_exact_ratio": [
            f"{lambda_min.numerator}/{lambda_min.denominator}",
            f"{lambda_max.numerator}/{lambda_max.denominator}",
        ],
        "lambda_window_checks": {
            "lower_strict_pass": lambda_min_pass,
            "upper_inclusive_pass": lambda_max_pass,
        },
    }


def build_handoff():
    gate = read_json(GATE_PATH)
    controls = {}
    for name, row in gate["controls"].items():
        actual = classify(row["candidate"], gate)
        controls[name] = {
            "expected_verdict": row["expected_verdict"],
            "actual": actual,
            "matches_expected": actual["verdict"] == row["expected_verdict"],
        }
    return {
        "schema_version": 2,
        "design_gate_sha256": hashlib.sha256(GATE_PATH.read_bytes()).hexdigest(),
        "reference_filter_sha256": gate["reference_filter"]["sha256"],
        "likelihood_convention": gate["reference_filter"]["likelihood_convention"],
        "single_yukawa_limit": {
            "source": gate["reference_filter"]["likelihood_source"],
            "published_confidence_percent": gate["reference_filter"]["published_confidence_percent"],
            "gaussian_2sigma_coverage_percent": float(gate["reference_filter"]["gaussian_2sigma_coverage_percent"]),
            "mode_sign_subset": "attractive_only",
            "signed_alpha_min_inclusive": gate["constants"]["single_yukawa_alpha_min_inclusive"],
            "comparison_quantity": "abs_alpha",
            "construction": gate["reference_filter"]["construction"],
            "lambda_min_strict_um": gate["constants"]["single_yukawa_lambda_min_strict_um"],
            "lambda_max_inclusive_um": gate["constants"]["single_yukawa_lambda_max_inclusive_um"],
        },
        "apparatus_coverage": {
            "torque_channels": gate["constants"]["apparatus_torque_channels"],
            "fitted_separations_um": gate["constants"]["apparatus_fitted_separation_um"],
            "fitted_yukawa_range_um": gate["constants"]["apparatus_fitted_yukawa_range_um"],
        },
        "controls": controls,
        "new_prospective_tests": gate["limits"]["new_prospective_tests"],
        "apparatus_likelihood_replay": gate["limits"]["apparatus_likelihood_replay"],
        "vacuum_level_gate5_credit": gate["limits"]["vacuum_level_gate5_credit"],
    }


def verify_handoff(path=HANDOFF_PATH):
    path = Path(path)
    if path.read_bytes() != json_bytes(build_handoff()):
        raise ValueError("handoff differs from canonical replay")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--write", action="store_true", help="write canonical handoff JSON")
    action.add_argument("--case", type=Path, help="classify one candidate JSON")
    args = parser.parse_args()
    if args.case is not None:
        print(json_bytes(classify(read_json(args.case))).decode(), end="")
    elif args.write:
        HANDOFF_PATH.write_bytes(json_bytes(build_handoff()))
    else:
        verify_handoff()
        print("handoff replay matches")


if __name__ == "__main__":
    main()
