"""Reproducible p -> antinu K+ M02 survival sub-gate."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parent
GATE_PATH = ROOT / "design_gate.json"
HANDOFF_PATH = ROOT / "handoff.json"


def _unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def _reject_constant(value: str) -> None:
    raise ValueError(f"invalid JSON constant: {value}")


def _is_finite_real(value: Any) -> bool:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return False
    try:
        return math.isfinite(value)
    except OverflowError:
        return False


def _validate_lifetime_interval(lower_years: float, upper_years: float) -> None:
    if not _is_finite_real(lower_years) or not _is_finite_real(upper_years):
        raise ValueError("partial-lifetime endpoints must be finite real numbers")
    if lower_years <= 0 or upper_years <= 0 or lower_years > upper_years:
        raise ValueError("partial-lifetime interval must be positive and ordered")


def load_gate(path: Path = GATE_PATH) -> dict[str, Any]:
    with path.open(encoding="utf-8") as stream:
        gate = json.load(
            stream, object_pairs_hook=_unique_object, parse_constant=_reject_constant
        )
    json.dumps(gate, allow_nan=False)
    return gate


def classify_interval(
    lower_years: float, upper_years: float, gate: dict[str, Any]
) -> dict[str, str]:
    """Classify a full predicted lifetime interval against frozen references."""
    _validate_lifetime_interval(lower_years, upper_years)

    current = gate["current_90cl_partial_lifetime_lower_limit_years"]
    future = gate["future_90cl_reference_sensitivities"]
    hk = future["hyper_k_10y_1tank_1_9_mton_year_partial_lifetime_years"]
    dune = future[
        "dune_400_kton_year_p_to_nu_bar_K_plus_partial_lifetime_years"
    ]

    if upper_years < current:
        current_status = "FAIL_CURRENT_LIMIT"
    elif lower_years > current:
        current_status = "PASS_CURRENT_LIMIT"
    else:
        current_status = "HOLD_CURRENT_LIMIT"

    if upper_years < hk:
        hk_status = "BELOW_HYPER_K_REFERENCE"
    elif lower_years >= hk:
        hk_status = "AT_OR_ABOVE_HYPER_K_REFERENCE"
    else:
        hk_status = "CROSSES_HYPER_K_REFERENCE"

    if upper_years < dune:
        dune_status = "BELOW_DUNE_K_NU_90CL_REFERENCE"
    elif lower_years >= dune:
        dune_status = "AT_OR_ABOVE_DUNE_K_NU_90CL_REFERENCE"
    else:
        dune_status = "CROSSES_DUNE_K_NU_90CL_REFERENCE"

    return {
        "current_limit": current_status,
        "hyper_k_10y_reference": hk_status,
        "dune_400_kton_year_p_to_nu_bar_K_plus_90cl": dune_status,
        "full_m02_c4": "NOT_ASSESSED_BY_THIS_SUBGATE",
    }


def partial_width_interval_GeV(
    lower_lifetime_years: float, upper_lifetime_years: float, gate: dict[str, Any]
) -> list[float]:
    """Convert a lifetime interval to the corresponding positive partial-width interval."""
    _validate_lifetime_interval(lower_lifetime_years, upper_lifetime_years)
    conversion = gate["rate_conversion"]
    seconds_per_year = conversion["seconds_per_julian_year"]
    hbar = conversion["hbar_GeV_seconds"]
    return [
        hbar / (upper_lifetime_years * seconds_per_year),
        hbar / (lower_lifetime_years * seconds_per_year),
    ]


def build_handoff(gate: dict[str, Any]) -> dict[str, Any]:
    current = gate["current_90cl_partial_lifetime_lower_limit_years"]
    future = gate["future_90cl_reference_sensitivities"]
    hk = future["hyper_k_10y_1tank_1_9_mton_year_partial_lifetime_years"]
    dune = future[
        "dune_400_kton_year_p_to_nu_bar_K_plus_partial_lifetime_years"
    ]
    controls = {
        item["name"]: {
            "classification": classify_interval(
                *item["partial_lifetime_interval_years"], gate
            ),
            "partial_width_interval_GeV": partial_width_interval_GeV(
                *item["partial_lifetime_interval_years"], gate
            ),
        }
        for item in gate["frozen_reachability_controls"]
    }
    limit_width = partial_width_interval_GeV(current, current, gate)[0]
    return {
        "schema": "wave25.proton_decay_e1b_handoff.v3",
        "verdict": "E1B_K_NU_SURVIVAL_SUBGATE_READY",
        "scope": "dimension5_triplet_dressed_plus_RPV_p_to_nu_bar_K_plus; no_model_rate_computed",
        "current_90cl_partial_lifetime_lower_limit_years": current,
        "future_90cl_reference_sensitivities_years": {
            "hyper_k_10y_1tank_1_9_mton_year": hk,
            "dune_400_kton_year_p_to_nu_bar_K_plus": dune,
        },
        "future_to_current_sensitivity_multipliers": {
            "hyper_k": round(hk / current, 12),
            "dune_p_to_nu_bar_K_plus_90cl": round(dune / current, 12),
        },
        "current_limit_partial_width_GeV_upper_bound": limit_width,
        "future_reference_partial_width_GeV_upper_bounds": {
            "hyper_k": partial_width_interval_GeV(hk, hk, gate)[0],
            "dune_p_to_nu_bar_K_plus_90cl": partial_width_interval_GeV(
                dune, dune, gate
            )[0],
        },
        "reachability_controls": controls,
        "full_m02_c4_verdict": "NOT_ASSESSED",
        "paired_p_to_e_plus_pi0_gate_owner": "E1a",
        "projected_sensitivities_are_current_exclusions": False,
    }


def verify_handoff(
    handoff: dict[str, Any], gate: dict[str, Any] | None = None
) -> None:
    expected = build_handoff(gate if gate is not None else load_gate())
    if handoff != expected:
        raise AssertionError("handoff fields differ from the frozen-gate recomputation")


def load_handoff(path: Path = HANDOFF_PATH) -> dict[str, Any]:
    with path.open(encoding="utf-8") as stream:
        handoff = json.load(
            stream, object_pairs_hook=_unique_object, parse_constant=_reject_constant
        )
    json.dumps(handoff, allow_nan=False)
    verify_handoff(handoff)
    return handoff
