"""Reproducible two-channel proton partial-lifetime filter."""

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


def load_gate(path: Path = GATE_PATH) -> dict[str, Any]:
    with path.open(encoding="utf-8") as stream:
        gate = json.load(
            stream, object_pairs_hook=_unique_object, parse_constant=_reject_constant
        )
    json.dumps(gate, allow_nan=False)
    return gate


def classify_partial_lifetime(
    channel: str, lifetime_years: float, gate: dict[str, Any]
) -> dict[str, str]:
    """Compare one predicted partial lifetime with frozen current and future limits."""
    if channel not in gate["current_90cl_partial_lifetime_lower_limits_years"]:
        raise ValueError(f"unsupported channel: {channel}")
    if not isinstance(lifetime_years, (int, float)) or not math.isfinite(lifetime_years):
        raise ValueError("partial lifetime must be a finite number")
    if lifetime_years <= 0:
        raise ValueError("partial lifetime must be positive")

    current = gate["current_90cl_partial_lifetime_lower_limits_years"][channel]
    hk = gate["future_90cl_reference_sensitivities"][
        "hyper_k_10y_1tank_1_9_mton_year"
    ][f"{channel}_years"]
    dune_range: list[float] | None = None
    if channel == "p_to_nu_bar_K_plus":
        dune_range = gate["future_90cl_reference_sensitivities"][
            "dune_400_kton_year_full_simulation_p_to_nu_bar_K_plus_years_range"
        ]

    result = {
        "current": (
            "EXCLUDED_BY_CURRENT_LIMIT"
            if lifetime_years < current
            else "SURVIVES_CURRENT_LIMIT"
        ),
        "hyper_k_10y": (
            "BELOW_HYPER_K_10Y_REFERENCE"
            if lifetime_years < hk
            else "AT_OR_ABOVE_HYPER_K_10Y_REFERENCE"
        ),
    }
    if dune_range is not None:
        if lifetime_years < dune_range[0]:
            dune_status = "BELOW_DUNE_FULL_SIMULATION_RANGE"
        elif lifetime_years < dune_range[1]:
            dune_status = "WITHIN_DUNE_FULL_SIMULATION_RANGE"
        else:
            dune_status = "AT_OR_ABOVE_DUNE_FULL_SIMULATION_RANGE"
        result["dune_400_kton_year"] = dune_status
    else:
        result["dune_400_kton_year"] = "OPEN_NO_QUANTITATIVE_REFERENCE"
    return result


def classify_model(
    partial_lifetimes_years: dict[str, float], gate: dict[str, Any]
) -> dict[str, dict[str, str]]:
    expected_channels = set(
        gate["current_90cl_partial_lifetime_lower_limits_years"]
    )
    if set(partial_lifetimes_years) != expected_channels:
        raise ValueError("provide exactly the two frozen channel predictions")
    return {
        channel: classify_partial_lifetime(channel, lifetime, gate)
        for channel, lifetime in partial_lifetimes_years.items()
    }


def build_handoff(gate: dict[str, Any]) -> dict[str, Any]:
    current = gate["current_90cl_partial_lifetime_lower_limits_years"]
    hk = gate["future_90cl_reference_sensitivities"][
        "hyper_k_10y_1tank_1_9_mton_year"
    ]
    dune_full = gate["future_90cl_reference_sensitivities"][
        "dune_400_kton_year_full_simulation_p_to_nu_bar_K_plus_years_range"
    ]
    dune_simple = gate["future_90cl_reference_sensitivities"][
        "dune_400_kton_year_background_free_approx_p_to_nu_bar_K_plus_years"
    ]
    controls = {
        item["name"]: classify_model(item["input_partial_lifetime_years"], gate)
        for item in gate["frozen_reachability_controls"]
    }
    return {
        "schema": "wave25.proton_decay_handoff.v1",
        "verdict": "LINK4_TWO_CHANNEL_FILTER_READY",
        "scope": "partial_lifetimes_only_no_model_prediction_or_C4_verdict",
        "current_90cl_partial_lifetime_lower_limits_years": current,
        "hyper_k_10y_reference_sensitivities_years": {
            "p_to_e_plus_pi0": hk["p_to_e_plus_pi0_years"],
            "p_to_nu_bar_K_plus": hk["p_to_nu_bar_K_plus_years"],
        },
        "dune_400_kton_year_p_to_nu_bar_K_plus_full_simulation_range_years": dune_full,
        "dune_400_kton_year_p_to_nu_bar_K_plus_background_free_estimate_years": dune_simple,
        "future_to_current_sensitivity_multipliers": {
            "hyper_k_p_to_e_plus_pi0": round(
                hk["p_to_e_plus_pi0_years"] / current["p_to_e_plus_pi0"], 12
            ),
            "hyper_k_p_to_nu_bar_K_plus": round(
                hk["p_to_nu_bar_K_plus_years"] / current["p_to_nu_bar_K_plus"], 12
            ),
            "dune_full_simulation_p_to_nu_bar_K_plus": [
                round(dune_full[0] / current["p_to_nu_bar_K_plus"], 12),
                round(dune_full[1] / current["p_to_nu_bar_K_plus"], 12),
            ],
            "dune_background_free_p_to_nu_bar_K_plus": round(
                dune_simple / current["p_to_nu_bar_K_plus"], 12
            ),
        },
        "reachability_controls": controls,
        "c4_verdict": "NOT_ASSESSED",
        "projected_limits_are_current_exclusions": False,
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
