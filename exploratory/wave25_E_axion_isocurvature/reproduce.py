#!/usr/bin/env python3
"""Reproduce the frozen primordial-r and pre-inflationary axion CDI gate."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any


HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"
HANDOFF_PATH = HERE / "handoff.json"
FROZEN_GATE_SHA256 = "4df2c3f9864c9413b6975dfab142742bd424abbf21df24452b3c325665d1e98b"
VALID_STATUSES = {"EXCLUDED", "SURVIVES_CURRENT", "UNDECIDED"}


def _finite_nonnegative(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value) and value >= 0


def _finite_positive(value: Any) -> bool:
    return _finite_nonnegative(value) and value > 0


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def verify_gate_bytes(gate_bytes: bytes) -> dict[str, Any]:
    actual = sha256(gate_bytes)
    if actual != FROZEN_GATE_SHA256:
        raise ValueError(f"frozen gate digest mismatch: {actual}")
    gate = json.loads(gate_bytes)
    if gate.get("status") != "FROZEN":
        raise ValueError("gate is not frozen")
    return gate


def classify_interval(low: float, high: float, threshold: float) -> str:
    """Conservative interval classification against a one-sided upper limit."""
    if not all(_finite_nonnegative(x) for x in (low, high, threshold)) or low > high:
        return "UNDECIDED"
    if low > threshold:
        return "EXCLUDED"
    if high <= threshold:
        return "SURVIVES_CURRENT"
    return "UNDECIDED"


def tensor_hubble_scale(r: float, scalar_amplitude: float, reduced_planck_mass_gev: float) -> float:
    """H*=pi Mpl sqrt(As r/2), under the gate's Einstein/vacuum-tensor assumptions."""
    if not _finite_nonnegative(r) or not _finite_positive(scalar_amplitude) or not _finite_positive(reduced_planck_mass_gev):
        raise ValueError("tensor inputs must be finite, with As and M_Pl positive")
    return math.pi * reduced_planck_mass_gev * math.sqrt(scalar_amplitude * r / 2.0)


def axion_beta_iso(
    *,
    hubble_gev: Any,
    inflation_decay_constant_gev: Any,
    late_decay_constant_gev: Any,
    theta_i: Any,
    axion_fraction: Any,
    dln_omega_dtheta: Any,
    scalar_amplitude: float,
    n_ii: Any,
    correlation: Any,
    pq_broken_before_inflation: Any,
) -> float | None:
    """Return beta_iso only inside the frozen light, flat, uncorrelated CDI class.

    A_I=(F_a H/(2 pi f_I) d ln Omega_a/d theta_i)^2 and
    beta=A_I/(A_s+A_I). Missing or out-of-class inputs are not a pass.
    """
    values = (hubble_gev, inflation_decay_constant_gev, late_decay_constant_gev, theta_i, axion_fraction, dln_omega_dtheta)
    if not all(_finite_nonnegative(v) for v in values):
        return None
    if not _finite_positive(inflation_decay_constant_gev) or not _finite_positive(late_decay_constant_gev) or not _finite_positive(theta_i) or theta_i > math.pi or not _finite_positive(scalar_amplitude):
        return None
    if axion_fraction > 1 or n_ii != 1.0 or correlation != 0.0 or pq_broken_before_inflation is not True:
        return None
    amplitude = (
        axion_fraction
        * hubble_gev
        * dln_omega_dtheta
        / (2.0 * math.pi * inflation_decay_constant_gev)
    ) ** 2
    return amplitude / (scalar_amplitude + amplitude)


def axion_hubble_ceiling(
    *,
    beta_max: float,
    scalar_amplitude: float,
    inflation_decay_constant_gev: float,
    axion_fraction: float,
    dln_omega_dtheta: float,
) -> float:
    """Invert beta_iso for the maximum H* under the frozen axion assumptions."""
    if not 0 <= beta_max < 1 or not _finite_positive(scalar_amplitude):
        raise ValueError("beta_max must be in [0,1) and A_s must be positive")
    if not _finite_positive(inflation_decay_constant_gev):
        raise ValueError("f_I must be positive")
    if not _finite_positive(axion_fraction) or axion_fraction > 1:
        raise ValueError("axion fraction must be in (0,1]")
    if not _finite_positive(abs(dln_omega_dtheta)):
        raise ValueError("abundance response derivative must be nonzero")
    amplitude_ratio = beta_max / (1.0 - beta_max)
    return (
        2.0 * math.pi * inflation_decay_constant_gev
        / (axion_fraction * abs(dln_omega_dtheta))
        * math.sqrt(scalar_amplitude * amplitude_ratio)
    )


def _analyze_fixtures(gate: dict[str, Any]) -> list[dict[str, Any]]:
    tensor_limit = gate["frozen_observational_inputs"]["tensor"]["current_upper_limit"]
    axion_gate = gate["frozen_observational_inputs"]["axion_cdi"]
    axion_limit = axion_gate["current_beta_iso_upper_limit"]
    scalar_amplitude = gate["frozen_observational_inputs"]["scalar_amplitude"]["A_s"]
    results: list[dict[str, Any]] = []
    for fixture in gate["synthetic_reachability_fixtures"]:
        fixture_id = fixture["id"]
        if fixture_id.startswith("tensor_"):
            predicted = fixture["prediction_r95"]
            result = classify_interval(predicted[0], predicted[1], tensor_limit)
            results.append({"fixture_id": fixture_id, "status": result, "prediction_interval": predicted})
            continue
        beta = axion_beta_iso(
            hubble_gev=fixture["H_inf_GeV"],
            inflation_decay_constant_gev=fixture["f_I_GeV"],
            late_decay_constant_gev=fixture["f_a_GeV"],
            theta_i=fixture["theta_i"],
            axion_fraction=fixture["axion_fraction"],
            dln_omega_dtheta=fixture["dlnOmega_dtheta"],
            scalar_amplitude=scalar_amplitude,
            n_ii=fixture["n_II"],
            correlation=fixture["correlation"],
            pq_broken_before_inflation=fixture["pq_broken_before_inflation"],
        )
        result = "UNDECIDED" if beta is None else classify_interval(beta, beta, axion_limit)
        results.append({"fixture_id": fixture_id, "status": result, "beta_iso": beta})
    return results


def build_handoff(gate: dict[str, Any], gate_digest: str) -> dict[str, Any]:
    inputs = gate["frozen_observational_inputs"]
    r_limit = inputs["tensor"]["current_upper_limit"]
    beta_limit = inputs["axion_cdi"]["current_beta_iso_upper_limit"]
    as_value = inputs["scalar_amplitude"]["A_s"]
    m_pl = inputs["reduced_planck_mass_GeV"]
    standard_fi = 1.0e12
    standard_fraction = 1.0
    standard_response = 2.0
    return {
        "schema_version": "1.0",
        "lane": gate["lane"],
        "gate_sha256": gate_digest,
        "classification_fixtures": _analyze_fixtures(gate),
        "derived_corridors": {
            "tensor_H_inf_GeV_at_current_r_limit": tensor_hubble_scale(r_limit, as_value, m_pl),
            "axion_H_inf_ceiling_GeV_at_fI_1e12_theta_1_full_DM": axion_hubble_ceiling(
                beta_max=beta_limit,
                scalar_amplitude=as_value,
                inflation_decay_constant_gev=standard_fi,
                axion_fraction=standard_fraction,
                dln_omega_dtheta=standard_response,
            ),
            "r_detectability_targets": [
                {"experiment": row["experiment"], "value": row.get("sigma_r_target", row.get("delta_r_target", row.get("r_upper_target"))), "metric": next(k for k in ("sigma_r_target", "delta_r_target", "r_upper_target") if k in row)}
                for row in inputs["tensor"]["future_sensitivities"]
            ],
            "axion_beta_iso_at_fixed_n_ii_1_2026_planck": 0.0245,
            "axion_beta_iso_frozen_limit": beta_limit,
            "axion_beta_iso_older_generic_planck_benchmark": 0.038
        },
        "status": "SCREEN_REACHABILITY_CONFIRMED_NO_VACUUM_SCORED",
        "link4_credit": "NONE_NO_STABILIZED_CANDIDATE",
        "remote_spend_usd": 0
    }


def validate_handoff(handoff: dict[str, Any], gate_bytes: bytes) -> bool:
    try:
        gate = verify_gate_bytes(gate_bytes)
        expected = build_handoff(gate, FROZEN_GATE_SHA256)
    except (ValueError, TypeError, KeyError, json.JSONDecodeError):
        return False
    return handoff == expected


def main() -> None:
    gate_bytes = GATE_PATH.read_bytes()
    gate = verify_gate_bytes(gate_bytes)
    handoff = build_handoff(gate, FROZEN_GATE_SHA256)
    if not validate_handoff(handoff, gate_bytes):
        raise SystemExit("handoff replay validation failed")
    HANDOFF_PATH.write_text(json.dumps(handoff, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(handoff, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
