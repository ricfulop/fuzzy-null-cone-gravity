"""Frozen-control, mutation, and handoff-tamper tests for the gate."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

import reproduce


ROOT = Path(__file__).resolve().parent
GATE_BYTES = (ROOT / "design_gate.json").read_bytes()
GATE = reproduce.verify_gate_bytes(GATE_BYTES)


def test_frozen_gate_digest_and_reachability() -> None:
    gate = reproduce.verify_gate_bytes(GATE_BYTES)
    results = {row["fixture_id"]: row["status"] for row in reproduce._analyze_fixtures(gate)}
    expected = {
        fixture["id"]: fixture["expected"]
        for fixture in gate["synthetic_reachability_fixtures"]
    }
    assert results == expected


def test_tensor_classifier_boundaries() -> None:
    assert reproduce.classify_interval(0.036, 0.036, 0.036) == "SURVIVES_CURRENT"
    assert reproduce.classify_interval(0.0360001, 0.04, 0.036) == "EXCLUDED"
    assert reproduce.classify_interval(0.02, 0.05, 0.036) == "UNDECIDED"
    assert reproduce.classify_interval(0.05, 0.02, 0.036) == "UNDECIDED"


def test_mutation_of_tensor_limit_changes_a_decisive_control() -> None:
    frozen = reproduce.classify_interval(0.04, 0.045, 0.036)
    mutated = reproduce.classify_interval(0.04, 0.045, 0.05)
    assert frozen == "EXCLUDED"
    assert mutated == "SURVIVES_CURRENT"
    altered_gate = json.loads(GATE_BYTES)
    altered_gate["frozen_observational_inputs"]["tensor"]["current_upper_limit"] = 0.05
    altered_bytes = json.dumps(altered_gate, sort_keys=True, indent=2).encode()
    with pytest.raises(ValueError, match="digest mismatch"):
        reproduce.verify_gate_bytes(altered_bytes)


def test_axion_formula_and_unclassified_model_classes() -> None:
    as_value = GATE["frozen_observational_inputs"]["scalar_amplitude"]["A_s"]
    beta = reproduce.axion_beta_iso(
        hubble_gev=1.0e7,
        inflation_decay_constant_gev=1.0e12,
        late_decay_constant_gev=1.0e12,
        theta_i=1.0,
        axion_fraction=1.0,
        dln_omega_dtheta=2.0,
        scalar_amplitude=as_value,
        n_ii=1.0,
        correlation=0.0,
        pq_broken_before_inflation=True,
    )
    assert beta == pytest.approx(0.00482, rel=0.01)
    assert reproduce.axion_beta_iso(
        hubble_gev=1.0e7,
        inflation_decay_constant_gev=None,
        late_decay_constant_gev=1.0e12,
        theta_i=1.0,
        axion_fraction=1.0,
        dln_omega_dtheta=2.0,
        scalar_amplitude=as_value,
        n_ii=1.0,
        correlation=0.0,
        pq_broken_before_inflation=True,
    ) is None
    assert reproduce.axion_beta_iso(
        hubble_gev=1.0e7,
        inflation_decay_constant_gev=1.0e12,
        late_decay_constant_gev=1.0e12,
        theta_i=1.0,
        axion_fraction=1.0,
        dln_omega_dtheta=2.0,
        scalar_amplitude=as_value,
        n_ii=2.0,
        correlation=0.0,
        pq_broken_before_inflation=True,
    ) is None


def test_axion_hubble_ceiling_inverts_the_beta_gate() -> None:
    inputs = GATE["frozen_observational_inputs"]
    ceiling = reproduce.axion_hubble_ceiling(
        beta_max=inputs["axion_cdi"]["current_beta_iso_upper_limit"],
        scalar_amplitude=inputs["scalar_amplitude"]["A_s"],
        inflation_decay_constant_gev=1.0e12,
        axion_fraction=1.0,
        dln_omega_dtheta=2.0,
    )
    assert 2.2e7 < ceiling < 2.4e7
    at_ceiling = reproduce.axion_beta_iso(
        hubble_gev=ceiling,
        inflation_decay_constant_gev=1.0e12,
        late_decay_constant_gev=1.0e12,
        theta_i=1.0,
        axion_fraction=1.0,
        dln_omega_dtheta=2.0,
        scalar_amplitude=inputs["scalar_amplitude"]["A_s"],
        n_ii=1.0,
        correlation=0.0,
        pq_broken_before_inflation=True,
    )
    assert at_ceiling == pytest.approx(inputs["axion_cdi"]["current_beta_iso_upper_limit"])


def test_handoff_replay_and_tamper_detection() -> None:
    handoff = reproduce.build_handoff(GATE, reproduce.FROZEN_GATE_SHA256)
    assert reproduce.validate_handoff(handoff, GATE_BYTES)
    tampered = copy.deepcopy(handoff)
    tampered["classification_fixtures"][0]["status"] = "PASS"
    assert not reproduce.validate_handoff(tampered, GATE_BYTES)
    tampered_digest = copy.deepcopy(handoff)
    tampered_digest["gate_sha256"] = "0" * 64
    assert not reproduce.validate_handoff(tampered_digest, GATE_BYTES)
