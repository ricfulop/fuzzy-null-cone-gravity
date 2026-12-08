import json
from pathlib import Path

import pytest

from verdict import FAMILIES, HYPERBOLIC, Verdict, decide


@pytest.fixture
def witness():
    return {
        "explicit_compact_global_control": True,
        "sm_representations_and_chirality_verified": True,
        "all_moduli_stabilized": True,
        "ds_or_controlled_cc": True,
        "physical_cosmology_verified": True,
        "m2_and_eight_derivative_and_kahler_control": True,
        "no_extreme_tuning": True,
        "physical_kk_spectrum_and_couplings_verified": True,
        "generations": 3,
        "weyl": 48,
        "massless_vectorlike_exotics": 0,
        "t_vis_MeV": 4.101,
        "b_dark": 0.0432,
        "delta_neff": 0.2772,
        "m_kk_meV": 5.113,
    }


def test_design_matches_enum_and_scope():
    design = json.loads((Path(__file__).resolve().parents[1] / "design_gate.json").read_text())
    assert design["verdict_enum"] == list(Verdict)
    assert design["non_tcs_families"] == list(FAMILIES)
    assert design["hyperbolic_closure"] == HYPERBOLIC


def test_positive_branch(witness):
    assert decide([witness], {}) == Verdict.CONSTRUCTIVE_DOOR_D1_BREACH


@pytest.mark.parametrize(("key", "bad"), [
    ("explicit_compact_global_control", False),
    ("sm_representations_and_chirality_verified", False),
    ("all_moduli_stabilized", False),
    ("ds_or_controlled_cc", False),
    ("physical_cosmology_verified", False),
    ("m2_and_eight_derivative_and_kahler_control", False),
    ("no_extreme_tuning", False),
    ("physical_kk_spectrum_and_couplings_verified", False),
    ("weyl", 45),
    ("generations", 2),
    ("massless_vectorlike_exotics", 1),
    ("massless_vectorlike_exotics", False),
    ("t_vis_MeV", 4.1),
    ("t_vis_MeV", float("inf")),
    ("b_dark", 0.043201),
    ("b_dark", -0.1),
    ("delta_neff", 0.278),
    ("m_kk_meV", 5.112),
])
def test_missing_or_failed_gate(witness, key, bad):
    assert decide([dict(witness, **{key: bad})], {}) == Verdict.HOLD_EXACT_OPEN_GAP
    del witness[key]
    assert decide([witness], {}) == Verdict.HOLD_EXACT_OPEN_GAP


def test_different_compactifications_cannot_jointly_pass(witness):
    assert decide([
        dict(witness, all_moduli_stabilized=False),
        dict(witness, physical_cosmology_verified=False),
    ], {}) == Verdict.HOLD_EXACT_OPEN_GAP


def test_negative_branch_and_conflict(witness):
    closure = dict.fromkeys((*FAMILIES, HYPERBOLIC), True)
    assert decide([], closure) == Verdict.SCOPED_OBSTRUCTION_DOOR_D1_CLOSED
    assert decide([witness], closure) == Verdict.HOLD_EXACT_OPEN_GAP
    for key in closure:
        assert decide([], dict(closure, **{key: False})) == Verdict.HOLD_EXACT_OPEN_GAP
        assert decide([], dict(closure, **{key: 1})) == Verdict.HOLD_EXACT_OPEN_GAP
