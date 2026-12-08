import json
from dataclasses import replace
from pathlib import Path

import pytest

from verdict import FAMILIES, Evidence, Verdict, classify


CONSTRUCTIVE = Evidence(
    common_window_verified=True,
    photon_positivity_verified=True,
    all_spectra_herglotz_no_wrapping_verified=True,
    eikonal_regge_verified=True,
    a1c_verified_in_domain=True,
    yukawa_relevance_and_kl_verified=True,
    cc_resolved=True,
    nonperturbative_amplitude_gap_open=False,
    cc_gap_open=False,
)
CLOSED = Evidence(
    exact_plane_empty=True,
    eikonal_regge_obstruction_verified=True,
    excluded_families=FAMILIES,
    strict_truncation_obstruction=True,
    nonperturbative_amplitude_gap_open=False,
    cc_gap_open=False,
)


def test_frozen_vocabulary():
    design = json.loads((Path(__file__).resolve().parents[1] / "design_gate.json").read_text())
    assert [str(item) for item in Verdict] == design["verdicts"]
    assert set(design["families"]) == FAMILIES


def test_all_outer_outcomes():
    assert classify(CONSTRUCTIVE) == Verdict.CONSTRUCTIVE
    assert classify(CLOSED) == Verdict.CLOSED
    assert classify(Evidence(strict_truncation_obstruction=True)) == Verdict.HOLD


@pytest.mark.parametrize("rule", [
    "common_window_verified",
    "photon_positivity_verified",
    "all_spectra_herglotz_no_wrapping_verified",
    "eikonal_regge_verified",
    "a1c_verified_in_domain",
    "yukawa_relevance_and_kl_verified",
    "cc_resolved",
])
def test_constructive_requires_every_gate(rule):
    with pytest.raises(ValueError, match="does not establish"):
        classify(replace(CONSTRUCTIVE, **{rule: False}))


@pytest.mark.parametrize("gap", ["cc_gap_open", "nonperturbative_amplitude_gap_open"])
def test_closure_rejects_remaining_gaps(gap):
    assert classify(replace(CLOSED, **{gap: True})) == Verdict.HOLD


@pytest.mark.parametrize("evidence", [
    Evidence(),
    replace(CLOSED, exact_plane_empty=False),
    replace(CLOSED, eikonal_regge_obstruction_verified=False),
    replace(CLOSED, excluded_families=frozenset()),
    replace(CONSTRUCTIVE, exact_plane_empty=True),
    replace(CONSTRUCTIVE, cc_gap_open=True),
    replace(CONSTRUCTIVE, eikonal_regge_obstruction_verified=True),
    Evidence(excluded_families=frozenset({"undeclared"})),
])
def test_reject_insufficient_or_contradictory_evidence(evidence):
    with pytest.raises(ValueError):
        classify(evidence)
