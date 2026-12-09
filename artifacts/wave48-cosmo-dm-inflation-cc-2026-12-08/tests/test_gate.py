"""Frozen Task-0 fail-closed unit tests for Wave 48 Track 3 verdict reducer."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

from verdict import (  # noqa: E402
    ALL_SOLVED,
    ARCH_REQUIREMENTS,
    CANDIDATE_FAMILIES,
    CC_REQUIREMENT,
    GLOBAL_NOGO,
    GLOBAL_REQUIREMENTS,
    M1_M2_REQUIREMENTS,
    PARTIAL,
    VIABLE_CC_OBSTRUCTED,
    verdict,
)


def empty_candidates() -> dict[str, dict[str, bool]]:
    return {fam: dict.fromkeys(ARCH_REQUIREMENTS, False) for fam in sorted(CANDIDATE_FAMILIES)}


def all_globals(value: bool = True) -> dict[str, bool]:
    return dict.fromkeys(GLOBAL_REQUIREMENTS, value)


@pytest.mark.parametrize("family", sorted(CANDIDATE_FAMILIES))
def test_single_complete_family_all_solved(family: str) -> None:
    cands = empty_candidates()
    cands[family] = dict.fromkeys(ARCH_REQUIREMENTS, True)
    assert verdict(cands, all_globals(True), False, False, True) == ALL_SOLVED
    with pytest.raises(ValueError, match="conflicting CC"):
        verdict(cands, all_globals(True), True, False, True)
    with pytest.raises(ValueError, match="conflicting viable"):
        verdict(cands, all_globals(True), False, True, True)


@pytest.mark.parametrize("family", sorted(CANDIDATE_FAMILIES))
def test_single_family_m1_m2_viable_with_cc_obstruction(family: str) -> None:
    cands = empty_candidates()
    for req in M1_M2_REQUIREMENTS:
        cands[family][req] = True
    cands[family][CC_REQUIREMENT] = False
    assert verdict(cands, all_globals(True), True, False, True) == VIABLE_CC_OBSTRUCTED
    # Without certified CC obstruction, cannot claim VIABLE_CC_OBSTRUCTED
    assert verdict(cands, all_globals(True), False, False, True) == PARTIAL


@pytest.mark.parametrize("missing", sorted(M1_M2_REQUIREMENTS))
def test_no_pooling_across_architectures(missing: str) -> None:
    cands = empty_candidates()
    fams = sorted(CANDIDATE_FAMILIES)
    for req in M1_M2_REQUIREMENTS:
        cands[fams[0]][req] = True
    cands[fams[0]][missing] = False
    cands[fams[1]][missing] = True
    assert verdict(cands, all_globals(True), True, False, True) == PARTIAL


@pytest.mark.parametrize("missing_global", sorted(GLOBAL_REQUIREMENTS))
def test_missing_global_requirement_demotes_to_partial(missing_global: str) -> None:
    cands = empty_candidates()
    fam = sorted(CANDIDATE_FAMILIES)[0]
    for req in M1_M2_REQUIREMENTS:
        cands[fam][req] = True
    g = all_globals(True)
    g[missing_global] = False
    assert verdict(cands, g, True, False, True) == PARTIAL


def test_global_nogo_and_partial_paths() -> None:
    cands = empty_candidates()
    assert verdict(cands, all_globals(False), True, True, False) == GLOBAL_NOGO
    assert verdict(cands, all_globals(False), True, False, True) == PARTIAL
    with pytest.raises(ValueError, match="controls_resolved"):
        verdict(cands, all_globals(True), True, False, False)


def test_fail_closed_on_malformed_inputs() -> None:
    cands = empty_candidates()
    g = all_globals(True)
    with pytest.raises(TypeError, match="strict bool"):
        verdict(cands, g, 1, False, True)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="strict bool"):
        verdict(cands, g, True, 0, True)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="strict bool"):
        bad_g = dict(g)
        bad_g[next(iter(GLOBAL_REQUIREMENTS))] = 1  # type: ignore[assignment]
        verdict(cands, bad_g, True, False, True)
    with pytest.raises(ValueError, match="candidates must cover"):
        bad_c = dict(cands)
        bad_c.pop(next(iter(CANDIDATE_FAMILIES)))
        verdict(bad_c, g, True, False, True)
    with pytest.raises(ValueError, match="global_checks must cover"):
        bad_g2 = dict(g)
        bad_g2.pop(next(iter(GLOBAL_REQUIREMENTS)))
        verdict(cands, bad_g2, True, False, True)
    with pytest.raises(ValueError, match="architecture_requirements"):
        bad_c2 = empty_candidates()
        fam = next(iter(CANDIDATE_FAMILIES))
        bad_c2[fam]["extra_key"] = True
        verdict(bad_c2, g, True, False, True)
