"""Frozen Task-0 fail-closed tests for Wave 47 Track 3 verdict reducer."""
from __future__ import annotations

import pytest

from verdict import (
    ARCH_REQUIREMENTS,
    CANDIDATE_FAMILIES,
    FULL,
    GLOBAL_REQUIREMENTS,
    NOGO,
    PARTIAL,
    verdict,
)


def empty_candidates() -> dict[str, dict[str, bool]]:
    return {fam: dict.fromkeys(ARCH_REQUIREMENTS, False) for fam in sorted(CANDIDATE_FAMILIES)}


def all_globals(value: bool = True) -> dict[str, bool]:
    return dict.fromkeys(GLOBAL_REQUIREMENTS, value)


@pytest.mark.parametrize("family", sorted(CANDIDATE_FAMILIES))
def test_single_complete_family_returns_full(family: str) -> None:
    cands = empty_candidates()
    cands[family] = dict.fromkeys(ARCH_REQUIREMENTS, True)
    assert verdict(cands, all_globals(True), False, True) == FULL
    with pytest.raises(ValueError, match="conflicting"):
        verdict(cands, all_globals(True), True, True)


@pytest.mark.parametrize("missing", sorted(ARCH_REQUIREMENTS))
def test_no_pooling_across_architectures(missing: str) -> None:
    cands = empty_candidates()
    fams = sorted(CANDIDATE_FAMILIES)
    cands[fams[0]] = dict.fromkeys(ARCH_REQUIREMENTS, True)
    cands[fams[0]][missing] = False
    cands[fams[1]][missing] = True
    assert verdict(cands, all_globals(True), False, True) == PARTIAL


@pytest.mark.parametrize("missing_global", sorted(GLOBAL_REQUIREMENTS))
def test_missing_global_requirement_demotes_to_partial(missing_global: str) -> None:
    cands = empty_candidates()
    fam = sorted(CANDIDATE_FAMILIES)[0]
    cands[fam] = dict.fromkeys(ARCH_REQUIREMENTS, True)
    g = all_globals(True)
    g[missing_global] = False
    assert verdict(cands, g, False, True) == PARTIAL


def test_exact_nogo_and_partial_paths() -> None:
    cands = empty_candidates()
    assert verdict(cands, all_globals(False), True, False) == NOGO
    assert verdict(cands, all_globals(False), False, True) == PARTIAL
    with pytest.raises(ValueError, match="controls_resolved"):
        verdict(cands, all_globals(True), False, False)


def test_fail_closed_on_malformed_inputs() -> None:
    cands = empty_candidates()
    g = all_globals(True)
    with pytest.raises(TypeError, match="strict bool"):
        verdict(cands, g, 0, True)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="strict bool"):
        bad_g = dict(g)
        bad_g[next(iter(GLOBAL_REQUIREMENTS))] = 1  # type: ignore[assignment]
        verdict(cands, bad_g, False, True)
    with pytest.raises(ValueError, match="candidates must cover"):
        bad_c = dict(cands)
        bad_c.pop(next(iter(CANDIDATE_FAMILIES)))
        verdict(bad_c, g, False, True)
    with pytest.raises(ValueError, match="global_checks must cover"):
        bad_g2 = dict(g)
        bad_g2.pop(next(iter(GLOBAL_REQUIREMENTS)))
        verdict(cands, bad_g2, False, True)
    with pytest.raises(ValueError, match="architecture_requirements"):
        bad_c2 = empty_candidates()
        fam = next(iter(CANDIDATE_FAMILIES))
        bad_c2[fam]["extra_key"] = True
        verdict(bad_c2, g, False, True)
