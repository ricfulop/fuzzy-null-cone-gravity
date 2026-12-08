"""Preregistered Door D1 decision. Inputs represent audited evidence."""

from collections.abc import Mapping
from enum import StrEnum
from math import isfinite


class Verdict(StrEnum):
    CONSTRUCTIVE_DOOR_D1_BREACH = "CONSTRUCTIVE_DOOR_D1_BREACH"
    SCOPED_OBSTRUCTION_DOOR_D1_CLOSED = "SCOPED_OBSTRUCTION_DOOR_D1_CLOSED"
    HOLD_EXACT_OPEN_GAP = "HOLD_EXACT_OPEN_GAP"


FAMILIES = (
    "joyce_smooth_eh_resolutions",
    "joyce_unresolved_codim4_strata",
    "toroidal_intersecting_d6_compact_lifts",
    "isolated_codim7_su5_unfolding_compact_gluing",
)
HYPERBOLIC = "full_hyperbolic_plane_including_chiral_extensions"


def number(candidate, field):
    value = candidate.get(field)
    if type(value) in (int, float) and abs(value) <= 1e300 and isfinite(value):
        return value
    return -1


def constructive(candidate):
    if not isinstance(candidate, Mapping):
        return False
    flags = (
        "explicit_compact_global_control",
        "sm_representations_and_chirality_verified",
        "all_moduli_stabilized",
        "ds_or_controlled_cc",
        "physical_cosmology_verified",
        "m2_and_eight_derivative_and_kahler_control",
        "no_extreme_tuning",
        "physical_kk_spectrum_and_couplings_verified",
    )
    if not all(candidate.get(key) is True for key in flags):
        return False
    for field, count in (("generations", 3), ("weyl", 48), ("massless_vectorlike_exotics", 0)):
        if type(candidate.get(field)) is not int or candidate[field] != count:
            return False
    return (
        number(candidate, "t_vis_MeV") > 4.1
        and 0 <= number(candidate, "b_dark") <= 0.0432
        and 0 <= number(candidate, "delta_neff") <= 0.2772
        and number(candidate, "m_kk_meV") > 5.112
    )


def decide(candidates, proven_closed):
    breach = any(constructive(candidate) for candidate in candidates)
    closed = all(proven_closed.get(key) is True for key in (*FAMILIES, HYPERBOLIC))
    if breach and not closed:
        return Verdict.CONSTRUCTIVE_DOOR_D1_BREACH
    if closed and not breach:
        return Verdict.SCOPED_OBSTRUCTION_DOOR_D1_CLOSED
    return Verdict.HOLD_EXACT_OPEN_GAP
