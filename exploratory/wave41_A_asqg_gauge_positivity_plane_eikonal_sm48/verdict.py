"""Frozen verdict rules for verified evidence."""

from dataclasses import dataclass
from enum import StrEnum


class Verdict(StrEnum):
    CONSTRUCTIVE = "CONSTRUCTIVE_ASQG_GAUGE_EIKONAL_WINDOW"
    CLOSED = "SCOPED_OBSTRUCTION_ASQG_GAUGE_EIKONAL_CLOSED"
    HOLD = "HOLD_EXACT_OPEN_GAP"


FAMILIES = frozenset({
    "photon_eft_frg",
    "lorentzian_spectral_frg",
    "knorr_exponential",
    "minimal_vertex_yukawa",
    "euclidean_nlo_nonminimal",
    "euclidean_vertex_exchange",
})


@dataclass(frozen=True)
class Evidence:
    common_window_verified: bool = False
    photon_positivity_verified: bool = False
    all_spectra_herglotz_no_wrapping_verified: bool = False
    eikonal_regge_verified: bool = False
    a1c_verified_in_domain: bool = False
    yukawa_relevance_and_kl_verified: bool = False
    cc_resolved: bool = False
    exact_plane_empty: bool = False
    eikonal_regge_obstruction_verified: bool = False
    excluded_families: frozenset[str] = frozenset()
    strict_truncation_obstruction: bool = False
    nonperturbative_amplitude_gap_open: bool = True
    cc_gap_open: bool = True


def classify(evidence: Evidence) -> Verdict:
    if evidence.excluded_families - FAMILIES:
        raise ValueError("unregistered truncation family")
    if (
        (evidence.common_window_verified and evidence.exact_plane_empty)
        or (evidence.cc_resolved and evidence.cc_gap_open)
        or (evidence.eikonal_regge_verified and evidence.eikonal_regge_obstruction_verified)
    ):
        raise ValueError("contradictory evidence")

    open_gap = evidence.nonperturbative_amplitude_gap_open or evidence.cc_gap_open
    if all((
        evidence.common_window_verified,
        evidence.photon_positivity_verified,
        evidence.all_spectra_herglotz_no_wrapping_verified,
        evidence.eikonal_regge_verified,
        evidence.a1c_verified_in_domain,
        evidence.yukawa_relevance_and_kl_verified,
        evidence.cc_resolved,
        not open_gap,
    )):
        return Verdict.CONSTRUCTIVE
    if (
        evidence.exact_plane_empty
        and evidence.eikonal_regge_obstruction_verified
        and evidence.excluded_families == FAMILIES
        and not open_gap
    ):
        return Verdict.CLOSED
    if evidence.strict_truncation_obstruction and open_gap:
        return Verdict.HOLD
    raise ValueError("evidence does not establish a registered verdict")
