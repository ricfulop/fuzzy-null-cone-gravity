"""Frozen Task-0 verdict engine for Wave 27 Track W27-2B.

Evaluates exact finite-matrix IKKT internal fuzzy Standard Model candidates
against the pre-registered criteria in design_gate.json.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
DEFAULT_GATE_PATH = HERE / "design_gate.json"

VERDICT_VIABLE = "IKKT_CHIRAL_SM_VIABLE"
VERDICT_OBSTRUCTED = "IKKT_MATTER_OBSTRUCTED_TACHYON_OR_MIRRORS"
VERDICT_HOLD = "HOLD_EXACT_OPEN_GAP"
VALID_VERDICTS = (VERDICT_VIABLE, VERDICT_OBSTRUCTED, VERDICT_HOLD)


def load_gate(gate_path: Path | None = None) -> dict[str, Any]:
    """Load the frozen Task-0 design gate JSON."""
    path = DEFAULT_GATE_PATH if gate_path is None else Path(gate_path)
    return json.loads(path.read_text(encoding="utf-8"))


def grade_g1_chirality_and_mirrors(metrics: dict[str, Any], thresholds: dict[str, Any]) -> str:
    """Grade G1: exact 3 chiral SM generations, KK gap, and mirror decoupling."""
    generations = metrics.get("generations")
    exact_index = metrics.get("exact_chiral_index")
    kk_gap = metrics.get("kk_gap")
    mirror_present = metrics.get("mirror_present")

    if generations is None or exact_index is None or kk_gap is None or mirror_present is None:
        return "OPEN"

    if generations != thresholds["target_generations"]:
        return "FAIL"

    if kk_gap <= thresholds["min_kk_gap"]:
        return "FAIL"

    light_mode_max = metrics.get("light_mode_max")
    if light_mode_max is not None and light_mode_max > thresholds["exact_zero_tol"]:
        if (kk_gap / light_mode_max) < thresholds["min_kk_gap_ratio"]:
            return "FAIL"

    if bool(metrics.get("uses_offshell_warp_factor", False)):
        return "FAIL"

    if mirror_present:
        mirror_ratio = metrics.get("mirror_mass_over_mw")
        if mirror_ratio is None:
            return "OPEN"
        if mirror_ratio < thresholds["min_mirror_to_mw_ratio"]:
            return "FAIL"
        g_ratio = metrics.get("g3_sq_over_g2_sq")
        if g_ratio is not None and g_ratio > thresholds["max_perturbative_g3_sq_over_g2_sq"]:
            return "FAIL"
        thooft = metrics.get("thooft_coupling")
        if thooft is not None and thooft >= thresholds["max_thooft_coupling"]:
            return "FAIL"
    else:
        if abs(exact_index) != thresholds["target_generations"]:
            return "FAIL"

    return "PASS"


def grade_g2_gauge_anomalies_hypercharge(metrics: dict[str, Any], thresholds: dict[str, Any]) -> str:
    """Grade G2: gauge algebra, SM anomaly cancellation, k_Y = 5/3, extra U(1)s."""
    contains_sm = metrics.get("contains_sm_gauge_group")
    max_anom = metrics.get("max_abs_sm_anomaly")
    k_y = metrics.get("k_Y")
    extra_u1_derived = metrics.get("all_extra_u1_mass_derived")

    if contains_sm is None or max_anom is None or k_y is None or extra_u1_derived is None:
        return "OPEN"

    if not contains_sm:
        return "FAIL"

    exotics = metrics.get("exotic_chiral_states")
    if exotics is not None and exotics > 0:
        return "FAIL"

    if max_anom > thresholds["anomaly_tolerance"]:
        return "FAIL"

    if abs(k_y - thresholds["target_k_Y"]) > thresholds["k_Y_tolerance"]:
        return "FAIL"

    g_ratio = metrics.get("g3_sq_over_g2_sq")
    max_ratio = thresholds["max_perturbative_g3_sq_over_g2_sq"]
    if g_ratio is not None and (g_ratio > max_ratio or g_ratio < 1.0 / max_ratio):
        return "FAIL"

    if not extra_u1_derived:
        return "FAIL"

    return "PASS"


def grade_g3_higgs_yukawa(metrics: dict[str, Any], thresholds: dict[str, Any]) -> str:
    """Grade G3: bi-fundamental Higgs doublet(s) and rank-3 Yukawa textures."""
    has_higgs = metrics.get("has_ew_higgs_doublet")
    rank_u = metrics.get("yukawa_rank_up")
    rank_d = metrics.get("yukawa_rank_down")
    rank_l = metrics.get("yukawa_rank_lepton")
    preserves_chirality = metrics.get("higgs_vev_preserves_chirality")

    if (
        has_higgs is None
        or rank_u is None
        or rank_d is None
        or rank_l is None
        or preserves_chirality is None
    ):
        return "OPEN"

    if not has_higgs or not preserves_chirality:
        return "FAIL"

    if min(rank_u, rank_d, rank_l) < thresholds["target_yukawa_rank"]:
        return "FAIL"

    return "PASS"


def grade_g4_onshell_and_bosonic_stability(metrics: dict[str, Any], thresholds: dict[str, Any]) -> str:
    """Grade G4: classical on-shell EOM, exact bosonic Hessian, nonlinear stability."""
    eom_res = metrics.get("eom_residual_claimed_potential")
    min_hess = metrics.get("min_bosonic_hessian_eig")

    if eom_res is None or min_hess is None:
        return "OPEN"

    if eom_res > thresholds["eom_residual_tol"]:
        return "FAIL"

    if min_hess < thresholds["tachyon_tol"]:
        return "FAIL"

    delta_v = metrics.get("nonlinear_collapse_delta_v")
    if delta_v is not None and delta_v < thresholds["nonlinear_energy_drop_tol"]:
        return "FAIL"

    if bool(metrics.get("requires_link2_breaking_soft_susy_tuning", False)):
        return "FAIL"

    return "PASS"


def grade_g5_methodology(metrics: dict[str, Any], thresholds: dict[str, Any]) -> str:
    """Grade G5: no fabricated proxy spectrum and multi-cutoff exact diagonalization."""
    if bool(metrics.get("fabricated_proxy_spectrum_used", False)):
        raise ValueError("fabricated_proxy_spectrum_used must be False")

    n_cutoffs = metrics.get("num_cutoffs_diagonalized")
    if n_cutoffs is None:
        return "OPEN"

    if n_cutoffs < thresholds["min_cutoff_count"]:
        return "FAIL"

    return "PASS"


def evaluate_candidate(candidate_metrics: dict[str, Any], gate: dict[str, Any]) -> dict[str, Any]:
    """Evaluate one candidate internal fuzzy IKKT family across G1..G5."""
    thresholds = gate["thresholds"]
    grades = {
        "G1": grade_g1_chirality_and_mirrors(candidate_metrics, thresholds),
        "G2": grade_g2_gauge_anomalies_hypercharge(candidate_metrics, thresholds),
        "G3": grade_g3_higgs_yukawa(candidate_metrics, thresholds),
        "G4": grade_g4_onshell_and_bosonic_stability(candidate_metrics, thresholds),
        "G5": grade_g5_methodology(candidate_metrics, thresholds),
    }
    viable = all(v == "PASS" for v in grades.values())
    obstructed = grades["G5"] == "PASS" and (grades["G1"] == "FAIL" or grades["G4"] == "FAIL")
    return {
        "id": candidate_metrics.get("id", "unknown"),
        "grades": grades,
        "viable": viable,
        "obstructed_tachyon_or_mirrors": obstructed,
    }


def evaluate_track(
    candidates: list[dict[str, Any]],
    gate: dict[str, Any] | None = None,
    fabricated_proxy_spectrum_used: bool = False,
) -> dict[str, Any]:
    """Aggregate candidate evaluations into the frozen W27-2B track verdict."""
    if fabricated_proxy_spectrum_used:
        raise ValueError("fabricated_proxy_spectrum_used must be False")

    loaded_gate = load_gate() if gate is None else gate
    if not candidates:
        return {
            "track_id": loaded_gate["track_id"],
            "verdict": VERDICT_HOLD,
            "fabricated_proxy_spectrum_used": False,
            "candidate_evaluations": [],
            "summary": "No candidates evaluated; verdict held open.",
        }

    evals = [evaluate_candidate(c, loaded_gate) for c in candidates]

    if any(ev["viable"] for ev in evals):
        verdict = VERDICT_VIABLE
        summary = "At least one internal fuzzy K candidate passed G1-G5 without proxy spectra."
    elif all(ev["obstructed_tachyon_or_mirrors"] for ev in evals):
        verdict = VERDICT_OBSTRUCTED
        summary = (
            "Every evaluated internal fuzzy K candidate family failed exact chirality/mirror "
            "decoupling (G1) and/or on-shell bosonic stability (G4) across multi-cutoff spectra."
        )
    else:
        verdict = VERDICT_HOLD
        summary = (
            "No candidate passed all gates, and at least one candidate remains unresolved "
            "or failed only secondary gates without a certified G1/G4 obstruction."
        )

    assert verdict in VALID_VERDICTS
    return {
        "track_id": loaded_gate["track_id"],
        "verdict": verdict,
        "fabricated_proxy_spectrum_used": False,
        "candidate_evaluations": evals,
        "summary": summary,
    }
