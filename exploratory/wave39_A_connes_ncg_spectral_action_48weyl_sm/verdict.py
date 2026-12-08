"""Frozen Task-0 verdict engine for Wave 39 Track W39-A.

Implements the immutable 3-way verdict schema:
  - CONSTRUCTIVE_NCG_SPECTRAL_TOE_CANDIDATE
  - HOLD_EXACT_OPEN_GAP
  - SCOPED_OBSTRUCTION_NCG_SPECTRAL_ACTION
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

CONSTRUCTIVE = "CONSTRUCTIVE_NCG_SPECTRAL_TOE_CANDIDATE"
HOLD = "HOLD_EXACT_OPEN_GAP"
OBSTRUCTION = "SCOPED_OBSTRUCTION_NCG_SPECTRAL_ACTION"
VALID_VERDICTS = (CONSTRUCTIVE, HOLD, OBSTRUCTION)

GATE_PATH = Path(__file__).resolve().parent / "design_gate.json"


def load_design_gate(path: Path = GATE_PATH) -> dict[str, Any]:
    """Load the frozen design_gate.json strictly."""
    raw = path.read_text(encoding="utf-8")
    data = json.loads(raw)
    if not isinstance(data, dict):
        raise ValueError("design_gate.json must decode to a JSON object")
    if tuple(data.get("verdict_enum", ())) != VALID_VERDICTS:
        raise ValueError("design_gate.json verdict_enum mismatch")
    return data


def _check_finite(obj: Any, path: str = "root") -> None:
    """Recursively verify no NaN or +/-Infinity float values exist."""
    if isinstance(obj, bool) or obj is None or isinstance(obj, (int, str)):
        return
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            _check_finite(v, f"{path}.{k}")
        return
    if isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            _check_finite(item, f"{path}[{idx}]")
        return
    raise TypeError(f"Unsupported type at {path}: {type(obj).__name__}")


def _req_bool(mapping: dict[str, Any], key: str, section: str) -> bool:
    if key not in mapping or not isinstance(mapping[key], bool):
        raise ValueError(f"Missing or non-boolean key {section}.{key}")
    return mapping[key]


def _req_int(mapping: dict[str, Any], key: str, section: str) -> int:
    val = mapping.get(key)
    if isinstance(val, bool) or not isinstance(val, int):
        raise ValueError(f"Missing or non-integer key {section}.{key}")
    return val


def evaluate_verdict(
    evidence: dict[str, Any],
    gate: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Evaluate the frozen 3-way verdict from structured pillar evidence.

    Fail-closed design:
      - Missing/malformed fields or non-finite floats raise ValueError.
      - Any governance, Pillar-1 algebraic/heat-kernel audit, or Pillar-4 verification
        breach returns HOLD_EXACT_OPEN_GAP with integrity_passed = False.
      - CONSTRUCTIVE_NCG_SPECTRAL_TOE_CANDIDATE requires full integrity, zero proved
        gravitational/CC/nonlocal obstructions, reconciled gauge unification & Higgs
        sector, and a constructed Lorentzian bosonic spectral action plus
        non-perturbative Lorentzian quantum gravitational path integral.
      - SCOPED_OBSTRUCTION_NCG_SPECTRAL_ACTION requires full integrity AND at least
        one formally verified physical obstruction across Pillars 2-3.
      - HOLD_EXACT_OPEN_GAP fires when integrity passes and no proved obstruction
        fires, yet at least one constructive requirement remains an open proof gap.
    """
    if gate is None:
        gate = load_design_gate()
    if not isinstance(evidence, dict):
        raise ValueError("evidence must be a dict")
    _check_finite(evidence)

    for sec in ("governance", "pillar1", "pillar2", "pillar3", "pillar4"):
        if sec not in evidence or not isinstance(evidence[sec], dict):
            raise ValueError(f"Missing required evidence section: {sec}")

    gov = evidence["governance"]
    p1 = evidence["pillar1"]
    p2 = evidence["pillar2"]
    p3 = evidence["pillar3"]
    p4 = evidence["pillar4"]

    expected_gov = gate["governance"]
    precision_gate = gate["precision_and_verification_gates"]

    integrity_failures: list[str] = []

    if gov.get("baseline_commit") != gate["baseline_commit"]:
        integrity_failures.append("baseline_commit_mismatch")
    if _req_bool(gov, "fabricated_proxy_spectrum_used", "governance") is not False:
        integrity_failures.append("fabricated_proxy_spectrum_forbidden")
    if gov.get("link1_global_verdict") != expected_gov["link1_global_verdict"]:
        integrity_failures.append("link1_global_verdict_must_remain_conditional")
    if _req_bool(gov, "link1_full_pass", "governance") is not False:
        integrity_failures.append("link1_full_pass_must_remain_false")
    if _req_bool(gov, "link3_full_pass", "governance") is not False:
        integrity_failures.append("link3_full_pass_must_remain_false")
    if _req_bool(gov, "link4_day0_pass", "governance") is not False:
        integrity_failures.append("link4_day0_pass_must_remain_false")
    if gov.get("gate5_credit") != expected_gov["gate5_credit"]:
        integrity_failures.append("gate5_credit_must_remain_OPEN")
    if _req_int(gov, "remote_cloud_spend_usd", "governance") != 0:
        integrity_failures.append("remote_cloud_spend_must_be_zero")
    if _req_int(gov, "tracked_cloud_runs", "governance") != 0:
        integrity_failures.append("tracked_cloud_runs_must_be_zero")
    if _req_bool(gov, "single_threaded_cpu_only", "governance") is not True:
        integrity_failures.append("single_threaded_cpu_required")
    if _req_bool(gov, "distinct_paper1_paper2_regulators_preserved", "governance") is not True:
        integrity_failures.append("distinct_paper1_paper2_regulators_required")
    if _req_bool(gov, "quarantine_all_non_ancestors", "governance") is not True:
        integrity_failures.append("quarantined_commit_ancestor_detected")

    # Pillar 1 foundational spectral triple & heat kernel audit
    p1_triple = _req_bool(p1, "finite_triple_ko6_order0_order1_verified", "pillar1")
    p1_unimod = _req_bool(p1, "unimodularity_exact_sm_hypercharges_verified", "pillar1")
    p1_sdw = _req_bool(p1, "seeley_dewitt_a0_a2_a4_exact_match_ccm", "pillar1")
    _req_bool(p1, "internal_spectral_torsion_nonvanishing_verified", "pillar1")

    if not p1_triple:
        integrity_failures.append("pillar1_finite_spectral_triple_not_verified")
    if not p1_unimod:
        integrity_failures.append("pillar1_unimodularity_hypercharges_not_verified")
    if not p1_sdw:
        integrity_failures.append("pillar1_seeley_dewitt_a0_a2_a4_not_verified")

    # Pillar 4 verification gates
    if _req_bool(p4, "wave25_all_5_sha256_and_fractions_verified", "pillar4") is not True:
        integrity_failures.append("wave25_pinned_floor_not_verified")
    if _req_bool(p4, "crosscheck_zero_local_imports_and_pass", "pillar4") is not True:
        integrity_failures.append("independent_crosscheck_not_verified")
    if _req_bool(p4, "lean_pure_init_verified", "pillar4") is not True:
        integrity_failures.append("lean_pure_init_certificate_not_verified")
    if _req_int(p4, "lean_theorem_count", "pillar4") < int(precision_gate["min_lean_theorems"]):
        integrity_failures.append("lean_theorem_count_below_minimum")
    if _req_int(p4, "lean_live_mutations_rejected", "pillar4") < int(
        precision_gate["min_lean_live_mutations_rejected"]
    ):
        integrity_failures.append("lean_live_mutations_below_minimum")
    if _req_int(p4, "lean_warnings", "pillar4") != 0:
        integrity_failures.append("lean_warnings_nonzero")
    if _req_int(p4, "lean_forbidden_tokens", "pillar4") != 0:
        integrity_failures.append("lean_forbidden_tokens_nonzero")

    # Pillar 2 phenomenology, gravitational ghost/tachyon, and CC flags
    p2_unif_mismatch = _req_bool(p2, "minimal_sm_gauge_unification_triangle_mismatch", "pillar2")
    p2_higgs_excl = _req_bool(p2, "minimal_ccm_higgs_mass_excluded_without_extra_scalar", "pillar2")
    p2_bl_obs = _req_bool(p2, "bl_spectral_symmetry_breaking_obstructed", "pillar2")
    p2_ghost = _req_bool(p2, "weyl_squared_subplanckian_ghost_or_tachyon_obstructed", "pillar2")
    p2_cc = _req_bool(p2, "quartic_cc_overshoot_and_zero_ir_screening", "pillar2")

    # Pillar 3 Lorentzian continuation, nonlocal dispersion wall, and quantization flags
    p3_lor_bsa = _req_bool(p3, "lorentzian_bosonic_spectral_action_constructed", "pillar3")
    p3_nonlocal_wall = _req_bool(p3, "nonlocal_entire_cutoff_hits_dispersion_or_tachyon_wall", "pillar3")
    p3_nonpert_qg = _req_bool(p3, "nonperturbative_lorentzian_qg_path_integral_constructed", "pillar3")

    obstruction_reasons: list[str] = []
    if p2_ghost:
        obstruction_reasons.append(
            "P2_weyl_squared_subplanckian_stelle_ghost_tachyon_and_a1c_breach"
        )
    if p2_cc:
        obstruction_reasons.append(
            "P2_quartic_cc_overshoot_and_zero_ew_qcd_latent_heat_screening"
        )
    if p3_nonlocal_wall:
        obstruction_reasons.append(
            "P3_nonlocal_entire_cutoff_bv_tachyon_exponential_dispersion_wall"
        )

    open_gaps: list[str] = []
    if p2_unif_mismatch or p2_higgs_excl or p2_bl_obs:
        open_gaps.append(
            "P2_minimal_sm_unification_higgs_or_spectral_bl_repair_required"
        )
    if not p3_lor_bsa:
        open_gaps.append("P3_no_lorentzian_bosonic_spectral_action")
    if not p3_nonpert_qg:
        open_gaps.append("P3_no_nonperturbative_lorentzian_qg_path_integral")

    if integrity_failures:
        return {
            "verdict": HOLD,
            "integrity_passed": False,
            "integrity_failures": integrity_failures,
            "obstruction_reasons": obstruction_reasons,
            "open_gaps": open_gaps,
        }

    if obstruction_reasons:
        return {
            "verdict": OBSTRUCTION,
            "integrity_passed": True,
            "integrity_failures": [],
            "obstruction_reasons": obstruction_reasons,
            "open_gaps": open_gaps,
        }

    if open_gaps:
        return {
            "verdict": HOLD,
            "integrity_passed": True,
            "integrity_failures": [],
            "obstruction_reasons": [],
            "open_gaps": open_gaps,
        }

    return {
        "verdict": CONSTRUCTIVE,
        "integrity_passed": True,
        "integrity_failures": [],
        "obstruction_reasons": [],
        "open_gaps": [],
    }
