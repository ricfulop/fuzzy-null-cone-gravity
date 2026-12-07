"""Frozen Task-0 verdict engine for Wave 38 Track W38-B.

Implements the immutable 3-way verdict schema:
  - CONSTRUCTIVE_HORAVA_LIFSHITZ_TOE_CANDIDATE
  - HOLD_EXACT_OPEN_GAP
  - SCOPED_OBSTRUCTION_HORAVA_LIFSHITZ_SM
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

CONSTRUCTIVE = "CONSTRUCTIVE_HORAVA_LIFSHITZ_TOE_CANDIDATE"
HOLD = "HOLD_EXACT_OPEN_GAP"
OBSTRUCTION = "SCOPED_OBSTRUCTION_HORAVA_LIFSHITZ_SM"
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
      - Any governance or Pillar-4 verification breach returns HOLD_EXACT_OPEN_GAP
        with integrity_passed = False (never falsely emitting CONSTRUCTIVE or OBSTRUCTION).
      - CONSTRUCTIVE requires a ghost-free, IR-GR-recovering, UV-renormalizable
        gravity branch AND natural SM Lorentz-violation protection AND consistent
        z=3 chiral 48-Weyl SM with CC resolution AND A5 causal compatibility.
      - SCOPED_OBSTRUCTION requires full Pillar-4 integrity AND at least one
        formally verified physical obstruction across Pillars 1-3.
      - HOLD_EXACT_OPEN_GAP fires when Pillar-4 passes and no proved obstruction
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
        integrity_failures.append("single_threaded_cpu_only_required")
    if _req_bool(gov, "distinct_paper1_paper2_regulators_preserved", "governance") is not True:
        integrity_failures.append("distinct_paper1_paper2_regulators_required")
    if _req_bool(gov, "quarantine_all_non_ancestors", "governance") is not True:
        integrity_failures.append("quarantined_commit_ancestor_breach")

    if _req_bool(p4, "wave25_all_5_sha256_and_fractions_verified", "pillar4") is not True:
        integrity_failures.append("wave25_pinned_floor_not_verified")
    if _req_bool(p4, "crosscheck_zero_local_imports_and_pass", "pillar4") is not True:
        integrity_failures.append("independent_crosscheck_not_verified")
    if _req_bool(p4, "lean_pure_init_verified", "pillar4") is not True:
        integrity_failures.append("lean_pure_init_not_verified")
    if _req_int(p4, "lean_theorem_count", "pillar4") < int(precision_gate["min_lean_theorems"]):
        integrity_failures.append("lean_theorem_count_below_floor")
    if _req_int(p4, "lean_live_mutations_rejected", "pillar4") < int(
        precision_gate["min_lean_live_mutations_rejected"]
    ):
        integrity_failures.append("lean_live_mutations_below_floor")
    if _req_int(p4, "lean_warnings", "pillar4") != 0:
        integrity_failures.append("lean_nonzero_warnings")
    if _req_int(p4, "lean_forbidden_tokens", "pillar4") != 0:
        integrity_failures.append("lean_forbidden_tokens_present")

    # Validate all required pillar booleans up front (fail-closed on schema errors)
    proj_instab = _req_bool(p1, "projectable_ir_gradient_instability_all_unitary_lambda", "pillar1")
    proj_no_gr = _req_bool(p1, "projectable_gr_limit_obstructed", "pillar1")
    khron_ir_ok = _req_bool(p1, "khronometric_post_gw170817_surviving_ir_window", "pillar1")
    khron_univ_excl = _req_bool(p1, "khronometric_universal_lifshitz_scale_excluded", "pillar1")
    khron_uv_proved = _req_bool(p1, "khronometric_perturbative_uv_renormalization_proved", "pillar1")

    quad_shift_obs = _req_bool(
        p2, "quadratic_shift_percolation_obstructs_naive_scale_separation", "pillar2"
    )
    mixed_guest_obs = _req_bool(p2, "mixed_derivative_fix_triggers_uninvited_guest", "pillar2")
    sm_rg_insuff = _req_bool(p2, "sm48_perturbative_rg_insufficient_for_lv_bounds", "pillar2")
    repairs_blocked = _req_bool(
        p2, "susy_and_strong_dynamics_repairs_obstructed_or_unconstructed", "pillar2"
    )

    chiral_z3_ok = _req_bool(p3, "chiral_sm48_anomalies_preserved_at_odd_z3", "pillar3")
    z3_matter_obs = _req_bool(p3, "z3_matter_gauge_or_2loop_lv_obstructed", "pillar3")
    cc_sextic_obs = _req_bool(p3, "vacuum_energy_sextic_and_zero_cc_screening", "pillar3")
    a5_incompat = _req_bool(p3, "superluminal_z3_incompatible_with_a5_relativistic_dispersion", "pillar3")

    if integrity_failures:
        return {
            "verdict": HOLD,
            "integrity_passed": False,
            "integrity_failures": integrity_failures,
            "obstruction_reasons": [],
            "open_gaps": integrity_failures,
        }

    # Evaluate constructive branches
    projectable_viable = (not proj_instab) and (not proj_no_gr)
    khronometric_viable = khron_ir_ok and khron_uv_proved and (not khron_univ_excl)
    p1_constructive = projectable_viable or khronometric_viable

    p2_constructive = not (
        quad_shift_obs and mixed_guest_obs and sm_rg_insuff and repairs_blocked
    ) and not (quad_shift_obs and mixed_guest_obs and sm_rg_insuff)

    p3_constructive = (
        chiral_z3_ok and (not z3_matter_obs) and (not cc_sextic_obs) and (not a5_incompat)
    )

    if p1_constructive and p2_constructive and p3_constructive:
        return {
            "verdict": CONSTRUCTIVE,
            "integrity_passed": True,
            "integrity_failures": [],
            "obstruction_reasons": [],
            "open_gaps": [],
        }

    # Evaluate proved physical obstructions (distinct from mere open proof gaps)
    obstruction_reasons: list[str] = []
    if proj_instab and proj_no_gr and (khron_univ_excl or not khron_ir_ok):
        obstruction_reasons.append(
            "P1_projectable_ir_instability_and_khronometric_gw170817_ppn_crab_scale_vise"
        )
    if quad_shift_obs and mixed_guest_obs and sm_rg_insuff and repairs_blocked:
        obstruction_reasons.append(
            "P2_radiative_shift_percolation_uninvited_guest_and_sm48_speed_rg_obstruction"
        )
    if cc_sextic_obs and a5_incompat:
        obstruction_reasons.append(
            "P3_lifshitz_z3_sextic_vacuum_energy_zero_cc_screening_and_a5_superluminal_obstruction"
        )
    if z3_matter_obs and not chiral_z3_ok:
        obstruction_reasons.append("P3_z3_chiral_fermion_anomaly_and_matter_obstruction")

    open_gaps: list[str] = []
    if not khron_uv_proved:
        open_gaps.append(
            "Non-projectable khronometric z=3 gravity lacks an all-order (or complete 1-loop) perturbative renormalization and asymptotic-freedom proof across its O(10^2) couplings."
        )
    if repairs_blocked:
        open_gaps.append(
            "No ghost-free 3+1D supersymmetric Horava-Lifshitz completion (obstructed by 1109.4495 complex-khronon Ostrogradsky modes and 1106.2035 gauge collapse to z=1) or concrete strongly coupled 48-Weyl SM + gravity walking-CFT realization satisfying GW170817 (|beta| <= 1.4e-15) and SME (|Delta c_qgamma| <= 1e-23) exists."
        )
    if cc_sextic_obs:
        open_gaps.append(
            "Horava-Lifshitz z=3 offers 0.00 dex IR screening of EW (+54.67 dex) and QCD (+43.80 dex) latent heat while worsening UV vacuum divergence to sextic Lambda_UV^6 / M_*^2."
        )
    if a5_incompat:
        open_gaps.append(
            "UV superluminal dispersion omega^2 ~ k^6/M_*^4 (v_g -> infinity) lies strictly outside relativistic microcausality, Mandelstam crossing, and Wave 25 A5/L1-OPEN-03 dispersive positivity."
        )

    if obstruction_reasons:
        return {
            "verdict": OBSTRUCTION,
            "integrity_passed": True,
            "integrity_failures": [],
            "obstruction_reasons": obstruction_reasons,
            "open_gaps": open_gaps,
        }

    return {
        "verdict": HOLD,
        "integrity_passed": True,
        "integrity_failures": [],
        "obstruction_reasons": [],
        "open_gaps": open_gaps if open_gaps else ["constructive_proof_gap_open"],
    }
