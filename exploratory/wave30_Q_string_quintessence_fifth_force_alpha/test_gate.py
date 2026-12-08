"""Frozen Task-0 unit and adversarial-mutation tests for design_gate.json and verdict.py."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

import verdict

HERE = Path(__file__).resolve().parent


def _base_evidence(design: dict, *, with_survivor: bool = False) -> dict:
    families = []
    for idx, fid in enumerate(design["required_candidate_families"]):
        if with_survivor and idx == 0:
            families.append(
                {
                    "family_id": fid,
                    "pillar1_pass": True,
                    "pillar2_pass": True,
                    "pillar3_ebao_pass": True,
                    "pillar3_cosmo_pass": True,
                    "same_cy3_sm_pass": True,
                    "pillar4_link1_slice_pass": True,
                    "blocking_walls": [],
                    "status": "SURVIVOR",
                }
            )
        else:
            families.append(
                {
                    "family_id": fid,
                    "pillar1_pass": False,
                    "pillar2_pass": False,
                    "pillar3_ebao_pass": False,
                    "pillar3_cosmo_pass": False,
                    "same_cy3_sm_pass": False,
                    "pillar4_link1_slice_pass": True,
                    "blocking_walls": ["WALL_TEST_OBSTRUCTION"],
                    "status": "OBSTRUCTED",
                }
            )

    return {
        "governance": {
            "fabricated_proxy_spectrum_used": False,
            "refuted_w26_1_cited_as_valid": False,
            "remote_cloud_spend_usd": 0,
            "tracked_cloud_runs": 0,
            "single_thread_local_cpu_only": True,
        },
        "provenance": {
            "baseline_commit": design["baseline_commit"],
            "baseline_is_ancestor": True,
            "quarantine_merge_base_rcs": {c: 1 for c in design["quarantined_non_ancestors"]},
            "audited_wave25_pins_verified": True,
            "audited_wave25_pins_count": len(design["audited_wave25_pins"]),
        },
        "pillar1_slopes": {
            "completed": True,
            "asymptotic_strong_ds_verified": True,
            "fibred_cy3_metric_verified": True,
            "hyperbolic_multifield_verified": True,
            "hilltop_lifetime_verified": True,
        },
        "pillar2_fifth_force_alpha": {
            "completed": True,
            "microscope_audited": True,
            "cassini_audited": True,
            "atomic_clock_audited": True,
            "oklo_audited": True,
            "quasar_cmb_bbn_audited": True,
            "radiative_loop_and_kinetic_mixing_audited": True,
        },
        "pillar3_ebao_cosmology": {
            "completed": True,
            "precision_digits": 120,
            "direct_desi_dr2_ebao_profiled": True,
            "cpl_projection_crosschecked": True,
            "bbn_cmp_dneff_bhsr_audited": True,
            "lambda_crit_ebao_95cl_exact": 1.35,
        },
        "pillar4_link1_scoring": {
            "completed": True,
            "anchored_on_audited_wave25_only": True,
            "w26_1_used": False,
            "wave25_a5_link1_full_pass_granted": False,
            "a5_a1c_a2d_a3g_all_verified": True,
        },
        "independent_crosscheck": {
            "zero_local_imports": True,
            "all_passed": True,
            "checks_passed": 16,
            "checks_total": 16,
            "max_rel_err": 1.0e-15,
        },
        "lean_certificate": {
            "build_succeeded": True,
            "lean_version": "Lean (version 4.36.0, arm64-apple-darwin24.6.0)",
            "external_import_count": 0,
            "classical_choice_count": 0,
            "native_decide_count": 0,
            "sorry_count": 0,
            "warning_count": 0,
            "theorem_count": 18,
            "mutations_killed": 10,
            "mutations_escaped": 0,
        },
        "figures": {
            "arial_only_verified": True,
            "dpi_300_verified": True,
            "figure_count": 2,
        },
        "candidate_families": families,
        "out_of_scope_caveats": [
            "Non-perturbative strong-coupling string corners outside weak-coupling SUGRA remain logically open."
        ],
        "link_claims": {
            "link3_full_pass_claimed": False,
            "link4_day0_pass_claimed": False,
            "gate_5_credit": "OPEN",
        },
    }


def test_design_gate_strict_json_and_pins() -> None:
    design = verdict.load_strict_json(HERE / "design_gate.json")
    assert design["track_code"] == "W30-Q"
    assert design["governance"]["fabricated_proxy_spectrum_used"] is False
    assert design["governance"]["refuted_w26_1_cited_as_valid"] is False
    assert len(design["audited_wave25_pins"]) == 9
    assert set(design["verdict_enum"]) == set(verdict.VALID_VERDICTS)


def test_strict_json_rejects_nan_infinity(tmp_path: Path) -> None:
    bad = tmp_path / "bad.json"
    bad.write_text('{"x": NaN}', encoding="utf-8")
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        verdict.load_strict_json(bad)


def test_three_way_verdicts_fire() -> None:
    design = verdict.load_strict_json(HERE / "design_gate.json")

    res_obs = verdict.judge_track_w30_q(_base_evidence(design, with_survivor=False), design)
    assert res_obs["verdict"] == verdict.VERDICT_OBSTRUCTION
    assert res_obs["all_gates_ok"] is True
    assert res_obs["unified_survivor_count"] == 0

    res_surv = verdict.judge_track_w30_q(_base_evidence(design, with_survivor=True), design)
    assert res_surv["verdict"] == verdict.VERDICT_SURVIVOR
    assert res_surv["all_gates_ok"] is True
    assert res_surv["unified_survivor_count"] == 1

    ev_hold = _base_evidence(design, with_survivor=False)
    ev_hold["candidate_families"][0]["status"] = "UNRESOLVED"
    res_hold = verdict.judge_track_w30_q(ev_hold, design)
    assert res_hold["verdict"] == verdict.VERDICT_HOLD
    assert res_hold["all_gates_ok"] is False


@pytest.mark.parametrize(
    "mut_name,mutator",
    [
        ("fabricated_proxy_true", lambda e: e["governance"].__setitem__("fabricated_proxy_spectrum_used", True)),
        ("refuted_w26_1_true", lambda e: e["governance"].__setitem__("refuted_w26_1_cited_as_valid", True)),
        ("cloud_spend_nonzero", lambda e: e["governance"].__setitem__("remote_cloud_spend_usd", 1)),
        ("quarantine_ancestor_0", lambda e: e["provenance"]["quarantine_merge_base_rcs"].__setitem__("c3c4dca", 0)),
        ("w26_1_used_in_p4", lambda e: e["pillar4_link1_scoring"].__setitem__("w26_1_used", True)),
        ("a5_full_pass_overclaim", lambda e: e["pillar4_link1_scoring"].__setitem__("wave25_a5_link1_full_pass_granted", True)),
        ("lean_classical_choice", lambda e: e["lean_certificate"].__setitem__("classical_choice_count", 1)),
        ("lean_native_decide", lambda e: e["lean_certificate"].__setitem__("native_decide_count", 1)),
        ("lean_external_import", lambda e: e["lean_certificate"].__setitem__("external_import_count", 1)),
        ("lean_too_few_mutations", lambda e: e["lean_certificate"].__setitem__("mutations_killed", 5)),
        ("lean_mutation_escaped", lambda e: e["lean_certificate"].__setitem__("mutations_escaped", 1)),
        ("crosscheck_local_import", lambda e: e["independent_crosscheck"].__setitem__("zero_local_imports", False)),
        ("crosscheck_rel_err_high", lambda e: e["independent_crosscheck"].__setitem__("max_rel_err", 1.0e-6)),
        ("figures_non_arial", lambda e: e["figures"].__setitem__("arial_only_verified", False)),
        ("link4_credit_without_survivor", lambda e: e["link_claims"].__setitem__("link4_day0_pass_claimed", True)),
        ("gate5_pass_without_survivor", lambda e: e["link_claims"].__setitem__("gate_5_credit", "PASS")),
        ("missing_caveats", lambda e: e.__setitem__("out_of_scope_caveats", [])),
        ("inconsistent_survivor_with_wall", lambda e: e["candidate_families"][0].update({"status": "SURVIVOR", "blocking_walls": ["W"]})),
        ("inconsistent_obstruction_no_wall", lambda e: e["candidate_families"][0].update({"status": "OBSTRUCTED", "blocking_walls": []})),
        ("bool_masquerading_as_int", lambda e: e["lean_certificate"].__setitem__("warning_count", False)),
    ],
)
def test_adversarial_mutations_fail_closed_to_hold(mut_name: str, mutator) -> None:
    design = verdict.load_strict_json(HERE / "design_gate.json")
    ev = copy.deepcopy(_base_evidence(design, with_survivor=False))
    mutator(ev)
    res = verdict.judge_track_w30_q(ev, design)
    assert res["verdict"] == verdict.VERDICT_HOLD, f"{mut_name} should fail closed to HOLD"
    assert res["all_gates_ok"] is False
    assert len(res["failure_reasons"]) >= 1
