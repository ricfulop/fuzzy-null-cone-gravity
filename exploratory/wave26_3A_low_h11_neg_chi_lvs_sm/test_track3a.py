"""Comprehensive End-to-End Verification Suite for Wave 26 Track W26-3A.

Runs cleanly under:
  PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 pytest -p no:cacheprovider -W error
in both the git repository and the standalone scratch mirror.
"""

from __future__ import annotations

from decimal import Decimal
from fractions import Fraction
import hashlib
from pathlib import Path
import re
import subprocess
import types
from typing import Any

import pytest

from reproduce import (
    DETERMINISTIC_JSON_OUTPUTS,
    EXPECTED_FIGURES,
    FROZEN_TASK0_SHA256,
    HANDOFF_PATH,
    HERE,
    RESULTS_DIR,
    run_hygiene_and_figure_audit,
    sha256_file,
    verify_frozen_task0_hashes,
)
from task4_link4_day0_scoring import (
    aggregate_link4_corridors,
    classify_proton_dim6_exact,
    classify_short_range_gravity_exact,
    classify_thermal_dneff_exact,
    dark_radiation_dneff_exact,
)
from verdict import compute_verdict, load_gate, strict_json_loads


def _load_json(rel: str) -> Any:
    return strict_json_loads((HERE / rel).read_text(encoding="utf-8"))


def test_frozen_task0_immutability() -> None:
    check = verify_frozen_task0_hashes()
    assert check["all_match"] is True
    for fname, expected in FROZEN_TASK0_SHA256.items():
        assert sha256_file(HERE / fname) == expected


def test_t1_toric_orientifold_and_ks_census() -> None:
    t1 = _load_json("results/t1_toric_orientifold_census.json")
    assert t1["grade"] == "PASS_EXACT_CORPUS"
    assert t1["h11_covered"] == [2, 3, 4, 5, 6]
    assert t1["model_count"] == 18
    assert t1["all_negative_chi"] is True
    assert t1["all_smooth_involutions_verified"] is True

    # Global KS raw-|chi| ceiling across h11 in {2..6} is 540 < dP_5 floor (~550.28)
    ks = t1["ks_low_h11_census"]
    assert ks["global_min_chi_h11_2_to_6"] == -540
    assert ks["global_max_abs_chi_h11_2_to_6"] == 540
    assert ks["pairs_with_abs_chi_ge_550_in_h11_2_to_6"] == 0
    dp5_floor = t1["dp_curve_stretch_thresholds_N1"]["dP_5"][
        "abs_chi_hat_min_for_curve_vol_gt_1_N1"
    ]
    assert 550.0 < dp5_floor < 551.0
    assert ks["global_max_abs_chi_h11_2_to_6"] < dp5_floor

    # Anti-correlation across all 5 multi-involution pairs
    pairs = t1["same_cy3_tadpole_vs_chi_hat_anticorrelation"]
    assert len(pairs) == 5
    for p in pairs:
        assert Fraction(p["L_cover_low_to_high"][0]) < Fraction(p["L_cover_low_to_high"][1])
        assert Fraction(p["abs_chi_hat_low_to_high"][0]) > Fraction(p["abs_chi_hat_low_to_high"][1])


def test_t2_lvs_hessian_control_and_uplift() -> None:
    t2 = _load_json("results/t2_lvs_hessian_uplift.json")
    assert t2["grade"] == "PASS_CONTROLLED_ADS_SAXION_ONLY_OR_AXION_FLAT"
    assert t2["models_audited"] == 18
    assert t2["resolved_curve_stretch_pass_count"] == 8
    assert t2["controlled_ads_saxion_pass_count"] == 8
    assert t2["controlled_ds_full_hessian_pass_count"] == 0
    assert t2["bulk_axion_zero_mode_universal"] is True

    # Check exact negative-chi no-scale inversion and universal bulk-axion zero mode
    converged_count = 0
    for m in t2["models"]:
        ex = m.get("exact_sugra_gs01")
        if ex and ex.get("converged"):
            converged_count += 1
            assert ex["noscale_gt_3"] is True
            assert ex["noscale_exact_residual"] < 1e-100
            assert ex["bulk_axion_O1_shift_delta_V"] == 0.0
            assert ex["axion_m2_planck2"][0] == 0.0
            assert ex["k_metric_pos_def"] is True
    assert converged_count == 15

    # Check K3-fibered 6x6 Hessian lifting of fiber saxion while keeping 2 axion zero modes
    cglp = [m for m in t2["models"] if m["model_id"] == "CGLP24_4_110_antiD3"][0]
    k3_6x6 = cglp["k3_fiber_6x6_hessian_audit"]
    bare = k3_6x6["bare_lvs_no_loops"]
    lifted = k3_6x6["with_bhp_loops_and_f4"]
    assert bare["all_3_saxions_positive"] is False
    assert abs(bare["saxion_m2_L_AdS2"][0]) < 1e-12
    assert bare["zero_axion_modes_count"] == 2
    assert lifted["all_3_saxions_positive"] is True
    assert lifted["saxion_m2_L_AdS2"][0] > 0.05
    assert lifted["zero_axion_modes_count"] == 2


def test_t3_same_cy3_chiral_sm_obstruction() -> None:
    t3 = _load_json("results/t3_chiral_sm_audit.json")
    assert t3["grade"] == "OBSTRUCTED_SM_VS_STABILIZATION_CONFLICT"
    assert t3["models_audited"] == 18
    assert t3["sm_stack_standalone_pass_ids"] == ["CKMQV21_4_52_ModelI"]
    assert t3["joint_same_cy3_ads_sm_survivors"] == 0
    assert t3["joint_same_cy3_ds_sm_survivors"] == 0

    by_id = {m["model_id"]: m for m in t3["models"]}
    assert by_id["CKMQV21_4_52_ModelI"]["sm_stack_pass"] is True
    assert by_id["CKMQV21_4_52_ModelI"]["t2_controlled_ads_saxion_pass"] is False
    assert by_id["CKMQV12_AppA_4_214"]["t2_controlled_ads_saxion_pass"] is True
    assert by_id["CKMQV12_AppA_4_214"]["sm_stack_pass"] is False


def test_t4_link4_day0_scoring_and_dark_radiation() -> None:
    t4 = _load_json("results/t4_link4_day0_scoring.json")
    assert t4["grade"] == "UNRESOLVED_OR_OPEN_FAIL_CLOSED"
    assert t4["fabricated_proxy_spectrum_used"] is False
    assert t4["joint_same_cy3_ads_sm_survivors"] == 0
    assert t4["joint_same_cy3_ds_sm_survivors"] == 0

    counts = t4["summary_counts"]
    assert counts["strict_fail_closed_unresolved_or_open"] == 18
    assert counts["strict_fail_closed_survives_day0"] == 0
    assert counts["shift_symmetric_Z1_excluded_day0"] == 15
    assert counts["gate_5_open_count"] == 18

    # Verify exact dark radiation at Z=1 exceeds 0.17 even for full MSSM g*=915/4
    dn_mssm = dark_radiation_dneff_exact(Decimal(1), 2, 0, 915, 4)
    assert dn_mssm > Decimal("1.10")
    assert classify_thermal_dneff_exact(dn_mssm, dn_mssm, Decimal("0.17"))["status"] == "EXCLUDED"


def test_t4_live_parity_with_frozen_wave25_e_matrix_classifier() -> None:
    """Verify exact live parity with pinned Wave 25 E-Matrix classifier.py when inside git repo."""
    gate = load_gate()
    commit = gate["pinned_upstream_references"]["wave25_E_matrix_commit"]
    expected_sha = gate["pinned_upstream_references"]["wave25_E_matrix_classifier_sha256"]

    git_check = subprocess.run(
        ["git", "rev-parse", "--is-inside-work-tree"],
        cwd=HERE,
        capture_output=True,
        text=True,
    )
    if git_check.returncode != 0:
        pytest.skip("Standalone scratch mirror has no .git directory; pinned parity runs in repo.")

    handoff_proc = subprocess.run(
        [
            "git",
            "show",
            f"{commit}:exploratory/wave25_E_link4_inverse_filter_matrix/matrix_handoff.json",
        ],
        cwd=HERE,
        capture_output=True,
        check=True,
    )
    upstream_handoff = strict_json_loads(handoff_proc.stdout.decode("utf-8"))
    assert upstream_handoff["pinned_sha256"]["classifier.py"] == expected_sha

    show_proc = subprocess.run(
        [
            "git",
            "show",
            f"{commit}:exploratory/wave25_E_link4_inverse_filter_matrix/classifier.py",
        ],
        cwd=HERE,
        capture_output=True,
        check=True,
    )
    raw_bytes = show_proc.stdout
    assert (
        hashlib.sha256(raw_bytes).hexdigest()
        == "9d4381cbd0d4a5c673e6f18b423dcc0d09a8edb9dad7d5b177210881ca80bc4d"
    )

    mod = types.ModuleType("wave25_e_matrix_frozen_classifier")
    exec(compile(raw_bytes.decode("utf-8"), "classifier.py", "exec"), mod.__dict__)

    # 1. Proton dim-6 boundary parity
    for lo, hi in (
        (Decimal("2.39e34"), Decimal("2.3999e34")),
        (Decimal("2.4e34"), Decimal("5.0e34")),
        (Decimal("1.0e34"), Decimal("3.0e34")),
    ):
        ours = classify_proton_dim6_exact(lo, hi, Decimal("2.4e34"))
        theirs = mod.classify_proton_dim6(lo, hi, strict_decimal=True)
        assert ours["status"] == theirs["status"]

    # 2. Thermal Delta N_eff parity (including Z=1 LVS dark radiation band)
    for lo, hi in (
        (Decimal("1.108382"), Decimal("1.715001")),
        (Decimal("0.17"), Decimal("0.20")),
        (Decimal("0.05"), Decimal("0.169")),
    ):
        ours = classify_thermal_dneff_exact(lo, hi, Decimal("0.17"))
        theirs = mod.classify_thermal_dneff(lo, hi)
        assert ours["status"] == theirs["status"]

    # 3. Short-range gravity Lee 2020 2D box parity
    for a_lo, a_hi, l_lo, l_hi, matched in (
        (Decimal("1"), Decimal("1"), Decimal("1e-18"), Decimal("1e-18"), True),
        (Decimal("1"), Decimal("1"), Decimal("50"), Decimal("80"), True),
        (Decimal("1"), Decimal("1"), Decimal("38.6"), Decimal("100"), True),
        (Decimal("1"), Decimal("1"), Decimal("50"), Decimal("80"), False),
    ):
        ours = classify_short_range_gravity_exact(
            a_lo,
            a_hi,
            l_lo,
            l_hi,
            matched_single_yukawa=matched,
            harmonics_complete=matched,
            alpha_min=Decimal("1"),
            lam_open_lo_um=Decimal("38.6"),
            lam_closed_hi_um=Decimal("100"),
        )
        theirs = mod.classify_short_range_gravity(
            a_lo,
            a_hi,
            l_lo,
            l_hi,
            matched,
            mod.LEE_CONSTRUCTION_ID,
            matched,
        )
        assert ours["status"] == theirs["status"]

    # 4. Aggregate candidate parity on our actual Task 4 model evaluations
    t4 = _load_json("results/t4_link4_day0_scoring.json")
    for m in t4["models"]:
        fc = m["strict_fail_closed_evaluation"]
        c_in = {k: {"status": v["status"]} for k, v in fc["corridors"].items()}
        ours_agg = aggregate_link4_corridors(c_in, vacuum_stabilized_and_derived=False)
        theirs_agg = mod.aggregate_candidate(c_in, vacuum_stabilized_and_derived=False)
        assert ours_agg["aggregate_status"] == theirs_agg["aggregate_status"]
        assert ours_agg["gate_5_open"] == theirs_agg["gate_5_open"]

        z1 = m["shift_symmetric_Z1_benchmark_evaluation"]
        if z1 is not None:
            c_z1 = {k: {"status": v["status"]} for k, v in z1["corridors"].items()}
            ours_z1 = aggregate_link4_corridors(c_z1, vacuum_stabilized_and_derived=False)
            theirs_z1 = mod.aggregate_candidate(c_z1, vacuum_stabilized_and_derived=False)
            assert ours_z1["aggregate_status"] == theirs_z1["aggregate_status"] == "EXCLUDED_DAY0"
            assert ours_z1["gate_5_open"] is True


def test_t5_independent_crosscheck_and_pure_init_lean() -> None:
    t5a = _load_json("results/t5_independent_crosscheck.json")
    assert t5a["passed"] is True
    assert t5a["max_exact_rel_err"] <= 1e-9
    assert all(t5a["symbolic_sugra_identities"].values())

    t5b = _load_json("results/t5_lean_status.json")
    assert t5b["grade"] == "PASS"
    assert t5b["t5a_crosscheck_passed"] is True
    assert t5b["lean_passed"] is True
    assert t5b["imports_beyond_init"] == 0
    assert t5b["warning_count"] == 0
    assert t5b["has_sorry"] is False
    assert t5b["has_axiom_decl"] is False
    assert t5b["has_native_decide"] is False
    assert t5b["classical_choice_count"] == 0
    assert t5b["forbidden_axioms_found"] == []
    assert t5b["theorem_count"] == 12
    assert t5b["all_theorems_audited"] is True
    assert t5b["mutations_rejected"] == 10
    assert t5b["mutations_rejected"] >= 6


def test_t6_handoff_figures_and_hygiene() -> None:
    assert HANDOFF_PATH.exists()
    handoff = _load_json("wave26_3A_handoff.json")
    gate = load_gate()

    # Recompute verdict dynamically from handoff grades + invariants and assert exact match
    recomputed = compute_verdict(handoff["grades"], handoff["invariants"], gate)
    assert handoff["verdict"] == recomputed["verdict"] == "SCOPED_OBSTRUCTION_LOW_H11_SM_VS_LVS"
    assert handoff["link3_full_pass_claimed"] is False
    assert handoff["link4_day0_pass_claimed"] is False
    assert handoff["gate_5_credit"] == "OPEN"
    assert handoff["errors"] == []

    # Verify all artifact SHA-256 hashes in handoff match files on disk
    for rel, expected_h in handoff["artifact_sha256"].items():
        assert sha256_file(HERE / rel) == expected_h

    # Verify all 6 deterministic JSON outputs exist
    for rel in DETERMINISTIC_JSON_OUTPUTS:
        assert (HERE / rel).exists()

    # Verify figures and strict hygiene (zero banned token, zero hardcoded user-home paths, strict RFC-8259)
    hygiene = run_hygiene_and_figure_audit(include_handoff=True)
    assert hygiene["passed"] is True
    assert hygiene["banned_token_hits"] == []
    assert hygiene["hardcoded_user_path_hits"] == []
    assert hygiene["strict_rfc8259_json_errors"] == []
    for rel_fig, magic in EXPECTED_FIGURES:
        fp = HERE / rel_fig
        assert fp.exists()
        raw = fp.read_bytes()
        assert raw.startswith(magic)
        assert len(raw) > 10_000
