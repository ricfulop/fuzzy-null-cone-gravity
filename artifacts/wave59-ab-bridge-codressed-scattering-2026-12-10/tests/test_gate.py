"""Frozen Task-0 fail-closed tamper, AST zero-import hygiene, and verdict-tier tests for Wave 59 Track 2."""
from __future__ import annotations

import ast
import copy
import json
from pathlib import Path
import sys

import pytest

LANE = Path(__file__).resolve().parents[1]
REPO = LANE.parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

from verdict import (
    CLOSED,
    DESIGN,
    INVALID,
    OBSTRUCTED,
    SCOPED,
    classify,
)


def make_clean_closed_doc() -> dict:
    """Synthetic clean fixture satisfying all criteria for AB_BRIDGE_CLOSED_ASYMPTOTICALLY."""
    return {
        "schema_version": 1,
        "track": DESIGN["track"],
        "baseline_commit": DESIGN["baseline_commit"],
        "lane": DESIGN["lane"],
        "mirror": DESIGN["mirror"],
        "source_digests": dict(DESIGN["pinned_baseline_inputs"]),
        "ab1_codressed_boost_microcausality": {
            "areas_count": 6,
            "clock_ranks_count": 5,
            "grid_points_total": 30,
            "lorentz_relations_per_point": 15,
            "slab_dimension": 480,
            "sinh_taylor_vs_mpmath_max_err": 1.0e-15,
            "full_delta_omega_included": True,
            "full_vs_truncated_omega_excited_rel_diff_a23": 0.0858,
            "signed_chart_roundtrip_err": 0.0,
            "fiber_constraint_defect": 0.0,
            "adjoint_defect_max": 1.0e-15,
            "codressed_raw_area_exponent": -2.0,
            "codressed_norm_area_exponent": -1.0,
            "codressed_norm_eps_a23_k128": 1.486e-6,
            "codressed_norm_eps_a26_k512": 1.86e-7,
            "k_truncation_raw_k32": 5.0e-2,
            "k_truncation_raw_k512": 1.0e-14,
            "k_truncation_suppression_ratio": 5.0e12,
            "fixed_k_high_a_turnover_observed": False,
            "negative_q_spill_prob_shape4_j4": 0.4454,
            "signed_q_defect_shape4_j4_a23": 1.352e-6,
            "physical_q_ge0_proj_defect_shape4_j4_a23": 1.046e6,
            "full_opnorm_k64_a23": 5.250e8,
            "full_opnorm_k256_a23": 8.194e9,
            "full_opnorm_k_growth_exponent": 1.98,
            "angular_wall_l3_defect_k512_a23": 1.5e6,
            "spacelike_ideal_exact_commutator": 0.0,
            "spacelike_grav_linear_area_exponent": -1.0,
            "spacelike_grav_nonlinear_area_exponent": -2.0,
            "spacelike_grav_linear_a26_k512": 1.9e-7,
            "spacelike_k_boundary_k32": 1.0e-2,
            "spacelike_k_boundary_k512": 1.0e-14,
            "ab1_lorentz_scaling_pass": True,
            "ab1_k_separation_pass": True,
            "ab1_microcausality_decay_pass": True,
            "ab1_scope_walls_measured_pass": True,
        },
        "ab2_relational_smatrix_flat_limit": {
            "energies_count": 8,
            "impacts_count": 4,
            "ir_lv_codressed_area_exponent": -1.0,
            "ir_lv_codressed_a26_k512": 2.0e-7,
            "ir_lv_horizon_deflection_exponent": -0.92,
            "ir_lv_horizon_deflection_a26": 1.0e-5,
            "interior_vs_qge0_smatrix_defect_ratio": 1.0e11,
            "opnorm_smatrix_boost_defect_k256_a23": 8.0e9,
            "smooth_regge_slope_q2_0p25": 1.708657,
            "smooth_regge_max_slope_strip": 1.939078,
            "smooth_regge_local_max_slope": 1.95,
            "smooth_regge_pr153_diff": 1.0e-10,
            "smooth_s_unitarity_err_max": 1.0e-15,
            "smooth_s_optical_err_max": 1.0e-15,
            "smooth_elastic_norm_max": 1.0,
            "smooth_ews_proj_el_min_delay": 2.0e-4,
            "smooth_ews_ws_min_delay": 2.0e-4,
            "smooth_precursor_weight_max": 1.0e-9,
            "ab2_ir_lorentz_decay_pass": True,
            "ab2_smooth_regge_pass": True,
            "ab2_smooth_ews_causal_pass": True,
        },
        "ab3_controls_and_scope": {
            "undressed_boost_defect_a23_k128_low": 101337.88,
            "undressed_boost_defect_a23_k128_exc": 205959.07,
            "undressed_vs_codressed_suppression_factor": 1.38e11,
            "undressed_ir_lv_a26_nonvanishing": 1.33,
            "sharp_regge_local_spike_max": 6.5,
            "sharp_ews_min_delay": -1.5,
            "sharp_precursor_weight_max": 1.0e-2,
            "sharp_vs_smooth_precursor_ratio": 1.0e7,
            "ab3_undressed_control_pass": True,
            "ab3_sharp_vs_smooth_pass": True,
            "fixed_k_flat_space_limit_unobstructed": True,
            "physical_q_ge0_and_opnorm_closure_holds": True,
            "microscopic_hamiltonian_bridge_closed": True,
            "c2_and_massless_2grav_closed": True,
            "counterfactuals": {
                "F0_baseline": CLOSED,
                "F1_all_scope_closed": CLOSED,
                "F2_undressed_only": OBSTRUCTED,
                "F3_sharp_truncation_only": OBSTRUCTED,
                "F4_microcausality_nondecay": OBSTRUCTED,
                "F5_r_conflated": OBSTRUCTED,
            },
        },
        "ledger_and_verification": {
            "mass_dim_R1": 0,
            "mass_dim_R2": 0,
            "mass_dim_R3": 1,
            "mass_dim_R4": 0,
            "slope_R1": 0,
            "slope_R2": 0,
            "slope_R3": 1,
            "slope_R4": -2,
            "r1_r4_non_conflation_preserved": True,
            "boundary_open_items_tracked": True,
            "lean_version": "4.36.0",
            "lean_theorems": 26,
            "lean_mutations_killed": 26,
            "lean_axioms": 0,
            "lean_sorry": 0,
            "lean_warnings": 0,
            "lean_imports": 0,
            "lean_ground_filler": 0,
            "lean_all_parametric": True,
            "gigalean_pins": 5,
            "gigalean_declarations": 250,
            "gigalean_sorry": 0,
            "gigalean_axioms": 0,
            "gigalean_vbm_writes": 0,
            "tamper_kills": 32,
            "paid_usd": 0,
            "spark_launches": 0,
            "figures_count": 2,
            "figures_arial_only": True,
            "figures_zero_raster": True,
            "figures_300dpi": True,
            "figures_svg_present": True,
            "figures_visually_inspected": True,
        },
    }


def _mutate_path(doc: dict, path: tuple, value) -> dict:
    cloned = copy.deepcopy(doc)
    cur = cloned
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = value
    return cloned


TAMPER_MUTATIONS = [
    ("T01_bool_as_int_lean_axioms", ("ledger_and_verification", "lean_axioms"), False),
    ("T02_bool_as_int_paid_usd", ("ledger_and_verification", "paid_usd"), False),
    ("T03_bool_as_float_adj_err", ("ab1_codressed_boost_microcausality", "adjoint_defect_max"), False),
    ("T04_bool_as_float_elastic_norm", ("ab2_relational_smatrix_flat_limit", "smooth_elastic_norm_max"), True),
    ("T05_float_as_exact_int_pins", ("ledger_and_verification", "gigalean_pins"), 5.0),
    ("T06_float_as_exact_int_theorems", ("ledger_and_verification", "lean_theorems"), 26.0),
    ("T07_negative_count_tamper_kills", ("ledger_and_verification", "tamper_kills"), -1),
    ("T08_negative_error_sinh", ("ab1_codressed_boost_microcausality", "sinh_taylor_vs_mpmath_max_err"), -1e-16),
    ("T09_negative_elastic_norm", ("ab2_relational_smatrix_flat_limit", "smooth_elastic_norm_max"), -0.5),
    ("T10_unitarity_bypass_999_forged_flag", ("ab2_relational_smatrix_flat_limit", "smooth_elastic_norm_max"), 999.0),
    ("T11_undeclared_top_key", ("extra_top_key",), 1),
    ("T12_undeclared_nested_ab1", ("ab1_codressed_boost_microcausality", "injected"), True),
    ("T13_undeclared_nested_ab2", ("ab2_relational_smatrix_flat_limit", "injected"), 0),
    ("T14_undeclared_nested_ab3", ("ab3_controls_and_scope", "injected"), 0),
    ("T15_undeclared_nested_ledger", ("ledger_and_verification", "injected"), 0),
    ("T16_nonzero_lean_axioms", ("ledger_and_verification", "lean_axioms"), 1),
    ("T17_surviving_lean_mutation", ("ledger_and_verification", "lean_mutations_killed"), 25),
    ("T18_nonzero_lean_filler", ("ledger_and_verification", "lean_ground_filler"), 1),
    ("T19_too_few_gigalean_pins", ("ledger_and_verification", "gigalean_pins"), 3),
    ("T20_nonzero_vbm_writes", ("ledger_and_verification", "gigalean_vbm_writes"), 1),
    ("T21_nonzero_paid_spend", ("ledger_and_verification", "paid_usd"), 1),
    ("T22_nonzero_spark_launches", ("ledger_and_verification", "spark_launches"), 1),
    ("T23_tampered_source_digest", ("source_digests", "paper5/paper5_ncqg.tex"), "0" * 64),
    ("T24_forged_ab1_scaling_flag", ("ab1_codressed_boost_microcausality", "codressed_norm_area_exponent"), -0.2),
    ("T25_forged_ab1_micro_flag", ("ab1_codressed_boost_microcausality", "spacelike_grav_linear_area_exponent"), 0.0),
    ("T26_forged_ab1_walls_flag", ("ab1_codressed_boost_microcausality", "full_opnorm_k_growth_exponent"), 0.1),
    ("T27_forged_ab2_regge_flag", ("ab2_relational_smatrix_flat_limit", "smooth_regge_slope_q2_0p25"), 2.1),
    ("T28_forged_ab2_ews_flag", ("ab2_relational_smatrix_flat_limit", "smooth_ews_proj_el_min_delay"), -0.5),
    ("T29_forged_ab3_undressed_flag", ("ab3_controls_and_scope", "undressed_boost_defect_a23_k128_low"), 10.0),
    ("T30_forged_ab3_sharp_flag", ("ab3_controls_and_scope", "sharp_ews_min_delay"), 0.5),
    ("T31_forged_r_sep_flag", ("ledger_and_verification", "slope_R4"), 2),
    ("T32_contradictory_fixed_k_turnover", ("ab1_codressed_boost_microcausality", "fixed_k_high_a_turnover_observed"), True),
    ("T33_forged_cf_f0_mismatch", ("ab3_controls_and_scope", "counterfactuals", "F0_baseline"), SCOPED),
    ("T34_forged_cf_f2_not_obstructed", ("ab3_controls_and_scope", "counterfactuals", "F2_undressed_only"), CLOSED),
    ("T35_wrong_figure_count", ("ledger_and_verification", "figures_count"), 1),
    ("T36_too_few_tamper_kills", ("ledger_and_verification", "tamper_kills"), 24),
]

RAW_HYGIENE_TAMPERS = [
    '{"lane":"a","lane":"b"}',
    '{"x": NaN}',
    '{"x": Infinity}',
    '{"x": -Infinity}',
    '{"x": 1e999}',
    '\ufeff{"lane":"a"}',
    '{"\u00e9": 1}',
    '[1, 2, 3]',
    'not valid json',
    '{"a": 1} trailing',
]


@pytest.mark.parametrize(("label", "path", "value"), TAMPER_MUTATIONS, ids=[x[0] for x in TAMPER_MUTATIONS])
def test_fail_closed_tamper_mutations(label, path, value):
    doc = _mutate_path(make_clean_closed_doc(), path, value)
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == INVALID, f"{label} was not rejected: {res}"


@pytest.mark.parametrize("raw_bad", RAW_HYGIENE_TAMPERS)
def test_fail_closed_raw_json_hygiene(raw_bad):
    res = classify(raw_bad, repo_root=REPO)
    assert res["verdict"] == INVALID and "error" in res


def test_missing_nested_key_fails_closed():
    doc = make_clean_closed_doc()
    del doc["ledger_and_verification"]["lean_warnings"]
    assert classify(json.dumps(doc), repo_root=REPO)["verdict"] == INVALID


def test_negative_underflow_decimal_fails_closed():
    raw = json.dumps(make_clean_closed_doc()).replace(
        '"smooth_regge_slope_q2_0p25": 1.708657',
        '"smooth_regge_slope_q2_0p25": -1e-400',
        1,
    )
    assert "-1e-400" in raw
    assert classify(raw, repo_root=REPO)["verdict"] == INVALID


def test_ast_zero_import_hygiene():
    """Verify verdict.py and all independent solver modules never import reproduce.py or Wave 56/58 modules."""
    forbidden_roots = {
        "reproduce",
        "wave56_audit_x_b2_edge_mode_lorentz",
        "wave58_einstein_diamond_equivalence_relational",
        "wave58_einstein_lightbending_1loop_dispersion",
    }
    verdict_forbidden = forbidden_roots | {"numpy", "scipy", "mpmath", "sympy", "subprocess", "urllib"}

    py_files = sorted(p for p in LANE.glob("*.py") if p.name != "reproduce.py")
    assert any(p.name == "verdict.py" for p in py_files), "verdict.py missing"

    for path in py_files:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=path.name)
        banned = verdict_forbidden if path.name == "verdict.py" else forbidden_roots
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    parts = set(alias.name.split("."))
                    assert not (parts & banned), f"{path.name} imports forbidden module {alias.name}"
                    assert "reproduce" not in alias.name, f"{path.name} leaks reproduce via {alias.name}"
            elif isinstance(node, ast.ImportFrom):
                mod = node.module or ""
                parts = set(mod.split("."))
                assert not (parts & banned), f"{path.name} imports from forbidden module {mod}"
                assert "reproduce" not in mod, f"{path.name} leaks reproduce via {mod}"
                for alias in node.names:
                    assert alias.name != "reproduce", f"{path.name} imports reproduce symbol"
            elif isinstance(node, ast.Call):
                func = node.func
                fname = func.id if isinstance(func, ast.Name) else (func.attr if isinstance(func, ast.Attribute) else "")
                if fname in ("__import__", "import_module", "spec_from_file_location"):
                    for arg in node.args:
                        if isinstance(arg, ast.Constant) and isinstance(arg.value, str):
                            assert "reproduce" not in arg.value, f"{path.name} dynamically loads reproduce"


def test_verdict_tier_closed_asymptotically():
    res = classify(json.dumps(make_clean_closed_doc()), repo_root=REPO)
    assert res["verdict"] == CLOSED


def test_verdict_tier_partially_scoped():
    doc = make_clean_closed_doc()
    doc["ab1_codressed_boost_microcausality"]["fixed_k_high_a_turnover_observed"] = True
    doc["ab3_controls_and_scope"]["fixed_k_flat_space_limit_unobstructed"] = False
    doc["ab3_controls_and_scope"]["physical_q_ge0_and_opnorm_closure_holds"] = False
    doc["ab3_controls_and_scope"]["microscopic_hamiltonian_bridge_closed"] = False
    doc["ab3_controls_and_scope"]["c2_and_massless_2grav_closed"] = False
    doc["ab3_controls_and_scope"]["counterfactuals"]["F0_baseline"] = SCOPED
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == SCOPED


def test_verdict_tier_obstructed_ews_negative_delay():
    doc = make_clean_closed_doc()
    doc["ab2_relational_smatrix_flat_limit"]["smooth_ews_proj_el_min_delay"] = -0.25
    doc["ab2_relational_smatrix_flat_limit"]["ab2_smooth_ews_causal_pass"] = False
    doc["ab3_controls_and_scope"]["counterfactuals"]["F0_baseline"] = OBSTRUCTED
    doc["ab3_controls_and_scope"]["counterfactuals"]["F1_all_scope_closed"] = OBSTRUCTED
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == OBSTRUCTED


def test_verdict_tier_obstructed_microcausality_nondecay():
    doc = make_clean_closed_doc()
    doc["ab1_codressed_boost_microcausality"]["spacelike_grav_linear_area_exponent"] = 0.0
    doc["ab1_codressed_boost_microcausality"]["ab1_microcausality_decay_pass"] = False
    doc["ab3_controls_and_scope"]["counterfactuals"]["F0_baseline"] = OBSTRUCTED
    doc["ab3_controls_and_scope"]["counterfactuals"]["F1_all_scope_closed"] = OBSTRUCTED
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == OBSTRUCTED


def test_verdict_tier_obstructed_r_conflation():
    doc = make_clean_closed_doc()
    doc["ledger_and_verification"]["slope_R4"] = 1
    doc["ledger_and_verification"]["r1_r4_non_conflation_preserved"] = False
    doc["ab3_controls_and_scope"]["counterfactuals"]["F0_baseline"] = OBSTRUCTED
    doc["ab3_controls_and_scope"]["counterfactuals"]["F1_all_scope_closed"] = OBSTRUCTED
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == OBSTRUCTED
