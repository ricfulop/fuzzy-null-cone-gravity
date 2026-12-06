"""Task-0 gate tests: strict design-gate JSON and reducer logic on synthetic inputs.

These tests are frozen with the design gate. They exercise every branch of the reducer
without using any physics result.
"""
from __future__ import annotations

import copy
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verdict  # noqa: E402

B = 5.0 * math.sqrt(109.0) / 7.0


def _defect_entry(p, e, k, geometric=True, covariant=True, families=None):
    return {"P_series": p, "E_series": e, "K_series": k,
            "kms_state_geometric": geometric, "kms_covariant": covariant,
            "nonkms_families": families or {}}


def synthetic_summary() -> dict:
    pos = {"ghosts": 0, "lambda_min_rel_min": 0.0, "rank_matches_verlinde": True,
           "fmatrix_unitarity_max_dev": 1e-15}
    area_clean = {"alpha_loc": 1.0, "alpha_fit": 1.0, "subdivision_all_equal": True}
    const = _defect_entry([B, B], [2.0, 2.0], [0.0, 0.0])
    return {
        "baseline": {"b": B, "paper2_block_B9": 50.0 / 7.0, "paper2_block_B12": 36.0 / 7.0},
        "T1": {"A": dict(pos), "A_cyc": dict(pos), "B_q": dict(pos), "B_cl": dict(pos),
               "ghost_control_max_ghosts": 3},
        "T2": {"bulk_alpha_fit": 0.75, "A": dict(area_clean), "A_cyc": dict(area_clean),
               "B_q": dict(area_clean), "B_cl": dict(area_clean)},
        "T3": {name: copy.deepcopy(const) for name in ("C0", "A", "A_cyc", "B_q", "B_cl")},
        "T4": {"elasticity_max_abs_dev": 0.0, "decades_swept": 20.0,
               "ablation_all_k_solvable": True, "log10_kdS_target": 123.08,
               "lambda_free_candidates": [{"name": "x", "unique": True, "log10_k": 1.0}]},
    }


def test_gate_is_strict_json_and_frozen():
    gate = verdict.load_gate()
    assert gate["track"] == "W29-R3B"
    assert gate["frozen_before_numerical_sweeps"] is True
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    for key in ("T1_sewing_positivity", "T2_area_law", "T3_boost_defect", "T4_ir_lock"):
        assert key in gate["tests"]
    assert gate["compute"]["remote_spend_usd"] == 0
    with open(verdict.GATE_PATH, "r", encoding="utf-8") as handle:
        text = handle.read()
    for token in ("NaN", "Infinity"):
        assert token not in text


def test_gate_scope_paths():
    gate = verdict.load_gate()
    assert gate["file_scope"] == [
        "exploratory/wave29_route3b_deformed_corner_typeii1_sewing/",
        "artifacts/wave29-route3b-deformed-corner-typeii1-sewing-2026-12-06/",
    ]


def test_reducer_constant_obstruction_and_route_partial():
    out = verdict.reduce(synthetic_summary())
    assert out["baseline_reproduced"] is True
    for name in ("C0", "A", "A_cyc", "B_q", "B_cl"):
        assert out["constructions"][name]["defect"] == "CONSTANT_O1_OBSTRUCTION"
    assert out["route_verdict"] == "ROUTE_III_B_PARTIAL"
    assert out["ir_lock_verdict"] == "TAUTOLOGICAL_REENCODING"


def test_reducer_elimination_and_cures_both():
    s = synthetic_summary()
    s["T3"]["B_q"] = _defect_entry([B, 0.0], [1.0, 0.0], [1.0, 0.0])
    out = verdict.reduce(s)
    assert out["constructions"]["B_q"]["defect"] == "DEFECT_ELIMINATED"
    assert out["constructions"]["B_q"]["cures_both"] is True
    assert out["route_verdict"] == "ROUTE_III_B_CURES_BOTH"


def test_reducer_kms_break_by_family_and_by_noncovariance():
    s = synthetic_summary()
    s["T3"]["A"] = _defect_entry([B, B], [2.0, 2.0], [2.0, 2.0],
                                 families={"headroom": {"P_series": [1.0, 0.0], "E_series": [1.0, 0.0]}})
    s["T3"]["A_cyc"] = _defect_entry([0.0, 0.0], [0.0, 0.0], [0.0, 0.0], covariant=False)
    out = verdict.reduce(s)
    assert out["constructions"]["A"]["defect"] == "KMS_BREAK"
    assert out["constructions"]["A_cyc"]["defect"] == "KMS_BREAK"


def test_reducer_threshold_edges():
    s = synthetic_summary()
    edge = 0.01 * B
    s["T3"]["B_cl"] = _defect_entry([edge], [edge], [edge])
    assert verdict.reduce(s)["constructions"]["B_cl"]["defect"] == "DEFECT_ELIMINATED"
    s["T3"]["B_cl"] = _defect_entry([edge * 1.0001], [0.0], [0.0])
    assert verdict.reduce(s)["constructions"]["B_cl"]["defect"] == "CONSTANT_O1_OBSTRUCTION"


def test_reducer_area_and_positivity_labels():
    s = synthetic_summary()
    s["T2"]["A"]["subdivision_all_equal"] = False
    s["T2"]["B_cl"]["alpha_loc"] = 0.75
    s["T1"]["A_cyc"]["ghosts"] = 2
    s["T1"]["B_q"]["fmatrix_unitarity_max_dev"] = 1e-6
    out = verdict.reduce(s)
    assert out["constructions"]["A"]["area"] == "AREA_LAW_SINGLE_DIAMOND_ONLY"
    assert out["constructions"]["B_cl"]["area"] == "NO_AREA_LAW"
    assert out["constructions"]["A_cyc"]["positivity"] == "GHOSTS_OR_NONPOSITIVE"
    assert out["constructions"]["B_q"]["positivity"] == "GHOSTS_OR_NONPOSITIVE"
    assert out["constructions"]["B_cl"]["positivity"] == "POSITIVE"


def test_reducer_route_fails():
    s = synthetic_summary()
    for name in ("A", "A_cyc", "B_q", "B_cl"):
        s["T2"][name]["subdivision_all_equal"] = False
    assert verdict.reduce(s)["route_verdict"] == "ROUTE_III_B_FAILS"


def test_reducer_lock_labels():
    s = synthetic_summary()
    s["T4"]["lambda_free_candidates"] = [{"name": "y", "unique": True, "log10_k": 123.10}]
    assert verdict.reduce(s)["ir_lock_verdict"] == "NON_CIRCULAR_DERIVATION"
    s["T4"]["lambda_free_candidates"] = []
    s["T4"]["elasticity_max_abs_dev"] = 1e-3
    assert verdict.reduce(s)["ir_lock_verdict"] == "INDETERMINATE"
    s["T4"]["elasticity_max_abs_dev"] = 0.0
    s["T4"]["decades_swept"] = 10.0
    assert verdict.reduce(s)["ir_lock_verdict"] == "INDETERMINATE"


def test_reducer_rejects_bad_baseline_and_bulk_control():
    s = synthetic_summary()
    s["baseline"]["b"] = 7.46
    assert verdict.reduce(s)["route_verdict"] == "BASELINE_NOT_REPRODUCED"
    s = synthetic_summary()
    s["T2"]["bulk_alpha_fit"] = 0.8
    assert verdict.reduce(s)["route_verdict"] == "PIPELINE_CONTROL_FAILED"


def test_reducer_rejects_nonfinite_json(tmp_path):
    bad = tmp_path / "bad.json"
    with open(bad, "w", encoding="utf-8") as handle:
        handle.write('{"x": NaN}')
    try:
        verdict.load_json(bad)
    except ValueError:
        return
    raise AssertionError("NaN accepted")


def test_reducer_output_is_strict_json():
    out = verdict.reduce(synthetic_summary())
    json.dumps(out, allow_nan=False)
