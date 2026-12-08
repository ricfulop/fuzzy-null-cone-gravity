"""Frozen Task-0 tests of the W43-FUSION-B reducer on synthetic summaries (no physics)."""
from __future__ import annotations

import copy
import json
import math
from pathlib import Path

import verdict as V

HERE = Path(__file__).resolve().parent
N = V.N_AREA


def _decay(top, slope=-2.0):
    return [top * (a / V.AREAS[-1]) ** slope for a in V.AREAS]


def _summary():
    return {
        "common": {"inv2_probe_closed_form_max_abs": 1e-16, "construction_validity_max_rel": 1e-14,
                   "inv3_euclidean_root_abs_err": 1e-12},
        "lean": {"errors": 0, "warnings": 0, "sorry": 0, "theorems": 20, "mutations_total": 12,
                 "mutations_killed": 12},
        "b1": {
            "hopf": {"probe_defect_by_rung": _decay(3e-6), "ir_defect_by_rung": _decay(4e-7),
                     "closure_residual_max": 1e-15, "coassociativity_residual_max": 1e-15,
                     "full_hopf_indefinite_by_rung": [True] * N},
            "sewing": {"graded_ghosts_total": 0, "graded_chain_min_rel_eig": -1e-16,
                       "mixed_graded_ghosts_total": 0, "f_orth_max_dev": 1e-13,
                       "koszul_identity_residual_max": 0.0},
            "area": {"alpha_local_top": 0.996, "subdivision_max_dev_nats": 1e-10},
            "theorem_a": {"identity_residual_max": 1e-14, "k_bw_by_rung": [5.0, 6.0, 7.0],
                          "l_rms_by_rung": [4.5, 5.0, 5.5], "floor_by_rung": [4.0, 4.0, 2.5],
                          "stationarity_max": 1e-15, "kms_residual_max": 1e-15},
        },
        "b2": {"ghost_count_by_rung": [16 * 2 ** i for i in range(N)],
               "n_levels_by_rung": [16 * 2 ** i for i in range(N)],
               "max_ghost_residue": -1e-9, "residue_sum_rule_rel_max": 1e-13,
               "ir_log_slope_ratio_top": 0.997, "weight_above_edge": 0.0,
               "angular_channel_weight_dev_max": 1e-15},
    }


def test_design_is_strict_json():
    with open(HERE / "design_gate.json", "r", encoding="utf-8") as handle:
        text = handle.read()

    def bad(token):
        raise ValueError(token)

    data = json.loads(text, parse_constant=bad)
    assert data["predictions_preregistered"]["expected_label"] == "PARTIAL_HOPF_ONLY + OBSTRUCTED_EXACT_NOGO"
    assert set(data["outcomes"]) == {V.FUSION, V.PARTIAL, V.NOGO, V.HOLD}


def test_expected_label_on_preregistered_pattern():
    out = V.reduce(_summary())
    assert out["label"] == "PARTIAL_HOPF_ONLY + OBSTRUCTED_EXACT_NOGO"
    assert out["flags"]["B1_PASS"] and not out["flags"]["B2_PASS"]
    assert out["flags"]["O1_B2_INTERLACING"] and out["flags"]["O2_B1_FULL_HOPF"]
    assert abs(out["flags"]["slopes"]["probe"] + 2.0) < 1e-12


def test_fusion_when_b2_has_no_ghosts():
    s = _summary()
    s["b2"]["ghost_count_by_rung"] = [0] * N
    s["b2"]["max_ghost_residue"] = 0.0
    out = V.reduce(s)
    assert out["label"] == V.FUSION
    assert out["labels"] == [V.FUSION]


def test_b2_needs_every_rung_ghost_free_and_ir_log():
    s = _summary()
    s["b2"]["ghost_count_by_rung"] = [0] * (N - 1) + [1]
    assert not V.reduce(s)["flags"]["B2_PASS"]
    s = _summary()
    s["b2"]["ghost_count_by_rung"] = [0] * N
    s["b2"]["ir_log_slope_ratio_top"] = 1.03
    assert not V.reduce(s)["flags"]["B2_PASS"]
    s["b2"]["ir_log_slope_ratio_top"] = 1.0
    s["b2"]["weight_above_edge"] = 1e-30
    assert not V.reduce(s)["flags"]["B2_PASS"]


def test_partial_only_when_no_exact_obstruction():
    s = _summary()
    s["b2"]["n_levels_by_rung"][3] += 1          # interlacing count mismatch: O1 off
    s["b1"]["hopf"]["full_hopf_indefinite_by_rung"][0] = False   # O2 off
    out = V.reduce(s)
    assert out["label"] == V.PARTIAL


def test_nogo_needs_lean():
    s = _summary()
    s["lean"]["mutations_killed"] = 11
    out = V.reduce(s)
    assert out["label"] == V.PARTIAL
    assert not out["flags"]["NOGO_EXACT"]


def test_nogo_alone_when_b1_fails():
    s = _summary()
    s["b1"]["hopf"]["probe_defect_by_rung"] = [7.0] * N          # O(1) break
    out = V.reduce(s)
    assert out["label"] == V.NOGO
    assert not out["flags"]["B1_HOPF_SCALING"]


def test_scaling_slope_rules():
    s = _summary()
    s["b1"]["hopf"]["ir_defect_by_rung"] = _decay(4e-7, slope=-0.5)   # too slow
    assert not V.reduce(s)["flags"]["B1_HOPF_SCALING"]
    s["b1"]["hopf"]["ir_defect_by_rung"] = _decay(4e-7, slope=-1.0)   # O(1/A) passes
    assert V.reduce(s)["flags"]["B1_HOPF_SCALING"]
    vals = _decay(1e-4)
    vals[-2] = vals[-3] * 2.0                                         # non-monotone tail
    s["b1"]["hopf"]["ir_defect_by_rung"] = vals
    assert not V.reduce(s)["flags"]["B1_HOPF_SCALING"]
    assert V.scaling_slope([1.0] * (N - 1) + [0.0]) == -math.inf
    assert V.scaling_slope([1.0] * (N - 2) + [0.0, 1.0]) == math.inf


def test_theorem_a_floor_violation_fails_b1():
    s = _summary()
    s["b1"]["theorem_a"]["l_rms_by_rung"] = [4.5, 5.0, 2.0]          # below helicity floor 2.5
    out = V.reduce(s)
    assert not out["flags"]["B1_THEOREM_A_OK"]
    assert out["label"] == V.NOGO
    s = _summary()
    s["b1"]["theorem_a"]["k_bw_by_rung"] = [5.0, 6.0, 5.0]            # k_bw < l_rms
    assert not V.reduce(s)["flags"]["B1_THEOREM_A_OK"]


def test_sewing_and_area_rules():
    s = _summary()
    s["b1"]["sewing"]["graded_ghosts_total"] = 1
    assert not V.reduce(s)["flags"]["B1_SEW_OK"]
    s = _summary()
    s["b1"]["sewing"]["koszul_identity_residual_max"] = 1e-9
    assert not V.reduce(s)["flags"]["B1_SEW_OK"]
    s = _summary()
    s["b1"]["area"]["alpha_local_top"] = 0.98
    assert not V.reduce(s)["flags"]["B1_AREA_OK"]


def test_common_failure_holds():
    s = _summary()
    s["common"]["inv3_euclidean_root_abs_err"] = 1e-6
    out = V.reduce(s)
    assert out["label"] == V.HOLD and out["reason"] == "common checks failed"


def test_malformed_inputs_hold():
    for mutate in (
        lambda s: s["b2"].pop("ghost_count_by_rung"),
        lambda s: s["b2"].__setitem__("ghost_count_by_rung", [1.5] * N),
        lambda s: s["b2"].__setitem__("ghost_count_by_rung", [True] * N),
        lambda s: s["b1"]["hopf"].__setitem__("probe_defect_by_rung", [1e-3] * (N - 1)),
        lambda s: s["b1"]["hopf"].__setitem__("full_hopf_indefinite_by_rung", [1] * N),
        lambda s: s["common"].__setitem__("construction_validity_max_rel", float("nan")),
        lambda s: s["lean"].__setitem__("errors", 0.0),
        lambda s: s["b1"]["theorem_a"].__setitem__("floor_by_rung", [1.0]),
        lambda s: s.__setitem__("b1", []),
    ):
        s = _summary()
        mutate(s)
        out = V.reduce(s)
        assert out["label"] == V.HOLD, out
        assert out["reason"].startswith("malformed")


def test_reduce_does_not_mutate_input():
    s = _summary()
    before = copy.deepcopy(s)
    V.reduce(s)
    assert s == before


def test_o1_requires_negative_residues_and_sum_rule():
    s = _summary()
    s["b2"]["max_ghost_residue"] = 0.0
    assert not V.reduce(s)["flags"]["O1_B2_INTERLACING"]
    s = _summary()
    s["b2"]["residue_sum_rule_rel_max"] = 1e-6
    assert not V.reduce(s)["flags"]["O1_B2_INTERLACING"]
