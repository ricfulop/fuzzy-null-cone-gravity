"""Frozen Task-0 tests of the W44-LORENTZ3D reducer on synthetic summaries (no physics)."""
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


def _design():
    return {
        "hopf": {"closure_residual_max": 1e-15, "coassociativity_residual_max": 1e-15,
                 "r_matrix_residual_max": 1e-15, "qybe_residual_max": 1e-15, "star_hopf_residual": 1e-16},
        "comm15": {"gg_worst_by_rung": _decay(1.5e-6), "gf_worst_by_rung": _decay(3.7e-7),
                   "exact_commutators_max_abs": 1e-15, "closed_form_max_abs": 1e-15},
        "chirality": {"mirror_components_total": 0, "centrality_residual_max": 0.0, "weyl_intertwiner_dim": 0,
                      "casimir_gap_min": 0.75, "anomaly_sums_zero": True},
        "sewing": {"graded_ghosts_total": 0, "graded_chain_min_rel_eig": 1e-3, "koszul_identity_residual_max": 0.0},
        "area": {"alpha_local_top": 0.9956, "subdivision_max_dev_nats": 1e-10},
        "unitarity": {"posdef_by_rung": [False] * N, "certificate_by_rung": [True] * N,
                      "ir_herm_lb_by_rung": [8.0] * N},
    }


def _summary():
    return {
        "common": {"w43_ir_reproduction_max_rel": 1e-16, "inv2_qgn_closed_form_max_abs": 1e-15,
                   "construction_validity_max_rel": 1e-14},
        "lean": {"errors": 0, "warnings": 0, "sorry": 0, "theorems": 30, "mutations_total": 25,
                 "mutations_killed": 25},
        "theorem_a_3d": {"identity_residual_max": 1e-14, "d_norm_by_instance": [5.0, 6.0, 7.0, 3.0],
                         "l_norm_by_instance": [4.5, 5.0, 5.5, 3.0], "transverse_sq_by_single_rung": [9.0, 2.0],
                         "transverse_floor_by_single_rung": [2.0, 0.5], "stationarity_max": 1e-15,
                         "kms_residual_max": 1e-15, "direction_spread_max": 1e-13},
        "designs": {"A": _design(), "B": _design()},
    }


def test_design_is_strict_json():
    with open(HERE / "design_gate.json", "r", encoding="utf-8") as handle:
        text = handle.read()

    def bad(token):
        raise ValueError(token)

    data = json.loads(text, parse_constant=bad)
    assert data["predictions_preregistered"]["expected_label"] == V.NOGO
    assert set(data["outcomes"]) == {V.BREAKTHROUGH, V.PARTIAL, V.NOGO, V.HOLD}
    assert set(data["thresholds"]) >= {"comm15_top_abs", "ir_herm_top_abs", "posdef_margin_min", "star_hopf_abs"}


def test_expected_label_on_preregistered_pattern():
    out = V.reduce(_summary())
    assert out["label"] == V.NOGO
    f = out["flags"]
    for d in V.DESIGNS:
        assert f[f"CONSTRUCTIVE_{d}"] and not f[f"UV_UNITARY_{d}"] and not f[f"IR_UNITARY_{d}"]
        assert f[f"NOGO_CERT_{d}"]
    assert f["NOGO_EXACT"] and f["LEAN_OK"] and f["THEOREM_A_3D_OK"]


def test_slopes_reported():
    f = V.reduce(_summary())["flags"]
    assert abs(f["slopes_A"]["gg"] + 2.0) < 1e-12
    assert f["slopes_B"]["ir_herm_lb"] == 0.0


def test_partial_when_one_design_is_ir_unitary():
    s = _summary()
    s["designs"]["B"]["unitarity"]["ir_herm_lb_by_rung"] = _decay(1e-4, slope=-1.0)
    out = V.reduce(s)
    assert out["label"] == V.PARTIAL
    assert out["flags"]["IR_UNITARY_B"] and not out["flags"]["IR_UNITARY_A"]


def test_partial_needs_exact_nogo():
    s = _summary()
    s["designs"]["B"]["unitarity"]["ir_herm_lb_by_rung"] = _decay(1e-4, slope=-1.0)
    s["lean"]["mutations_killed"] = 24
    out = V.reduce(s)
    assert out["label"] == V.HOLD
    assert not out["flags"]["NOGO_EXACT"]


def test_partial_needs_constructive_design():
    s = _summary()
    s["designs"]["B"]["unitarity"]["ir_herm_lb_by_rung"] = _decay(1e-4, slope=-1.0)
    s["designs"]["B"]["chirality"]["mirror_components_total"] = 2
    out = V.reduce(s)
    assert out["label"] == V.NOGO
    assert not out["flags"]["CONSTRUCTIVE_B"]


def test_breakthrough_when_uv_and_ir_unitary():
    s = _summary()
    s["designs"]["A"]["unitarity"] = {"posdef_by_rung": [True] * N, "certificate_by_rung": [False] * N,
                                      "ir_herm_lb_by_rung": _decay(1e-5, slope=-2.0)}
    out = V.reduce(s)
    assert out["label"] == V.BREAKTHROUGH
    assert not out["flags"]["NOGO_EXACT"]


def test_breakthrough_needs_theorem_a():
    s = _summary()
    s["designs"]["A"]["unitarity"] = {"posdef_by_rung": [True] * N, "certificate_by_rung": [False] * N,
                                      "ir_herm_lb_by_rung": _decay(1e-5, slope=-2.0)}
    s["theorem_a_3d"]["d_norm_by_instance"] = [5.0, 6.0, 5.0, 3.0]          # D below L in one instance
    out = V.reduce(s)
    assert not out["flags"]["THEOREM_A_3D_OK"]
    assert out["label"] == V.HOLD


def test_uv_requires_every_rung():
    s = _summary()
    s["designs"]["A"]["unitarity"]["posdef_by_rung"] = [True] * (N - 1) + [False]
    s["designs"]["A"]["unitarity"]["ir_herm_lb_by_rung"] = _decay(1e-5)
    out = V.reduce(s)
    assert not out["flags"]["UV_UNITARY_A"] and not out["flags"]["NOGO_CERT_A"]
    assert out["label"] == V.HOLD


def test_nogo_needs_both_designs_and_lean():
    s = _summary()
    s["designs"]["B"]["unitarity"]["certificate_by_rung"][4] = False
    out = V.reduce(s)
    assert not out["flags"]["NOGO_CERT_B"] and out["label"] == V.HOLD
    s = _summary()
    s["lean"]["warnings"] = 1
    assert V.reduce(s)["label"] == V.HOLD
    s = _summary()
    s["lean"]["mutations_total"] = 0
    s["lean"]["mutations_killed"] = 0
    assert V.reduce(s)["label"] == V.HOLD


def test_scaling_slope_rules():
    s = _summary()
    s["designs"]["A"]["comm15"]["gf_worst_by_rung"] = _decay(3.7e-7, slope=-0.5)    # too slow
    assert not V.reduce(s)["flags"]["COMM15_A"]
    s["designs"]["A"]["comm15"]["gf_worst_by_rung"] = _decay(3.7e-7, slope=-1.0)    # O(1/A) passes
    assert V.reduce(s)["flags"]["COMM15_A"]
    vals = _decay(1e-4)
    vals[-2] = vals[-3] * 2.0                                                   # non-monotone tail
    s["designs"]["A"]["comm15"]["gg_worst_by_rung"] = vals
    assert not V.reduce(s)["flags"]["COMM15_A"]
    s = _summary()
    s["designs"]["B"]["comm15"]["gg_worst_by_rung"] = _decay(2e-3)              # top above 1e-3
    assert not V.reduce(s)["flags"]["COMM15_B"]
    s = _summary()
    s["designs"]["B"]["comm15"]["exact_commutators_max_abs"] = 1e-9
    assert not V.reduce(s)["flags"]["COMM15_B"]
    assert V.scaling_slope([1.0] * (N - 1) + [0.0]) == -math.inf
    assert V.scaling_slope([1.0] * (N - 2) + [0.0, 1.0]) == math.inf


def test_ir_unitarity_rule():
    s = _summary()
    s["designs"]["A"]["unitarity"]["ir_herm_lb_by_rung"] = _decay(2e-3, slope=-1.0)   # decays but top too big
    assert not V.reduce(s)["flags"]["IR_UNITARY_A"]
    s["designs"]["A"]["unitarity"]["ir_herm_lb_by_rung"] = [0.0] * N                   # exactly Hermitian
    assert V.reduce(s)["flags"]["IR_UNITARY_A"]


def test_theorem_a_rules():
    for key, val in (("identity_residual_max", 1e-6), ("stationarity_max", 1e-8), ("kms_residual_max", 1e-8),
                     ("direction_spread_max", 1e-6), ("transverse_sq_by_single_rung", [1.9, 2.0])):
        s = _summary()
        s["theorem_a_3d"][key] = val
        out = V.reduce(s)
        assert not out["flags"]["THEOREM_A_3D_OK"], key
        assert not out["flags"]["CONSTRUCTIVE_A"] and not out["flags"]["CONSTRUCTIVE_B"]
        assert out["label"] == V.NOGO


def test_chirality_rules():
    for key, val in (("mirror_components_total", 1), ("weyl_intertwiner_dim", 1), ("casimir_gap_min", 0.4),
                     ("anomaly_sums_zero", False), ("centrality_residual_max", 1e-9)):
        s = _summary()
        s["designs"]["A"]["chirality"][key] = val
        f = V.reduce(s)["flags"]
        assert not f["CHIRAL_A"] and f["CHIRAL_B"], key


def test_hopf_sewing_and_area_rules():
    for block, key, val, flag in (("hopf", "closure_residual_max", 1e-8, "HOPF6"),
                                  ("hopf", "coassociativity_residual_max", 1e-8, "HOPF6"),
                                  ("hopf", "r_matrix_residual_max", 1e-8, "HOPF6"),
                                  ("hopf", "qybe_residual_max", 1e-8, "HOPF6"),
                                  ("hopf", "star_hopf_residual", 1e-6, "HOPF6"),
                                  ("sewing", "graded_ghosts_total", 1, "SEW"),
                                  ("sewing", "graded_chain_min_rel_eig", -1e-9, "SEW"),
                                  ("sewing", "koszul_identity_residual_max", 1e-9, "SEW"),
                                  ("area", "alpha_local_top", 0.98, "AREA"),
                                  ("area", "subdivision_max_dev_nats", 1e-6, "AREA")):
        s = _summary()
        s["designs"]["B"][block][key] = val
        f = V.reduce(s)["flags"]
        assert not f[f"{flag}_B"] and f[f"{flag}_A"], (block, key)
        assert not f["CONSTRUCTIVE_B"]


def test_common_failure_holds():
    for key in ("w43_ir_reproduction_max_rel", "inv2_qgn_closed_form_max_abs", "construction_validity_max_rel"):
        s = _summary()
        s["common"][key] = 1e-6
        out = V.reduce(s)
        assert out["label"] == V.HOLD and out["reason"] == "common checks failed"


def test_malformed_inputs_hold():
    for mutate in (
        lambda s: s["designs"].pop("B"),
        lambda s: s["designs"]["A"]["unitarity"].__setitem__("posdef_by_rung", [0] * N),
        lambda s: s["designs"]["A"]["unitarity"].__setitem__("ir_herm_lb_by_rung", [8.0] * (N - 1)),
        lambda s: s["designs"]["B"]["comm15"].__setitem__("gg_worst_by_rung", [float("nan")] * N),
        lambda s: s["designs"]["B"]["chirality"].__setitem__("mirror_components_total", 0.0),
        lambda s: s["designs"]["B"]["chirality"].__setitem__("anomaly_sums_zero", 1),
        lambda s: s["common"].__setitem__("construction_validity_max_rel", float("inf")),
        lambda s: s["lean"].__setitem__("errors", False),
        lambda s: s["theorem_a_3d"].__setitem__("l_norm_by_instance", [1.0]),
        lambda s: s["theorem_a_3d"].__setitem__("transverse_floor_by_single_rung", []),
        lambda s: s.__setitem__("designs", []),
        lambda s: s["designs"]["A"].pop("sewing"),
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
