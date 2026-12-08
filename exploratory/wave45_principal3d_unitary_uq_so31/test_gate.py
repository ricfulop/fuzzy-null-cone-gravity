"""Frozen Task-0 tests of the W45-PRINCIPAL3D reducer on synthetic summaries (no physics)."""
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


def _flat(value):
    return [value] * N


def _theorem_a():
    return {"identity_residual_max": 1e-14, "d_norm_by_instance": [5.0, 6.0, 7.0, 3.0],
            "l_norm_by_instance": [4.5, 5.0, 5.5, 3.0], "transverse_sq_by_single_entry": [9.0, 2.0],
            "transverse_floor_by_single_entry": [2.0, 0.5], "stationarity_max": 1e-15,
            "kms_residual_max": 1e-15, "direction_spread_max": 1e-13}


def _design(kind):
    deformed = kind == "A"
    herm = 1e-15 if deformed else 0.0
    return {
        "unitarity": {"single_herm_by_rung": _flat(herm), "two_herm_by_rung": _flat(herm),
                      "ir_boost_single_by_rung": _flat(herm), "ir_boost_two_by_rung": _flat(herm),
                      "ir_spectral_lb_by_rung": _flat(0.0), "herm_exact_zero": not deformed},
        "comm15": {"single_worst_by_rung": _decay(3.3e-7) if deformed else _flat(2e-14),
                   "two_worst_by_rung": _decay(1.2e-6) if deformed else _flat(3e-14),
                   "exact_pairs_single_by_rung": [3e-4, 1e-8] + [5e-14] * (N - 2),
                   "exact_pairs_two_by_rung": [5e-4, 2e-8] + [9e-14] * (N - 2),
                   "closed_form_single_by_rung": [1e-6, 1e-10] + [2e-16] * (N - 2),
                   "closed_form_two_by_rung": [2e-6, 2e-10] + [4e-16] * (N - 2),
                   "cutoff_dependence_by_rung": [0.0] * (N - 4) + [1e-16] * 4,
                   "asymptotic_single_rel_top": 4e-8 if deformed else 0.0,
                   "asymptotic_two_rel_top": 5e-8 if deformed else 0.0},
        "hopf": {"closure_by_rung": [1e-4, 1e-7, 1e-9] + [1e-14] * (N - 3),
                 "r_matrix_by_rung": _decay(1e-12, slope=-4.0) if deformed else _flat(0.0),
                 "qybe_by_rung": [1e-6] + [1e-15] * (N - 1),
                 "star_compat_by_rung": _flat(herm), "coassociativity_max": 1e-15,
                 "noncocommutative_min": 6e-4 if deformed else 0.0},
        "chirality": {"mirror_components_total": 0, "centrality_residual_max": 1e-14, "weyl_intertwiner_dim": 0,
                      "control_intertwiner_dim": 1, "casimir_gap_min": 1.0, "anomaly_sums_zero": True},
        "sewing": {"outgoing_ghosts_total": 0, "charged_gff_outgoing_ghosts": 0, "charged_gff_norm_rel_err": 1e-16,
                   "chain_min_rel_eig": 1e-3, "koszul_identity_residual_max": 0.0,
                   "inherited_prediction_mismatches": 0},
        "area": {"alpha_local_top": 0.9956, "subdivision_max_dev_nats": 0.0},
        "theorem_a": _theorem_a(),
    }


def _summary():
    return {
        "common": {"w44_floor_reproduction_max_abs": 0.0, "audit_charged_reproduction_max_abs": 0.0,
                   "construction_validity_max_rel": 1e-14},
        "lean": {"errors": 0, "warnings": 0, "sorry": 0, "theorems": 50, "mutations_total": 40,
                 "mutations_killed": 40, "nogo_theorems": 3},
        "uv_edge_B": {"edge_law_residual_max": 1e-15,
                      "edge_norm_by_rung": [30.0 + 10.0 * i for i in range(N)]},
        "designs": {"A": _design("A"), "B": _design("B")},
    }


def test_design_is_strict_json():
    with open(HERE / "design_gate.json", "r", encoding="utf-8") as handle:
        text = handle.read()

    def bad(token):
        raise ValueError(token)

    data = json.loads(text, parse_constant=bad)
    assert data["predictions_preregistered"]["expected_label"] == V.BREAKTHROUGH
    assert set(data["outcomes"]) == {V.BREAKTHROUGH, V.PARTIAL, V.NOGO, V.HOLD}
    assert data["baseline_commit"] == "3241bf0a5cd758179e5495d98673a57e67ecb6e3"
    assert len(data["scales"]["areas_planck"]) == 10 and data["scales"]["areas_planck"][-1] == 65536
    assert data["thresholds"]["scaling_slope_max"] <= -0.99
    for key in ("herm_abs", "comm15_top_abs", "hopf_rel", "closed_form_rel", "edge_law_rel", "cutoff_abs"):
        assert key in data["thresholds"]


def test_expected_label_on_preregistered_pattern():
    out = V.reduce(_summary())
    assert out["label"] == V.BREAKTHROUGH
    f = out["flags"]
    assert f["COMMON"] and f["LEAN_OK"] and f["CORE_A"] and f["CONTROL_B"] and f["UV_EDGE_B"]
    for key in ("SINGLE_UNITARY", "TWO_UNITARY", "COMM15_SINGLE", "COMM15_TWO", "HOPF", "DEFORMED", "CHIRAL",
                "SEW", "AREA", "THEOREM_A", "SINGLE"):
        assert f[f"{key}_A"], key
    assert not f["DEFORMED_B"] and f["HERM_EXACT_ZERO_B"] and not f["HERM_EXACT_ZERO_A"]


def test_slopes_reported():
    f = V.reduce(_summary())["flags"]
    assert abs(f["slopes_A"]["single_worst"] + 2.0) < 1e-12
    assert abs(f["slopes_A"]["r_matrix"] + 4.0) < 1e-12
    assert f["slopes_B"]["single_worst"] == 0.0


def test_alpha_one_boundary():
    s = _summary()
    s["designs"]["A"]["comm15"]["two_worst_by_rung"] = _decay(1e-4, slope=-1.0)
    assert V.reduce(s)["label"] == V.BREAKTHROUGH
    s["designs"]["A"]["comm15"]["two_worst_by_rung"] = _decay(1e-4, slope=-0.95)
    out = V.reduce(s)
    assert out["label"] == V.PARTIAL and not out["flags"]["COMM15_TWO_A"]


def test_non_monotone_tail_fails():
    s = _summary()
    series = _decay(3.3e-7)
    series[-2] = series[-1] * 0.5
    s["designs"]["A"]["comm15"]["single_worst_by_rung"] = series
    out = V.reduce(s)
    assert not out["flags"]["COMM15_SINGLE_A"] and out["label"] == V.PARTIAL


def test_partial_when_r_matrix_does_not_decay():
    s = _summary()
    s["designs"]["A"]["hopf"]["r_matrix_by_rung"] = _flat(1e-6)
    out = V.reduce(s)
    assert out["label"] == V.PARTIAL and not out["flags"]["HOPF_A"] and out["flags"]["SINGLE_A"]


def test_partial_when_two_particle_star_fails():
    s = _summary()
    s["designs"]["A"]["unitarity"]["two_herm_by_rung"] = _decay(1e-3, slope=-1.0)
    out = V.reduce(s)
    assert out["label"] == V.PARTIAL and not out["flags"]["TWO_UNITARY_A"]


def test_partial_when_only_the_control_passes():
    s = _summary()
    s["designs"]["A"]["comm15"]["single_worst_by_rung"] = _decay(1e-2, slope=-0.5)
    out = V.reduce(s)
    assert out["label"] == V.PARTIAL and out["flags"]["SINGLE_B"] and not out["flags"]["SINGLE_A"]


def test_partial_when_coproduct_is_cocommutative():
    s = _summary()
    s["designs"]["A"]["hopf"]["noncocommutative_min"] = 0.0
    out = V.reduce(s)
    assert out["label"] == V.PARTIAL and not out["flags"]["DEFORMED_A"]


def test_partial_when_control_hermiticity_is_not_exact():
    s = _summary()
    s["designs"]["B"]["unitarity"]["herm_exact_zero"] = False
    out = V.reduce(s)
    assert out["label"] == V.PARTIAL and not out["flags"]["CONTROL_B"]


def test_edge_law_and_edge_growth_gate_the_control():
    s = _summary()
    s["uv_edge_B"]["edge_law_residual_max"] = 1e-9
    assert V.reduce(s)["label"] == V.PARTIAL
    s = _summary()
    s["uv_edge_B"]["edge_norm_by_rung"] = [50.0 - i for i in range(N)]
    out = V.reduce(s)
    assert out["label"] == V.PARTIAL and not out["flags"]["UV_EDGE_B"]


def test_cutoff_dependence_gates_two_particle_series():
    s = _summary()
    s["designs"]["A"]["comm15"]["cutoff_dependence_by_rung"] = [0.0] * (N - 1) + [1e-9]
    out = V.reduce(s)
    assert out["label"] == V.PARTIAL and not out["flags"]["COMM15_TWO_A"]


def test_sewing_area_chirality_and_theorem_a_gate_design_a():
    for path, value in ((("sewing", "outgoing_ghosts_total"), 1), (("sewing", "charged_gff_outgoing_ghosts"), 1),
                        (("sewing", "inherited_prediction_mismatches"), 2), (("area", "alpha_local_top"), 0.97),
                        (("chirality", "weyl_intertwiner_dim"), 1), (("chirality", "control_intertwiner_dim"), 0),
                        (("chirality", "casimir_gap_min"), 0.1), (("chirality", "anomaly_sums_zero"), False)):
        s = _summary()
        s["designs"]["A"][path[0]][path[1]] = value
        out = V.reduce(s)
        assert out["label"] == V.PARTIAL, path
    s = _summary()
    s["designs"]["A"]["theorem_a"]["d_norm_by_instance"][0] = 4.0
    out = V.reduce(s)
    assert out["label"] == V.PARTIAL and not out["flags"]["THEOREM_A_A"]


def test_direction_spread_gated_for_control_only():
    s = _summary()
    s["designs"]["A"]["theorem_a"]["direction_spread_max"] = 1e-3
    assert V.reduce(s)["label"] == V.BREAKTHROUGH
    s = _summary()
    s["designs"]["B"]["theorem_a"]["direction_spread_max"] = 1e-3
    out = V.reduce(s)
    assert out["label"] == V.PARTIAL and not out["flags"]["THEOREM_A_B"]


def test_nogo_when_no_design_is_single_particle_unitary():
    s = _summary()
    for d in V.DESIGNS:
        s["designs"][d]["unitarity"]["single_herm_by_rung"] = _flat(0.5)
    out = V.reduce(s)
    assert out["label"] == V.NOGO and out["flags"]["NOGO_CERT"]
    s["lean"]["nogo_theorems"] = 0
    assert V.reduce(s)["label"] == V.HOLD


def test_lean_failure_blocks_every_definite_label():
    s = _summary()
    s["lean"]["mutations_killed"] = 39
    out = V.reduce(s)
    assert out["label"] == V.HOLD and not out["flags"]["LEAN_OK"]
    s = _summary()
    s["lean"]["sorry"] = 1
    assert V.reduce(s)["label"] == V.HOLD


def test_common_failure_is_hold():
    s = _summary()
    s["common"]["w44_floor_reproduction_max_abs"] = 1.0
    assert V.reduce(s)["label"] == V.HOLD
    s = _summary()
    s["common"]["audit_charged_reproduction_max_abs"] = 1.0
    assert V.reduce(s)["label"] == V.HOLD


def test_malformed_summaries_are_hold():
    base = _summary()
    cases = []
    s = copy.deepcopy(base)
    del s["designs"]["A"]["hopf"]["qybe_by_rung"]
    cases.append(s)
    s = copy.deepcopy(base)
    s["designs"]["B"]["comm15"]["two_worst_by_rung"] = s["designs"]["B"]["comm15"]["two_worst_by_rung"][:-1]
    cases.append(s)
    s = copy.deepcopy(base)
    s["designs"]["A"]["unitarity"]["single_herm_by_rung"][3] = math.nan
    cases.append(s)
    s = copy.deepcopy(base)
    s["common"]["construction_validity_max_rel"] = True
    cases.append(s)
    s = copy.deepcopy(base)
    s["designs"]["A"]["chirality"]["weyl_intertwiner_dim"] = 0.0
    cases.append(s)
    s = copy.deepcopy(base)
    s["designs"]["A"]["unitarity"]["herm_exact_zero"] = 0
    cases.append(s)
    s = copy.deepcopy(base)
    s["designs"]["A"]["theorem_a"]["l_norm_by_instance"] = [1.0]
    cases.append(s)
    s = copy.deepcopy(base)
    s["uv_edge_B"] = []
    cases.append(s)
    cases.append([])
    for case in cases:
        out = V.reduce(case)
        assert out["label"] == V.HOLD and out["reason"].startswith("malformed")


def test_zero_or_decays_semantics():
    assert V.zero_or_decays(_flat(1e-13), 1e-3, 1e-12)[0]
    assert not V.zero_or_decays(_flat(1e-6), 1e-3, 1e-12)[0]
    assert V.zero_or_decays([1.0] * (N - 1) + [0.0], 1e-3, 1e-12)[0]
    assert V.scaling_slope([1.0] * (N - 1) + [0.0]) == -math.inf
    assert V.scaling_slope([1.0] * (N - 2) + [0.0, 1e-3]) == math.inf


def test_reducer_is_deterministic_and_pure():
    s = _summary()
    snapshot = copy.deepcopy(s)
    first = V.reduce(s)
    second = V.reduce(s)
    assert first == second and s == snapshot
