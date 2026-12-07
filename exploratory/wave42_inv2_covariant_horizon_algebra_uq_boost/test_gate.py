"""Frozen Task-0 tests of the W42-INV2 reducer on synthetic summaries (no physics)."""
from __future__ import annotations

import copy
import json
import math
from pathlib import Path

import verdict as V

HERE = Path(__file__).resolve().parent
N_AREA = len(V.AREAS)


def _inv(**over):
    base = {
        "probe_op_by_rung": [7.4, 0.5, 0.1, 0.05, 0.01, 0.005, 0.001, 5e-4, 2e-4, 1e-4],
        "probe_diag_by_rung": [7.1] + [1e-4] * (N_AREA - 1),
        "eps_desc_top": 0.0,
        "delta_top": 1e-6,
        "w34b_slack_top": -7.0,
        "ir_leak_by_rung": [1e-4] * N_AREA,
        "sew_ghosts_total": 0,
        "sew_min_rel_eig": 1e-3,
        "f_orth_max_dev": 1e-15,
        "alpha_local_top": 0.996,
        "subdivision_max_dev_nats": 0.0,
        "kms_residual_max": 1e-14,
        "stationarity_residual_max": 1e-15,
        "signaling_max": 0.0,
        "scalar_stress_modular_residual_max": None,
        "k_bw_by_numeric_rung": [1e-5, 1e-5],
        "l_rms_bw_by_numeric_rung": [1e-6, 1e-6],
        "ir_floor_l_rms_by_numeric_rung": [1.5, 1.5],
        "theorem_a_identity_residual_max": 1e-13,
        "k_probe_stationary_by_rung": None,
        "k_probe_stationary_mirror_by_rung": None,
    }
    base.update(over)
    return base


def _summary(**invs):
    out = {
        "common": {"baseline_b_abs_err": 0.0, "baseline_profile_exact": True,
                   "paper2_crosscheck_max_abs": 0.0, "construction_validity_max_rel": 1e-14},
        "lean": {"errors": 0, "warnings": 0, "sorry": 0, "mutations_total": 9,
                 "mutations_killed": 9, "theorems": 20},
        "inventions": {"2A": _inv(), "2B": _inv(), "2C": _inv()},
    }
    out["inventions"].update(invs)
    return out


def _floored(**over):
    """An invention that obeys the Theorem A floor (k_bw >= l_rms >= 1)."""
    base = dict(k_bw_by_numeric_rung=[2.0, 3.0], l_rms_bw_by_numeric_rung=[1.2, 1.4],
                ir_floor_l_rms_by_numeric_rung=[1.1, 1.3])
    base.update(over)
    return _inv(**base)


def _floored_2a(**over):
    pinned = [7.4573617] * N_AREA
    base = dict(k_probe_stationary_by_rung=pinned, k_probe_stationary_mirror_by_rung=pinned,
                ir_leak_by_rung=[2.0] * N_AREA)
    base.update(over)
    return _floored(**base)


def test_design_gate_is_strict_json_and_complete():
    text = (HERE / "design_gate.json").read_text(encoding="utf-8")
    data = json.loads(text, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
    assert data["outcomes"] == [V.WALL, V.PARTIAL, V.NOGO, V.HOLD]
    assert data["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    for key in ("PROBE_BREAK", "IR_CLEAN", "SEW_OK", "AREA_OK", "KMS_EXACT", "NO_SIGNAL",
                "SCALAR_OK", "KMS_DEFECT_OK", "PARTIAL", "WALL"):
        assert key in data["flags"]
    assert data["scales"]["areas_planck"][0] == 128 and data["scales"]["areas_planck"][-1] == 65536


def test_all_constructive_gives_wall():
    res = V.reduce(_summary())
    assert res["label"] == V.WALL and res["labels"] == [V.WALL]


def test_predicted_shape_gives_partial_plus_nogo():
    s = _summary(**{"2A": _floored_2a(), "2B": _floored(), "2C": _floored(
        scalar_stress_modular_residual_max=0.0)})
    res = V.reduce(s)
    assert res["label"] == f"{V.PARTIAL} + {V.NOGO}"
    assert not res["flags"]["2A"]["PARTIAL"] and res["flags"]["2B"]["PARTIAL"]
    assert all(not f["KMS_DEFECT_OK"] for f in res["flags"].values())


def test_nogo_only():
    s = _summary(**{"2A": _floored_2a(), "2B": _floored(ir_leak_by_rung=[0.5] * N_AREA),
                    "2C": _floored(signaling_max=1e-3)})
    assert V.reduce(s)["label"] == V.NOGO


def test_nothing_fires_is_hold():
    s = _summary(**{"2A": _floored_2a(), "2B": _floored(ir_leak_by_rung=[0.5] * N_AREA),
                    "2C": _floored(signaling_max=1e-3)})
    s["lean"]["mutations_killed"] = 8
    assert V.reduce(s)["label"] == V.HOLD


def test_common_failure_is_hold():
    s = _summary()
    s["common"]["baseline_b_abs_err"] = 1e-6
    assert V.reduce(s)["label"] == V.HOLD
    s = _summary()
    s["common"]["baseline_profile_exact"] = False
    assert V.reduce(s)["label"] == V.HOLD


def test_malformed_inputs_are_hold():
    s = _summary()
    del s["inventions"]["2B"]["delta_top"]
    assert V.reduce(s)["label"] == V.HOLD
    s = _summary()
    s["inventions"]["2C"]["eps_desc_top"] = math.nan
    assert V.reduce(s)["label"] == V.HOLD
    s = _summary()
    s["inventions"]["2A"]["delta_top"] = True
    assert V.reduce(s)["label"] == V.HOLD
    s = _summary()
    s["inventions"]["2D"] = _inv()
    assert V.reduce(s)["label"] == V.HOLD
    s = _summary()
    s["inventions"]["2A"]["probe_op_by_rung"] = [0.0] * (N_AREA - 1)
    assert V.reduce(s)["label"] == V.HOLD
    assert V.reduce([1, 2])["label"] == V.HOLD


def test_probe_break_requires_monotone_tail_and_w34b_evasion():
    bumped = _inv(probe_op_by_rung=[7.4, 0.5, 0.1, 0.05, 0.01, 0.005, 1e-4, 5e-4, 2e-4, 1e-4])
    assert not V.invention_flags("2B", V._validate_invention("2B", bumped))["PROBE_BREAK"]
    inside = _inv(w34b_slack_top=0.0)
    assert not V.invention_flags("2B", V._validate_invention("2B", inside))["PROBE_BREAK"]
    clipped = _inv(eps_desc_top=4.0)
    assert not V.invention_flags("2B", V._validate_invention("2B", clipped))["PROBE_BREAK"]


def test_wall_needs_vanishing_kms_defect():
    s = _summary(**{"2B": _floored(), "2A": _floored_2a(), "2C": _floored()})
    res = V.reduce(s)
    assert res["label"] != V.WALL
    s2 = copy.deepcopy(s)
    s2["inventions"]["2B"] = _inv()
    assert V.reduce(s2)["label"] == V.WALL


def test_nogo_needs_mirror_floor_and_identity():
    s = _summary(**{"2A": _floored_2a(k_probe_stationary_mirror_by_rung=None),
                    "2B": _floored(), "2C": _floored()})
    assert V.NOGO not in V.reduce(s)["labels"]
    s = _summary(**{"2A": _floored_2a(), "2B": _floored(theorem_a_identity_residual_max=1e-3),
                    "2C": _floored()})
    assert V.NOGO not in V.reduce(s)["labels"]
    s = _summary(**{"2A": _floored_2a(), "2B": _floored(ir_floor_l_rms_by_numeric_rung=[0.9]),
                    "2C": _floored()})
    assert V.NOGO not in V.reduce(s)["labels"]


def test_frozen_files_free_of_banned_token():
    banned = (chr(111) + chr(114) + chr(120)).encode()
    for name in ("design_gate.json", "verdict.py", "test_gate.py"):
        with open(HERE / name, "rb") as handle:
            assert banned not in handle.read().lower()
