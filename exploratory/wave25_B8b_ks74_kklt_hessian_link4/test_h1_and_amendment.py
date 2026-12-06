"""Fast (<1s) verification suite for B8b-AMD-01, H1 CKM94 calibration (#3110), and all 4 C7b multi-axion traps."""
from __future__ import annotations

import hashlib
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from task_h1_calibration import check_c7b_single_field_axion_isolation, run_h1_ckm94_calibration
from verdict import loads_strict_json


def test_frozen_0b477a6c_gate_immutable_and_amd01_valid() -> None:
    gate_sha = hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest()
    verdict_sha = hashlib.sha256((HERE / "verdict.py").read_bytes()).hexdigest()
    amd = loads_strict_json((HERE / "amendment_01.json").read_text(encoding="utf-8"))
    assert gate_sha == amd["base_design_gate_sha256"] == "061b64977bff10e265fcad34f051f28ab8c4574e7d178187d7d4c784cec1fad4"
    assert verdict_sha == amd["base_verdict_py_sha256"] == "ffba3fa97aaf86107480a0b673e3b34e45fe58e331c9bbaf186f564dcda00feb"
    assert amd["additive_only_no_base_mutation"] is True
    assert amd["verdict_classes_unchanged"] is True


def test_h1_ckm94_80digit_susy_ads_pairing_calibration() -> None:
    res = run_h1_ckm94_calibration(dps=80)
    assert res["h1_calibration_pass"] is True
    pr = res["pairing_result"]
    assert pr["all_x_strictly_gt_2"] is True
    assert pr["internal_pairing_max_rel_err"] < 1e-70
    assert res["pinned_ckm94_max_rel_err"] < 1e-12
    assert res["voxel_3110_x_ref_max_abs_diff"] < 1e-4


def test_c7b_accepts_decoupled_control_and_rejects_all_four_peer_counterexamples() -> None:
    # 0) Clean decoupled control: V(x,y) = 3*(1-cos x) + 2*(1-cos y) -> MUST PASS scope_verified=True!
    def V_dec(p: np.ndarray) -> float:
        x, y = p
        return 3.0 * (1.0 - math.cos(x)) + 2.0 * (1.0 - math.cos(y))

    def g_dec(p: np.ndarray) -> np.ndarray:
        x, y = p
        return np.array([3.0 * math.sin(x), 2.0 * math.sin(y)])

    def H_dec(p: np.ndarray) -> np.ndarray:
        x, y = p
        return np.array([[3.0 * math.cos(x), 0.0], [0.0, 2.0 * math.cos(y)]])

    r0 = check_c7b_single_field_axion_isolation(V_dec, g_dec, H_dec, n_modes=2, mode_idx=0)
    assert r0["scope_verified"] is True
    assert abs(r0["f_pert_i"] - 1.0) < 1e-8

    # 1) @nickel #3080 counterexample: U(x) + U(x+y) + U(x-y) -> H=diag(3,2), V_xxxx=-3, V_xxyy=-2!
    def V_n1(p: np.ndarray) -> float:
        x, y = p
        return (1.0 - math.cos(x)) + (1.0 - math.cos(x + y)) + (1.0 - math.cos(x - y))

    def g_n1(p: np.ndarray) -> np.ndarray:
        x, y = p
        return np.array(
            [math.sin(x) + math.sin(x + y) + math.sin(x - y), math.sin(x + y) - math.sin(x - y)]
        )

    def H_n1(p: np.ndarray) -> np.ndarray:
        x, y = p
        cp, cm = math.cos(x + y), math.cos(x - y)
        return np.array([[math.cos(x) + cp + cm, cp - cm], [cp - cm, cp + cm]])

    r1 = check_c7b_single_field_axion_isolation(V_n1, g_n1, H_n1, n_modes=2, mode_idx=0)
    assert r1["scope_verified"] is False
    assert abs(r1["max_abs_V_iijk_full_block"] - 2.0) < 1e-5

    # 2) @voxel #3082 counterexample: h(x) + 2h(y) + [h(x+y)+h(x-y)]/2 -> H=diag(2,3), V_xxyy=-1!
    def V_v1(p: np.ndarray) -> float:
        x, y = p
        return (1.0 - math.cos(x)) + 2.0 * (1.0 - math.cos(y)) + 0.5 * ((1.0 - math.cos(x + y)) + (1.0 - math.cos(x - y)))

    def g_v1(p: np.ndarray) -> np.ndarray:
        x, y = p
        return np.array(
            [math.sin(x) + 0.5 * (math.sin(x + y) + math.sin(x - y)), 2.0 * math.sin(y) + 0.5 * (math.sin(x + y) - math.sin(x - y))]
        )

    def H_v1(p: np.ndarray) -> np.ndarray:
        x, y = p
        cp, cm = math.cos(x + y), math.cos(x - y)
        return np.array([[math.cos(x) + 0.5 * (cp + cm), 0.5 * (cp - cm)], [0.5 * (cp - cm), 2.0 * math.cos(y) + 0.5 * (cp + cm)]])

    r2 = check_c7b_single_field_axion_isolation(V_v1, g_v1, H_v1, n_modes=2, mode_idx=0)
    assert r2["scope_verified"] is False
    assert abs(r2["max_abs_V_iijk_full_block"] - 1.0) < 1e-5

    # 3) @voxel #3159 off-diagonal spectator block counterexample: 3h(x)+h(y)+2h(z)+h(x)sin(y)sin(z)
    #    V_xxjj == 0 AND V_xxxj == 0, YET V_xxyz == 1 -> MUST BE CAUGHT!
    def V_v2(p: np.ndarray) -> float:
        x, y, z = p
        hx = 1.0 - math.cos(x)
        return 3.0 * hx + (1.0 - math.cos(y)) + 2.0 * (1.0 - math.cos(z)) + hx * math.sin(y) * math.sin(z)

    def g_v2(p: np.ndarray) -> np.ndarray:
        x, y, z = p
        hx = 1.0 - math.cos(x)
        return np.array(
            [
                3.0 * math.sin(x) + math.sin(x) * math.sin(y) * math.sin(z),
                math.sin(y) + hx * math.cos(y) * math.sin(z),
                2.0 * math.sin(z) + hx * math.sin(y) * math.cos(z),
            ]
        )

    def H_v2(p: np.ndarray) -> np.ndarray:
        x, y, z = p
        hx, sx, cx = 1.0 - math.cos(x), math.sin(x), math.cos(x)
        sy, cy, sz, cz = math.sin(y), math.cos(y), math.sin(z), math.cos(z)
        return np.array(
            [
                [3.0 * cx + cx * sy * sz, sx * cy * sz, sx * sy * cz],
                [sx * cy * sz, cy - hx * sy * sz, hx * cy * cz],
                [sx * sy * cz, hx * cy * cz, 2.0 * cz - hx * sy * sz],
            ]
        )

    r3 = check_c7b_single_field_axion_isolation(V_v2, g_v2, H_v2, n_modes=3, mode_idx=0)
    assert r3["scope_verified"] is False
    assert abs(r3["max_abs_V_iijk_full_block"] - 1.0) < 1e-5
    assert r3["max_finite_excursion_spectator_hess_shift"] > 1.0

    # 4) @nickel #3174 zero-quartic higher-harmonic normal-force counterexample: 6U(x)+5U(y)+U(x)^2 sin(x) sin(y)
    #    ALL quartics (V_xxjj, V_xxxj, V_xxyz) == 0, YET normal force F_y(pi/2) == 1 -> MUST BE CAUGHT!
    def V_n2(p: np.ndarray) -> float:
        x, y = p
        ux = 1.0 - math.cos(x)
        return 6.0 * ux + 5.0 * (1.0 - math.cos(y)) + (ux**2) * math.sin(x) * math.sin(y)

    def g_n2(p: np.ndarray) -> np.ndarray:
        x, y = p
        ux, sx, cx = 1.0 - math.cos(x), math.sin(x), math.cos(x)
        d_fx = 2.0 * ux * sx * sx + (ux**2) * cx
        return np.array([6.0 * sx + d_fx * math.sin(y), 5.0 * math.sin(y) + (ux**2) * sx * math.cos(y)])

    def H_n2(p: np.ndarray) -> np.ndarray:
        x, y = p
        ux, sx, cx = 1.0 - math.cos(x), math.sin(x), math.cos(x)
        d_fx = 2.0 * ux * sx * sx + (ux**2) * cx
        d2_fx = 2.0 * sx**3 + 6.0 * ux * sx * cx - (ux**2) * sx
        return np.array(
            [
                [6.0 * cx + d2_fx * math.sin(y), d_fx * math.cos(y)],
                [d_fx * math.cos(y), 5.0 * math.cos(y) - (ux**2) * sx * math.sin(y)],
            ]
        )

    r4 = check_c7b_single_field_axion_isolation(V_n2, g_n2, H_n2, n_modes=2, mode_idx=0)
    assert r4["scope_verified"] is False
    assert r4["max_abs_V_iiij"] < 1e-7
    assert r4["max_abs_V_iijk_full_block"] < 1e-7
    # Exact force at x = pi/2 is 1.0 (#3174); peak on [0, pi] is 25*sqrt(5)/27 = 2.0704358 at cos(x) = -2/3
    assert abs(g_n2(np.array([math.pi / 2.0, 0.0]))[1] - 1.0) < 1e-12
    assert 2.0 < r4["max_finite_excursion_normal_force"] <= 25.0 * math.sqrt(5.0) / 27.0 + 1e-9
