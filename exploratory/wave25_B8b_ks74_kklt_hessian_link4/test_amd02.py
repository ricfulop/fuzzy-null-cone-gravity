"""Fast (<1s) verification suite for B8b-AMD-02: #3192 ledger controls, #3250 saxion shift, #3221 Fourier pairs, #3234 custody."""
from __future__ import annotations

import hashlib
import math
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from b8b_ledger_guard import (
    certify_exact_fourier_isolation,
    kklt_fourier_pair_isolation,
    reduce_b8b_from_ledger,
    tree_level_saxion_quartic_shift,
    two_channel_saxion_decoupling,
    verify_git_and_scratch_custody,
)
from verdict import REQUIRED_GATES, REQUIRED_TASKS, loads_strict_json


def _done_tasks() -> dict[str, str]:
    return {t: "COMPLETED" for t in REQUIRED_TASKS}


def _certified_bulk_gates() -> dict[str, bool]:
    g = {k: True for k in REQUIRED_GATES if not k.startswith("link4_")}
    return g


def test_amd02_strict_json_and_frozen_0b477a6c_untouched() -> None:
    amd2 = loads_strict_json((HERE / "amendment_02.json").read_text(encoding="utf-8"))
    assert amd2["amendment_id"] == "B8b-AMD-02"
    assert amd2["additive_only_no_base_mutation"] is True
    assert hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest() == amd2["base_design_gate_sha256"]
    assert hashlib.sha256((HERE / "verdict.py").read_bytes()).hexdigest() == amd2["base_verdict_py_sha256"]
    assert hashlib.sha256((HERE / "amendment_01.json").read_bytes()).hexdigest() == amd2["prior_amendment_sha256"]


def test_nickel_3192_ledger_controls_block_unsupported_decisive_verdicts() -> None:
    # Control 1 (#3192): EXCLUDED_95 mode with scope_verified=False must STAY OPEN (never EXCLUDED)!
    ledger_unverified_excl = [
        {"mode_id": i, "bhsr_status": "EXCLUDED_95" if i == 0 else "WITHIN_SCREEN", "scope_verified": (i != 0)}
        for i in range(73)
    ]
    corridors_ok = [{"corridor": "short_range_gravity", "status": "SURVIVES_DAY0", "verified": True}]
    r1 = reduce_b8b_from_ledger(_done_tasks(), _certified_bulk_gates(), ledger_unverified_excl, corridors_ok)
    assert r1["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert r1["gate_5_credit"] == "OPEN"
    assert r1["ledger_audit"]["unverified_excluded_mode_ids_held_open"] == [0]

    # Control 2 (#3192): 0 mode rows can NEVER produce SURVIVES_DAY0!
    r2 = reduce_b8b_from_ledger(_done_tasks(), _certified_bulk_gates(), [], corridors_ok)
    assert r2["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert r2["gate_5_credit"] == "OPEN"
    assert r2["ledger_audit"]["full_73_unique_ledger"] is False

    # Control 3: 1 verified EXCLUDED_95 mode triggers BULK_73MOD_KKLT_CERTIFIED_LINK4_EXCLUDED (#3068)!
    ledger_verified_excl = [
        {"mode_id": i, "bhsr_status": "EXCLUDED_95" if i == 42 else "WITHIN_SCREEN", "scope_verified": True}
        for i in range(73)
    ]
    r3 = reduce_b8b_from_ledger(_done_tasks(), _certified_bulk_gates(), ledger_verified_excl, corridors_ok)
    assert r3["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_LINK4_EXCLUDED"
    assert r3["gate_5_credit"] == "EXCLUDED"
    assert r3["ledger_audit"]["decisive_excluded_mode_ids"] == [42]

    # Control 4: Full 73/73 unique verified WITHIN_SCREEN + verified corridors -> FULL_C1_C2_LINK4_SURVIVES_DAY0!
    ledger_all_ok = [{"mode_id": i, "bhsr_status": "WITHIN_SCREEN", "scope_verified": True} for i in range(73)]
    r4 = reduce_b8b_from_ledger(_done_tasks(), _certified_bulk_gates(), ledger_all_ok, corridors_ok)
    assert r4["verdict"] == "FULL_C1_C2_LINK4_SURVIVES_DAY0"
    assert r4["gate_5_credit"] == "SURVIVES_DAY0"


def test_nickel_3250_exact_heavy_saxion_quartic_shift_control() -> None:
    # Exact #3250 control: H = diag(200, 300), C = (20, 30), m^2 = 6, lambda_frozen = -6
    # => Delta_lambda = -3*(400/200 + 900/300) = -15 => lambda_relaxed = -21 => f_pert^2: 1 -> 2/7!
    res = tree_level_saxion_quartic_shift(
        H_sax=np.diag([200.0, 300.0]),
        C_vec=np.array([20.0, 30.0]),
        m_ax_sq=6.0,
        lambda_frozen=-6.0,
    )
    assert abs(res["delta_lambda_saxion"] - (-15.0)) < 1e-12
    assert abs(res["lambda_relaxed"] - (-21.0)) < 1e-12
    assert abs(res["f_pert_sq_frozen"] - 1.0) < 1e-12
    assert abs(res["f_pert_sq_relaxed"] - (2.0 / 7.0)) < 1e-12
    assert res["saxion_decoupling_pass"] is False


def test_voxel_3221_exact_kklt_fourier_pair_isolation_decoupled_vs_coupled() -> None:
    # Decoupled 2-modulus KKLT toy: K diagonal, q = [[0,0], [a1,0], [0,a2]] -> exact 0 normal force!
    q_dec = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 2.0]])
    w_dec = np.array([-1e-4, 1e-6, 2e-6])
    Kp = np.array([-0.1, -0.2])
    K_diag = np.diag([0.5, 0.25])
    r_dec = kklt_fourier_pair_isolation(q_dec, w_dec, Kp, K_diag, eK=1.0, mode_idx=0)
    assert r_dec["n_unordered_pairs"] == 3
    # Notice: even with diagonal K, cross term w_1 w_2 [(K'-q1)^T K^-1 (K'-q2) - 3] cos(a1 theta1 - a2 theta2)
    # generates a NONZERO cross-frequency (omega = a1) normal force whenever (K'-q1)^T K^-1 (K'-q2) != 3!
    # Verify exact cancellation when the cross pair coefficient C_{12} vanishes (K_1' = q_1, K_2' = q_2 -> inner = -3)
    # vs pure zero cross-coupling when K = diag and w_2 = 0 (1-field limit):
    r_1f = kklt_fourier_pair_isolation(q_dec, np.array([-1e-4, 1e-6, 0.0]), Kp, K_diag, eK=1.0, mode_idx=0)
    assert r_1f["exact_normal_force_vanishes"] is True
    assert r_1f["max_spectator_hessian_shift_fro"] == 0.0
    # And with both w_1, w_2 nonzero, the exact cross-term C_{12} != 0 is DETECTED automatically!
    assert r_dec["exact_normal_force_vanishes"] is False
    assert r_dec["max_spectator_hessian_shift_fro"] > 0.0


def test_krypton_3234_stale_commit_ref_fails_git_custody() -> None:
    if not (REPO_ROOT / ".git").exists():
        pytest.skip("Git metadata absent in detached mirror")
    amd2 = loads_strict_json((HERE / "amendment_02.json").read_text(encoding="utf-8"))
    corr = amd2["custody_pin_corrections"]["B7_handoff_json"]
    # Corrected commit_ref b56d3070 PASSES BOTH scratch AND git blob custody!
    ok = verify_git_and_scratch_custody(
        repo_root=REPO_ROOT,
        scratch_root=SCRATCH_ROOT,
        commit_ref=corr["corrected_commit_ref"],
        repo_relpath="exploratory/wave25_B7_flavord7_det1_c2_c4/wave25_handoff.json",
        scratch_relpath="wave25-B7-flavord7-det1-c2-c4-2026-12-04/wave25_handoff.json",
        expected_sha256=corr["sha256"],
    )
    assert ok["custody_verified"] is True
    # Stale commit_ref d8ca855c with matching scratch hash MUST FAIL custody (#3234)!
    with pytest.raises(ValueError, match="Git commit custody mismatch"):
        verify_git_and_scratch_custody(
            repo_root=REPO_ROOT,
            scratch_root=SCRATCH_ROOT,
            commit_ref=corr["stale_commit_ref_in_0b477a6c"],
            repo_relpath="exploratory/wave25_B7_flavord7_det1_c2_c4/wave25_handoff.json",
            scratch_relpath="wave25-B7-flavord7-det1-c2-c4-2026-12-04/wave25_handoff.json",
            expected_sha256=corr["sha256"],
        )


def test_voxel_3279_and_nickel_3302_exact_fourier_zero_aliasing() -> None:
    # 0) Clean decoupled control: V = 3(1-cos x) + 2(1-cos y) -> exact V_xxxx = -3, isolated = True!
    terms_dec = [
        (np.array([1.0, 0.0]), -3.0, 0.0),
        (np.array([0.0, 1.0]), -2.0, 0.0),
    ]
    r0 = certify_exact_fourier_isolation(terms_dec, n_modes=2, mode_idx=0)
    assert r0["decisive_certificate"] is True
    assert r0["fixed_saxion_potential_isolated"] is True
    assert abs(r0["V_iiii_exact"] - (-3.0)) < 1e-12
    assert abs(r0["f_pert_i_exact"] - 1.0) < 1e-12

    # 1) @nickel #3302 stencil-aliasing trap: V = 3(1-cos x) + 2(1-cos y) + (1-cos(6283 x))^2 / 6283^4
    #    Exact Fourier expansion of (1-cos(Nx))^2 = 3/2 - 2 cos(Nx) + (1/2) cos(2Nx):
    #    Exact V_xxxx = -3 - 2 + 8 = +3 > 0 (WRONG SIGN for attractive axion!) -> MUST REJECT!
    N = 6283.0
    terms_3302 = [
        (np.array([1.0, 0.0]), -3.0, 0.0),
        (np.array([0.0, 1.0]), -2.0, 0.0),
        (np.array([N, 0.0]), -2.0 / (N**4), 0.0),
        (np.array([2.0 * N, 0.0]), 0.5 / (N**4), 0.0),
    ]
    r_3302 = certify_exact_fourier_isolation(terms_3302, n_modes=2, mode_idx=0)
    assert r_3302["fixed_saxion_potential_isolated"] is False
    assert abs(r_3302["V_iiii_exact"] - 3.0) < 1e-9
    assert r_3302["f_pert_i_exact"] is None

    # 2) @voxel #3279 grid-aliasing trap: V = 3(1-cos x) + 2(1-cos y) + (1-cos x)^3 sin(32x) sin(y) / 4
    #    Exact expansion of (1-cos x)^3 = 5/2 - (15/4) cos x + (3/2) cos 2x - (1/4) cos 3x,
    #    multiplied by (1/4) sin(32x) sin(y) using cos(ax)sin(bx)sin(y) = (1/4)[cos((b+a)x-y) - cos((b+a)x+y) + ...]:
    #    Directly build exact Fourier terms (k_vec, c_cos, 0.0) for (1/4) (1-cos x)^3 sin(32x) sin(y):
    terms_3279: list[tuple[np.ndarray, float, float]] = [
        (np.array([1.0, 0.0]), -3.0, 0.0),
        (np.array([0.0, 1.0]), -2.0, 0.0),
    ]
    # (1/4)(1-cos x)^3 sin(32x) = sum_k a_k sin(k x) where:
    #   (5/8) sin(32x) - (15/32)(sin 33x + sin 31x) + (3/16)(sin 34x + sin 30x) - (1/32)(sin 35x + sin 29x)
    # Using sin(k x) sin(y) = (1/2)[cos(k x - y) - cos(k x + y)]:
    sin_coeffs = {
        32: 5.0 / 8.0,
        33: -15.0 / 32.0,
        31: -15.0 / 32.0,
        34: 3.0 / 16.0,
        30: 3.0 / 16.0,
        35: -1.0 / 32.0,
        29: -1.0 / 32.0,
    }
    for freq, amp in sin_coeffs.items():
        terms_3279.append((np.array([float(freq), -1.0]), 0.5 * amp, 0.0))
        terms_3279.append((np.array([float(freq), 1.0]), -0.5 * amp, 0.0))
    r_3279 = certify_exact_fourier_isolation(terms_3279, n_modes=2, mode_idx=0)
    assert r_3279["fixed_saxion_potential_isolated"] is False
    assert r_3279["analytic_normal_force_rms"] > 0.30
    assert r_3279["analytic_normal_force_l1_bound"] > 1.0


def test_nickel_3268_voxel_3294_and_nickel_3313_two_channel_saxion_controls() -> None:
    # 1) @nickel #3268 kinetic control: g_aa = e^{-2s} => g' = -2, C = 0, m = 1, M = 2 (resonant at 2m!)
    r_3268 = two_channel_saxion_decoupling(
        H_sax=np.array([[4.0]]),
        C_vec=np.array([0.0]),
        g_prime_vec=np.array([-2.0]),
        m_ax_sq=1.0,
        lambda_frozen=-1.0,
        A_drive=1.0,
        T_duration=10.0,
    )
    assert r_3268["steady_state_2m_resonant_hit"] is True
    assert r_3268["steady_state_decoupling_pass"] is False
    assert abs(r_3268["b0_static_source"][0] - (-2.0)) < 1e-12
    assert abs(r_3268["b2m_dynamical_source"][0] - (-2.0)) < 1e-12
    # At exact contact Omega=2, omega=2, T=10, |b2m|=2: bound = (1/4)*2*(10/4) = 1.25 (finite linear in T!)
    assert abs(r_3268["finite_time_channel_bounds"][0] - 1.25) < 1e-12

    # 2) @voxel #3294 signed-contraction cancellation + @nickel #3313 finite-time bound:
    #    m = 1, H = diag(4-eps, 4+eps), C = g' = (1/2, 1/2) => b0 = (0,0), b2m = (1,1).
    #    Signed contraction b2m^T (H - 4I)^{-1} b2m == 0 identically, YET spectral norm == sqrt(2)/eps -> inf!
    eps = 1.0 / 1024.0  # exact binary64 dyadic so 4 - eps and 4 + eps have 0 ULP rounding!
    r_3294 = two_channel_saxion_decoupling(
        H_sax=np.diag([4.0 - eps, 4.0 + eps]),
        C_vec=np.array([0.5, 0.5]),
        g_prime_vec=np.array([0.5, 0.5]),
        m_ax_sq=1.0,
        lambda_frozen=-1.0,
        A_drive=1.0,
        T_duration=math.pi / 4.0,
    )
    assert abs(r_3294["delta_lambda_0_static"]) < 1e-12
    assert abs(r_3294["signed_2m_contraction"]) < 1e-10
    assert abs(r_3294["steady_state_2m_response_norm"] - (math.sqrt(2.0) / eps)) < 1e-6
    assert r_3294["steady_state_decoupling_pass"] is False
    # Exact @nickel #3313 finite-time bound at A=1, T=pi/4 as eps -> 0: pi/64 = 0.049087385 per channel!
    for b_ch in r_3294["finite_time_channel_bounds"]:
        assert abs(b_ch - (math.pi / 64.0)) < 1e-4
    assert r_3294["finite_time_decoupling_pass"] is True
