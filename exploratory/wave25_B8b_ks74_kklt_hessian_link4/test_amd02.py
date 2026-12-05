"""Fast (<2s) verification suite for B8b-AMD-02 & B8b-AMD-03: #3192/#3341/#3351/#3391 bound ledger + live 7887dd4 replay, #3221/#3279/#3302/#3379 whitened exact Fourier isolation, #3250/#3268/#3294/#3313/#3328/#3393 2-channel & growing saxion controls, and #3234 custody."""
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
    REQUIRED_NON_AXION_CORRIDORS,
    certify_exact_fourier_isolation,
    exponential_envelope_I_J,
    growing_drive_saxion_bound,
    kklt_fourier_pair_isolation,
    reduce_b8b_from_ledger,
    tree_level_saxion_quartic_shift,
    two_channel_saxion_decoupling,
    verify_git_and_scratch_custody,
)
from verdict import REQUIRED_GATES, REQUIRED_TASKS, loads_strict_json

TEST_CANDIDATE_ID = "KS_74_4_04_R11_TEST_CONTROL"
TEST_SOLUTION_SHA = "a" * 64
TEST_EVIDENCE_SHA = "b" * 64


def _done_tasks() -> dict[str, str]:
    return {t: "COMPLETED" for t in REQUIRED_TASKS}


def _certified_bulk_gates() -> dict[str, bool]:
    return {k: True for k in REQUIRED_GATES if not k.startswith("link4_")}


def _valid_scope_evidence(*, decisive: bool = True) -> dict[str, bool]:
    return {
        "decisive_certificate": decisive,
        "fixed_saxion_potential_isolated": True,
        "whitened_spectator_positivity_pass": True,
        "saxion_decoupling_pass": True,
    }


def _bound_mode_row(
    mid: int,
    *,
    m_a_eV: float | list[float] = 1e-22,
    f_pert_GeV: float | list[float] = 1e16,
    bhsr_status: str = "WITHIN_SCREEN",
    scope_verified: bool = True,
    decisive: bool = True,
    candidate_id: str = TEST_CANDIDATE_ID,
    solution_sha256: str = TEST_SOLUTION_SHA,
) -> dict[str, object]:
    return {
        "mode_id": mid,
        "candidate_id": candidate_id,
        "solution_sha256": solution_sha256,
        "m_a_eV": m_a_eV,
        "f_pert_GeV": f_pert_GeV,
        "bhsr_status": bhsr_status,
        "scope_verified": scope_verified,
        "scope_evidence": _valid_scope_evidence(decisive=decisive),
    }


def _bound_corridors_all_survive(
    *,
    candidate_id: str = TEST_CANDIDATE_ID,
    solution_sha256: str = TEST_SOLUTION_SHA,
) -> list[dict[str, object]]:
    return [
        {
            "corridor_id": cid,
            "candidate_id": candidate_id,
            "solution_sha256": solution_sha256,
            "evidence_sha256": TEST_EVIDENCE_SHA,
            "status": "SURVIVES_DAY0",
            "verified": True,
        }
        for cid in sorted(REQUIRED_NON_AXION_CORRIDORS)
    ]


def test_amd02_amd03_strict_json_and_frozen_0b477a6c_untouched() -> None:
    amd2 = loads_strict_json((HERE / "amendment_02.json").read_text(encoding="utf-8"))
    assert amd2["amendment_id"] == "B8b-AMD-02"
    assert amd2["additive_only_no_base_mutation"] is True
    gate_sha = hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest()
    verdict_sha = hashlib.sha256((HERE / "verdict.py").read_bytes()).hexdigest()
    amd1_sha = hashlib.sha256((HERE / "amendment_01.json").read_bytes()).hexdigest()
    amd2_sha = hashlib.sha256((HERE / "amendment_02.json").read_bytes()).hexdigest()
    assert gate_sha == amd2["base_design_gate_sha256"]
    assert verdict_sha == amd2["base_verdict_py_sha256"]
    assert amd1_sha == amd2["prior_amendment_sha256"]

    amd3 = loads_strict_json((HERE / "amendment_03.json").read_text(encoding="utf-8"))
    assert amd3["amendment_id"] == "B8b-AMD-03"
    assert amd3["additive_only_no_base_mutation"] is True
    assert gate_sha == amd3["base_design_gate_sha256"]
    assert verdict_sha == amd3["base_verdict_py_sha256"]
    assert amd1_sha == amd3["prior_amendment_01_sha256"]
    assert amd2_sha == amd3["prior_amendment_02_sha256"]


def test_nickel_3192_3341_voxel_3351_swift_voxel_3391_bound_ledger_controls() -> None:
    corridors_ok = _bound_corridors_all_survive()

    # Control 1 (#3192): Bound EXCLUDED_95 mode with scope_verified=False MUST STAY OPEN!
    ledger_unverified_excl = [
        _bound_mode_row(
            i,
            m_a_eV=1e-12 if i == 0 else 1e-22,
            f_pert_GeV=1e16,
            bhsr_status="EXCLUDED_95" if i == 0 else "WITHIN_SCREEN",
            scope_verified=(i != 0),
        )
        for i in range(73)
    ]
    r1 = reduce_b8b_from_ledger(
        _done_tasks(),
        _certified_bulk_gates(),
        ledger_unverified_excl,
        corridors_ok,
        candidate_id=TEST_CANDIDATE_ID,
        solution_sha256=TEST_SOLUTION_SHA,
    )
    assert r1["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert r1["gate_5_credit"] == "OPEN"
    assert r1["ledger_audit"]["unverified_excluded_mode_ids_held_open"] == [0]

    # Control 2 (#3192): 0 mode rows can NEVER produce SURVIVES_DAY0!
    r2 = reduce_b8b_from_ledger(
        _done_tasks(),
        _certified_bulk_gates(),
        [],
        corridors_ok,
        candidate_id=TEST_CANDIDATE_ID,
        solution_sha256=TEST_SOLUTION_SHA,
    )
    assert r2["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert r2["gate_5_credit"] == "OPEN"
    assert r2["ledger_audit"]["full_73_unique_ledger"] is False

    # Control 3 (#3341 Attack 1): 1 unbound mode row carrying only mode_id/scope_verified/bhsr_status MUST NOT exclude!
    r_3341_1 = reduce_b8b_from_ledger(
        _done_tasks(),
        _certified_bulk_gates(),
        [{"mode_id": 0, "scope_verified": True, "bhsr_status": "EXCLUDED_95"}],
        corridors_ok,
        candidate_id=TEST_CANDIDATE_ID,
        solution_sha256=TEST_SOLUTION_SHA,
    )
    assert r_3341_1["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert r_3341_1["gate_5_credit"] == "OPEN"
    assert r_3341_1["ledger_audit"]["decisive_excluded_mode_ids"] == []
    assert r_3341_1["ledger_audit"]["unverified_excluded_mode_ids_held_open"] == [0]

    # Control 4 (#3341 Attack 2): 73 unbound passing rows + 1 anonymous corridor MUST NOT yield SURVIVES_DAY0!
    unbound_73 = [{"mode_id": i, "scope_verified": True, "bhsr_status": "WITHIN_SCREEN"} for i in range(73)]
    anon_corr_ok = [{"status": "SURVIVES_DAY0", "verified": True}]
    r_3341_2 = reduce_b8b_from_ledger(
        _done_tasks(),
        _certified_bulk_gates(),
        unbound_73,
        anon_corr_ok,
        candidate_id=TEST_CANDIDATE_ID,
        solution_sha256=TEST_SOLUTION_SHA,
    )
    assert r_3341_2["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert r_3341_2["gate_5_credit"] == "OPEN"
    assert r_3341_2["ledger_audit"]["verified_surviving_mode_count"] == 0
    assert r_3341_2["ledger_audit"]["corridors_all_survive"] is False

    # Control 5 (#3341 Attack 3): 1 anonymous corridor alone with status=EXCLUDED, verified=True MUST NOT exclude!
    anon_corr_excl = [{"status": "EXCLUDED", "verified": True}]
    r_3341_3 = reduce_b8b_from_ledger(
        _done_tasks(),
        _certified_bulk_gates(),
        [],
        anon_corr_excl,
        candidate_id=TEST_CANDIDATE_ID,
        solution_sha256=TEST_SOLUTION_SHA,
    )
    assert r_3341_3["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert r_3341_3["gate_5_credit"] == "OPEN"
    assert r_3341_3["ledger_audit"]["corridor_excluded"] is False

    # Control 6 (#3341 incomplete corridor set): 73/73 valid modes + only 4/5 corridors MUST NOT yield SURVIVES_DAY0!
    ledger_all_ok = [
        _bound_mode_row(i, m_a_eV=1e-22 if i % 2 == 0 else 1e-9, f_pert_GeV=1e16, bhsr_status="WITHIN_SCREEN")
        for i in range(73)
    ]
    r_missing_corr = reduce_b8b_from_ledger(
        _done_tasks(),
        _certified_bulk_gates(),
        ledger_all_ok,
        corridors_ok[:-1],
        candidate_id=TEST_CANDIDATE_ID,
        solution_sha256=TEST_SOLUTION_SHA,
    )
    assert r_missing_corr["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert r_missing_corr["gate_5_credit"] == "OPEN"
    assert len(r_missing_corr["ledger_audit"]["missing_surviving_corridor_ids"]) == 1

    # Control 7 (#3351): diagnostic-only scope_evidence (decisive_certificate=False) held OPEN!
    ledger_diag = list(ledger_all_ok)
    ledger_diag[5] = _bound_mode_row(5, m_a_eV=1e-22, f_pert_GeV=1e16, bhsr_status="WITHIN_SCREEN", decisive=False)
    r_diag = reduce_b8b_from_ledger(
        _done_tasks(),
        _certified_bulk_gates(),
        ledger_diag,
        corridors_ok,
        candidate_id=TEST_CANDIDATE_ID,
        solution_sha256=TEST_SOLUTION_SHA,
    )
    assert r_diag["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert r_diag["gate_5_credit"] == "OPEN"
    assert 5 in r_diag["ledger_audit"]["unbound_or_unverified_mode_ids_held_open"]

    # Control 8 (#3391 @swift-voxel): FLAGGED_SENSITIVITY (SMBH band 1e-18 eV, f=1e16 GeV) MUST NOT crash & blocks SURVIVES_DAY0!
    ledger_flagged = list(ledger_all_ok)
    ledger_flagged[7] = _bound_mode_row(7, m_a_eV=1e-18, f_pert_GeV=1e16, bhsr_status="FLAGGED_SENSITIVITY")
    r_flag = reduce_b8b_from_ledger(
        _done_tasks(),
        _certified_bulk_gates(),
        ledger_flagged,
        corridors_ok,
        candidate_id=TEST_CANDIDATE_ID,
        solution_sha256=TEST_SOLUTION_SHA,
    )
    assert r_flag["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert r_flag["gate_5_credit"] == "OPEN"
    assert r_flag["ledger_audit"]["flagged_sensitivity_mode_ids"] == [7]

    # Control 9 (#3341/#3351 live 7887dd4 tamper check): forged status mismatch MUST raise ValueError!
    ledger_forged = list(ledger_all_ok)
    ledger_forged[72] = _bound_mode_row(72, m_a_eV=6.5e-13, f_pert_GeV=1e16, bhsr_status="WITHIN_SCREEN")
    with pytest.raises(ValueError, match="disagrees with live 7887dd4 replay"):
        reduce_b8b_from_ledger(
            _done_tasks(),
            _certified_bulk_gates(),
            ledger_forged,
            corridors_ok,
            candidate_id=TEST_CANDIDATE_ID,
            solution_sha256=TEST_SOLUTION_SHA,
        )

    # Control 10 (Genuine bound verified exclusion: mode 72 at 6.5e-13 eV, f=1e16 GeV -> live EXCLUDED_95 per #3351!)
    ledger_verified_excl = list(ledger_all_ok)
    ledger_verified_excl[72] = _bound_mode_row(72, m_a_eV=6.5e-13, f_pert_GeV=1e16, bhsr_status="EXCLUDED_95")
    r_excl = reduce_b8b_from_ledger(
        _done_tasks(),
        _certified_bulk_gates(),
        ledger_verified_excl,
        corridors_ok,
        candidate_id=TEST_CANDIDATE_ID,
        solution_sha256=TEST_SOLUTION_SHA,
    )
    assert r_excl["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_LINK4_EXCLUDED"
    assert r_excl["gate_5_credit"] == "EXCLUDED"
    assert r_excl["ledger_audit"]["decisive_excluded_mode_ids"] == [72]

    # Control 11 (Genuine full 73/73 bound live-replayed WITHIN_SCREEN + 5/5 bound verified corridors -> SURVIVES_DAY0!)
    # Note: alternating 1e-22 eV & 1e-9 eV passes per-mode replay (#3351) without collapsing to an OPEN interval hull!
    r_surv = reduce_b8b_from_ledger(
        _done_tasks(),
        _certified_bulk_gates(),
        ledger_all_ok,
        corridors_ok,
        candidate_id=TEST_CANDIDATE_ID,
        solution_sha256=TEST_SOLUTION_SHA,
    )
    assert r_surv["verdict"] == "FULL_C1_C2_LINK4_SURVIVES_DAY0"
    assert r_surv["gate_5_credit"] == "SURVIVES_DAY0"
    assert r_surv["ledger_audit"]["verified_surviving_mode_count"] == 73
    assert r_surv["ledger_audit"]["corridors_all_survive"] is True


def test_nickel_3250_exact_heavy_saxion_quartic_shift_control() -> None:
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
    q_dec = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 2.0]])
    w_dec = np.array([-1e-4, 1e-6, 2e-6])
    Kp = np.array([-0.1, -0.2])
    K_diag = np.diag([0.5, 0.25])
    r_dec = kklt_fourier_pair_isolation(q_dec, w_dec, Kp, K_diag, eK=1.0, mode_idx=0)
    assert r_dec["n_unordered_pairs"] == 3
    assert r_dec["zero_sampling_zero_stencil"] is True
    r_1f = kklt_fourier_pair_isolation(q_dec, np.array([-1e-4, 1e-6, 0.0]), Kp, K_diag, eK=1.0, mode_idx=0)
    assert r_1f["exact_normal_force_vanishes"] is True
    assert r_1f["max_spectator_hessian_shift_fro"] == 0.0
    assert r_dec["exact_normal_force_vanishes"] is False
    assert r_dec["max_spectator_hessian_shift_fro"] > 0.0


def test_krypton_3234_stale_commit_ref_fails_git_custody() -> None:
    if not (REPO_ROOT / ".git").exists():
        pytest.skip("Git metadata absent in detached mirror")
    amd2 = loads_strict_json((HERE / "amendment_02.json").read_text(encoding="utf-8"))
    corr = amd2["custody_pin_corrections"]["B7_handoff_json"]
    ok = verify_git_and_scratch_custody(
        repo_root=REPO_ROOT,
        scratch_root=SCRATCH_ROOT,
        commit_ref=corr["corrected_commit_ref"],
        repo_relpath="exploratory/wave25_B7_flavord7_det1_c2_c4/wave25_handoff.json",
        scratch_relpath="wave25-B7-flavord7-det1-c2-c4-2026-12-04/wave25_handoff.json",
        expected_sha256=corr["sha256"],
    )
    assert ok["custody_verified"] is True
    with pytest.raises(ValueError, match="Git commit custody mismatch"):
        verify_git_and_scratch_custody(
            repo_root=REPO_ROOT,
            scratch_root=SCRATCH_ROOT,
            commit_ref=corr["stale_commit_ref_in_0b477a6c"],
            repo_relpath="exploratory/wave25_B7_flavord7_det1_c2_c4/wave25_handoff.json",
            scratch_relpath="wave25-B7-flavord7-det1-c2-c4-2026-12-04/wave25_handoff.json",
            expected_sha256=corr["sha256"],
        )


def test_voxel_3279_nickel_3302_and_voxel_3379_exact_fourier_whitened_positivity() -> None:
    # 0) Clean decoupled control: V = 3(1-cos x) + 2(1-cos y) -> exact V_xxxx = -3, isolated = True!
    terms_dec = [
        (np.array([1.0, 0.0]), -3.0, 0.0),
        (np.array([0.0, 1.0]), -2.0, 0.0),
    ]
    r0 = certify_exact_fourier_isolation(terms_dec, n_modes=2, mode_idx=0)
    assert r0["decisive_certificate"] is True
    assert r0["fixed_saxion_potential_isolated"] is True
    assert r0["whitened_spectator_positivity_pass"] is True
    assert abs(r0["V_iiii_exact"] - (-3.0)) < 1e-12
    assert abs(r0["f_pert_i_exact"] - 1.0) < 1e-12

    # 1) @nickel #3302 stencil-aliasing trap: exact V_xxxx = +3 > 0 -> MUST REJECT!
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

    # 2) @voxel #3279 grid-aliasing trap: exact normal force RMS > 0.30 -> MUST REJECT!
    terms_3279: list[tuple[np.ndarray, float, float]] = [
        (np.array([1.0, 0.0]), -3.0, 0.0),
        (np.array([0.0, 1.0]), -2.0, 0.0),
    ]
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

    # 3) @voxel #3379 light-spectator instability trap:
    #    V = 3 h(x) + eps [1 - 2 h(x)^2] h(y) + h(z), eps = 1e-8 (h = 1 - cos).
    #    Unwhitened rel_spectator_hess_shift_l1 ~ 1e-7 (dominated by heavy z), YET exact y-curvature flips
    #    +eps -> -7*eps at x = pi! Whitened bound ||H_perp(0)^{-1/2} Delta H H_perp(0)^{-1/2}||_2 == 10.0!
    eps = 1e-8
    terms_3379 = [
        (np.array([1.0, 0.0, 0.0]), -3.0 + 4.0 * eps, 0.0),
        (np.array([2.0, 0.0, 0.0]), -eps, 0.0),
        (np.array([0.0, 1.0, 0.0]), 2.0 * eps, 0.0),
        (np.array([1.0, 1.0, 0.0]), -2.0 * eps, 0.0),
        (np.array([1.0, -1.0, 0.0]), -2.0 * eps, 0.0),
        (np.array([2.0, 1.0, 0.0]), 0.5 * eps, 0.0),
        (np.array([2.0, -1.0, 0.0]), 0.5 * eps, 0.0),
        (np.array([0.0, 0.0, 1.0]), -1.0, 0.0),
    ]
    r_3379 = certify_exact_fourier_isolation(terms_3379, n_modes=3, mode_idx=0)
    assert r_3379["rel_spectator_hess_shift_l1"] < 1e-6  # unwhitened ratio is fooled by heavy z
    assert abs(r_3379["whitened_spectator_hess_l1_bound"] - 10.0) < 1e-9  # whitened metric catches 10.0 >> 1!
    assert r_3379["whitened_spectator_positivity_pass"] is False
    assert r_3379["fixed_saxion_potential_isolated"] is False


def test_nickel_3268_voxel_3294_nickel_3313_krypton_3393_and_voxel_3328_saxion_controls() -> None:
    # 1) @nickel #3268 kinetic control: g' = -2, C = 0, m = 1, M = 2 (resonant at 2m!)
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
    assert abs(r_3268["finite_time_channel_bounds"][0] - 1.25) < 1e-12
    assert abs(r_3268["finite_time_static_channel_bounds"][0] - 0.25) < 1e-12
    assert abs(r_3268["finite_time_total_channel_bounds"][0] - 1.50) < 1e-12
    assert r_3268["finite_time_decoupling_pass"] is False

    # 2) @voxel #3294 cancellation + @nickel #3313 exact finite-time bound pi/64 at T = pi/4:
    eps = 1.0 / 1024.0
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
    for b_ch in r_3294["finite_time_channel_bounds"]:
        assert abs(b_ch - (math.pi / 64.0)) < 1e-4
    assert r_3294["finite_time_decoupling_pass"] is True

    # 3) @krypton #3393 ultra-light static displacement trap:
    #    H = 2^-40, C = 2^-32, g' = -2^-32, m^2 = A^2 = 1, lam = -1, T = pi * 2^20.
    #    b2m = 0, static quartic shift = -2^-21, YET static eq disp = 128 and peak transient = 256!
    r_3393_trap = two_channel_saxion_decoupling(
        H_sax=np.array([[2.0 ** (-40)]]),
        C_vec=np.array([2.0 ** (-32)]),
        g_prime_vec=np.array([-(2.0 ** (-32))]),
        m_ax_sq=1.0,
        lambda_frozen=-1.0,
        A_drive=1.0,
        T_duration=math.pi * (2.0**20),
    )
    assert abs(r_3393_trap["delta_lambda_0_static"] - (-(2.0 ** (-21)))) < 1e-18
    assert abs(r_3393_trap["static_equilibrium_displacement_norm"] - 128.0) < 1e-9
    assert abs(r_3393_trap["finite_time_static_channel_bounds"][0] - 256.0) < 1e-9
    assert abs(r_3393_trap["finite_time_total_l2_bound"] - 256.0) < 1e-9
    assert r_3393_trap["steady_state_decoupling_pass"] is False
    assert r_3393_trap["finite_time_decoupling_pass"] is False

    # Control H = 1 (#3393): peak = 2^-32, BOTH flags pass cleanly!
    r_3393_ctrl = two_channel_saxion_decoupling(
        H_sax=np.array([[1.0]]),
        C_vec=np.array([2.0 ** (-32)]),
        g_prime_vec=np.array([-(2.0 ** (-32))]),
        m_ax_sq=1.0,
        lambda_frozen=-1.0,
        A_drive=1.0,
        T_duration=math.pi * (2.0**20),
    )
    assert abs(r_3393_ctrl["finite_time_static_channel_bounds"][0] - (2.0 ** (-32))) < 1e-18
    assert r_3393_ctrl["steady_state_decoupling_pass"] is True
    assert r_3393_ctrl["finite_time_decoupling_pass"] is True

    # 4) @voxel #3328 growing-drive Duhamel + IBP bound: A(t) = A_final * exp(-gamma*(T - t)), F = A^2/4.
    #    Check exact resonant contact Omega = 2m = 2 with gamma = 0.25, T = 4.0, A_final = 1.0 against exact ODE integral!
    gamma = 0.25
    T_grow = 4.0
    A_final = 1.0
    I_g, J_g = exponential_envelope_I_J(A_final=A_final, gamma=gamma, T_duration=T_grow)
    assert abs(J_g - 0.5) < 1e-15  # 2 * F(T) = 2 * (1/4) = 0.5
    assert abs(I_g - (0.25 * (1.0 - math.exp(-2.0)) / 0.5)) < 1e-15
    r_3328 = growing_drive_saxion_bound(
        H_sax=np.array([[4.0]]),
        C_vec=np.array([0.5]),
        g_prime_vec=np.array([0.5]),  # b0 = 0, b2m = 1
        m_ax_sq=1.0,
        I_int=I_g,
        J_var=J_g,
    )
    # Exact closed-form Duhamel integral at Omega = omega = 2, alpha = 2*gamma = 0.5:
    # s(T) = -(1/2) * int_0^T sin(2(T-u)) cos(2u) * (1/4) exp(alpha*(u-T)) du
    # Verify exact numerical quadrature (midpoint, 20000 pts) is strictly <= our analytic bound!
    u_pts = np.linspace(0.0, T_grow, 20001)
    du = T_grow / 20000.0
    F_u = 0.25 * np.exp(2.0 * gamma * (u_pts - T_grow))
    integrand = -0.5 * np.sin(2.0 * (T_grow - u_pts)) * np.cos(2.0 * u_pts) * F_u
    s_exact = float(np.trapezoid(integrand, dx=du))
    bound_val = r_3328["dyn_2m_channel_bounds"][0]
    expected_bound = (I_g + min(I_g, J_g / 4.0)) / 4.0
    assert abs(bound_val - expected_bound) < 1e-15
    assert abs(s_exact) <= bound_val + 1e-12
    assert math.isfinite(bound_val)
