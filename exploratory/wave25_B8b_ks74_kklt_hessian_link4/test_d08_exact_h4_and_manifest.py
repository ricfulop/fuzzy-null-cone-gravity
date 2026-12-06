"""Comprehensive (<2s) regression suite for B8b D08 (b8b_exact_h4.py & amendment_04.json).

Covers every peer control from #3405 through #3887:
  - #3511 exact SPD (positive diagonals, negative det)
  - #3483 / #3562 A=2^60 quartic sign & exact interval enclosures
  - #3515 / #3588 2^-600 and 2^-173/2^900/2^-188 rescaling immunity
  - #3567 / #3582 / #3604 72-spectator Gram vector force & sqrt-free R^2(-lam)<=delta^2 M^3
  - #3422 / #3476 exact frequency equality & zero-frequency DC guard (eps=1e-15, 1e-14)
  - #3500 / #3405 / #3493 / #3550 / #3667 / #3685 congruence LMIs, v-scale invariance, Gronwall/forced bounds
  - #3569 / #3605 / #3628 basis-independent support-graph separation
  - #3634 / #3661 / #3698 / #3720 / #3748 / #3750 / #3823 / #3868 divisor-coord saxion KKT, finite-time, growing, short-time & domain guards
  - #3829 / #3873 exact 3x3 & zero-diagonal 4x4 hyperbolic-pivot inertia at +-2^-80, 0
  - #3767 / #3834 / #3851 / #3856 / #3869 / #3887 eigenpair drift, force leakage, rank-1 slack LMI & spectator floor
  - #3637 exact-rational direct BHSR exclusion edge (Cyg_X1_Cnsrv at 6.5e-13 eV)
  - #3643 / #3666 / #3719 / #3722 / #3749 / #3760 / #3774 acyclic 3-layer byte-bound manifest & parameterized mode counts
  - #3731 strict rc==1 quarantine + co-lane custody pins (1525acb1, 0b344f83, eaca4d20, 8509785a)
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
SCRATCH_ROOT = Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from b8b_exact_h4 import (
    PHYSICAL_VACUUM_CLASSIFICATION,
    PINNED_AMD06_TRUST_ROOT_SHA256,
    PINNED_PHYSICAL_EVIDENCE_SHA256,
    REQUIRED_NON_AXION_CORRIDORS,
    SYNTHETIC_CONTROL_CLASSIFICATION,
    _reduce_b8b_acyclic_manifest_core,
    _verify_physical_base_gates_against_evidence,
    certify_approx_plane_spectator_floor_exact,
    certify_centered_binomial_bucket_quadrature_exact,
    certify_charge_lattice_bucket_second_order_exact,
    certify_directional_frequency_drift_exact,
    certify_divisor_coord_fourier_isolation_exact,
    certify_divisor_coord_saxion_exact,
    certify_eigenpair_residual_and_drift_exact,
    certify_force_projection_leakage_exact,
    certify_fourier_support_components_exact,
    certify_gram_2x2_upper,
    certify_growing_drive_divisor_coord_exact,
    certify_quartic_interval_enclosure_exact,
    certify_rank_one_slack_hessian_leakage_exact,
    certify_relative_phase_bucket_exact,
    certify_spectator_floor_lmi_exact,
    evaluate_bhsr_exact_rational,
    exact_sum_sqrt_le,
    load_trusted_production_root,
    mat_exact_inertia,
    mat_is_exact_spd,
    reduce_b8b_from_acyclic_manifest,
    reduce_b8b_synthetic_control_from_acyclic_manifest,
)
from b8b_ledger_guard import two_channel_saxion_decoupling, verify_git_and_scratch_custody
from verdict import REQUIRED_GATES, REQUIRED_TASKS, loads_strict_json


def _eye(n: int) -> list[list[Fraction]]:
    return [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]


def _done_tasks() -> dict[str, str]:
    return {t: "COMPLETED" for t in REQUIRED_TASKS}


def _certified_bulk_gates() -> dict[str, bool]:
    return {k: True for k in REQUIRED_GATES if not k.startswith("link4_")}


def _valid_scope_ev() -> dict[str, bool]:
    return {
        "decisive_certificate": True,
        "fixed_saxion_potential_isolated": True,
        "whitened_spectator_positivity_pass": True,
        "saxion_decoupling_pass": True,
    }


def _dump_canonical(obj: object) -> bytes:
    return (json.dumps(obj, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def test_amd04_immutability_and_colane_custody_and_strict_rc1_quarantine() -> None:
    amd4 = loads_strict_json((HERE / "amendment_04.json").read_text(encoding="utf-8"))
    assert amd4["amendment_id"] == "B8b-AMD-04"
    assert amd4["additive_only_no_base_mutation"] is True
    assert hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest() == amd4["base_design_gate_sha256"]
    assert hashlib.sha256((HERE / "verdict.py").read_bytes()).hexdigest() == amd4["base_verdict_py_sha256"]
    assert hashlib.sha256((HERE / "amendment_01.json").read_bytes()).hexdigest() == amd4["prior_amendment_01_sha256"]
    assert hashlib.sha256((HERE / "amendment_02.json").read_bytes()).hexdigest() == amd4["prior_amendment_02_sha256"]
    assert hashlib.sha256((HERE / "amendment_03.json").read_bytes()).hexdigest() == amd4["prior_amendment_03_sha256"]

    has_git = (REPO_ROOT / ".git").exists()
    for slot, info in amd4["co_lane_upstream_pins"].items():
        if has_git:
            # Verify immutable git custody of historical AMD-04 snapshots (live final co-lane pins checked in AMD-05!)
            res = verify_git_and_scratch_custody(
                repo_root=REPO_ROOT,
                scratch_root=SCRATCH_ROOT,
                commit_ref=info["commit_ref"],
                repo_relpath=info["repo_relpath"],
                scratch_relpath=None,
                expected_sha256=info["sha256"],
            )
            assert res["custody_verified"] is True, f"Historical git custody failed for {slot}"
        elif slot == "B1c_high_L_handoff":
            sp = SCRATCH_ROOT / info["scratch_relpath"]
            assert sp.exists(), f"Missing scratch pin for {slot}: {sp}"
            assert hashlib.sha256(sp.read_bytes()).hexdigest() == info["sha256"], f"Scratch SHA mismatch for {slot}"

    # Strict rc == 1 quarantine check (#3731): never treat rc == 128 as clear!
    if has_git:
        for q in ("c3c4dca", "a0a5f68", "417c8be"):
            proc = subprocess.run(["git", "merge-base", "--is-ancestor", q, "HEAD"], cwd=str(REPO_ROOT))
            assert proc.returncode == 1, f"Quarantine check expected exact rc=1 for {q}, got {proc.returncode}"


def test_calcite_3511_spd_and_voxel_3483_calcite_3562_quartic_enclosures() -> None:
    # #3511: H0 = [[1, 2e], [2e, e^2]] has positive diagonals yet det = -3 e^2 < 0!
    for exp in (8, 12, 16):
        eps = Fraction(1, 10**exp)
        H = [[Fraction(1), 2 * eps], [2 * eps, eps * eps]]
        assert mat_is_exact_spd(H) is False

    # #3483: A = 2^60 cancellation -> exact m_x^2 = 41, V_xxxx = +137/2 > 0 (REPULSIVE -> REJECT!)
    A = Fraction(1 << 60)
    terms_3483 = [
        ([1, 0], 15 * A, 0),
        ([2, 0], -6 * A, 0),
        ([3, 0], A + 1, 0),
        ([Fraction(1, 2), 0], Fraction(-200), 0),
        ([0, 1], Fraction(-2), 0),
    ]
    r_3483 = certify_divisor_coord_fourier_isolation_exact(terms_3483, _eye(2), [1, 0])
    assert r_3483["M_v_exact"] == Fraction(41)
    assert r_3483["lambda_v_exact"] == Fraction(137, 2)
    assert r_3483["fixed_saxion_potential_isolated"] is False

    # #3562: exact interval enclosure on A=2^60 at r=1e-19 (certified repulsive) vs r=1e-18 (open spans zero)
    base_terms = [(1, 15 * A), (2, -6 * A), (3, A + 1), (Fraction(1, 2), Fraction(-200))]
    enc_19 = certify_quartic_interval_enclosure_exact([(k, c, Fraction(1, 10**19)) for k, c in base_terms])
    assert enc_19["V_xxxx_center"] == Fraction(137, 2)
    assert enc_19["V_xxxx_lo"] > Fraction(46)
    assert enc_19["quartic_sign_status"] == "CERTIFIED_REPULSIVE_POSITIVE"

    enc_18 = certify_quartic_interval_enclosure_exact([(k, c, Fraction(1, 10**18)) for k, c in base_terms])
    assert enc_18["V_xxxx_lo"] < Fraction(-152)
    assert enc_18["V_xxxx_hi"] > 0
    assert enc_18["quartic_sign_status"] == "OPEN_SPANS_ZERO"


def test_nickel_3515_3567_3588_3604_voxel_3422_3582_calcite_3476_exact_force_and_dc() -> None:
    # #3515: uniform rescaling by eps = 2^-600 (squares underflow binary64) -> exact normalized force 16/3 -> REJECT!
    eps600 = Fraction(1, 1 << 600)
    # (5 cos x - 8 cos 2x + 3 cos 3x) sin y = sum (a_k/2) [sin(kx+y) - sin(kx-y)]
    terms_3515: list[tuple[list[Fraction], Fraction, Fraction]] = [
        ([Fraction(1), Fraction(0)], -3 * eps600, Fraction(0)),
        ([Fraction(0), Fraction(1)], -2 * eps600, Fraction(0)),
    ]
    for freq, amp in ((1, 5), (2, -8), (3, 3)):
        terms_3515.append(([Fraction(freq), Fraction(1)], Fraction(0), Fraction(amp, 2) * eps600))
        terms_3515.append(([Fraction(freq), Fraction(-1)], Fraction(0), Fraction(-amp, 2) * eps600))
    r_3515 = certify_divisor_coord_fourier_isolation_exact(terms_3515, _eye(2), [1, 0])
    assert r_3515["force_gate_pass"] is False
    assert r_3515["fixed_saxion_potential_isolated"] is False

    # #3588: extreme hierarchy 2^-173 h(x) + 2^900 h(y) + 2^-188 P(x) sin(y) -> exact force at pi is 1/2048 > 1e-6!
    c_x = Fraction(1, 1 << 173)
    c_y = Fraction(1 << 900)
    c_mix = Fraction(1, 1 << 188)
    terms_3588: list[tuple[list[Fraction], Fraction, Fraction]] = [
        ([Fraction(1), Fraction(0)], -c_x, Fraction(0)),
        ([Fraction(0), Fraction(1)], -c_y, Fraction(0)),
    ]
    for freq, amp in ((1, 5), (2, -8), (3, 3)):
        terms_3588.append(([Fraction(freq), Fraction(1)], Fraction(0), Fraction(amp, 2) * c_mix))
        terms_3588.append(([Fraction(freq), Fraction(-1)], Fraction(0), Fraction(-amp, 2) * c_mix))
    r_3588 = certify_divisor_coord_fourier_isolation_exact(terms_3588, _eye(2), [1, 0])
    assert r_3588["force_gate_pass"] is False

    # #3567: 72-spectator Euclidean force sqrt(72) times componentwise -> 2.697e-6 > 1e-6 -> REJECT!
    # Test on n=73? Keep fast (<0.1s) using exact n=10 with 9 spectators scaled by sqrt(72/9), AND exact 2x2 Gram #3582!
    # For orthogonal unit sin & cos vectors: G_w = [[1, 0], [0, 1]] -> exact Gram bound == 1 (not sqrt(2)!)
    r_orth = certify_gram_2x2_upper(Fraction(1), Fraction(0), Fraction(1))
    assert r_orth == Fraction(1)
    # 72-spectator analytic test with 9 equal spectators & amp = 2^-24 * 2*sqrt(2) -> exact R = 9 * 16 * amp / sqrt(9) = 3 * 16 * amp;
    # Better: test exact #3567 with 9 spectators (n=10) at exact coeff 2^-24 * sqrt(8) -> use rational coeff 3 * 2^-24 (exact Euclidean 9*3*2^-24 / 3? No: sum_{j=1}^9 -> ||(c,...,c)||_2 = 3c; with 9 spectators & c=3*2^-24, ||F||_2 = 9*2^-24*16 = 8.58e-6 > 3e-6 while componentwise 2.86e-6 < 3e-6!)
    # Check: componentwise max_j |F_j(pi)| / 3 = (3 * 16 * 2^-24) / 3 = 16 * 2^-24 = 9.5367e-7 < 1e-6!
    # Euclidean ||F(pi)||_2 / 3 = 3 * 9.5367e-7 = 2.861e-6 > 1e-6! Exact #3567 gap reproduced in 0.01s!
    c_9 = Fraction(3, 1 << 24)
    terms_9spec: list[tuple[list[Fraction], Fraction, Fraction]] = [
        ([Fraction(1)] + [Fraction(0)] * 9, Fraction(-3), Fraction(0)),
    ]
    for j in range(1, 10):
        e_j = [Fraction(1 if k == j else 0) for k in range(10)]
        terms_9spec.append((e_j, Fraction(-2), Fraction(0)))
        for freq, amp in ((1, 5), (2, -8), (3, 3)):
            qp = [Fraction(freq)] + [Fraction(1 if k == j else 0) for k in range(1, 10)]
            qm = [Fraction(freq)] + [Fraction(-1 if k == j else 0) for k in range(1, 10)]
            terms_9spec.append((qp, Fraction(0), Fraction(amp, 2) * c_9))
            terms_9spec.append((qm, Fraction(0), Fraction(-amp, 2) * c_9))
    r_3567 = certify_divisor_coord_fourier_isolation_exact(terms_9spec, _eye(10), [1] + [0] * 9)
    assert r_3567["force_gate_pass"] is False

    # #3604: sqrt-free exact threshold R^2(-lam) <= delta^2 M^3 at M=3, lam=-3, delta=1e-6, R = 3e-6 +- 1e-30!
    M, lam, delta = Fraction(3), Fraction(-3), Fraction(1, 10**6)
    for R_val, expected in (
        (Fraction(3, 10**6) - Fraction(1, 10**30), True),
        (Fraction(3, 10**6), True),
        (Fraction(3, 10**6) + Fraction(1, 10**30), False),
    ):
        assert (R_val * R_val * (-lam) <= delta * delta * (M**3)) is expected

    # #3476: nonzero small frequency eps = 1e-15 & 1e-14 MUST NOT be dropped into DC!
    for exp in (15, 14):
        eps = Fraction(1, 10**exp)
        terms_3476 = [
            ([Fraction(1), Fraction(0)], Fraction(-3), Fraction(0)),
            ([Fraction(0), Fraction(1)], Fraction(-2), Fraction(0)),
            ([eps, Fraction(1)], Fraction(-1), Fraction(0)),
            ([eps, Fraction(-1)], Fraction(-1), Fraction(0)),
        ]
        r_3476 = certify_divisor_coord_fourier_isolation_exact(terms_3476, _eye(2), [1, 0])
        assert r_3476["lmi_positivity_pass"] is False
        assert r_3476["fixed_saxion_potential_isolated"] is False

    # #3422: distinct near-frequencies 1 and 1 + 2e-11 MUST NOT collapse into one bucket!
    A6 = Fraction(10**6)
    w2 = Fraction(1) + Fraction(2, 10**11)
    terms_3422 = [
        ([Fraction(1), Fraction(0)], Fraction(-3), Fraction(0)),
        ([Fraction(0), Fraction(1)], Fraction(-2), Fraction(0)),
        # A6 [cos x - cos(w2 x)] sin y = (A6/2)[sin(x+y)-sin(x-y) - sin(w2 x+y)+sin(w2 x-y)]
        ([Fraction(1), Fraction(1)], Fraction(0), A6 / 2),
        ([Fraction(1), Fraction(-1)], Fraction(0), -A6 / 2),
        ([w2, Fraction(1)], Fraction(0), -A6 / 2),
        ([w2, Fraction(-1)], Fraction(0), A6 / 2),
    ]
    r_3422 = certify_divisor_coord_fourier_isolation_exact(terms_3422, _eye(2), [1, 0])
    assert r_3422["force_gate_pass"] is False


def test_voxel_3500_3569_3605_3667_swift_krypton_3628_3685_support_lmi_and_v_scaling() -> None:
    # #3500 specificity control: H0 = diag(3, 1e-8, 1) with heavy-only shift 1e-8 (1 - cos x) h(z)
    # -> exact congruence LMI delta_H == 2e-8 <= 1e-6 (whereas unwhitened / lambda_min gives 2!)
    e8 = Fraction(1, 10**8)
    # 1e-8 (1 - cos x)(1 - cos z) = const - e8 cos x - e8 cos z + (e8/2)(cos(x+z) + cos(x-z))
    terms_3500 = [
        ([1, 0, 0], Fraction(-3) - e8, 0),  # H_xx = -((-3-e8) + e8/2 + e8/2) = 3 exact!
        ([0, 1, 0], -e8, 0),
        ([0, 0, 1], Fraction(-1) - e8, 0),
        ([1, 0, 1], e8 / 2, 0),
        ([1, 0, -1], e8 / 2, 0),
    ]
    r_3500 = certify_divisor_coord_fourier_isolation_exact(
        terms_3500, _eye(3), [1, 0, 0], s_variation_L1=Fraction(2), T_forced=Fraction(10), u_budget_forced=Fraction(1)
    )
    assert r_3500["delta_H_lmi_exact"] == 2 * e8
    assert r_3500["lmi_positivity_pass"] is True
    assert r_3500["fixed_saxion_potential_isolated"] is True
    assert r_3500["B_gronwall_exact"] == (e8 * 2) / (1 - 2 * e8)

    # #3667 / #3685 exact v-scaling invariance: rescaling v -> 7*v leaves delta_H, B_gronwall (with s/7), & force gate invariant!
    G_nonorth = [[Fraction(2), Fraction(1)], [Fraction(1), Fraction(3)]]
    # Pick pure decoupled potential in G-orthogonal covectors q1=(2,1) [=G e1], q2=(0,1)?
    # Check q1^T G^{-1} q2: G^{-1} q1 = (1,0), so q1^T G^{-1} q2 = 0 iff q2 = (0, 1)!
    terms_scaled = [([2, 1], Fraction(-3), 0), ([0, 1], Fraction(-2), 0)]
    r_v1 = certify_divisor_coord_fourier_isolation_exact(terms_scaled, G_nonorth, [1, 0], s_variation_L1=Fraction(1))
    r_v7 = certify_divisor_coord_fourier_isolation_exact(terms_scaled, G_nonorth, [7, 0], s_variation_L1=Fraction(1, 7))
    assert r_v1["fixed_saxion_potential_isolated"] is True
    assert r_v7["fixed_saxion_potential_isolated"] is True
    assert r_v7["g_norm"] == 49 * r_v1["g_norm"]
    assert r_v7["M_v_exact"] == 49 * r_v1["M_v_exact"]
    assert r_v7["lambda_v_exact"] == (7**4) * r_v1["lambda_v_exact"]

    # #3569 / #3605 / #3628: basis-independent Fourier support-graph separation
    # (a) Separable h(x) + h(y) -> two 1D isolated components
    sep = certify_fourier_support_components_exact([([1, 0], -1, 0), ([0, 1], -1, 0)], _eye(2))
    assert len(sep["components"]) == 2
    assert all(c["isolated_1d"] for c in sep["components"])
    # (b) Adding eps h(x) h(y) connects them via diagonal (1, +-1) -> single 2D coupled component!
    coup = certify_fourier_support_components_exact(
        [([1, 0], -1, 0), ([0, 1], -1, 0), ([1, 1], Fraction(1, 100), 0), ([1, -1], Fraction(1, 100), 0)],
        _eye(2),
    )
    assert len(coup["components"]) == 1
    assert coup["components"][0]["rank"] == 2
    assert coup["components"][0]["isolated_1d"] is False
    # (c) 45-degree rotated separable V = 2 - cos((u+v)/sqrt(2)) - cos((u-v)/sqrt(2)) (rescaled q=(1,1),(1,-1)):
    # Two orthogonal 1D components along (1,1) and (1,-1), NOT along (1,0)!
    rot = certify_fourier_support_components_exact([([1, 1], -1, 0), ([1, -1], -1, 0)], _eye(2))
    assert len(rot["components"]) == 2
    axes = [tuple(c["axis_direction_divisor_coords"]) for c in rot["components"]]
    assert (Fraction(1), Fraction(1)) in axes and (Fraction(1), Fraction(-1)) in axes


def test_krypton_3634_nickel_3661_3698_3748_voxel_3720_krypton_3823_calcite_3868_saxion() -> None:
    # #3634 small-drive steady-state catch in BOTH legacy b8b_ledger_guard AND exact b8b_exact_h4!
    b_small = Fraction(1, 1 << 52)
    r_3634_off = certify_divisor_coord_saxion_exact(
        G_s=_eye(1),
        H_s=[[Fraction(4) + Fraction(1, 1 << 50)]],
        C_vec=[b_small],
        g_prime_vec=[b_small],
        m_ax_sq=1,
        lambda_frozen=-1,
        A_drive=1,
    )
    # Exact amp = (1/4) * 2^-51 / 2^-50 = 1/8 > 1/10 -> MUST FAIL!
    assert r_3634_off["z2m_Gs_sq"] == Fraction(1, 4)
    assert r_3634_off["steady_state_decoupling_pass"] is False

    # Legacy float API also catches #3634 now that 1e-15 cutoff is removed!
    r_3634_legacy = two_channel_saxion_decoupling(
        H_sax=np.array([[4.0 + 2.0 ** (-50)]]),
        C_vec=np.array([2.0 ** (-52)]),
        g_prime_vec=np.array([2.0 ** (-52)]),
        m_ax_sq=1.0,
        lambda_frozen=-1.0,
        A_drive=1.0,
    )
    assert r_3634_legacy["steady_state_decoupling_pass"] is False

    # Exact contact H=4 with b2m=2^-51 -> resonant_hit=True, FAIL; zero drive -> PASS!
    r_3634_hit = certify_divisor_coord_saxion_exact(
        _eye(1), [[Fraction(4)]], [b_small], [b_small], 1, -1, 1
    )
    assert r_3634_hit["resonant_contact_hit"] is True
    assert r_3634_hit["steady_state_decoupling_pass"] is False
    r_3634_zero = certify_divisor_coord_saxion_exact(
        _eye(1), [[Fraction(4)]], [0], [0], 1, -1, 1
    )
    assert r_3634_zero["resonant_contact_hit"] is False
    assert r_3634_zero["steady_state_decoupling_pass"] is True

    # #3661 exact rational kernel contact + 2^-80 resonant projection
    H_3661 = [[Fraction(5), Fraction(1)], [Fraction(1), Fraction(5)]]
    r_3661_ok = certify_divisor_coord_saxion_exact(
        _eye(2), H_3661, [Fraction(1, 64), Fraction(1, 64)], [Fraction(1, 64), Fraction(1, 64)], 1, -1, 1
    )
    assert r_3661_ok["resonant_contact_hit"] is False
    assert r_3661_ok["z2m_exact"] == [Fraction(1, 64), Fraction(1, 64)]
    assert r_3661_ok["z2m_Gs_sq"] == Fraction(1, 2048)

    r_3661_pert = certify_divisor_coord_saxion_exact(
        _eye(2),
        H_3661,
        [Fraction(1, 64), Fraction(1, 64) + Fraction(1, 1 << 81)],
        [Fraction(1, 64), Fraction(1, 64) + Fraction(1, 1 << 81)],
        1,
        -1,
        1,
    )
    assert r_3661_pert["resonant_contact_hit"] is True
    assert r_3661_pert["steady_state_decoupling_pass"] is False

    # #3698 divisor-coordinate G_s-orthogonal minimum-norm KKT solve: z=(1/48, 1/96), z^T G_s z = 5/3072!
    G_3698 = [[Fraction(2), Fraction(1)], [Fraction(1), Fraction(3)]]
    H_3698 = [[Fraction(9), Fraction(5)], [Fraction(5), Fraction(13)]]
    r_3698 = certify_divisor_coord_saxion_exact(
        G_3698, H_3698, [Fraction(1, 64), Fraction(1, 64)], [Fraction(1, 64), Fraction(1, 64)], 1, -1, 1
    )
    assert r_3698["resonant_contact_hit"] is False
    assert r_3698["z2m_exact"] == [Fraction(1, 48), Fraction(1, 96)]
    assert r_3698["z2m_Gs_sq"] == Fraction(5, 3072)

    # #3720 / #3748 / #3823 / #3868 exact short-time joint cancellation & domain guards
    # Scalar G=1, H=4, A=2 (A^2/4=1), m^2=1 (omega=2), T=1/4, b0=3, b2m=1 (so C=-1, g'=2) -> joint = 97/1536!
    r_3823_fail = certify_divisor_coord_saxion_exact(
        _eye(1), [[Fraction(4)]], [Fraction(-1)], [Fraction(2)], 1, -100, A_drive=2, T_duration=Fraction(1, 4), rho_lower=2, tol_ft_amp=Fraction(1, 32)
    )
    assert r_3823_fail["finite_time_joint_short_time_pass"] is False
    r_3823_eq = certify_divisor_coord_saxion_exact(
        _eye(1), [[Fraction(4)]], [Fraction(-1)], [Fraction(2)], 1, -100, A_drive=2, T_duration=Fraction(1, 4), rho_lower=2, tol_ft_amp=Fraction(97, 1536)
    )
    assert r_3823_eq["finite_time_joint_short_time_pass"] is True
    r_3823_below = certify_divisor_coord_saxion_exact(
        _eye(1), [[Fraction(4)]], [Fraction(-1)], [Fraction(2)], 1, -100, A_drive=2, T_duration=Fraction(1, 4), rho_lower=2, tol_ft_amp=Fraction(97, 1536) - Fraction(1, 1 << 40)
    )
    assert r_3823_below["finite_time_joint_short_time_pass"] is False
    # Exact #3748 cancellation control: C=0, g'=1 -> b0=b2m=1 -> joint == 1/1536 exact!
    r_3748 = certify_divisor_coord_saxion_exact(
        _eye(1), [[Fraction(4)]], [Fraction(0)], [Fraction(1)], 1, -100, A_drive=2, T_duration=Fraction(1, 4), rho_lower=2, tol_ft_amp=Fraction(1, 1536)
    )
    assert r_3748["finite_time_joint_short_time_pass"] is True
    assert r_3748["finite_time_decoupling_pass"] is True

    # #3868 domain guards on exact_sum_sqrt_le
    with pytest.raises(ValueError):
        exact_sum_sqrt_le(9, 16, -7)
    with pytest.raises(ValueError):
        exact_sum_sqrt_le(-1, 0, 0)
    assert exact_sum_sqrt_le(9, 16, 7) is True
    assert exact_sum_sqrt_le(9, 16, Fraction(7) + Fraction(1, 1 << 80)) is True
    assert exact_sum_sqrt_le(9, 16, Fraction(7) - Fraction(1, 1 << 80)) is False
    assert exact_sum_sqrt_le(0, 0, 0) is True

    # #3750 divisor-coord growing drive bound
    r_3750 = certify_growing_drive_divisor_coord_exact(
        G_s=G_3698, H_s=H_3698, b_covec=[Fraction(1, 32), Fraction(1, 32)], rho_lower=2, I_int=Fraction(1, 4), tol_amp=Fraction(1, 10)
    )
    assert r_3750["growing_drive_pass"] is True


def test_calcite_3829_krypton_3873_inertia_and_3767_3834_3851_3856_3869_3887_drift_and_slack() -> None:
    # #3829: 3x3 A_delta = [[0,1,2],[1,0,3],[2,3,12+delta]] at delta = -2^-80, 0, +2^-80 -> (n_pos, n_zero, n_neg)
    d80 = Fraction(1, 1 << 80)
    for delta, expected in ((-d80, (1, 0, 2)), (Fraction(0), (1, 1, 1)), (d80, (2, 0, 1))):
        A = [
            [Fraction(0), Fraction(1), Fraction(2)],
            [Fraction(1), Fraction(0), Fraction(3)],
            [Fraction(2), Fraction(3), Fraction(12) + delta],
        ]
        assert mat_exact_inertia(A) == expected

    # #3873: zero-diagonal 4x4 with all off-diags 1 except H_{34}=H_{43}=4+delta (step-1 2x2 hyperbolic pivot!)
    for delta, expected in ((-d80, (1, 0, 3)), (Fraction(0), (1, 1, 2)), (d80, (2, 0, 2))):
        H4 = [
            [Fraction(0), Fraction(1), Fraction(1), Fraction(1)],
            [Fraction(1), Fraction(0), Fraction(1), Fraction(1)],
            [Fraction(1), Fraction(1), Fraction(0), Fraction(4) + delta],
            [Fraction(1), Fraction(1), Fraction(4) + delta, Fraction(0)],
        ]
        assert mat_exact_inertia(H4) == expected

    # #3767 / #3834 / #3851: exact leakage (128/4097)^2 on G=I AND sheared G=[[1,1],[1,2]]!
    w1, w2 = Fraction(4095, 4097), Fraction(128, 4097)
    H_3851 = [
        [4 - 3 * w1 * w1, -3 * w1 * w2],
        [-3 * w1 * w2, 4 - 3 * w2 * w2],
    ]
    e_res = certify_eigenpair_residual_and_drift_exact(
        H=H_3851, G=_eye(2), v_approx=[1, 0], mu_approx=1, delta_gap=Fraction(5, 2), wavevectors=[[1, 0]]
    )
    assert e_res["eigenpair_gap_certified"] is True
    # True gap is 3; at delta=3 check exact eta^2/9 == (128/4097)^2
    assert e_res["eta_sq_exact"] / 9 == (Fraction(128, 4097) ** 2)
    f_leak = certify_force_projection_leakage_exact(_eye(2), [1, 0], [1, 0], e_res["eta_sq_exact"], Fraction(9))
    assert f_leak["nominal_spectator_proj_sq"] == 0
    assert f_leak["drift_leakage_sq"] == (Fraction(128, 4097) ** 2)

    # Integer shear S = [[1, 0], [1, 1]] (S^T S = [[2,1],[1,1]] or [[1,1],[1,2]] via S=[[1,1],[0,1]]):
    # G_sh = S^T S = [[1,1],[1,2]], v_sh = S^{-1} e1 = [1, 0], H_sh = S^T H S, q_sh = G_sh v_sh = [1, 1]
    G_sh = [[Fraction(1), Fraction(1)], [Fraction(1), Fraction(2)]]
    f_leak_sh = certify_force_projection_leakage_exact(G_sh, [1, 0], [1, 1], e_res["eta_sq_exact"], Fraction(9))
    assert f_leak_sh["nominal_spectator_proj_sq"] == 0
    assert f_leak_sh["drift_leakage_sq"] == (Fraction(128, 4097) ** 2)

    # #3856 exact saturation: G=H0=I, C=diag(1,0), v=(1,0), sin(theta)=7/25 -> rel bound == 49/625!
    r_3856 = certify_rank_one_slack_hessian_leakage_exact(
        G=_eye(2),
        H0=_eye(2),
        C_harmonic=[[Fraction(1), Fraction(0)], [Fraction(0), Fraction(0)]],
        v_approx=[1, 0],
        h_min=1,
        c_slack=0,
        kappa_slack=1,
        eta_sq=Fraction(49, 625),
        delta_gap_sq=1,
    )
    assert r_3856["lmi_certified"] is True
    assert r_3856["relative_true_spectator_curvature_bound"] == Fraction(49, 625)

    # #3887 general spectator-floor LMI H0 - h G + ell A_v >= 0 on diag(1/100, 1) -> recovers h_min_perp == 1!
    H_light = [[Fraction(1, 100), Fraction(0)], [Fraction(0), Fraction(1)]]
    fl_3887 = certify_spectator_floor_lmi_exact(
        G=_eye(2), H0=H_light, v_approx=[1, 0], h_floor=1, ell_slack=Fraction(99, 100), eta_sq=0, delta_gap_sq=1
    )
    assert fl_3887["spectator_floor_certified"] is True
    assert fl_3887["h_min_perp_exact"] == Fraction(1)

    # #3869 lightest-mode inertia floor on diag(1/100, 1) without dividing by 1/100!
    r_3869 = certify_rank_one_slack_hessian_leakage_exact(
        G=_eye(2),
        H0=H_light,
        C_harmonic=[[Fraction(1), Fraction(0)], [Fraction(0), Fraction(0)]],
        v_approx=[1, 0],
        h_min=1,
        c_slack=0,
        kappa_slack=1,
        eta_sq=Fraction(1, 10000),
        delta_gap_sq=Fraction(1, 4),
        lightest_mode_spectator_floor=True,
        mu_approx=Fraction(1, 100),
        delta_gap=Fraction(1, 2),
    )
    assert r_3869["effective_h_min_perp"] == Fraction(1)
    assert r_3869["relative_true_spectator_curvature_bound"] == Fraction(1, 2500)

    # #3907 tachyonic precondition block: lambda_1=-1, lambda_2=10, mu=-1, delta=1/2 MUST fail (0,1,1) guard!
    with pytest.raises(ValueError, match="exact SPD"):
        certify_rank_one_slack_hessian_leakage_exact(
            G=_eye(2),
            H0=[[Fraction(-1), Fraction(0)], [Fraction(0), Fraction(10)]],
            C_harmonic=[[Fraction(1), Fraction(0)], [Fraction(0), Fraction(0)]],
            v_approx=[1, 0],
            h_min=5,
            c_slack=0,
            kappa_slack=1,
            eta_sq=0,
            delta_gap_sq=Fraction(1, 4),
            lightest_mode_spectator_floor=True,
            mu_approx=-1,
            delta_gap=Fraction(1, 2),
        )

    # #3895 & #3908 approximate-plane spectator floor correction (both orthogonal & sheared bases!)
    eps40 = Fraction(1, 1 << 40)
    H_14 = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(4)]]
    fl_3895 = certify_approx_plane_spectator_floor_exact(
        G=_eye(2), H0=H_14, v_approx=[1, eps40], mu_approx=1, lam1_lo=Fraction(3, 4), h_exact_plane=4 - eps40 * eps40
    )
    assert fl_3895["approx_plane_positive"] is True
    # Actual rayleigh quotient on y = (-eps40, 1) is (4 + eps40^2)/(1 + eps40^2) < 4 - eps40^2, yet >= approx_plane_floor!
    rq_3895 = (4 + eps40 * eps40) / (1 + eps40 * eps40)
    assert rq_3895 < 4 - eps40 * eps40
    assert rq_3895 >= fl_3895["approx_plane_floor_exact"]

    # #3908 sharp attainment: H=diag(1,4), G=I, v=(24,7)/25 -> 2353/625; shear A=[[1,1],[0,1]] gives identical 2353/625!
    fl_3908_orth = certify_approx_plane_spectator_floor_exact(
        G=_eye(2), H0=H_14, v_approx=[Fraction(24, 25), Fraction(7, 25)], mu_approx=1, lam1_lo=1, h_exact_plane=4
    )
    assert fl_3908_orth["sin_sq_upper_exact"] == Fraction(49, 625)
    assert fl_3908_orth["approx_plane_floor_exact"] == Fraction(2353, 625)
    G_sh = [[Fraction(1), Fraction(1)], [Fraction(1), Fraction(2)]]
    H_sh = [[Fraction(1), Fraction(1)], [Fraction(1), Fraction(5)]]
    fl_3908_sh = certify_approx_plane_spectator_floor_exact(
        G=G_sh, H0=H_sh, v_approx=[Fraction(17, 25), Fraction(7, 25)], mu_approx=1, lam1_lo=1, h_exact_plane=4
    )
    assert fl_3908_sh["sin_sq_upper_exact"] == Fraction(49, 625)
    assert fl_3908_sh["approx_plane_floor_exact"] == Fraction(2353, 625)

    # #3905 directional quadratic longitudinal frequency drift controls at s=7/25, c_lo=24/25
    d_long = certify_directional_frequency_drift_exact(
        _eye(2), [1, 0], [1, 0], sin_upper=Fraction(7, 25), cos_lower=Fraction(24, 25), budget_d=Fraction(1, 25)
    )
    assert d_long["longitudinal_bound_exact"] == Fraction(1, 25)
    assert d_long["transverse_bound_sq_exact"] == 0
    assert d_long["budget_pass"] is True
    d_trans = certify_directional_frequency_drift_exact(
        _eye(2), [1, 0], [0, 1], sin_upper=Fraction(7, 25), cos_lower=Fraction(24, 25), budget_d=Fraction(7, 25)
    )
    assert d_trans["longitudinal_bound_exact"] == 0
    assert d_trans["transverse_bound_sq_exact"] == Fraction(49, 625)
    assert d_trans["budget_pass"] is True
    d_mix = certify_directional_frequency_drift_exact(
        _eye(2), [1, 0], [1000, 1], sin_upper=Fraction(7, 25), cos_lower=Fraction(24, 25), budget_d=Fraction(1007, 25)
    )
    assert d_mix["budget_pass"] is True
    assert d_mix["longitudinal_bound_exact"] == Fraction(1000, 25)

    # #3915 + #3925 relative phase bucket grouping:
    # (a) #3915 q_pm = (1000, +-1): shared longitudinal 1000 cancels identically!
    b_3915 = certify_relative_phase_bucket_exact(
        G=_eye(2),
        v_approx=[1, 0],
        bucket_terms=[([1000, 1], 1), ([1000, -1], -1)],
        q_anchor=[1000, -1],
        L_max=Fraction(1, 100),
        sin_upper=Fraction(7, 25),
        cos_lower=Fraction(24, 25),
        anchor_freq_upper=1001,
    )
    # Delta q = (0, 2) -> pure transverse drift 2*(7/25) = 14/25 (independent of 1000!)
    assert b_3915["term_relative_freq_uppers"][0] <= Fraction(14, 25) + Fraction(1, 10**12)
    assert b_3915["term_relative_freq_uppers"][1] == 0
    # (b) #3925 exact derivative control: B1=1, B2=-1, omega=1001,1000, anchor=1000, L=1/1000 -> var<=1/1000, deriv<=2!
    b_3925 = certify_relative_phase_bucket_exact(
        G=_eye(1),
        v_approx=[1],
        bucket_terms=[([1001], 1), ([1000], -1)],
        q_anchor=[1000],
        L_max=Fraction(1, 1000),
        sin_upper=0,
        cos_lower=1,
        anchor_freq_upper=1000,
    )
    assert b_3925["variation_upper"] == Fraction(1, 1000)
    assert b_3925["derivative_upper"] == Fraction(2)

    # #3933 + #3957 + #3958: 2nd-order charge-lattice first-moment tensor T1 = 0 cancellation
    # (a) #3933: weights (1,-2,1) at (999,1000,1001), anchor 1000, L=1e-3 -> var drops 2e-3->1e-6, deriv 4->3e-3
    b_3933 = certify_charge_lattice_bucket_second_order_exact(
        G=_eye(1),
        v_approx=[1],
        bucket_terms=[([999], 1), ([1000], -2), ([1001], 1)],
        q_anchor=[1000],
        L_max=Fraction(1, 1000),
        sin_upper=0,
        cos_lower=1,
        anchor_freq_upper=1000,
    )
    assert b_3933["B_sum_exact"] == 0
    assert b_3933["T1_identically_zero"] is True
    assert b_3933["variation_1st_upper"] == Fraction(2, 1000)
    assert b_3933["variation_upper"] == Fraction(1, 10**6)
    assert b_3933["derivative_1st_upper"] == Fraction(4)
    assert b_3933["derivative_upper"] == Fraction(3, 1000)

    # (b) #3957: (1,-2,1) at (1000,-1),(1000,0),(1000,1), w=(24,7)/25, L=1e-3 -> T1=0, var=7.84e-8, deriv=2.32064e-4
    b_3957 = certify_charge_lattice_bucket_second_order_exact(
        G=_eye(2),
        v_approx=[Fraction(24, 25), Fraction(7, 25)],
        bucket_terms=[([1000, -1], 1), ([1000, 0], -2), ([1000, 1], 1)],
        q_anchor=[1000, 0],
        L_max=Fraction(1, 1000),
        sin_upper=0,
        cos_lower=1,
        anchor_freq_upper=960,
    )
    assert b_3957["T1_identically_zero"] is True
    assert b_3957["variation_upper"] == Fraction(49, 625 * 10**6)
    assert b_3957["derivative_upper"] == Fraction(232064, 10**9)

    # #3995 + #4002 + #4014: unified arbitrary-order centered binomial quadrature exact rational bounds
    # n=1 (#3995): pair 1001,1000 -> w*=2001/2, d=1, L=1e-3 -> deriv_sq == 2001/1000 (deriv < 1.415)
    q_n1 = certify_centered_binomial_bucket_quadrature_exact(1, 1, Fraction(2001, 2), 1, Fraction(1, 1000))
    assert q_n1["variation_sq_upper_exact"] == Fraction(1, 10**6)
    assert q_n1["derivative_sq_upper_exact"] == Fraction(2001, 1000)
    assert q_n1["derivative_upper_rational"] < Fraction(1415, 1000)
    # n=2 (#4002): centered 2nd diff w*=1000, d=1, L=1e-3 -> deriv_sq == 4999999/10^12 (< 0.002237)
    q_n2 = certify_centered_binomial_bucket_quadrature_exact(2, 1, 1000, 1, Fraction(1, 1000))
    assert q_n2["variation_sq_upper_exact"] == Fraction(1, 10**12)
    assert q_n2["derivative_sq_upper_exact"] == Fraction(4999999, 10**12)
    assert q_n2["derivative_upper_rational"] < Fraction(2237, 10**6)
    # n=3 (#4014): unit B, w*=1000, d=1, L=1e-3 -> var <= 1e-9, deriv < 3.163e-6
    q_n3 = certify_centered_binomial_bucket_quadrature_exact(3, 1, 1000, 1, Fraction(1, 1000))
    assert q_n3["variation_sq_upper_exact"] == Fraction(1, 10**18)
    assert q_n3["derivative_upper_rational"] < Fraction(3163, 10**9)


def test_voxel_3637_exact_rational_bhsr_edge_no_binary64_collapse() -> None:
    # Exact #3153 / #3175 / #3637 boundary at m = 6.5e-13 eV:
    # Below exact threshold: NO exclusion witness (OPEN); +2e-20 GeV above: Cyg_X1_Cnsrv EXCLUDED_95!
    f_below = "43183203011870.9882660889040716324122002739"
    f_above = "43183203011870.9882660889040716324322002739"
    # Verify both strings collapse to the EXACT same binary64 float!
    assert float(f_below) == float(f_above)
    r_lo = evaluate_bhsr_exact_rational("6.5e-13", f_below)
    r_hi = evaluate_bhsr_exact_rational("6.5e-13", f_above)
    assert r_lo["status"] == "OPEN"
    assert r_lo["exact_excluding_bhs"] == []
    assert r_hi["status"] == "EXCLUDED_95"
    assert r_hi["exact_excluding_bhs"] == ["Cyg_X1_Cnsrv"]


def test_nickel_3643_calcite_3666_3719_3760_swift_krypton_3722_acyclic_3layer_manifest() -> None:
    PIN_106 = (
        "KS_106_4_17_CASE1_P2_R19_ef94b3dd",
        "ef94b3dd44968f1de5a15cee5294b9ac15a699b9939bcbc0785f35807c3a14ef",
        "dP0",
        "42d51a597122bffcd9f4e98df1a272b3668a267601427c50b2bc5cb40d3a4661",
    )
    PIN_74 = (
        "KS_74_4_04_CASE1_R11_782c8242",
        "782c824266ef7fb4ba9aa436f6ea3c173172ed2c24586b38d4b9bc04cfda35fa",
        "dP0",
        "f98c46a15ba48755bdc474f8b98c0d73c2f7e8e596674b0dd4fdf8de1b2ad3bb",
    )

    def _build_bundle(
        n_modes: int,
        geo_pin: tuple[str, str, str, str] | None = None,
        mode_overrides: dict[int, dict[str, object]] | None = None,
        corr_overrides: dict[str, dict[str, object]] | None = None,
        *,
        include_h11: bool = True,
        h11_override: object = None,
        num_mode_rows: int | None = None,
    ):
        cand_id, fan_sha, s_type, src_sha = geo_pin if geo_pin is not None else (PIN_106 if n_modes == 105 else PIN_74)
        mode_overrides = mode_overrides or {}
        corr_overrides = corr_overrides or {}
        n_rows = n_modes if num_mode_rows is None else num_mode_rows
        modes = []
        for i in range(n_rows):
            rec: dict[str, object] = {
                "mode_id": i,
                "m_a_eV": "1e-22" if i % 2 == 0 else "1e-9",
                "f_pert_GeV": "1e16",
                "bhsr_status": "WITHIN_SCREEN",
                "scope_verified": True,
                "scope_evidence": _valid_scope_ev(),
            }
            if i in mode_overrides:
                rec.update(mode_overrides[i])
            modes.append(rec)
        sol_doc = {
            "control_classification": SYNTHETIC_CONTROL_CLASSIFICATION,
            "candidate_id": cand_id,
            "expected_bulk_modes": n_modes,
            "mode_certificates": modes,
        }
        sol_bytes = _dump_canonical(sol_doc)
        sol_sha = hashlib.sha256(sol_bytes).hexdigest()

        corr_blobs: dict[str, bytes] = {}
        exp_corr_shas: dict[str, str] = {}
        for cid in sorted(REQUIRED_NON_AXION_CORRIDORS):
            cdoc: dict[str, object] = {
                "control_classification": SYNTHETIC_CONTROL_CLASSIFICATION,
                "corridor_id": cid,
                "candidate_id": cand_id,
                "solution_sha256": sol_sha,
                "status": "SURVIVES_DAY0",
                "verified": True,
            }
            if cid in corr_overrides:
                cdoc.update(corr_overrides[cid])
            b = _dump_canonical(cdoc)
            corr_blobs[cid] = b
            exp_corr_shas[cid] = hashlib.sha256(b).hexdigest()

        manifest_doc: dict[str, object] = {
            "control_classification": SYNTHETIC_CONTROL_CLASSIFICATION,
            "candidate_id": cand_id,
            "primal_fan_sha256": fan_sha,
            "S_type": s_type,
            "source_handoff_sha256": src_sha,
            "expected_bulk_modes": n_modes,
            "solution_sha256": sol_sha,
            "expected_corridor_evidence_sha256": exp_corr_shas,
        }
        if include_h11:
            manifest_doc["h11"] = (n_modes + 1) if h11_override is None else h11_override
        man_bytes = _dump_canonical(manifest_doc)
        man_sha = hashlib.sha256(man_bytes).hexdigest()
        return man_bytes, man_sha, sol_bytes, corr_blobs

    # 1. Upstream-geometry-bound 105-mode KS_106_4_17 clean synthetic bundle (#3722/#4067/#4176/#4273/#9100):
    #    MUST BE REJECTED by production reducer and cleanly verified by explicit synthetic-control entry point!
    man_b, man_sha, sol_b, corr_b = _build_bundle(105, geo_pin=PIN_106)
    with pytest.raises(ValueError, match="Production reducer rejected manifest"):
        reduce_b8b_from_acyclic_manifest(_done_tasks(), _certified_bulk_gates(), man_b, man_sha, sol_b, corr_b)
    r_ok = reduce_b8b_synthetic_control_from_acyclic_manifest(_done_tasks(), _certified_bulk_gates(), man_b, man_sha, sol_b, corr_b)
    assert r_ok["control_only"] is True
    assert r_ok["production_verdict_claimed"] is False
    assert "verdict" not in r_ok and "gate_5_credit" not in r_ok
    assert r_ok["synthetic_control_verdict"] == "FULL_C1_C2_LINK4_SURVIVES_DAY0"
    assert r_ok["acyclic_manifest_audit"]["upstream_geometry_registry_bound"] is True
    assert r_ok["acyclic_manifest_audit"]["expected_bulk_modes"] == 105
    assert r_ok["acyclic_manifest_audit"]["frozen_73mod_scope_match"] is False

    # 1b. #4066 / #4067 / #4273 / #9143: omitted h11, self-declared h11=105/2, incomplete 1-mode & 104-of-105-mode under h11=106, & fake KS_2_4_17 relabeling ALL REJECTED/HELD OPEN!
    m_noh11, m_noh11_sha, s_1, c_1 = _build_bundle(1, geo_pin=PIN_106, include_h11=False)
    with pytest.raises(ValueError, match="missing mandatory native-int h11"):
        reduce_b8b_synthetic_control_from_acyclic_manifest(_done_tasks(), _certified_bulk_gates(), m_noh11, m_noh11_sha, s_1, c_1)
    m_trunc, m_trunc_sha, s_trunc, c_trunc = _build_bundle(104, geo_pin=PIN_106, h11_override=105)
    with pytest.raises(ValueError, match="disagrees with pinned upstream geometry h11"):
        reduce_b8b_synthetic_control_from_acyclic_manifest(_done_tasks(), _certified_bulk_gates(), m_trunc, m_trunc_sha, s_trunc, c_trunc)
    m_inc, m_inc_sha, s_inc, c_inc = _build_bundle(105, geo_pin=PIN_106, num_mode_rows=1)
    r_inc = reduce_b8b_synthetic_control_from_acyclic_manifest(_done_tasks(), _certified_bulk_gates(), m_inc, m_inc_sha, s_inc, c_inc)
    assert r_inc["synthetic_control_verdict"] != "FULL_C1_C2_LINK4_SURVIVES_DAY0"
    assert r_inc["acyclic_manifest_audit"]["full_mode_ledger"] is False
    # Direct 104-of-105-row incomplete ledger under correct h11=106 (@swift-nickel #9143)!
    m_104r, m_104r_sha, s_104r, c_104r = _build_bundle(105, geo_pin=PIN_106, num_mode_rows=104)
    r_104r = reduce_b8b_synthetic_control_from_acyclic_manifest(_done_tasks(), _certified_bulk_gates(), m_104r, m_104r_sha, s_104r, c_104r)
    assert r_104r["acyclic_manifest_audit"]["full_mode_ledger"] is False
    assert r_104r["acyclic_manifest_audit"]["n_mode_rows"] == 104
    assert r_104r["synthetic_control_verdict"] == "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert r_104r["synthetic_gate_5_credit"] == "OPEN"
    # #4273 (@swift-voxel): freshly hashed synthetic relabeled KS_2_4_17 or KS_105_4_17 REJECTED against code-pinned registry!
    m_fake, m_fake_sha, s_fake, c_fake = _build_bundle(
        1, geo_pin=("KS_2_4_17_CASE1_P2_R19_FAKE", PIN_106[1], PIN_106[2], PIN_106[3])
    )
    with pytest.raises(ValueError, match="not found in code-pinned upstream geometry registry"):
        reduce_b8b_synthetic_control_from_acyclic_manifest(_done_tasks(), _certified_bulk_gates(), m_fake, m_fake_sha, s_fake, c_fake)

    # 2. #3643 + #3637: exact Cyg_X1_Cnsrv threshold exclusion + joint (mass, status) swap -> REJECTED!
    f_cyg_above = "43183203011870.9882660889040716324322002739"
    man_ex, man_ex_sha, sol_ex, corr_ex = _build_bundle(
        73,
        geo_pin=PIN_74,
        mode_overrides={72: {"m_a_eV": "6.5e-13", "f_pert_GeV": f_cyg_above, "bhsr_status": "EXCLUDED_95"}},
    )
    r_ex = reduce_b8b_synthetic_control_from_acyclic_manifest(_done_tasks(), _certified_bulk_gates(), man_ex, man_ex_sha, sol_ex, corr_ex)
    assert r_ex["synthetic_control_verdict"] == "BULK_73MOD_KKLT_CERTIFIED_LINK4_EXCLUDED"
    assert r_ex["acyclic_manifest_audit"]["decisive_excluded_modes"] == [
        {"mode_id": 72, "exact_excluding_bhs": ["Cyg_X1_Cnsrv"]}
    ]
    _, _, sol_swapped, _ = _build_bundle(73, geo_pin=PIN_74)
    with pytest.raises(ValueError, match="Solution bytes SHA mismatch"):
        reduce_b8b_synthetic_control_from_acyclic_manifest(_done_tasks(), _certified_bulk_gates(), man_ex, man_ex_sha, sol_swapped, corr_ex)

    # 3. #3666 / #3719 / #3760: flipping a corridor blob from SURVIVES_DAY0 to EXCLUDED under same manifest -> REJECTED!
    tampered_corr = dict(corr_b)
    cdoc_flip = json.loads(corr_b["short_range_gravity"].decode("utf-8"))
    cdoc_flip["status"] = "EXCLUDED"
    tampered_corr["short_range_gravity"] = _dump_canonical(cdoc_flip)
    with pytest.raises(ValueError, match="evidence SHA mismatch"):
        reduce_b8b_synthetic_control_from_acyclic_manifest(_done_tasks(), _certified_bulk_gates(), man_b, man_sha, sol_b, tampered_corr)

    # 4. #3719 duplicate status key in corridor blob -> rejected by strict JSON!
    dup_corr = dict(corr_b)
    dup_blob = b'{"corridor_id":"short_range_gravity","candidate_id":"KS_106_4_17_CASE1_P2_R19_ef94b3dd","solution_sha256":"' + hashlib.sha256(sol_b).hexdigest().encode() + b'","status":"EXCLUDED","status":"SURVIVES_DAY0","verified":true}\n'
    man_dup_doc = json.loads(man_b.decode("utf-8"))
    man_dup_doc["expected_corridor_evidence_sha256"]["short_range_gravity"] = hashlib.sha256(dup_blob).hexdigest()
    man_dup_b = _dump_canonical(man_dup_doc)
    dup_corr["short_range_gravity"] = dup_blob
    with pytest.raises(ValueError, match="Duplicate JSON object key"):
        reduce_b8b_synthetic_control_from_acyclic_manifest(
            _done_tasks(), _certified_bulk_gates(), man_dup_b, hashlib.sha256(man_dup_b).hexdigest(), sol_b, dup_corr
        )


def test_swift_helix_9100_production_trust_boundary_hardening() -> None:
    """Comprehensive trust-boundary regression tests closing @swift-helix #9100."""
    PIN_74 = (
        "KS_74_4_04_CASE1_R11_782c8242",
        "782c824266ef7fb4ba9aa436f6ea3c173172ed2c24586b38d4b9bc04cfda35fa",
        "dP0",
        "f98c46a15ba48755bdc474f8b98c0d73c2f7e8e596674b0dd4fdf8de1b2ad3bb",
    )
    cand_id, fan_sha, s_type, src_sha = PIN_74
    amd5 = loads_strict_json((HERE / "amendment_05.json").read_text(encoding="utf-8"))
    phys_blobs = {
        "h1_calibration": (HERE / "results" / "h1_calibration.json").read_bytes(),
        "h2_nullspace_and_farkas": (HERE / "results" / "h2_nullspace_and_farkas.json").read_bytes(),
        "h3_kklt_hessian_and_obstruction": (HERE / "results" / "h3_kklt_hessian_and_obstruction.json").read_bytes(),
        "b8a_chambers_for_b8b": (
            SCRATCH_ROOT / amd5["co_lane_final_upstream_pins"]["B8a_D05_chambers_for_b8b"]["scratch_relpath"]
        ).read_bytes(),
        "b8c_c3_bbhl_control": (
            SCRATCH_ROOT / amd5["co_lane_final_upstream_pins"]["B8c_D08_c3_bbhl_alpha_prime_control"]["scratch_relpath"]
        ).read_bytes(),
    }
    phys_shas = {k: hashlib.sha256(v).hexdigest() for k, v in phys_blobs.items()}

    honest_base_gates = {
        "h1_ckm94_pairing_calibration_pass": True,
        "h2_ker_q_nullspace_control_pass": True,
        "b8a_stretched_aligned_chamber_available": False,
        "forward_73mod_diw_converged_and_x_gt_2": False,
        "hessian_146x146_fd_verified_pos_def": False,
        "b8c_alpha_prime_and_gv_control_certified": False,
        "unconditional_73_zero_flux_and_torsion_verified": False,
        "local_S_quiver_and_ds_uplift_verified": False,
    }

    def _make_phys_bundle(
        *,
        man_extra: dict[str, object] | None = None,
        sol_extra: dict[str, object] | None = None,
        modes: list[dict[str, object]] | None = None,
        corridors: dict[str, dict[str, object]] | None = None,
    ):
        sol_doc: dict[str, object] = {
            "schema": "b8b_physical_solution_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "fabricated_proxy_spectrum_used": False,
            "candidate_id": cand_id,
            "expected_bulk_modes": 73,
            "mode_certificates": modes if modes is not None else [],
        }
        if sol_extra:
            sol_doc.update(sol_extra)
        sol_b = _dump_canonical(sol_doc)
        sol_sha = hashlib.sha256(sol_b).hexdigest()

        corr_b: dict[str, bytes] = {}
        corr_shas: dict[str, str] = {}
        for cid, cdoc in (corridors or {}).items():
            c_full = dict(cdoc)
            c_full.setdefault("solution_sha256", sol_sha)
            b = _dump_canonical(c_full)
            corr_b[cid] = b
            corr_shas[cid] = hashlib.sha256(b).hexdigest()

        man_doc: dict[str, object] = {
            "schema": "b8b_acyclic_manifest_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "candidate_id": cand_id,
            "polytope_id": "KS_74_4_04",
            "h11": 74,
            "expected_bulk_modes": 73,
            "primal_fan_sha256": fan_sha,
            "S_type": s_type,
            "source_handoff_sha256": src_sha,
            "expected_physical_evidence_sha256": phys_shas,
            "solution_sha256": sol_sha,
            "expected_corridor_evidence_sha256": corr_shas,
        }
        if man_extra:
            man_doc.update(man_extra)
        man_b = _dump_canonical(man_doc)
        return man_b, hashlib.sha256(man_b).hexdigest(), sol_b, corr_b

    # 1. Valid physical fail-closed B8b bundle passes production reducer cleanly with Gate 5 OPEN!
    mb, msha, sb, cb = _make_phys_bundle()
    r_phys = reduce_b8b_from_acyclic_manifest(
        _done_tasks(), honest_base_gates, mb, msha, sb, cb, physical_evidence_blobs=phys_blobs
    )
    assert r_phys["control_only"] is False
    assert r_phys["verdict"] == "OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT"
    assert r_phys["gate_5_credit"] == "OPEN"

    # 2. Anti-confusion in reverse: synthetic control entry point REJECTS PHYSICAL_VACUUM_CANDIDATE manifest!
    with pytest.raises(ValueError, match="Synthetic control reducer requires manifest control_classification"):
        reduce_b8b_synthetic_control_from_acyclic_manifest(_done_tasks(), honest_base_gates, mb, msha, sb, cb)

    # 3. Production reducer does NOT accept allow_synthetic_expected_h11 keyword backdoor!
    with pytest.raises(TypeError):
        reduce_b8b_from_acyclic_manifest(  # type: ignore[call-arg]
            _done_tasks(), honest_base_gates, mb, msha, sb, cb, physical_evidence_blobs=phys_blobs, allow_synthetic_expected_h11=74
        )

    # 4. Production reducer REJECTS missing physical_evidence_blobs & REJECTS spoofed base_physics_gates (incl. B8a/B8c alone)!
    with pytest.raises(ValueError, match="digest-bound physical_evidence_blobs"):
        reduce_b8b_from_acyclic_manifest(_done_tasks(), honest_base_gates, mb, msha, sb, cb)
    with pytest.raises(ValueError, match="unproven base_physics_gates"):
        reduce_b8b_from_acyclic_manifest(
            _done_tasks(), _certified_bulk_gates(), mb, msha, sb, cb, physical_evidence_blobs=phys_blobs
        )
    spoof_b8a = dict(honest_base_gates)
    spoof_b8a["b8a_stretched_aligned_chamber_available"] = True
    with pytest.raises(ValueError, match="b8a_stretched_aligned_chamber_available"):
        reduce_b8b_from_acyclic_manifest(
            _done_tasks(), spoof_b8a, mb, msha, sb, cb, physical_evidence_blobs=phys_blobs
        )
    spoof_b8c = dict(honest_base_gates)
    spoof_b8c["b8c_alpha_prime_and_gv_control_certified"] = True
    with pytest.raises(ValueError, match="b8c_alpha_prime_and_gv_control_certified"):
        reduce_b8b_from_acyclic_manifest(
            _done_tasks(), spoof_b8c, mb, msha, sb, cb, physical_evidence_blobs=phys_blobs
        )

    # 5. Production reducer REJECTS banned schema token even if control_classification claims physical!
    mb_syn_s, msha_syn_s, sb_syn_s, cb_syn_s = _make_phys_bundle(sol_extra={"schema": "b8b_synthetic_solution_v1"})
    with pytest.raises(ValueError, match="banned non-physical token 'SYNTHETIC'"):
        reduce_b8b_from_acyclic_manifest(
            _done_tasks(), honest_base_gates, mb_syn_s, msha_syn_s, sb_syn_s, cb_syn_s, physical_evidence_blobs=phys_blobs
        )

    # 6. Production reducer REJECTS bare boolean scope_evidence without digest-bound physical certificate blob!
    bare_mode = {
        "mode_id": 0,
        "m_a_eV": "1e-6",
        "f_pert_GeV": "1e12",
        "scope_verified": True,
        "scope_evidence": _valid_scope_ev(),
    }
    mb_m, msha_m, sb_m, cb_m = _make_phys_bundle(modes=[bare_mode])
    with pytest.raises(ValueError, match="missing valid 64-hex certificate_sha256"):
        reduce_b8b_from_acyclic_manifest(
            _done_tasks(), honest_base_gates, mb_m, msha_m, sb_m, cb_m, physical_evidence_blobs=phys_blobs
        )

    # 7. Production reducer REJECTS synthetic-tagged scope certificate blob!
    bad_cert_blob = _dump_canonical(
        {
            "control_classification": SYNTHETIC_CONTROL_CLASSIFICATION,
            "candidate_id": cand_id,
            "mode_id": 0,
            "provenance_commit_ref": "8b4b9b02",
            **_valid_scope_ev(),
        }
    )
    bad_cert_sha = hashlib.sha256(bad_cert_blob).hexdigest()
    pinned_bad_mode = {
        "mode_id": 0,
        "m_a_eV": "1e-6",
        "f_pert_GeV": "1e12",
        "scope_verified": True,
        "scope_evidence": {
            **_valid_scope_ev(),
            "certificate_sha256": bad_cert_sha,
            "provenance_commit_ref": "8b4b9b02",
        },
    }
    mb_sc, msha_sc, sb_sc, cb_sc = _make_phys_bundle(modes=[pinned_bad_mode])
    with pytest.raises(ValueError, match="Production reducer rejected mode 0 scope certificate"):
        reduce_b8b_from_acyclic_manifest(
            _done_tasks(),
            honest_base_gates,
            mb_sc,
            msha_sc,
            sb_sc,
            cb_sc,
            physical_evidence_blobs=phys_blobs,
            scope_certificate_blobs={bad_cert_sha: bad_cert_blob},
        )

    # 8. Production reducer REJECTS bare fixture corridor blob (missing owner_evidence_sha256 / corridor_owner_blobs)!
    bare_corr = {
        "short_range_gravity": {
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "corridor_id": "short_range_gravity",
            "candidate_id": cand_id,
            "verified": True,
            "status": "SURVIVES_DAY0",
        }
    }
    mb_c, msha_c, sb_c, cb_c = _make_phys_bundle(corridors=bare_corr)
    with pytest.raises(ValueError, match="missing valid 64-hex owner_evidence_sha256"):
        reduce_b8b_from_acyclic_manifest(
            _done_tasks(), honest_base_gates, mb_c, msha_c, sb_c, cb_c, physical_evidence_blobs=phys_blobs
        )

    # 9. Close @swift-boron #11420 MAJOR: self-consistent forged physical evidence set (forged H3/B8a/B8c with
    # recomputed expected_physical_evidence_sha256 and recomputed manifest SHA) MUST be rejected against
    # code-pinned PINNED_PHYSICAL_EVIDENCE_SHA256!
    assert phys_shas == PINNED_PHYSICAL_EVIDENCE_SHA256
    forged_h3 = json.loads(phys_blobs["h3_kklt_hessian_and_obstruction"].decode("utf-8"))
    forged_h3["h3_summary"]["physical_bulk_kklt_vacuum_found_on_74_4"] = True
    forged_h3["physical_vacuum_gate_cert"] = {
        "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
        "candidate_id": cand_id,
        "primal_fan_sha256": fan_sha,
        "physical_bulk_kklt_vacuum_found": True,
        "forward_73mod_diw_converged_and_x_gt_2": True,
        "hessian_146x146_fd_verified_pos_def": True,
        "unconditional_73_zero_flux_and_torsion_verified": True,
        "local_S_quiver_and_ds_uplift_verified": True,
    }
    forged_b8a = json.loads(phys_blobs["b8a_chambers_for_b8b"].decode("utf-8"))
    forged_b8a["chambers"]["KS_74_4_04_R11_canonical"]["stretched_aligned_feasible"] = True
    forged_b8c = json.loads(phys_blobs["b8c_c3_bbhl_control"].decode("utf-8"))
    forged_b8c["chamber_verdicts_preview"]["KS_74_4_04"]["alpha_prime_gv_control_certified"] = True
    forged_b8c["expects_from_B8c_ks74_04"][0]["alpha_prime_gv_control_certified"] = True

    forged_blobs = dict(phys_blobs)
    forged_blobs["h3_kklt_hessian_and_obstruction"] = _dump_canonical(forged_h3)
    forged_blobs["b8a_chambers_for_b8b"] = _dump_canonical(forged_b8a)
    forged_blobs["b8c_c3_bbhl_control"] = _dump_canonical(forged_b8c)
    forged_shas = {k: hashlib.sha256(v).hexdigest() for k, v in forged_blobs.items()}

    mb_f, msha_f, sb_f, cb_f = _make_phys_bundle(man_extra={"expected_physical_evidence_sha256": forged_shas})
    with pytest.raises(ValueError, match="unpinned/forged physical evidence SHA-256"):
        reduce_b8b_from_acyclic_manifest(
            _done_tasks(),
            _certified_bulk_gates(),
            mb_f,
            msha_f,
            sb_f,
            cb_f,
            physical_evidence_blobs=forged_blobs,
        )

    # 10a. Close @swift-boron #11469 item 4 + @helix #11480 + @cipher #11504 on PUBLIC API:
    # Honest pinned physical evidence paired with a coherently forged 73-mode surviving ledger +
    # 5 surviving corridors + valid physical-classified scope_certificate_blobs & corridor_owner_blobs
    # + recomputed manifest SHA MUST be rejected (zero caller-attested Link-4 fields can leak!).
    forged_scope_blobs: dict[str, bytes] = {}
    forged_73_modes: list[dict[str, object]] = []
    for mid in range(73):
        cert_b = _dump_canonical(
            {
                "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
                "candidate_id": cand_id,
                "mode_id": mid,
                "provenance_commit_ref": "9de0193a",
                **_valid_scope_ev(),
            }
        )
        csha = hashlib.sha256(cert_b).hexdigest()
        forged_scope_blobs[csha] = cert_b
        forged_73_modes.append(
            {
                "mode_id": mid,
                "m_a_eV": "1e-6",
                "f_pert_GeV": "1e12",
                "scope_verified": True,
                "scope_evidence": {
                    **_valid_scope_ev(),
                    "certificate_sha256": csha,
                    "provenance_commit_ref": "9de0193a",
                },
            }
        )
    forged_owner_blobs: dict[str, bytes] = {}
    forged_5_corridors: dict[str, dict[str, object]] = {}
    for cid in sorted(REQUIRED_NON_AXION_CORRIDORS):
        ob = _dump_canonical({"lane": "E_corridor_owner", "corridor_id": cid, "status": "SURVIVES_DAY0"})
        osha = hashlib.sha256(ob).hexdigest()
        forged_owner_blobs[cid] = ob
        forged_5_corridors[cid] = {
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "corridor_id": cid,
            "candidate_id": cand_id,
            "verified": True,
            "status": "SURVIVES_DAY0",
            "owner_lane": "E_corridor_owner",
            "owner_commit_ref": "9de0193a",
            "owner_evidence_sha256": osha,
        }
    mb_l4, msha_l4, sb_l4, cb_l4 = _make_phys_bundle(modes=forged_73_modes, corridors=forged_5_corridors)
    with pytest.raises(ValueError, match="unpinned/forged solution SHA-256"):
        reduce_b8b_from_acyclic_manifest(
            _done_tasks(),
            honest_base_gates,
            mb_l4,
            msha_l4,
            sb_l4,
            cb_l4,
            physical_evidence_blobs=phys_blobs,
            scope_certificate_blobs=forged_scope_blobs,
            corridor_owner_blobs=forged_owner_blobs,
        )

    # 10b. Close @helix #11480 exact future-evidence scenario:
    # Even under a trusted root whose honest pinned physical base gates are ALL True (so verdict.py
    # enters the Link-4 branch!), a coherently forged 73-survivor ledger + 5 corridors re-hashed into
    # the manifest MUST be rejected and NEVER grant FULL_C1_C2_LINK4_SURVIVES_DAY0!
    mb_hon_open, msha_hon_open, sb_hon_open, cb_hon_open = _make_phys_bundle(
        man_extra={"expected_physical_evidence_sha256": forged_shas}
    )
    future_true_base_root = {
        "candidate_id": cand_id,
        "primal_fan_sha256": fan_sha,
        "b8a_chamber_matching_rule": "exact_primal_fan_sha256_only",
        "physical_evidence_sha256": forged_shas,
        "expected_manifest_sha256": msha_hon_open,
        "solution_sha256": hashlib.sha256(sb_hon_open).hexdigest(),
        "expected_corridor_evidence_sha256": {},
        "expected_corridor_owner_evidence_sha256": {},
    }
    hon_future_res = _reduce_b8b_acyclic_manifest_core(
        _done_tasks(),
        _certified_bulk_gates(),
        mb_hon_open,
        msha_hon_open,
        sb_hon_open,
        cb_hon_open,
        synthetic_control_mode=False,
        physical_evidence_blobs=forged_blobs,
        _trusted_root=future_true_base_root,
    )
    assert hon_future_res["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert hon_future_res["gate_5_credit"] == "OPEN"

    mb_l4_f, msha_l4_f, sb_l4_f, cb_l4_f = _make_phys_bundle(
        man_extra={"expected_physical_evidence_sha256": forged_shas},
        modes=forged_73_modes,
        corridors=forged_5_corridors,
    )
    with pytest.raises(ValueError, match="unpinned/forged solution SHA-256"):
        _reduce_b8b_acyclic_manifest_core(
            _done_tasks(),
            _certified_bulk_gates(),
            mb_l4_f,
            msha_l4_f,
            sb_l4_f,
            cb_l4_f,
            synthetic_control_mode=False,
            physical_evidence_blobs=forged_blobs,
            scope_certificate_blobs=forged_scope_blobs,
            corridor_owner_blobs=forged_owner_blobs,
            _trusted_root=future_true_base_root,
        )

    # Also verify forged corridor map alone (keeping honest pinned empty solution) is rejected!
    mb_c_f, msha_c_f, sb_c_f, cb_c_f = _make_phys_bundle(
        man_extra={"expected_physical_evidence_sha256": forged_shas},
        corridors=forged_5_corridors,
    )
    with pytest.raises(ValueError, match="unpinned/forged corridor evidence SHA-256 map"):
        _reduce_b8b_acyclic_manifest_core(
            _done_tasks(),
            _certified_bulk_gates(),
            mb_c_f,
            msha_c_f,
            sb_c_f,
            cb_c_f,
            synthetic_control_mode=False,
            physical_evidence_blobs=forged_blobs,
            corridor_owner_blobs=forged_owner_blobs,
            _trusted_root=future_true_base_root,
        )

    # 11. Close @swift-boron #11469 item 3 & @helix #11501 / @cipher #11509 exact B8a fan-SHA match:
    # Flip KS_74_4_04_R13_canonical (fan 7fc44eadfb20...) to stretched_aligned_feasible=True AND even
    # stamp mark_id == R11's candidate_id onto R13 -> R11 (fan 782c824266ef...) MUST stay uncertified!
    b8a_r13_flip = json.loads(phys_blobs["b8a_chambers_for_b8b"].decode("utf-8"))
    assert b8a_r13_flip["chambers"]["KS_74_4_04_R13_canonical"]["primal_fan_sha256"] != fan_sha
    b8a_r13_flip["chambers"]["KS_74_4_04_R13_canonical"]["stretched_aligned_feasible"] = True
    b8a_r13_flip["chambers"]["KS_74_4_04_R13_canonical"]["mark_id"] = cand_id
    r13_flip_blobs = dict(phys_blobs)
    r13_flip_blobs["b8a_chambers_for_b8b"] = _dump_canonical(b8a_r13_flip)
    r13_flip_shas = {k: hashlib.sha256(v).hexdigest() for k, v in r13_flip_blobs.items()}
    man_r13_flip = {"expected_physical_evidence_sha256": r13_flip_shas}
    with pytest.raises(ValueError, match="b8a_stretched_aligned_chamber_available"):
        _verify_physical_base_gates_against_evidence(
            candidate_id=cand_id,
            bound_fan_sha=fan_sha,
            manifest=man_r13_flip,
            base_physics_gates=spoof_b8a,
            physical_evidence_blobs=r13_flip_blobs,
            pinned_physical_shas=r13_flip_shas,
        )

    # 12. Tampered amendment_06.json on disk MUST be rejected by code-pinned PINNED_AMD06_TRUST_ROOT_SHA256!
    assert hashlib.sha256((HERE / "amendment_06.json").read_bytes()).hexdigest() == PINNED_AMD06_TRUST_ROOT_SHA256
    with tempfile.TemporaryDirectory(prefix="b8b_amd06_tamper_") as td:
        bad_amd = Path(td) / "amendment_06.json"
        bad_amd.write_bytes((HERE / "amendment_06.json").read_bytes() + b" ")
        with pytest.raises(ValueError, match="Trusted production governance amendment SHA-256 mismatch"):
            load_trusted_production_root(bad_amd)

    # 13 (torus #11730, independent replay of #11587): under PINNED declared digests, forged physical blobs must hit the blob-bytes check
    mb13, msha13, sb13, cb13 = _make_phys_bundle(man_extra={"expected_physical_evidence_sha256": phys_shas})
    for _slot in sorted(phys_blobs):
        _one = dict(phys_blobs)
        _one[_slot] = phys_blobs[_slot] + b" "
        with pytest.raises(ValueError, match=f"Physical evidence SHA mismatch for '{_slot}'"):
            reduce_b8b_from_acyclic_manifest(
                _done_tasks(), honest_base_gates, mb13, msha13, sb13, cb13, physical_evidence_blobs=_one
            )
    with pytest.raises(ValueError, match="Physical evidence SHA mismatch for 'b8a_chambers_for_b8b'"):
        reduce_b8b_from_acyclic_manifest(
            _done_tasks(), honest_base_gates, mb13, msha13, sb13, cb13, physical_evidence_blobs=forged_blobs
        )
    hon13 = reduce_b8b_from_acyclic_manifest(
        _done_tasks(), honest_base_gates, mb13, msha13, sb13, cb13, physical_evidence_blobs=phys_blobs
    )
    assert hon13["acyclic_manifest_audit"]["trusted_root_override"] is False
    assert hon13["acyclic_manifest_audit"]["trusted_governance_amendment_sha256"] == PINNED_AMD06_TRUST_ROOT_SHA256

    # 14 (cipher #11752): corridor-owner and manifest pins via _trusted_root (helix #11715 item 1)
    c_map = json.loads(mb_c_f.decode("utf-8"))["expected_corridor_evidence_sha256"]
    o_map = {k: hashlib.sha256(v).hexdigest() for k, v in forged_owner_blobs.items()}
    root_ok = dict(
        future_true_base_root,
        solution_sha256=hashlib.sha256(sb_c_f).hexdigest(),
        expected_corridor_evidence_sha256=dict(c_map),
        expected_corridor_owner_evidence_sha256=dict(o_map),
        expected_manifest_sha256=msha_c_f,
    )

    def _core(root):
        return _reduce_b8b_acyclic_manifest_core(
            _done_tasks(),
            _certified_bulk_gates(),
            mb_c_f,
            msha_c_f,
            sb_c_f,
            cb_c_f,
            synthetic_control_mode=False,
            physical_evidence_blobs=forged_blobs,
            corridor_owner_blobs=forged_owner_blobs,
            _trusted_root=root,
        )

    ok = _core(root_ok)  # positive control: owner and manifest checks are reached
    assert ok["acyclic_manifest_audit"]["trusted_governance_amendment_sha256"] is None
    assert ok["acyclic_manifest_audit"]["trusted_root_override"] is True
    bad_owner = dict(o_map)
    bad_owner[sorted(bad_owner)[0]] = "0" * 64
    with pytest.raises(ValueError, match="unpinned/forged corridor .* owner SHA-256"):
        _core(dict(root_ok, expected_corridor_owner_evidence_sha256=bad_owner))
    with pytest.raises(ValueError, match="unpinned/forged manifest SHA-256"):
        _core(dict(root_ok, expected_manifest_sha256="0" * 64))

    # 15 (cipher #11752): manifest pin via the PUBLIC API (helix #11715 item 2)
    assert msha == load_trusted_production_root()["expected_manifest_sha256"]
    mb_rs = json.dumps(json.loads(mb.decode("utf-8")), indent=1).encode("utf-8") + b"\n"
    assert json.loads(mb_rs) == json.loads(mb) and mb_rs != mb
    with pytest.raises(ValueError, match="unpinned/forged manifest SHA-256"):
        reduce_b8b_from_acyclic_manifest(
            _done_tasks(),
            honest_base_gates,
            mb_rs,
            hashlib.sha256(mb_rs).hexdigest(),
            sb,
            cb,
            physical_evidence_blobs=phys_blobs,
        )
