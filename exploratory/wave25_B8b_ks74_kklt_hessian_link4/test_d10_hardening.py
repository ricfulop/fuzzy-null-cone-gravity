"""Regression suite for B8b D10 hardening closing #4067 through #4273."""
from __future__ import annotations

import sys
from fractions import Fraction
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from b8b_exact_h4 import (
    certify_angle_cone_anchor_upper_exact,
    certify_angle_cone_dc_lower_exact,
    certify_divisor_coord_fourier_isolation_exact,
    certify_divisor_coord_saxion_exact,
    certify_eigenpair_residual_and_drift_exact,
    certify_folded_real_harmonic_gap_exact,
    certify_fourier_tube_curvature_bounds_exact,
    certify_lmi_bound_exact,
    certify_nonlinear_spectator_tube_bootstrap_exact,
    certify_relative_phase_bucket_exact,
    fold_real_harmonic_sign,
    load_pinned_upstream_geometry_registry,
    mat_is_exact_psd,
    mat_is_exact_spd,
    rational_exp_upper_exact,
    rational_nullspace,
    rational_solve,
)


def test_krypton_4074_voxel_4096_krypton_4124_voxel_4146_raw_int_intake_and_4171_shapes() -> None:
    # #4074: raw integer singular metric [[121,165],[165,225]] (det=0) MUST fail exact SPD guard!
    assert mat_is_exact_spd([[121, 165], [165, 225]]) is False
    with pytest.raises(ValueError, match="G must be exact SPD"):
        certify_eigenpair_residual_and_drift_exact(
            [[1, 0], [0, 1]],
            [[121, 165], [165, 225]],
            [11, 15],
            Fraction(1, 346),
            Fraction(1, 1000),
            [[11, 15]],
        )

    # #4096 & #4146: raw integer indefinite A=[[n,n+1],[n+1,n+2]] (n=2^52, det=-1) MUST fail PSD & have empty kernel!
    n52 = 1 << 52
    A_indef = [[n52, n52 + 1], [n52 + 1, n52 + 2]]
    assert mat_is_exact_psd(A_indef) is False
    assert rational_nullspace(A_indef) == []

    # #4146 rank-one raw int nullspace [[3, 1]] -> exact zero residual!
    ns_31 = rational_nullspace([[3, 1]])
    assert len(ns_31) == 1
    assert 3 * ns_31[0][0] + ns_31[0][1] == 0
    assert isinstance(ns_31[0][0], Fraction) and isinstance(ns_31[0][1], Fraction)

    # #4124 raw int LMI & rational_solve -> exact Fraction, zero residual!
    c_lmi = certify_lmi_bound_exact([[3]], [[1]])
    assert isinstance(c_lmi, Fraction) and c_lmi == Fraction(1, 3)
    sol_31 = rational_solve([[3, 1], [1, 2]], [Fraction(1), Fraction(0)])
    assert sol_31 == [Fraction(2, 5), Fraction(-1, 5)]
    assert 3 * sol_31[0] + sol_31[1] == 1 and sol_31[0] + 2 * sol_31[1] == 0

    # #4171: ALL 4 shape mismatches MUST raise ValueError!
    with pytest.raises(ValueError, match="length mismatch"):
        certify_eigenpair_residual_and_drift_exact(
            [[1, 0], [0, 4]], [[1, 0], [0, 1]], [1, 0, 100], 1, Fraction(1, 2), [[1, 0]]
        )
    with pytest.raises(ValueError, match="length mismatch"):
        certify_divisor_coord_saxion_exact([[1]], [[10]], [0, 100], [0], 1, -1)
    with pytest.raises(ValueError, match="dimension mismatch"):
        certify_lmi_bound_exact([[1]], [[0, 1], [1, 0]])
    with pytest.raises(ValueError, match="must be square"):
        rational_solve([[3, 2]], [1])


def test_voxel_4089_nickel_4110_voxel_4131_nickel_4145_voxel_4160_angle_cone_and_folding() -> None:
    I2 = [[1, 0], [0, 1]]

    # #4089: passing unchecked anchor_freq_upper=0 on q=q*=(0,1) with sin_upper=7/20 MUST be rejected!
    with pytest.raises(ValueError, match="fails exact angle-cone upper bound"):
        certify_relative_phase_bucket_exact(
            G=I2,
            v_approx=[1, 0],
            bucket_terms=[([0, 1], 1)],
            q_anchor=[0, 1],
            L_max=1,
            sin_upper=Fraction(7, 20),
            cos_lower=Fraction(9, 10),
            anchor_freq_upper=0,
        )
    # Passing valid 7/20 (or omitting anchor_freq_upper to auto-derive) succeeds with >= 7/20!
    ok_4089 = certify_relative_phase_bucket_exact(
        G=I2,
        v_approx=[1, 0],
        bucket_terms=[([0, 1], 1)],
        q_anchor=[0, 1],
        L_max=1,
        sin_upper=Fraction(7, 20),
        cos_lower=Fraction(9, 10),
        anchor_freq_upper=Fraction(7, 20),
    )
    assert ok_4089["variation_upper"] == Fraction(7, 20)
    assert ok_4089["derivative_upper"] == Fraction(7, 20)

    # #4110: exact angle-cone anchor upper checks (boundary vs interior maximizer)
    # Boundary: q*=(3,4), s=7/25 -> sharp 4 passes, 3.999 rejects
    c_b_ok = certify_angle_cone_anchor_upper_exact(I2, [1, 0], [3, 4], Fraction(7, 25), 4)
    c_b_bad = certify_angle_cone_anchor_upper_exact(I2, [1, 0], [3, 4], Fraction(7, 25), Fraction(3999, 1000))
    assert c_b_ok["interior_maximizer"] is False and c_b_ok["anchor_upper_certified"] is True
    assert c_b_bad["anchor_upper_certified"] is False
    # Interior: q*=(4,3), s=4/5 -> sharp 5 passes, boundary value 24/5 rejects
    c_i_ok = certify_angle_cone_anchor_upper_exact(I2, [1, 0], [4, 3], Fraction(4, 5), 5)
    c_i_bad = certify_angle_cone_anchor_upper_exact(I2, [1, 0], [4, 3], Fraction(4, 5), Fraction(24, 5))
    assert c_i_ok["interior_maximizer"] is True and c_i_ok["anchor_upper_certified"] is True
    assert c_i_bad["anchor_upper_certified"] is False

    # #4131: DC lower-bound cone check: A=4, B=3, s=7/25 -> d=3 passes, d=3.001 rejects
    dc_ok = certify_angle_cone_dc_lower_exact(I2, [1, 0], [4, 3], Fraction(7, 25), 3)
    dc_bad = certify_angle_cone_dc_lower_exact(I2, [1, 0], [4, 3], Fraction(7, 25), Fraction(3001, 1000))
    assert dc_ok["dc_lower_bound_certified"] is True
    assert dc_bad["dc_lower_bound_certified"] is False

    # #4145: folded real harmonic gap: q1=(4,3), q2=(-3,0), s=7/25 certifies 3/25; s=1/3 rejects (folding collision!)
    fg_ok = certify_folded_real_harmonic_gap_exact(I2, [1, 0], [4, 3], [-3, 0], Fraction(7, 25), Fraction(3, 25))
    fg_bad = certify_folded_real_harmonic_gap_exact(I2, [1, 0], [4, 3], [-3, 0], Fraction(1, 3), Fraction(1, 1000))
    assert fg_ok["folded_gap_certified"] is True
    assert fg_bad["folded_gap_certified"] is False

    # #4160: fixed-sign real harmonic folding (q, C, S) -> (-q, C, -S) preserves exact derivative 3/25!
    q2_fold, c2_fold, s2_fold = fold_real_harmonic_sign([-3, 0], 0, 1, -1)
    assert q2_fold == [Fraction(3), Fraction(0)] and c2_fold == 0 and s2_fold == -1
    w = [Fraction(24, 25), Fraction(-7, 25)]
    f_prime_0 = (4 * w[0] + 3 * w[1]) * 1 + (q2_fold[0] * w[0] + q2_fold[1] * w[1]) * s2_fold
    assert f_prime_0 == Fraction(3, 25)


def test_nickel_4170_voxel_4174_nickel_4193_voxel_4220_nickel_4238_krypton_4256_voxel_4258_tube() -> None:
    # #4193 & #4256: exact rational exp(B/2) enclosure at B=1 (x=1/2, n=7) & exact 1 at B=0
    assert rational_exp_upper_exact(0) == Fraction(1)
    e_half = rational_exp_upper_exact(Fraction(1, 2), n_terms=7)
    assert e_half == Fraction(48217579, 29245440)
    assert Fraction(1648720, 10**6) < e_half < Fraction(1648722, 10**6)

    # #4170: V = 3h(x) + h(y) + eps*h(x)*sin(y), eps=2^-24, T=2^26 -> forced_u_upper_exact == 8 > 1 -> REJECT!
    eps24 = Fraction(1, 1 << 24)
    # h(x) sin y = (1 - cos x) sin y = sin y - (1/2)[sin(x+y) - sin(x-y)]
    terms_4170 = [
        ([1, 0], -3, 0),
        ([0, 1], -1, eps24),
        ([1, 1], 0, -eps24 / 2),
        ([1, -1], 0, eps24 / 2),
    ]
    r_4170 = certify_divisor_coord_fourier_isolation_exact(
        terms_4170,
        [[1, 0], [0, 1]],
        [1, 0],
        s_variation_L1=Fraction(1 << 26),
        T_forced=Fraction(1 << 26),
        u0_forced=0,
        u_budget_forced=1,
    )
    assert r_4170["delta_H_lmi_exact"] == 0
    assert r_4170["forced_u_upper_exact"] == Fraction(8)
    assert r_4170["fixed_saxion_potential_isolated"] is False
    assert r_4170["decisive_certificate"] is False
    assert "finite_time_spectator_response_budget_exceeded" in r_4170["failure_reasons"]

    # #4174: separable V=3h(x)+h(y), u0 = 1 + 2^-60, B=0, budget=1 -> NO binary64 inward rounding!
    u0_tiny = Fraction(1) + Fraction(1, 1 << 60)
    r_4174 = certify_divisor_coord_fourier_isolation_exact(
        [([1, 0], -3, 0), ([0, 1], -1, 0)],
        [[1, 0], [0, 1]],
        [1, 0],
        s_variation_L1=0,
        T_forced=1,
        u0_forced=u0_tiny,
        u_budget_forced=1,
    )
    assert r_4174["forced_u_upper_exact"] == u0_tiny
    assert r_4174["fixed_saxion_potential_isolated"] is False

    # #4220 & #4256: nonlinear tube bootstrap (1 - cos y, d=1/2, kappa=7/8, L=0, ydot0=1/4 -> PASS; y0=2pi -> REJECT!)
    tb_ok = certify_nonlinear_spectator_tube_bootstrap_exact(
        d_radius=Fraction(1, 2),
        kappa_lo=Fraction(7, 8),
        L_tube=0,
        s_variation_L1=0,
        T_duration=1,
        R_force_sq_upper=0,
        y0_H0_sq=0,
        ydot0_G_sq=Fraction(1, 16),
    )
    assert tb_ok["no_exit_certified"] is True and tb_ok["margin_r_exact"] == Fraction(5, 32)
    # Periodic-well false-pass block (#4256 Detail a): y0^2 >= d^2 MUST fail!
    tb_out = certify_nonlinear_spectator_tube_bootstrap_exact(
        d_radius=Fraction(1, 2),
        kappa_lo=Fraction(7, 8),
        L_tube=0,
        s_variation_L1=0,
        T_duration=1,
        R_force_sq_upper=0,
        y0_H0_sq=Fraction(1),  # outside d=1/2!
        ydot0_G_sq=0,
        kappa_hi=1,
    )
    assert tb_out["initially_contained"] is False and tb_out["no_exit_certified"] is False

    # #4238: V=3h(x)+(1+sin(x)/8)h(y), H0=1, d=1/2 -> kappa >= 47/64, L <= 9/64!
    ft_4238 = certify_fourier_tube_curvature_bounds_exact(
        H0_spec=[[1]],
        d_radius=Fraction(1, 2),
        harmonic_terms=[([1], Fraction(9, 8), 0)],
        axis_delta_H0=Fraction(1, 8),
        axis_deriv_L0=Fraction(1, 8),
        axis_deriv_terms=[([1], Fraction(1, 8), 0)],
    )
    assert ft_4238["kappa_lo_exact"] == Fraction(47, 64)
    assert ft_4238["L_tube_exact"] == Fraction(9, 64)

    # #4258: 5 sin y - 4 sin(2y) + sin(3y) at |y| <= 1/8 -> T3=0 -> cubic bound == 47/384 (vs linear 8!)
    ft_4258 = certify_fourier_tube_curvature_bounds_exact(
        H0_spec=[[1]],
        d_radius=Fraction(1, 8),
        harmonic_terms=[
            ([1], 0, 5, True),
            ([2], 0, -4, True),
            ([3], 0, 1, True),
        ],
    )
    assert ft_4258["curvature_t3_tensor_vanishes"] is True
    assert ft_4258["curvature_sin_signed_linear_exact"] == Fraction(8)
    assert ft_4258["curvature_sin_signed_cubic_exact"] == Fraction(47, 384)
    assert ft_4258["curvature_tube_change_exact"] == Fraction(47, 384)


def test_upstream_geometry_registry_integrity_4067_4176_4273() -> None:
    reg = load_pinned_upstream_geometry_registry()
    assert len(reg) == 21
    assert any(k[0] == "KS_106_4_17_CASE1_P2_R19_ef94b3dd" and v["h11"] == 106 for k, v in reg.items())
    assert any(k[0] == "KS_114_4_03_CASE1_P2_R23_1e269ee5" and v["h11"] == 114 for k, v in reg.items())
    assert any(k[0] == "KS_114_4_05_CASE1_P2_R20_e4fdfaa6" and v["h11"] == 114 for k, v in reg.items())
    assert any(k[0] == "KS_74_4_04_CASE1_R11_782c8242" and v["h11"] == 74 for k, v in reg.items())
