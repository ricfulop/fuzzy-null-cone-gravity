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
    certify_binomial_bucket_from_terms_exact,
    certify_centered_binomial_bucket_quadrature_exact,
    certify_charge_lattice_bucket_second_order_exact,
    certify_conservative_tube_energy_barriers_exact,
    certify_cosine_even_moment_and_chebyshev_tube_exact,
    certify_divisor_coord_fourier_isolation_exact,
    certify_divisor_coord_saxion_exact,
    certify_eigenpair_residual_and_drift_exact,
    certify_folded_real_harmonic_gap_exact,
    certify_fourier_tube_curvature_bounds_exact,
    certify_lmi_bound_exact,
    certify_nonlinear_spectator_tube_bootstrap_exact,
    certify_nonuniform_higher_order_bucket_exact,
    certify_relative_phase_bucket_exact,
    evaluate_bhsr_exact_rational,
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


def test_voxel_4275_krypton_4314_nickel_4328_calcite_4330_voxel_4351_and_4288_4337_4363_4433() -> None:
    # #4275: 2nd-order bucket with B=T1=0 MUST reject unchecked anchor_freq_upper=0 and accept verified 100!
    with pytest.raises(ValueError, match="fails exact angle-cone upper bound"):
        certify_charge_lattice_bucket_second_order_exact(
            [[1]], [1], [([99], 1), ([100], -2), ([101], 1)], [100], 1, 0, 1, anchor_freq_upper=0
        )
    ok_4275 = certify_charge_lattice_bucket_second_order_exact(
        [[1]], [1], [([99], 1), ([100], -2), ([101], 1)], [100], 1, 0, 1, anchor_freq_upper=100
    )
    assert ok_4275["derivative_upper"] == Fraction(102)

    # #4314: overlong charge vector (0, 1) on 1D G=[[1]] MUST raise ValueError!
    with pytest.raises(ValueError, match="length mismatch"):
        certify_charge_lattice_bucket_second_order_exact(
            [[1]], [1], [([0, 1], 1), ([0, 0], -1)], [0], 1, 0, 1, anchor_freq_upper=0
        )

    # #4328: moving last charge of (99,100,101)/(1,-2,1) by 2^-80 MUST be rejected by binomial progression check!
    with pytest.raises(ValueError, match="exact centered arithmetic progression"):
        certify_binomial_bucket_from_terms_exact(
            [[1]],
            [1],
            [([99], 1), ([100], -2), ([101 + Fraction(1, 1 << 80)], 1)],
            [100],
            [1],
            2,
            Fraction(1, 1 << 90),
            0,
            1,
            anchor_freq_upper=100,
        )

    # #4330 & #4485: (99,101,103,105)/(-1,3,-3,1), q*=102, dq=2, n=3, L=1/2 -> rejects w*=0 AND spacing_d_upper=0!
    terms_4330 = [([99], -1), ([101], 3), ([103], -3), ([105], 1)]
    raw_quad = certify_centered_binomial_bucket_quadrature_exact(3, 1, 0, 2, Fraction(1, 2))
    assert raw_quad["conditional_on_certified_anchor_and_spacing"] is True
    assert raw_quad["decisive_certificate"] is False
    with pytest.raises(ValueError, match="fails exact angle-cone upper bound"):
        certify_binomial_bucket_from_terms_exact(
            [[1]], [1], terms_4330, [102], [2], 3, Fraction(1, 2), 0, 1, anchor_freq_upper=0
        )
    with pytest.raises(ValueError, match="Supplied spacing_d_upper"):
        certify_binomial_bucket_from_terms_exact(
            [[1]], [1], terms_4330, [102], [2], 3, Fraction(1, 2), 0, 1, anchor_freq_upper=102, spacing_d_upper=0
        )
    ok_4330 = certify_binomial_bucket_from_terms_exact(
        [[1]], [1], terms_4330, [102], [2], 3, Fraction(1, 2), 0, 1, anchor_freq_upper=102, spacing_d_upper=2
    )
    assert ok_4330["conditional_on_certified_anchor_and_spacing"] is False
    assert ok_4330["decisive_certificate"] is True
    assert ok_4330["derivative_sq_upper_exact"] == Fraction(10431)

    # #4351: nonuniform offsets (0,1,2,4) weights (-3,8,-6,1) at anchor 100, n=3, L=1/100 -> D3=120, 1/50000, 1/125!
    nu_4351 = certify_nonuniform_higher_order_bucket_exact(
        [[1]],
        [1],
        [([100], -3), ([101], 8), ([102], -6), ([104], 1)],
        [100],
        3,
        Fraction(1, 100),
        0,
        1,
        anchor_freq_upper=100,
    )
    assert nu_4351["D_n_exact"] == Fraction(120)
    assert nu_4351["bucket_norm_upper"] == Fraction(1, 50000)
    assert nu_4351["derivative_upper"] == Fraction(1, 125)

    # #4288 (quartic T4=0) & #4337/#4363 (sextic T4=T6=0 + exact Chebyshev-u 180 - 72 u^3 -> 1/1280!)
    # V = cos(2y) - 16 cos(y): H0 = 12, T4 = 16 - 16 = 0; at |y| <= 1/2 -> d^2 = H0*y^2 = 3 -> wait: d_H0 = sqrt(H0)*|y| = sqrt(3)
    # Using H0 = [[1]] (coordinate metric where |y| <= 1/2 => d = 1/2): abs bound = 5/24, Chebyshev = 1/8!
    c_4288 = certify_cosine_even_moment_and_chebyshev_tube_exact(
        [([1], -16), ([2], 1)], H0_spec=[[1]], d_radius=Fraction(1, 2), max_even_m=3
    )
    assert c_4288["highest_consecutive_vanishing_even_m"] == 2
    assert c_4288["even_moment_rel_bound_exact"] == Fraction(5, 24)
    assert c_4288["chebyshev_poly_u_exact"] == [Fraction(12), Fraction(0), Fraction(-8)]
    assert c_4288["chebyshev_abs_bound_exact"] == Fraction(1, 8)

    # #4337 & #4363: V = -270 cos(y) + 27 cos(2y) - 2 cos(3y): H0 = 180, T4=T6=0;
    # at |y| <= 1/2 (H0_spec=[[1]], d=1/2 -> abs bound 141/320, rel 141/(320*180) = 47/19200; Cheb H=180-72u^3 -> abs 9/64, rel 1/1280!)
    c_4363 = certify_cosine_even_moment_and_chebyshev_tube_exact(
        [([1], -270), ([2], 27), ([3], -2)], H0_spec=[[1]], d_radius=Fraction(1, 2), max_even_m=3
    )
    assert c_4363["highest_consecutive_vanishing_even_m"] == 3
    assert c_4363["even_moment_rel_bound_exact"] == Fraction(141, 320)
    assert c_4363["even_moment_rel_bound_exact"] / 180 == Fraction(47, 19200)
    assert c_4363["chebyshev_poly_u_exact"] == [Fraction(180), Fraction(0), Fraction(0), Fraction(-72)]
    assert c_4363["chebyshev_abs_bound_exact"] == Fraction(9, 64)
    assert c_4363["chebyshev_abs_bound_exact"] / 180 == Fraction(1, 1280)

    # #3248 / #4324 / #4354 / #4433: exact Cyg_X1_Cnsrv 0.05*f_CD quench edge at m = 6.5e-13 eV!
    q_below = "451886461784.481345479206084931754635811727"
    q_exact = "451886461784.481345479206084931764635811727"
    q_above = "451886461784.481345479206084931774635811727"
    assert float(q_below) == float(q_exact) == float(q_above)
    assert evaluate_bhsr_exact_rational("6.5e-13", q_below)["status"] == "WITHIN_SCREEN"
    assert evaluate_bhsr_exact_rational("6.5e-13", q_exact)["status"] == "WITHIN_SCREEN"
    r_qa = evaluate_bhsr_exact_rational("6.5e-13", q_above)
    assert r_qa["status"] == "OPEN" and r_qa["straddling_bhs"] == ["Cyg_X1_Cnsrv"]


def test_voxel_4478_nonlinear_escape_control_and_amd05_final_colane_custody() -> None:
    import hashlib
    from b8b_ledger_guard import verify_git_and_scratch_custody
    from verdict import loads_strict_json

    # #4478: V = 3(1 - cos x) + (1 - cos(100 y))/10000, unit metric, x=0, y(0)=0, ydot(0)=1/20, T=3, d=1/10.
    # Axis-linear bound passes (1/20 < 1/10), yet true nonlinear spectator rolls over cosine hill (y(3) > 3/25 > 1/10)!
    r_4478 = certify_divisor_coord_fourier_isolation_exact(
        [([1, 0], -3, 0), ([0, 100], Fraction(-1, 10000), 0)],
        [[1, 0], [0, 1]],
        [1, 0],
        s_variation_L1=0,
        T_forced=3,
        u0_forced=Fraction(1, 20),
        u_budget_forced=Fraction(1, 10),
        y0_H0_sq_forced=0,
        ydot0_G_sq_forced=Fraction(1, 400),
    )
    assert r_4478["linearized_axis_response_pass"] is True
    assert r_4478["nonlinear_tube_bootstrap_pass"] is False
    assert r_4478["finite_time_trajectory_certified"] is False
    assert r_4478["decisive_certificate"] is False
    assert "nonlinear_spectator_tube_curvature_nonpositive" in r_4478["failure_reasons"]

    # Positive nonlinear control: V = 3(1 - cos x) + (1 - cos y), y(0)=0, ydot(0)=1/4, T=3, d=1/2 -> BOTH pass!
    r_pos = certify_divisor_coord_fourier_isolation_exact(
        [([1, 0], -3, 0), ([0, 1], -1, 0)],
        [[1, 0], [0, 1]],
        [1, 0],
        s_variation_L1=0,
        T_forced=3,
        u0_forced=Fraction(1, 4),
        u_budget_forced=Fraction(1, 2),
        y0_H0_sq_forced=0,
        ydot0_G_sq_forced=Fraction(1, 16),
    )
    assert r_pos["linearized_axis_response_pass"] is True
    assert r_pos["nonlinear_tube_bootstrap_pass"] is True
    assert r_pos["finite_time_trajectory_certified"] is True
    assert r_pos["decisive_certificate"] is True

    # B8b-AMD-05 immutability & live final co-lane custody (7/7 git == scratch == sha256)
    amd5 = loads_strict_json((HERE / "amendment_05.json").read_text(encoding="utf-8"))
    assert amd5["amendment_id"] == "B8b-AMD-05"
    assert amd5["additive_only_no_base_mutation"] is True
    assert hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest() == amd5["base_design_gate_sha256"]
    assert hashlib.sha256((HERE / "verdict.py").read_bytes()).hexdigest() == amd5["base_verdict_py_sha256"]
    for idx in range(1, 5):
        assert hashlib.sha256((HERE / f"amendment_0{idx}.json").read_bytes()).hexdigest() == amd5[
            f"prior_amendment_0{idx}_sha256"
        ]
    repo_root = HERE.parents[1]
    scratch_root = Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
    has_git = (repo_root / ".git").exists()
    for slot, info in amd5["co_lane_final_upstream_pins"].items():
        if has_git:
            res = verify_git_and_scratch_custody(
                repo_root=repo_root,
                scratch_root=scratch_root,
                commit_ref=info["commit_ref"],
                repo_relpath=info["repo_relpath"],
                scratch_relpath=info["scratch_relpath"],
                expected_sha256=info["sha256"],
            )
            assert res["custody_verified"] is True, f"AMD-05 custody failed for {slot}"
        else:
            sp = scratch_root / info["scratch_relpath"]
            assert sp.exists() and hashlib.sha256(sp.read_bytes()).hexdigest() == info["sha256"]

    # #4616 / #4625 / #4651 / #4666 / #4668: conservative tube face & radial energy barriers (isotropic + signed Schur)
    iso_ok = certify_conservative_tube_energy_barriers_exact(V0=1, E0=Fraction(1, 2), d_radius=Fraction(1, 4), kappa_iso=1, Q_iso=4)
    assert iso_ok["barrier_certified"] is True
    assert iso_ok["a_sq_minus_d2_Q_exact"] == Fraction(33, 1024)
    assert iso_ok["s_proc_lambda_exact"] == Fraction(15, 2)
    assert iso_ok["margin_exact"] == Fraction(33, 1088)
    iso_edge = certify_conservative_tube_energy_barriers_exact(V0=1, E0=Fraction(17, 32), d_radius=Fraction(1, 4), kappa_iso=1, Q_iso=4)
    assert iso_edge["barrier_certified"] is False
    iso_neg = certify_conservative_tube_energy_barriers_exact(V0=1, E0=2, d_radius=Fraction(1, 4), kappa_iso=1, Q_iso=4)
    assert iso_neg["barrier_certified"] is False

    # Signed radial multiplier (#4666 & #4668): lam < 0 refused on axial_disk, certified on radial_sphere!
    with pytest.raises(ValueError, match="axial_disk S-procedure requires s_proc_lambda >= 0"):
        certify_conservative_tube_energy_barriers_exact(
            V0=2, E0=2, d_radius=Fraction(1, 2), K_mat=[[1, 0], [0, 100]], H0_spec=[[1, 0], [0, 1]], F_vec=[0, 2],
            s_proc_lambda=Fraction(-1, 2), boundary_type="axial_disk",
        )
    rad_4668 = certify_conservative_tube_energy_barriers_exact(
        V0=2, E0=2, d_radius=Fraction(1, 2), K_mat=[[1, 0], [0, 100]], H0_spec=[[1, 0], [0, 1]], F_vec=[0, 2],
        s_proc_lambda=Fraction(-1, 2), boundary_type="radial_sphere",
    )
    assert rad_4668["barrier_certified"] is True
    assert rad_4668["margin_exact"] == Fraction(135, 3184)

    rad_4666 = certify_conservative_tube_energy_barriers_exact(
        V0=2, E0=Fraction(21, 10), d_radius=Fraction(1, 2), K_mat=[[1, 0], [0, 100]], H0_spec=[[1, 0], [0, 1]], F_vec=[0, 2],
        s_proc_lambda=Fraction(-99, 100), boundary_type="radial_sphere",
    )
    assert rad_4666["barrier_certified"] is True
    assert rad_4666["margin_exact"] == Fraction(28119, 7920800)


def test_d13_4936_4970_4992_4951_4959_5313_exact_h4_controls() -> None:
    # #4936 / #4970: isotropic radial_sphere MUST NOT drop into interior axial_disk shortcut when Q <= kap^2 d^2!
    iso_rad = certify_conservative_tube_energy_barriers_exact(
        V0=2, E0=Fraction(33, 16), d_radius=Fraction(1, 2), kappa_iso=1, Q_iso=0, boundary_type="radial_sphere"
    )
    assert iso_rad["mode"] == "isotropic_boundary"
    assert iso_rad["barrier_certified"] is True
    assert iso_rad["a_exact"] == Fraction(1, 16)
    assert iso_rad["s_proc_lambda_exact"] == Fraction(-3, 4)
    assert iso_rad["margin_exact"] == Fraction(1, 32)
    iso_disk = certify_conservative_tube_energy_barriers_exact(
        V0=2, E0=Fraction(33, 16), d_radius=Fraction(1, 2), kappa_iso=1, Q_iso=0, boundary_type="axial_disk"
    )
    assert iso_disk["mode"] == "isotropic_interior"
    assert iso_disk["barrier_certified"] is False
    assert iso_disk["margin_exact"] == Fraction(-1, 16)

    # #4992 (#4679 / #4693): singular PSD generalized Schur complement on radial_sphere (M = diag(0, 99) at lam = -1)
    psd_ok = certify_conservative_tube_energy_barriers_exact(
        V0=2,
        E0=Fraction(21, 10),
        d_radius=Fraction(1, 2),
        K_mat=[[1, 0], [0, 100]],
        H0_spec=[[1, 0], [0, 1]],
        F_vec=[0, 2],
        s_proc_lambda=-1,
        boundary_type="radial_sphere",
    )
    assert psd_ok["shifted_matrix_spd"] is False
    assert psd_ok["shifted_matrix_psd"] is True
    assert psd_ok["rhs_in_range"] is True
    assert psd_ok["barrier_certified"] is True
    assert psd_ok["margin_exact"] == Fraction(19, 3960)

    # #4693: 2^-80 force component in ker(M) makes F not in range(M) -> MUST REJECT!
    for bad_F in ([Fraction(1, 1 << 80), 2], [Fraction(1, 1 << 80), 0]):
        psd_bad = certify_conservative_tube_energy_barriers_exact(
            V0=2,
            E0=Fraction(21, 10),
            d_radius=Fraction(1, 2),
            K_mat=[[1, 0], [0, 100]],
            H0_spec=[[1, 0], [0, 1]],
            F_vec=bad_F,
            s_proc_lambda=-1,
            boundary_type="radial_sphere",
        )
        assert psd_bad["shifted_matrix_psd"] is True
        assert psd_bad["rhs_in_range"] is False
        assert psd_bad["barrier_certified"] is False
        assert psd_bad["margin_exact"] is None

    # #4951 / #5313: nonzero normal force (eps=2^-24) omitting finite-time inputs MUST NOT return decisive_certificate=True!
    eps24 = Fraction(1, 1 << 24)
    terms_driven = [
        ([1, 0], -3, 0),
        ([0, 1], -1, eps24),
        ([1, 1], 0, -eps24 / 2),
        ([1, -1], 0, eps24 / 2),
    ]
    r_no_ft = certify_divisor_coord_fourier_isolation_exact(terms_driven, [[1, 0], [0, 1]], [1, 0])
    assert r_no_ft["force_gate_pass"] is True
    assert r_no_ft["requires_finite_time_certificate"] is True
    assert r_no_ft["decisive_certificate"] is False
    assert r_no_ft["fixed_saxion_potential_isolated"] is False
    assert "nonzero_normal_force_requires_finite_time_tube_certificate" in r_no_ft["failure_reasons"]

    # #4959: partial finite-time specs (d_tube_nonlinear alone or nonzero u0_forced alone) MUST fail closed!
    sep_terms = [([1, 0], -3, 0), ([0, 1], -1, 0)]
    r_part_d = certify_divisor_coord_fourier_isolation_exact(
        sep_terms, [[1, 0], [0, 1]], [1, 0], d_tube_nonlinear=Fraction(1, 2)
    )
    assert r_part_d["decisive_certificate"] is False
    assert "incomplete_finite_time_trajectory_specification" in r_part_d["failure_reasons"]

    r_part_u0 = certify_divisor_coord_fourier_isolation_exact(
        sep_terms, [[1, 0], [0, 1]], [1, 0], u0_forced=Fraction(1, 4)
    )
    assert r_part_u0["decisive_certificate"] is False
    assert "incomplete_finite_time_trajectory_specification" in r_part_u0["failure_reasons"]
