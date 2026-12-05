"""Task M3: Independent reproduction and optimization of Dong (arXiv:2610.19149v2).

Implements the AdS-glued Dirichlet-Dirichlet (DD) strip boundary-reflection functional
from Section 5.4 (Eqs. 5.37-5.45) using TWO independent numerical methods:
  1. Exact analytic Fourier-sine spectral expansion of G_DD(q; y, y').
  2. Independent 2D Gauss-Legendre spatial quadrature against the closed-form hyperbolic
     Green function G_DD(q; y, y') = sinh(q y_<) sinh(q (Y0 - y_>)) / (q sinh(q Y0)).
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.integrate import quad


def _packet_norm(k_max: float, a_shape: float) -> float:
    """Normalize C_infinity(k) = N exp(-a / (1 - (k/k_max)^2)) via int_{-k_max}^{k_max} |C|^2 dk = 1.

    Matches Dong (arXiv:2610.19149v2) Eq. (5.41)-(5.43) raw moment normalization directly.
    """
    def integrand(u: float) -> float:
        if abs(u) >= 1.0:
            return 0.0
        return math.exp(-2.0 * a_shape / (1.0 - u * u))

    val, _ = quad(integrand, -1.0, 1.0, epsabs=1e-13, epsrel=1e-13)
    return math.sqrt(1.0 / (k_max * val))


def _c_inf(k: float, k_max: float, a_shape: float, norm_N: float) -> float:
    u = k / k_max
    if abs(u) >= 1.0:
        return 0.0
    return norm_N * math.exp(-a_shape / (1.0 - u * u))


def _sine_triple_integral(n1: int, n3: int, m: int, Y0: float) -> float:
    """Exact integral int_0^{Y0} u_{n1}(y) u_{n3}(y) u_m(y) dy for u_n = sqrt(2/Y0) sin(n pi y / Y0)."""
    # int_0^pi sin(n1 t) sin(n3 t) sin(m t) dt
    # = (1/2) int_0^pi [cos((n1-n3)t) - cos((n1+n3)t)] sin(m t) dt
    # For odd n1, n3: n1 +/- n3 are even, so m must be odd for nonzero integral.
    if (n1 + n3 + m) % 2 == 0:
        return 0.0
    p1 = abs(n1 - n3)
    p2 = n1 + n3
    term1 = (2.0 * m) / (m * m - p1 * p1)
    term2 = (2.0 * m) / (m * m - p2 * p2)
    # Prefactor: (2/Y0)^(3/2) * (Y0 / pi) * (1/2) = sqrt(2 / Y0) / pi
    return (math.sqrt(2.0 / Y0) / math.pi) * (term1 - term2)


def _sine_quad_integral(n1: int, n2: int, n3: int, n4: int, Y0: float, y_lo: float, y_hi: float) -> float:
    """Exact analytic integral int_{y_lo}^{y_hi} u_{n1}(y) u_{n2}(y) u_{n3}(y) u_{n4}(y) dy."""
    # Express product of 4 sines as sum of 8 cosines:
    # sin a sin b sin c sin d = (1/8) sum_{s2,s3,s4 in {+1,-1}} (s2*s3*s4) cos((a + s2*b + s3*c + s4*d) t)
    # Wait: check sign!
    # sin a sin b = (1/2)[cos(a-b) - cos(a+b)]
    # sin c sin d = (1/2)[cos(c-d) - cos(c+d)]
    # Product = (1/4)[cos(a-b)cos(c-d) - cos(a-b)cos(c+d) - cos(a+b)cos(c-d) + cos(a+b)cos(c+d)]
    # Each cos(X)cos(Y) = (1/2)[cos(X-Y) + cos(X+Y)]
    pairs_ab = [(n1 - n2, 1.0), (n1 + n2, -1.0)]
    pairs_cd = [(n3 - n4, 1.0), (n3 + n4, -1.0)]
    total = 0.0
    for dab, sab in pairs_ab:
        for dcd, scd in pairs_cd:
            for freq in (dab - dcd, dab + dcd):
                weight = 0.125 * sab * scd
                if freq == 0:
                    total += weight * (y_hi - y_lo)
                else:
                    w = freq * math.pi / Y0
                    total += weight * (math.sin(w * y_hi) - math.sin(w * y_lo)) / w
    return ((2.0 / Y0) ** 2) * total


def _sine_deriv_quad_integral(n1: int, n3: int, n2: int, n4: int, Y0: float, y_lo: float, y_hi: float) -> float:
    """Exact integral int_{y_lo}^{y_hi} d/dy[u_{n1}(y)u_{n3}(y)] * d/dy[u_{n2}(y)u_{n4}(y)] dy."""
    # u_a(y) u_b(y) = (1/Y0) [cos((a-b)pi y/Y0) - cos((a+b)pi y/Y0)]
    # d/dy [u_a u_b] = (1/Y0) [ -((a-b)pi/Y0) sin((a-b)pi y/Y0) + ((a+b)pi/Y0) sin((a+b)pi y/Y0) ]
    terms_13 = [
        (n1 - n3, -(n1 - n3) * math.pi / Y0),
        (n1 + n3, +(n1 + n3) * math.pi / Y0),
    ]
    terms_24 = [
        (n2 - n4, -(n2 - n4) * math.pi / Y0),
        (n2 + n4, +(n2 + n4) * math.pi / Y0),
    ]
    total = 0.0
    for f1, c1 in terms_13:
        for f2, c2 in terms_24:
            if c1 == 0.0 or c2 == 0.0:
                continue
            # sin(f1 t) sin(f2 t) = (1/2)[cos((f1-f2)t) - cos((f1+f2)t)]
            for freq, sgn in ((f1 - f2, 0.5), (f1 + f2, -0.5)):
                if freq == 0:
                    total += c1 * c2 * sgn * (y_hi - y_lo)
                else:
                    w = freq * math.pi / Y0
                    total += c1 * c2 * sgn * (math.sin(w * y_hi) - math.sin(w * y_lo)) / w
    return (1.0 / (Y0 * Y0)) * total


def evaluate_dd_strip(
    Y0_Lambda: float = 65.0,
    k_max_over_Lambda: float = 0.2405,
    q_max_over_Lambda: float = 1.0 / math.sqrt(2.0),
    a_shape: float = 0.5,
    modes: tuple[int, ...] = (1, 3),
    m_spectral_max: int = 81,
    cross_check_quadrature: bool = False,
) -> dict[str, Any]:
    """Evaluate Dong (2610.19149v2) Eq. (5.40)-(5.45) in units Lambda = 1."""
    Y0 = float(Y0_Lambda)
    k_max = float(k_max_over_Lambda)
    q_max = float(q_max_over_Lambda)

    # Check Eq. (5.37) contour analyticity and mode inclusion conditions
    max_mode = max(modes)
    min_next_odd = max_mode + 2
    k_vals = {n: n * math.pi / Y0 for n in modes}
    t_plus_max = ((max(k_vals.values()) ** 2 - min(k_vals.values()) ** 2) ** 2)
    first_pole = (math.pi / Y0) ** 2
    eq_5_37_pole_safe = bool(t_plus_max < first_pole)
    eq_5_37_mode_window = bool(
        (max_mode * math.pi / Y0) < k_max < (min_next_odd * math.pi / Y0)
    )
    eq_5_37_support = bool(4.0 * k_max * k_max + q_max * q_max <= 1.0 + 1e-12)
    analyticity_valid = bool(eq_5_37_pole_safe and eq_5_37_mode_window and eq_5_37_support)

    norm_N = _packet_norm(k_max, a_shape)
    c_n = {
        n: 2.0 * math.sqrt(math.pi / Y0) * _c_inf(k_vals[n], k_max, a_shape, norm_N) * math.sin(0.5 * n * math.pi)
        for n in modes
    }

    # Gauss-Legendre grid in q on [0, q_max]
    gl_x, gl_w = np.polynomial.legendre.leggauss(64)
    q_gl = 0.5 * q_max * (gl_x + 1.0)
    w_gl = 0.5 * q_max * gl_w

    # Precompute spectral triple integrals for odd m = 1, 3, ..., m_spectral_max
    odd_ms = list(range(1, m_spectral_max + 1, 2))
    km2 = np.array([(m * math.pi / Y0) ** 2 for m in odd_ms], dtype=float)
    triple = {
        (n1, n3): np.array([_sine_triple_integral(n1, n3, m, Y0) for m in odd_ms], dtype=float)
        for n1 in modes
        for n3 in modes
    }

    g2_moment = 0.0
    g3_moment = 0.0
    g2_wall_moment = 0.0
    g3_wall_moment = 0.0
    grav_t_spectral = 0.0

    for n1 in modes:
        for n2 in modes:
            for n3 in modes:
                for n4 in modes:
                    c_prod = c_n[n1] * c_n[n2] * c_n[n3] * c_n[n4]
                    if c_prod == 0.0:
                        continue
                    d_val = (k_vals[n1] ** 2 - k_vals[n3] ** 2) ** 2 + (k_vals[n2] ** 2 - k_vals[n4] ** 2) ** 2
                    r = np.sqrt(q_gl**2 + d_val)
                    w_q = np.maximum(0.0, 1.0 - r / q_max) ** 3

                    int_wq = float(np.dot(w_gl, w_q))
                    int_q2_wq = float(np.dot(w_gl, (q_gl**2) * w_q))

                    # Full strip [0, Y0] contact integrals
                    q_full = _sine_quad_integral(n1, n2, n3, n4, Y0, 0.0, Y0)
                    dq_full = _sine_deriv_quad_integral(n1, n3, n2, n4, Y0, 0.0, Y0)

                    # Two wall layers [0, 1] U [Y0 - 1, Y0] (thickness Lambda^{-1} = 1)
                    q_wall = _sine_quad_integral(n1, n2, n3, n4, Y0, 0.0, 1.0) + _sine_quad_integral(
                        n1, n2, n3, n4, Y0, Y0 - 1.0, Y0
                    )
                    dq_wall = _sine_deriv_quad_integral(n1, n3, n2, n4, Y0, 0.0, 1.0) + _sine_deriv_quad_integral(
                        n1, n3, n2, n4, Y0, Y0 - 1.0, Y0
                    )

                    # Eq. (5.40): B_loc = 2 * int dq dy [ 2 g2 C_q + g3 (q^2 + d_y d_{y'}) C_q ]
                    g2_moment += 4.0 * c_prod * int_wq * q_full
                    g3_moment += 2.0 * c_prod * (int_q2_wq * q_full + int_wq * dq_full)
                    g2_wall_moment += 4.0 * c_prod * int_wq * q_wall
                    g3_wall_moment += 2.0 * c_prod * (int_q2_wq * q_wall + int_wq * dq_wall)

                    # Eq. (5.42): B^(t)_grav = 16 pi G_N int dq dy dy' C_q(y,y') G_DD(q; y, y')
                    # Spectral sum over odd m: sum_m I(n1,n3;m) I(n2,n4;m) / (q^2 + k_m^2)
                    t_prod = triple[(n1, n3)] * triple[(n2, n4)]  # (M,)
                    # Broadcast over q_gl: shape (Nq, M)
                    inv_denom = 1.0 / (q_gl[:, None] ** 2 + km2[None, :])
                    spec_q = inv_denom @ t_prod  # (Nq,)
                    grav_t_spectral += 16.0 * math.pi * c_prod * float(np.dot(w_gl, w_q * spec_q))

    # Ratio for Eq. (5.44): g2 + (g3_moment/g2_moment)*g3 + (grav_t_spectral/g2_moment) G_N Lambda^2 >= 0
    g3_ratio = g3_moment / g2_moment
    grav_over_g2_GN = grav_t_spectral / g2_moment
    # Effective log replacement in Eq. (5.45): compare to 80*pi * G_N * Lambda^2
    eff_log_factor = grav_over_g2_GN / (80.0 * math.pi)
    # In tree-gravity units g2 / (8*pi*G_N*Lambda^2) and c_hat_20 / (8*pi*G_N*Lambda^2) = 2 * g2/(8pi G_N)
    g2_tree_equiv_bound = grav_over_g2_GN / (8.0 * math.pi)
    c_hat_20_tree_equiv_bound = 2.0 * g2_tree_equiv_bound

    g2_wall_frac = abs(g2_wall_moment / g2_moment)
    g3_wall_frac = abs(g3_wall_moment / g3_moment)

    out: dict[str, Any] = {
        "Y0_Lambda": Y0,
        "k_max_over_Lambda": k_max,
        "q_max_over_Lambda": q_max,
        "a_shape": a_shape,
        "modes": list(modes),
        "analyticity_valid": analyticity_valid,
        "eq_5_37_checks": {
            "pole_safe": eq_5_37_pole_safe,
            "mode_window": eq_5_37_mode_window,
            "support_bound": eq_5_37_support,
        },
        "g2_moment": float(g2_moment),
        "g3_moment": float(g3_moment),
        "grav_moment_per_GN": float(grav_t_spectral),
        "g3_over_g2_coeff": float(g3_ratio),
        "bound_coeff_per_GN": float(grav_over_g2_GN),
        "effective_log_replacement_vs_80pi": float(eff_log_factor),
        "abs_g2_tree_equiv_bound": float(g2_tree_equiv_bound),
        "abs_c_hat_20_tree_equiv_bound": float(c_hat_20_tree_equiv_bound),
        "g2_wall_layer_fraction": float(g2_wall_frac),
        "g3_wall_layer_fraction": float(g3_wall_frac),
    }

    if cross_check_quadrature:
        # Independent 2D Gauss-Legendre spatial quadrature splitting at the diagonal kink y' = y
        yx, yw = np.polynomial.legendre.leggauss(40)
        y_pts = 0.5 * Y0 * (yx + 1.0)
        y_wts = 0.5 * Y0 * yw
        sx, sw = np.polynomial.legendre.leggauss(32)

        qx, qw = np.polynomial.legendre.leggauss(40)
        q_pts = 0.5 * q_max * (qx + 1.0)
        q_wts = 0.5 * q_max * qw

        def _g_dd(q_val: float, y_lt: np.ndarray, y_gt: np.ndarray) -> np.ndarray:
            qY = q_val * Y0
            if qY < 1e-6:
                return y_lt * (Y0 - y_gt) / Y0
            e1 = np.exp(-q_val * (y_gt - y_lt))
            e2 = np.exp(-q_val * (y_lt + y_gt))
            e3 = np.exp(-q_val * (2.0 * Y0 - y_lt - y_gt))
            e4 = np.exp(-q_val * (2.0 * Y0 - y_gt + y_lt))
            return (e1 - e2 - e3 + e4) / (2.0 * q_val * (1.0 - math.exp(-2.0 * qY)))

        def _u_eval(n: int, y_arr: np.ndarray) -> np.ndarray:
            return math.sqrt(2.0 / Y0) * np.sin(n * math.pi * y_arr / Y0)

        # Precompute y' sub-grids [0, y_i] and [y_i, Y0] for each outer y_i
        grav_quad = 0.0
        for q_val, qw_val in zip(q_pts, q_wts):
            # Precompute active mode-pair weights for this q_val
            pair_weights: dict[tuple[int, int, int, int], float] = {}
            for n1 in modes:
                for n2 in modes:
                    for n3 in modes:
                        for n4 in modes:
                            c_prod = c_n[n1] * c_n[n2] * c_n[n3] * c_n[n4]
                            d_val = (k_vals[n1] ** 2 - k_vals[n3] ** 2) ** 2 + (k_vals[n2] ** 2 - k_vals[n4] ** 2) ** 2
                            r_val = math.sqrt(q_val * q_val + d_val)
                            if r_val < q_max:
                                pair_weights[(n1, n2, n3, n4)] = c_prod * ((1.0 - r_val / q_max) ** 3)

            # Evaluate inner y' integral smoothly on [0, y] and [y, Y0]
            spatial_val = 0.0
            for y_i, wy_i in zip(y_pts, y_wts):
                yp_lo = 0.5 * y_i * (sx + 1.0)
                wp_lo = 0.5 * y_i * sw
                yp_hi = y_i + 0.5 * (Y0 - y_i) * (sx + 1.0)
                wp_hi = 0.5 * (Y0 - y_i) * sw
                yp_all = np.concatenate([yp_lo, yp_hi])
                wp_all = np.concatenate([wp_lo, wp_hi])
                y_lt = np.minimum(y_i, yp_all)
                y_gt = np.maximum(y_i, yp_all)
                g_vec = _g_dd(q_val, y_lt, y_gt)
                u_i = {n: math.sqrt(2.0 / Y0) * math.sin(n * math.pi * y_i / Y0) for n in modes}
                u_p = {n: _u_eval(n, yp_all) for n in modes}
                cq_vec = np.zeros_like(yp_all)
                for (n1, n2, n3, n4), wt in pair_weights.items():
                    cq_vec += (wt * u_i[n1] * u_i[n3]) * (u_p[n2] * u_p[n4])
                spatial_val += wy_i * float(np.dot(wp_all, cq_vec * g_vec))
            grav_quad += 16.0 * math.pi * qw_val * spatial_val

        rel_diff = abs(grav_quad - grav_t_spectral) / abs(grav_t_spectral)
        out["independent_2d_quadrature_grav_per_GN"] = float(grav_quad)
        out["spectral_vs_2d_quad_rel_diff"] = float(rel_diff)

    return out


def run_task_m3(gate: dict[str, Any]) -> dict[str, Any]:
    """Run Task M3: Dong benchmark reproduction + Eq. (5.37) parameter optimization."""
    pub = gate["normalization_bridge"]["dong_2610_19149"]
    benchmark = evaluate_dd_strip(
        Y0_Lambda=pub["published_strip_params"]["Y0_Lambda"],
        k_max_over_Lambda=pub["published_strip_params"]["k_max_over_Lambda"],
        q_max_over_Lambda=pub["published_strip_params"]["q_max_over_Lambda"],
        a_shape=pub["published_strip_params"]["a_shape"],
        modes=tuple(pub["published_strip_params"]["modes"]),
        m_spectral_max=101,
        cross_check_quadrature=True,
    )

    # Also test Dong's stable-single-mode benchmark (Y0*Lambda = 375, k_max = 2pi/Y0, n = 1)
    single_mode_bench = evaluate_dd_strip(
        Y0_Lambda=375.0,
        k_max_over_Lambda=2.0 * math.pi / 375.0,
        q_max_over_Lambda=1.0 / math.sqrt(2.0),
        a_shape=0.5,
        modes=(1,),
        m_spectral_max=101,
        cross_check_quadrature=False,
    )

    # Parameter scan inside Eq. (5.37) analyticity window
    scan_rows = []
    max_wall_leak = float(gate["tasks"]["M3_DD_STRIP"]["pass_criteria"]["wall_layer_leakage_max"])
    for Y0_val in gate["tasks"]["M3_DD_STRIP"]["Y0_Lambda_scan"]:
        # Choose k_max right below 5*pi/Y0 (staying inside 3*pi/Y0 < k_max < 5*pi/Y0 and 4*k_max^2 + q_max^2 <= 1)
        k_lo = 3.0 * math.pi / Y0_val
        k_hi = min(4.95 * math.pi / Y0_val, math.sqrt(max(0.0, 0.25 * (1.0 - 0.5))))
        if k_hi <= k_lo * 1.02:
            continue
        for k_frac in (0.5, 0.85, 0.98):
            k_max_val = k_lo + k_frac * (k_hi - k_lo)
            q_max_val = min(math.sqrt(max(0.0, 1.0 - 4.0 * k_max_val * k_max_val)), 0.85)
            for a_val in gate["tasks"]["M3_DD_STRIP"]["a_shape_scan"]:
                row = evaluate_dd_strip(
                    Y0_Lambda=float(Y0_val),
                    k_max_over_Lambda=float(k_max_val),
                    q_max_over_Lambda=float(q_max_val),
                    a_shape=float(a_val),
                    modes=(1, 3),
                    m_spectral_max=61,
                    cross_check_quadrature=False,
                )
                row["passes_wall_leakage"] = bool(
                    row["g2_wall_layer_fraction"] <= max_wall_leak
                    and row["g3_wall_layer_fraction"] <= max_wall_leak
                )
                scan_rows.append(row)

    valid_scan = [
        r for r in scan_rows if r["analyticity_valid"] and r["passes_wall_leakage"]
    ]
    best_opt = min(valid_scan, key=lambda r: r["bound_coeff_per_GN"]) if valid_scan else None

    # Compare benchmark reproduction against Dong published numbers
    rel_err_541 = abs(benchmark["g2_moment"] - pub["published_eq_5_41_g2_moment"]) / pub["published_eq_5_41_g2_moment"]
    rel_err_543 = abs(benchmark["grav_moment_per_GN"] - pub["published_eq_5_43_grav_moment"]) / pub["published_eq_5_43_grav_moment"]
    rel_err_453 = abs(benchmark["effective_log_replacement_vs_80pi"] - pub["published_effective_log_replacement"]) / pub["published_effective_log_replacement"]

    crit = gate["tasks"]["M3_DD_STRIP"]["pass_criteria"]
    repro_ok = bool(
        rel_err_541 <= crit["reproduce_eq_5_41_rel_tol"]
        and rel_err_543 <= crit["reproduce_eq_5_43_rel_tol"]
        and rel_err_453 <= crit["reproduce_eq_5_44_4_53_rel_tol"]
        and benchmark["g2_wall_layer_fraction"] <= crit["wall_layer_leakage_max"]
        and benchmark["spectral_vs_2d_quad_rel_diff"] < 1e-4
    )

    grade = "PASS" if repro_ok else "PARTIAL"

    return {
        "grade": grade,
        "published_benchmark_reproduction": benchmark,
        "single_mode_Y0_375_benchmark": single_mode_bench,
        "reproduction_rel_errors": {
            "eq_5_41_g2_moment": float(rel_err_541),
            "eq_5_43_grav_moment": float(rel_err_543),
            "eq_5_44_eff_log_4_53": float(rel_err_453),
        },
        "optimized_dd_strip": best_opt,
        "scan_count": len(scan_rows),
        "valid_scan_count": len(valid_scan),
        "top_5_scan_rows": sorted(valid_scan, key=lambda r: r["bound_coeff_per_GN"])[:5],
    }
