"""Task M2: IR-finite stripped amplitude M_E dispersive positivity optimization.

Implements:
1. Bellazzini-Berman-Isabella-Riva-Romano-Sciotti (arXiv:2512.13780v2) stu-symmetric
   scalar + gravity dispersive functional psi(q) on [0, q_max = M/sqrt(3)],
   optimizing a0 = psi'(0) via iterative cutting-plane LP with L1 smoothness control
   and unaliased large-b Hankel-tail certification.
2. Extension to 4-graviton MHV stripped amplitude B4 sum rule with both s-channel
   d^J_{0,0} (even J >= 0) and u-channel d^J_{4,4} (J >= 4) partial waves, plus exact
   one-loop IR-log scaling comparison against Erratum-41 (X21G) Parseval floors.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.integrate import quad
from scipy.optimize import linprog
from scipy.special import eval_jacobi, eval_legendre, j0


def _basis_values(q: np.ndarray, q_max: float, degree: int, edge_power: int) -> np.ndarray:
    """Evaluate basis psi_k(q) = q * (1 - q/q_max)^edge_power * (q/q_max)^k for k=0..degree."""
    u = q / q_max
    env = q * ((1.0 - u) ** edge_power)
    powers = np.vstack([u**k for k in range(degree + 1)])
    return env[None, :] * powers


def _basis_moments(q_max: float, degree: int, edge_power: int, power_q: int) -> np.ndarray:
    """Exact analytic integral int_0^{q_max} q^{power_q} psi_k(q) dq using Beta function."""
    out = np.zeros(degree + 1, dtype=float)
    p = edge_power
    for k in range(degree + 1):
        a = power_q + k + 2
        beta_val = math.factorial(a - 1) * math.factorial(p) / math.factorial(a + p)
        out[k] = (q_max ** (power_q + 2)) * beta_val
    return out


def _wigner_d_44(J: int, cos_theta: np.ndarray) -> np.ndarray:
    """Exact Wigner d^J_{4,4}(cos theta) = ((1+cos_theta)/2)^4 * P^{(0,8)}_{J-4}(cos theta)."""
    if J < 4:
        return np.zeros_like(cos_theta)
    return (((1.0 + cos_theta) * 0.5) ** 4) * eval_jacobi(J - 4, 0, 8, cos_theta)


def _eval_hankel_unaliased(
    coeffs: np.ndarray,
    q_max: float,
    edge_power: int,
    b_vals: np.ndarray,
) -> np.ndarray:
    """Evaluate H(b) = int_0^{q_max} psi(q) J_0(b q) dq without quadrature aliasing."""
    b_max = float(np.max(b_vals)) if len(b_vals) else 1.0
    # Nyquist-safe Gauss-Legendre order: > 1.6 * b_max * q_max + 80
    n_gl = int(min(2400, max(160, math.ceil(1.6 * b_max * q_max) + 80)))
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_gl)
    q_gl = 0.5 * q_max * (gl_x + 1.0)
    w_gl = 0.5 * q_max * gl_w
    psi_gl = coeffs @ _basis_values(q_gl, q_max, len(coeffs) - 1, edge_power)
    # Chunk over b_vals to keep peak RAM tiny
    out = np.empty(len(b_vals), dtype=float)
    chunk = 256
    for start in range(0, len(b_vals), chunk):
        bs = b_vals[start : start + chunk]
        out[start : start + chunk] = (w_gl * psi_gl) @ j0(np.outer(q_gl, bs))
    return out


def _hankel_tail_certificate(
    coeffs: np.ndarray,
    q_max: float,
    edge_power: int,
    b_check_max: float = 450.0,
) -> dict[str, Any]:
    """Certify large-b positivity of H(b) = int_0^{q_max} q f(q) J_0(b q) dq.

    For f(q) = (1 - q/q_max)^p * sum_k c_k (q/q_max)^k with p >= 2 (so f(Q)=f'(Q)=0):
    Exact integration by parts with |J_0(x)| <= 1 and |J_1(x)| <= 1/sqrt(x) (x > 0) gives:
      H(b) = -f'(0) / b^3 + R(b),
      |R(b)| <= C_35 / b^(7/2) + C_4 / b^4   for all b > 0,
    where:
      C_35 = sqrt(Q) * |f''(Q)|   (identically 0 when p >= 3),
      C_4  = 2|f'(0)|/Q + |Q r'(Q)| + int_0^Q |(q r'(q))'| dq,
      r(q) = ((q f'(q))' - f'(0))/q.
    Solving -f'(0) * u^2 - C_35 * u - C_4 = 0 for u = sqrt(b) gives an exact threshold
    b_cert above which H(b) > 0 is guaranteed for all b in [b_cert, infinity).
    """
    one_minus_u = np.array([1.0, -1.0], dtype=float)
    env_asc = np.array([1.0], dtype=float)
    for _ in range(edge_power):
        env_asc = np.convolve(env_asc, one_minus_u)
    f_asc = np.convolve(env_asc, coeffs)

    def poly_deriv_asc(p_asc: np.ndarray) -> np.ndarray:
        if len(p_asc) <= 1:
            return np.array([0.0])
        idx = np.arange(1, len(p_asc), dtype=float)
        return p_asc[1:] * idx

    def eval_asc(p_asc: np.ndarray, u: np.ndarray) -> np.ndarray:
        val = np.zeros_like(u)
        for k in range(len(p_asc) - 1, -1, -1):
            val = val * u + p_asc[k]
        return val

    f1_u = poly_deriv_asc(f_asc)
    f2_u = poly_deriv_asc(f1_u)
    f_prime_0 = float(f1_u[0] / q_max)
    f_pp_Q = float(np.sum(f2_u) / (q_max**2)) if edge_power == 2 else 0.0
    lead_b3_coeff = -f_prime_0

    g_u_asc = np.zeros(max(len(f1_u), len(f2_u) + 1), dtype=float)
    g_u_asc[: len(f1_u)] += f1_u / q_max
    g_u_asc[1 : len(f2_u) + 1] += f2_u / q_max
    r_u_asc = g_u_asc[1:] / q_max
    r1_u_asc = poly_deriv_asc(r_u_asc)
    u_r1_asc = np.concatenate([[0.0], r1_u_asc])
    h2_u_asc = poly_deriv_asc(u_r1_asc) / q_max

    u_grid = np.linspace(0.0, 1.0, 2001)
    q_grid = u_grid * q_max
    qr1_at_Q = float(np.sum(r1_u_asc))
    l1_h2 = float(np.trapezoid(np.abs(eval_asc(h2_u_asc, u_grid)), q_grid))
    c35_bound = math.sqrt(q_max) * abs(f_pp_Q)
    c4_bound = (2.0 * abs(f_prime_0) / q_max) + abs(qr1_at_Q) + 1.01 * l1_h2

    if lead_b3_coeff > 0.0 and edge_power >= 2:
        # Positive root of lead * u^2 - c35 * u - c4 = 0 where u = sqrt(b)
        u_root = (c35_bound + math.sqrt(c35_bound**2 + 4.0 * lead_b3_coeff * c4_bound)) / (
            2.0 * lead_b3_coeff
        )
        b_cert: float | None = float(u_root * u_root)
    else:
        b_cert = None

    b_hi = (
        max(b_check_max, min(b_cert * 1.03, 2800.0))
        if b_cert is not None
        else b_check_max
    )
    b_dense = np.concatenate([
        np.linspace(0.0, 100.0, 1001),
        np.linspace(100.5, b_hi, max(300, int((b_hi - 100.0) * 1.5))),
    ])
    H_vals = _eval_hankel_unaliased(coeffs, q_max, edge_power, b_dense)
    min_H_dense = float(np.min(H_vals))
    b_at_min = float(b_dense[int(np.argmin(H_vals))])

    certified_all_b = bool(
        edge_power >= 2
        and lead_b3_coeff > 0.0
        and b_cert is not None
        and b_cert <= b_hi
        and min_H_dense >= -1e-9
    )

    return {
        "lead_b3_coeff": lead_b3_coeff,
        "c35_boundary_bound": float(c35_bound),
        "c4_remainder_bound": float(c4_bound),
        "b_cert_threshold": b_cert,
        "b_checked_max": float(b_hi),
        "min_H_dense": min_H_dense,
        "b_at_min_H": b_at_min,
        "certified_all_b_positive": certified_all_b,
    }


def optimize_scalar_gr_stripped(
    degree: int = 10,
    edge_power: int = 2,
    eliminate_c31: bool = True,
    margin: float = 2e-6,
    l1_reg: float = 1e-5,
    coeff_box: float = 1500.0,
    edge_p1_cap: float = 25.0,
) -> dict[str, Any]:
    """Optimize Bellazzini et al. (2512.13780v2) stu-symmetric gravity functional psi(q).

    Uses iterative cutting-plane LP with L1 smoothness control and boundary |P(1)| cap
    so both finite-(s, ell) positivity AND the exact analytic large-b Hankel tail
    certificate hold simultaneously.
    """
    q_max = 1.0 / math.sqrt(3.0)
    n_k = degree + 1
    gl_x, gl_w = np.polynomial.legendre.leggauss(180)
    q_gl = 0.5 * q_max * (gl_x + 1.0)
    w_gl = 0.5 * q_max * gl_w
    basis_gl = _basis_values(q_gl, q_max, degree, edge_power)

    n_vars = n_k + degree
    m0 = _basis_moments(q_max, degree, edge_power, 0)
    eq_rows = [np.concatenate([m0, np.zeros(degree)])]
    eq_rhs = [1.0]
    if eliminate_c31:
        m2 = _basis_moments(q_max, degree, edge_power, 2)
        eq_rows.append(np.concatenate([m2, np.zeros(degree)]))
        eq_rhs.append(0.0)
    A_eq = np.vstack(eq_rows)
    b_eq = np.array(eq_rhs, dtype=float)

    rows = []
    rhs = []
    for k in range(1, n_k):
        r1 = np.zeros(n_vars)
        r1[k] = 1.0
        r1[n_k + k - 1] = -1.0
        rows.append(r1)
        rhs.append(0.0)
        r2 = np.zeros(n_vars)
        r2[k] = -1.0
        r2[n_k + k - 1] = -1.0
        rows.append(r2)
        rhs.append(0.0)

    # For edge_power == 2, keep |P(1)| = |sum_k c_k| <= edge_p1_cap so f''(Q) stays tiny
    if edge_power == 2 and edge_p1_cap is not None:
        r_hi = np.zeros(n_vars)
        r_hi[:n_k] = 1.0
        rows.append(r_hi)
        rhs.append(edge_p1_cap)
        r_lo = np.zeros(n_vars)
        r_lo[:n_k] = -1.0
        rows.append(r_lo)
        rhs.append(edge_p1_cap)

    def add_s_ell(s_val: float, ell: int) -> None:
        cos_th = np.sqrt((s_val - 3.0 * q_gl**2) / (s_val + q_gl**2))
        pref = (3.0 * q_gl**2 + 2.0 * s_val) / s_val
        kern = pref * eval_legendre(ell, cos_th) * w_gl
        r = np.zeros(n_vars)
        r[:n_k] = -(basis_gl @ kern)
        rows.append(r)
        rhs.append(-margin / (1.0 + 0.02 * ell))

    def add_b(b_val: float) -> None:
        kern = 2.0 * j0(b_val * q_gl) * w_gl
        r = np.zeros(n_vars)
        r[:n_k] = -(basis_gl @ kern)
        rows.append(r)
        rhs.append(-margin / (1.0 + (b_val / 10.0) ** 3))

    s_grid = np.concatenate([
        np.array([1.0, 1.02, 1.05, 1.1, 1.2, 1.35, 1.5, 1.75, 2.0, 2.5, 3.5, 5.0, 8.0, 14.0]),
        np.geomspace(22.0, 5000.0, 14),
    ])
    ells = list(range(0, 44, 2)) + [50, 60, 72, 90]
    for s_val in s_grid:
        for ell in ells:
            add_s_ell(float(s_val), int(ell))

    b_grid = np.concatenate([np.linspace(0.5, 80.0, 160), np.geomspace(82.0, 400.0, 80)])
    for b_val in b_grid:
        add_b(float(b_val))

    # Strictly positive leading 1/b^3 tail: -f'(0) = (p*c0 - c1)/q_max >= 12.0
    tail_r = np.zeros(n_vars)
    tail_r[0] = -edge_power / q_max
    if degree >= 1:
        tail_r[1] = 1.0 / q_max
    rows.append(tail_r)
    rhs.append(-12.0)

    c_obj = np.zeros(n_vars, dtype=float)
    c_obj[0] = 1.0
    c_obj[n_k:] = l1_reg

    bounds = [(0.0, 5000.0)] + [(-coeff_box, coeff_box)] * degree + [(0.0, coeff_box)] * degree

    s_val_grid = np.concatenate([np.linspace(1.0, 2.5, 25), np.geomspace(2.7, 10000.0, 35)])
    ells_val = list(range(0, 102, 2))
    b_val_dense = np.concatenate([
        np.linspace(0.25, 200.0, 800),
        np.linspace(201.0, 1400.0, 600),
    ])

    coeffs = None
    for _round in range(12):
        A_ub = np.vstack(rows)
        b_ub = np.array(rhs, dtype=float)
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        if not res.success:
            return {
                "success": False,
                "message": str(res.message),
                "degree": degree,
                "edge_power": edge_power,
                "eliminate_c31": eliminate_c31,
            }
        coeffs = res.x[:n_k]
        psi_gl = coeffs @ basis_gl

        added = 0
        viol_p: list[tuple[float, float, int]] = []
        for s_val in s_val_grid:
            cos_th = np.sqrt((s_val - 3.0 * q_gl**2) / (s_val + q_gl**2))
            pref = (3.0 * q_gl**2 + 2.0 * s_val) / s_val
            for ell in ells_val:
                val = float(np.dot(w_gl * psi_gl * pref, eval_legendre(ell, cos_th)))
                if val < -1e-9:
                    viol_p.append((val, float(s_val), int(ell)))
        viol_p.sort(key=lambda t: t[0])
        for _, sv, el in viol_p[:4]:
            add_s_ell(sv, el)
            added += 1

        H_check = _eval_hankel_unaliased(coeffs, q_max, edge_power, b_val_dense)
        neg_idx = np.where(H_check < -1e-9)[0]
        if len(neg_idx) > 0:
            order = neg_idx[np.argsort(H_check[neg_idx])]
            chosen: list[float] = []
            for idx in order:
                bv = float(b_val_dense[int(idx)])
                if all(abs(bv - prev) > 0.75 for prev in chosen):
                    add_b(bv)
                    chosen.append(bv)
                    added += 1
                    if len(chosen) >= 6:
                        break

        if added == 0:
            break

    assert coeffs is not None
    a0_opt = float(coeffs[0])

    # Final independent validation with higher-order quadrature
    gl_x2, gl_w2 = np.polynomial.legendre.leggauss(200)
    q_gl2 = 0.5 * q_max * (gl_x2 + 1.0)
    w_gl2 = 0.5 * q_max * gl_w2
    psi_gl2 = coeffs @ _basis_values(q_gl2, q_max, degree, edge_power)

    min_P = float("inf")
    worst_s = 1.0
    worst_l = 0
    for s_val in s_val_grid:
        cos_th = np.sqrt((s_val - 3.0 * q_gl2**2) / (s_val + q_gl2**2))
        pref = (3.0 * q_gl2**2 + 2.0 * s_val) / s_val
        for ell in ells_val:
            val = float(np.dot(w_gl2 * psi_gl2 * pref, eval_legendre(ell, cos_th)))
            if val < min_P:
                min_P = val
                worst_s = float(s_val)
                worst_l = int(ell)

    tail_cert = _hankel_tail_certificate(coeffs, q_max, edge_power, b_check_max=450.0)

    def _finite_pole_integrand(q_scalar: float) -> float:
        u = q_scalar / q_max
        env = (1.0 - u) ** edge_power
        poly = sum(coeffs[k] * (u**k) for k in range(n_k))
        return (env * poly - a0_opt) / q_scalar

    finite_pole_part, _ = quad(_finite_pole_integrand, 0.0, q_max, epsabs=1e-12, epsrel=1e-12)

    return {
        "success": True,
        "degree": degree,
        "edge_power": edge_power,
        "eliminate_c31": eliminate_c31,
        "q_max": q_max,
        "a0_optimal": a0_opt,
        "norm_int_psi": float(np.dot(m0, coeffs)),
        "moment_q2_psi": float(np.dot(_basis_moments(q_max, degree, edge_power, 2), coeffs)),
        "finite_pole_part": float(finite_pole_part),
        "min_P_validation": float(min_P),
        "worst_validation_s": worst_s,
        "worst_validation_ell": worst_l,
        "max_abs_coeff": float(np.max(np.abs(coeffs))),
        "tail_certificate": tail_cert,
        "coeffs": [float(v) for v in coeffs],
    }


def optimize_mhv_graviton_stripped(
    q_max: float = 0.75,
    degree: int = 10,
    edge_power: int = 3,
    eliminate_g2: bool = True,
    eliminate_g4: bool = False,
    margin: float = 2e-6,
    l1_reg: float = 2e-4,
    coeff_box: float = 2500.0,
) -> dict[str, Any]:
    """Optimize IR-finite stripped functional psi(q) for 4-graviton MHV B4 sum rule."""
    n_k = degree + 1
    n_vars = n_k + degree
    gl_x, gl_w = np.polynomial.legendre.leggauss(140)
    q_gl = 0.5 * q_max * (gl_x + 1.0)
    w_gl = 0.5 * q_max * gl_w
    basis_gl = _basis_values(q_gl, q_max, degree, edge_power)

    m0 = _basis_moments(q_max, degree, edge_power, 0)
    eq_rows = [np.concatenate([m0, np.zeros(degree)])]
    eq_rhs = [1.0]
    if eliminate_g2:
        eq_rows.append(np.concatenate([_basis_moments(q_max, degree, edge_power, 4), np.zeros(degree)]))
        eq_rhs.append(0.0)
    if eliminate_g4:
        eq_rows.append(np.concatenate([_basis_moments(q_max, degree, edge_power, 8), np.zeros(degree)]))
        eq_rhs.append(0.0)
    A_eq = np.vstack(eq_rows)
    b_eq = np.array(eq_rhs, dtype=float)

    rows = []
    rhs = []
    for k in range(1, n_k):
        r1 = np.zeros(n_vars)
        r1[k] = 1.0
        r1[n_k + k - 1] = -1.0
        rows.append(r1)
        rhs.append(0.0)
        r2 = np.zeros(n_vars)
        r2[k] = -1.0
        r2[n_k + k - 1] = -1.0
        rows.append(r2)
        rhs.append(0.0)

    def add_pp(s_val: float, J: int) -> None:
        cos_th = 1.0 - 2.0 * (q_gl**2) / s_val
        kern = eval_legendre(J, cos_th) * w_gl
        r = np.zeros(n_vars)
        r[:n_k] = -(basis_gl @ kern)
        rows.append(r)
        rhs.append(-margin / (1.0 + 0.02 * J))

    def add_pm(s_val: float, J: int) -> None:
        cos_th = 1.0 - 2.0 * (q_gl**2) / s_val
        u_weight = (s_val / (s_val - q_gl**2)) ** 5
        kern = u_weight * _wigner_d_44(J, cos_th) * w_gl
        r = np.zeros(n_vars)
        r[:n_k] = -(basis_gl @ kern)
        rows.append(r)
        rhs.append(-margin / (1.0 + 0.02 * J))

    def add_b(b_val: float) -> None:
        kern = j0(b_val * q_gl) * w_gl
        r = np.zeros(n_vars)
        r[:n_k] = -(basis_gl @ kern)
        rows.append(r)
        rhs.append(-margin / (1.0 + (b_val / 10.0) ** 3))

    s_grid = np.concatenate([
        np.array([1.0, 1.03, 1.08, 1.15, 1.25, 1.4, 1.6, 2.0, 2.8, 4.0, 6.5, 12.0]),
        np.geomspace(20.0, 4000.0, 12),
    ])
    ells_pp = list(range(0, 38, 2)) + [44, 54, 66]
    ells_pm = list(range(4, 30, 1)) + [34, 42, 54, 66]
    for s_val in s_grid:
        for J in ells_pp:
            add_pp(float(s_val), int(J))
        for J in ells_pm:
            add_pm(float(s_val), int(J))

    b_grid = np.concatenate([np.linspace(0.5, 60.0, 120), np.geomspace(62.0, 350.0, 70)])
    for b_val in b_grid:
        add_b(float(b_val))

    tail_r = np.zeros(n_vars)
    tail_r[0] = -edge_power / q_max
    if degree >= 1:
        tail_r[1] = 1.0 / q_max
    rows.append(tail_r)
    rhs.append(-30.0)

    c_obj = np.zeros(n_vars, dtype=float)
    c_obj[0] = 1.0
    c_obj[n_k:] = l1_reg
    bounds = [(0.0, 5000.0)] + [(-coeff_box, coeff_box)] * degree + [(0.0, coeff_box)] * degree

    s_val_grid = np.concatenate([np.linspace(1.0, 2.2, 17), np.geomspace(2.5, 8000.0, 25)])
    b_val_dense = np.linspace(0.5, 450.0, 900)

    coeffs = None
    for _round in range(5):
        A_ub = np.vstack(rows)
        b_ub = np.array(rhs, dtype=float)
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        if not res.success:
            return {
                "success": False,
                "message": str(res.message),
                "q_max": q_max,
                "degree": degree,
                "eliminate_g2": eliminate_g2,
                "eliminate_g4": eliminate_g4,
            }
        coeffs = res.x[:n_k]
        psi_gl = coeffs @ basis_gl

        added = 0
        worst_pp = 0.0
        worst_pp_pair = None
        worst_pm = 0.0
        worst_pm_pair = None
        for s_val in s_val_grid:
            cos_th = 1.0 - 2.0 * (q_gl**2) / s_val
            u_weight = (s_val / (s_val - q_gl**2)) ** 5
            for J in range(0, 82, 2):
                v = float(np.dot(w_gl * psi_gl, eval_legendre(J, cos_th)))
                if v < worst_pp:
                    worst_pp = v
                    worst_pp_pair = (float(s_val), int(J))
            for J in range(4, 82):
                v = float(np.dot(w_gl * psi_gl * u_weight, _wigner_d_44(J, cos_th)))
                if v < worst_pm:
                    worst_pm = v
                    worst_pm_pair = (float(s_val), int(J))
        if worst_pp_pair is not None and worst_pp < -1e-9:
            add_pp(*worst_pp_pair)
            added += 1
        if worst_pm_pair is not None and worst_pm < -1e-9:
            add_pm(*worst_pm_pair)
            added += 1

        H_check = _eval_hankel_unaliased(coeffs, q_max, edge_power, b_val_dense)
        idx_min = int(np.argmin(H_check))
        if float(H_check[idx_min]) < -1e-9:
            add_b(float(b_val_dense[idx_min]))
            added += 1
        if added == 0:
            break

    assert coeffs is not None
    a0_opt = float(coeffs[0])

    gl_x2, gl_w2 = np.polynomial.legendre.leggauss(200)
    q_gl2 = 0.5 * q_max * (gl_x2 + 1.0)
    w_gl2 = 0.5 * q_max * gl_w2
    psi_gl2 = coeffs @ _basis_values(q_gl2, q_max, degree, edge_power)

    min_pp = float("inf")
    min_pm = float("inf")
    for s_val in s_val_grid:
        cos_th = 1.0 - 2.0 * (q_gl2**2) / s_val
        u_weight = (s_val / (s_val - q_gl2**2)) ** 5
        for J in range(0, 82, 2):
            v = float(np.dot(w_gl2 * psi_gl2, eval_legendre(J, cos_th)))
            if v < min_pp:
                min_pp = v
        for J in range(4, 82):
            v = float(np.dot(w_gl2 * psi_gl2 * u_weight, _wigner_d_44(J, cos_th)))
            if v < min_pm:
                min_pm = v

    tail_cert = _hankel_tail_certificate(coeffs, q_max, edge_power, b_check_max=450.0)

    return {
        "success": True,
        "q_max": q_max,
        "degree": degree,
        "edge_power": edge_power,
        "eliminate_g2": eliminate_g2,
        "eliminate_g4": eliminate_g4,
        "a0_optimal": a0_opt,
        "norm_int_psi": float(np.dot(m0, coeffs)),
        "moment_q4_psi": float(np.dot(_basis_moments(q_max, degree, edge_power, 4), coeffs)),
        "moment_q8_psi": float(np.dot(_basis_moments(q_max, degree, edge_power, 8), coeffs)),
        "min_P_pp_validation": float(min_pp),
        "min_P_pm_validation": float(min_pm),
        "max_abs_coeff": float(np.max(np.abs(coeffs))),
        "tail_certificate": tail_cert,
        "coeffs": [float(v) for v in coeffs],
    }


def compute_mhv_b4_oneloop_ir_slope(q_samples: list[float] | None = None) -> dict[str, Any]:
    """Compute exact 1-loop IR-log coefficient of B4(q) and verify against X21G S3-Beta22."""
    if q_samples is None:
        q_samples = [0.02, 0.05, 0.1, 0.2, 0.35]

    rows = []
    n_theta = 4096
    dtheta = 2.0 * math.pi / n_theta
    theta_mid = np.linspace(0.0, 2.0 * math.pi, n_theta, endpoint=False) + 0.5 * dtheta

    for q in q_samples:
        q2 = q * q
        R = 1.0 - 0.5 * q2
        s_m = 0.5 * q2 + R * np.exp(1j * theta_mid)
        u_m = q2 - s_m
        ds_m = (R * np.exp(1j * theta_mid) * dtheta) / (2.0 * math.pi)

        num = s_m * np.log(-s_m) - q2 * math.log(q2) + u_m * np.log(-u_m)
        f_B = num / (-math.pi * q2 * s_m * u_m)
        b4_B = complex(np.sum(ds_m * f_B / s_m))

        rows.append({
            "q": q,
            "q2": q2,
            "b4_B_real": float(b4_B.real),
            "b4_B_imag": float(b4_B.imag),
            "q2_times_b4_B": float(q2 * b4_B.real),
            "q2_times_b4_B_over_log_q2": float(q2 * b4_B.real / math.log(1.0 / q2)),
        })

    a_x, b_x = 1.0 / 2500.0, 0.25
    v_gl, vw_gl = np.polynomial.legendre.leggauss(48)
    v_pts = 0.5 * (v_gl + 1.0)
    v_wts = 0.5 * vw_gl * 30.0 * (v_pts**2) * ((1.0 - v_pts) ** 2)
    s_b_check = 0.0
    th_m = np.linspace(0.0, 2.0 * math.pi, 1024, endpoint=False) + math.pi / 1024.0
    dth = 2.0 * math.pi / 1024.0
    for vp, vw in zip(v_pts, v_wts):
        q2 = a_x + (b_x - a_x) * vp
        R = 1.0 - 0.5 * q2
        s_m = 0.5 * q2 + R * np.exp(1j * th_m)
        u_m = q2 - s_m
        ds_m = (R * np.exp(1j * th_m) * dth) / (2.0 * math.pi)
        f_B = (s_m * np.log(-s_m) - q2 * math.log(q2) + u_m * np.log(-u_m)) / (-math.pi * q2 * s_m * u_m)
        s_b_check += vw * float(np.sum(ds_m * f_B / s_m).real)

    return {
        "q_scaling_rows": rows,
        "x21g_s3_beta22_S_B_over_lambda_reproduced": float(s_b_check),
        "x21g_published_S_B_over_lambda": -6.875502,
        "abs_diff_vs_x21g": abs(abs(float(s_b_check)) - 6.875502),
    }


def run_task_m2(gate: dict[str, Any]) -> dict[str, Any]:
    """Run full Task M2 sweep across basis degrees and coupling/resolution grids."""
    degrees = [int(d) for d in gate["tasks"]["M2_STRIPPED_IR"]["basis_degrees"]]
    scalar_sweep_elim = []
    for deg in degrees:
        scalar_sweep_elim.append(
            optimize_scalar_gr_stripped(degree=deg, edge_power=2, eliminate_c31=True)
        )

    scalar_no_elim = optimize_scalar_gr_stripped(degree=10, edge_power=2, eliminate_c31=False)
    scalar_edge3 = optimize_scalar_gr_stripped(degree=10, edge_power=3, eliminate_c31=True)

    valid_scalars = [
        r for r in scalar_sweep_elim
        if r.get("success")
        and r["tail_certificate"]["certified_all_b_positive"]
        and r["min_P_validation"] >= -1e-7
    ]
    best_scalar = min(valid_scalars, key=lambda r: r["a0_optimal"]) if valid_scalars else None

    mhv_sweep = []
    for deg in [6, 8, 10, 12]:
        mhv_sweep.append(
            optimize_mhv_graviton_stripped(
                q_max=0.75, degree=deg, edge_power=3, eliminate_g2=True, eliminate_g4=False
            )
        )
    mhv_q05 = optimize_mhv_graviton_stripped(
        q_max=0.5, degree=10, edge_power=3, eliminate_g2=True, eliminate_g4=False
    )
    mhv_elim_g2_g4 = optimize_mhv_graviton_stripped(
        q_max=0.75, degree=12, edge_power=3, eliminate_g2=True, eliminate_g4=True
    )
    mhv_no_elim = optimize_mhv_graviton_stripped(
        q_max=0.75, degree=10, edge_power=3, eliminate_g2=False, eliminate_g4=False
    )

    valid_mhv = [
        r for r in mhv_sweep
        if r.get("success")
        and r["tail_certificate"]["certified_all_b_positive"]
        and r["min_P_pp_validation"] >= -1e-7
        and r["min_P_pm_validation"] >= -1e-7
    ]
    best_mhv = min(valid_mhv, key=lambda r: r["a0_optimal"]) if valid_mhv else None

    b4_loop_check = compute_mhv_b4_oneloop_ir_slope()

    corridor_rows = []
    a0_sc = best_scalar["a0_optimal"] if best_scalar else None
    a0_mhv = best_mhv["a0_optimal"] if best_mhv else None
    x21g_single_const = float(gate["erratum_41_baseline"]["single_row_parseval_floor_g0_lambda"])
    x21g_joint_const = float(gate["erratum_41_baseline"]["joint_numerical_floor_g0_lambda"])
    c_b_small_q = abs(b4_loop_check["q_scaling_rows"][0]["q2_times_b4_B_over_log_q2"])

    for lam in gate["tasks"]["M2_STRIPPED_IR"]["lambda_grid"]:
        for log_me in gate["tasks"]["M2_STRIPPED_IR"]["log_M_over_E_grid"]:
            G_E = lam * log_me
            eight_pi_GE = 8.0 * math.pi * G_E
            valid_window = bool(log_me >= 5.0 and eight_pi_GE <= 0.5)
            loop_factor = max(1.0 - (eight_pi_GE / (2.0 * math.pi**2)), 0.0)
            x21g_single = x21g_single_const / lam
            x21g_joint = x21g_joint_const / lam
            scalar_g0_min_abs = (
                float(a0_sc * log_me * loop_factor) if a0_sc is not None else None
            )
            mhv_1loop_neg_allowance = (
                float(2.0 * lam * a0_mhv * c_b_small_q * (log_me**3))
                if a0_mhv is not None
                else None
            )
            corridor_rows.append({
                "lambda": float(lam),
                "ln_M_over_E": float(log_me),
                "eight_pi_G_E": float(eight_pi_GE),
                "in_valid_scaling_window": valid_window,
                "scalar_abs_g0_tree_bound": scalar_g0_min_abs,
                "mhv_1loop_est_neg_allowance": mhv_1loop_neg_allowance,
                "x21g_single_row_floor": float(x21g_single),
                "x21g_joint_floor": float(x21g_joint),
                "scalar_improvement_vs_x21g_single": (
                    float(x21g_single / scalar_g0_min_abs)
                    if (scalar_g0_min_abs is not None and scalar_g0_min_abs > 0)
                    else None
                ),
                "scalar_improvement_vs_x21g_joint": (
                    float(x21g_joint / scalar_g0_min_abs)
                    if (scalar_g0_min_abs is not None and scalar_g0_min_abs > 0)
                    else None
                ),
            })

    a0_deg10 = next((r["a0_optimal"] for r in scalar_sweep_elim if r["degree"] == 10 and r["success"]), None)
    a0_deg12 = next((r["a0_optimal"] for r in scalar_sweep_elim if r["degree"] == 12 and r["success"]), None)
    scalar_conv_rel = abs(a0_deg12 - a0_deg10) / a0_deg12 if (a0_deg10 and a0_deg12) else None

    mhv_deg10 = next((r["a0_optimal"] for r in mhv_sweep if r["degree"] == 10 and r["success"]), None)
    mhv_deg12 = next((r["a0_optimal"] for r in mhv_sweep if r["degree"] == 12 and r["success"]), None)
    mhv_conv_rel = abs(mhv_deg12 - mhv_deg10) / mhv_deg12 if (mhv_deg10 and mhv_deg12) else None

    valid_1_800 = [
        r for r in corridor_rows
        if r["in_valid_scaling_window"]
        and abs(r["lambda"] - 0.00125) < 1e-9
        and r["scalar_abs_g0_tree_bound"] is not None
    ]
    best_valid_scalar_row = (
        min(valid_1_800, key=lambda r: r["scalar_abs_g0_tree_bound"]) if valid_1_800 else None
    )

    improves_65_7 = bool(best_scalar is not None and best_scalar["a0_optimal"] < 65.7)
    tail_ok = bool(best_scalar is not None and best_mhv is not None)
    mhv_conv_ok = bool(
        mhv_conv_rel is not None
        and mhv_conv_rel <= gate["tasks"]["M2_STRIPPED_IR"]["pass_criteria"]["mhv_graviton_extension_converged_rel"]
    )

    if improves_65_7 and tail_ok and mhv_conv_ok:
        grade = "PASS"
    elif tail_ok and mhv_conv_ok:
        grade = "PARTIAL"
    else:
        grade = "FAIL"

    return {
        "grade": grade,
        "scalar_published_unoptimized_a0": 65.7,
        "scalar_best_certified_a0": best_scalar["a0_optimal"] if best_scalar else None,
        "scalar_no_c31_elim_a0": scalar_no_elim["a0_optimal"] if scalar_no_elim.get("success") else None,
        "scalar_edge3_a0": scalar_edge3["a0_optimal"] if scalar_edge3.get("success") else None,
        "scalar_convergence_rel_10_to_12": float(scalar_conv_rel) if scalar_conv_rel is not None else None,
        "mhv_best_certified_a0_elim_g2": best_mhv["a0_optimal"] if best_mhv else None,
        "mhv_q05_elim_g2_a0": mhv_q05["a0_optimal"] if mhv_q05.get("success") else None,
        "mhv_elim_g2_g4_a0": mhv_elim_g2_g4["a0_optimal"] if mhv_elim_g2_g4.get("success") else None,
        "mhv_no_elim_a0": mhv_no_elim["a0_optimal"] if mhv_no_elim.get("success") else None,
        "mhv_convergence_rel_10_to_12": float(mhv_conv_rel) if mhv_conv_rel is not None else None,
        "best_valid_scalar_at_lambda_1_800": best_valid_scalar_row,
        "scalar_sweep_elim": scalar_sweep_elim,
        "mhv_sweep_elim_g2": mhv_sweep,
        "b4_oneloop_ir_check": b4_loop_check,
        "corridor_rows": corridor_rows,
    }
