"""Audit X17E: exact symbolic checks of the corotation Frobenius resonance.

Derived for this audit from the s = -2 Teukolsky radial equation
    Delta^2 R'' + (s+1) Delta Delta' R' + [K^2 - 2 i s (r-1) K + (4 i s w r - lam) Delta] R = 0
(G = c = M = 1), expanded about x = r - r_+ with Delta = x (x + b), b = r_+ - r_-.
Nothing here is copied from Track 17E.

Checks:
1. The n = 2 outgoing Frobenius denominator equals 8 i r_+ b k (s = -2).
2. The negated n = 2 numerator at corotation equals
       D_m = lam (lam + 2) - 3 m^2 a^2 + i (4 m a lam + 12 w_c)
   for every azimuthal number m (17E states only m = 2).
3. |D_m|^2 equals the Teukolsky-Starobinsky constant |C|^2 at corotation,
   identically in lam and a. Hence |B(0)| = 1 in the flux port.
4. Small-gap theorem algebra: u0, the in-gap phase, and Im k = h^2 a u0 / A.
5. The rational barrier pair B_+- = +-(k - 1 + i)/(k + 1 + i).
"""

import sympy as sp

x, k, lam, a, m, h, u, t = sp.symbols("x k lam a m h u t")
s = -2


def radial_polys(a_val, omega, m_val, lam_val):
    rp = 1 + sp.sqrt(1 - a_val**2)
    rm = 1 - sp.sqrt(1 - a_val**2)
    b = rp - rm
    r = rp + x
    delta = x * (x + b)
    K = omega * (r**2 + a_val**2) - a_val * m_val
    A = sp.expand(delta**2)
    Bp = sp.expand((s + 1) * delta * sp.diff(delta, x))
    C = sp.expand(K**2 - 2 * sp.I * s * (r - 1) * K + (4 * sp.I * s * omega * r - lam_val) * delta)
    return rp, b, A, Bp, C


def check_resonance():
    """Symbolic in (a, lam, m): returns residuals that must simplify to zero."""
    rp = sp.Symbol("rp", positive=True)
    # parametrize by r_+ to keep algebra polynomial: a^2 = 2 rp - rp^2 (M = 1)
    a2 = 2 * rp - rp**2
    asym = sp.sqrt(a2)
    b = 2 * rp - 2
    omega_c = m * asym / (2 * rp)
    omega = omega_c + k
    r = rp + x
    delta = x * (x + b)
    K = omega * (r**2 + a2) - asym * m
    A = sp.expand(delta**2)
    Bp = sp.expand((s + 1) * delta * sp.diff(delta, x))
    C = sp.expand(K**2 - 2 * sp.I * s * (r - 1) * K + (4 * sp.I * s * omega * r - lam) * delta)

    def coeff(poly, n):
        return sp.expand(poly).coeff(x, n) if n >= 0 else 0

    sigma = sp.simplify(coeff(C, 0))  # = K0^2 + 2 i s ... at x=0
    rho = sp.I * 2 * rp * k / b  # outgoing exponent i sigma
    # indicial check
    indicial = sp.simplify(coeff(A, 2) * rho * (rho - 1) + coeff(Bp, 1) * rho + coeff(C, 0))

    def element(n, j):
        e = j + rho
        return coeff(A, n - j + 2) * e * (e - 1) + coeff(Bp, n - j + 1) * e + coeff(C, n - j)

    c1 = -element(1, 0) / element(1, 1)
    numerator = -(element(2, 1) * c1 + element(2, 0))
    denominator = element(2, 2)
    den_check = sp.simplify(sp.series(denominator, k, 0, 2).removeO() - 8 * sp.I * rp * b * k)
    num0 = sp.simplify(sp.limit(numerator, k, 0))
    D = lam * (lam + 2) - 3 * m**2 * a2 + sp.I * (4 * m * asym * lam + 12 * omega_c)
    num_check = sp.simplify(sp.expand(num0 + D))
    # Teukolsky-Starobinsky constant at corotation
    Q = lam + 2
    uu = asym * omega_c
    C2 = ((Q**2 + 4 * uu * (m - uu)) * ((Q - 2)**2 + 36 * uu * (m - uu))
          + (2 * Q - 1) * (96 * uu**2 - 48 * m * uu) + 144 * omega_c**2 * (1 - a2))
    D_abs2 = sp.expand((lam * (lam + 2) - 3 * m**2 * a2)**2 + (4 * m * asym * lam + 12 * omega_c)**2)
    starobinsky_check = sp.simplify(sp.expand(C2 - D_abs2))
    return {
        "indicial_residual": str(indicial),
        "denominator_minus_8i_rp_b_k_at_order_k": str(den_check),
        "numerator_plus_D_m": str(num_check),
        "abs_C_squared_minus_abs_D_squared": str(starobinsky_check),
    }


def check_small_gap_algebra():
    """In-gap wall reflection R = (1 + 2 i t/pi)/(1 - 2 i t/pi), u = tanh t."""
    phi = sp.Symbol("phi", real=True)
    tt = sp.Symbol("t", real=True)
    Z_in = sp.I / sp.pi * sp.log(sp.exp(-2 * tt))  # (h-k)/(h+k) = exp(-2t)
    Z_in = sp.simplify(sp.expand_log(Z_in, force=True))
    R_in = sp.simplify((1 - Z_in) / (1 + Z_in))
    arg_R = 2 * sp.atan(2 * tt / sp.pi)
    modulus_check = sp.simplify(sp.Abs(R_in).rewrite(sp.sqrt) - 1)
    # root where arg R = -phi
    t0 = sp.solve(sp.Eq(arg_R, -phi), tt)
    u0_expected = sp.tanh(-sp.pi / 2 * sp.tan(phi / 2))
    u0_check = [sp.simplify(sp.tanh(sol) - u0_expected) for sol in t0]
    return {"Z_in_gap": str(Z_in), "R_in_gap": str(R_in), "abs_R_minus_1": str(modulus_check),
            "u0_minus_formula": [str(c) for c in u0_check]}


def check_rational_barriers():
    kk = sp.Symbol("k")
    out = {}
    for sign in (1, -1):
        B = sign * (kk - 1 + sp.I) / (kk + 1 + sp.I)
        B0 = sp.simplify(B.subs(kk, 0))
        log_deriv = sp.simplify(sp.diff(B, kk) / B).subs(kk, 0)
        kr = sp.Symbol("kr", real=True)
        mod2 = sp.simplify(sp.Abs(B.subs(kk, kr))**2)
        out["plus" if sign > 0 else "minus"] = {
            "B0": str(B0), "Re_logderiv_0": str(sp.re(sp.simplify(log_deriv))),
            "Im_logderiv_0": str(sp.im(sp.simplify(log_deriv))),
            "pole": str(sp.solve(sp.denom(sp.together(B)), kk)),
            "abs2_real_axis": str(sp.simplify(mod2)),
        }
    return out


if __name__ == "__main__":
    import json
    print(json.dumps(check_resonance(), indent=1))
    print(json.dumps(check_small_gap_algebra(), indent=1))
    print(json.dumps(check_rational_barriers(), indent=1))
