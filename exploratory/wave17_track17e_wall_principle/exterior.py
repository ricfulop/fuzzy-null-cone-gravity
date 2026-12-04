"""Independent spin -2 Kerr solver, with G=c=M=1 and exp(-i omega t).

Source: 439c56b:exploratory/wave16_audit_x16e_kerr_wall_response/exterior.py.
Track 17E parameterizes the scattering channel; the QNM entry point stays 2,2.

QNM recurrence obtained by substitution in the radial ODE. Scattering uses
local series and direct integration of three independent boundary solutions.
"""
from functools import lru_cache
from math import sqrt

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import solve_ivp
from scipy.optimize import root

S = -2
M_AZ = 2


@lru_cache
def cos_theta(size, m=M_AZ):
    base = max(abs(S), abs(m))
    ell = np.arange(base, base + size, dtype=float)
    main = -m * S / (ell * (ell + 1))
    j = ell[1:]
    off = np.sqrt((j**2 - m**2) * (j**2 - S**2)) / (j * np.sqrt(4*j**2 - 1))
    return np.diag(main) + np.diag(off, 1) + np.diag(off, -1)


def separation(spin, omega, size=24, *, ell=2, m=M_AZ):
    base = max(abs(S), abs(m))
    modes = np.arange(base, base + size)
    c = spin * omega
    cosine = cos_theta(size + 1, m)
    operator = (np.diag(modes*(modes+1) - S*(S+1)) +
                2*S*c*cosine[:-1, :-1] - c*c*(cosine @ cosine)[:-1, :-1])
    values = np.linalg.eigvals(operator)
    angular = sorted(values, key=lambda value: value.real)[ell - base]
    return angular + c*c - 2*m*c


def horizons(spin):
    gap = sqrt(1-spin*spin)
    return 1+gap, 1-gap


def potential(radius, delta, wave_number, omega, eigenvalue):
    return ((wave_number**2 - 2j*S*(radius-1)*wave_number)/delta
            + 4j*S*omega*radius - eigenvalue)


def leaver_coefficients(spin, omega):
    outer, inner = horizons(spin)
    width = outer-inner
    p = -S - 1j*(2*outer*omega-spin*M_AZ)/width
    q = 1+2*S - 2j*omega
    eigenvalue = separation(spin, omega)

    def constant_term(x):
        y = 1-x
        radius = inner + width/y
        delta = width**2*x/y**2
        wave_number = (radius**2+spin**2)*omega-spin*M_AZ
        logarithmic_derivative = 1j*omega*width/y**2 + p/x - q/y
        derivative = 2j*omega*width/y**3 - p/x**2 - q/y**2
        return (x*y**2*(derivative+logarithmic_derivative**2)
                + y*(S+1+(S-1)*x)*logarithmic_derivative
                + potential(radius, delta, wave_number, omega, eigenvalue))

    at_quarter, at_halves = constant_term(0.25), constant_term(0.5)
    slope = 4*(at_halves-at_quarter)
    intercept = 2*at_quarter-at_halves
    if abs(constant_term(0.65) - intercept - 0.65*slope) > 2e-10:
        raise ArithmeticError("Leaver residual is not affine in x")
    return (2*p+S+1, 2j*omega*width-4*p-2*q-2, 2*p+2*q-S+1,
            intercept, slope)


def continued_fraction(spin, omega, inversion, depth):
    p0, p1, p2, q0, q1 = leaver_coefficients(spin, omega)
    n = np.arange(depth+2)
    alpha = (n+1)*(n+p0)
    beta = -2*n*(n-1)+p1*n+q0
    gamma = (n-1)*(n-2)+p2*(n-1)+q1
    upper = 0j
    for index in range(depth, inversion, -1):
        upper = alpha[index-1]*gamma[index]/(beta[index]-upper)
    lower = 0j
    for index in range(inversion):
        lower = alpha[index]*gamma[index+1]/(beta[index]-lower)
    return beta[inversion]-lower-upper


def qnm(spin, inversion, initial_guess, depth=500):
    def residual(coords):
        value = continued_fraction(spin, complex(*coords), inversion, depth)
        return [value.real, value.imag]

    answer = root(residual, [initial_guess.real, initial_guess.imag], tol=2e-11)
    if np.linalg.norm(residual(answer.x)) > 1e-9:
        raise ArithmeticError(answer.message)
    return complex(*answer.x)


def radial_polynomials(radius, spin, omega, eigenvalue, m):
    delta = radius**2-2*radius+spin**2
    wave_number = (radius**2+spin**2)*omega-spin*m
    return (delta**2, (S+1)*delta*2*(radius-1),
            wave_number**2-2j*S*(radius-1)*wave_number
            +(4j*S*omega*radius-eigenvalue)*delta)


def coefficient(poly, index):
    return poly.coef[index] if 0 <= index < len(poly.coef) else 0j


def horizon_series(spin, omega, eigenvalue, side, terms, m):
    outer, inner = horizons(spin)
    phase = (2*outer*omega-spin*m)/(outer-inner)
    power = 1j*phase if side == 1 else -S-1j*phase
    a, b, c = radial_polynomials(Polynomial([outer, 1]), spin, omega, eigenvalue, m)

    def element(n, j):
        exponent = j+power
        return (coefficient(a, n-j+2)*exponent*(exponent-1)
                + coefficient(b, n-j+1)*exponent+coefficient(c, n-j))

    coeffs = [1+0j]
    for n in range(1, terms):
        coeffs.append(-sum(element(n, j)*coeffs[j] for j in range(max(0, n-4), n))
                      / element(n, n))
    return power, Polynomial(coeffs)


def infinity_series(spin, omega, eigenvalue, side, terms, m):
    radius = Polynomial([0, 1])
    a, b, c = radial_polynomials(radius, spin, omega, eigenvalue, m)
    exponent = side*1j*omega
    power = -1 - S*(1+side) + 2*exponent
    ra = a*radius
    rr_a = ra*radius
    rb = b*radius
    rr_b = rb*radius
    transformed_b = rr_b + 2*exponent*rr_a + 2*power*ra
    transformed_c = (c*radius**2 + exponent*rr_b + power*rb +
                     exponent**2*rr_a + 2*exponent*power*ra + power*(power-1)*a)

    def element(n, j):
        return (coefficient(rr_a, 7-n+j)*j*(j+1)
                - coefficient(transformed_b, 6-n+j)*j
                + coefficient(transformed_c, 5-n+j))

    coeffs = [1+0j]
    for n in range(1, terms):
        coeffs.append(-sum(element(n, j)*coeffs[j] for j in range(max(0, n-7), n))
                      / element(n, n))
    return exponent, power, Polynomial(coeffs)


def scattering(spin, omega, *, tolerance=2e-11, extent=44, terms=36,
               flux_check=True, pole_search=False, ell=2, m=M_AZ):
    """Scattering coefficients or a local analytic continuation of R_bh_c."""
    outer, inner = horizons(spin)
    width = outer-inner
    k = omega-spin*m/(2*outer)
    eigenvalue = separation(spin, omega, ell=ell, m=m)
    match = outer + 2.75
    edge = min(0.085, width/15)
    far = max(65, extent/omega.real)

    def ode(radius, vector):
        delta = (radius-outer)*(radius-inner)
        wave_number = (radius**2+spin**2)*omega-spin*m
        return [vector[1], -((S+1)*2*(radius-1)*vector[1]
                             + potential(radius, delta, wave_number, omega, eigenvalue)*vector[0])/delta]

    def propagate(start, value, derivative):
        scale = abs(value)
        solution = solve_ivp(ode, (start, match), np.array([value, derivative])/scale,
                             rtol=tolerance, atol=tolerance*0.01, method="DOP853")
        if not solution.success:
            raise ArithmeticError(solution.message)
        return solution.y[:, -1]*scale

    # Same tortoise origin as the reported template: both logs divided by 2.
    horizon_constant = outer - 2*inner/width*np.log(width) - 2*np.log(2)

    def near_horizon(side):
        p, series = horizon_series(spin, omega, eigenvalue, side, terms, m)
        normalization = width**2 if side == -1 else 1
        factor = normalization*np.exp(side*1j*k*horizon_constant)*edge**p
        value = series(edge)
        return propagate(outer+edge, factor*value,
                         factor*(series.deriv()(edge)+p/edge*value))

    def at_infinity(side):
        exp_rate, power, expansion = infinity_series(spin, omega, eigenvalue, side, terms, m)
        factor = np.exp(exp_rate*(far-2*np.log(2)))*far**power
        series = expansion(1/far)
        return propagate(far, factor*series, factor*((exp_rate+power/far)*series
                                                      -expansion.deriv()(1/far)/far**2))

    def wronskian(first, second):
        return (first[0]*second[1] - second[0]*first[1])/((match-outer)*(match-inner))

    ingoing_horizon, infinity_out = near_horizon(-1), at_infinity(1)
    W = wronskian(ingoing_horizon, infinity_out)
    incident = W/(2j*omega)
    horizon_W = 4j*outer*k-2*width
    up = W/horizon_W
    if flux_check:
        # Full independent incoming-infinity and outgoing-horizon solves.
        reflected = wronskian(at_infinity(-1), ingoing_horizon)/(2j*omega)
    if flux_check or pole_search:
        reflected_horizon = wronskian(infinity_out, near_horizon(1))/horizon_W
    u = spin*omega
    q = eigenvalue+2
    star_squared = ((q*q+4*u*(m-u))*((q-2)**2+36*u*(m-u))
                    +(2*q-1)*(96*u*u-48*m*u)+144*omega**2*(1-spin**2))
    surface_scale = width/(8*outer)
    norm_inf_in = 256*omega**8/star_squared
    norm_horizon_in = (2*outer)**5 * k * (k*k+4*surface_scale**2)*(k*k+16*surface_scale**2)
    absorption = norm_horizon_in/(omega**5 * abs(incident)**2)
    norm_horizon_in *= norm_inf_in/omega**5
    if pole_search:
        # Remove |k| in the signed coefficient before continuation.
        horizon_W_squared = (4*outer*k)**2+4*width**2
        normalization = 2*omega*norm_horizon_in/np.sqrt(norm_inf_in*horizon_W_squared)
        return complex(reflected_horizon/up*normalization)
    norm_horizon_out = norm_inf_in*abs(horizon_W)**2/(4*omega**2*abs(norm_horizon_in))
    result = {
        "greybody": float(absorption),
        "T_bh": complex(1/(up*sqrt(norm_horizon_out))),
    }
    if flux_check:
        reflection = abs(reflected/incident)**2/norm_inf_in
        horizon_R = reflected_horizon/up*sqrt(abs(norm_horizon_in)/norm_horizon_out)
        result.update({
            "R_infty_abs_squared": float(reflection),
            "R_bh_c": complex(np.sign(k)*horizon_R),
            "flux_residual_infty": float(reflection+absorption-1),
            "flux_residual_horizon": float(abs(horizon_R)**2+absorption-1),
        })
    return result
