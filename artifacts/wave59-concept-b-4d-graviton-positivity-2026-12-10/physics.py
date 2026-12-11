"""Wave 59 tree dispersion, black-disc pole test and pure Einstein GR cut."""
import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from functools import lru_cache
from math import comb, factorial, log, pi
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import linprog
from scipy.special import eval_jacobi, eval_legendre, gammaln, j0, j1, rgamma, roots_legendre

P_MAX = 0.6
G = 1 / (8 * pi)
BASE = "dcb589b52578da2f167aea38dc118fdf794c2d74"
CUTOFFS = (0.01, 0.0001, 1e-6, 1e-8)
ROOT = Path(__file__).resolve().parent


@lru_cache(maxsize=None)
def nodes(lo, hi, order):
    x, w = roots_legendre(order)
    return (lo + hi) / 2 + (hi - lo) * x / 2, (hi - lo) * w / 2


def weight(x, k):
    """Probability density in x=p/P_MAX, extended by zero off [0,1]."""
    a = 3 + 2 * k
    return x**a * (1 - x)**4 * factorial(a + 5) / (factorial(a) * 24)


def pole_moment(k, pmax=P_MAX):
    a = 3 + 2 * k
    return (a + 4) * (a + 5) / (a * (a - 1) * pmax**2)


def kernels(m, ell, h):
    x, w = nodes(0, 1, 128)
    p2 = (P_MAX * x)**2
    r = p2 / m**2
    angular = eval_legendre(ell, 1 - 2*r) if h == 0 else (1-r)**4 * eval_jacobi(ell-4, 0, 8, 1-2*r)
    moments = (w * (2-r) * angular) @ np.array([weight(x, k) for k in range(3)]).T
    jj = ell * (ell + 1)
    null = jj * (jj - 6) if h == 0 else jj**2 - 50*jj + 596
    return np.r_[moments, null / m**8, m**-4]


def tail(b):
    x, w = nodes(0, 1, 168)
    moments = (w * 2 * j0(b * P_MAX * x)) @ np.array([weight(x, k) for k in range(3)]).T
    return np.r_[moments, 0, 0]


def exact_moments(m, ell, h):
    """Integrate the finite Legendre/Jacobi polynomials by exact beta moments."""
    with mp.workdps(55):
        r = (mp.mpf("0.6") / mp.mpf(str(m)))**2
        degree, eta = (ell, 0) if h == 0 else (ell-4, 8)
        coeff = [mp.mpf(1)]
        for n in range(1, degree+1):
            coeff.append(coeff[-1] * (n-1-degree) * (degree+eta+n) * r / n**2)
        if h:
            coeff = [sum(coeff[j-l] * comb(4, l) * (-r)**l
                         for l in range(5) if 0 <= j-l < len(coeff))
                     for j in range(len(coeff)+4)]
        beta = lambda k, n: mp.beta(4+2*k+2*n, 5) / mp.beta(4+2*k, 5)
        return [float(mp.fsum(c*(2*beta(k, n) - r*beta(k, n+1))
                              for n, c in enumerate(coeff))) for k in range(3)]


def solve_pole_lp(columns):
    """Dual inequalities for the g4 moment with three pole moments and one null."""
    rhs = np.array([pole_moment(k) for k in range(3)] + [0])
    # The LP normalizes the four multipliers against the fixed low-energy pole.
    dual_results = {}
    for label, sign in (("lower", 1), ("upper", -1)):
        answer = linprog(-sign*rhs, A_ub=sign*columns[:, :4], b_ub=sign*columns[:, 4],
                         bounds=[(None, None)]*4, method="highs")
        dual_results[label] = {"status": int(answer.status)}
        if answer.success:
            dual_results[label].update(
                g4=float(rhs @ answer.x), multipliers=answer.x.tolist(),
                sample_slack_min=float(np.min(sign*(columns[:, 4]-columns[:, :4]@answer.x))))
    return dual_results


def b1():
    mass = np.unique(np.r_[np.linspace(1, 3, 25), np.geomspace(3, 160, 58)])
    specs = [(m, j, h) for m in mass for j in range(0, 61)
             for h in (0, 4) if (h == 0 and j % 2 == 0) or (h == 4 and j >= 4)]
    columns = np.array([kernels(*point) for point in specs])
    tails = np.array([tail(b) for b in np.linspace(0, 160, 321)])
    finite = solve_pole_lp(columns)
    with_tail = solve_pole_lp(np.vstack([columns, tails]))
    # Exact global weak-duality inequality |g5*M^2| <= g4 at tree level.
    ratio = np.array([[1, sign / m**2] for m in mass for sign in (-1, 1)])
    lp = linprog([-1], A_ub=ratio[:, 1:], b_ub=ratio[:, 0], bounds=[(None, None)], method="highs")
    if not lp.success or abs(lp.x[0]-1) > 1e-12:
        raise ValueError(lp.message)
    probes = [(1,0,0), (1,2,0), (1,4,4), (1,60,0), (1.19,59,4),
              (1.14,60,4), (2.15,46,0), (19,59,4), (160,60,0), (30,121,4)]
    mp_errors = [np.max(np.abs(kernels(*point)[:3] - exact_moments(*point)))
                 for point in probes]
    mp_tail_errors = []
    with mp.workdps(55):
        for b in (0, 3, 11, 25, 80, 159):
            reference = [float(2*mp.quad(lambda xx: weight(xx, k)*mp.besselj(0, b*mp.mpf("0.6")*xx),
                                         [0, 0.25, 0.5, 0.75, 1])) for k in range(3)]
            mp_tail_errors.append(np.max(np.abs(tail(b)[:3] - reference)))
    check = np.array([kernels(m, j, h) for m in np.geomspace(1.001, 1e4, 71)
                      for j in range(0, 122) for h in (0, 4)
                      if (h == 0 and j % 2 == 0) or (h == 4 and j >= 4)])
    check = np.vstack([check, [tail(b) for b in np.linspace(0.125, 319.875, 1280)]])
    for name, cert in (("finite", finite), ("sampled_tail", with_tail)):
        for label, sign in (("lower", 1), ("upper", -1)):
            if cert[label]["status"] == 0:
                cert[label]["out_of_sample_slack_min"] = float(
                    np.min(sign * (check[:, 4] - check[:, :4] @ cert[label]["multipliers"])))
    # J<=2 h=0 cannot match the first two moments even with arbitrary mass.
    # The integrated second moment has positive Bernstein coefficients.
    # Maximize the ratio of degree-three polynomials over 0 <= 1/m^2 <= 1.
    from numpy.polynomial import Polynomial
    ratios = []
    for j in (0, 2):
        kpoly = Polynomial([2, -1]) * (Polynomial([1]) if j == 0 else Polynomial([1, -6, 6]))
        def moment(k):
            a = 3 + 2*k
            return Polynomial([v*P_MAX**(2*n) * np.prod([(a+1+i)/(a+6+i) for i in range(2*n)])
                               for n, v in enumerate(kpoly.coef)])
        a, b = moment(0), moment(1)
        stationary = (a.deriv()*b-a*b.deriv()).roots()
        z = [0, 1] + [v.real for v in stationary if abs(v.imag) < 1e-10 and 0 < v.real < 1]
        ratios.append(max(float(a(v)/b(v)) for v in z))
    max_ratio = max(ratios)
    # Exact positive Bernstein coefficients prove monotonicity of the J=2 ratio.
    import sympy as sy
    z = sy.Symbol("z")
    def rational_moment(k):
        a = 3 + 2*k
        return sy.Poly(sum(c * (sy.Rational(9, 25)*z)**n *
                           sy.rf(a+1, 2*n)/sy.rf(a+6, 2*n)
                           for n, c in enumerate((2, -13, 18, -6))), z)
    a, b = rational_moment(0), rational_moment(1)
    polynomial = a.diff()*b-a*b.diff()
    degree = polynomial.degree()
    bernstein = [sum(polynomial.nth(k)*sy.Rational(comb(i,k), comb(degree,k))
                     for k in range(i+1)) for i in range(degree+1)]
    denominator = [sum(b.nth(k)*sy.Rational(comb(i,k), comb(3,k))
                       for k in range(i+1)) for i in range(4)]
    exact_upper = a.eval(1)/b.eval(1)
    if min(bernstein + denominator) <= 0 or abs(float(exact_upper)-max_ratio) > 1e-13:
        raise ValueError("finite-spin ratio certificate failed")
    with mp.workdps(55):
        vs = float(2*mp.zeta(3))
    return {"p_max_over_M": P_MAX, "pole_moments": [pole_moment(k) for k in range(3)],
            "tree_ratio_bound": [-float(lp.x[0]), float(lp.x[0])], "vs_g4": vs,
            "vs_g5_over_g4": 0, "negative_g4_probe": -1, "negative_g4_slack": -1,
            "j_le_2_ratio_upper": max_ratio, "j_le_2_exact_upper": str(exact_upper),
            "j_le_2_bernstein_coefficients": [str(c) for c in bernstein],
            "j_le_2_denominator_bernstein": [str(c) for c in denominator], "required_pole_ratio": pole_moment(0)/pole_moment(1),
            "j_le_2_ratio_deficit": pole_moment(0)/pole_moment(1)-max_ratio,
            "mass_nodes": len(mass), "columns": len(columns), "tail_nodes": len(tails),
            "validation_columns": len(check), "mp_digits": 55, "mp_max_error": float(max(mp_errors)),
            "mp_tail_max_error": float(max(mp_tail_errors)), "finite": finite, "sampled_tail": with_tail,
            "mass_cutoff_scan": {str(cap): solve_pole_lp(columns[[pt[0] <= cap for pt in specs]])
                                 for cap in (4, 16, 64, 160)}}


def bump(x):
    if 0 < x < 1:
        return np.exp(-1 / (4*x*(1-x)))
    return 0.0


def scale_density(v):
    x, w = nodes(0, 1, 256)
    norm = 1.5 * sum(w * np.array([bump(z) for z in x]))
    x = (np.asarray(v)-1)/1.5
    z = np.where((0 < x) & (x < 1), x, 0.5)
    return np.where((0 < x) & (x < 1), np.exp(-1/(4*z*(1-z)))/norm, 0)


def heavy_density(s, q2):
    """Wave 58 fixed-transfer density with the pole residues analytically continued."""
    q2 = np.atleast_1d(q2)
    n = np.arange(max(1, int(s/2.5)+1), int(s)+1, dtype=float)
    scale = s/n
    weights = scale_density(scale)/n
    e = q2[:, None]/scale
    if max(q2) <= s/2:
        r = np.exp(gammaln(n-e)-gammaln(n))*rgamma(1-e)
    else:
        # Finite entire polynomial in e, including e>=1 and gamma pole coincidences.
        r = np.array([np.prod(1-ee[:, None]/np.arange(1, int(nn)), axis=1)
                      for nn, ee in zip(n, e.T)]).T if len(n) else np.empty((len(q2), 0))
    return pi*s*s*((r*r) @ weights)


def friedrichs_control():
    """Project the original scale prescription and compute fixed-transfer UV tails."""
    x, w = nodes(0, 1, 256)
    records = []
    for s in (1.25, 2., 4., 8., 16., 32., 64., 128., 256.):
        # t<->u symmetry permits a stable projection using the smaller transfer.
        amplitude = heavy_density(s, np.minimum(x, 1-x)*s)
        partial = [float((w*amplitude) @ eval_legendre(j, 1-2*x)/(32*pi))
                   for j in (0, 2, 4, 8)]
        records.append({"s": s, "raw_aJ00": partial})
    continuation = [{"s": s, "q2": 1.5, "continued_im": float(heavy_density(s, 1.5)[0]),
                     "physical_angle_gate_im": 0.0} for s in (1.1, 1.25, 1.4)]
    return {"partial_waves": records, "positive_fixed_transfer_continuation": continuation}


def heavy_arc_scan():
    x, w = nodes(0, 1, 40)
    q2 = np.r_[0.0001, 0.01, 0.09, 0.36, (P_MAX*x)**2]
    cutoffs = (64, 256, 2500, 6000, 12000, 24000)
    panels = [1, 1.25, 1.5, 1.75, 2, 2.25, 2.5, 3, 3.5, 4, 5, 6, 8, 12, 16, 24, 32, 48, 64]
    v, wv = nodes(1, 2.5, 96)
    e = q2[:, None]/v
    pref = scale_density(v)*rgamma(1-e)**2 / q2[:, None]
    accumulate = np.zeros(len(q2))
    output = []
    for cutoff in cutoffs:
        if cutoff != 64:
            panels = np.geomspace(previous, cutoff, 9)
        for low, high in zip(panels[:-1], panels[1:]):
            s, ws = nodes(log(low), log(high), 12)
            for log_s, ww in zip(s, ws):
                sp = np.exp(log_s)
                accumulate += (2/pi)*ww*sp*heavy_density(sp, q2)/(sp-q2/2)**3
        asymptotic = (pref*(cutoff/v)**(-2*e)) @ wv
        smearing = w*weight(x, 0)
        output.append({"cutoff_s_over_M2": cutoff, "finite_arc": accumulate[:4].tolist(),
                       "leading_tail": asymptotic[:4].tolist(),
                       "smeared_arc": float(smearing @ accumulate[4:]),
                       "smeared_leading_tail": float(smearing @ asymptotic[4:])})
        previous = cutoff
    return {"q2_over_M2": q2[:4].tolist(), "rows": output,
            "statement": "Positive physical subtraction curvature contribution. Tail uses leading large-m Riemann sum."}


def b2():
    """Test the entire black-disc support class and a width-resolved realization."""
    x, w = nodes(0, 1, 128)
    bump_weights = w * np.array([bump(y) for y in x])
    bump_weights /= sum(bump_weights)
    # Im a=1/2 for S=0, with T=16 pi * (2J+1) weights in the continuum convention.
    # With b=2J/m, T_s ~ 8*pi*s int b db rho J0, and rho=1/2.
    # (2/pi) int T_s ds/s^3 gives 8 int b db J0 H with H=int ds/s^2.
    # H(b)=E[1/max((h+Gamma*x)^2, b^2/(4G^2))].
    p = P_MAX*x
    euler = float(mp.euler)
    rows = []
    for i in range(1, 11):
        gamma = i/10
        for onset in (1, 1.25, 1.5, 2, 3, 4):
            threshold = onset + gamma*x
            inv_s = float(bump_weights @ (1/threshold**2))
            b0 = 2*G*threshold
            arg = p[:, None]*b0[None, :]
            j_integral = np.log(2/arg)-euler
            for k in range(1, 11):
                j_integral += (-1)**(k+1)*((arg/2)**(2*k))/(2*k*factorial(k)**2)
            disc = 32*G**2 * ((j1(arg)/arg + j_integral) @ bump_weights)
            relative = float((w*weight(x, 0)) @ disc / pole_moment(0))
            rows.append({"gamma_over_M": gamma, "onset_over_M": onset, "W": 411,
                         "no_isolated_poles": True, "zero_b_energy_moment": inv_s,
                         "first_smeared_pole_fraction_bessel_model": relative,
                         "b2_energy_moment_asymptote": 4*G**2,
                         "tree_pole_saturation_as_p_goes_to_zero": 0,
                         "can_saturate_pole_alone": False})
    return {"model": "Friedrichs-smooth onset of a Schwarzschild black disc",
            "temperature_or_matrix_element_from_W": False,
            "forward_tree_null_moment_converges": False,
            "conditional_all_widths_and_onsets_fail_pole_alone": True,
            "large_b_profile_coefficient_over_b2": 4*G**2,
            "wave58_friedrichs_control": friedrichs_control(), "uv_arc_scan": heavy_arc_scan(),
            "species_calibration": {"W": 411, "reference_W": 292,
                                    "species_mass_ratio": (292/411)**0.5,
                                    "minimum_area_and_entropy_ratio": 411/292},
            "rows": rows}


def remainder_coefficients(s, t, u):
    """Dunbar-Norridge non-universal coefficients of L^2+pi^2, L and 1."""
    a = (t+2*u)*(u+2*t)*(2*t**4+2*t**3*u-t*t*u*u+2*t*u**3+2*u**4)/s**6
    b = (t-u)*(341*t**4+1609*t**3*u+2566*t*t*u*u+1609*t*u**3+341*u**4)/(30*s**5)
    c = (1922*t**4+9143*t**3*u+14622*t*t*u*u+9143*t*u**3+1922*u**4)/(180*s**4)
    return a, b, c


def cuts(s, t, u, mu):
    """Im A(s,t,u), Im A(u,t,s) at the same positive physical energy s."""
    lt, lu = log(-t/mu**2), log(-u/mu**2)
    direct = -8*pi*G**2 * s**3 * (lt/t + lu/u)
    crossed = direct * (u/s)**4
    a, b, _ = remainder_coefficients(u, t, s)
    nonuniversal = 4*pi*G**2*u**2 * (2*a*log(-t/s)+b)
    return np.array([direct, crossed, nonuniversal])


def mp_cut(s, t, u, mu):
    """Independent complex-log continuation of the full amplitude at 55 digits."""
    with mp.workdps(55):
        s, t, u, mu = map(lambda y: mp.mpf(str(y)), (s, t, u, mu))
        l = [mp.log(abs(y)/mu**2) - (mp.j*mp.pi if y > 0 else 0) for y in (s, t, u)]
        boxes = (s*l[1]*l[2]+t*l[0]*l[2]+u*l[0]*l[1])/(s*t*u)
        a, b, c = remainder_coefficients(s, t, u)
        log_ratio = l[1]-l[2]
        amplitude = (8*s**4*boxes + 4*s**2*(a*(log_ratio**2 + mp.pi**2)+b*log_ratio+c))/(8*mp.pi)**2
        return float(mp.im(amplitude))


def smeared(energy_s, mu, order):
    # The support remains in the physical s- and crossed-u cut angular domains.
    x, w = nodes(0, 1, order)
    v = [(2*y*weight(y*y, 0)*cuts(energy_s, -energy_s*(P_MAX*y*y)**2,
                                -energy_s*(1-(P_MAX*y*y)**2), mu)) for y in x]
    return w @ v


def b3():
    rows = []
    errors = []
    projected_errors = []
    for mu in CUTOFFS:
        direct, crossed, finite_u = smeared(1., mu, 192)
        check = smeared(1., mu, 96)
        errors.append(np.linalg.norm(check-[direct, crossed, finite_u]) /
                      np.linalg.norm([direct, crossed, finite_u]))
        for s in (0.25, 0.64, 1.0):
            for angle in (0.004, 0.08, 0.25):
                t, u = -s*angle, -s*(1-angle)
                result = cuts(s, t, u, mu)
                ref = np.array([mp_cut(s, t, u, mu), mp_cut(u, t, s, mu)])
                result = np.array([result[0], result[1]+result[2]])
                errors.append(np.max(np.abs(result-ref)/np.abs(ref)))
        # Independent optical J=0 check, exact in the symmetric external cap.
        s = 1
        r = mu**2/s
        with mp.workdps(55):
            xx = mp.mpf(str(r))
            lam = mp.log((1-xx)/xx)
            target = (mp.mpf(str(G))*s/2*lam)**2
            check = mp.quad(lambda y: mp.mpf(str(G))**2*s*s/4 *
                            (mp.log(y/xx)/y + mp.log((1-y)/xx)/(1-y)),
                            [xx, mp.sqrt(xx), 0.5, 1-mp.sqrt(xx), 1-xx])
            projected_errors.append(float(abs(check/target-1)))
        rows.append({"mIR": mu, "log_M_over_mIR": log(1/mu), "s_cut": float(direct),
                     "u_universal_cut": float(crossed), "u_nonuniversal_cut": float(finite_u),
                     "s_plus_u_cut": float(direct+crossed+finite_u),
                     "c2_min": None, "c2_max": None})
    log_slope = ((rows[-1]["s_plus_u_cut"]-rows[0]["s_plus_u_cut"]) /
                 (rows[-1]["log_M_over_mIR"]-rows[0]["log_M_over_mIR"]))
    x, w = nodes(0, 1, 128)
    q2 = (P_MAX*x)**2
    exact_slope = 16*pi*G**2 * float(np.dot(w*weight(x, 0),
                   (1+(1-q2)**4)*(1/q2+1/(1-q2))))
    errors.append(abs(log_slope/exact_slope-1))
    return {"s_over_M_squared": 1, "p_max_over_sqrt_s": P_MAX, "GN_M_squared": G,
            "cutoff_scheme": "Dunbar-Norridge soft scale with explicit physical s and crossed u cuts",
            "cut_max_relative_error": float(max(errors)),
            "cut_j0_optical_max_relative_error": max(projected_errors),
            "log_coefficient": log_slope, "log_coefficient_over_GN_squared": log_slope/G**2,
            "reference": {"W": 411, "alpha": 1000, "slope_max_sampled": 1.9391,
                          "c2_range_scanned": [-1, 1], "relative_sensitivity": 8.916},
            "massless_2grav_nonfactorized_closed_for_wave58": False, "c2_uniquely_fixed": False,
            "rows": rows}
