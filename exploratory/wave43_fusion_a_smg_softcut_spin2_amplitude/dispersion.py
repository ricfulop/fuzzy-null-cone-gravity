"""Arb Cauchy counts and monotone cut-moment frontiers in reduced Planck units."""
from fractions import Fraction
from functools import lru_cache

from flint import acb, arb, ctx

MODELS = ("tapered_band", "threshold_form_factor", "fractional_tail")
MP_GEV = 2435000000000000000
GEV = (3290000000000000, 10**16, 10**17, 10**18)
LEFT = (-256, -1, -4, 4)
UPPER = (3, 11, 3, 11)
RIGHT = (3, 128, -2, 2)


def ball(number):
    value = Fraction(number)
    return arb(value.numerator) / value.denominator


def k():
    return 73 / (480 * arb.pi()**2)


@lru_cache(maxsize=None)
def band_moments(size):
    return tuple(Fraction(2**(n + 2) - 1, (n + 1)*(n + 2)) for n in range(size))


def exterior_band(z):
    moments = band_moments(36)
    inverse_z = 1/z
    value, derivative = acb(0), acb(0)
    for n in reversed(range(len(moments))):
        moment = ball(moments[n])
        value = value*inverse_z + moment
        derivative = derivative*inverse_z + (n + 1)*moment
    r = abs(inverse_z)*2
    radius = arb(3)/2 * abs(inverse_z)*r**len(moments)/(1 - r)
    prime_radius = radius*abs(inverse_z)*(len(moments) + 1 + r/(1-r))
    return (-value*inverse_z + acb(arb(0, radius), arb(0, radius)),
            derivative*inverse_z**2 + acb(arb(0, prime_radius), arb(0, prime_radius)))


def kernel(z, shape, analytic=False, right_gap=False):
    """Return the dimensionless dispersion integral and its derivative."""
    if shape == "tapered_band":
        if abs(z) > 8:
            return exterior_band(z)
        if right_gap:
            log0, log1, log2 = [(z - n).log(analytic=analytic) for n in range(3)]
        else:
            log0, log1, log2 = [(n - z).log(analytic=analytic) for n in range(3)]
        delta = log2 - log1
        return log1 - log0 + (2 - z)*delta - 1, -1/z - delta
    if shape == "threshold_form_factor":
        v = 1 + z
        if abs(v) < arb(1)/2:
            # -log(1-v)/v² - 1/v, with its removable value at v=0.
            integral = v.hypgeom_2f1(1, 2, 3) / 2
            prime = v.hypgeom_2f1(2, 3, 4) / 3
            return integral, prime
        ell = (-z).log(analytic=analytic)
        return -ell/v**2 - 1/v, -1/(z*v**2) + 2*ell/v**3 + 1/v**2
    if shape == "fractional_tail":
        root = (-z).sqrt(analytic=analytic)
        return 2*(1 + 1/root).log(analytic=analytic), 1/(root**2*(1 + root))
    raise ValueError(shape)


def inverse(s, scale, a, shape, gravity, analytic=False, right_gap=False):
    """a is the asymptotic constant unless gravity == 'persistent'."""
    z = s / scale**2
    pi, prime = kernel(z, shape, analytic, right_gap)
    f, derivative = a + k()*pi - 1/s, k()*prime/scale**2 + 1/s**2
    if gravity == "persistent":
        # Subtracted positive step cut for t>1.  a is its local constant.
        g = arb(1)/128
        f += g*(acb(2).log() - (1 - s).log(analytic=analytic))
        derivative += g/(1 - s)
    elif gravity:
        g = ball(gravity)
        pi_g, prime_g = kernel(s, "fractional_tail", analytic)
        f += g*pi_g
        derivative += g*prime_g
    return f, derivative


def certify_edge(a, b, f, depth=0):
    center = (a + b)/2
    r = b - center
    domain = acb(arb(center.real, abs(r.real)), arb(center.imag, abs(r.imag)))
    value = domain**2 * f(domain, True)[0]
    if value.is_finite() and not value.contains(0):
        return 1
    if depth >= 27:
        raise ArithmeticError("Contour intersects a zero or a kernel branch.")
    return certify_edge(a, center, f, depth + 1) + certify_edge(center, b, f, depth + 1)


def winding(bounds, f):
    xmin, xmax, ymin, ymax = bounds
    points = [acb(xmin, ymin), acb(xmax, ymin), acb(xmax, ymax), acb(xmin, ymax)]

    def logarithmic_derivative(s, analytic):
        val, prime = f(s, analytic)
        return 2/s + prime/val

    boxes, integral = 0, acb(0)
    for a, b in zip(points, points[1:] + points[:1], strict=True):
        boxes += certify_edge(a, b, f)
        integral += acb.integral(logarithmic_derivative, a, b,
                                 abs_tol=arb(2)**-42, rel_tol=arb(2)**-42,
                                 eval_limit=30000)
    answer = integral/acb(0, 2*arb.pi())
    integer = answer.real.unique_fmpz()
    if integer is None or not answer.imag.contains(0):
        raise ArithmeticError(f"Uncertified winding {bounds}: {answer}")
    return {
        "rectangle": list(bounds), "winding": int(integer), "edge_boxes": boxes,
        "real_ball": answer.real.str(12), "imag_ball": answer.imag.str(12),
    }


def subtraction_moment(scale, shape, gravity=0):
    val = k()*kernel(acb(-1)/scale**2, shape)[0].real
    return val + ball(gravity)*2*arb(2).log()


def max_scale(shape, gravity):
    """Dyadic sign bracket for I(lambda,g)=1/32, with proven monotonicity."""
    alpha = arb(1)/32
    lo, hi = Fraction(1, 4096), Fraction(64)
    assert subtraction_moment(ball(lo), shape, gravity) < alpha
    assert subtraction_moment(ball(hi), shape, gravity) > alpha
    for _ in range(46):
        mid = (lo + hi)/2
        value = subtraction_moment(ball(mid), shape, gravity)
        if value < alpha:
            lo = mid
        elif value > alpha:
            hi = mid
        else:
            raise ArithmeticError("Could not resolve monotone frontier.")
    return {
        "dyadic_endpoints": [str(lo), str(hi)],
        "lambda_bracket": [format(float(lo), ".15g"), format(float(hi), ".15g")],
    }


def bracketed_root(bounds, f):
    lo, hi = map(arb, bounds)
    assert f(acb(lo), False)[0].real < 0 < f(acb(hi), False)[0].real
    for _ in range(44):
        mid = (lo + hi)/2
        result = f(acb(mid), False)[0].real
        if result < 0:
            lo = mid
        elif result > 0:
            hi = mid
        else:
            raise ArithmeticError("Could not resolve root.")
    return arb((lo + hi)/2, (hi - lo)/2).str(14)


def dispersion_results():
    with ctx.workprec(144):
        contours = []

        def add(shape, scale, a, gravity, box, expected, right_gap=False, root=None,
                fixed_subtraction=False):
            if right_gap:
                assert shape == "tapered_band" and not gravity and box[0] > 2*ball(scale)**2
            else:
                assert box[1] < 0 or box[2] > 0 or box[3] < 0

            constant = ball(a)
            if fixed_subtraction:
                constant -= subtraction_moment(ball(scale), shape, gravity)

            def f(s, analytic):
                return inverse(s, ball(scale), constant, shape, gravity, analytic, right_gap)

            row = winding(box, f)
            if row["winding"] != expected:
                raise ArithmeticError(f"Unexpected winding {shape}, {scale}, {a}, {gravity}")
            row.update(shape=shape, lambda_exact=str(scale),
                       alpha_sub=str(a) if fixed_subtraction else None,
                       a=None if fixed_subtraction else str(a), gravity=str(gravity))
            if root:
                row["pole_s"] = bracketed_root(root, f)
            contours.append(row)

        benchmarks = {}
        for gev in GEV:
            scale = Fraction(gev, MP_GEV)
            benchmarks[str(gev)] = {"lambda": format(float(scale), ".11g"), "alpha_at_a0": {}}
            for shape in MODELS:
                benchmarks[str(gev)]["alpha_at_a0"][shape] = subtraction_moment(ball(scale), shape).str(11)
                add(shape, scale, 0, 0, LEFT, 0)
                add(shape, scale, 0, 0, UPPER, 0)
                fixed_alpha = Fraction(1, 32)
                add(shape, scale, fixed_alpha, 0, LEFT, 0, fixed_subtraction=True)
                if shape == "tapered_band":
                    add(shape, scale, fixed_alpha, 0, RIGHT, 1, right_gap=True,
                        root=(3, 128), fixed_subtraction=True)
                else:
                    add(shape, scale, fixed_alpha, 0, UPPER, 0, fixed_subtraction=True)

        for shape in MODELS:
            add(shape, 1, Fraction(-1, 32), 0, LEFT, 1, root=(-256, -1))
            add(shape, 1, 0, Fraction(1, 128), LEFT, 0)
            add(shape, 1, 0, "persistent", LEFT, 1, root=(-256, -1))
        add("tapered_band", 1, 0, 0, RIGHT, 0, right_gap=True)
        add("tapered_band", 1, Fraction(1, 32), 0, RIGHT, 1, right_gap=True, root=(3, 128))
        add("tapered_band", 1, 1, 0, RIGHT, 0, right_gap=True)

        return {
            "benchmarks": benchmarks, "contours": contours,
            "fixed_alpha_1_over_32": {
                shape: {str(g): max_scale(shape, g) for g in (0, Fraction(1, 128))}
                for shape in MODELS
            },
        }
