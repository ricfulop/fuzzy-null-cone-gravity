"""Kane–Winkler equations (13), (37), with all retained real fields."""
from mpmath import mp

# Reduced four-dimensional Planck mass in GeV.
PLANCK = "2.435e18"


def build(case, tilt="0", a2_override=None, relative_light_sign=1):
    if case == "one":
        weights = (7,)
        charges = ((1,), (1,))
        ranks = (8, 12)
        coeffs = (mp.mpf("0.0001"), mp.nan)
    elif case == "two":
        weights = (1, 6)
        charges = ((2, 1), (2, 1), (1, 1), (1, 1), (1, 1))
        ranks = (8, 10, 11, 13, 15)
        a4 = mp.mpf("-.445")
        n = [mp.mpf(1) / k for k in ranks]
        ratio = (n[4] - n[2]) / (a4 * (n[3] - n[4]))
        a5 = -ratio**((n[4] - n[2]) / (n[2] - n[3]))
        a5 -= a4 * ratio**((n[4] - n[3]) / (n[2] - n[3]))
        coeffs = (mp.one, mp.nan, mp.one, a4, a5)
    else:
        raise ValueError(case)
    size = len(weights)
    rates = [tuple(2 * mp.pi * q / rank for q in qs)
             for qs, rank in zip(charges, ranks)]
    power = -mp.mpf(2) / ranks[0]

    def evaluate(fields, a2):
        s, r = fields[:size], fields[size]
        z = [x + mp.j * y for x, y in zip(s, fields[size + 1:-1])]
        meson = r * mp.exp(mp.j * fields[-1])
        coefficients = (relative_light_sign * coeffs[0], relative_light_sign * a2, *coeffs[2:])
        terms = [a * mp.exp(-sum(k * t for k, t in zip(rate, z)))
                 for a, rate in zip(coefficients, rates)]
        terms[0] *= r**power * mp.exp(mp.j * power * fields[-1])
        w = sum(terms)
        inv_metric = [4 * x**2 / a for x, a in zip(s, weights)] + [mp.one]
        dt = [-sum(k * wj for k, wj in zip(ks, terms)) - a * w / (2 * x)
              for ks, a, x in zip(zip(*rates), weights, s)]
        dphi = power * terms[0] / meson + mp.conj(meson) * w
        f_terms = [g * abs(d)**2 for g, d in zip(inv_metric, [*dt, dphi])]
        exp_k = mp.exp(r**2) / mp.fprod((2 * x)**a for x, a in zip(s, weights))
        m_squared = exp_k * abs(w)**2
        v = exp_k * sum(f_terms) - 3 * m_squared
        real_metric = [2 / x for x in inv_metric]
        full_metric = [*real_metric, *real_metric[:-1], 2 * r**2]
        return v, m_squared, full_metric, exp_k * f_terms[-1]

    zeros = (mp.zero,) * (size + 1)

    def even_v(even, a2):
        return evaluate((*even, *zeros), a2)[0]

    def derivatives(even, a2):
        return [mp.diff(lambda h: even_v((*even[:i], h, *even[i+1:]), a2), x)
                for i, x in enumerate(even)]

    scale = mp.mpf("1e-27")
    if case == "one":
        initial = ["12.9", ".85", str(-mp.mpf(".0001") / mp.mpf("20.9"))]

        def coordinates(x):
            return x

        def stationary(xs, a2):
            return derivatives(xs, a2)
    else:
        heavy = mp.log(ratio) / (4 * mp.pi * (n[2] - n[3]))
        heavy_step = mp.mpf("1e-7")
        light, amplitude = mp.mpf("-3.9"), mp.mpf(".78")
        s1, s2 = heavy + light, heavy - light
        k_light = -1 / (2 * s1) + 6 / (2 * s2)
        f = 3 * heavy + light
        balancing_ratio = (k_light - 2 * mp.pi * n[0]) / (k_light - 2 * mp.pi * n[1])
        a2_initial = -balancing_ratio * amplitude**power * mp.exp(-2 * mp.pi * (n[0]-n[1]) * f)
        initial = ["0", str(light), str(amplitude), str(a2_initial)]
        if relative_light_sign == -1:
            initial = ["14000", "-3.9", ".775", "-.0306"]

        def coordinates(xs):
            h = heavy + heavy_step * xs[0]
            return h + xs[1], h - xs[1], xs[2]

        def stationary(xs, a2):
            g1, g2, gr = derivatives(coordinates(xs), a2)
            return (g1 + g2) * heavy_step, g1 - g2, gr

    def minkowski(*root):
        xs, a2 = root[:-1], root[-1]
        return [v / scale for v in (*stationary(xs, a2), even_v(coordinates(xs), a2))]

    root = list(mp.findroot(minkowski, tuple(map(mp.mpf, initial)),
                            tol=mp.mpf("1e-83"), maxsteps=100))
    if a2_override is not None or mp.mpf(tilt) != 0:
        a2 = mp.mpf(a2_override) if a2_override is not None else root[-1] * (1 + mp.mpf(tilt))
        root = list(mp.findroot(lambda *x: [v / scale for v in stationary(x, a2)],
                                tuple(root[:-1]), tol=mp.mpf("1e-83"), maxsteps=100)) + [a2]
    root[:-1] = coordinates(root[:-1])
    even, a2 = root[:-1], root[-1]
    fields = (*even, *zeros)
    v, m_squared, metric, meson_f = evaluate(fields, a2)
    dimension = len(fields)

    def scalar(*xs):
        return evaluate(xs, a2)[0]

    def hessian(i, j):
        orders = tuple((k == i) + (k == j) for k in range(dimension))
        derivative = mp.diff(scalar, fields, orders)
        return derivative / mp.sqrt(metric[i] * metric[j]) / m_squared

    h = mp.matrix([[hessian(i, j) for j in range(dimension)] for i in range(dimension)])
    eigenvalues = list(mp.eigsy(h, eigvals_only=True))
    t = mp.mpf(PLANCK) / 1000 * mp.sqrt(m_squared)
    relative_norm = max(abs(x) for x in derivatives(even, a2)) / m_squared
    if relative_norm > mp.mpf("1e-50"):
        raise ArithmeticError("Stationarity residual is too large.")
    threshold = mp.mpf("1e-65")
    result = {
        "cycle_volumes_l11_cubed": list(map(float, even[:-1])),
        "meson_amplitude": float(even[-1]),
        "phase_stationary_by_cp": True,
        "relative_light_sign": relative_light_sign,
        "a2": float(a2),
        "independent_inputs_decimal": [mp.nstr(x, 65) for x in (*even, a2)],
        "V_over_M4_to_fourth": float(v) if abs(v / m_squared) > threshold else 0.0,
        "V_over_m32_squared_M4_squared": float(v / m_squared) if abs(v / m_squared) > threshold else 0.0,
        "m32_TeV": float(t),
        "mass_squared_over_m32_squared": [float(x) if abs(x) > threshold else 0.0 for x in eigenvalues],
        "scalar_masses_TeV": [float(t * mp.sqrt(x)) if x > threshold else 0.0
                              if abs(x) <= threshold else None for x in eigenvalues],
        "meson_F_fraction": float(meson_f / (v + 3 * m_squared)),
        "unit_wrapping_suppression_example": float(mp.exp(-2 * mp.pi * min(even[:-1]))),
        "gradient_over_m32_squared_max_upper": "1e-50",
    }
    if size == 1:
        result["exact_phase_null_vector_in_raw_coordinates"] = ["0", "0", "-3", "pi"]
    elif relative_light_sign == -1:
        result["raw_phase_coordinates"] = ["-5", "5", "pi"]
    return result, lambda s, r: float(even_v((mp.mpf(s), mp.mpf(r)), a2) / m_squared)


def replay():
    with mp.workdps(100):
        return {
            "one_tuned": build("one")[0],
            "one_rounded": build("one", a2_override=-mp.mpf(".0001") / mp.mpf("20.9"))[0],
            "one_negative_tilt": build("one", "-.001")[0],
            "one_positive_tilt": build("one", ".001")[0],
            "two_tuned": build("two")[0],
            "two_negative_tilt": build("two", "-.001")[0],
            "two_positive_tilt": build("two", ".001")[0],
            "two_opposite_phase_tuned": build("two", relative_light_sign=-1)[0],
            "two_opposite_phase_positive_tilt": build("two", ".001", relative_light_sign=-1)[0],
            "two_opposite_phase_negative_tilt": build("two", "-.001", relative_light_sign=-1)[0],
        }
