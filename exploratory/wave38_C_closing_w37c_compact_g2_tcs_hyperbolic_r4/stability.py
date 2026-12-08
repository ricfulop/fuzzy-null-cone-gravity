"""Six-field Taylor response of the pinned opposite-phase benchmark."""
import hashlib
import json
import subprocess

from mpmath import mp

UPSTREAM = "d51663bc"
UPSTREAM_ROOT = "artifacts/wave37-C-zero-dilaton-mtheory-singular-g2-hyperbolic-ds-2026-12-07/"
DIGESTS = {
    "report.md": "645c9c568b3ad13d06d9441167359f4b53b72a3a7c892dde5fe05a68c2183842",
    "results.json": "f01c62a175ea17954d8c6ad5a4ce6a60cf0c7264db67bc85d5ac7d7b9f3ce8ae",
}


def inputs():
    files = {}
    for name, expected in DIGESTS.items():
        data = subprocess.check_output(["git", "show", UPSTREAM + ":" + UPSTREAM_ROOT + name])
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError("Upstream custody failed")
        files[name] = data
    return json.loads(files["results.json"])


def evaluate(fields, a2, instanton=0, kahler=0):
    s1, s2, r, t1, t2, phase = fields
    t1, t2 = s1 + mp.j * t1, s2 + mp.j * t2
    phi = r * mp.exp(mp.j * phase)
    two_pi = 2 * mp.pi
    n3, n4, n5 = (mp.one / k for k in (11, 13, 15))
    a4 = mp.mpf("-.445")
    ratio = (n5 - n3) / (a4 * (n4 - n5))
    a5 = -ratio**((n5 - n3) / (n3 - n4)) - a4 * ratio**((n5 - n4) / (n3 - n4))
    rates = [(two_pi * q1 / n, two_pi * q2 / n)
             for q1, q2, n in [(2, 1, 8), (2, 1, 10), (1, 1, 11),
                               (1, 1, 13), (1, 1, 15), (1, 0, 1)]]
    amplitudes = (-r**(-mp.one / 4) * mp.exp(-mp.j * phase / 4), -a2, 1, a4, a5, instanton)
    terms = [a * mp.exp(-k1 * t1 - k2 * t2)
             for a, (k1, k2) in zip(amplitudes, rates)]
    w = sum(terms)
    ps = [mp.mpf(2) / 9, mp.mpf(4) / 3]
    ss = [s1, s2]
    q = mp.fprod(s**(-p) for s, p in zip(ss, ps))
    correction = kahler * q
    k = -mp.log(2 * s1) - 6 * mp.log(2 * s2) + r*r + correction
    weights = [1, 6]
    g = mp.matrix(2)
    dt = mp.matrix(2, 1)
    for i, (s, exponent, weight) in enumerate(zip(ss, ps, weights)):
        dt[i] = -sum(pair[i] * term for pair, term in zip(rates, terms))
        dt[i] -= (weight + exponent * correction) * w / (2 * s)
        for j in range(2):
            g[i, j] = correction * exponent * ps[j] / (4 * s * ss[j])
        g[i, i] += (weight + correction * exponent) / (4 * s*s)
    dphi = -terms[0] / (4 * phi) + mp.conj(phi) * w
    v = mp.exp(k) * (mp.re((dt.H * mp.lu_solve(g, dt))[0]) + abs(dphi)**2 - 3 * abs(w)**2)
    metric = mp.diag([0, 0, 2, 0, 0, 2*r*r])
    for offset in (0, 3):
        for i in range(2):
            for j in range(2):
                metric[offset+i, offset+j] = 2 * g[i, j]
    return v, mp.exp(k) * abs(w)**2, metric, w, q


def response():
    upstream = inputs()
    benchmark = upstream["g2"]["two_opposite_phase_positive_tilt"]
    with mp.workdps(63):
        *even, a2 = map(mp.mpf, benchmark["independent_inputs_decimal"])
        origin = tuple(even + [mp.zero] * 3)
        v0, m32_sq, metric, w0, q = evaluate(origin, a2)
        unit = mp.exp(-2 * mp.pi * origin[0])

        def potential(*args):
            fields, real_a, imag_a, c = args[:6], *args[6:]
            return evaluate(fields, a2, mp.mpc(real_a, imag_a), c)[0] / m32_sq

        def derivative(at, *indices):
            return mp.diff(potential, at, tuple(indices.count(i) for i in range(9)))

        at = (*origin, 0, 0, 0)
        h = mp.matrix([[derivative(at, i, j) for j in range(6)] for i in range(6)])
        inv_l = mp.inverse(mp.cholesky(metric))
        spectrum, vectors = mp.eigsy(inv_l * h * inv_l.T)
        lowest = spectrum[0]
        direction = inv_l.T * vectors[:, 0]
        gradient = [derivative(at, i) for i in range(6)]
        if max(map(abs, gradient)) > mp.mpf("1e-42"):
            raise ArithmeticError("Pinned point failed stationarity check")
        rows = []
        for index, name in enumerate(("unit_m2_cosine", "unit_m2_sine", "volume_kahler_shift"), 6):
            def fields_and_coeff(step):
                values = [mp.zero] * 3
                values[index-6] = step
                return values

            shift = mp.lu_solve(h, -mp.matrix([derivative(at, i, index) for i in range(6)]))

            def moved_metric(step):
                a, b, c = fields_and_coeff(step)
                moved = [x + step * dx for x, dx in zip(origin, shift)]
                return evaluate(moved, a2, mp.mpc(a, b), c)[2]

            # Compute a directional derivative. This includes the shifted kinetic metric
            # and directional third derivative of the original potential.
            def correction(i, j):
                orders = tuple((k == i) + (k == j) for k in range(6))

                def along(step):
                    point = tuple(x + step * dx for x, dx in zip(origin, shift))
                    values = fields_and_coeff(step)
                    return mp.diff(lambda *x: potential(*x, *values), point, orders)

                # Nested finite differences at a fixed high-precision step avoid
                # differentiating a finite difference with a smaller outer step.
                step = mp.mpf("1e-16")
                return (along(step) - along(-step)) / (2 * step)

            step = mp.mpf("1e-16")
            delta_g = (moved_metric(step) - moved_metric(-step)) / (2 * step)
            delta_h = mp.matrix([[correction(i, j) for j in range(6)] for i in range(6)])
            slope = (direction.T * (delta_h - lowest * delta_g) * direction)[0]
            dv = derivative(at, index)
            rows.append({
                "deformation": name,
                "dV_over_m32_squared_M4_squared": float(dv),
                "dlight_m2_over_fixed_m32_squared": float(slope),
                "canonical_stationary_shift_norm_per_unit": float(mp.norm(mp.cholesky(metric).T * shift)),
                "linear_zero_of_light_m2": float(-lowest/slope) if abs(slope) > mp.mpf("1e-35") else None,
                "coefficient_max_for_observed_cc_without_retuning":
                    float(mp.mpf("6.4e-94") / abs(dv)) if abs(dv) > mp.mpf("1e-35") else None,
            })

        def cp_solve(real_a, c):
            """Follow the even-field critical point with the axions in the CP slice."""
            def point(avg, difference, dr):
                return (origin[0] + avg + difference, origin[1] + avg - difference,
                        origin[2] + dr, *origin[3:])

            def v_even(avg, difference, dr):
                return potential(*point(avg, difference, dr), real_a, 0, c)

            def gradient_even(*coordinates):
                return tuple(mp.diff(v_even, coordinates, orders)
                             for orders in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))

            solution = mp.findroot(gradient_even, (0, 0, 0),
                                   tol=mp.mpf("1e-90"), maxsteps=20)
            moved = point(*solution)
            at_moved = (*moved, real_a, 0, c)
            residual = max(map(abs, gradient_even(*solution)))
            if residual > mp.mpf("1e-38"):
                raise ArithmeticError("Sourced CP extremum did not converge")
            new_metric = evaluate(moved, a2, real_a, c)[2]
            transform = mp.inverse(mp.cholesky(new_metric))
            hessian = mp.matrix([[derivative(at_moved, i, j) for j in range(6)] for i in range(6)])
            new_spectrum = mp.eigsy(transform * hessian * transform.T, eigvals_only=True)
            return {
                "A_real": float(real_a),
                "c": float(c),
                "shifted_fields_decimal": [mp.nstr(x, 53) for x in moved],
                "V_over_fixed_m32_squared_M4_squared": float(potential(*at_moved)),
                "light_m2_over_fixed_m32_squared": float(new_spectrum[0]),
                "next_m2_over_fixed_m32_squared": float(new_spectrum[1]),
                "stationarity_in_scaled_raw_coordinates": float(residual),
            }

        samples = [cp_solve(a, c) for a, c in
                   [(-1, 0), (1, 0), (mp.mpf("1.27"), 0),
                    (mp.mpf("1.29"), 0), (mp.mpf("1.28078"), 0),
                    (mp.mpf("1.28080"), 0), (0, -1), (0, 1)]]

        # The sine deformation reverses under CP. Its first-order even
        # observables vanish, so compute the stationary quadratic energy.
        j = 7
        force = mp.matrix([derivative(at, i, j) for i in range(6)])
        cc_sine_quadratic = (derivative(at, j, j) - (force.T * mp.lu_solve(h, force))[0]) / 2
        return {
            "spectrum_over_m32_squared": list(map(float, spectrum)),
            "m32_TeV": float(mp.sqrt(m32_sq) * mp.mpf("2.435e15")),
            "V_over_M4_fourth": float(v0),
            "V_over_m32_squared_M4_squared": float(v0 / m32_sq),
            "m2_norm_threshold_over_m32_squared": float(lowest),
            "m2_norm_threshold_TeV_squared": float(lowest * m32_sq * mp.mpf("2.435e15")**2),
            "W_abs": float(abs(w0)),
            "unit_m2_suppression": float(unit),
            "unit_m2_over_W_abs": float(unit / abs(w0)),
            "volume_kahler_shape": float(q),
            "observed_cc_over_m32_squared_M4_squared": 6.4e-94,
            "bare_exponential_over_cc_ratio": float(unit / mp.mpf("6.4e-94")),
            "sine_stationary_energy_quadratic_coefficient": float(cc_sine_quadratic),
            "sine_max_coefficient_for_observed_cc": float(mp.sqrt(mp.mpf("6.4e-94") / abs(cc_sine_quadratic))),
            "responses": rows,
            "finite_cp_samples": samples,
        }
