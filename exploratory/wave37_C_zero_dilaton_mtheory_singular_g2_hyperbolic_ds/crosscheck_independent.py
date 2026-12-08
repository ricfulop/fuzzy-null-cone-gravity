"""Independent checks from serialized inputs, with no project imports."""
import argparse
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from mpmath import mp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def g2_check(key, row):
    one = key.startswith("one_")
    *point, a2 = map(mp.mpf, row["independent_inputs_decimal"])
    ranks = (8, 12) if one else (8, 10, 11, 13, 15)
    n = [1 / mp.mpf(j) for j in ranks]
    phase = row["relative_light_sign"]
    if not one:
        # Solve for A5 by requiring W_H=0 at W=0 at the heavy-sector root.
        a4 = mp.mpf("-.445")
        q = -(n[2] - n[4]) / (a4 * (n[3] - n[4]))
        h = mp.log(q) / (4 * mp.pi * (n[2] - n[3]))
        a5 = -(mp.exp(-4 * mp.pi * (n[2] - n[4]) * h)
                + a4 * mp.exp(-4 * mp.pi * (n[3] - n[4]) * h))

    def superpotential(z):
        t, meson = z[:-1], z[-1]
        gauge = t[0] if one else 2*t[0] + t[1]
        if one:
            w = mp.mpf(".0001")
        else:
            w = phase
        value = (w * meson**(-2*n[0]) * mp.exp(-2*mp.pi*n[0]*gauge)
                 + phase*a2*mp.exp(-2*mp.pi*n[1]*gauge))
        if not one:
            value += sum(a*mp.exp(-2*mp.pi*k*sum(t)) for a, k in zip((1, a4, a5), n[2:]))
        return value

    weights = [7, 0] if one else [1, 6, 0]
    dim = len(point)

    def energy(raw):
        re, im = raw[:dim], raw[dim:]
        z = [re[i] + mp.j * im[i] for i in range(dim - 1)]
        z.append(re[-1] * mp.exp(mp.j * im[-1]))
        w = superpotential(z)
        k = abs(z[-1])**2 - sum(weights[i] * mp.log(2*re[i]) for i in range(dim-1))
        squared = mp.exp(k) * abs(w)**2
        fsum = mp.zero
        for i in range(dim):
            dw = mp.diff(lambda x: superpotential([*z[:i], x, *z[i+1:]]), z[i])
            ki = -weights[i]/(2*re[i]) if i < dim-1 else mp.conj(z[i])
            kii = weights[i]/(4*re[i]**2) if i < dim-1 else mp.one
            fsum += abs(dw+ki*w)**2 / kii
        return mp.exp(k)*fsum-3*squared, squared

    x = point + [mp.zero]*dim
    value, squared = energy(x)
    metric = [weights[i]/(2*point[i]**2) for i in range(dim-1)]
    metric = [*metric, mp.mpf(2), *metric, 2*point[-1]**2]
    step = mp.mpf("1e-14")

    def shifted(*offsets):
        coordinate = x.copy()
        for axis, count in offsets:
            coordinate[axis] += count*step
        return energy(coordinate)[0]

    gradient = max(abs(shifted((i,1))-shifted((i,-1)))/(2*step*squared)
                   for i in range(2*dim))
    H = mp.matrix(2*dim)
    for i in range(2*dim):
        for j in range(i+1):
            numerator = sum(si*sj*shifted((i,si), (j,sj))
                            for si in (-1,1) for sj in (-1,1))
            hess = numerator/(4*step**2*squared*mp.sqrt(metric[i]*metric[j]))
            H[i,j] = H[j,i] = hess
    actual = list(mp.eigsy(H, eigvals_only=True))
    expected = row["mass_squared_over_m32_squared"]
    error = max(abs(float(x)-y)/max(1, abs(y)) for x, y in zip(actual, expected))
    if (gradient > mp.mpf("1e-13") or error > 2e-13 or
            abs(float(value/squared)-row["V_over_m32_squared_M4_squared"]) > 1e-14):
        raise ArithmeticError(f"G2 mismatch for {key}")
    return {"max_relative_or_unit_absolute_eigenvalue_error": error,
            "max_normalized_gradient_residual": float(gradient)}


def radial_shooting(patch):
    ell = patch["ell_over_l11"]
    rc0 = patch["Rc0_calibrated_to_one_eigenvalue"]
    flux_over_v = patch["N7_over_v7_fiducial"]
    expect = patch["mesh_sequence"][-1]["first_four_radial_constraint_eigenvalues"]

    def potential(y):
        rc = rc0 * (np.cosh(3*y/ell) / np.cosh(1.5))**(1/3)
        return (-42/ell**2 - .5*flux_over_v**2/ell**14 + rc**-11)/3

    def outer_derivative(lam):
        def ode(y, w):
            return [w[1], (potential(y)-lam)*w[0] - 6/ell/np.tanh(6*y/ell)*w[1]]

        start = 1e-4
        bend = (potential(0)-lam)/4
        solution = solve_ivp(ode, [start, ell/2], [1+bend*start**2, 2*bend*start],
                             rtol=2e-11, atol=2e-12, method="DOP853")
        if not solution.success:
            raise ArithmeticError(solution.message)
        return solution.y[1, -1]

    roots = [brentq(outer_derivative, ref-2e-6, ref+2e-6, xtol=1e-15) for ref in expect]
    max_difference = max(abs(a-b) for a, b in zip(roots, expect))
    if max_difference >= 2e-7:
        raise ArithmeticError("Radial shooting and finite volumes differ.")
    return {"radial_shooting_eigenvalues": roots, "max_radial_absolute_difference": max_difference}


def check(g2, hyper):
    a, b, d = list(map(Fraction, hyper["volume"]["coefficients_exact"]))
    if (6*a - 12*b + 14*d, a-b+d, 2*(81*a-324*b+441*d)/63) != (
            0, Fraction(1, 6), Fraction(10, 7)):
        raise ArithmeticError("Volume benchmark mismatch.")
    with mp.workdps(80):
        independent_g2 = {key: g2_check(key, row) for key, row in g2.items()}
    return {"g2": independent_g2, "hyperbolic": radial_shooting(hyper["radial_patch"]),
            "volume_exact_checked": True}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("results", type=Path)
    inputs = json.loads(parser.parse_args().results.read_text())
    print(json.dumps(check(inputs["g2"], inputs["hyperbolic"]), indent=2, allow_nan=False))
