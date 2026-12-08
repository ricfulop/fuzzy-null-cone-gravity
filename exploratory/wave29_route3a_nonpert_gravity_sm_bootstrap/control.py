"""A soluble partial-wave control, with no gravitational crossing map."""
from fractions import Fraction

import cvxpy as cp
from flint import arb, ctx, fmpq

ctx.prec = 160


def ball(value):
    value = Fraction(value)
    return arb(fmpq(value.numerator, value.denominator))


def f_components(energy):
    """Return coefficients in Re f = λ r, Im f = λ y, for E = sqrt(s)/M."""
    w = Fraction(energy, 2)
    norm = (1 + w) * (1 + w**2)
    return -w**2 / norm, w / norm


def verify_endpoint(energy):
    """Rebuild the primal boundary and a PSD separating dual at one energy."""
    r, y = f_components(energy)
    cap = y / (r*r + y*y)
    real, imag = cap*r, cap*y
    # K(λ) = [[λ y, conj(λ f0)], [λ f0, 1]].
    # Dual D = (1, -f*) (1, -f*)† has det D = 0 and trace D > 0.
    # Its pairing with K(λ) equals y (cap - λ) identically.
    constant = real*real + imag*imag
    slope = y - 2*(real*r + imag*y)
    det = imag - constant
    if (det, constant, slope) != (0, cap*y, -y):
        raise ArithmeticError("Invalid exact primal or dual identity")
    if not (ball(y) > 0 and ball(imag) > 0 and ball(constant) > 0
            and ball(1 + constant) > 0):
        raise ArithmeticError("Arb could not verify the PSD signs")
    return cap


def moment_weight(spin, order):
    return Fraction(1, (spin + 1)**order)


def solve_control(spins, energies):
    """Maximize three linear moments over the finite collocation cone."""
    cap = verify_endpoint(energies[-1])
    lam = cp.Variable(len(spins), nonneg=True)
    constraints = []
    for energy in energies:
        r, y = f_components(energy)
        for value in lam:
            # Real form of the complex Hermitian cone, ordered (a, Re, Im).
            constraints.append(cp.bmat([
                [float(y) * value, float(r) * value, float(y) * value],
                [float(r) * value, 1, 0],
                [float(y) * value, 0, 1],
            ]) >> 0)
        if verify_endpoint(energy) < cap:
            raise ArithmeticError("Endpoint is not the tightest constraint")
    rows = []
    for order in (1, 2, 3):
        weights = [moment_weight(j, order) for j in spins]
        obj = cp.sum(cp.multiply([float(w) for w in weights], lam))
        problem = cp.Problem(cp.Maximize(obj), constraints)
        value = problem.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-10,
                              tol_gap_rel=1e-10, tol_feas=1e-10)
        exact = cap * sum(weights)
        if problem.status != cp.OPTIMAL or abs(value - float(exact)) > 2e-8:
            raise ArithmeticError(f"Solver missed exact endpoint for moment {order}")
        rows.append({"order": order, "finite_primal": str(exact), "finite_dual": str(exact),
                     "exact_gap": "0", "all_energy_control_max": str(sum(weights))})
    return {"spins": spins, "energies": energies, "finite_lambda_max": str(cap), "moments": rows}


def pole_smearing(k, eps):
    """Born pole test with measure x(1−x)^k dx, x = q²/Q²."""
    full = Fraction(1, k + 1)
    omitted = (1 - (1 - eps)**(k + 1)) / (k + 1)
    if not (ball(omitted) > 0 and ball(eps - omitted) > 0):
        raise ArithmeticError("Born endpoint remainder escaped its envelope")
    return {"k": k, "x_split": str(eps), "pole_moment": str(full),
            "omitted_pole_moment": str(omitted), "uniform_absolute_error_bound": str(eps)}


def cumulative_weight(energy):
    """∫ Im f ds/M² for λ=1 from 0 to energy, one spin/eigenchannel."""
    w = ball(Fraction(energy, 2))
    return 4*(1+w).log() + 2*(1+w*w).log() - 4*w.atan()


def band_rows():
    rows = []
    for n in range(101):
        energy = Fraction(n, 50)
        value = cumulative_weight(energy)
        if n and not value > 0:
            raise ArithmeticError("Arb could not verify nonzero continuum weight")
        rows.append({"energy": str(energy), "weight_arb": str(value)})
    return rows


def prop_benchmark():
    """Knorr's two-point small-p² coefficients, Eqs. (8)–(9)."""
    pi = arb.pi()
    fixed_point = 570*pi/833
    a = 7/(20*pi)
    c = (5927 + 3360*((2*fixed_point).log() - arb.const_euler()))/(9600*pi)
    if not (a > ball("0.1114") and a < ball("0.1115")
            and c > ball("0.2946") and c < ball("0.2948")):
        raise ArithmeticError("Knorr coefficient transcriptions failed")
    return {"A_h_arb": str(a), "C_h_arb": str(c)}
