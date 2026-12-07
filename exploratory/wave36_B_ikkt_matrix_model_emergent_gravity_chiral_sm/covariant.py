"""Exact compressed doubletons and commuting Lorentzian saddle fluctuations."""
from itertools import product

from sympy import Matrix, Rational, diag, eye, sqrt, zeros


def cutoff(charge, cap):
    # Orthogonal Fock basis at fixed N_a - N_b. Construct one noncompact root.
    states = [(a, r + charge - a, b, r - b)
              for r in range(cap + 1)
              for a, b in product(range(r + charge + 1), range(r + 1))]
    index = {state: i for i, state in enumerate(states)}
    plus = zeros(len(states))
    for i, (a, a2, b, b2) in enumerate(states):
        target = (a + 1, a2, b + 1, b2)
        if target in index:
            plus[index[target], i] = sqrt((a + 1) * (b + 1))
    h = diag(*[Rational(a + b + 1, 2) for a, _, b, _ in states])
    minus = plus.H
    assert h * plus - plus * h == plus
    defect = 2 * h - (minus * plus - plus * minus)
    expected = [int(a + a2 == cap + charge) * (a + 1) * (b + 1)
                for a, a2, b, _ in states]
    assert defect == diag(*expected)
    rank = sum(value != 0 for value in expected)
    assert rank == (cap + charge + 1) * (cap + 1)
    return {"charge_n": charge, "radial_cutoff": cap, "matrix_dimension": len(states),
            "defect_rank": rank, "defect_operator_norm": max(expected),
            "defect_trace": sum(expected)}


def inertia(matrix):
    spectrum = matrix.eigenvals()
    return [
        sum(count for value, count in spectrum.items() if value > 0),
        sum(count for value, count in spectrum.items() if value < 0),
        spectrum.get(0, 0),
    ]


def diagonal_saddles():
    # Each pair denotes ten actual N=2 diagonal Hermitian matrices, diag(k, 0).
    eta = diag(-1, *([1] * 9))
    rows = []
    for label, components in (("timelike", (2, 0)), ("spacelike", (0, 3)),
                              ("null", (1, 1)), ("coincident", (0, 0))):
        k = Matrix([*components, *([0] * 8)])
        p2 = (k.T * eta * k)[0]
        transverse = (k.T * eta).nullspace()
        basis = Matrix.hstack(*transverse)
        quotient = basis
        eom = p2 * eye(10) - k * (k.T * eta)
        if p2 == 0 and k != zeros(10, 1):
            quotient = Matrix.hstack(*transverse[1:])
            assert Matrix.hstack(k, quotient).rank() == basis.cols
        if p2 == 0:
            assert eom * basis == zeros(10, basis.cols)
        kinetic = p2 * eta
        rows.append({
            "pair": label, "p2": int(p2),
            "gauge_fixed_hessian_eigenvalues": {
                str(value): count for value, count in kinetic.eigenvals().items()},
            "transverse_metric_inertia": inertia(basis.T * eta * basis),
            "transverse_quotient_metric_inertia": inertia(quotient.T * eta * quotient),
            "linearized_eom_nullity": 10 - eom.rank(),
            "gauge_orbit_dimension": int(k != zeros(10, 1)),
            "gaussian_nonzero_mode_log_coefficient": (
                str(Rational(10, 2) - Rational(16, 4) - 1) if p2 else None),
        })
    return rows


def calculate():
    fibre = [{"n": n, "multiplicity_by_spin": [2 * s + 1 for s in range(n + 1)]}
             for n in range(1, 6)]
    assert all(sum(row["multiplicity_by_spin"]) == (row["n"] + 1) ** 2 for row in fibre)
    return {"compressed_doubleton": [cutoff(n, cap) for n in range(3) for cap in range(7)],
            "semiclassical_fibre": fibre, "diagonal_saddles": diagonal_saddles()}
