"""Exact Lie-bracket arithmetic for the two classical product saddles."""

from fractions import Fraction
from itertools import product


METRIC = (-1, 1, 1, 1, 1, -1)


def so_coefficient(a, b, c, d, p, q):
    """Coefficient of i M[p,q] in [M[a,b], M[c,d]], p != q."""
    def term(i, j, u, v):
        orientation = int((u, v) == (p, q)) - int((u, v) == (q, p))
        return METRIC[i] * int(i == j) * orientation

    return term(a, c, b, d) - term(a, d, b, c) - term(b, c, a, d) + term(b, d, a, c)


def spacetime_double_commutator(axis):
    """Summed output coefficients in the independent antisymmetric basis."""
    basis = [(p, q) for q in range(6) for p in range(q)]
    rows = []
    for mu in range(4):
        output = {
            (p, q): -sum(
                METRIC[nu] * so_coefficient(nu, axis, mu, axis, u, v)
                * so_coefficient(nu, axis, u, v, p, q)
                for nu in range(4) for u, v in basis
            )
            for p, q in basis
        }
        assert all(value == 0 for monomial, value in output.items() if monomial != (mu, axis))
        rows.append(output[mu, axis])
    return rows


def epsilon(i, j, k):
    if len({i, j, k}) < 3:
        return 0
    return 1 if (i, j, k) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] else -1


def compact_contractions():
    double = [
        [-sum(epsilon(j, i, k) * epsilon(j, k, p) for j, k in product(range(3), repeat=2))
         for p in range(3)] for i in range(3)
    ]
    cubic = [
        [sum(epsilon(i, j, k) * epsilon(j, k, p) for j, k in product(range(3), repeat=2))
         for p in range(3)] for i in range(3)
    ]
    expected = [[2 * int(i == p) for p in range(3)] for i in range(3)]
    assert double == cubic == expected
    return [double[i][i] for i in range(3)], [cubic[i][i] for i in range(3)]


def soft_quartic_coefficients(spacetime, compact):
    return [*spacetime, *[Fraction(3, 2) * c for c in compact * 2]]


def polarized_residuals(spacetime, compact, cubic, radius):
    parallel = [Fraction(c, 96) + Fraction(1, 32) for c in spacetime]
    sphere = [
        c * radius**2 + Fraction(3, 32) - Fraction(d, 2) * radius
        for c, d in zip(compact, cubic, strict=True)
    ]
    residuals = [*parallel, 0, 0, 0, *sphere]
    assert all(value == 0 for value in residuals)
    return [int(value) for value in residuals]


def build_results():
    parallel_t = spacetime_double_commutator(4)
    parallel_x = spacetime_double_commutator(5)
    compact, cubic = compact_contractions()
    soft_quartic = soft_quartic_coefficients(parallel_t, compact)
    soft = [c - 3 for c in soft_quartic]
    assert soft == [0] * 10
    return {
        "soft_tree": {
            "deformation": "uniform signed quadratic bosonic mass; momentum embedding",
            "quartic_coefficients_in_Omega_squared_X_units": [int(c) for c in soft_quartic],
            "eom_residual_coefficients": [int(c) for c in soft],
            "max_relative_eom_residual": 0,
            "spacetime_inactive_coordinates": 0,
            "compact": "fuzzy S2 times fuzzy S2",
            "radius_squared_in_Omega_squared_units": "3/2",
            "bosonic_shift_in_Omega_squared_units": -3,
            "linear_mass_insertion_in_half_trace_log_times_Omega_squared": 5 * -3,
        },
        "polarized_bosonic_tree": {
            "deformation": "real Lorentzian bosonic continuation; spatial Myers triple",
            "spacetime_quartic_coefficient_in_r_squared_X_units": parallel_x,
            "compact_double_and_epsilon_contractions": [compact, cubic],
            "eom_residual_coefficients": polarized_residuals(
                parallel_x, compact, cubic, Fraction(3, 8)
            ),
            "second_root_eom_residual_coefficients": polarized_residuals(
                parallel_x, compact, cubic, Fraction(1, 8)
            ),
            "max_relative_eom_residual": 0,
            "spacetime_inactive_coordinates": 3,
            "compact": "fuzzy S2",
            "radius_in_Omega_units": "3/8",
        },
        "soft_tree_compact_singlet": {
            "compact_laplacian_and_flux_addends": {"3": [0, 0], "4": [0, 0]},
            "matrix_gauge_ward": "exact by conjugation covariance at the saddle",
            "tree_metric_sector": "contains two Ricci-flat wave modes and further physical modes",
            "tree_higher_spin": "four-dimensional higher-spin tower survives the compact singlet restriction",
            "leading_spin_zero_probe_vertex_support_in_fiber_degree": [1],
        },
        "physical_one_loop": {
            "saddle_residual": None,
            "newton_sign": None,
            "positive_massless_helicities": None,
            "fierz_pauli_ward_verified": False,
            "extra_sourced_poles": None,
            "negative_sourced_residues": None,
            "higher_spin": {
                str(spin): {"pole_mass_over_H": None, "stress_source_residue": None}
                for spin in (3, 4)
            },
        },
    }
