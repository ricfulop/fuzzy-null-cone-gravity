"""Four-dimensional angular projectors and exact regulated Born-pole diagnostics."""

from math import factorial

from exact import P, Q, arb, decimal, jacobi


def wigner_entry(j, m, n, y):
    """Jacob–Wick rotation d^j_{m,n}; y=sin²(theta/2), integer J and m>=n>=0."""
    if j < m:
        return arb(0)
    y = arb(y)
    normalization = Q(factorial(j + m) * factorial(j - m),
                      factorial(j + n) * factorial(j - n))
    # Finite factorial sum fixes the off-diagonal phase.
    value = arb(0)
    for k in range(j - m + 1):
        term = Q((-1)**(k + m - n) * factorial(j + n) * factorial(j - n),
                 factorial(j + n - k) * factorial(k) *
                 factorial(m - n + k) * factorial(j - m - k))
        value += (arb(term) * y**k * (1 - y)**(j - m - k))
    return (arb(normalization).sqrt() * y.sqrt()**(m - n) *
            (1 - y).sqrt()**(m + n) * value)


def born_projection(j, m, eps):
    """Re a_J/(G_N s), for the helicity-conserving t-pole alone at eps=mu/sqrt(s)."""
    polynomial = (1 - P)**m * jacobi(j - m, 2*m)
    rational = sum((polynomial[k] * (1 - eps**(2*k)) / (2*k)
                    for k in range(1, len(polynomial))), Q(0))
    return polynomial[0] * (1 / arb(eps)).log() + arb(rational)


def helicity_audit():
    entries = [
        ("hh_equal", 0, 0), ("hh_opposite", 4, 4), ("hh_flip", 4, 0),
        ("scalar_to_hh_equal", 0, 0), ("scalar_to_hh_opposite", 4, 0),
        ("vector_pair_conserving", 2, 2), ("vector_pair_flip", 2, 0),
        ("fermion_pair_conserving", 1, 1), ("fermion_pair_flip", 1, 0),
        ("hh_to_vector_pair", 4, 2), ("hh_to_fermion_pair", 4, 1),
    ]
    angular = {name: {"m": m, "n": n, "J_min_kinematic": m,
                      "d_at_J4_and_y1over4": decimal(wigner_entry(4, m, n, Q(1, 4)))}
               for name, m, n in entries}
    born = []
    for eps in (Q(1, 10), Q(1, 1000), Q(1, 10**6)):
        for j, m in ((0, 0), (2, 0), (2, 2), (1, 1), (4, 4)):
            f = born_projection(j, m, eps)
            critical = 1 / (2 * abs(f))
            born.append({"epsilon": str(eps), "J": j, "m": m, "Re_a_over_Gs": decimal(f),
                         "Gs_critical_for_fixed_Re": decimal(critical),
                         "at_Gs_1": "infeasible" if abs(f) > arb("0.5") else "feasible"})
    return {"angular_entries": angular, "born_only_optical_cone": born,
            "crossing_matrix_and_species_vertices_implemented": False}
