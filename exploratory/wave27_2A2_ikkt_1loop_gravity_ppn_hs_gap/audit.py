"""Exact compact blocks and heat coefficients. External loop inputs stay open."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product

from sympy import zeros

from verdict import Evidence, classify


OPEN = {
    "A": ("The Lorentzian relative determinant on a specified stationary product, including "
          "both resolvent terms on the complete constrained frame space and the conserved source map."),
    "B": ("The regulated noncompact doubleton trace and the shifted saddle Hessian, including "
          "the finite subtraction conditions and the spacetime-dependent compact-trace self-energy."),
    "C": ("The Lorentzian Majorana-Weyl Pfaffian contour and relative determinant on the "
          "position-projected background, including their variation on the corrected saddles."),
}


def weights(level):
    """Dynkin coordinates of the monomial basis of Sym^level(3)."""
    return [(u - v, v - (level - u - v))
            for u in range(level + 1) for v in range(level - u + 1)]


def end_weights(level):
    w = weights(level)
    return Counter((a - c, b - d) for (a, b), (c, d) in product(w, repeat=2))


def cp_shell(k):
    return end_weights(k) - end_weights(k - 1) if k else {(0, 0): 1}


def compact_terms(geometry, n):
    """Multiplicity, Box_K/a^2, sum of ordered flux squares/a^4."""
    if geometry == "S2xS2":
        for l, r in product(range(n), repeat=2):
            casimir = l * (l + 1) + r * (r + 1)
            yield (2*l + 1)*(2*r + 1), Q(casimir), Q(2*casimir)
    elif geometry == "CP2_six":
        for k in range(n + 1):
            casimir = k * (k + 2)
            for (p, q), count in sorted(cp_shell(k).items()):
                h2 = Q(p*p + p*q + q*q, 3)
                yield count, casimir - h2, casimir + 2*h2
    else:
        raise ValueError(geometry)


def undeformed():
    rows = []
    for geometry, n in product(("S2xS2", "CP2_six"), range(2, 6)):
        terms = tuple(compact_terms(geometry, n))
        mixed = sum(d*f/b for d, b, f in terms if b)
        rows.append({
            "geometry": geometry, "N": n,
            "compact_End_dimension": sum(d for d, _, _ in terms),
            "compact_eigenvalues_multiplicities": [
                [d, str(b), str(f)] for d, b, f in terms
            ],
            "mixed_sum_at_zero_fiber_mass": str(mixed),
            "GN_inverse_in_a2_over_rho2_units_at_leading_mixed_order_s0": str(mixed / 12),
            "static_radial_tree_eom_in_a2_X_units": 2,
            "universal_supertrace_powers_0_1_2": [0, 0, 0],
        })
    return rows


def spin_couplings(l, twice_s):
    """Blocks of S dot L on the exact unnormalized lowering bases."""
    s = Q(twice_s, 2)
    groups = defaultdict(list)
    for i, j in product(range(2*l + 1), range(twice_s + 1)):
        groups[i+j].append((i, j))
    for states in groups.values():
        indices = {state: i for i, state in enumerate(states)}
        block = zeros(len(states))
        for col, (i, j) in enumerate(states):
            block[col, col] = (l-i)*(s-j)
            if (i-1, j+1) in indices:
                block[indices[i-1, j+1], col] = Q(i*(2*l-i+1), 2)
            if (i+1, j-1) in indices:
                block[indices[i+1, j-1], col] = Q(j*(twice_s-j+1), 2)
        yield block


def spin_spectrum(l, twice_s):
    s = Q(twice_s, 2)
    j = abs(l-s)
    eigenvalues = Counter()
    while j <= l+s:
        eigenvalues[(j*(j+1)-l*(l+1)-s*(s+1))/2] = int(2*j + 1)
        j += 1
    return eigenvalues


def matrix_spectra():
    """Exact characteristic roots of every compact angular-momentum block used."""
    checked = 0
    for l, twice_s in product(range(6), (1, 2)):
        actual = Counter()
        for block in spin_couplings(l, twice_s):
            actual.update({Q(e): n for e, n in block.eigenvals().items()})
            checked += 1
        if actual != spin_spectrum(l, twice_s):
            raise ArithmeticError((l, twice_s, actual))
    return checked


def moments(boson, ghost, fermion):
    """Weights are twice the three determinant log coefficients."""
    return [
        sum(d*x**k for d, x in boson) - 2*sum(d*x**k for d, x in ghost)
        - Q(1, 2)*sum(d*x**k for d, x in fermion)
        for k in range(3)
    ]


def soft():
    rows = []
    for n, m in product(range(2, 6), repeat=2):
        total = [Q(0)] * 3
        laplacian_trace = Q(0)
        for l, r in product(range(n), range(m)):
            ll, rr = l*(l+1), r*(r+1)
            a2 = Q(3, 2)
            k = a2*(ll+rr)
            dl, dr = 2*l+1, 2*r+1
            boson = [(4*dl*dr, k-3)]
            boson += [(d*dr, k-3-2*a2*v) for v, d in spin_spectrum(l, 2).items()]
            boson += [(d*dl, k-3-2*a2*v) for v, d in spin_spectrum(r, 2).items()]
            fermion = [(4*d*e, k-2*a2*(v+w))
                       for (v, d), (w, e) in product(spin_spectrum(l, 1).items(),
                                                     spin_spectrum(r, 1).items())]
            h = moments(boson, [(dl*dr, k)], fermion)
            if h != [0, -30*dl*dr, (90-60*k)*dl*dr]:
                raise ArithmeticError((l, r, h))
            total = [a+b for a, b in zip(total, h, strict=True)]
            laplacian_trace += dl*dr*k
        rows.append({
            "compact_dimensions": [n, m], "str_powers_0_1_2": [int(x) for x in total],
            "tr_compact_Box_over_Omega2": int(laplacian_trace),
            "compact_dilation_log_tadpole_over_Omega4_before_external_density":
                int(30*laplacian_trace),
        })
    return rows


def polarized():
    rows = []
    for n, a in product(range(2, 7), (Q(1, 8), Q(3, 8))):
        totals = {}
        transverse = []
        for name, mu in (("published", Q(1, 4)), ("requested_same_orientation", Q(-3, 4)),
                         ("requested_reversed_orientation", Q(3, 4))):
            total = [Q(0)] * 3
            for l in range(n):
                d = 2*l+1
                k = a*a*l*(l+1)
                v = [(count, k+Q(3, 32)+(a-2*a*a)*e)
                     for e, count in spin_spectrum(l, 2).items()]
                b = [(7*d, k+Q(1, 32)), *v]
                f = [(8*count, (2*a*e+mu)**2)
                     for e, count in spin_spectrum(l, 1).items()]
                h = moments(b, [(d, k)], f)
                if name == "published":
                    if h != [0, 0, Q(d, 512)]:
                        raise ArithmeticError((n, l, a, h))
                    for e, count in spin_spectrum(l, 2).items():
                        if l == 0 or e != -1:
                            transverse.append((count, k+Q(3, 32)+(a-2*a*a)*e))
                total = [x+y for x, y in zip(total, h, strict=True)]
            totals[name] = [str(x) for x in total]
        rows.append({
            "N": n, "radius_over_Omega": str(a), "str_powers_0_1_2": totals,
            "compact_radial_tree_eigenvalue_over_Omega2": str(6*a*a-2*a+Q(3, 32)),
            "compact_transverse_tree_negative_count": sum(d for d, x in transverse if x < 0),
            "compact_transverse_tree_min_over_Omega2": str(min(x for _, x in transverse)),
        })
    return rows


def occupation_generators(n):
    """Unnormalized homogeneous monomial representation of gl(3)."""
    states = [(p, q, n-p-q) for p in range(n+1) for q in range(n-p+1)]
    positions = {state: i for i, state in enumerate(states)}
    generators = {}
    for i, j in product(range(3), repeat=2):
        op = zeros(len(states))
        for col, state in enumerate(states):
            if state[j]:
                nxt = list(state)
                nxt[j] -= 1
                nxt[i] += 1
                op[positions[tuple(nxt)], col] = state[j]
        generators[i, j] = op
    return generators


def commutator(x, y):
    return x*y-y*x


def cp_matrix_checks():
    """Check the six-generator compact EOM in explicit finite matrices."""
    checked = 0
    for n in range(2, 6):
        e = occupation_generators(n)
        roots = [e[j, k] for j, k in sorted(e) if j != k]
        for x in roots:
            double = sum((commutator(y, commutator(e[k, j], x))/2
                          for (j, k), y in e.items() if j != k), zeros(x.rows))
            if double != 2*x:
                raise ArithmeticError((n, x))
            checked += 1
    return checked


def cassini_control():
    """Scalar residue control under a universal massless flat-source ansatz."""
    delta = Q(23, 1_000_000)
    return {"FP_trace": "-1/2", "FP_gamma_minus_1": "0",
            "positive_scalar_relative_residue_strict_upper": str(delta/(4-2*delta)),
            "negative_scalar_relative_residue_strict_lower": str(-delta/(4+2*delta))}


def calculate():
    physical = dict(inverse_newton=None, c_trace=None, gamma_minus_1=None,
                    reduced_pole_residues=None, complete_dispersion_signs=None,
                    physical_ghost_count=None, physical_tachyon_count=None,
                    spin_3_mass_over_H=None, spin_4_mass_over_H=None,
                    spin_3_stress_decoupling=None, spin_4_stress_decoupling=None,
                    exact_one_loop_saddle_residual=None)
    return {
        "A": {"compact_rows": undeformed(), "open_input": OPEN["A"], "physical": physical},
        "B": {"compact_rows": soft(), "open_input": OPEN["B"],
              "physical": physical | {"six_trace_scalar_loop_mass_shifts": None},
              "heat_a1_per_internal_state": 30,
              "flat_proper_time_quadratic_prefactor_per_internal_state": -15,
              "constant_central_shift_loop_mass": 0,
              "inherited_classical_eom_residuals": [0]*10},
        "C": {"compact_rows": polarized(), "open_input": OPEN["C"], "physical": physical,
              "inherited_classical_eom_residuals_each_radius": [0]*10,
              "published_bilinear_magnitude_over_Omega": "1/8",
              "published_dirac_insertion_magnitude_over_Omega": "1/4",
              "published_log_heat_coefficient_per_internal_state": "1/1024"},
        "matrix_blocks_checked": matrix_spectra(),
        "CP2_explicit_matrix_eom_checks": cp_matrix_checks(),
        "flat_source_control": cassini_control(),
        "fabricated_proxy_spectrum_used": False,
        "verdict": classify({k: Evidence(open_input=v) for k, v in OPEN.items()},
                            fabricated_proxy_spectrum_used=False),
        "link1": "WITHHELD",
        "tracked_cloud_runs": 0,
        "remote_cloud_spend_usd": 0,
    }
