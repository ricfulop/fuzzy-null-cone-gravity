"""Independent residues, analytic H10 quadrature and determinant certificates."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, floor, ceil, prod, sqrt

from audit_io import COMMIT_E, SOURCE_E, at, guarded, read, source_e, write

A_MIN = Q(1, 2500)
ROW_IDS = ("R1", "R2", "R3", "R4")
STENCILS = tuple((A_MIN, Q(1, b), k) for k in (1, 3) for b in (4, 16))
PIECES = tuple((Q(2**i, 1600), Q(2 ** (i + 1), 1600)) for i in range(4))
ELL = (Q(-20), Q(-42587, 5000))
CONTACTS = ("g0", "g2", "g3", "g4")
BOUNDED_AMPLITUDE = (1, 100, 10**4, 10**6, 10**8)


def mean_power(n, a, b):
    """Integrate q^n against 30 v^2 (1-v)^2, with q=a+(b-a)v."""
    return 30 * sum(comb(n, j) * a ** (n-j) * (b-a) ** j
                    * (Q(1, j+3) - Q(2, j+4) + Q(1, j+5)) for j in range(n+1))


def residue_coefficients(stencil):
    a, b, kernel = stencil
    # In fixed transfer labels, t u / s = q - q^2/s. Terms after division
    # by s^k have exponents -k and -k-1.
    terms = {-kernel: mean_power(1, a, b), -kernel - 1: -mean_power(2, a, b)}
    return terms.get(-1, Q(0))


def tree_columns(stencil):
    a, b, power = stencil
    q1, q2, q4 = (mean_power(n, a, b) for n in (1, 2, 4))
    if power == 1:
        return (Q(1), 2*q2, Q(0), 4*q4)
    return (Q(0), Q(2), q1, 12*q2)


def ball(value):
    from flint import arb, fmpq
    frac = Q(value)
    return arb(fmpq(frac.numerator, frac.denominator))


def outward(value, scale=10**12):
    def exact(endpoint):
        mantissa, exponent = endpoint.man_exp()
        return Q(int(mantissa)) * Q(2) ** int(exponent)
    return (Q(floor(exact(value.lower())*scale), scale), Q(ceil(exact(value.upper())*scale), scale))


def interval(bounds):
    from flint import arb
    lo, hi = map(Q, bounds)
    return arb(ball((lo+hi)/2), ball((hi-lo)/2))


def hard_kernel(stencil):
    """Analytic ball integration on two rational charts of the upper semicircle."""
    from flint import acb, arb
    a, b, k = stencil
    a, b = ball(a), ball(b)
    pi, i = arb.pi(), acb(0, 1)

    def outer(v, analytic_outer):
        q = a + (b - a) * v
        radius = 1 - q/2

        def quarter(phase):
            def integrand(w, analytic_inner):
                z = phase * (1 + i*w)/(1 - i*w)
                s = q/2 + radius*z
                analytic = analytic_inner or analytic_outer
                # Factor t_B^6 from the homogeneous polynomials. For real
                # node values, -i(s-q) is in the closed right half-plane,
                # never zero. The callback propagates analyticity checks.
                x, y = -q/s, q/s - 1
                xy = x*y
                # x+y=-1; homogeneous symmetric polynomials in xy.
                log_ratio = q.log(analytic=analytic) - ((s-q)*(-i)).log(analytic=analytic) - i*pi/2
                hard = ((4 - 10*xy + 8*xy**2 - xy**3)*(log_ratio**2 + pi**2)
                        + (x-y)*(261 - 235*xy + 30*xy**2)*log_ratio/30
                        + (1682 - 1425*xy + 180*xy**2)/180) / s**2
                return 2*radius*z*hard/(pi*(1+w*w)*s**k)/(2*pi)
            return acb.integral(integrand, 0, 1, abs_tol=ball("1e-13"), rel_tol=ball("1e-13"),
                                depth_limit=30, eval_limit=4000)
        return 30*v**2*(1-v)**2*(quarter(1) + quarter(i))

    value = acb.integral(outer, 0, 1, abs_tol=ball("1e-11"), rel_tol=ball("1e-11"),
                         depth_limit=30, eval_limit=4000).real
    if not value.is_finite() or value.rad() > ball("1e-7"):
        raise ArithmeticError(f"wide H10 integral {stencil}: {value}")
    return outward(value)


def moment_data():
    rows = source_e("one_loop_ab")["rows"]

    def coeff(row, key, part):
        return tuple(Q(rows[row][key][part][edge]) for edge in ("lo", "hi"))

    return {row: {key: tuple(coeff(row, key, part) for part in ("A", "B"))
                  for key in ("source", *CONTACTS)} for row in ROW_IDS}


def h10_run():
    from flint import ctx
    ctx.prec = 110
    hard = {row: hard_kernel(stencil) for row, stencil in zip(ROW_IDS, STENCILS)}
    diag = {"R1": hard["R3"], "R2": hard["R4"],
            "R3": hard_kernel((*STENCILS[2][:2], 5)), "R4": hard_kernel((*STENCILS[3][:2], 5))}
    data = moment_data()
    r = dict(zip(ROW_IDS, map(Q, source_e("inner_box")["r"])))
    supports = {row: Q(rec["N_upper"]) for row, rec in source_e("support")["rows"].items()}

    def max_source(row, enclosure):
        a, b = [interval(bounds) for bounds in data[row]["source"]]
        return max(outward(abs(a + ball(ell)*b + interval(enclosure[row])))[1] for ell in ELL)

    zero = {row: (0, 0) for row in ROW_IDS}
    pieces = {}
    for idx, (lo, hi) in enumerate(PIECES, 1):
        m = {row: max_source(row, hard) for row in ROW_IDS}
        slacks = {row: r[row]/hi - hi*m[row] for row in ROW_IDS}
        alt = min(r[row]/hi - hi*max_source(row, diag) for row in ROW_IDS)
        active = {row: residue_coefficients(stencil) for row, stencil in zip(ROW_IDS, STENCILS)
                  if residue_coefficients(stencil)}
        outer = min((supports[row]/lo + hi*m[row])/c for row, c in active.items())
        inner = min(slacks[row]/c for row, c in active.items())
        admissible = min(r[row]/hi**2 - max_source(row, zero) for row in ROW_IDS)
        fixed_lambda_outer = [
            sqrt(float(min((supports[row]/value + value*m[row])/c for row, c in active.items())))
            for value in (lo, hi)
        ]
        pieces[f"P{idx}"] = {"lambda": [str(lo), str(hi)], "slacks": {r: str(v) for r, v in slacks.items()},
                              "min_slack": str(min(slacks.values())), "diagnostic_min_slack": str(alt),
                              "abs_a3_g_zero_outer": sqrt(float(outer)), "abs_a3_g_zero_inner": sqrt(float(inner)),
                              "abs_a3_g_zero_outer_at_edges": fixed_lambda_outer, "admissible_abs_H": float(admissible)}
    return {"primary": {r: list(map(str, h)) for r, h in hard.items()},
            "diagnostic": {r: list(map(str, h)) for r, h in diag.items()}, "pieces": pieces}


def determinant_polynomial(matrix):
    """Interval polynomial in lambda and lambda*l, using the Leibniz formula."""
    out = defaultdict(int)
    for order in permutations(range(4)):
        sign = (-1) ** sum(order[i] > order[j] for i in range(4) for j in range(i+1, 4))
        for terms in product(*(matrix[i][j].items() for i, j in enumerate(order))):
            degrees, coefficients = zip(*terms)
            out[tuple(map(sum, zip(*degrees)))] += sign * prod(coefficients)
    # Change variables back to lambda and l.
    return {(i+j, j): v for (i, j), v in out.items()}


def bernstein_bounds(polynomial, lam, ell):
    """Hull of exact-basis tensor Bernstein coefficients on one rectangle."""
    def conversion(n, i, lo, hi):
        return sum(comb(n, j)*lo ** (n-j)*(hi-lo) ** j*Q(comb(i, j), comb(4, j))
                   for j in range(min(i, n)+1))
    nodes = [
        outward(sum(ball(conversion(a, i, *lam)*conversion(b, j, *ell))*v for (a, b), v in polynomial.items()))
        for i, j in product(range(5), repeat=2)
    ]
    return min(v[0] for v in nodes), max(v[1] for v in nodes)


def regularity_run():
    from flint import ctx
    ctx.prec = 120
    data = moment_data()
    matrix = [
        [{(0, 0): ball(tree), (1, 0): interval(data[r][key][0]), (0, 1): interval(data[r][key][1])}
         for key, tree in zip(CONTACTS, tree_columns(stencil))]
        for r, stencil in zip(ROW_IDS, STENCILS)
    ]
    determinant = determinant_polynomial(matrix)
    c = [residue_coefficients(s) for s in STENCILS]
    def replaced_column(values, col):
        return determinant_polynomial([
            [{(0, 0): ball(values[i])} if j == col else entry for j, entry in enumerate(row)]
            for i, row in enumerate(matrix)
        ])

    numerators = [replaced_column(c, col) for col in range(4)]
    inverse_first = [replaced_column([int(i == j) for i in range(4)], 0) for j in range(4)]
    support = {r: Q(item["N_upper"]) for r, item in source_e("support")["rows"].items()}
    radii = dict(zip(ROW_IDS, map(Q, source_e("inner_box")["r"])))
    h10 = read("h10.json")["pieces"]

    results = {}
    for idx, bounds in enumerate(PIECES, 1):
        stack = [(bounds, ELL)]
        leaves = []
        piece_name = f"P{idx}"
        max_target_minus_source = [
            support[r]/bounds[0] + radii[r]/bounds[1] - Q(h10[piece_name]["slacks"][r]) for r in ROW_IDS
        ]
        while stack:
            lam, ell = stack.pop()
            lo, hi = bernstein_bounds(determinant, lam, ell)
            if lo <= 0 <= hi:
                # Bisect the larger relative axis, preserving full coverage.
                splits = [lam, ell]
                axis = int((ell[1]-ell[0])/(ELL[1]-ELL[0]) > (lam[1]-lam[0])/(bounds[1]-bounds[0]))
                a, b = splits[axis]
                mid = (a+b)/2
                if len(stack)+len(leaves) > 4096:
                    raise ArithmeticError("determinant cover exceeded subdivision cap")
                for half in ((a, mid), (mid, b)):
                    splits[axis] = half
                    stack.append(tuple(splits))
                continue
            def ratio_bounds(numerator):
                a, b = bernstein_bounds(numerator, lam, ell)
                ratio = [n/d for n, d in product((a, b), (lo, hi))]
                return min(ratio), max(ratio)

            y = [ratio_bounds(numerator) for numerator in numerators]
            # Counterfactual: if the separately derived A <= g0 were a valid
            # condition in this scheme, (1+y0) A <= (C^-1(T-S))_0.
            B = sum(max(map(abs, ratio_bounds(numerator)))*radius
                    for numerator, radius in zip(inverse_first, max_target_minus_source))
            conditional = B / (1 + y[0][0]) if y[0][0] > -1 else None
            leaves.append((lo, hi, y, conditional))
        hulls = [(min(leaf[2][i][0] for leaf in leaves), max(leaf[2][i][1] for leaf in leaves))
                 for i in range(4)]
        results[f"P{idx}"] = {
            "cells": len(leaves),
            "conditional_A_upper_if_A_le_g0": str(max(v[3] for v in leaves)) if all(v[3] for v in leaves) else None,
            "det_min": str(min(v[0] for v in leaves)),
            "det_max": str(max(v[1] for v in leaves)), "inverse_c_hulls": [list(map(str, h)) for h in hulls],
            "null_ray_witnesses": {
                str(A): [[str(-A*hi), str(-A*lo)] for lo, hi in hulls] for A in BOUNDED_AMPLITUDE
            },
        }
    archival = source_e("bounding_boxes")["boxes"]
    return {"pieces": results, "archived_leaf_counts": {p: v["sub_boxes"] for p, v in archival.items()},
            "archived_all_tiled_rho_le_quarter": all(v["tiled"] and v["worst_rho_bound"] <= 0.25
                                                    for v in archival.values())}


def channel_run():
    from flint import arb, ctx
    import sympy as s
    ctx.prec = 110
    x, t, A, f00, m2 = s.symbols("s_B t_B A f00 m2")
    relevant = f00 + A*x*(-x-t)/t
    residue = s.residue(relevant/t, t, 0)
    bound = s.expand((residue/m2 + s.diff(residue, x)).subs(x, 0))
    zeta = outward(arb(3).zeta())
    # The factor-two mutation misses the exact coefficient, even though
    # Eq. (6.13)'s inequality on the bosonic point alone still clears it.
    coeff = bound.coeff(A)
    archives = at(COMMIT_E, f"{SOURCE_E}/results/c5_runs.json")["runs"]
    off_slice = {key for key, value in archives.items() if Q(value["record"]["slice"]["a3"]) != 0}
    invalid = {key for key, value in archives.items() if value["expected"] == "INVALID"}
    dg = [2*arb(3).zeta(), arb(5).zeta(), 2*arb(3).zeta()**2, arb(7).zeta()/2]
    dg_box = archives["PC3_string_tree_box"]["record"]["coefficients"]

    def swapped_mean(a, b):
        from flint import acb
        w = ball(b-a)
        low = ball(a)
        value = acb.integral(lambda v, _: 30*v**2*(1-v)**2/(low+w*v), 0, 1,
                             abs_tol=ball("1e-13"), rel_tol=ball("1e-13")).real
        return list(map(str, outward(value)))

    return {
        "swapped_inverse_q_cf5": [swapped_mean(a, b) for a, b, _ in STENCILS[2:]],
        "nonzero_a3_archived": sorted(off_slice),
        "nonzero_a3_in_accepted_archived": sorted(off_slice - invalid),
        "dgv_tree_vector": [list(map(str, outward(v))) for v in dg],
        "dgv_tree_box_contains": all(ball(Q(lo)) < val < ball(Q(hi)) for val, (lo, hi) in zip(dg, dg_box)),
        "row_coefficients": {r: str(residue_coefficients(stencil)) for r, stencil in zip(ROW_IDS, STENCILS)},
        "bkz_residue": str(residue), "bkz_612": str(bound), "bkz_612_A_coefficient": int(coeff),
        "mutant_A_coefficient": int(bound.subs(A, 2*A).coeff(A)),
        "zeta3": list(map(str, zeta)), "bosonic_slack": [str(2+2*v) for v in zeta],
        "bkz_abs_a3_at_bosonic_f00": sqrt(float(3+2*zeta[1])), "control_abs_a3": {"bosonic": 1, "type_II": 0},
    }


def r5_run():
    import numpy as np
    support = [float(Q(source_e("support")["rows"][r]["N_upper"])) for r in ROW_IDS]
    base = np.array([list(tree_columns(s)) for s in STENCILS], float)
    c = np.array([residue_coefficients(s) for s in STENCILS], float)
    y = np.linalg.solve(base, c)
    out = {}
    for k in (1, 3):
        stencil = (A_MIN, Q(1, 64), k)
        row = np.array(tree_columns(stencil), float)
        r = float(residue_coefficients(stencil))
        matrix = np.column_stack((np.vstack((base, row)), np.r_[c, r]))
        inverse = np.linalg.inv(matrix)
        A = abs(inverse[-1]) @ np.array(support + [max(support)])
        out[f"cf{k+2}"] = {"cond_2": float(np.linalg.cond(matrix)),
                           "schur": float(r - row @ y), "assumed_N5": max(support),
                           "weighted_support_A_lambda": float(A),
                           "abs_a3_by_piece_edges": [[sqrt(A/float(lam)) for lam in piece] for piece in PIECES]}
    return out


if __name__ == "__main__":
    for label, job in (("channel", channel_run), ("h10", h10_run), ("regularity", regularity_run), ("r5", r5_run)):
        write(f"{label}.json", guarded(label, job))
