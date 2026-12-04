"""Rebuild the nine moment/localizer blocks; verify certificates over Q."""
from itertools import combinations, permutations, product
import math
import time

import clarabel
import numpy as np
from scipy import sparse
import sympy as s

G = s.symbols("g1:4")
R = sum(G)
V = s.prod(G)
W = sum(a*b for a, b in combinations(G, 2))
ANCHOR = 0.43699099497109256


def powers(max_degree):
    return sorted((a for a in product(range(max_degree+1), repeat=3) if sum(a) <= max_degree),
                  key=lambda a: (sum(a), a))


def monomial(a):
    return s.prod(g**n for g, n in zip(G, a))


def symbolic_problem(insertion_degree, mass=1, insertion_sd=True):
    mcap = 4
    pf = 16*mass*(R + 2*mass)**2 + 32*V
    keys = [sorted({tuple(sorted(a)) for a in powers(cap)}) for cap in (mcap, insertion_degree)]
    m, n = [dict(zip(key, s.symbols(f"{tag}0:{len(key)}"))) for key, tag in zip(keys, ("m", "n"))]

    def moment(poly, family):
        return sum(coef*family[tuple(sorted(a))] for a, coef in s.Poly(poly, G).terms() if coef)

    def within(poly, cap):
        return s.Poly(poly, G).total_degree() <= cap

    eqs = [moment(1, m)-1]
    for a in keys[0]:
        p = monomial(a)
        if within(p*pf, insertion_degree):
            eqs.append(moment(p*pf, n)-moment(p, m))
    for cap_factor, first_power in ((1, 1), (V, 0)):
        for k in range(first_power, insertion_degree+1):
            if k + s.Poly(cap_factor, G).total_degree() + 1 > insertion_degree:
                continue
            for a in keys[1]:
                if k + s.Poly(cap_factor, G).total_degree() + sum(a) + 1 > insertion_degree:
                    continue
                # The orbit sum gives the same span as any nonzero rescaling.
                b = sum(monomial(p) for p in set(permutations(a)))
                vec = [cap_factor*b*g**k for g in G]
                div = sum(v.diff(g) for g, v in zip(G, vec))
                vandermonde = sum(s.div(vec[i]-vec[j], G[i]-G[j], *G)[0]
                                  for i, j in combinations(range(3), 2))
                t = div + vandermonde - sum(v*(W+mass*R).diff(g) for g, v in zip(G, vec))
                u = sum(v*pf.diff(g) for g, v in zip(G, vec))
                if insertion_sd and within(t, insertion_degree):
                    eqs.append(moment(t, n))
                if within(t, mcap) and within(u, insertion_degree):
                    eqs.append(moment(t, m)+moment(u, n))
    blocks = []
    for family, cap in ((m, mcap), (n, insertion_degree)):
        for weight in (1, G[0], G[0]*G[1], V):
            basis = [monomial(a) for a in powers((cap-s.Poly(weight, G).total_degree())//2)]
            blocks.append(s.Matrix([[moment(weight*a*b, family) for b in basis] for a in basis]))
    common = [monomial(a) for a in powers(min(mcap, insertion_degree)//2)]
    blocks.append(s.Matrix([[moment(a*b, m)/(64*mass**3)-moment(a*b, n) for b in common]
                            for a in common]))
    return eqs, blocks, s.Rational(3, 8)*moment(G[0], m), [*m.values(), *n.values()]


def reduce_problem(eqs, blocks, target, variables, extra=()):
    equations = s.linear_eq_to_matrix([*eqs, *extra], variables)
    solution = list(s.linsolve(equations, variables))[0]
    free = sorted(set().union(*(x.free_symbols for x in solution)), key=str)
    replace = dict(zip(variables, solution))
    return free, [b.xreplace(replace) for b in blocks], target.xreplace(replace)


def affine(expr, free):
    return [expr.subs(dict.fromkeys(free, 0)), *(expr.diff(x) for x in free)]


def exact_pd(mat):
    """Exact Schur-complement pivots; matrices may be zero-padded."""
    live = [i for i in range(mat.rows) if mat[i, i] != 0]
    if any(mat[i, j] != 0 for i in range(mat.rows) if i not in live for j in range(mat.rows)):
        return False
    rem = mat.extract(live, live)
    for _ in live:
        v = rem[0, 0]
        if v <= 0:
            return False
        rem = rem[1:, 1:] - (rem[1:, :1]*rem[:1, 1:])/v
    return True


def check_dual(free, blocks, target, matrices):
    if len(blocks) != len(matrices):
        raise ValueError("Wrong block count")
    for b, z in zip(blocks, matrices):
        if b.shape != z.shape or z != z.T or not exact_pd(z):
            raise ValueError("Invalid dual Gram block")
    residual = s.expand(target-sum(s.trace(b*z) for b, z in zip(blocks, matrices)))
    if any(residual.has(x) for x in free):
        raise ValueError("Dual does not cancel the free moments")
    return residual


def triangular(block):
    return [(i, j) for j in range(block.rows) for i in range(j+1)]


def solve(q, a, b, cones):
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 2
    settings.max_iter = 250
    settings.tol_gap_abs = settings.tol_gap_rel = settings.tol_feas = 1e-11
    return clarabel.DefaultSolver(sparse.csc_matrix((len(q), len(q))), q,
                                  sparse.csc_matrix(a), b, cones, settings).solve()


def primal(free, blocks, target):
    rows = [affine(block[i, j], free) for block in blocks for i, j in triangular(block)]
    scale = [1 if i == j else math.sqrt(2) for b in blocks for i, j in triangular(b)]
    packed = np.array(rows, dtype=float)*np.array(scale)[:, None]
    q = np.array(affine(target, free)[1:], dtype=float)
    return solve(q, -packed[:, 1:], packed[:, 0],
                 [clarabel.PSDTriangleConeT(b.rows) for b in blocks])


def exact_feasible(problem, value):
    eqs, blocks, target, variables = problem
    free, reduced, obj = reduce_problem(*problem, extra=[target-value])
    sol = primal(free, reduced, s.S.Zero)
    raw = dict(zip(free, (s.Rational(float(x)).limit_denominator(10**12) for x in sol.x)))
    affine_solution = list(s.linsolve(s.linear_eq_to_matrix([*eqs, target-value], variables), variables))[0]
    full = [s.expand(e.subs(raw)) for e in affine_solution]
    return full if check_primal(problem, value, full) else None


def check_primal(problem, value, full):
    eqs, blocks, target, variables = problem
    raw = dict(zip(variables, full, strict=True))
    return (all(e.subs(raw) == 0 for e in eqs) and target.subs(raw) == value
            and all(exact_pd(b.subs(raw)) for b in blocks))


def sum_expression(entries, variables):
    return sum(s.Rational(coef)*variables[int(j)] for j, coef in entries.items())


def verify_export(data):
    """Remap the original order and check cone membership and weak duality from scratch."""
    out = {}
    for name, row in data.items():
        problem = row["problem"]
        labels = problem["labels"]
        if name == "su3_radial":
            variables = list(s.symbols(f"y0:{len(labels)}"))
        else:
            degree = 4 if name == "degree_8" else 5
            mass = s.Rational(name.split("_")[1]) if name.startswith("mass_") else s.S.One
            own = symbolic_problem(degree, mass)
            keys = [sorted({tuple(sorted(p)) for p in powers(cap)}) for cap in (4, degree)]
            order = [(tag, p) for tag, group in zip(("m", "n"), keys) for p in group]
            lookup = dict(zip(order, own[3], strict=True))
            variables = [lookup[(tag, tuple(sorted(p)))] for tag, p in labels]
        eqs = [sum_expression(c, variables)+s.Rational(k) for c, k in problem["eqs"]]
        target = sum_expression(problem["target"], variables)
        blocks = []
        for block in problem["psd"]:
            m = s.zeros(block["size"])
            for i, j, coef, k in block["entries"]:
                m[i, j] = m[j, i] = sum_expression(coef, variables)+s.Rational(k)
            blocks.append(m)
        if name != "su3_radial":
            own_eqs, own_blocks, own_target, own_variables = own
            eqs_matrix, rhs = s.linear_eq_to_matrix(eqs, own_variables)
            own_matrix, own_rhs = s.linear_eq_to_matrix(own_eqs, own_variables)
            assert eqs_matrix.row_join(rhs).rref()[0][:own_matrix.rank(), :] == (
                own_matrix.row_join(own_rhs).rref()[0][:own_matrix.rank(), :])
            assert eqs_matrix.rank() == own_matrix.rank()
            assert blocks == own_blocks and target == own_target
        free, reduced, objective = reduce_problem(eqs, blocks, target, variables)
        result = {}
        for sense, sign in (("min", 1), ("max", -1)):
            end = row[sense]
            matrix = [s.Matrix(b).applyfunc(s.Rational) for b in end["matrices"]]
            value = sign*check_dual(free, reduced, sign*objective, matrix)
            assert value == s.Rational(end["replay_endpoint"])
            original = s.Rational(end["archived_endpoint"])
            # Exact rational endpoint bytes depend on the solver environment.
            assert abs(value-original) < s.Rational("0.000001")
            result[sense] = dict(exact=str(value), decimal=float(value),
                                 exact_match_archived=bool(value == original),
                                 difference=float(abs(value-original)),
                                 cpu_seconds=end["cpu_seconds"])
        result["distinct_free_variables"] = len(free)
        result["width"] = result["max"]["decimal"]-result["min"]["decimal"]
        if name.startswith("degree"):
            result["relative_width"] = result["width"]/ANCHOR
        out[name] = result
    problem = symbolic_problem(4)
    out["strict_primal_witnesses"] = {}
    for value in map(s.Rational, ("0.432", "0.442")):
        witness = exact_feasible(problem, value)
        assert witness is not None
        out["strict_primal_witnesses"][str(value)] = list(map(str, witness))
    return out
