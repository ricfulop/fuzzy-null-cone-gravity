"""Outward-rounded witnesses for the two actual spin-2 compression norms."""
from functools import lru_cache

from flint import acb, acb_mat, arb, ctx
import sympy as sp

from verdict import DESIGN


@lru_cache
def spin_columns(jmax, symbolic=False):
    basis = [(j, m) for j in range(2, jmax+1) for m in range(-j, j+1)]
    idx = {mode: i for i, mode in enumerate(basis)}
    dim = len(basis)
    matrix = sp.zeros if symbolic else acb_mat
    root_ratio = (lambda a, b: sp.sqrt(sp.Rational(a, b))) if symbolic else (lambda a, b: (arb(a)/b).sqrt())
    lx, ly, kz = [matrix(dim, dim) for _ in range(3)]
    imaginary = sp.I if symbolic else acb(0, 1)
    for (j, m), c in idx.items():
        for step in (-1, 1):
            if (j, m+step) in idx:
                a = root_ratio((j-step*m)*(j+step*m+1), 4)
                r = idx[j, m+step]
                lx[r, c], ly[r, c] = a, -step*imaginary*a
        if (j+1, m) in idx:
            s = j+1
            a = root_ratio((s*s-4)*(s*s-m*m), 4*s*s-1)
            r = idx[s, m]
            kz[r, c], kz[c, r] = -imaginary*a, imaginary*a
    kx, ky = (ly*kz-kz*ly)*imaginary, (lx*kz-kz*lx)*(-imaginary)
    return [{c: [(r, a[i, j]) for i, r in enumerate(basis) if a[i, j] != 0]
             for j, c in enumerate(basis)} for a in (kx, ky)]


def act(columns, state, first_only):
    out = {}
    for (a, b), weight in state.items():
        for r, coeff in columns[a]:
            mode = (r, b)
            out[mode] = out.get(mode, 0) + coeff*weight
        if not first_only:
            for r, coeff in columns[b]:
                mode = (a, r)
                out[mode] = out.get(mode, 0) + coeff*weight
    return out


def cost(pair):
    return sum(1 + (j-1)*(j+2)//2 for j, _m in pair)


def protected_word_support():
    columns = spin_columns(5, symbolic=True)
    pair = [((2, 2*sign), (3, 3*sign)) for sign in (1, -1)]
    edge = [((2, m), (3, 3)) for m in range(-2, 3)]
    support = set(pair + edge)
    for probes, first_only in ((pair + edge, False), (edge, True)):
        for probe in probes:
            for word in ((0,), (1,), (0, 1), (1, 0)):
                state = {probe: 1}
                for axis in word:
                    state = act(columns[axis], state, first_only)
                support.update(mode for mode, value in state.items() if sp.simplify(value) != 0)
    return support


def defect(columns, probe, ceiling, first_only=False):
    out = {}
    for a, b, sign in ((columns[0], columns[1], -1), (columns[1], columns[0], 1)):
        outside = {p: v for p, v in act(b, {probe: 1}, first_only).items() if cost(p) > ceiling}
        for p, v in act(a, outside, first_only).items():
            if cost(p) <= ceiling:
                out[p] = out.get(p, 0) + sign*v
    return out


def squared_bounds(value, numerator, denominator=1):
    target = arb(numerator)/denominator
    difference = value - target
    return {
        "enclosure": str(value),
        "expected_rational": f"{numerator}/{denominator}",
        "contains_expected_to_width_1e_45": bool(difference.contains(0) and abs(difference) < arb("1e-45")),
    }


def norm_squared(values):
    return sum((z.real*z.real + z.imag*z.imag for z in values), arb(0))


def exact_witness(columns, probe, budget, first_only=False):
    out = defect(columns, probe, budget, first_only)
    out = {mode: sp.simplify(v) for mode, v in out.items()}
    out = {mode: v for mode, v in out.items() if v != 0}
    squared = sp.simplify(sum(v*sp.conjugate(v) for v in out.values()))
    return {"squared": str(squared), "components": [[mode, str(v)] for mode, v in out.items()]}


def run():
    ctx.prec = 192
    columns = spin_columns(5)
    exact = spin_columns(5, symbolic=True)
    rows = []
    probes = [((2, 2*s), (3, 3*s)) for s in (1, -1)]
    for budget, target in zip(DESIGN["boost"]["budget_sweep"], [2725,2725,2725,1296,0,0,0], strict=True):
        for probe in probes:
            result = defect(columns, probe, budget)
            bound = squared_bounds(norm_squared(result.values()), target, 49)
            rows.append({"budget": budget, "probe": probe, **bound, "symbolic": exact_witness(exact, probe, budget)})
    edge = []
    for m in range(-2, 3):
        result = defect(columns, ((2, m), (3, 3)), 9, first_only=True)
        edge.append({"m": m, **squared_bounds(norm_squared(result.values()), m*m),
                     "symbolic": exact_witness(exact, ((2, m), (3, 3)), 9, first_only=True)})
    thermal_lower = (arb(2725)/49 * (1-(-6*arb.pi()).exp())).sqrt()
    return {
        "precision_bits": ctx.prec, "probe_squared": rows, "edge_squared": edge,
        "exact_covariant_kms_lower_bound": str(thermal_lower),
        "exact_covariant_kms_bound_above_7_457": bool(thermal_lower > arb("7.457")),
    }
