"""Exact sparse incidence and saturated elimination on a Laurent torus."""
from collections import defaultdict
from itertools import combinations
import random

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

from model import read


def load_terms(model):
    truncation = read("inputs/truncation.json")
    assert truncation["active"] == list(map(list, model.active))
    polys = defaultdict(list)
    for i, (core, dressing) in enumerate(truncation["rows"]):
        model.charge_check(tuple(core), dressing)
        for equation, powers, sign in model.monomials(tuple(core), dressing):
            powers = tuple(powers[n] for n in model.names)
            polys[equation].append((i, powers, sign))
    return polys


def coefficient_draw(seed, noperators, nmoduli=6, imaginary=True):
    rng = random.Random(seed)
    alphabet = [x for x in range(-8, 9) if abs(x) >= 2]
    return [[(rng.choice(alphabet), rng.choice(alphabet) if imaginary else 0)
             for _ in range(nmoduli+1)] for _ in range(noperators)]


def differences(rows):
    return list(dict.fromkeys(tuple(a-b for a, b in zip(p, terms[0][1], strict=True))
                              for terms in rows for _, p, _ in terms[1:]))


def rank_basis(rows):
    vecs = differences(rows)
    if not vecs:
        return None
    return hermite_normal_form(sp.Matrix(vecs).T)


def sparse_prefixes(model, polys):
    """Small row sets first. The count is adapted to exponents only, prior to any draw."""
    ordered = sorted(model.kept_f, key=lambda n: (len(differences([polys[n]])), n))
    yield from (ordered[:k] for k in range(1, len(ordered)+1))
    yield from combinations(ordered, 2)


def generic_subset(model, polys, nmoduli):
    """Prove coefficient-equation pivot rank and seek a low-dimensional obstruction."""
    # In each Ward pair one equation is omitted. Each retained row has a coefficient
    # supported on that row alone (possibly also on an omitted equation).
    sites = defaultdict(set)
    for n in model.kept_f:
        for operator, _, _ in polys[n]:
            sites[operator].add(n)
    witness = {n: next(i for i, _, _ in polys[n] if sites[i] == {n})
               for n in model.kept_f}
    assert len(set(witness.values())) == len(model.kept_f)
    best = None
    smallest = None
    for names in sparse_prefixes(model, polys):
        basis = rank_basis([polys[n] for n in names])
        rank = basis.cols if basis is not None else 0
        deficit = len(names) - rank - nmoduli
        if deficit > 0 and (smallest is None or rank + nmoduli < smallest[0]):
            smallest = (rank + nmoduli, list(names))
        if best is None or deficit > best["deficit"]:
            best = {"equations": list(names), "exponent_rank": rank, "deficit": deficit,
                    "coefficient_pivots": {n: witness[n]+1 for n in names}}
    best["elimination_equations"] = smallest[1] if smallest else None
    return best


def compressed_rows(polys, names):
    rows = [polys[n] for n in names]
    b = rank_basis(rows)
    dim = b.cols if b is not None else 0
    if dim:
        pivots = tuple(b.T.rref()[1])
        left = b[list(pivots), :].inv()
    result = []
    for terms in rows:
        reference = terms[0][1]
        transformed = []
        for term, exponent, sign in terms:
            if dim:
                coords = left * sp.Matrix([exponent[i] - reference[i] for i in pivots])
                assert all(x.q == 1 for x in coords)
                assert b * coords == sp.Matrix([a-b for a, b in zip(exponent, reference)])
            else:
                coords = ()
            transformed.append((term, tuple(map(int, coords)), sign))
        mins = [min(power[j] for _, power, _ in transformed) for j in range(dim)]
        result.append([(i, tuple(x-m for x, m in zip(power, mins)), s)
                       for i, power, s in transformed])
    return dim, result


def eliminate(polys, names, draw, nmoduli):
    dim, rows = compressed_rows(polys, names)
    t = sp.symbols(f"t0:{dim}")
    u = sp.symbols(f"u0:{nmoduli}")
    sat = sp.Symbol("sat")
    equations = [sp.Add(*(sign * sp.prod(v**p for v, p in zip(t, exponent)) *
                          sp.Add(draw[i][0][0], *(draw[i][j+1][0] * v for j, v in enumerate(u)))
                          for i, exponent, sign in terms)) for terms in rows]
    equations.append(sat * sp.prod(t) - 1)
    basis = sp.groebner(equations, *t, *u, sat, order="grevlex", domain=sp.QQ)
    return {
        "support_rows": list(names), "torus_rank": dim, "moduli": nmoduli,
        "generators": [str(x) for x in equations],
        "basis": list(map(str, basis.exprs)), "unit": basis.exprs == [1],
    }
