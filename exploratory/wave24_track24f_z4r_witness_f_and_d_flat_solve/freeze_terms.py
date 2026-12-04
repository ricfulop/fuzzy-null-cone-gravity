"""Enumerate the predetermined finite truncation and exact all-order source reachability."""
from collections import defaultdict
from itertools import combinations_with_replacement
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

from model import Model, ORDERS, W, ZERO, add, char, write


def enumerate_dressings(model):
    """Include all dressings to order four, plus one minimum-order term per uncovered core."""
    polynomial = defaultdict(list)
    for degree in range(5):
        for dress in combinations_with_replacement(range(len(model.active)), degree):
            charge = ZERO
            for i in dress:
                charge = add(charge, model.chars[i])
            polynomial[char(charge)].append(dress)
    size = len(model.active)
    torsion = [[0] * 25 for _ in ORDERS]
    for i, modulus in enumerate(ORDERS):
        torsion[i][16+i] = modulus
    q = Matrix([*model.chars, *torsion]).T
    h = hermite_normal_form(q)

    def member(target):
        try:
            a, params = h.gauss_jordan_solve(Matrix(target))
        except ValueError:
            return False
        assert not params.rows
        return all(v.q == 1 for v in a)

    def minimum(target, strictly_positive=False):
        lower = [int(strictly_positive)] * size + [-np.inf] * len(ORDERS)
        result = milp(np.r_[np.ones(size), np.zeros(len(ORDERS))],
                      integrality=np.ones(q.cols), bounds=Bounds(lower, np.inf),
                      constraints=LinearConstraint(np.array(q.tolist(), float), target, target),
                      options={"time_limit": 20.0, "mip_rel_gap": 0.0})
        assert result.status == 0, result.message
        exponent = [int(round(x)) for x in result.x]
        assert q * Matrix(exponent) == Matrix(target)
        return tuple(i for i in range(size) for _ in range(exponent[i]))

    # A positive neutral exponent vector makes lattice membership equivalent to semigroup
    # reachability: add a sufficiently large multiple to any signed representation.
    neutral = minimum(ZERO, strictly_positive=True)
    assert set(neutral) == set(range(size))
    assert not member(W)
    rows, coverage = [], []
    for core in model.source_cores:
        target = char(add(W, tuple(-v for v in model.character(core))))
        dresses = polynomial.get(target, [])
        allowed = member(target)
        coverage.append({"core": list(core), "allowed": allowed})
        if allowed and not dresses:
            dresses = [minimum(target)]
        for dressing in dresses:
            model.charge_check(core, dressing)
            rows.append((core, dressing))
    return rows, coverage, neutral


def tsv_text(model, rows):
    import io

    out = io.StringIO()
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(["operator", "core", "dressing", "dressing_order", "field_degree", "F_rows"])
    for i, (core, dressing) in enumerate(rows):
        fitted = ["*".join(model.active[k]) for k in dressing]
        writer.writerow([f"W{i+1:03d}", "*".join(core), " ".join(fitted), len(dressing),
                         len(core) + sum(len(model.active[k]) for k in dressing),
                         ",".join(fid for fid, _, _ in model.monomials(core, dressing))])
    return out.getvalue()


if __name__ == "__main__":
    model = Model()
    rows, coverage, neutral = enumerate_dressings(model)
    Path("superpotential_terms.tsv").write_text(tsv_text(model, rows))
    write("inputs/truncation.json", {
        "active": model.active, "rows": rows, "coverage": coverage, "positive_neutral": neutral,
    })
    print(len(rows), len(coverage), sum(row["allowed"] for row in coverage))
