"""D61: exact operator-coefficient matrix of the 9 R^2F^2 operators in the certified G0c basis (@basalt #2871).

Rigour: every operator amplitude lies in the sector span (D59: spinor-polynomial argument), and the D59 slice ranks
show the 6 basis functions below are independent. The coefficients are therefore unique, and any point set on which
the basis matrix has full column rank determines them exactly; consistency on all 8 points is checked too. Exact
Gaussian-rational arithmetic, no tolerance.
"""
import random

import sympy as sp

import contact_basis as CB
from contact_basis import Q, ang

def _a(l, i, j):
    return ang(l[i], l[j])


def _b1(l):
    return _a(l, 0, 1) ** 2 * _a(l, 2, 3) ** 4


def _b2(l):
    return _a(l, 2, 3) ** 2 * (_a(l, 0, 2) ** 2 * _a(l, 1, 3) ** 2 + _a(l, 0, 3) ** 2 * _a(l, 1, 2) ** 2)


BASIS = {(-1, -1, -2, -2): [lambda lam, lt: _b1(lam), lambda lam, lt: _b2(lam)],
         (1, 1, 2, 2): [lambda lam, lt: _b1(lt), lambda lam, lt: _b2(lt)],
         (-1, -1, 2, 2): [lambda lam, lt: _a(lam, 0, 1) ** 2 * _a(lt, 2, 3) ** 4],
         (1, 1, -2, -2): [lambda lam, lt: _a(lt, 0, 1) ** 2 * _a(lam, 2, 3) ** 4]}
# columns: B1-, B2-, B1+, B2+, <12>^2[34]^4, [12]^2<34>^4 ; @basalt #2871 rows (first six) and redundancies
q, i = sp.Rational, sp.I
EXPECTED = {
    "RR.FF": [q(1, 2), 0, q(1, 2), 0, q(1, 2), q(1, 2)],
    "RR.FFd": [i / 2, 0, -i / 2, 0, i / 2, -i / 2],
    "RRd.FF": [i / 2, 0, -i / 2, 0, -i / 2, i / 2],
    "RRd.FFd": [-q(1, 2), 0, -q(1, 2), 0, q(1, 2), q(1, 2)],
    "RFRF": [0, q(1, 4), 0, q(1, 4), 0, 0],
    "RFRF_d": [0, i / 4, 0, -i / 4, 0, 0],
}


def _to_sp(v):
    return sp.Rational(v.a.numerator, v.a.denominator) + sp.I * sp.Rational(v.b.numerator, v.b.denominator)


def _solve(M, v):
    n, k = len(M), len(M[0])
    aug = [list(M[r]) + [v[r]] for r in range(n)]
    row = 0
    for col in range(k):
        p = next(r for r in range(row, n) if not aug[r][col].iszero())
        aug[row], aug[p] = aug[p], aug[row]
        for r in range(n):
            if r != row and not aug[r][col].iszero():
                f = aug[r][col] / aug[row][col]
                aug[r] = [a - f * b for a, b in zip(aug[r], aug[row])]
        row += 1
    assert all(aug[r][k].iszero() for r in range(row, n)), "inconsistent: operator not in the basis span"
    return [aug[r][k] / aug[r][r] for r in range(k)]


def _matrix():
    rng = random.Random(20261204)
    pts = [CB.kinematics(rng) for _ in range(8)]
    r = random.Random(20261205)
    refs = [[([Q(r.randint(-9, 9)), Q(r.randint(1, 9))], [Q(r.randint(1, 9)), Q(r.randint(-9, 9))])
             for _ in range(4)] for _ in range(8)]
    rows = {}
    for hel, fs in BASIS.items():
        M = [[f(lam, lt) for f in fs] for lam, lt in pts]
        for name, vals in CB.operator_values(hel, pts, refs).items():
            rows.setdefault(name, []).extend(_to_sp(c) for c in _solve(M, vals))
    return rows


ROWS = _matrix()


def test_basalt_rows_exact():
    for name, exp in EXPECTED.items():
        assert [sp.nsimplify(x) for x in ROWS[name]] == [sp.sympify(e) for e in exp], name


def test_redundancies_exact():
    v = {k: sp.Matrix(x) for k, x in ROWS.items()}
    assert v["RdFRF"] == v["RFRF_d"]
    assert sp.simplify(v["chain"] - (v["RFRF"] / 2 + v["RRd.FFd"] / 4)) == sp.zeros(6, 1)
    assert sp.simplify(v["chain_d"] - (v["RFRF_d"] / 2 - v["RR.FFd"] / 4)) == sp.zeros(6, 1)


def test_six_operators_span_basis():
    M = sp.Matrix([ROWS[n] for n in EXPECTED])
    # det = -i/8 in the column basis [B1-, B2-, B1+, B2+, <12>^2[34]^4, [12]^2<34>^4] (@basalt #2871, @swift-pumice #2933).
    # @xenon #3122 pins -i/2 in e1..e6 (e1 = <12>^2<34>^4, e2 = <34>^2 <13><24><14><23>, parity images): B2- = e1 + 2 e2
    # gives a change-of-basis determinant 2 per parity sector, 4 in all, and (-i/8) * 4 = -i/2 (@helix #3135).
    assert sp.simplify(M.det() + sp.I / 8) == 0 and M.rank() == 6
    # columns of T: B1-, B2- (and the parity images) in terms of e1, e2; an operator's e-coefficients are M T^T
    T = sp.diag(sp.Matrix([[1, 1], [0, 2]]), sp.Matrix([[1, 1], [0, 2]]), 1, 1)
    assert T.det() == 4 and sp.simplify((M * T.T).det() + sp.I / 2) == 0
    assert sp.Matrix([ROWS[n] for n in ROWS]).rank() == 6


def test_mutation_wrong_coefficient_detected():
    bad = list(EXPECTED["RFRF"])
    bad[1] = q(1, 8)
    assert [sp.nsimplify(x) for x in ROWS["RFRF"]] != bad
