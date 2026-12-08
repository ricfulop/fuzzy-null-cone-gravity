"""Independent evaluation of source residue formulas and the projected tables."""

import ast
import json
import sys
from fractions import Fraction
from math import factorial, prod
from pathlib import Path

F = Fraction


def angular_value(index, dim, z, beta=None):
    a = F(dim - 4, 2) if beta is None else F(0)
    b = a if beta is None else F(beta)
    term = F(1)
    total = term
    for k in range(index):
        term *= F(-index + k, k + 1) * (index + a + b + 1 + k) / (a + 1 + k) * (1-z) / 2
        total += term
    return total


def vs(n, t):
    return (prod(t + k for k in range(1, n)) / F(factorial(n)))**2


def source_value(row, z):
    n, s = row["level"], F(row["mass_sq"])
    t, u = s * (z - 1) / 2, -s * (z + 1) / 2
    family = row["family"]
    if family == "Virasoro-Shapiro reduced":
        return vs(n, t)
    if family == "Heterotic gravity multiplet auxiliary":
        numerator = sum(x*x for x in (s, t, u)) + 6*s*t*u - sum(x**4 for x in (s, t, u))
        return vs(n, t) * numerator / (2*(1+s)*(1+t)*(1+u))
    if family == "Heterotic pure graviton fixed plane":
        # In the all-outgoing (--++) channel the cyclic f terms leave only
        # f12*f34/s12^2 and its alpha'-independent part cancels the g product.
        # The residual bosonic correction is normalized by 2*s/(-u).
        bosonic_extra = (-2*t) * (1/(1+s) - 1)
        return vs(n, t) * (1 + bosonic_extra / (-2*s/u))
    if family == "CHR hypergeometric gravity":
        lam = F(row["parameter"])
        return prod((1 + lam + 2*lam*t + 2*k) / (1 + 3*lam + 2*k)
                    for k in range(n-1))**2
    if family == "Coon ordered scalar control":
        q = F(row["parameter"])
        return prod(1 + t*(1-q)*q**k/(1-q**k) for k in range(1, n+1))
    raise ValueError(family)


def check(data):
    node = ast.parse(Path(__file__).read_text())
    names = set()
    for item in ast.walk(node):
        if isinstance(item, ast.Import):
            names.update(alias.name for alias in item.names)
        if isinstance(item, ast.ImportFrom):
            if item.level or not item.module:
                raise AssertionError("relative import")
            names.add(item.module)
    assert names <= sys.stdlib_module_names
    checked = 0
    for row in data["polynomial_rows"]:
        coefficients = list(map(F, row["coefficients"]))
        dim, n = row["dimension"], row["level"]
        degree = len(coefficients) - 1
        # Distinct interior points avoiding t=-1 and u=-1. Degree+1 exact
        # matches prove equality of the two polynomials in the declared degree.
        zs = [F(2*k+1, 2*degree+5) for k in range(degree+3)]
        if row["family"] == "Heterotic gravity multiplet auxiliary":
            zs = [z for z in zs if n*(1-z) != 2 and n*(1+z) != 2]
        assert len(zs) >= degree + 1
        for z in zs:
            value = sum(c * angular_value(j, dim, z) for j, c in enumerate(coefficients))
            assert value == source_value(row, z), (row["family"], dim, n, z)
            checked += 1
    for row in data["mixed_rows"]:
        n = row["level"]
        four = list(map(F, row["d4_wigner"]))
        ten = list(map(F, row["d10_fixed_plane_orbit"]))
        for k in range(2*n):
            z = F(k+1, 2*n+1)
            value = vs(n, n*(z-1)/2)
            assert sum(c*angular_value(j, 4, z, 2) for j, c in enumerate(four)) == value
            assert sum(c*angular_value(j, 10, z) for j, c in enumerate(ten)) == (1+z)*value/2
            checked += 2
    for dim, rows in data["ist_coefficients"].items():
        lows = [(j, F(lo)) for j, lo, _ in rows]
        for z in (F(-1), F(-2,3), F(0), F(1,3), F(1)):
            approx = sum(lo * angular_value(j, int(dim), z) for j, lo in lows)
            assert approx == (8/(9-z*z)) * (1-(z*z/9)**25)
            checked += 1
        for _, lo, hi in rows:
            assert F(hi) - F(lo) == F(1, 9**25) and F(lo) > 0
            checked += 1
    for value, (r1,r2) in data["regge_cancellation_roots"].items():
        lam = F(value)
        assert F(r1) == (lam+1)*(3*lam-1)/(4*lam**2)
        assert F(r2) - F(r1) == (lam-1)*(3*lam-1)/(lam**2*(3*lam+1))
        checked += 2
    for count, ratio in data["finite_product_regge_t_minus_half"].items():
        assert F(ratio) == F(2, 2*int(count)+1) > 0
        checked += 1
    return {"exact_equalities": checked, "local_imports": 0,
            "imports": sorted(names), "status": "PASS"}


if __name__ == "__main__":
    print(json.dumps(check(json.loads(Path(sys.argv[1]).read_text())), allow_nan=False, sort_keys=True))
