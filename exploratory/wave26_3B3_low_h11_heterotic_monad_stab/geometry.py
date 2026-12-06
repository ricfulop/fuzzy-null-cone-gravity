"""A pinned bicubic and the explicit monad of Anderson et al., Eq. (5.27)."""

from functools import cache
from itertools import combinations, product

import sympy as sp
from sympy.polys.matrices import DomainMatrix


X = sp.symbols("x0:3")
Y = sp.symbols("y0:3")
VARIABLES = X + Y
CIRCULANT = (1, 2, 5)
P = sum(CIRCULANT[(j - i) % 3] * X[i]**3 * Y[j]**3
        for i, j in product(range(3), repeat=2))
B = ((1, 0),) * 3 + ((0, 1),) * 3
C = ((1, 1), (2, 2))
PRIME = 1009
OMEGA = 374  # 374^2 + 374 + 1 is zero modulo 1009.


def shift(expr, steps):
    return expr.xreplace({
        v[i]: v[(i + steps) % 3] for v in (X, Y) for i in range(3)
    })


x0, x1, x2 = X
y0, y1, y2 = Y
C0 = -x2*y1**2 + 2*x0*y1*y2 - x1*y2**2
D0 = -2*x1*x2*y0 + x0*x1*y1 + x2**2*y1 + 2*x1**2*y2 - 2*x0*x2*y2
F = (tuple(-2*v for v in Y) + tuple(-v for v in X),
     tuple(shift(expr, i) for expr in (C0, D0) for i in range(3)))
LEAD = (3, 0, 0, 3, 0, 0)


def terms(expr):
    return dict(sp.Poly(expr, *VARIABLES).terms())


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


RULE = {sub(term, LEAD): -coef for term, coef in terms(P).items() if term != LEAD}
F_TERMS = tuple(tuple(terms(entry) for entry in row) for row in F)


def weight(term):
    return sum(i * (term[i] - term[i+3]) for i in range(3)) % 3


def rotated(term):
    return tuple(term[2:3] + term[:2] + term[5:6] + term[3:5])


@cache
def reduce_term(term):
    if term[0] < 3 or term[3] < 3:
        return {term: 1}
    out = {}
    for delta, coef in RULE.items():
        for new, value in reduce_term(add(term, delta)).items():
            out[new] = out.get(new, 0) + coef * value
    return {key: val for key, val in out.items() if val}


@cache
def monomials(degree):
    def triples(d):
        return [(a, b, d-a-b) for a in range(d+1) for b in range(d-a+1)]
    return tuple(a+b for a, b in product(*(triples(d) for d in degree))
                 if a[0] < 3 or b[0] < 3)


def add_product(column, component, term, polynomial, multiplier=1):
    for other, coefficient in polynomial.items():
        for reduced, value in reduce_term(add(term, other)).items():
            key = (component, reduced)
            column[key] = column.get(key, 0) + multiplier * coefficient * value


def rows_for(degrees):
    return tuple((key, term) for key, degree in degrees.items()
                 for term in monomials(degree))


def matrix_rank(rows, columns, domain):
    row_index = {key: i for i, key in enumerate(rows)}
    entries = {}
    for j, column in enumerate(columns):
        for key, val in column.items():
            if val and key in row_index:
                entries.setdefault(row_index[key], {})[j] = domain.convert(val)
    return DomainMatrix.from_dod(entries, (len(rows), len(columns)), domain).rank()


def shifted_column(column):
    result = {}
    for (key, term), coef in column.items():
        add_product(result, key, rotated(term), {(0,) * 6: coef})
    return result


def analyze_spectrum():
    vb_rows = rows_for(dict(enumerate(C)))
    vb_columns = []
    for j, degree in enumerate(B):
        for term in monomials(degree):
            vector = {}
            for i in range(2):
                add_product(vector, i, term, F_TERMS[i][j])
            vb_columns.append(vector)
    vb_rank = matrix_rank(vb_rows, vb_columns, sp.GF(PRIME))

    sym_rows = rows_for({(i, k): add(C[i], C[k]) for i, k in ((0, 0), (0, 1), (1, 1))})
    sym_columns = []
    for (j, degree), k in product(enumerate(B), range(2)):
        for term in monomials(add(degree, C[k])):
            vector = {}
            for i in range(2):
                add_product(vector, tuple(sorted((i, k))), term, F_TERMS[i][j])
            sym_columns.append(vector)
    exact_rank = matrix_rank(sym_rows, sym_columns, sp.QQ)
    modular_rank = matrix_rank(sym_rows, sym_columns, sp.GF(PRIME))
    if exact_rank != modular_rank:
        raise ArithmeticError("Cokernel dimension changes at the test prime")

    # Compute image of each cyclic eigenspace projector in the cokernel.
    # OMEGA fixes the generator convention x_i -> x_(i+1), x_i -> omega^i x_i.
    assert pow(OMEGA, 2, PRIME) + OMEGA + 1 == PRIME
    characters = {}
    for a, b in product(range(3), repeat=2):
        projectors = []
        for key, term in sym_rows:
            if weight(term) != b:
                continue
            vec = {}
            for s in range(3):
                phase = pow(OMEGA, (-a*s) % 3, PRIME)
                for reduced, val in reduce_term(term).items():
                    vec[key, reduced] = (vec.get((key, reduced), 0) + phase * val) % PRIME
                term = rotated(term)
            projectors.append(vec)
        increase = matrix_rank(sym_rows, sym_columns + projectors, sp.GF(PRIME)) - modular_rank
        characters[f"{a}{b}"] = increase
    assert sum(characters.values()) == len(sym_rows) - exact_rank
    return {
        "H0_B": len(vb_columns), "H0_C": len(vb_rows), "H0_f_rank": vb_rank,
        "H0_B_tensor_C": len(sym_columns), "H0_Sym2_C": len(sym_rows),
        "symmetric_map_exact_rank": exact_rank, "symmetric_map_modular_rank": modular_rank,
        "wedge2_H1_characters": characters,
    }


def minor_check():
    matrix = sp.Matrix(3, 3, lambda i, j: CIRCULANT[(j-i) % 3])
    return [[int(matrix.extract(i, j).det())
             for i, j in product(combinations(range(3), size), repeat=2)]
            for size in (1, 2, 3)]


def surjectivity_checks():
    """Rational unit Gröbner ideals on the three chart orbits for f."""
    parameter = sp.Symbol("u")
    equations = tuple(F[1][i] - parameter * F[0][i] for i in range(6)) + (P,)
    covered = []
    for j in range(3):
        values = {X[0]: 1, Y[j]: 1}
        symbols = tuple(v for v in VARIABLES if v not in values) + (parameter,)
        polys = [f.xreplace(values) for f in equations]
        basis = sp.groebner(polys, *symbols, order="grevlex", domain=sp.QQ)
        if tuple(basis) != (1,):
            raise ArithmeticError(f"Surjectivity unproved on chart (0,{j})")
        covered.extend((i, (j+i) % 3) for i in range(3))
    return sorted(covered)


def stability_checks():
    """Injectivity modulo PRIME for the possible nonnegative diagonal slopes."""
    records = []
    for p in range(1, 4):
        wedge_basis = tuple(combinations(range(6), p))
        base_degrees = {inds: tuple(sum(B[i][k] for i in inds) for k in range(2))
                        for inds in wedge_basis}
        for a, b in product(range(-p, p+1), repeat=2):
            if a+b < 0:
                continue
            twist = (a, b)
            columns = []
            for inds, degree in base_degrees.items():
                for term in monomials(sub(degree, twist)):
                    vector = {}
                    for k, j in enumerate(inds):
                        rest = inds[:k] + inds[k+1:]
                        for i in range(2):
                            add_product(vector, (rest, i), term, F_TERMS[i][j], (-1)**k)
                    columns.append(vector)
            if columns:
                rows = sorted(set().union(*(v.keys() for v in columns)))
                rank = matrix_rank(rows, columns, sp.GF(PRIME))
                records.append({"rank": p, "c1": [a, b], "columns": len(columns), "map_rank": rank})
    return records


def equivariance_checks():
    return all(
        shift(F[r][j], 1) == F[r][j//3*3 + (j+1)%3]
        and {weight(term) for term in F_TERMS[r][j]} == {(-1 if j < 3 else 1)*(j % 3) % 3}
        for r, j in product(range(2), range(6))
    )
