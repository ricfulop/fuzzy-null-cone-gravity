"""Exact fan and Chow-ring reconstruction for the prescribed smooth Cox models."""

from itertools import combinations
from math import prod

import sympy as sp


def exponents(rank, degree):
    if degree < 0:
        return
    if rank == 1:
        yield (degree,)
        return
    for first in range(degree + 1):
        for tail in exponents(rank - 1, degree - first):
            yield (first, *tail)


class CoxModel:
    def __init__(self, source):
        self.q = sp.Matrix(source["weight_rows"])
        self.rank, self.n = self.q.shape
        self.dim = self.n - self.rank
        self.z = sp.symbols(f"z:{self.rank}")
        if self.q[:, :self.rank] != sp.eye(self.rank):
            raise ValueError("Cox matrix must start with an identity block")
        self.rays = (-self.q[:, self.rank:].T).row_join(sp.eye(self.dim))
        self.columns = tuple(tuple(self.q[:, i]) for i in range(self.n))
        self.divisors = tuple(sum(a*z for a, z in zip(c, self.z)) for c in self.columns)
        self.degrees = tuple(tuple(d) for d in source["equation_degrees"])
        self.equations = tuple(sum(a*z for a, z in zip(d, self.z)) for d in self.degrees)
        self.sr = tuple(frozenset(i - 1 for i in s) for s in source["sr"])
        faces = [frozenset(c) for d in range(self.n + 1)
                 for c in combinations(range(self.n), d)
                 if all(not s <= set(c) for s in self.sr)]
        self.cones = tuple(face for face in faces if len(face) == self.dim)
        if any(not any(f <= c for c in self.cones) for f in faces):
            raise ValueError("Fan is not pure")
        self.basis = tuple(sum(a*z for a, z in zip(d, self.z)) for d in source["basis_rows"])

    def chart_certificates(self):
        """Check regular complete chamber and globally generated line bundles."""
        complements = [tuple(sorted(set(range(self.n)) - c)) for c in self.cones]
        matrices = [self.q[:, c] for c in complements]
        if any(abs(m.det()) != 1 for m in matrices):
            raise ValueError("Non-unimodular complementary minor")
        inverses = [m.inv() for m in matrices]
        # The sum of all local nef generators in the dual support-function
        # inequalities can be replaced by any strict rational witness.
        witness = sp.Matrix([5] + ([2] * (self.rank - 1)))
        if not all(all(x > 0 for x in inv*witness) for inv in inverses):
            raise ValueError("No strict witness in every prescribed chart")
        all_chamber_cones = set()
        for comp in combinations(range(self.n), self.rank):
            q_comp = self.q[:, comp]
            if q_comp.det() and all(x >= 0 for x in q_comp.inv()*witness):
                all_chamber_cones.add(comp)
        if all_chamber_cones != set(complements):
            raise ValueError("Prescribed SR differs from regular GIT fan")
        sections = [[tuple(inv*sp.Matrix(d)) for inv in inverses] for d in self.degrees]
        if any(x < 0 for degree in sections for monomial in degree for x in monomial):
            raise ValueError("A CICY equation has a base point")
        return complements, sections, tuple(witness)

    def integration_functional(self):
        degree = self.dim
        top = [prod(z**a for z, a in zip(self.z, e)) for e in exponents(self.rank, degree)]

        def row(poly):
            p = sp.Poly(poly, *self.z)
            return [p.coeff_monomial(m) for m in top]

        relations = []
        for face in self.sr:
            relation = prod(self.divisors[i] for i in face)
            for e in exponents(self.rank, degree - len(face)):
                relations.append(row(relation*prod(z**a for z, a in zip(self.z, e))))
        relations += [row(prod(self.divisors[i] for i in sorted(self.cones[0])))]
        matrix = sp.Matrix(relations)
        rhs = sp.zeros(len(relations), 1)
        rhs[-1] = 1
        weights, free = matrix.gauss_jordan_solve(rhs)
        if free.rows:
            raise ValueError("Top degree was not determined by SR relations")
        for cone in self.cones:
            if (sp.Matrix([row(prod(self.divisors[i] for i in cone))])*weights)[0] != 1:
                raise ValueError("Cone degrees disagree")

        def integrate(p):
            return (sp.Matrix([row(p)])*weights)[0]

        return integrate

    def cy_data(self):
        if self.dim - len(self.equations) != 3:
            raise ValueError("Expected a threefold")
        if sp.expand(sum(self.divisors) - sum(self.equations)) != 0:
            raise ValueError("Adjunction does not give c1=0")
        self.chart_certificates()
        ambient_integral = self.integration_functional()
        fundamental = prod(self.equations)

        def cy_integral(p):
            return ambient_integral(fundamental*p)

        c = [1, 0, 0, 0]
        for d in self.divisors:
            for k in range(3, 0, -1):
                c[k] += d*c[k - 1]
        for d in self.equations:
            for k in range(1, 4):
                c[k] -= d*c[k - 1]
        return ambient_integral, cy_integral, tuple(sp.expand(p) for p in c)


def classify(values):
    if False in values:
        return "FAIL"
    return "OPEN" if None in values else "PASS"


def textbook_control(source):
    try:
        model = CoxModel(source)
        _, integral, c = model.cy_data()
        euler = integral(c[3])
        # The fan of projective space and a positive hypersurface degree
        # are sufficient for the integral weak Lefschetz calculation.
        if model.rank != 1 or model.q != sp.ones(1, 5):
            raise ValueError("Control must be a hypersurface in P4")
        h11 = 1
        result = ((h11, h11 - euler//2), integral(model.basis[0]**3))
        expected = (tuple(source["expected_h11_h21"]), source["expected_cube"])
        return classify([result == expected]), result
    except ValueError:
        return "FAIL", None
