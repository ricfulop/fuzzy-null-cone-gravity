"""Exact intersection rings and cones of the frozen toric blowups."""
from itertools import combinations

from sympy import Matrix, Poly, symbols


def chern_product(divisors, order):
    classes = [1] + [0] * order
    for divisor in divisors:
        classes = [1] + [classes[i] + classes[i - 1] * divisor for i in range(1, order + 1)]
    return classes


def monomials(generators, degree):
    from itertools import combinations_with_replacement

    return tuple(
        tuple(indices.count(i) for i in range(len(generators)))
        for indices in combinations_with_replacement(range(len(generators)), degree)
    )


class Base:
    def __init__(self, name, centers):
        self.name = name
        self.centers = centers
        self.basis = symbols("H E1 E2 E3" if len(centers) == 3 else "H E1 E2")[:1 + len(centers)]
        if centers and len(centers[-1]) == 2:
            self.basis = (*self.basis[:-1], symbols("F"))
        self.rays = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1)]
        self.cones = set(combinations(range(4), 3))
        self.boundary = [self.basis[0]] * 4
        for center, exceptional in zip(centers, self.basis[1:], strict=True):
            self.blowup(center, exceptional)
        self.cones = sorted(self.cones)
        self.chern = chern_product(self.boundary, 3)
        self.k = self.chern[1].expand()
        self.cubic = self.intersection_ring()
        self.walls = self.wall_curves()
        self.mori = tuple(curve for curve in self.walls if not positive_span(
            curve, tuple(other for other in self.walls if other != curve)
        ))

    def poly(self, expression):
        return Poly(expression, *self.basis, domain="QQ")

    def blowup(self, center, exceptional):
        assert any(set(center) <= set(cone) for cone in self.cones)
        new_ray = len(self.rays)
        self.rays.append(tuple(sum(self.rays[i][j] for i in center) for j in range(3)))
        for i in center:
            self.boundary[i] -= exceptional
        self.boundary.append(exceptional)
        for cone in sorted(self.cones):
            if set(center) <= set(cone):
                self.cones.remove(cone)
                for i in center:
                    self.cones.add(tuple(sorted((set(cone) - {i}) | {new_ray})))

    def intersection_ring(self):
        cubic = monomials(self.basis, 3)
        rows, values = [], []

        def add(product, value):
            coefficients = self.poly(product).as_dict()
            rows.append([coefficients.get(term, 0) for term in cubic])
            values.append(value)

        for a, b, c in combinations(range(len(self.rays)), 3):
            cone = (a, b, c)
            if cone in self.cones:
                assert abs(Matrix([self.rays[i] for i in cone]).det()) == 1
            add(self.boundary[a] * self.boundary[b] * self.boundary[c], int(cone in self.cones))
        for a, b in combinations(range(len(self.rays)), 2):
            if not any({a, b} <= set(cone) for cone in self.cones):
                for divisor in self.basis:
                    add(self.boundary[a] * self.boundary[b] * divisor, 0)
        solution, free = Matrix(rows).gauss_jordan_solve(Matrix(values))
        assert not free.rows
        return dict(zip(cubic, solution, strict=True))

    def integral(self, expression):
        return sum(self.cubic[term] * coefficient for term, coefficient in self.poly(expression).terms()
                   if coefficient)

    def wall_curves(self):
        curves = set()
        for a, b in combinations(range(len(self.rays)), 2):
            adjacent = [set(cone) - {a, b} for cone in self.cones if {a, b} <= set(cone)]
            if not adjacent:
                continue
            assert len(adjacent) == 2
            c, = adjacent[0]
            d, = adjacent[1]
            matrix = Matrix([self.rays[a], self.rays[b]]).T
            weights, _ = matrix.gauss_jordan_solve(-Matrix(self.rays[c]) - Matrix(self.rays[d]))
            for i in range(len(self.rays)):
                expected = {a: weights[0], b: weights[1], c: 1, d: 1}.get(i, 0)
                assert self.integral(self.boundary[a] * self.boundary[b] * self.boundary[i]) == expected
            curve = tuple(self.integral(self.boundary[a] * self.boundary[b] * D) for D in self.basis)
            curves.add(curve)
        return tuple(sorted(curves))

    def degree(self, divisor, curve):
        coefficients = self.poly(divisor)
        return sum(coefficients.coeff_monomial(D) * value for D, value in zip(self.basis, curve, strict=True))

    def nef(self, divisor):
        return all(self.degree(divisor, curve) >= 0 for curve in self.mori)

    def exceptional(self):
        return tuple(self.boundary[4:])

    def describe(self):
        J = sum(t*D for t, D in zip(symbols("tH u1 u2 u3")[:len(self.basis)], self.basis, strict=True))
        j3 = sum(value * cubic_term(J, self.basis, powers) for powers, value in self.cubic.items())
        return {
            "name": self.name,
            "picard": len(self.basis),
            "rays": self.rays,
            "maximal_cones": self.cones,
            "boundary": list(map(str, self.boundary)),
            "basis": list(map(str, self.basis)),
            "intersection_ring": {"".join(map(str, term)): int(value) for term, value in self.cubic.items() if value},
            "kahler_cone": [list(map(int, curve)) for curve in self.mori],
            "wall_curves": [list(map(int, curve)) for curve in self.walls],
            "c1": str(self.k),
            "c2_pairings": [int(self.integral(D * self.chern[2])) for D in self.basis],
            "c1_c2": int(self.integral(self.k * self.chern[2])),
            "c1_cubed": int(self.integral(self.k**3)),
            "euler_base": int(self.integral(self.chern[3])),
            "volume": str((j3/6).expand()),
            "weak_fano": bool(self.nef(self.k) and self.integral(self.k**3) > 0),
            "fano": all(self.degree(self.k, curve) > 0 for curve in self.mori),
            "exceptional": [{
                "divisor": str(D), "base_structure_hodge": [1, 0, 0],
                "base_normal_h0": 0,
                "vertical_index": int(-self.integral(self.k * D**2)/2),
            } for D in self.exceptional()],
        }


def cubic_term(J, basis, exponents):
    from math import factorial
    from sympy import prod

    return 6 * prod(J.coeff(D)**n / factorial(n) for D, n in zip(basis, exponents, strict=True))


def positive_span(curve, generators):
    for count in range(1, min(len(curve), len(generators)) + 1):
        for subset in combinations(generators, count):
            try:
                weights, free = Matrix(subset).T.gauss_jordan_solve(Matrix(curve))
            except ValueError:
                continue
            if not free.rows and all(weight >= 0 for weight in weights):
                return True
    return False


def bases():
    points = ((0, 1, 2), (0, 1, 3), (0, 2, 3))
    return [
        Base("P3 control", ()),
        Base("one point", points[:1]),
        Base("two points", points[:2]),
        Base("three points", points),
        Base("two points then joining line", (*points[:2], (0, 1))),
    ]
