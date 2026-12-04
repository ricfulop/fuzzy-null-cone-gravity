"""Toric intersection numbers via square-free cone reduction over QQ."""
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import lcm, prod

from sympy import Matrix, Poly, QQ, Rational, ZZ, groebner, symbols
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from fan import ROW33, cox_terms, fan, sr_ideal
from paper_classes import TABLE_A1, TABLE_3_2, TARGET, coefficient_degrees, d_u1, flux_basis, parse


def chern(tangent, normal, max_degree):
    coefficients = [1] + [0] * max_degree
    for divisor in tangent:
        for j in range(max_degree, 0, -1):
            coefficients[j] += divisor * coefficients[j-1]
    for divisor in normal:
        for j in range(1, max_degree + 1):
            coefficients[j] -= divisor * coefficients[j-1]
    return coefficients


def product_lattice(gram, marks):
    columns = list(gram.rref()[1])
    block = gram.extract(columns, columns)
    hermite = hermite_normal_form(gram[columns, :])
    coordinates = hermite.inv() * marks[columns, :]
    lattice = hermite.T * block.inv() * hermite
    smith = [abs(int(x)) for x in smith_normal_form(lattice, domain=ZZ).diagonal()]
    return columns, hermite, lattice, smith, coordinates


class Chow:
    def __init__(self, row=ROW33):
        n2, n3, s7, s9 = row
        self.row = row
        self.lift = n3 != 1
        self.rays, self.cones = fan(row, self.lift)
        self.names = tuple(sorted(self.rays))
        self.dim = len(self.cones[0])
        self.d = dict(zip(self.names, symbols(" ".join(self.names))))
        self.degrees = coefficient_degrees(*row)
        self.setup_fan()
        d = self.d
        self.h = d["a"]
        self.q = [d["e0"] + d["e1"]]
        if self.lift:
            self.q.append(d["f0"] + d["f1"] + d["f2"])
        self.p = self.degrees[1]*self.h + sum(d[k] for k in dict(cox_terms(self.lift))[1])
        for i, names in cox_terms(self.lift):
            assert self.principal(self.degrees[i]*self.h + sum(d[k] for k in names) - self.p)
        self.cy = prod([*self.q, self.p])
        self.c1, self.c2, _, self.c4 = chern(d.values(), [*self.q, self.p], 4)[1:]
        assert self.principal(self.c1 - (-(d["v"]) if self.lift else 0))
        self.basis = ("a", "x", "y", "e1", "f1", "f2")
        self.products = list(combinations_with_replacement(self.basis, 2))
        self.product_classes = [d[i]*d[j] for i,j in self.products]
        self.gram = Matrix([[self.integrate(i*j) for j in self.product_classes] for i in self.product_classes])
        sym = dict(K=4*self.h, S7=s7*self.h, S9=s9*self.h, W2=n2*self.h, W3=n3*self.h,
                   E1=d["e1"], F0=d["f0"], F1=d["f1"], F2=d["f2"], X=d["x"], Y=d["y"])
        matter = {k: parse(TABLE_A1[k], sym) for k in TARGET}
        a = self.degrees[1]*self.h + d["e0"] + 2*d["x"]
        c = self.degrees[7]*self.h + d["x"] + d["t"]
        matter["1p"] = a*c - d["y"]*a - d["s"]*c - d["t"]*d["f0"]
        checks = [*(self.h*d[k] for k in self.basis), *matter.values()]
        self.conditions = Matrix([[self.integrate(i*j) for j in self.product_classes] for i in checks])
        target = Matrix([0]*len(self.basis) + list(TARGET.values()))
        solution, free = self.conditions.gauss_jordan_solve(target)
        self.g = sum(x*y for x,y in zip(solution.subs(dict.fromkeys(free, 0)), self.product_classes))
        self.x = self.g + self.c2/2
        self.matter = matter
        self.sym = sym
        self.published = sum(x*y for x,y in zip(TABLE_3_2[row][0],
            [*flux_basis(sym, matter, {"g32": self.h*(s7+s9-n3), "g34": self.h*(12+s9-s7)}, Rational),
             d_u1(sym, Rational)*self.h]))

    def setup_fan(self):
        self.faces = {}
        self.character_matrix = Matrix([self.rays[k] for k in self.names])
        for cone in self.cones:
            assert abs(Matrix([self.rays[k] for k in cone]).det()) == 1
            for degree in range(1, self.dim + 1):
                for face in combinations(cone, degree):
                    self.faces.setdefault(face, cone)

    def principal(self, polynomial):
        coeff = Matrix([Poly(polynomial, *self.d.values()).coeff_monomial(self.d[k]) for k in self.names])
        return self.character_matrix.row_join(coeff).rank() == self.dim

    @cache
    def dual(self, face, repeated):
        cone = self.faces[face]
        return Matrix([self.rays[k] for k in cone]).inv() * Matrix([int(k == repeated) for k in cone])

    @cache
    def monomial_degree(self, monomial):
        face = tuple(sorted(set(monomial)))
        if face not in self.faces:
            return 0
        if len(face) == self.dim:
            return 1
        repeated = next(k for k in face if monomial.count(k) > 1)
        m = self.dual(face, repeated)
        remaining = list(monomial)
        remaining.remove(repeated)
        degree = 0
        for other in self.names:
            if other in face or tuple(sorted((*face, other))) not in self.faces:
                continue
            coefficient = -sum(a*b for a,b in zip(self.rays[other], m))
            if coefficient:
                degree += coefficient * self.monomial_degree(tuple(sorted((*remaining, other))))
        return degree

    @cache
    def degree(self, polynomial):
        if polynomial == 0:
            return 0
        terms = Poly(polynomial, *self.d.values(), domain=QQ).terms()
        total = 0
        for powers, coefficient in terms:
            assert sum(powers) == self.dim
            monomial = tuple(k for k, mult in zip(self.names, powers) for _ in range(mult))
            total += coefficient * self.monomial_degree(monomial)
        return total

    @cache
    def integrate(self, value):
        return self.degree(self.cy * value)

    def pair(self, surface):
        return {k: str(self.degree(v*surface)) for k,v in (("G", self.g), ("c2", self.c2), ("x", self.x))}

    def restrict_divisor_variables(self, polynomial):
        d, a = self.d, self.h
        n2, n3, s7, s9 = self.row
        subs = {d[k]: a for k in ("b", "c", "d") if k in d and (k != "d" or self.lift)}
        subs.update({
            d["z"]: 0, d["e0"]: n2*a-d["e1"], d["f0"]: n3*a-d["f1"]-d["f2"],
            d["t"]: d["x"]-d["e1"]-d["f2"]+(4-s9)*a,
            d["s"]: d["y"]+d["f1"]+d["f2"]+(4-s7)*a,
        })
        if self.lift:
            subs[d["v"]] = 0
        return polynomial.subs(subs, simultaneous=True).expand()

    def headline(self):
        def order(coordinates):
            return lcm(*(int(Rational(q).q) for q in coordinates))

        marks = Matrix([self.integrate(i*self.x) for i in self.product_classes])
        columns, hermite, _, smith, coordinates = product_lattice(self.gram, marks)
        six = Matrix([self.integrate(i*(self.g + self.x)) for i in self.product_classes])
        chi, g2 = self.integrate(self.c4), self.integrate(self.g**2)
        return {
            "row": list(self.row), "chi": int(chi), "G_squared": str(g2),
            "N_D3": str(chi/24 - g2/2), "smith": smith,
            "rank_L": len(columns), "rank_conditions": self.conditions.rank(),
            "x_order": order(coordinates), "x_square": str(self.integrate(self.x**2)),
            "c2_square": str(self.integrate(self.c2**2)),
            "x_c2": str(self.integrate(self.x*self.c2)),
            "G_in_products": str(self.g.expand()),
            "four_x_in_products": str(self.restrict_divisor_variables(4*self.published+2*self.c2)),
            "chiral_indices": {k: int(self.integrate(self.g*v)) for k,v in self.matter.items()},
            "agrees_with_printed_flux": all(self.integrate(i*(self.g-self.published)) == 0 for i in self.product_classes),
            "six_family": {"order": order(hermite.inv()*six[columns, :]), "N_D3": str(chi/24-2*g2)},
        }

    def row33_ring_certificate(self):
        # x=s=0 leaves just the constant d8 term of the hypersurface.
        # Every factor of that term is nonzero there by the SR relations.
        d = self.d
        sr = sr_ideal(self.rays, self.cones)
        remaining = [term for _,term in cox_terms(True) if {"x","s"}.isdisjoint(term)]
        assert len(remaining) == 1 and self.degrees[8] == 0
        assert all(k in ("z","v") or tuple(sorted((k,"x"))) in sr or tuple(sorted((k,"s"))) in sr
                   for k in remaining[0])
        relations = [self.restrict_divisor_variables(prod(d[k] for k in mon)) for mon in sr]
        relations.append(self.restrict_divisor_variables(d["x"]*d["s"]))
        variables = tuple(d[k] for k in self.basis)
        reducer = groebner(relations, *variables, domain=QQ)
        assert reducer.reduce(self.restrict_divisor_variables(self.g-self.published))[1] == 0
        degree_two_relations = Matrix([
            [Poly(rel,*variables).coeff_monomial(p) for p in self.product_classes]
            for rel in relations if rel != 0 and Poly(rel,*variables).total_degree() == 2
        ])
        rank_upper = len(self.product_classes)-degree_two_relations.rank()
        return {"rank_upper_bound_from_geometric_relations": rank_upper,
                "rank_lower_bound_from_pairing": self.gram.rank(),
                "published_flux_equals_solved_in_chow": True}
