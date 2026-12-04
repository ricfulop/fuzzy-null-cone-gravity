"""Exact equivariant integration and integral lattice arithmetic.

The primary calculation uses rational fixed-point weights, with no
Gröbner reductions or serialized Track 18B intersection data.
"""
import json
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import ceil, floor, lcm, prod
from pathlib import Path

from sympy import Matrix, Poly, Symbol, ZZ
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from fan import ROW33, ROW43, cox_terms, evaluate_terms, fan, sr_ideal
from member33 import LINES, member
from paper_classes import (MATTER, TABLE_3_2, TABLE_A1, TARGET,
                           coefficient_degrees, d_u1, flux_basis, parse)

HERE = Path(__file__).resolve().parent
BASIS = ("H", "x", "y", "e1", "f1", "f2")


class Values(tuple):
    """Restrictions of an equivariant class to the fixed points."""

    def combine(self, other, op):
        if isinstance(other, Values):
            return Values(op(a, b) for a, b in zip(self, other, strict=True))
        return Values(op(a, other) for a in self)

    def __add__(self, other):
        return self.combine(other, lambda a, b: a + b)

    __radd__ = __add__

    def __sub__(self, other):
        return self + -other

    def __rsub__(self, other):
        return -self + other

    def __neg__(self):
        return self * -1

    def __mul__(self, other):
        return self.combine(other, lambda a, b: a * b)

    __rmul__ = __mul__


def chern(tangent, normal, degree):
    """Truncated c(TX)/c(N). Division uses coefficient recurrence."""
    out = [1] + [0] * degree
    for divisor in tangent:
        for k in range(degree, 0, -1):
            out[k] += divisor * out[k-1]
    for divisor in normal:
        for k in range(1, degree+1):
            out[k] -= divisor * out[k-1]
    return out


class Ambient:
    def __init__(self, row, lift):
        self.rays, self.cones = fan(row, lift)
        self.sr = sr_ideal(self.rays, self.cones)
        dim = len(self.cones[0])
        cocharacter = Matrix([3, 7, 17, 41, 97, 223, 509][:dim])
        restrictions = []
        for cone in self.cones:
            matrix = Matrix.hstack(*(Matrix(self.rays[k]) for k in cone))
            assert abs(matrix.det()) == 1
            weights = tuple(map(Q, matrix.inv() * cocharacter))
            assert all(weights)
            restrictions.append(dict(zip(cone, weights)))
        self.d = {k: Values(r.get(k, Q(0)) for r in restrictions) for k in self.rays}
        self.euler = [prod(r.values()) for r in restrictions]
        self.one = Values(Q(1) for _ in self.cones)
        for cone in self.cones:
            assert self.degree(prod(self.d[k] for k in cone)) == 1

    def degree(self, value):
        if value == 0:
            return Q(0)
        return sum(x / e for x, e in zip(value, self.euler, strict=True))


def rational_solution(matrix, vector):
    solution, parameters = matrix.gauss_jordan_solve(vector)
    return solution.subs({parameter: 0 for parameter in parameters})


def order(vector):
    return lcm(*(Q(t).denominator for t in vector))


def row_data(row):
    n2, n3, s7, s9 = row
    lift = n3 != 1
    ambient = Ambient(row, lift)
    d = ambient.d
    E0, E1, F0, F1, F2 = (d[k] for k in ("e0", "e1", "f0", "f1", "f2"))
    X, T, Y, S = (d[k] for k in ("x", "t", "y", "s"))
    H = d["a"]
    Z = d["z"]
    q2 = E0 + E1
    q3 = F0 + F1 + F2 if lift else ambient.one
    equations = [q2, q3] if lift else [q2]
    P = sum(d.values()) - sum(equations)
    all_eqs = [*equations, P]
    cy_class = prod(all_eqs)
    _, c1, c2, _, c4 = chern(d.values(), all_eqs, 4)
    assert all(t == 0 for t in c1)
    degrees = coefficient_degrees(*row)

    # Check the Cox grading modulo the character relations. Equivariant
    # representatives can differ by a constant character at the fixed points.
    for i, term in cox_terms(lift):
        difference = degrees[i] * H + sum(d[k] for k in term) - P - (d["v"] if lift else 0)
        assert len(set(difference)) == 1, i
    divisors = {"H": H, **d}
    product_names = list(combinations_with_replacement(BASIS, 2))
    products = [divisors[i] * divisors[j] for i, j in product_names]

    def integrate(value):
        return ambient.degree(value * cy_class)

    def pairings(value):
        return Matrix([integrate(value * p) for p in products])

    gram = Matrix.hstack(*(pairings(p) for p in products))
    pivots = list(gram.rref()[1])
    block_inverse = gram.extract(pivots, pivots).inv()
    columns = gram[pivots, :]
    basis_in_pivot_pairings = hermite_normal_form(columns)
    pairing_to_coordinates = basis_in_pivot_pairings.inv()
    lattice_gram = basis_in_pivot_pairings.T * block_inverse * basis_in_pivot_pairings
    assert all(t.q == 1 for t in lattice_gram)
    smith = [abs(int(k)) for k in smith_normal_form(lattice_gram, domain=ZZ).diagonal()]

    sym = dict(K=4*H, S7=s7*H, S9=s9*H, W2=n2*H, W3=n3*H,
               E1=E1, F0=F0, F1=F1, F2=F2, X=X, Y=Y)
    matter = {k: parse(TABLE_A1[k], sym) for k in MATTER}
    # The positive singlet needs the component removed by the saturation
    # of the two factorization coefficients on the y/s boundary.
    A = degrees[1]*H + E0 + 2*X
    C = degrees[7]*H + X + T
    matter["1p"] = A*C - Y*A - S*C - T*F0
    conditions = Matrix.vstack(*(pairings(v).T for v in
                               [*(H*divisors[k] for k in BASIS), *matter.values()]))
    rhs = Matrix([0]*len(BASIS) + [TARGET[k] for k in matter])
    coefficients = rational_solution(conditions, rhs)
    G = sum(Q(c) * p for c, p in zip(coefficients, products))
    g2 = integrate(G*G)
    chi = integrate(c4)
    shifted = G + Q(1, 2)*c2
    coordinates = pairing_to_coordinates * pairings(shifted)[pivots, :]
    six = pairing_to_coordinates * pairings(2*G + Q(1, 2)*c2)[pivots, :]
    terms_319 = flux_basis(sym, matter, {"g32": (s7+s9-n3)*H, "g34": (12+s9-s7)*H})
    terms_319.append(d_u1(sym)*H)
    matrix_319 = Matrix.hstack(*(pairings(term) for term in terms_319))
    printed = matrix_319 * Matrix(TABLE_3_2[row][0])
    corrected = matrix_319 * Matrix([Q(1,24), Q(1,3), Q(-1,24), Q(-2,3), Q(1,24), 0])
    result = {
        "row": list(row), "maximal_cones": len(ambient.cones), "sr": ambient.sr,
        "chi": int(chi), "c2_squared": int(integrate(c2*c2)),
        "rank_L": len(pivots), "smith": smith, "discriminant_order": prod(smith),
        "conditions_rank": conditions.rank(), "conditions_kernel_beyond_L": len(pivots)-conditions.rank(),
        "ambient_divisor_rank_lower_bound": Matrix(
            [[integrate(divisors[k]*prod(divisors[j] for j in triple)) for k in BASIS]
             for triple in combinations_with_replacement(BASIS, 3)]
        ).rank(),
        "indices": {k: int(integrate(G*v)) for k, v in matter.items()},
        "G_squared": str(g2), "N_D3": str(chi/24-g2/2), "x_order": order(coordinates),
        "G_products": {f"{a}*{b}": str(c) for (a,b), c in zip(product_names, coefficients) if c},
        "x_squared": str(integrate(shifted*shifted)),
        "basis_319_rank": matrix_319.rank(),
        "basis_319_kernel": [list(map(str, v)) for v in matrix_319.nullspace()],
        "printed_flux_agrees": printed == pairings(G),
        "six_family": {"x_order": order(six), "N_D3": str(chi/24-2*g2)},
    }
    # The missing z/v factors in these CI representatives are trivial on their
    # support. q2 or q3 can likewise be omitted when two hyperplanes cut a
    # line contained in the nonlinear stack and its Cartan coordinate is zero.
    definitions = {
        "C_x": [*equations, H, X, Y+F1+F2],
        "C_x_sheet2": [*equations, H, X, (degrees[10]-s7+4)*H+Y],
        "C_t": [*equations, H, T, Y],
        "C_t_sheet2": [*equations, H, T, degrees[1]*H+Y],
        "C_s": [*equations, H, S, E0+X],
        "C_s_sheet2": [*equations, H, S, degrees[1]*H+X],
        "C_y": [*equations, H, Y, E0+F0+F1+X],
        "C_y_sheet2": [*equations, H, Y, degrees[3]*H+X],
    }
    other_fibral_names = ("f0", "f1", "f2") if lift else ()
    for k in ("e0", "e1", *other_fibral_names):
        own_degree = n2 if k.startswith("e") else n3
        other = [q3] if lift and k.startswith("e") else [q2] if k.startswith("f") else []
        line = [H, H] if own_degree > 1 else [H, q2 if k.startswith("e") else q3]
        definitions[k.upper()+"_line"] = [d[k], *other, *line, P]
        for section in ("x", "t", "y", "s"):
            if row == ROW43 and (k, section) not in (("e1", "s"), ("e0", "y")):
                continue
            if any(set(g) <= {k, section} for g in ambient.sr):
                continue
            needed = [i for i, fibre in cox_terms(lift) if k not in fibre and section not in fibre]
            if all(degrees[i] > 0 for i in needed):
                definitions["sec_"+k+"|"+section] = [d[k], *other, *line, d[section]]
    if row == ROW43:
        result["corrected_flux_agrees"] = corrected == pairings(G)
        result["family_checks"] = {
            str(n): {"mark_S": str(Q(2*n,9)+3),
                     "N_D3": str(chi/24-Q(n*n,18)*g2),
                     "x_order": order(pairing_to_coordinates*pairings(Q(n,3)*G+Q(1,2)*c2)[pivots,:])}
            for n in (3, 9, 18)
        }
        definitions.update({
            "E1s_residual": [E1, H, H, P-S],
            "E0y_residual": [E0, H, H, P-Y],
            "S32_xline": [q2, F1, degrees[6]*H+X, degrees[7]*H+X],
            "S32_yline": [q2, F1, degrees[6]*H+Y, degrees[9]*H+Y],
        })
        assert all(ambient.degree((prod(definitions["sec_e1|s"])+prod(definitions["E1s_residual"])
                                   -prod(definitions["E1_line"]))*p) == 0 for p in products)
    projection_duals = []
    records = {}
    for name, ci in definitions.items():
        surface = prod(ci)
        degree = lambda value: ambient.degree(surface * value)
        v = Matrix([degree(products[i]) for i in pivots])
        projector = block_inverse * v
        projected_square = Q((v.T * projector)[0])
        dual = lattice_gram * pairing_to_coordinates * v
        assert all(t.q == 1 for t in dual), (name, dual)
        projection_duals.append(dual)
        self_intersection = degree(chern(ci, all_eqs, 2)[2])
        tangent = chern(d.values(), ci, 2)
        records[name] = {"G": str(degree(G)), "c2": str(degree(c2)), "x": str(degree(shifted)),
                         "square": str(self_intersection), "projected_square": str(projected_square),
                         "perp_square": str(self_intersection-projected_square),
                         "euler": str(degree(tangent[2])), "K_square": str(degree(tangent[1]*tangent[1])),
                         "projection_in_L_basis": list(map(str, pairing_to_coordinates*v))}
    result["surfaces"] = records
    glue = Matrix([[int(t) for t in row] for row in Matrix.hstack(lattice_gram, *projection_duals).tolist()])
    orthogonal_order = abs(int(hermite_normal_form(glue).det()))
    result["K_perp_order"] = orthogonal_order
    result["K_order"] = prod(smith)//orthogonal_order
    result["x_in_K_perp"] = all(Q(r["x"]).denominator == 1 for r in records.values())
    if row == ROW33:
        proj = list(map(Q, records["sec_e1|y"]["projection_in_L_basis"]))
        result["sec_e1_y_projects_to_x_mod_L"] = order(coordinates-Matrix(proj)) == 1
        split = {}
        split_specs = {
            "g32_x": prod([q2, q3, F1, degrees[6]*H+X, degrees[7]*H+X]),
            "g32_y": prod([q2, q3, F1, degrees[6]*H+Y, degrees[9]*H+Y]),
        }
        for name, surface in split_specs.items():
            v = Matrix([ambient.degree(surface*products[i]) for i in pivots])
            dual = lattice_gram * pairing_to_coordinates * v
            assert all(t.q == 1 for t in dual)
            projection_duals.append(dual)
            split[name] = {"G": str(ambient.degree(surface*G)), "c2": str(ambient.degree(surface*c2)),
                           "x": str(ambient.degree(surface*shifted))}
        glue = Matrix([[int(t) for t in row] for row in Matrix.hstack(lattice_gram, *projection_duals).tolist()])
        result["g32_split_classes"] = split
        result["K_perp_order_with_g32"] = abs(int(hermite_normal_form(glue).det()))
        names = ("e0", "e1", "f1", "f2")
        trial = member()
        w3 = trial["W3"]

        def intersection_point(first, second):
            kernel = Matrix([*LINES[first], *LINES[second]]).nullspace()
            return kernel[0] if kernel else None

        p = intersection_point("e0", "e1")
        assert evaluate_terms(w3, p) != 0
        assert all(intersection_point(*pair) is None for pair in (
            ("e0", "f1"), ("e1", "f1"), ("f1", "f2")))
        assert ("e0", "f2") in ambient.sr
        p = intersection_point("e1", "f2")
        tangent = next(v for v in Matrix(LINES["e1"]).nullspace() if Matrix.hstack(p, v).rank() == 2)
        t = Symbol("t")
        assert Poly(evaluate_terms(w3, p+t*tangent), t).nth(1) != 0
        fibre = E1*F2*Y*H*H*H
        # On the common rational fibre, the two section surfaces restrict
        # F2 and E1 respectively as reduced fibre components. Excess formula
        # gives deg(TY - TS_e1 - TS_f2 + TC) = -2 - deg(F2+E1).
        normal_degrees = [ambient.degree(fibre*F2), ambient.degree(fibre*E1)]
        excess = -2-sum(normal_degrees)
        point_degree = ambient.degree(E0*E1*Y*H*H*H*q3)
        raw = Matrix.diag(*(Q(records["sec_"+k+"|y"]["square"]) for k in names))
        raw[0, 1] = raw[1, 0] = point_degree
        raw[1, 3] = raw[3, 1] = excess
        projections = Matrix.hstack(*(Matrix(list(map(Q, records["sec_"+k+"|y"]["projection_in_L_basis"])))
                                      for k in names))
        perp = raw-projections.T*lattice_gram*projections
        leading_minors = [perp[:k, :k].det() for k in range(1, 5)]
        assert all(v > 0 for v in leading_minors), perp
        result["four_section_gram"] = {"order": names, "mutual": [list(map(str, r)) for r in raw.tolist()],
                                       "projected_perp": [list(map(str, r)) for r in perp.tolist()],
                                       "leading_minors": list(map(str, leading_minors)),
                                       "orthogonal_kernel_rank": len(perp.nullspace()),
                                       "common_fibre_normal_degrees": list(map(str, normal_degrees))}
    if row == ROW43:
        section = prod(definitions["sec_e1|s"])
        charges = {k: str(ambient.degree(section * H * d[k])) for k in ("e0", "e1", "f0", "f1", "f2", "x", "y")}
        charges["hypercharge_divisor"] = str(ambient.degree(section * H * d_u1(sym)))
        witness = records["sec_e1|s"]
        perp2, xS, gS = (Q(witness[k]) for k in ("perp_square", "x", "G"))
        # T = E1|ell; ell^2=-1 on the smooth cubic. Its L projection
        # is E1 H/3 by ambient intersection and nondegeneracy.
        assert pairings(Q(1,3)*E1*H)[pivots,:] == Matrix(
            [ambient.degree(prod(definitions["E1_line"])*products[i]) for i in pivots])
        q = Q(charges["e1"])
        generic_charge = Q(records["E1_line"]["projected_square"])*3
        assert generic_charge == -2

        def scan(norm):
            # Tadpole bound implies |a| < 4. Enumerate the integer mark x'.S.
            assert (chi/24-g2/2)*2/norm < 16
            out = []
            for mark in range(ceil(xS-4*norm), floor(xS+4*norm)+1):
                a = (mark-xS)/norm
                tadpole = chi/24 - (g2+a*a*norm)/2
                if tadpole.denominator == 1 and tadpole >= 0:
                    out.append({"a": str(a), "G_S": str(gS+a*norm), "x_S": str(mark),
                                "N_D3": str(tadpole)})
            return out

        survivors = scan(perp2)
        for rec in survivors:
            a = Q(rec["a"])
            rec["x_same_line"] = str(Q(records["E1_line"]["x"])+a*q*(-1-Q(1,3)))
            rec["x_skew_line"] = str(Q(records["E1_line"]["x"])-a*q/3)
        # Orthogonalize S to the entire local SU(2) Cartan lattice. Its only
        # projection there is along T_r, r=ell-(H|W2)/3, with r^2=-4/3.
        cartan_orthogonal_square = perp2-Q(2,3)*q*q
        proj_s = Matrix(list(map(Q, witness["projection_in_L_basis"])))
        e1h = pairing_to_coordinates*pairings(E1*H)[pivots, :]
        vertical_candidate = coordinates-3*proj_s-Q(q,2)*e1h
        # For the a=3 candidate, x' equals this vertical class plus 3S
        # and (3q/2)T_ell. Clearing these explicit denominators gives a
        # marked integral representative for a direct divisibility test.
        candidate_multiplier = lcm(order(vertical_candidate), Q(3*q,2).denominator)
        result["escape"] = {"fibre_divisor_degrees": charges, "necessary_survivors": survivors,
                            "zero_G_S_tadpole": str(chi/24-(g2+gS*gS/perp2)/2),
                            "cartan_orthogonal_square": str(cartan_orthogonal_square),
                            "cartan_orthogonal_necessary_survivors": scan(cartan_orthogonal_square),
                            "cartan_candidate_marked_multiplier": candidate_multiplier}
    return result


def parity_probe():
    # This row's odd reference parity and even section Chern mark provide
    # a counterexample to extending the graph-C identity to all sections.
    row = (1, 2, 5, 3)
    n2, n3, s7, s9 = row
    ambient = Ambient(row, True)
    d = ambient.d
    H, q2 = d["a"], d["e0"]+d["e1"]
    q3 = sum(d[k] for k in ("f0", "f1", "f2"))
    P = sum(d.values())-q2-q3
    c2 = chern(d.values(), (q2, q3, P), 2)[2]
    c_graph = ambient.degree(c2*q2*q3*H*d["x"]*(d["y"]+d["f1"]+d["f2"]))
    c_section = ambient.degree(c2*q2*q3*H*d["e1"]*d["s"])
    return {"row": list(row), "c2_graph_C": str(c_graph), "c2_section_e1_s": str(c_section),
            "reference_parity": (s7*(s9+n3)) % 2}


if __name__ == "__main__":
    output = {"row43": row_data(ROW43), "row33": row_data(ROW33), "parity_probe": parity_probe()}
    (HERE/"intersection.json").write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")
