"""Exact analysis of the marked cubic fibre product over Q(zeta_3)."""
from itertools import combinations, combinations_with_replacement, product

import sympy as sp

zeta = -sp.Rational(1, 2) + sp.sqrt(3) * sp.I / 2
FIELD = sp.QQ.algebraic_field(zeta)
w = FIELD.from_sympy(zeta)
one = FIELD.one
scale_cubed = -sp.Rational(3, 3888**2)  # ((G prefactor/F prefactor)^2)^3
x, y, z, s = sp.symbols("x y z s")
f = x*x*y + zeta*y*y*z + zeta**2*z*z*x
g = x**3 + y**3 + z**3 + 6*x*y*z
pencil = f + s*g
P = sp.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
D = sp.diag(1, zeta, zeta**2)
B = D * P


def fixed_eigenvectors(matrix):
    vectors = []
    for eigenvalue in (one, w, w**2):
        shift = FIELD.to_sympy(eigenvalue)
        reduced = (matrix - shift * sp.eye(3)).applyfunc(
            lambda entry: FIELD.to_sympy(FIELD.from_sympy(entry)))
        basis = reduced.nullspace()
        assert len(basis) == 1
        vector = [FIELD.from_sympy(entry) for entry in basis[0]]
        leading = next(value for value in vector if value)
        vectors.append(tuple(value / leading for value in vector))
    return vectors


def evaluate(point):
    a, b, c = point
    return a*a*b + w*b*b*c + w**2*c*c*a, a**3 + b**3 + c**3 + 6*a*b*c


def gb_empty(polynomials, variables):
    return list(sp.groebner(polynomials, *variables, domain=FIELD)) == [1]


def normalized(expression):
    return sp.Poly(expression, x, y, z, s, domain=FIELD).as_expr()


def element_certificate(a, b):
    first = P**a * B**b
    # Overall scalar is immaterial and eigenvalues still lie in K.
    second = P**(-a) * B**(-b)
    for power, matrix in ((a, first), (-a, second)):
        coordinates = dict(zip((x, y, z), matrix * sp.Matrix((x, y, z)), strict=True))
        assert normalized(f.subs(coordinates, simultaneous=True) - zeta**(2*power)*f) == 0
        assert normalized(g.subs(coordinates, simultaneous=True) - g) == 0
    left = list(map(evaluate, fixed_eigenvectors(first)))
    right = list(map(evaluate, fixed_eigenvectors(second)))
    empty_count = 0
    right_s = sp.Symbol("right_s")
    for (f1, g1), (f2, g2) in product(left, right):
        equations = [
            FIELD.to_sympy(f1) + FIELD.to_sympy(g1)*s,
            FIELD.to_sympy(f2) + FIELD.to_sympy(g2)*right_s,
            (s*right_s)**3 - scale_cubed,
        ]
        if a:
            equations.append(s)
        # The remaining two charts at coordinated ends are (zero,infinity)
        # and (infinity,zero). Cubing the gluing includes all three phases.
        if gb_empty(equations, (s,right_s)) and (f1 or g2) and (g1 or f2):
            empty_count += 1
    return empty_count


def critical_polynomial():
    """Eliminate the critical locus in each of the three plane charts."""
    gradients = [sp.diff(pencil, variable) for variable in (x, y, z)]
    critical = sp.Poly(1, s, domain=FIELD)
    for chart in (x, y, z):
        affine = [equation.subs(chart, 1) for equation in gradients]
        variables = [variable for variable in (x, y, z) if variable != chart] + [s]
        basis = sp.groebner(affine, *variables, domain=FIELD)
        base = [sp.Poly(value, s, domain=FIELD) for value in basis
                if value.free_symbols <= {s}]
        assert gb_empty([*affine,f.subs(chart,1),g.subs(chart,1)],variables)
        assert len(base) == 1
        critical = critical.lcm(base[0])
        infinity_gradients = [sp.diff(g, v).subs(chart, 1) for v in (x, y, z)]
        assert gb_empty(infinity_gradients, variables[:-1])
    return critical.sqf_part().monic()


def determinant(matrix):
    """Gaussian elimination over an exact field, including K or K(s)."""
    entries = [list(row) for row in matrix]
    size = len(entries)
    value = one
    for column in range(size):
        pivot = next((row for row in range(column, size) if entries[row][column]), None)
        if pivot is None:
            return FIELD.zero
        if pivot != column:
            entries[pivot], entries[column] = entries[column], entries[pivot]
            value = -value
        diagonal = entries[column][column]
        value *= diagonal
        for row in range(column + 1, size):
            factor = entries[row][column] / diagonal
            for j in range(column + 1, size):
                entries[row][j] -= factor * entries[column][j]
    return value


def marked_nodes():
    """Fixed points of the fibrewise translation and their two tangent directions."""
    eigenvectors = fixed_eigenvectors(B)
    records = []
    for index, point in enumerate(eigenvectors):
        fp, gp = evaluate(point)
        assert gp
        parameter = -fp / gp
        gradients = [sp.diff(pencil, variable) for variable in (x, y, z)]
        values = {var: FIELD.to_sympy(value) for var, value in
                  zip((x, y, z, s), (*point, parameter), strict=True)}
        assert all(not FIELD.from_sympy(gradient.subs(values)) for gradient in gradients)
        # Other eigenvectors give homogeneous tangent lifts in the x=1 chart.
        tangents = {}
        for j, vector in enumerate(eigenvectors):
            if j != index:
                tangents[(j-index) % 3] = tuple(v - vector[0]*u for v, u in zip(vector, point))
        hessian = sp.hessian(pencil, (y, z)).subs(values)
        assert FIELD.from_sympy(hessian.det())
        records.append((parameter, point, tangents))
    assert len({record[0] for record in records}) == 3
    return records


def evaluation_determinants(records, jet_weight):
    points = [point for _, point, _ in records]
    constants = determinant(points)
    values_and_jets = []
    for parameter, point, tangents in records:
        # The node is critical for the base map, so no base derivative enters.
        for vector in (point, tangents[jet_weight]):
            values_and_jets.append((*vector, *(parameter*a for a in vector)))
    return bool(constants), bool(determinant(values_and_jets))


def quadratic_evaluation(records, jet_weight):
    pairs = tuple(combinations_with_replacement(range(3),2))
    points = [tuple(point[i]*point[j] for i,j in pairs) for _,point,_ in records]
    reduced_full_rank = any(determinant([[row[i] for i in columns] for row in points])
                            for columns in combinations(range(6),3))
    jets = []
    for _,point,tangents in records:
        tangent = tangents[jet_weight]
        jets.append(tuple(point[i]*tangent[j]+tangent[i]*point[j] for i,j in pairs))
    return bool(reduced_full_rank),bool(determinant(points+jets))


def action_checks():
    cover_classes = {}
    for a,b in product(range(3),repeat=2):
        if (a,b) == (0,0):
            continue
        points = fixed_eigenvectors(P**a * B**b)
        evaluations = list(map(evaluate,points))
        fixed_points_on_surface = sum(
            (int(not fp)+int(not gp)) if a else int(bool(fp or gp))
            for fp,gp in evaluations
        )
        assert fixed_points_on_surface == 3
        cover_classes[f"{a}{b}"] = fixed_points_on_surface
    commutator_first = (P*B*P.inv()*B.inv()).applyfunc(normalized)
    commutator_second = (P.inv()*B.inv()*P*B).applyfunc(normalized)
    assert commutator_first == commutator_second == zeta*sp.eye(3)
    return cover_classes


def multiplication_witnesses(records, jet_weight):
    """The linear map O(-3)⊗U -> O(-2)^3 in the eigenline basis."""
    parameters = [parameter for parameter,_,_ in records]
    pairs = []
    for section_index in range(3):
        # The value condition at i=section_index and the derivative condition
        # where j-i=jet_weight are the two independent zeros of its entry.
        omitted = (section_index+jet_weight) % 3
        assert omitted not in (section_index,(section_index-jet_weight)%3)
        pairs.append((-parameters[omitted],one))
    return {
        "degree_of_each_diagonal": [1 for _ in pairs],
        "nonzero_constant_entries": sum(bool(constant) for constant,_ in pairs),
        "nonzero_linear_entries": sum(bool(linear) for _,linear in pairs),
    }


def analyze():
    fixed = {f"{a}{b}": element_certificate(a, b)
             for a, b in product(range(3), repeat=2) if (a, b) != (0, 0)}
    surface_fixed = action_checks()
    critical = critical_polynomial()
    assert all(powers[0] % 3 == 0 for powers,_ in critical.terms())
    cubed_critical = sp.Poly(sum(value*s**(powers[0]//3)
                                 for powers,value in critical.terms()),s,domain=FIELD)
    reciprocal = sp.Poly(sum(value * scale_cubed**powers[0] * s**(2-powers[0])
                             for powers,value in cubed_critical.terms()),s,domain=FIELD)
    common = cubed_critical.gcd(reciprocal)
    records = marked_nodes()
    evaluations = {str(k): list(evaluation_determinants(records, k)) for k in (1, 2)}
    quadratic = {str(k): list(quadratic_evaluation(records,k)) for k in (1,2)}
    assert set(fixed.values()) == {9}
    assert all(all(check) for check in quadratic.values())
    assert critical.degree() == 6 and critical.eval(0) != 0 and common.degree() == 0
    return {"fixed_eigenline_pairs_empty": fixed,
            "surface_fixed_points":surface_fixed,
            "critical_polynomial": str(critical.as_expr()),
            "critical_base_points_each": critical.degree(),
            "common_critical_base_points": common.degree(),
            "marked_node_parameters_cubed": str(FIELD.to_sympy(records[0][0]**3)),
            "evaluation_nonsingular": evaluations,
            "quadratic_evaluation_full_rank": quadratic,
            "yukawa_quotient_multiplication": multiplication_witnesses(records,1)}


if __name__ == "__main__":
    import json
    print(json.dumps(analyze(), indent=2, allow_nan=False))
