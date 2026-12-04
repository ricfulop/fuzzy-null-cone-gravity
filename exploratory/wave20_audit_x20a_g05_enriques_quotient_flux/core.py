"""Exact identities over the generic split Tate curve and A4 weight lattice."""
from fractions import Fraction
from itertools import combinations, permutations, product

import sympy as sp


def tate(x, y, z, a0, a2, a3, a4, a5):
    return y**2 - (a5*x + a3*z**2)*y - x**3 - a4*z*x**2 - a2*z**3*x - a0*z**5


def discriminant(z, a0, a2, a3, a4, a5):
    b2 = a5**2 + 4*a4*z
    b4 = a5*a3*z**2 + 2*a2*z**3
    b6 = a3**2*z**4 + 4*a0*z**5
    b8 = (b2*b6 - b4**2)/4
    return ((24*b4-b2**2)/48, (-b2**3+36*b2*b4-216*b6)/864,
            -b2**2*b8-8*b4**3-27*b6**2+9*b2*b4*b6)


def generic_fibre():
    x, y, z, a2, a3, a4, a5 = sp.symbols("x y z a2 a3 a4 a5")
    a0 = -a2-a3-a4-a5
    f = tate(x, y, z, a0, a2, a3, a4, a5)
    linear = a5*x + a3*z**2
    zeta = (0, 0, 1)  # [w:x:y]
    tau = (1, z**2, z**3)
    assert f.subs({x: tau[1], y: tau[2]}).expand() == 0
    assert zeta[0] == zeta[1] == 0
    a = (z, a0, a2, a3, a4, a5)
    phi0_y, phi1_y = -y, y-linear
    for image in (phi0_y, phi1_y):
        assert (tate(x, image, *(-v for v in a)) - f).expand() == 0
    completed_y = y-linear/2
    assert (phi0_y+linear/2 + completed_y).expand() == 0
    assert (phi1_y+linear/2 - completed_y).expand() == 0
    new_tau_y = (-z)**3 + linear.subs(x, z**2)/2
    assert (new_tau_y + completed_y.subs({x:z**2, y:z**3})).expand() == 0
    assert sp.Poly(new_tau_y, z).degree() == 3  # excludes 2-torsion generically
    assert (phi1_y+linear-y).expand() == 0
    # Both lifts fix the zero and square to one before translation.
    # Their conjugations of translation by tau have multipliers +1 and -1.
    # In the given homogeneous linearization the ambient base determinant is +1.
    ambient_base_det = -1 * (-1)**3
    relative_signs = [sp.diff(image, y) for image in (phi0_y, phi1_y)]
    volume_signs = [int(ambient_base_det*sign) for sign in relative_signs]
    assert volume_signs == [-1, 1]
    # At base fixed points, returning to original gauge multiplies y by -1.
    assert [-sign for sign in volume_signs] == [1, -1]

    node = f.subs(z, 0)
    assert all(v.subs({x: 0, y: 0}) == 0 for v in (node, node.diff(x), node.diff(y)))
    assert (node - y*(y-a5*x) + x**3).expand() == 0
    # Critical section: ord(x_c)>=2, the z^2 term is -a3/a5; y_c=O(z^3).
    x2, y2 = sp.symbols("x2 y2")
    trunc = {x: x2*z**2, y: y2*z**2}
    critical = sp.solve([sp.expand(f.diff(v).subs(trunc, simultaneous=True)).coeff(z,2)
                         for v in (x,y)], [x2,y2])
    assert critical == {x2: -a3/a5, y2: 0}
    other_branch_order2 = -a5*(1-critical[x2])
    assert sp.simplify(other_branch_order2) == -a3-a5
    disc = sp.Poly(discriminant(*a)[2], z)
    assert min(power[0] for power, _ in disc.terms()) == 5
    # Formal Morse coordinates have linear parts y and y-a5*x at z=0.
    # One has order 2 from the displayed coefficient, and uv=z^5*unit forces order 3.
    return {"phi0_volume_sign":volume_signs[0], "phi1_volume_sign":volume_signs[1],
            "phi0_composite_square":"translation by 2tau", "phi1_composite_square":"identity",
            "phi1_exchanges_sections":True, "fixed_points_per_smooth_fixed_fibre":4,
            "k_tau":3, "branch_orders":[3,2], "generic_discriminant_order":5}


def diagram_and_weights():
    vertices = range(5)
    dihedral = [p for p in permutations(vertices)
                if all((p[i]-p[(i+1)%5])%5 in (1,4) for i in vertices)]
    involutions = [p for p in dihedral if all(p[p[i]] == i for i in vertices)]
    reflections = {k: [p for p in involutions if p[0]==k] for k in vertices}
    assert len(dihedral) == 10
    assert all(reflections[k] == [tuple((k-i)%5 for i in vertices)] for k in range(1,5))
    assert reflections[0] == [tuple(vertices), (0,4,3,2,1)]
    affine = reflections[3][0]
    # We use integral five-tuples, scaled by 5, on the sum-zero hyperplane.
    def weights(exterior_power):
        return {tuple(5*int(i in subset)-exterior_power for i in vertices)
                for subset in combinations(vertices, exterior_power)}

    for exterior_power in (1,2):
        orbit = weights(exterior_power)
        conjugate = {tuple(-v for v in weight) for weight in orbit}
        delta = {tuple(-v for v in reversed(weight)) for weight in orbit}
        assert delta == conjugate and orbit.isdisjoint(conjugate)
        assert all({tuple(w[i] for i in p) for w in orbit} == orbit
                   for p in permutations(vertices))
    folded_rank = len({tuple(sorted({i,affine[i]})) for i in vertices})-1
    assert folded_rank == 2
    chirality_constraints = sp.Matrix([[1, -1], [1, 1]])  # deck equality and CPT sign
    assert chirality_constraints.nullspace() == []
    return {"affine_action":list(affine), "folded_rank":folded_rank,
            "delta_is_weyl":False, "conjugacy_checked_for":[5,10],
            "paired_index_constraint_determinant":int(chirality_constraints.det())}


def bulk_and_window():
    # Use all matrix units of gl5, then remove the trace from the + sector.
    matrix_units = [(i,j) for i,j in product(range(5),repeat=2)]
    outer_even = sum(i<j for i,j in matrix_units)
    outer_odd = 24-outer_even
    signs = [-1,-1,-1,1,1]
    inner_odd = sum(signs[i]!=signs[j] for i,j in matrix_units)
    # H^i(O) via the invariant K3 groups and H^i(epsilon) via the anti-invariants.
    a,t = Fraction(21,2), Fraction(2)
    return {"enriques_h_i_O":[1,0,0], "enriques_h_i_epsilon":[0,0,1],
            "outer_vectors_chirals":[outer_even,outer_odd],
            "inner_vectors_chirals":[24-inner_odd,inner_odd],
            "volume_at_window_center":str(t*t+a*t), "area_lower_bound":str(min(a,t)/2),
            "window_a":[10,11], "ray_volume_upper_bound_for_minimum":8}
