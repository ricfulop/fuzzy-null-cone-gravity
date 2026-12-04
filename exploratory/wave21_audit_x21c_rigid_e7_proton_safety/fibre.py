"""Local toric charts of the Appendix B resolution, with independent f3,g5."""
from itertools import combinations
import sympy as sp

CENTERS = (
    ("x", "y", "s"), ("y", "e1"), ("x", "e2"), ("y", "e3"),
    ("e2", "e3"), ("e2", "e4"), ("e4", "e5"),
)
VARS = sp.symbols("x y s f g e1 e2 e3 e4 e5 e6 e7")
X, Y, S, F, G, *_ = VARS
BY_NAME = {str(v): v for v in VARS}


def charts():
    cones = {frozenset(("x", "y", "s"))}
    equation = Y**2 - X**3 - S**3 * F * X - S**5 * G
    base = S
    for i, center in enumerate(CENTERS, 1):
        exception = "e" + str(i)
        e = BY_NAME[exception]
        substitutes = {BY_NAME[k]: BY_NAME[k]*e for k in center}
        equation = sp.expand(equation.subs(substitutes, simultaneous=True))
        multiplicity = min(term.as_powers_dict().get(e, 0) for term in sp.Add.make_args(equation))
        assert multiplicity == len(center) - 1
        equation = sp.expand(equation / e**multiplicity)
        base = sp.expand(base.subs(substitutes, simultaneous=True))
        for cone in tuple(cones):
            if set(center) <= cone:
                cones.remove(cone)
                cones.update((cone - {k}) | {exception} for k in center)
    return equation, base, sorted(tuple(sorted(cone)) for cone in cones)


def point_fibre():
    equation, base, cones = charts()
    strata, jacobian, residual = set(), {}, {}
    for cone in cones:
        coords = [BY_NAME[k] for k in cone]
        invert = {v: 1 for v in VARS if v not in (*coords, F, G)}
        eq = equation.subs(invert)
        s = base.subs(invert)
        point = eq.subs({F: 0, G: 0})
        remaining = sp.cancel(point / BY_NAME["e4"].subs(invert))
        if S in coords:
            residual[",".join(cone)] = str(remaining.subs(S, 0))
        for k in range(1, 4):
            for subset in combinations(coords, k):
                zero = dict.fromkeys(subset, 0)
                if point.subs(zero) == s.subs(zero) == 0:
                    strata.add(tuple(map(str, subset)))
        ideal = [eq, *[eq.diff(v) for v in (*coords, F, G)], s, F, G]
        jacobian[",".join(cone)] = str(sp.groebner(ideal, *coords, F, G).polys[0].as_expr())
    components = sorted(c for c in strata if not any(set(b) < set(c) for b in strata))
    surface_cones = [set(c) for c in cones if "e4" in c]
    rays = {k:sp.eye(3)[:,i] for i,k in enumerate(("x","y","s"))}
    for i, center in enumerate(CENTERS, 1):
        rays[f"e{i}"] = sum((rays[k] for k in center),sp.zeros(3,1))
    degrees = {}
    for left,right in combinations(surface_cones,2):
        shared = sorted(left & right)
        if len(shared)!=2:
            continue
        outside = sorted(left ^ right)
        matrix = sp.Matrix.hstack(*(rays[k] for k in shared))
        coeffs = matrix.gauss_jordan_solve(-rays[outside[0]]-rays[outside[1]])[0]
        degrees[",".join(shared)] = coeffs[shared.index("e4")]
    assert len(degrees)==len(surface_cones)
    local_c2 = len(surface_cones)+sum(degrees.values())
    return {
        "proper_transform": str(equation), "base_equation": str(base),
        "charts": [list(c) for c in cones], "coordinate_components": [list(c) for c in components],
        "jacobian_first_polynomial": jacobian, "affine_curve_equations": residual,
        "point_surface_topological_euler":len(surface_cones),
        "point_surface_normal_boundary_degrees":degrees, "point_surface_c2_local":local_c2,
    }


if __name__ == "__main__":
    import pprint
    pprint.pprint(point_fibre())
