"""Exact local jets and compact-curve tests for independently reconstructed G05."""
import json
import random
from itertools import combinations, product
from pathlib import Path

import sympy as sp

from core import discriminant

u, v, n, b, c, s = sp.symbols("u0 v0 n m1 m2 s")
h_names = ("z","a0","a2","a3","a4","a5")
prime = 32003


def members():
    obj = json.loads((Path(__file__).parent/"inputs/pinned_members.json").read_text())
    # Inputs are only the displayed coefficient polynomials, parsed from a pinned commit.
    named = {str(var):var for var in (u,v,n,b,c)}
    parsed = {key:{a:sp.sympify(f, locals=named) for a,f in row.items()}
              for key,row in obj.items()}
    rng = random.Random(20201204)
    basis = [(u*u-v*v)*n, (u*u+v*v)*b, (u*u+v*v)*c, u*v*b, u*v*c]
    new = {name:sum(rng.randint(-4,4)*monomial for monomial in basis)
           for name in ("z","a2","a3","a4","a5")}
    new["a0"] = -sum(new[a] for a in ("a2","a3","a4","a5"))
    new["R"] = (n*n+2*b*b+4*c*c+b*c)**2 + b*c*(3*n*n+2*b*b-3*c*c+2*b*c)
    tuned = parsed["paper_special"].copy()
    tuned["z"] = sp.expand(tuned["a4"]+3*tuned["a3"]+5*tuned["a2"]+tuned["a5"])
    for fixed in (u,v):
        on_boundary = {fixed:0}
        assert sp.cancel(tuned["z"].subs(on_boundary)/tuned["a5"].subs(on_boundary)).is_number
    return parsed | {"seed_20201204":new,"boundary_tuned":tuned}


def order(poly, variables):
    return min(sum(monomial) for monomial, coefficient in sp.Poly(poly, *variables).terms()
               if coefficient != 0)


def jets(row):
    a = sp.symbols("z a0 a2 a3 a4 a5")
    delta_model = discriminant(*a)
    assert sp.expand(sum(row[name] for name in h_names[1:])) == 0
    beta = {u:v,v:u,n:n,b:-b,c:-c}
    assert all(sp.expand(row[name].xreplace(beta)+row[name])==0 for name in h_names)
    assert sp.expand(row["R"].xreplace(beta)-row["R"])==0
    assert row["R"].subs({n:1,b:0,c:0})==1
    results = []
    for sign in (1,-1):
        d = sp.Symbol("d")
        variables = (d,b,c)
        point = {u:sign,v:1,n:1,b:0,c:0}
        lin = {name:sum(term*sp.diff(row[name],var).subs(point)
                        for var,term in zip((u,b,c),variables)) for name in h_names}
        assert all(f != 0 for f in lin.values())
        orders = [order(poly.xreplace(dict(zip(a,lin.values()))).expand(),variables)
                  for poly in delta_model]
        assert orders == [4,6,12]
        h2 = lin["a4"]*lin["a3"] + lin["a5"]*(lin["a3"]+lin["a0"])
        eliminate = next(var for var in variables if lin["z"].coeff(var)!=0)
        two = [var for var in variables if var!=eliminate]
        tangent = sp.Poly(h2.subs(eliminate,sp.solve(lin["z"],eliminate)[0]), *two)
        cross = tangent.coeff_monomial(two[0]*two[1])
        det = cross**2-4*tangent.coeff_monomial(two[0]**2)*tangent.coeff_monomial(two[1]**2)
        assert det != 0
        results.append({"u_over_v":sign,"orders":orders,"higgs_discriminant":str(det)})
    # Fixed points: u/v=±1, n=s=0, four distinct roots of R on its fixed line.
    fixed_quartic = row["R"].subs({n:0,c:1})
    assert sp.Poly(fixed_quartic,b).degree()==4 and sp.discriminant(fixed_quartic,b)
    for sign in (1,-1):
        fixed_values = {name:row[name].subs({u:sign,v:1,n:0,c:1}) for name in h_names}
        assert sp.resultant(fixed_values["z"],fixed_quartic,b) != 0
        delta_at_fixed = delta_model[2].xreplace(dict(zip(a,fixed_values.values())))
        assert sp.resultant(delta_at_fixed,fixed_quartic,b) != 0
    return results


def higgs(row):
    return sp.expand(row["a4"]*row["a3"] + row["a5"]*(row["a3"]+row["a0"]))


def no_vertical_component(row):
    """A vertical component would project onto the z-line in P2 and force z|h."""
    full_z = sp.expand(row["z"])
    span = sp.Matrix([[full_z.coeff(q).coeff(u,i).coeff(v,2-i) for i in range(3)]
                      for q in (n,b,c)])
    # A horizontal curve of L-degree 2 is a full P1 above a constant point
    # of dP2. Its image in P2 must annihilate all three z coefficients.
    kernel = span.T.nullspace()
    assert len(kernel)<=1
    if kernel:
        assert higgs(row).subs(dict(zip((n,b,c),kernel[0])),simultaneous=True).expand()!=0
    for p1_fixed in (u,v):
        t = v if p1_fixed==u else u
        z = full_z.subs(p1_fixed,1)
        h = higgs(row).subs(p1_fixed,1)
        coefficients = [z.coeff(q) for q in (n,b,c)]
        assert sp.degree(sp.gcd_list(coefficients),t)==0
        for q,k in zip((n,b,c),coefficients):
            others = [p for p in (n,b,c) if p!=q]
            remainder = sp.Poly(sp.cancel(k**2*h.subs(q,-(z-k*q)/k)), *others)
            polys = [sp.Poly(value,t) for value in remainder.coeffs()]
            # Saturate by k: any root supported on k belongs to another line chart.
            common = sp.gcd_list([p.as_expr() for p in polys])
            while sp.degree(common,t)>0:
                shared=sp.gcd(common,k)
                if sp.degree(shared,t)==0:
                    break
                common=sp.div(common,shared,t)[0]
            assert sp.degree(common,t)==0


def compact_checks(row, field, *, split_ten=False):
    """Check the whole compact variety through six charts over one good prime."""
    from sage.all__sagemath_singular import GF, PolynomialRing
    for p1_fixed, p2_fixed in product((u,v),(n,b,c)):
        fixed = {p1_fixed:1,p2_fixed:1}
        var = tuple(t for t in (u,v,n,b,c,s) if t not in fixed)
        ring = PolynomialRing(GF(field), tuple(map(str,var)), order="degrevlex")
        def convert(expr):
            return ring(str(sp.expand(expr.subs(fixed))))

        def singular_ideal(equations):
            jacobian = [[expr.diff(t) for t in var] for expr in equations]
            minors = [sp.Matrix([[row[j] for j in columns] for row in jacobian]).det()
                      for columns in combinations(range(len(var)),len(equations))]
            return ring.ideal([convert(expr) for expr in equations+minors])

        equations = [s**2-row["R"], row["z"]]
        assert singular_ideal(equations).groebner_basis()[0]==1
        for name, test in (("10",row["a5"]),("5bar41",row["a4"]+row["a2"]+row["a0"]),
                           ("Higgs",higgs(row))):
            if split_ten and name=="10":
                continue
            gb = singular_ideal(equations+[test]).groebner_basis()
            if name=="Higgs" and p2_fixed==n:
                p1_coord = next(t for t in (u,v) if t!=p1_fixed)
                expected = ring.ideal([convert(term) for term in (p1_coord**2-1,b,c,s**2-1)])
                assert ring.ideal(gb) == expected
            else:
                assert gb[0]==1


def published_chart():
    """1908.01913 Eq. (7.5), on Z14=1 (Z0=z), before the branched lift."""
    w, r, z, a2, a3, a4, a5 = sp.symbols("w r z a2 a3 a4 a5")
    a420=-a3-a5
    branch = ((a5*r+a4)**2+4*a5*a420
              +(-2*a5*r**3-2*a4*r**2+(6*a5-4*a420)*r-(2*a4+4*a2-4*a5))*z
              +(r**4-6*r**2-8*r-3)*z**2)
    equation = w**2-branch
    base_ideal = {item:0 for item in (w,z,a2,a3,a4,a5)}
    assert equation.subs(base_ideal)==0
    assert all(equation.diff(var).subs(base_ideal)==0 for var in (*base_ideal,r))
    return True


def geometry():
    data = {}
    for name, row in members().items():
        data[name] = jets(row)
        no_vertical_component(row)
        compact_checks(row, prime, split_ten=name=="boundary_tuned")
    return {"members":data, "fixed_base_points":8, "skew_base_points_cover":4,
            "skew_base_points_quotient":2, "good_prime_for_compact_tests":prime,
            "blowup_discrepancy":sum((2,3,1,1,1))-1-6,
            "published_double_cover_chart_remains_singular":published_chart(),
            "higgs_arithmetic_genera":[25,13], "higgs_normalization_genera":[21,11],
            "other_curve_cover_arithmetic_genera":[7,7]}
