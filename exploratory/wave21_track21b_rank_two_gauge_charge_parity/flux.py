"""Class intersection screen on rank-one P3 bases, using the published I x A phase."""
from itertools import combinations_with_replacement

import sympy as s

from tops import coefficient_rows


class IAChow:
    """Relative Chow computation from Lin–Weigand (5.6) and Table 5.2."""

    def __init__(self, w, alpha, beta):
        h,U,s0,s1,e1,f1,f2 = self.variables = s.symbols("h U s0 s1 e1 f1 f2")
        e0,f0 = w*h-e1, w*h-f1-f2
        u,v,ww = U, U+s1+f1+beta*h, U+s0-e1-f2+alpha*h
        self.h = h
        self.D = dict(zip("u v w s0 s1 e0 e1 f0 f1 f2".split(),
                          (u,v,ww,s0,s1,e0,e1,f0,f1,f2)))
        pairs = "u:v u:w w:s0 v:s1 s0:s1 e0:w e1:s0 e1:u f0:w f0:s1 f1:s0 f1:v f2:s0 f2:s1 f2:u f0:e1"
        relations = [s.prod(self.D[x] for x in pair.split(":")) for pair in pairs.split()]
        support = [h**3*e1, h**3*f1, h**3*f2, h**2*e1*f1, h**2*e1*f2]
        self.ring = s.groebner([h**4,*relations,*support], *self.variables, order="grevlex", domain=s.QQ)
        self.norm = self.reduce(h**3*v*ww)
        assert self.norm != 0
        self.cy = self.reduce(sum(self.D.values()) + (4-2*w)*h)
        self.c = {key: (4*k+alpha*a+beta*b+w*c) for key,(k,a,b,c) in coefficient_rows("IA").items()}
        self.w = w
        self.shioda = (
            s1-s0-4*h+e1/2+2*f1/3+f2/3,
            U-s0-(4+self.c["c1"])*h+2*f1/3+f2/3,
        )

    def reduce(self,expr):
        return self.ring.reduce(s.expand(expr))[1]

    def integrate(self,expr):
        ratio = s.cancel(self.reduce(expr)/self.norm)
        assert not ratio.free_symbols
        return ratio

    def quadratic_basis(self):
        polys = combinations_with_replacement(self.variables,2)
        return sorted({self.reduce(a*b) for a,b in polys}-{0}, key=str)


def ia_three_flux(chow):
    """Solve the three-dimensional published flux subspace on an explicit base."""
    h,ch, w = chow.h,chow.c,chow.w
    D = chow.D
    omega1, omega2 = chow.shioda
    s3 = ch["c1"]*ch["b2"]*h**2*D["s0"]
    gamma = chow.reduce(ch["c1"]*ch["b2"]*h**2*chow.cy-s3)
    g = (chow.reduce(omega1*h*chow.cy),chow.reduce(omega2*h*chow.cy),gamma)
    q = chow.reduce(D["e0"]*(D["f0"]+D["f2"])*chow.cy)
    matrices = {
        "gauging1": [chow.integrate(f*omega1*h) for f in g],
        "gauging2": [chow.integrate(f*omega2*h) for f in g],
    }
    source = (omega1*h,omega2*h,ch["c1"]*ch["b2"]*h**2)
    q_factor = D["e0"]*(D["f0"]+D["f2"])
    matrices["Q"] = [chow.integrate(q*f) for f in source]
    matrices["Q"][2] -= chow.integrate(q_factor*s3)
    # The coordinate components in Tables 3.1 and 4.1 have the displayed conjugations.
    surfaces = {
        "D1*": D["e0"]*D["s1"]*ch["c2"]*h,
        "T2": D["f0"]*D["u"]*ch["c1"]*h,
        "S5*": D["u"]*ch["c1"]*ch["c2"]*h**2,
    }
    for name,poly in surfaces.items():
        matrices[name] = [chow.integrate(poly*f) for f in source]
        # For gamma, this pair needs the intersection inside Y, not ambient product.
        # (7.18) gives T2 and D1 is disjoint at a generic point of the S3 locus.
        matrices[name][2] = None
    matrices["D1*"][2] = 0
    matrices["T2"][2] = ch["c1"]*ch["b2"]*w
    # Cross-check gamma sign/normalization and non-Abelian gauge transversality.
    assert matrices["gauging1"][2] == -ch["c1"]*ch["b2"]
    assert matrices["gauging2"][2] == -2*ch["c1"]*ch["b2"]
    target = s.Matrix([0,0,3])
    m = s.Matrix([matrices[n] for n in ("gauging1","gauging2","Q")])
    coefficients = tuple(m.inv()*target)
    return {"base_coefficients": ch, "pairing_rows": matrices, "coefficients": coefficients,
            "D1_star_index": sum(x*y for x,y in zip(coefficients,matrices["D1*"])),
            "T2_index": sum(x*y for x,y in zip(coefficients,matrices["T2"]))}


def ia_ambient_constraints(chow):
    """Pair a spanning set of integral ambient products with necessary index cycles."""
    h,c,D,cy = chow.h,chow.c,chow.D,chow.cy
    omega1,omega2 = chow.shioda
    f0,e0 = D["f0"],D["e0"]
    # On F0, the T4 binomial c1*v + b2*f1*u*s1 vanishes over the resultant.
    # Subtract the entire residual F0 surface over c1=b2=0, with multiplicity one.
    t4 = f0*h*((c["b1"]+c["b2"])*(c["c1"]*h+D["v"])-c["c1"]*c["b2"]*h)
    curves = {
        "Q": e0*(f0+D["f2"])*cy, "D1*": e0*D["s1"]*c["c2"]*h,
        "T2": f0*D["u"]*c["c1"]*h,
        "T4_component": t4, "S3": D["s0"]*c["b2"]*c["c1"]*h**2,
        "S5*": D["u"]*c["c1"]*c["c2"]*h**2,
    }
    degrees = {"Q": chow.w**2, "D1*": chow.w*c["c2"], "T2": chow.w*c["c1"],
               "T4_component": chow.w*(c["b1"]+c["b2"]),
               "S3": c["b2"]*c["c1"], "S5*": c["c1"]*c["c2"]}
    curve_charges = {k: tuple(chow.integrate(pol*omega*h)/degrees[k] for omega in chow.shioda)
                     for k,pol in curves.items()}
    assert curve_charges == {
        "Q": (s.Rational(1,6), -s.Rational(1,3)),
        "D1*": (-s.Rational(1,2), 1), "T2": (-s.Rational(1,3),-s.Rational(4,3)),
        "T4_component": (-s.Rational(2,3),-s.Rational(2,3)), "S3": (1,2), "S5*": (0,-2),
    }, curve_charges
    product_cycles = {k: cy*pol for k,pol in {
        "transversality_hh": h*h, "transversality_zero": h*D["s0"],
        "Cartan_e1": h*D["e1"], "Cartan_f1": h*D["f1"], "Cartan_f2": h*D["f2"],
        "gauging1": h*omega1, "gauging2": h*omega2,
    }.items()}
    tests = {**product_cycles, **curves}
    basis = list(combinations_with_replacement(chow.variables,2))
    pairings = s.Matrix([[chow.integrate(cycle*a*b) for a,b in basis] for cycle in tests.values()])
    target = s.Matrix([0]*len(product_cycles)+[3,3,-3,3,0,3])
    kernel = pairings.T.nullspace()
    obstructions = [{"weights": {name:w for name,w in zip(tests,vec) if w},
                     "target_evaluation": (vec.T*target)[0]} for vec in kernel if (vec.T*target)[0]]
    result = {"charges": curve_charges, "matrix_rank": pairings.rank(),
              "augmented_rank": pairings.row_join(target).rank(), "ambient_generators": [str(a*b) for a,b in basis],
              "rows": dict(zip(tests,pairings.tolist())), "target": dict(zip(tests,target)),
              "obstructions": obstructions}
    if not obstructions:
        solution,parameters = pairings.gauss_jordan_solve(target)
        solution = solution.subs(dict.fromkeys(parameters,0))
        assert pairings*solution == target
        result["one_rational_solution"] = {str(a*b):v for (a,b),v in zip(basis,solution) if v}
    return result


def product_flux(W2=(2,1,1), W3=(1,2,1), alpha=(1,1,2), beta=(0,0,0)):
    return product_lattice((1,1,1),W2,W3,alpha,beta)


def product_lattice(cap,W2,W3,alpha,beta):
    """Exact necessity screen over an independent-stack base with effective coefficients."""
    from sympy.matrices.normalforms import hermite_normal_form
    from blowups import IAProducts
    base = s.symbols("a b c")[:len(cap)]
    K = sum((v+1)*x for x,v in zip(base,cap))
    J = sum(base)
    classes = [sum(i*x for i,x in zip(values,base)) for values in (W2,W3,alpha,beta)]
    chow = IAProducts(base,cap,K,*classes)
    D = chow.D
    tests = {str(i*j):i*j*chow.cy for i,j in combinations_with_replacement(base,2)
             if i != j or cap[base.index(i)] >= 2}
    for name,gen in zip(("S0","E1","F1","F2","w1","w2"),
                        (D["s0"],D["e1"],D["f1"],D["f2"],*chow.shioda)):
        tests.update({name+"*"+str(i):gen*i*chow.cy for i in base})
    zero_rows = len(tests)
    tests.update(chow.cells())
    basis = list(combinations_with_replacement((*chow.base,*chow.fibre),2))
    integrate_top = chow.integrate
    height_pairing = [(integrate_top(chow.cy*x*y*J**2))
                      for x,y in combinations_with_replacement(chow.shioda,2)]
    assert -height_pairing[2]/4 == s.Rational(5,6)*integrate_top(chow.W2*J**2*chow.D["v"]*chow.D["w"])
    mat = s.Matrix([[integrate_top(cycle*x*y) for x,y in basis] for cycle in tests.values()])
    target = s.Matrix([0]*zero_rows+[3,3,-3,3,0,3])
    # Clearing denominators row-by-row preserves the integer solution set.
    scaled = mat.copy()
    for i in range(mat.rows):
        scale = s.ilcm(*(z.q for z in mat.row(i)),1)
        scaled[i,:] = scale*mat.row(i)
        target[i] *= scale
    assert all(z.q == 1 for z in scaled)
    scaled = scaled.applyfunc(int)
    hnf = hermite_normal_form(scaled)
    augmented = hermite_normal_form(scaled.row_join(target))
    result = {"height_matrix_J_squared": [-x for x in height_pairing], "W2": str(chow.W2),
              "W3": str(chow.W3), "K": str(K),
              "coefficient_classes": {k:str(v) for k,v in chow.c.items()},
              "matrix_rank": hnf.cols, "augmented_rank": augmented.cols,
              "integer_image_contains_partial_target": hnf == augmented,
              "row_order": list(tests), "basis": [str(x*y) for x,y in basis], "target": list(target),
              "matrix": scaled.tolist(), "hermite": hnf.tolist(), "hermite_augmented": augmented.tolist()}
    from sympy.polys.matrices import DomainMatrix
    from sympy.polys.matrices.normalforms import smith_normal_decomp
    diagonal,left,right = (x.to_Matrix() for x in smith_normal_decomp(DomainMatrix.from_Matrix(scaled)))
    assert left*scaled*right == diagonal
    transformed = left*target
    failures = [(i,diagonal[i,i],v) for i,v in enumerate(transformed)
                if (v % diagonal[i,i] if diagonal[i,i] else v)]
    if failures:
        i,divisor,value = failures[0]
        modulus = abs(divisor)
        weights = [x % modulus if modulus else x for x in left.row(i)]
        separator = s.Matrix(1,len(weights),weights)
        if modulus:
            assert all(x % modulus == 0 for x in separator*scaled)
            assert (separator*target)[0] % modulus
        else:
            assert separator*scaled == s.zeros(1,scaled.cols)
            assert (separator*target)[0]
        result["integral_separator"] = {"modulus":modulus, "target_value":(separator*target)[0],
                                        "weights":{k:v for k,v in zip(tests,weights) if v}}
    else:
        coords = s.zeros(scaled.cols,1)
        for i in range(hnf.cols):
            coords[i] = transformed[i]/diagonal[i,i]
        flux = right*coords
        assert scaled*flux == target and all(val.q == 1 for val in flux)
        result["integral_flux"] = {str(x*y):val for (x,y),val in zip(basis,flux) if val}
    return result
