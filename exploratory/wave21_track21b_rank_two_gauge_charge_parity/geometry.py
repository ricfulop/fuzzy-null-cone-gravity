"""Residual resultants and base-effectivity controls at equality."""

import sympy as s

from selection import COLOR, WEAK
from tops import top, NAMES, coefficient_rows

COEFFS = dict(zip(NAMES,s.symbols(" ".join(NAMES))))
OTHER = s.Symbol("w_other")


def residuals(model):
    """Restrict to one stack, restore other stack tuning, remove its common factors."""
    weak,color = model[:-1],model[-1]
    result = {}
    for prefix, polys, other in (("D",WEAK[weak],color),("T",COLOR[color],weak)):
        for i,formula in enumerate(polys,1):
            substitution = {x:x*OTHER**top(other)[1][key] for key,x in COEFFS.items()}
            poly = s.Poly(s.sympify(formula,locals=COEFFS).subs(substitution),OTHER)
            p = min(k[0] for k,_ in poly.terms())
            result[f"{prefix}{i}"] = s.expand(poly.as_expr()/OTHER**p)
    return result


def canonical_splits():
    """The common constant quadratic in the original C04 basis (X19A §2)."""
    d1,d2,d3,d5,d6,d7,d9,d10,r1,r2,z,w = s.symbols("d1 d2 d3 d5 d6 d7 d9 d10 r1 r2 z w3")
    const_poly = d1*(z-r1)*(z-r2)
    sections = (d5*w*z*z+d6*z+d7, d6*z+d7)
    factors = [[section.subs(z,ri) for ri in (r1,r2)] for section in sections]
    for section,fs,degree in zip(sections,factors,(2,1)):
        assert s.expand(s.resultant(const_poly,section,z)-d1**degree*s.prod(fs)) == 0
    return {"D3/e1": list(map(str,factors[0])), "T5/f2": list(map(str,factors[1])),
            "unit_coefficients": list(map(str,(d1,d2,d3,d5,d9,d10)))}


def base_rows(model, K, W2, W3, alpha, beta):
    positions = range(len(K))
    return {name:tuple(K[i]+a*alpha[i]+b*beta[i]
                       -top(model[:-1])[1][name]*W2[i]-top(model[-1])[1][name]*W3[i]
                       for i in positions)
            for name,(_,a,b,_) in coefficient_rows(model).items()}


def compact_base_examples():
    """Explicit effective class rows on (P1)^3 at J=a+b+c; no flux claimed."""
    from tops import heights
    examples = [
        ("IA",(0,-s.Rational(1,2)),(2,1,1),(1,2,1),(1,1,2),(0,0,0)),
        ("IIIA",(0,-s.Rational(1,2)),(2,1,1),(1,2,1),(0,1,-1),(-1,-1,0)),
        ("IIIB",(0,-s.Rational(1,2)),(1,1,2),(1,2,1),(-1,1,0),(-1,-1,-1)),
        ("IIIB",(-s.Rational(1,2),s.Rational(1,2)),(1,1,2),(1,2,1),(-1,0,0),(-1,-2,-1)),
    ]
    result = {}
    for model,(a,b),W2,W3,alpha,beta in examples:
        K = (2,2,2)
        rows = base_rows(model,K,W2,W3,alpha,beta)
        assert all(min(v)>=0 for v in rows.values())
        assert sum(W2)==sum(W3)
        values = (2*sum(K),2*sum(alpha),2*sum(beta),2*sum(W2))
        b11,b12,b22 = (sum(x*y for x,y in zip(h,values)) for h in heights(model))
        assert a*a*b11+2*a*b*b12+b*b*b22 == s.Rational(5,6)*values[-1]
        result[model + "/" + ",".join(map(str,(a,b)))] = {"W2":W2,"W3":W3,"alpha":alpha,"beta":beta,"K":K,
                         "coefficient_multidegrees":rows}
    return result


def canonical_singlets():
    """Saturate the off-stack singlet equations by the two stack variables."""
    b0,b1,b2,c1,c2,d0,d1,d2 = COEFFS.values()
    W2,W3 = s.symbols("w2 w3")
    equations = {
        "S2": (d0*c2**2+b0**2*c1-b0*b1*c2, d1*b0*c2-b0**2*b2-c2**2*d2),
        "S4": (d0*b2*c1-b0*b2**2-c1**2*d2, d1*c1**2-b1*b2*c1+b2**2*c2),
        "S6": (d0*c1**3*c2**2+b0**2*c1**4-b0*b1*c1**3*c2-c2**3*(b2**2*c2-b1*b2*c1+c1**2*d1),
               d2*c1**4*c2**2+(b0*c1**2+c2*(-b1*c1+b2*c2))*
               (b0*b2*c1**2+c2*(-b1*b2*c1+b2**2*c2+c1**2*d1))),
    }
    replacement = {x:x*W2**top("I")[1][name]*W3**top("A")[1][name] for name,x in COEFFS.items()}
    result = {}
    for name,pair in equations.items():
        saturated = []
        for expr in pair:
            p = s.Poly(s.expand(expr.xreplace(replacement)),W2,W3)
            a,b = [min(row[i] for row,_ in p.terms()) for i in range(2)]
            saturated.append(s.expand(p.as_expr()/W2**a/W3**b))
        assert not (saturated[0].free_symbols & {W2,W3,b1,d1}) if name=="S4" else True
        result[name] = list(map(str,saturated))
    return result


def canonical_s6_transversality():
    eq = canonical_singlets()
    const = {COEFFS[name]: 1 for name in ("b0","b2","c1","c2","d0")}
    const[COEFFS["d2"]] = -2
    const.update({s.Symbol("w2"):1,s.Symbol("w3"):1})
    b1,d1 = COEFFS["b1"],COEFFS["d1"]
    residual = s.Matrix([s.sympify(expr).subs(const) for expr in eq["S6"]])
    point = {b1:1,d1:1}
    jac = residual.jacobian((b1,d1)).subs(point)
    assert list(residual.subs(point)) == [0,0] and jac.det() != 0
    return {"residual":list(residual.subs(point)), "determinant":jac.det()}


def check_class_curves(model,name,example,assignment):
    """Intersect necessary curve classes with J on the marked product base."""
    a,b,c = basis = s.symbols("a b c")
    def divisor(degrees):
        return sum(i*x for i,x in zip(degrees,basis))
    def intersection(*args):
        return s.Poly(s.prod(args),*basis).coeff_monomial(a*b*c)
    W2,W3 = (divisor(example[key]) for key in ("W2","W3"))
    coefficients = {key:divisor(v) for key,v in example["coefficient_multidegrees"].items()}
    equations = residuals(model)
    singlets = {"S1": ("b0","c2"), "S3": ("b2","c1"), "S5": ("c1","c2")}
    J = a+b+c
    out = {}
    for key,value in assignment.items():
        state = value[0] if key in ("Hu","Hd") else value[0][0]
        raw = state.rstrip("*")
        if raw == "Q":
            degree = intersection(W2,W3,J)
        elif raw.startswith("S"):
            degree = intersection(*(coefficients[x] for x in singlets[raw]),J)
        else:
            support = W2 if raw.startswith("D") else W3
            other = W3 if raw.startswith("D") else W2
            terms = s.Poly(equations[raw],*COEFFS.values(),OTHER).monoms()
            term_degrees = {sum(i*x for i,x in zip(row,(*coefficients.values(),other))) for row in terms}
            assert len(term_degrees)==1, (model,name,raw,term_degrees)
            degree = intersection(support,term_degrees.pop(),J)
        assert degree>0,(model,name,state)
        out[key]=degree
    return out
