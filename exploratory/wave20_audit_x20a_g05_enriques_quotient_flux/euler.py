"""Chow-ring computation using blow-up Segre moments and adjunction."""
from fractions import Fraction
from functools import cache

from sympy import QQ
from sympy.polys.rings import ring


def pushforward():
    r, h, ell, c2, c3, s, *exceptional = ring("H,L,c2,c3,S,E1,E2,E3,E4,E5", QQ)
    degrees = (1,1,2,3,1,1,1,1,1,1)

    def weight(monomial):
        return sum(order*degree for order,degree in zip(monomial,degrees))

    def trim(poly):
        return r.from_dict({key:value for key,value in poly.items() if weight(key)<=5})

    def invert(linear):
        return sum((-linear)**k for k in range(6))

    @cache
    def complete(k, roots):
        if k==0:
            return r.one
        if not roots:
            return r.zero
        first,*others = roots
        return sum(first**i * complete(k-i,tuple(others)) for i in range(k+1))

    def push(poly, variable, moment):
        idx = r.gens.index(variable)
        result = r.zero
        for monomial,value in poly.items():
            exponent = monomial[idx]
            coefficient = r.term_new(monomial[:idx]+(0,)+monomial[idx+1:],value)
            result += coefficient * moment(exponent)
        return result

    def each_sequence(length):
        centres = (("x","y","s"),("y","e1"),("x","e2"),("y","e3"),("x","y"))
        classes = {"x":h+2*ell, "y":h+3*ell,"s":s}
        c_total = trim((1+ell+c2+c3)*(1+h)*(1+h+2*ell)*(1+h+3*ell))
        y = 3*h+6*ell
        history = []
        for index,(center, e) in enumerate(zip(centres[:length],exceptional),1):
            old = tuple(classes[name] for name in center)
            history.append((e,old))
            y -= (len(center)-1)*e
            c_total = trim(c_total*(1+e))
            for name, root in zip(center,old):
                classes[name] -= e
                c_total = trim(trim(c_total*(1+root-e))*invert(root))
            classes[f"e{index}"] = e
        integrand = r.from_dict({k:v for k,v in trim(trim(c_total*y)*invert(y)).items()
                                 if weight(k)==5})
        for e, roots in reversed(history):
            codim = len(roots)
            product = r.one
            for root in roots:
                product *= root
            def blowup_moment(k):
                if k==0:
                    return r.one
                if k<codim:
                    return r.zero
                return (-1)**(codim-1)*product*complete(k-codim,roots)
            integrand = push(integrand,e,blowup_moment)
        return push(integrand,h,lambda k: complete(k-2,(-2*ell,-3*ell)) if k>=2 else r.zero)

    smooth, su5, restricted = (each_sequence(length) for length in (0,4,5))
    assert smooth == 360*ell**3+12*ell*c2
    assert restricted == 144*ell**3 - 264*s*ell**2 + 162*s**2*ell - 30*s**3 + 12*ell*c2
    # Evaluate c1^3 and c1 c2 separately.
    monomial_integrals = {(3,0):12, (1,1):24}
    def on_base(poly):
        value = 0
        for exp, coeff in poly.items():
            h_exp,l_exp,c2_exp,c3_exp,s_exp,*e_exp = exp
            assert not (h_exp or c3_exp or any(e_exp))
            value += coeff*monomial_integrals[(l_exp+s_exp,c2_exp)]
        return int(value)
    chi_cover=on_base(restricted)
    fixed=32
    orbifold=Fraction(chi_cover+3*fixed,2)
    return {"chern_number_cover":chi_cover,"smooth_weierstrass_control":on_base(smooth),
            "su5_only_control":on_base(su5),"ordinary_quotient_candidate":(chi_cover+fixed)//2,
            "stringy_quotient_candidate":int(orbifold),"zero_flux_D3_candidate":int(orbifold/24)}
