"""Integral class pushforwards for the published I x A blowup chamber."""

from functools import lru_cache

import sympy as s


def multiplication(left, right, cap):
    # A sparse base polynomial, with each base coordinate's allowed maximum power.
    out = {}
    for x,a in left.items():
        for y,b in right.items():
            m = tuple(i+j for i,j in zip(x,y))
            if all(i<=j for i,j in zip(m,cap)):
                out[m] = out.get(m,0)+a*b
    return {m:a for m,a in out.items() if a}


def push_power(poly, exceptional, centers):
    """Push a codim-two blowup with smooth transverse centers A, B."""
    A,B = centers
    coefficients = s.Poly(poly,exceptional)
    return s.expand(sum(c if k[0] == 0 else -c*A*B*sum(A**i*B**(k[0]-2-i)
                                  for i in range(k[0]-1))
                        for k,c in coefficients.terms() if k[0] != 1))


class IAProducts:
    """Fivefold intersections over P3 or (P1)^3 without computing a Gröbner basis."""

    def __init__(self, base, cap, K, W2, W3, alpha, beta):
        self.base = base
        self.cap = cap
        self.K,self.W2,self.W3 = K,W2,W3
        z,S0,S1,E1,F1,F2 = self.fibre = s.symbols("z S0 S1 E1 F1 F2")
        U = z-S0-S1
        u,v,w = U,z+beta-S0,z+alpha-S1-E1-F2
        self.D = dict(zip("u v w s0 s1 e0 e1 f0 f1 f2".split(),
                           (u,v,w,S0,S1-F1,W2-E1,E1,W3-F1-F2,F1,F2)))
        self.cy = s.expand(sum(self.D.values())+K-W2-W3)
        from tops import coefficient_rows, top
        self.c = {name:k*K+a*alpha+b*beta-top("I")[1][name]*W2-top("A")[1][name]*W3
                  for name,(k,a,b,_) in coefficient_rows("IA").items()}
        self.shioda = (S1-F1-S0-K+E1/2+2*F1/3+F2/3,
                       U-S0-K-self.c["c1"]+2*F1/3+F2/3)
        self.centers = ((E1,(W2,z+alpha-S1-F2)), (F2,(W3-F1,z+alpha-S1)),
                        (F1,(W3,S1)), (S1,(z,z+alpha)), (S0,(z,z+beta)))
        self.alpha,self.beta = alpha,beta

    @lru_cache(None)
    def fiber_integral(self,powers):
        monomial = s.prod(v**p for v,p in zip(self.fibre,powers))
        z = self.fibre[0]
        for exceptional,centers in self.centers:
            if monomial.has(exceptional):
                monomial = push_power(monomial,exceptional,centers)
        coeffs = s.Poly(monomial,z)
        result = s.expand(sum(c*sum((-self.alpha)**i*(-self.beta)**(k[0]-2-i)
                                      for i in range(k[0]-1))
                              for k,c in coeffs.terms() if k[0] >= 2))
        return s.Poly(result,*self.base).as_dict()

    @lru_cache(None)
    def integrate_monomial(self,powers):
        base_degrees, fibre_degrees = powers[:len(self.base)],powers[len(self.base):]
        needed = tuple(a-b for a,b in zip(self.cap,base_degrees))
        if min(needed) < 0:
            return 0
        return self.fiber_integral(fibre_degrees).get(needed,0)

    def integrate(self,expr):
        return sum(c*self.integrate_monomial(powers)
                   for powers,c in s.Poly(expr,*self.base,*self.fibre).terms() if c)

    def cells(self):
        D,c = self.D,self.c
        e0,f0,cy = D["e0"],D["f0"],self.cy
        t4 = f0*((c["b1"]+c["b2"])*(c["c1"]+D["v"])-c["c1"]*c["b2"])
        return {"Q": e0*(f0+D["f2"])*cy, "D1*": e0*D["s1"]*c["c2"],
                "T2": f0*D["u"]*c["c1"], "T4*": t4,
                "S3": D["s0"]*c["b2"]*c["c1"], "S5*": D["u"]*c["c1"]*c["c2"]}
