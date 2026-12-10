"""Independent fixed-tension Laurent and smeared spectral probes."""
from decimal import Decimal as D
from fractions import Fraction as Q
from math import comb, factorial

import numpy as np

from amplitudes import SECTORS, builders, contract, invariants, kernel
from kinematics import convert, momentum, points


def multiply(a,b):
    out=[Q(0)]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b):
            out[i+j] += v*w
    return out


def jacobi_projection(n, j):
    """Exact projection onto d^J_44 for the declared elastic residue."""
    k=j-4
    p=[Q(1,factorial(n-1)*factorial(n))]
    for a in range(1,n):
        p=multiply(p,[a*a,-2*a*n,n*n])
    result=Q(0)
    for m in range(k+1):
        weight=(-1)**m*comb(k,m)*comb(k+8,m)
        for exponent, coeff in enumerate(p):
            i=exponent+m
            h=8+k-m
            result += coeff*Q(weight*factorial(i)*factorial(h),factorial(i+h+1))
    return (2*j+1)*result


def thresholds(seed):
    for l,t,_,_ in points(seed+3,5,128):
        s = invariants(l,t)
        base = s[0][1]
        if all(abs(s[i][j]/base) < Q(19,20) for i in range(5) for j in range(i) if (i,j)!=(1,0)):
            break
    else:
        raise ValueError("No bounded transfer ratios at the selected seed")
    dl=convert(l)
    result=[]
    for n in range(1,6):
        weights=[jacobi_projection(n,j) for j in range(4,2*n+7)]
        samples={}
        for shift in (Q(1,10**5),Q(1,10**7)):
            evaluated=[]
            u=Q(7,5)
            for sign in (-1,1):
                x = n*u+sign*shift
                scaled_t=[(v[0]*x/base,v[1]) for v in t]
                assert not any(momentum(l,scaled_t))
                dt=convert(scaled_t)
                rows=kernel(dl,dt,terms=124,fixed=D("1.4"))
                vals={}
                for sec in SECTORS:
                    left,right=builders(dl,dt,sec)
                    vals[sec]=contract(rows,left,right)
                evaluated.append(vals)
            e=D(shift.numerator)/D(shift.denominator)
            samples[str(shift)]={sec:{
                "simple":str(e*(evaluated[1][sec]-evaluated[0][sec])/2),
                "double":str(e*e*(evaluated[1][sec]+evaluated[0][sec])/2),
            } for sec in SECTORS}
        spectral=[]
        for u in (D("1.001"),D("1.4"),D("2.499")):
            integral=sum(D(str(w))*D("0.75")*(-1/(1-D(str(x))**2)).exp()
                         for x,w in zip(*np.polynomial.legendre.leggauss(64)))
            density=(-1/(1-((u-D("1.75"))/D("0.75"))**2)).exp()/integral
            spectral.append({"s":str(n*u),"rho_over_n":str(density/n)})
        result.append({"level":n,"projected_J4_up":[str(p) for p in weights],
                       "min_active":float(min(weights[:2*n-1])),
                       "fixed_tension_u":1.4,"laurent":samples,"smeared_density_jacobian":spectral})
    return result
