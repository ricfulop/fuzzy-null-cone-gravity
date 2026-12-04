"""Independent DGV/D'Hoker–Kaidi keyhole integration and finite-scheme diagnostics."""
from fractions import Fraction as F
from math import factorial, pi, log

import numpy as np
from scipy.special import gamma, kv, roots_legendre, zeta

Z3,Z5,Z7=map(zeta,(3.,5.,7.))
A4=F(2,14175)-F(1,9450)+F(1,4050)


def sigma(n,s):
    return sum(d**s for d in range(1,n+1) if n%d==0)


def eas(s,x,t):
    y=pi*t
    # DGV equation (3.24), both ±n combined.
    val=2*zeta(2*s)*t**s/pi**s
    val+=2*gamma(s-.5)*zeta(2*s-1)*t**(1-s)/(gamma(s)*pi**(s-.5))
    for n in range(1,9):
        val+=8*np.sqrt(t)*n**(s-.5)*sigma(n,1-2*s)*kv(s-.5,2*n*y)*np.cos(2*n*pi*x)/factorial(s-1)
    return val


def partial_graph(x,t,corrected):
    y=pi*t
    center=2*y**4/14175+Z3*y/45+5*Z5/(12*y)-Z3**2/(4*y*y)+9*Z7/(16*y**3)
    first=y/45+1/3+11/(12*y)+(9/8-Z3/2)/y**2+9/(16*y**3)
    answer=center+2*first*np.exp(-2*y)*np.cos(2*pi*x)
    if corrected:
        # arXiv:1902.04180 eqs. (5.24) and (5.26), q^2, q^2 qbar, and all diagonal terms.
        second=y/40+31/16+385/(128*y)+(1033/512-9*Z3/16)/y**2+1161/(2048*y**3)
        answer+=2*second*np.exp(-4*y)*np.cos(4*pi*x)
        answer-=9/(8*y*y)*np.exp(-6*y)*np.cos(2*pi*x)
        answer-=sum(sigma(n,-3)**2*np.exp(-4*n*y) for n in range(1,9))/(2*y*y)
    return answer


def integrate(order,cutoff,corrected):
    g,w=roots_legendre(order)
    x=g[:,None]/2
    low=np.sqrt(1-x*x)
    p5=float(A4)*pi**4
    p2=2*pi*Z3/45
    p0=5*Z5/(12*pi)
    log4=Z3**2/(4*pi*pi)
    minus2=Z7/(4*pi**3)
    log3=5*Z5/(4*pi*pi)
    primitive=np.array([.5,pi**2/180+Z3/pi,2*pi**3/2835+Z3/6,p5/6+p2/3+p0-minus2])
    result=-primitive
    omitted=0.
    relative=0.
    for lo,hi,cusp in ((low,1.,False),(np.ones_like(low),cutoff,True)):
        y=lo+(hi-lo)*(g+1)/2
        weights=w[:,None]*w[None,:]*(hi-lo)/4
        # Direct momentum/winding theta with evenness used only for n,m ≠ 0.
        theta=1+4*sum(np.exp(-pi*y*n*n) for n in range(1,7))
        theta+=4*sum(np.exp(-pi*y*(n*n+m*m))*np.cos(2*pi*x*n*m)
                     for n in range(1,7) for m in range(1,7))
        E2,E3,E4=[eas(s,x,y) for s in (2,3,4)]
        integrands=np.array([np.ones_like(y),E2,(5*E3+Z3)/3,
                             partial_graph(x,y,corrected)-E4/2+E2**2/2])
        integrands*=y*theta**6
        if cusp:
            integrands-=np.array([y,pi**2*y**3/45+Z3/pi,2*pi**3*y**4/567+Z3*y/3+log3/y,
                                  p5*y**5+p2*y**2+p0+log4/y+minus2/y**2])
        result+=(weights*integrands).sum(axis=(1,2))
        lower=partial_graph(x,y,False)
        delta=np.abs(partial_graph(x,y,True)-lower)
        omitted=max(omitted,float(np.max(delta)))
        relative=max(relative,float(np.max(delta/np.abs(lower))))
    return dict(values=dict(zip(('E00','E10','E01','E20'),(2*pi*result).tolist())),
                max_abs_known_omitted_graph_terms=omitted,max_rel_known_omitted_graph_terms=relative)


def audit():
    low=integrate(52,12.,False)
    next_terms=integrate(68,14.,True)
    tree=[2*Z3,float(zeta(5)),2*Z3**2,Z7/2]
    powers=(6,10,12,14)
    logs=[0,0,3*2*pi*.01*5*Z5/(4*pi*pi)/2**12,2*pi*.01*Z3**2/(4*pi*pi)/2**14]
    return dict(first_mode=low,known_extra_modes=next_terms,
                E20_delta=next_terms['values']['E20']-low['values']['E20'],
                A4=str(A4),tree_at_Ms=tree,tree_at_gap=[v/2**p for v,p in zip(tree,powers)],
                log_coeff_at_gap=logs,log_Ms2_over_E2=log(200**2))


if __name__=='__main__':
    import json
    print(json.dumps(audit(),indent=2,allow_nan=False))
