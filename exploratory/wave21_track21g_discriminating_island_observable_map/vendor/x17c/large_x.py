"""An interval-arithmetic continuum bound above the last mass node."""
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

from flint import arb, fmpq, ctx
import sympy as sp

from reproduce import FAMILIES, LAM, PI_LOW, P_MIN, P_MAX, read, v_polynomials


def as_arb(v):
    r=Q(v)
    return arb(fmpq(r.numerator,r.denominator))


def upper(v):
    m,e=v.upper().man_exp()
    return Q(int(m))*Q(2)**int(e)


def interval(lo,hi):
    return as_arb((lo+hi)/2)+arb(0,as_arb((hi-lo)/2))


def norm_bounds(cert, X, splits):
    v_polynomials(list(map(Q,cert['y'])))
    w=sp.Symbol('w',real=True)
    cut=interval(Q(0),1/X)
    # Store h/x and Lh/x². Avoid power-basis interval cancellation by evaluating
    # the factored p endpoint zeros and combining derivatives with 2nd-order jets.
    from flint import arb_series
    u0=as_arb(2*P_MIN/P_MAX-1)
    y=list(map(Q,cert['y']))
    cheb_polys=[sp.Poly(sum(y[9*k+j]*sp.chebyshevt(j,w) for j in range(9)),w) for k in range(4)]
    factors=[]
    for pol0,k in zip(cheb_polys,(2,2,2,4)):
        stripped=pol0.exquo(sp.Poly((w-(2*P_MIN/P_MAX-1))**k,w))
        factors.append((k,list(map(as_arb,stripped.all_coeffs()))))
    half=(P_MAX-P_MIN)/(2*splits)
    int_h={f:arb(0) for f in FAMILIES}
    int_op={f:arb(0) for f in FAMILIES}
    for i in range(splits):
        mid=P_MIN+(2*i+1)*half
        z=interval(mid-half,mid+half)
        jet=arb_series([z,arb(1)],prec=3)
        t=jet*as_arb(2/P_MAX)-1
        damp=(as_arb(P_MAX)-jet)**4
        combo=[]
        for power,coeff in factors:
            a=0*t
            for c in coeff:
                a=a*t+c
            combo.append(a*(t-u0)**power*damp)
        p2=jet**2
        r=p2*cut
        den=1-r
        B,F,G,M=combo
        jets=((B/den-F*cut+G*cut**2)/4,
              (B*den**2+F*cut+G*cut**2/den)/(4*den**4),
              M*(2-r)/(4*p2*den**2))
        po=(arb(0),16*cut/(1-z*z*cut),4/(z*z*(1-z*z*cut)))
        measure=as_arb(8*half*mid)
        for name,series,potential in zip(FAMILIES,jets,po):
            op=((1-z*z*cut)*2*series[2]+(1-3*z*z*cut)*series[1]/z)/4-potential*series[0]
            int_h[name]+=abs(series[0])*measure
            int_op[name]+=abs(op)**2*measure
    return int_h,int_op


def bound(cert,X,splits=512):
    ctx.prec=128
    a,b=norm_bounds(cert,X,splits)
    # Split at A=ceil(beta sqrt(x)), so (A+1)^2 <= (beta+1)^2 x.
    # Choosing beta affects the proof bound only. The underlying rows are all continuum.
    H=sum(upper(z) for z in a.values())
    D=sum(upper((2*z.upper()).sqrt()) for z in b.values())
    U,beta=min(((beta+1)**2*H+D/beta,beta) for beta in range(1,301))
    bounds={f'p{k}':2*U/(PI_LOW*LAM*(k-2)*X**(k-2)) for k in (3,4)}
    return dict(split_beta=beta, **{key:dict(upper=float(v),rational=str(v)) for key,v in bounds.items()})


if __name__=='__main__':
    source=Path(sys.argv[1])
    X=Q(62710)
    certs=source/'certs'
    report={str(i):bound(read(certs/f'outside_b300_j1000_ray{i:02}.json'),X) for i in (0,6,12,18)}
    print(json.dumps(dict(X=int(X),continuum_support_upper=report),indent=2,allow_nan=False))
