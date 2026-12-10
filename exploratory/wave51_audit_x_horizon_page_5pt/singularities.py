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


def massive_soft(seed):
    """At fixed tension, take the pole first and then soften the emitted graviton."""
    from amplitudes import bracket, four
    from kinematics import scaled,solve
    l,t,q,r=points(seed+1,4,3)[1]
    s_base=invariants(l,t)[0][1]
    qd,rd=convert([q,r])
    dl=convert(l)
    u=Q(7,5)
    result=[]
    for n in range(1,6):
        phase=[]
        for eps in (Q(1,10**5),Q(1,10**7)):
            radius=eps/10**4
            amps={}
            for shift in (-radius,radius):
                s0=n*u+shift
                tr=[(v[0]*s0/s_base,v[1]) for v in t]
                ll=l+[scaled(eps,q)]
                tt=solve(ll,tr+[r],(2,3))
                assert not any(momentum(ll,tt))
                xl,xt=convert(ll),convert(tt)
                rows=kernel(xl,xt,terms=144,fixed=D("1.4"))
                for sec in SECTORS:
                    al,ar=builders(xl,xt,sec,mode="grav" if sec==SECTORS[-1] else "default")
                    amps.setdefault(sec,[]).append(contract(rows,al,ar))
            x=n*u
            hard=convert([(v[0]*x/s_base,v[1]) for v in t])
            s=invariants(dl,hard)
            angle=-s[0][2]/s[0][1]
            residues=-n*n*angle*(1-angle)
            for k in range(1,n):
                residues *= (k-n*angle)**2
            residues *= D("1.4")/(factorial(n-1)*factorial(n))
            def sandwich(v):
                return sum(-bracket(v,dl[j])*bracket(hard[j],rd) for j in (0,1))
            massive_weinberg=sandwich(dl[2])*sandwich(dl[3])/(bracket(dl[2],qd)*bracket(dl[3],qd)*sandwich(qd))
            e=D(eps.numerator)/D(eps.denominator)
            d=D(radius.numerator)/D(radius.denominator)
            sector_rows={}
            for sec,(left,right) in amps.items():
                target=four(dl,hard,sec,False,mode="grav" if sec==SECTORS[-1] else "default",dressed=False)
                target*=massive_weinberg*residues
                obs=e**3*d*(right-left)/2
                ratio=obs/target
                sector_rows[sec]={"signed_ratio":str(ratio),"magnitude_error":float(abs(abs(ratio)-1))}
            phase.append({"soft":str(eps),"radius":str(radius),"channels":sector_rows})
        result.append({"n":n,"samples":phase})
    return result
