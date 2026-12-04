"""High-precision analytic moments of the two problematic x=1 J=999/1000 b3 entries."""
import json
from fractions import Fraction as Q
from pathlib import Path
from math import comb
import sys

import mpmath as mp
import numpy as np
import sympy as sp

from reproduce import P_MIN, P_MAX, independent_rows, read


def evaluate(j):
    mp.mp.dps=1000
    p=sp.Symbol('p')
    coeff=sp.Poly(p*(P_MAX-p)**4*sp.chebyshevt(8,2*p/P_MAX-1),p)
    w=[mp.mpf(int(r.p))/int(r.q) for r in reversed(coeff.all_coeffs())]
    a,b=(mp.mpf(r.numerator)/r.denominator for r in (P_MIN,P_MAX))
    nn=j-4
    plain=[(b**k-a**k)/k for k in range(1,2*nn+len(w)+4)]
    pole=[mp.atanh(b)-mp.atanh(a),mp.log((1-a*a)/(1-b*b))/2]
    for k in range(2,len(plain)):
        pole.append(pole[k-2]-plain[k-2])
    q0=mp.mpf(.0004)
    c=q0-1
    qk=mp.mpf(1)
    v=mp.mpf(0)
    at_q0=mp.mpf(0)
    for k in range(nn+1):
        cn=(-1)**k*comb(nn,k)*comb(nn+8+k,k)
        v+=cn*mp.fsum(wi*pole[2*k+i] for i,wi in enumerate(w))
        at_q0+=cn*qk
        qk*=q0
    ref=mp.quad(lambda p: mp.polyval(w[::-1],p)*p*p/(c*(c-p*p)),[a,b])
    return v+at_q0*ref


def audit(src,cache):
    states=np.load(cache/'states38_b300_j1000.npz')
    y=[list(map(Q,read(p)['y'])) for p in sorted((src/'certs').glob('outside_b300_j1000*.json'))]
    results=[]
    for j,kind in ((999,'sc'),(1000,'bl')):
        meta=states[f'{kind}_meta']
        ids=np.flatnonzero((meta[:,1]==j)&(meta[:,2]==1))
        assert len(ids)==1
        archived=np.array(states[f'{kind}_rows'][ids[0]])
        if kind=='bl':
            archived=archived[1]
        new=independent_rows(1,j)['opp']
        precise=evaluate(j)
        err=float(abs(precise-mp.mpf(archived[26])))
        new[26]=float(precise)
        residual=np.abs(new-archived)
        rhos=[]
        for sep in y:
            ya=np.abs([float(v) for v in sep])
            scale=ya@np.abs(archived)
            if scale:
                rhos.append(float((ya@residual)/scale))
        results.append(dict(j=j,precise=mp.nstr(precise,30),export=float(archived[26]),
                            abs_error=err,entry_rel=err/abs(archived[26]),pairing_error_upper_sampled=max(rhos)))
    return results


if __name__=='__main__':
    print(json.dumps(audit(*map(Path,sys.argv[1:])),indent=2,allow_nan=False))
