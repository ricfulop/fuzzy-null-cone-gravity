"""Transfer scan of the published product proxy and its forward limit."""
import cmath
import math

import numpy as np
from scipy.special import gammaln, rgamma

from amplitudes import SECTORS, invariants, parketaylor, rule, tree_kernel, contract, yms


def beam_spinors(energy, q, r):
    # Solve momentum conservation for the positive-rapidity light-cone component.
    central = -(q+r)
    m = np.linalg.norm(central)
    total = 2*energy-m
    q2,r2 = q@q,r@r
    b=total*total+q2-r2
    plus=(b+math.sqrt(b*b-4*total*total*q2))/(2*total)
    minus=q2/plus
    vectors=[(2*energy,0,0j),(0,2*energy,0j),
             (-plus,-minus,-complex(*q)),(-m,-m,-complex(*central)),
             (-(total-plus),-(total-minus),-complex(*r))]
    l,t=[],[]
    for a,b,c in vectors:
        if abs(a)>=abs(b):
            z=cmath.sqrt(a)
            l.append((z,c/z))
            t.append((z,c.conjugate()/z))
        else:
            z=cmath.sqrt(b)
            l.append((c.conjugate()/z,z))
            t.append((c/z,z))
    return l,t


def v_regge(x,t):
    arg = gammaln(x-t)+gammaln(x+1-t)-gammaln(x)-gammaln(x+1)
    g = rgamma(1-t)
    return np.exp(arg)*(np.cos(np.pi*t)*np.exp(gammaln(1+t))*g+1j*np.pi*t*g*g)


def scan():
    results=[]
    energies=np.array([30.,60.,120.,240.,480.])
    u,w=np.asarray(rule(64),dtype=float).T
    for factor in (0.04,0.12,0.3,0.65,1.,1.35):
        dims=np.asarray([[0.55,0.15],[-0.35,0.5]])*factor
        traces={}
        transfers=[]
        residuals=[]
        for energy in energies:
            l,t=beam_spinors(energy,*dims)
            s=invariants(l,t)
            t1,t2=-s[0][2].real,-s[1][4].real
            proxy=w@(v_regge(s[2][3].real/u,t1/u)*v_regge(s[3][4].real/u,t2/u))
            residuals.append(max(abs(sum(a[i]*b[j] for a,b in zip(l,t))) for i in range(2) for j in range(2)))
            transfers.append([t1,t2])
            for parity,sp in zip((False,True),(l,t)):
                for sec in SECTORS:
                    if sec=="hhhhh":
                        al=ar=parketaylor(sp,((0,4,4),))
                    else:
                        al=parketaylor(sp,((0,1,4),) if sec=="hhh_gg" else ((0,1,3),(0,4,1)))
                        ar=(yms(l,t,0,2,(1,4,3),parity) if sec=="hh_g_psipsi" else
                            parketaylor(sp,((0,1,2),(0,4,2))))
                    m=contract(tree_kernel(s),al,ar)
                    traces.setdefault(f"{sec}/{parity}",[]).append([abs(m),abs(m*proxy)])
        fits={name:np.polyfit(np.log(4*energies**2),np.log(vals),1)[0].tolist()
              for name,vals in traces.items()}
        results.append({"factor":factor,"s":(4*energies**2).tolist(),"scaled_transfers":transfers,
                        "magnitudes":traces,"tree_proxy_slopes":fits,"max_abs_momentum":max(residuals)})
    return results
