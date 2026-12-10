"""Extended proper-time tail and interacting-HDE local/early stress grid."""
import json

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

from spectrum import tower


def extended():
    mp.mp.dps=130
    l=tower(3203)[0][1:]
    rows=[]
    for tau in map(mp.mpf,(".05",".08")):
        vals=[mp.mpf(a)*mp.exp(-2*mp.pi*tau*k) for k,a in enumerate(l)]
        for n in (600,800,1000,1200,1400,1600):
            v=vals[:2*n+1]
            total=mp.fsum(v)
            rows.append(dict(tau2=float(tau),n=n,sum=mp.nstr(total,45),
                             log_tail=float(mp.log10(abs(v[-1]))),
                             cancellation_dex=float(mp.log10(max(map(abs,v))/abs(total)))))
    return rows


def interacting():
    # Q > 0 transfers energy from DE to matter.
    om,orr=.3153,9.2e-5
    ode=1-om-orr
    rows=[]
    dropped=0
    for c in np.linspace(.4,2,41):
        for beta in np.linspace(-.45,.45,91):
            def rhs(x,y):
                E2a3=max(y[0]+y[1]+orr*np.exp(-x),1e-15)
                omega=np.clip(y[1]/E2a3,0,1)
                w_geom=-(1+2*np.sqrt(omega)/c)/3
                return [3*beta*y[1],-3*w_geom*y[1]]

            def physical_matter(x,y):
                return y[0]

            physical_matter.terminal=True
            # w0, wa of the effective independently conserved component.
            g=-(1+2*np.sqrt(ode)/c)/3
            hp=-(3+orr+3*(g-beta)*ode)/2
            ode_prime=ode*(-3*(1+g)-2*hp)
            gp=-ode_prime/(3*c*np.sqrt(ode))
            w0=g-beta
            wa=-gp+3*beta*(g-beta)
            if not (w0>-1 and wa<0):
                continue
            t=-np.log1p(np.array([1090.,1e9]))
            sol=solve_ivp(rhs,(0,t[-1]),[om,ode],t_eval=t,rtol=2e-8,atol=1e-12,events=physical_matter)
            if not sol.success or len(sol.t)!=2 or np.min(sol.y)<=0:
                dropped+=1
                continue
            rad=orr*np.exp(-t)
            E2=sol.y.sum(axis=0)+rad
            physical=sol.y[1]/E2
            residual=(E2-om-rad)/E2
            rows.append([float(c),float(beta),float(w0),float(wa),*map(float,physical),*map(float,residual)])
    return dict(grid_size=41*91,quadrant_positive_components=len(rows),
                quadrant_nonphysical=dropped,
                quadrant_passing_physical_fraction_2pct=sum(max(r[4:6])<=.02 for r in rows),
                quadrant_passing_conserved_reference_fraction_2pct=sum(max(map(abs,r[6:8]))<=.02 for r in rows),
                examples=sorted(rows,key=lambda r:r[3])[:8],
                near_desy5=min(rows,key=lambda r:(r[2]+.752)**2+(r[3]+.86)**2) if rows else None)


if __name__=="__main__":
    print(json.dumps(dict(extended_schwinger=extended(),interacting=interacting()),allow_nan=False))
