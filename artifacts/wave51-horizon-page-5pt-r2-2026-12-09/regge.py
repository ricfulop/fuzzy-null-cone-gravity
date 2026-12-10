"""Fixed-transfer, Lorentzian double-Regge benchmark with central production."""
import cmath
import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import gamma

from amplitudes import rule


def lorentzian_kinematics(s,t1,t2):
    beam=math.sqrt(s)
    # Convention p^2 = p^+ p^- - |p_perp|^2. The central momentum has zero rapidity.
    cosine=-.7
    def q_sq(k):
        x=-t1*(beam-k+t2/beam)/beam
        y=-t2*(beam-k+t1/beam)/beam
        return x,y
    def balance(k):
        x,y=q_sq(k)
        return k*k-x-y-2*cosine*math.sqrt(x*y)
    k=brentq(balance,0,2*math.sqrt(-t1-t2))
    x,y=q_sq(k)
    p1=np.array([beam-k+t2/beam,-t1/beam,math.sqrt(x),0.])
    p2=np.array([-t2/beam,beam-k+t1/beam,cosine*math.sqrt(y),math.sqrt(1-cosine*cosine)*math.sqrt(y)])
    central=np.r_[k,k,-(p1[2:]+p2[2:])]
    sq=lambda p: p[0]*p[1]-p[2:]@p[2:]
    a,b=np.array([beam,0.,0.,0.]),np.array([0.,beam,0.,0.])
    closure=max(abs(p1+p2+central-a-b))
    defect=max(abs(sq(p1)),abs(sq(p2)),abs(sq(central)),abs(sq(a-p1)-t1),abs(sq(b-p2)-t2))
    return sq(p1+central),sq(p2+central),float(closure),float(defect)


def fixed_tension(s,s1,s2,t1,t2,tension):
    """Eq. (5.3) of 0806.0181, leading small central transverse mass."""
    def coeff(x,delta):
        return (x+delta)*gamma(-1-x)*gamma(-delta)/(gamma(2+x)*gamma(1+delta))
    def branch(t,v,subenergy):
        x,delta=t/tension,(v-t)/tension
        return (cmath.log(-1j*s/tension)*(2+2*x)+cmath.log(-1j*subenergy/tension)*(2*delta))
    t,d=t1/tension,(t2-t1)/tension
    return (cmath.exp(branch(t1,t2,s2))*coeff(t,d)+
            cmath.exp(branch(t2,t1,s1))*coeff(t+d,-d))


def run():
    rows=[]
    for t1,t2 in [(-.075,-.05),(-.015,-.01),(-.003,-.002),(-.0006,-.0004),(-.00012,-.00008)]:
        sample=[]
        for s in (1e5,1e6,1e7,1e8,1e9):
            s1,s2,closure,defect=lorentzian_kinematics(s,t1,t2)
            values=[]
            for count in (48,96):
                values.append(sum(float(w)*fixed_tension(s,s1,s2,t1,t2,float(a)) for a,w in rule(count)))
            sample.append({"s":s,"s1":s1,"s2":s2,"kappa":s1*s2/s,"closure":closure,"on_shell_error":defect,
                           "abs_amplitude":abs(values[-1]),"quadrature_relative":abs(values[0]/values[1]-1)})
        slopes=[math.log(b["abs_amplitude"]/a["abs_amplitude"])/math.log(b["s"]/a["s"])
                for a,b in zip(sample,sample[1:])]
        rows.append({"t":[t1,t2],"alpha":slopes[-1],"local_slopes":slopes,"sample":sample,
                     "spectral_endpoint_alpha":2+(t1+t2)/2.5})
    return {"process":"four tachyons and one dilaton, leading small transverse mass term",
            "source":"https://arxiv.org/abs/0806.0181","rows":rows}
