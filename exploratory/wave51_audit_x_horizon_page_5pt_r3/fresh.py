"""Fresh split-signature Ward, single-soft, collinear and ordered double-soft checks."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
from pathlib import Path
import random
import sys

from five_tree import (MP,M,P,U,V,A,D,PAIRS,SECTORS,UNIVERSE, adjacent,bracket,component,four,hard_disk,
                       invariant,numeric,pair_weights,quadrature,switched)
from ward import add,scale,vector_current

FORMS = ("fixed","smeared")
DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())["h2"]
NODES = 20


def solve(l,t,indices=(0,1)):
    a,b = indices
    t = list(t)
    p = [sum(l[k][0]*t[k][j] for k in range(len(l)) if k not in indices) for j in (0,1)]
    r = [sum(l[k][1]*t[k][j] for k in range(len(l)) if k not in indices) for j in (0,1)]
    det = bracket(l[a],l[b])
    t[a] = tuple((l[b][0]*y-l[b][1]*x)/det for x,y in zip(p,r))
    t[b] = tuple((l[a][1]*x-l[a][0]*y)/det for x,y in zip(p,r))
    return tuple(t)


def draw(rng):
    return tuple(Q(rng.choice([i for i in range(-21,22) if i]),31) for _ in (0,1))


def chart(rng,n):
    while True:
        l = tuple(draw(rng) for _ in range(n))
        if not all(bracket(a,b) for i,a in enumerate(l) for b in l[:i]):
            continue
        t = solve(l,tuple(draw(rng) for _ in range(n)))
        q,r = draw(rng),draw(rng)
        s = [abs(v) for i,row in enumerate(invariant(l,t)) for v in row[:i]]
        if min(s)>Q(1,250) and max(s)<Q(1,2) and all(bracket(q,a)*bracket(r,b) for a,b in zip(l,t)):
            return l,t,q,r


def double_chart(rng,opp):
    while True:
        a,b,eta,qm,rm,qp,rp = [draw(rng) for _ in range(7)]
        other = (a,b,scale(-1,add(a,b)))
        l,t = ((eta,)*3,other) if opp else (other,(eta,)*3)
        if (bracket(a,b)*bracket(qm,qp)*bracket(rm,rp) and
                all(bracket(q,x) for q in (qm,qp) for x in l) and
                all(bracket(r,x) for r in (rm,rp) for x in t)):
            return l,t,qm,rm,qp,rp


def sample_nodes():
    return [[(MP.one,MP.one)],quadrature(NODES)]


def disk_kernel(l,t,nodes,terms=105):
    inv = tuple(tuple(numeric(x) for x in row) for row in invariant(l,t))
    output = []
    for tensions in nodes:
        rows = []
        for lo,ro in PAIRS:
            ll,rr = switched(lo),switched(ro)
            values = [MP.zero]*4
            for T,weight in tensions:
                weights = weight*pair_weights(MP,inv,T,lo)
                a,b = hard_disk(MP,adjacent(inv,lo,T),terms)
                c,d = hard_disk(MP,adjacent(inv,ro,T),terms)
                for i,v in enumerate((a*c,a*d,b*c,b*d)):
                    values[i] += weights*v
            rows.extend(zip(values,(lo,lo,ll,ll),(ro,rr,ro,rr)))
        output.append(rows)
    return output


def amplitude(l,t,states,kernels):
    a,b = (component(l,t,states,j) for j in (0,1))
    return tuple(MP.fsum(k*numeric(a(o)*b(p)) for k,o,p in kernel) for kernel in kernels)


def rel(a,b,den=None):
    return float(abs(a-b)/(abs(b) if den is None else abs(den)))


def quadratic(y,h):
    a,b,c = y
    return 3*a-3*b+c,(-5*a+8*b-3*c)/(2*h)


def linear(y,h):
    a,b = y
    return (4*a-b)/3,(b-a)/(3*h)


def wards(l,t):
    out = {}
    for name,states in SECTORS.items():
        details = {"ward_diffeo":[],"ward_u1":[]}
        for side in (0,1):
            ordered = {pair[side] for pair in PAIRS}
            ordered.update(switched(o) for o in tuple(ordered))
            flavour = tuple(s[side] for s in states)
            original = vector_current(l,t,flavour)
            exact = component(l,t,states,side)
            factors = {original(o)/exact(o) for o in ordered}
            if len(factors)!=1 or 0 in factors:
                raise ArithmeticError("Current phase or normalization depends on color order")
            for i,s in enumerate(states):
                check = "ward_diffeo" if s in (M,P) else "ward_u1" if s in (U,V) and side==0 else None
                if check:
                    gauge = vector_current(l,t,flavour,insertion=i)
                    details[check].extend(float(abs(gauge(o)/original(o))) for o in ordered)
        out[name] = {check:[max(values)]*2 for check,values in details.items() if values}
    return out


def soft(l,t,q,r,nodes):
    eps = Q(1,10**11)
    scans = []
    for step in (1,2,3,10**8):
        ll = l+(scale(step*eps,q),)
        tt = solve(ll,t+(r,))
        scans.append((ll,tt,disk_kernel(ll,tt,nodes)))
    lead,weights = Q(0),[]
    for i in (2,3):
        ax,bx = (bracket(l[j],l[i])/bracket(l[j],q) for j in (0,1))
        c = -bracket(r,t[i])/bracket(q,l[i])
        lead += c*ax*bx
        weights.append(c*(ax+bx)/2)
    out = {}
    for key,states in SECTORS.items():
        hard = states[:-1]
        amp = four(l,t,hard,nodes)
        values = [amplitude(ll,tt,states,ker) for ll,tt,ker in scans[:3]]
        sub = [MP.zero,MP.zero]
        step = Q(1,10**10)
        for i,w in zip((2,3),weights):
            results = []
            for sign in (-1,1):
                qsq = list(t)
                qsq[i] = add(t[i],scale(sign*step,r))
                results.append(four(l,solve(l,qsq),hard,nodes))
            for k,(lo,hi) in enumerate(zip(*results)):
                sub[k] += numeric(w)*(hi-lo)/numeric(2*step)
        win,cs,low = [],[],[]
        for k,samples in enumerate(zip(*values)):
            intercept,slope = quadratic([a*numeric((j*eps)**3) for j,a in enumerate(samples,1)],numeric(eps))
            win.append(rel(intercept,numeric(lead)*amp[k]))
            cs.append(rel(slope,sub[k]))
        out[key] = {"soft_weinberg":win,"soft_cachazo_strominger":cs}
        if V in states:
            removed = states.index(V)
            photon = states[:removed]+states[removed+1:]+(V,)
            vals = [amplitude(ll,tt,photon,ker) for ll,tt,ker in scans]
            for k,samples in enumerate(zip(*vals)):
                intercept,_ = quadratic([a*numeric((j*eps)**2) for j,a in enumerate(samples[:3],1)],numeric(eps))
                low.append(rel(intercept,0,samples[-1]))
            out[key]["soft_low"] = low
    return out


def collinear(l,t,q,r,nodes):
    eps = Q(1,10**13)
    a,b = Q(5,13),Q(12,13)
    ll = (add(scale(a,l[0]),scale(eps,q)),add(scale(b,l[0]),scale(-eps*a/b,q)))+l[1:]
    tt = (add(scale(a,t[0]),r),add(scale(b,t[0]),scale(-a/b,r)))+t[1:]
    tt = solve(ll,tt,(2,3))
    factor = numeric(-bracket(tt[0],tt[1])/bracket(ll[0],ll[1])*a**6/b**2)
    ker = disk_kernel(ll,tt,nodes)
    return {key:{"collinear":[rel(x,factor*y) for x,y in zip(
        amplitude(ll,tt,(st[0],st[-1])+st[1:-1],ker),four(l,t,st[:-1],nodes))]}
        for key,st in SECTORS.items()}


def double(l,t,qm,rm,qp,rp,nodes,opp):
    small,large = Q(1,10**14),Q(1,10**7)
    data = {}
    for first in (True,False):
        for i in (1,2):
            for j in (1,2):
                x,y = (small*j,large*i) if first else (large*i,small*j)
                ll = l+(scale(x,qm),scale(y,qp))
                tt = t+(scale(x,rm),scale(y,rp))
                if opp:
                    ll = solve(tt,ll)
                else:
                    tt = solve(ll,tt)
                data[first,i,j] = (numeric((x*y)**2),ll,tt,disk_kernel(ll,tt,nodes,150))
    contact = Q(0)
    if opp:
        for a,b in zip(l,t):
            h,k = bracket(qp,a),bracket(rp,b)
            m,n = bracket(qm,a),bracket(rm,b)
            contact += (k*m/(h*n))**2*(h*k-m*n)/(bracket(qp,qm)*bracket(rp,rm))
    out = {}
    for name,same,opposite in (("hhhhh",(M,M,P),(M,P,P)),
                              ("hhh_gg",(M,U,V),(P,U,V)),
                              ("hhh_psipsi",(M,D,A),(P,D,A))):
        hard = opposite if opp else same
        states = hard+(M if opp else P,P)
        base = numeric(component(l,t,hard,0)((0,1,2))*component(l,t,hard,1)((0,1,2)))
        values = {k:tuple(f*x for x in amplitude(ll,tt,states,ker)) for k,(f,ll,tt,ker) in data.items()}
        errs = []
        for form in (0,1):
            fits = []
            for first in (True,False):
                coefs = [linear([values[first,i,j][form] for j in (1,2)],numeric(small**2)) for i in (1,2)]
                a,b = linear([v[0] for v in coefs],numeric(large**2))
                c,_ = linear([v[1] for v in coefs],numeric(large**2))
                fits.append((a,b+c))
            leading = rel(fits[0][0]-fits[1][0],0,base)
            subleading = rel(fits[0][1]-fits[1][1],base*numeric(contact),None if opp else base)
            errs.append(max(leading,subleading))
        out[name] = {"bms_double_soft":errs}
    return out


def sample(index):
    rng = random.Random(DESIGN["fresh_seed"]+index*104729)
    h,s,c = chart(rng,5),chart(rng,4),chart(rng,4)
    b = double_chart(rng,index%2==1)
    return h,s,c,b


def one(index):
    h,s,c,b = sample(index)
    nodes = sample_nodes()
    results = (wards(*h[:2]),soft(*s,nodes),collinear(*c,nodes),double(*b,nodes,index%2==1))
    return {"inputs":[json.loads(json.dumps(x,default=str)) for x in (h,s,c,b)],"values":results}


def run():
    n = DESIGN["fresh_points"]
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(one,range(n)))
    checks = {}
    for row in rows:
        for values in row["values"]:
            for sector,entry in values.items():
                for name,forms in entry.items():
                    target = checks.setdefault(name,{}).setdefault(sector,{"fixed":[],"smeared":[]})
                    for key,val in zip(FORMS,forms):
                        target[key].append(val)
    return {"points":n,"checks":checks,"points_and_residuals":rows,"smearing_nodes":NODES,
            "low_charge_scope":"All hard perturbative states are neutral. The leading photon pole is the zero prediction; the finite-resolution extraction against nonzero photon amplitudes tests for an unexpected pole."}


def double_only(index):
    _,_,_,b = sample(index)
    return double(*b,sample_nodes(),index%2==1)


if __name__=="__main__":
    if sys.argv[1:]==["--double-only"]:
        with ProcessPoolExecutor(max_workers=3) as pool:
            output = list(pool.map(double_only,range(DESIGN["fresh_points"])))
    else:
        output = one(int(sys.argv[1])) if len(sys.argv)>1 else run()
    print(json.dumps(output,indent=2,allow_nan=False))
