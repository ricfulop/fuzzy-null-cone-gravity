"""Independent six-point amplitudes and limits using momentum-twistor components."""
from fractions import Fraction as Q
from itertools import permutations

from amplitude import add, bracket, conserve, dot, gauge_amplitudes, gravity, mul, outer, point
from components import SECTORS, STATES, ordering
from matter_ward import fermion_amplitudes, scalar_amplitudes


def solve(lam,til,pivots=(0,1)):
    order = (*pivots,*(i for i in range(len(lam)) if i not in pivots))
    solved = conserve(tuple(lam[i] for i in order),tuple(til[i] for i in order))
    return tuple(solved[order.index(i)] for i in range(len(lam)))


def amp(lam,til,states,basis=None):
    sides = tuple(zip(*(STATES[s] for s in states)))
    basis = (0,len(lam)-2,len(lam)-1) if basis is None else basis
    return gravity(lam,til,*(ordering(lam,til,s) for s in sides),basis)


def relative(value,target):
    return abs(value-target)/abs(target)


def kinematics(lam,til):
    momenta = tuple(outer(a,b) for a,b in zip(lam,til))
    return add(*momenta)==(0,0,0,0) and all(dot(m,m)==0 and any(m) for m in momenta)


def coefficients(function,nodes):
    """Return constant and linear coefficients of the interpolation polynomial."""
    from math import prod
    values = [function(x) for x in nodes]
    intercept = slope = Q(0)
    for j,x in enumerate(nodes):
        others = [z for i,z in enumerate(nodes) if i!=j]
        den = prod(x-z for z in others)
        intercept += values[j]*prod(-z for z in others)/den
        slope += values[j]*sum(prod(-z for z in others if z!=y) for y in others)/den
    return intercept,slope


def soft_factor(lam,til,q,r,helicity):
    a,b = (lam,til) if helicity=="+" else (til,lam)
    u,v = (q,r) if helicity=="+" else (r,q)
    return sum(
        -bracket(v,y)*bracket(a[0],x)*bracket(a[1],x)/
        (bracket(u,x)*bracket(a[0],u)*bracket(a[1],u))
        for x,y in zip(a,b)
    )


def collinear(lam,til,q,r,eps,a,b):
    ll = (add(mul(a,lam[0]),mul(eps,q)),add(mul(b,lam[0]),mul(-eps*a/b,q)),*lam[1:])
    tt = (add(mul(a,til[0]),r),add(mul(b,til[0]),mul(-a/b,r)),*til[1:])
    return ll,solve(ll,tt,(len(ll)-2,len(ll)-1))


def split_minus(lam,til,a,b):
    # KLT convention here is + rather than (-1)^n at each multiplicity.
    return bracket(til[0],til[1])/bracket(lam[0],lam[1])*a**6/b**2


def one(seed):
    lam,til = point(seed)
    L,T = lam[:5],solve(lam[:5],til[:5])
    H,J = lam[:4],solve(lam[:4],til[:4])
    q,r = lam[4],til[4]
    u,v = lam[5],til[5]
    h = Q(1,10**14)
    _,pole_t = point(seed+1738)
    right_l = (H[3],*((Q(1),Q(k)) for k in (47,71,92)))
    right_t = solve(right_l,(mul(-1,J[3]),*pole_t[3:6]),(2,3))
    l_pole = (*H[:3],*right_l[1:])
    p_t = (*J[:2],add(J[2],mul(Q(1,10**27),v)),*right_t[1:])
    t_pole = solve(l_pole,p_t,(4,5))
    p012 = add(*(outer(l_pole[i],t_pole[i]) for i in range(3)))
    s012 = dot(p012,p012)
    assert kinematics(lam,til) and kinematics(l_pole,t_pole)
    rows = []
    for sector,pair in SECTORS.items():
        hard = ("h-",*pair,"h+")
        checks = {}
        for extra in ("h+","h-"):
            states = (*hard,extra,"h+")
            sides = tuple(zip(*(STATES[s] for s in states)))
            direct = tuple(ordering(lam,til,s) for s in sides)
            central = gravity(lam,til,*direct,(0,4,5))
            err = max(relative(gravity(lam,til,*direct,b),central)
                      for b in permutations(range(6),3))
            checks["basis_"+extra] = float(err)
            for slot,charges in enumerate(sides):
                if any(len(q)%2 for q in charges):
                    constructor = fermion_amplitudes
                elif any(len(q)==2 for q in charges):
                    constructor = scalar_amplitudes
                else:
                    def constructor(l,t,charge,leg):
                        minus = {i for i,q in enumerate(charge) if len(q)==4}
                        return gauge_amplitudes(l,t,minus,leg)
                for i,state in enumerate(states):
                    if len(charges[i]) not in (0,4):
                        continue
                    ward = list(direct)
                    ward[slot] = constructor(lam,til,charges,i)
                    value = gravity(lam,til,*ward,(0,4,5))
                    key = "diffeo_ward" if state.startswith("h") else "u1_ward"
                    checks[key] = max(checks.get(key,0.0),float(abs(value/central)))
        m5 = amp(L,T,(*hard,"h+"))
        m4 = amp(H,J,hard)
        def single(e,st):
            ll = (*L,mul(e,u))
            tt = solve(ll,(*T,v))
            return amp(ll,tt,st)
        f0,f1 = coefficients(lambda e:e**3*single(e,(*hard,"h+","h+")),[h,2*h,3*h,4*h])
        s0 = soft_factor(L,T,u,v,"+")
        checks["single_soft"] = float(relative(f0,-s0*m5))
        # Derivative on the momentum-conserving chart with tilde spinors 0,1 eliminated.
        subleading = 0
        for k in range(2,5):
            ref_sum = bracket(L[0],L[k])/bracket(L[0],u)+bracket(L[1],L[k])/bracket(L[1],u)
            c = bracket(v,T[k])*ref_sum/(2*bracket(u,L[k]))
            def direction(e):
                shifted = tuple(add(t,mul(e,v)) if i==k else t for i,t in enumerate(T))
                return amp(L,solve(L,shifted),(*hard,"h+"))
            _,derivative = coefficients(direction,[-2*h,-h,h,2*h])
            subleading += c*derivative
        if subleading:
            checks["subleading_soft"] = float(relative(f1,subleading))
        if sector=="hhhh_gg":
            states = ("h-","g-","h+","h+","h+","g+")
            low,_ = coefficients(lambda e:e**2*single(e,states),[h,2*h,3*h,4*h])
            checks["low"] = float(abs(low/single(Q(1,100),states)))
        for hel in ("+","-"):
            states = (*hard,"h"+hel,"h+")
            def double(x,y):
                l = (*H,mul(x,q),mul(y,u))
                t = solve(l,(*J,mul(x,r),mul(y,v)))
                return (x*y)**2*amp(l,t,states)
            d0,_ = coefficients(lambda t:double(t,t),[h,2*h,3*h,4*h])
            # Physical energies here are represented by squared spinor scalings.
            checks["simultaneous_"+hel] = float(relative(
                d0,soft_factor(H,J,q,r,hel)*soft_factor(H,J,u,v,"+")*m4
            ))
            spread = []
            outer_nodes = [z*Q(1,10**6) for z in (1,2,3,4)]
            inner_nodes = [z*Q(1,10**12) for z in (1,2,3,4)]
            for swap in (False,True):
                data = {}
                for x in outer_nodes:
                    vals = {y*y:double(y,x) if swap else double(x,y) for y in inner_nodes}
                    data[x*x] = coefficients(vals.__getitem__,list(vals))
                lead,outer_sub = coefficients(lambda xx:data[xx][0],list(data))
                inner_sub,_ = coefficients(lambda xx:data[xx][1],list(data))
                spread.append((lead,outer_sub+inner_sub))
            checks["consecutive_lead_"+hel] = float(abs((spread[0][0]-spread[1][0])/m4))
            # Mixed BMS commutator in two-soft spinor coordinates.
            contact = sum(
                (bracket(v,b)*bracket(q,a)/(bracket(u,a)*bracket(r,b)))**2 *
                (bracket(u,a)*bracket(v,b)-bracket(q,a)*bracket(r,b))
                for a,b in zip(H,J)
            )/(bracket(u,q)*bracket(v,r))
            target = -contact*m4 if hel=="-" else 0
            checks["consecutive_sub_"+hel] = float(
                abs((spread[0][1]-spread[1][1]-target)/(target or m4))
            )
        a,b = Q(3,5),Q(4,5)
        cl,ct = collinear(L,T,u,v,h,a,b)
        st5 = (*hard,"h+")
        st6 = ("h-","h+",*st5[1:])
        checks["collinear_2to1"] = float(relative(amp(cl,ct,st6),split_minus(cl,ct,a,b)*m5))
        al,at = collinear(H,J,q,r,h,Q(5,13),Q(12,13))
        bl,bt = collinear(al,at,u,v,h*h,a,b)
        st5 = ("h-","h+",*hard[1:])
        st6 = ("h-","h+",*st5[1:])
        inner = split_minus(bl,bt,a,b)
        outer_factor = split_minus(al,at,Q(5,13),Q(12,13))
        checks["collinear_3to2"] = float(relative(amp(bl,bt,st6),inner*amp(al,at,st5)))
        checks["collinear_3to1"] = float(relative(amp(bl,bt,st6),inner*outer_factor*m4))
        residue = s012*amp(l_pole,t_pole,(*hard,"h-","h+"))
        expected = -amp(H,J,hard)*amp(right_l,right_t,("h-","h+","h-","h+"))
        checks["pole_3particle"] = float(relative(residue,expected))
        rows.append({"seed":seed,"sector":sector,"residuals":checks})
    return rows


def run():
    rows = [row for seed in range(530831,530839) for row in one(seed)]
    totals = {}
    for row in rows:
        for key,value in row["residuals"].items():
            totals[key] = max(totals.get(key,0.0),value)
    return {"rows":rows,"maxima":totals,"kinematic_points":8,
            "sectors":list(SECTORS)}


if __name__=="__main__":
    import json
    print(json.dumps(run(),sort_keys=True))
