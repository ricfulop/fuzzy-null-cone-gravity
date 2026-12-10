"""Sample the six-point MHV tree and specified gamma-ratio dressing separately."""
from functools import lru_cache

import mpmath as mp

from amplitude import add, dot, gravity
from components import SECTORS, STATES, ordering


@lru_cache
def tension_measure(ctx, count):
    nodes, weights = ctx.gauss_quadrature(count,"legendre")
    normalization = sum(w*ctx.exp(-1/(1-x*x)) for x,w in zip(nodes,weights))
    result = []
    for x,w in zip(nodes,weights):
        z = x-ctx.j*(1-x*x)/5
        jac = 1+2*ctx.j*x/5
        result.append(((7+3*z)/4,w*jac*ctx.exp(-1/(1-z*z))/normalization))
    return result


def momenta(ctx,s,transfer):
    root = ctx.sqrt(s)
    transverse = [ctx.sqrt(-ctx.mpf(t))*ctx.exp(ctx.j*ang)
                  for t,ang in zip(transfer,map(ctx.mpf,("0","1.1","2.3")))]
    q0,q1,q2 = transverse
    k = [q0,q1-q0,q2-q1,-q2]
    mass = [abs(value)**2 for value in k]
    center = (mass[1]*mass[2]*s)**(ctx.mpf(1)/3)
    plus = [None,root*mass[1]/center,center/root,None]
    minus = [None,mass[1]/plus[1],mass[2]/plus[2],None]
    total_plus = root-plus[1]-plus[2]
    total_minus = root-minus[1]-minus[2]
    # Solve residual light-cone conservation for the two recoil legs.
    linear = total_minus*total_plus+mass[0]-mass[3]
    plus[0] = (linear+ctx.sqrt(linear**2-4*total_minus*total_plus*mass[0]))/(2*total_minus)
    minus[0] = mass[0]/plus[0]
    plus[3] = total_plus-plus[0]
    minus[3] = mass[3]/plus[3]
    p = [(p,k0,k0.conjugate(),m) for p,m,k0 in zip(plus,minus,k)]
    return [(-root,0,0,0),p[0],(0,0,0,-root),p[3],p[1],p[2]]


def spinors(ctx, mom):
    lam,til = [],[]
    for i,(p,x,xb,m) in enumerate(mom):
        if abs(p)>abs(m):
            a = ctx.sqrt(abs(p)) if i==0 else ctx.sqrt(p)
            lam.append((a,xb*a/p))
            til.append((p/a,x/a))
        else:
            a = ctx.sqrt(abs(m)) if i==2 else ctx.sqrt(m)
            lam.append((x*a/m,a))
            til.append((xb/a,m/a))
    return tuple(lam),tuple(til)


def dress(ctx,mom,width,form):
    inv = lambda i,j:2*dot(mom[i],mom[j])
    t = (inv(0,1),inv(0,1)+inv(0,4)+inv(1,4),inv(2,3))
    ss = (inv(1,4),inv(4,5),inv(5,3))
    if form=="fixed":
        nodes = [(ctx.one,ctx.one)]
    else:
        nodes = tension_measure(ctx,24)
    def ratio(a):
        return ctx.loggamma(1-a)-ctx.loggamma(1+a)
    def log_node(T):
        channels = sum(ratio(ti/T)+ti/T*ctx.log(si/T) for ti,si in zip(t,ss))
        vertices = sum(ratio((a+b)/(2*T)) for a,b in zip(t,t[1:]))
        return channels+vertices
    return sum(weight*ctx.exp(log_node(T)) for T,weight in nodes)


def slopes(ctx,values,energies):
    return [float(ctx.log(abs(b/a))/ctx.log(y/x)) for a,b,x,y in
            zip(values,values[1:],energies,energies[1:])]


def run():
    ctx = mp.mp.clone()
    ctx.dps = 55
    rows = []
    for tr in ((-.4,-.3,-.25),(-.1,-.075,-.06),(-.02,-.015,-.012),(-.002,-.0015,-.0012)):
        for width,form in ((1,"fixed"),(2,"fixed"),(3,"fixed"),(2,"smeared")):
            energies = [ctx.mpf(10)**k for k in range(6,11)]
            trees = {sec:[] for sec in SECTORS}
            dressed = {sec:[] for sec in SECTORS}
            max_cons,max_onsh = 0.0,0.0
            for energy in energies:
                mom = momenta(ctx,ctx.mpc(energy,3*width),tr)
                l,t = spinors(ctx,mom)
                max_cons = max(max_cons,float(max(map(abs,add(*mom)))))
                max_onsh = max(max_onsh,float(max(abs(dot(p,p)) for p in mom)))
                d = dress(ctx,mom,width,form)
                for sec,(negative,positive) in SECTORS.items():
                    states = ("h-","h+",negative,positive,"h+","h+")
                    sides = tuple(zip(*(STATES[i] for i in states)))
                    tree = gravity(l,t,*(ordering(l,t,i) for i in sides),(0,4,5))
                    trees[sec].append(tree)
                    dressed[sec].append(tree*d)
            for sec in SECTORS:
                rows.append({"sector":sec,"transfer":tr,"width":width,"form":form,
                             "tree_slopes":slopes(ctx,trees[sec],energies),
                             "dressed_slopes":slopes(ctx,dressed[sec],energies),
                             "conservation_error":max_cons,"mass_shell_error":max_onsh})
    return {"rows":rows,"multi_regge_rows":len(rows),
            "multi_regge_slopes":sum(len(r["dressed_slopes"]) for r in rows),
            "multi_regge_max_slope":max(s for r in rows for s in r["dressed_slopes"]),
            "tree_max_slope":max(s for r in rows for s in r["tree_slopes"])}


if __name__=="__main__":
    import json
    print(json.dumps(run(),sort_keys=True))
