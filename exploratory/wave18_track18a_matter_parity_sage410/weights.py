"""Single-weight surfaces and a graph-independent split-singlet witness."""
from math import prod

from base import HITS
from intersection import q
from paper_data import MATTER


def split_singlets(m,g):
    geom=m.geometry
    ch,v=m.ch,m.v
    surfaces=[]
    for wall,_ in geom.base.walls():
        if not all(all(sum(e[j] for j in wall)>0 for e in geom.sections[i]) for i in (1,2,3)):
            continue
        # t=0 implies e0,f1,x are units. W3 is disjoint from this entire base
        # curve, so no f0/f2 splitting or other extra ambient components.
        w3=geom.stacks[1]
        if any(set(wall)|{w3} <= set(c) for c in geom.base.cones):
            continue
        assert all(any(set(s) <= {"t",n} for s in geom.sr) for n in ("e0","f1","x"))
        S=ch.mul(*(m.base[i] for i in wall),v["t"])
        gc=ch.integrate(ch.mul(S,g))
        cc=ch.integrate(ch.mul(S,m.c[2]))
        localg=0
        for values,lambdas in m.loc:
            fixed=dict(zip(ch.names,values,strict=True))
            a=prod(sum(fixed[n] for n in geom.pulls[i]) for i in wall)*fixed["t"]
            localg+=q(a,prod(lambdas))*sum(c*prod(p**int(j)
                         for p,j in zip(values,exps,strict=True)) for exps,c in g.dict().items())
        assert gc==localg
        surfaces.append({"base_wall":list(wall),"toric_graph_independent_surface":True,
                         "G":str(gc),"c2":str(cc),"shift":str(gc+cc/2)})
    return surfaces


def run_weights(m,g):
    ch=m.ch
    surf,curves,u,z,_=m.matter()
    shifted=g+m.c[2]/2
    h=m.linear(tuple(map(int,HITS[m.geometry.index]["J_divisor"])))
    out={}
    parents={"2_1":"e0","2_2":"e1","3_1":"f0","3_2":"f1","3_3":"f2","3_4":"f0"}
    for k in MATTER:
        deg0=m.on_y(ch.mul(h,surf[k],u))
        deg3=m.on_y(ch.mul(h,surf[k],3*z))
        y=None
        z2=None
        if k in curves:
            a,b=curves[k]
            base_deg=m.ch.integrate(ch.mul(m.v["x"],m.v["y"],h,a,b))
            if base_deg:
                y=str(deg0/base_deg)
                z2=str(deg3/base_deg)
        if k in ("1p","1m") and deg0:
            z2=str(deg3/abs(deg0))
        parent=parents.get(k)
        comp=None
        if parent is not None:
            a,b=curves[k]
            # For non-Abelian codimension-two loci test the complementary
            # cycle using the stack Cartier product and the one-weight class.
            remainder=ch.mul(m.v[parent],b)-surf[k]
            comp=str(m.on_y(ch.mul(shifted,remainder)))
        out[k]={"hypercharge":y,"three_times_Z2_charge":z2,
                "checked_shifted_pairing":str(m.on_y(ch.mul(shifted,surf[k]))),
                "complement_shifted_pairing":comp}
    return out
