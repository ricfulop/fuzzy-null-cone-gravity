"""Graph-surface search extending X17A 1ab4db9 rows.py and six_d_pairings.py."""
import argparse
from fractions import Fraction

from base import monomials, scale, add, unit
from geometry import Geometry, dump
from intersection import Model


def options(model,g):
    ch,v=model.ch,model.v
    geom=model.geometry
    x=g+model.c[2]/2
    out=[]
    # The homogeneous binomial for both bisections is y*f1*f2-s. An H defined
    # by one base Cox coordinate gives a complete-intersection graph class.
    # y/s coordinate graphs require vanishing of the indicated coefficient.
    for i,h in enumerate(model.base):
        def pairing(a,b):
            c=ch.mul(h,v[a],b)
            return [str(ch.integrate(ch.mul(c,w))) for w in (g,model.c[2],x)]
        def mon_count(d):
            return len(monomials(geom.base.rays,d,geom.base.cones))
        for a,b,ids in [("x","s",(8,)),("x","y",(10,)),("t","s",(1,)),("t","y",(3,))]:
            # At these coordinate intersections extra top components can be
            # forced by the fiber prefactor. Only record the ambient CI
            # pairing; a negative witness needs its scheme containment.
            before = set([a,b])
            fibre=[n for n in geom.names if n not in before and
                   not any(before|{n} >= set(r) for r in geom.sr)]
            out.append({"H":i,"fiber":[a,b],"kind":"coordinate",
                        "coefficient":ids[0],"monomials_after_division":mon_count(
                            add(geom.classes[ids[0]],scale(-1,unit(i)))),
                        "pairings_G_c2_shift":pairing(a,v[b]),"allowed_vanishing":fibre})
        ell = add(geom.s7,(-1,)*9)
        if not any(ell):
            out.append({"H":i,"fiber":["x","y*f1*f2-s"],"kind":"constant_x_graph",
                        "monomials_after_division":[mon_count(add(geom.classes[k],scale(-1,unit(i))))
                                                    for k in (9,10)],
                        "pairings_G_c2_shift":pairing("x",v["y"]+v["f1"]+v["f2"])})
            out.append({"H":i,"fiber":["t","y*f1*f2-s"],"kind":"constant_t_graph",
                        "monomials_after_division":[mon_count(add(geom.classes[k],scale(-1,unit(i))))
                                                    for k in (1,2,3)],
                        "pairings_G_c2_shift":pairing("t",v["y"]+v["f1"]+v["f2"])})
    return out


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("row",nargs=3,type=int)
    args=parser.parse_args()
    m=Model(Geometry(*args.row))
    data,g=m.numeric()
    opts=options(m,g)
    dump("graphs_"+"_".join(map(str,args.row))+".json",opts)
    count=sum(Fraction(row["pairings_G_c2_shift"][-1]).denominator>1 for row in opts)
    print(f"{args.row} graph probes: {count}/{len(opts)} raw ambient nonintegral pairings",flush=True)
