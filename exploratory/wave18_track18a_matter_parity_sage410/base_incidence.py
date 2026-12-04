"""Codimension bounds for the residual singlet class, after 17A 25897e0 charts.py."""
from itertools import combinations
from math import prod

from sage.all__sagemath_singular import GF, QQ, PolynomialRing, matrix

from charts import PRIMES
from geometry import MONOMIALS, Geometry, dump


def check(geom,coeff):
    out=[]
    for p in PRIMES:
        results=[]
        for cone in geom.base.cones:
            ring=PolynomialRing(GF(p),[f"z{i}" for i in cone],order="degrevlex")
            v=dict(zip(cone,ring.gens(),strict=True))
            u=[v.get(j,ring.one()) for j in range(9)]
            w2,w3=[u[i] for i in geom.stacks]
            d={i:sum(ring(c)*prod(m**n for m,n in zip(u,e,strict=True)) for e,c in step.items())
               for i,step in coeff.items()}
            es0=matrix(ring,[[d[5],d[8]],[d[6],d[9]],[d[7],d[10]]])
            es1=matrix(ring,[[d[1],w3*d[5]],[d[2],d[6]],[d[3],d[7]]])
            bb=d[10]*d[6]-d[7]*d[9]
            aa6=d[1]*w2*d[9]**2-d[5]*d[6]*d[9]+d[8]*d[6]**2
            aa7=d[1]*w2*d[10]**2-d[5]*d[7]*d[10]+d[8]*d[7]**2
            dim=lambda I:int(ring.ideal(I).dimension())
            subsets={
                "singlet_x_boundary":[d[8],d[9],d[10]],
                "singlet_t_boundary":[d[1],d[2],d[3]],
                "singlet_e0_boundary":[w2,*es0.minors(2)],
                "singlet_e1_boundary_beyond_t_f0":[w2,*es1.minors(2)],
                "singlet_f0_f1_boundary_beyond_t_f0":[w3,bb,aa6,aa7],
                "singlet_f2_boundary_beyond_t_f0":[w3,d[1],d[2]*d[7]-d[3]*d[6]],
                "residual_multiplicity_failure":[w3,d[1],bb],
                "Q_up":[w2,w3,d[1]],
                "Q_up_nontransverse":[w2,w3,d[1],matrix(ring,[
                    [f.derivative(t) for t in ring.gens()] for f in [w2,w3,d[1]]]).det()],
            }
            # An ambient two-dimensional fiber component can be contained
            # in Y only when every surviving independent fiber monomial vanishes.
            zero_patterns=[(),("e0",),("e1",),("f0",),("f1",),("f2",)]
            zero_patterns.extend((a,b) for a in ("e0","e1") for b in ("f0","f1","f2")
                                 if any({a,b}<=set(c) for c in geom.cones))
            for zeros in zero_patterns:
                eq=list(d[i] for i,m in MONOMIALS.items() if set(zeros).isdisjoint(m.split()))
                if any(z.startswith("e") for z in zeros):
                    eq.append(w2)
                if any(z.startswith("f") for z in zeros):
                    eq.append(w3)
                subsets["fiber_component_"+"_".join(zeros)]=eq
            t_residual=ring.ideal([d[1],d[2],d[3]])
            if geom.index==410 and geom.stacks==(4,6):
                remove=ring.ideal([u[1],u[2]])*ring.ideal([u[2],u[8]])
                t_residual=t_residual.saturation(remove)[0]
            dimensions={k:dim(v) for k,v in subsets.items()}
            dimensions["t_boundary_after_removing_identified_split_curves"]=int(t_residual.dimension())
            results.append({"cone":cone,"dimensions":dimensions})
        out.append({"prime":p,"charts":results})
    return out


def simple_branches(geom,coeff):
    """A square discriminant over C(B) has even polynomial root orders."""
    out=[]
    for p in PRIMES:
        ring=PolynomialRing(GF(p),"z")
        z=ring.gen()
        signs={}
        for cone in geom.base.cones:
            if set(cone)&set(geom.stacks):
                continue
            for j in cone:
                d={i:sum(ring(c)*z**e[j] for e,c in step.items()) for i,step in coeff.items()}
                for direction,disc in [("x",d[9]**2-4*d[8]*d[10]),
                                       ("y",d[7]**2-4*d[3]*d[10])]:
                    if direction in signs or not disc:
                        continue
                    odds=[str(f) for f,n in disc.factor() if n%2]
                    if odds:
                        signs[direction]={"chart":cone,"moving_ray":j,"odd_factors":odds}
        out.append({"prime":p,"witnesses":signs})
    return out


def split_multiplicity(geom,coeff):
    """Verify generic multiplicity one for the two forced t-boundary components."""
    out=[]
    for wall in ((1,2),(2,8)):
        cone=next(sorted(c) for c in geom.cones if {"t","y",*(f"u{i}" for i in wall)}<=c
                  and not c.intersection({"e0","e1","f0","f1","f2"}))
        r=PolynomialRing(QQ,cone,order="degrevlex")
        v=dict(zip(cone,r.gens(),strict=True))
        u=[prod(v.get(n,r.one()) for n in ns) for ns in geom.pulls]
        d={i:sum(r(c)*prod(m**n for m,n in zip(u,e,strict=True)) for e,c in step.items())
           for i,step in coeff.items()}
        t=v["t"]
        bb=[v[f"u{i}"] for i in wall]
        P=geom.polynomial(r,v,coeff)
        A=d[1]+d[5]*t+d[8]*t**2
        C=d[3]+d[7]*t+d[10]*t**2
        jac=matrix(r,[[f.derivative(x) for x in [t,*bb]] for f in [P,A,C]])
        value=jac.det().subs({x:r(0) if x in [t,*bb] else r(1) for x in r.gens()})
        assert value!=0
        out.append({"base_wall":wall,"cone":cone,"jacobian_det":str(value)})
    return out


if __name__=="__main__":
    for row,H in [((410,4,6),5),((410,4,6),1),((410,2,3),1)]:
        geom=Geometry(*row)
        coeff=geom.graph_coefficients(H)
        a=check(geom,coeff)
        dump(f"bisections_{'_'.join(map(str,(*row,H)))}.json",simple_branches(geom,coeff))
        if row==(410,4,6):
            dump(f"multiplicity_410_4_6_{H}.json",split_multiplicity(geom,coeff))
        name="_".join(map(str,(*row,H)))
        dump(f"base_incidence_{name}.json",a)
        print(name,{k:max(r["dimensions"][k] for p in a for r in p["charts"])
                    for k in a[0]["charts"][0]["dimensions"]},flush=True)
