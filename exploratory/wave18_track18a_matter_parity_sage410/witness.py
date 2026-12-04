"""Exact surface pairings, graph containment, and family arithmetic."""
from fractions import Fraction
from itertools import combinations
from math import ceil, floor, gcd, lcm, prod

from sage.all__sagemath_singular import QQ
from sympy import Matrix

from base import unit
from geometry import Geometry, dump
from intersection import Model, q
from lattice_lift import hermite_with_lifts


def exact_graph(m,g,H,coeff):
    ch,v=m.ch,m.v
    d9,d10=coeff[9],coeff[10]
    w3=m.geometry.stacks[1]
    # Restrict the pulled-back identity to u_H=0 in the original base Cox ring.
    # Since f1 f2 is a unit on the graph, this is equivalent to P=0 there.
    on_H=lambda d:{e:c for e,c in d.items() if e[H]==0 and c}
    terms = {}
    for d in (coeff[8],d9):
        for e,c in d.items():
            terms[e]=terms.get(e,0)+c
    for e,c in d10.items():
        ep=tuple(a+int(j==w3) for j,a in enumerate(e))
        terms[ep]=terms.get(ep,0)+c
    assert not on_H(terms)
    names={"x"}
    def forbidden(*args):
        return any(set(s)<=set(args) for s in m.geometry.sr)
    assert all(forbidden("x",j) for j in ("e1","f2","t"))
    assert forbidden("s","f1") and forbidden("y","s")
    assert H not in m.geometry.stacks
    ell=v["y"]+v["f1"]+v["f2"]
    assert ch.nf(ell-v["s"])==0
    h=m.base[H]
    graph=ch.mul(h,v["x"],ell)
    ambient=lambda a:ch.integrate(ch.mul(graph,a))
    gC=ambient(g)
    c2C=ambient(m.c[2])
    cc=ambient(ch.mul(h,v["x"])+ch.mul(h,ell)+ch.mul(v["x"],ell)
               -ch.mul(m.p,h+v["x"]+ell)+ch.mul(m.p,m.p))
    # Second, independently normalized torus-fixed-point functional applied
    # to the unreduced cycle classes and the exact flux polynomial.
    def local(poly,values):
        return sum(c*prod(p**int(e) for p,e in zip(values,powers,strict=True))
                   for powers,c in poly.dict().items())
    checks=[QQ(0),QQ(0)]
    for values,lambdas in m.loc:
        ev=dict(zip(ch.names,values,strict=True))
        e=ev[m.geometry.bnames[H]]*ev["x"]*sum(ev[n] for n in ("y","f1","f2"))
        checks[0]+=q(e,prod(lambdas))*local(g,values)
        checks[1]+=q(e,prod(lambdas))*sum(map(prod,combinations(lambdas,2)))
    assert checks==[gC,c2C]
    cp=Matrix([str(ambient(t)) for t in m.products])
    # Compute projection square using any nonsingular principal Gram minor.
    independent=list(m.gram.rref()[1])
    gr=m.gram.extract(independent,independent)
    a=gr.inv()*cp[independent,:]
    assert m.gram[:,independent]*a == cp
    proj=(a.T*gr*a)[0]
    assert (int(cc)-int(c2C))%2 == 0
    return {"base_ray":H,"equations":[f"u{H}=0","x=0","y*f1*f2-s=0"],
            "G_pairing":str(gC),"c2_pairing":int(c2C),"x_pairing":str(gC+c2C/2),
            "self_intersection":int(cc),"projection_square":str(proj),
            "remainder_square":str(Fraction(str(cc))-Fraction(str(proj))),"integral_cycle_product_class":True,
            "containment_identity":True,"localization_agrees":True}


def family(model,g,numerical,witness):
    # Solve slope*n ≡ -c2(C)/2 mod 1 with exact modular inversion.
    slope=Fraction(witness["G_pairing"])/3
    offset=Fraction(witness["c2_pairing"],2)
    mod=lcm(slope.denominator,offset.denominator)
    a=int(slope*mod)
    b=int(-offset*mod)
    d=gcd(a,mod)
    if b%d:
        return {"families":"none", "reason":"incompatible graph pairing congruence"}
    modulus=mod//d
    n0=(b//d)*pow(a//d,-1,modulus)%modulus
    n=n0 or modulus
    x=model.ch.nf(q(n,3)*g+model.c[2]/2)
    vx=model.pairings(x)
    coord=model.h_inv*vx[model.piv,:]
    assert model.hermite*coord==vx
    in_l=all(t.q==1 for t in coord)
    terms=None
    if in_l:
        hnf,lift=hermite_with_lifts(model.gram)
        assert hnf==model.hermite
        preimage=lift*coord
        assert model.gram*preimage==vx
        terms=[[list(pair),int(c)] for pair,c in zip(model.pairs,preimage,strict=True) if c]
        assert all(c.q==1 for c in preimage)
    g2=Fraction(numerical["G_squared"])
    n_d3=Fraction(numerical["chi"],24)-Fraction(n*n,18)*g2
    # For a physical flux the uncorrected budget is an upper bound, at each
    # fixed n, for an orthogonal primitive real (2,2) remainder.
    nav=0
    while Fraction(numerical["chi"],24)>=Fraction((nav+1)**2,18)*g2:
        nav+=1
    return {"family_modulus":modulus,"family_residue":n0,
            "smallest_positive_with_graph_integrality":n,
            "smallest_positive_manifest_integral":n if in_l else None,
            "rank_L":numerical["rank_L"],
            "in_integral_divisor_product_span":in_l,
            "HNF_coordinates_at_bound":list(map(str,coord)),
            "integral_divisor_product_representative":terms,
            "formal_D3_at_smallest_graph_integral":str(n_d3),
            "max_n_from_nonnegative_vertical_tadpole":nav}


def one_direction_remainders(witnesses,formal_tadpole):
    """Exact finite remainder test for R on each individual graph line."""
    d3=Fraction(formal_tadpole)
    result={}
    for key,surface in witnesses.items():
        pair=Fraction(surface["x_pairing"])
        norm=Fraction(surface["remainder_square"])
        radius2=2*d3*norm
        outer=1+ceil(max(radius2,1))
        eligible=[(a,d3-(a-pair)**2/(2*norm))
                  for a in range(floor(pair)-outer,ceil(pair)+outer+1)
                  if (a-pair)**2<=radius2]
        result[key]={"integer_pairing_range":[eligible[0][0],eligible[-1][0]],
                     "nonnegative_candidates":len(eligible),
                     "integer_tadpoles":[[a,str(t)] for a,t in eligible if t.denominator==1]}
    return result


def selected():
    geom=Geometry(410,4,6)
    m=Model(geom)
    main,g=m.numeric()
    certs={h:exact_graph(m,g,h,geom.graph_coefficients(h)) for h in (1,5)}
    out={"graphs":certs,"family":family(m,g,main,certs[1]),
         "one_direction_remainders":one_direction_remainders(certs,main["formal_N_D3"])}
    return out


if __name__=="__main__":
    out=selected()
    print(out,flush=True)
    dump("witness.json",out)
