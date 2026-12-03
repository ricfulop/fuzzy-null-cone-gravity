"""Toric intersection data reconstructed from Appendix B.4 and §2.2 of 2102.10115."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb
from pathlib import Path
import json

import sympy as sp

BASE_Q = [
    (1,-2,1,0,0,0,0,0,0,0,0),
    (0,1,0,-2,1,0,0,0,0,0,0),
    (0,2,0,-3,0,1,0,0,0,0,0),
    (0,-1,0,1,0,0,1,0,0,0,0),
    (0,1,0,-1,0,0,0,1,0,0,0),
    (0,-1,0,2,0,0,0,0,1,0,0),
    (0,0,0,1,0,0,0,0,0,1,0),
    (0,-1,0,3,0,0,0,0,0,0,1),
]
BASE_SR = [
    (8,11),(7,11),(6,11),(5,11),(4,11),(2,11),(9,10),(7,10),
    (6,10),(5,10),(4,10),(2,10),(8,9),(6,9),(5,9),(4,9),(2,9),
    (7,8),(5,8),(4,8),(2,8),(6,7),(5,7),(4,7),(4,6),(2,6),(2,5),(1,3),
]
FIBER_Q = [
    (1,1,1,0,0,0,0),
    (-1,0,-1,1,0,0,0),
    (-1,-1,0,0,1,0,0),
    (0,-1,0,0,-1,1,0),
    (-1,0,0,-1,0,0,1),
]
FIBER_SR = [(3,7),(5,7),(6,7),(2,7),(1,4),(4,5),(4,6),
            (2,4),(1,3),(3,5),(3,6),(2,5),(1,2),(1,6)]
BASIS = (1,5,6,7,8,9,10,11)
K = tuple(map(sum, BASE_Q))
ROOT = Path(__file__).resolve().parent


def cones_from_sr(count, dim, sr):
    forbidden = {tuple(sorted(pair)) for pair in sr}
    return [c for c in combinations(range(1,count+1), dim)
            if forbidden.isdisjoint(combinations(c,2))]


def dot(a, b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def rays_from_charges(q, dim):
    # The kernel basis below uses coordinate rays 1,2,4 for the base to
    # avoid an arbitrary denominator in a floating-point nullspace.
    free = (1,2,4) if dim == 3 else (1,2)
    cols = [i for i in range(1,len(q[0])+1) if i not in free]
    q = sp.Matrix(q)
    tail = q[:, [i-1 for i in cols]].inv()*(-q[:, [i-1 for i in free]])
    assert all(x.q == 1 for x in tail)
    rays = dict(zip(cols, [tuple(map(int,row)) for row in tail.tolist()], strict=True))
    rays.update({i: tuple(int(i==j) for j in free) for i in free})
    return rays


def fan(q,dim,sr):
    rays = rays_from_charges(q,dim)
    cones = cones_from_sr(len(rays),dim,sr)
    assert all(abs(sp.det(sp.Matrix([rays[i] for i in c]))) == 1 for c in cones)
    return rays, cones


def wall_rows(rays, cones):
    pairs = sorted({pair for c in cones for pair in combinations(c,2)})
    rows = []
    for pair in pairs:
        neighbors = [next(i for i in c if i not in pair) for c in cones if set(pair)<=set(c)]
        a,b = neighbors
        matrix = sp.Matrix([rays[i] for i in (*pair,a)]).T
        coeff = matrix.inv() * -sp.Matrix(rays[b])
        assert coeff[2] == 1
        row = [0]*len(rays)
        for i,x in zip((*pair,a,b), (*coeff,1),strict=True):
            row[i-1] = int(x)
        rows.append((pair, tuple(row)))
    return rows


def intersections(rays, cones, rows):
    # Compute D_i D_j^2 from the orbit-curve relation. For D_i^3,
    # multiply each principal relation by D_i^2 and use smoothness.
    value = {c:1 for c in cones}
    for (i,j),row in rows:
        value[(i,i,j)] = row[i-1]
        value[(i,j,j)] = row[j-1]
    for i,ray in rays.items():
        axis = next(k for k,x in enumerate(ray) if x)
        numerator = -sum(other[axis]*value.get(tuple(sorted((i,i,j))),0)
                         for j,other in rays.items() if j != i)
        term = Fraction(numerator, ray[axis])
        assert term.denominator == 1
        value[(i,i,i)] = int(term)
    for i,j in combinations_with_replacement(rays,2):
        for axis in range(3):
            assert sum(ray[axis]*value.get(tuple(sorted((i,j,k))),0)
                       for k,ray in rays.items()) == 0
    return value


def integral(tensor, a, b, c):
    return sum(kn*a[i-1]*b[j-1]*c[k-1]
               for i,j,k in product(range(1,12),repeat=3)
               if (kn := tensor.get(tuple(sorted((i,j,k))),0)))


def representative(x):
    result = [0]*11
    for index,coefficient in zip(BASIS,x,strict=True):
        result[index-1] = coefficient
    return result


def lattice_points(rays, cones, coeff):
    vertices = {tuple(sp.Matrix([rays[i] for i in c]).inv() *
                      sp.Matrix([-coeff[i-1] for i in c])) for c in cones}
    ranges = [range(int(min(v[k] for v in vertices)),int(max(v[k] for v in vertices))+1)
              for k in range(len(next(iter(rays.values()))))]
    return [m for m in product(*ranges)
            if all(dot(r,m)>=-coeff[i-1] for i,r in rays.items())]


def polar_dual_data(rays, cones):
    assert all(all(dot(r,m)>=-1 for r in rays.values()) for m in
               [tuple(sp.Matrix([rays[i] for i in c]).inv()*sp.Matrix([-1]*len(c))) for c in cones])
    points = lattice_points(rays, cones, [1]*len(rays))
    vertices = [m for m in points if sp.Matrix([r for r in rays.values() if dot(m,r)==-1]).rank()==len(m)]
    return points, vertices


def hodge_data(base_rays,base_cones,fiber_rays,fiber_cones):
    bp,bv = polar_dual_data(base_rays,base_cones)
    fp,fv = polar_dual_data(fiber_rays,fiber_cones)
    # Delta = Delta_base x Delta_fiber. The lattice points in the polar
    # free sum must lie in one summand, since the polar gauges are integral.
    delta = [b+f for b,f in product(bp,fp)]
    dv = [b+f for b,f in product(bv,fv)]
    polar = [r+(0,0) for r in base_rays.values()]
    polar += [(0,0,0)+r for r in fiber_rays.values()] + [(0,)*5]
    assert len(set(polar))==len(polar)
    # Check the transcribed fan covers every lattice point on both polars.
    for pts, verts, rr in [(bp,bv,base_rays),(fp,fv,fiber_rays)]:
        d=len(pts[0])
        axes=[range(min(0,*(r[k] for r in rr.values())),
                    max(0,*(r[k] for r in rr.values()))+1) for k in range(d)]
        assert {r for r in product(*axes) if all(dot(r,m)>=-1 for m in verts)} == {
            *rr.values(),(0,)*d}
    # Each lattice point supplies the active constraints of its minimal
    # face and hence the dimension of the dual face. Interior-point counts
    # of dual faces are obtained by equality of the active vertex sets.
    dual_vertices = [p for p in polar if sp.Matrix([m for m in dv if dot(p,m)==-1]).rank()==5]
    def by_face(points, other_vertices):
        counts = {}
        for p in points:
            active=tuple(i for i,m in enumerate(other_vertices) if dot(p,m)==-1)
            counts[active]=counts.get(active,0)+1
        return counts

    def contributions(points,other_vertices,vertices,other_points):
        count=by_face(points,other_vertices)
        opposite=by_face(other_points,vertices)
        by_dim={2:0,3:0,4:0}
        for active,n in count.items():
            if not active:
                continue
            selected=[other_vertices[i] for i in active]
            dim=5-sp.Matrix(selected).rank()
            if dim==4:
                by_dim[4]+=n
            if dim in (2,3):
                dual_active=tuple(i for i,v in enumerate(vertices)
                                  if all(dot(v,m)==-1 for m in selected))
                by_dim[dim]+=n*opposite.get(dual_active,0)
        return by_dim
    direct=contributions(delta,dual_vertices,dv,polar)
    dual=contributions(polar,dv,dual_vertices,delta)
    h11=len(polar)-6-dual[4]+dual[3]
    h31=len(delta)-6-direct[4]+direct[3]
    assert direct[2]==dual[2]
    h21=direct[2]
    return {"h11":h11,"h21":h21,"h31":h31,"h22":44+4*h11+4*h31-2*h21,
            "delta_points":len(delta),"polar_points":len(polar),
            "delta_contributions_by_dimension":direct,"polar_contributions_by_dimension":dual,
            "base_anticanonical_sections":len(bp),"fiber_anticanonical_sections":len(fp)}


def build_geometry():
    rays,cones=fan(BASE_Q,3,BASE_SR)
    walls=wall_rows(rays,cones)
    tensor=intersections(rays,cones,walls)
    unit=tuple(tuple(int(i==j) for j in range(11)) for i in range(11))
    k=[1]*11
    c2_integrals=[sum(tensor.get(tuple(sorted((i,j,d))),0)
                      for i,j in combinations(range(1,12),2)) for d in range(1,12)]
    # Chart such that all wall degrees are positive. Reproducible exact
    # witness verified below by the ray and wall computations.
    from scipy.optimize import linprog
    wall_matrix=[[row[i-1] for i in BASIS] for _,row in walls]
    linear=linprog([0]*8,A_ub=[[-x for x in row] for row in wall_matrix],
                   b_ub=[-1]*len(walls),bounds=[(None,None)]*8,method="highs")
    assert linear.success
    ample=tuple(int(round(x*60)) for x in linear.x)
    assert all(dot(w,ample)>0 for w in wall_matrix)
    generic=[]
    for d in range(1,12):
        D=unit[d-1]
        chi=Fraction(-integral(tensor,k,D,D),2)
        assert chi.denominator==1
        # R^1 pi_* O = K_B restricted to D. An anti-nef nontrivial
        # bundle on a projective surface has no effective sections.
        degree=integral(tensor,k,D,representative(ample))
        h1=int(degree==0)
        h3=len(lattice_points(rays,cones,D))-1
        h2=int(chi)-1+h1+h3
        assert h2>=0
        generic.append({"divisor":d,"base_h":[1,0,0],"vertical_h":[1,h1,h2,h3],
                        "vertical_chi":int(chi),"K2_D":integral(tensor,k,k,D),
                        "K_D2":integral(tensor,k,D,D),
                        "D3":tensor.get((d,d,d),0),"K_D_J_ample":degree})
    fiber_rays,fiber_cones=fan(FIBER_Q,2,FIBER_SR)
    h=hodge_data(rays,cones,fiber_rays,fiber_cones)
    k3=integral(tensor,k,k,k)
    c2k=sum(c2_integrals)
    fiber_euler=len(fiber_cones)
    fiber_k2=12-fiber_euler
    euler=(fiber_euler+fiber_k2)*c2k+3*fiber_k2*k3
    assert euler==6*(8+h["h11"]+h["h31"]-h["h21"])
    h["euler"]=euler
    # h^i for mK: toric nef-big vanishing for positive multiples,
    # plus Serre duality on the base applied to both Cartier sequences.
    n=h["base_anticanonical_sections"]
    candidate_indices=[d["divisor"] for d in generic if d["vertical_h"]==[1,0,0,0]]
    assert candidate_indices==[2,6,11]
    instanton_charges=sp.Matrix(BASE_Q)[:,[d-1 for d in candidate_indices]].T
    assert instanton_charges.rank()==3
    # RR: h0(mK)= m(m+1)(2m+1)K^3/12 +(2m+1)c2.K/24.
    def sections(m):
        return Fraction(m*(m+1)*(2*m+1)*k3,12)+Fraction((2*m+1)*c2k,24)
    assert sections(1)==n
    multiples=[]
    for m in (1,7):
        h02=int(sections(m-1))
        h03=int(sections(m)-1)
        multiples.append({"class_mK":m,"base_h":[1,0,h02],"vertical_h":[1,0,h02,h03],
                          "vertical_chi":1+h02-h03})
    return {"basis_D":BASIS,"charge_matrix":BASE_Q,"sr_pairs":BASE_SR,
            "base_rays":rays,"maximal_cones":cones,"wall_rows":[
                {"curve":pair,"D_intersections":row,
                 "basis_intersections":[row[i-1] for i in BASIS]} for pair,row in walls],
            "ample_witness_basis":ample,"K_basis":K,"K3":k3,"h11_base":len(BASIS),
            "D_tensor_nonzero":[[*key,v] for key,v in sorted(tensor.items()) if v],
            "basis_tensor_nonzero":[[i,j,k,tensor.get(tuple(sorted((i,j,k))),0)]
                                     for i,j,k in combinations_with_replacement(BASIS,3)
                                     if tensor.get((i,j,k),0)],
            "c2_polynomial":"sum_{i<j} D_i D_j",
            "c2_D_degrees":c2_integrals,"c2_K":c2k,"fiber_c1_squared":fiber_k2,
            "push_c3_coefficient_of_K2":-2*fiber_k2,"fourfold":h,"toric_divisors":generic,
            "selected_nontoric_pullback_divisors":multiples,
            "toric_instanton_candidate_charge_rows":[list(map(int,row))
                                                    for row in instanton_charges.tolist()],
            "W2_W3_rational_fiber_components":{
                "W2":["e1","pi^*W2 - e1"],"W3":["u","e2","vertical component of e3"],
                "count":5,"base_h":[1,0,1],"component_h":[1,0,1,0],"chi":2}}


def write_json(name, obj):
    (ROOT/name).write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
