"""Independent fan, intersection, and lattice reconstruction.

Inputs are the pinned P39 rays/SR from X16A and the published KS vertex list.
Subject hit cone labels are used only to match fully enumerated fans.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import gcd, lcm, prod
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from sympy import Matrix, ZZ, groebner, symbols
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

HERE = Path(__file__).resolve().parent
INPUT = HERE / ".replay"
DATA_SHA = "1d590ab17bb166084d87467123c7c9ff189dd15b42e4bf4d5df6790ffd10fed3"

# X16A, 6a4e603: exploratory/wave16_audit_x16a_ftheory_p39_spectrum/flux.py.
P39 = ((1,0,0),(0,1,0),(-1,2,0),(0,0,1),(0,-1,2),(0,-2,3),
       (0,1,-1),(0,-1,1),(0,1,-2),(0,0,-1),(0,1,-3))
SR = {(8,11),(7,11),(6,11),(5,11),(4,11),(2,11),(9,10),(7,10),
      (6,10),(5,10),(4,10),(2,10),(8,9),(6,9),(5,9),(4,9),
      (2,9),(7,8),(5,8),(4,8),(2,8),(6,7),(5,7),(4,7),(4,6),
      (2,6),(2,5),(1,3)}
# Cyclic toric rays and anticanonical Newton polygon support, arXiv:2102.10115 §2.2.1.
FN = ("e2", "u", "e4", "e1", "w", "v", "e3")
FP = ((1,0),(1,1),(1,2),(0,1),(-1,0),(0,-1),(1,-1))
FM = {"s1":(1,1), "s2":(1,0), "s3":(1,-1), "s5":(0,1),
      "s6":(0,0), "s9":(-1,0)}


def ks_vertices():
    src = (INPUT / "data" / "reflexive_polytopes_3d").read_bytes()
    assert hashlib.sha256(src).hexdigest() == DATA_SHA
    words = iter(map(int, src.split()))
    polytopes = []
    for size in words:
        assert next(words) == 3
        polytopes.append(tuple(tuple(next(words) for _ in range(3)) for _ in range(size)))
    assert len(polytopes) == 4319
    return polytopes


def dot(a, b):
    return sum(x*y for x, y in zip(a,b,strict=True))


def integer(x):
    assert x==int(x)
    return int(x)


def plus(a, b):
    return tuple(x+y for x,y in zip(a,b,strict=True))


def diff(a, b):
    return tuple(x-y for x,y in zip(a,b,strict=True))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def det(a,b,c):
    return dot(cross(a,b),c)


def normals(vertices):
    planes = set()
    for a,b,c in combinations(vertices,3):
        n = cross(diff(b,a),diff(c,a))
        s = dot(n,a)
        if not s or any(F(dot(n,x),s)>1 for x in vertices):
            continue
        normal = tuple(F(-x,s) for x in n)
        assert all(t.denominator == 1 for t in normal)
        planes.add(tuple(map(int,normal)))
    return sorted(planes)


def boundary(vertices):
    planes = normals(vertices)
    box = [range(min(u),max(u)+1) for u in zip(*vertices,strict=True)]
    return tuple(x for x in product(*box) if min(dot(p,x) for p in planes) == -1)


def facet_triangulations(points):
    facets = [tuple(i for i,x in enumerate(points) if dot(n,x)==-1) for n in normals(points)]
    incidence = Counter(i for facet in facets for i in facet)
    result = []
    for facet in facets:
        area = 2*len(facet)-sum(incidence[i]>1 for i in facet)-2
        axes = next((i,j) for i,j in combinations(range(3),2)
                    if any((points[b][i]-points[a][i])*(points[c][j]-points[a][j])
                           !=(points[c][i]-points[a][i])*(points[b][j]-points[a][j])
                           for a,b,c in combinations(facet,3)))
        uv = {i:tuple(points[i][j] for j in axes) for i in facet}
        candidates = [t for t in combinations(facet,3)
                      if abs(det(*(points[i] for i in t)))==1]

        def separate(left,right):
            for tri in (left,right):
                for i,j in combinations(tri,2):
                    u,v = diff(uv[i],uv[j])
                    al = [dot((-v,u),uv[k]) for k in left]
                    ar = [dot((-v,u),uv[k]) for k in right]
                    if max(al)<=min(ar) or max(ar)<=min(al):
                        return True
            return False

        def fill(pool, chosen):
            if len(chosen)==area:
                yield chosen
                return
            for i,t in enumerate(pool):
                if len(pool)-i < area-len(chosen):
                    break
                yield from fill([p for p in pool[i+1:] if separate(t,p)],chosen+(t,))

        result.append(list(fill(candidates,())))
    return result


class Fan:
    def __init__(self, rays, cones):
        self.rays = tuple(map(tuple,rays))
        self.cones = tuple(map(tuple,cones))
        self.n = len(self.rays)
        self.fixed = []
        self.basepoint = self.cones[0]
        self.basis = tuple(i for i in range(self.n) if i not in self.basepoint)
        dim = len(self.rays[0])
        weight = (13,37,101)[:dim]
        for cone in self.cones:
            m = Matrix([self.rays[i] for i in cone]).T
            assert abs(m.det())==1
            coords = tuple(map(int,m.inv()*Matrix(weight)))
            assert all(coords)
            self.fixed.append((dict(zip(cone,coords,strict=True)),prod(coords)))

    @cache
    def integrate(self, idx):
        return sum(F(prod(w.get(i,0) for i in idx),den) for w,den in self.fixed)

    def wall_relations(self):
        walls = defaultdict(list)
        for cone in self.cones:
            for a,b in combinations(cone,2):
                walls[a,b].append(next(i for i in cone if i not in (a,b)))
        assert all(len(v)==2 for v in walls.values())
        rows = set()
        for (a,b),(c,d) in walls.items():
            den = det(self.rays[a],self.rays[b],self.rays[c])
            target = tuple(-x for x in plus(self.rays[c],self.rays[d]))
            row = {a:det(target,self.rays[b],self.rays[c])//den,
                   b:det(self.rays[a],target,self.rays[c])//den,c:1,d:1}
            assert all(sum(row[i]*self.rays[i][j] for i in row)==0 for j in range(3))
            rows.add(tuple(row.get(i,0) for i in self.basis))
        return sorted(rows)

    def k3(self):
        return sum(self.integrate(tuple(sorted(t))) for t in product(range(self.n),repeat=3))

    def c1c2(self):
        return sum(self.integrate(tuple(sorted((i,*ab)))) for i in range(self.n)
                   for ab in combinations(range(self.n),2))


def mori_rays(walls):
    mori = []
    for row in walls:
        assert gcd(*row)==1
        other = [a for a in walls if a != row]
        res = linprog(np.zeros(len(other)), A_eq=np.array(other).T, b_eq=row, method="highs")
        if res.success:
            coeff = [F(v).limit_denominator(10**5) for v in res.x]
            assert min(coeff)>=0 and all(dot(coeff,col)==r for col,r in zip(zip(*other),row))
        else:
            assert res.status==2
            sep = linprog(np.zeros(len(row)), A_ub=[[-x for x in a] for a in other]+[row],
                          b_ub=[0]*len(other)+[-1], bounds=(None,None), method="highs")
            assert sep.success
            y = tuple(F(v).limit_denominator(10**5) for v in sep.x)
            assert dot(y,row)<0 and all(dot(y,a)>=0 for a in other)
            mori.append(row)
    return mori


def tau(fan):
    walls = fan.wall_relations()
    mori = mori_rays(walls)
    dim = len(fan.basis)
    Q = [[sum(fan.integrate(tuple(sorted((i,j,k)))) for k in range(fan.n))
          for j in fan.basis] for i in fan.basis]
    vertices = set()
    for active in combinations(mori,dim):
        mat = Matrix(active)
        if not mat.det():
            continue
        v = tuple(map(F,mat.inv()*Matrix.ones(dim,1)))
        if all(dot(c,v)>=1 for c in mori):
            vertices.add(v)
    value = lambda v: sum(x*dot(row,v) for x,row in zip(v,Q,strict=True))/2
    best = min(map(value,vertices))
    optima = sorted(v for v in vertices if value(v)==best)
    v = optima[0]
    full = [F(0)]*fan.n
    for j,x in zip(fan.basis,v,strict=True):
        full[j]=x
    assert all(dot(c,v)>=1 for c in walls)
    return {"tau":str(best),"J":list(map(str,full)),"vertices":len(vertices),
            "basis_rays":fan.basis,"K_J_squared_matrix":[list(map(integer,r)) for r in Q],
            "optima":len(optima),"mori":mori,"wall_count":len(walls),
            "binding":sum(dot(c,v)==1 for c in mori),
            "all_walls_at_least_one":all(dot(c,v)>=1 for c in walls)}


def fibre_data():
    cones = [tuple(sorted((i,(i+1)%len(FP)))) for i in range(len(FP))]
    fan = Fan(FP,cones)
    degrees = [sum(fan.integrate(tuple(sorted((i,j)))) for j in range(fan.n))
               for i in range(fan.n)]
    supports = {label:[s for s,m in FM.items() if dot(m,p)==-1]
                for label,p in zip(FN,FP,strict=True)}
    return fan, dict(zip(FN,map(int,degrees),strict=True)), supports


def lattice(base,fibre):
    n = base.n
    N = n+fibre.n
    names = {key:n+i for i,key in enumerate(FN)}
    all_rays = tuple(range(N))
    k3 = base.k3()

    @cache
    def top(m):
        return base.integrate(tuple(i for i in m if i<n))*fibre.integrate(tuple(i-n for i in m if i>=n)) if sum(i<n for i in m)==3 else F(0)

    @cache
    def y(m):
        return sum(top(tuple(sorted((*m,k)))) for k in all_rays)

    def tsum(a,b,fn=y):
        return sum(x*z*fn(tuple(sorted((*m,*p)))) for m,x in a.items() for p,z in b.items())

    poly = defaultdict(F)
    for i in range(n):
        for j,c in [(names['e1'],-3),(names['e2'],-2),(names['e4'],-6),
                    (names['u'],-4),(names['v'],1)]+[(k,1) for k in range(n)]:
            poly[tuple(sorted((i,j)))] += c
    poly[tuple(sorted((names['e1'],names['e4'])))] += 5
    g = {m:-3*c/k3 for m,c in poly.items()}
    c2 = dict.fromkeys(combinations(all_rays,2),1)
    x = {m:g.get(m,0)+F(c2.get(m,0),2) for m in g.keys()|c2.keys()}
    sq = {(i,names["e4"]):1 for i in range(n)}
    sq[tuple(sorted((names["e1"],names["e4"])))] = -1
    labels = tuple(combinations_with_replacement(all_rays,2))
    gram = Matrix([[integer(y(tuple(sorted((*a,*b))))) for b in labels] for a in labels])
    basis = hermite_normal_form(gram)
    smith = smith_normal_form(gram,domain=ZZ)
    nonunit = [abs(int(smith[j,j])) for j in range(gram.rows) if abs(smith[j,j])>1]
    pivots = list(basis.T.rref()[1])
    inv = basis[pivots,:].inv()

    def par(a):
        return Matrix([tsum({m:1},a) for m in labels])

    def coords(v):
        c = inv*v[pivots,:]
        assert basis*c==v
        return c

    xp = par(x)
    xc = coords(xp)
    sp = coords(par(sq))
    order = lcm(*(int(z.q) for z in xc))
    x2, x_c2, g2 = tsum(x,x), tsum(x,c2), tsum(g,g)
    # Chern class of an anticanonical hypersurface in the smooth toric product.
    c1 = dict.fromkeys(((i,) for i in all_rays),1)
    c3 = dict.fromkeys(combinations(all_rays,3),1)
    c4 = dict.fromkeys(combinations(all_rays,4),1)
    c1square = {m:1 if m[0]==m[1] else 2 for m in labels}
    chi = tsum(c4,{():1})-tsum(c3,c1)+tsum(c2,c1square)

    cartan = {}
    for label in ("u","e2","e1"):
        d = names[label]
        cartan[label] = [str(tsum(x,{(a,b,d):F(1) for b in range(n)},top))
                         for a in range(n)]
    # X16A 6a4e603, flux.py: Chow expressions for the five standard matter representatives.
    def add(*terms):
        out = defaultdict(int)
        for term in terms:
            for key,value in term.items():
                out[key] += value
        return dict(out)

    def mul(a,b):
        out = defaultdict(int)
        for m,x in a.items():
            for p,y0 in b.items():
                out[tuple(sorted((*m,*p)))] += x*y0
        return dict(out)

    def neg(a):
        return {m:-v for m,v in a.items()}

    u,v,w,e1,e2,e3,e4 = [{(names[name],):1} for name in ("u","v","w","e1","e2","e3","e4")]
    K = {(i,):1 for i in range(n)}
    d_aux = add(K,v,e3)
    surfaces = {"Q":sq,"L/H":add(mul(add(K,neg(e1)),add(K,w)),neg(mul(K,v))),
                "u":mul(add(K,neg(v)),e3),
                "d":add(mul(K,add(K,v)),mul(e2,e3),neg(mul(add(e2,e2,u),d_aux))),
                "e":mul(v,add(K,neg(w)))}
    indices = {k:integer(tsum(g,s)) for k,s in surfaces.items()}
    x_on_matter = {k:integer(tsum(x,s)) for k,s in surfaces.items()}
    assert set(indices.values())=={3}
    return {"rank":basis.cols,"smith":nonunit,"disc":prod(nonunit),
            "x_in_dual":all(t.q==1 for t in xp),
            "x_order":order,"x_minus_SQ_over_3":all(t.q==1 for t in xc-sp/3),
            "x_square":str(x2),"x_c2":str(x_c2),"Wu_even":(x2-x_c2)%2==0,
            "G_square":str(g2),"chi_Y":int(chi),"lambda":str(F(18,k3)),
            "tadpole":str(chi/24-g2/2),"Q_chirality":str(indices["Q"]),
            "chiralities":indices,"x_on_standard_matter_surfaces":x_on_matter,
            "cartan_alpha":cartan,
            "K2Di":[int(sum(base.integrate(tuple(sorted((i,j,k))))
                              for j,k in product(range(n),repeat=2))) for i in range(n)]}


def exceptional_links():
    original = normals(P39)
    base_facets = [set(i for i,v in enumerate(P39) if dot(m,v)==-1) for m in original]
    edge = set.intersection(*(f for f in base_facets if {5,10}<=f))
    chain = sorted(edge,key=lambda i:sum(x*x for x in diff(P39[i],P39[5])))
    assert chain==[5,7,9,10]
    assert [plus(P39[i],P39[k])==tuple(2*x for x in P39[j])
            for i,j,k in zip(chain,chain[1:],chain[2:])]==[True,True]
    assert gcd(*cross(P39[5],P39[10]))==3
    fibre, degree, support = fibre_data()
    d2 = [[-2,1],[1,-2]]
    all_edges = {}
    for a,b in combinations(base_facets,2):
        on = a&b
        if len(on)>2:
            pairs = combinations(sorted(on),2)
            i,j = max(pairs,key=lambda t:sum(x*x for x in diff(P39[t[0]],P39[t[1]])))
            all_edges[f"D{i+1}–D{j+1}"] = {"rays":sorted(k+1 for k in on),
                                            "link_order":gcd(*cross(P39[i],P39[j]))}
    interior_by_facet = [[i+1 for i in sorted(f) if sum(i in g for g in base_facets)==1]
                        for f in base_facets]
    return {"edge_chain_Di":[i+1 for i in chain],"edge_link_H1_order":3,
            "A2_intersection":d2,"A1_intersection":[[-2]],
            "base_singular_edges":all_edges,"base_interior_rays_by_facet":interior_by_facet,
            "fibre_degrees":degree,"fibre_support":support,
            "fibre_contracted":[name for name,d in degree.items() if d==0],
            "fibre_squares":{name:int(fibre.integrate((i,i))) for i,name in enumerate(FN)}}


def flatten_and_restrict(cones, vanish_divisors):
    # Pinned 16A coefficient file read from git archive (ddc1b73).
    datum = json.loads((INPUT/"p39_pinned_sections.json").read_text())
    prime = 32003
    chart_vars = symbols("a b c")
    flat = 0
    disjoint = dict.fromkeys(vanish_divisors,0)
    charts = dict.fromkeys(vanish_divisors,0)
    positive = dict.fromkeys(set(range(1,12))-set(vanish_divisors),0)
    proper = dict.fromkeys(positive,0)
    for cone in cones:
        sections = {name:sum(c*prod(v**(1+dot(m,P39[i]))
                                   for v,i in zip(chart_vars,cone,strict=True))
                             for m,c in zip(datum["M_points"],coeff,strict=True))
                    for name,coeff in datum["coefficients"].items()}

        def empty(gens):
            return list(groebner(gens,*chart_vars,modulus=prime))==[1]

        flat += empty(list(sections.values()))
        for i in vanish_divisors:
            if i-1 in cone:
                charts[i] += 1
                disjoint[i] += empty([sections["s3"],sections["s9"],chart_vars[cone.index(i-1)]])
        for i in positive:
            if i-1 not in cone:
                continue
            positive[i] += 1
            z = chart_vars[cone.index(i-1)]
            a,b = (t for t in chart_vars if t!=z)
            f,g = sections["s3"],sections["s9"]
            minor = f.diff(a)*g.diff(b)-f.diff(b)*g.diff(a)
            proper[i] += empty([f,g,z,minor])
    assert flat==len(cones) and disjoint==charts and proper==positive
    return {"prime":prime,"empty_six_section_charts":flat,"base_charts":len(cones),
            "D_i_disjoint_Q_charts":{i:[disjoint[i],charts[i]] for i in vanish_divisors},
            "D_i_reduced_Q_charts":{i:[proper[i],positive[i]] for i in sorted(positive)}}


def parity_effectivity(fan, J):
    """Necessary section check for Eq. (3.8) of arXiv:1807.01320."""
    dual = normals(fan.rays)
    lattice = boundary(dual)+((0,0,0),)
    adj = {e for c in fan.cones for e in combinations(c,2)}
    vols = [sum(F(J[a])*F(J[b])*fan.integrate(tuple(sorted((i,a,b))))
                for a,b in product(range(fan.n),repeat=2))/2 for i in range(fan.n)]
    rows = []
    for i,j in [p for e in sorted(adj) for p in (e,e[::-1])]:
        # S7=S9=K, W2=D_i, W3=D_j. d3 uses the strongest section constraint.
        mon = [(dot(m,fan.rays[i])+1,dot(m,fan.rays[j])+1) for m in lattice]
        support = [(a,b) for a,b in mon if a>=1 and b>=2]
        if support:
            rows.append({"W2":i,"W3":j,"d3_sections":len(support),
                         "d3_generically_nonzero_on_both_stacks":
                            any(a==1 for a,b in support) and any(b==2 for a,b in support),
                         "volumes_at_QSM_J":[str(vols[i]),str(vols[j])]})
    return rows


def main():
    ks = ks_vertices()
    source_hits = json.loads((INPUT/"results"/"hit_bases.json").read_text())
    facet_data = facet_triangulations(P39)
    p39_cones, = product(*facet_data)
    p39_cones = sorted(t for face in p39_cones for t in face)
    pinned = tuple(t for t in combinations(range(11),3)
                   if SR.isdisjoint(tuple(i+1 for i in p) for p in combinations(t,2)))
    assert tuple(p39_cones)==pinned
    mp = ((0,-2,-1),(0,-3,-2),(1,0,0))
    assert abs(det(*mp))==1
    assert {tuple(dot(row,p) for row in mp) for p in P39}==set(boundary(ks[744]))
    mp_dual = ((-1,-1,-1),(-1,-1,0),(1,2,1))
    assert abs(det(*mp_dual))==1
    assert {tuple(dot(row,p) for row in mp_dual) for p in P39}==set(boundary(normals(ks[743])))
    assert len(ks[39])==5 and len(ks[744])==4
    expected = {2,6,10,18,30,90}
    counts = Counter()
    family_indices = defaultdict(list)
    for idx,verts in enumerate(ks):
        k = 2*len(boundary(normals(verts)))-4
        if k in expected:
            counts[k] += 1
            family_indices[k].append(idx)
    fibre, _, _ = fibre_data()
    cases = [(744, P39, p39_cones, [len(f) for f in facet_data])]
    for hit in source_hits:
        idx = hit["polytope_index_sage"]
        rays = boundary(ks[idx])
        assert rays==tuple(map(tuple,hit["points"]))
        facets = facet_triangulations(rays)
        target = tuple(map(tuple,hit["cones"]))
        reconstructed = {tuple(sorted(t for p in combo for t in p)) for combo in product(*facets)}
        assert target in reconstructed
        cases.append((idx,rays,target,[len(f) for f in facets]))
    out = {"families":dict(counts),"links":exceptional_links(),"cases":{},
           "map_to_744":mp,"map_to_polar_743":mp_dual}
    for idx,rays,cones,facet_counts in cases:
        fan = Fan(rays,cones)
        opt = tau(fan)
        assert fan.k3()==2*len(boundary(normals(rays)))-4
        assert fan.c1c2()==24
        out["cases"][idx] = {"h11":fan.n-3,"K3":int(fan.k3()),"c1c2":int(fan.c1c2()),
                             "K_section_count":len(boundary(normals(rays)))+1,
                             "facet_counts":facet_counts,"cones":cones,"opt":opt,
                             "lattice":lattice(fan,fibre)}
        if idx!=744:
            out["cases"][idx]["parity_effectivity"]=parity_effectivity(fan,opt["J"])
        print(idx,opt["tau"],out["cases"][idx]["lattice"],flush=True)
    k2 = out["cases"][744]["lattice"]["K2Di"]
    out["p39_flatness"] = flatten_and_restrict(p39_cones,[i for i,x in enumerate(k2,1) if x==0])
    scanned = {int(r["index"]):r for r in map(json.loads,(INPUT/"results"/"tau_scan_raw.jsonl").read_text().splitlines())}
    assert all(set(v)=={i for i,r in scanned.items() if r["kbar3"]==k}
               for k,v in family_indices.items())
    (HERE/"independent.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
