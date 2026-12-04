"""Exact intersection and flux probes. The benchmark JSON supplies only base rows."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
import hashlib
import json
import os
from pathlib import Path

from sympy import Matrix, diag, eye, sympify, zeros
from sympy.matrices.normalforms import hermite_normal_form

# KMW Eq. (4.25), using one contribution per unordered triple.
TRIPLES = dict(zip([(0,0,0),(0,0,2),(0,0,3),(0,1,1),(0,1,3),(0,2,2),
                    (0,2,3),(1,1,1),(1,1,3),(1,3,3),(2,2,2),(2,2,3)],
                   [-1,1,-2,1,2,-1,2,-2,-2,-2,1,-2]))
K = Matrix([2,1,2,1])
W = Matrix([1,1,0,0])
CONE = [Matrix(v) for v in [(1,0,1,0),(1,0,1,1),(1,1,0,0),(1,1,1,0),(2,2,0,-1)]]

SURFACES = {
    "P2": (Matrix([[1]]), [3], [[1]]),
    **{f"F{n}": (Matrix([[-n,1],[1,0]]), [2,n+2], [[1,0],[0,1]]) for n in range(4)},
    **{f"dP{n}": (diag(1,*([-1]*n)), [3]+[-1]*n,
                   [list(eye(n+1)[:,i]) for i in range(1,n+1)] +
                   [[1]+[-int(k==i or k==j) for k in range(1,n+1)]
                    for i in range(1,n+1) for j in range(i+1,n+1)]) for n in (2,3)},
}


def kmw_form(d):
    return Matrix(4,4,lambda i,j: sum(d[k]*TRIPLES.get(tuple(sorted((i,j,k))),0)
                                       for k in range(4)))


def pair(a, form, b):
    return (a.T*form*b)[0]


def euler(tri, L, S):
    return (144*tri(L,L,L)-264*tri(L,L,S)+162*tri(L,S,S)-30*tri(S,S,S)+288)/24


def two_equations(A, b):
    """Parametrize every rational solution by a subset of the original coordinates."""
    pivot = A.rref()[1]
    if len(pivot) != 2:
        return None
    free = [i for i in range(A.cols) if i not in pivot]
    inv = A[:, list(pivot)].inv()
    p = zeros(A.cols, 1)
    N = zeros(A.cols, len(free))
    values = inv*b
    variation = -inv*A[:,free]
    for j, i in enumerate(pivot):
        p[i] = values[j]
        N[i,:] = variation[j,:]
    for j, i in enumerate(free):
        N[i,j] = 1
    return p, N, free


def kmw():
    def triple(a, b, c):
        return pair(a,kmw_form(b),c)

    f = Matrix([1,1,10,-8])/2
    ux = kmw_form(15*W-25*K)
    res = kmw_form(W)
    chi = euler(triple,K,W)
    chiral = [-triple(f,K,W),3*triple(f,W,3*K-2*W),2*triple(f,W,5*K-3*W)]
    singlet = 5*triple(f,3*K-2*W,4*K-3*W)
    assert (chi,pair(f,ux,f),chiral,singlet) == (Q(45,2),Q(15,2),[-3,-3,0],-315)
    assert res.det() == -2
    # Since index² divides 2, this rank-four sublattice is primitive.
    # Unimodularity gives complement discriminant 2 and signature gives the sign.
    ds = K-W
    curves = [K,3*K-2*W,5*K-3*W]
    genus = [1+(pair(c,res,c)-pair(c,res,ds))/2 for c in curves]
    points = [pair(K,res,2*K-W),pair(K,res,3*K-2*W)]
    C = curves[2]
    assert genus == [2,21,69] and points == [16,23]
    hyp = Matrix([2,4,6,3])
    cartan = Matrix(4,4,lambda i,j: 2 if i==j else -1 if abs(i-j)==1 else 0)
    coefficient = Q(pair(hyp,cartan,hyp),25)
    assert coefficient == Q(6,5)

    # Necessary pairings of s*D, at the prime 5 only.
    # If F=u/50, integrality of these shifted pairings forces P*u=0 mod 25.
    # The matrix is 2*A below; det(A) is a 5-adic unit.
    P = kmw_form(6*W-10*K)
    assert (P/2).det()%5 != 0
    # For denominator 50 this strengthens the coprime-to-25 claim to a global
    # exclusion throughout (1/50)Z^4. In fact the same argument applies at any
    # finite rational denominator using the valuation at 5.
    A = Matrix.vstack((res*K).T,(res*W).T)
    p,N,free = two_equations(A, Matrix([3,5]))
    assert (A*f) == Matrix([3,5])
    p50 = 50*p
    counts = {m: {"D3_integral":0, "shifted_square_integral":0,
                  "D3_nonnegative":0,"D3_nonnegative_Dterm":0} for m in (0,1,2,5)}
    shifted_linear = kmw_form(30*W)*W - 84*res*K + 60*kmw_form(K)*K
    dterm = Matrix.vstack(*(v.T*ux for v in CONE))
    retained = 0
    witness = []
    for u in product(range(-800,801,25),repeat=2):
        un = p50+N*Matrix(u)
        if any(x.q != 1 for x in un) or any(x%25 for x in P*un):
            continue
        f0 = un/50
        tad = pair(f0,ux,f0)
        correction = (shifted_linear.T*f0)[0]
        d = dterm*f0
        is_primitive = min(d)<0<max(d) or not any(d)
        retained += 1
        for m,data in counts.items():
            y = coefficient*m*m
            d3 = chi-tad-y
            square = 2*(tad+y)+correction+165
            data["D3_integral"] += Q(d3).denominator == 1
            data["shifted_square_integral"] += Q(square).denominator == 1
            data["D3_nonnegative"] += bool(d3 >= 0)
            data["D3_nonnegative_Dterm"] += bool(d3 >= 0 and is_primitive)
            if m==5 and d3>=0 and is_primitive:
                witness.append([list(map(str,f0)), str(tad), str(d3), list(map(str,d))])
    assert retained > 0
    assert all(counts[m][key] == 0 for m in (1,2)
               for key in ("D3_integral","shifted_square_integral"))
    assert chi-25*coefficient == -Q(15,2)
    assert counts[5]["D3_nonnegative"]

    return {"chi_over_24": str(chi), "tadpole": "15/2", "N_D3":15, "chiral": list(map(int,chiral)),
            "singlets": int(singlet), "Dterm": [str(pair(j,ux,f)) for j in CONE],
            "base_intersections": list(map(int,[triple(K,K,K),triple(K,K,W),triple(K,W,W),triple(W,W,W)])),
            "restriction_det": int(res.det()), "root_square":-2,
            "pairing_half_det_mod5":int((P/2).det()%5),
            "search_radius_free_numerators":800, "prime5_pass_count":retained, "counts":counts,
            "m5_interior_sign_witnesses":witness,
            "m5_hypercharge_tadpole":30, "m5_baseline_N_D3":-15,
            "m5_required_UX_tadpole_max":"-15/2",
            "genera":list(map(int,genus)), "yukawa_points":list(map(int,points)),
            "higgs_degree":int(genus[2]-1), "higgs_minus_5root_square":int(pair(C,res,C)-50)}


def triplet_nef():
    """Check every possible del Pezzo embedding of (D,M) with the KMW invariants."""
    lattice = diag(1,-1,-1,-1,-1)
    antican = Matrix([3,-1,-1,-1,-1])
    curves = [eye(5)[:,i] for i in range(1,5)]
    curves.extend(eye(5)[:,0]-curves[i]-curves[j] for i in range(4) for j in range(i+1,4))
    # If b_i are signed exceptional coordinates, Cauchy gives
    # (3a-7)^2 <= 4(a^2-9), hence a=4 or 5 and |b_i|<=4.
    candidates = [Matrix(v) for v in product((4,5),*([range(-4,5)]*4))
                  if v[0]**2-sum(x*x for x in v[1:])==9 and 3*v[0]+sum(v[1:])==7]
    # For the roots Cauchy instead gives 5a^2<=8.
    roots = [Matrix(v) for v in product(range(-1,2),*([range(-1,2)]*4))
             if v[0]**2-sum(x*x for x in v[1:])==-2 and 3*v[0]+sum(v[1:])==0]
    slacks = []
    for d in candidates:
        for m in roots:
            if pair(d,lattice,m):
                continue
            divisor = 2*d+3*antican-5*m
            assert pair(divisor,lattice,divisor)==115
            slacks.append(min(pair(divisor,lattice,e) for e in curves))
    assert len(roots)==20 and slacks and min(slacks)==0
    return {"possible_D":len(candidates), "roots":len(roots), "orthogonal_pairs":len(slacks),
            "minimum_on_Mori_rays":int(min(slacks)), "nef_big_square":115}


def bundle(row):
    form,c1,mori = SURFACES[row["X"]]
    t = Matrix(row["T"])
    k = Matrix(c1)
    L = Matrix([2,*list(k+t)])
    S = Matrix([sympify(x) for x in row["S"]])
    # In the quotient ring z(z+T)=0, integrate by subtracting its
    # section values and dividing by T, expanded to avoid division by a class.
    def tri(a,b,c):
        x,y,z = (v[0] for v in (a,b,c))
        u,v,w = (d[1:,:] for d in (a,b,c))
        return (x*y*z*pair(t,form,t)-x*y*pair(t,form,w)
                -x*z*pair(t,form,v)-y*z*pair(t,form,u)
                +x*pair(v,form,w)+y*pair(u,form,w)+z*pair(u,form,v))

    dim = len(L)
    U = [eye(dim)[:,i] for i in range(dim)]
    h = 15*S-25*L
    A = Matrix([[tri(a,V,S) for a in U] for V in (L,S)])
    B = Matrix([[tri(a,b,h) for b in U] for a in U])
    # HNF gives an exact lattice consistency test even when a preselected
    # 2x2 minor vanishes. Here F=integral_vector-S/2.
    b = Matrix([-3,-5])+A*S/2
    budget = euler(tri,L,S)
    out = {"X":row["X"], "T":row["T"], "S":row["S"], "family":row["family"],
           "chi_over_24":str(budget), "in_track_lattice_box":bool(row["n_three_generation_fluxes_in_box"]),
           "track_minimum":row.get("min_selfdual_dterm_tadpole")}
    assert budget == Q(row["chi_over_24"])
    if any(x.q != 1 for x in b):
        return dict(out, lattice=False)
    A, b = A.applyfunc(int), b.applyfunc(int)
    if hermite_normal_form(A) != hermite_normal_form(A.row_join(b)):
        return dict(out, lattice=False)
    out["lattice"] = True
    if not out["in_track_lattice_box"]:
        out["track_fixed_pivot_determinant"] = int(A[:,-2:].det())
        representative = Matrix([-3,-2,0,11,0])
        assert A*representative == b
        out["integral_offset_witness"] = list(map(int,representative))
    param = two_equations(A,b)
    if param is None:
        return dict(out, proof="rank_deficient_unresolved")
    p,N,_ = param
    p -= S/2
    G = N.T*B*N
    if G.rows and not all(G[:i,:i].det() > 0 for i in range(1,G.rows+1)):
        return dict(out, proof="noncoercive_unresolved")

    # For each possible J ray, impose D-term by its min/max on extremal rays.
    # Enumerate all rays after changing to the nef-section variable; use
    # exact active sets for the inequalities Jz>=0, Jbase and Jbase-Jz*T nef.
    from itertools import combinations
    inequalities = [Matrix([[1]+[0]*(dim-1)])]
    for curve in mori:
        cp = Matrix(curve).T*form
        inequalities.extend([Matrix([[0,*list(cp)]]),Matrix([[-(cp*t)[0],*list(cp)]])])
    H = Matrix.vstack(*inequalities)
    rays = set()
    for rows in combinations(range(H.rows),dim-1):
        null = H[list(rows),:].nullspace()
        if len(null)==1:
            for ray in (null[0],-null[0]):
                if min(H*ray)>=0:
                    rays.add(tuple(ray/sum(abs(v) for v in ray)))
    assert Matrix(list(rays)).rank() == dim

    shift = -G.inv()*N.T*B*p if G.rows else zeros(0,1)
    lower = pair(p,B,p) - (pair(shift,G,shift) if G.rows else 0)
    limit = max(budget,Q(out["track_minimum"] or 0))
    out["continuous_lower_bound"] = str(lower)
    out["searched_through"] = str(limit)
    accepted = []
    points = 0
    if lower<=limit:
        widths = []
        for i in range(G.rows):
            r2 = (limit-lower)*G.inv()[i,i]
            floor = shift[i].p//shift[i].q
            radius = isqrt(int(r2))+2
            widths.append(range(floor-radius,floor+radius+1))
        for point in product(*widths):
            v = Matrix(len(point),1,point)
            f = p+N*v
            q = pair(f,B,f)
            if q<0 or q>limit or any(x.q != 1 for x in f+S/2):
                continue
            points += 1
            d = [pair(Matrix(ray),B,f) for ray in rays]
            if min(d)<0<max(d) or not any(d):
                accepted.append((q,tuple(f)))
    out.update(proof="ellipsoid_exhausted", admissible_at_nonnegative_tadpole_budget=any(q<=budget for q,f in accepted),
               points_below_limit=points)
    if accepted:
        q,f = min(accepted)
        out.update(exact_minimum=str(q), best_flux=list(map(str,f)), deficit=str(budget-q))
    return out


def scan():
    src = Path(os.environ.get("TRACK15D_DATA", "/Users/ricfulop/.local/share/openresearch/files/"
                              "scratch-db17dab4/wave15-track15d-ftheory-benchmark-2026-12-02"))
    data = (src/"candidate_scan.json").read_bytes()
    rows = [bundle(row) for row in json.loads(data)["rows"]]
    return {"source_sha256":hashlib.sha256(data).hexdigest(), "rows":rows, "row_count":len(rows),
            "unique_geometries":len({(r["X"],tuple(r["T"]),tuple(r["S"])) for r in rows}),
            "in_track_box":sum(r["in_track_lattice_box"] for r in rows),
            "exact_lattice_consistent":sum(r["lattice"] for r in rows),
            "unresolved":sum(r.get("proof","").endswith("unresolved") for r in rows),
            "tadpole_pass":sum(r.get("admissible_at_nonnegative_tadpole_budget",False) for r in rows)}


if __name__ == "__main__":
    print(json.dumps({"kmw":kmw(),"triplet_nef":triplet_nef(),"scan":scan()},indent=2,allow_nan=False))
