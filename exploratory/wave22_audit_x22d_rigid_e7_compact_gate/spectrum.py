"""E7 weight orbits in root coordinates, HRR and character-resolved net indices."""

import itertools
import json
from collections import defaultdict
from fractions import Fraction as F
from functools import reduce
from math import gcd, prod
from pathlib import Path

from sympy import Matrix

EDGES = {(0,1), (1,2), (2,3), (3,4), (4,5), (2,6)}
C = Matrix(7, 7, lambda i,j: 2 if i==j else -int(tuple(sorted((i,j))) in EDGES))
# Pic(Sigma) in the marked h,x1,...,x6 lattice, and compact flux inputs from 21C F001/F006.
MARKED = Matrix([[2,-1,-1,-1,-1,-1,-1], [0,1,0,0,0,0,0], [0,0,1,0,0,0,0], [1,-1,-1,0,0,0,0]])
CUP = Matrix.diag(1,-1,-1,-1,-1,-1,-1)
M = MARKED*CUP*MARKED.T
K = Matrix([-3,1,1,1,1,1,1])
C56 = Matrix([4,-3,0,0,0,0,0])
REMAINDER = Matrix([2,4,6,4,2,1,3])
FLUX2 = {
    "P0": [[0,-3,0,3],[0,-10,4,6],[2,-7,2,-1]],
    "B45": [[0,-1,4,-3],[-2,-2,12,-2],[0,-5,10,3]],
    "C45": [[0,-1,4,-3],[-2,-2,12,-2],[-2,3,2,-5]],
}
FAMILIES = {
    ((0,0),0,F(1)):"e",
    ((0,0),1,F(-1,2)):"L",
    ((1,0),1,F(1,6)):"Q",
    ((0,1),0,F(-2,3)):"u",
    ((0,1),0,F(1,3)):"d",
}
# One chiral multiplet, b1 in SU(5) normalization.
DELTA = {"e":(F(3,5),0,0), "L":(F(3,10),F(1,2),0), "Q":(F(1,10),F(3,2),1),
         "u":(F(4,5),0,F(1,2)), "d":(F(1,5),0,F(1,2))}


def dynkin(weight):
    return tuple(-sum(C[i,j]*weight[j] for j in range(7)) for i in range(7))


def orbit(seed):
    reached = {seed}
    pending = [seed]
    while pending:
        b = pending.pop()
        for i, a in enumerate(dynkin(b)):
            if a:
                v = tuple(x + a*(j==i) for j,x in enumerate(b))
                if v not in reached:
                    reached.add(v)
                    pending.append(v)
    return sorted(reached)


def smith3(rows):
    last = 1
    result = []
    for k in (1,2,3):
        div = reduce(gcd, (int(Matrix([[r[i] for i in cols] for r in rs]).det())
                           for rs in itertools.combinations(rows,k)
                           for cols in itertools.combinations(range(3),k)), 0)
        result.append(div//last if last else 0)
        last = div
    return result


def residue(b, ref, char, order):
    # For a same-SM-representation difference, hypercharge fixes Delta b3.
    # The extended Cartan form extracts the Dynkin labels 4,5,6.
    d = [u-v for u,v in zip(b,ref)]
    full = (0,0,F(6,5)*d[0],*d,0)
    a = dynkin(full)[3:6]
    assert all(F(x).denominator == 1 for x in a)
    return int(sum(x*y for x,y in zip(a,char))) % order


def slots(weights):
    grouped = defaultdict(list)
    for b in weights:
        a = dynkin(b)
        label = ((a[0],a[1]),a[6],F(b[2])*F(5,6)-F(b[3]))
        if label in FAMILIES:
            grouped[FAMILIES[label]].append(tuple(F(x) for x in b[3:6]))
    return grouped


def vector(*args):
    return tuple(map(F,args))


def evaluate(coset, roots, fundamental):
    n,p5,p6 = [Matrix([r])/2 for r in FLUX2[coset]]
    phi = Matrix.vstack(2*n,4*n,6*n,5*n,p5,p6,3*n)
    cartan_flux = -C*phi
    assert all(cartan_flux[i,j]==0 for i in (0,1,2,6) for j in range(4))
    p = cartan_flux[3:6,:]
    theta = p*M
    gens = [list(map(int,theta[:,i])) for i in range(4)]
    assert theta == Matrix(gens).T
    smith = smith3(gens)
    order = prod(smith)
    char = next(k for k in itertools.product(range(order),repeat=3) if gcd(order,*k)==1
                and all(sum(x*y for x,y in zip(k,row))%order==0 for row in gens))

    def index_data(b, hypercharge):
        weight = Matrix([b])
        c1 = weight*p*MARKED
        b3 = F(6,5)*(hypercharge+b[0])
        q = (Matrix([[0,0,b3,*b,0]])*(-C*REMAINDER))[0]
        bulk_index,curve_index = (c1*CUP*K)[0], (c1*CUP*C56)[0]
        assert bulk_index.is_Integer and curve_index.is_Integer
        return int(bulk_index), (c1*CUP*c1.T)[0]-2*q*q, int(curve_index)

    bulk, curve = slots(roots), slots(fundamental)
    by_rep = {}
    for (_,_,hypercharge), rep in sorted(FAMILIES.items(),key=lambda item:item[1]):
        ref = bulk[rep][0]
        indices = [0]*order
        curve_indices = [0]*order
        bulk_rows = []
        curve_rows = []
        for b in bulk[rep]:
            r = residue(b,ref,char,order)
            k,sq,_ = index_data(b,hypercharge)
            plus, minus = (k-sq)/2-1, (-k-sq)/2-1
            assert plus.is_Integer and minus.is_Integer and min(plus,minus)>=0
            indices[r] += k
            bulk_rows.append(dict(weight=list(map(str,b)),residue=r,n=int(plus),nbar=int(minus)))
        for b in curve[rep]:
            r = residue(b,ref,char,order)
            _,_,k = index_data(b,hypercharge)
            curve_indices[r] += k
            curve_rows.append(dict(weight=list(map(str,b)),residue=r,index=k))
        minimum = sum(abs(k+l) for k,l in zip(indices,curve_indices))
        by_rep[rep] = dict(bulk=bulk_rows, curve=curve_rows, bulk_indices=indices, curve_indices=curve_indices,
                           bulk_pairs=sum(row["n"] for row in bulk_rows), min_massless=minimum,
                           excess=minimum-abs(sum(indices)+sum(curve_indices)))

    Q = vector("3/2",1,"1/2")
    D = {"P0":vector("1/2",1,"1/2"), "B45":vector("1/2",0,"1/2"), "C45":vector("1/2",0,"-1/2")}[coset]
    Hu = vector(-3,-2,-1)
    Hd = tuple(-x-y for x,y in zip(Q,D))
    add = lambda *ws: tuple(map(sum,zip(*ws)))
    rpv = residue(add(Q,D,D),(0,0,0),char,order)
    bilinear = residue(add(D,Hu),(0,0,0),char,order)
    mu = residue(add(Hu,Hd),(0,0,0),char,order)
    qqql = residue(add(Q,Q,Q,D),(0,0,0),char,order)
    nu = residue(add(D,Hu,vector("5/2",1,"1/2")),(0,0,0),char,order)
    halfsq = -sum((C*phi*M).multiply_elementwise(phi))/2
    return {"smith":smith,"character":list(char),"cartan_axion_rows":gens,"by_rep":by_rep,
            "protected_exotics":sum(r["excess"] for r in by_rep.values()),
            "delta_b":[str(sum(by_rep[r]["excess"]*DELTA[r][i] for r in by_rep)) for i in range(3)],
            "operator_residues":{"QLd":rpv,"LLe":rpv,"udd":rpv,"LHu":bilinear,"mu":mu,"QQQL":qqql,
                                 "uude":qqql,"LHunu":nu},
            "class_2_quotient_rpv":[rpv%2,rpv%2,rpv%2,bilinear%2] if order==4 else None,
            "vertical_half_square":int(halfsq),
            "remainder_half_square":int((REMAINDER.T*C*REMAINDER)[0]),
            "D3_at_1176":49-int(halfsq)-int((REMAINDER.T*C*REMAINDER)[0])}


def run():
    roots = orbit((2,3,4,3,2,1,2))
    fundamental = orbit(tuple(-C.inv()[:,5]))
    assert (len(roots),len(fundamental)) == (126,56)
    return {c:evaluate(c,roots,fundamental) for c in FLUX2}


if __name__ == "__main__":
    Path(__file__).with_name("spectrum.json").write_text(json.dumps(run(), indent=2, allow_nan=False)+"\n")
