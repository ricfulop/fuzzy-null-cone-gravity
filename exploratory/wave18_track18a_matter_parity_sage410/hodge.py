"""Toric character cohomology generalizing 17A 25897e0 hodge.py to five dimensions."""
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import ceil, floor

import numpy as np
from sympy import Matrix, QQ
from sympy.polys.matrices import DomainMatrix


class Cohomology:
    def __init__(self,geom):
        self.n = len(geom.names)
        self.rays = np.array([geom.rays[n] for n in geom.names],dtype=np.int64)
        self.faces = [sorted({sum(1 << geom.names.index(n) for n in comb)
                              for cone in geom.cones
                              for comb in combinations(sorted(cone),k)})
                      for k in range(6)]
        self.maps = []
        for inds in combinations(range(self.n),5):
            a=Matrix(self.rays[list(inds),:].tolist())
            if a.det():
                inv = a.inv()
                self.maps.append((inds,inv))

    @cache
    def reduced(self,mask):
        if mask==0:
            return (1,0,0,0,0,0)
        faces = [[f for f in collection if f & mask == f] for collection in self.faces]
        rank=[0,1]
        for k in range(2,6):
            ix={f:i for i,f in enumerate(faces[k-1])}
            entries={}
            for j,f in enumerate(faces[k]):
                bits=[1 << k for k in range(self.n) if (1 << k)&f]
                for l,bit in enumerate(bits):
                    entries[ix[f ^ bit],j]=QQ((-1)**l)
            mat=DomainMatrix.from_dok(entries,(len(ix),len(faces[k])),QQ)
            rank.append(mat.rank())
        rank.append(0)
        return tuple(len(faces[k])-rank[k]-rank[k+1] for k in range(6))

    @cache
    def ambient(self,d):
        # A contributing sign region must be bounded: an unbounded rational
        # recession direction would yield infinitely many contributing weights.
        # Every vertex of every bounded region has five independent tight
        # hyperplanes. Strict signs on integral points are represented by <= -1.
        lo=[0]*5
        hi=[0]*5
        for inds,inv in self.maps:
            for k,row in enumerate(inv.tolist()):
                center=-sum(v*d[i] for i,v in zip(inds,row,strict=True))
                lo[k]=min(lo[k],ceil(center-sum(max(v,0) for v in row)))
                hi[k]=max(hi[k],floor(center-sum(min(v,0) for v in row)))
        weights=np.array(list(product(*(range(a,b+1) for a,b in zip(lo,hi,strict=True)))),
                         dtype=np.int64)
        # Bounding box is tiny; int64 safety is explicit for all intermediate sums.
        assert max(map(abs,lo+hi))*int(np.abs(self.rays).max())*5+max(map(abs,d)) < 2**60
        signs=(weights @ self.rays.T + np.array(d,dtype=np.int64)) < 0
        counts=Counter((signs @ (1 << np.arange(self.n,dtype=np.int64))).tolist())
        return tuple(sum(n*self.reduced(mask)[k] for mask,n in counts.items()) for k in range(6))

    def restriction(self,d):
        a=self.ambient(d)
        b=self.ambient(tuple(t-1 for t in d))
        return [list(b),list(a)]


def diagnostics(geom):
    h=Cohomology(geom)
    shifts={"O":(0,)*h.n,"P":(1,)*h.n}
    shifts.update({name:tuple(int(j==i) for j in range(h.n))
                   for i,name in enumerate(geom.names)})
    return {k:h.restriction(v) for k,v in shifts.items()}


if __name__=="__main__":
    from geometry import Geometry,dump
    import sys
    row=tuple(map(int,sys.argv[1:])) or (410,6,4)
    data=diagnostics(Geometry(*row))
    print(data,flush=True)
    dump("hodge_cohomology.json",data)
