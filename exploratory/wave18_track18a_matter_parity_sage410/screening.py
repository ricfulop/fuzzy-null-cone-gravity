"""Coefficient effectivity and structural coordinate-stratum obstructions."""
from itertools import combinations, permutations
from base import COEFF, add, degrees, fan, monomials, scale, unit
from geometry import Geometry


def forced_singular(geom):
    """Find irreducible torus-orbit closures contained in the universal Jacobian."""
    exponents = [dict(zip(geom.names, (t.count(n) for n in geom.names),strict=True))
                 for i,elements in geom.sections.items() for e in elements
                 for t in [geom.term_names(i,e)]]
    found = set()
    for cone in geom.cones:
        for k in range(1,6):
            for face in combinations(sorted(cone),k):
                if any(set(d) <= set(face) for d in found):
                    continue
                if min(sum(row[n] for n in face) for row in exponents) >= 2:
                    found.add(face)
    return sorted(f for f in found if not any(set(t)<set(f) for t in found))


def candidates(index, a, b):
    k=(1,)*9
    z=(0,)*9
    twists=[z]+[scale(sign,unit(j)) for j in range(9) for sign in (-1,1)]
    base=fan(index)
    seen=set()
    for t7,t9 in [(z,z)]+[(z,t) for t in twists[1:]]+[(t,z) for t in twists[1:]]:
        s7,s9=add(k,t7),add(k,t9)
        basis = base.picard_basis()[1]
        effective_tuple = tuple(tuple(base.to_basis(d,basis)) for d in (s7,s9))
        if effective_tuple in seen:
            continue
        seen.add(effective_tuple)
        ds=degrees(unit(a),unit(b),s7,s9)
        counts={i:len(monomials(base.rays,d,base.cones)) for i,d in ds.items()}
        if not all(counts.values()):
            continue
        g=Geometry(index,a,b,s7,s9)
        fail=forced_singular(g)
        yield t7,t9,counts,fail


if __name__=="__main__":
    import json
    from geometry import dump
    b=fan(410)
    rows=[]
    for a,c in permutations(range(9),2):
        if any({a,c} <= set(j) for j in b.cones):
            g=Geometry(410,a,c)
            if all(g.sections.values()):
                fail=forced_singular(g)
                rows.append(((a,c),fail))
    dump("structural_default.json",rows)
    print("DEFAULT SURVIVORS",[g for g,f in rows if not f],flush=True)
    shifts=[]
    for a,c in ((6,4),(4,6),(2,3),(3,2)):
        options=list(candidates(410,a,c))
        shifts.append(((a,c),options))
        print((a,c),[(a,b) for a,b,s,f in options if not f],flush=True)
    dump("structural_twists.json",shifts)
