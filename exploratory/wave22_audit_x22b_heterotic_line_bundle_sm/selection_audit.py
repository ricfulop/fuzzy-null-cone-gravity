"""Independent character projection, charge lattices, and operator comparisons."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import gcd, log

from sympy import Matrix, ZZ
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from reproduce import (
    DIAG, ZERO, add, ambient, bundle_invariants, bundle_str, characters, dot, field_content,
    i3, koszul, scale, sectors, slope, spectrum, topology, unit,
)


def anomaly(f):
    weights = {"Q": 2, "u": 1, "d": 1, "T": 1}
    return add(ZERO, *(scale(weights[r]*n, q) for (r,q), n in f.items() if r in weights))


def instantons(ks):
    rows = tuple(zip(*ks))
    return rows + (tuple(sum(k)//2 for k in ks),)


@lru_cache(maxsize=None)
def exact_solver(rows):
    H = hermite_normal_form(Matrix(rows).T)
    pivots = tuple(max(i for i in range(5) if H[i,j]) for j in range(H.cols))
    cols = tuple(tuple(map(int, H[:,j])) for j in range(H.cols))

    def contains(q):
        for p, col in reversed(tuple(zip(pivots, cols))):
            m, residue = divmod(q[p], col[p])
            if residue:
                return False
            q = add(q, scale(-m, col))
        return not any(q)

    return contains


def remnant(rows):
    diagonal = smith_normal_form(Matrix(rows), domain=ZZ).diagonal()
    return {"u1": 5-sum(bool(d) for d in diagonal), "finite": [abs(int(d)) for d in diagonal if abs(d) > 1]}


def perturbative(vevs):
    # For root charges, a nonnegative integer solution exists iff a flow from
    # net supply to net demand exists. Arcs are uncapacitated.
    forward = tuple((q.index(1), q.index(-1)) for q in vevs)
    cuts = tuple(set(indices) for n in range(1, 5) for indices in combinations(range(5), n))
    closed = tuple(c for c in cuts if not any(a in c and b not in c for a,b in forward))

    def allowed(q):
        total, rem = divmod(sum(q), 5)
        return not rem and all(sum(total-q[i] for i in c) <= 0 for c in closed)

    return allowed


def matter_ops(f, hd):
    fields = {r: [q for (role,q), n in f.items() if role == r for _ in range(n-int(role=="D" and q==hd))]
              for r in ("Q","u","e","d","D","Hu")}
    Q, U, E, D, L, HU = (fields[r] for r in ("Q","u","e","d","D","Hu"))
    return {
        "QLd": {add(q,l,d) for q,l,d in product(Q,L,D)},
        "LLe": {add(l,m,e) for (l,m),e in product(combinations(L,2),E)},
        "udd": {add(u,d,b) for u,(d,b) in product(U,combinations(D,2))},
        "LHu": {add(l,h) for l,h in product(L,HU)},
        "QQQL": {add(*qs,l) for qs,l in product(combinations_with_replacement(Q,3),L)
                 if len(set(qs))>1 or Q.count(qs[0])>1},
        "udue": {add(u,d,v,e) for (u,v),d,e in product(combinations(U,2),D,E)},
        "Yu": {add(q,u,h) for q,u,h in product(Q,U,HU)},
        "Yd": {add(q,hd,d) for q,d in product(Q,D)},
        "mu": {add(h,hd) for h in HU},
    }


THREE = ("QLd","LLe","udd")


def allowed_by_op(ops, rule):
    return {k: sorted(q for q in v if rule(q)) for k,v in ops.items()}


def is_tier_a(ops, rule):
    return not any(rule(q) for r in THREE for q in ops[r])


def kernel(ks):
    (v,) = Matrix((*tuple(zip(*ks)), DIAG)).nullspace()
    den = prod_denominators(v)
    nums = [int(x*den) for x in v]
    return tuple(x//gcd(*nums) for x in nums)


def prod_denominators(entries):
    from math import lcm
    return lcm(*(int(x.q) for x in entries))


def charge_scan(name, ks, configs):
    th = kernel(ks)
    base = (DIAG,) + instantons(ks)
    p0, pair_counts = 0, Counter()
    backgrounds = {}
    for ts,w,f in configs:
        signature = tuple(sorted(f.items()))
        backgrounds.setdefault(signature, (ts,w))
        weights = [dot(q,th) for (r,q),n in f.items() if r!="S" for _ in range(n)]
        assert dot(th, anomaly(f)) == 0
        hd_choices = [q for (r,q),n in f.items() if r=="D" and n>f.get(("d",q),0)]
        rows = base + (anomaly(f),)
        e0 = exact_solver(rows)
        p0 += any(is_tier_a(matter_ops(f,hd), e0) for hd in hd_choices)
        if name not in ENHANCED:
            assert any(weights)
    surviving = set()
    sample_exotic = {}
    sample_theta = {}
    charged_singlets = set()
    for items, (ts,w) in backgrounds.items():
        f = dict(items)
        hd_choices = [q for (r,q),n in f.items() if r=="D" and n>f.get(("d",q),0)]
        rows = base + (anomaly(f),)
        singlets = [q for r,q in f if r=="S"]
        plus = [q for q in singlets if dot(q,th)>0]
        minus = [q for q in singlets if dot(q,th)<0]
        for (r,q), n in f.items():
            if r != "S":
                sample_theta.setdefault(r,set()).add(dot(q,th))
                if name in ENHANCED and dot(q,th):
                    sample_exotic[r, q] = n
            elif dot(q,th):
                charged_singlets.add((q, n))
        for hd in hd_choices:
            ops = matter_ops(f,hd)
            for p,m in product(plus,minus):
                pair_counts["tested"] += 1
                rr = rows + (p,m)
                if not is_tier_a(ops, exact_solver(rr)):
                    continue
                pair_counts["survivors"] += 1
                # Include every extra VEV support. A larger charge lattice can
                # never restore tier A if a smaller one already fails.
                for count in range(len(singlets)-1):
                    for extra in combinations([s for s in singlets if s not in (p,m)], count):
                        vevs = tuple(sorted((p,m,*extra)))
                        r2 = rows + vevs
                        solver = exact_solver(r2)
                        if is_tier_a(ops, solver):
                            yes = allowed_by_op(ops, solver)
                            surviving.add((vevs, tuple(len(yes[x]) for x in ("Yu","Yd","QQQL","udue","LHu")),
                                           tuple(remnant(r2)["finite"])))
    duplicate_lift_equal = [{"pair": [i+1,j+1], "equal": all(ts[i]==ts[j] for ts,_,_ in configs)}
                            for i,j in combinations(range(5),2) if ks[i]==ks[j]]
    return {"theta": th, "ranks": remnant(base), "split_tier_a": p0,
            "unique_full_spectra": len(backgrounds), "opposite_pairs": dict(pair_counts),
            "surviving_supports": sorted(surviving), "duplicate_lifts": duplicate_lift_equal,
            "enhanced_sm_weights": sorted((r,q,n) for (r,q),n in sample_exotic.items()),
            "theta_sm_charges": {r: sorted(v) for r,v in sample_theta.items()},
            "charged_singlets": sorted(charged_singlets)}


ENHANCED = {"m1", "m4", "m8"}


def orbit_structure(configs):
    sets = {w: {ts for ts,v,_ in configs if w==v} for w in (1,2,3)}
    translations = set.intersection(*[{tuple(a^b for a,b in zip(min(s),ts)) for ts in s} for s in sets.values()])
    stabilizers = {u for u in translations if all({tuple(a^b for a,b in zip(u,t)) for t in s} == s
                                                  for s in sets.values())}
    gl = [{0:0, **dict(zip((1,2,3),p))} for p in product((1,2,3),repeat=3) if len(set(p))==3]
    labels = [g for g in gl if all({tuple(g[i] for i in t) for t in s} == sets[g[w]]
                                  for w,s in sets.items())]
    equal_pairs = [[i+1,j+1] for i,j in combinations(range(5),2)
                   if all(t[i]==t[j] for s in sets.values() for t in s)]
    return {"equal_twist_pairs":equal_pairs, "per_w": {w:len(s) for w,s in sets.items()}, "translations": len(stabilizers),
            "label_permutations": len(labels), "single_orbit": len(stabilizers)==64 and len(labels)==6}


def bcl_anomalies(fields, ux):
    dims = {"Q":6, "u":3, "e":1, "d":3, "D":2, "Hu":2, "S":1}
    y6 = {"Q":1, "u":-4, "e":6, "d":2, "D":-3, "Hu":3, "S":0}
    su3 = {"Q":2, "u":1, "d":1}
    su2 = {"Q":3, "D":1, "Hu":1}
    out = {"ux":[0]*6, "bl":[0]*6}
    for (r,q), n in fields.items():
        for kind,c in (("ux",dot(ux,q)), ("bl",Fraction(2*y6[r]-3*dot(ux,q),15))):
            delta = [su3.get(r,0)*c, su2.get(r,0)*c, dims[r]*y6[r]**2*c,
                     dims[r]*y6[r]*c**2, dims[r]*c**3, dims[r]*c]
            out[kind] = [x+n*y for x,y in zip(out[kind],delta)]
    return {k:list(map(int,v)) for k,v in out.items() if all(x==0 for x in v)}


def min_classes(ops, ks, vevs):
    t = (Fraction(2), Fraction(1), Fraction(3), Fraction(2,3))
    # Bound by an explicit cap on the *action*. Every class below the cap
    # is enumerated. Maps from P1 lift through the finite étale cover.
    limit = 14
    candidates = []
    for w in product(*(range(int(limit/x)+1) for x in t)):
        area = dot(t,w)
        if 0 < area <= limit:
            candidates.append((area, w, tuple(dot(k,w) for k in ks)))
    out = {}
    pert = perturbative(vevs)
    for sign in (1,-1):
        results = {}
        for role in ("QLd","udd","QQQL","udue","Yd"):
            vals = {}
            for q in sorted(ops[role]):
                match = next(((str(area), w) for area,w,c in sorted(candidates)
                              if pert(add(q,scale(sign,c)))), None)
                assert match is not None
                vals[bundle_str(q)] = match
            results[role] = vals
        minima = {r: min(Fraction(a) for a,w in vals.values()) for r,vals in results.items()}
        out[str(sign)] = {
            "per_charge": results,
            "lambda_dim4": -log(2e-25)/float(minima["QLd"]+minima["udd"]),
            "lambda_dim5": -log(1e-10)/float(minima["QQQL"]),
        }
    return out


def bcl(ks, table):
    f = field_content(sectors(ks),table,(0,)*5,1)
    hd = add(unit(1),unit(3))
    ops = matter_ops(f,hd)
    rows = (DIAG,) + instantons(ks) + (anomaly(f),)
    vevs = tuple(add(unit(a),scale(-1,unit(b))) for a,b in [(1,0),(3,0),(3,2),(1,2)])
    # Q4^4 d25^4 e4^-4 u2^-3 S21^-1.
    witness = add(scale(4,unit(3)),scale(4,add(unit(1),unit(4))),
                  scale(-4,unit(3)),scale(-3,unit(1)),scale(-1,vevs[0]))
    y6 = 4 + 8 - 24 + 12
    assert y6==0 and (4+4-4-3)%2==1
    ux = (-1,-1,-1,-1,4)
    p = {}
    for n in (3,4):
        rr = rows + vevs[:n]
        p[n] = {"remnant":remnant(rr), "parity_witness_allowed":exact_solver(rr)(witness),
                "exact":{r:len(v) for r,v in allowed_by_op(ops,exact_solver(rr)).items()},
                "pert":{r:len(v) for r,v in allowed_by_op(ops,perturbative(vevs[:n])).items()}}
    from sympy import Rational
    t = (2,1,3,Rational(2,3))
    mu = tuple(dot(k,slope(t)) for k in ks)
    return {"vev_cases":p,"parity_witness_charge":witness,
            "ux_inst": sorted({dot(ux,q) for q in instantons(ks)}),
            "ux_vevs": [dot(ux,q) for q in vevs], "anomalies":bcl_anomalies(f,ux),
            "bl_charged_singlets": sorted((dot(ux,q),n) for (r,q),n in f.items() if r=="S" and dot(ux,q)),
            "shared_with_both_dim5":ops["Yd"]<=ops["QQQL"] & ops["udue"],
            "bcl_d_terms":{"slopes":list(map(str,mu)),
                           "vev_squares":["44/3","20/3","64/3"],
                           "match":add(mu,scale(Rational(44,3),vevs[0]),scale(Rational(20,3),vevs[1]),scale(Rational(64,3),vevs[2]))==ZERO},
            "min_classes":min_classes(ops,ks,vevs[:3]),
            "published_singlets":sum(n for (r,q),n in f.items() if r=="S")}


def analyse(data,poly):
    models = {m:tuple(map(tuple,ks)) for m,ks in data["models"].items()}
    ks_test = models["bcl_v0"]
    regular = [(0,2,0,0)]*4
    reduced = [(0,0,0,0)]+[(0,1,1,0)]*3
    assert list(map(tuple,koszul(ks_test[1],poly))) == regular
    assert koszul(add(ks_test[1],ks_test[3]),poly) == list(map(list,reduced))
    ref = {tuple(map(int,k.split(","))):v for k,v in data["reference"].items()}
    table = {k:koszul(k,poly) for k in ref}
    published_dims = {
        (1,):8, (3,):4, (1,3):3, (1,4):4, (3,4):8,
    }
    assert all(sum(row[1] for row in table[add(*(ks_test[i] for i in key))])==n
               for key,n in published_dims.items())
    for a,b,n in [(1,0,12),(3,0,12),(1,2,20),(3,2,4),(1,4,12)]:
        assert sum(r[1] for r in table[add(ks_test[a],scale(-1,ks_test[b]))])==n
    assert sum(r[1] for r in table[scale(-1,add(ks_test[1],ks_test[3]))])==3
    mismatches = [bundle_str(k) for k in table if table[k]!=ref[k]]
    active_blocks = []
    for k in table:
        src = tuple(d-2 for d in k)
        a, aa = ambient(src)
        b, bb = ambient(k)
        if a is not None and a==b:
            for ch,(left,right) in enumerate(zip(characters(src,aa),characters(k,bb))):
                if left and right:
                    active_blocks.append(len(right)-table[k][ch][a] == min(len(left),len(right)))
    rows = {}
    for name,ks in models.items():
        cfgs,nh2 = spectrum(ks,table)
        row = {"bundle":bundle_invariants(ks),"matter_pass":len(cfgs),"triplet_free_nh2":nh2}
        if cfgs:
            row |= {"orbits":orbit_structure(cfgs),"selection":charge_scan(name,ks,cfgs)}
        rows[name] = row
    higgsing = {}
    for name,t,value,edges in (
        ("m4",(10,9,45,45),360,[(1,3),(1,4)]),
        ("m8",(2,2,2,1),16,[(2,4),(3,4)]),
    ):
        ks = models[name]
        ts,w,f = spectrum(ks,table)[0][0]
        vevs = tuple(add(unit(a),scale(-1,unit(b))) for a,b in edges)
        mu = tuple(dot(k,slope(t)) for k in ks)
        allowed_pert = perturbative(vevs)
        no_pert_tadpole = not any(allowed_pert(q) for r,q in f if r=="S")
        assert all(f["S",q]>=2 for q in vevs)
        assert add(mu,*(scale(value,v) for v in vevs))==ZERO and no_pert_tadpole
        higgsing[name] = {"vevs":vevs,"slopes":mu,"squares":value,"point":t,
                          "perturbative_tadpoles_forbidden":no_pert_tadpole}
    return {"topology":topology(), "higgsing":higgsing, "maximal_blocks":sum(active_blocks), "active_blocks":len(active_blocks),
            "n_rows":len(table),"cohomology":{bundle_str(k):v for k,v in table.items()},
            "index_checks":sum(all(sum((-1)**i*n for i,n in enumerate(v))==i3(k)//4
                                  for v in table[k]) for k in table),
            "mismatches":mismatches,"models":rows,"bcl_na":bcl(ks_test,table)}
