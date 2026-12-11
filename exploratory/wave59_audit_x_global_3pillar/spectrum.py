"""Enumerate the target's finite catalog from field representations."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import gcd, sqrt
import json

import numpy as np

from intersection import A48, AS, HIGGS, TOP, ORIG_B, ORIG_C, charged_increment, evolve

GEN = [(3,2,1), (-3,1,-4), (-3,1,2), (1,2,-3), (1,1,6), (1,1,0)]
FAMILY = {"Q":(3,2,1), "D":(3,1,-2), "U":(3,1,4),
          "L":(1,2,-3), "E":(1,1,-6), "N":(1,1,0)}
S = (1,1,0,1)
P = (1,1,0,2)
H = (1,2,3,2)
C = (1,2,-3,2)
TRIP = (1,3,0,1)
OCT = (8,1,0,1)


def pairs(content):
    fields = []
    for c in content:
        a,b,y = FAMILY[c]
        fields += [(a,b,y), (-a if abs(a)==3 else a,b,-y)]
    return fields


def solutions(n, bound):
    charges = [q for q in range(-bound,bound+1) if q]
    def moments(row):
        return sum(row), sum(q**3 for q in row)
    grouped = defaultdict(list)
    for second in combinations_with_replacement(charges,n-n//2):
        grouped[moments(second)].append(second)
    result = set()
    for first in combinations_with_replacement(charges,n//2):
        a,b = moments(first)
        for second in grouped[-a,-b]:
            if first[-1] > second[0]:
                continue
            row = first + second
            if any(-q in row for q in row) or gcd(*row)!=1:
                continue
            result.add(min(row,tuple(-q for q in row[::-1])))
    return sorted(result)


def catalog():
    cq = pairs("QQDD")
    bs = [S,P,H,H]
    rows = {
        "A01": ([],[],True,False),
        "A02": ([],[S],True,True),
        "A03": (cq,bs,True,True),
        "B01": ([],[S]*68,True,True),
        "B02": ([],[P]*34,True,True),
        "B03": ([],[H]*17,True,True),
        "B04": ([],[OCT]*4+[TRIP]*12,True,True),
        "B05": (cq,bs+[S]*129,True,True),
        "B06": (cq,bs+[TRIP]*43,True,True),
        "B07": (cq,bs+[S]*128,True,True),
        "B08": ([(8,1,0),(1,3,0),(1,1,0),(1,2,3),(1,2,-3)],
                [C]+[(a,b,y,2) for a,b,y in GEN]*3,True,True),
        "B09": (cq,bs+[S]*478,True,True),
    }
    for i in range(1,4):
        rows[f"C{i:02}"] = (GEN*i,[S],i==3,True)
    dio = [(n,q) for n,b in ((5,20),(6,16)) for q in solutions(n,b)]
    for i,(n,q) in enumerate(dio[:12],4):
        rows[f"C{i:02}"] = ([(1,1,c) for c in q],[S],n==6 and len(set(q))<n,True)
    controls = [[(1,2,0)],[(1,2,0)]*3,[(3,1,0)],[(1,1,6)],
                [(1,1,3)]*2+[(1,1,-6)],[(1,2,3)]*2+[(1,1,-6)]*2]
    for i,f in enumerate(controls,16):
        rows[f"C{i}"] = (f,[],i==17,True)
    patterns = ("D DD DDD U UU Q QQ QQQ QQQQ L LL LLL E EEE NNN DL DDLL DDDLLL QUE "
                "QQUUEE QD QQDD QQQDDD QDLE QQD QDD QDD QQDD QUD QD DL QQDD").split()
    extras = {27:[S,H,H],28:[S,H,H,H],30:[S]*104,31:[S]*88,32:[S]*11}
    for i,pattern in enumerate(patterns,1):
        rows[f"D{i:02}"] = (pairs(pattern),extras.get(i,[S]),True,True)
    return rows, dio


def anomaly(fs):
    terms = []
    for a,b,y in fs:
        color = abs(a)
        i3_twice = {1:0,3:1,8:6}[color]
        i2_twice = {1:0,2:1,3:4}[b]
        cubic = 0 if color!=3 else a//3
        terms.append((b*cubic,b*i3_twice*y,color*i2_twice*y,color*b*y**3,
                      color*b*y,color*i2_twice))
    sums = [sum(component) for component in zip(*terms)]
    sums[-1] %= 2
    return sums


def gauge(fs, bs):
    b, c = ORIG_B.copy(), ORIG_C.copy()
    for a,d,y,kind in [(a,d,y,0) for a,d,y in fs] + bs:
        a = abs(a)
        u = F(y*y,60)
        inc_b,inc_c = charged_increment(
            (1,d,a), (u,F(d*d-1,4),{1:0,3:F(4,3),8:3}[a]),
            (u,{1:0,2:F(1,2),3:2}[d],{1:0,3:F(1,2),8:3}[a]),
            1. if kind==2 else .5, scalar=kind!=0)
        b += np.asarray(inc_b,dtype=float)
        c += np.asarray(inc_c,dtype=float)
    return b,c


def census():
    catalog_rows, dio = catalog()
    evaluated = {}
    for name,(fs,bs,s3,jump) in catalog_rows.items():
        spectrum = GEN*3 + fs
        anomaly_vec = anomaly(spectrum)
        nf = 2*sum(abs(a)*b for a,b,_ in spectrum)
        ns = sum(abs(a)*b*k for a,b,_,k in bs)
        parity = sum(k==1 and abs(a)*b%2==1 for a,b,_,k in bs)%2
        str0 = 28+ns-nf
        weight = 292+ns+3*(nf//2-48)
        b,c = gauge(fs,bs)
        flow = evolve(AS,0,TOP,HIGGS,end=A48*sqrt(292/weight),catalog=(b,c,jump))
        stable = flow is not None and flow[2]>0 and flow[3]<1
        evaluated[name] = {"anomaly": anomaly_vec, "Str0": str0, "parity": parity,
                           "survives": stable and s3 and not any(anomaly_vec),
                           "weight": weight}
    selected = [v for v in evaluated.values() if v["survives"]]
    return {
        "candidates":len(evaluated),
        "controls_rejected":sum(any(evaluated[f"C{i}"]["anomaly"]) for i in range(16,22)),
        "anomaly_free":sum(not any(v["anomaly"]) for v in evaluated.values()),
        "stable_S3_label":len(selected),
        "zero":sum(v["Str0"]==0 for v in selected),
        "minus_129":sum(v["Str0"]==-129 for v in selected),
        "parity_matches":sum(v["Str0"]%2==v["parity"] for v in evaluated.values()),
        "diophantine_counts":dict(Counter(n for n,_ in dio)),
        "n4_controls":len(solutions(4,15)),
        "rows":evaluated,
        "mass_moments_example": {
            "boson_squared_masses":[1,4], "fermion_squared_masses":[2,3],
            "Str0":0, "Str2":0, "Str4":1*1+4*4-2*2-3*3},
        "mass_moments_degenerate_counterexample":[0,0,0],
        "bare_threshold_ratios_Ms_EW":[1e32/(2.25e-12)**4,246.22**4/(2.25e-12)**4],
    }


if __name__ == "__main__":
    print(json.dumps(census(),indent=2,sort_keys=True))
