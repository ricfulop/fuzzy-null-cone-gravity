"""Regenerate the subject's exact lower identities on every stored projective fan."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
import json
import time

from scan_replay import HERE, gate, load_rows
import taustar as ts
from toric3d import SmoothFan


def all_rows():
    rows = load_rows()
    families = Counter(row["kbar3"] for row in rows.values())
    frsts = Counter()
    min_lb = {}
    brackets = []
    elapsed = time.monotonic()
    for i,row in enumerate(rows.values(),1):
        family = row["kbar3"]
        for fid,f in enumerate(row["frsts"]):
            if not f["projective"]:
                continue
            gate()
            problem = ts.problem_from_fan(SmoothFan(row["points"],f["cones"]))
            Q, curves = problem["Q"], problem["mori"]
            assert problem["basis"]==f["basis_rays"]
            J = list(map(F,f["J_basis"]))
            areas = [sum(x*y for x,y in zip(c,J,strict=True)) for c in curves]
            assert min(areas)>=1
            ub = ts.qval(Q,J)/2
            assert ub==F(f["tau_mori"])
            expected = F(f["tau_mori_lb"])
            binding = {k for k,area in enumerate(areas) if area==1}
            cert = None
            if ub==expected:
                pairs = [p for p in combinations_with_replacement(range(len(curves)),2)
                         if binding.intersection(p)]
                cert = ts.handelman(Q,curves,pairs=pairs,mu_support=binding)
            if not cert or cert["status"]!="exact" or cert["tau_lb"]!=expected:
                cert = ts.handelman(Q,curves)
            assert cert and cert["status"]=="exact" and cert["tau_lb"]==expected,(row["index"],fid)
            frsts[family] += 1
            min_lb[family] = min(min_lb.get(family,expected),expected)
            if ub!=expected:
                brackets.append([row["index"],fid,str(expected),str(ub)])
        if i%50==0:
            print("Certificates",i,"polytopes",sum(frsts.values()),
                  "FRSTs",int(time.monotonic()-elapsed),"s",flush=True)
    return {"polytopes":families,"projective_FRSTs":frsts,
            "family_verified_minimum_lower_bound":{k:str(v) for k,v in min_lb.items()},
            "brackets":brackets}


if __name__ == "__main__":
    out = all_rows()
    print(out)
    (HERE/"all_bounds.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
