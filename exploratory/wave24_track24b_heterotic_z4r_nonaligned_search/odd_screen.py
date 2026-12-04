"""Additional exact lower-support screen by an auxiliary mu-forbidding lift."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
import time

import numpy as np
from model24 import Model, HIGGS, TRIPLETS, MULT
from targets import cover
from projected import run_discrete, neutral
from cones import Cone
from exact import rank_q, left_kernel
from mass import Mass, matching
from strata import MARKED
from paired import joint_spaces
from fixed import profile, restricted
from sweep import write
from reproduce import read

def mask(indices):
    return sum(1 << i for i in indices)


def unpack(bits):
    while bits:
        bit = bits & -bits
        yield bit.bit_length() - 1
        bits ^= bit


def main():
    parser = ArgumentParser()
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--count", type=int, default=8)
    args = parser.parse_args()
    model = Model()
    cone = Cone(model)
    mass = Mass(model)
    prior = read("certificates/P.json")["certificates"]
    sets = tuple(tuple(r["active"]) for r in prior["generic"])
    group_masks = {mask(i): i for i in sets}
    union = sorted(set().union(*map(set, sets)))
    p_by_mask = {}
    for template in prior["fixed_templates"]:
        for record in template["classes"]:
            row = prior["fixed_patterns"][record["fixed_pattern"]]
            if row["rank"] == 8:
                key = mask(row["face"])
                sig = tuple((n, tuple(slots)) for n, slots in sorted(record["support"].items()))
                p_by_mask.setdefault(key, set()).add(sig)
    parts, groups, patterns = cover(model, "A", marked=True)
    inv = [(model.invariants[i].q, model.invariants[i].geo) for i in union]
    pairs = [model.phase_constraint((a,b)) for block in (HIGGS, TRIPLETS) for a in block[0] for b in block[1]]
    rows = inv + pairs + [(model.q[n],model.geo[n]) for n in ("h1","hb1")]
    kernel = np.array([[x % 4 for x in r] for r in left_kernel(tuple(row for row,_ in rows))])
    geometry = np.array([g for _,g in rows]) * MULT
    signatures = np.array(parts) @ geometry.T @ kernel.T % 4
    classes = defaultdict(list)
    for i, row in enumerate(signatures.tolist()):
        classes[tuple(row)].append(i)
    print("odd phase groups",len(classes),Counter(map(len,classes.values())),flush=True)

    @cache
    def classify(bits):
        indices = tuple(unpack(bits))
        active, duals = cone.prune(indices)
        rank = rank_q([cone.rows[i] for i in active])
        upper = None
        if rank == 8:
            edges = mass.upper(active)
            upper = [len(matching(b, edges)) for b in (MARKED, TRIPLETS, HIGGS)]
        return active, duals, rank, upper

    start = time.process_time()
    for j, members in enumerate(classes.values()):
        if not args.start <= j < args.start + args.count:
            continue
        rep = members[0]
        e = parts[rep]
        starts = [(h,b) for h,phases in groups.items() for b,ids in phases.items() if rep in ids]
        ids, proof, lifts, nodes = run_discrete(model, cone, e, starts, limit=15000)
        phase_passes = {}
        intersections = set()
        joint = set()
        tally = Counter()
        for u in sorted(lifts):
            a = mask(neutral(model, e, u))
            keep, _, rank, _ = classify(a)
            if rank < 8:
                tally["excluded_projected"] += 1
                continue
            a = mask(keep)
            phase_passes.setdefault(a, []).append(u)
        for a, candidates in phase_passes.items():
            for p in group_masks:
                intersection = a & p
                _, _, rank, upper = classify(intersection)
                if rank < 8:
                    intersections.add((a, p, intersection, "rank"))
                elif upper[0] < 5 or upper[1] < 3:
                    intersections.add((a, p, intersection, "C2 upper"))
                else:
                    intersections.add((a, p, intersection, "joint"))
        needs_joint = [(a, p, both) for a, p, both, grade in intersections if grade == "joint"]
        print("odd class",j,"lifts",len(lifts),"A viable sets",len(phase_passes),
              "intersection grades",Counter(x[3] for x in intersections),
              "elapsed",round(time.process_time()-start,1),flush=True)
        for a,p,both in sorted(needs_joint):
            for u in phase_passes[a]:
                second = profile(model,e,u)
                for first in sorted(p_by_mask[p]):
                    for s in joint_spaces(model,dict(first),second):
                        indices = restricted(model,s,tuple(unpack(both)))
                        bitset = mask(indices)
                        active,_,rank,upper = classify(bitset)
                        if rank < 8 or upper[0]<5 or upper[1]<3:
                            continue
                        key=tuple(active)
                        if key in joint:
                            continue
                        joint.add(key)
                        coeff=cone.positive(active)
                        lower = []
                        if coeff is not None and upper == [5,3,5]:
                            available=mass.upper(active)
                            lower=[mass.lower(block,active,available,goal)
                                   for block,goal in [(MARKED,5),(TRIPLETS,3)]]
                        if all(lower) and lower:
                            write(f"certificates/odd_candidate_{j}.json",{
                                "e":e,"u":[str(x) for x in u],"first_support":first,
                                "joint_support":s,"indices":indices,"active":active,
                                "upper":upper,"FI":[str(x) for x in coeff],
                                "lower":[{"/".join(k):v for k,v in m.items()} for m in lower]
                            },indent=2)
                            print("C2 candidate",j,len(active),flush=True)
                            return
        print("odd class",j,"joint distinct residual supports",len(joint),
              "elapsed",round(time.process_time()-start,1),flush=True)
        write(f"certificates/odd_probe_{j}.json",{
            "e":e, "members":len(members), "projected_lifts":len(lifts),
            "intersection_grades":dict(Counter(x[3] for x in intersections)),
            "joint_residual_count":len(joint),"projected_proof_nodes":dict(nodes),
        },indent=2)


if __name__ == "__main__":
    main()
