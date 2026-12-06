"""Read pinned Git inputs. Recompute without importing any audited module."""
import argparse
from copy import deepcopy
from fractions import Fraction as Q
import json
from math import log10, sqrt
from pathlib import Path
import subprocess
import sys
from time import process_time

from boxes import check_boxes, iadd, imul, magnitude
from physics import A, EDGES, NAMES, WINDOW, ball, bare, ctx, integrate, load_guard, n8_hard_identity, support, vertices
from records import challenges, classify

ROOT = Path(__file__).resolve().parent
SRC = "exploratory/wave24_track24e_link1_one_loop_inclusion_island"
TIP = "1c9930b47caa776eb90327209adfadf55d5d1a83"
X21 = "fe79380:exploratory/wave22_audit_x21g_discriminating_island_observable_map"
T21 = "f7c90c8:exploratory/wave21_track21g_discriminating_island_observable_map"
T17 = "3b8bac9:exploratory/wave17_track17c_one_loop_tail_boundary"


def read(path):
    return json.loads(subprocess.check_output(["git","show",path], cwd=ROOT))


def track(path):
    return read(f"{TIP}:{SRC}/{path}")


def write(path, value):
    (ROOT/path).write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False)+"\n")


def ab_model():
    records = list(track("certificates/one_loop_ab.json")["rows"].items())
    return [[tuple((Q(row[n][p]["lo"]),Q(row[n][p]["hi"])) for p in ("A","B"))
             for n in NAMES] for _,row in records]


def check_loop():
    assert n8_hard_identity()==[[0]*4,[0]*3,[0]*3]
    model = ab_model()
    x21 = read(f"{X21}/results/one_loop.json")
    samples = []
    for r,row in enumerate(model):
        for e in WINDOW:
            for n,(a,b) in enumerate(row):
                fresh = integrate(n,r,e)
                track_iv = iadd(a,imul((2*e,)*2,b))
                assert max(fresh[0],track_iv[0]) <= min(fresh[1],track_iv[1])
                error = abs(float((sum(fresh)-sum(track_iv))/2))
                ref = None
                if n==0 and r in (0,2):
                    x = x21["cf3" if r==0 else "cf5"]
                    ref = x["S_A_per_lambda"]+float(e)*x["dS_dlogE_per_lambda"]
                    assert abs(float(sum(fresh)/2)-ref) < 1e-9
                samples.append(dict(row=r+1, name=NAMES[n], lnE=str(e),
                                    interval=list(map(str,fresh)), midpoint_error=error, x21g=ref))
                print(r+1,NAMES[n],e,error,flush=True)
    return samples


def arithmetic():
    ctx.prec = 128
    ns = support()
    sr = track("certificates/support.json")
    saved_support = [Q(row["N_upper"]) for row in sr["rows"].values()]
    assert ns==saved_support, (ns,saved_support)
    assert ns[0] == Q(sr["crosscheck_21g_R1"]["vendored_raw_upper"])
    nominal = subprocess.check_output(["git","show",f"{T21}/island.json"], cwd=ROOT).decode()
    assert f'"continuum": "{ns[0]}"' in nominal
    assert 2*ball(2*WINDOW[1]).exp() < ball(A)
    assert -EDGES[-1]*WINDOW[0] == Q(1,10)
    transfer_ratio_floor = float(ball(A)/ball(2*WINDOW[1]).exp())
    radius,count,examples = vertices(track("certificates/inner_box.json"))
    model = ab_model()
    frozen = track("results/c5_runs.json")["runs"]
    checks = {k:classify(v["record"],model,ns,radius) for k,v in frozen.items()}
    assert all(checks[n][0]==v["expected"] for n,v in frozen.items())
    t6 = frozen["PC1_T6"]["record"]
    t17 = read(f"{T17}/results/t6_membership.json")
    assert [p[0] for p in t6["coefficients"]] == t17["center_dyadic"]
    assert all(v["box_inside"] and Q(v["membership_half_width"])==Q(1,4)
               for v in t17["models"].values())
    assert Q(track("design_gate.json")["controls"]["positive"]["PC2_T6_box"]["half_width"]) == Q(t17["half_widths_tried"][0])
    bank = challenges(t6,model,ns,radius)
    write("adversarial_records.json",bank)
    adversarial = {k:{"frozen_logic":classify(v,model,ns,radius,strict=False),
                      "domain_and_matching_guard":classify(v,model,ns,radius)}
                   for k,v in bank.items()}
    ladder = {}
    for tolerance in ("1/4","1","4","16","64","256"):
        record = deepcopy(t6)
        record["scheme"]["tolerance"]=["0","0",tolerance,tolerance]
        ladder[tolerance]=classify(record,model,ns,radius)
    # Verify the hypotheses of the Lean ladder arithmetic in exact row units.
    static = bare()
    lam = Q(1,800)
    center = [Q(pair[0]) for pair in t6["coefficients"]]
    upper_slope = [Q(1,20),Q(1,20),Q(1,2),Q(1,10)]
    actual_slope = []
    for e in WINDOW:
        for r,row in enumerate(model):
            sx, *cx = [imul((lam,lam),iadd(a,imul((2*e,2*e),b))) for a,b in row]
            columns = [iadd((bare_q,bare_q),d) for bare_q,d in zip(static[r],cx)]
            for c,g in zip(columns,center):
                sx = iadd(sx,imul(c,(g,g)))
            assert magnitude(sx)<1
            bound = sum(magnitude(c) for c in columns[2:])
            assert bound<upper_slope[r]
            actual_slope.append(float(bound))
            if e==WINDOW[0] and r==2:
                assert sum(c[0] for c in columns[2:])>Q(3,10)
    assert all(r/lam>=n for r,n in zip(radius,(73,171,53,129)))
    assert radius[2]/lam<54
    archived = track("certificates/bounding_boxes.json")["boxes"]
    print("support and vertices verified",flush=True)
    replay = check_boxes(model,ns,archived)
    reach = [(1.973269804e-16/18300)*max(int(x["half_widths"][k]) for x in archived.values())**(1/p)
             for k,p in enumerate((6,10,12,14))]
    gaps = [1.22089e19*sqrt(float(Q(1,n))) for n in (1600,100)]
    return dict(support=list(map(str,ns)),vertices=count,vertex_examples=examples,
                inner_radii=list(map(str,radius)),boxes=replay,frozen=checks,
                adversarial=adversarial,tolerance=ladder,ladder_slope_upper=actual_slope,gaps=gaps,
                dimensional_reach=reach,transfer_ratio_floor=transfer_ratio_floor,log_gap_ratio=log10(gaps[0]/max(reach)))


if __name__=="__main__":
    sys.set_int_max_str_digits(0)
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=("arithmetic","loops"))
    stage = parser.parse_args().stage
    load_guard()
    t = process_time()
    result = arithmetic() if stage=="arithmetic" else check_loop()
    write(stage+".json",result)
    print(f"{stage} CPU seconds {process_time()-t:.2f}")
