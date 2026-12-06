"""Run the bounded scan and independently replay returned fluxes over Q."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

from geometry import dot
from pfv import bulk_flatness, check, monodromy, shifted_c2
from verdict import flux_grade, stage1_grade

ROOT = Path(__file__).resolve().parent
SCRATCH = ROOT / "scratch"


def read(name):
    return json.loads((ROOT/name).read_text())


def dump(name,data):
    (ROOT/name).write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


def open_frozen():
    design = read("design_gate.json")
    if sha256((ROOT/design["geometry"]["record"]).read_bytes()).hexdigest() != design["geometry"]["record_sha256"]:
        raise ValueError("period geometry digest is not frozen")
    return design, read(design["geometry"]["record"])


def controls(design,seeds):
    cfg = design["stage1"]["published_controls"]
    bounds = design["tadpole"]
    limit = bounds["L"]
    output = {}
    assessment = {}
    for name in design["geometry"]["seeds_in_order"]:
        data = seeds[name]
        m,k = data["M"],data["K"]
        row = check(data,m,k,limit)
        relaxed = check(data,m,k,limit+1)
        row["flux_grade"] = flux_grade(row["checks"])
        relaxed["flux_grade"] = flux_grade(relaxed["checks"])
        output[name] = {"strict":row,"relaxed":relaxed}
        assessment[name] = (relaxed["p"]==data["p"]
                            and Fraction(row["Q"])==cfg[f"{name}_Q"]
                            and Fraction(row["margin"])==-1
                            and row["flux_grade"]=="FAIL" and relaxed["flux_grade"]=="PASS")
    data = seeds["dkmmr"]
    row = check(data,data["M"],data["K"],data["L"],search_lattice=False)
    row["integral_symplectic_monodromy_generators"] = monodromy(data)
    row["flux_grade"] = flux_grade(row["checks"])
    # The inherited 24G control certified the polynomial PFV algebra.
    # Its full mirror cone was OPEN in 24G as it is in this replay.
    row["inherited_control_algebra_grade"] = flux_grade({
        k:v for k,v in row["checks"].items() if k!="cone"})
    assessment["dkmmr"] = (row["inherited_control_algebra_grade"]=="PASS"
                           and (row["cone_margin"] is not None and Fraction(row["cone_margin"]) > 0)
                           and row["det_N"]==cfg["dkmmr_det_N"]
                           and Fraction(row["Q"])==cfg["dkmmr_Q"]
                           and all(row["integral_symplectic_monodromy_generators"]))
    output["dkmmr"] = row

    data=seeds["orome"]
    m,k=data["M"],data["K"]
    wrong_flat=[x+y for x,y in zip(k,cfg["negative_K_delta"])]
    row = check(data,m,wrong_flat,limit+2)
    output["negative_nonorthogonal"] = row
    assessment["negative_nonorthogonal"] = (row["checks"]["bulk_orthogonality"] is False
                                             and flux_grade(row["checks"])=="FAIL")
    row = check(data,m,[-x for x in k],limit+2)
    output["negative_cone"] = row
    assessment["negative_cone"] = (row["checks"]["bulk_orthogonality"] is True
                                   and row["checks"]["cone"]=="FAIL"
                                   and flux_grade(row["checks"])=="FAIL")
    return {"passed":all(assessment.values()),"assessment":assessment,"records":output}


def compile_enumerator():
    SCRATCH.mkdir(exist_ok=True)
    exe = SCRATCH/"enumerate"
    subprocess.run(["clang++","-O3","-std=c++17","-Wall","-Wextra","-Werror",
                    str(ROOT/"enumerate.cpp"),"-o",str(exe)],check=True)
    return exe


def kernel_input(design,data):
    cfg = design["stage1"]
    limit = design["tadpole"]["L"]
    numbers = [cfg["M_max_abs"],cfg["M_max_L1"],cfg["K_max_abs"],cfg["K_squared_L2_max"],
               limit+cfg["record_to_L_plus"]]
    cubic = data["cubic"]
    numbers.extend(v for slab in cubic[1:] for row in slab[1:] for v in row)
    numbers.extend(shifted_c2(data))
    numbers.extend(v for row in cubic[0][1:] for v in row)
    curves=[row for row in data["curve_normals"] if row!=[1,0,0,0,0]]
    numbers.append(len(curves))
    numbers.extend(v for row in curves for v in row)
    return numbers


def enumerate_seed(exe,design,name,data):
    limit = design["tadpole"]["L"]
    numbers = kernel_input(design,data)
    rawpath = SCRATCH/f"{name}_algebraic_pairs.tsv"
    with rawpath.open("w") as handle:
        kernel = subprocess.run([str(exe)],text=True,stdout=handle,stderr=subprocess.PIPE,
                                input=" ".join(map(str,numbers)),check=True)
    m_box,m_shift,m_invertible,pairs,cone_rejects,throat_rejects = map(int,kernel.stderr.split())
    print(f"{name}: exact quadratic enumeration found {pairs} algebraic pairs, "
          f"forwarded {pairs-cone_rejects-throat_rejects} for independent replay",flush=True)
    counts = Counter()
    passing,uncertain = [],[]
    last = None
    for line in rawpath.open():
        digits = list(map(int,line.split()))
        m,k = digits[:5],digits[5:]
        key = (tuple(m),tuple(k[1:]))
        if key != last:
            bulk = bulk_flatness(data,m,k)
            last=key
        counts["replayed"] += 1
        full,determinant,p,orthogonality = bulk
        if (not determinant or orthogonality or p is None
                or not 0 < -Fraction(dot(m,k),2) <= numbers[4]):
            raise ValueError("independent exact replay disagrees with quadratic kernel")
        # Independently verify the selected rows before ambient feasibility.
        if min(dot(row,p) for row in data["curve_normals"] if tuple(row)!=(1,0,0,0,0)) <= 0:
            raise ValueError("independent replay rejects the kernel's effective cone check")
        np_full=[dot(row,p) for row in full]
        if dot(m,np_full) >= 0 or np_full[0] <= k[0]:
            raise ValueError("independent replay rejects the kernel's bulk or throat check")
        witness = check(data,m,k,numbers[4],cached=bulk)
        extended_grade = flux_grade(witness["checks"])
        if extended_grade == "FAIL":
            counts["other_rejects"] += 1
            continue
        charge = Fraction(witness["Q"])
        witness["checks"]["tadpole"] = charge <= limit
        witness["margin"] = str(limit-charge)
        witness["grade"] = flux_grade(witness["checks"])
        witness["id"] = f"{name}-" + ".".join(map(str,m)) + "_" + ".".join(map(str,k))
        if extended_grade == "OPEN":
            uncertain.append(witness)
        else:
            passing.append(witness)
    if counts["replayed"] != pairs-cone_rejects-throat_rejects:
        raise ValueError("the independent replay lost kernel rows")
    counts["effective_cone_rejects"]=cone_rejects
    counts["nonpositive_bulk_or_throat"]=throat_rejects
    return {
        "seed": name, "limit": limit,
        "m_box":m_box,"m_after_c2_congruence":m_shift,"m_invertible":m_invertible,
        "algebraic_pairs":pairs, "check_counts":dict(counts),
        "passes":sum(row["grade"]=="PASS" for row in passing),
        "through_L_plus_2":len(passing), "cone_open":len(uncertain),
        "complete":not any(Fraction(row["Q"])<=limit for row in uncertain),
        "bounded_kernel_complete":True,
        "rigorous_obstruction":False,
        "rows":passing, "cone_open_rows":uncertain,
    }


def run():
    design,seeds = open_frozen()
    control_output=controls(design,seeds)
    print(f"control assessment: {control_output['assessment']}",flush=True)
    results = []
    if control_output["passed"]:
        exe=compile_enumerator()
        for name in design["geometry"]["seeds_in_order"]:
            results.append(enumerate_seed(exe,design,name,seeds[name]))
    output = {"design_sha256":sha256((ROOT/"design_gate.json").read_bytes()).hexdigest(),
              "control":control_output,"seeds":results,
              "verdict":stage1_grade(results,control_output["passed"])}
    dump("pfv_stage1.json",output)
    print(output["verdict"],[(r["seed"],r["passes"],r["cone_open"]) for r in results],flush=True)
    if not control_output["passed"]:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(run())
