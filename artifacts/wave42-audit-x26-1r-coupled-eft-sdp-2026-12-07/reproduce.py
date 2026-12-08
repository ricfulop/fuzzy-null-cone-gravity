"""Verify the frozen decision, sealed evidence and independently regenerated checks."""
import argparse
import hashlib
import json
import os

from audit_data import FREEZE, HERE, ROOT, git
from custody import check_custody, environment, live_replay, snapshot
from verdict import decide


def result(name):
    return json.loads((HERE/"results"/f"{name}.json").read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sealed_files():
    paths=sorted((HERE/"results").glob("*.json")) + sorted((HERE/"figures").glob("*"))
    return {p.relative_to(HERE).as_posix():digest(p) for p in paths if p.name!="manifest.json"}


def calculate_flags(c1_m2,c2,quad,uv,minor,custody):
    gap_labels=[p for p in c1_m2["points"] if "angular gap" in p["label"]]
    complete_c1_m2=(len(c1_m2["points"])==127 and len(gap_labels)==21 and
        all(p["pass"] for p in c1_m2["points"]) and
        all(sum(zones.values())==1358 for zones in c1_m2["cells"].values()))
    c2_ok=(len(quad)==15 and all(r["pass"] and r["fourth_moment_nonzero"] for r in quad) and
        all(not p["negative"] and not p["unresolved"] and p["bound_ok"] for p in c2) and
        len({(p["scale"],p["J"]) for p in c2})==40)
    all_uv=[r for rows in uv.values() for r in rows]
    return {
        "custody_and_replay":custody["mirror_files"]==52 and custody["live_replay"]["pytest_passed"]==47,
        "c1_m2":complete_c1_m2,
        "c2_corridor":c2_ok,
        "m1_uv_gate":all(r["pass"] for r in all_uv),
        "minor_and_literature":minor["labels"]==["-43/77","-61/572"] and (HERE/"literature.md").is_file(),
        "load_bearing_counterexample":any(r["status"]=="ADMISSIBLE" and r["expected"]=="FAIL_CLOSED_INVALID"
                                         and r["case"]=="limits_positive_exact" for r in all_uv) or
                                      any(p["negative"] or not p["bound_ok"] for p in c2),
    }


def figures_valid():
    from PIL import Image
    import subprocess
    for name in ("corridor_diagonals","seam_pivots"):
        pdf=HERE/"figures"/f"{name}.pdf"
        png=HERE/"figures"/f"{name}.png"
        lines=subprocess.check_output(["pdffonts",pdf],text=True).splitlines()[2:]
        if not lines or not all("Arial" in line.split()[0] and "yes" in line.split()[-5:-2] for line in lines):
            return False
        with Image.open(png) as image:
            if not all(abs(dpi-300)<0.01 for dpi in image.info["dpi"]):
                return False
    return True


def checks(live=False, full=False):
    os.environ.update(environment())
    from corridor import attack, sum_rules
    from lean_verify import verify
    from m2_probe import m2,minor
    from math_audit import exact_constants
    from uv_probe import probe

    before=result("custody")
    fresh=check_custody()
    frozen=all((HERE/k).read_bytes()==git("show",f"{FREEZE}:{HERE.relative_to(ROOT)}/{k}")
               for k in ("design_gate.json","verdict.py"))
    with snapshot() as (target,scratch):
        uv=result("uv")==probe(target,scratch)
        target_replay=not live or live_replay(target,scratch)==before["live_replay"]
    c1_m2=result("cells_and_seams")
    c2=result("corridor")
    quad=result("sum_rules")
    exact_minor=result("minor")
    flags=calculate_flags(c1_m2,c2,quad,result("uv"),exact_minor,before)
    record=result("verdict")
    checked={
        "audit_freeze":frozen,
        "target_custody":fresh=={k:v for k,v in before.items() if k!="live_replay"},
        "sealed_evidence":sealed_files()==result("manifest"),
        "uv_subprocess_replay":uv,
        "residue_and_weights":exact_constants()==c1_m2["c1"],
        "minor_exact_replay":minor()==exact_minor,
        "sum_rule_replay":sum_rules()==quad,
        "lean_mutation_replay":verify()==result("lean"),
        "figure_format":figures_valid(),
        "frozen_verdict":record=={"criteria":flags,"verdict":decide(flags)},
    }
    if live:
        checked["target_live_replay"]=target_replay
    if full:
        checked["full_seam_replay"]=m2()==c1_m2
        checked["full_corridor_replay"]=attack()==c2
    return checked


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check",action="store_true",required=True)
    cli.add_argument("--live-target",action="store_true")
    cli.add_argument("--full",action="store_true",help="rerun the full interval seam and corridor sweeps")
    args=cli.parse_args()
    outcomes=checks(args.live_target,args.full)
    for k,v in outcomes.items():
        print(f"{k}: {v}")
    ok=all(outcomes.values())
    print(f"reproduce --check: {'PASS' if ok else 'FAIL'} ({sum(outcomes.values())}/{len(outcomes)})")
    raise SystemExit(0 if ok else 1)
