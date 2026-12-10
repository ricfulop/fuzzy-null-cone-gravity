"""Verify audit bytes, transport, evidence, source reducer replay, and Lean."""
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True

from custody import BASE, COMPUTE_BASE, FORBIDDEN, FROZEN, SOURCE_LANE, ancestor, files, git, source_check
from lean_check import check as check_lean
from packets import attacks, repairs, spark
from verdict import DESIGN, evaluate

HERE = Path(__file__).resolve().parent
ARTIFACT = "artifacts/wave51-audit-x-horizon-page-5pt-r3-2026-12-10"
LANE = "exploratory/wave51_audit_x_horizon_page_5pt_r3"
FREEZE = "9b4f74df8f31f3b183541b11542d6347c40bd7f5"
RESULTS = {"rotation":"rotation","h1_extension":"h1_extension","page":"page","four":"four","eft":"eft","spark":"spark_ledger",
           "cross":"spark_cross_solver","five":"five","regge":"regge","custody":"source_custody",
           "tamper":"tamper","lean":"lean","repairs":"repairs"}


def read(path):
    def pairs(items):
        value = dict(items)
        require(len(items)==len(value),"Duplicate key")
        return value

    def bad(token):
        raise ValueError("Invalid JSON number "+token)

    return json.loads(path.read_bytes(),object_pairs_hook=pairs,parse_constant=bad)


def require(test,message):
    if not test:
        raise ValueError(message)


def load():
    return {key:read(HERE/"results"/(name+".json")) for key,name in RESULTS.items()}


def check_psd(block):
    """Exact symmetric Schur elimination over the normalized rational block."""
    q = [[Fraction(v) for v in r] for r in block["exact"]]
    if not q or any(q[i][j]!=q[j][i] for i in range(len(q)) for j in range(len(q))):
        return False
    for i in range(len(q)):
        pivot = q[i][i]
        if pivot<0 or (pivot==0 and any(q[i][j] for j in range(i+1,len(q)))):
            return False
        if pivot:
            for j in range(i+1,len(q)):
                for k in range(i+1,len(q)):
                    q[j][k] -= q[j][i]*q[i][k]/pivot
    return True


def verify_science(data):
    h1, h2, h3 = DESIGN["h1"], DESIGN["h2"], DESIGN["h3"]
    rotation = data["rotation"]
    lo,hi = h1["registered_slope"]
    require([r["A"] for r in rotation]==[2**e for e in range(h1["exponents"][0],h1["exponents"][1]+1)],
            "Area grid")
    require(all(r["p"]==r["A"]//4+2 and r["dps"]>=h1["digits"] and
                .25<r["k4_comm_defect"]<.28 for r in rotation),"Compact representation controls")
    for key in ("comm_defect","adapted_intertwiner_defect","high_shell_comm"):
        require(all(lo<=math.log2(y[key]/x[key])<=hi for x,y in zip(rotation,rotation[1:])),key)
    require(all(.95<r["boost_exits"][2]<1.3 for r in rotation),"Boost control")
    extended = data["h1_extension"]
    require([r["A"] for r in extended]==[r["A"] for r in rotation],"Higher-spin area grid")
    for i in (0,1):
        require(all(lo<=math.log2(y["projected_defects"][i]/x["projected_defects"][i])<=hi
                    for x,y in zip(extended,extended[1:])),"Higher-spin adapted convergence")
    require(max(r["condition"] for r in extended)<1.01,"Higher-spin adapted condition")
    page = data["page"]
    require(len(page)==4 and all(len(row["rotated"])==h1["page_rotations"] for row in page),"Page rotation coverage")
    for row in page:
        for sample in [row["lapack"],row["canonical"],*row["rotated"]]:
            require(sample["norm_error"]<1e-10 and sample["signal"]>=1e-6,"Page pair normalization or signal")
            for curve in (sample["control"],sample["full"]):
                require(len(curve)==9 and all(-1e-14<=s<=min(i,8-i)*math.log(2)+1e-10
                                             for i,s in enumerate(curve)),"Page entropy bound")

    for key in ("spark","cross"):
        ledger = data[key]
        records = "\n".join(ledger["transport"]).encode()
        require(spark(records,ledger["run"],ledger["commit"],ledger["archive_gzip_bytes"])==ledger,
                "Transport replay")
        require([(r["A"],r["compared"],r["skipped"]) for r in ledger["rows"]]==
                [(2**e,h1["dense_count"],0) for e in h1["dense_exponents"]],"Dense grid")
        require(all(len(r["errors"])==12 and max(r["errors"])==r["max_error"] for r in ledger["rows"]),
                "Dense comparison accounting")
    require(max(r["max_error"] for r in data["spark"]["rows"])<=h1["dense_max"],"Same-driver dense comparison")

    four = data["four"]
    require(four["klt_det_n1_J3"]==[1,72] and four["legacy_det_n1_J3"]==[-1,90],"Determinant recheck")
    for key in ("fixed","extended","same_helicity","mixed_helicity"):
        require([r["n"] for r in four[key]]==h2["levels"],key+" level grid")
        require(all(check_psd(b) for r in four[key] for b in r["blocks"]),key+" exact positivity")
    require([r["s"] for r in four["smeared"]]==h2["smeared_s"],"Friedrichs energy grid")
    require(all(b["min_eig"]>=-1e-12*max(abs(x) for line in b["matrix"] for x in line)
                for r in four["smeared"] for b in r["blocks"]),"Friedrichs positivity")

    five = data["five"]
    require(five["points"]==h2["fresh_points"] and len(five["points_and_residuals"])==five["points"],"Fresh charts")
    require(set(five["checks"])=={"ward_diffeo","ward_u1","soft_weinberg","soft_cachazo_strominger",
                                "soft_low","collinear","bms_double_soft"},"Fresh identities")
    require(all(len(samples)==five["points"] for v in five["checks"].values() for pair in v.values()
                for samples in pair.values()),"Fresh identity sample coverage")

    regge = data["regge"]
    require({r["width"] for r in regge["rows"]}==set(h2["imaginary_offsets"]),"Regge widths")
    require(all(len(r["s_grid"])==len(r["log_abs"])==5 and len(r["slopes"])==4
                for r in regge["rows"]),"Regge trajectory grid")
    require(all(math.isclose(q,(b-a)/math.log(y/x),rel_tol=1e-12,abs_tol=1e-12)
                for r in regge["rows"] for q,a,b,x,y in zip(r["slopes"],r["log_abs"],r["log_abs"][1:],
                    r["s_grid"],r["s_grid"][1:])),"Regge slopes are detached from amplitudes")
    require(sum(r["sector"]=="hh_g_psipsi" for r in regge["rows"])>=12 and
            {r["width"] for r in regge["direct"]}==set(h2["imaginary_offsets"]) and
            len({tuple(r["tension"]) for r in regge["direct"]})>=3,"Extended Regge evaluators")

    require({(r["width"],r["nodes"],r["depth"]) for r in regge["integrated_contours"]}==
            {(w,n,d) for w in h2["imaginary_offsets"] for n in (12,24) for d in (0.,.2)},
            "Real and complex tension integration controls")
    lookup = {(r["s"],r["width"],tuple(r["tension"])):r for r in regge["direct"]}
    require(len(regge["precision_witnesses"])==6 and all(
        abs(value-lookup[r["s"],r["width"],tuple(r["tension"])]["direct_log_abs"][label])<1e-8
        for r in regge["precision_witnesses"] for label,value in r["direct_log_abs"].items()),
        "Direct disk working-precision recheck")
    from regge import direct_secants
    require(regge["direct_secants"]==direct_secants(regge["direct"]),"Direct finite-energy slopes")

    eft = data["eft"]
    require(all(abs(float(eft["coefficients"][k])-float(eft["precision_check"][k]))<=1e-14
                for k in ("g0","g2","g3")),"Wilson quadrature convergence")
    require({x["threshold"] for x in eft["a13"]}==set(h3["thresholds"]),"A13 sensitivity grid")
    require(len(eft["gate"]["sweep"])>=7,"Live gate sensitivity sweep")
    require(data["custody"]["source_pytest_passed"]==139 and data["custody"]["source_lean_mutants_rejected"]==116,
            "Source replay incomplete")


def summary(data):
    repairs_ = {name:data["repairs"][name]["verdict"] for name in DESIGN["counterfactuals"]}
    flags = data["repairs"]
    failures = []
    for key in ("F1","F2","F3","F123"):
        result = flags[key]
        if result.get("obstructions"):
            failures.append(key)
        elif key=="F2" and result["verdict"]=="PARTIAL_HORIZON_5PT_R3":
            if any(result["flags"].get(f) is False for f in ("ward_diffeo","ward_u1","soft_weinberg",
                   "soft_cachazo_strominger","soft_low","collinear","bms_double_soft","regge")):
                failures.append("F2")
    amendments = []
    if any(data["tamper"][key]["verdict"]==DESIGN["source_label"] for key in
           ("h1_scaled_fiction","klt_self_consistent_false_block","amd_claim_only")):
        amendments.append("Self-consistent manufactured evidence can pass the source reducer.")
    if any(flags[name]["verdict"]!=DESIGN["source_label"] for name in ("F1_canonical","F1_cross_driver")):
        amendments.append("The paired Page signal and the dense tolerance depend on the implemented basis or driver.")
    if data["rotation"][-1]["boost_exits"][2]>1:
        amendments.append("Boost leakage persists outside the compact projected intertwining test.")
    if any(r["classification"]=="eikonal_artifact" for r in data["eft"]["a13"]):
        amendments.append("A13 classification changes at sufficiently small eikonal thresholds.")
    if any(v>=2 for r in data["regge"]["direct_secants"] for v in r["slopes"]):
        amendments.append("Direct finite-energy Regge slopes can exceed 2 under alternative prescriptions.")
    state = {"coverage":dict.fromkeys(DESIGN["coverage"],True),"repairs":repairs_,
             "registered_failures":failures,"amendments":amendments}
    return {"verdict":evaluate(state),"evidence":state}


def hygiene():
    banned = tuple(bytes(x) for x in ((111,114,120),(119,50,54,45,49),(97,98,48,97,101,50,53,50)))
    local = tuple(b"/"+v+b"/" for v in (b"Users",b"home",b"private/tmp",b"var/folders",b"tmp"))
    for p in HERE.rglob("*"):
        rel = p.relative_to(HERE).as_posix()
        require(not any(t in rel.lower().encode() for t in banned),"Forbidden token in filename")
        require(p.name not in {"__pycache__",".pytest_cache",".lake"} and p.suffix not in {".pyc",".olean"},
                "Transient build file")
        if p.is_file() and p.suffix!=".png":
            raw = p.read_bytes()
            require(not any(t in raw.lower() for t in banned),"Forbidden token in "+rel)
            require(not any(t in raw for t in local),"Workstation path in "+rel)


def figure_check():
    from PIL import Image

    folder = HERE/"figures"
    png = list(folder.glob("*.png"))
    require(len(png)==2 and len(list(folder.glob("*.pdf")))==2,"Figure inventory")
    for path in png:
        with Image.open(path) as image:
            require(all(abs(d-300)<.1 for d in image.info["dpi"]),"PNG DPI")
            image.verify()
        fonts = subprocess.check_output(["pdffonts",str(path.with_suffix(".pdf"))],text=True).splitlines()[2:]
        require(fonts and all(re.search(r"^(?:[A-Z]{6}\+)?Arial",line) and " yes " in line for line in fonts),
                "Expected embedded Arial")


def manifest():
    result = files(HERE)
    result.pop("integrity.json",None)
    return result


def check_git(repo,data):
    require(git(repo,"rev-parse",FREEZE+"^").decode().strip()==BASE,"Task-0 baseline")
    require(ancestor(repo,FREEZE)==0 and all(ancestor(repo,sha)==1 for sha in FORBIDDEN),"Research ancestry")
    scoped = git(repo,"diff","--name-only",BASE,"HEAD").decode().splitlines()
    require(scoped and all(p.startswith((LANE+"/",ARTIFACT+"/")) for p in scoped),"Change scope")
    for path in FROZEN:
        for tree in (LANE,ARTIFACT):
            named = tree+"/"+path
            require((repo/named).read_bytes()==git(repo,"show",FREEZE+":"+named)==git(repo,"show","HEAD:"+named),
                    "Task-0 drift")
    require(files(repo/LANE)==files(repo/ARTIFACT),"Audit mirror drift")
    for key in ("spark","cross"):
        ledger = data[key]
        sha = ledger["commit"]
        require(git(repo,"rev-parse",sha+"^").decode().strip()==COMPUTE_BASE,"Compute ancestor")
        require(len(git(repo,"archive","--format=tar.gz",sha))==ledger["archive_gzip_bytes"],"Compute archive size")
    for name in ("cavity.py","design_gate.json","spark.py","spark.sh"):
        require((repo/LANE/name).read_bytes()==git(repo,"show",data["spark"]["commit"]+":"+LANE+"/"+name),
                "Matched Spark snapshot source drift")


def main():
    parser = argparse.ArgumentParser()
    args = parser.add_mutually_exclusive_group(required=True)
    args.add_argument("--check",action="store_true")
    args.add_argument("--write-manifest",action="store_true")
    parser.add_argument("--source",type=Path,help="A separate checkout at the pinned source merge")
    parser.add_argument("--git",action="store_true",help="Verify the committed branch, snapshot and mirror")
    options = parser.parse_args()
    if options.write_manifest:
        (HERE/"integrity.json").write_text(json.dumps(manifest(),indent=2,sort_keys=True)+"\n")
        return
    hygiene()
    require(read(HERE/"integrity.json")==manifest(),"Audit checksum inventory")
    data = load()
    verify_science(data)
    out = summary(data)
    require(read(HERE/"results/verdict.json")==out,"Audit verdict drift")
    require(check_lean()==data["lean"],"Lean mutation replay")
    figure_check()
    if options.git:
        repo = Path(git(HERE,"rev-parse","--show-toplevel").decode().strip())
        check_git(repo,data)
    if options.source:
        require(git(options.source,"rev-parse","HEAD").decode().strip()==BASE,"Unexpected replay base")
        source_check(options.source)
        source = options.source/SOURCE_LANE
        require(attacks(source)==data["tamper"],"Tamper replay drift")
        require(repairs(source,data)==data["repairs"],"Counterfactual replay drift")
    print(json.dumps(out,sort_keys=True))


if __name__=="__main__":
    main()
