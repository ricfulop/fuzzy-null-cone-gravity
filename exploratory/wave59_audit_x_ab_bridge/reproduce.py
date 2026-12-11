"""Offline replay and immutable custody, including portable squash history."""
import argparse
from copy import deepcopy
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[key]="1"
sys.dont_write_bytecode=True

from verdict import DESIGN, classify, require, strict_json
from verification import TARGET_PATH, formal

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[1]
TARGET_MIRROR="artifacts/wave59-ab-bridge-codressed-scattering-2026-12-10"
FREEZE="53a5c7889afcf7e073bcb0fcfa6d24450c70b098"
FREEZE_DIGESTS={
    "design_gate.json":"1e4fb4176ad2c7cf35f064d7400875eb15188c9ab60f41c3faa846fbf7702db3",
    "verdict.py":"a9d948c841c81f948e841afa536fbd196bee9b24633361e907c7c83595fc2303",
    "tests/test_gate.py":"a6f35972d90f26bcce467ac33d81837aa58d02008920c39c53740031f803bf47",
}
OWNED=(DESIGN["lane"],DESIGN["mirror"])
FROZEN_SHA256={f"{folder}/{name}":digest for folder in OWNED for name,digest in FREEZE_DIGESTS.items()}
TEXT_SUFFIXES={".md",".py",".json",".lean",".svg",".txt"}


def sha(blob):
    return sha256(blob).hexdigest()


def git(root,*args):
    return subprocess.check_output(["git","-C",root,*args])


def changed(root,revision):
    raw=git(root,"diff-tree","--no-commit-id","--no-renames","--name-only","-r","-z",revision)
    return set(raw.decode().strip("\0").split("\0")) if raw else set()


def tree(root,rev,folder):
    raw=git(root,"ls-tree","-rz",rev,"--",folder)
    files={}
    for line in raw.decode().strip("\0").split("\0"):
        if not line:
            continue
        metadata,path=line.split("\t",1)
        mode,kind,oid=metadata.split()
        require((mode,kind)==("100644","blob"),f"{rev}: irregular object {path}")
        files[path.removeprefix(folder+"/")]=oid
    return files


def custody(root=REPO):
    require(HERE.relative_to(root).as_posix() in OWNED,"verifier location")
    require(git(root,"rev-parse","--is-shallow-repository").strip()==b"false","shallow checkout")
    ancestors=set(git(root,"rev-list","HEAD").decode().splitlines())
    baseline=DESIGN["baseline"]
    require(baseline in ancestors and not ancestors.intersection(DESIGN["forbidden"]),"ancestry")
    reachable=FREEZE in ancestors
    if reachable:
        require(git(root,"rev-parse",FREEZE+"^").decode().strip()==baseline,"freeze parent")
        require(changed(root,FREEZE)==set(FROZEN_SHA256),"freeze changes")
        touched=git(root,"rev-list","--full-history",f"{FREEZE}..HEAD","--",*FROZEN_SHA256)
        require(not touched,"frozen files modified after Task-0")
    scoped=git(root,"rev-list","--full-history",f"{baseline}..HEAD","--",*OWNED).decode().splitlines()
    require(bool(scoped),"missing audit scope")
    if reachable:
        full=set(git(root,"rev-list",f"{baseline}..HEAD").decode().splitlines())
        require(set(scoped)==full,"extraneous branch commits")
    for revision in scoped:
        parents=git(root,"rev-list","--parents","-n","1",revision).decode().split()[1:]
        first, second=(tree(root,revision,folder) for folder in OWNED)
        require(first and first==second,f"mismatched committed copies {revision}")
        if len(parents)==1:
            paths=changed(root,revision)
            require(paths and all(p.startswith(tuple(f+"/" for f in OWNED)) for p in paths),
                    f"mixed-scope commit {revision}")
        else:
            require(any(tree(root,parent,OWNED[0])==first and tree(root,parent,OWNED[1])==second
                        for parent in parents),f"audit content introduced in merge {revision}")
        for rel, digest in FREEZE_DIGESTS.items():
            require(rel in first and sha(git(root,"cat-file","blob",first[rel]))==digest,
                    f"frozen hash {rel} at {revision}")
    require(not git(root,"status","--porcelain","--untracked-files=all"),"dirty checkout")
    for folder in OWNED:
        expected=tree(root,"HEAD",folder)
        actual={}
        for path in (root/folder).rglob("*"):
            rel=path.relative_to(root/folder).as_posix()
            require(not path.is_symlink() and "__pycache__" not in rel and path.suffix!=".pyc",
                    f"unexpected artifact {rel}")
            if not path.is_file():
                continue
            raw=path.read_bytes()
            actual[rel]=raw
            if path.suffix in TEXT_SUFFIXES:
                require(not any(seq in raw.lower() for seq in
                                (bytes([111,114,120]),chr(8211).encode(),chr(8212).encode())),
                        f"forbidden text {rel}")
            if path.suffix==".pdf":
                pdf_text=subprocess.check_output(["pdftotext",path,"-"])
                require(not any(seq in pdf_text.lower() for seq in
                                (bytes([111,114,120]),chr(8211).encode(),chr(8212).encode())),
                        f"forbidden PDF text {rel}")
        require(set(actual)==set(expected),"untracked ignored or missing owned artifact")
        for rel,raw in actual.items():
            require(raw==git(root,"cat-file","blob",expected[rel]),f"uncommitted content {rel}")
        for rel,digest in FREEZE_DIGESTS.items():
            require(sha(actual[rel])==digest,f"frozen disk hash {rel}")
    require(not git(root,"diff","--name-only",baseline,"HEAD","--",TARGET_PATH,TARGET_MIRROR,
                   "paper5/paper5_ncqg.tex"),"target inputs drift")
    print(f"Custody PASS | task0_reachable={reachable} | scoped_commits={len(scoped)}",flush=True)
    return reachable


def load(name):
    return json.loads((HERE/"results"/f"{name}.json").read_bytes())


def write(name,value):
    path=HERE/"results"/f"{name}.json"
    path.write_text(json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+"\n")


def check_pins(pins):
    original=json.loads((REPO/TARGET_PATH/"results/gigalean_pins.json").read_bytes())
    keys=("repo","path","commit","declarations","declarations_sha256")
    require(type(pins["vbm_writes"]) is int and pins["vbm_writes"]==0,"pin write counter")
    expected={
        (p["repo"],p["path"],p["commit_sha"],p["declaration_count"],p["declarations_sha256"])
        for p in original["records"]
    }
    require(len(pins["pins"])==5 and all(p["live_verified"] is True for p in pins["pins"]),
            "live pin receipts")
    require({tuple(p[k] for k in keys) for p in pins["pins"]}==expected,"pin identity mismatch")
    require(pins["total"]==sum(p["declarations"] for p in pins["pins"])==295,"pin declarations")


def evidence(geometry,scattering,lean,pins,target,figures):
    check_pins(pins)
    require(target["baseline"]==DESIGN["baseline"],"target revision")
    require({r["copy"] for r in target["replays"]}=={"lane","mirror"} and
            all(r["exit"]==0 and any("verdict=AB_BRIDGE_PARTIALLY_SCOPED" in line and
                                     line.startswith("PASS ") for line in r["diagnostic"])
                for r in target["replays"]),"target replay receipts")
    require(len(set(f["name"] for f in target["fixtures"]))==len(target["fixtures"]),
            "duplicate hostile fixture")
    require(target["rejected"]==sum(f["rejected"] for f in target["fixtures"])>=30,
            "target hostile rejections")
    require(target["accepted"]==sum(not f["rejected"] for f in target["fixtures"]),"target escape count")
    require(all(f["rejected"] == bool(f["result"]["exit"]) for f in target["fixtures"]),
            "target return-code receipts")
    rows=geometry["grid"]
    from geometry import AREAS,RANKS
    require({(row["A"],row["K"]) for row in rows}==set((a,k) for a in AREAS for k in RANKS)
            and len(rows)==30 and all(len(row["relations"])==15 for row in rows),"grid")
    require(all(lean[key]["axioms"]==0 and lean[key]["public"]==len(lean[key]["mutations"]) and
                all(m["statement_elaborates"] and m["original_proof_rejected"] for m in lean[key]["mutations"])
                for key in ("target","independent")),"Lean receipts")
    source=(REPO/"paper5/paper5_ncqg.tex").read_text()
    regulators=[("R1","coefficient Galerkin band",0,0),("R2","binary Gaunt projection",0,0),
                ("R3","Renormalization scale",1,1),("R4","Cavity representation level",0,-2)]
    ledger=json.loads((REPO/TARGET_PATH/"results/evidence.json").read_bytes())["ledger_and_verification"]
    regulator_pass=all(any(line.startswith(f"{r} &") and term in line for line in source.splitlines())
                       and (ledger[f"mass_dim_{r}"],ledger[f"slope_{r}"])==(dim,slope)
                       for r,term,dim,slope in regulators)
    archived=json.loads((REPO/TARGET_PATH/"results/pillar_ab1.json").read_bytes())
    baseline_floor=archived["summary"]["k_truncation_raw_k512"]
    rank512=geometry["metrics"]["rank512_raw"]
    amendments=dict(
        tamper_escape=target["accepted"]>0,
        precision_floor=(rank512 < baseline_floor/1000
                         and math.isclose(rank512,geometry["pure_clock_208_nodes"],rel_tol=.01)),
        observer_dependence=max(geometry["observer_generator_shifts"])>.01,
        phase_kinematics=(scattering["packets"]["profiles"]["smooth_target_zero_delay"]["negative_weight"]>1e-8
                          and scattering["analytic_counterexample"]["entire_advance_uhp_modulus"]>1),
        uv_nonuniformity=scattering["forward_slope"]>1.99>scattering["metrics"]["regge"],
    )
    counts=dict(target_replays=len(target["replays"]),hostile_vectors=len(target["fixtures"]),
                grid_points=len(rows),target_lean=lean["target"]["public"],new_lean=lean["independent"]["public"],
                pins=len(pins["pins"]),counterfactuals=6,figures=len(figures))
    return dict(counts=counts,budget=dict(paid_usd=0,remote_launches=0,vbm_writes=0),
                metrics={**geometry["metrics"],**scattering["metrics"]},
                amendments=amendments,regulators=regulator_pass)


def verdict_of(value):
    return classify(strict_json(json.dumps(value,allow_nan=False)))


def counterfactuals(base):
    cases={"F0_measured":deepcopy(base)}
    for name, bank, field, value in [
        ("F2_undressed","metrics","ir_slope",0),
        ("F3_boxcar_only","metrics","smooth_ews",base["metrics"]["sharp_ews"]),
        ("F4_fixed_rank_ignored","metrics","fixed_rank_slope",0),
    ]:
        cases[name]=deepcopy(base)
        cases[name][bank][field]=value
    cases["F1_all_amendments_resolved"]=deepcopy(base)
    cases["F1_all_amendments_resolved"]["amendments"]=dict.fromkeys(base["amendments"],False)
    cases["F5_regulators_conflated"]=deepcopy(base)
    cases["F5_regulators_conflated"]["regulators"]=False
    return {name:verdict_of(case) for name,case in sorted(cases.items())}


def same(a,b,label):
    if type(a) is not type(b):
        raise ValueError(f"{label}: type drift")
    if isinstance(a,dict):
        require(a.keys()==b.keys(),f"{label}: field drift")
        for key in a:
            same(a[key],b[key],f"{label}.{key}")
    elif isinstance(a,list):
        require(len(a)==len(b),f"{label}: length drift")
        for i,(value,archived) in enumerate(zip(a,b)):
            same(value,archived,f"{label}[{i}]")
    elif isinstance(a,float):
        if label.startswith("geometry.opnorm[") and label.endswith("].residual"):
            require(0.0<=a<=1e-11 and 0.0<=b<=1e-11,f"{label}: {a} vs {b} exceeds eigsh tol")
        else:
            require(math.isclose(a,b,rel_tol=1e-8,abs_tol=0),f"{label}: {a} != {b}")
    else:
        require(a==b,f"{label}: {a} != {b}")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check",action="store_true")
    mode.add_argument("--assemble",action="store_true")
    mode.add_argument("--custody",action="store_true")
    args=p.parse_args()
    if not args.assemble:
        custody()
    if args.custody:
        return
    from figures import check,create
    g,s,l,pins,t=(load(name) for name in ("geometry","scattering","lean","pins","target"))
    figures=check(HERE/"figures")
    if args.check:
        from geometry import run as geo_run
        from scattering import run as scatter_run

        rerun=geo_run()
        # Compare at the JSON boundary, where NumPy float64 values serialize as numbers.
        same(json.loads(json.dumps(rerun,allow_nan=False)),g,"geometry")
        fresh_scattering=json.loads(json.dumps(scatter_run(rerun),allow_nan=False))
        same(fresh_scattering,s,"scattering")
        require(formal()==l,"Lean replay")
        with tempfile.TemporaryDirectory() as folder:
            temp=Path(folder)
            create(rerun,s,temp)
            require(check(temp)==figures,"figure replay")
            expected_names={file.name for file in (HERE/"figures").iterdir()}
            actual_names={file.name for file in temp.iterdir()}
            require(actual_names==expected_names,"figure filename drift")
            for file in (HERE/"figures").iterdir():
                other=temp/file.name
                require(other.stat().st_size>0,f"empty figure replay {file.name}")
                if file.suffix==".png":
                    from PIL import Image
                    import numpy as np
                    with Image.open(file) as img_a, Image.open(other) as img_b:
                        arr_a, arr_b = np.asarray(img_a, dtype=float), np.asarray(img_b, dtype=float)
                        require(arr_a.shape==arr_b.shape and float(np.abs(arr_a-arr_b).mean())<20.0,
                                f"figure image drift {file.name}")
    ev=evidence(g,s,l,pins,t,figures)
    result=verdict_of(ev)
    cf=counterfactuals(ev)
    if args.assemble:
        for name,value in [("evidence",ev),("verdict",result),("counterfactuals",cf),("figures",figures)]:
            write(name,value)
    else:
        for name,value in [("evidence",ev),("verdict",result),("counterfactuals",cf),("figures",figures)]:
            require(load(name)==value,f"{name} replay")
        suite=unittest.defaultTestLoader.discover(str(HERE/"tests"))
        require(unittest.TextTestRunner().run(suite).wasSuccessful(),"frozen gate tests")
    print(f"PASS {DESIGN['track']} | verdict={result['verdict']} | grid={len(g['grid'])} | "
          f"target_hostile={len(t['fixtures'])} | Lean={l['target']['public']}+{l['independent']['public']}",
          flush=True)


if __name__=="__main__":
    main()
