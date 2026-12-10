"""Offline Wave 55 result, Git custody, mirror and figure verifier."""
import argparse
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
import re
import struct
import subprocess

from harvest import decode
from prepare_inputs import prepare
from scope import run as scope
from verdict import DESIGN,HERE,reduce

ROOT=HERE.parents[1]
LANE,MIRROR=(DESIGN[k] for k in ("lane","mirror"))
BASE=DESIGN["base"]
FREEZE="1a05c96ef9be0ac2dd8993000083f19ae52d7dfa"
FROZEN={
    "design_gate.json":"5a4506202573589199deb3914586fe57bf3b391c2f111f569260c1adeda1d28c",
    "verdict.py":"72d96c1d54fd4c4babe6fba0b8acc14b89dfea138a7a1b6aac56d2f18bf8b964",
    "tests/test_gate.py":"ccb2f1bfcba3a89f87d126eaec7b87a8c0ced5b0843c406813d6d8dc4e2fcd98",
}
BANNED=[bytes((111,114,120))]+[b"/"+p+b"/" for p in
          (b"Users",b"home",b"private/tmp",b"Volumes",b"mnt")]


def ensure(ok,msg):
    if not ok:
        raise ValueError(msg)


def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT)

def exists(sha):
    return subprocess.run(["git","cat-file","-e",sha+"^{commit}"],cwd=ROOT,
                          stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL).returncode==0


def digest(raw):
    return sha256(raw).hexdigest()


def custody():
    ensure(git("rev-parse","--is-shallow-repository").strip()==b"false","full single-branch history is required")
    ancestors=set(git("rev-list","HEAD").decode().splitlines())
    ensure(BASE in ancestors,"target missing from ancestry")
    for commit in DESIGN["forbidden"]:
        available=exists(commit)
        ensure(not (available and commit in ancestors),f"forbidden ancestor {commit}")
        ensure(available or commit not in ancestors,f"inconsistent ancestor visibility {commit}")
    lane_commits=git("rev-list",f"{BASE}..HEAD","--",LANE,MIRROR).decode().splitlines()
    ensure(bool(lane_commits),"no audit commits found")
    if FREEZE in ancestors:
        ensure(git("show","-s","--format=%P",FREEZE).decode().strip()==BASE,"freeze parent drift")
        ensure(lane_commits[-1]==FREEZE,"freeze was not the first lane edit")
        changes=git("diff-tree","--no-commit-id","--name-only","-r",FREEZE).decode().splitlines()
        ensure(set(changes)=={f"{d}/{r}" for d in (LANE,MIRROR) for r in FROZEN},"wrong freeze file set")
    for commit in lane_commits:
        parent=git("rev-parse",f"{commit}^").decode().strip()
        paths=git("diff","--name-only",parent,commit).decode().splitlines()
        ensure(all(p.startswith((LANE+"/",MIRROR+"/")) for p in paths),f"mixed edits in {commit}")
    # Verify every tracked byte in each copy and use a literal directory diff as well.
    subprocess.run(["diff","-rq",str(ROOT/LANE),str(ROOT/MIRROR)],check=True)
    for folder in (LANE,MIRROR):
        path=ROOT/folder
        items=list(path.rglob("*"))
        ensure(all(not p.is_symlink() for p in items),"symlink in audited tree")
        ensure(all(p.name!="__pycache__" and p.suffix!=".pyc" for p in items),"bytecode cache present")
        files={p.relative_to(path).as_posix():p for p in items if p.is_file()}
        tracked={p.removeprefix(folder+"/") for p in
                 git("ls-tree","-r","--name-only","HEAD","--",folder).decode().splitlines()}
        ensure(files.keys()==tracked,"untracked or missing files")
        for rel,p in files.items():
            raw=p.read_bytes()
            ensure(raw==git("show",f"HEAD:{folder}/{rel}"),f"uncommitted drift in {rel}")
            checked=[raw]
            if p.suffix==".pdf":
                checked.append(subprocess.check_output(["pdftotext",str(p),"-"]))
            ensure(not any(token in block for token in BANNED for block in checked),f"hygiene failure in {rel}")
        for rel,hash_ in FROZEN.items():
            ensure(digest(files[rel].read_bytes())==hash_,f"freeze drift at {rel}")


def check_figure(pdf,png,svg):
    rows=subprocess.check_output(["pdffonts",str(pdf)],text=True).splitlines()[2:]
    fonts=[r.split()[0].split("+")[-1] for r in rows if r.strip()]
    ensure(fonts and all(f.startswith("Arial") for f in fonts),"PDF font mismatch")
    im=subprocess.check_output(["pdfimages","-list",str(pdf)],text=True).splitlines()[2:]
    ensure(not any(r.strip() for r in im),"PDF raster image")
    xml=svg.read_bytes()
    ensure(b"<image" not in xml,"SVG raster image")
    raw=png.read_bytes()
    ensure(raw.startswith(b"\x89PNG\r\n\x1a\n"),"bad PNG")
    i=8
    while i<len(raw):
        n=struct.unpack_from(">I",raw,i)[0]
        if raw[i+4:i+8]==b"pHYs":
            x,y,unit=struct.unpack_from(">IIB",raw,i+8)
            ensure((x,y,unit)==(11811,11811,1),"PNG resolution drift")
            return fonts
        i+=12+n
    raise ValueError("PNG lacks DPI metadata")


def checked_json(name):
    return json.loads((HERE/"results"/name).read_bytes())


def same_numbers(actual, archived):
    if isinstance(actual,float):
        return isinstance(archived,(int,float)) and isclose(actual,archived,rel_tol=1e-12,abs_tol=1e-14)
    if isinstance(actual,dict):
        return isinstance(archived,dict) and actual.keys()==archived.keys() and all(
            same_numbers(actual[k],archived[k]) for k in actual
        )
    if isinstance(actual,(tuple,list)):
        return isinstance(archived,(tuple,list)) and len(actual)==len(archived) and all(
            same_numbers(a,b) for a,b in zip(actual,archived)
        )
    return actual==archived

def evidence_check():
    ensure(prepare()==json.loads((HERE/"inputs/likelihood.json").read_bytes()),"pinned inputs changed")
    ensure(same_numbers(scope(),checked_json("scope.json")),"scope calculations changed")
    for suffix in ("","_supplement"):
        snapshot=checked_json(f"snapshot{suffix}.json")
        actual=decode((HERE/"results"/f"spark_transport{suffix}.txt").read_text(),snapshot,bool(suffix))
        ensure(actual==checked_json(f"spark_results{suffix}.json"),"archived Spark results changed")
        ensure(snapshot["parent"]==DESIGN["forbidden"][-1],"snapshot parent drift")
        if exists(snapshot["commit"]):
            ensure(git("show","-s","--format=%P",snapshot["commit"]).decode().strip()==snapshot["parent"],
                   "snapshot has wrong parent")
    figures=checked_json("figures.json")
    ensure(len(figures)==3,"figure count drift")
    for stem,row in figures.items():
        files=[HERE/"figures"/f"{stem}.{suffix}" for suffix in ("pdf","png","svg")]
        ensure(check_figure(*files)==row["fonts"],f"figure font drift {stem}")
        ensure({f.suffix[1:]:digest(f.read_bytes()) for f in files}==row["sha256"],f"figure byte drift {stem}")
    pins=checked_json("live_pins.json")
    ensure(pins["verified"]==6 and pins["declarations"]==266 and pins["vbm_writes"]==0,"pin result drift")
    le=checked_json("lean_audit.json")
    ensure(le["target"]["live_mutations_killed"]==28 and le["independent"]["mutations_killed"]==22,"Lean result drift")
    tamper=checked_json("target_audit.json")
    ensure(tamper["accepted"]==7 and tamper["rejected"]==8,"tamper result drift")
    evidence=checked_json("evidence.json")
    ensure(all((HERE/f["evidence"]).is_file() for f in evidence["findings"]),"finding evidence missing")
    decision=reduce(evidence)
    ensure(decision==checked_json("verdict.json"),"archived verdict drift")
    return decision


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true",required=True)
    parser.parse_args()
    custody()
    print(json.dumps(evidence_check(),sort_keys=True))
