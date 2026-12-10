"""Replay the frozen verdict, source custody, and low-cost independent checks."""
import argparse
import gzip
import json
import math
from pathlib import Path
import re
import subprocess
import sys

if __name__=="__main__":
    sys.dont_write_bytecode = True

from lean_check import check as check_lean
from verdict import DESIGN, INVALID, digest, evaluate, parse, require

HERE=Path(__file__).resolve().parent
LANE="exploratory/wave51_horizon_page_5pt_r2"
MIRROR="artifacts/wave51-horizon-page-5pt-r2-2026-12-09"
FREEZE="e21caff6b18197578dceca5d41f0e2a78b87186f"
COMPUTE_BASE="1f63a926e7cb3d70c21635b74ee96f8847aefbf9"
FORBIDDEN=("c3c4dca468a3024c2850e16d0cb2809dc2bc34e9","a0a5f688fbb2e7f5059e872d5cf42876024236f8",
           "417c8bef2b3726c30a28f50eb7ae417347029945",COMPUTE_BASE)
INPUTS={
    "toe_parameter_card.json":DESIGN["baseline"]+":artifacts/wave50-unified-desert-cosmo-z2fix-2026-12-09/results/toe_parameter_card.json",
    "prior_scale.json":DESIGN["baseline"]+":exploratory/wave51_audit_x_horizon_page_5pt/results/scale.json",
    "species_scan.json":"79524c992c164414986359b3343ec9915aa69ffd:artifacts/wave50-audit-x-cinf-eikonal-3pm-2026-12-09/results/spark/species.json",
}
FROZEN=("design_gate.json","verdict.py","tests/test_gate.py")


def manifest(root):
    return {str(p.relative_to(root)):digest(p.read_bytes()) for p in sorted(root.rglob("*"))
            if p.is_file() and p.name!="integrity.json"}


def hygiene(root):
    tokens=(bytes((111,114,120)),bytes((119,50,54,45,49)),bytes((97,98,48,97,101,50,53,50)))
    local_paths=tuple(x+b"/" for x in (b"/"+"Users".encode(),b"/"+"home".encode(),
                                        b"/var/"+"folders".encode(),b"/private/"+"tmp".encode()))
    for p in sorted(root.rglob("*")):
        require(p.name not in {"__pycache__",".pytest_cache"} and p.suffix!=".pyc", f"cache: {p.name}")
        if not p.is_file() or p.suffix in {".png",".pdf",".gz"}:
            continue
        data=p.read_bytes()
        require(not any(t in data.lower() for t in tokens), f"banned token: {p.name}")
        require(not any(t in data for t in local_paths), f"local path: {p.name}")
        if p.suffix==".json":
            parse(data)


def git_checks(repo,ledger):
    def git(*cmd):
        return subprocess.check_output(["git","-C",str(repo),*cmd])
    require(git("rev-parse","origin/main").decode().strip()==DESIGN["baseline"],"origin/main baseline drift")
    require(git("rev-parse",FREEZE+"^").decode().strip()==DESIGN["baseline"],"freeze parent drift")
    for sha in FORBIDDEN:
        command=["git","-C",str(repo),"merge-base","--is-ancestor",sha,"HEAD"]
        require(subprocess.run(command,check=False,capture_output=True).returncode==1,"forbidden ancestry")
    for name in FROZEN:
        original=git("show",FREEZE+":"+LANE+"/"+name)
        require((HERE/name).read_bytes()==original==git("show","HEAD:"+LANE+"/"+name), "freeze drift")
    for name, source in INPUTS.items():
        require((HERE/"inputs"/name).read_bytes()==git("show",source),"pinned source drift: "+name)
    sha=ledger["commit"]
    require(git("rev-parse",sha+"^").decode().strip()==COMPUTE_BASE,"wrong Spark parent")
    require(len(git("archive","--format=tar.gz",sha))==ledger["archive_gzip_bytes"],"archive bytes changed")
    changed=git("diff-tree","--no-commit-id","--name-only","-r",sha).decode().splitlines()
    require(changed and all(p.startswith(LANE+"/") for p in changed),"Spark snapshot scope")
    for name in changed:
        require(git("show",sha+":"+name)==(repo/name).read_bytes(),"Spark source drift: "+name)
    current=git("diff","--name-only",DESIGN["baseline"],"HEAD").decode().splitlines()
    require(all(name.startswith((LANE+"/",MIRROR+"/")) for name in current),"research branch scope")
    require(manifest(repo/LANE)==manifest(repo/MIRROR),"mirror mismatch")
    require((repo/LANE/"integrity.json").read_bytes()==(repo/MIRROR/"integrity.json").read_bytes(),
            "mirror manifest mismatch")


def numerical_checks(data):
    from decimal import Decimal as D
    from contacts import reduced_contact
    from partial_waves import run as waves
    from regge import run as regge
    from scale import scale

    require(scale()==data["scale"],"scale replay")
    scattering=data["scattering"]
    elastic,coupled,contour=waves()
    require(elastic==scattering["elastic"],"elastic exact replay")
    for measured, archived in zip(coupled,scattering["coupled"],strict=True):
        require(measured["n"]==archived["n"],"coupled residue levels")
        for row, ref in zip(measured["rows"],archived["rows"],strict=True):
            require(row["J"]==ref["J"] and list(row["channels"])==ref["channels"],"coupled basis")
            require(all(math.isclose(x,y,rel_tol=1e-12,abs_tol=1e-12)
                        for vals, refs in zip(row["matrix"],ref["matrix"],strict=True)
                        for x,y in zip(vals,refs,strict=True)), "coupled matrix replay")
    require(max(x["relative"] for row in contour for x in row)<DESIGN["contour_tolerance"],"contour replay")
    for sec in ("photon","fermion"):
        val= reduced_contact(tuple(map(D,(".3","-.1","-.2"))),sec,112)
        require(abs(float(val)-scattering["contacts"][sec])<1e-13,"contact normalization replay")
    for row,ref in zip(regge()["rows"],scattering["central_production_benchmark"]["rows"],strict=True):
        require(row["t"]==ref["t"] and abs(row["alpha"]-ref["alpha"])<1e-10,"Regge benchmark replay")


def figure_checks():
    from PIL import Image

    figures = HERE/"figures"
    expected = {name+suffix for name in ("page_ablation","residue_and_regge") for suffix in (".png",".pdf")}
    require({p.name for p in figures.iterdir()}==expected,"figure inventory")
    for p in sorted(figures.glob("*.png")):
        with Image.open(p) as img:
            img.verify()
        with Image.open(p) as img:
            require(all(abs(x-300)<.1 for x in img.info["dpi"]),f"wrong DPI: {p.name}")
        table=subprocess.check_output(["pdffonts",str(p.with_suffix(".pdf"))],text=True).splitlines()[2:]
        require(table and all(re.match(r"^(?:[A-Z]{6}\+)?Arial",line) and " yes " in line
                              for line in table), f"non-Arial or unembedded font: {p.name}")


def check(portable=False):
    hygiene(HERE)
    require(parse((HERE/"integrity.json").read_bytes())==manifest(HERE),"integrity manifest")
    results=HERE/"results"
    payload=(results/"spark_payload.json").read_bytes()
    ledger=parse((results/"spark_ledger.json").read_bytes())
    transport=gzip.decompress((results/"spark_transport.txt.gz").read_bytes())
    outcome=evaluate(payload,ledger,transport,(HERE/"inputs/toe_parameter_card.json").read_bytes())
    require(outcome["verdict"]!=INVALID and outcome==parse((results/"verdict.json").read_bytes()),"frozen verdict replay")
    first=results/"first_run"
    initial=evaluate((first/"spark_payload.json").read_bytes(),parse((first/"spark_ledger.json").read_bytes()),
                     gzip.decompress((first/"spark_transport.txt.gz").read_bytes()),
                     (HERE/"inputs/toe_parameter_card.json").read_bytes())
    require(initial["verdict"]==INVALID and initial==parse((first/"verdict.json").read_bytes()),
            "first-run fail-closed replay")
    if not portable:
        repo=Path(subprocess.check_output(["git","rev-parse","--show-toplevel"],cwd=HERE,text=True).strip())
        git_checks(repo,ledger)
    numerical_checks(parse(payload))
    require(check_lean()==parse((results/"lean.json").read_bytes()),"Lean cycle mismatch")
    figure_checks()
    return outcome


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    op=parser.add_mutually_exclusive_group(required=True)
    op.add_argument("--check",action="store_true")
    op.add_argument("--write-manifest",action="store_true")
    parser.add_argument("--portable",action="store_true")
    args=parser.parse_args()
    if args.write_manifest:
        (HERE/"integrity.json").write_text(json.dumps(manifest(HERE),indent=2,sort_keys=True)+"\n")
    else:
        print(json.dumps(check(args.portable),sort_keys=True))
