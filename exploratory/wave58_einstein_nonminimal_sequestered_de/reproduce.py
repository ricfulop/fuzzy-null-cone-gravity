"""Fail-closed archive, live certification, and scientific replay."""
import argparse
import gzip
from hashlib import sha256
import importlib.util
import ipaddress
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

from assemble import assemble
from verdict import INVALID, ROOT, digest, load, mapping, read_verdict, strict_equal

LANE = "exploratory/wave58_einstein_nonminimal_sequestered_de"
MIRROR = "artifacts/wave58-einstein-nonminimal-sequestered-de-2026-12-10"
SOURCE = "exploratory/wave57_b1_sequestered_diamond_cc/inputs"
FREEZE = "86076ea12807b3693971de43b7a549ea254bfc85"
FROZEN = {
    "design_gate.json": "56f19885905bfc42de5d8a854e3f4124ab96d424165bca9614400b7c137efb4f",
    "verdict.py": "498fea1fd870be98d750a8b9c6f119bc757d4c533d141d908c0f1edaff40db36",
    "tests/test_gate.py": "ff3b23241bca79cf9f390657c2c5f85f50cc340a8d7dd47fce87464dcabafc25",
}
FIGURES = {"jordan_crossing_predictions", "desy5_closure"}


def ensure(ok, message):
    if not ok:
        raise ValueError(message)


def git(cwd, *args):
    return subprocess.check_output(["git", *args], cwd=cwd)


def tree(repo, rev, folder):
    result = {}
    for entry in git(repo,"ls-tree","-rz",rev,"--",folder).split(b"\0"):
        if not entry:
            continue
        metadata, path = entry.split(b"\t",1)
        mode, kind, obj = metadata.split()
        ensure(mode == b"100644" and kind == b"blob", "nonregular Git tree entry")
        result[path.decode().removeprefix(folder+"/")] = obj.decode()
    return result


def check_text(raw, path):
    banned = (bytes([111,114,120]), b"/"+b"Users/", b"/"+b"home/", b"/"+b"private/var/",
              bytes([226,128,147]), bytes([226,128,148]))
    ensure(not any(word.lower() in raw.lower() for word in banned), f"restricted string in {path}")
    ensure(not re.search(rb"chat_[0-9a-f-]{8,}",raw,re.I), f"chat identifier in {path}")
    ensure(not re.search(rb"(?<![\d.])(?:\d{1,3}\.){3}\d{1,3}(?![\d.])",raw), f"IPv4 in {path}")
    for token in re.findall(rb"(?<![\w:])(?:[0-9a-f]{0,4}:){2,}[0-9a-f]{0,4}(?![\w:])",raw,re.I):
        try:
            address = ipaddress.ip_address(token.decode())
        except ValueError:
            continue
        ensure(address.version != 6, f"IPv6 in {path}")


def scan(folder):
    ensure(folder.is_dir() and not folder.is_symlink(), "missing or linked folder")
    found = {}
    for file in sorted(folder.rglob("*")):
        rel = file.relative_to(folder).as_posix()
        ensure(not file.is_symlink() and "__pycache__" not in rel and not rel.endswith(".pyc"),
               f"prohibited path {rel}")
        if not file.is_file():
            continue
        raw = file.read_bytes()
        check_text(rel.encode(), rel)
        if file.suffix == ".pdf":
            check_text(subprocess.check_output(["pdftotext","-raw",file,"-"]), rel)
            check_text(subprocess.check_output(["pdfinfo",file]), rel)
            ensure(bytes([111,114,120]) not in raw.lower(), f"restricted string in {rel}")
        elif file.suffix != ".png":
            check_text(gzip.decompress(raw) if file.suffix==".gz" else raw, rel)
        found[rel] = sha256(raw).hexdigest()
    return found


def custody(design):
    repo = Path(git(ROOT,"rev-parse","--show-toplevel").decode().strip())
    ensure(ROOT.relative_to(repo).as_posix() in (LANE,MIRROR), "checkout lane mismatch")
    ensure(git(repo,"rev-parse","--is-shallow-repository").strip() == b"false", "shallow history")
    head = git(repo,"rev-parse","HEAD").decode().strip()
    ancestry = set(git(repo,"rev-list",head).decode().splitlines())

    def present(rev):
        exists = subprocess.run(["git","cat-file","-e",rev+"^{commit}"],cwd=repo,
                                capture_output=True).returncode == 0
        ensure(exists or rev not in ancestry, "ancestor object missing")
        return rev in ancestry

    base = design["base"]
    ensure(present(base) and not any([present(rev) for rev in design["forbidden"]]),
           "base or forbidden ancestry")
    if present(FREEZE):
        parents = git(repo,"rev-list","--parents","-n","1",FREEZE).decode().split()
        ensure(parents == [FREEZE,base], "freeze is not a direct child of base")
        changes = set(git(repo,"diff-tree","--no-commit-id","--name-only","-r",FREEZE).decode().splitlines())
        ensure(changes == {f"{d}/{p}" for d in (LANE,MIRROR) for p in FROZEN}, "freeze changes")
    relevant = git(repo,"rev-list","--full-history",f"{base}..{head}","--",LANE,MIRROR).decode().splitlines()
    ensure(relevant, "missing scoped history")
    working = scan(repo/LANE)
    ensure(working == scan(repo/MIRROR), "mirror differs")
    for rev in relevant:
        lane = tree(repo,rev,LANE)
        ensure(lane and lane == tree(repo,rev,MIRROR), "historical mirror differs")
        for rel, expected in FROZEN.items():
            ensure(sha256(git(repo,"cat-file","blob",lane[rel])).hexdigest() == expected,
                   "modified Task-0 path")
    blobs = tree(repo,head,LANE)
    ensure(blobs == tree(repo,head,MIRROR) and working.keys() == blobs.keys(),"committed tree differs")
    for rel, expected in working.items():
        ensure(sha256(git(repo,"cat-file","blob",blobs[rel])).hexdigest() == expected,
               f"dirty artifact: {rel}")
    print(f"custody PASS {len(working)} files per copy, freeze commit reachable={present(FREEZE)}",flush=True)
    return repo


def inputs(repo, design):
    directory = ROOT/"inputs"
    provenance = load(directory/"provenance.json")
    mapping(provenance, ["inputs"])
    source_tree = tree(repo,design["base"],SOURCE)
    assembled = {p.relative_to(directory).as_posix() for p in directory.rglob("*") if p.is_file()}
    ensure(assembled == source_tree.keys() == provenance["inputs"].keys() | {"provenance.json"},
           "incorrect archive input inventory")
    for rel, blob in source_tree.items():
        raw = (directory/rel).read_bytes()
        ensure(raw == git(repo,"cat-file","blob",blob), f"source-tree mismatch: {rel}")
        if rel == "provenance.json":
            continue
        row = provenance["inputs"][rel]
        compressed = rel.endswith(".gz")
        extras = ["source_sha256"] if compressed else []
        if rel == "likelihood.json":
            extras.append("data_origin")
        mapping(row,["sha256","source",*extras])
        ensure(type(row["source"]) is str and bool(row["source"]), "input source label")
        ensure(sha256(raw).hexdigest() == row["sha256"], f"input digest mismatch: {rel}")
        if compressed:
            ensure(sha256(gzip.decompress(raw)).hexdigest() == row["source_sha256"],
                   f"uncompressed input mismatch: {rel}")
    for line in (directory/"cpl/release-index.txt").read_text().splitlines():
        expected, rel = line.split()
        key = rel.split("desi-bao-all_")[1].split("_")[0]
        ensure(digest(directory/"cpl"/(key+"."+rel.rsplit(".",1)[1])) == expected, "CPL release digest")
    print(f"input provenance PASS {len(assembled)} files, exact base bytes",flush=True)


def compare(live, disk, location=""):
    if type(live) is dict:
        mapping(disk,live)
        for k in live:
            compare(live[k],disk[k],f"{location}/{k}")
    elif type(live) is list:
        ensure(type(disk) is list and len(live) == len(disk),location)
        for i,(a,b) in enumerate(zip(live,disk)):
            compare(a,b,f"{location}/{i}")
    elif isinstance(live,float):
        ensure(type(disk) is float and math.isclose(live,disk,rel_tol=2e-6,abs_tol=3e-12),location)
    else:
        ensure(strict_equal(live,disk),location)


def likelihood_replay(archive, design):
    import numpy as np
    from background import Background
    from likelihood import Likelihood
    all_groups = archive["groups"]
    ensure(len(all_groups) == 7, "incomplete likelihood grid")
    count = 0
    for cal in design["calibrations"]:
        samples = ["DESY5","PantheonPlus","Union3"]+ (["BAO"] if cal=="rd_om" else [])
        for sample in samples:
            key = cal+"_"+sample
            group = all_groups[key]
            mapping(group,["lcdm","cpl",*design["models"]])
            lik = Likelihood(None if sample=="BAO" else sample,cal)
            standard = lik.control(False)
            cpl = lik.control(True)
            cpl["delta_chi2"] = cpl["chi2"]-standard["chi2"]
            compare(standard,group["lcdm"],key+"/lcdm")
            compare(cpl,group["cpl"],key+"/cpl")
            for model in design["models"]:
                sign, family = model.split("_")
                mapping(group[model],design["regimes"])
                for regime,row in group[model].items():
                    x = np.array(row["parameters"])
                    wm, vi, cp, xi, phi, frac = x
                    xi *= 1 if sign=="plus" else -1
                    sol = Background(wm,vi,xi,phi,frac,family)
                    result, rd = lik.residual(sol.h2,wm,cp)
                    replayed = lik.row(result,rd,x)
                    tight = Background(wm,vi,xi,phi,frac,family,precise=True)
                    result_tight, rd_tight = lik.residual(tight.h2,wm,cp)
                    replayed.update(refined_chi2_shift=float(result_tight@result_tight)-replayed["chi2"],
                                    refined_rd_shift_Mpc=float(rd_tight-rd),
                                    background=tight.stability(), local_linear_sun=tight.local_response(),
                                    screening_derived=False,
                                    delta_chi2=replayed["chi2"]-standard["chi2"])
                    meta = ("optimizer_status","converged","feasible_trials","parameter_bounds")
                    mapping(row,[*replayed,*meta])
                    for k in meta:
                        ensure(type(row[k]) is {"optimizer_status":str,"converged":bool,
                                                "feasible_trials":int,"parameter_bounds":list}[k],
                               "invalid optimizer metadata")
                    bounds = np.array(row["parameter_bounds"])
                    ensure(bounds.shape == (6,2) and np.all(x >= bounds[:,0]) and np.all(x <= bounds[:,1]),
                           "optimizer point outside box")
                    ensure(row["feasible_trials"] >= 1, "missing feasible trial")
                    compare(replayed,{k:row[k] for k in replayed},f"{key}/{model}/{regime}")
                    count += 1
    ensure(count==84, "incomplete nonminimal replay")
    print(f"likelihood replay PASS 14 reference refits, {count} archived optima re-evaluated",flush=True)


def live_pins():
    import pins
    archived = load(ROOT/"results/pins.json")
    live = pins.run()
    ensure(live["gets"]==live["verified"]==5 and live["vbm_writes"]==0,"live declaration digest mismatch")
    for a,b in zip(archived["records"],live["records"],strict=True):
        for record in (a,b):
            for key in ("live_head","frozen_head"):
                ensure(re.fullmatch("[a-f0-9]{40}",record[key]),"pin head syntax")
            ensure(re.fullmatch("[a-f0-9]{64}",record["response_sha256"]),"pin response digest syntax")
        variable = {"live_head","response_sha256"}
        compare({k:v for k,v in b.items() if k not in variable},
                {k:v for k,v in a.items() if k not in variable},"live declaration pin")
    compare({k:v for k,v in live.items() if k!="records"},
            {k:v for k,v in archived.items() if k!="records"},"HTTPS GET totals")
    print("live declaration pins PASS 5/5 HTTPS GET, 0 VBM writes",flush=True)


def figures():
    from PIL import Image, ImageChops
    folder = ROOT/"figures"
    ensure({p.stem for p in folder.glob("*.pdf")} == FIGURES,"figure count")
    for stem in FIGURES:
        file = folder/(stem+".pdf")
        fonts = subprocess.check_output(["pdffonts",file],text=True).splitlines()[2:]
        ensure(fonts and all("Arial" in row and "TrueType" in row and
                             row.split()[-5:-3] == ["yes","yes"] for row in fonts),"non-Arial PDF font")
        ensure(len(subprocess.check_output(["pdfimages","-list",file],text=True).splitlines())==2,
               "PDF raster image")
        svg = ElementTree.parse(file.with_suffix(".svg")).getroot()
        tags = list(svg.iter())
        ensure(not any(e.tag.endswith("}image") for e in tags),"SVG raster image")
        styles = [e.attrib.get("style","") for e in tags if e.tag.endswith("}text")]
        ensure(styles and all(re.findall("font-family: ([^;]+)",s) == ["'Arial'"] for s in styles),
               "non-Arial SVG font")
    spec = importlib.util.spec_from_file_location("wave58_figures",folder/"make.py")
    maker = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(maker)
    with TemporaryDirectory(prefix="wave58-figures-") as tmp:
        maker.run(Path(tmp))
        for stem in FIGURES:
            name = stem+".png"
            with Image.open(folder/name) as image, Image.open(Path(tmp)/name) as rebuilt:
                ensure(image.width==2190 and image.height>700 and
                       all(abs(x-300)<.01 for x in image.info["dpi"]),"PNG export size or DPI")
                ensure(ImageChops.difference(image.convert("RGB"),rebuilt.convert("RGB")).getbbox() is None,
                       "rebuilt PNG differs")
    print("figures PASS 2 Arial-only vector PDF/SVG pairs and 2 300-dpi PNGs",flush=True)


def check(refit):
    import background
    import lean_verify
    import orbifolds

    design = load(ROOT/"design_gate.json")
    repo = custody(design)
    inputs(repo,design)
    results = {p.relative_to(ROOT).as_posix() for p in (ROOT/"results").iterdir()}
    ensure(results == set(design["results"]) | {"results/evidence.json"}, "result inventory")
    evidence = ROOT/"results/evidence.json"
    ensure(strict_equal(load(evidence),assemble()),"disk evidence disagrees with archived results")
    result = read_verdict(evidence)
    ensure(result != INVALID,"failed disk evidence classification")
    compare(background.example_grid(),load(ROOT/"results/background.json"),"background grid")
    orb = orbifolds.run()
    archived_orb = load(ROOT/"results/orbifolds.json")
    compare(orb,archived_orb,"exact orbifold")
    print("background grid and orbifold replay PASS",flush=True)
    likelihood = load(ROOT/"results/likelihood.json")
    likelihood_replay(likelihood,design)
    if refit:
        import likelihood as fitting
        compare(fitting.run(),likelihood,"full likelihood refit")
    lean = lean_verify.run()
    compare(lean,load(ROOT/"results/lean.json"),"Lean")
    print(f"Lean {lean['version']} PASS {lean['theorems']} theorems and {lean['mutations_killed']} live kills",flush=True)
    live_pins()
    figures()
    print(result,flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true",required=True)
    parser.add_argument("--refit",action="store_true")
    args = parser.parse_args()
    try:
        check(args.refit)
    except Exception as error:
        print(f"{INVALID} ({error})",file=sys.stderr)
        raise SystemExit(1)
