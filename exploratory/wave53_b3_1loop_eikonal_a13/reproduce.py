"""Audit source custody, verified result receipts, figures and live Lean."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess

from lean_check import check as check_lean, lean_command
from summarize import build, load
from verdict import DESIGN

ROOT = Path(__file__).resolve().parent
LANE = "exploratory/wave53_b3_1loop_eikonal_a13"
MIRROR = "artifacts/wave53-b3-1loop-eikonal-a13-2026-12-10"
FROZEN = "caa00e1c5ccc16c8ef2bcecbbe4c229f6e1486a6"
BAN = bytes((111, 114, 120))
MANIFEST = "integrity.json"


def digest(content):
    return sha256(content).hexdigest()


def git(*args, check=True):
    return subprocess.run(("git","-C",str(ROOT),*args),capture_output=True,check=check)


def files(folder):
    return {p.relative_to(folder).as_posix():p for p in folder.rglob("*") if p.is_file()}


def safe_relative(path):
    return not path.is_absolute() and ".." not in path.parts


def verify_repository():
    repo = Path(git("rev-parse","--show-toplevel").stdout.decode().strip())
    base = DESIGN["baseline"]
    for excluded in DESIGN["forbidden_ancestors"]:
        present = git("cat-file","-e",f"{excluded}^{{commit}}",check=False)
        if present.returncode == 0:
            if not git("rev-list", "--max-count=1", excluded, "--not","HEAD").stdout.strip():
                raise ValueError(f"Excluded ancestor present: {excluded}")
        elif present.returncode not in (1, 128):
            raise ValueError(f"Cannot inspect excluded ancestor: {excluded}")
    if git("merge-base","--is-ancestor",base,"HEAD",check=False).returncode:
        raise ValueError("Baseline is not an ancestor")
    changed = git("diff","--name-only",base,"HEAD").stdout.decode().splitlines()
    if any(not p.startswith((LANE+"/",MIRROR+"/")) for p in changed):
        raise ValueError("Changes outside the allowed lane and mirror")
    inventory = files(repo/LANE)
    mirror = files(repo/MIRROR)
    if inventory.keys() != mirror.keys() or any(
        inventory[key].read_bytes()!=mirror[key].read_bytes() for key in inventory
    ):
        raise ValueError("Lane and tracked artifact mirror differ")
    if git("cat-file","-e",f"{FROZEN}^{{commit}}",check=False).returncode == 0:
        if git("rev-parse",f"{FROZEN}^").stdout.decode().strip() != base:
            raise ValueError("Freeze commit does not directly follow the required base")
        expected = {f"{path}/{file}" for path in (LANE,MIRROR) for file in FROZEN_HASHES}
        names = set(git("diff-tree","--no-commit-id","--name-only","-r",FROZEN).stdout.decode().splitlines())
        if names != expected:
            raise ValueError("Freeze commit changed files outside the frozen set")
    for name, wanted in FROZEN_HASHES.items():
        if digest((ROOT/name).read_bytes()) != wanted:
            raise ValueError(f"Frozen Task-0 file changed: {name}")
    for index in ROOT.glob("*/source_pins.json"):
        def walk(values):
            if isinstance(values,dict):
                if {"path","sha256"} <= values.keys():
                    rel = Path(values["path"])
                    if not safe_relative(rel):
                        raise ValueError(f"Invalid pinned path: {rel}")
                    content = git("show",f"{base}:{rel.as_posix()}").stdout
                    if digest(content) != values["sha256"]:
                        raise ValueError(f"Pinned source drift: {rel}")
                else:
                    for value in values.values():
                        walk(value)
            elif isinstance(values,list):
                for value in values:
                    walk(value)
        walk(json.loads(index.read_text()))


def read_manifest():
    return json.loads((ROOT/MANIFEST).read_text())


def check_hygiene(inventory):
    if any("__pycache__" in path.parts for path in ROOT.rglob("*")):
        raise ValueError("Unexpected Python bytecode cache")
    private_path = re.compile(b"/" + rb"(?:Users/|home/[A-Za-z]|private/tmp/|Volumes/|mnt/[A-Za-z])")
    for name, path in inventory.items():
        blob = path.read_bytes()
        if BAN in name.lower().encode() or BAN in blob.lower():
            raise ValueError(f"Banned token in {name}")
        if private_path.search(blob):
            raise ValueError(f"Absolute host path in {name}")


def check_receipts():
    results = ROOT/"results"
    runs = sorted(results.glob("run_*.json"))
    if not runs:
        raise ValueError("No verified run receipts")
    payloads = set()
    for path in runs:
        record = json.loads(path.read_text())
        finished = record["completion"]
        if (record["archive_gzip_bytes"] >= 2_500_000
            or finished["host"] != "spark-0808"
            or not 1 <= finished["max_workers"] <= 3
            or finished["mem_available_bytes"] < 4_000_000_000
            or not 0 < finished["rss_peak_bytes"] <= 2_500_000_000
            or finished["spend_usd"] != 0
            or finished["threads"] != {"OMP_NUM_THREADS":2,"OPENBLAS_NUM_THREADS":2}
            or set(finished["digests"]) != set(record["receipt"])):
            raise ValueError(f"Run receipt exceeds configured limits: {path.name}")
        snapshot = record["snapshot"]
        if git("cat-file","-e",f"{snapshot}^{{commit}}",check=False).returncode == 0:
            slim = DESIGN["forbidden_ancestors"][-1]
            if git("rev-list","--parents","-1",snapshot).stdout.decode().split() != [snapshot,slim]:
                raise ValueError("Compute snapshot was not cut directly from the authorized slim base")
            delta = git("diff","--name-only",slim,snapshot).stdout.decode().splitlines()
            if any(not name.startswith(LANE+"/") for name in delta):
                raise ValueError("Unregistered path in compute snapshot")
        for name, expected in record["receipt"].items():
            if not safe_relative(Path(name)):
                raise ValueError("Invalid run label")
            blob = (results/f"{name}.json").read_bytes()
            if len(blob)!=expected["bytes"] or digest(blob)!=expected["sha256"]:
                raise ValueError(f"Payload drift: {name}")
            if digest(blob)!=finished["digests"][name]:
                raise ValueError(f"Payload completion digest drift: {name}")
            payloads.add(name)
    if not {"cuts","shapiro","species","disk"} <= payloads:
        raise ValueError("Incomplete measured payload set")
    return len(runs),len(payloads)


def check_figures():
    from PIL import Image
    figures = tuple(sorted((ROOT/"figures").glob("*.pdf")))
    if len(figures)<3:
        raise ValueError("At least three vector figures are required")
    for figure in figures:
        fonts = subprocess.check_output(["pdffonts",str(figure)],text=True).splitlines()[2:]
        if not fonts or any("Arial" not in row.split()[0] for row in fonts):
            raise ValueError(f"Non-Arial font in {figure.name}")
        if any(row.split()[-5] != "yes" or "TrueType" not in row for row in fonts):
            raise ValueError(f"Unembedded font in {figure.name}")
        image_rows = subprocess.check_output(["pdfimages","-list",str(figure)],text=True).splitlines()[2:]
        if image_rows:
            raise ValueError(f"Raster image found in {figure.name}")
        text = subprocess.check_output(["pdftotext",str(figure),"-"])
        if not text.strip() or BAN in text.lower():
            raise ValueError(f"Failed extractable figure text check: {figure.name}")
        png = figure.with_suffix(".png")
        with Image.open(png) as image:
            image.load()
            if any(abs(value-300)>.1 for value in image.info["dpi"]):
                raise ValueError(f"Preview is not 300 dpi: {png.name}")
    return len(figures)


def inventory_hashes():
    inventory = files(ROOT)
    return {name:digest(path.read_bytes()) for name,path in sorted(inventory.items()) if name!=MANIFEST}


def main():
    args = argparse.ArgumentParser(description=__doc__)
    mode = args.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check",action="store_true")
    mode.add_argument("--manifest",action="store_true")
    parsed = args.parse_args()
    if parsed.manifest:
        (ROOT/MANIFEST).write_text(json.dumps(inventory_hashes(),indent=2,sort_keys=True)+"\n")
        return
    expected = read_manifest()
    if inventory_hashes()!=expected:
        raise ValueError("File inventory or SHA-256 mismatch")
    verify_repository()
    check_hygiene(files(ROOT))
    runs,payloads = check_receipts()
    summary, verdict = build()
    if summary!=load("summary") or verdict!=load("verdict"):
        raise ValueError("Frozen summary or verdict differs from replay")
    lean = check_lean()
    strict = subprocess.run([*lean_command(),"-j1","-DwarningAsError=true",
                             str(ROOT/"lean/Wave53B3Eikonal.lean")],capture_output=True,check=True)
    if strict.stdout or strict.stderr or lean!=load("lean"):
        raise ValueError("Lean strict compilation or live mutation record differs")
    figures = check_figures()
    print(f"PASS — {len(expected)} hashes, custody, mirror, {runs} Spark run receipts, "
          f"{payloads} verified payloads, {lean['theorem_count']} Lean theorems, "
          f"{lean['mutations_killed_count']} live mutations, {figures} Arial vector figures")
    print(verdict["verdict"])


FROZEN_HASHES = {
    "design_gate.json": "914abc30de6d5e3fd5984b74675474d500ecf21480be1b23c800f56c740b3a6c",
    "verdict.py": "ec6837dd126d1be3df23484c4a414c04b8318920d51b7b1809a86285e96caedc",
    "tests/test_gate.py": "614a5d26a9738c03f0dbe3d4d64d9eff32a74f7a28061560401855d4ee87dde4",
}

if __name__=="__main__":
    main()
