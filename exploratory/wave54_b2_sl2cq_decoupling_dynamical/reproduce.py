"""Portable verification of the frozen gate, evidence, figures and live controls."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess

from lean_verify import verify as verify_lean
from make_figures import audit
from summary import calculate, load
from supplement import measure
from sweep import run

ROOT = Path(__file__).resolve().parent
LANE = "exploratory/wave54_b2_sl2cq_decoupling_dynamical"
MIRROR = "artifacts/wave54-b2-sl2cq-decoupling-dynamical-2026-12-10"
BASE = "b50525048a8bd52d5964c599cd2cb1967f596fcb"
FREEZE = "9f0c84c3314f22e4bcfab7dc60ff62ff786bafcc"
FORBIDDEN = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a2850eb7ae417347029945",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
)
FROZEN_HASHES = {
    "design_gate.json":"17c4ffdc1db43db8f10b39ad8bcfc0ee585f62dbaf6755aacae42f78f6d2648a",
    "verdict.py":"87584bc8b0909926136f81e67b8836e1be3fe0ba42e03ca4207390cfd8e9c77c",
    "tests/test_gate.py":"9ea93ed0a964fa82762f73a062fcc5519f2d64bfe774b0a5cb9ec1f1143d3af6",
}
MANIFEST = "SHA256SUMS"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def entries(folder):
    forbidden = [bytes((111,114,120))]
    forbidden.extend(b"/"+name+b"/" for name in (b"Users",b"home",b"private/tmp",b"Volumes",b"mnt"))
    files = {}
    for p in folder.rglob("*"):
        key = p.relative_to(folder).as_posix()
        if p.is_symlink() or p.name in ("__pycache__",".pytest_cache"):
            raise ValueError(f"unexpected path {key}")
        if not p.is_file():
            continue
        raw = p.read_bytes()
        if forbidden[0] in raw.lower() or any(item in raw for item in forbidden[1:]):
            raise ValueError(f"forbidden bytes in {key}")
        files[key] = digest(raw)
    return files


def git_check():
    git = lambda *args: subprocess.run(["git","-C",str(ROOT),*args],text=True,capture_output=True)
    top = git("rev-parse","--show-toplevel")
    if top.returncode:
        return "standalone file custody"
    repo = Path(top.stdout.strip())
    if ROOT not in (repo/LANE,repo/MIRROR):
        return "standalone file custody"
    if git("merge-base","--is-ancestor",BASE,"HEAD").returncode:
        raise ValueError("pinned baseline is not an ancestor")
    ancestors = set(git("rev-list","HEAD").stdout.splitlines())
    for ancestor in FORBIDDEN:
        obj = git("cat-file","-e",ancestor+"^{commit}").returncode
        if ancestor in ancestors or (obj==0 and git("merge-base","--is-ancestor",ancestor,"HEAD").returncode!=1):
            raise ValueError("excluded ancestor found")
    if FREEZE in ancestors:
        changes = git("diff-tree","--no-commit-id","--name-only","-r",FREEZE).stdout.splitlines()
        if set(changes)!={f"{folder}/{name}" for folder in (LANE,MIRROR) for name in FROZEN_HASHES}:
            raise ValueError("freeze commit contents changed")
    if entries(repo/LANE)!=entries(repo/MIRROR):
        raise ValueError("repository mirror differs")
    return "Git and mirror verified"


def close(actual,archived,path=""):
    if isinstance(archived,dict) and isinstance(actual,dict):
        if actual.keys()!=archived.keys():
            raise ValueError(f"replay key mismatch at {path}")
        for k in archived:
            close(actual[k],archived[k],path+"/"+k)
        return
    if isinstance(actual,list) and isinstance(archived,list):
        if len(actual)!=len(archived):
            raise ValueError(f"replay row mismatch at {path}")
        for i,(a,b) in enumerate(zip(actual,archived)):
            close(a,b,path+f"/{i}")
        return
    if isinstance(archived,float) and isinstance(actual,(int,float)):
        if math.isclose(actual,archived,abs_tol=5e-10,rel_tol=2e-8):
            return
    elif actual==archived:
        return
    raise ValueError(f"replay disagreement at {path}: {actual!r} and {archived!r}")


def verify_raw(name,data):
    receipt = load(name+".receipt.json")
    raw = json.dumps(data,allow_nan=False,sort_keys=True,separators=(",",":")).encode()
    if len(raw)!=receipt["raw_bytes"] or digest(raw)!=receipt["raw_sha256"]:
        raise ValueError("decoded payload checksum mismatch")
    execution = data["execution"]
    assert execution["host"]=="spark-0808" and execution["paid_usd"]==0
    assert 1<=execution["workers"]<=3 and execution["threads"]==2
    assert execution["mem_available_min_kib"]>=4*1024*1024
    assert execution["peak_rss_kib"]*1024<=2_500_000_000


def check():
    actual = entries(ROOT)
    manifest = dict(line.split("  ",1)[::-1] for line in (ROOT/MANIFEST).read_text().splitlines())
    actual.pop(MANIFEST)
    if actual!=manifest or any(actual[key]!=value for key,value in FROZEN_HASHES.items()):
        raise ValueError("manifest or Task-0 file mismatch")
    custody = git_check()
    data,extra = load("sweep.json"),load("supplement.json")
    for n,d in (("sweep",data),("supplement",extra)):
        verify_raw(n,d)
    close(calculate(data,extra),load("summary.json"),"summary")
    picks = [(1024,4,"sharp"),(1024,8,"tukey"),(16384,12,"fejer"),
             (8388608,24,"friedrichs"),(8388608,24,"sharp")]
    for replay,archived in ((run(selected=picks),data),(measure(selected=picks),extra)):
        by_key = {tuple(row[k] for k in ("area","depth","profile")): row for row in archived["rows"]}
        for key, value in replay.items():
            expected = [by_key[pick] for pick in picks] if key == "rows" else archived[key]
            close(value,expected,key)
    close(audit(ROOT/"figures"),load("figure_audit.json"),"figures")
    close(verify_lean(),load("lean.json"),"Lean")
    print(f"check PASS, {custody}, five live grid cells per run, 27 Lean mutations")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    parser.add_argument("--manifest",action="store_true")
    args = parser.parse_args()
    if args.manifest:
        files = entries(ROOT)
        files.pop(MANIFEST,None)
        (ROOT/MANIFEST).write_text("".join(f"{value}  {key}\n" for key,value in sorted(files.items())))
    elif args.check:
        check()
    else:
        parser.error("choose --check or --manifest")
