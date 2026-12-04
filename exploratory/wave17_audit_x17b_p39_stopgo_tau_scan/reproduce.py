"""Archive and replay the frozen subject, then regenerate the audit.

Run python3 reproduce.py [--repo /path/to/repository] from any directory.
All temporary source and mutations stay in this audit folder.
"""
import argparse
import io
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import time

HERE = Path(__file__).resolve().parent
REPLAY = HERE / ".replay"
SUBJECT = "33e9d7857f022c91ba8181b4f79d5bfaea7eaeef"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
SUBDIR = "exploratory/wave17_track17b_p39_stopgo_tau_scan"
PINS = ("numpy==2.5.5","scipy==1.18.1","python-flint==0.9.0")
CAPS = dict(os.environ,OMP_NUM_THREADS="2",OPENBLAS_NUM_THREADS="2",MKL_NUM_THREADS="2",
            TORCH_NUM_THREADS="4",ELAN_OFFLINE="1",PYTHONDONTWRITEBYTECODE="1")
PYTEST = ("-m","pytest","-p","no:cacheprovider","-W","error","-v")


def gate():
    while os.getloadavg()[0]>24:
        print("CPU load above 24, backing off",flush=True)
        time.sleep(30)


def uv(*pins):
    return ["uv","run","--isolated","--no-project",
            *(x for pin in pins for x in ("--with",pin)),"python"]


def git(repo,*args,check=True):
    return subprocess.run(["git","-C",str(repo),*args],check=check,capture_output=True)


def ancestry(repo):
    assert git(repo,"merge-base","--is-ancestor",BASE,SUBJECT).returncode==0
    assert git(repo,"merge-base","--is-ancestor",BASE,"HEAD").returncode==0
    for ref in ("c3c4dca","a0a5f68","417c8be"):
        for end in (SUBJECT,"HEAD","ddc1b73","6a4e603"):
            assert git(repo,"merge-base","--is-ancestor",ref,end,check=False).returncode==1


def archive(repo):
    ancestry(repo)
    REPLAY.mkdir()  # refuse to mix generations
    packed = git(repo,"archive",SUBJECT,SUBDIR).stdout
    with tarfile.open(fileobj=io.BytesIO(packed)) as tar:
        for member in tar:
            if not member.isfile():
                continue
            relative = Path(member.name).relative_to(SUBDIR)
            assert ".." not in relative.parts
            out = REPLAY/relative
            out.parent.mkdir(parents=True,exist_ok=True)
            out.write_bytes(tar.extractfile(member).read())


def add_pinned_coefficients(repo):
    p = ("ddc1b73:exploratory/wave16_track16a_ftheory_p39_spectrum/"
         "data/instance_coefficients.json")
    (REPLAY/"p39_pinned_sections.json").write_bytes(git(repo,"show",p).stdout)


def scan_subject_text():
    probable_text = {".py",".lean",".log",".md",".tsv",".json",".jsonl",""}
    files = [p for p in REPLAY.rglob("*") if p.is_file() and p.suffix in probable_text
             and p.name!="p39_pinned_sections.json"]
    suspect = []
    for file in files:
        text = file.read_bytes().decode("utf-8")
        if re.search(r"[\x00-\x08\x0b-\x1f\x7f-\x9f]",text):
            suspect.append(str(file.relative_to(REPLAY)))
    return {"subject_text_files":len(files),"subject_controls":suspect}


def logged(command, cwd, log):
    gate()
    with (HERE/log).open("w") as f:
        subprocess.run(command,cwd=cwd,env=CAPS,stdout=f,stderr=subprocess.STDOUT,check=True)


def mutation(reldir, keys, new_value, test):
    path = REPLAY/reldir
    saved = path.read_bytes()
    data = json.loads(saved)
    parent = data
    for key in keys[:-1]:
        parent = parent[key]
    old_value = parent[keys[-1]]
    assert old_value!=new_value
    parent[keys[-1]] = new_value
    try:
        path.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
        gate()
        result = subprocess.run([*uv(*PINS,"pytest==9.0.1"),*PYTEST,f"test_track17b.py::{test}"],
                                cwd=REPLAY,env=CAPS,capture_output=True,text=True)
    finally:
        path.write_bytes(saved)
    caught = (result.returncode==1 and "1 failed" in result.stdout
              and "AssertionError" in result.stdout and test in result.stdout)
    return {"file":reldir,"path":keys,"old":old_value,"new":new_value,
            "test":test,"exit":result.returncode,"caught":caught,
            "failure_line":next((line for line in result.stdout.splitlines()
                                 if line.startswith("FAILED ")),None)}


def mutations():
    probes = [
        ("results/hit_bases.json",[1,"tau_star"],"22","test_hits_recertified_from_stored_fans"),
        ("p39_stopgo.json",["lattice","smith_nonunit",0],3,"test_stopgo_handoff_equals_fresh_recomputation"),
        ("p39_stopgo.json",["lattice","x_dot_x"],"149","test_stopgo_handoff_equals_fresh_recomputation"),
    ]
    return [mutation(*probe) for probe in probes]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo",type=Path,default=HERE)
    ap.add_argument("--no-all-bounds",action="store_true")
    ap.add_argument("--use-replay",action="store_true",
                    help="finish an already archived and replayed audit snapshot")
    args = ap.parse_args()
    if not args.use_replay:
        archive(args.repo)
    else:
        ancestry(args.repo)
    try:
        if not args.use_replay:
            text_scan = scan_subject_text()
            logged([*uv(*PINS,"pytest==9.0.1"),*PYTEST,"test_track17b.py"],
                   REPLAY,"replay_pytest.log")
            logged([sys.executable,"reproduce.py","--no-scan"],REPLAY,"replay_no_scan.log")
        else:
            text_scan = scan_subject_text()
        add_pinned_coefficients(args.repo)
        logged([*uv(*PINS,"sympy==1.14.0"),"independent.py"],HERE,"independent.log")
        if not args.use_replay or not (HERE/"sampling.json").exists():
            logged([*uv(*PINS),"scan_replay.py"],HERE,"scan_replay.log")
        checks = {"text":text_scan,"mutations":mutations()}
        checks["lean"] = json.loads((REPLAY/"results"/"lean_check.json").read_text())
        (HERE/"hygiene.json").write_text(json.dumps(checks,indent=2,allow_nan=False)+"\n")
        if not args.no_all_bounds:
            logged([*uv(*PINS),"all_bounds.py"],HERE,"all_bounds.log")
        if (HERE/"all_bounds.json").exists():
            subprocess.run([sys.executable,"handoff.py"],cwd=HERE,env=CAPS,check=True)
    finally:
        if not args.use_replay:
            shutil.rmtree(REPLAY)


if __name__ == "__main__":
    main()
