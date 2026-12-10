"""Replay the pinned target or simulate an audit squash between sibling edits."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
BASE="cf04139566261d6428af2814a7c61aab6569cca3"
LANE=HERE.relative_to(ROOT).as_posix()
MIRROR="artifacts/wave55-audit-x-b1-cc-misaligned-susy-2026-12-10"
TARGET="exploratory/wave54_b1_cc_misaligned_susy_holographic"
ENV=os.environ|{"PYTHONDONTWRITEBYTECODE":"1","PYTEST_DISABLE_PLUGIN_AUTOLOAD":"1"}


def git(*args,cwd=ROOT):
    return subprocess.check_output(["git",*args],cwd=cwd,env=ENV,text=True).strip()


def checks(path):
    out=[]
    for args in (["reproduce.py","--check"],["-m","pytest","-q","-W","error","-p","no:cacheprovider"]):
        out.append(subprocess.check_output([sys.executable,"-B",*args],cwd=path,env=ENV,text=True).strip())
    return out


def replay(target):
    with tempfile.TemporaryDirectory() as td:
        clone=Path(td)/"repo"
        if target:
            ref="w55-b1-standalone-target-replay"
            git("update-ref","refs/heads/"+ref,BASE,"0"*40)
            try:
                git("clone","-q","--single-branch","--no-local","-b",ref,str(ROOT),str(clone))
            finally:
                git("update-ref","-d","refs/heads/"+ref,BASE)
            return dict(head=git("rev-parse","HEAD",cwd=clone),results=checks(clone/TARGET))
        branch=git("branch","--show-current")
        git("clone","-q","--single-branch","--no-local","-b",branch,str(ROOT),str(clone))
        def c(*args):
            return git(*args,cwd=clone)
        audit=c("rev-parse","HEAD")
        c("config","user.name","Wave55 Disposable Clone")
        c("config","user.email","local-audit@example.invalid")
        c("checkout","-q","--detach",BASE)
        (clone/"wave55_synthetic_sibling_before.txt").write_text("sibling before\n")
        c("add","wave55_synthetic_sibling_before.txt")
        c("commit","-qm","Synthetic unrelated predecessor")
        c("checkout",audit,"--",LANE,MIRROR)
        c("commit","-qm","Synthetic audit squash")
        (clone/"wave55_synthetic_sibling_after.txt").write_text("sibling after\n")
        c("add","wave55_synthetic_sibling_after.txt")
        c("commit","-qm","Synthetic unrelated successor")
        return dict(results={p:checks(clone/p) for p in (LANE,MIRROR)},synthetic_head=c("rev-parse","HEAD"))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target",action="store_true")
    args=parser.parse_args()
    out=replay(args.target)
    print(json.dumps(out,indent=2))
