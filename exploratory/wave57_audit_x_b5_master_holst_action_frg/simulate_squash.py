"""Replay a disposable single-branch clone with sibling commits on both sides."""
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from reproduce import BASE, LANE, MIRROR, REPO


def verify():
    env = {**os.environ, "PYTHONDONTWRITEBYTECODE":"1"}

    def git(directory,*args,input=None):
        return subprocess.check_output(
            ["git","-c","user.name=Audit Fixture","-c","user.email=fixture@example.invalid",
             "-c","commit.gpgsign=false",*args],cwd=directory,input=input,env=env,
        )

    with TemporaryDirectory(prefix="holst_squash_") as temporary:
        root = Path(temporary)
        seed = root/"seed"
        clone = root/"clone"
        git(root,"clone","--quiet","--single-branch","--revision",BASE,str(REPO),str(seed))
        sibling = "simulated-sibling.txt"
        (seed/sibling).write_text("Sibling before squash\n")
        git(seed,"add",sibling)
        git(seed,"commit","-qm","Simulate sibling before audit")
        before = git(seed,"rev-parse","HEAD").decode().strip()
        patch = git(REPO,"diff","--binary",BASE,"HEAD","--",LANE,MIRROR)
        git(seed,"apply","--index","-",input=patch)
        git(seed,"commit","-qm","Simulate audit squash")
        squash = git(seed,"rev-parse","HEAD").decode().strip()
        (seed/sibling).write_text("Sibling after squash\n")
        git(seed,"add",sibling)
        git(seed,"commit","-qm","Simulate sibling after audit")
        after = git(seed,"rev-parse","HEAD").decode().strip()
        git(root,"clone","--quiet","--single-branch","--revision",after,str(seed),str(clone))
        scoped = git(clone,"rev-list","--full-history",f"{BASE}..HEAD","--",LANE,MIRROR).decode().split()
        assert scoped==[squash]
        print(f"Sibling before {before}\nAudit squash {squash}\nSibling after {after}",flush=True)
        for cmd in (
            ["pytest","-q","-W","error","-p","no:cacheprovider"],
            [sys.executable,"-B","reproduce.py","--check"],
        ):
            subprocess.run(cmd,cwd=clone/LANE,env=env,check=True)


if __name__ == "__main__":
    verify()
