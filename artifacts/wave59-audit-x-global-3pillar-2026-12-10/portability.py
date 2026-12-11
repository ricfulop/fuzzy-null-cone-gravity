"""Replay the committed audit before and after simulated squash delivery."""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from reproduce import BASE, FREEZE, LANE, MIRROR, object_exists
from target_replay import REPO, run


def check(clone):
    audit = clone/LANE
    output = run(sys.executable,"-B","-W","error","reproduce.py","--check",cwd=audit,check=False)
    if output.returncode:
        raise ValueError(output.stdout)
    tests = run(sys.executable,"-B","-m","pytest","-q","-W","error","-p","no:cacheprovider",cwd=audit)
    print(output.stdout.strip(),flush=True)
    print(tests.stdout.strip(),flush=True)
    return {"custody":output.stdout.splitlines()[0],"tests":tests.stdout.strip().splitlines()[-1].split(" in ")[0]}


def portability():
    branch = run("git","branch","--show-current",cwd=REPO).stdout.strip()
    if not branch:
        raise ValueError("run from the committed audit branch")
    final = run("git","rev-parse","HEAD",cwd=REPO).stdout.strip()
    with TemporaryDirectory(prefix="wave59-portable-") as tmp:
        temp = Path(tmp)
        staging = temp/"staging"
        run("git","clone","-q","--single-branch","--no-tags","--branch",branch,"--shared",
            str(REPO),str(staging),cwd=REPO)
        run("git","switch","-qc","pre-squash",FREEZE,cwd=staging)
        marker = staging/"audit-portability-marker.txt"
        marker.write_text("before implementation\n")
        run("git","add",marker.name,cwd=staging)
        run("git","commit","-qm","Unrelated before implementation",cwd=staging)
        run("git","cherry-pick",final,cwd=staging)
        marker.write_text("after implementation\n")
        run("git","commit","-qam","Unrelated after implementation",cwd=staging)
        before = check(staging)
        if "task0_reachable=True" not in before["custody"]:
            raise ValueError("freeze should be reachable")

        run("git","switch","-qc","post-squash",BASE,cwd=staging)
        marker.write_text("before squash\n")
        run("git","add",marker.name,cwd=staging)
        run("git","commit","-qm","Unrelated before squash",cwd=staging)
        run("git","restore","--source",final,"--staged","--worktree","--",LANE,MIRROR,cwd=staging)
        run("git","commit","-qm","Squash audited lane and mirror",cwd=staging)
        marker.write_text("after squash\n")
        run("git","commit","-qam","Unrelated after squash",cwd=staging)
        isolated = temp/"isolated"
        run("git","-c","pack.threads=1","clone","-q","--no-local","--single-branch",
            "--no-tags","--branch","post-squash",str(staging),str(isolated),cwd=REPO)
        if object_exists(isolated,FREEZE):
            raise ValueError("squash clone has original freeze object")
        after = check(isolated)
        if "task0_reachable=False" not in after["custody"]:
            raise ValueError("freeze should be unreachable")
    return {"pre_squash":before,"post_squash":after,"clones_removed":not Path(tmp).exists()}


if __name__=="__main__":
    print(json.dumps(portability(),indent=2))
