"""Recheck pinned Git history and replay Wave 50 in an isolated clone."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent
LANE="exploratory/wave51_audit_x_horizon_page_5pt"
W50="exploratory/wave50_horizon_page_5pt_bridge"
FREEZE="914bb0d66a7ce414656596eed7c20815dcdf7a28"
FROZEN=("design_gate.json","verdict.py","tests/test_gate.py")
GATE=json.loads((HERE/"design_gate.json").read_text())


def git(repo,*args):
    return subprocess.check_output(["git",*args],cwd=repo)


def audit_git(repo):
    a,b=GATE["baseline"],GATE["audited_author_commit"]
    base_tree,authored_tree=[git(repo,"rev-parse",f"{c}:{W50}").decode().strip() for c in (a,b)]
    own={f:sha256(git(repo,"show",f"{FREEZE}:{LANE}/{f}")).hexdigest() for f in FROZEN}
    previous={
        f:[sha256(git(repo,"show",f"{c}:{W50}/{f}")).hexdigest()
           for c in (GATE["audited_freeze"],a,b)]
        for f in FROZEN
    }
    exits={c:subprocess.run(["git","merge-base","--is-ancestor",c,"HEAD"],cwd=repo).returncode
           for c in GATE["forbidden_ancestors"]}
    ancestry=subprocess.run(["git","merge-base","--is-ancestor",FREEZE,"HEAD"],cwd=repo).returncode
    return {"tree_at_base":base_tree,"tree_at_author":authored_tree,"own_task0":own,
            "wave50_task0":previous,"forbidden_exit_codes":exits,
            "freeze_is_ancestor_exit":ancestry,"freeze_parent":git(repo,"rev-parse",FREEZE+"^").decode().strip()}


def live_replay(repo,original_log=None):
    with tempfile.TemporaryDirectory(prefix="wave51-replay-") as tmp:
        clone=Path(tmp)/"checkout"
        git(repo,"clone","--quiet","--shared","--no-checkout",str(repo),str(clone))
        git(clone,"checkout","--quiet","--detach",GATE["baseline"])
        env=os.environ | {"OMP_NUM_THREADS":"2","OPENBLAS_NUM_THREADS":"2"}
        def child(*args):
            return subprocess.check_output([sys.executable,"-I","-B",*args],cwd=clone/W50,env=env,text=True)
        reproduce=child("reproduce.py","--check",*(("--log",str(original_log.resolve())) if original_log else ()))
        pytest=child("-m","pytest","-W","error","-p","no:cacheprovider")
        lean=json.loads(child("lean_check.py"))
        return {"reproduce":reproduce.strip(),"pytest_passed":int(re.search(r"(\d+) passed",pytest).group(1)),
                "lean":lean,"git_status":git(clone,"status","--porcelain").decode().splitlines(),
                "original_log_sha256":sha256(original_log.read_bytes()).hexdigest() if original_log else None}


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--log",type=Path)
    a=p.parse_args()
    print(json.dumps(live_replay(HERE.parents[1],a.log),indent=2,sort_keys=True))


if __name__=="__main__":
    main()
