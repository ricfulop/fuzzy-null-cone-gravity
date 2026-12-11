"""Check the frozen design on the local branch or a clean squash merge."""
from hashlib import sha256
from pathlib import Path
import subprocess

BASE = "dcb589b52578da2f167aea38dc118fdf794c2d74"
FREEZE = "4bf726660dc77584a1242b60ddf20ca154ec2335"
LANE = "exploratory/wave59_concept_c_horizon_flux_de"
MIRROR = "artifacts/wave59-concept-c-horizon-flux-de-2026-12-10"
FORBIDDEN = {
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a2850eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
}
FROZEN = {
    "design_gate.json": "88d0c7aa551dd58b5a82f81087aca2b77ad1505cfc12bedb5ef466121b80cd1b",
    "verdict.py": "e52cb4fb4906dd2ed9ff222db0995a890f22800a6d1d6485550cd125cbae436c",
    "tests/test_gate.py": "6d4c853a555eae017edfda8ca6de512d223ee7dddd0c0014cdddd5fc894a9b53",
}


def custody(anchor):
    def git(*args):
        return subprocess.check_output(["git","-C",anchor,*args])

    repository = Path(git("rev-parse","--show-toplevel").decode().strip())
    ancestry = set(git("rev-list","HEAD").decode().splitlines())
    if BASE not in ancestry or FORBIDDEN & ancestry:
        raise ValueError("base or forbidden ancestry mismatch")
    if git("rev-parse","--is-shallow-repository").strip() != b"false":
        raise ValueError("repository must retain ancestry")
    reachable = FREEZE in ancestry
    tagged = [f"{folder}/{name}" for folder in (LANE,MIRROR) for name in FROZEN]
    for name in tagged:
        digest = FROZEN[name.split("/",2)[2]]
        if sha256((repository/name).read_bytes()).hexdigest() != digest:
            raise ValueError("modified frozen input "+name)
        for rev in (("HEAD",FREEZE) if reachable else ("HEAD",)):
            if sha256(git("show",f"{rev}:{name}")).hexdigest() != digest:
                raise ValueError("frozen Git object hash mismatch for "+name)
    commits = git("rev-list","--full-history",f"{BASE}..HEAD","--",f":(top){LANE}",f":(top){MIRROR}").decode().splitlines()
    if len(commits) != (2 if reachable else 1) or (reachable and commits[-1] != FREEZE):
        raise ValueError("unexpected owned commit topology")
    for commit in commits:
        parents = git("rev-list","--parents","-n","1",commit).decode().split()
        if len(parents) != 2:
            raise ValueError("expected single-parent owned commit")
        names = git("diff-tree","--no-commit-id","--name-only","--no-renames","-r","-z",commit).decode().split("\0")[:-1]
        if not names or any(not name.startswith((LANE+"/",MIRROR+"/")) for name in names):
            raise ValueError("owned commit touches unrelated paths")
        if commit == FREEZE and (set(names) != set(tagged) or parents[1] != BASE):
            raise ValueError("freeze topology or file set mismatch")
    return {"task0_reachable":reachable,"owned_commits":len(commits),"frozen_files":len(tagged)}
