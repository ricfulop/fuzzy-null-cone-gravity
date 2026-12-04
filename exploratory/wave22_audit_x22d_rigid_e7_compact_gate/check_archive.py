"""Exercise every archived handoff leaf through the archived test that reads it."""

import copy
import json
import re
import subprocess
import sys
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
SOURCE = "exploratory/wave22_track22d_rigid_e7_compact_gate"
PIN = "da85b62b5a0ac2fb0f006e22fec8b226ade3729f"
sys.path.insert(0, str(HERE / ".replay"))

from handoff import dump


def leaves(value, path=()):
    if isinstance(value, dict):
        for key, item in value.items():
            yield from leaves(item, (*path,key))
    elif isinstance(value, list):
        for key, item in enumerate(value):
            yield from leaves(item, (*path,key))
    else:
        yield path, value


def mutate(value, path):
    clone = copy.deepcopy(value)
    cursor = clone
    for key in path[:-1]:
        cursor = cursor[key]
    cursor[path[-1]] = {"mutation":cursor[path[-1]]}
    return clone


def read_at(ref, name, repo):
    return subprocess.check_output(["git","-C",str(repo),"show", f"{ref}:{SOURCE}/{name}"])


def run(repo):
    import test_track22d as original

    original.test_verdicts_and_handoff_consistent()
    handoff = original.load("handoff_22d.json")
    load_original = original.load
    missed = []
    rejected = []
    for path,_ in leaves(handoff):
        alt = mutate(handoff, path)
        with patch.object(original,"load",side_effect=lambda f: alt if f=="handoff_22d.json" else load_original(f)):
            try:
                original.test_verdicts_and_handoff_consistent()
            except AssertionError:
                rejected.append(list(path))
            else:
                missed.append(list(path))
    before = read_at("dc60693","decisions.tsv",repo).splitlines()
    after = read_at(PIN,"decisions.tsv",repo).splitlines()
    lean = read_at(PIN,"lean/Track22D.lean",repo).decode()
    lean_binary = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    claims = re.findall(r"^theorem (\w+)",lean,re.M)
    axiom_prints = "\n".join(f"#print axioms Track22D.{t}" for t in claims)
    response = subprocess.run([str(lean_binary),"--stdin"], input=lean+"\n"+axiom_prints+"\n",
                              capture_output=True,text=True,check=True,timeout=90)
    assert not response.stderr and "warning" not in response.stdout.lower()
    axioms = sorted(set(re.findall(r"\b(?:propext|Classical\.choice|Quot\.sound)\b",response.stdout)))
    return {"tested_leaves": len(rejected)+len(missed), "rejected": len(rejected), "missed":missed,
            "frozen_file_identity": {
                f:read_at("dc60693",f,repo)==read_at(PIN,f,repo) for f in ("design_gate.json","verdict.py")},
            "amendments_append_only":after[:len(before)]==before,
            "amendments":[x.decode().split("\t")[0] for x in after[len(before):]],
            "lean_theorems":len(claims), "lean_axioms":axioms}


if __name__ == "__main__":
    dump(HERE / "archive_audit.json", run(Path(sys.argv[1]) if len(sys.argv)>1 else HERE))
