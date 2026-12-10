"""Verify the frozen research packet, its mirror and all offline deliverables."""
import argparse
import os
import subprocess
import sys

from verdict import DESIGN, HERE, digest, hygiene, parse, require

REPO = HERE.parents[1]
LANE = "exploratory/wave52_toe_unified_verifier"
MIRROR = "artifacts/wave52-toe-unified-verifier-2026-12-10"
FREEZE = "8992928ab2804b13eff4eca43b6a0016a52092b5"
FROZEN_SHA256 = {
    "design_gate.json": "e5f764cbfae733707913fac913c4935832682052669c854f46279864b98d1ec9",
    "verdict.py": "aa315ea98b0089ef0f9098322c3f10f1d464c602a847522399bb7f15db689766",
    "tests/test_gate.py": "014637b6cfe384a878f7a05227b963396ba7bb08dcc349c2802d28c45fd65ba2",
}
ENV = os.environ | {
    "PYTHONDONTWRITEBYTECODE":"1", "PYTEST_DISABLE_PLUGIN_AUTOLOAD":"1",
    "OMP_NUM_THREADS":"1", "OPENBLAS_NUM_THREADS":"1",
}


def git(*args):
    return subprocess.check_output(["git", *args], cwd=REPO)


def files(root):
    return {p.relative_to(root):digest(p.read_bytes()) for p in root.rglob("*") if p.is_file()}


def ancestry(commit, head):
    if subprocess.run(["git", "cat-file", "-e", f"{commit}^{{commit}}"], cwd=REPO,
                      stderr=subprocess.DEVNULL).returncode == 0:
        result = subprocess.run(["git", "merge-base", "--is-ancestor", commit, head], cwd=REPO)
        require(result.returncode in (0, 1), f"could not check ancestry {commit}")
        return result.returncode
    # A full clone omits unreachable objects. Check the complete reachable history.
    require(git("rev-parse", "--is-shallow-repository").strip() == b"false",
            "ancestry of an unavailable commit requires full history")
    return 0 if commit.encode() in git("rev-list", head).splitlines() else 1


def custody():
    head = git("rev-parse","HEAD").decode().strip()
    if ancestry(FREEZE, head) == 0:
        require(git("rev-list","--parents","-n","1",FREEZE).decode().split() == [FREEZE,DESIGN["baseline"]],
                "Task-0 anchor")
        changed = git("diff","--name-only",DESIGN["baseline"],head).decode().splitlines()
        require(changed and all(p.startswith((LANE+"/",MIRROR+"/")) for p in changed), "research commit scope")
    for forbidden in DESIGN["forbidden_ancestors"]:
        require(ancestry(forbidden, head) == 1, f"forbidden ancestry {forbidden}")
    actual = files(REPO/LANE)
    require(actual == files(REPO/MIRROR), "research/artifact custody")
    for folder in (LANE,MIRROR):
        hygiene(REPO/folder)
        tracked = git("ls-tree","-r","--name-only",head,"--",folder).decode().splitlines()
        require({str(p) for p in actual} == {p.removeprefix(folder+"/") for p in tracked}, "scope file inventory")
        for path, actual_sha in actual.items():
            committed_sha = digest(git("show", f"{head}:{folder}/{path}"))
            pinned = FROZEN_SHA256.get(str(path))
            if pinned is not None:
                require(actual_sha == committed_sha == pinned, f"frozen gate drift: {path}")
            require(actual_sha == committed_sha, f"uncommitted artifact drift {path}")
        require(FROZEN_SHA256.keys() <= {str(p) for p in actual}, "frozen gate inventory")


def run(*args):
    subprocess.run([sys.executable,"-B","-W","error",*args],cwd=HERE,env=ENV,check=True)


def main(checking=False):
    custody()
    suffix = ["--check"] if checking else []
    run("toe_unified_verify.py", *suffix)
    run("lean_certificate.py", *suffix)
    run("gigalean_crossref.py", "--check")
    run("make_figures.py", *suffix)
    run("-m","pytest","-W","error","-p","no:cacheprovider","-q")
    card = parse((HERE/"results/toe_parameter_card.json").read_bytes())
    print(f"Schema {card['schema']} and Task-0 custody verified")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true")
    main(parser.parse_args().check)
