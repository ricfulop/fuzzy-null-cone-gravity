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
FROZEN = ("design_gate.json", "verdict.py", "tests/test_gate.py")
ENV = os.environ | {
    "PYTHONDONTWRITEBYTECODE":"1", "PYTEST_DISABLE_PLUGIN_AUTOLOAD":"1",
    "OMP_NUM_THREADS":"1", "OPENBLAS_NUM_THREADS":"1",
}


def git(*args):
    return subprocess.check_output(["git", *args], cwd=REPO)


def files(root):
    return {p.relative_to(root):digest(p.read_bytes()) for p in root.rglob("*") if p.is_file()}


def custody():
    head = git("rev-parse","HEAD").decode().strip()
    require(subprocess.run(["git","merge-base","--is-ancestor",FREEZE,head],cwd=REPO).returncode == 0,
            "Task-0 freeze ancestry")
    require(git("rev-list","--parents","-n","1",FREEZE).decode().split() == [FREEZE,DESIGN["baseline"]],
            "Task-0 anchor")
    for forbidden in DESIGN["forbidden_ancestors"]:
        result = subprocess.run(["git","merge-base","--is-ancestor",forbidden,head],cwd=REPO)
        require(result.returncode == 1, f"forbidden ancestry {forbidden}")
    for folder in (LANE,MIRROR):
        for name in FROZEN:
            path = folder + "/" + name
            pinned = git("show",FREEZE+":"+path)
            require((REPO/path).read_bytes() == pinned == git("show","HEAD:"+path), f"frozen gate drift: {name}")
    changed = git("diff","--name-only",DESIGN["baseline"],"HEAD").decode().splitlines()
    require(changed and all(p.startswith((LANE+"/",MIRROR+"/")) for p in changed), "research commit scope")
    hygiene(REPO/LANE)
    hygiene(REPO/MIRROR)
    actual = files(REPO/LANE)
    require(actual == files(REPO/MIRROR), "research/artifact custody")
    tracked = git("ls-tree","-r","--name-only","HEAD","--",LANE).decode().splitlines()
    require({str(p) for p in actual} == {p.removeprefix(LANE+"/") for p in tracked}, "scope file inventory")
    for path,actual_sha in actual.items():
        require(digest(git("show",f"HEAD:{LANE}/{path}")) == actual_sha, f"uncommitted artifact drift {path}")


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
