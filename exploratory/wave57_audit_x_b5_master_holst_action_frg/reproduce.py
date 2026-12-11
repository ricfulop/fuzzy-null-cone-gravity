"""Replay the audit and verify both owned trees, including after a sibling squash."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True

from verdict import DESIGN, classify

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BASE = DESIGN["base"]
LANE, MIRROR = DESIGN["lane"], DESIGN["mirror"]
FREEZE = "db31b8b06ef7088bf3d412756110bb2bae80b1d8"
FROZEN = {
    "design_gate.json": "7fdf442d8efb1dfa75415ccfff5907064cbbbe99fcf23ed92d3a85b52b8ff631",
    "verdict.py": "98880f39c8f276849888f681e2736da1420d3857f4dfaf63a3b2c37acdf0ddf9",
    "tests/test_gate.py": "f9f640f2ecc1cddda19b59f268d589cc2c449b8d2f9ea81bcd07476c2033b467",
}
FORBIDDEN = [
    bytes((111,114,120)),
    bytes((47,117,115,101,114,115,47)),
    bytes((47,104,111,109,101,47)),
    bytes((47,112,114,105,118,97,116,101,47,118,97,114,47)),
]


def git(*args):
    return subprocess.check_output(["git",*args],cwd=REPO)


def filenames(data):
    return {f.decode() for f in data.split(b"\0") if f}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def owned(commit, folder):
    out = {}
    for row in git("ls-tree","-rz",commit,"--",folder).split(b"\0"):
        if not row:
            continue
        identity, name = row.split(b"\t")
        mode, kind, blob = identity.decode().split()
        require(mode=="100644" and kind=="blob",f"Unexpected Git object in {name.decode()}")
        out[name.decode().removeprefix(folder+"/")] = blob
    require(bool(out),f"Missing ownership tree {folder} at {commit}")
    for name, expected in FROZEN.items():
        require(name in out and sha256(git("cat-file","blob",out[name])).hexdigest()==expected,
                f"Frozen bytes changed in {folder}/{name} at {commit}")
    return out


def custody():
    head = git("rev-parse","HEAD").decode().strip()
    require(git("rev-parse","--is-shallow-repository").strip()==b"false","Full ancestry is required")
    history = set(git("rev-list",head).decode().splitlines())
    require(BASE in history,"Audit anchor is absent from ancestry")
    for prohibited in DESIGN["forbidden_ancestors"]:
        check = subprocess.run(["git","cat-file","-e",prohibited+"^{commit}"],cwd=REPO,
                               stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
        require(prohibited not in history,
                f"Forbidden ancestor is reachable ({check.returncode}): {prohibited}")

    if FREEZE in history:
        require(git("rev-list","--parents","-n","1",FREEZE).decode().split()==[FREEZE,BASE],
                "Freeze parent changed")
        actual = filenames(git("diff-tree","--no-commit-id","--name-only","-r","-z",FREEZE))
        expected = {f"{folder}/{name}" for folder in (LANE,MIRROR) for name in FROZEN}
        require(actual==expected,"Freeze must contain exactly its six files")

    scope = git("rev-list","--full-history",f"{BASE}..{head}","--",LANE,MIRROR).decode().splitlines()
    require(bool(scope),"Audit lane history is empty")
    for commit in scope:
        require(owned(commit,LANE)==owned(commit,MIRROR),f"Lane and mirror differ at {commit}")

    files = owned(head,LANE)
    require(files==owned(head,MIRROR),"Lane and mirror Git blobs differ at HEAD")
    for folder in (LANE,MIRROR):
        directory = REPO/folder
        paths = set()
        for path in directory.rglob("*"):
            name = path.relative_to(directory).as_posix()
            require(not path.is_symlink(),f"Symlink in {folder}/{name}")
            require("__pycache__" not in path.parts and path.suffix!=".pyc",f"Bytecode in {folder}/{name}")
            if path.is_dir():
                continue
            require(path.is_file(),f"Non-regular checkout file in {folder}/{name}")
            paths.add(name)
            data = path.read_bytes()
            require(name in files and data==git("cat-file","blob",files[name]),
                    f"Checkout differs from HEAD in {folder}/{name}")
            require(not any(seq in data.lower() or seq in name.lower().encode() for seq in FORBIDDEN),
                    f"Forbidden bytes in {folder}/{name}")
            if path.suffix not in (".png",".pdf"):
                require(not any(char in data.decode() for char in map(chr,(0x2013,0x2014,0x2018,0x2019,0x201c,0x201d))),
                        f"Typography hygiene failure in {folder}/{name}")
        require(paths==files.keys(),f"Missing files in {folder}")
    require(not git("status","--porcelain","--",LANE,MIRROR),"Dirty audit index or checkout")
    return len(files)


def receipt(name):
    return json.loads((HERE/"results"/f"{name}.json").read_bytes())


def same_numbers(actual, expected):
    if type(actual) is dict and type(expected) is dict:
        return actual.keys()==expected.keys() and all(same_numbers(actual[k],expected[k]) for k in actual)
    if type(actual) is list and type(expected) is list:
        return len(actual)==len(expected) and all(same_numbers(a,b) for a,b in zip(actual,expected))
    if isinstance(actual,float) and type(expected) is float:
        return math.isclose(actual,expected,rel_tol=2e-9,abs_tol=5e-14)
    return type(actual) is type(expected) and actual==expected


def evidence():
    from make_figures import validate
    from formal import audit
    from frg import main as frg
    from physics import main as physics

    p, m2, lean, figures = physics(), frg(), audit(), validate()
    for name,actual in [("physics",p),("frg",m2),("formal",lean),("figures",figures)]:
        require(same_numbers(actual,receipt(name)),f"Independent {name} replay drift")
    target = receipt("pr_replay")
    tamper = receipt("tamper")
    committed_cases = receipt("committed_tamper")
    pins = receipt("pins")
    policy = receipt("execution")
    m1_done = len(p["m1"]["checks"])==9 and all(p["m1"]["checks"].values())
    m3_done = len(p["m3"]["ringdown"])==3 and len(p["m3"]["collider"])==4
    m2_done = len(m2["roots"])==30 and len(m2["trajectories"])==11 and not any(
        m2["roots"][f"{cutoff}/one_loop/{case}"]
        for cutoff in ("litim","exponential") for case in ("minimal","plateau"))
    lean_done = (
        lean["killed"]==lean["theorems"] and target["independent_lean"]["theorems"]==28
        and len(target["independent_lean"]["mutations_killed"])==28
    )
    pins_done = pins["total"]==110 and len(pins["records"])==4 and all(
        row["matches"] and row["status"]==200 and row["sorry"]==row["axioms"]==0
        for row in pins["records"])
    replays = target["base"]==BASE and target["direct_pytest"]==target["replay_pytest"]==39 and target["replay_exit"]==0
    counters = tamper["counterfactuals"]
    target_verdicts = {k:v["verdict"] for k,v in counters.items()}
    expected = {"F0":"MASTER_HOLST_PARTIALLY_BRIDGED","flag_only_control":"INVALID_FAIL_CLOSED"}
    expected.update(dict.fromkeys(("F1","F2","F3","F123","physical_sign"),"MASTER_HOLST_OBSTRUCTED"))
    return {
        "custody": all(policy[k]==0 for k in ("remote_pushes","opened_prs","spark_launches","cloud_runs"))
        and pins["vbm_writes"]==0,
        "replays_complete": replays,"m1_complete":m1_done,"m2_complete":m2_done,
        "m3_complete":m3_done,"lean_complete":lean_done,"pins_complete":pins_done,
        "figures_complete":len(figures)==2 and policy["figures_visually_inspected"],
        "counterfactuals_complete":target_verdicts==expected and len(committed_cases)==5
        and all(not row["full_reproduce"] for row in committed_cases.values()),
        "sign_derivation_valid": m2["B_mat_plateau"]>0 and m2_done,
        "decisive_other_contradiction":False,"material_amendments":True,
        "tamper_fixtures":len(tamper["fixtures"]),"new_theorems":lean["theorems"],
        "paid_usd":policy["paid_usd"],"baseline_verdict":target_verdicts["F0"],
        "physical_sign_verdict":target_verdicts["physical_sign"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true",required=True)
    parser.parse_args()
    count = custody()
    record = evidence()
    verdict = classify(record)
    require(verdict==receipt("execution")["verdict"] and verdict!="INVALID_FAIL_CLOSED",
            f"Audit receipt or verdict mismatch: {verdict}")
    print(f"PASS {verdict} | {count} files per copy | {record['new_theorems']} Lean theorems"
          f" | {record['tamper_fixtures']} fixtures | target {record['physical_sign_verdict']}")


if __name__ == "__main__":
    main()
