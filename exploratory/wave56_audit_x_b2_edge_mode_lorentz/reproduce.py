"""Path-scoped offline replay, including a squash with unrelated siblings."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from verdict import evaluate, parse

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
LANE = "exploratory/wave56_audit_x_b2_edge_mode_lorentz"
MIRROR = "artifacts/wave56-audit-x-b2-edge-mode-lorentz-2026-12-10"
BASE = "42f5bde5fddc7a2c325381e58d131728b76ce496"
FREEZE = "66847e4c67a0ddf76d34b8b83383349da3e0b2dc"
FROZEN = {
    "design_gate.json": "01c826c4e99bd5507f6a843ccbc3ee02ea20e86937421373b33ee9fc3445c58f",
    "verdict.py": "d8d708963af3f73d2f25317c5afa71b8592bd4390d840802dcbc100ac41d16c2",
    "tests/test_gate.py": "acc994aecd56056fcd3327772e2124f6e6e25ba9bc02bc0e82cfd127cb01454e",
}
ENV = os.environ | dict(PYTHONDONTWRITEBYTECODE="1", PYTEST_DISABLE_PLUGIN_AUTOLOAD="1",
                        OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")


def require(check, message):
    if not check:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def git(*args):
    return subprocess.check_output(["git", *args], cwd=REPO)


def ancestry(commit, ancestors):
    status = subprocess.run(["git", "cat-file", "-e", f"{commit}^{{commit}}"], cwd=REPO,
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode
    require(status == 0 or git("rev-parse", "--is-shallow-repository").strip() == b"false",
            "cannot rule out unavailable ancestry in a shallow clone")
    return commit.encode() in ancestors


def tree(commit, folder):
    entries = {}
    for record in git("ls-tree", "-rz", commit, "--", folder).decode().split("\0"):
        if record:
            meta, path = record.split("\t", 1)
            mode, kind, h = meta.split()
            require(mode == "100644" and kind == "blob", f"nonregular owned path {path}")
            entries[path.removeprefix(folder + "/")] = h
    return entries


def custody():
    head = git("rev-parse", "HEAD").decode().strip()
    all_ancestors = set(git("rev-list", head).splitlines())
    require(ancestry(BASE, all_ancestors), "pinned target outside HEAD ancestry")
    design = parse((HERE / "design_gate.json").read_bytes())
    for forbidden in design["forbidden"]:
        require(not ancestry(forbidden, all_ancestors), f"forbidden ancestor {forbidden}")

    allowed = (LANE + "/", MIRROR + "/")
    if ancestry(FREEZE, all_ancestors):
        require(git("rev-list", "--parents", "-n", "1", FREEZE).decode().split() == [FREEZE, BASE],
                "freeze parent")
        expected = {f"{folder}/{name}" for folder in (LANE, MIRROR) for name in FROZEN}
        actual = git("diff", "--name-only", BASE, FREEZE).decode().splitlines()
        require(set(actual) == expected, "freeze path count or location")

    commits = git("rev-list", "--full-history", f"{BASE}..{head}", "--", LANE, MIRROR).decode().splitlines()
    require(bool(commits), "missing audit commit")
    for commit in commits:
        parents = git("rev-list", "--parents", "-n", "1", commit).decode().split()[1:]
        if len(parents) == 1:
            touches = git("diff-tree", "-r", "--no-commit-id", "--no-renames", "--name-only", commit).decode().splitlines()
            require(bool(touches) and all(path.startswith(allowed) for path in touches),
                    f"out-of-scope path in lane history at {commit}")
        entries = tree(commit, LANE)
        require(entries and entries == tree(commit, MIRROR), f"mirror differs at {commit}")
        for rel, sha in FROZEN.items():
            require(digest(git("show", f"{commit}:{LANE}/{rel}")) == sha, f"frozen drift {rel}")

    require(not git("status", "--porcelain", "--", LANE, MIRROR).strip(), "dirty lane or mirror")
    owned = tree(head, LANE)
    banned = bytes((111, 114, 120))
    private = [b"/" + part + b"/" for part in (b"Users", b"home", b"private/var")]
    for folder in (LANE, MIRROR):
        root = REPO / folder
        actual = set()
        for path in root.rglob("*"):
            require(not path.is_symlink(), "symlink in owned tree")
            rel = path.relative_to(root).as_posix()
            require("__pycache__" not in rel and not rel.endswith(".pyc"), f"bytecode in {rel}")
            if path.is_file():
                actual.add(rel)
                data = path.read_bytes()
                require(banned not in data.lower() and banned not in rel.lower().encode(),
                        f"reserved token in {rel}")
                require(not any(marker in data for marker in private), f"private host path in {rel}")
                require(rel in owned and data == git("cat-file", "blob", owned[rel]),
                        f"owned file differs from HEAD in {rel}")
        require(actual == set(owned), "missing owned file")
    return len(owned)


def finite(value):
    if type(value) is float:
        require(math.isfinite(value), "overflow or nonfinite JSON value")
    elif isinstance(value, list):
        for item in value:
            finite(item)
    elif isinstance(value, dict):
        for item in value.values():
            finite(item)


def build_evidence():
    design = parse((HERE / "design_gate.json").read_bytes())
    digests = {}
    docs = {}
    for rel in design["sources"]:
        p = HERE / rel
        data = p.read_bytes()
        digests[rel] = digest(data)
        docs[p.stem] = parse(data)
        finite(docs[p.stem])
    physics, hostile, lean, pins, figures = (docs[n] for n in ("physics", "hostile", "lean", "pins", "figures"))
    slab, e1, e2, a, b = (physics[k] for k in ("slab", "e1", "e2", "e3a", "e3b"))
    e1_check = (slab["dimension"] == 480 and slab["gauss"] == 0 and slab["flux"] == [256, 224]
                and slab["vertical"] == [240, 240]
                and all(math.isclose(x, y, abs_tol=5e-7) for x, y in zip(
                    [slab["gap"], slab["stress"], *slab["even"], slab["odd"]],
                    [1.166277859729, 8.788626737872, 6.618429, 7.921788, 2.]))
                and max(e1["mixed9"] + e1["u1_mixed9"]) < 1e-12
                and all(abs(x - 2*math.sqrt(2/3)) < 1e-12 for x in e1["boost3"])
                and all(abs(r["normalized"]-1) < 1e-12 for r in e1["sectors"].values())
                and e1["broken_corner_gauss"] == .5)
    e2_check = (e2["coboundary"]["boostboost"] < 1e-12 and e2["vector"]["rotboost"] < 1e-12
                and e2["vector"]["boostboost"] > 1 and e2["nonhermitian_undeformed"] < 1e-12
                and e2["nonhermitian_coboundary"]["boostboost"] < 1e-12
                and all(abs(r["full"]["operator"]-1) < 1e-12
                        and r["interior_all15"]["interior"] < 1e-10
                        and abs(r["interior_all15"]["edge"]-2) < 1e-10 for r in e2["arbitrary"].values()))
    headline = b["sweeps"]["128/3"]
    shared = b["stress"]["shared_headline"]
    match = (all(math.isclose(x, y, rel_tol=.05) for x, y in zip(
        [headline["baseline"]["quadrature"], headline["so3"], headline["hermiticity"], b["decay"],
         headline["spike"]["power30"]], [2.9699463154e-7, 3.7091419745e-14, 6.2647478699e-14,
                                       5.099308616e-14, 2.032392663e9]))
             and abs(a["grids"]["128"]["ceiling"]-128) < 1e-10 and a["grids"]["128"]["interior"] < 1e-12)
    witness = physics["tensor_witness"]
    metrics = dict(
        target_tests=hostile["fresh_clone_tests"], target_check=hostile["fresh_clone_check"],
        fixtures=len(hostile["fixtures"]), accepted_forgery=sum(r["accepted"] for r in hostile["fixtures"]),
        e1_rebuilt=e1_check, e2_rebuilt=e2_check,
        clock_headline_rel=headline["baseline"]["quadrature"], clock_headline_matches=match,
        clock_boundary_rel=b["stress"]["shared_ceiling_q123"]["joint"],
        coupling_identity=witness["discrepancy"] < 1e-12 and witness["cross"] > 0,
        quadrature_error=abs(shared["joint"]-headline["baseline"]["quadrature"]),
        scalar_shift_obstructed=a["fixed_axis_floor"] == b["stress"]["mass_shell"]["axial_scalar_rxy_floor"] == 1.,
        angular_wall=b["sweeps"]["160/4"]["wall"]["joint"] > 1.,
        target_theorems=lean["target"]["theorems"], target_killed=lean["target"]["killed"],
        new_theorems=lean["audit"]["theorems"], new_killed=lean["audit"]["killed"],
        zero_axioms=lean["target"]["axioms"] == lean["audit"]["axioms"] == [],
        pins=sum(r["match"] and r["axioms"] == r["sorry"] == 0 for r in pins["rows"]),
        pin_declarations=sum(r["count"] for r in pins["rows"] if r["match"]),
        vbm_writes=pins["vbm_writes"], figures=len(figures), counterfactuals=len(hostile["counterfactuals"]))
    return dict(metrics=metrics, sha256=digests)


def comparable(a, b):
    if type(a) is float and type(b) is float:
        return math.isclose(a, b, rel_tol=.12, abs_tol=5e-9)
    if type(a) is dict and type(b) is dict:
        return a.keys() == b.keys() and all(comparable(a[k], b[k]) for k in a)
    if type(a) is list and type(b) is list:
        return len(a) == len(b) and all(comparable(x, y) for x, y in zip(a, b))
    return type(a) is type(b) and a == b


def step(*args):
    subprocess.run([sys.executable, "-B", "-W", "error", *args], env=ENV, cwd=HERE, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    bundle = build_evidence()
    decision = evaluate(bundle)
    require(decision != "INVALID_FAIL_CLOSED", "frozen audit evaluator failed closed")
    evidence = HERE / "evidence.json"
    verdict = HERE / "results/verdict.json"
    document = dict(verdict=decision, evidence_sha256=digest(
        (json.dumps(bundle, indent=2, sort_keys=True) + "\n").encode()))
    if not args.check:
        evidence.write_text(json.dumps(bundle, indent=2, sort_keys=True) + "\n")
        verdict.write_text(json.dumps(document, indent=2, sort_keys=True) + "\n")
        print(decision)
        return
    nfiles = custody()
    require(parse(evidence.read_bytes()) == bundle, "evidence mapping drift")
    require(digest(evidence.read_bytes()) == document["evidence_sha256"], "noncanonical evidence")
    require(parse(verdict.read_bytes()) == document, "verdict drift")
    with tempfile.TemporaryDirectory(prefix="wave56-b2-physics-") as tmp:
        regenerated = Path(tmp) / "physics.json"
        step("physics.py", "--output", str(regenerated))
        require(comparable(parse(regenerated.read_bytes()), parse((HERE / "results/physics.json").read_bytes())),
                "independent physics replay drift")
    step("lean_audit.py", "--check")
    step("figures/build.py", "--check")
    print(f"Wave 56 Track 1A offline check passed ({decision}, {nfiles}+{nfiles} files).")


if __name__ == "__main__":
    main()
