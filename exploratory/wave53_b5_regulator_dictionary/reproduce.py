"""Portable offline reproduction and custody verifier for Wave 53 Track 3 (W53-B5-REGULATOR-DICTIONARY)."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys

from verdict import GATE, HERE, digest, hygiene, parse, require

REPO = HERE.parents[1]
LANE = GATE["lane"]
MIRROR = GATE["mirror"]
TASK0_FREEZE = "602df03a0eff5f9ff1ce66a1157b88269a1fa564"
FROZEN_SHA256 = {
    "design_gate.json": "534c780f806ced98e61de1830eb8097cf8f0616ad6a48fef8855b3b50397c699",
    "verdict.py": "af644b654941bd3158e55901f0f260ea603d5ef9105d04d56397318f3d9671d0",
    "tests/test_gate.py": "9b76997236c3bf3e36cd4c7f25199f52ca43d038109367c481c59656a79ed4fb",
}
ENV = os.environ | {
    "PYTHONDONTWRITEBYTECODE": "1",
    "PYTEST_DISABLE_PLUGIN_AUTOLOAD": "1",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}


def git(repo: Path, *args: str) -> bytes:
    return subprocess.check_output(["git", *args], cwd=repo)


def file_digests(root: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for p in sorted(root.rglob("*")):
        if p.is_file():
            require("__pycache__" not in p.parts and p.suffix != ".pyc", f"bytecode artifact in {root}: {p}")
            out[str(p.relative_to(root))] = digest(p.read_bytes())
    return out


def ancestry(repo: Path, commit: str, head: str) -> int:
    """Portable ancestry check that exits 0 on single-branch clones without unreachable objects."""
    if subprocess.run(
        ["git", "cat-file", "-e", f"{commit}^{{commit}}"],
        cwd=repo,
        stderr=subprocess.DEVNULL,
    ).returncode == 0:
        res = subprocess.run(["git", "merge-base", "--is-ancestor", commit, head], cwd=repo)
        require(res.returncode in (0, 1), f"ancestry probe failed for {commit}")
        return res.returncode
    require(
        git(repo, "rev-parse", "--is-shallow-repository").strip() == b"false",
        "cannot verify unavailable ancestor in a shallow repository",
    )
    return 0 if commit.encode() in git(repo, "rev-list", head).splitlines() else 1


def verify_custody(repo: Path) -> None:
    head = git(repo, "rev-parse", "HEAD").decode().strip()
    head_parents = git(repo, "rev-list", "--parents", "-n", "1", head).decode().split()
    baseline = GATE["baseline_commit"]
    has_task0 = ancestry(repo, TASK0_FREEZE, head) == 0
    if has_task0:
        parents = git(repo, "rev-list", "--parents", "-n", "1", TASK0_FREEZE).decode().split()
        require(parents == [TASK0_FREEZE, baseline], "Task-0 freeze parent mismatch")
    if has_task0 or head_parents == [head, baseline]:
        changed = git(repo, "diff", "--name-only", baseline, head).decode().splitlines()
        require(
            bool(changed) and all(p.startswith((LANE + "/", MIRROR + "/")) for p in changed),
            f"out-of-scope edits detected: {changed}",
        )
    for forbidden in GATE["forbidden_ancestors"]:
        require(ancestry(repo, forbidden, head) == 1, f"forbidden ancestor reachable: {forbidden}")

    lane_files = file_digests(repo / LANE)
    mirror_files = file_digests(repo / MIRROR)
    require(lane_files == mirror_files, "lane vs mirror byte mismatch")

    for rel, expected_sha in FROZEN_SHA256.items():
        require(lane_files.get(rel) == expected_sha, f"frozen Task-0 file drift: {rel}")

    for folder in (LANE, MIRROR):
        hygiene(repo / folder)
        tracked = git(repo, "ls-tree", "-r", "--name-only", head, "--", folder).decode().splitlines()
        require(
            set(lane_files) == {p.removeprefix(folder + "/") for p in tracked},
            f"untracked or missing file in {folder}",
        )
        for rel, actual_sha in lane_files.items():
            committed_sha = digest(git(repo, "show", f"{head}:{folder}/{rel}"))
            require(actual_sha == committed_sha, f"uncommitted drift in {folder}/{rel}")


def run_step(script: str, *args: str) -> None:
    subprocess.run([sys.executable, "-B", "-W", "error", script, *args], cwd=HERE, env=ENV, check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Run full offline verification and custody checks")
    parser.add_argument("--online", action="store_true", help="Also verify live read-only GigaLean API")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo = args.repo.resolve()

    if args.check:
        verify_custody(repo)
    suffix = ["--check"] if args.check else []
    run_step("pillar_b5a_gaunt.py", *suffix)
    run_step("pillar_b5b_scales.py", *suffix, "--repo", str(repo))
    run_step("lean_certificate.py", *suffix)
    gl_args = ["--check", "--repo", str(repo)]
    if args.online:
        gl_args.append("--online")
    run_step("gigalean_crossref.py", *gl_args)
    run_step("build_dictionary.py", *suffix)
    run_step("make_figures.py", *suffix)
    run_step("-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q")

    verdict = parse((HERE / "results/verdict.json").read_bytes())
    lean = parse((HERE / "results/lean_audit.json").read_bytes())
    gl = parse((HERE / "results/gigalean_crossref.json").read_bytes())
    print(
        f"Wave 53 Track 3 Boundary 5 verification PASSED: verdict={verdict['verdict']}, "
        f"Lean={lean['theorems']} theorems ({lean['semantic_mutations_killed']}/{lean['theorems']} mutants killed, axioms={lean['axioms']}), "
        f"GigaLean={gl['total_records']} files/{gl['total_declarations']} decls (0 sorries, 0 VBM writes), custody & mirror verified."
    )


if __name__ == "__main__":
    main()
