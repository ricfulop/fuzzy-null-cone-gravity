"""Portable offline reproduction and custody verifier for Wave 53 Track 1 (W53-HARDENING-B4-PAGE-6PT)."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys

from verdict import DESIGN, HERE, digest, hygiene, parse, require

REPO = HERE.parents[1]
LANE = DESIGN["lane"]
MIRROR = DESIGN["mirror"]
TASK0_FREEZE = "59f5b011a7c0a567bbac9d12e96d879a0b8e2de1"
FROZEN_SHA256 = {
    "design_gate.json": "74b429e365081a2586f960a5119e2605d7dd88ba62ae7363099280261744f232",
    "verdict.py": "fe0a72a8a1fc06578c8022ec5ee88094a042fa91fa33f7a5986783ff82971d04",
    "tests/test_gate.py": "234fd1529ab440b69401561c10ee56736cdf54b30a51676aeb94fb004b6b0ae6",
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
    return {
        str(p.relative_to(root)): digest(p.read_bytes())
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }


def ancestry(repo: Path, commit: str, head: str) -> int:
    """Single-branch-clone-safe ancestry test (never fails with git exit 128 on absent unreachable commits)."""
    if subprocess.run(
        ["git", "cat-file", "-e", f"{commit}^{{commit}}"], cwd=repo, stderr=subprocess.DEVNULL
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
    has_task0 = ancestry(repo, TASK0_FREEZE, head) == 0
    if has_task0:
        parents = git(repo, "rev-list", "--parents", "-n", "1", TASK0_FREEZE).decode().split()
        require(parents == [TASK0_FREEZE, DESIGN["baseline_commit"]], "Task-0 freeze parent mismatch")
    if has_task0 or head_parents == [head, DESIGN["baseline_commit"]]:
        changed = git(repo, "diff", "--name-only", DESIGN["baseline_commit"], head).decode().splitlines()
        require(
            bool(changed) and all(p.startswith((LANE + "/", MIRROR + "/")) for p in changed),
            f"out-of-scope edits detected: {changed}",
        )
    for forbidden in DESIGN["forbidden_ancestors"]:
        require(ancestry(repo, forbidden, head) == 1, f"forbidden ancestor reachable: {forbidden}")

    lane_files = file_digests(repo / LANE)
    mirror_files = file_digests(repo / MIRROR)
    require(lane_files == mirror_files, "lane vs mirror byte mismatch")
    require(not any("__pycache__" in rel or rel.endswith(".pyc") for rel in lane_files), "bytecode cache present")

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


def run_step(*args: str) -> None:
    subprocess.run([sys.executable, "-B", "-W", "error", *args], cwd=HERE, env=ENV, check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Run full offline verification")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo = args.repo.resolve()

    verify_custody(repo)
    run_step("gigalean_pin_verifier.py", "--check", "--repo", str(repo))
    run_step("schema_v5.py", "--check", "--repo", str(repo))
    run_step("harvest.py", "check", "--repo", str(repo))
    run_step("make_figures.py", "--check")
    run_step("lean_cert.py", "--check")
    run_step("assemble_verdict.py", "--check", "--repo", str(repo))
    run_step("-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q")

    verdict_doc = parse((HERE / "results/verdict.json").read_bytes())
    lean_doc = parse((HERE / "results/lean_audit.json").read_bytes())
    print(
        f"Wave 53 Track 1 portable verification PASSED: verdict={verdict_doc['verdict']}, "
        f"Lean={lean_doc['theorems']}/{lean_doc['semantic_mutations_killed']} killed (axioms={lean_doc['axioms']}), "
        f"custody & mirror verified."
    )


if __name__ == "__main__":
    main()
