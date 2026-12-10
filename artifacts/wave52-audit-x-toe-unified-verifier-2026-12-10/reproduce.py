"""Portable offline reproduction and custody verifier for Wave 52 Track 3."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys

from verdict import GATE, HERE, digest, hygiene, parse, require

REPO = HERE.parents[1]
LANE = "exploratory/wave52_audit_x_toe_unified_verifier"
MIRROR = "artifacts/wave52-audit-x-toe-unified-verifier-2026-12-10"
TASK0_FREEZE = "d41ce6f001897a4e807ca66f29d0020ed762b59c"
FROZEN_SHA256 = {
    "design_gate.json": "d3ef28cea53098257373775008e5fe2c77a009674dc53ec7198600a5f2e2a49e",
    "verdict.py": "d33ded55c3608988392b59280894635dd0fada3ab32dffea41544e8ff747bea3",
    "tests/test_gate.py": "cefb8a8fee1e0ff3ba385e33d7e8bfa58432b634b9ad4e6ca51524fc4455a2c6",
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
    return {str(p.relative_to(root)): digest(p.read_bytes()) for p in sorted(root.rglob("*")) if p.is_file()}


def ancestry(repo: Path, commit: str, head: str) -> int:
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
        require(parents == [TASK0_FREEZE, GATE["baseline_commit"]], "Task-0 freeze parent mismatch")
    if has_task0 or head_parents == [head, GATE["baseline_commit"]]:
        changed = git(repo, "diff", "--name-only", GATE["baseline_commit"], head).decode().splitlines()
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Run full offline verification")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo = args.repo.resolve()

    verify_custody(repo)
    run_step("probe_a.py", "--check", "--repo", str(repo))
    run_step("harvest.py", "check", "--repo", str(repo))
    run_step("probe_c.py", "--check", "--repo", str(repo))
    run_step("probe_d.py", "--check", "--repo", str(repo))
    run_step("lean_audit_cert.py", "--check", "--repo", str(repo))
    run_step("make_figures.py", "--check")
    run_step("-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q")

    verdict = parse((HERE / "results/verdict.json").read_bytes())
    lean = parse((HERE / "results/lean_audit.json").read_bytes())
    print(
        f"Wave 52 Track 3 portable verification PASSED: verdict={verdict['verdict']}, "
        f"Lean={lean['theorems']}/{lean['semantic_mutations_killed']} killed, custody & mirror verified."
    )


if __name__ == "__main__":
    main()
