"""Portable offline path-scoped custody and evidence replay for Wave 57 Track 2."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys

from verdict import (
    DESIGN,
    HERE,
    digest,
    parse,
    require,
    verify_hygiene_tree,
    verify_local_sources,
)

REPO = HERE.parents[1]
BASELINE = DESIGN["baseline_commit"]
LANE = DESIGN["lane"]
MIRROR = DESIGN["mirror"]
TASK0_FREEZE = "b504d2be54ed9dad2941eadb923b902649b0a69a"
FROZEN_SHA256 = {
    "design_gate.json": "5209eef7d0c9cad0d9824393e332cbe9dca2545c31db442b6f45323ac0fbb9b7",
    "verdict.py": "d3b4c2d038f5b939e2c1940a69c3f45bd3a9abb7e44b208cbb54f0a32ed3c678",
    "tests/test_gate.py": "ec358be1a0e1d2f572130b44aac92c1ae865073dbc8e12da22bcf97a5e000260",
}
ENV = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1"}


def git(repo: Path, *args: str) -> bytes:
    return subprocess.check_output(["git", *args], cwd=repo)


def owned_tree(repo: Path, revision: str, folder: str) -> dict[str, str]:
    rows = git(repo, "ls-tree", "-rz", revision, "--", folder).decode("utf-8").split("\0")
    values: dict[str, str] = {}
    for row in filter(None, rows):
        metadata, path = row.split("\t", 1)
        mode, kind, blob = metadata.split()
        require(kind == "blob" and mode == "100644", f"{revision}: non-regular owned path {path}")
        values[path.removeprefix(folder + "/")] = blob
    return values


def file_digests(folder: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for path in sorted(folder.rglob("*")):
        rel = path.relative_to(folder).as_posix()
        require(not path.is_symlink(), f"symlink disallowed: {rel}")
        require("__pycache__" not in rel and not rel.endswith(".pyc"), f"bytecode present: {rel}")
        if path.is_file():
            out[rel] = digest(path.read_bytes())
    return out


def commit_paths(repo: Path, commit: str) -> set[str]:
    raw = git(repo, "diff-tree", "--no-commit-id", "--no-renames", "--name-only", "-r", "-z", commit)
    return {p.decode("utf-8") for p in raw.split(b"\0") if p}


def ancestry(repo: Path, commit: str, head: str) -> int:
    """Single-branch-clone-safe ancestry test (never fails with git exit 128 on absent commits)."""
    if subprocess.run(
        ["git", "cat-file", "-e", f"{commit}^{{commit}}"],
        cwd=repo,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    ).returncode == 0:
        res = subprocess.run(["git", "merge-base", "--is-ancestor", commit, head], cwd=repo)
        require(res.returncode in (0, 1), f"ancestry probe failed for {commit}")
        return res.returncode
    require(
        git(repo, "rev-parse", "--is-shallow-repository").strip() == b"false",
        "cannot verify unavailable ancestor in a shallow repository",
    )
    return 0 if commit.encode("ascii") in git(repo, "rev-list", head).splitlines() else 1


def verify_custody(repo: Path) -> int:
    head = git(repo, "rev-parse", "HEAD").decode("ascii").strip()
    require(ancestry(repo, BASELINE, head) == 0, f"baseline {BASELINE} not in HEAD ancestry")

    for forbidden in DESIGN["forbidden_ancestors"]:
        require(ancestry(repo, forbidden, head) == 1, f"forbidden ancestor reachable: {forbidden}")

    has_task0 = ancestry(repo, TASK0_FREEZE, head) == 0
    if has_task0:
        parents = git(repo, "rev-list", "--parents", "-n", "1", TASK0_FREEZE).decode("ascii").split()
        require(parents == [TASK0_FREEZE, BASELINE], "Task-0 freeze parent mismatch")
        task0_files = set(git(repo, "diff", "--name-only", BASELINE, TASK0_FREEZE).decode("utf-8").splitlines())
        expected_task0 = {f"{folder}/{rel}" for folder in (LANE, MIRROR) for rel in FROZEN_SHA256}
        require(task0_files == expected_task0, f"Task-0 freeze touched unexpected paths: {sorted(task0_files)}")

    # Path-scoped rev-list ignores unrelated sibling commits before/after in squash or merge histories
    lane_commits = git(
        repo, "rev-list", "--full-history", f"{BASELINE}..{head}", "--", LANE, MIRROR
    ).decode("ascii").splitlines()
    require(bool(lane_commits), "no commits touching Wave 57 Track 2 lane or mirror after baseline")

    for commit in lane_commits:
        parents = git(repo, "rev-list", "--parents", "-n", "1", commit).decode("ascii").split()
        if len(parents) == 2:
            paths = commit_paths(repo, commit)
            require(
                all(p.startswith((LANE + "/", MIRROR + "/")) for p in paths),
                f"out-of-scope path in lane commit {commit}: {sorted(paths)}",
            )
        lane_t = owned_tree(repo, commit, LANE)
        mirror_t = owned_tree(repo, commit, MIRROR)
        require(bool(lane_t) and lane_t == mirror_t, f"lane vs mirror mismatch at commit {commit}")
        for folder in (LANE, MIRROR):
            for rel, expected_sha in FROZEN_SHA256.items():
                committed_sha = digest(git(repo, "show", f"{commit}:{folder}/{rel}"))
                require(committed_sha == expected_sha, f"frozen Task-0 file drift at {commit}: {folder}/{rel}")

    lane_files = file_digests(repo / LANE)
    mirror_files = file_digests(repo / MIRROR)
    require(lane_files == mirror_files, "lane vs mirror byte mismatch on disk")
    require(not any("__pycache__" in rel or rel.endswith(".pyc") for rel in lane_files), "bytecode cache present")

    for rel, expected_sha in FROZEN_SHA256.items():
        require(lane_files.get(rel) == expected_sha, f"frozen Task-0 file drift on disk: {rel}")

    for folder in (LANE, MIRROR):
        verify_hygiene_tree(repo / folder)
        head_tree = owned_tree(repo, head, folder)
        require(set(lane_files) == set(head_tree), f"untracked or missing file in {folder}")
        for rel, actual_sha in lane_files.items():
            committed_sha = digest(git(repo, "cat-file", "blob", head_tree[rel]))
            require(actual_sha == committed_sha, f"uncommitted drift in {folder}/{rel}")

    require(not git(repo, "status", "--porcelain", "--", LANE, MIRROR), "lane or mirror dirty in git status")
    verify_local_sources(repo)
    return len(lane_files)


def run_step(*args: str) -> None:
    subprocess.run([sys.executable, "-B", "-W", "error", *args], cwd=HERE, env=ENV, check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", required=True, help="Run full offline portable verification")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo = args.repo.resolve()

    n_files = verify_custody(repo)
    run_step("pillar_m1_action.py", "--check", "--repo", str(repo))
    run_step("pillar_m2_frg.py", "--check", "--repo", str(repo))
    run_step("pillar_m3_obs.py", "--check", "--repo", str(repo))
    run_step("lean_check.py", "--check")
    run_step("gigalean_pins.py", "--check")
    run_step("figures.py", "--check")
    run_step("assemble.py", "--check", "--repo", str(repo))
    subprocess.run(
        [sys.executable, "-B", "-m", "pytest", "-q", "-W", "error", "-p", "no:cacheprovider"],
        cwd=HERE,
        env=ENV,
        check=True,
    )

    lean = parse((HERE / "results/lean_audit.json").read_bytes())
    gl = parse((HERE / "results/gigalean_pins.json").read_bytes())
    verdict_doc = parse((HERE / "results/verdict.json").read_bytes())
    execution = parse((HERE / "results/execution.json").read_bytes())
    print(
        f"PASS Wave 57 Track 2 ({DESIGN['track']}) | {n_files} files per copy | "
        f"{lean['theorems']}/{lean['mutations_killed']} Lean theorems/mutations, {lean['axioms']} axioms | "
        f"{gl['total_pins']} GigaLean pins ({gl['total_declarations']} decls, {gl['vbm_writes_performed']} VBM writes) | "
        f"3 Arial-only vector figures | paid=${execution['paid_spend_usd']} | "
        f"verdict={verdict_doc['verdict']}"
    )


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError, KeyError) as exc:
        print(f"INVALID_FAIL_CLOSED: {exc}", file=sys.stderr)
        raise SystemExit(1) from exc
