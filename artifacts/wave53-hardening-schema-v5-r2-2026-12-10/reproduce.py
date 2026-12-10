"""Portable, sibling-merge-safe offline reproduction and custody verifier for Wave 53 Track 1R."""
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
BASELINE = DESIGN["baseline_commit"]
TASK0_FREEZE = "537ed3845da015b09a155e639d99a0f191f62b5a"
FROZEN_SHA256 = {
    "design_gate.json": "6af88a537db15d6f705fc5298d7087dc3a31f092b8557323ab4137693cd9e75e",
    "verdict.py": "4ac93d5e8b2b5b73864f19031129a2a09a911428ca093a5d19787f3062bf53f3",
    "tests/test_gate.py": "9d114ea48f3e5e026bedcd562c20b8ffbd0489bc9097573b8cd56e5115adb255",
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
    """Single-branch-clone-safe ancestry test (never fails with git exit 128 on absent commits)."""
    if subprocess.run(
        ["git", "cat-file", "-e", f"{commit}^{{commit}}"],
        cwd=repo, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    ).returncode == 0:
        res = subprocess.run(["git", "merge-base", "--is-ancestor", commit, head], cwd=repo)
        require(res.returncode in (0, 1), f"ancestry probe failed for {commit}")
        return res.returncode
    require(
        git(repo, "rev-parse", "--is-shallow-repository").strip() == b"false",
        "cannot verify unavailable ancestor in a shallow repository",
    )
    return 0 if commit.encode() in git(repo, "rev-list", head).splitlines() else 1


def verify_custody(repo: Path) -> int:
    head = git(repo, "rev-parse", "HEAD").decode().strip()
    require(ancestry(repo, BASELINE, head) == 0, f"baseline {BASELINE} not in HEAD ancestry")

    for forbidden in DESIGN["forbidden_ancestors"]:
        require(ancestry(repo, forbidden, head) == 1, f"forbidden ancestor reachable: {forbidden}")

    has_task0 = ancestry(repo, TASK0_FREEZE, head) == 0
    if has_task0:
        parents = git(repo, "rev-list", "--parents", "-n", "1", TASK0_FREEZE).decode().split()
        require(parents == [TASK0_FREEZE, BASELINE], "Task-0 freeze parent mismatch")
        task0_files = set(git(repo, "diff", "--name-only", BASELINE, TASK0_FREEZE).decode().splitlines())
        expected_task0 = {f"{folder}/{rel}" for folder in (LANE, MIRROR) for rel in FROZEN_SHA256}
        require(task0_files == expected_task0, f"Task-0 freeze touched unexpected paths: {sorted(task0_files)}")

    # Sibling-merge-safe scope verification:
    # Check every single-parent commit in BASELINE..HEAD that touches LANE or MIRROR.
    # Sibling PRs before or unrelated commits on top do not touch LANE or MIRROR and remain unaffected.
    lane_commits = git(repo, "rev-list", f"{BASELINE}..{head}", "--", LANE, MIRROR).decode().splitlines()
    require(bool(lane_commits), "no commits touching Track 1R lane or mirror after baseline")
    for commit in lane_commits:
        c_parents = git(repo, "rev-list", "--parents", "-n", "1", commit).decode().split()
        if len(c_parents) == 2:
            changed = git(repo, "diff-tree", "--no-commit-id", "--name-only", "-r", commit).decode().splitlines()
            require(
                bool(changed) and all(p.startswith((LANE + "/", MIRROR + "/")) for p in changed),
                f"out-of-scope edits in commit {commit}: {changed}",
            )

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

    return len(lane_files)


def run_step(*args: str) -> None:
    subprocess.run([sys.executable, "-B", "-W", "error", *args], cwd=HERE, env=ENV, check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Run full offline verification")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo = args.repo.resolve()

    n_files = verify_custody(repo)
    run_step("gigalean_pin_verifier_v2.py", "--check", "--repo", str(repo))
    run_step("schema_v5_verifier_v2.py", "--check", "--repo", str(repo))
    run_step("lean_cert_r2.py", "--check")
    run_step("make_figures_r2.py", "--check", "--repo", str(repo))
    run_step("assemble_verdict_r2.py", "--check", "--repo", str(repo))
    run_step("-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q")

    verdict_doc = parse((HERE / "results/verdict.json").read_bytes())
    lean_doc = parse((HERE / "results/lean_audit.json").read_bytes())
    audit_doc = parse((HERE / "results/schema_v5_r2_audit.json").read_bytes())
    rm = audit_doc["rejection_matrix"]
    gl = audit_doc["gigalean_summary"]
    print(
        f"Wave 53 Track 1R portable verification PASSED: verdict={verdict_doc['verdict']}, "
        f"rejections={rm['total_rejected']}/{rm['total_vectors']} "
        f"(L5={rm['level5_rejected']}/18, L4={rm['level4_rejected']}/10, "
        f"G02={rm['g02_rejected']}/5, PR#103={rm['pr103_tampers_rejected']}/38), "
        f"GigaLean={gl['verified_records']}/12 ({gl['exact_head_count']} exact + "
        f"{gl['advanced_signature_preserved_count']} advanced_signature_preserved, {gl['total_declarations']} decls, 0 VBM writes), "
        f"Lean={lean_doc['theorems']}/{lean_doc['semantic_mutations_killed']} killed (axioms={lean_doc['axioms']}), "
        f"mirror={n_files}+{n_files} files verified."
    )


if __name__ == "__main__":
    main()
