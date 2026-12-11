"""Portable, sibling-merge-safe offline verifier for Wave 56 Track 1 (W56-B2-EDGE-MODE-LORENTZ)."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys

from verdict import DESIGN, HERE, classify, digest, hygiene, parse, require

REPO = HERE.parents[1]
LANE = DESIGN["lane"]
MIRROR = DESIGN["mirror"]
BASELINE = DESIGN["baseline_commit"]
TASK0_FREEZE = "7a33ae911a9fd41ccfe59584b59e2a107be907d7"
FROZEN_SHA256 = {
    "design_gate.json": "77f8d771f5b7a567f006ec4acc2f3b756254cf0d473503026183865f352590f2",
    "verdict.py": "409c530e5be442d5a19b44287cd78a39ad3c9bf409e48906157d65ec092a87ab",
    "tests/test_gate.py": "92b27f508dea21d19171df21490314e154118dff2a176a4fd82c930f5927335d",
}
ENV = os.environ | {
    "PYTHONDONTWRITEBYTECODE": "1",
    "PYTEST_DISABLE_PLUGIN_AUTOLOAD": "1",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "PATH": os.pathsep.join((str(Path.home() / ".elan/bin"), os.environ.get("PATH", ""))),
}


def git(repo: Path, *args: str) -> bytes:
    return subprocess.check_output(["git", *args], cwd=repo)


def file_digests(root: Path) -> dict[str, str]:
    return {
        str(p.relative_to(root)): digest(p.read_bytes())
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }


def owned_tree(repo: Path, revision: str, folder: str) -> dict[str, str]:
    rows = git(repo, "ls-tree", "-rz", revision, "--", folder).decode().split("\0")
    values = {}
    for row in filter(None, rows):
        metadata, path = row.split("\t", 1)
        mode, kind, blob = metadata.split()
        require(kind == "blob" and mode == "100644", f"{revision}: non-regular owned path {path}")
        values[path.removeprefix(folder + "/")] = blob
    return values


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

    # Path-scoped rev-list ignores unrelated sibling commits before/after in squash or merge histories.
    lane_commits = git(
        repo, "rev-list", "--full-history", f"{BASELINE}..{head}", "--", LANE, MIRROR
    ).decode().splitlines()
    require(bool(lane_commits), "no commits touching Wave 56 Track 1 lane or mirror after baseline")

    allowed_prefixes = (LANE + "/", MIRROR + "/")
    for commit in lane_commits:
        parents = git(repo, "rev-list", "--parents", "-n", "1", commit).decode().split()[1:]
        if len(parents) == 1:
            touched = git(
                repo, "diff-tree", "--no-commit-id", "--no-renames", "--name-only", "-r", commit
            ).decode().splitlines()
            require(
                bool(touched) and all(p.startswith(allowed_prefixes) for p in touched),
                f"non-merge commit {commit} touched out-of-scope paths: {touched}",
            )
        lane_t = owned_tree(repo, commit, LANE)
        mirror_t = owned_tree(repo, commit, MIRROR)
        require(bool(lane_t) and lane_t == mirror_t, f"lane vs mirror mismatch at commit {commit}")
        for folder in (LANE, MIRROR):
            for rel, expected_sha in FROZEN_SHA256.items():
                committed_sha = digest(git(repo, "show", f"{commit}:{folder}/{rel}"))
                require(committed_sha == expected_sha, f"frozen Task-0 drift at {commit}: {folder}/{rel}")

    porcelain = git(repo, "status", "--porcelain", "--", LANE, MIRROR).decode().strip()
    require(porcelain == "", f"uncommitted changes in lane/mirror:\n{porcelain}")

    lane_files = file_digests(repo / LANE)
    mirror_files = file_digests(repo / MIRROR)
    require(lane_files == mirror_files, "lane vs mirror byte mismatch on disk")
    require(
        not any("__pycache__" in rel or rel.endswith(".pyc") for rel in lane_files),
        "bytecode cache present",
    )

    for rel, expected_sha in FROZEN_SHA256.items():
        require(lane_files.get(rel) == expected_sha, f"frozen Task-0 drift on disk: {rel}")

    for folder in (LANE, MIRROR):
        hygiene(repo / folder)
        head_tree = owned_tree(repo, head, folder)
        require(set(lane_files) == set(head_tree), f"untracked or missing file in {folder}")
        for rel, actual_sha in lane_files.items():
            committed_sha = digest(git(repo, "cat-file", "blob", head_tree[rel]))
            require(actual_sha == committed_sha, f"uncommitted drift in {folder}/{rel}")

    return len(lane_files)


def run_step(*args: str) -> None:
    subprocess.run([sys.executable, "-B", "-W", "error", *args], cwd=HERE, env=ENV, check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Run full offline portable verification")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo = args.repo.resolve()

    n_files = verify_custody(repo)
    run_step("pillar_e1_edge_modes.py", "--check")
    run_step("pillar_e2_matter_covariant.py", "--check")
    run_step("pillar_e3_observer_clock.py", "--check")
    run_step("lean_cert.py", "--check")
    run_step("gigalean_pins.py", "--check")
    run_step("make_figures.py", "--check")
    run_step("assemble_evidence.py", "--check")
    run_step("-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q")

    ev = parse((HERE / "results/evidence.json").read_bytes())
    verdict = classify(ev, base_dir=HERE)
    vdoc = parse((HERE / "results/verdict.json").read_bytes())
    require(verdict == vdoc["verdict"] and verdict != "INVALID_FAIL_CLOSED", f"verdict check failed: {verdict}")
    lean_doc = parse((HERE / "results/lean_audit.json").read_bytes())
    gl_doc = parse((HERE / "results/gigalean_pins.json").read_bytes())
    fig_doc = parse((HERE / "results/figure_audit.json").read_bytes())
    print(
        f"Wave 56 Track 1 portable verification PASSED: verdict={verdict}, "
        f"Lean={lean_doc['theorems']}/{lean_doc['mutations_killed']} killed (axioms={lean_doc['axioms_used']}), "
        f"GigaLean={gl_doc['summary']['pins_checked']} pins ({gl_doc['summary']['total_declarations']} decls, 0 VBM writes), "
        f"figures={fig_doc['figures_rendered']} (0 rasters), mirror={n_files}+{n_files} files verified."
    )


if __name__ == "__main__":
    main()
