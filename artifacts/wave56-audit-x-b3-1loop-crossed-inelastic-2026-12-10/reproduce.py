"""Portable, sibling-merge-safe offline reproduction and custody verifier for Wave 56 Track 2A."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import DESIGN, classify_bytes, digest, hygiene, parse, require

REPO = HERE.parents[1]
LANE = DESIGN["custody"]["lane"]
MIRROR = DESIGN["custody"]["mirror"]
BASELINE = DESIGN["custody"]["base_commit"]
TASK0_FREEZE = "801c401ad6e591c39eb479a9e1ae13444794e501"
FROZEN_SHA256 = {
    "design_gate.json": "295cbc922264f50e264782e8477751dd67b3ce40e29f35e6921212917015a87d",
    "verdict.py": "5f5fc3360ce389f992c523ebab42e0c0c2f0772be8b1728769fb8d3e0a7f189d",
    "tests/test_gate.py": "8be917e2d3d5220919856389f16519625b33e60ac4d3bc031d9c1cee6f26ead6",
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
    out = {}
    for p in sorted(root.rglob("*")):
        rel = p.relative_to(root).as_posix()
        require(not p.is_symlink(), f"unexpected symlink: {rel}")
        require("__pycache__" not in rel and not rel.endswith(".pyc"), f"bytecode present: {rel}")
        if p.is_file():
            out[rel] = digest(p.read_bytes())
    return out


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


def verify_zero_target_imports() -> None:
    forbidden_re = re.compile(
        r"(?m)^\s*(?:from|import)\s+(?:.*wave56_b3_1loop_crossed_inelastic_cuts|kernel|physics|toy)\b"
    )
    for fname in ("indep_physics.py", "probe2_independent_rebuild.py", "probe3_escape_hatches.py"):
        src = (HERE / fname).read_text()
        require(forbidden_re.search(src) is None, f"forbidden target module import in {fname}")


def verify_custody(repo: Path) -> int:
    head = git(repo, "rev-parse", "HEAD").decode().strip()
    require(ancestry(repo, BASELINE, head) == 0, f"baseline {BASELINE} not in HEAD ancestry")

    for forbidden in DESIGN["custody"]["forbidden_ancestors"]:
        require(ancestry(repo, forbidden, head) == 1, f"forbidden ancestor reachable: {forbidden}")

    if ancestry(repo, TASK0_FREEZE, head) == 0:
        parents = git(repo, "rev-list", "--parents", "-n", "1", TASK0_FREEZE).decode().split()
        require(parents == [TASK0_FREEZE, BASELINE], "Task-0 freeze parent mismatch")
        task0_files = set(git(repo, "diff", "--name-only", BASELINE, TASK0_FREEZE).decode().splitlines())
        expected_task0 = {f"{folder}/{rel}" for folder in (LANE, MIRROR) for rel in FROZEN_SHA256}
        require(task0_files == expected_task0, f"Task-0 freeze touched unexpected paths: {sorted(task0_files)}")

    # Path-scoped rev-list ignores unrelated sibling commits before/after in squash or merge histories
    lane_commits = git(
        repo, "rev-list", "--full-history", f"{BASELINE}..{head}", "--", LANE, MIRROR
    ).decode().splitlines()
    require(bool(lane_commits), "no commits touching Wave 56 Track 2A lane or mirror after baseline")

    for commit in lane_commits:
        lane_t = owned_tree(repo, commit, LANE)
        mirror_t = owned_tree(repo, commit, MIRROR)
        require(bool(lane_t) and lane_t == mirror_t, f"lane vs mirror mismatch at commit {commit}")
        for folder in (LANE, MIRROR):
            for rel, expected_sha in FROZEN_SHA256.items():
                committed_sha = digest(git(repo, "show", f"{commit}:{folder}/{rel}"))
                require(committed_sha == expected_sha, f"frozen Task-0 file drift at {commit}: {folder}/{rel}")

    lane_files = file_digests(repo / LANE)
    mirror_files = file_digests(repo / MIRROR)
    require(lane_files == mirror_files, "lane vs mirror byte mismatch")

    for rel, expected_sha in FROZEN_SHA256.items():
        require(lane_files.get(rel) == expected_sha, f"frozen Task-0 file drift on disk: {rel}")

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
    parser.add_argument("--check", action="store_true", required=True)
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo = args.repo.resolve()

    n_files = verify_custody(repo)
    verify_zero_target_imports()
    run_step("probe1_replay_tamper.py", "--check", "--repo", str(repo))
    run_step("probe2_independent_rebuild.py", "--check")
    run_step("probe3_escape_hatches.py", "--check")
    run_step("probe4_lean_gigalean.py", "--check")
    run_step("make_figures.py", "--check")
    run_step("probe5_counterfactuals_and_assemble.py", "--check")
    run_step("-m", "pytest", "-q", "-W", "error", "-p", "no:cacheprovider")

    ev_bytes = (HERE / "results/evidence.json").read_bytes()
    v_res = classify_bytes(ev_bytes, root_dir=HERE)
    require("error" not in v_res, f"evidence fail-closed error: {v_res}")
    saved_v = parse((HERE / "results/verdict.json").read_bytes())
    require(v_res["verdict"] == saved_v["verdict"], "verdict mismatch vs results/verdict.json")
    print(
        f"PASS Wave 56 Track 2A portable verification | {n_files}+{n_files} mirrored files | "
        f"verdict={v_res['verdict']} | target=PR #139 ({DESIGN['target']['verdict']})"
    )


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError, KeyError, AssertionError) as exc:
        print(f"INVALID_FAIL_CLOSED: {exc}", file=sys.stderr)
        raise SystemExit(1) from exc
