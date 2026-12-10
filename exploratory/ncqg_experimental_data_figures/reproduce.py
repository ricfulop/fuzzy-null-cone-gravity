"""Portable offline custody, hygiene, data, figure, and test verifier for NCQG-EXP-DATA-FIGURES."""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DESIGN = json.loads((HERE / "design_gate.json").read_bytes())
LANE = DESIGN["lane"]
MIRROR = DESIGN["mirror"]

ENV = os.environ | {
    "PYTHONDONTWRITEBYTECODE": "1",
    "PYTEST_DISABLE_PLUGIN_AUTOLOAD": "1",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "NCQG_IN_REPRODUCE": "1",
}


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def digest(blob: bytes) -> str:
    return sha256(blob).hexdigest()


def git(repo: Path, *args: str) -> bytes:
    return subprocess.check_output(["git", *args], cwd=repo)


def file_digests(root: Path) -> dict[str, str]:
    require(root.is_dir(), f"Missing directory: {root}")
    return {
        str(p.relative_to(root)): digest(p.read_bytes())
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }


def ancestry(repo: Path, commit: str, head: str) -> int:
    """Single-branch-clone-safe ancestry test (never fails with git exit 128 on absent commits)."""
    probe = subprocess.run(
        ["git", "cat-file", "-e", f"{commit}^{{commit}}"],
        cwd=repo,
        stderr=subprocess.DEVNULL,
    )
    if probe.returncode == 0:
        res = subprocess.run(["git", "merge-base", "--is-ancestor", commit, head], cwd=repo)
        require(res.returncode in (0, 1), f"ancestry probe failed for {commit}")
        return res.returncode
    require(
        git(repo, "rev-parse", "--is-shallow-repository").strip() == b"false",
        "cannot verify unavailable ancestor in a shallow repository",
    )
    return 0 if commit.encode() in git(repo, "rev-list", head).splitlines() else 1


def check_hygiene(root: Path) -> None:
    forbidden = [bytes(seq) for seq in DESIGN["forbidden_byte_sequences"]]
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = str(p.relative_to(root))
        require("__pycache__" not in rel and not rel.endswith(".pyc"), f"bytecode cache present: {rel}")
        if p.suffix.lower() in {".png", ".pdf"}:
            continue
        raw = p.read_bytes().lower()
        for tok in forbidden:
            require(tok not in raw, f"forbidden byte sequence detected in {rel}")
        if p.suffix.lower() == ".md" or rel == "figures/figure_captions.json":
            txt = p.read_text(encoding="utf-8")
            require("\u2013" not in txt and "\u2014" not in txt, f"disallowed Unicode dash in {rel}")


def verify_custody(repo: Path) -> str:
    head = git(repo, "rev-parse", "HEAD").decode().strip()
    head_parents = git(repo, "rev-list", "--parents", "-n", "1", head).decode().split()
    baseline = DESIGN["baseline_commit"]
    require(ancestry(repo, baseline, head) == 0, f"baseline commit {baseline} is not an ancestor of {head}")

    if head_parents == [head, baseline]:
        changed = git(repo, "diff", "--name-only", baseline, head).decode().splitlines()
        require(
            bool(changed) and all(p.startswith((LANE + "/", MIRROR + "/")) for p in changed),
            f"out-of-scope edits detected relative to {baseline}: {changed}",
        )

    for forbidden in DESIGN["forbidden_ancestors"]:
        require(ancestry(repo, forbidden, head) == 1, f"forbidden ancestor reachable: {forbidden}")

    lane_files = file_digests(repo / LANE)
    mirror_files = file_digests(repo / MIRROR)
    require(lane_files == mirror_files, "lane vs mirror byte mismatch")

    for folder in (LANE, MIRROR):
        check_hygiene(repo / folder)
        tracked = git(repo, "ls-tree", "-r", "--name-only", head, "--", folder).decode().splitlines()
        require(
            set(lane_files) == {p.removeprefix(folder + "/") for p in tracked},
            f"untracked or missing file in {folder}",
        )
        for rel, actual_sha in lane_files.items():
            committed_sha = digest(git(repo, "show", f"{head}:{folder}/{rel}"))
            require(actual_sha == committed_sha, f"uncommitted drift in {folder}/{rel}")
    return head


def run_step(*args: str) -> None:
    subprocess.run([sys.executable, "-B", "-W", "error", *args], cwd=HERE, env=ENV, check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Run full offline verification")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo = args.repo.resolve()

    head = verify_custody(repo)
    run_step("build_data_archive.py", "--check", "--repo", str(repo))
    run_step("make_figures.py", "--check")
    run_step("-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q")

    manifest = json.loads((HERE / "data/provenance_manifest.json").read_bytes())
    audit = json.loads((HERE / "figures/figure_audit.json").read_bytes())
    print(
        f"NCQG-EXP-DATA-FIGURES portable verification PASSED: "
        f"HEAD={head[:12]}, baseline={DESIGN['baseline_commit'][:12]}, "
        f"datasets={manifest['dataset_count']}, figures={len(audit['figures'])}/6, "
        f"custody/ancestry/hygiene/mirror verified."
    )


if __name__ == "__main__":
    main()
