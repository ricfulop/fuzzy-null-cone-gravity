"""Path-scoped, sibling-merge-safe and post-squash-safe offline verifier for Wave 59 Track 2.

Verifies:
- Single-branch git custody anchored on origin/main = dcb589b5... with all 4 forbidden ancestors
  portably absent via git cat-file -e + git rev-list
- Task-0 immutable freeze SHA-256 across every commit in BASE..HEAD -- LANE MIRROR and on disk,
  supporting both pre-merge two-commit branches (task0_reachable=True) and post-squash clones or
  main (task0_reachable=False) with unrelated sibling commits before and after
- Byte-identical lane/mirror parity (diff -rq exit 0), zero __pycache__/.pyc/symlinks, zero
  private host paths, zero IPv4, zero chat IDs, zero em/en dashes, and zero banned tokens in all
  text files and PDF text extractions
- Live offline replay of AB1, AB2/AB3, Lean 4.36.0 (26 theorems + 26 live mutations), GigaLean
  (5 pins, 0 VBM writes), 3 Arial-only zero-raster vector figures, evidence/counterfactuals
  assembly, pytest suite, and direct disk classification of results/evidence.json
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import (
    CHAT_ID_RE,
    DESIGN,
    IPV4_RE,
    digest,
    parse,
    read_verdict,
    require,
    verify_hygiene_tree,
    verify_local_sources,
)

REPO = HERE.parents[1]
BASELINE = DESIGN["baseline_commit"]
LANE = DESIGN["lane"]
MIRROR = DESIGN["mirror"]
TASK0_FREEZE = "af31256dd14e30130818d5977cde9f9e6de11a14"
FROZEN_SHA256 = {
    "design_gate.json": "d97f13fd472d185857c37752439572d27f917c4c0eb32ffebd380784c8016d2c",
    "verdict.py": "737680776d35acd8d0128119b98243be9c9cd7744442907708e96b8dfbdad91d",
    "tests/test_gate.py": "895eacd6fe0abe9a7eaec8d5ee89e8b873cf7bf5621c7f117f9ba92359183b03",
}
ENV = {
    **os.environ,
    "PYTHONDONTWRITEBYTECODE": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
}


def git(repo: Path, *args: str) -> bytes:
    return subprocess.check_output(["git", *args], cwd=repo)


def commit_exists(repo: Path, sha: str) -> bool:
    return (
        subprocess.run(
            ["git", "cat-file", "-e", f"{sha}^{{commit}}"],
            cwd=repo,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        ).returncode
        == 0
    )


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


def verify_pdf_text_hygiene(folder: Path) -> None:
    forbidden = [bytes(seq) for seq in DESIGN["forbidden_byte_sequences"]]
    for pdf in sorted(folder.rglob("*.pdf")):
        txt_bytes = subprocess.check_output(["pdftotext", str(pdf), "-"])
        low = txt_bytes.lower()
        for seq in forbidden:
            require(seq not in txt_bytes and seq not in low, f"banned token in PDF text: {pdf.name}")
        txt = txt_bytes.decode("utf-8", errors="ignore")
        require("\u2013" not in txt and "\u2014" not in txt, f"en/em dash in PDF text: {pdf.name}")
        require(CHAT_ID_RE.search(txt) is None, f"chat ID in PDF text: {pdf.name}")
        require(IPV4_RE.search(txt) is None, f"IPv4 in PDF text: {pdf.name}")


def verify_custody(repo: Path) -> int:
    require(HERE.relative_to(repo).as_posix() in (LANE, MIRROR), "unexpected verifier root")
    require(
        git(repo, "rev-parse", "--is-shallow-repository").strip() == b"false",
        "full single-branch history required",
    )
    head = git(repo, "rev-parse", "HEAD").decode("ascii").strip()
    ancestors = set(git(repo, "rev-list", head).decode("ascii").splitlines())
    require(BASELINE in ancestors, f"baseline {BASELINE} missing from HEAD ancestry")

    for bad in DESIGN["forbidden_ancestors"]:
        exists = commit_exists(repo, bad)
        require(not (exists and bad in ancestors), f"forbidden ancestor reachable: {bad}")
        require(bad not in ancestors, f"forbidden ancestor in rev-list: {bad}")

    has_task0 = commit_exists(repo, TASK0_FREEZE) and (TASK0_FREEZE in ancestors)
    expected_t0 = {f"{d}/{rel}" for d in (LANE, MIRROR) for rel in FROZEN_SHA256}
    if has_task0:
        parents = git(repo, "rev-list", "--parents", "-n", "1", TASK0_FREEZE).decode("ascii").split()
        require(parents == [TASK0_FREEZE, BASELINE], f"Task-0 freeze parent mismatch: {parents}")
        t0_files = commit_paths(repo, TASK0_FREEZE)
        require(t0_files == expected_t0, f"Task-0 file set mismatch: {sorted(t0_files)}")
        post_t0_touch = git(
            repo, "rev-list", "--full-history", f"{TASK0_FREEZE}..{head}", "--", *sorted(expected_t0)
        ).decode("ascii").strip()
        require(not post_t0_touch, f"Task-0 frozen files modified after freeze: {post_t0_touch}")

    # Path-scoped, sibling-merge-safe and post-squash-safe commit inspection via BASE..HEAD -- LANE MIRROR
    scoped = git(
        repo, "rev-list", "--full-history", f"{BASELINE}..{head}", "--", LANE, MIRROR
    ).decode("ascii").splitlines()
    require(bool(scoped), "no Wave 59 Track 2 commits found between baseline and HEAD")

    for rev in scoped:
        parents = git(repo, "rev-list", "--parents", "-n", "1", rev).decode("ascii").split()
        if len(parents) == 2:
            paths = commit_paths(repo, rev)
            require(
                bool(paths) and all(p.startswith((LANE + "/", MIRROR + "/")) for p in paths),
                f"out-of-scope path in lane commit {rev}: {sorted(paths)}",
            )
        lane_t = owned_tree(repo, rev, LANE)
        mirror_t = owned_tree(repo, rev, MIRROR)
        require(bool(lane_t) and lane_t == mirror_t, f"lane/mirror mismatch at {rev}")
        for rel, expected_sha in FROZEN_SHA256.items():
            require(rel in lane_t, f"frozen file {rel} missing at {rev}")
            blob_sha = digest(git(repo, "cat-file", "blob", lane_t[rel]))
            require(blob_sha == expected_sha, f"frozen Task-0 file {rel} drifted at {rev}")

    subprocess.run(["diff", "-rq", str(repo / LANE), str(repo / MIRROR)], check=True)
    lane_files = file_digests(repo / LANE)
    mirror_files = file_digests(repo / MIRROR)
    require(lane_files == mirror_files, "lane vs mirror byte mismatch on disk")
    for rel, expected_sha in FROZEN_SHA256.items():
        require(lane_files.get(rel) == expected_sha, f"frozen Task-0 digest drift on disk: {rel}")

    for folder in (LANE, MIRROR):
        folder_path = repo / folder
        verify_hygiene_tree(folder_path)
        verify_pdf_text_hygiene(folder_path)
        head_t = owned_tree(repo, head, folder)
        require(set(lane_files) == set(head_t), f"untracked/missing files in {folder}")
        for rel, actual_sha in lane_files.items():
            committed_sha = digest(git(repo, "cat-file", "blob", head_t[rel]))
            require(actual_sha == committed_sha, f"uncommitted drift in {folder}/{rel}")

    require(not git(repo, "status", "--porcelain", "--", LANE, MIRROR), "lane or mirror dirty in git status")
    verify_local_sources(repo)
    print(
        f"Custody PASS: {len(lane_files)} files per copy | 4 forbidden ancestors absent | "
        f"scoped_commits={len(scoped)} | task0_reachable={has_task0}",
        flush=True,
    )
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
    run_step("pillar_ab1.py", "--check")
    run_step("pillar_ab2_ab3.py", "--check")
    run_step("lean_and_pins.py", "--check")
    run_step("make_figures.py", "--check")
    run_step("assemble.py", "--check", "--repo", str(repo))
    subprocess.run(
        [sys.executable, "-B", "-m", "pytest", "-q", "-W", "error", "-p", "no:cacheprovider"],
        cwd=HERE,
        env=ENV,
        check=True,
    )

    disk_verdict = read_verdict(HERE / "results/evidence.json", repo_root=repo)
    lean = parse((HERE / "results/lean_audit.json").read_bytes())
    pins = parse((HERE / "results/gigalean_pins.json").read_bytes())
    ex = parse((HERE / "results/execution.json").read_bytes())
    figs = parse((HERE / "results/figures.json").read_bytes())
    print(
        f"PASS Wave 59 Track 2 ({DESIGN['track']}) | {n_files} files per copy | "
        f"{lean['public_theorems']}/{lean['mutations_killed']} Lean 4.36.0 theorems/mutations (0 axioms) | "
        f"{pins['pins_checked']} GigaLean pins ({pins['total_declarations']} decls, {pins['vbm_writes']} VBM writes) | "
        f"{len(figs)} Arial-only zero-raster figures | paid=${ex['paid_spend_usd']} | "
        f"verdict={disk_verdict['verdict']}",
        flush=True,
    )


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError, KeyError, AssertionError) as exc:
        print(f"INVALID_FAIL_CLOSED: {exc}", file=sys.stderr)
        raise SystemExit(1) from exc
