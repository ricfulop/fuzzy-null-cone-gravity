"""Portable, sibling-merge-safe offline reproduction and custody verifier for Wave 55 Track 4."""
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
TASK0_FREEZE = "08eb6addc8909d938316e71f06376bf38397060e"
FROZEN_SHA256 = {
    "design_gate.json": "ec2e02895e0dcee50abbe5578c0a157d334a9e9562e81b9c3291444f7e417002",
    "verdict.py": "89783649c519918b4d8a7abd1687656bb7689bd21b0cd05b3b788ff449f0ae5f",
    "tests/test_gate.py": "64c0ddf778952dbb485821b458df74f3c8fdf826460f5bf18caaeca4469d63db",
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

    # Path-scoped rev-list ignores unrelated sibling commits before/after in squash or merge histories
    lane_commits = git(repo, "rev-list", "--full-history", f"{BASELINE}..{head}", "--", LANE, MIRROR).decode().splitlines()
    require(bool(lane_commits), "no commits touching Wave 55 Track 4 lane or mirror after baseline")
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
    require(not any("__pycache__" in rel or rel.endswith(".pyc") for rel in lane_files), "bytecode cache present")

    for rel, expected_sha in FROZEN_SHA256.items():
        require(lane_files.get(rel) == expected_sha, f"frozen Task-0 file drift: {rel}")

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
    run_step("gigalean_pin_verifier_v4.py", "--check", "--repo", str(repo))
    run_step("lean_cert_v4.py", "--check")
    run_step("schema_v5_verifier_v4.py", "--check", "--repo", str(repo))
    run_step("rollup_v4.py", "--check", "--repo", str(repo))
    run_step("make_figures_v4.py", "--check", "--repo", str(repo))
    run_step("assemble_verdict_v4.py", "--check", "--repo", str(repo))
    run_step("-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q")

    verdict_doc = parse((HERE / "results/verdict.json").read_bytes())
    lean_doc = parse((HERE / "results/lean_audit.json").read_bytes())
    audit_doc = parse((HERE / "results/schema_v5_v4_audit.json").read_bytes())
    rollup_doc = parse((HERE / "results/toe_master_card_waves1_55_v4.json").read_bytes())
    rm = audit_doc["rejection_matrix"]
    gl = audit_doc["gigalean_summary"]
    ld = rollup_doc["lean_ledger"]
    print(
        f"Wave 55 Track 4 portable verification PASSED: schema={verdict_doc['verdict']}, "
        f"rollup={rollup_doc['rollup_verdict']}, fortress={rm['combined_fortress_total']}/137 "
        f"(legacy={rm['legacy_total_rejected']}/108 + {rm['level6_spelling_contracts_verified']}/3 spellings, "
        f"L7={rm['level7_fixtures_passed']}/29, wa={rm['level7_wrong_acceptances']}, "
        f"wr={rm['level7_wrong_rejections']}, gaps={rm['level7_binding_gaps']}), "
        f"PRs={len(rollup_doc['verified_prs'])}/20 (#103..#122), "
        f"Lean={ld['before_103']}->{ld['at_120']}->{ld['base']}->{ld['total']} "
        f"(+{ld['historical_unmerged_entry_delta']} historical={ld['historical_ledger_tally']}, "
        f"new={lean_doc['theorems']}/{lean_doc['semantic_mutations_killed']} killed, axioms={lean_doc['axioms']}), "
        f"GigaLean={gl['verified_records']}/12 ({gl['total_declarations']} decls, 0 VBM writes), "
        f"mirror={n_files}+{n_files} files verified."
    )


if __name__ == "__main__":
    main()
