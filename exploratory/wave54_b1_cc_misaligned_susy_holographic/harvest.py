"""Harvest and deterministically verify Wave 54 Track 2 DGX Spark run transport and B1a/B1b payloads."""
from __future__ import annotations

import argparse
from io import BytesIO
import json
from pathlib import Path
import subprocess
import tarfile

from make_snapshot import expected_paths
from verdict import DESIGN, HERE, canonical, decode_spark_transport, digest, finite_tree, parse, require, verify_spark_replay

REPO = HERE.parents[1]
RESULTS = HERE / "results"
SLIM_BASE = DESIGN["forbidden_ancestors"][-1]
LANE = DESIGN["lane"]
STAGE_NAMES = tuple(DESIGN["spark"]["required_stages"])


def _git_blob(commit: str, path: str, repo: Path = REPO) -> bytes:
    return subprocess.check_output(["git", "show", f"{commit}:{path}"], cwd=repo)


def extract_transport_lines(log_text: str) -> list[str]:
    return [
        line.strip()
        for line in log_text.splitlines()
        if line.startswith(("W54_ADMISSION ", "W54_DATA ", "W54_LEDGER "))
    ]


def verify_snapshot_git(ledger: dict, repo: Path, archive_gzip_bytes: int) -> dict:
    commit = ledger["commit"]
    require(
        type(archive_gzip_bytes) is int
        and 0 < archive_gzip_bytes < DESIGN["spark"]["max_archive_gzip_bytes_exclusive"],
        "Spark archive gzip size out of bounds",
    )
    for rev in (commit, SLIM_BASE):
        if (
            subprocess.run(
                ["git", "cat-file", "-e", f"{rev}^{{commit}}"], cwd=repo, stderr=subprocess.DEVNULL
            ).returncode
            != 0
        ):
            return {"local_git_checked": False, "archive_gzip_bytes": archive_gzip_bytes}

    parents = subprocess.check_output(["git", "rev-list", "--parents", "-n", "1", commit], cwd=repo).decode().split()
    require(parents == [commit, SLIM_BASE], f"Spark slim parent mismatch: {parents}")
    paths = subprocess.check_output(["git", "diff", "--name-only", SLIM_BASE, commit], cwd=repo).decode().splitlines()
    expected_commit_files = {
        f"{LANE}/{p}"
        for p in (
            "design_gate.json",
            "inputs.tar.gz",
            "b1a_misaligned_susy.py",
            "b1b_holographic_desi.py",
            "spark_runner.py",
            "spark_run.sh",
        )
    }
    require(set(paths) == expected_commit_files, f"Spark compute branch scope mismatch: {paths}")
    tgz = _git_blob(commit, f"{LANE}/inputs.tar.gz", repo)
    require(digest(tgz) == ledger["bundle_sha256"], "Spark bundle sha256 mismatch")
    exp_paths = expected_paths()
    with tarfile.open(fileobj=BytesIO(tgz), mode="r:gz") as tar:
        members = [m for m in tar.getmembers() if m.isfile()]
        require(len(members) == len(exp_paths) and {m.name for m in members} == exp_paths, "Spark bundle coverage")
        for member in members:
            require(
                tar.extractfile(member).read() == _git_blob(DESIGN["baseline_commit"], member.name, repo),
                f"Spark upstream blob differs: {member.name}",
            )
    raw_archive = subprocess.check_output(["git", "archive", commit], cwd=repo)
    actual_size = len(subprocess.run(["gzip", "-9"], input=raw_archive, capture_output=True, check=True).stdout)
    require(actual_size == archive_gzip_bytes, f"Spark gzip size drift: {actual_size} vs {archive_gzip_bytes}")
    return {"local_git_checked": True, "archive_gzip_bytes": archive_gzip_bytes, "slim_parent": SLIM_BASE}


def harvest_from_log(log_path: Path, exp_id: str, repo: Path) -> dict:
    lines = extract_transport_lines(log_path.read_text(errors="replace"))
    ledger, payloads = decode_spark_transport(lines)

    commit = ledger["commit"]
    raw_archive = subprocess.check_output(["git", "archive", commit], cwd=repo)
    archive_gzip_bytes = len(subprocess.run(["gzip", "-9"], input=raw_archive, capture_output=True, check=True).stdout)
    snap_info = verify_snapshot_git(ledger, repo, archive_gzip_bytes)

    transport_blob = ("\n".join(lines) + "\n").encode()
    transport_sha = digest(transport_blob)
    payload_sha = digest(canonical(payloads))

    replay_doc = {
        "schema": DESIGN["schema"],
        "track": DESIGN["track"],
        "experiment_id": exp_id,
        "experiment_slug": ledger["experiment"],
        "run_id": ledger["run"],
        "snapshot_commit": commit,
        "slim_base": SLIM_BASE,
        "archive_gzip_bytes": archive_gzip_bytes,
        "transport_sha256": transport_sha,
        "payload_sha256": payload_sha,
        "ledger": ledger,
        "snapshot_verification": snap_info,
        "transport": lines,
    }
    finite_tree(replay_doc, no_null=True)
    verify_spark_replay(replay_doc, payloads["b1a_misaligned_susy"], payloads["b1b_holographic_desi"])
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / "spark_replay.json").write_text(
        json.dumps(replay_doc, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    for stage in STAGE_NAMES:
        (RESULTS / f"{stage}.json").write_text(
            json.dumps(payloads[stage], indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
        )
    return replay_doc


def check_saved(repo: Path) -> dict:
    saved = parse((RESULTS / "spark_replay.json").read_bytes())
    b1a = parse((RESULTS / "b1a_misaligned_susy.json").read_bytes())
    b1b = parse((RESULTS / "b1b_holographic_desi.json").read_bytes())
    sp_sum = verify_spark_replay(saved, b1a, b1b)
    verify_snapshot_git(saved["ledger"], repo, saved["archive_gzip_bytes"])
    return {"saved": saved, "summary": sp_sum, "b1a": b1a, "b1b": b1b}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)
    p_harv = sub.add_parser("harvest")
    p_harv.add_argument("log_path", type=Path)
    p_harv.add_argument("--exp-id", required=True)
    p_harv.add_argument("--repo", type=Path, default=REPO)

    p_chk = sub.add_parser("check")
    p_chk.add_argument("--repo", type=Path, default=REPO)

    args = parser.parse_args()
    repo = args.repo.resolve()
    if args.cmd == "harvest":
        doc = harvest_from_log(args.log_path, args.exp_id, repo)
        led = doc["ledger"]
        print(
            f"Harvested Spark run {doc['run_id']} (exp={doc['experiment_id']}, wall={led['wall_s']:.2f}s, "
            f"rss_peak={led['rss_peak_kib']} KiB, gzip={doc['archive_gzip_bytes']} B, "
            f"transport_sha={doc['transport_sha256'][:16]}..., payload_sha={doc['payload_sha256'][:16]}...)."
        )
    else:
        res = check_saved(repo)
        s = res["summary"]
        print(
            f"Verified Spark replay offline: run={s['run_id']}, host={s['host']}, "
            f"paid_usd={s['paid_usd']}, rss_peak={s['rss_peak_bytes'] // 1024} KiB, 2/2 stage payloads verified."
        )


if __name__ == "__main__":
    main()
