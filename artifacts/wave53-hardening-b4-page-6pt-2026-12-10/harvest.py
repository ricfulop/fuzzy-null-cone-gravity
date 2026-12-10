"""Harvest and deterministically verify Wave 53 Track 1 DGX Spark run transport and B4a/B4b/B4c payloads."""
from __future__ import annotations

import argparse
from io import BytesIO
import json
from pathlib import Path
import re
import subprocess
import tarfile
from zlib import decompressobj

from make_snapshot import expected_paths
from verdict import DESIGN, HERE, canonical, digest, finite_tree, parse, require

REPO = HERE.parents[1]
RESULTS = HERE / "results"
SLIM_BASE = DESIGN["forbidden_ancestors"][-1]
LANE = DESIGN["lane"]
STAGE_NAMES = ("b4a_blas_svd", "b4b_page_invariants", "b4c_klt_6pt")
REPLAY_KEYS = (
    "run",
    "experiment",
    "commit",
    "host",
    "architecture",
    "paid_usd",
    "workers",
    "openblas_num_threads",
    "omp_num_threads",
    "mem_available_kib",
    "archive_gzip_bytes",
    "bundle_sha256",
)


def _git_blob(commit: str, path: str, repo: Path = REPO) -> bytes:
    return subprocess.check_output(["git", "show", f"{commit}:{path}"], cwd=repo)


def extract_transport_lines(log_text: str) -> list[str]:
    return [
        line.strip()
        for line in log_text.splitlines()
        if line.startswith(("W53_ADMISSION ", "W53_DATA ", "W53_LEDGER "))
    ]


def decode_transport(lines: list[str]) -> tuple[dict, dict]:
    chunks: dict[str, dict[int, str]] = {stage: {} for stage in STAGE_NAMES}
    admissions, ledgers = [], []
    for line in lines:
        if line.startswith("W53_ADMISSION "):
            admissions.append(parse(line.split(" ", 1)[1].encode()))
        elif line.startswith("W53_LEDGER "):
            ledgers.append(parse(line.split(" ", 1)[1].encode()))
        elif line.startswith("W53_DATA "):
            _, stage, ordinal, sha, fragment = line.split()
            require(stage in chunks, f"unknown Spark stage {stage}")
            idx = int(ordinal)
            require(digest(fragment.encode()) == sha, f"Spark {stage} chunk {idx} SHA-256 mismatch")
            require(idx not in chunks[stage], f"duplicate Spark chunk {stage}:{idx}")
            chunks[stage][idx] = fragment
        else:
            raise ValueError(f"unexpected Spark transport line: {line[:60]}")

    require(
        len(admissions) == 1
        and len(ledgers) == 1
        and lines[0].startswith("W53_ADMISSION ")
        and lines[-1].startswith("W53_LEDGER "),
        "Spark admission/ledger framing",
    )
    start, end = admissions[0], ledgers[0]
    require(
        set(end["packets"]) == set(STAGE_NAMES)
        and all(start[k] == end[k] for k in REPLAY_KEYS),
        "Spark stage or identity drift",
    )
    require(end["wall_s"] > 0, "Spark wall time must be positive")

    sp_lim = DESIGN["spark"]
    require(end["host"] == sp_lim["host"] and end["architecture"] == sp_lim["architecture"], "Spark host/arch")
    require(end["paid_usd"] == sp_lim["paid_usd"], "Spark paid_usd must be 0")
    require(1 <= end["workers"] <= sp_lim["max_workers"], "Spark worker limit exceeded")
    require(
        end["openblas_num_threads"] == sp_lim["openblas_num_threads"]
        and end["omp_num_threads"] == sp_lim["omp_num_threads"],
        "Spark BLAS/OMP thread mismatch",
    )
    require(end["mem_available_kib"] >= sp_lim["min_mem_available_kib"], "Spark MemAvailable below 4 GB")
    require(0 < end["rss_peak_bytes"] <= sp_lim["max_rss_bytes"], "Spark RSS exceeded 2500 MB")

    payloads = {}
    for stage, info in end["packets"].items():
        parts = chunks[stage]
        require(sorted(parts) == list(range(info["chunks"])) and info["chunks"] > 0, f"chunk coverage {stage}")
        stream = decompressobj()
        raw = stream.decompress(bytes.fromhex("".join(parts[i] for i in range(info["chunks"]))), 16_000_000)
        require(
            stream.eof
            and not stream.unused_data
            and not stream.unconsumed_tail
            and len(raw) == info["bytes"]
            and digest(raw) == info["sha256"],
            f"Spark payload digest {stage}",
        )
        payloads[stage] = parse(raw)
    return end, payloads


def verify_snapshot_git(ledger: dict, repo: Path, archive_gzip_bytes: int) -> dict:
    commit = ledger["commit"]
    require(
        bool(re.fullmatch(r"[a-f0-9]{40}", commit))
        and bool(re.fullmatch(r"[a-f0-9-]{36}", ledger["run"]))
        and bool(re.fullmatch(r"[a-z0-9-]+", ledger["experiment"])),
        "Spark identity syntax",
    )
    require(
        type(archive_gzip_bytes) is int
        and 0 < archive_gzip_bytes < DESIGN["spark"]["max_archive_gzip_bytes_exclusive"],
        "Spark archive gzip size out of bounds",
    )
    for rev in (commit, SLIM_BASE):
        if subprocess.run(
            ["git", "cat-file", "-e", f"{rev}^{{commit}}"], cwd=repo, stderr=subprocess.DEVNULL
        ).returncode != 0:
            return {"local_git_checked": False, "archive_gzip_bytes": archive_gzip_bytes}

    parents = subprocess.check_output(["git", "rev-list", "--parents", "-n", "1", commit], cwd=repo).decode().split()
    require(parents == [commit, SLIM_BASE], f"Spark slim parent mismatch: {parents}")
    paths = subprocess.check_output(["git", "diff", "--name-only", SLIM_BASE, commit], cwd=repo).decode().splitlines()
    expected_commit_files = {
        f"{LANE}/{p}"
        for p in (
            "inputs.tar.gz",
            "b4a_blas_svd.py",
            "b4b_page_invariants.py",
            "b4c_klt_6pt.py",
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
    ledger, payloads = decode_transport(lines)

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
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / "spark_replay.json").write_text(json.dumps(replay_doc, indent=2, sort_keys=True, allow_nan=False) + "\n")
    for stage in STAGE_NAMES:
        (RESULTS / f"{stage}.json").write_text(
            json.dumps(payloads[stage], indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
    return replay_doc


def check_saved(repo: Path) -> dict:
    replay_path = RESULTS / "spark_replay.json"
    saved = parse(replay_path.read_bytes())
    lines = saved["transport"]
    ledger, payloads = decode_transport(lines)
    require(ledger == saved["ledger"], "Spark ledger drift")
    transport_sha = digest(("\n".join(lines) + "\n").encode())
    payload_sha = digest(canonical(payloads))
    require(transport_sha == saved["transport_sha256"], "Spark transport SHA-256 drift")
    require(payload_sha == saved["payload_sha256"], "Spark payload SHA-256 drift")
    verify_snapshot_git(ledger, repo, saved["archive_gzip_bytes"])

    for stage in STAGE_NAMES:
        disk_obj = parse((RESULTS / f"{stage}.json").read_bytes())
        require(canonical(disk_obj) == canonical(payloads[stage]), f"saved {stage}.json drift vs transport")

    return {"saved": saved, "ledger": ledger, "payloads": payloads}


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
        led = res["ledger"]
        print(
            f"Verified Spark replay offline: run={led['run']}, host={led['host']}, "
            f"paid_usd={led['paid_usd']}, rss_peak={led['rss_peak_kib']} KiB, "
            f"3/3 stage payloads verified."
        )


if __name__ == "__main__":
    main()
