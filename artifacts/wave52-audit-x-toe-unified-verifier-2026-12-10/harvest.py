"""Harvest and verify Wave 52 Track 3 independent Spark replay on spark-0808."""
from __future__ import annotations

import argparse
from io import BytesIO
import json
import math
from pathlib import Path
import re
import subprocess
import tarfile
from zlib import decompressobj

from make_snapshot import expected_paths
from spark_audit import STAGES
from verdict import GATE, HERE, canonical, digest, finite_tree, parse, require

REPO = HERE.parents[1]
RESULTS = HERE / "results"
SLIM_BASE = GATE["forbidden_ancestors"][-1]
LANE = "exploratory/wave52_audit_x_toe_unified_verifier"
REPLAY_KEYS = ("run", "experiment", "commit", "host", "architecture", "paid_usd", "bundle_sha256")
ACCEPTED_RECEIPT = {
    "commit": "ec063016660e55d1a8ea9c1aa238e7d2d6e018a6",
    "experiment_id": "fd4c33a5-c340-453b-b438-66d7ac38e96a",
    "experiment_slug": "w52-x-toe-unified-verifier-independent-spark-cro",
    "run": "757edc62-0e1e-4489-a709-58f9e8a6dc45",
}
ACCEPTED_TRANSPORT_SHA256 = "86f2996aaf2a69ab6dbf67476c5c2221e368aad2be3e1c9ebb53f9d33727f487"


def blob(commit: str, path: str, repo: Path = REPO) -> bytes:
    return subprocess.check_output(["git", "show", f"{commit}:{path}"], cwd=repo)


def decode_transport(lines: list[str]) -> tuple[dict, dict]:
    chunks: dict[str, dict[int, str]] = {stage: {} for stage in STAGES}
    admissions, ledgers = [], []
    for line in lines:
        if line.startswith("W52X_ADMISSION "):
            admissions.append(parse(line.split(" ", 1)[1].encode()))
        elif line.startswith("W52X_LEDGER "):
            ledgers.append(parse(line.split(" ", 1)[1].encode()))
        elif line.startswith("W52X_DATA "):
            _, stage, ordinal, sha, fragment = line.split()
            idx = int(ordinal)
            require(digest(fragment.encode()) == sha, f"Spark {stage} chunk {idx} digest mismatch")
            require(idx not in chunks[stage], f"duplicate Spark chunk {stage}:{idx}")
            chunks[stage][idx] = fragment
        else:
            raise ValueError(f"unexpected Spark transport line: {line[:60]}")
    require(
        len(admissions) == 1
        and len(ledgers) == 1
        and lines[0].startswith("W52X_ADMISSION ")
        and lines[-1].startswith("W52X_LEDGER "),
        "Spark admission/ledger framing",
    )
    start, end = admissions[0], ledgers[0]
    require(
        set(end["packets"]) == set(STAGES)
        and all(start[k] == end[k] for k in REPLAY_KEYS),
        "Spark stage or identity drift",
    )
    require(end["wall_s"] > 0, "Spark wall time")
    records = {}
    for stage, info in end["packets"].items():
        parts = chunks[stage]
        require(sorted(parts) == list(range(info["chunks"])) and info["chunks"] > 0, f"chunk coverage {stage}")
        stream = decompressobj()
        raw = stream.decompress(bytes.fromhex("".join(parts[i] for i in range(info["chunks"]))), 4_000_000)
        require(
            stream.eof
            and not stream.unused_data
            and not stream.unconsumed_tail
            and len(raw) == info["bytes"]
            and digest(raw) == info["sha256"],
            f"Spark payload digest {stage}",
        )
        records[stage] = parse(raw)
    return end, records


def verify_snapshot(ledger: dict, repo: Path, archive_gzip_bytes: int) -> dict:
    commit = ledger["commit"]
    require(
        re.fullmatch(r"[a-f0-9]{40}", commit)
        and re.fullmatch(r"[a-f0-9-]{36}", ledger["run"])
        and re.fullmatch(r"[a-z0-9-]+", ledger["experiment"]),
        "Spark identity syntax",
    )
    require(
        type(archive_gzip_bytes) is int
        and 0 < archive_gzip_bytes < GATE["spark_limits"]["max_archive_gzip_bytes_exclusive"],
        "Spark archive gzip size",
    )
    for rev in (commit, SLIM_BASE):
        if subprocess.run(
            ["git", "cat-file", "-e", f"{rev}^{{commit}}"], cwd=repo, stderr=subprocess.DEVNULL
        ).returncode != 0:
            return {"local_git_checked": False, "archive_gzip_bytes": archive_gzip_bytes}

    parents = subprocess.check_output(["git", "rev-list", "--parents", "-n", "1", commit], cwd=repo).decode().split()
    require(parents == [commit, SLIM_BASE], f"Spark slim parent mismatch: {parents}")
    paths = subprocess.check_output(["git", "diff", "--name-only", SLIM_BASE, commit], cwd=repo).decode().splitlines()
    require(
        set(paths) == {f"{LANE}/{p}" for p in ("inputs.tar.gz", "scientific_audit.py", "spark_audit.py", "spark_run.sh")},
        f"Spark branch scope: {paths}",
    )
    tgz = blob(commit, f"{LANE}/inputs.tar.gz", repo)
    require(digest(tgz) == ledger["bundle_sha256"], "Spark bundle sha256 mismatch")
    exp_paths = expected_paths()
    with tarfile.open(fileobj=BytesIO(tgz), mode="r:gz") as tar:
        members = [m for m in tar.getmembers() if m.isfile()]
        require(len(members) == len(exp_paths) and {m.name for m in members} == exp_paths, "Spark bundle coverage")
        for m in members:
            require(
                tar.extractfile(m).read() == blob(GATE["baseline_commit"], m.name, repo),
                f"Spark upstream blob differs: {m.name}",
            )
    raw_archive = subprocess.check_output(["git", "archive", commit], cwd=repo)
    actual_size = len(subprocess.run(["gzip", "-9"], input=raw_archive, capture_output=True, check=True).stdout)
    require(actual_size == archive_gzip_bytes, f"Spark gzip size drift: {actual_size} vs {archive_gzip_bytes}")
    return {"local_git_checked": True, "archive_gzip_bytes": archive_gzip_bytes, "slim_parent": SLIM_BASE}


def check_science(payload: dict) -> dict:
    """Validate all 6 Probe B Spark stages against frozen tolerances and summarize."""
    finite_tree(payload, no_null=True)
    tol = GATE["numerical_tolerances"]

    rge = payload["rge18"][0]
    amd = payload["amd98"][0]
    klt = payload["klt50"][0]
    sp = payload["species11"][0]
    area = payload["area_kA"][0]
    no22 = payload["no2to2_hp"][0]

    checks = {
        "rge18_count": rge["points_evaluated"] == 18,
        "rge18_split_9_of_9": rge["split_passes"] == 9,
        "rge18_control_0_of_9": rge["control_passes"] == 0,
        "rge18_within_tol": max(rge["max_rel_diff_vs_pr103"].values()) <= tol["rge_rel"],
        "amd98_bounds_sha": amd["bounds_sha256"] == GATE["amd_bounds_sha256"],
        "amd98_all_match": amd["total_scores"] == 98 and amd["status_matches"] == 98,
        "amd98_protected_zero": amd["protected_c_hh_c_R2_zero_count"] == amd["non_control_count"] == 90,
        "amd98_margin_match": (
            amd["max_margin_abs_diff_vs_pr103"] <= tol["amd_margin_abs"]
            and amd["max_margin_rel_diff_vs_pr103"] <= tol["amd_margin_rel"]
        ),
        "klt50_all_exact_match": klt["total_blocks"] == 50 and klt["exact_matrix_matches_vs_pr103"] == 50,
        "klt50_all_rational_psd": klt["exact_rational_psd_blocks"] == 50,
        "klt50_det_1_over_72": klt["n1_J3_normalized_determinant"] == tol["klt_det_exact"],
        "species11_count": sp["total_roots"] == 11,
        "species11_large_alpha_match": sp["max_rel_diff_large_alpha_vs_pr103"] <= tol["species_large_alpha_rel"],
        "species11_small_alpha_match": sp["max_rel_diff_small_alpha_vs_pr103"] <= tol["species_large_alpha_rel"],
        "species11_alpha_1000p5_value": abs(sp["alpha_1000p5_mass_over_MP"] - 0.00430828470419949) < 1e-10,
        "species11_W292_W411_scaling": (
            sp["calibration_scaling"]["W48_ratio_rel_err"] < 1e-14
            and sp["calibration_scaling"]["Cinf_ratio_rel_err"] < 1e-14
            and sp["calibration_scaling"]["both_below_2_pow_21"] is True
        ),
        "area_kA_15_rungs": area["areas_checked"] == 15 and area["all_level_k_equals_A_div_4"] is True,
        "area_kA_within_tol": max(area["max_rel_diff_vs_pr103"].values()) <= tol["area_defect_rel"],
        "area_kA_inverse_square_scaling": 3.9 < area["final_comm_doubling_ratio"] < 4.1,
        "area_kA_c_log": math.isclose(area["c_log_W411"], -1.500005, rel_tol=1e-6),
        "no2to2_5_solvers_agree": no22["max_rel_spread_across_5_solvers"] <= tol["no2to2_solver_agreement_rel"],
        "no2to2_agrees_with_pr103": no22["rel_diff_radau_ultra_vs_pr103"] <= tol["no2to2_archive_rel"],
        "no2to2_agrees_with_r5": no22["rel_diff_radau_ultra_vs_r5"] <= tol["no2to2_archive_rel"],
    }
    return {
        "all_scientific_checks_passed": all(checks.values()),
        "checks": checks,
        "rge18": rge,
        "amd98": amd,
        "klt50": klt,
        "species11": sp,
        "area_kA": area,
        "no2to2_hp": no22,
    }


def validate_saved(saved: dict, repo: Path = REPO, *, expected_receipt: dict | None = None,
                   expected_transport_sha: str | None = None) -> dict:
    end, payload = decode_transport(saved["transport"])
    rec = saved["admission_record"]
    transport_sha = digest(("\n".join(saved["transport"]) + "\n").encode())
    if expected_receipt is not None:
        require(rec == expected_receipt, "pinned Spark admission receipt mismatch")
    if expected_transport_sha is not None:
        require(transport_sha == expected_transport_sha, "pinned Spark transport SHA-256 mismatch")
    require(
        end["run"] == rec["run"]
        and end["commit"] == rec["commit"]
        and end["experiment"] == rec["experiment_slug"]
        and re.fullmatch(r"[a-f0-9-]{36}", rec["experiment_id"]),
        "tracked Spark admission identity",
    )
    spec = GATE["spark_limits"]
    require(
        end["host"] == spec["host"]
        and end["architecture"] == spec["architecture"]
        and end["paid_usd"] == spec["paid_usd"],
        "Spark host, architecture, or spend violation",
    )
    snap_info = verify_snapshot(end, repo, saved["archive_gzip_bytes"])
    sci = check_science(payload)
    return {
        "ledger": end | {
            "archive_gzip_bytes": saved["archive_gzip_bytes"],
            "experiment_id": rec["experiment_id"],
            "transport_sha256": transport_sha,
            "payload_sha256": digest(canonical(payload)),
        },
        "snapshot": snap_info,
        "science": sci,
        "payload": payload,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)

    h = sub.add_parser("harvest")
    h.add_argument("log", type=Path)
    h.add_argument("run")
    h.add_argument("experiment_id")
    h.add_argument("experiment_slug")
    h.add_argument("commit")
    h.add_argument("archive_gzip_bytes", type=int)

    c = sub.add_parser("check")
    c.add_argument("--repo", type=Path, default=REPO)

    args = parser.parse_args()
    RESULTS.mkdir(exist_ok=True)
    if args.cmd == "harvest":
        lines = [
            ln for ln in args.log.read_text(errors="replace").splitlines()
            if ln.startswith(("W52X_ADMISSION ", "W52X_DATA ", "W52X_LEDGER "))
        ]
        saved = {
            "transport": lines,
            "archive_gzip_bytes": args.archive_gzip_bytes,
            "admission_record": {
                "run": args.run,
                "experiment_id": args.experiment_id,
                "experiment_slug": args.experiment_slug,
                "commit": args.commit,
            },
        }
        verified = validate_saved(saved, REPO)
        (RESULTS / "spark_replay.json").write_text(
            json.dumps(saved, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        probe_b = {
            "ledger": verified["ledger"],
            "snapshot": verified["snapshot"],
            "all_scientific_checks_passed": verified["science"]["all_scientific_checks_passed"],
            "checks": verified["science"]["checks"],
            "rge18": verified["science"]["rge18"],
            "amd98": {k: v for k, v in verified["science"]["amd98"].items() if k != "rows"},
            "klt50": verified["science"]["klt50"],
            "species11": verified["science"]["species11"],
            "area_kA": verified["science"]["area_kA"],
            "no2to2_hp": verified["science"]["no2to2_hp"],
        }
        finite_tree(probe_b, no_null=True)
        (RESULTS / "probe_b.json").write_text(
            json.dumps(probe_b, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        print("Harvested Spark replay successfully:")
        print(json.dumps(verified["ledger"], indent=2, sort_keys=True))
        print("All scientific checks passed:", verified["science"]["all_scientific_checks_passed"])
    else:
        saved = parse((RESULTS / "spark_replay.json").read_bytes())
        probe_b_saved = parse((RESULTS / "probe_b.json").read_bytes())
        verified = validate_saved(
            saved,
            args.repo.resolve(),
            expected_receipt=ACCEPTED_RECEIPT,
            expected_transport_sha=ACCEPTED_TRANSPORT_SHA256,
        )
        require(verified["ledger"] == probe_b_saved["ledger"], "Probe B ledger drift")
        require(verified["science"]["checks"] == probe_b_saved["checks"], "Probe B checks drift")
        require(verified["science"]["all_scientific_checks_passed"], "Probe B scientific checks failed")
        print(f"Probe B Spark replay verified: {verified['ledger']['run']} ({verified['ledger']['wall_s']:.2f}s)")


if __name__ == "__main__":
    main()
