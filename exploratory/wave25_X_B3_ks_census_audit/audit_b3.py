"""Independent from-scratch audit of Wave 25 Lane B3 (Probes P1, P2, P3).

Reads target inputs solely from pinned git revisions (a0af55f frozen target and
5a4178f follow-up scan reconciliation matching the live mirror) with zero imports
from exploratory/wave25_B_ks_route_b/.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
import pathlib
import re
import subprocess
import tempfile
from fractions import Fraction
from typing import Any

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parents[1]
RESULTS_DIR = AUDIT_DIR / "results"

TARGET_REV = "a0af55f4fcb0b486a5a286440dd011e7c0f07b66"
FOLLOWUP_REV = "5a4178fe1cf49203f7837c0563ede483c7db55cb"
LATEST_B3_REV = "727a934c06bd11f01ee3596033e30e0fd2336e78"
FREEZE_REV = "e2dd2eb"
B2_FINAL_REV = "48f903c"
TARGET_REL = "exploratory/wave25_B_ks_route_b"
TARGET_MIRROR = pathlib.Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-B3-ks-catalogue-census-2026-12-04"
)
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def strict_loads(raw: bytes | str, label: str = "<json>") -> Any:
    text = raw.decode("utf-8") if isinstance(raw, (bytes, bytearray)) else raw

    def _reject(const: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant {const!r} in {label}")

    return json.loads(text, parse_constant=_reject)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def git_blob_oid_bytes(data: bytes) -> str:
    return hashlib.sha1(b"blob %d\x00" % len(data) + data).hexdigest()


def git_show_bytes(rev: str, rel_path: str) -> bytes:
    return subprocess.check_output(
        ["git", "show", f"{rev}:{rel_path}"],
        cwd=REPO_ROOT,
    )


def git_is_ancestor(ancestor: str, descendant: str) -> bool:
    rc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", ancestor, descendant],
        cwd=REPO_ROOT,
        capture_output=True,
    ).returncode
    return rc == 0


def parse_frac_strict(val: Any) -> Fraction:
    if isinstance(val, bool):
        raise TypeError(f"Boolean rejected as rational: {val!r}")
    if isinstance(val, int):
        return Fraction(val)
    if isinstance(val, str):
        return Fraction(val)
    raise TypeError(f"Unsupported rational type {type(val).__name__}: {val!r}")


def parse_int_strict(val: Any) -> int:
    if isinstance(val, bool):
        raise TypeError(f"Boolean rejected as integer: {val!r}")
    if isinstance(val, int):
        return val
    raise TypeError(f"Expected int, got {type(val).__name__}: {val!r}")


def _run_isolated_target(rev: str, mirror_check_dir: pathlib.Path | None = None) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix="xb3_iso_") as tmp:
        tar_bytes = subprocess.check_output(
            ["git", "archive", rev, "--", TARGET_REL],
            cwd=REPO_ROOT,
        )
        subprocess.run(["tar", "-xf", "-"], input=tar_bytes, cwd=tmp, check=True)
        extracted = pathlib.Path(tmp) / TARGET_REL

        mirror_match = None
        if mirror_check_dir is not None:
            mirror_rc = subprocess.run(
                ["diff", "-rq", str(extracted), str(mirror_check_dir)],
                capture_output=True,
                text=True,
            ).returncode
            mirror_match = mirror_check_dir.is_dir() and mirror_rc == 0

        banned_hits = []
        control_byte_hits = []
        for p in sorted(extracted.rglob("*")):
            if not p.is_file():
                continue
            rel = str(p.relative_to(extracted))
            if BANNED_TOKEN in rel.lower():
                banned_hits.append(rel)
            if p.suffix == ".gz":
                continue
            raw = p.read_bytes()
            text = raw.decode("utf-8")
            if BANNED_TOKEN in text.lower():
                banned_hits.append(rel)
            for ch in text:
                if ord(ch) < 32 and ch not in ("\n", "\r", "\t"):
                    control_byte_hits.append(rel)
                    break
            if p.suffix == ".json":
                strict_loads(raw, rel)

        env = dict(
            os.environ,
            OMP_NUM_THREADS="2",
            OPENBLAS_NUM_THREADS="2",
            MKL_NUM_THREADS="2",
            ELAN_OFFLINE="1",
            PYTHONDONTWRITEBYTECODE="1",
        )
        rep = subprocess.run(
            ["python3", "-I", "reproduce.py", "--offline"],
            cwd=extracted,
            env=env,
            capture_output=True,
            text=True,
        )
        pyt = subprocess.run(
            ["python3", "-I", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"],
            cwd=extracted,
            env=env,
            capture_output=True,
            text=True,
        )
        pytest_summary = re.sub(r"\s+in\s+[0-9.]+s", "", pyt.stdout.strip().splitlines()[-1])

        has_verdict_py = (extracted / "verdict.py").exists()
        reproduce_text = (extracted / "reproduce.py").read_text(encoding="utf-8")
        replay_checked_keys = re.search(r"for\s+key\s+in\s*\(([^)]+)\)", reproduce_text)
        checked_keys_str = replay_checked_keys.group(1) if replay_checked_keys else ""
        census_src = (extracted / "census_stage0.py").read_text(encoding="utf-8")
        verifies_files_array = 'doc.get("files")' in census_src[census_src.index("def verify_document") :]

    return {
        "rev": rev,
        "mirror_match": mirror_match,
        "banned_hits": banned_hits,
        "control_byte_hits": control_byte_hits,
        "reproduce_offline_rc": rep.returncode,
        "pytest_rc": pyt.returncode,
        "pytest_summary": pytest_summary,
        "has_verdict_py": has_verdict_py,
        "checked_keys_str": checked_keys_str,
        "verifies_files_array": verifies_files_array,
    }


def run_p1_provenance_and_replay(gate: dict[str, Any]) -> dict[str, Any]:
    target = gate["target"]
    baseline = gate["baseline"]

    quarantine = {}
    for bad in baseline["quarantine_commits_excluded"]:
        quarantine[f"head_excludes_{bad}"] = not git_is_ancestor(bad, "HEAD")
        quarantine[f"target_excludes_{bad}"] = not git_is_ancestor(bad, TARGET_REV)
        quarantine[f"followup_excludes_{bad}"] = not git_is_ancestor(bad, FOLLOWUP_REV)
        quarantine[f"latest_excludes_{bad}"] = not git_is_ancestor(bad, LATEST_B3_REV)
    ancestry = {
        "head_from_origin_main": git_is_ancestor(baseline["origin_main"], "HEAD"),
        "target_from_origin_main": git_is_ancestor(baseline["origin_main"], TARGET_REV),
        "target_from_freeze": git_is_ancestor(FREEZE_REV, TARGET_REV),
        "followup_from_target": git_is_ancestor(TARGET_REV, FOLLOWUP_REV),
        "latest_from_followup": git_is_ancestor(FOLLOWUP_REV, LATEST_B3_REV),
        **quarantine,
    }

    pinned = target["pinned_sha256"]
    git_map = {
        "e2dd2eb_design_gate_json": (FREEZE_REV, f"{TARGET_REL}/design_gate.json"),
        "a0af55f_design_gate_json": (TARGET_REV, f"{TARGET_REL}/design_gate.json"),
        "wave25_B_handoff_json": (TARGET_REV, f"{TARGET_REL}/wave25_B_handoff.json"),
        "census_stage0_json": (TARGET_REV, f"{TARGET_REL}/census_stage0.json"),
        "census_hodge_pairs_json": (TARGET_REV, f"{TARGET_REL}/census_hodge_pairs.json"),
        "crosscheck_external_json": (TARGET_REV, f"{TARGET_REL}/crosscheck_external.json"),
        "b2_stage1_replay_json": (TARGET_REV, f"{TARGET_REL}/b2_stage1_replay.json"),
        "lean_status_json": (TARGET_REV, f"{TARGET_REL}/lean/lean_status.json"),
        "hf_tree_polytopes4d_json": (TARGET_REV, f"{TARGET_REL}/inputs/hf_tree_polytopes4d.json"),
        "alltoric_spec_gz": (TARGET_REV, f"{TARGET_REL}/inputs/alltoric.spec.gz"),
        "x23g_ks_count_json": (TARGET_REV, f"{TARGET_REL}/inputs/x23g_ks_count.json"),
        "pulsar_e0375d0_stage1_pfv_results_json": (
            TARGET_REV,
            f"{TARGET_REL}/inputs/pulsar_e0375d0_stage1_pfv_results.json",
        ),
    }
    sha_checks: dict[str, Any] = {}
    for key, (rev, path) in git_map.items():
        actual = sha256_bytes(git_show_bytes(rev, path))
        sha_checks[key] = {
            "expected": pinned[key],
            "actual": actual,
            "match": actual == pinned[key],
        }

    freeze_gate = strict_loads(git_show_bytes(FREEZE_REV, f"{TARGET_REL}/design_gate.json"), "e2dd2eb")
    final_gate = strict_loads(git_show_bytes(TARGET_REV, f"{TARGET_REL}/design_gate.json"), "a0af55f")
    followup_gate = strict_loads(git_show_bytes(FOLLOWUP_REV, f"{TARGET_REL}/design_gate.json"), "5a4178f")
    amendments = final_gate.get("gate_amendments", [])
    freeze_audit = {
        "freeze_status": freeze_gate.get("status"),
        "final_status": final_gate.get("status"),
        "followup_gate_identical_to_target": final_gate == followup_gate,
        "primary_window_unchanged": freeze_gate.get("primary_window") == final_gate.get("primary_window"),
        "decision_rules_unchanged": freeze_gate.get("decision_rules") == final_gate.get("decision_rules"),
        "amendment_ids": [a.get("id") for a in amendments],
        "all_thresholds_unchanged": all(a.get("threshold_changed") is False for a in amendments),
        "figures_spec_in_gate": final_gate.get("hygiene", {}).get("figures"),
        "figures_claim_in_report": "No figures in this lane",
        "fan_polytope_convention_note": final_gate.get("conventions", {}).get("fan_polytope"),
    }

    iso_target = _run_isolated_target(TARGET_REV, None)
    iso_followup = _run_isolated_target(FOLLOWUP_REV, None)
    iso_latest = _run_isolated_target(LATEST_B3_REV, TARGET_MIRROR)

    all_ancestry_ok = all(ancestry.values())
    all_sha_ok = all(v["match"] for v in sha_checks.values())
    mirror_ok = bool(iso_latest["mirror_match"])
    replay_ok = (
        iso_target["reproduce_offline_rc"] == 0
        and iso_target["pytest_rc"] == 0
        and "54 passed" in iso_target["pytest_summary"]
        and iso_followup["reproduce_offline_rc"] == 0
        and iso_followup["pytest_rc"] == 0
        and "69 passed" in iso_followup["pytest_summary"]
        and iso_latest["reproduce_offline_rc"] == 0
        and iso_latest["pytest_rc"] == 0
        and "71 passed" in iso_latest["pytest_summary"]
    )
    hygiene_ok = (
        not iso_target["banned_hits"]
        and not iso_target["control_byte_hits"]
        and not iso_followup["banned_hits"]
        and not iso_followup["control_byte_hits"]
        and not iso_latest["banned_hits"]
        and not iso_latest["control_byte_hits"]
    )

    minor_gaps = [
        {
            "id": "X00",
            "severity": "MINOR",
            "summary": "Target mirror advanced post-Task-0 freeze from a0af55f -> 5a4178f -> 727a934 (scan reconciliation + frozen B1 cap reproduction); all revisions descend cleanly from e2dd2eb and 727a934 matches live mirror byte-for-byte.",
            "evidence": f"latest={LATEST_B3_REV[:7]}, mirror_match={mirror_ok}",
        },
        {
            "id": "X01",
            "severity": "MINOR",
            "summary": "No standalone verdict.py module or single-grade-flip reducer test across all lane decisions (Erratum 51/33); census/crosscheck/replay compute decisions inline.",
            "evidence": f"verdict.py present={iso_latest['has_verdict_py']}",
        },
        {
            "id": "X02",
            "severity": "MINOR",
            "summary": "reproduce.py --offline compares only 4 keys of b2_stage1_replay.json against fresh replay, omitting not_replayed, checks_passed, and exported_stage1_verdict; cs.verify_document omits checking files[].rows sum against total_rows.",
            "evidence": f"reproduce_keys=({iso_latest['checked_keys_str']}), verify_document_checks_files={iso_latest['verifies_files_array']}",
        },
        {
            "id": "X03",
            "severity": "MINOR",
            "summary": "design_gate.json hygiene.figures requires 300-dpi Arial PNG+PDF while report.md produces 0 figures; conventions.fan_polytope claims dual_point_count check on (101,1)/(1,101) while executed census reads only (h11,h12) columns (A2 annotated stage0_census.what only).",
            "evidence": "hygiene.figures vs report.md 'No figures in this lane'",
        },
    ]

    if not (all_ancestry_ok and all_sha_ok and mirror_ok and replay_ok and hygiene_ok):
        grade = "FAIL"
    elif minor_gaps:
        grade = "AMENDED"
    else:
        grade = "VERIFIED_PASS"

    return {
        "probe": "P1_provenance_freeze_and_replay",
        "grade": grade,
        "ancestry": ancestry,
        "sha256_checks": sha_checks,
        "all_sha256_match": all_sha_ok,
        "mirror_byte_identical_at_latest_727a934": mirror_ok,
        "followup_commit": FOLLOWUP_REV,
        "latest_b3_commit": LATEST_B3_REV,
        "freeze_audit": freeze_audit,
        "hygiene": {
            "banned_token_hits": iso_latest["banned_hits"],
            "control_byte_hits": iso_latest["control_byte_hits"],
            "strict_json_ok": True,
        },
        "isolated_replay": {
            "a0af55f_reproduce_offline_rc": iso_target["reproduce_offline_rc"],
            "a0af55f_pytest_rc": iso_target["pytest_rc"],
            "a0af55f_pytest_summary": iso_target["pytest_summary"],
            "5a4178f_reproduce_offline_rc": iso_followup["reproduce_offline_rc"],
            "5a4178f_pytest_rc": iso_followup["pytest_rc"],
            "5a4178f_pytest_summary": iso_followup["pytest_summary"],
            "727a934_reproduce_offline_rc": iso_latest["reproduce_offline_rc"],
            "727a934_pytest_rc": iso_latest["pytest_rc"],
            "727a934_pytest_summary": iso_latest["pytest_summary"],
        },
        "minor_gaps": minor_gaps,
    }


def run_p2_independent_census_and_mirror(gate: dict[str, Any]) -> dict[str, Any]:
    census_doc = strict_loads(git_show_bytes(TARGET_REV, f"{TARGET_REL}/census_stage0.json"), "census_stage0.json")
    pairs_doc = strict_loads(git_show_bytes(TARGET_REV, f"{TARGET_REL}/census_hodge_pairs.json"), "census_hodge_pairs.json")
    xc_doc = strict_loads(git_show_bytes(TARGET_REV, f"{TARGET_REL}/crosscheck_external.json"), "crosscheck_external.json")
    tree_doc = strict_loads(git_show_bytes(TARGET_REV, f"{TARGET_REL}/inputs/hf_tree_polytopes4d.json"), "hf_tree")
    x23g_doc = strict_loads(git_show_bytes(TARGET_REV, f"{TARGET_REL}/inputs/x23g_ks_count.json"), "x23g")
    alltoric_gz = git_show_bytes(TARGET_REV, f"{TARGET_REL}/inputs/alltoric.spec.gz")

    parquet_tree = sorted(
        (
            {
                "name": item["path"],
                "size": parse_int_strict(item["size"]),
                "lfs_sha256": item["lfs"]["oid"],
            }
            for item in tree_doc
            if item.get("type") == "file" and item["path"].endswith(".parquet")
        ),
        key=lambda e: e["name"],
    )
    non_parquet = sorted(item["path"] for item in tree_doc if not item["path"].endswith(".parquet"))
    files_list = census_doc["files"]
    tree_match = (
        len(files_list) == 30
        and len(parquet_tree) == 30
        and [(f["name"], f["size"], f["lfs_sha256"]) for f in files_list]
        == [(t["name"], t["size"], t["lfs_sha256"]) for t in parquet_tree]
    )
    file_rows_sum = sum(parse_int_strict(f["rows"]) for f in files_list)
    file_bytes_total = sum(parse_int_strict(f["size"]) for f in files_list)
    bytes_fetched_sum = sum(parse_int_strict(f["bytes_fetched"]) for f in files_list)
    range_requests_sum = sum(parse_int_strict(f["range_requests"]) for f in files_list)

    counts_map: dict[tuple[int, int], int] = {}
    duplicate_pairs = 0
    nonpositive_counts = 0
    for row in pairs_doc["pairs"]:
        h11 = parse_int_strict(row[0])
        h12 = parse_int_strict(row[1])
        cnt = parse_int_strict(row[2])
        if cnt <= 0:
            nonpositive_counts += 1
        key = (h11, h12)
        if key in counts_map:
            duplicate_pairs += 1
        counts_map[key] = counts_map.get(key, 0) + cnt

    total_rows = sum(counts_map.values())
    distinct_pairs = len(counts_map)

    def _window(h11_min: int, h12_max: int) -> dict[str, int]:
        rows = 0
        pairs = 0
        odd_rows = 0
        odd_pairs = 0
        for (a, b), c in counts_map.items():
            if a >= h11_min and b <= h12_max:
                rows += c
                pairs += 1
                if (a + b) % 2 == 1:
                    odd_rows += c
                    odd_pairs += 1
        return {
            "h11_min": h11_min,
            "h12_max": h12_max,
            "rows": rows,
            "distinct_pairs": pairs,
            "odd_sum_rows": odd_rows,
            "odd_sum_pairs": odd_pairs,
            "even_sum_rows": rows - odd_rows,
        }

    w_primary = _window(2, 5)
    w_s10 = _window(2, 10)
    w_s20 = _window(2, 20)

    alltoric_lines = gzip.decompress(alltoric_gz).decode("ascii").splitlines()
    pub_headers = [ln for ln in alltoric_lines if ln.startswith("#")]
    pub_rows = []
    for ln in alltoric_lines:
        if not ln or ln.startswith("#"):
            continue
        h11_s, h12_s, chi_s = ln.split()
        pub_rows.append((int(h11_s), int(h12_s), int(chi_s)))

    pub_set = {(a, b) for a, b, _ in pub_rows}
    census_set = set(counts_map.keys())
    chi_mismatches = sum(1 for a, b, chi in pub_rows if chi != 2 * (a - b))
    set_equal = (
        len(pub_rows) == 30108
        and pub_headers == ["#spec=30108"]
        and chi_mismatches == 0
        and census_set == pub_set
    )

    tail_neg = [(a, b, c) for (a, b), c in counts_map.items() if a >= 2 and (b - a) >= 275]
    tail_pos = [(a, b, c) for (a, b), c in counts_map.items() if b >= 2 and (a - b) >= 275]

    mirror_asymmetries = [
        (a, b, c, counts_map.get((b, a), 0))
        for (a, b), c in counts_map.items()
        if counts_map.get((b, a), 0) != c
    ]
    diag_pairs = [(a, c) for (a, b), c in counts_map.items() if a == b]
    offdiag_rows = sum(c for (a, b), c in counts_map.items() if a != b)
    max_h11 = max(a for a, _ in counts_map)
    max_h12 = max(b for _, b in counts_map)
    min_chi = min(2 * (a - b) for a, b in counts_map)
    max_chi = max(2 * (a - b) for a, b in counts_map)

    controls_observed = {
        "(93,5)": counts_map.get((93, 5), 0),
        "(101,1)": counts_map.get((101, 1), 0),
        "(1,101)": counts_map.get((1, 101), 0),
        "(11,491)": counts_map.get((11, 491), 0),
        "(491,11)": counts_map.get((491, 11), 0),
        "(43,3)": counts_map.get((43, 3), 0),
        "(45,3)": counts_map.get((45, 3), 0),
        "(60,4)": counts_map.get((60, 4), 0),
        "(61,4)": counts_map.get((61, 4), 0),
        "(69,3)": counts_map.get((69, 3), 0),
    }

    matches_target = (
        tree_match
        and non_parquet == [".gitattributes", "README.md"]
        and duplicate_pairs == 0
        and nonpositive_counts == 0
        and file_rows_sum == total_rows == census_doc["total_rows"] == 473800776
        and file_bytes_total == 15773290651
        and distinct_pairs == 30108
        and w_primary["rows"] == census_doc["windows"]["primary"]["rows"] == 6472
        and w_primary["distinct_pairs"] == census_doc["windows"]["primary"]["distinct_pairs"] == 265
        and w_primary["odd_sum_rows"] == census_doc["windows"]["primary"]["parity"]["odd_sum_rows"] == 622
        and w_s10["rows"] == census_doc["windows"]["sensitivity"][0]["rows"] == 1056121
        and w_s10["distinct_pairs"] == census_doc["windows"]["sensitivity"][0]["distinct_pairs"] == 1059
        and w_s20["rows"] == census_doc["windows"]["sensitivity"][1]["rows"] == 62592618
        and w_s20["distinct_pairs"] == census_doc["windows"]["sensitivity"][1]["distinct_pairs"] == 3125
        and set_equal
        and len(tail_neg) == x23g_doc["hodge_pairs"] == 112
        and sum(c for _, _, c in tail_neg) == x23g_doc["reflexive_polytopes"] == 429
        and len(tail_pos) == 112
        and sum(c for _, _, c in tail_pos) == 429
        and len(mirror_asymmetries) == 0
        and controls_observed["(93,5)"] == 133
        and controls_observed["(101,1)"] == 1
        and controls_observed["(1,101)"] == 1
        and controls_observed["(11,491)"] == 1
        and controls_observed["(43,3)"] == 1
        and controls_observed["(45,3)"] == 2
        and controls_observed["(60,4)"] == 31
        and controls_observed["(61,4)"] == 11
        and controls_observed["(69,3)"] == 18
        and xc_doc["decision"] == "PASS"
        and census_doc["decision"] == "PASS"
    )

    return {
        "probe": "P2_independent_census_and_mirror_symmetry",
        "grade": "VERIFIED_PASS" if matches_target else "FAIL",
        "parquet_tree": {
            "files_count": len(files_list),
            "non_parquet_excluded": non_parquet,
            "tree_exact_match": tree_match,
            "total_catalog_bytes": file_bytes_total,
            "bytes_fetched": bytes_fetched_sum,
            "fetch_fraction": bytes_fetched_sum / file_bytes_total,
            "range_requests": range_requests_sum,
            "sum_file_rows": file_rows_sum,
        },
        "census_recomputed": {
            "total_rows": total_rows,
            "distinct_pairs": distinct_pairs,
            "duplicate_pairs": duplicate_pairs,
            "nonpositive_counts": nonpositive_counts,
            "primary_window": w_primary,
            "sensitivity_h12_le_10": w_s10,
            "sensitivity_h12_le_20": w_s20,
            "controls": controls_observed,
        },
        "external_crosscheck": {
            "alltoric_set_equal": set_equal,
            "alltoric_chi_mismatches": chi_mismatches,
            "x23g_neg_tail_pairs": len(tail_neg),
            "x23g_neg_tail_rows": sum(c for _, _, c in tail_neg),
            "mirror_pos_tail_pairs": len(tail_pos),
            "mirror_pos_tail_rows": sum(c for _, _, c in tail_pos),
        },
        "mirror_involution_symmetry": {
            "all_30108_pairs_exact_count_symmetric": len(mirror_asymmetries) == 0,
            "asymmetry_count": len(mirror_asymmetries),
            "diagonal_self_mirror_pairs": len(diag_pairs),
            "diagonal_self_mirror_rows": sum(c for _, c in diag_pairs),
            "conjugate_offdiag_pair_couples": (distinct_pairs - len(diag_pairs)) // 2,
            "offdiag_rows": offdiag_rows,
            "max_h11": max_h11,
            "max_h12": max_h12,
            "min_chi": min_chi,
            "max_chi": max_chi,
        },
        "max_count_diff": 0 if matches_target else 1,
    }


def _recompute_scan_reconciliation() -> dict[str, Any]:
    pairs_doc = strict_loads(git_show_bytes(FOLLOWUP_REV, f"{TARGET_REL}/census_hodge_pairs.json"), "pairs")
    census = {(int(a), int(b)): int(c) for a, b, c in pairs_doc["pairs"]}
    b1_bytes = git_show_bytes(FOLLOWUP_REV, f"{TARGET_REL}/inputs/b1_catalog_table_57e4b969.tsv")
    b1_rows = list(csv.DictReader(io.StringIO(b1_bytes.decode("utf-8")), delimiter="\t"))
    b2_doc = strict_loads(
        git_show_bytes(FOLLOWUP_REV, f"{TARGET_REL}/inputs/pulsar_e0375d0_stage1_pfv_results.json"),
        "b2_export",
    )
    committed_rec = strict_loads(
        git_show_bytes(FOLLOWUP_REV, f"{TARGET_REL}/scan_reconciliation.json"),
        "scan_reconciliation.json",
    )

    b1_counts: dict[tuple[int, int], int] = {}
    b1_fav = 0
    for row in b1_rows:
        k = (int(row["h11"]), int(row["h21"]))
        b1_counts[k] = b1_counts.get(k, 0) + 1
        if row["favorable"] == "True":
            b1_fav += 1

    universe = {k: c for k, c in census.items() if k[1] in (2, 3, 4) and 15 <= k[0] <= 80}
    absent_b1 = {k: c for k, c in universe.items() if k not in b1_counts}
    partial_b1 = [k for k in b1_counts if b1_counts[k] != census.get(k, 0)]
    full_b1 = [k for k in b1_counts if b1_counts[k] == census.get(k, 0)]

    b2_counts: dict[tuple[int, int], int] = {}
    for p in b2_doc["polytopes"]:
        k = (int(p["h11"]), int(p["h21"]))
        b2_counts[k] = b2_counts.get(k, 0) + 1

    b1_win = sum(v for k, v in b1_counts.items() if k[0] >= 2 and k[1] <= 5)
    b2_win = sum(v for k, v in b2_counts.items() if k[0] >= 2 and k[1] <= 5)
    b2_outside_b1 = sum(v for k, v in b2_counts.items() if k not in b1_counts)

    exact_match = (
        len(b1_rows) == committed_rec["b1"]["rows"] == 164
        and b1_fav == committed_rec["b1"]["favorable_true"] == 84
        and len(b1_counts) == committed_rec["b1"]["pairs"] == 38
        and len(full_b1) == committed_rec["b1"]["pairs_fully_scanned"] == 33
        and len(partial_b1) == len(committed_rec["b1"]["pairs_partially_scanned"]) == 5
        and sum(census[k] for k in b1_counts) == committed_rec["b1"]["census_rows_at_its_pairs"] == 225
        and len(universe) == committed_rec["universe"]["pairs"] == 59
        and sum(universe.values()) == committed_rec["universe"]["rows"] == 715
        and len(absent_b1) == len(committed_rec["universe"]["pairs_absent_from_b1"]) == 21
        and sum(absent_b1.values()) == 490
        and all(k[1] == 4 and 59 <= k[0] <= 80 for k in absent_b1)
        and sum(census[k] for k in b2_counts) == committed_rec["b2"]["census_rows_at_its_pairs"] == 60
        and b2_outside_b1 == committed_rec["b2"]["rows_outside_b1_pairs"] == 8
        and b1_win + b2_outside_b1 == committed_rec["primary_window"]["distinct_scanned_lower"] == 172
        and b1_win + b2_win == committed_rec["primary_window"]["distinct_scanned_upper"] == 173
    )

    return {
        "recomputed_match": exact_match,
        "b1_rows": len(b1_rows),
        "b1_favorable": b1_fav,
        "b1_pairs": len(b1_counts),
        "b1_full_pairs": len(full_b1),
        "b1_partial_pairs": len(partial_b1),
        "b1_census_rows_at_pairs": sum(census[k] for k in b1_counts),
        "universe_pairs": len(universe),
        "universe_rows": sum(universe.values()),
        "absent_pairs_count": len(absent_b1),
        "absent_rows": sum(absent_b1.values()),
        "b2_census_rows_at_pairs": sum(census[k] for k in b2_counts),
        "primary_distinct_scanned_bounds": [b1_win + b2_outside_b1, b1_win + b2_win],
    }


def run_p3_b2_replay_and_lefschetz(gate: dict[str, Any]) -> dict[str, Any]:
    raw_e0375d0 = git_show_bytes(TARGET_REV, f"{TARGET_REL}/inputs/pulsar_e0375d0_stage1_pfv_results.json")
    b2_s1 = strict_loads(raw_e0375d0, "pulsar_e0375d0_stage1_pfv_results.json")
    committed_rp = strict_loads(git_show_bytes(TARGET_REV, f"{TARGET_REL}/b2_stage1_replay.json"), "b2_stage1_replay.json")
    b2_final_handoff = strict_loads(
        git_show_bytes(B2_FINAL_REV, "exploratory/wave25_B2_ks_pfv_chirality/b2_handoff.json"),
        "48f903c_b2_handoff.json",
    )
    b2_final_s1_bytes = git_show_bytes(B2_FINAL_REV, "exploratory/wave25_B2_ks_pfv_chirality/stage1_pfv_results.json")

    checks_passed = 0
    checks_failed = 0
    cone_box_passed = 0
    cone_box_failed = 0

    def _rec(ok: bool) -> None:
        nonlocal checks_passed, checks_failed
        if ok:
            checks_passed += 1
        else:
            checks_failed += 1

    def _dot(a: list[int], b: list[Fraction]) -> Fraction:
        return sum((Fraction(x) * y for x, y in zip(a, b)), Fraction(0))

    def _check_vec(rec: dict[str, Any], budget: Fraction | None, expect_adm: bool = True) -> dict[str, Any]:
        M = [parse_int_strict(x) for x in rec["M"]]
        K_pub = [parse_int_strict(x) for x in rec["K_pub"]]
        K_std = [parse_int_strict(x) for x in rec["K_std"]]
        p = [parse_frac_strict(x) for x in rec["p"]]
        q_rec = parse_frac_strict(rec["Q_PFV"])
        q_calc = -Fraction(1, 2) * sum((Fraction(x * y) for x, y in zip(M, K_pub)), Fraction(0))
        _rec(q_calc == q_rec)
        _rec(K_std == [-x for x in K_pub])
        kdp = _dot(K_std, p)
        _rec(kdp == 0)
        if "K_dot_p" in rec:
            _rec(parse_frac_strict(rec["K_dot_p"]) == kdp)
        if "cone_margin" in rec:
            _rec(parse_frac_strict(rec["cone_margin"]) > 0)
        if budget is not None:
            _rec((q_calc <= budget) == expect_adm)
            if "margin_L_minus_Q" in rec:
                _rec(parse_frac_strict(rec["margin_L_minus_Q"]) == budget - q_calc)
        return {"M": M, "K_pub": K_pub, "Q": q_calc}

    _rec(sha256_bytes(raw_e0375d0) == gate["target"]["pinned_sha256"]["pulsar_e0375d0_stage1_pfv_results_json"])
    _rec(git_blob_oid_bytes(raw_e0375d0) == "5ee79d6da7f2bfaae5b45bd768dc267b3baddab5")

    ctls = b2_s1["controls"]
    dkmmr = ctls["positive_dkmmr"]
    _check_vec(dkmmr, parse_frac_strict(dkmmr["L_budget"]), True)
    _rec(parse_frac_strict(dkmmr["Q_PFV"]) == 56 and parse_frac_strict(dkmmr["L_budget"]) == 60)
    _rec(parse_int_strict(dkmmr["det_N"]) == 107648)

    for key, exp_L in (("regression_orome_L50", 50), ("regression_orome_L51", 51)):
        ctl = ctls[key]
        info = _check_vec(ctl, parse_frac_strict(ctl["L_budget"]), expect_adm=(exp_L == 51))
        _rec(parse_frac_strict(ctl["L_budget"]) == exp_L)
        _rec(info["Q"] == 51)
        _rec(all(x % 2 == 0 for x in info["M"]) is bool(ctl["all_even_M"]))

    _rec(
        parse_frac_strict(ctls["regression_orome_L50"]["margin_L_minus_Q"]) < 0
        and parse_frac_strict(ctls["regression_orome_L51"]["margin_L_minus_Q"]) >= 0
    )

    tot_cert = 0
    poly_with_pfv = 0
    for poly in b2_s1["polytopes"]:
        h11 = parse_int_strict(poly["h11"])
        h21 = parse_int_strict(poly["h21"])
        L_bench = parse_frac_strict(poly["L_budget"])
        _rec(L_bench == Fraction(2 + h11 + h21, 2))
        _rec(parse_int_strict(poly["chi"]) == 2 * (h11 - h21))
        c_cnt = parse_int_strict(poly["certified_pfv_count"])
        tot_cert += c_cnt
        if c_cnt > 0:
            poly_with_pfv += 1
        m_max = parse_int_strict(poly["search_box"]["M_max_abs"])
        k_max = parse_int_strict(poly["search_box"]["K_max_abs"])

        lowest = poly["top_pfv_by_lowest_Q"]
        cone = poly["top_pfv_by_cone_margin"]
        for rec in lowest:
            info = _check_vec(rec, L_bench, True)
            _rec(max(abs(x) for x in info["M"]) <= m_max)
            _rec(max(abs(x) for x in info["K_pub"]) <= k_max)
        for rec in cone:
            info = _check_vec(rec, L_bench, True)
            if max(abs(x) for x in info["M"]) <= m_max and max(abs(x) for x in info["K_pub"]) <= k_max:
                cone_box_passed += 1
            else:
                cone_box_failed += 1
        if lowest:
            qs = [parse_frac_strict(r["Q_PFV"]) for r in lowest]
            _rec(qs == sorted(qs))
            _rec(parse_frac_strict(poly["pfv_summary"]["min_Q_PFV"]) == min(qs))
            _rec(parse_frac_strict(poly["pfv_summary"]["max_margin_L_minus_Q"]) == L_bench - min(qs))
        _rec(len(lowest) <= c_cnt and len(cone) <= c_cnt)

    _rec(tot_cert == 409)
    _rec(poly_with_pfv == 6)
    _rec(parse_int_strict(b2_s1["polytopes_scanned_count"]) == 9)
    _rec(parse_int_strict(b2_s1["expected_cohort_count"]) == parse_int_strict(b2_s1["polytopes_scanned_count"]))

    target_replay_src = git_show_bytes(TARGET_REV, f"{TARGET_REL}/replay_b2_stage1.py").decode("utf-8")
    target_bool_leaks = "isinstance" not in target_replay_src[
        target_replay_src.index("def replay_vector_record") : target_replay_src.index("def git_blob_sha1")
    ]

    scan_rec = _recompute_scan_reconciliation()

    stage1_bytes_identical_to_48f903c = sha256_bytes(b2_final_s1_bytes) == sha256_bytes(raw_e0375d0)
    top_b2 = {p["id"]: p for p in b2_final_handoff["top_polytopes_for_B1_orientifold_promotion"]}
    h60_champ = top_b2["ks_h60_4_a4c5f7b3b568"]
    h61_champ = top_b2["ks_h61_4_2f7f7313ad51"]

    h60_L_bench = Fraction(h60_champ["L_benchmark"])
    h60_L_true = Fraction(2 + 60 + 4, 2) - 1
    h60_min_Q = Fraction(h60_champ["min_Q_PFV"])
    h60_even_Q = Fraction(h60_champ["all_even_Q_PFV"])
    su7_so3_offset = Fraction(11, 4)

    cross_lane_reconciliation = {
        "e0375d0_stage1_bytes_identical_to_48f903c": stage1_bytes_identical_to_48f903c,
        "b3_followup_5a4178f_scan_reconciliation": scan_rec,
        "b2_final_all_even_champions": ["ks_h60_4_a4c5f7b3b568", "ks_h61_4_2f7f7313ad51"],
        "ks_h60_4_a4c5f7b3b568": {
            "L_benchmark_b3_b2_stage1": str(h60_L_bench),
            "h21_plus_certified_b1": 1,
            "L_true_lefschetz": str(h60_L_true),
            "min_Q_max_margin_shift": f"{h60_L_bench - h60_min_Q} -> {h60_L_true - h60_min_Q}",
            "all_even_su7xso3_net_margin_shift": (
                f"{h60_L_bench - h60_even_Q - su7_so3_offset} -> "
                f"{h60_L_true - h60_even_Q - su7_so3_offset}"
            ),
            "note": "5a4178f section 12 flags L=32 in prose while leaving L_budget=(2+h11+h21)/2 in JSONs; H3_- PFV admissibility remains OPEN pending B5/B1.",
        },
        "ks_h61_4_2f7f7313ad51": {
            "L_benchmark_b3_b2_stage1": str(Fraction(h61_champ["L_benchmark"])),
            "b1_h11_minus_0_status": "OBSTRUCTED_0_of_13_smooth_O5_free_and_h21_plus_ge_2",
            "L_true_upper_bound_if_h11_minus_0": "63/2",
        },
    }

    findings = [
        {
            "id": "X04",
            "severity": "MAJOR",
            "summary": "B3 conventions.L_budget and replay_b2_stage1.py verify L=(2+h11+h21)/2 (assuming h21_+=0); 5a4178f section 12 flags L=32 in prose for ks_h60_4 without updating structured replay/reconciliation L_budget, where Lefschetz L_true=(2+h11+h21)/2 - h21_+ shifts ks_h60_4 33->32 (+73/4 -> +69/4) and ks_h61_4 has h21_+>=2 (L_true<=63/2).",
            "evidence": "48f903c b2_handoff.json + 2c03724/d09e432 + 5a4178f D16",
        },
        {
            "id": "X05",
            "severity": "MINOR",
            "summary": "replay_b2_stage1.py verifies |M_i|<=M_max_abs and |K_i|<=K_max_abs only on top_pfv_by_lowest_Q (omitting top_pfv_by_cone_margin), and parses integer vectors via int() without rejecting bool.",
            "evidence": f"cone_box_passed={cone_box_passed}, cone_box_failed={cone_box_failed}, target_bool_leaks={target_bool_leaks}",
        },
        {
            "id": "X06",
            "severity": "MINOR",
            "summary": "B3 pins Stage-1 export e0375d0 (5a4178f section 12 notes identical SHA-256 in 48f903c/6ae720c) rather than replaying 48f903c's Stage-2 all-even champions and b2_handoff.json directly.",
            "evidence": f"stage1_sha256_identical={stage1_bytes_identical_to_48f903c}",
        },
    ]

    exact_match = (
        checks_failed == 0
        and checks_passed == committed_rp["checks_total"] == 1023
        and cone_box_failed == 0
        and scan_rec["recomputed_match"]
    )
    grade = ("AMENDED" if findings else "VERIFIED_PASS") if exact_match else "FAIL"

    return {
        "probe": "P3_independent_b2_replay_and_lefschetz_reconciliation",
        "grade": grade,
        "checks_passed": checks_passed,
        "checks_failed": checks_failed,
        "committed_checks_total": committed_rp["checks_total"],
        "cone_list_search_box_checks": {"passed": cone_box_passed, "failed": cone_box_failed},
        "target_bool_int_leak_detected": target_bool_leaks,
        "cross_lane_reconciliation": cross_lane_reconciliation,
        "findings": findings,
    }


def main() -> int:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    gate = strict_loads((AUDIT_DIR / "design_gate.json").read_bytes(), "design_gate.json")
    p1 = run_p1_provenance_and_replay(gate)
    p2 = run_p2_independent_census_and_mirror(gate)
    p3 = run_p3_b2_replay_and_lefschetz(gate)
    out = {"P1": p1, "P2": p2, "P3": p3}
    out_path = RESULTS_DIR / "p1_p3_audit.json"
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(out, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(
        json.dumps(
            {
                "P1": p1["grade"],
                "P1_mirror_727a934": p1["mirror_byte_identical_at_latest_727a934"],
                "P2": p2["grade"],
                "P2_mirror_asym": p2["mirror_involution_symmetry"]["asymmetry_count"],
                "P3": p3["grade"],
                "P3_checks": f"{p3['checks_passed']}/{p3['committed_checks_total']}",
                "P3_scan_recon": p3["cross_lane_reconciliation"]["b3_followup_5a4178f_scan_reconciliation"]["recomputed_match"],
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
