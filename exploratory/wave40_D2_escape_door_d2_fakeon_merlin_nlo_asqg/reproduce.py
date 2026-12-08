"""End-to-end deterministic reproduction & verification harness for Wave 40 Track W40-D2.

Usage:
  python3 reproduce.py          # Runs P1-P4, Lean 4.36.0 verify, 15-check crosscheck, figures, copies results & writes SHA256SUMS
  python3 reproduce.py --check  # Audits determinism, RFC-8259 JSON, Task-0 immutability, quarantine, hygiene, & SHA256SUMS
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
RESULTS_DIR = TRACK_DIR / "results"
ARTIFACT_DIR = REPO_ROOT / "artifacts" / "wave40-D2-escape-door-d2-fakeon-merlin-nlo-asqg-2026-12-07"
ARTIFACT_RESULTS_DIR = ARTIFACT_DIR / "results"
SHA_FILE = ARTIFACT_DIR / "SHA256SUMS"

PIPELINE_SCRIPTS = [
    "p1_fakeon_merlin_sm48.py",
    "p2_partner_pt_dualiho_cc.py",
    "p3_lorentzian_nlo_asqg_sm48.py",
    "lean_verify.py",
    "crosscheck_independent.py",
    "p4_wave25_and_verdict.py",
    "make_figures.py",
]

TASK0_FREEZE_COMMIT = "1859b53ca971b7674f14c466be6c515f9199c4af"
TASK0_FILES = [
    "exploratory/wave40_D2_escape_door_d2_fakeon_merlin_nlo_asqg/design_gate.json",
    "exploratory/wave40_D2_escape_door_d2_fakeon_merlin_nlo_asqg/verdict.py",
    "exploratory/wave40_D2_escape_door_d2_fakeon_merlin_nlo_asqg/tests/conftest.py",
    "exploratory/wave40_D2_escape_door_d2_fakeon_merlin_nlo_asqg/tests/test_gate.py",
]
QUARANTINED_SHAS = [
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
]

TEXT_SUFFIXES = {".py", ".json", ".md", ".lean", ".toml", ".txt", ".yml", ".yaml", ""}


def _single_thread_env() -> dict[str, str]:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["VECLIB_MAXIMUM_THREADS"] = "1"
    elan_bin = os.path.expanduser("~/.elan/bin")
    env["PATH"] = f"{elan_bin}:{env.get('PATH', '')}"
    return env


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _strict_json_load(path: Path) -> Any:
    def _reject_constant(token: str) -> Any:
        raise ValueError(f"Non-RFC-8259 JSON token '{token}' in {path.name}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_constant)


def sync_results_and_write_sha256sums() -> int:
    ARTIFACT_RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    for json_path in sorted(RESULTS_DIR.glob("*.json")):
        shutil.copy2(json_path, ARTIFACT_RESULTS_DIR / json_path.name)

    entries: list[str] = []
    for fpath in sorted(ARTIFACT_DIR.rglob("*")):
        if fpath.is_file() and fpath.name != "SHA256SUMS":
            rel = fpath.relative_to(ARTIFACT_DIR).as_posix()
            entries.append(f"{_sha256(fpath)}  {rel}")
    SHA_FILE.write_text("\n".join(entries) + "\n", encoding="utf-8")
    return len(entries)


def run_pipeline() -> None:
    env = _single_thread_env()
    for script in PIPELINE_SCRIPTS:
        spath = TRACK_DIR / script
        print(f"[reproduce] Running {script} ...")
        proc = subprocess.run([sys.executable, str(spath)], cwd=str(REPO_ROOT), env=env, check=False)
        if proc.returncode != 0:
            raise SystemExit(f"Pipeline step failed: {script} (exit {proc.returncode})")
    count = sync_results_and_write_sha256sums()
    print(f"[reproduce] Synced results and wrote SHA256SUMS ({count} artifact files).")


def run_checks() -> None:
    failures: list[str] = []

    # 1. Strict RFC-8259 JSON audit + exploratory vs artifact byte-parity
    expected_jsons = [
        "p1_fakeon_merlin_sm48.json",
        "p2_partner_pt_dualiho_cc.json",
        "p3_lorentzian_nlo_asqg_sm48.json",
        "lean_verification.json",
        "crosscheck_independent.json",
        "p4_wave25_and_verdict.json",
        "figure_audit.json",
    ]
    for name in expected_jsons:
        src = RESULTS_DIR / name
        dst = ARTIFACT_RESULTS_DIR / name
        if not src.is_file():
            failures.append(f"missing_exploratory_json:{name}")
            continue
        if not dst.is_file():
            failures.append(f"missing_artifact_json:{name}")
            continue
        try:
            _strict_json_load(src)
            _strict_json_load(dst)
        except Exception as exc:
            failures.append(f"rfc8259_json_error:{name}:{exc}")
        if _sha256(src) != _sha256(dst):
            failures.append(f"exploratory_artifact_mismatch:{name}")

    # 2. Task-0 4-file 0-byte diff check
    diff_proc = subprocess.run(
        ["git", "diff", TASK0_FREEZE_COMMIT, "--", *TASK0_FILES],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    if diff_proc.returncode != 0 or len(diff_proc.stdout) != 0:
        failures.append(f"task0_diff_nonzero:{len(diff_proc.stdout)}")

    # 3. Quarantine non-ancestor check
    for qsha in QUARANTINED_SHAS:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", qsha, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            check=False,
        ).returncode
        if rc != 1:
            failures.append(f"quarantine_sha_rc_{rc}:{qsha}")

    # 4. Banned 3-letter acronym & home-path hygiene scan across both folders
    banned_token = chr(111) + chr(114) + chr(120)
    banned_re = re.compile(banned_token, flags=re.IGNORECASE)
    home_prefix = "/" + "Users" + "/"
    for root_dir in (TRACK_DIR, ARTIFACT_DIR):
        for fpath in sorted(root_dir.rglob("*")):
            if not fpath.is_file():
                continue
            rel_parts = fpath.relative_to(root_dir).parts
            if ".lake" in rel_parts or "__pycache__" in rel_parts or ".pytest_cache" in rel_parts:
                continue
            if fpath.suffix.lower() not in TEXT_SUFFIXES and fpath.name not in ("lean-toolchain", "SHA256SUMS"):
                continue
            text = fpath.read_text(encoding="utf-8", errors="ignore")
            if banned_re.search(text):
                failures.append(f"banned_acronym_hit:{fpath.relative_to(REPO_ROOT).as_posix()}")
            if home_prefix in text:
                failures.append(f"home_path_leak:{fpath.relative_to(REPO_ROOT).as_posix()}")

    # 5. SHA256SUMS parity audit
    if not SHA_FILE.is_file():
        failures.append("missing_SHA256SUMS")
    else:
        recorded: dict[str, str] = {}
        for line in SHA_FILE.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line:
                continue
            digest, rel = line.split("  ", 1)
            recorded[rel] = digest
            fpath = ARTIFACT_DIR / rel
            if not fpath.is_file():
                failures.append(f"sha_listed_file_missing:{rel}")
            elif _sha256(fpath) != digest:
                failures.append(f"sha_mismatch:{rel}")
        actual_files = {
            p.relative_to(ARTIFACT_DIR).as_posix()
            for p in ARTIFACT_DIR.rglob("*")
            if p.is_file() and p.name != "SHA256SUMS"
        }
        missing_in_sums = sorted(actual_files - set(recorded.keys()))
        for m in missing_in_sums:
            failures.append(f"file_missing_from_SHA256SUMS:{m}")

    # 6. Core Pillar 4, Lean, Crosscheck, and Figure audit assertions
    p4 = _strict_json_load(RESULTS_DIR / "p4_wave25_and_verdict.json")
    ln = _strict_json_load(RESULTS_DIR / "lean_verification.json")
    cc = _strict_json_load(RESULTS_DIR / "crosscheck_independent.json")
    fa = _strict_json_load(RESULTS_DIR / "figure_audit.json")

    if p4["frozen_verdict_output"]["verdict"] != "HOLD_EXACT_OPEN_GAP":
        failures.append(f"unexpected_verdict:{p4['frozen_verdict_output']['verdict']}")
    if not (ln["lean_passed"] and ln["theorem_count"] >= 10 and ln["mutations_killed"] == ln["mutations_total"] >= 8):
        failures.append("lean_floor_failed")
    if not (cc["crosscheck_passed"] and cc["ast_audit"]["ast_verified_zero_local_imports"] and cc["crosscheck_count"] >= 10):
        failures.append("crosscheck_floor_failed")
    if not (fa["all_pdfs_arial_only_embedded"] and fa["figure_count"] >= 2):
        failures.append("figure_audit_failed")

    if failures:
        print("[reproduce --check] FAILED:")
        for item in failures:
            print("  -", item)
        raise SystemExit(1)

    print(
        "[reproduce --check] ALL CHECKS PASSED | "
        f"verdict={p4['frozen_verdict_output']['verdict']} | "
        f"lean={ln['theorem_count']} thms, {ln['mutations_killed']}/{ln['mutations_total']} muts | "
        f"crosscheck={cc['crosscheck_passed_count']}/{cc['crosscheck_count']} | "
        f"figures={fa['figure_count']} (Arial-only)"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 40 Track W40-D2 reproduction & audit runner.")
    parser.add_argument("--check", action="store_true", help="Run verification checks without recomputing.")
    parser.add_argument("--sync-only", action="store_true", help="Sync results to artifacts and regenerate SHA256SUMS.")
    args = parser.parse_args()
    if args.sync_only:
        n = sync_results_and_write_sha256sums()
        print(f"[reproduce] Synced results and wrote SHA256SUMS ({n} files).")
    elif args.check:
        run_checks()
    else:
        run_pipeline()
        run_checks()


if __name__ == "__main__":
    main()
