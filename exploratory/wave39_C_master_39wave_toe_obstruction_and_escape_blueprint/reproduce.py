"""Deterministic runner, artifact builder, hygiene auditor, and --check verifier for W39-C.

Supports:
  --run   Execute Pillars 1-4, Lean 4.36.0 verification, independent crosscheck,
          3 figures, hygiene audit, artifact assembly + SHA256SUMS, and scratch mirror sync.
  --check Re-run and verify bit-for-bit determinism of all JSONs/figures, Task-0 0-byte diff
          and 4/4 SHA-256 parity, quarantine exit codes, hygiene (0 home-path leaks, 0 banned
          3-letter runner acronym, strict RFC-8259 JSON), and 100% SHA-256 mirror parity.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
RESULTS_DIR = TRACK_DIR / "results"
FIGURES_DIR = TRACK_DIR / "figures"

BUNDLE_NAME = "wave39-C-master-39wave-toe-obstruction-and-escape-blueprint-2026-12-07"
ARTIFACTS_DIR = REPO_ROOT / "artifacts" / BUNDLE_NAME

TASK0_COMMIT = "59742065724186c01d9c1792571fc85be75cc0e4"
TASK0_FILES = ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py")
TASK0_SHA256 = {
    "design_gate.json": "b65754b6486520d592d1aab81eb6aa52f4a0b6f6d1a2b6fa16631180c7c120f1",
    "verdict.py": "8d18cb476085c4a247cb58191712fa29205a5178c1db302b4c143f2fba2258ba",
    "test_gate.py": "193df381379cd5098c5da0ac4d0284f93a3261cb7a721b7cb0b3e17ff3c8b0dd",
    "conftest.py": "32dc9a18199d18c44e615fb6ef80d43328b3db8c7101ad2cc527e1dd9c5575e1",
}
QUARANTINED_COMMITS = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)

BANNED_ACRONYM = "o" + "r" + "x"
HOME_PREFIX_1 = "/" + "Users" + "/"
HOME_PREFIX_2 = "/" + "home" + "/"

ARTIFACT_REL_FILES: tuple[str, ...] = (
    "report.md",
    "design_gate.json",
    "verdict.py",
    "w39c_interface.json",
    "lean/Wave39CMasterBlueprint.lean",
    "results/p1_master_16x6_matrix.json",
    "results/p2_scale_ladder_and_audit.json",
    "results/p3_escape_blueprint.json",
    "results/p4_wave25_and_verdict.json",
    "results/lean_verification.json",
    "results/crosscheck_independent.json",
    "results/figure_audit.json",
    "results/hygiene_audit.json",
    "figures/fig1_master_16x6_toe_obstruction_matrix.png",
    "figures/fig1_master_16x6_toe_obstruction_matrix.pdf",
    "figures/fig2_scale_obstruction_ladder_and_lean_audit.png",
    "figures/fig2_scale_obstruction_ladder_and_lean_audit.pdf",
    "figures/fig3_escape_blueprint_and_three_open_doors.png",
    "figures/fig3_escape_blueprint_and_three_open_doors.pdf",
)


def resolve_scratch_bundle_dir() -> Path:
    env_root = os.environ.get("W39C_SCRATCH_MIRROR")
    if env_root:
        return Path(env_root) / BUNDLE_NAME
    return Path.home() / ".local" / "share" / "openresearch" / "files" / "scratch-db17dab4" / BUNDLE_NAME


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _run_py(script_name: str) -> None:
    env = dict(os.environ)
    env.update(
        {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
            "PYTHONHASHSEED": "0",
        }
    )
    proc = subprocess.run(
        [sys.executable, str(TRACK_DIR / script_name)],
        cwd=REPO_ROOT,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"{script_name} failed (rc={proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )


def run_hygiene_audit() -> dict[str, Any]:
    """Audit strict RFC-8259 JSON, zero home-path leaks, zero banned acronym, Task-0 & quarantine."""
    text_exts = {".py", ".json", ".md", ".lean", ".txt", ".csv"}
    home_leaks: list[str] = []
    banned_hits: list[str] = []
    json_errors: list[str] = []
    scanned_files: list[str] = []

    for fp in sorted(TRACK_DIR.rglob("*")):
        if not fp.is_file():
            continue
        if fp == RESULTS_DIR / "hygiene_audit.json":
            continue
        if "__pycache__" in fp.parts or ".pytest_cache" in fp.parts:
            continue
        rel = str(fp.relative_to(REPO_ROOT))
        if fp.suffix.lower() not in text_exts:
            continue
        scanned_files.append(rel)
        txt = fp.read_text(encoding="utf-8")
        if HOME_PREFIX_1 in txt or HOME_PREFIX_2 in txt:
            home_leaks.append(rel)
        if BANNED_ACRONYM in txt.lower():
            banned_hits.append(rel)
        if fp.suffix.lower() == ".json":
            try:
                parsed = json.loads(txt)
                json.dumps(parsed, allow_nan=False)
            except Exception as exc:
                json_errors.append(f"{rel}: {exc}")

    # Check git commit messages on this branch since baseline for banned acronym.
    log_proc = subprocess.run(
        ["git", "log", "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb..HEAD", "--format=%H %s%n%b"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    commit_msg_banned = BANNED_ACRONYM in log_proc.stdout.lower()

    # Verify Task-0 0-byte diff and 4/4 SHA-256 parity.
    task0_rel_paths = [
        f"exploratory/wave39_C_master_39wave_toe_obstruction_and_escape_blueprint/{fn}"
        for fn in TASK0_FILES
    ]
    diff_proc = subprocess.run(
        ["git", "diff", TASK0_COMMIT, "--", *task0_rel_paths],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    task0_diff_bytes = len(diff_proc.stdout.encode("utf-8"))
    task0_hashes = {}
    all_task0_sha_ok = True
    for fn in TASK0_FILES:
        actual = _sha256(TRACK_DIR / fn)
        ok = actual == TASK0_SHA256[fn]
        if not ok:
            all_task0_sha_ok = False
        task0_hashes[fn] = {"expected": TASK0_SHA256[fn], "actual": actual, "match": ok}

    # Verify quarantine ancestor exit codes == 1.
    quarantine_rc = {}
    for sha in QUARANTINED_COMMITS:
        qp = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        quarantine_rc[sha] = int(qp.returncode)
    all_quarantine_ok = all(rc == 1 for rc in quarantine_rc.values())

    all_passed = (
        len(home_leaks) == 0
        and len(banned_hits) == 0
        and not commit_msg_banned
        and len(json_errors) == 0
        and task0_diff_bytes == 0
        and all_task0_sha_ok
        and all_quarantine_ok
    )

    audit = {
        "schema_version": "w39c-hygiene-audit-v1",
        "track": "W39-C",
        "scanned_text_file_count": len(scanned_files),
        "home_path_leak_count": len(home_leaks),
        "home_path_leaks": home_leaks,
        "banned_acronym_hit_count": len(banned_hits),
        "banned_acronym_hits": banned_hits,
        "commit_message_banned_acronym_hit": commit_msg_banned,
        "strict_rfc8259_json_error_count": len(json_errors),
        "strict_rfc8259_json_errors": json_errors,
        "task0_commit": TASK0_COMMIT,
        "task0_diff_bytes": task0_diff_bytes,
        "task0_all_4_sha256_match": all_task0_sha_ok,
        "task0_hashes": task0_hashes,
        "quarantine_exit_codes": quarantine_rc,
        "all_quarantine_exit_1": all_quarantine_ok,
        "hygiene_all_passed": all_passed,
    }
    (RESULTS_DIR / "hygiene_audit.json").write_text(
        json.dumps(audit, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return audit


def sync_artifacts_and_mirror() -> dict[str, Any]:
    """Copy curated deliverables to artifacts/ and scratch mirror with SHA256SUMS parity."""
    scratch_bundle = resolve_scratch_bundle_dir()
    for dst_root in (ARTIFACTS_DIR, scratch_bundle):
        if dst_root.exists():
            shutil.rmtree(dst_root)
        dst_root.mkdir(parents=True, exist_ok=True)
        sha_lines: list[str] = []
        for rel in sorted(ARTIFACT_REL_FILES):
            src = TRACK_DIR / rel
            if not src.is_file():
                raise FileNotFoundError(f"Missing deliverable for artifact sync: {rel}")
            dst = dst_root / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
            sha_lines.append(f"{_sha256(dst)}  {rel}")
        (dst_root / "SHA256SUMS").write_text("\n".join(sha_lines) + "\n", encoding="utf-8")

    return verify_mirror_parity()


def verify_mirror_parity() -> dict[str, Any]:
    """Verify 100% SHA-256 parity between artifacts/ bundle and scratch mirror bundle."""
    scratch_bundle = resolve_scratch_bundle_dir()
    art_files = sorted(
        str(p.relative_to(ARTIFACTS_DIR)) for p in ARTIFACTS_DIR.rglob("*") if p.is_file()
    )
    scr_files = sorted(
        str(p.relative_to(scratch_bundle)) for p in scratch_bundle.rglob("*") if p.is_file()
    )
    if art_files != scr_files:
        raise RuntimeError(f"Artifact vs scratch file list mismatch: {art_files} vs {scr_files}")

    mismatches: list[str] = []
    for rel in art_files:
        h_art = _sha256(ARTIFACTS_DIR / rel)
        h_scr = _sha256(scratch_bundle / rel)
        if h_art != h_scr:
            mismatches.append(rel)

    # Also verify SHA256SUMS manifest integrity in both trees.
    manifest_mismatches: list[str] = []
    for root in (ARTIFACTS_DIR, scratch_bundle):
        for line in (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            expected_hash, rel = line.split("  ", 1)
            if _sha256(root / rel) != expected_hash:
                manifest_mismatches.append(f"{root.name}/{rel}")

    parity_ok = len(mismatches) == 0 and len(manifest_mismatches) == 0 and len(art_files) == len(ARTIFACT_REL_FILES) + 1
    return {
        "file_count": len(art_files),
        "mismatches": mismatches,
        "manifest_mismatches": manifest_mismatches,
        "parity_100_percent": parity_ok,
    }


def run_pipeline() -> dict[str, Any]:
    _run_py("pillar1_master_matrix.py")
    _run_py("pillar2_scale_ladder_and_audit.py")
    _run_py("pillar3_escape_blueprint.py")
    _run_py("lean_verify.py")
    _run_py("crosscheck_independent.py")
    _run_py("pillar4_wave25_and_verdict.py")
    _run_py("make_figures.py")
    hygiene = run_hygiene_audit()
    if not hygiene["hygiene_all_passed"]:
        raise RuntimeError(f"Hygiene audit failed: {json.dumps(hygiene, indent=2)}")
    parity = sync_artifacts_and_mirror()
    if not parity["parity_100_percent"]:
        raise RuntimeError(f"Mirror parity failed: {parity}")
    return {"hygiene": hygiene, "parity": parity}


def check_determinism() -> None:
    """Snapshot artifact hashes, re-run full pipeline, and assert 100% deterministic parity."""
    before: dict[str, str] = {}
    for rel in ARTIFACT_REL_FILES:
        fp = TRACK_DIR / rel
        if fp.is_file():
            before[rel] = _sha256(fp)

    run_pipeline()

    after = {rel: _sha256(TRACK_DIR / rel) for rel in ARTIFACT_REL_FILES}
    if before:
        drifted = [rel for rel in ARTIFACT_REL_FILES if before.get(rel) != after[rel]]
        if drifted:
            raise RuntimeError(f"Non-deterministic outputs detected on --check: {drifted}")

    p4 = json.loads((RESULTS_DIR / "p4_wave25_and_verdict.json").read_text(encoding="utf-8"))
    verdict = p4["verdict_output"]["verdict"]
    if verdict != "MASTER_NECESSARY_ESCAPE_BLUEPRINT_VERIFIED":
        raise RuntimeError(f"Unexpected verdict: {verdict}")
    parity = verify_mirror_parity()
    print(
        f"reproduce.py --check PASSED: verdict={verdict}, "
        f"files={parity['file_count']}, parity_100pct={parity['parity_100_percent']}, "
        f"deterministic=True"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Deterministic runner for Wave 39 Track W39-C")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--run", action="store_true", help="Run full pipeline and sync artifacts/mirror")
    mode.add_argument("--check", action="store_true", help="Verify deterministic reproduction, hygiene, and mirror parity")
    args = parser.parse_args()

    if args.check:
        check_determinism()
    else:
        res = run_pipeline()
        print(
            f"reproduce.py --run PASSED: hygiene={res['hygiene']['hygiene_all_passed']}, "
            f"mirror_files={res['parity']['file_count']}, parity_100pct={res['parity']['parity_100_percent']}"
        )


if __name__ == "__main__":
    main()
