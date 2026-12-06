"""Probe P1: Provenance, SHA-256 verification, hygiene scan, and read-only test replay
for Wave 25 X-A1b34 (@photon Units A1b-2, A1b-3, A1b-4 cross-family audit).

This module NEVER writes to or modifies the target mirror directory. All target pytest
replays run with PYTHONDONTWRITEBYTECODE=1 and `-p no:cacheprovider`, and target mirror
SHA-256 digests + file listings are verified identical before and after replay.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import pathlib
import re
import subprocess
import sys
import time

from verdict import grade_p1_provenance

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
DESIGN_GATE_PATH = AUDIT_DIR / "design_gate.json"
AMENDMENT_01_PATH = AUDIT_DIR / "design_gate_amendment_01.json"
DEFAULT_SCRATCH_ROOT = pathlib.Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
RESULTS_DIR = AUDIT_DIR / "results"
OUT_JSON = RESULTS_DIR / "p1_provenance.json"

BANNED_TOKEN = (chr(111) + chr(114) + chr(120)).encode("ascii")

A1B_TARGET_TESTS = [
    "tests/test_dh_crosscheck.py",
    "tests/test_eh_map.py",
    "tests/test_handoff.py",
    "tests/test_beta_amplitude_map.py",
    "tests/test_heat_kernel_dh.py",
]


def _reject_non_rfc8259_constant(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant encountered: {token}")


def load_strict_json(path: pathlib.Path) -> object:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_non_rfc8259_constant)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def snapshot_tree(root: pathlib.Path) -> dict[str, str]:
    snap: dict[str, str] = {}
    for p in sorted(root.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts:
            snap[str(p.relative_to(root))] = sha256_file(p)
    return snap


def scan_target_hygiene(root: pathlib.Path) -> dict[str, object]:
    banned_hits: list[str] = []
    control_byte_hits: list[str] = []
    json_checked: list[str] = []
    json_errors: list[dict[str, str]] = []
    files_scanned = 0

    for p in sorted(root.rglob("*")):
        if p.is_dir() or "__pycache__" in p.parts:
            continue
        files_scanned += 1
        rel = str(p.relative_to(root))
        raw = p.read_bytes()
        if p.suffix.lower() not in (".png", ".pdf"):
            if BANNED_TOKEN in raw.lower():
                banned_hits.append(rel)
            if any((b < 0x20 and b not in (9, 10, 13)) or b == 0x7F for b in raw):
                control_byte_hits.append(rel)
        if p.suffix.lower() == ".json":
            json_checked.append(rel)
            try:
                load_strict_json(p)
            except Exception as exc:
                json_errors.append({"file": rel, "error": str(exc)})

    clean = (len(banned_hits) == 0 and len(control_byte_hits) == 0 and len(json_errors) == 0)
    return {
        "files_scanned": files_scanned,
        "json_files_checked": json_checked,
        "banned_token_hits": banned_hits,
        "control_byte_hits": control_byte_hits,
        "json_errors": json_errors,
        "hygiene_clean": clean,
    }


def check_report_internal_consistency(root: pathlib.Path) -> dict[str, object]:
    """Check whether report.md and results/beta_g2_handoff.json agree internally on the sign of beta_Dirac."""
    report_text = (root / "report.md").read_text(encoding="utf-8")
    handoff = load_strict_json(root / "results" / "beta_g2_handoff.json")
    assert isinstance(handoff, dict)

    line_84_has_unsigned_beta = False
    line_98_has_negative_beta = False
    line_77_has_positive_dh_q = False

    for idx, line in enumerate(report_text.splitlines(), start=1):
        if "Operational rule:" in line and "β = α/(360πm²)" in line:
            line_84_has_unsigned_beta = True
        if "β_Dirac = −α/(360πm²)" in line or "β_Dirac = -α/(360πm²)" in line:
            line_98_has_negative_beta = True
        if "(1/144, −13/360, 1/360, 1/30)" in line:
            line_77_has_positive_dh_q = True

    handoff_dirac_beta = handoff["species"]["dirac"]["beta_alpha_over_pi_m2"]
    internal_sign_contradiction = bool(
        line_84_has_unsigned_beta and line_98_has_negative_beta and handoff_dirac_beta == "-1/360"
    )
    return {
        "report_line77_lorentzian_dh_positive_q": line_77_has_positive_dh_q,
        "report_line84_operational_rule_positive_beta": line_84_has_unsigned_beta,
        "report_line98_consequence_negative_beta": line_98_has_negative_beta,
        "handoff_dirac_beta_alpha_over_pi_m2": handoff_dirac_beta,
        "report_internal_sign_contradiction_detected": internal_sign_contradiction,
        "note": (
            "report.md line 84 states 'β = α/(360πm²) per Dirac species' (+ sign, matching line 77's "
            "Lorentzian DH80 +1/360) whereas line 98 and beta_g2_handoff.json state 'β_Dirac = −α/(360πm²)' "
            "(-1/360). Physical signature sign audit is carried out in P2 and P4."
        ),
    }


def run_readonly_pytest_replay(target_root: pathlib.Path, scope: str) -> dict[str, object]:
    if scope == "skip":
        return {
            "scope": "skip",
            "executed": False,
            "passed_count": 0,
            "failed_count": 0,
            "skipped_count": 0,
            "warnings_count": 0,
            "returncode": 0,
            "elapsed_seconds": 0.0,
            "mirror_unchanged_after_replay": True,
        }

    before_snap = snapshot_tree(target_root)
    extra_args: list[str] = []
    if scope == "fast":
        test_args = [
            str(target_root / "tests/test_a3b_gate.py"),
            str(target_root / "tests/test_dh_crosscheck.py"),
            str(target_root / "tests/test_handoff.py"),
        ]
        extra_args = ["-k", "not serialized"]
    elif scope == "a1b":
        test_args = [str(target_root / rel) for rel in A1B_TARGET_TESTS]
    elif scope == "full":
        test_args = [str(target_root / "tests")]
    else:
        raise ValueError(f"Unknown replay scope: {scope!r}")

    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    cmd = [sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q", *extra_args, *test_args]
    t0 = time.monotonic()
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env, check=False)
    elapsed = round(time.monotonic() - t0, 3)
    after_snap = snapshot_tree(target_root)
    mirror_unchanged = (before_snap == after_snap)

    combined = proc.stdout + "\n" + proc.stderr
    m_pass = re.search(r"(\d+)\s+passed", combined)
    m_fail = re.search(r"(\d+)\s+failed", combined)
    m_skip = re.search(r"(\d+)\s+skipped", combined)
    m_warn = re.search(r"(\d+)\s+warning", combined)

    passed = int(m_pass.group(1)) if m_pass else 0
    failed = int(m_fail.group(1)) if m_fail else 0
    skipped = int(m_skip.group(1)) if m_skip else 0
    warnings = int(m_warn.group(1)) if m_warn else 0

    return {
        "scope": scope,
        "executed": True,
        "returncode": proc.returncode,
        "passed_count": passed,
        "failed_count": failed,
        "skipped_count": skipped,
        "warnings_count": warnings,
        "elapsed_seconds": elapsed,
        "mirror_unchanged_after_replay": mirror_unchanged,
        "summary_line": combined.strip().splitlines()[-1] if combined.strip() else "",
    }


CORE_A1B_PINNED_FILES = (
    "src/heat_kernel_dh.py",
    "src/beta_amplitude_map.py",
    "src/dh_crosscheck.py",
    "results/beta_g2_handoff.json",
)


def check_live_core_pins_and_replay(scratch_root: pathlib.Path = DEFAULT_SCRATCH_ROOT) -> dict[str, object]:
    """Read-only live check verifying the 4 core audited A1b files still match their frozen SHA-256
    pins byte-for-byte (even after @photon appended Erratum E1 & A3b to report.md/reproduce.py),
    target hygiene is clean, and fast read-only target pytest passes without touching the mirror.
    """
    res = run_p1(scratch_root=scratch_root, replay_scope="fast")
    core_match = all(res["sha256_checks"][rel]["match"] for rel in CORE_A1B_PINNED_FILES)
    return {
        "core_a1b_4_files_sha256_match": core_match,
        "all_6_original_pins_match": res["all_sha256_match"],
        "hygiene_clean": res["hygiene"]["hygiene_clean"],
        "target_fast_tests_pass": res["target_tests_pass"],
        "passed_count": res["readonly_pytest_replay"]["passed_count"],
        "mirror_unchanged": res["readonly_pytest_replay"]["mirror_unchanged_after_replay"],
    }


def run_p1(
    scratch_root: pathlib.Path = DEFAULT_SCRATCH_ROOT,
    replay_scope: str = "a1b",
    full_replay_record: dict[str, object] | None = None,
) -> dict[str, object]:
    gate = load_strict_json(DESIGN_GATE_PATH)
    assert isinstance(gate, dict)
    pins = dict(gate["target_artifacts_sha256"])
    amendment_applied = None
    if AMENDMENT_01_PATH.is_file():
        amend = load_strict_json(AMENDMENT_01_PATH)
        assert isinstance(amend, dict)
        for rel, entry in amend.get("target_artifacts_sha256_overrides", {}).items():
            assert pins.get(rel) == entry["frozen_gate_typo"], f"Amendment mismatch on {rel}"
            pins[rel] = entry["corrected_sha256"]
        amendment_applied = AMENDMENT_01_PATH.name

    target_root = scratch_root / pins["mirror_root"]
    if not target_root.is_dir():
        raise FileNotFoundError(f"Target mirror directory not found: {target_root}")

    sha_checks: dict[str, dict[str, object]] = {}
    all_sha_match = True
    for rel, expected in pins.items():
        if rel == "mirror_root":
            continue
        p = target_root / rel
        actual = sha256_file(p) if p.is_file() else None
        ok = (actual == expected)
        if not ok:
            all_sha_match = False
        sha_checks[rel] = {
            "expected_sha256": expected,
            "actual_sha256": actual,
            "match": ok,
        }

    hygiene = scan_target_hygiene(target_root)
    report_consistency = check_report_internal_consistency(target_root)
    replay = run_readonly_pytest_replay(target_root, scope=replay_scope)

    if replay_scope == "skip":
        target_tests_pass = False
    else:
        target_tests_pass = (
            replay["returncode"] == 0
            and replay["failed_count"] == 0
            and replay["skipped_count"] == 0
            and replay["warnings_count"] == 0
            and replay["passed_count"] > 0
            and replay["mirror_unchanged_after_replay"]
        )

    # Note: report_internal_sign_contradiction is logged in P1 as an editorial finding
    # and deeply audited physically in P2 & P4; we count it as 1 minor issue in P1 so
    # the P1 grade faithfully records the report.md line 84 vs line 98 sign discrepancy.
    minor_issues = 1 if report_consistency["report_internal_sign_contradiction_detected"] else 0

    grade = grade_p1_provenance(
        all_sha256_match=all_sha_match,
        target_tests_pass=target_tests_pass,
        hygiene_clean=bool(hygiene["hygiene_clean"]),
        minor_issues=minor_issues,
    )

    result: dict[str, object] = {
        "probe": "P1_provenance_and_replay",
        "grade": grade,
        "target_mirror_root": str(target_root),
        "gate_amendment_applied": amendment_applied,
        "pinned_sha256_count": len(sha_checks),
        "all_sha256_match": all_sha_match,
        "sha256_checks": sha_checks,
        "hygiene": hygiene,
        "report_internal_consistency": report_consistency,
        "readonly_pytest_replay": replay,
        "target_tests_pass": target_tests_pass,
        "minor_issues": minor_issues,
    }
    if full_replay_record is not None:
        result["full_suite_replay_record"] = full_replay_record
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Probe P1 (provenance, hygiene, read-only replay).")
    parser.add_argument("--replay-scope", choices=("fast", "a1b", "full", "skip"), default="a1b")
    parser.add_argument("--scratch-root", type=pathlib.Path, default=DEFAULT_SCRATCH_ROOT)
    parser.add_argument("--write", action="store_true", help="Write results/p1_provenance.json")
    args = parser.parse_args()

    res = run_p1(scratch_root=args.scratch_root, replay_scope=args.replay_scope)
    if args.write:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        OUT_JSON.write_text(json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "probe": res["probe"],
        "grade": res["grade"],
        "all_sha256_match": res["all_sha256_match"],
        "hygiene_clean": res["hygiene"]["hygiene_clean"],
        "target_tests_pass": res["target_tests_pass"],
        "passed_count": res["readonly_pytest_replay"]["passed_count"],
        "elapsed_seconds": res["readonly_pytest_replay"]["elapsed_seconds"],
        "mirror_unchanged": res["readonly_pytest_replay"]["mirror_unchanged_after_replay"],
        "minor_issues": res["minor_issues"],
    }, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
