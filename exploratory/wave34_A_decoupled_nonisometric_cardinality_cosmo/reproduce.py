"""Deterministic reproduction, artifact publishing, and hygiene auditor for Wave 34-A.

Usage:
  python3 reproduce.py          # run full pipeline, publish repo artifacts + sha256.json
  python3 reproduce.py --check  # run full pipeline and verify deterministic SHA-256 parity,
                                # Task-0 0-byte diff, quarantine exit-1, strict RFC-8259 JSON,
                                # zero banned tokens, and zero home-path leaks.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
ARTIFACT_DIR = REPO_ROOT / "artifacts" / "wave34-A-decoupled-nonisometric-cardinality-cosmo-2026-12-06"
RESULTS_DIR = TRACK_DIR / "results"
FIG_DIR = TRACK_DIR / "figures"

TASK0_COMMIT = "1b2b993becbc35339f8e9ba2b0dcb864fff6cd6b"
TASK0_PINS = {
    "design_gate.json": "08a091055b625d6e961630f4bcd15e6d10896ed15d2920d40e71fa012ce1421b",
    "verdict.py": "92346286c2840dde93bce7c0d2c629b267609f2c4d9f7a5b90fb30c4705a1a97",
    "test_gate.py": "1772c4b0005eee0d1ccbf8ba8daad132664543a29494ede6b77d0e5dd49cbf07",
    "conftest.py": "c77838e5122a104bbb0daf6b19d6eac8234130779d66c8aa6b120e7c20c1ac4d",
}

DETERMINISTIC_JSON_FILES = (
    "verdict.json",
    "w34a_interface.json",
    "wave34_A_results.json",
    "crosscheck_results.json",
    "lean_status.json",
    "figure_audit.json",
)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _run_pipeline() -> None:
    if str(TRACK_DIR) not in sys.path:
        sys.path.insert(0, str(TRACK_DIR))
    import crosscheck_independent
    import figures
    import lean_verify
    import run_all

    lean_out = lean_verify.run_lean_verification()
    assert lean_out["passed"], f"Lean verification failed: {lean_out}"

    # Initial run generates wave34_A_results.json for independent cross-checker
    run_all.run_all(lean_status=lean_out)
    cc_out = crosscheck_independent.run_crosscheck()
    assert cc_out["passed"], f"Independent cross-check failed: {cc_out}"

    # Final run incorporates verified cross-check + Lean status into final verdict & interface
    final_res = run_all.run_all(crosscheck_status=cc_out, lean_status=lean_out)
    assert final_res["verdict"]["verdict"] == "SCOPED_OBSTRUCTION_DECOUPLED_CARDINAL", final_res["verdict"]
    assert final_res["verdict"]["errors"] == []

    fig_out = figures.main()
    assert fig_out["all_figures_ok"], f"Figure audit failed: {fig_out}"


def publish_artifacts() -> dict[str, str]:
    """Copy results and figures into repo artifact folder and write sha256.json."""
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
    (ARTIFACT_DIR / "figures").mkdir(parents=True, exist_ok=True)

    for fname in DETERMINISTIC_JSON_FILES:
        shutil.copy2(RESULTS_DIR / fname, ARTIFACT_DIR / fname)

    for fig_file in sorted(FIG_DIR.glob("fig*.*")):
        shutil.copy2(fig_file, ARTIFACT_DIR / "figures" / fig_file.name)

    manifest: dict[str, str] = {}
    for p in sorted(ARTIFACT_DIR.rglob("*")):
        if p.is_file() and p.name != "sha256.json":
            rel = p.relative_to(ARTIFACT_DIR).as_posix()
            manifest[rel] = _sha256(p)

    (ARTIFACT_DIR / "sha256.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return manifest


def verify_hygiene_and_governance() -> dict[str, Any]:
    """Verify Task-0 0-byte diff, quarantine exit-1, strict RFC-8259 JSON, zero banned tokens, zero home paths."""
    banned = "".join(chr(c) for c in (111, 114, 120))

    # 1. Task-0 exact SHA-256 & 0-byte git diff against TASK0_COMMIT
    task0_sha_ok = True
    for fname, expected_sha in TASK0_PINS.items():
        actual = _sha256(TRACK_DIR / fname)
        if actual != expected_sha:
            task0_sha_ok = False
    diff_proc = subprocess.run(
        [
            "git",
            "diff",
            TASK0_COMMIT,
            "--",
            *[f"exploratory/wave34_A_decoupled_nonisometric_cardinality_cosmo/{f}" for f in TASK0_PINS],
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    task0_zero_diff = len(diff_proc.stdout) == 0

    # 2. Quarantine exit-1 checks
    gate = json.loads((TRACK_DIR / "design_gate.json").read_text(encoding="utf-8"))
    quarantine_rcs: dict[str, int] = {}
    for sha in gate["quarantined_commits"]:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        quarantine_rcs[sha] = int(proc.returncode)
    quarantine_ok = all(rc == 1 for rc in quarantine_rcs.values())

    # 3. Strict RFC-8259 JSON + banned token + home-path leak scan across track & artifact dirs
    home_prefixes = ("/" + "Users/", "/" + "home/")
    banned_hits: list[str] = []
    home_path_hits: list[str] = []
    json_checked = 0
    for root in (TRACK_DIR, ARTIFACT_DIR):
        for p in sorted(root.rglob("*")):
            if not p.is_file() or "__pycache__" in p.parts or ".pytest_cache" in p.parts:
                continue
            if p.suffix.lower() in {".png", ".pdf"}:
                continue
            text = p.read_text(encoding="utf-8")
            if banned in text.lower():
                banned_hits.append(p.relative_to(REPO_ROOT).as_posix())
            if any(pref in text for pref in home_prefixes):
                home_path_hits.append(p.relative_to(REPO_ROOT).as_posix())
            if p.suffix.lower() == ".json":
                obj = json.loads(text)
                # Strict RFC-8259 re-serialization check (forbids NaN/Infinity)
                json.dumps(obj, allow_nan=False)
                json_checked += 1

    return {
        "task0_commit": TASK0_COMMIT,
        "task0_4of4_sha256_ok": task0_sha_ok,
        "task0_zero_byte_diff": task0_zero_diff,
        "quarantine_exit_codes": quarantine_rcs,
        "quarantine_all_exit_1": quarantine_ok,
        "strict_rfc8259_json_files_checked": json_checked,
        "banned_token_hits": banned_hits,
        "home_path_hits": home_path_hits,
        "all_hygiene_ok": bool(
            task0_sha_ok
            and task0_zero_diff
            and quarantine_ok
            and len(banned_hits) == 0
            and len(home_path_hits) == 0
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce and verify Wave 34 Track W34-A")
    parser.add_argument("--check", action="store_true", help="Verify deterministic SHA-256 parity and full hygiene")
    args = parser.parse_args()

    pre_hashes: dict[str, str] = {}
    if args.check:
        for fname in DETERMINISTIC_JSON_FILES:
            p = RESULTS_DIR / fname
            if p.is_file():
                pre_hashes[fname] = _sha256(p)

    _run_pipeline()
    manifest = publish_artifacts()
    hygiene = verify_hygiene_and_governance()

    if args.check:
        mismatches = []
        for fname, old_h in pre_hashes.items():
            new_h = _sha256(RESULTS_DIR / fname)
            if new_h != old_h:
                mismatches.append((fname, old_h, new_h))
        assert len(mismatches) == 0, f"Non-deterministic JSON drift detected: {mismatches}"
        assert hygiene["all_hygiene_ok"], f"Hygiene/governance failure: {hygiene}"

    print(
        json.dumps(
            {
                "reproduce_mode": "check" if args.check else "build",
                "artifacts_published": len(manifest),
                "hygiene": hygiene,
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
