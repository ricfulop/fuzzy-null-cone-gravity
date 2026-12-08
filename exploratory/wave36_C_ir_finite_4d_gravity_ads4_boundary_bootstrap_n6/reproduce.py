"""Deterministic end-to-end reproduction and verification runner for Wave 36 Track W36-C.

Usage:
  python3 reproduce.py          # Execute full pipeline (Pillars 1-4, crosscheck, Lean, figures)
  python3 reproduce.py --check  # Re-run full pipeline and assert deterministic JSON byte parity,
                                # strict RFC-8259 JSON, Task-0 immutability, quarantine isolation,
                                # and zero path/token hygiene leaks.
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
from typing import Any

TRACK_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
RESULTS_DIR = TRACK_DIR / "results"
FIG_DIR = TRACK_DIR / "figures"

TASK0_COMMIT = "4a68337169699a5aaeedb9deeed6454d7abb3e75"
TASK0_FROZEN_SHA256 = {
    "design_gate.json": "81bae3dd172af1f6ca3190c16be96b53b4b2191cf6880c6819cb6bd3c25fd445",
    "verdict.py": "9eb4813aba523ba96a1313fe3593a1411aad8bef998d6166798fdf08b130a20a",
    "test_gate.py": "4d116c93644a7c57712cd7ba2788da3529f1be77b0471ddd2bd243218930a21b",
    "conftest.py": "5622569434ba432bd40035c5cd5da0fd323306a50119d6ab5ebaa184e4e875fd",
}

QUARANTINED_COMMITS = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)

PIPELINE_SCRIPTS = [
    "pillar1_dirichlet_slab.py",
    "pillar2_spinning_dd_extension.py",
    "pillar3_ads4_cft3_bootstrap.py",
    "pillar4_wave25_and_synthesis.py",
    "crosscheck_independent.py",
    "lean_verify.py",
    "figures.py",
]

DETERMINISTIC_JSON_FILES = [
    "results/pillar1_dirichlet_slab.json",
    "results/pillar2_spinning_dd_extension.json",
    "results/pillar3_ads4_cft3_bootstrap.json",
    "results/pillar4_wave25_and_verdict.json",
    "results/crosscheck_results.json",
    "results/lean_status.json",
    "results/figure_font_audit.json",
    "w36c_interface.json",
]


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def single_thread_env() -> dict[str, str]:
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["VECLIB_MAXIMUM_THREADS"] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def run_pipeline() -> None:
    env = single_thread_env()
    for script in PIPELINE_SCRIPTS:
        script_path = TRACK_DIR / script
        print(f"[W36-C] Running {script} ...")
        subprocess.run(
            [sys.executable, "-B", "-W", "error", str(script_path)],
            cwd=str(REPO_ROOT),
            env=env,
            check=True,
        )


def verify_strict_json_and_hygiene() -> dict[str, Any]:
    banned_token = chr(111) + chr(114) + chr(120)
    home_prefix = "/Us" + "ers/"
    json_checked = 0
    leaks: list[str] = []
    banned_hits: list[str] = []

    for rel in DETERMINISTIC_JSON_FILES:
        path = TRACK_DIR / rel
        raw = path.read_text(encoding="utf-8")
        # Reject NaN/Infinity strictly per RFC 8259
        def _reject_const(tok: str) -> None:
            raise ValueError(f"Non-RFC8259 constant {tok!r} in {rel}")

        json.loads(raw, parse_constant=_reject_const)
        json_checked += 1

    text_exts = {".py", ".json", ".lean", ".md", ".txt"}
    for path in sorted(TRACK_DIR.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts:
            continue
        if path.suffix.lower() not in text_exts:
            continue
        text = path.read_text(encoding="utf-8")
        rel_str = str(path.relative_to(TRACK_DIR))
        if home_prefix in text:
            leaks.append(rel_str)
        if re.search(banned_token, text, flags=re.IGNORECASE):
            banned_hits.append(rel_str)

    # Task-0 exact 4/4 SHA-256 parity check
    task0_parity = {}
    for fname, expected in TASK0_FROZEN_SHA256.items():
        actual = sha256_file(TRACK_DIR / fname)
        task0_parity[fname] = (actual == expected)

    # Quarantine ancestor check
    quarantine_rcs = {}
    for sha in QUARANTINED_COMMITS:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
        )
        quarantine_rcs[sha] = proc.returncode

    if leaks:
        raise RuntimeError(f"Home-path leaks detected in: {leaks}")
    if banned_hits:
        raise RuntimeError(f"Banned token detected in: {banned_hits}")
    if not all(task0_parity.values()):
        raise RuntimeError(f"Task-0 frozen SHA-256 mismatch: {task0_parity}")
    if not all(rc == 1 for rc in quarantine_rcs.values()):
        raise RuntimeError(f"Quarantine ancestor check failed: {quarantine_rcs}")

    return {
        "strict_rfc8259_json_checked": json_checked,
        "home_path_leaks": len(leaks),
        "banned_token_hits": len(banned_hits),
        "task0_4_of_4_parity": all(task0_parity.values()),
        "quarantine_all_exit_1": all(rc == 1 for rc in quarantine_rcs.values()),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce Wave 36 Track W36-C.")
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify deterministic JSON byte parity against existing outputs before/after re-run.",
    )
    args = parser.parse_args()

    before_hashes: dict[str, str] = {}
    if args.check:
        for rel in DETERMINISTIC_JSON_FILES:
            p = TRACK_DIR / rel
            if not p.is_file():
                raise FileNotFoundError(f"Missing expected output for --check: {rel}")
            before_hashes[rel] = sha256_file(p)

    run_pipeline()
    hygiene = verify_strict_json_and_hygiene()

    if args.check:
        mismatches = []
        for rel, old_hash in before_hashes.items():
            new_hash = sha256_file(TRACK_DIR / rel)
            if new_hash != old_hash:
                mismatches.append((rel, old_hash, new_hash))
        if mismatches:
            raise RuntimeError(f"Non-deterministic JSON outputs detected: {mismatches}")
        print(f"[W36-C --check] DETERMINISTIC PARITY 100% ({len(before_hashes)}/{len(before_hashes)} JSONs byte-identical)")

    print("[W36-C] Hygiene & Governance:", json.dumps(hygiene, sort_keys=True))


if __name__ == "__main__":
    main()
