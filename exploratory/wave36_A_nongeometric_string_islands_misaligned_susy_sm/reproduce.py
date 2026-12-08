"""Deterministic reproduction, mirror sync, and full-custody checker for Wave 36 Track W36-A.

Usage:
  python3 reproduce.py          # Re-run all 4 pillars, Lean 4.36.0 verifier, crosschecker, figures, and mirror sync
  python3 reproduce.py --check  # Verify all outputs, Task-0 custody, quarantine, fonts, SHA256SUMS, and mirror parity
"""

from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

import verdict

LANE_DIR = Path(__file__).resolve().parent
REPO_ROOT = LANE_DIR.parent.parent
ARTIFACTS_DIR = REPO_ROOT / "artifacts" / "wave36-A-nongeometric-string-islands-misaligned-susy-sm-2026-12-07"
SCRATCH_MIRROR = (
    Path.home()
    / ".local"
    / "share"
    / "openresearch"
    / "files"
    / "scratch-db17dab4"
    / "wave36-A-nongeometric-string-islands-misaligned-susy-sm-2026-12-07"
)

TASK0_COMMIT = "b90a47e730fa2b0bbb33bb244aa4aaad17470dd6"
TASK0_FILES = ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py")
TASK0_SHA256 = {
    "design_gate.json": "9e23d150923d4e2c52b392c12d391e22495e33805b0a319176ee9995530288f5",
    "verdict.py": "0c9ee9167d075bad2f45539f5849aaa7992efbaa4bd678dc4db39cd7b7fd4fc6",
    "test_gate.py": "3681471405b90bb83de285f977792bfa5d9671d8e79697ddabcd2ec6ae7c1a10",
    "conftest.py": "6571b806995bbd1ce931bb9b1b035e840736f2a23f89620161ce49d6fc94fd38",
}
BANNED_TOKEN = "".join(["o", "r", "x"])
HOME_LEAK_TOKEN = "".join(["/", "Us", "ers", "/"])


def _cpu_env() -> dict[str, str]:
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["VECLIB_MAXIMUM_THREADS"] = "1"
    env["ELAN_OFFLINE"] = "1"
    elan_bin = str(Path.home() / ".elan" / "bin")
    if elan_bin not in env.get("PATH", ""):
        env["PATH"] = f"{elan_bin}:{env.get('PATH', '')}"
    return env


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _run_pipeline() -> None:
    env = _cpu_env()
    scripts = [
        "pillar4_link1_floor.py",
        "pillar3_dilaton_twoloop_swampland.py",
        "pillar1_partition_functions.py",
        "pillar2_trilemma_and_repairs.py",
        "lean_verify.py",
        "crosscheck_independent.py",
        "make_figures.py",
    ]
    for script in scripts:
        print(f"[reproduce] Running {script} ...")
        subprocess.run([sys.executable, str(LANE_DIR / script)], cwd=REPO_ROOT, env=env, check=True)


def _sync_artifacts_and_scratch() -> None:
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    # Mirror curated artifact files from lane folder into artifacts/
    copy_pairs: list[tuple[Path, str]] = [
        (LANE_DIR / "report.md", "report.md"),
        (LANE_DIR / "decisions.tsv", "decisions.tsv"),
        (LANE_DIR / "handoff.json", "handoff.json"),
        (LANE_DIR / "design_gate.json", "design_gate.json"),
        (LANE_DIR / "lean" / "W36A_Cert.lean", "lean/W36A_Cert.lean"),
    ]
    for p in sorted((LANE_DIR / "results").glob("*.json")):
        copy_pairs.append((p, f"results/{p.name}"))
    for p in sorted((LANE_DIR / "figures").glob("*")):
        if p.is_file() and p.suffix.lower() in (".png", ".pdf"):
            copy_pairs.append((p, f"figures/{p.name}"))

    # Clear stale files in ARTIFACTS_DIR first so parity is exact
    for old in sorted(ARTIFACTS_DIR.rglob("*"), reverse=True):
        if old.is_file():
            old.unlink()
        elif old.is_dir():
            old.rmdir()

    for src, rel in copy_pairs:
        if not src.exists():
            raise FileNotFoundError(f"Missing required artifact source: {src.relative_to(REPO_ROOT)}")
        dst = ARTIFACTS_DIR / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)

    # Generate SHA256SUMS inside ARTIFACTS_DIR (relative paths only, sorted)
    lines = []
    for f in sorted(ARTIFACTS_DIR.rglob("*")):
        if f.is_file() and f.name != "SHA256SUMS":
            rel = f.relative_to(ARTIFACTS_DIR).as_posix()
            lines.append(f"{_sha256(f)}  {rel}")
    (ARTIFACTS_DIR / "SHA256SUMS").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Sync exact 100% copy to scratch mirror
    if SCRATCH_MIRROR.exists():
        shutil.rmtree(SCRATCH_MIRROR)
    shutil.copytree(ARTIFACTS_DIR, SCRATCH_MIRROR)
    print(f"[reproduce] Synced {len(lines) + 1} files (including SHA256SUMS) to artifacts/ and scratch mirror.")


def _check_all() -> None:
    gate = verdict.load_gate()

    # 1. Task-0 custody
    for fname in TASK0_FILES:
        got = _sha256(LANE_DIR / fname)
        assert got == TASK0_SHA256[fname], f"Task-0 SHA-256 mismatch on {fname}"
    diff = subprocess.run(
        ["git", "diff", TASK0_COMMIT, "HEAD", "--"]
        + [f"exploratory/wave36_A_nongeometric_string_islands_misaligned_susy_sm/{f}" for f in TASK0_FILES],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    assert diff.stdout == "", "Task-0 git diff must be 0 bytes"

    # 2. Quarantine check
    for qsha in gate["quarantined_commits_must_not_be_ancestors"]:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", qsha, "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 1, f"Quarantined commit {qsha} returned {proc.returncode}"

    # 3. Verdict & JSON checks
    v_in = verdict.strict_json_loads((LANE_DIR / "results" / "candidates_and_verdict_input.json").read_text(encoding="utf-8"))
    v_out = verdict.strict_json_loads((LANE_DIR / "results" / "verdict.json").read_text(encoding="utf-8"))
    assert verdict.evaluate_verdict(v_in, gate) == v_out

    # 4. Verify SHA256SUMS inside ARTIFACTS_DIR and 100% parity with SCRATCH_MIRROR
    sums_path = ARTIFACTS_DIR / "SHA256SUMS"
    assert sums_path.exists(), "Missing artifacts/SHA256SUMS"
    manifest: dict[str, str] = {}
    for line in sums_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        digest, rel = line.split("  ", 1)
        manifest[rel] = digest
        art_f = ARTIFACTS_DIR / rel
        assert art_f.exists(), f"Missing artifact listed in SHA256SUMS: {rel}"
        assert _sha256(art_f) == digest, f"SHA-256 mismatch on artifacts/{rel}"

    # Verify exact file-set + SHA-256 parity between ARTIFACTS_DIR and SCRATCH_MIRROR
    art_files = sorted(f.relative_to(ARTIFACTS_DIR).as_posix() for f in ARTIFACTS_DIR.rglob("*") if f.is_file())
    scr_files = sorted(f.relative_to(SCRATCH_MIRROR).as_posix() for f in SCRATCH_MIRROR.rglob("*") if f.is_file())
    assert art_files == scr_files, f"Mirror file-set mismatch: art={len(art_files)}, scr={len(scr_files)}"
    for rel in art_files:
        assert _sha256(ARTIFACTS_DIR / rel) == _sha256(SCRATCH_MIRROR / rel), f"Mirror SHA-256 mismatch on {rel}"

    # 5. Hygiene scan (zero home-path leaks, zero banned acronym)
    text_exts = {".py", ".json", ".md", ".lean", ".tsv", ".txt", ".yml", ".yaml", ""}
    for root in (LANE_DIR, ARTIFACTS_DIR):
        for p in root.rglob("*"):
            if not p.is_file() or "__pycache__" in p.parts or p.name.startswith("."):
                continue
            if p.suffix.lower() not in text_exts:
                continue
            txt = p.read_text(encoding="utf-8")
            assert HOME_LEAK_TOKEN not in txt, f"Home-path leak in {p.relative_to(REPO_ROOT)}"
            assert re.search(rf"\b{BANNED_TOKEN}\b", txt, flags=re.IGNORECASE) is None, (
                f"Banned acronym in {p.relative_to(REPO_ROOT)}"
            )

    # 6. Run pytest -W error across both test_gate.py and test_results.py
    subprocess.run(
        [sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"],
        cwd=LANE_DIR,
        env=_cpu_env(),
        check=True,
    )
    print(
        f"[reproduce --check] ALL PASS: verdict={v_out['verdict']}, "
        f"Task-0 4/4 intact (0B diff), 3/3 quarantine exit=1, "
        f"{len(art_files)}/{len(scr_files)} artifact+mirror files 100% SHA-256 identical, pytest -W error clean."
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="W36-A reproduction and full-custody audit.")
    parser.add_argument("--check", action="store_true", help="Run verification checks without recomputing.")
    parser.add_argument("--sync-only", action="store_true", help="Sync artifacts/ and scratch mirror + SHA256SUMS only.")
    args = parser.parse_args()
    if args.check:
        _check_all()
    elif args.sync_only:
        _sync_artifacts_and_scratch()
    else:
        _run_pipeline()
        _sync_artifacts_and_scratch()
        _check_all()


if __name__ == "__main__":
    main()
