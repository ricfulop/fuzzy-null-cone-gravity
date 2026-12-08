"""Deterministic master replay & check harness for Wave 31 Track W31-AB."""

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
REPO_ROOT = TRACK_DIR.parent.parent
RESULTS_DIR = TRACK_DIR / "results"
FIG_DIR = TRACK_DIR / "figures"
ARTIFACTS_DIR = (
    REPO_ROOT / "artifacts" / "wave31-AB-cross-axis-sequestered-4d-toe-synthesis-2026-12-06"
)

TASK0_COMMIT = "4e9cf3b49934234e939acb40a891110754547cd1"
TASK0_SHA256 = {
    "design_gate.json": "7bc1f092176da7e72b9c37381b880e72ccfcf000b4ae1f34a2e8415605157de8",
    "verdict.py": "e9bac3345ddf94fc544b5ff2c96a9ccaa00b2def5bbd825cad751d6ff828b011",
    "test_gate.py": "cb04fc9d0c7ebf7ae327c5fda92d9c9bb4cc60c157cdfc2d66b200f74ea43333",
    "conftest.py": "99f49941a90bf5941815a6c676338189f858d4b3afc4d7c783b2c831fa597ac5",
}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_task0_freeze() -> None:
    rel_paths = [str((TRACK_DIR / f).relative_to(REPO_ROOT)) for f in TASK0_SHA256]
    diff_proc = subprocess.run(
        ["git", "diff", "--exit-code", TASK0_COMMIT, "--", *rel_paths],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
    )
    if diff_proc.returncode != 0:
        raise AssertionError(f"Task-0 frozen files drifted from {TASK0_COMMIT}:\n{diff_proc.stdout}")
    for fname, expected in TASK0_SHA256.items():
        actual = _sha256(TRACK_DIR / fname)
        if actual != expected:
            raise AssertionError(f"Task-0 SHA-256 mismatch on {fname}: {actual} != {expected}")


def verify_hygiene() -> None:
    banned = chr(111) + chr(114) + chr(120)
    exts = {".py", ".json", ".lean", ".md", ".txt"}
    for root in (TRACK_DIR, ARTIFACTS_DIR):
        if not root.exists():
            continue
        for p in sorted(root.rglob("*")):
            if p.is_file() and p.suffix.lower() in exts:
                raw = p.read_text(encoding="utf-8", errors="ignore")
                if banned in raw.lower():
                    raise AssertionError(f"Banned 3-letter token detected in {p}")
                if p.suffix.lower() == ".json":
                    # Strict RFC-8259 check (reject NaN/Infinity)
                    obj = json.loads(raw)
                    json.dumps(obj, allow_nan=False)


def sync_artifacts_bundle() -> list[str]:
    """Copy canonical artifact bundle into repo artifacts/ directory."""
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    (ARTIFACTS_DIR / "results").mkdir(parents=True, exist_ok=True)
    (ARTIFACTS_DIR / "figures").mkdir(parents=True, exist_ok=True)
    (ARTIFACTS_DIR / "lean").mkdir(parents=True, exist_ok=True)

    copied: list[str] = []
    copy_pairs = [
        (TRACK_DIR / "report.md", ARTIFACTS_DIR / "report.md"),
        (TRACK_DIR / "wave31_ab_handoff.json", ARTIFACTS_DIR / "wave31_ab_handoff.json"),
        (TRACK_DIR / "constraint_bank_w31ab.json", ARTIFACTS_DIR / "constraint_bank_w31ab.json"),
        (TRACK_DIR / "design_gate.json", ARTIFACTS_DIR / "design_gate.json"),
        (TRACK_DIR / "lean" / "Wave31ABCrossAxis.lean", ARTIFACTS_DIR / "lean" / "Wave31ABCrossAxis.lean"),
    ]
    for src, dst in copy_pairs:
        if src.is_file():
            shutil.copy2(src, dst)
            copied.append(str(dst.relative_to(ARTIFACTS_DIR)))

    for p in sorted(RESULTS_DIR.glob("*.json")):
        shutil.copy2(p, ARTIFACTS_DIR / "results" / p.name)
        copied.append(f"results/{p.name}")

    for p in sorted(FIG_DIR.glob("*")):
        if p.is_file() and p.suffix.lower() in {".png", ".pdf"}:
            shutil.copy2(p, ARTIFACTS_DIR / "figures" / p.name)
            copied.append(f"figures/{p.name}")

    return sorted(copied)


def verify_artifacts_parity() -> None:
    check_files = [
        "report.md",
        "wave31_ab_handoff.json",
        "constraint_bank_w31ab.json",
        "design_gate.json",
        "lean/Wave31ABCrossAxis.lean",
    ]
    for p in sorted(RESULTS_DIR.glob("*.json")):
        check_files.append(f"results/{p.name}")
    for p in sorted(FIG_DIR.glob("*")):
        if p.is_file() and p.suffix.lower() in {".png", ".pdf"}:
            check_files.append(f"figures/{p.name}")

    for rel in check_files:
        src = TRACK_DIR / rel
        dst = ARTIFACTS_DIR / rel
        if not src.is_file():
            raise AssertionError(f"Missing track file: {src}")
        if not dst.is_file():
            raise AssertionError(f"Missing artifact file: {dst}")
        if _sha256(src) != _sha256(dst):
            raise AssertionError(f"Artifact SHA-256 mismatch for {rel}")


def run_all(check_mode: bool = False) -> dict[str, Any]:
    sys.path.insert(0, str(TRACK_DIR))
    import crosscheck_independent
    import lean_verify
    import make_figures
    import pillar1_sequestered_z3_milp
    import pillar2_unimodular_as_3loop_sm
    import pillar3_link1_curvature_audit
    import pillar4_decision_matrix

    verify_task0_freeze()

    # In --check mode, snapshot existing JSON results before deterministic replay
    json_targets = [
        RESULTS_DIR / "pillar1_z3_milp_ablation.json",
        RESULTS_DIR / "pillar2_unimodular_as_3loop_sm.json",
        RESULTS_DIR / "pillar3_link1_curvature_audit.json",
        RESULTS_DIR / "v1a_independent_crosscheck.json",
        RESULTS_DIR / "v1b_lean_status.json",
        RESULTS_DIR / "figures_meta.json",
        RESULTS_DIR / "pillar4_decision_matrix.json",
        TRACK_DIR / "wave31_ab_handoff.json",
    ]
    before_hashes = {}
    if check_mode:
        for p in json_targets:
            if not p.is_file():
                raise AssertionError(f"--check requires existing output {p}")
            before_hashes[p] = _sha256(p)

    pillar1_sequestered_z3_milp.run_pillar1()
    pillar2_unimodular_as_3loop_sm.run_pillar2()
    pillar3_link1_curvature_audit.run_pillar3()
    crosscheck_independent.run_crosscheck()
    lean_verify.run_lean_verify()
    fig_meta = make_figures.run_figures()
    p4 = pillar4_decision_matrix.run_pillar4(figures_meta=fig_meta)

    if check_mode:
        for p, expected_hash in before_hashes.items():
            actual_hash = _sha256(p)
            if actual_hash != expected_hash:
                raise AssertionError(f"Non-deterministic JSON replay mismatch on {p.name}")
        verify_artifacts_parity()
    else:
        sync_artifacts_bundle()

    verify_hygiene()
    verify_task0_freeze()

    if p4["frozen_verdict"] != "SCOPED_OBSTRUCTION_CROSS_AXIS_AB":
        raise AssertionError(
            f"Unexpected verdict {p4['frozen_verdict']}: {p4['verdict_evaluation']['reasons']}"
        )
    return p4


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 31 Track W31-AB master replay harness")
    parser.add_argument("--check", action="store_true", help="Verify deterministic replay, parity, and freeze")
    args = parser.parse_args()
    p4 = run_all(check_mode=args.check)
    mode_lbl = "CHECK" if args.check else "BUILD"
    print(
        f"reproduce.py [{mode_lbl}] PASS | verdict={p4['frozen_verdict']} | "
        f"rows={p4['row_counts']} | task0_frozen={p4['task0_frozen_parity_verified']}"
    )


if __name__ == "__main__":
    main()
