"""Deterministic end-to-end reproduction and verification runner for Wave 38 Track W38-A.

Usage:
  python3 reproduce.py                      # Recompute all pillars, Lean, crosscheck, figures, artifacts, SHA256SUMS
  python3 reproduce.py --check              # Deterministic replay verification (JSON parity, SHA256SUMS, Task-0 freeze, hygiene)
  python3 reproduce.py --mirror-dir <PATH>  # Also mirror artifacts/ to external scratch directory with 100% SHA-256 parity
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
from typing import Any

TRACK_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
ARTIFACTS_DIR = REPO_ROOT / "artifacts" / "wave38-A-cdt-causal-spinfoam-4d-qg-chiral-sm-2026-12-07"
RESULTS_DIR = TRACK_DIR / "results"
FIGURES_DIR = TRACK_DIR / "figures"
LEAN_DIR = TRACK_DIR / "lean"

TASK0_FROZEN_FILES = (
    "design_gate.json",
    "verdict.py",
    "test_gate.py",
    "conftest.py",
)

TASK0_COMMIT_SHA = "32efbc158925a8331f439044671c441aaf1f5889"
BANNED_TOKEN_RE = re.compile(r"o" + r"r" + r"x", re.IGNORECASE)
HOME_PREFIX = "/Us" + "ers/"


def _sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _verify_strict_json_file(path: pathlib.Path) -> None:
    def _reject_const(token: str) -> Any:
        raise ValueError(f"Non-RFC-8259 JSON token {token!r} in {path.name}")

    json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def _write_sha256sums(root_dir: pathlib.Path) -> dict[str, str]:
    manifest_path = root_dir / "SHA256SUMS"
    entries: dict[str, str] = {}
    files = sorted(
        p
        for p in root_dir.rglob("*")
        if p.is_file()
        and p.name != "SHA256SUMS"
        and "__pycache__" not in p.parts
        and not p.name.endswith(".pyc")
    )
    lines = []
    for fpath in files:
        rel = fpath.relative_to(root_dir).as_posix()
        digest = _sha256_file(fpath)
        entries[rel] = digest
        lines.append(f"{digest}  {rel}")
    manifest_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return entries


def _verify_sha256sums(root_dir: pathlib.Path) -> None:
    manifest_path = root_dir / "SHA256SUMS"
    assert manifest_path.exists(), f"Missing SHA256SUMS in {root_dir}"
    recorded: dict[str, str] = {}
    for line in manifest_path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        digest, rel = line.split("  ", 1)
        recorded[rel] = digest
    actual_files = sorted(
        p.relative_to(root_dir).as_posix()
        for p in root_dir.rglob("*")
        if p.is_file()
        and p.name != "SHA256SUMS"
        and "__pycache__" not in p.parts
        and not p.name.endswith(".pyc")
    )
    assert sorted(recorded.keys()) == actual_files, (
        f"SHA256SUMS file-list mismatch in {root_dir}: "
        f"extra={set(actual_files)-set(recorded)}, missing={set(recorded)-set(actual_files)}"
    )
    for rel, expected in recorded.items():
        actual = _sha256_file(root_dir / rel)
        assert actual == expected, f"SHA-256 mismatch for {rel} in {root_dir}"


def sync_artifacts_dir() -> None:
    """Populate repo artifacts/ directory cleanly from exploratory track outputs."""
    if ARTIFACTS_DIR.exists():
        shutil.rmtree(ARTIFACTS_DIR)
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)

    # Copy top-level deliverable files
    for fname in ("design_gate.json", "verdict.py", "w38a_interface.json", "report.md"):
        src = TRACK_DIR / fname
        if src.exists():
            shutil.copy2(src, ARTIFACTS_DIR / fname)

    # Copy results/, figures/, lean/
    shutil.copytree(RESULTS_DIR, ARTIFACTS_DIR / "results")
    shutil.copytree(FIGURES_DIR, ARTIFACTS_DIR / "figures")
    shutil.copytree(LEAN_DIR, ARTIFACTS_DIR / "lean")

    _write_sha256sums(ARTIFACTS_DIR)


def sync_and_verify_mirror(mirror_dir: pathlib.Path) -> dict[str, Any]:
    """Mirror artifacts/ to external scratch directory and certify 100% SHA-256 parity."""
    if mirror_dir.exists():
        shutil.rmtree(mirror_dir)
    shutil.copytree(ARTIFACTS_DIR, mirror_dir)

    art_files = sorted(p.relative_to(ARTIFACTS_DIR).as_posix() for p in ARTIFACTS_DIR.rglob("*") if p.is_file())
    mir_files = sorted(p.relative_to(mirror_dir).as_posix() for p in mirror_dir.rglob("*") if p.is_file())
    assert art_files == mir_files, "Artifact vs scratch mirror file list mismatch"

    mismatches = []
    for rel in art_files:
        h_art = _sha256_file(ARTIFACTS_DIR / rel)
        h_mir = _sha256_file(mirror_dir / rel)
        if h_art != h_mir:
            mismatches.append(rel)
    assert not mismatches, f"Mirror SHA-256 mismatches: {mismatches}"
    return {"file_count": len(art_files), "parity_100_percent": True}


def audit_text_hygiene() -> None:
    """Verify zero home-path leaks, zero banned runner tokens, and strict RFC-8259 JSON."""
    text_exts = {".py", ".json", ".md", ".lean", ".txt", ".tsv"}
    for root in (TRACK_DIR, ARTIFACTS_DIR):
        if not root.exists():
            continue
        for fpath in sorted(root.rglob("*")):
            if not fpath.is_file() or "__pycache__" in fpath.parts:
                continue
            if fpath.suffix in text_exts or fpath.name == "SHA256SUMS":
                text = fpath.read_text(encoding="utf-8")
                assert HOME_PREFIX not in text, f"Home path leak in {fpath.relative_to(REPO_ROOT)}"
                assert not BANNED_TOKEN_RE.search(text), f"Banned token in {fpath.relative_to(REPO_ROOT)}"
                if fpath.suffix == ".json":
                    _verify_strict_json_file(fpath)


def audit_task0_freeze() -> None:
    """Verify 0-byte git diff on the 4 frozen Task-0 files since Task-0 commit."""
    rel_paths = [f"exploratory/wave38_A_cdt_causal_spinfoam_4d_qg_chiral_sm/{f}" for f in TASK0_FROZEN_FILES]
    proc = subprocess.run(
        ["git", "diff", TASK0_COMMIT_SHA, "--", *rel_paths],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    assert proc.stdout == "", f"Task-0 frozen files modified since {TASK0_COMMIT_SHA}:\n{proc.stdout}"


def run_pipeline(check_mode: bool = False, mirror_dir: pathlib.Path | None = None) -> dict[str, Any]:
    if str(TRACK_DIR) not in sys.path:
        sys.path.insert(0, str(TRACK_DIR))

    import crosscheck_independent as xc_mod
    import lean_verify as lean_mod
    import make_figures as fig_mod
    import pillar1_cdt_4d_qg_sm48 as p1_mod
    import pillar2_causal_lorentzian_spinfoam as p2_mod
    import pillar3_w35c2_uv_host_gate as p3_mod
    import pillar4_wave25_link1_and_verdict as p4_mod

    if check_mode:
        # Capture existing deterministic JSON payloads before re-computation
        json_targets = (
            RESULTS_DIR / "p1_cdt_results.json",
            RESULTS_DIR / "p2_spinfoam_results.json",
            RESULTS_DIR / "p3_w35c2_host_gate.json",
            RESULTS_DIR / "p4_wave25_link1_and_verdict.json",
            RESULTS_DIR / "crosscheck_independent.json",
            RESULTS_DIR / "lean_verification.json",
            RESULTS_DIR / "figure_audit.json",
            TRACK_DIR / "w38a_interface.json",
        )
        before = {p.name: p.read_text(encoding="utf-8") for p in json_targets}

        p1 = p1_mod.run_pillar1(write_output=True)
        p2 = p2_mod.run_pillar2(write_output=True)
        p3 = p3_mod.run_pillar3(p1=p1, p2=p2, write_output=True)
        p4 = p4_mod.run_pillar4_and_verdict(p1=p1, p2=p2, p3=p3, write_output=True)
        lean_res = lean_mod.verify_lean_certificate(write_output=True)
        xc_res = xc_mod.run_independent_crosscheck(write_output=True)

        # Verify byte-for-byte determinism across all JSON outputs
        for p in json_targets:
            if p.name == "figure_audit.json":
                # Re-run pdffonts on existing PDFs without changing PDF timestamps
                pdf_paths = [
                    FIGURES_DIR / "fig1_cdt_minisuperspace_spectral_uv.pdf",
                    FIGURES_DIR / "fig2_spinfoam_toller_flatness_refinement.pdf",
                    FIGURES_DIR / "fig3_w35c2_discrete_qg_scorecard_and_scales.pdf",
                ]
                fa = fig_mod.audit_pdf_fonts(pdf_paths)
                assert fa["all_pdfs_arial_only_embedded"]
                continue
            after = p.read_text(encoding="utf-8")
            assert after == before[p.name], f"Non-deterministic JSON replay detected in {p.name}"

        _verify_sha256sums(TRACK_DIR)
        _verify_sha256sums(ARTIFACTS_DIR)
        audit_task0_freeze()
        audit_text_hygiene()

        mirror_status = None
        if mirror_dir is not None:
            art_files = sorted(p.relative_to(ARTIFACTS_DIR).as_posix() for p in ARTIFACTS_DIR.rglob("*") if p.is_file())
            mir_files = sorted(p.relative_to(mirror_dir).as_posix() for p in mirror_dir.rglob("*") if p.is_file())
            assert art_files == mir_files, "Mirror file-list mismatch in --check mode"
            for rel in art_files:
                assert _sha256_file(ARTIFACTS_DIR / rel) == _sha256_file(mirror_dir / rel), f"Mirror hash mismatch: {rel}"
            mirror_status = {"file_count": len(art_files), "parity_100_percent": True}

        return {
            "mode": "check",
            "deterministic_json_replay": True,
            "sha256sums_verified": True,
            "task0_freeze_0_byte_diff": True,
            "hygiene_verified": True,
            "verdict": p4["verdict_output"]["verdict"],
            "lean_theorems": lean_res["theorem_count"],
            "lean_mutations_rejected": f"{lean_res['mutations_rejected']}/{lean_res['mutations_total']}",
            "crosscheck_passed": xc_res["all_independent_checks_passed"],
            "mirror_status": mirror_status,
        }

    # Full build mode
    p1 = p1_mod.run_pillar1(write_output=True)
    p2 = p2_mod.run_pillar2(write_output=True)
    p3 = p3_mod.run_pillar3(p1=p1, p2=p2, write_output=True)
    p4 = p4_mod.run_pillar4_and_verdict(p1=p1, p2=p2, p3=p3, write_output=True)
    lean_res = lean_mod.verify_lean_certificate(write_output=True)
    xc_res = xc_mod.run_independent_crosscheck(write_output=True)
    fig_res = fig_mod.build_all_figures()

    _write_sha256sums(TRACK_DIR)
    sync_artifacts_dir()
    audit_task0_freeze()
    audit_text_hygiene()

    mirror_status = None
    if mirror_dir is not None:
        mirror_status = sync_and_verify_mirror(mirror_dir)

    return {
        "mode": "build",
        "verdict": p4["verdict_output"]["verdict"],
        "lean_theorems": lean_res["theorem_count"],
        "lean_mutations_rejected": f"{lean_res['mutations_rejected']}/{lean_res['mutations_total']}",
        "crosscheck_passed": xc_res["all_independent_checks_passed"],
        "figures_arial_only": fig_res["pdffonts_audit"]["all_pdfs_arial_only_embedded"],
        "mirror_status": mirror_status,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 38 Track W38-A deterministic reproduction runner.")
    parser.add_argument("--check", action="store_true", help="Verify deterministic replay and manifests.")
    parser.add_argument(
        "--mirror-dir",
        type=str,
        default=os.environ.get("W38A_SCRATCH_MIRROR", ""),
        help="Optional scratch mirror path for 100% SHA-256 parity sync/verification.",
    )
    args = parser.parse_args()
    mirror = pathlib.Path(args.mirror_dir) if args.mirror_dir else None
    summary = run_pipeline(check_mode=args.check, mirror_dir=mirror)
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
