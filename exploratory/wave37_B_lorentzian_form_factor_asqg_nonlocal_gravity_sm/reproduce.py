"""Deterministic end-to-end reproduction, artifact publication, SHA256SUMS, and mirror parity check for Wave 37 Track W37-B.

Usage:
  python3 reproduce.py          # run full pipeline, publish artifacts + scratch mirror, write SHA256SUMS
  python3 reproduce.py --check  # re-run pipeline and verify deterministic SHA-256 parity across track, repo artifacts, and scratch mirror
"""

from __future__ import annotations

import argparse
import hashlib
import os
import pathlib
import shutil
import subprocess
import sys

TRACK_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
ARTIFACT_NAME = "wave37-B-lorentzian-form-factor-asqg-nonlocal-gravity-sm-2026-12-07"
REPO_ARTIFACT_DIR = REPO_ROOT / "artifacts" / ARTIFACT_NAME
SCRATCH_MIRROR_DIR = pathlib.Path.home() / ".local" / "share" / "openresearch" / "files" / "scratch-db17dab4" / ARTIFACT_NAME

PIPELINE_SCRIPTS = [
    "pillar1_lorentzian_asqg_sm48.py",
    "pillar2_nonlocal_idg.py",
    "pillar3_nonlocal_fy_and_cc_vise.py",
    "pillar4_wave25_link1_and_verdict.py",
    "lean_verify.py",
    "crosscheck_independent.py",
    "make_figures.py",
]

# Relative paths (from TRACK_DIR) to publish into artifacts/<ARTIFACT_NAME>/ and mirror identically to scratch
CURATED_ARTIFACTS = [
    "report.md",
    "design_gate.json",
    "w37b_interface.json",
    "results/pillar1_lorentzian_asqg_sm48.json",
    "results/pillar2_nonlocal_idg.json",
    "results/pillar3_nonlocal_fy_and_cc_vise.json",
    "results/pillar4_wave25_link1_and_verdict.json",
    "results/lean_status.json",
    "results/crosscheck_results.json",
    "lean/Wave37BLorentzianFormFactor.lean",
    "figures/fig1_pillar1_asqg_sm48_spectral_and_phase.png",
    "figures/fig1_pillar1_asqg_sm48_spectral_and_phase.pdf",
    "figures/fig2_pillar2_idg_poles_godel_and_dispersion.png",
    "figures/fig2_pillar2_idg_poles_godel_and_dispersion.pdf",
    "figures/fig3_pillar3_nonlocal_fy_and_cc_vise.png",
    "figures/fig3_pillar3_nonlocal_fy_and_cc_vise.pdf",
]


def _sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _run_pipeline() -> None:
    env = os.environ.copy()
    env.update(
        {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
            "PYTHONHASHSEED": "0",
        }
    )
    elan_bin = str(pathlib.Path.home() / ".elan" / "bin")
    if elan_bin not in env.get("PATH", ""):
        env["PATH"] = elan_bin + os.pathsep + env.get("PATH", "")

    for script in PIPELINE_SCRIPTS:
        proc = subprocess.run(
            [sys.executable, str(TRACK_DIR / script)],
            cwd=str(REPO_ROOT),
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"{script} failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
        if proc.stdout.strip():
            print(proc.stdout.strip())


def _publish_and_manifest() -> dict[str, str]:
    # Clean destination directories cleanly to ensure exact file-set parity
    for dst_root in (REPO_ARTIFACT_DIR, SCRATCH_MIRROR_DIR):
        dst_root.mkdir(parents=True, exist_ok=True)
        for existing in list(dst_root.rglob("*")):
            if existing.is_file():
                existing.unlink()

    manifest: dict[str, str] = {}
    for rel in sorted(CURATED_ARTIFACTS):
        src = TRACK_DIR / rel
        if not src.exists():
            raise FileNotFoundError(f"Missing curated artifact source: {rel}")
        digest = _sha256_file(src)
        manifest[rel] = digest
        for dst_root in (REPO_ARTIFACT_DIR, SCRATCH_MIRROR_DIR):
            dst = dst_root / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)

    # Write SHA256SUMS (relative paths only — zero home-path strings!) into both artifact dir and scratch mirror
    lines = [f"{manifest[rel]}  {rel}" for rel in sorted(manifest)]
    sums_text = "\n".join(lines) + "\n"
    for dst_root in (REPO_ARTIFACT_DIR, SCRATCH_MIRROR_DIR):
        (dst_root / "SHA256SUMS").write_text(sums_text, encoding="utf-8")

    # Also write track-local SHA256SUMS
    (TRACK_DIR / "SHA256SUMS").write_text(sums_text, encoding="utf-8")
    return manifest


def _verify_mirror_parity(expected_manifest: dict[str, str]) -> None:
    def list_rel_files(root: pathlib.Path) -> set[str]:
        return {str(p.relative_to(root).as_posix()) for p in root.rglob("*") if p.is_file()}

    repo_files = list_rel_files(REPO_ARTIFACT_DIR)
    scratch_files = list_rel_files(SCRATCH_MIRROR_DIR)
    if repo_files != scratch_files:
        raise RuntimeError(f"Artifact vs scratch file-set mismatch: repo-scratch={repo_files - scratch_files}, scratch-repo={scratch_files - repo_files}")

    for rel in sorted(repo_files):
        h_repo = _sha256_file(REPO_ARTIFACT_DIR / rel)
        h_scratch = _sha256_file(SCRATCH_MIRROR_DIR / rel)
        if h_repo != h_scratch:
            raise RuntimeError(f"SHA-256 mismatch between repo artifact and scratch mirror on {rel}")
        if rel != "SHA256SUMS" and expected_manifest.get(rel) != h_repo:
            raise RuntimeError(f"Manifest SHA-256 mismatch on {rel}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce Wave 37 Track W37-B artifacts and verify parity.")
    parser.add_argument("--check", action="store_true", help="Re-run and assert deterministic JSON/Lean/artifact parity.")
    args = parser.parse_args()

    if args.check and (REPO_ARTIFACT_DIR / "SHA256SUMS").exists():
        # Record pre-run JSON/Lean hashes for determinism check (PDFs may contain matplotlib timestamps)
        pre_json = {
            rel: _sha256_file(REPO_ARTIFACT_DIR / rel)
            for rel in CURATED_ARTIFACTS
            if rel.endswith((".json", ".lean", ".md")) and (REPO_ARTIFACT_DIR / rel).exists()
        }
    else:
        pre_json = {}

    _run_pipeline()
    manifest = _publish_and_manifest()
    _verify_mirror_parity(manifest)

    if args.check and pre_json:
        drifts = []
        for rel, old_h in pre_json.items():
            new_h = manifest[rel]
            if old_h != new_h:
                drifts.append((rel, old_h, new_h))
        if drifts:
            raise RuntimeError(f"Non-deterministic drift detected on --check: {drifts}")
        print(f"Determinism --check PASSED: {len(pre_json)}/{len(pre_json)} deterministic JSON/Lean/MD hashes identical.")

    print(f"Artifact & scratch mirror parity PASSED: {len(manifest) + 1}/{len(manifest) + 1} files (incl. SHA256SUMS) 100% SHA-256 identical.")


if __name__ == "__main__":
    main()
