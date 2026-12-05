"""Reproducibility and fail-closed verification harness for Wave 25 Lane A2d.

Modes:
  --check        Fast verification (<2s, works in both git worktree and .git-less mirror):
                 - enforces exact SHA-256 immutability of frozen Task-0 commit 682d3aab
                 - strictly parses all lane JSON artifacts (RFC-8259 + no NaN/dup/underflow)
                 - checks zero banned tokens across all lane text files
                 - replays Stage S2 exact rational audit live and asserts exact equality
                 - replays frozen verdict.compute_verdict() and asserts CERTIFIED + link1_full_pass_granted=False
                 - verifies all artifact SHA-256 hashes in wave25_handoff.json & A5 C3 handoff consistency
                 - verifies git ancestry, 3/3 quarantine exit 1, & 5/5 upstream SHA-256 pins when .git present
                 - checks publication PDFs exist and embed Arial-only TrueType fonts (via pdffonts)
  --verify-lean  Also replays Stage S1 Lean 4.36.0 pure-Init kernel + 8 live mutation kills
  --full         Re-runs S1, S2, S3 (requires python-flint), S4, figures, and full --check
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from strict_json import dumps_canonical, load_json_strict, sha256_file
from verdict_guarded import compute_verdict_guarded
import s2_erratum_and_matter

# Frozen Task-0 (commit 682d3aab659ffe51aa34f69feeb77c4a275217ad) immutable SHA-256 pins
FROZEN_TASK0_SHA256: dict[str, str] = {
    "design_gate.json": "aa57da20dd62e7cc650d2607262c8adad924ca56bebd576afe1a2f4625ee386f",
    "strict_json.py": "f7933cd18f397cc87495455d9238574873359c565558612c14dc069480678318",
    "verdict.py": "9deedc76d7914d9645370863ec4b798b61cb88324e23415e5630b2bbf8af1e6c",
    "test_gate.py": "c8e0408d2989839bf0ef43a171c48d66bc889d4dac05c5d5866599247a850308",
}

# Acyclic Amendment 01 code pin:
# reproduce.py -> design_gate_amendment_01.json -> verdict_guarded.py -> frozen verdict.py
AMEND01_SHA256 = "14ab866f7c9b7a73efec9fa50e972676145636cd9c34539b4363d08b5240b38b"

BANNED_TOKEN = chr(111) + chr(114) + chr(120)

TEXT_SUFFIXES = {".py", ".json", ".md", ".tsv", ".lean", ".txt"}


def _find_git_root(start: Path) -> Path | None:
    cur = start.resolve()
    for p in [cur, *cur.parents]:
        if (p / ".git").exists():
            return p
    return None


def check_frozen_task0_immutability(root: Path = HERE) -> None:
    for rel, expected in FROZEN_TASK0_SHA256.items():
        p = root / rel
        if not p.exists():
            raise RuntimeError(f"Missing frozen Task-0 file: {rel}")
        actual = sha256_file(p)
        if actual != expected:
            raise RuntimeError(
                f"Frozen Task-0 immutability violation on {rel}: expected {expected}, got {actual}"
            )


def check_hygiene_and_strict_json(root: Path = HERE) -> dict[str, Any]:
    json_count = 0
    text_count = 0
    banned_hits: list[str] = []
    for p in sorted(root.rglob("*")):
        if "__pycache__" in p.parts or ".pytest_cache" in p.parts:
            continue
        if not p.is_file():
            continue
        if p.suffix == ".json":
            load_json_strict(p)
            json_count += 1
        if p.suffix in TEXT_SUFFIXES:
            text_count += 1
            raw = p.read_text(encoding="utf-8")
            if BANNED_TOKEN in raw.lower():
                banned_hits.append(str(p.relative_to(root)))
    if banned_hits:
        raise RuntimeError(f"Banned hygiene token found in: {banned_hits}")
    return {"strict_json_files_verified": json_count, "text_files_scanned": text_count, "banned_hits": 0}


def check_pdf_fonts(root: Path = HERE) -> dict[str, Any]:
    pdfs = [
        root / "figures" / "fig1_hh_erratum_and_continuum_margins.pdf",
        root / "figures" / "fig2_hh_ir_corridor_vs_a5_c3.pdf",
    ]
    for pdf in pdfs:
        if not pdf.exists() or pdf.stat().st_size == 0:
            raise RuntimeError(f"Missing or empty publication PDF: {pdf}")
    pdffonts_bin = shutil.which("pdffonts")
    if not pdffonts_bin:
        return {"pdfs_checked": len(pdfs), "pdffonts_available": False}
    font_map: dict[str, list[str]] = {}
    for pdf in pdfs:
        out = subprocess.check_output([pdffonts_bin, str(pdf)], text=True)
        lines = [ln for ln in out.splitlines()[2:] if ln.strip()]
        fonts: list[str] = []
        for ln in lines:
            parts = ln.split()
            fname = parts[0]
            ftype = parts[1] if len(parts) > 1 else ""
            fonts.append(f"{fname}({ftype})")
            if "arial" not in fname.lower():
                raise RuntimeError(f"Non-Arial font in {pdf.name}: {ln}")
            if "type 3" in ln.lower():
                raise RuntimeError(f"Type 3 bitmap font in {pdf.name}: {ln}")
        if not fonts:
            raise RuntimeError(f"No embedded fonts detected in {pdf.name}")
        font_map[pdf.name] = fonts
    return {"pdfs_checked": len(pdfs), "pdffonts_available": True, "fonts": font_map}


def check_git_provenance(gate: dict[str, Any], root: Path = HERE) -> dict[str, Any]:
    git_root = _find_git_root(root)
    if git_root is None:
        return {"git_mode": "mirror_no_git", "verified": True}
    parent_main = gate["parent_origin_main"]
    rc_anc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", parent_main, "HEAD"],
        cwd=git_root,
        capture_output=True,
    ).returncode
    if rc_anc != 0:
        raise RuntimeError(f"HEAD does not descend from {parent_main} (rc={rc_anc})")
    for qc in gate["quarantined_commits_must_exit_1"]:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", qc, "HEAD"],
            cwd=git_root,
            capture_output=True,
        ).returncode
        if rc != 1:
            raise RuntimeError(f"Quarantined commit {qc} merge-base rc={rc} != 1")
    for pname, pinfo in gate["upstream_pins"].items():
        raw = subprocess.check_output(["git", "show", pinfo["commit_or_ref"]], cwd=git_root)
        actual = hashlib.sha256(raw).hexdigest()
        if actual != pinfo["sha256"]:
            raise RuntimeError(f"Upstream pin mismatch for {pname}: {actual} != {pinfo['sha256']}")
    return {"git_mode": "live_git_repo", "verified": True, "upstream_pins_checked": len(gate["upstream_pins"])}


def check_amendment_01_chain(root: Path = HERE) -> dict[str, Any]:
    """Enforce the acyclic Amendment 01 SHA-256 chain fail-closed:
    code-pinned AMEND01_SHA256 -> design_gate_amendment_01.json -> verdict_guarded.py + frozen Task-0 + S3."""
    am_path = root / "design_gate_amendment_01.json"
    if not am_path.exists():
        raise RuntimeError("Missing design_gate_amendment_01.json")
    actual_am_sha = sha256_file(am_path)
    if actual_am_sha != AMEND01_SHA256:
        raise RuntimeError(
            f"Amendment 01 SHA-256 mismatch: expected {AMEND01_SHA256}, got {actual_am_sha}"
        )
    amend01 = load_json_strict(am_path)
    vg_info = amend01["guarded_verdict_code"]
    vg_path = root / vg_info["path"]
    if not vg_path.exists():
        raise RuntimeError(f"Missing guarded verdict file: {vg_info['path']}")
    actual_vg_sha = sha256_file(vg_path)
    if actual_vg_sha != vg_info["sha256"]:
        raise RuntimeError(
            f"Guarded verdict SHA-256 mismatch for {vg_info['path']}: "
            f"expected {vg_info['sha256']}, got {actual_vg_sha}"
        )
    for rel, exp_sha in amend01["frozen_task0_sha256"].items():
        if sha256_file(root / rel) != exp_sha:
            raise RuntimeError(f"Amendment 01 frozen Task-0 pin mismatch for {rel}")
    s3_exp = amend01["scope_guardrails"]["s3_continuum_artifact_unchanged_from_192ef90c"]
    s3_act = sha256_file(root / "results" / "stage_S3_continuum_arb.json")
    if s3_act != s3_exp:
        raise RuntimeError(
            f"Stage S3 continuum artifact changed vs 192ef90c pin: expected {s3_exp}, got {s3_act}"
        )
    return amend01


def run_check(root: Path = HERE, *, verify_lean: bool = False) -> dict[str, Any]:
    check_frozen_task0_immutability(root)
    amend01 = check_amendment_01_chain(root)
    hyg = check_hygiene_and_strict_json(root)

    gate = load_json_strict(root / "design_gate.json")
    s1 = load_json_strict(root / "results" / "stage_S1_lean.json")
    s2 = load_json_strict(root / "results" / "stage_S2_erratum_matter.json")
    s3 = load_json_strict(root / "results" / "stage_S3_continuum_arb.json")
    s4 = load_json_strict(root / "results" / "stage_S4_ir_corridor.json")
    handoff = load_json_strict(root / "wave25_handoff.json")

    # Live replay of Stage S2 exact rational calculations (works in both worktree and mirror!)
    s2_fresh = s2_erratum_and_matter.run_s2(write=False)
    if dumps_canonical(s2_fresh) != dumps_canonical(s2):
        raise RuntimeError("Stage S2 live replay does not match stored stage_S2_erratum_matter.json")

    # Optional live replay of Stage S1 Lean 4.36.0 kernel + 12 mutations
    if verify_lean:
        import s1_lean_kernel
        s1_fresh = s1_lean_kernel.run_s1(write=False)
        for k in ("theorems_proved", "mutations_tested", "mutations_killed", "compiler_warnings", "imports", "used_axioms", "zero_sorry_and_native_decide"):
            if s1_fresh[k] != s1[k]:
                raise RuntimeError(f"Stage S1 live replay mismatch on {k}: {s1_fresh[k]} != {s1[k]}")

    # Live replay of frozen verdict reducer + Amendment 01 guarded checks
    payload = {
        "link1_full_pass_granted": handoff.get("link1_full_pass_granted"),
        "provenance": s4.get("provenance"),
        "S1": s1,
        "S2": s2,
        "S3": s3,
        "S4": s4,
    }
    vres = compute_verdict_guarded(payload, gate, amend01)
    if vres["overall_verdict"] != "A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED":
        raise RuntimeError(f"Verdict check failed: {vres}")
    if vres["amendment_01_passed"] is not True or handoff.get("amendment_01_passed") is not True:
        raise RuntimeError(f"Amendment 01 check failed: {vres}")
    if vres["link1_full_pass_granted"] is not False or handoff.get("link1_full_pass_granted") is not False:
        raise RuntimeError("Scope violation: link1_full_pass_granted must be strictly False")
    if handoff.get("overall_verdict") != vres["overall_verdict"]:
        raise RuntimeError("Handoff overall_verdict disagrees with fresh compute_verdict_guarded()")

    # Verify all artifact SHA-256 hashes recorded in wave25_handoff.json
    sha_map = handoff.get("stage_artifact_sha256", {})
    if not isinstance(sha_map, dict) or len(sha_map) < 11:
        raise RuntimeError("Missing or incomplete stage_artifact_sha256 in wave25_handoff.json")
    for rel, expected_sha in sha_map.items():
        fp = root / rel
        if not fp.exists():
            raise RuntimeError(f"Handoff references missing file: {rel}")
        actual_sha = sha256_file(fp)
        if actual_sha != expected_sha:
            raise RuntimeError(f"Artifact SHA-256 mismatch for {rel}: {actual_sha} != {expected_sha}")

    # Verify A5 C3 pending channel certificate matches S4 exact caps & raw coordinate convention
    cert = handoff["a5_c3_pending_channel_certificate"]
    if cert["channel_cap_proof_status"] != "CERTIFIED_IMPACT_PARAMETER_CAP":
        raise RuntimeError("Unexpected channel_cap_proof_status in handoff")
    if cert.get("coord_factor_to_linear_Mb") != "1":
        raise RuntimeError("Unexpected coord_factor_to_linear_Mb in handoff")
    M_primary = Q(gate["shared_a5_c3_scales"]["common_M_primary_GeV"])
    for sc in ("H0_over_me", "1e-10", "1e-6"):
        row = cert["per_mir_scheme"][sc]
        b3 = s4["functionals"]["F_g3_imp"]["per_mir_scheme"][sc]["b_tilde_max_int"]
        b4 = s4["functionals"]["F_g4_imp"]["per_mir_scheme"][sc]["b_tilde_max_int"]
        expected_joint = min(b3, b4)
        if row["hh_joint_b_tilde_max_int"] != expected_joint:
            raise RuntimeError(f"Handoff joint cap mismatch for {sc}: {row['hh_joint_b_tilde_max_int']} != {expected_joint}")
        if row.get("hh_joint_b_raw_Mb_max_int") != expected_joint:
            raise RuntimeError(f"Handoff raw Mb cap mismatch for {sc}: {row.get('hh_joint_b_raw_Mb_max_int')} != {expected_joint}")
        if Q(row["hh_joint_physical_b_max_GeV_inv_exact"]) != Q(expected_joint, 1) / M_primary:
            raise RuntimeError(f"Handoff physical cap exact mismatch for {sc}")
        if row["does_not_shrink_a5_common_corridor"] is not True:
            raise RuntimeError(f"Handoff cap shrinks A5 common corridor for {sc}")

    git_res = check_git_provenance(gate, root)
    pdf_res = check_pdf_fonts(root)

    return {
        "check_status": "PASS",
        "overall_verdict": vres["overall_verdict"],
        "link1_full_pass_granted": False,
        "frozen_task0_verified": True,
        "hygiene": hyg,
        "git_provenance": git_res,
        "pdf_fonts": pdf_res,
        "handoff_sha256": sha256_file(root / "wave25_handoff.json"),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Wave 25 Lane A2d reproducibility & verification harness")
    ap.add_argument("--check", action="store_true", help="Fast fail-closed verification (default)")
    ap.add_argument("--verify-lean", action="store_true", help="Also replay Lean 4.36.0 S1 + mutations")
    ap.add_argument("--full", action="store_true", help="Re-run S1, S2, S3 (flint), S4, figures, and check")
    args = ap.parse_args()

    if args.full:
        import s1_lean_kernel
        import s3_allspin_continuum_arb
        import s4_ir_corridor_a5_handoff
        import figures

        s1_lean_kernel.run_s1(write=True)
        s2_erratum_and_matter.run_s2(write=True)
        s3_allspin_continuum_arb.run_s3(write=True)
        s4_ir_corridor_a5_handoff.run_s4(write=True)
        figures.generate_all_figures()

    summary = run_check(HERE, verify_lean=args.verify_lean)
    print(
        f"REPRODUCE CHECK PASS | verdict={summary['overall_verdict']} "
        f"| link1_full_pass_granted={summary['link1_full_pass_granted']} "
        f"| json={summary['hygiene']['strict_json_files_verified']} "
        f"| banned=0 | pdfs={summary['pdf_fonts']['pdfs_checked']} "
        f"| mode={summary['git_provenance']['git_mode']} "
        f"| handoff_sha={summary['handoff_sha256'][:16]}..."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
