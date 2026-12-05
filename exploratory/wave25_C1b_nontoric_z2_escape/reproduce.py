"""Deterministic reproduction, custody audit, and handoff verifier for Wave 25 C1b-NonToric-Z2-Escape.

Works identically in the git worktree and in any .git-less mirror (zero git calls required).
Modes:
  --check     Fast (<2s) zero-write audit: D00/D01/D04 custody, live zero-import crosscheck,
              live Amendment-02 verdict reduction, strict every-leaf handoff match, pdffonts Arial check,
              and lane-wide hygiene scan.
  --build-g6  Build results/g6_packaging_status.json and wave25_handoff.json with live every-leaf
              handoff tamper self-check, then run --check.
  --full      Regenerate G1, G2-G4, G5 (Lean 4.36.0), figures, G6, and wave25_handoff.json, then run --check.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
from pathlib import Path
import sys
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import crosscheck_zero_import as xc
import make_figures as mf
import verdict as v0
import verdict_guarded_v2 as vg2

# Acyclically code-pinned D04 frozen files & deterministic G1-G5 / figure SHAs (catches coherent raw+handoff tamper)
PINNED_D04_AND_ARTIFACT_SHAS: dict[str, str] = {
    "design_gate_amendment_02.json": "385fac85f456f78ea4b0cced6dabbafc6377fb935d27b62b5db641b9171fb131",
    "verdict_guarded_v2.py": "c83f5cbe66b0da7c8d6cd910c71abc47a0c6af788cca79641c33ee022f3fdf8f",
    "test_amendment_02.py": "1c807b8cb6b40ffe685fcfa4142e9273bfccd5486831e0addaaa3c96a66d2c3a",
    "lean/Wave25C1bCert.lean": "0fb568056e5d1b1797f886aba6fb1904edf86aa76d0e9b8d0238fa193c9dbe5a",
    "results/g1_universal_tau41.json": "5163cd374f92b40f8406a0565bc7e8685ecf45a846c3c70c8f0c4eecb9933077",
    "results/g2_base_family.json": "fee6e3d258728020d37b62885fda5bb521615a5ac4d6c32509f0803156956675",
    "results/g3_fourfold_flux_rank.json": "ab8e1436d343d5613fd6a1aa318ec18011da72d62a0117aebf2c00858a679dce",
    "results/g3_rank2_universal_obstruction.json": "ed9693e795483504b28fa3af0cbf7bcb9d2118a2fc62f1a7cdf1eacb1fe46a9e",
    "results/g4_quantization_tadpole.json": "143f1312f82bf74cc2f80cb44cf62a0e71aadf0d8bc9e57f0c7864ccfa836350",
    "results/g4_dp2_dp8_quantization_obstruction.json": "c955ea707cd194180223f0f5268f1e646434504ba0955b30d799cf7e62afd928",
    "results/g5_lean_status.json": "3b630c66323f136b159c9bd3e4cbb77e402035b3b25e70977883a7c108b4eee6",
    "figures/c1b_nontoric_z2_escape_summary.png": "80f5d70dc73418f24a7f0c6af4535206fc7b63ea1661edf13cbafe55c043cb60",
    "figures/c1b_nontoric_z2_escape_summary.pdf": "fd9b0773410b9628980cf9085773c36b96576b0ee1803464d6c96209468e3e7a",
}

BANNED_TOKEN_BYTES: bytes = (chr(111) + chr(114) + chr(120)).encode("ascii")


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, obj: Any) -> str:
    raw = (json.dumps(obj, indent=2, allow_nan=False) + "\n").encode("utf-8")
    path.write_bytes(raw)
    return hashlib.sha256(raw).hexdigest()


def check_hygiene(lane_dir: Path) -> list[str]:
    """Verify zero banned tokens and zero illegal control bytes across all text artifacts."""
    errors: list[str] = []
    for p in sorted(lane_dir.rglob("*")):
        if p.is_dir() or "__pycache__" in p.parts or ".pytest_cache" in p.parts:
            continue
        if p.suffix.lower() in (".png", ".pdf"):
            continue
        raw = p.read_bytes()
        rel = p.relative_to(lane_dir).as_posix()
        if BANNED_TOKEN_BYTES in raw.lower():
            errors.append(f"Banned token found in {rel}")
        bad_ctrl = [b for b in raw if (b < 32 and b not in (9, 10)) or b == 127]
        if bad_ctrl:
            errors.append(f"Illegal control byte(s) {bad_ctrl[:3]} found in {rel}")
    return errors


def _enumerate_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[Any, ...]]:
    if isinstance(obj, dict):
        out: list[tuple[Any, ...]] = []
        for k in sorted(obj.keys()):
            out.extend(_enumerate_leaf_paths(obj[k], prefix + (k,)))
        return out
    if isinstance(obj, list):
        out = []
        for idx, item in enumerate(obj):
            out.extend(_enumerate_leaf_paths(item, prefix + (idx,)))
        return out
    return [prefix]


def _mutate_leaf_at(obj: Any, path: tuple[Any, ...]) -> Any:
    mut = copy.deepcopy(obj)
    cur = mut
    for step in path[:-1]:
        cur = cur[step]
    last = path[-1]
    val = cur[last]
    if type(val) is bool:
        cur[last] = not val
    elif type(val) is int:
        cur[last] = val + 1
    elif type(val) is float:
        cur[last] = val + 1.0
    elif type(val) is str:
        cur[last] = (val[:-1] + ("0" if val[-1] != "0" else "1")) if val else "X"
    elif val is None:
        cur[last] = "tampered"
    else:
        cur[last] = "tampered"
    return mut


def build_canonical_handoff(
    lane_dir: Path,
    g6_doc: dict[str, Any],
    g6_sha: str,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Derive canonical wave25_handoff.json strictly from live Amendment-02 verdict evaluation."""
    manifest: dict[str, str] = {}
    for rel in vg2.RAW_RESULT_KEYS:
        if rel == "results/g6_packaging_status.json":
            manifest[rel] = g6_sha
        else:
            manifest[rel] = _sha256_file(lane_dir / rel)

    verdict_res = vg2.evaluate_from_result_files_v2(manifest, lane_dir, gate_dir=lane_dir)
    if not verdict_res.get("gate_ok") or verdict_res.get("overall_verdict") == "GATE_ERROR":
        raise RuntimeError(f"Amendment-02 verdict evaluation failed: {verdict_res.get('errors')}")

    amend2 = v0.strict_load_file(lane_dir / "design_gate_amendment_02.json")
    g3 = v0.strict_load_file(lane_dir / "results" / "g3_fourfold_flux_rank.json")
    g4 = v0.strict_load_file(lane_dir / "results" / "g4_quantization_tadpole.json")
    g5 = v0.strict_load_file(lane_dir / "results" / "g5_lean_status.json")

    handoff: dict[str, Any] = {
        "schema_version": 1,
        "lane_id": "C1b-NonToric-Z2-Escape",
        "date_utc": "2026-12-05",
        "control_classification": "physical",
        "overall_verdict": verdict_res["overall_verdict"],
        "gate_ok": verdict_res["gate_ok"],
        "probe_grades": verdict_res["derived_summary"]["probe_grades"],
        "derived_summary": verdict_res["derived_summary"],
        "frozen_custody_commits": {
            "D00": amend2["frozen_d00_commit"],
            "D01": amend2["frozen_d01_commit"],
            "D04": "55d77bbdfb2c6fe289323ac6272b4d6b790330ad",
        },
        "frozen_d00_d01_file_sha256": dict(amend2["frozen_d00_d01_file_sha256"]),
        "d04_and_artifact_sha256": dict(PINNED_D04_AND_ARTIFACT_SHAS),
        "raw_results_manifest_sha256": manifest,
        "headline_metrics": {
            "bases_audited_count": 8,
            "distinct_picard_ranks": [3, 4, 5],
            "distinct_img_ranks_on_S": [2, 3, 4],
            "bases_clearing_divisorial_fixed_component": ["B4_BlGamma23_Blp_P1P2_dP2"],
            "bases_clearing_quarter_shift_integral_chi_over_24": ["B7_BlL4_BlL3_B0_dP4_FlatOptB"],
            "symbolic_flat_vertical_flux_rank_bound": 2,
            "symbolic_nonflat_vertical_flux_rank_bound": 3,
            "exhaustive_dp2_dp8_clean_splits_audited": g4["exhaustive_dp2_dp8_clean_splits_audited"],
            "exhaustive_dp2_dp8_half_int_survivors": g4["exhaustive_dp2_dp8_half_int_survivors"],
            "lean_version": g5["lean_version"],
            "lean_theorem_count": g5["theorem_count"],
            "lean_axiom_free_theorem_count": g5["axiom_free_theorem_count"],
            "lean_live_mutations_killed": g5["live_mutations_killed"],
            "b0_chi_Y4": "3294",
            "b0_G4_squared_algebraic": "2340/1123",
            "b0_n_D3_without_hypercharge": "611847/4492",
            "b7_chi_over_24": "91",
            "b7_G4_squared_algebraic": "360/77",
            "b7_n_D3_without_hypercharge": "6827/77",
            "c2_sq_mod_8_b0_to_b6": 2,
            "c2_sq_mod_8_b7": 0,
            "bases_with_rank_ge_3_vertical_flux": sum(
                1 for r in g3["fourfold_bases"] if r["allowed_vertical_flux_rank"] >= 3
            ),
        },
        "open_scope_limits": [
            "Mixed horizontal+vertical integral classes in H^4(Y4, Z) (e.g. non-empty p-local Nikulin cosets -47/1123 on B0-B4, -359/811 on B5, -172/499 on B6, +1/11 on B7) remain strictly OPEN.",
            "Dim-5 proton decay (QQQL/udue) is NOT protected by matter-parity Z_2 (Erratum 25).",
            "Moduli stabilization, Link 3 full pass, Link 4 Gate 5, and C3 Yukawa rank-3 remain strictly OPEN and unclaimed.",
        ],
    }
    return handoff, verdict_res


def verify_handoff_strict(candidate: Any, canonical: dict[str, Any]) -> tuple[bool, str]:
    """Fail-closed exact structural & value comparison of wave25_handoff.json against canonical rebuild."""
    if not isinstance(candidate, dict):
        return False, "handoff must be JSON object"
    if candidate != canonical:
        # Locate first mismatch for diagnostics
        c_keys = set(candidate.keys())
        e_keys = set(canonical.keys())
        if c_keys != e_keys:
            return False, f"top-level key mismatch: missing={sorted(e_keys - c_keys)}, extra={sorted(c_keys - e_keys)}"
        for k in sorted(canonical.keys()):
            if candidate[k] != canonical[k]:
                return False, f"handoff leaf mismatch under key {k!r}"
        return False, "handoff differs from canonical rebuild"
    return True, "OK"


def run_every_leaf_handoff_tamper_audit(canonical: dict[str, Any]) -> tuple[int, int]:
    """Mutate EVERY single leaf of canonical wave25_handoff.json and verify 100% rejection."""
    leaves = _enumerate_leaf_paths(canonical)
    rejected = 0
    for path in leaves:
        mutated = _mutate_leaf_at(canonical, path)
        ok, _ = verify_handoff_strict(mutated, canonical)
        if not ok:
            rejected += 1
    return len(leaves), rejected


def build_g6_and_handoff(lane_dir: Path | None = None) -> dict[str, Any]:
    """Generate results/g6_packaging_status.json and wave25_handoff.json with live self-verification."""
    ldir = lane_dir if lane_dir is not None else LANE_DIR
    xcheck = xc.run_crosscheck(ldir)
    pdf_path = ldir / "figures" / "c1b_nontoric_z2_escape_summary.pdf"
    png_path = ldir / "figures" / "c1b_nontoric_z2_escape_summary.png"
    arial_ok, pdf_fonts = mf.verify_pdf_arial_only(pdf_path)
    if not arial_ok:
        raise AssertionError(f"PDF font check failed: {pdf_fonts}")

    # Two-pass fixed point so every_leaf_handoff_tamper_pass & leaf count are live-measured on the final handoff!
    g6_path = ldir / "results" / "g6_packaging_status.json"

    def _make_g6(leaf_count: int, leaf_rejected: int) -> dict[str, Any]:
        return {
            "schema_version": 1,
            "probe_id": "G6_zero_import_crosscheck_figure_and_packaging",
            "control_classification": "physical",
            "zero_import_crosscheck_pass": bool(xcheck["zero_import_crosscheck_pass"]),
            "crosscheck_summary": xcheck,
            "figure_png_path": "figures/c1b_nontoric_z2_escape_summary.png",
            "figure_png_sha256": _sha256_file(png_path),
            "figure_pdf_path": "figures/c1b_nontoric_z2_escape_summary.pdf",
            "figure_pdf_sha256": _sha256_file(pdf_path),
            "figure_arial_only_pass": bool(arial_ok),
            "figure_pdf_fonts": pdf_fonts,
            "every_leaf_handoff_tamper_pass": (leaf_count > 0 and leaf_rejected == leaf_count),
            "handoff_leaves_tested": leaf_count,
            "handoff_leaves_rejected": leaf_rejected,
            "remote_spend_usd": 0,
            "tracked_runs_count": 0,
            "link3_full_pass_claimed": False,
            "link4_gate5_claimed": False,
            "dim5_proton_decay_protected_by_z2": False,
            "moduli_stabilization_claimed": False,
            "c3_yukawa_rank3_claimed": False,
        }

    # Pass 1: provisional write to measure exact leaf count of canonical handoff
    g6_p1 = _make_g6(1, 1)
    g6_sha_p1 = _write_json(g6_path, g6_p1)
    handoff_p1, _ = build_canonical_handoff(ldir, g6_p1, g6_sha_p1)
    n_leaves, n_rej = run_every_leaf_handoff_tamper_audit(handoff_p1)
    assert n_leaves > 50 and n_rej == n_leaves

    # Pass 2: final write with exact live-measured leaf count and re-verify fixed point
    g6_final = _make_g6(n_leaves, n_rej)
    g6_sha_final = _write_json(g6_path, g6_final)
    handoff_final, verdict_res = build_canonical_handoff(ldir, g6_final, g6_sha_final)
    n_leaves2, n_rej2 = run_every_leaf_handoff_tamper_audit(handoff_final)
    assert n_leaves2 == n_leaves and n_rej2 == n_leaves2
    handoff_sha = _write_json(ldir / "wave25_handoff.json", handoff_final)

    return {
        "g6_sha256": g6_sha_final,
        "handoff_sha256": handoff_sha,
        "overall_verdict": verdict_res["overall_verdict"],
        "handoff_leaves_tested": n_leaves2,
        "handoff_leaves_rejected": n_rej2,
    }


def check_all(lane_dir: Path | None = None) -> dict[str, Any]:
    """Fast (<2s) zero-write complete custody + live recomputation + handoff + hygiene audit."""
    ldir = lane_dir if lane_dir is not None else LANE_DIR

    # 1. Verify all 6 frozen D00 + D01 files
    _, _, _, d00_errs = vg2.verify_frozen_d00_d01_custody(ldir)
    if d00_errs:
        raise AssertionError(f"Frozen D00/D01 custody failed: {d00_errs}")

    # 2. Verify all code-pinned D04 & deterministic G1-G5 / figure SHAs (blocks coherent raw+handoff tamper)
    for rel, exp_sha in PINNED_D04_AND_ARTIFACT_SHAS.items():
        p = ldir / rel
        if not p.is_file():
            raise FileNotFoundError(f"Missing pinned D04/artifact file: {rel}")
        actual = _sha256_file(p)
        if actual != exp_sha:
            raise AssertionError(f"Pinned SHA mismatch on {rel}: expected {exp_sha}, got {actual}")

    # 3. Live independent zero-import crosscheck (recomputes 12 pins, 8 bases, 1,400 splits, Lean status)
    xcheck = xc.run_crosscheck(ldir)
    assert xcheck["zero_import_crosscheck_pass"] is True

    # 4. Live pdffonts Arial-only verification
    arial_ok, pdf_fonts = mf.verify_pdf_arial_only(ldir / "figures" / "c1b_nontoric_z2_escape_summary.pdf")
    if not arial_ok:
        raise AssertionError(f"PDF font verification failed: {pdf_fonts}")

    # 5. Live Amendment-02 verdict reduction & strict canonical handoff comparison
    g6_path = ldir / "results" / "g6_packaging_status.json"
    g6_doc = v0.strict_load_file(g6_path)
    g6_sha = _sha256_file(g6_path)
    # Cross-check live G6 fields against freshly recomputed crosscheck, figure SHAs, fonts, and leaf count
    png_sha = _sha256_file(ldir / "figures" / "c1b_nontoric_z2_escape_summary.png")
    pdf_sha = _sha256_file(ldir / "figures" / "c1b_nontoric_z2_escape_summary.pdf")
    if g6_doc.get("crosscheck_summary") != xcheck:
        raise AssertionError("g6_packaging_status.json crosscheck_summary disagrees with live zero-import crosscheck")
    if g6_doc.get("figure_png_sha256") != png_sha or g6_doc.get("figure_pdf_sha256") != pdf_sha:
        raise AssertionError("g6_packaging_status.json figure SHA disagrees with disk figures")
    if g6_doc.get("figure_pdf_fonts") != pdf_fonts:
        raise AssertionError("g6_packaging_status.json figure_pdf_fonts disagrees with live pdffonts")

    canonical_handoff, verdict_res = build_canonical_handoff(ldir, g6_doc, g6_sha)
    n_leaves, n_rej = run_every_leaf_handoff_tamper_audit(canonical_handoff)
    if (
        g6_doc.get("handoff_leaves_tested") != n_leaves
        or g6_doc.get("handoff_leaves_rejected") != n_rej
        or n_rej != n_leaves
    ):
        raise AssertionError(
            f"g6_packaging_status.json handoff leaf audit mismatch: disk=({g6_doc.get('handoff_leaves_tested')}, "
            f"{g6_doc.get('handoff_leaves_rejected')}), live=({n_leaves}, {n_rej})"
        )

    disk_handoff = v0.strict_load_file(ldir / "wave25_handoff.json")
    ok, msg = verify_handoff_strict(disk_handoff, canonical_handoff)
    if not ok:
        raise AssertionError(f"wave25_handoff.json verification failed: {msg}")

    # 6. Lane-wide hygiene scan (zero banned tokens, zero control bytes)
    hyg_errs = check_hygiene(ldir)
    if hyg_errs:
        raise AssertionError(f"Hygiene check failed: {hyg_errs}")

    return {
        "check_pass": True,
        "overall_verdict": verdict_res["overall_verdict"],
        "d00_d01_frozen_verified": 6,
        "d04_artifacts_verified": len(PINNED_D04_AND_ARTIFACT_SHAS),
        "zero_import_splits_verified": xcheck["exhaustive_dp2_dp8_splits_recomputed"],
        "figure_pdf_fonts": pdf_fonts,
        "handoff_sha256": _sha256_file(ldir / "wave25_handoff.json"),
    }


def full_reproduce(lane_dir: Path | None = None) -> dict[str, Any]:
    """Full end-to-end deterministic regeneration of G1, G2-G4, G5 (Lean 4.36.0), figures, G6, and handoff."""
    ldir = lane_dir if lane_dir is not None else LANE_DIR
    import lean_verify as lv
    import stage_g1_universal_tau41 as sg1
    import stage_g2_g3_g4_multibase_audit as sg234

    sg1.run_g1(ldir)
    sg234.run_g2_g3_g4(ldir)
    lv.run_g5(ldir)
    mf.build_figure(ldir)
    build_g6_and_handoff(ldir)
    return check_all(ldir)


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 25 C1b deterministic reproduction and custody check.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--check", action="store_true", help="Fast zero-write custody, crosscheck, and handoff audit.")
    group.add_argument("--build-g6", action="store_true", help="Build G6 status and wave25_handoff.json, then verify.")
    group.add_argument("--full", action="store_true", help="Full deterministic regeneration of G1-G6, then verify.")
    args = parser.parse_args()

    if args.build_g6:
        res_b = build_g6_and_handoff()
        res_c = check_all()
        print(json.dumps({"build": res_b, "check": res_c}, indent=2))
    elif args.full:
        res = full_reproduce()
        print(json.dumps(res, indent=2))
    else:
        res = check_all()
        print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
