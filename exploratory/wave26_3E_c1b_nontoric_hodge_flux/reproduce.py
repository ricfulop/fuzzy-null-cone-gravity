"""Deterministic regeneration (--full) and zero-write verification (--check) for Wave 26 Track W26-3E."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import struct
import sys
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import audit_hodge_flux as aud
import lean_verify as lv
import make_figures as mf
from verdict import evaluate_results, strict_load_json_file

# Immutable Task 0 Gate Seal Commit (145dc37801f46a2e22539881286e55a52f8269b2) SHA-256 custody pins
TASK0_SEAL_COMMIT = "145dc37801f46a2e22539881286e55a52f8269b2"
TASK0_IMMUTABLE_SHA256: dict[str, str] = {
    "design_gate.json": "3ec1ec1be69b2406bc591d98565506bddd59dc24b89a55c151d0e5bec32b95fa",
    "verdict.py": "4d649e176f9c81cd5207472a687c3e5f8a3c342b089a71e191586cdbb5d330eb",
    "test_gate.py": "ee0f9790f6011af6320e9b71f82d1612e64d797103545417616ee9b3b23b06da",
}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_task0_custody() -> dict[str, str]:
    actual: dict[str, str] = {}
    for fname, expected in TASK0_IMMUTABLE_SHA256.items():
        p = LANE_DIR / fname
        if not p.exists():
            raise FileNotFoundError(f"Immutable Task 0 file missing: {p}")
        got = sha256_file(p)
        if got != expected:
            raise AssertionError(
                f"Immutable Task 0 file modified! {fname}: got {got}, expected {expected} (seal {TASK0_SEAL_COMMIT})"
            )
        actual[fname] = got
    return actual


def read_png_dpi(png_path: Path) -> tuple[int, int]:
    data = png_path.read_bytes()
    assert data[:8] == b"\x89PNG\r\n\x1a\n", f"Not a valid PNG: {png_path}"
    pos = 8
    while pos < len(data):
        length = struct.unpack(">I", data[pos : pos + 4])[0]
        ctype = data[pos + 4 : pos + 8]
        chunk = data[pos + 8 : pos + 8 + length]
        if ctype == b"pHYs":
            ppu_x, ppu_y, unit = struct.unpack(">IIB", chunk)
            assert unit == 1, f"PNG pHYs unit != meters ({unit})"
            return (round(ppu_x * 0.0254), round(ppu_y * 0.0254))
        pos += 12 + length
    raise AssertionError(f"PNG missing pHYs DPI metadata: {png_path}")


def check_no_host_paths() -> None:
    forbidden = ["/Users/", "/home/", "/private/var/"]
    for p in sorted(LANE_DIR.rglob("*")):
        if p.is_dir() or p.suffix in (".pdf", ".png", ".pyc") or "__pycache__" in p.parts:
            continue
        if p.name == "reproduce.py" or p.name == "test_audit.py":
            continue
        text = p.read_text(encoding="utf-8", errors="ignore")
        for tok in forbidden:
            if tok in text:
                raise AssertionError(f"Host path token {tok!r} found in {p.relative_to(LANE_DIR)}")


def run_full() -> dict[str, Any]:
    verify_task0_custody()
    gate = strict_load_json_file(LANE_DIR / "design_gate.json")
    lean_res = lv.verify_lean_certificate()
    # First run audit with Lean results to generate figures from live audit data
    prelim_doc = aud.run_full_audit(lean_certificate=lean_res, figure_verification=None)
    fig_res = mf.generate_summary_figure(prelim_doc, gate)
    assert fig_res["arial_only_pdffonts_verified"] is True, f"Arial-only figure check failed: {fig_res}"
    dpi_x, dpi_y = read_png_dpi(LANE_DIR / fig_res["png_path"])
    assert dpi_x == 300 and dpi_y == 300, f"Expected 300 dpi PNG, got {(dpi_x, dpi_y)}"

    final_doc = aud.run_full_audit(lean_certificate=lean_res, figure_verification=fig_res)
    gate_eval = evaluate_results(final_doc, gate)
    assert gate_eval["gate_ok"] is True, f"Immutable gate rejected results: {gate_eval}"
    assert gate_eval["overall_verdict"] == "SCOPED_OBSTRUCTION", f"Unexpected verdict: {gate_eval}"
    final_doc["gate_evaluation"] = gate_eval

    aud.write_results_json(final_doc, LANE_DIR / "results.json")
    check_no_host_paths()
    print(
        f"FULL REGENERATION PASS | verdict={gate_eval['overall_verdict']} | "
        f"Lean={lean_res['lean_version']} ({lean_res['theorem_count']} thms, "
        f"{lean_res['live_mutations_killed']}/{lean_res['live_mutations_total']} muts) | "
        f"pdffonts={fig_res['fonts_found']}"
    )
    return final_doc


def run_check() -> None:
    """Zero-write deterministic verification of every saved artifact and live mathematical check."""
    verify_task0_custody()
    gate = strict_load_json_file(LANE_DIR / "design_gate.json")
    res_path = LANE_DIR / "results.json"
    assert res_path.exists(), f"Missing {res_path}"
    raw_text = res_path.read_text(encoding="utf-8")
    saved = strict_load_json_file(res_path)
    # Re-serialize check (strict RFC-8259 allow_nan=False)
    json.dumps(saved, allow_nan=False)

    # 1. Immutable verdict gate check on saved results.json
    gate_eval = evaluate_results(saved, gate)
    assert gate_eval["gate_ok"] is True, f"Saved results failed immutable gate: {gate_eval}"
    assert gate_eval["overall_verdict"] == "SCOPED_OBSTRUCTION"
    assert saved.get("gate_evaluation") == gate_eval

    # 2. Live Lean 4.36.0 pure-Init + 12 mutation verification
    lean_live = lv.verify_lean_certificate()
    assert saved["lean_certificate"] == lean_live, "Saved lean_certificate differs from live Lean check"

    # 3. Live pdffonts Arial-only & 300-dpi PNG check (zero writes!)
    pdf_path = LANE_DIR / saved["figure_verification"]["pdf_path"]
    png_path = LANE_DIR / saved["figure_verification"]["png_path"]
    assert pdf_path.exists() and png_path.exists(), "Missing figure PDF or PNG"
    fig_live = mf.verify_pdffonts_arial_only(pdf_path, gate)
    assert fig_live["arial_only_pdffonts_verified"] is True, f"pdffonts failed: {fig_live}"
    assert saved["figure_verification"] == fig_live, "Saved figure_verification differs from live pdffonts check"
    dpi_x, dpi_y = read_png_dpi(png_path)
    assert dpi_x == 300 and dpi_y == 300, f"Expected 300 dpi PNG, got {(dpi_x, dpi_y)}"

    # 4. Live mathematical replay of audit_hodge_flux.py == saved results.json bit-for-bit!
    live_doc = aud.run_full_audit(lean_certificate=lean_live, figure_verification=fig_live)
    assert live_doc == saved, "Live audit replay differs from saved results.json!"

    # 5. Hygiene check: zero host paths leaked
    check_no_host_paths()
    assert "/Users/" not in raw_text

    print(
        f"CHECK PASS (ZERO-WRITE) | Task0 custody=VERIFIED | verdict={gate_eval['overall_verdict']} | "
        f"bases={len(saved['bases'])} | Lean={lean_live['lean_version']} ({lean_live['theorem_count']} thms, "
        f"{lean_live['live_mutations_killed']}/{lean_live['live_mutations_total']} muts) | "
        f"pdffonts={fig_live['fonts_found']} | PNG={dpi_x}x{dpi_y}dpi"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 26 Track W26-3E reproducible pipeline")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--full", action="store_true", help="Regenerate figures, results.json, and verify all checks")
    group.add_argument("--check", action="store_true", help="Zero-write deterministic verification of all artifacts")
    args = parser.parse_args()
    if args.full:
        run_full()
    else:
        run_check()


if __name__ == "__main__":
    main()
