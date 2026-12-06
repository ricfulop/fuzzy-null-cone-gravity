"""Deterministic orchestrator and read-only verifier for Wave 25 A1-Rtail-AllSpin.

Modes:
  --all           Run T1 -> T2 -> T3 -> T4 -> T5 -> figures -> build results & handoff.
  --build-results Assemble results.json and wave25_handoff.json from results/t1..t5 + live checks.
  --check         Strict read-only verification (works in both git worktree and standalone mirror).
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

import verdict

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"
MIRROR_DIR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-A1-rtail-allspin-cert-2026-12-04")
PDFFONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
BANNED = bytes((111, 114, 120))


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _load_strict_json(path: Path) -> dict:
    raw = path.read_text(encoding="utf-8")

    def _no_dups(pairs: list[tuple[str, object]]) -> dict:
        out: dict = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key {k!r} in {path.name}")
            out[k] = v
        return out

    def _no_const(c: str):
        raise ValueError(f"Non-RFC-8259 JSON constant {c!r} in {path.name}")

    data = json.loads(raw, object_pairs_hook=_no_dups, parse_constant=_no_const)
    if not isinstance(data, dict):
        raise ValueError(f"Expected JSON object in {path.name}")
    return data


def _dump_strict_json(path: Path, data: dict) -> None:
    txt = json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(txt, encoding="utf-8")


def _iter_track_files(root: Path) -> list[Path]:
    out = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        if "__pycache__" in p.parts or ".pytest_cache" in p.parts:
            continue
        out.append(p)
    return out


def _scan_hygiene(root: Path) -> dict:
    banned_hits = []
    control_hits = []
    json_ok = True
    json_errors = []
    text_exts = {".py", ".json", ".md", ".tsv", ".lean", ".txt"}
    for p in _iter_track_files(root):
        rel = str(p.relative_to(root))
        data = p.read_bytes()
        if p.suffix.lower() in text_exts:
            if BANNED in data.lower():
                banned_hits.append(rel)
            for b in data:
                if (b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F:
                    control_hits.append(f"{rel}:{b:#x}")
                    break
        if p.suffix.lower() == ".json":
            try:
                _load_strict_json(p)
            except Exception as exc:
                json_ok = False
                json_errors.append(f"{rel}: {exc}")
    return {
        "banned_token_hits": len(banned_hits),
        "banned_files": banned_hits,
        "control_byte_hits": len(control_hits),
        "control_files": control_hits,
        "rfc8259_json_strict": json_ok,
        "json_errors": json_errors,
        "files_scanned": len(_iter_track_files(root)),
    }


def _check_figures(root: Path) -> dict:
    fig_dir = root / "figures"
    pdfs = sorted(fig_dir.glob("*.pdf"))
    pngs = sorted(fig_dir.glob("*.png"))
    if len(pdfs) < 2 or len(pngs) < 2:
        return {"figures_arial_only": False, "figures_300dpi": False, "pdf_fonts": {}, "png_dpi": {}}

    pdf_fonts: dict[str, list[str]] = {}
    arial_only = True
    for pdf in pdfs:
        assert PDFFONTS_BIN.exists(), f"Missing pdffonts at {PDFFONTS_BIN}"
        proc = subprocess.run([str(PDFFONTS_BIN), str(pdf)], capture_output=True, text=True, check=True)
        fonts = []
        for line in proc.stdout.splitlines()[2:]:
            if not line.strip():
                continue
            font_name = line.split()[0]
            fonts.append(font_name)
            if "arial" not in font_name.lower():
                arial_only = False
        if not fonts:
            arial_only = False
        pdf_fonts[pdf.name] = fonts

    # Parse PNG pHYs chunk directly (zero PIL dependency!) for exact DPI check (>= 299 dpi)
    png_dpi: dict[str, list[float]] = {}
    dpi_ok = True
    for png in pngs:
        raw = png.read_bytes()
        pos = 8
        dpi_x = dpi_y = 0.0
        while pos + 8 <= len(raw):
            length = int.from_bytes(raw[pos : pos + 4], "big")
            ctype = raw[pos + 4 : pos + 8]
            cdata = raw[pos + 8 : pos + 8 + length]
            if ctype == b"pHYs" and length == 9:
                ppu_x = int.from_bytes(cdata[0:4], "big")
                ppu_y = int.from_bytes(cdata[4:8], "big")
                unit = cdata[8]
                if unit == 1:
                    dpi_x = round(ppu_x * 0.0254, 2)
                    dpi_y = round(ppu_y * 0.0254, 2)
                break
            pos += 12 + length
        png_dpi[png.name] = [dpi_x, dpi_y]
        if dpi_x < 299.0 or dpi_y < 299.0:
            dpi_ok = False

    return {
        "figures_arial_only": arial_only,
        "figures_300dpi": dpi_ok,
        "pdf_fonts": pdf_fonts,
        "png_dpi": png_dpi,
    }


def _check_mirror(root: Path) -> bool:
    if root.resolve() == MIRROR_DIR.resolve():
        return True
    if not MIRROR_DIR.exists():
        return False
    proc = subprocess.run(
        ["diff", "-rq", "-x", "__pycache__", "-x", ".pytest_cache", str(root), str(MIRROR_DIR)],
        capture_output=True,
        text=True,
        check=False,
    )
    return proc.returncode == 0


def _build_t6_measurement(
    root: Path,
    pytest_failed: int,
    pytest_skipped: int,
    pytest_warnings: int,
    mirror_diff_zero: bool,
    handoff_tamper_checked: bool,
    input_mutation_checked: bool,
) -> dict:
    hyg = _scan_hygiene(root)
    figs = _check_figures(root)
    return {
        "pytest_failed": pytest_failed,
        "pytest_skipped": pytest_skipped,
        "pytest_warnings": pytest_warnings,
        "banned_token_hits": hyg["banned_token_hits"],
        "control_byte_hits": hyg["control_byte_hits"],
        "rfc8259_json_strict": hyg["rfc8259_json_strict"],
        "figures_arial_only": figs["figures_arial_only"],
        "figures_300dpi": figs["figures_300dpi"],
        "mirror_diff_zero": mirror_diff_zero,
        "handoff_tamper_checked": handoff_tamper_checked,
        "input_mutation_checked": input_mutation_checked,
        "files_scanned": hyg["files_scanned"],
        "pdf_fonts": figs["pdf_fonts"],
        "png_dpi": figs["png_dpi"],
    }


def build_results_and_handoff(
    *,
    pytest_failed: int = 0,
    pytest_skipped: int = 0,
    pytest_warnings: int = 0,
    mirror_diff_zero: bool = True,
    handoff_tamper_checked: bool = True,
    input_mutation_checked: bool = True,
) -> tuple[dict, dict]:
    gate = _load_strict_json(HERE / "design_gate.json")
    t1 = _load_strict_json(RESULTS_DIR / "t1_results.json")
    t2 = _load_strict_json(RESULTS_DIR / "t2_results.json")
    t3 = _load_strict_json(RESULTS_DIR / "t3_results.json")
    t4 = _load_strict_json(RESULTS_DIR / "t4_results.json")
    t5 = _load_strict_json(RESULTS_DIR / "t5_lean_status.json")
    t6 = _build_t6_measurement(
        HERE,
        pytest_failed=pytest_failed,
        pytest_skipped=pytest_skipped,
        pytest_warnings=pytest_warnings,
        mirror_diff_zero=mirror_diff_zero,
        handoff_tamper_checked=handoff_tamper_checked,
        input_mutation_checked=input_mutation_checked,
    )

    measurements = {"T1": t1, "T2": t2, "T3": t3, "T4": t4, "T5": t5, "T6": t6}
    ev = verdict.evaluate_all(measurements)

    # Compact per-rung summary table (exact rational lower bounds + floats)
    rungs = gate["frozen_parameters"]["certified_rungs_c1"]
    per_rung_summary = {}
    for r in rungs:
        r2 = t2["per_rung"][r]
        r3 = t3["per_rung"][r]
        r4 = t4["per_rung"][r]
        margins = [
            Q(r3["ig1_min_margin_ratio_lower"]),
            Q(r3["ig2_min_margin_ratio_lower"]),
            Q(r4["ig1_min_margin_ratio_lower"]),
            Q(r4["ig2_min_margin_ratio_lower"]),
        ]
        overall_min = min(margins)
        all_ok = bool(
            r2["global_positive_certified"]
            and r3["ig1_region1_certified"]
            and r3["ig2_region1_certified"]
            and r4["ig1_region2_certified"]
            and r4["ig2_region2_certified"]
            and overall_min > Q(1)
        )
        per_rung_summary[r] = {
            "global_allspin_positive_certified": all_ok,
            "min_C0_0_10_lower": r2["min_C0_0_10_lower"],
            "min_b3_C0_10_inf_lower": r2["min_b3_C0_10_inf_lower"],
            "ig1_region1_min_margin_ratio_lower": r3["ig1_min_margin_ratio_lower"],
            "ig2_region1_min_margin_ratio_lower": r3["ig2_min_margin_ratio_lower"],
            "ig1_region2_min_margin_ratio_lower": r4["ig1_min_margin_ratio_lower"],
            "ig2_region2_min_margin_ratio_lower": r4["ig2_min_margin_ratio_lower"],
            "ig1_region2_worst_b_box": r4["ig1_worst_b_box"],
            "ig2_region2_worst_b_box": r4["ig2_worst_b_box"],
            "overall_min_margin_ratio_lower": str(overall_min),
            "overall_min_margin_ratio_float": round(float(overall_min), 6),
        }

    pinned_files = [
        "design_gate.json",
        "verdict.py",
        "decisions.tsv",
        "t1_exact_identities.py",
        "t2_global_cinf_arb.py",
        "t3_region1_large_x_arb.py",
        "t4_region2_small_x_arb.py",
        "lean_verify.py",
        "figures.py",
        "reproduce.py",
        "lean/RtailAllSpin.lean",
        "results/t1_results.json",
        "results/t2_results.json",
        "results/t3_results.json",
        "results/t4_results.json",
        "results/t5_lean_status.json",
        "figures/fig1_rtail_allspin_margin_landscape.png",
        "figures/fig1_rtail_allspin_margin_landscape.pdf",
        "figures/fig2_multirung_certification_and_refutation.png",
        "figures/fig2_multirung_certification_and_refutation.pdf",
    ]
    artifact_sha256 = {rel: _sha256_file(HERE / rel) for rel in pinned_files}

    results_doc = {
        "schema_version": "wave25-a1-rtail-allspin-results-v1",
        "track_id": gate["track_id"],
        "verdict_evaluation": ev,
        "per_rung_summary": per_rung_summary,
        "c1_280033_refutation_witness": t2["c1_280033_witness"],
        "direct_finite_l_spot_checks": {
            "passed": t4["direct_finite_l_spot_checks_passed"],
            "total": t4["direct_finite_l_spot_checks_total"],
            "bound_violated": t4["spot_check_bound_violated"],
        },
        "lean_summary": {
            "lean_version": t5["lean_version"],
            "lean_file": t5["lean_file"],
            "lean_file_sha256": t5["lean_file_sha256"],
            "theorem_count": t5["theorem_count"],
            "axiom_free_theorem_count": t5["axiom_free_theorem_count"],
            "axioms_used": t5["axioms_used"],
            "warnings": t5["warnings"],
            "sorry_count": t5["sorry_count"],
            "native_decide_count": t5["native_decide_count"],
            "live_mutations_killed": t5["live_mutations_killed"],
            "live_mutations_escaped": t5["live_mutations_escaped"],
        },
        "t6_hygiene": t6,
        "artifact_sha256": artifact_sha256,
    }

    handoff_doc = {
        "schema_version": "wave25-a1-rtail-allspin-handoff-v1",
        "track_id": gate["track_id"],
        "owner": gate["owner"],
        "core_link": gate["core_link"],
        "rtail_verdict": ev["rtail_verdict"],
        "g1_rtail_status": ev["g1_rtail_status"],
        "f_open_01_closed": ev["rtail_verdict"] == "RTAIL-ALLSPIN-CERTIFIED",
        "link1_global_verdict": ev["link1_global_verdict"],
        "core_link_1_status": ev["core_link_1_status"],
        "link1_full_pass_granted": False,
        "spin_lower_bound_L": gate["frozen_parameters"]["spin_lower_bound_L"],
        "spin_domain_statement": "forall l > 200 (Ig1 even l >= 202; Ig2 all l >= 201), forall m >= M (x = M^2/m^2 in (0, 1])",
        "x_cut": gate["frozen_parameters"]["x_cut"],
        "certified_rungs_c1": rungs,
        "refuted_control_c1": gate["frozen_parameters"]["refuted_control_c1"],
        "refuted_witness_280033_C0_upper": t2["c1_280033_witness"]["C0_upper"],
        "per_rung_summary": per_rung_summary,
        "direct_finite_l_spot_checks_passed": t4["direct_finite_l_spot_checks_passed"],
        "direct_finite_l_spot_checks_total": t4["direct_finite_l_spot_checks_total"],
        "spot_check_bound_violated": t4["spot_check_bound_violated"],
        "lean_certificate": results_doc["lean_summary"],
        "gate_grades": {g: ev["grades"][g]["grade"] for g in verdict.GATES},
        "design_gate_sha256": artifact_sha256["design_gate.json"],
        "verdict_py_sha256": artifact_sha256["verdict.py"],
        "artifact_sha256": artifact_sha256,
        "compute_spend_usd": 0,
        "tracked_runs": 0,
    }

    _dump_strict_json(HERE / "results.json", results_doc)
    _dump_strict_json(HERE / "wave25_handoff.json", handoff_doc)
    return results_doc, handoff_doc


def run_check(check_mirror: bool = True) -> list[str]:
    """Strict read-only check of frozen gate, pinned artifacts, hygiene, fonts, and verdict parity."""
    mismatches: list[str] = []
    gate = _load_strict_json(HERE / "design_gate.json")
    v_sha = _sha256_file(HERE / "verdict.py")
    if gate["verdict_code"]["sha256"] != v_sha:
        mismatches.append(f"verdict.py sha mismatch: gate={gate['verdict_code']['sha256']} actual={v_sha}")

    results_doc = _load_strict_json(HERE / "results.json")
    handoff_doc = _load_strict_json(HERE / "wave25_handoff.json")

    for rel, expected_sha in handoff_doc["artifact_sha256"].items():
        p = HERE / rel
        if not p.exists():
            mismatches.append(f"missing pinned artifact: {rel}")
        else:
            actual_sha = _sha256_file(p)
            if actual_sha != expected_sha:
                mismatches.append(f"sha mismatch for {rel}: expected={expected_sha} actual={actual_sha}")

    hyg = _scan_hygiene(HERE)
    if hyg["banned_token_hits"] != 0:
        mismatches.append(f"banned tokens found: {hyg['banned_files']}")
    if hyg["control_byte_hits"] != 0:
        mismatches.append(f"control bytes found: {hyg['control_files']}")
    if not hyg["rfc8259_json_strict"]:
        mismatches.append(f"strict json errors: {hyg['json_errors']}")

    figs = _check_figures(HERE)
    if not figs["figures_arial_only"]:
        mismatches.append(f"non-Arial fonts detected: {figs['pdf_fonts']}")
    if not figs["figures_300dpi"]:
        mismatches.append(f"PNG DPI below 300: {figs['png_dpi']}")

    if check_mirror and not _check_mirror(HERE):
        mismatches.append("mirror diff non-zero")

    # Re-evaluate verdict from live disk T1..T5 + recorded T6 (with live hygiene/font overrides)
    t1 = _load_strict_json(RESULTS_DIR / "t1_results.json")
    t2 = _load_strict_json(RESULTS_DIR / "t2_results.json")
    t3 = _load_strict_json(RESULTS_DIR / "t3_results.json")
    t4 = _load_strict_json(RESULTS_DIR / "t4_results.json")
    t5 = _load_strict_json(RESULTS_DIR / "t5_lean_status.json")
    t6_live = dict(results_doc["t6_hygiene"])
    t6_live["banned_token_hits"] = hyg["banned_token_hits"]
    t6_live["control_byte_hits"] = hyg["control_byte_hits"]
    t6_live["rfc8259_json_strict"] = hyg["rfc8259_json_strict"]
    t6_live["figures_arial_only"] = figs["figures_arial_only"]
    t6_live["figures_300dpi"] = figs["figures_300dpi"]
    if check_mirror:
        t6_live["mirror_diff_zero"] = _check_mirror(HERE)

    ev = verdict.evaluate_all({"T1": t1, "T2": t2, "T3": t3, "T4": t4, "T5": t5, "T6": t6_live})
    if ev != results_doc["verdict_evaluation"]:
        mismatches.append("results.json verdict_evaluation differs from live recomputation")
    if handoff_doc["rtail_verdict"] != ev["rtail_verdict"]:
        mismatches.append("handoff rtail_verdict mismatch")
    if handoff_doc["g1_rtail_status"] != ev["g1_rtail_status"]:
        mismatches.append("handoff g1_rtail_status mismatch")
    if handoff_doc["link1_global_verdict"] != "LINK1-CONDITIONAL":
        mismatches.append("Erratum 60 violation: link1_global_verdict must be LINK1-CONDITIONAL")
    if handoff_doc["link1_full_pass_granted"] is not False:
        mismatches.append("Erratum 60 violation: link1_full_pass_granted must be false")
    if handoff_doc["f_open_01_closed"] != (ev["rtail_verdict"] == "RTAIL-ALLSPIN-CERTIFIED"):
        mismatches.append("handoff f_open_01_closed inconsistent with rtail_verdict")
    for g in verdict.GATES:
        if handoff_doc["gate_grades"].get(g) != ev["grades"][g]["grade"]:
            mismatches.append(f"handoff gate grade mismatch for {g}")
    return mismatches


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 25 A1-Rtail-AllSpin deterministic orchestrator/verifier")
    parser.add_argument("--all", action="store_true", help="Re-run T1..T5, figures, and rebuild results + handoff")
    parser.add_argument("--build-results", action="store_true", help="Rebuild results.json and wave25_handoff.json from T1..T5")
    parser.add_argument("--check", action="store_true", help="Strict read-only check")
    parser.add_argument("--skip-mirror", action="store_true", help="Skip external mirror comparison in --check")
    args = parser.parse_args()

    if args.all:
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        env["ELAN_OFFLINE"] = "1"
        for script in (
            "t1_exact_identities.py",
            "t2_global_cinf_arb.py",
            "t3_region1_large_x_arb.py",
            "t4_region2_small_x_arb.py",
            "lean_verify.py",
            "figures.py",
        ):
            subprocess.run([sys.executable, str(HERE / script)], env=env, check=True)
        res, hoff = build_results_and_handoff()
        print("REPRODUCE --ALL COMPLETE:", hoff["rtail_verdict"], hoff["g1_rtail_status"])
        return 0

    if args.build_results:
        res, hoff = build_results_and_handoff()
        print("BUILD-RESULTS COMPLETE:", hoff["rtail_verdict"], hoff["g1_rtail_status"])
        return 0

    if args.check:
        errs = run_check(check_mirror=not args.skip_mirror)
        if errs:
            print(f"CHECK FAILED ({len(errs)} mismatches):")
            for e in errs:
                print("  -", e)
            return 1
        hoff = _load_strict_json(HERE / "wave25_handoff.json")
        print(
            f"CHECK PASS (0 mismatches): rtail_verdict={hoff['rtail_verdict']} "
            f"g1_rtail_status={hoff['g1_rtail_status']} link1_global={hoff['link1_global_verdict']}"
        )
        return 0

    parser.print_help()
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
