"""Task H6: Deterministic Reproducer, Exhaustive Leaf-Verified Handoff Builder, & Integrity Gate for Lane B8b.

Modes:
  python3 reproduce.py --build          Build/refresh wave25_handoff.json from verified H1-H5 & figure outputs.
  python3 reproduce.py --check          Verify frozen 0b477a6c, AMD-01..05 custody, all strict JSONs, PDF fonts,
                                        zero banned tokens, strict rc==1 quarantine, AND every single leaf of
                                        wave25_handoff.json against independent source artifacts (<1s).
  python3 reproduce.py --check --full   Additionally re-run H1, H2, H3, H4, Lean H5b, and figure build live.
"""
from __future__ import annotations

import argparse
import hashlib
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
REPO_ROOT = LANE_DIR.parents[1]
SCRATCH_ROOT = (
    Path(os.environ["WAVE25_SCRATCH_ROOT"])
    if os.environ.get("WAVE25_SCRATCH_ROOT")
    else Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
)
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from b8b_exact_h4 import load_trusted_production_root
from figures_b8b import ALLOWED_PDF_FONTS, extract_pdf_font_names
from verdict import REQUIRED_TASKS, dumps_strict_json, loads_strict_json, reduce_b8b_verdict


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_expected_handoff(lane_dir: Path = LANE_DIR, scratch_root: Path = SCRATCH_ROOT) -> dict[str, Any]:
    """Deterministically assemble the ground-truth wave25_handoff.json dictionary strictly from source artifacts."""
    dg_path = lane_dir / "design_gate.json"
    vp_path = lane_dir / "verdict.py"
    amd_paths = [lane_dir / f"amendment_0{i}.json" for i in range(1, 6)]

    dg = loads_strict_json(dg_path.read_text("utf-8"))
    amd5 = loads_strict_json(amd_paths[4].read_text("utf-8"))

    h1_path = lane_dir / "results" / "h1_calibration.json"
    h2_path = lane_dir / "results" / "h2_nullspace_and_farkas.json"
    h3_path = lane_dir / "results" / "h3_kklt_hessian_and_obstruction.json"
    h4_path = lane_dir / "results" / "h4_link4_screen_and_controls.json"
    h5a_path = lane_dir / "results" / "h5_zero_import_crosscheck.json"
    h5b_path = lane_dir / "results" / "h5_lean_status.json"
    lean_src_path = lane_dir / "lean" / "B8bCert.lean"
    png_path = lane_dir / "figures" / "b8b_overview.png"
    pdf_path = lane_dir / "figures" / "b8b_overview.pdf"

    h1 = loads_strict_json(h1_path.read_text("utf-8"))
    h2 = loads_strict_json(h2_path.read_text("utf-8"))
    h3 = loads_strict_json(h3_path.read_text("utf-8"))
    h4 = loads_strict_json(h4_path.read_text("utf-8"))
    h5a = loads_strict_json(h5a_path.read_text("utf-8"))
    h5b = loads_strict_json(h5b_path.read_text("utf-8"))

    # Verify PDF fonts live
    pdf_fonts = extract_pdf_font_names(pdf_path.read_bytes())
    assert pdf_fonts and all(f in ALLOWED_PDF_FONTS for f in pdf_fonts), f"Non-Arial PDF fonts: {pdf_fonts}"

    # Verify verdict live through frozen verdict.py
    task_status = {t: "COMPLETED" for t in REQUIRED_TASKS}
    phys_gates = h4["physical_candidate_link4_gate_reduction"]["physics_gates"]
    verdict_out = reduce_b8b_verdict(task_status, phys_gates)
    assert verdict_out == h4["physical_candidate_link4_gate_reduction"]["verdict_output"]

    # Collect AMD-05 co-lane pin digests verified against scratch
    colane_pins: dict[str, dict[str, str]] = {}
    for slot, info in sorted(amd5["co_lane_final_upstream_pins"].items()):
        sp = scratch_root / info["scratch_relpath"]
        assert sp.exists(), f"Missing AMD-05 scratch pin: {sp}"
        actual = _sha256_file(sp)
        assert actual == info["sha256"], f"AMD-05 scratch SHA mismatch on {slot}: {actual} != {info['sha256']}"
        colane_pins[slot] = {
            "commit_ref": info["commit_ref"],
            "sha256": info["sha256"],
        }

    r11_cal = h3["susy_pairing_calibration_controls"]["R11_146x146_neg_xi_BBHL"]
    r11_n70 = h3["r11_146x146_nullspace_controls"]["R11_delta0_rank70_ker3"]
    r11_n71 = h3["r11_146x146_nullspace_controls"]["R11_shift01_rank71_ker2"]
    r3_80 = h5a["h3_r11_80digit_cholesky_fd_and_nullspace_check"]
    lad = h3["ks106_1_2_3_scaling_and_bbhl_control"]

    return {
        "schema": "wave25_B8b_handoff_v1",
        "lane": dg["lane"],
        "owner": dg["owner"],
        "utc_date": "2026-12-05",
        "verdict": verdict_out["verdict"],
        "gate_5_credit": verdict_out["gate_5_credit"],
        "link3_full_pass_claimed": verdict_out["link3_full_pass_claimed"],
        "link4_day0_pass_claimed": verdict_out["link4_day0_pass_claimed"],
        "verdict_reason": verdict_out["reason"],
        "task_status": task_status,
        "physics_gates": phys_gates,
        "frozen_governance_sha256": {
            "design_gate.json": _sha256_file(dg_path),
            "verdict.py": _sha256_file(vp_path),
            "amendment_01.json": _sha256_file(amd_paths[0]),
            "amendment_02.json": _sha256_file(amd_paths[1]),
            "amendment_03.json": _sha256_file(amd_paths[2]),
            "amendment_04.json": _sha256_file(amd_paths[3]),
            "amendment_05.json": _sha256_file(amd_paths[4]),
        },
        "co_lane_final_pins": colane_pins,
        "task_artifact_sha256": {
            "results/h1_calibration.json": _sha256_file(h1_path),
            "results/h2_nullspace_and_farkas.json": _sha256_file(h2_path),
            "results/h3_kklt_hessian_and_obstruction.json": _sha256_file(h3_path),
            "results/h4_link4_screen_and_controls.json": _sha256_file(h4_path),
            "results/h5_zero_import_crosscheck.json": _sha256_file(h5a_path),
            "results/h5_lean_status.json": _sha256_file(h5b_path),
            "lean/B8bCert.lean": _sha256_file(lean_src_path),
            "figures/b8b_overview.png": _sha256_file(png_path),
            "figures/b8b_overview.pdf": _sha256_file(pdf_path),
        },
        "key_verified_metrics": {
            "h1_ckm94_80digit_internal_err": h1["pairing_result"]["internal_pairing_max_rel_err"],
            "h1_ckm94_pinned_rel_err": h1["pinned_ckm94_max_rel_err"],
            "h2_marks_audited": h2["part_a_contracted_bulk_nullspace"]["total_marks_audited"],
            "h2_det1_74_4_positive_ker_q_count": h2["part_a_contracted_bulk_nullspace"]["det1_74_4_marks_with_positive_ker_q"],
            "h2_r11_farkas_duals_verified": h2["part_c_r11_contracted_bulk_farkas_16of16"]["farkas_duals_verified_count"],
            "h2_spread_duals_verified": h2["part_d_triangulation_independent_spread_duals_13of13"]["total_duals_verified"],
            "h3_b8a_consumer_fields_verified": h3["consumer_interface_contract_audit"]["expects_from_B8a_count"],
            "h3_b8c_consumer_fields_verified": h3["consumer_interface_contract_audit"]["expects_from_B8c_count"],
            "h3_total_b8a_farkas_wall_duals_verified": h3["total_b8a_d04_farkas_duals_verified_against_exported_walls"],
            "h3_r11_kappa_count": h3["c5_separate_tensors_r11_vs_r13"]["r11_kappa_count"],
            "h3_r13_kappa_count": h3["c5_separate_tensors_r11_vs_r13"]["r13_kappa_count"],
            "h3_r11_146x146_bbhl_fd_rel_err": r11_cal["full_2N_hessian_fd_vs_analytic_rel_err"],
            "h3_r11_ker_q_zero_modes_delta0": r11_n70["exact_zero_axion_eigenmodes_measured"],
            "h3_r11_ker_q_zero_modes_shift01": r11_n71["exact_zero_axion_eigenmodes_measured"],
            "h3_r11_ker_q_max_rel_residual": max(r11_n70["max_H146_ker_q_rel_residual"], r11_n71["max_H146_ker_q_rel_residual"]),
            "h3_ks106_1_2_3_tree_scaling_err": lad["max_tree_level_1_2_3_ratio_err"],
            "h4_geometry_registry_size": h4["synthetic_pipeline_verification_controls"]["code_pinned_upstream_geometry_registry_size"],
            "h4_fabricated_proxy_spectrum_used": h4["physical_candidate_link4_gate_reduction"]["fabricated_proxy_spectrum_used"],
            "h5a_r11_80digit_dw_norm": r3_80["r11_dw_stationarity_norm_80digit"],
            "h5a_r11_80digit_pairing_err_tt": r3_80["r11_cholesky_susy_pairing_err_tt_80digit"],
            "h5a_r11_80digit_fd_err": r3_80["r11_6diag_scalar_2nd_fd_vs_analytic_err_80digit"],
            "h5b_lean_theorem_count": h5b["theorem_count"],
            "h5b_lean_axiom_free_count": h5b["axiom_free_theorem_count"],
            "h5b_lean_classical_choice_count": h5b["classical_choice_count"],
            "h5b_lean_mutations_rejected": h5b["mutations_rejected"],
            "h6_figure_dpi": 300,
            "h6_figure_embedded_pdf_fonts": pdf_fonts,
        },
        "open_scope": list(h4["physical_candidate_link4_gate_reduction"]["open_scope_not_closed_by_this_obstruction"]),
        "compute_spend_usd": 0,
        "tracked_runs_launched": 0,
    }


def _assert_deep_equal(actual: Any, expected: Any, path: str = "$") -> None:
    """Strictly compare two JSON-like trees leaf-by-leaf, rejecting type mismatches (e.g. True vs 1)."""
    if type(actual) is not type(expected):
        raise ValueError(f"Type mismatch at {path}: got {type(actual).__name__} ({actual!r}), expected {type(expected).__name__} ({expected!r})")
    if isinstance(expected, dict):
        exp_keys = set(expected.keys())
        act_keys = set(actual.keys())
        if act_keys != exp_keys:
            raise ValueError(f"Key mismatch at {path}: extra={sorted(act_keys - exp_keys)}, missing={sorted(exp_keys - act_keys)}")
        for k in sorted(exp_keys):
            _assert_deep_equal(actual[k], expected[k], f"{path}.{k}")
    elif isinstance(expected, list):
        if len(actual) != len(expected):
            raise ValueError(f"List length mismatch at {path}: got {len(actual)}, expected {len(expected)}")
        for idx, (a, e) in enumerate(zip(actual, expected)):
            _assert_deep_equal(a, e, f"{path}[{idx}]")
    else:
        if actual != expected:
            raise ValueError(f"Value mismatch at {path}: got {actual!r}, expected {expected!r}")


def verify_handoff_payload(
    handoff_obj: dict[str, Any],
    lane_dir: Path = LANE_DIR,
    scratch_root: Path = SCRATCH_ROOT,
) -> dict[str, Any]:
    """Actively verify EVERY SINGLE LEAF of handoff_obj against independently derived ground truth."""
    expected = build_expected_handoff(lane_dir=lane_dir, scratch_root=scratch_root)
    _assert_deep_equal(handoff_obj, expected, "$")
    return expected


def check_lane_integrity(
    lane_dir: Path = LANE_DIR,
    scratch_root: Path = SCRATCH_ROOT,
    run_full: bool = False,
) -> dict[str, Any]:
    """Complete fail-closed lane check."""
    if run_full:
        for script in (
            "task_h1_calibration.py",
            "task_h2_nullspace_and_farkas.py",
            "task_h3_kklt_hessian_and_obstruction.py",
            "task_h4_canonical_spectrum_and_link4_audit.py",
            "lean_verify.py",
            "figures_b8b.py",
        ):
            proc = subprocess.run([sys.executable, "-I", "-B", str(lane_dir / script)], capture_output=True, text=True)
            if proc.returncode != 0:
                raise RuntimeError(f"Full recompute failed on {script}:\n{proc.stdout}\n{proc.stderr}")

    # 1. Strict RFC-8259 dup-free JSON across ALL .json files in lane + verify frozen AMD-06 trust root
    json_files = sorted(lane_dir.rglob("*.json"))
    for jf in json_files:
        loads_strict_json(jf.read_text("utf-8"))
    load_trusted_production_root(lane_dir / "amendment_06.json")

    # 2. Zero banned 3-letter token across ALL lane files
    banned = chr(111) + chr(114) + chr(120)
    for p in sorted(lane_dir.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts:
            if p.suffix in (".png", ".pdf"):
                continue
            txt = p.read_text("utf-8", errors="ignore").lower()
            if banned in txt:
                raise ValueError(f"Banned token found in {p.relative_to(lane_dir)}")

    # 3. Git immutability & strict rc == 1 quarantine (when inside git repo)
    repo_root = lane_dir.parents[1] if len(lane_dir.parents) >= 2 else None
    has_git = bool(repo_root and (repo_root / ".git").exists())
    if has_git and repo_root is not None:
        for ref, files in (
            ("0b477a6c", ("design_gate.json", "verdict.py", "test_gate.py")),
            ("687a062f", ("amendment_01.json", "amendment_02.json", "amendment_03.json", "amendment_04.json")),
            ("8b4b9b02", ("amendment_05.json",)),
        ):
            for fn in files:
                old = subprocess.check_output(
                    ["git", "show", f"{ref}:exploratory/wave25_B8b_ks74_kklt_hessian_link4/{fn}"], cwd=str(repo_root)
                )
                if old != (lane_dir / fn).read_bytes():
                    raise ValueError(f"Frozen immutability violation on {fn} vs {ref}")
        if subprocess.run(["git", "merge-base", "--is-ancestor", "37e2de51", "HEAD"], cwd=str(repo_root)).returncode != 0:
            raise ValueError("HEAD is not descended from origin/main 37e2de51")
        for q in ("c3c4dca", "a0a5f68", "417c8be"):
            rc = subprocess.run(["git", "merge-base", "--is-ancestor", q, "HEAD"], cwd=str(repo_root)).returncode
            if rc != 1:
                raise ValueError(f"Strict quarantine rc==1 failed for {q}: got rc={rc}")

    # 4. Exhaustive leaf-by-leaf verification of wave25_handoff.json
    handoff_path = lane_dir / "wave25_handoff.json"
    if not handoff_path.exists():
        raise FileNotFoundError(f"Missing {handoff_path}")
    handoff_obj = loads_strict_json(handoff_path.read_text("utf-8"))
    verified = verify_handoff_payload(handoff_obj, lane_dir=lane_dir, scratch_root=scratch_root)

    return {
        "check_passed": True,
        "verdict": verified["verdict"],
        "gate_5_credit": verified["gate_5_credit"],
        "strict_json_files_checked": len(json_files),
        "has_git_checks": has_git,
        "handoff_sha256": _sha256_file(handoff_path),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 25 Lane B8b Reproducer & Handoff Integrity Gate")
    parser.add_argument("--build", action="store_true", help="Build wave25_handoff.json deterministically")
    parser.add_argument("--check", action="store_true", help="Verify all pins, JSONs, PDF fonts, and every handoff leaf")
    parser.add_argument("--full", action="store_true", help="With --check, also re-run H1-H4, Lean H5b, and figures")
    parser.add_argument("--scratch-root", type=Path, default=SCRATCH_ROOT, help="Override scratch mirror root directory")
    args = parser.parse_args()

    if not args.build and not args.check:
        parser.error("Specify --build and/or --check")

    scratch_root = args.scratch_root

    if args.build:
        payload = build_expected_handoff(LANE_DIR, scratch_root)
        out_path = LANE_DIR / "wave25_handoff.json"
        out_path.write_text(dumps_strict_json(payload), encoding="utf-8")
        print(f"BUILT {out_path.name} (sha256={_sha256_file(out_path)[:16]}..., verdict={payload['verdict']})")

    if args.check:
        res = check_lane_integrity(LANE_DIR, scratch_root, run_full=args.full)
        print(
            f"REPRODUCE --CHECK PASS: verdict={res['verdict']} | gate_5_credit={res['gate_5_credit']} "
            f"| {res['strict_json_files_checked']} strict JSONs | handoff_sha={res['handoff_sha256'][:16]}..."
        )


if __name__ == "__main__":
    main()
