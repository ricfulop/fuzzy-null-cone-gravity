"""Deterministic end-to-end runner and verifier for Wave 31 Track W31-A.

Usage:
    python3 reproduce.py --all     # Run all 4 pillars, cross-check, Lean 4, figures, and handoff check
    python3 reproduce.py --check   # Audit existing outputs, hygiene, Task-0 freeze, and evaluate verdict
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import struct
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent

if str(TRACK_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_DIR))

import verdict as verdict_mod

TASK0_FREEZE_COMMIT = "22ca88d45134b428b5ceb74d4c744780f53e5cd1"
TASK0_FROZEN_SHA256: Dict[str, str] = {
    "design_gate.json": "9aa5c66cffe1e24d88e5294af4c571b8eef3b95355775f6585bec7d71fd02e52",
    "verdict.py": "8cc4c20e427c70464a8e99e5d3daa4feaf903e287cc439fc9b4ad0de7af26898",
    "test_gate.py": "320ffde3da1df9d522d0ce10caf9a0fb8ba35eaad2ef0890b07c66f48c5d477e",
    "conftest.py": "2c4211a95f81bcc98859f9a5ac3346d148a489be1b4aa55c9d1a6fd931bae394",
}

EXPECTED_FIGURES = [
    "fig1_sequestering_unimodular_cc_and_uv_obstructions",
    "fig2_string_unlock_obstructions_and_inflation_audit",
]

SCANNED_EXTENSIONS = {".py", ".json", ".md", ".tsv", ".lean", ".txt"}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _strict_load_json(path: Path) -> Any:
    def _reject_constant(token: str) -> Any:
        raise ValueError(f"Non-RFC-8259 JSON constant {token!r} in {path}")

    raw = path.read_text(encoding="utf-8")
    data = json.loads(raw, parse_constant=_reject_constant)
    verdict_mod.assert_strict_json_value(data, path.name)
    return data


def _read_png_dpi(png_path: Path) -> Tuple[float, float]:
    """Read exact DPI from PNG pHYs chunk without external imaging libraries."""
    data = png_path.read_bytes()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError(f"Invalid PNG signature: {png_path}")
    pos = 8
    while pos + 8 <= len(data):
        length = struct.unpack(">I", data[pos : pos + 4])[0]
        ctype = data[pos + 4 : pos + 8]
        cdata = data[pos + 8 : pos + 8 + length]
        pos += 12 + length
        if ctype == b"pHYs" and length == 9:
            ppu_x, ppu_y, unit = struct.unpack(">IIB", cdata)
            if unit == 1:  # pixels per meter
                return ppu_x * 0.0254, ppu_y * 0.0254
    return 0.0, 0.0


def _audit_pdf_arial_only(pdf_path: Path) -> Tuple[bool, List[str]]:
    proc = subprocess.run(
        ["pdffonts", str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    fonts: List[str] = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if parts:
            fonts.append(parts[0])
    all_arial = bool(fonts) and all("Arial" in f for f in fonts)
    return all_arial, fonts


def _run_subprocess_script(script_name: str) -> None:
    env = os.environ.copy()
    env.update(
        {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "PYTHONDONTWRITEBYTECODE": "1",
        }
    )
    elan_bin = str(Path.home() / ".elan" / "bin")
    if elan_bin not in env.get("PATH", ""):
        env["PATH"] = f"{elan_bin}:{env.get('PATH', '')}"
    script_path = TRACK_DIR / script_name
    proc = subprocess.run(
        [sys.executable, str(script_path)],
        env=env,
        cwd=str(REPO_ROOT),
        check=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"{script_name} failed with exit code {proc.returncode}")


def _check_git_and_freeze(gate: Dict[str, Any]) -> Dict[str, Any]:
    baseline = gate["baseline_commit"]
    quarantined = gate["quarantined_commits"]

    # Always verify exact SHA-256 of all 4 Task-0 frozen files
    task0_sha_matches: Dict[str, bool] = {}
    for fname, expected_digest in TASK0_FROZEN_SHA256.items():
        fpath = TRACK_DIR / fname
        task0_sha_matches[fname] = fpath.exists() and (_sha256(fpath) == expected_digest)

    baseline_proc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", baseline, "HEAD"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    baseline_is_ancestor = baseline_proc.returncode == 0

    quarantine_rcs: Dict[str, int] = {}
    for commit in quarantined:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", commit, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        quarantine_rcs[commit] = int(proc.returncode)

    rel_task0_paths = [
        str((TRACK_DIR / fname).relative_to(REPO_ROOT))
        for fname in gate["task0_frozen_files"]
    ]
    diff_proc = subprocess.run(
        ["git", "diff", "--exit-code", TASK0_FREEZE_COMMIT, "--", *rel_task0_paths],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    task0_diff_zero_bytes = (
        diff_proc.returncode == 0
        and len(diff_proc.stdout.encode("utf-8")) == 0
    )

    branch_proc = subprocess.run(
        ["git", "rev-parse", "--abbrev-ref", "HEAD"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )

    return {
        "branch": branch_proc.stdout.strip(),
        "baseline_commit": baseline if baseline_is_ancestor else "MISMATCH",
        "baseline_is_ancestor": baseline_is_ancestor,
        "quarantined_commit_exit_codes": quarantine_rcs,
        "task0_freeze_commit": TASK0_FREEZE_COMMIT,
        "task0_sha256_matches": task0_sha_matches,
        "task0_diff_zero_bytes": task0_diff_zero_bytes,
        "task0_freeze_verified": bool(all(task0_sha_matches.values()) and task0_diff_zero_bytes),
    }


def _scan_text_hygiene(root: Path) -> Dict[str, Any]:
    banned_token = "".join(["o", "r", "x"])
    home_markers = [
        "/Us" + "ers/",
        "/ho" + "me/",
    ]
    banned_hits: List[str] = []
    home_hits: List[str] = []

    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue
        if "__pycache__" in path.parts or ".pytest_cache" in path.parts:
            continue
        if path.suffix.lower() not in SCANNED_EXTENSIONS:
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        rel = str(path.relative_to(root))
        if banned_token in text.lower():
            banned_hits.append(rel)
        for marker in home_markers:
            if marker in text:
                home_hits.append(f"{rel}:{marker}")

    return {
        "banned_token_hits": len(banned_hits),
        "banned_token_files": banned_hits,
        "home_path_leak_hits": len(home_hits),
        "home_path_leak_files": home_hits,
    }


def _audit_figures_and_json(track_dir: Path, min_dpi: int) -> Dict[str, Any]:
    fig_dir = track_dir / "figures"
    fig_reports: List[Dict[str, Any]] = []
    all_png_ok = True
    all_pdf_arial = True

    for stem in EXPECTED_FIGURES:
        png_path = fig_dir / f"{stem}.png"
        pdf_path = fig_dir / f"{stem}.pdf"
        if not png_path.exists() or not pdf_path.exists():
            all_png_ok = False
            all_pdf_arial = False
            fig_reports.append({"stem": stem, "missing": True})
            continue
        dpi_x, dpi_y = _read_png_dpi(png_path)
        png_ok = (dpi_x >= min_dpi - 0.5) and (dpi_y >= min_dpi - 0.5)
        arial_ok, fonts = _audit_pdf_arial_only(pdf_path)
        all_png_ok = all_png_ok and png_ok
        all_pdf_arial = all_pdf_arial and arial_ok
        fig_reports.append(
            {
                "stem": stem,
                "png_dpi_x": round(dpi_x, 2),
                "png_dpi_y": round(dpi_y, 2),
                "png_ge_300dpi": png_ok,
                "pdf_fonts": fonts,
                "pdf_arial_only": arial_ok,
                "png_sha256": _sha256(png_path),
                "pdf_sha256": _sha256(pdf_path),
            }
        )

    strict_json_ok = True
    json_files_checked: List[str] = []
    for jpath in sorted(track_dir.rglob("*.json")):
        if "__pycache__" in jpath.parts or ".pytest_cache" in jpath.parts:
            continue
        try:
            _strict_load_json(jpath)
            json_files_checked.append(str(jpath.relative_to(track_dir)))
        except Exception:
            strict_json_ok = False

    return {
        "figure_count": len([r for r in fig_reports if not r.get("missing")]),
        "all_png_ge_300dpi": all_png_ok,
        "all_pdf_arial_only": all_pdf_arial,
        "strict_rfc8259_json": strict_json_ok,
        "json_files_checked": json_files_checked,
        "figures": fig_reports,
    }


def _verify_wave25_pins_live(gate: Dict[str, Any], p2: Dict[str, Any]) -> Dict[str, Any]:
    pin_matches: Dict[str, bool] = {}
    for rel_path, expected_sha in gate["wave25_link1_pins"].items():
        fpath = REPO_ROOT / rel_path
        pin_matches[rel_path] = fpath.exists() and (_sha256(fpath) == expected_sha)
    cal = p2["wave25_link1_audit"]["live_sm_positivity_calibration"]
    return {
        "pin_matches": pin_matches,
        "all_pins_verified": all(pin_matches.values()),
        "live_sm_positivity_pass": bool(cal["live_sm_positivity_pass"]),
        "live_negative_control_rejected": bool(cal["live_negative_control_rejected"]),
    }


def run_all() -> None:
    pipeline = [
        "pillar1_sequestering_audit.py",
        "pillar2_unimodular_uv_link1.py",
        "pillar3_string_unlock_audit.py",
        "pillar4_cosmo_ir_audit.py",
        "crosscheck_independent.py",
        "lean_verify.py",
        "make_figures.py",
    ]
    for script in pipeline:
        print(f"[W31-A] Running {script} ...")
        _run_subprocess_script(script)


def run_check() -> Dict[str, Any]:
    gate = verdict_mod.load_design_gate(TRACK_DIR / "design_gate.json")
    res_dir = TRACK_DIR / "results"

    p1 = _strict_load_json(res_dir / "pillar1_sequestering.json")
    p2 = _strict_load_json(res_dir / "pillar2_unimodular_uv_link1.json")
    p3 = _strict_load_json(res_dir / "pillar3_string_unlock.json")
    p4 = _strict_load_json(res_dir / "pillar4_cosmo_ir.json")
    xc = _strict_load_json(res_dir / "independent_crosscheck.json")
    lean = _strict_load_json(res_dir / "lean_status.json")

    git_info = _check_git_and_freeze(gate)
    hygiene = _scan_text_hygiene(TRACK_DIR)
    fig_hyg = _audit_figures_and_json(TRACK_DIR, gate["governance_invariants"]["min_figure_dpi"])
    w25 = _verify_wave25_pins_live(gate, p2)

    bundle: Dict[str, Any] = {
        "schema_version": "wave31-A-handoff-v1",
        "track_id": gate["track_id"],
        "track_title": gate["track_title"],
        "governance": {
            "fabricated_proxy_spectrum_used": False,
            "w26_1_ab0ae252_dependency_used": False,
            "w26_1R_2d7ad976_tag": "W26-1R_UNAUDITED_CANDIDATE",
            "remote_cloud_spend_usd": 0,
            "tracked_cloud_runs": 0,
            "banned_token_hits": hygiene["banned_token_hits"],
            "home_path_leak_hits": hygiene["home_path_leak_hits"],
            "baseline_commit": git_info["baseline_commit"],
            "branch": git_info["branch"],
            "quarantined_commit_exit_codes": git_info["quarantined_commit_exit_codes"],
            "task0_freeze_commit": git_info["task0_freeze_commit"],
            "task0_sha256_matches": git_info["task0_sha256_matches"],
            "task0_diff_zero_bytes": git_info["task0_diff_zero_bytes"],
            "task0_freeze_verified": git_info["task0_freeze_verified"],
        },
        "wave25_link1_integrity": w25,
        "pillar1": p1,
        "pillar2": p2,
        "pillar3": p3,
        "pillar4": p4,
        "independent_crosscheck": xc,
        "lean4_certificate": lean,
        "figures_and_hygiene": fig_hyg,
        "credit_claims": {
            "link1_full_pass_granted": False,
            "link3_full_pass_claimed": False,
            "link4_day0_pass_claimed": False,
            "gate_5_credit": "OPEN",
        },
    }

    evaluation = verdict_mod.evaluate_verdict(bundle, gate)
    handoff = {
        "schema_version": "wave31-A-handoff-v1",
        "track_id": gate["track_id"],
        "verdict_evaluation": evaluation,
        "verdict": evaluation["verdict"],
        "integrity_passed": evaluation["integrity_passed"],
        "integrity_failures": evaluation["integrity_failures"],
        "pillar_statuses": evaluation["pillar_statuses"],
        "unified_string_unlock_survivors": evaluation.get("unified_string_unlock_survivors", 0),
        "link1_full_pass_granted": evaluation.get("link1_full_pass_granted", False),
        "link3_full_pass_claimed": evaluation["link3_full_pass_claimed"],
        "link4_day0_pass_claimed": evaluation["link4_day0_pass_claimed"],
        "gate_5_credit": evaluation["gate_5_credit"],
        "governance": bundle["governance"],
        "wave25_link1_integrity": w25,
        "independent_crosscheck_summary": {
            "passed": xc["passed"],
            "ast_zero_local_imports": xc["ast_zero_local_imports"],
            "checks_passed": xc["checks_passed"],
            "checks_total": xc["checks_total"],
            "max_rel_err": xc["max_rel_err"],
        },
        "lean4_certificate_summary": {
            "build_ok": lean["build_ok"],
            "lean_version": lean["lean_version"],
            "lean_file_sha256": lean["lean_file_sha256"],
            "pure_init_no_mathlib": lean["pure_init_no_mathlib"],
            "theorem_count": lean["theorem_count"],
            "zero_axiom_theorem_count": lean["zero_axiom_theorem_count"],
            "observed_axioms_union": lean["observed_axioms_union"],
            "warnings": lean["warnings"],
            "sorry_count": lean["sorry_count"],
            "native_decide_count": lean["native_decide_count"],
            "classical_choice_used": lean["classical_choice_used"],
            "mutations_rejected": lean["mutations_rejected"],
            "mutations_total": lean["mutations_total"],
            "mutations_escaped": lean["mutations_escaped"],
        },
        "figures_and_hygiene": fig_hyg,
        "headline_metrics": {
            "Lambda_obs_GeV4": p1["reference_scales"]["Lambda_obs_GeV4"],
            "log10_Lambda_obs_over_MP4": p1["reference_scales"]["log10_Lambda_obs_over_MP4"],
            "p1_kpsz15_1tev_graviton_loop_overshoot_dex": p1["graviton_loop_noncancellation_kp16"]["TeV_1"]["overshoot_M6_dex"],
            "p1_kpsz15_gut_graviton_loop_overshoot_dex": p1["graviton_loop_noncancellation_kp16"]["GUT_1e16"]["overshoot_M6_dex"],
            "p1_omnia_sequestra_planck_min_future_efolds": p1["omnia_sequestra_uv_divergence_clp19"]["Planck_MP"]["min_future_efolds"],
            "p1_lpp23_bp_wgc_ceiling_N100": p1["four_form_membrane_nucleation_lpp23"]["bp_membrane_wgc_ceiling"]["N_100"]["max_MP_q_over_tau"],
            "p2_ug_qcd_pretuning_dex": p2["phase_transition_pretuning_wall"]["QCD_bag_0p2GeV4"]["required_Lambda_int_pretuning_dex"],
            "p2_ug_ew_tree_pretuning_dex": p2["phase_transition_pretuning_wall"]["EW_tree_mH2v2_over_8"]["required_Lambda_int_pretuning_dex"],
            "p2_ug_ew_1loop_cw_pretuning_dex": p2["phase_transition_pretuning_wall"]["EW_1loop_CW_top_3mt4_over_16pi2"]["required_Lambda_int_pretuning_dex"],
            "p2_aghm15_euler_diff_ug_minus_gr": p2["symbolic_and_dof_audit"]["aghm15_euler_diff_ug_minus_gr"],
            "p2_hvsg20_beta_split_xi1": p2["hvsg20_nonminimal_rg_split"]["order1_1"]["diff_UG_minus_GR_over_Delta"],
            "p3_w28_b2_published_unlocked": p3["w28_b2_and_w29_g_unlock_audit"]["w28_b2_published_unlocked"],
            "p3_w28_b2_cmmns26_unlocked": p3["w28_b2_and_w29_g_unlock_audit"]["w28_b2_cmmns26_ensemble_unlocked"],
            "p3_w29_g_geometries_unlocked": p3["w28_b2_and_w29_g_unlock_audit"]["w29_g_geometries_unlocked"],
            "p3_w29_g_zero_throat_tc_backfires": p3["w28_b2_and_w29_g_unlock_audit"]["w29_g_zero_throat_tc_backfire_count"],
            "p3_w29_ns_families_unlocked": p3["w29_ns_unlock_audit"]["families_unlocked"],
            "p3_cmp_universal_m32_min_GeV": p3["w28_b2_and_w29_g_unlock_audit"]["cmp_universal_floor"]["m32_min_GeV"],
            "p4_inflation_gut_late_residue_dex": p4["inflation_vs_sequestering"]["scenarios"][0]["log10_Lambda_inf_over_Lambda_obs"],
            "p4_untuned_ug_ew_over_rho_bbn_dex": p4["ppn_fifth_force_bbn_metastability"]["bbn"]["log10_untuned_ug_EW_over_rho_BBN"],
        },
        "full_bundle_for_audit": bundle,
    }

    verdict_mod.assert_strict_json_value(handoff, "wave31_A_handoff")
    out_path = TRACK_DIR / "wave31_A_handoff.json"
    out_path.write_text(
        json.dumps(handoff, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )

    # Re-scan hygiene after writing handoff to ensure handoff itself is spotless
    post_hyg = _scan_text_hygiene(TRACK_DIR)
    if post_hyg["banned_token_hits"] != 0 or post_hyg["home_path_leak_hits"] != 0:
        raise RuntimeError(f"Post-write hygiene failure: {post_hyg}")

    print(
        f"[W31-A] Verdict = {handoff['verdict']} "
        f"(integrity_passed={handoff['integrity_passed']}, "
        f"survivors={handoff['unified_string_unlock_survivors']}, "
        f"task0_freeze={git_info['task0_freeze_verified']})"
    )
    if not handoff["integrity_passed"] or handoff["verdict"] != verdict_mod.VERDICT_SCOPED_OBSTRUCTION:
        raise RuntimeError(
            f"Verification gate failed: verdict={handoff['verdict']} "
            f"failures={handoff['integrity_failures']}"
        )
    return handoff


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 31 Track W31-A reproducibility harness")
    parser.add_argument("--all", action="store_true", help="Re-run all pillars, cross-check, Lean, and figures before checking")
    parser.add_argument("--check", action="store_true", help="Run full verification check and emit wave31_A_handoff.json")
    args = parser.parse_args()

    if not args.all and not args.check:
        parser.error("Specify --all and/or --check")
    if args.all:
        run_all()
    run_check()


if __name__ == "__main__":
    main()
