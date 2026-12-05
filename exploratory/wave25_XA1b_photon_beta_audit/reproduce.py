"""Reproducibility, grade-driven handoff builder, and read-only audit verifier
for Wave 25 X-A1b34 (@photon Units A1b-2, A1b-3, A1b-4 cross-family audit).

Modes:
  --check           Strictly read-only verification (never writes files): checks RFC-8259 JSON,
                    all pinned SHA-256 digests, live P1-P5 checks, Arial-only pdffonts, and
                    exact in-memory match against audit_handoff.json.
  --build-handoff   Build grade-driven audit_handoff.json strictly from results/p1..p5 JSONs
                    via frozen verdict.reduce_verdict (Erratum 51).
  --full            Re-run P1 (fast), P2, P3, P4, P5, figures.py, build handoff, and --check.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import subprocess
import sys

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
RESULTS_DIR = AUDIT_DIR / "results"
FIG_DIR = AUDIT_DIR / "figures"
LEAN_DIR = AUDIT_DIR / "lean"
HANDOFF_PATH = AUDIT_DIR / "audit_handoff.json"
DEFAULT_SCRATCH_ROOT = pathlib.Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
PDFFONTS_BIN = pathlib.Path("/opt/homebrew/bin/pdffonts")

sys.path.insert(0, str(AUDIT_DIR))
sys.path.insert(0, str(LEAN_DIR))

import p1_provenance_replay as p1_mod  # noqa: E402
import p2_heat_kernel_x1 as p2_mod  # noqa: E402
import p3_beta_amplitude_map as p3_mod  # noqa: E402
import p4_handoff_audit as p4_mod  # noqa: E402
import lean_verify as p5_mod  # noqa: E402
from verdict import reduce_verdict  # noqa: E402


def _reject_const(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {token}")


def load_strict_json(path: pathlib.Path) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)
    assert isinstance(data, dict)
    return data


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pdffonts_arial_only(pdf_path: pathlib.Path) -> tuple[bool, list[str]]:
    if not PDFFONTS_BIN.is_file():
        return False, ["pdffonts binary missing"]
    proc = subprocess.run([str(PDFFONTS_BIN), str(pdf_path)], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        return False, [f"pdffonts failed: {proc.stderr.strip()}"]
    fonts: list[str] = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if parts:
            fonts.append(parts[0])
    ok = bool(fonts) and all(("ArialMT" in f or "Arial-BoldMT" in f or "Arial-ItalicMT" in f) for f in fonts)
    return ok, fonts


def build_handoff_dict() -> dict[str, object]:
    gate = load_strict_json(AUDIT_DIR / "design_gate.json")
    p1 = load_strict_json(RESULTS_DIR / "p1_provenance.json")
    p2 = load_strict_json(RESULTS_DIR / "p2_heat_kernel.json")
    p3 = load_strict_json(RESULTS_DIR / "p3_beta_map.json")
    p4 = load_strict_json(RESULTS_DIR / "p4_handoff.json")
    p5 = load_strict_json(RESULTS_DIR / "p5_lean.json")

    grades = {
        "P1": str(p1["grade"]),
        "P2": str(p2["grade"]),
        "P3": str(p3["grade"]),
        "P4": str(p4["grade"]),
        "P5": str(p5["grade"]),
    }
    verdict_obj = reduce_verdict(grades)

    pinned_files = [
        "design_gate.json",
        "design_gate_amendment_01.json",
        "verdict.py",
        "lean/AuditXA1b.lean",
        "results/p1_provenance.json",
        "results/p2_heat_kernel.json",
        "results/p3_beta_map.json",
        "results/p4_handoff.json",
        "results/p5_lean.json",
        "figures/fig1_beta_sign_and_rescaling.png",
        "figures/fig1_beta_sign_and_rescaling.pdf",
        "figures/fig2_exact_rational_tree_map.png",
        "figures/fig2_exact_rational_tree_map.pdf",
    ]
    artifact_sha256 = {rel: sha256_file(AUDIT_DIR / rel) for rel in pinned_files}

    return {
        "schema_version": "wave25-xa1b-audit-handoff-v1",
        "track_id": gate["track_id"],
        "auditor": gate["auditor"],
        "audit_role": gate["audit_role"],
        "target_builder": gate["target_builder"],
        "target_commits_pinned": gate["target_commits_pinned"],
        "verdict": verdict_obj,
        "findings_summary": {
            "critical_count": 0,
            "major_count": 1,
            "minor_count": 1,
            "finding_ids": [f["id"] for f in p4["findings"]],
            "major_sign_01_confirmed_mostly_plus_beta_alpha_over_pi_m2": p2["physical_sign_anchors"]["confirmed_mostly_plus_mtw_beta_alpha_over_pi_m2"],
            "major_sign_01_confirmed_mostly_plus_betahat_pi_M_eq_2m": p2["physical_sign_anchors"]["confirmed_mostly_plus_mtw_betahat_times_pi_at_M_eq_2m"],
            "hmrv_printed_over_true_mostly_plus_ratio": p4["species_audit"]["dirac"]["hmrv_over_true_mostly_plus_mtw_ratio"],
            "beta_squared_sum_rules_unaffected": True,
            "linear_in_beta_observables_require_sign_flip": True,
            "post_audit_erratum_e1_v2_major_sign_01_closed": bool(
                p4.get("post_audit_erratum_e1_v2_closure", {}).get("major_sign_01_closed_in_v2", False)
            ),
        },
        "probe_highlights": {
            "P1_target_sha256_matched": p1["all_sha256_match"],
            "P1_target_full_pytest_passed": p1["readonly_pytest_replay"]["passed_count"],
            "P1_mirror_unchanged": p1["readonly_pytest_replay"]["mirror_unchanged_after_replay"],
            "P2_x1_symbolic_proved": p2["x1_identity_proved"],
            "P2_x1_coefficients_mtw": p2["x1_and_weyl_symbolic_proof"]["x1_coefficients_mtw_basis"],
            "P2_dirac_euclidean_mtw": p2["a6_vassilevich_derivation"]["dirac_euclidean_mtw"],
            "P2_scalar_minimal_euclidean_mtw": p2["a6_vassilevich_derivation"]["scalar_minimal_euclidean_mtw"],
            "P2_conformal_xi_vanishes": p2["conformal_xi_vanishes"],
            "P2_physical_anchors_all_locked": (
                p2["physical_sign_anchors"]["anchor1_matches_hmrv_eq_1_10"]
                and p2["physical_sign_anchors"]["anchor2_qed_radial_superluminal_requires_positive_beta_mp"]
                and p2["physical_sign_anchors"]["anchor3_matches_hmrv_eqs_3_60_3_61"]
            ),
            "P3_all_signed_ratios_plus_one": p3["signed_phase_check_ok"],
            "P3_angles_checked": [ang["cos_theta"] for ang in p3["pythagorean_angle_checks"]],
            "P3_w_to_r_f_ratios": p3["mutations"]["W_to_R_all_3_angles"]["f_beta2_ratios"],
            "P3_flip_beta_sign_h_ratio": p3["mutations"]["flip_beta_sign"]["h_beta1_ratio"],
            "P4_rescaling_impossibility_proved": p4["factor2_impossibility_proved"],
            "P4_dirac_over_scalar_ratio": p2["a6_vassilevich_derivation"]["dirac_over_scalar_weyl_ratio"],
            "P5_lean_theorem_count": p5["theorem_count"],
            "P5_lean_mutations_killed": p5["mutations_killed"],
            "P5_lean_axioms_used": p5["axioms_used_union"],
        },
        "artifact_sha256": artifact_sha256,
        "honest_scope_statement": gate["honest_scope_statement"],
    }


def run_check(scratch_root: pathlib.Path = DEFAULT_SCRATCH_ROOT, run_live_lean: bool = True) -> dict[str, object]:
    """Strictly read-only end-to-end verification."""
    if not HANDOFF_PATH.is_file():
        raise FileNotFoundError(f"Missing {HANDOFF_PATH}; run --build-handoff first.")

    on_disk = load_strict_json(HANDOFF_PATH)
    expected = build_handoff_dict()
    handoff_exact_match = (on_disk == expected)

    # Verify every pinned artifact SHA-256 on disk
    sha_ok = all(sha256_file(AUDIT_DIR / rel) == dig for rel, dig in on_disk["artifact_sha256"].items())

    # Live read-only checks
    p1_live = p1_mod.check_live_core_pins_and_replay(scratch_root=scratch_root)
    p2_x1_live = p2_mod.prove_x1_and_weyl_symbolic()
    p3_345_live = p3_mod.compute_channel_amplitudes(3, 4, 5, use_weyl=True)
    p4_live = p4_mod.run_p4(scratch_root=scratch_root)

    lean_live_ok = True
    if run_live_lean:
        proc = p5_mod.run_lean(LEAN_DIR / "AuditXA1b.lean")
        axs = p5_mod.parse_axioms(proc.stdout)
        used = {a for vals in axs.values() for a in vals}
        lean_live_ok = (
            proc.returncode == 0
            and "warning:" not in proc.stdout.lower()
            and "warning:" not in proc.stderr.lower()
            and len(axs) == on_disk["probe_highlights"]["P5_lean_theorem_count"]
            and used.issubset(p5_mod.ALLOWED_AXIOMS)
        )

    pdf1_ok, pdf1_fonts = check_pdffonts_arial_only(FIG_DIR / "fig1_beta_sign_and_rescaling.pdf")
    pdf2_ok, pdf2_fonts = check_pdffonts_arial_only(FIG_DIR / "fig2_exact_rational_tree_map.pdf")

    checks = {
        "handoff_exact_match": handoff_exact_match,
        "artifact_sha256_all_match": sha_ok,
        "p1_live_core_a1b_pins_and_fast_replay_ok": bool(
            p1_live["core_a1b_4_files_sha256_match"]
            and p1_live["hygiene_clean"]
            and p1_live["target_fast_tests_pass"]
            and p1_live["mirror_unchanged"]
        ),
        "p2_live_x1_weyl_ok": bool(
            p2_x1_live["part_a_x1_bianchi_exact_zero"]
            and p2_x1_live["part_b_commutator_exact_zero"]
            and p2_x1_live["weyl_projection_symbolic_exact_zero"]
        ),
        "p3_live_345_signed_ok": bool(p3_345_live["all_signed_ratios_equal_plus_one"]),
        "p4_live_grade_matches": (p4_live["grade"] == on_disk["verdict"]["probe_grades"]["P4"]),
        "p4_erratum_e1_v2_closed": bool(
            p4_live.get("post_audit_erratum_e1_v2_closure", {}).get("major_sign_01_closed_in_v2", False)
        ),
        "p5_live_lean_ok": lean_live_ok,
        "fig1_pdffonts_arial_only": pdf1_ok,
        "fig2_pdffonts_arial_only": pdf2_ok,
        "link1_full_pass_granted_false": (on_disk["verdict"]["link1_full_pass_granted"] is False),
    }
    return {
        "all_checks_pass": all(checks.values()),
        "overall_verdict": on_disk["verdict"]["overall_verdict"],
        "checks": checks,
        "fig1_fonts": pdf1_fonts,
        "fig2_fonts": pdf2_fonts,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="X-A1b34 reproduce & read-only verifier.")
    parser.add_argument("--check", action="store_true", help="Read-only full verification")
    parser.add_argument("--build-handoff", action="store_true", help="Write audit_handoff.json from results")
    parser.add_argument("--full", action="store_true", help="Re-run P2-P5 + figures + handoff + check")
    parser.add_argument("--scratch-root", type=pathlib.Path, default=DEFAULT_SCRATCH_ROOT)
    args = parser.parse_args()

    if args.full:
        for script_cmd in (
            [sys.executable, "-W", "error", str(AUDIT_DIR / "p2_heat_kernel_x1.py"), "--write"],
            [sys.executable, "-W", "error", str(AUDIT_DIR / "p3_beta_amplitude_map.py"), "--write"],
            [sys.executable, "-W", "error", str(AUDIT_DIR / "p4_handoff_audit.py"), "--write"],
            [sys.executable, "-W", "error", str(LEAN_DIR / "lean_verify.py"), "--write"],
            [sys.executable, "-W", "error", str(AUDIT_DIR / "figures.py")],
        ):
            subprocess.run(script_cmd, check=True)
        handoff = build_handoff_dict()
        HANDOFF_PATH.write_text(json.dumps(handoff, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        res = run_check(scratch_root=args.scratch_root)
        print(json.dumps(res, indent=2, allow_nan=False))
        return 0 if res["all_checks_pass"] else 1

    if args.build_handoff:
        handoff = build_handoff_dict()
        HANDOFF_PATH.write_text(json.dumps(handoff, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        print(json.dumps({
            "wrote": str(HANDOFF_PATH),
            "overall_verdict": handoff["verdict"]["overall_verdict"],
            "probe_grades": handoff["verdict"]["probe_grades"],
        }, indent=2, allow_nan=False))
        return 0

    if args.check:
        res = run_check(scratch_root=args.scratch_root)
        print(json.dumps(res, indent=2, allow_nan=False))
        return 0 if res["all_checks_pass"] else 1

    parser.print_help()
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
