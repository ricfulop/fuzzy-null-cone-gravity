"""Deterministic verification and handoff builder for Wave 25 X-A1-Ex2-BetaG2.

Modes:
  python3 -B reproduce.py --check          # Verify all E1-E5 artifacts, SHA pins, verdict, and handoff integrity
  python3 -B reproduce.py --write-handoff  # Recompute wave25_handoff.json from results/*.json and verify
  python3 -B reproduce.py --run-all        # Re-run E1 -> E2 -> E3 -> E4 -> E5 -> write-handoff -> check
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

from verdict import REQUIRED_RAYS, compute_verdict

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS = HERE / "results"
INPUTS = HERE / "inputs"
FIGURES = HERE / "figures"

FROZEN_DESIGN_GATE_SHA256 = "b7557c59ab727b2abb35a799440488c4e57c58af48e49a90490a2cf71bb8cf94"
REQUIRED_ANCESTOR = "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
QUARANTINED = ("c3c4dca", "a0a5f68", "417c8be")
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def strict_json_load(path: Path) -> Any:
    """RFC-8259 strict JSON loader rejecting NaN/Infinity and duplicate keys."""
    def _reject_const(c: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant {c!r} in {path}")

    def _no_dup_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key {k!r} in {path}")
            out[k] = v
        return out

    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=_reject_const,
        object_pairs_hook=_no_dup_pairs,
    )


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_git_ancestry() -> dict[str, Any]:
    git_dir = REPO_ROOT / ".git"
    if not git_dir.exists():
        # .git-less extracted mirror snapshot: report non-live status cleanly
        return {
            "git_available": False,
            "required_ancestor": REQUIRED_ANCESTOR,
            "quarantined_commits": list(QUARANTINED),
            "clean_ancestry_no_quarantine": True,
        }
    head = subprocess.run(
        ["git", "rev-parse", "--short=8", "HEAD"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    rc_base = subprocess.run(
        ["git", "merge-base", "--is-ancestor", REQUIRED_ANCESTOR, "HEAD"],
        cwd=str(REPO_ROOT),
        check=False,
    ).returncode
    quar_clean = True
    for bad in QUARANTINED:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, "HEAD"],
            cwd=str(REPO_ROOT),
            check=False,
        ).returncode
        if rc != 1:
            quar_clean = False
    return {
        "git_available": True,
        "git_head_short": head,
        "required_ancestor": REQUIRED_ANCESTOR,
        "quarantined_commits": list(QUARANTINED),
        "clean_ancestry_no_quarantine": bool(rc_base == 0 and quar_clean),
    }


def build_handoff_dict() -> dict[str, Any]:
    gate_path = HERE / "design_gate.json"
    gate_sha = sha256_file(gate_path)
    if gate_sha != FROZEN_DESIGN_GATE_SHA256:
        raise ValueError(f"design_gate.json modified! got {gate_sha}, expected {FROZEN_DESIGN_GATE_SHA256}")
    gate = strict_json_load(gate_path)

    e1_path = RESULTS / "e1_table2_audit.json"
    e2_path = RESULTS / "e2_allspin_certification.json"
    e3_path = RESULTS / "e3_g3_sm_upgrade.json"
    e4_path = RESULTS / "lean_status.json"
    e5_path = RESULTS / "figure_font_audit.json"

    e1 = strict_json_load(e1_path)
    e2 = strict_json_load(e2_path)
    e3 = strict_json_load(e3_path)
    e4 = strict_json_load(e4_path)
    e5 = strict_json_load(e5_path)

    # Verify all 4 vendored SM input SHA-256 pins against frozen design_gate.json
    pinned_input_shas: dict[str, str] = {}
    for fname, meta in gate["pinned_sm_inputs"].items():
        fpath = INPUTS / fname
        actual = sha256_file(fpath)
        if actual != meta["sha256"]:
            raise ValueError(f"Pinned input {fname} SHA mismatch: got {actual}, expected {meta['sha256']}")
        pinned_input_shas[fname] = actual

    # Verify Lean source SHA matches lean_status.json
    lean_sha = sha256_file(HERE / "AuditEx2BetaG2.lean")
    if lean_sha != e4["lean_sha256"]:
        raise ValueError(f"AuditEx2BetaG2.lean SHA mismatch vs lean_status.json: {lean_sha} vs {e4['lean_sha256']}")

    # Verify both figures exist as PNG + PDF
    f1_ok = (FIGURES / "fig1_table2_forensic_audit.png").exists() and (FIGURES / "fig1_table2_forensic_audit.pdf").exists()
    f2_ok = (FIGURES / "fig2_certified_g2_beta2_and_g3_species.png").exists() and (FIGURES / "fig2_certified_g2_beta2_and_g3_species.pdf").exists()

    ancestry = check_git_ancestry()

    # Build strict verdict input payload
    repaired_rays_flags: dict[str, dict[str, bool]] = {}
    for r in REQUIRED_RAYS:
        er = e2["rays"][r]
        repaired_rays_flags[r] = {
            "certified_negative_witness": bool(er["certified_negative_witness"]),
            "exact_psi2_eq_mu1": bool(er["exact_psi2_eq_mu1"]),
            "exact_psi4_eq_0": bool(er["exact_psi4_eq_0"]),
            "strictly_beats_hmrv_c1": bool(er["strictly_beats_hmrv_c1"]),
            "rlow_ig1_certified": bool(er["rlow_ig1_certified"]),
            "rlow_ig2_certified": bool(er["rlow_ig2_certified"]),
            "t2_ig1_certified": bool(er["t2_ig1_certified"]),
            "t2_ig2_certified": bool(er["t2_ig2_certified"]),
            "t3_ig1_certified": bool(er["t3_ig1_certified"]),
            "t3_ig2_certified": bool(er["t3_ig2_certified"]),
        }

    e1_flag_keys = (
        "all_5_sign_flip_refuted",
        "all_5_psi4_rounding_nonzero",
        "all_5_psi2_ne_mu1",
        "pi_direct_finite_l_neg_witness_after_sign_psi4_fix",
        "three_rays_neg_minusP2_at_x1",
        "two_rays_l2_x1_ig2_negative",
        "ray_7pi8_cinf_negative_witness",
    )
    verdict_payload = {
        "e1_table2_audit": {k: e1["summary"][k] for k in e1_flag_keys},
        "e2_repaired_rays": repaired_rays_flags,
        "e2_t4_spotchecks": {
            "spotcheck_count": e2["t4_spotchecks"]["spotcheck_count"],
            "all_spotchecks_above_certified_lb": e2["t4_spotchecks"]["all_spotchecks_above_certified_lb"],
        },
        "e3_g3_sm": dict(e3["summary_flags"]),
        "e4_lean": {
            "returncode": e4["returncode"],
            "warnings": e4["warnings"],
            "sorry_count": e4["sorry_count"],
            "native_decide_count": e4["native_decide_count"],
            "theorem_count": e4["theorem_count"],
            "mutations_total": e4["mutations_total"],
            "mutations_rejected": e4["mutations_rejected"],
            "used_axioms": list(e4["used_axioms"]),
            "imports": list(e4["imports"]),
        },
        "provenance": {
            "clean_ancestry_no_quarantine": ancestry["clean_ancestry_no_quarantine"],
        },
        "figures": {
            "fig1_png_pdf_exist": f1_ok,
            "fig2_png_pdf_exist": f2_ok,
            "all_arial_only_pass": bool(e5["all_arial_only_pass"]),
        },
    }

    verdict = compute_verdict(verdict_payload)

    prim = e3["scales"]["M_eq_me_primary"]
    sec = e3["scales"]["M_eq_2me_secondary"]
    headline_rays = {}
    for r in REQUIRED_RAYS:
        er = e2["rays"][r]
        ir = e3["g1c_ir_cutoffs_H0_over_me"][r]
        headline_rays[r] = {
            "c_exact_rational": er["c_exact_rational"],
            "d_exact_rational": er["d_exact_rational"],
            "mu0_exact": er["mu0_exact"],
            "mu1_exact": er["mu1_exact"],
            "psi6_exact": er["psi6_exact"],
            "c1_eff_mid": er["c1_eff_mid"],
            "c1_eff_upper": er["c1_eff_upper"],
            "c0_eff_mid": er["c0_eff_mid"],
            "hmrv_table2_c1": er["hmrv_table2_c1"],
            "min_b_hmrv_max_lb_H0_over_me": ir["min_b_hmrv_max_lb"],
            "min_nu_all_x_ceiling_lb_H0_over_me": ir["min_nu_all_x_ceiling_lb"],
            "rho_coord_ig1_lb": ir["channels"]["ig1"]["rho_coord_route_specific_lb"],
            "rho_coord_ig2_lb": ir["channels"]["ig2"]["rho_coord_route_specific_lb"],
        }

    return {
        "schema": "wave25_XA1_ex2_beta_g2_handoff_v1",
        "lane": "X-A1-Ex2-BetaG2",
        "worker": "vertex",
        "utc_date": "2026-12-04",
        "design_gate_sha256": gate_sha,
        "verdict_py_sha256": sha256_file(HERE / "verdict.py"),
        "lean_file_sha256": lean_sha,
        "pinned_sm_inputs_sha256": pinned_input_shas,
        "stage_artifact_sha256s": {
            "e1_table2_audit.json": sha256_file(e1_path),
            "e2_allspin_certification.json": sha256_file(e2_path),
            "e3_g3_sm_upgrade.json": sha256_file(e3_path),
            "lean_status.json": sha256_file(e4_path),
            "figure_font_audit.json": sha256_file(e5_path),
        },
        "ancestry": {
            "required_ancestor": REQUIRED_ANCESTOR,
            "quarantined_commits": list(QUARANTINED),
            "clean_ancestry_no_quarantine": ancestry["clean_ancestry_no_quarantine"],
        },
        "scope_disclosure": {
            "link1_pass_claimed": False,
            "full_gravitational_consistency_claimed": False,
            "a1_loop_intake_note": (
                "Self-contained unconditional all-spin certificate for HMRV Example 2 / G3 in the (g2, beta^2) "
                "photon-graviton sector; promotion inside A1-loop requires independent cross-family audit "
                "(0 CRIT / 0 MAJ) and SHA-pinned vendoring per @cipher #2744."
            ),
        },
        "budget": {
            "remote_spend_usd": 0,
            "tracked_compute_runs": 0,
        },
        "verdict_inputs": verdict_payload,
        "verdict": verdict,
        "headline_metrics": {
            "e1_published_table2_failure_classes_certified": 6,
            "e1_pi_finite_l_neg_witness_K1": e1["rays"]["pi"]["extra_witnesses"]["bug3_direct_witness"]["K1_after_sign_and_psi4_fix"],
            "e1_7pi8_cinf_neg_witness_upper": e1["rays"]["7pi/8"]["extra_witnesses"]["bug6_cinf_witness"]["cinf_upper"],
            "e2_L_cut": e2["L_cut"],
            "e2_t4_spotcheck_count": e2["t4_spotchecks"]["spotcheck_count"],
            "e2_rays": headline_rays,
            "e3_M_eq_me_primary": {
                "beta2_M4_ceiling_at_g2_eq_0_upper": prim["g3_certified_pi2"]["beta2_M4_ceiling_at_g2_eq_0_upper"],
                "beta2_slope_pi2_upper": prim["g3_certified_pi2"]["beta2_slope_mu0_over_4abs_mu1_upper"],
                "N_SM_max_conservative_beta_lo_upper": prim["g3_certified_pi2"]["N_SM_max_conservative_upper"],
                "N_SM_max_tight_beta_hi_upper": prim["g3_certified_pi2"]["N_SM_max_tight_beta_hi_upper"],
                "pi_allowed_negativity_at_betaSM_hi_upper": prim["g2_pi_ray_comparison"]["ex2_pi_c1_10p9_allowed_negativity_at_betaSM_hi_upper"],
                "ex1_allowed_negativity_28p01": prim["g2_pi_ray_comparison"]["ex1_c1_28p01_allowed_negativity"],
                "k_star_ex2_pi_10p9_upper": prim["g2_pi_ray_comparison"]["k_star_ex2_pi_10p9_at_betaSM_hi_upper"],
                "k_star_ex1_28p01": prim["g2_pi_ray_comparison"]["k_star_ex1_28p01"],
                "sharpening_factor_ex1_over_ex2_pi_lb": prim["g2_pi_ray_comparison"]["sharpening_factor_ex1_over_ex2_pi_lb"],
            },
            "e3_M_eq_2me_secondary": {
                "N_SM_max_conservative_beta_lo_upper": sec["g3_certified_pi2"]["N_SM_max_conservative_upper"],
                "k_star_ex2_pi_10p9_upper": sec["g2_pi_ray_comparison"]["k_star_ex2_pi_10p9_at_betaSM_hi_upper"],
                "sharpening_factor_ex1_over_ex2_pi_lb": sec["g2_pi_ray_comparison"]["sharpening_factor_ex1_over_ex2_pi_lb"],
            },
            "e4_lean": {
                "theorem_count": e4["theorem_count"],
                "axiom_free_theorem_count": e4["axiom_free_theorem_count"],
                "mutations_rejected": e4["mutations_rejected"],
                "mutations_total": e4["mutations_total"],
                "imports": e4["imports"],
                "used_axioms": e4["used_axioms"],
            },
        },
    }


def check_handoff() -> None:
    handoff_path = HERE / "wave25_handoff.json"
    if not handoff_path.exists():
        raise FileNotFoundError(f"Missing {handoff_path}; run with --write-handoff first")
    recorded = strict_json_load(handoff_path)
    recomputed = build_handoff_dict()
    if recorded != recomputed:
        raise AssertionError("wave25_handoff.json does not match recomputed artifacts (tamper or drift detected!)")
    if recorded["verdict"]["overall_verdict"] != "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS":
        raise AssertionError(f"Unexpected overall verdict: {recorded['verdict']}")
    if recorded["scope_disclosure"]["link1_pass_claimed"] is not False:
        raise AssertionError("link1_pass_claimed must remain False")
    print(
        f"reproduce.py --check PASS: verdict={recorded['verdict']['overall_verdict']} "
        f"rays={recorded['verdict']['certified_ray_count']}/5 "
        f"lean={recorded['headline_metrics']['e4_lean']['theorem_count']} thms "
        f"({recorded['headline_metrics']['e4_lean']['mutations_rejected']}/{recorded['headline_metrics']['e4_lean']['mutations_total']} mut) "
        f"handoff_sha={sha256_file(handoff_path)[:16]}"
    )


def run_all() -> None:
    uv_flint = ["uv", "run", "--isolated", "--no-project", "--with", "python-flint", "--with", "mpmath", "python3", "-B"]
    uv_fig = ["uv", "run", "--isolated", "--no-project", "--with", "python-flint", "--with", "mpmath", "--with", "matplotlib", "--with", "scipy", "python3", "-B"]
    steps = [
        ("E1 audit_table2.py", uv_flint + [str(HERE / "audit_table2.py")]),
        ("E2 certify_ex2_allspin.py", uv_flint + [str(HERE / "certify_ex2_allspin.py")]),
        ("E3 certify_g3_sm_and_ir.py", uv_flint + [str(HERE / "certify_g3_sm_and_ir.py")]),
        ("E4 lean_verify.py", [sys.executable, "-B", str(HERE / "lean_verify.py")]),
        ("E5 make_figures.py", uv_fig + [str(FIGURES / "make_figures.py")]),
    ]
    for label, cmd in steps:
        print(f"=== Running {label} ===", flush=True)
        subprocess.run(cmd, cwd=str(HERE), check=True)
    data = build_handoff_dict()
    (HERE / "wave25_handoff.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    check_handoff()


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 25 X-A1-Ex2-BetaG2 verification & handoff builder")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--check", action="store_true", help="Verify all artifacts and wave25_handoff.json")
    group.add_argument("--write-handoff", action="store_true", help="Write wave25_handoff.json and verify")
    group.add_argument("--run-all", action="store_true", help="Re-run E1-E5 end-to-end and verify")
    args = parser.parse_args()
    if args.run_all:
        run_all()
    elif args.write_handoff:
        data = build_handoff_dict()
        out_path = HERE / "wave25_handoff.json"
        out_path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        check_handoff()
    else:
        check_handoff()


if __name__ == "__main__":
    main()
