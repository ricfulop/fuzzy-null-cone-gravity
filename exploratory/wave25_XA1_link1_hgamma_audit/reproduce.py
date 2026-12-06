"""Unified reproducibility, provenance, and handoff builder for Wave 25 X-A1/A3a audit.

Usage:
  python3 -B reproduce.py --check     # Verify existing results, provenance, PDF fonts, and handoff
  python3 -B reproduce.py --run-all   # Regenerate all audits, Lean checks, figure, and handoff
  python3 -B reproduce.py --write-handoff  # Recompute and write wave25_handoff.json from results/
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

from verdict import REQUIRED_TASKS, evaluate_gate_payload

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS = HERE / "results"
FIGURES = HERE / "figures"
HANDOFF_PATH = HERE / "wave25_handoff.json"
GATE_PATH = HERE / "design_gate.json"
FINDINGS_PATH = HERE / "findings.tsv"

ALLOWED_PDF_FONTS = frozenset({"ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT"})


def _is_ancestor(anc: str, desc: str) -> bool:
    res = subprocess.run(
        ["git", "merge-base", "--is-ancestor", anc, desc],
        cwd=str(REPO_ROOT),
        capture_output=True,
    )
    return res.returncode == 0


def _rev_parse(ref: str) -> str:
    return subprocess.check_output(
        ["git", "rev-parse", ref], cwd=str(REPO_ROOT), text=True
    ).strip()


def check_provenance() -> dict[str, Any]:
    gate = json.loads(GATE_PATH.read_text(encoding="utf-8"))
    base_sha = gate["base_commit"]
    forbidden = gate["quarantine_forbidden_ancestors"]
    targets = {
        "audit_head": "HEAD",
        "photon_a1": gate["audited_builders"][0]["pinned_commits"]["a1_treekit"],
        "photon_a3a": gate["audited_builders"][0]["pinned_commits"]["a3a_fermion"],
        "photon_stress_followup": "4823678318",
        "cipher_gate": gate["audited_builders"][1]["pinned_commits"]["design_gate"],
        "cipher_g0": gate["audited_builders"][1]["pinned_commits"]["g0_exact_algebra"],
        "cipher_g1": gate["audited_builders"][1]["pinned_commits"]["g1_r_low"],
    }
    records: dict[str, Any] = {}
    all_clean = True
    for name, ref in targets.items():
        sha = _rev_parse(ref)
        on_base = _is_ancestor(base_sha, sha)
        bad = [q for q in forbidden if _is_ancestor(q, sha)]
        if not on_base or bad:
            all_clean = False
        records[name] = {
            "sha": sha,
            "descends_from_base": on_base,
            "quarantined_ancestors": bad,
        }
    photon_chain_ok = _is_ancestor(
        targets["photon_a1"], targets["photon_a3a"]
    ) and _is_ancestor(targets["photon_a3a"], targets["photon_stress_followup"])
    cipher_chain_ok = _is_ancestor(
        targets["cipher_gate"], targets["cipher_g0"]
    ) and _is_ancestor(targets["cipher_g0"], targets["cipher_g1"])
    return {
        "base_commit": base_sha,
        "all_commits_clean_and_non_quarantined": all_clean,
        "photon_chronology_chain_valid": photon_chain_ok,
        "cipher_frozen_gate_chronology_valid": cipher_chain_ok,
        "commits": records,
    }


def check_pdf_fonts(pdf_path: Path) -> dict[str, Any]:
    pdffonts_bin = "/opt/homebrew/bin/pdffonts"
    if not Path(pdffonts_bin).exists():
        pdffonts_bin = "pdffonts"
    out = subprocess.check_output([pdffonts_bin, str(pdf_path)], text=True)
    raw_fonts: list[str] = []
    base_fonts: list[str] = []
    for line in out.splitlines()[2:]:
        parts = line.split()
        if not parts:
            continue
        raw = parts[0]
        raw_fonts.append(raw)
        base = raw.split("+", 1)[1] if "+" in raw else raw
        base_fonts.append(base)
    non_arial = sorted(set(base_fonts) - ALLOWED_PDF_FONTS)
    return {
        "pdf_file": str(pdf_path.relative_to(HERE)),
        "raw_fonts": raw_fonts,
        "stripped_base_fonts": sorted(set(base_fonts)),
        "arial_only_pass": (len(base_fonts) > 0 and len(non_arial) == 0),
        "disallowed_fonts": non_arial,
    }


def load_findings_summary() -> dict[str, Any]:
    with FINDINGS_PATH.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    counts = {k: 0 for k in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")}
    for r in rows:
        sev = r["severity"]
        if sev not in counts:
            raise ValueError(f"Unknown severity {sev!r} in findings.tsv")
        counts[sev] += 1
    return {
        "total_rows": len(rows),
        "counts_by_severity": counts,
        "major_finding_ids": [r["finding_id"] for r in rows if r["severity"] == "MAJOR"],
        "minor_finding_ids": [r["finding_id"] for r in rows if r["severity"] == "MINOR"],
        "open_finding_ids": [r["finding_id"] for r in rows if r["severity"] == "OPEN"],
    }


def _compute_task_grades(
    t1: dict[str, Any],
    t1_la: dict[str, Any],
    t2: dict[str, Any],
    t3: dict[str, Any],
    t4: dict[str, Any],
    prov: dict[str, Any],
) -> dict[str, str]:
    # Compute every per-task grade strictly from measured results (Erratum 51)
    t1_ok = (
        t1["factorization_and_crossing"]["boson_a1"]["n_channel_checks"] == 3072
        and t1["factorization_and_crossing"]["boson_a1"]["max_rel_residue_error"] < 1e-24
        and t1["factorization_and_crossing"]["fermion_a3a"]["n_channel_checks"] == 10752
        and t1["factorization_and_crossing"]["fermion_a3a"]["max_rel_residue_error"] < 1e-24
        and t1["factorization_and_crossing"]["universal_internal_propagator_rule"]["all_6_classes_identical"]
        and t1["factorization_and_crossing"]["all_24_permutations_crossing_max_rel_err"] < 1e-24
        and t1["first_principles_attraction_proof"]["universal_gravitational_attraction_all_36_elastic_channels"]["n_channels_verified"] == 36
        and t1["first_principles_attraction_proof"]["universal_gravitational_attraction_all_36_elastic_channels"]["all_exact_forward_equal_plus_1"]
        and t1_la["n_points"] == 48
        and t1_la["max_rel_err_magnitude_vs_wigner_and_spinor"] < 1e-24
        and t1_la["max_rel_err_phi0_positive_real_attraction_all_thetas"] < 1e-24
        and abs(t1_la["forward_Tf_00_at_E1"] - 2.0) < 1e-12
        and abs(t1_la["forward_Tg_00_at_E1"] - 2.0) < 1e-12
        and prov["photon_chronology_chain_valid"]
        and prov["all_commits_clean_and_non_quarantined"]
    )
    t1_grade = "VERIFIED_PASS" if t1_ok else "FAIL"

    g0 = t2["g0_exact_algebra"]
    g0_ok = all(
        g0[k]["pass"]
        for k in ("G0a_int_phi", "G0b_int_phi_p2", "G0c_pole_constant", "G0d_bessel_asymptotics")
    )
    ladder_keys = ("28.0033", "28.01", "28.1", "29", "30")
    ig1_ladder_ok = all(
        t2["g1_ig1_bernstein_exact"]["ladder"][k]["all_certified_positive"]
        and t2["g1_ig1_bernstein_exact"]["ladder"][k]["n_certified_positive"] == 101
        for k in ladder_keys
    )
    ig2_ladder_ok = all(
        t2["g1_ig2_arb_exact"]["ladder"][k]["all_certified_positive"]
        and t2["g1_ig2_arb_exact"]["ladder"][k]["n_certified_positive"] == 199
        for k in ladder_keys
    )
    ig1_ctrl_ok = all(
        not t2["g1_ig1_bernstein_exact"]["controls"][k]["all_certified_positive"]
        for k in ("25", "27", "27.5")
    )
    ig2_ctrl_ok = all(
        (not t2["g1_ig2_arb_exact"]["controls"][k]["all_certified_positive"])
        and t2["g1_ig2_arb_exact"]["controls"][k]["first_failure"]["true_Ig2_strictly_negative"]
        for k in ("25", "27", "27.5")
    )
    t2_ok = (
        g0_ok
        and ig1_ladder_ok
        and ig2_ladder_ok
        and ig1_ctrl_ok
        and ig2_ctrl_ok
        and prov["cipher_frozen_gate_chronology_valid"]
    )
    t2_grade = "VERIFIED_PASS" if t2_ok else "FAIL"

    t3_core_ok = (
        t3["canonical_metric_expansion"]["matches_hmrv_footnote1"]
        and t3["explicit_kinematics_check"]["hmrv_eq_2_12_verified"]
        and t3["species_exact_table"]["QED_dirac"]["hmrv_eq_3_60_match"]
        and t3["species_exact_table"]["sQED_complex_scalar"]["hmrv_eq_3_61_match"]
        and t3["species_exact_table"]["W_boson_sector"]["hmrv_table3_match"]
        and t3["factor16_resolution"]["clash_resolved"]
    )
    t3_has_corrections = len(t3["factor16_resolution"]["cipher_gate_findings"]) > 0
    if not t3_core_ok:
        t3_grade = "FAIL"
    elif t3_has_corrections:
        t3_grade = "VERIFIED_WITH_CORRECTIONS"
    else:
        t3_grade = "VERIFIED_PASS"

    t4_ok = (
        t4["returncode"] == 0
        and t4["warnings"] == 0
        and t4["sorry_count"] == 0
        and t4["native_decide_count"] == 0
        and t4["axioms_subset_allowed"]
        and t4["mutations_rejected"] == t4["mutations_total"]
        and t4["mutations_total"] >= 4
    )
    t4_grade = "VERIFIED_PASS" if t4_ok else "FAIL"

    return {
        "T1_treekit_and_fermion_attraction": t1_grade,
        "T2_hmrv_g0_g1_r_low": t2_grade,
        "T3_hmrv_factor16_resolution": t3_grade,
        "T4_lean_formalization": t4_grade,
    }


def build_handoff_dict() -> dict[str, Any]:
    gate = json.loads(GATE_PATH.read_text(encoding="utf-8"))
    t1 = json.loads((RESULTS / "t1_treekit_audit.json").read_text(encoding="utf-8"))
    t1_la = json.loads((RESULTS / "t1_large_angle_stress_check.json").read_text(encoding="utf-8"))
    t2 = json.loads((RESULTS / "t2_hmrv_g0_g1_audit.json").read_text(encoding="utf-8"))
    t3 = json.loads((RESULTS / "t3_factor16_resolution.json").read_text(encoding="utf-8"))
    t4 = json.loads((RESULTS / "lean_status.json").read_text(encoding="utf-8"))
    prov = check_provenance()
    findings_sum = load_findings_summary()
    pdf_audit = check_pdf_fonts(FIGURES / "xa1_audit_summary.pdf")

    task_grades = _compute_task_grades(t1, t1_la, t2, t3, t4, prov)
    crit = findings_sum["counts_by_severity"]["CRITICAL"]
    maj = findings_sum["counts_by_severity"]["MAJOR"]
    gate_eval = evaluate_gate_payload({
        "task_grades": task_grades,
        "critical_findings_count": crit,
        "major_findings_count": maj,
    })

    return {
        "schema": "wave25_XA1_link1_hgamma_audit_handoff_v1",
        "lane": gate["lane"],
        "auditor_handle": gate["auditor_handle"],
        "auditor_model_family": gate["auditor_model_family"],
        "base_commit": gate["base_commit"],
        "branch": gate["branch"],
        "mirror_slug": gate["mirror_slug"],
        "remote_spend_usd": 0,
        "verdict_summary": gate_eval,
        "severity_tally": findings_sum["counts_by_severity"],
        "major_finding_ids": findings_sum["major_finding_ids"],
        "minor_finding_ids": findings_sum["minor_finding_ids"],
        "open_finding_ids": findings_sum["open_finding_ids"],
        "headline_metrics": {
            "t1_boson_channel_checks": t1["factorization_and_crossing"]["boson_a1"]["n_channel_checks"],
            "t1_boson_nonzero_amplitudes": t1["factorization_and_crossing"]["boson_a1"]["n_nonzero_amplitudes"],
            "t1_boson_max_rel_err": t1["factorization_and_crossing"]["boson_a1"]["max_rel_residue_error"],
            "t1_fermion_channel_checks": t1["factorization_and_crossing"]["fermion_a3a"]["n_channel_checks"],
            "t1_fermion_nonzero_amplitudes": t1["factorization_and_crossing"]["fermion_a3a"]["n_nonzero_amplitudes"],
            "t1_fermion_max_rel_err": t1["factorization_and_crossing"]["fermion_a3a"]["max_rel_residue_error"],
            "t1_crossing_24perm_max_rel_err": t1["factorization_and_crossing"]["all_24_permutations_crossing_max_rel_err"],
            "t1_forward_elastic_channels_verified": t1["first_principles_attraction_proof"]["universal_gravitational_attraction_all_36_elastic_channels"]["n_channels_verified"],
            "t1_large_angle_points_verified": t1_la["n_points"],
            "t1_large_angle_max_rel_err": t1_la["max_rel_err_phi0_positive_real_attraction_all_thetas"],
            "t1_forward_Tf_00_at_E1": t1_la["forward_Tf_00_at_E1"],
            "t1_forward_Tg_00_at_E1": t1_la["forward_Tg_00_at_E1"],
            "t2_g0_all_four_pass": True,
            "t2_ig1_spins_certified_per_ladder_point": 101,
            "t2_ig2_spins_certified_per_ladder_point": 199,
            "t2_ladder_points_certified": 5,
            "t2_ig1_c28p0033_bernstein_cells": t2["g1_ig1_bernstein_exact"]["ladder"]["28.0033"]["total_bernstein_cells"],
            "t2_ig2_c28p0033_bernstein_cells": t2["g1_ig2_arb_exact"]["ladder"]["28.0033"]["total_bernstein_cells"],
            "t2_ig2_c28p0033_r60_lower_bound": t2["g1_ig2_arb_exact"]["ladder"]["28.0033"]["rk_enclosure"]["certified_uniform_R60_lower"],
            "t2_ig1_first_fail_c25": t2["g1_ig1_bernstein_exact"]["controls"]["25"]["first_failure"]["ell"],
            "t2_ig1_first_fail_c27": t2["g1_ig1_bernstein_exact"]["controls"]["27"]["first_failure"]["ell"],
            "t2_ig1_first_fail_c27p5": t2["g1_ig1_bernstein_exact"]["controls"]["27.5"]["first_failure"]["ell"],
            "t2_ig2_first_fail_c25": t2["g1_ig2_arb_exact"]["controls"]["25"]["first_failure"]["ell"],
            "t2_ig2_first_fail_c27": t2["g1_ig2_arb_exact"]["controls"]["27"]["first_failure"]["ell"],
            "t2_ig2_first_fail_c27p5": t2["g1_ig2_arb_exact"]["controls"]["27.5"]["first_failure"]["ell"],
            "t3_canonical_kappa": t3["canonical_metric_expansion"]["canonical_kappa"],
            "t3_qed_g2_particle_mass_units": t3["species_exact_table"]["QED_dirac"]["g2_over_a2_m4"],
            "t3_qed_g2_hat_threshold_2m_units": t3["species_exact_table"]["QED_dirac"]["g2_hat_at_M_eq_2m"],
            "t3_qed_beta_particle_mass_units": t3["species_exact_table"]["QED_dirac"]["beta_over_alpha_over_pi_m2"],
            "t3_qed_beta_hat_threshold_2m_units": t3["species_exact_table"]["QED_dirac"]["beta_hat_over_1_over_pi_at_M_eq_2m"],
            "t3_sqed_g2_particle_mass_units": t3["species_exact_table"]["sQED_complex_scalar"]["g2_over_a2_m4"],
            "t3_w_boson_g2_particle_mass_units": t3["species_exact_table"]["W_boson_sector"]["g2_over_a2_m4"],
            "t4_lean_version": t4["lean_version"],
            "t4_lean_theorem_count": t4["theorem_count"],
            "t4_lean_warnings": t4["warnings"],
            "t4_lean_sorry_count": t4["sorry_count"],
            "t4_lean_native_decide_count": t4["native_decide_count"],
            "t4_lean_mutations_rejected": t4["mutations_rejected"],
            "t4_lean_mutations_total": t4["mutations_total"],
        },
        "provenance_audit": {
            "all_commits_clean_and_non_quarantined": prov["all_commits_clean_and_non_quarantined"],
            "photon_chronology_chain_valid": prov["photon_chronology_chain_valid"],
            "cipher_frozen_gate_chronology_valid": prov["cipher_frozen_gate_chronology_valid"],
            "pinned_builder_shas": {
                k: v["sha"] for k, v in prov["commits"].items() if k != "audit_head"
            },
        },
        "figure_audit": {
            "png_exists": (FIGURES / "xa1_audit_summary.png").exists(),
            "pdf_exists": (FIGURES / "xa1_audit_summary.pdf").exists(),
            "arial_only_pass": pdf_audit["arial_only_pass"],
            "stripped_base_fonts": pdf_audit["stripped_base_fonts"],
        },
    }


def validate_handoff(
    handoff: dict[str, Any], expected: dict[str, Any] | None = None
) -> None:
    if expected is None:
        expected = build_handoff_dict()
    if handoff != expected:
        # Identify exact mismatch path for clear tamper diagnostics
        diffs: list[str] = []

        def _walk(a: Any, b: Any, path: str) -> None:
            if type(a) is not type(b):
                diffs.append(f"{path}: type {type(a).__name__} != {type(b).__name__}")
                return
            if isinstance(a, dict):
                keys = sorted(set(a.keys()) | set(b.keys()))
                for k in keys:
                    if k not in a:
                        diffs.append(f"{path}.{k}: missing")
                    elif k not in b:
                        diffs.append(f"{path}.{k}: unexpected")
                    else:
                        _walk(a[k], b[k], f"{path}.{k}" if path else k)
            elif isinstance(a, list):
                if len(a) != len(b):
                    diffs.append(f"{path}: len {len(a)} != {len(b)}")
                else:
                    for i, (x, y) in enumerate(zip(a, b)):
                        _walk(x, y, f"{path}[{i}]")
            else:
                if a != b:
                    diffs.append(f"{path}: {a!r} != {b!r}")

        _walk(handoff, expected, "")
        raise ValueError("Handoff integrity mismatch: " + "; ".join(diffs[:10]))


def run_all_stages() -> None:
    env = os.environ.copy()
    env.update({
        "OMP_NUM_THREADS": "2",
        "OPENBLAS_NUM_THREADS": "2",
        "MKL_NUM_THREADS": "2",
        "ELAN_OFFLINE": "1",
        "PYTHONDONTWRITEBYTECODE": "1",
    })
    cmds = [
        [sys.executable, "-B", "audit_t1_treekit.py"],
        [sys.executable, "-B", "audit_t1_large_angle.py"],
        [sys.executable, "-B", "audit_t3_factor16.py"],
        ["uv", "run", "--isolated", "--no-project", "--with", "python-flint", "python3", "-B", "audit_t2_hmrv_g0_g1.py"],
        [sys.executable, "-B", "lean_verify.py"],
        [sys.executable, "-B", "figures/make_figure.py"],
    ]
    for cmd in cmds:
        print("Running:", " ".join(cmd), flush=True)
        subprocess.run(cmd, cwd=str(HERE), env=env, check=True)
    write_handoff()


def write_handoff() -> dict[str, Any]:
    handoff = build_handoff_dict()
    HANDOFF_PATH.write_text(
        json.dumps(handoff, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return handoff


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce or verify Wave 25 X-A1/A3a audit.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true", help="Verify existing artifacts and handoff integrity.")
    group.add_argument("--write-handoff", action="store_true", help="Recompute and write wave25_handoff.json.")
    group.add_argument("--run-all", action="store_true", help="Re-execute all audit stages and rebuild handoff.")
    args = parser.parse_args()

    if args.run_all:
        run_all_stages()
        handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
        validate_handoff(handoff)
        print(f"RUN-ALL PASS: overall_verdict={handoff['verdict_summary']['overall_verdict']}")
        return

    if args.write_handoff:
        handoff = write_handoff()
        validate_handoff(handoff)
        print(f"WROTE HANDOFF: overall_verdict={handoff['verdict_summary']['overall_verdict']}")
        return

    # Default: --check
    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    validate_handoff(handoff)
    assert handoff["figure_audit"]["arial_only_pass"], "PDF figure failed Arial-only audit"
    assert handoff["provenance_audit"]["all_commits_clean_and_non_quarantined"], "Provenance check failed"
    print(
        f"CHECK PASS: overall_verdict={handoff['verdict_summary']['overall_verdict']} "
        f"(tasks={handoff['verdict_summary']['task_grades']}, "
        f"severity={handoff['severity_tally']})"
    )


if __name__ == "__main__":
    main()
