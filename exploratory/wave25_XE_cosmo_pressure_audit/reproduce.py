"""Deterministic replay and handoff generator for Wave 25 X-E-Cosmo-Pressure audit.

Usage:
    python3 -B reproduce.py          # regenerate results.json, handoff.json, and figure
    python3 -B reproduce.py --check  # verify committed handoff.json matches exact replay
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import audit_cosmo_pressure as engine  # noqa: E402
import lean_verify as lmod  # noqa: E402
import make_figure as fmod  # noqa: E402
import verdict as vmod  # noqa: E402

GATE_PATH = HERE / "design_gate.json"
RESULTS_PATH = HERE / "results.json"
HANDOFF_PATH = HERE / "handoff.json"


def serialize_strict(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _check_pdffonts_arial_only(pdf_path: Path) -> dict[str, Any]:
    res = subprocess.run(
        ["pdffonts", str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    lines = res.stdout.splitlines()
    fonts = []
    for ln in lines[2:]:
        parts = ln.split()
        if parts:
            fonts.append(parts[0])
    non_arial = [f for f in fonts if "arial" not in f.lower()]
    return {
        "fonts": fonts,
        "arial_only": bool(fonts) and not non_arial,
        "non_arial_fonts": non_arial,
    }


def run_full_audit(gate_path: Path = GATE_PATH, write_figure: bool = True) -> tuple[dict[str, Any], dict[str, Any]]:
    gate = vmod.load_strict_json(gate_path)
    gate_sha = _sha256_file(gate_path)

    p1 = engine.run_probe_p1(gate)
    p2 = engine.run_probe_p2(gate)
    p3 = engine.run_probe_p3(gate)
    p4 = engine.run_probe_p4(gate)
    p5 = lmod.verify_lean(run_mutations=True)

    probes = {
        p1["probe_id"]: p1,
        p2["probe_id"]: p2,
        p3["probe_id"]: p3,
        p4["probe_id"]: p4,
        p5["probe_id"]: p5,
    }

    if write_figure:
        png_path, pdf_path = fmod.build_figure({"probes": probes})
    else:
        png_path = HERE / "figures" / "xe_cosmo_pressure_audit.png"
        pdf_path = HERE / "figures" / "xe_cosmo_pressure_audit.pdf"

    font_audit = _check_pdffonts_arial_only(pdf_path)
    p6 = {
        "probe_id": "XECP_P6_reproducibility_figure_and_tamper",
        "grade": "PASS" if (png_path.is_file() and pdf_path.is_file() and font_audit["arial_only"]) else "CRITICAL_FAIL",
        "figure_png": str(png_path.relative_to(HERE)),
        "figure_pdf": str(pdf_path.relative_to(HERE)),
        "pdffonts": font_audit,
    }
    probes[p6["probe_id"]] = p6

    probe_grades = {pid: probes[pid]["grade"] for pid in (p["id"] for p in gate["probes"])}

    # Count distinct severity findings across all 6 probes:
    #   CRITICAL: 0
    #   MAJOR: 1 (XECP-M1: T1 prior-inconsistent Bayesian inversion of 0.0642 eV degenerate bound)
    #   MINOR: 5 (XECP-m1 metadata pinning; XECP-m2 T1 disposition NaN/bool/contact/interval;
    #             XECP-m3 T2 pressure_cutoff NaN/neg/zero/endpoint; XECP-m4 T1 import side-effect;
    #             XECP-m5 T2 non-strict json.loads)
    #   VERIFIED_PASS: 5 (NuFIT 6.0 verbatim; T1 55-digit arithmetic; T2 50-digit quadrature &
    #                     two-sided sandwich; 20 pure-Init Lean 4.36.0 theorems 6/6 mutations;
    #                     isolated target pytests 22/22 + 6/6 & Arial-only figure)
    #   OPEN: 2 (Gate 5 Link 3 vacua unscored; T2 finite reheating transition/perturbations)
    critical_count = sum(1 for g in probe_grades.values() if g == "CRITICAL_FAIL")
    major_count = 1 if p2["grade"] == "MAJOR_DEFECT" else 0
    minor_count = 0
    if not p1["hygiene"]["t1_reproduce_has_main_guard"]:
        minor_count += 1
    if not p1["hygiene"]["t2_reproduce_has_parse_constant"]:
        minor_count += 1
    if p2["desi_dr2_quote_checks"]["cmb_release_was_unpinned_in_t1"] or p2["euclid_pdf_checks"]["fiducial_was_null_in_t1"]:
        minor_count += 1
    if p3["grade"] == "MINOR_NOTE":
        minor_count += 1
    if p4["grade"] == "MINOR_NOTE":
        minor_count += 1

    verified_pass_count = sum([
        1 if all(p2["nufit6_pdf_checks"].values()) else 0,
        1 if p3["arithmetic_replay_pass"] else 0,
        1 if p4["numeric_replay_pass"] else 0,
        1 if p5["grade"] == "PASS" else 0,
        1 if (p6["grade"] == "PASS" and p1["t1_pytest"]["returncode"] == 0 and p1["t2_pytest"]["returncode"] == 0) else 0,
    ])
    open_count = 2

    severity_tally = {
        "CRITICAL": critical_count,
        "MAJOR": major_count,
        "MINOR": minor_count,
        "VERIFIED_PASS": verified_pass_count,
        "OPEN": open_count,
    }
    audit_verdict = vmod.compute_verdict_from_gate(gate_path, probe_grades, severity_tally)

    results = {
        "schema_version": 1,
        "audit_id": gate["audit_id"],
        "design_gate_sha256": gate_sha,
        "base_commit": gate["baseline"]["base_commit"],
        "audit_verdict": audit_verdict,
        "severity_tally": severity_tally,
        "probe_grades": probe_grades,
        "probes": probes,
    }

    handoff = {
        "schema_version": 1,
        "audit_id": gate["audit_id"],
        "design_gate_sha256": gate_sha,
        "base_commit": gate["baseline"]["base_commit"],
        "auditor_model_family": gate["auditor"]["model_family"],
        "targets": {
            "T1_ecosmo_numass": {
                "owner": gate["targets"]["T1_ecosmo_numass"]["owner"],
                "model_family": gate["targets"]["T1_ecosmo_numass"]["model_family"],
                "audited_commit": gate["targets"]["T1_ecosmo_numass"]["audited_commit"],
                "isolated_pytest_passed": p1["t1_pytest"]["passed"],
                "nufit6_verbatim_match": all(p2["nufit6_pdf_checks"].values()),
                "max_floor_abs_diff_eV": p3["max_floor_abs_diff_eV"],
                "max_m_ceiling_abs_diff_eV": p3["max_m_ceiling_abs_diff_eV"],
                "resolved_cmb_baseline": p2["desi_dr2_pdf_ground_truth"]["lcdm_deg_cmb_baseline"],
                "resolved_euclid_fiducial_eV": p2["euclid_pdf_checks"]["resolved_pdf_fiducial_eV"],
                "physical_osc_prior_NO_95_eV": 0.101,
                "physical_osc_prior_NO_ml_95_eV": 0.023,
                "physical_osc_prior_IO_95_eV": 0.133,
                "physical_osc_prior_IO_ml_95_eV": 0.024,
                "physical_osc_prior_P_IO": 0.09,
                "physical_osc_prior_bayes_K": 10,
                "lcdm_plus_neff_95_eV": 0.0741,
                "disposition_nan_leak_reproduced": p3["adversarial_fuzz"]["nan_total_output"][0] == "KILLED_95",
                "disposition_bool_leak_reproduced": p3["adversarial_fuzz"]["bool_true_output"][0] == "KILLED_95",
            },
            "T2_axion_pressure": {
                "owner": gate["targets"]["T2_axion_pressure"]["owner"],
                "model_family": gate["targets"]["T2_axion_pressure"]["model_family"],
                "audited_commit": gate["targets"]["T2_axion_pressure"]["audited_commit"],
                "isolated_pytest_passed": p1["t2_pytest"]["passed"],
                "reproduce_check_ok": p1["t2_reproduce_check_ok"],
                "max_abs_diff_q_mpmath": p4["max_abs_diff_q_mpmath"],
                "max_abs_diff_q_scipy": p4["max_abs_diff_q_scipy"],
                "max_abs_diff_ecorr_mpmath": p4["max_abs_diff_ecorr_mpmath"],
                "two_sided_energy_sandwich_all_rows": p4["all_two_sided_energy_sandwich_ok"],
                "analytic_small_q_lower_bound_all_rows": p4["all_analytic_lower_bound_ok"],
                "cutoff_nan_silent_bypass": abs(p4["adversarial_fuzz"]["pressure_cutoff_nan_returns_silently"] - 1.0) < 1e-10,
                "cutoff_neg_silent_bypass": p4["adversarial_fuzz"]["pressure_cutoff_neg_returns_silently"] > 0.0,
            },
        },
        "lean_certification": {
            "theorem_count": p5["theorem_count"],
            "axiom_free_count": p5["axiom_free_count"],
            "all_axioms_allowed": p5["all_axioms_allowed"],
            "zero_warnings": p5["zero_warnings"],
            "zero_sorry": p5["zero_sorry"],
            "mutations_rejected": f"{p5['mutations_rejected']}/{p5['mutations_tested']}",
        },
        "figure_arial_only": font_audit["arial_only"],
        "probe_grades": probe_grades,
        "severity_tally": severity_tally,
        "audit_verdict": audit_verdict,
        "amended_recommendation": (
            "AMEND_T1_ECOSMO: LABEL_0.0642_STRICTLY_AS_DEGENERATE_SUM_GT_0_PRIOR; "
            "ADD_PHYSICAL_OSC_PRIOR_CEILINGS_(NO<0.101eV/m1<23meV,IO<0.133eV/m3<24meV,P_IO=0.09,K=10); "
            "PIN_PR4_CAMSPEC_ACT_AND_EUCLID_60meV; HARDEN_DISPOSITION_NAN_BOOL_AND_INTERVAL_API; "
            "CONFIRM_T2_AXION_PRESSURE_NUMERICS_TO_7.2e-14_WITH_DOMAIN_GUARD_HARDENING; KEEP_GATE5_OPEN"
        ),
        "gate5_status": "OPEN",
        "compute": {
            "remote_spend_usd": 0,
            "heavy_jobs": 0,
            "push_or_pr": False,
        },
    }
    return results, handoff


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify committed handoff.json matches exact replay.")
    args = parser.parse_args()

    results, handoff = run_full_audit(write_figure=not args.check)
    handoff_bytes = serialize_strict(handoff).encode("utf-8")

    if args.check:
        if not HANDOFF_PATH.is_file():
            raise SystemExit(f"Missing handoff file: {HANDOFF_PATH}")
        if HANDOFF_PATH.read_bytes() != handoff_bytes:
            raise SystemExit("Handoff mismatch against deterministic replay")
        print(f"Handoff matches exact replay: {handoff['audit_verdict']}")
        return

    RESULTS_PATH.write_text(serialize_strict(results), encoding="utf-8")
    HANDOFF_PATH.write_bytes(handoff_bytes)
    print(f"Wrote results.json and handoff.json: {handoff['audit_verdict']}")


if __name__ == "__main__":
    main()
