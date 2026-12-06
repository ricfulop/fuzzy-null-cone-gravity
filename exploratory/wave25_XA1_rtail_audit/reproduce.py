"""Unified reproducibility, provenance, and handoff builder for Wave 25 X-A1-Rtail audit.

Usage:
  python3 -B reproduce.py --check
  python3 -B reproduce.py --write-handoff
  python3 -B reproduce.py --run-all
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

from verdict import evaluate_gate_payload

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS = HERE / "results"
FIGURES = HERE / "figures"
HANDOFF_PATH = HERE / "wave25_handoff.json"
GATE_PATH = HERE / "design_gate.json"
FINDINGS_PATH = HERE / "findings.tsv"

ALLOWED_PDF_FONTS = frozenset({"ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT"})


def _is_ancestor(anc: str, desc: str) -> bool:
    return (
        subprocess.run(
            ["git", "merge-base", "--is-ancestor", anc, desc],
            cwd=str(REPO_ROOT),
            capture_output=True,
        ).returncode
        == 0
    )


def _rev_parse(ref: str) -> str:
    return subprocess.check_output(
        ["git", "rev-parse", ref], cwd=str(REPO_ROOT), text=True
    ).strip()


def check_provenance() -> dict[str, Any]:
    gate = json.loads(GATE_PATH.read_text(encoding="utf-8"))
    base_sha = gate["base_commit"]
    forbidden = gate["quarantine_forbidden_ancestors"]
    pins = gate["audited_builder"]["pinned_commits"]
    targets = {"audit_head": "HEAD", **pins}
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
    chain = [pins["design_gate"], pins["g0_exact_algebra"], pins["g1_r_low"], pins["g1_r_tail_numerics"]]
    chain_ok = all(_is_ancestor(a, b) for a, b in zip(chain, chain[1:]))
    return {
        "base_commit": base_sha,
        "all_commits_clean_and_non_quarantined": all_clean,
        "cipher_chronology_chain_valid": chain_ok,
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
            raise ValueError(f"Unknown severity {sev!r}")
        counts[sev] += 1
    return {
        "total_rows": len(rows),
        "counts_by_severity": counts,
        "critical_finding_ids": [r["finding_id"] for r in rows if r["severity"] == "CRITICAL"],
        "major_finding_ids": [r["finding_id"] for r in rows if r["severity"] == "MAJOR"],
        "open_finding_ids": [r["finding_id"] for r in rows if r["severity"] == "OPEN"],
    }


def _compute_task_grades(
    r1: dict[str, Any],
    r2: dict[str, Any],
    r3: dict[str, Any],
    prov: dict[str, Any],
    pdf_audit: dict[str, Any],
) -> dict[str, str]:
    # R1 grade computed strictly from measured Arb refutation / certification outcomes
    hmrv_ref = r1["hmrv_28p0033_refutation"]
    ladder_all_cert = all(
        r1["global_positive_certificates_0_to_inf"][k]["certified_positive_all_b"]
        for k in ("28.0034", "28.01", "28.1", "29", "30")
    )
    if (not hmrv_ref["certified_positive_all_b"]) and hmrv_ref["rational_witness_b_30861_over_100"]["strictly_negative"] and ladder_all_cert:
        r1_grade = "REFUTED"
    elif hmrv_ref["certified_positive_all_b"] and ladder_all_cert:
        r1_grade = "VERIFIED_PASS"
    else:
        r1_grade = "OPEN"

    # R2 grade computed strictly from finite-l refutation of '>= 0' conjecture & finite-spin witness
    b10 = r2["b10_exact_rational_verification"]
    fw = r2["finite_spin_negative_witness_hmrv_28p0033"]
    if b10["refutes_approaches_from_above_conjecture"] and fw["strictly_negative_at_finite_spin"]:
        r2_grade = "VERIFIED_WITH_CORRECTIONS"
    elif not b10["refutes_approaches_from_above_conjecture"]:
        r2_grade = "VERIFIED_PASS"
    else:
        r2_grade = "REFUTED"

    # R3 Lean 4.36.0 grade
    r3_ok = (
        r3["returncode"] == 0
        and r3["warnings"] == 0
        and r3["sorry_count"] == 0
        and r3["native_decide_count"] == 0
        and r3["axioms_subset_allowed"]
        and r3["mutations_rejected"] == r3["mutations_total"]
        and r3["mutations_total"] >= 5
    )
    r3_grade = "VERIFIED_PASS" if r3_ok else "REFUTED"

    # R4 provenance & figure hygiene grade
    r4_ok = (
        prov["all_commits_clean_and_non_quarantined"]
        and prov["cipher_chronology_chain_valid"]
        and pdf_audit["arial_only_pass"]
        and (FIGURES / "xa1_rtail_audit_summary.png").exists()
    )
    r4_grade = "VERIFIED_PASS" if r4_ok else "REFUTED"

    return {
        "R1_cinf_global_arb_audit": r1_grade,
        "R2_finite_l_asymptotics_and_witnesses": r2_grade,
        "R3_lean_formalization": r3_grade,
        "R4_provenance_figure_handoff": r4_grade,
    }


def build_handoff_dict() -> dict[str, Any]:
    gate = json.loads(GATE_PATH.read_text(encoding="utf-8"))
    r1 = json.loads((RESULTS / "r1_cinf_global_arb_audit.json").read_text(encoding="utf-8"))
    r2 = json.loads((RESULTS / "r2_finite_l_asymptotics.json").read_text(encoding="utf-8"))
    r3 = json.loads((RESULTS / "lean_status.json").read_text(encoding="utf-8"))
    add = json.loads((RESULTS / "addendum_7dd6061_d10f19e.json").read_text(encoding="utf-8"))
    add_lean = json.loads((RESULTS / "lean_lemma_a_status.json").read_text(encoding="utf-8"))
    prov = check_provenance()
    findings_sum = load_findings_summary()
    pdf_audit = check_pdf_fonts(FIGURES / "xa1_rtail_audit_summary.pdf")

    task_grades = _compute_task_grades(r1, r2, r3, prov, pdf_audit)
    crit = findings_sum["counts_by_severity"]["CRITICAL"]
    maj = findings_sum["counts_by_severity"]["MAJOR"]
    gate_eval = evaluate_gate_payload({
        "task_grades": task_grades,
        "critical_findings_count": crit,
        "major_findings_count": maj,
    })

    ref = r1["hmrv_28p0033_refutation"]
    certs = r1["global_positive_certificates_0_to_inf"]
    fw = r2["finite_spin_negative_witness_hmrv_28p0033"]
    b10_l200 = r2["b10_exact_rational_verification"]["finite_l_checks"][-1]

    return {
        "schema": "wave25_XA1_rtail_audit_handoff_v1",
        "lane": gate["lane"],
        "auditor_handle": gate["auditor_handle"],
        "auditor_model_family": gate["auditor_model_family"],
        "base_commit": gate["base_commit"],
        "branch": gate["branch"],
        "mirror_slug": gate["mirror_slug"],
        "remote_spend_usd": 0,
        "tracked_runs_launched": 0,
        "verdict_summary": gate_eval,
        "severity_tally": findings_sum["counts_by_severity"],
        "critical_finding_ids": findings_sum["critical_finding_ids"],
        "major_finding_ids": findings_sum["major_finding_ids"],
        "open_finding_ids": findings_sum["open_finding_ids"],
        "headline_metrics": {
            "r1_hmrv_28p0033_certified_positive": ref["certified_positive_all_b"],
            "r1_hmrv_28p0033_n_negative_troughs": ref["n_negative_troughs_found"],
            "r1_hmrv_28p0033_all_missed_by_0p25_grid": ref["all_negative_troughs_missed_by_0p25_grid"],
            "r1_hmrv_28p0033_global_argmin_b": ref["global_argmin_b"],
            "r1_hmrv_28p0033_global_min_cinf_b3": ref["global_min_cinf_b3"],
            "r1_global_c1_crit": ref["global_c1_crit"],
            "r1_hmrv_deficit_below_c1_crit": ref["hmrv_28p0033_deficit_below_c1_crit"],
            "r1_witness_308p61_arb_vs_mpmath_diff": ref["rational_witness_b_30861_over_100"]["arb_vs_mpmath_diff"],
            "r1_cert_28p0034_all_b_pass": certs["28.0034"]["certified_positive_all_b"],
            "r1_cert_28p0034_b_cut": certs["28.0034"]["b_cut"],
            "r1_cert_28p0034_min_cinf_b3_lb": certs["28.0034"]["min_certified_cinf_b3_20_bcut"],
            "r1_cert_28p01_all_b_pass": certs["28.01"]["certified_positive_all_b"],
            "r1_cert_28p01_b_cut": certs["28.01"]["b_cut"],
            "r1_cert_28p1_all_b_pass": certs["28.1"]["certified_positive_all_b"],
            "r1_cert_29_all_b_pass": certs["29"]["certified_positive_all_b"],
            "r1_cert_30_all_b_pass": certs["30"]["certified_positive_all_b"],
            "r2_exact_mu4_at_28p0033": r2["exact_mu4_at_28p0033"],
            "r2_b10_l200_Ig1_ratio_to_C2": b10_l200["nu2_delta_Ig1_over_C2_Ig1"],
            "r2_b10_l200_Ig2_ratio_to_C2": b10_l200["nu2_delta_Ig2_over_C2_Ig2"],
            "r2_b10_refutes_approaches_from_above": r2["b10_exact_rational_verification"]["refutes_approaches_from_above_conjecture"],
            "r2_finite_spin_witness_ell": fw["ell"],
            "r2_finite_spin_witness_b": fw["b"],
            "r2_finite_spin_witness_Ig1_b3": fw["direct_40digit_Ig1_times_b3"],
            "r2_finite_spin_witness_asymp_pred_b3": fw["asymptotic_Cinf_C2_C4_pred_b3"],
            "r2_finite_spin_witness_strictly_negative": fw["strictly_negative_at_finite_spin"],
            "r3_lean_version": r3["lean_version"],
            "r3_lean_theorem_count": r3["theorem_count"],
            "r3_lean_warnings": r3["warnings"],
            "r3_lean_sorry_count": r3["sorry_count"],
            "r3_lean_native_decide_count": r3["native_decide_count"],
            "r3_lean_mutations_rejected": r3["mutations_rejected"],
            "r3_lean_mutations_total": r3["mutations_total"],
            "addendum_7dd6061_verdict": add["cipher_7dd6061_cinf_audit"]["verdict"],
            "addendum_d10f19e_verdict": add["cipher_d10f19e_lemma_a_audit"]["verdict"],
            "addendum_ig2_over_ig1_x1_ratio_28p01": add["cipher_d10f19e_lemma_a_audit"]["per_c1_results"]["28.01"]["ig2_over_ig1_ratio_at_x1"],
            "addendum_ig1_all_l_ge_200_x_crit_28p01": add["all_l_ge_200_large_x_ig1_theorem"]["per_c1_certified_domains"]["28.01"]["certified_x_crit_at_ell_min"],
            "addendum_ig1_all_l_ge_200_K_ibp_ub_28p01": add["all_l_ge_200_large_x_ig1_theorem"]["per_c1_certified_domains"]["28.01"]["K_ibp_rigorous_upper_bound"],
            "addendum_lean_lemma_a_theorems": add_lean["theorem_count"],
            "addendum_lean_lemma_a_mutations_rejected": add_lean["mutations_rejected"],
        },
        "provenance_audit": {
            "all_commits_clean_and_non_quarantined": prov["all_commits_clean_and_non_quarantined"],
            "cipher_chronology_chain_valid": prov["cipher_chronology_chain_valid"],
            "pinned_builder_shas": {
                k: v["sha"] for k, v in prov["commits"].items() if k != "audit_head"
            },
        },
        "figure_audit": {
            "png_exists": (FIGURES / "xa1_rtail_audit_summary.png").exists(),
            "pdf_exists": (FIGURES / "xa1_rtail_audit_summary.pdf").exists(),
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
        diffs: list[str] = []

        def _walk(a: Any, b: Any, path: str) -> None:
            if type(a) is not type(b):
                diffs.append(f"{path}: type {type(a).__name__} != {type(b).__name__}")
                return
            if isinstance(a, dict):
                for k in sorted(set(a.keys()) | set(b.keys())):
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
            elif a != b:
                diffs.append(f"{path}: {a!r} != {b!r}")

        _walk(handoff, expected, "")
        raise ValueError("Handoff integrity mismatch: " + "; ".join(diffs[:10]))


def write_handoff() -> dict[str, Any]:
    handoff = build_handoff_dict()
    HANDOFF_PATH.write_text(
        json.dumps(handoff, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return handoff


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
        ["uv", "run", "--isolated", "--no-project", "--with", "python-flint", "--with", "mpmath", "python3", "-B", "audit_r1_r2_rtail.py"],
        [sys.executable, "-B", "lean_verify.py"],
        ["uv", "run", "--isolated", "--no-project", "--with", "python-flint", "python3", "-B", "audit_addendum_7dd6061_d10f19e.py"],
        [sys.executable, "-B", "lean_verify_addendum.py"],
        [sys.executable, "-B", "figures/make_figure.py"],
    ]
    for cmd in cmds:
        print("Running:", " ".join(cmd), flush=True)
        subprocess.run(cmd, cwd=str(HERE), env=env, check=True)
    write_handoff()


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce or verify Wave 25 X-A1-Rtail audit.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true")
    group.add_argument("--write-handoff", action="store_true")
    group.add_argument("--run-all", action="store_true")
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

    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    validate_handoff(handoff)
    assert handoff["figure_audit"]["arial_only_pass"]
    assert handoff["provenance_audit"]["all_commits_clean_and_non_quarantined"]
    print(
        f"CHECK PASS: overall_verdict={handoff['verdict_summary']['overall_verdict']} "
        f"(tasks={handoff['verdict_summary']['task_grades']}, severity={handoff['severity_tally']})"
    )


if __name__ == "__main__":
    main()
