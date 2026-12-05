"""Deterministic handoff builder, integrity checker, and full reproduction script for Wave 25 X-A1-Rtail-Unconditional."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

from verdict import REQUIRED_LADDER, compute_verdict

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS = HERE / "results"
FIGURES = HERE / "figures"
HANDOFF_PATH = HERE / "wave25_handoff.json"
GATE_FREEZE_COMMIT = "042213018604ba5d6a69275d549a2f3b516cf2ec"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _strict_json_load(path: Path) -> Any:
    def _reject_const(c: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant: {c}")

    def _no_dup_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k!r}")
            out[k] = v
        return out

    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=_reject_const,
        object_pairs_hook=_no_dup_pairs,
    )


def _check_clean_ancestry() -> bool:
    for bad in ("c3c4dca", "a0a5f68", "417c8be"):
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, "HEAD"],
            cwd=str(REPO_ROOT),
            check=False,
        ).returncode
        if rc != 1:
            return False
    base_rc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca", "HEAD"],
        cwd=str(REPO_ROOT),
        check=False,
    ).returncode
    return base_rc == 0


def build_handoff_dict() -> dict[str, Any]:
    gate = _strict_json_load(HERE / "design_gate.json")
    rtail = _strict_json_load(RESULTS / "rtail_unconditional_results.json")
    cont = _strict_json_load(RESULTS / "continuum_28p0034_to_30.json")
    g1c = _strict_json_load(RESULTS / "g1c_ir_and_seam.json")
    lean = _strict_json_load(RESULTS / "lean_status.json")
    fig_audit = _strict_json_load(RESULTS / "figure_font_audit.json")

    png_ok = (FIGURES / "xa1_rtail_unconditional_summary.png").exists()
    pdf_ok = (FIGURES / "xa1_rtail_unconditional_summary.pdf").exists()
    clean_anc = _check_clean_ancestry()

    verdict_input = {
        "ladder_rungs": rtail["ladder_rungs"],
        "t4_crosscheck": rtail["t4_crosscheck"],
        "t5_lean": lean,
        "provenance": {"clean_ancestry_no_quarantine": clean_anc},
        "figure": {
            "png_exists": png_ok,
            "pdf_exists": pdf_ok,
            "arial_only_pass": fig_audit["arial_only_pass"],
        },
    }
    verdict_summary = compute_verdict(verdict_input)

    r28 = rtail["ladder_rungs"]["28.01"]
    r280033 = rtail["ladder_rungs"]["28.0033"]
    r280034 = rtail["exploratory_rungs"]["28.0034"]

    return {
        "schema": "wave25_XA1_rtail_unconditional_handoff_v1",
        "lane": gate["lane"],
        "worker": gate["worker"],
        "base_commit": gate["base_commit"],
        "frozen_gate_commit": GATE_FREEZE_COMMIT,
        "frozen_gate_sha256": _sha256(HERE / "design_gate.json"),
        "frozen_verdict_py_sha256": _sha256(HERE / "verdict.py"),
        "verdict_summary": verdict_summary,
        "scope_disclosure": gate["scope_disclosure"],
        "key_metrics": {
            "certified_C_J1_sup_sqrt_z_J1_ub": rtail["certified_C_J1_sup_sqrt_z_J1_ub"],
            "c1_28p0033_negative_witness_b": r280033["negative_witness"]["b_witness"],
            "c1_28p0033_negative_witness_cinf_upper": r280033["negative_witness"]["cinf_upper"],
            "c1_28p01_t1_ig1_lb": r28["T1"]["ig1_certified_lb"],
            "c1_28p01_t1_ig2_lb": r28["T1"]["ig2_certified_lb"],
            "c1_28p01_t2_ig1_x_crit_at_202": r28["T2"]["ig1_x_crit_at_ell_min"],
            "c1_28p01_t2_ig1_min_margin": r28["T2"]["ig1_min_margin_on_x0_to_1"],
            "c1_28p01_t2_ig2_min_margin": r28["T2"]["ig2_min_margin_on_x0_to_1"],
            "c1_28p01_t3_ig1_K4_ub": r28["T3"]["ig1"]["K4_jet_enclosure"]["K_tot_ub"],
            "c1_28p01_t3_ig1_bt_star_ub": r28["T3"]["ig1"]["K4_jet_enclosure"]["bt_star_ub"],
            "c1_28p01_t3_ig1_tail_W_margin": r28["T3"]["ig1"]["tail_W_ge_Bcut"]["certified_margin_lb"],
            "c1_28p01_t3_ig2_K4_ub": r28["T3"]["ig2"]["K4_jet_enclosure"]["K_tot_ub"],
            "c1_28p01_t3_ig2_bt_star_ub": r28["T3"]["ig2"]["K4_jet_enclosure"]["bt_star_ub"],
            "c1_28p01_t3_ig2_tail_W_margin": r28["T3"]["ig2"]["tail_W_ge_Bcut"]["certified_margin_lb"],
            "c1_28p01_t3_cinf_tail_margin": r28["T3"]["tail_cinf_ge_Bcut"]["certified_margin_lb"],
            "c1_28p0034_exploratory_ig1_all_certified": (
                r280034["T1"]["t1_ig1_certified"]
                and r280034["T2"]["t2_ig1_certified"]
                and r280034["T3"]["t3_ig1_certified"]
            ),
            "c1_28p0034_exploratory_ig2_linear_t3_certified": r280034["T3"]["t3_ig2_certified"],
            "c1_28p0034_quadratic_unconditional_certified": cont["endpoint_28p0034_unconditional_certified"],
            "continuum_28p0034_to_30_certified_all_l_all_m": cont["continuum_28p0034_to_30_certified_all_l_all_m"],
            "c1_28p0034_gap_above_c1_crit": cont["gap_above_c1_crit"],
            "c1_28p0034_ig2_min_4AD_over_B2": cont["endpoint_28p0034_details"]["T3"]["ig2"]["finite_18_Bcut"]["min_disc_ratio_4AD_over_B2"],
            "c1_28p0034_ig2_tail_4AD_over_B2": cont["endpoint_28p0034_details"]["T3"]["ig2"]["tail_quadratic_ge_Bcut"]["discriminant_ratio_4AD_over_B2"],
            "p4_seam_q1_exact_match": g1c["seam_equivalence"]["q1_seam_exact_match"],
            "p4_seam_q2_all_bracketed": g1c["seam_equivalence"]["q2_all_bracketed_by_p4_Q2cert_and_U"],
            "g1c_28p01_b_max_H0": g1c["g1c_all_spin_ir_scheme"]["28.01"]["sensitivities"]["H0_over_me"]["certified_b_max_heavy_side"],
            "g1c_28p01_b_max_1e_10": g1c["g1c_all_spin_ir_scheme"]["28.01"]["sensitivities"]["1e-10"]["certified_b_max_heavy_side"],
            "g1c_28p01_b_max_1e_6": g1c["g1c_all_spin_ir_scheme"]["28.01"]["sensitivities"]["1e-6"]["certified_b_max_heavy_side"],
            "g1c_28p01_nu_all_x_H0": g1c["g1c_all_spin_ir_scheme"]["28.01"]["sensitivities"]["H0_over_me"]["certified_all_x_spin_ceiling_nu"],
            "t4_spotcheck_count": rtail["t4_crosscheck"]["spotcheck_count"],
            "t4_all_spotchecks_pass": rtail["t4_crosscheck"]["all_direct_spotchecks_above_lower_bound"],
            "t4_max_wigner_d_2_minus2_sampled": rtail["t4_crosscheck"]["max_wigner_d_2_minus2_sampled"],
            "t5_lean_version": lean["lean_version"],
            "t5_lean_theorem_count": lean["theorem_count"],
            "t5_lean_warnings": lean["warnings"],
            "t5_lean_sorry_count": lean["sorry_count"],
            "t5_lean_native_decide_count": lean["native_decide_count"],
            "t5_lean_mutations_rejected": lean["mutations_rejected"],
            "t5_lean_mutations_total": lean["mutations_total"],
        },
        "provenance_audit": {
            "clean_ancestry_no_quarantine": clean_anc,
            "remote_spend_usd": 0,
            "tracked_compute_runs": 0,
        },
        "figure_audit": {
            "png_exists": png_ok,
            "pdf_exists": pdf_ok,
            "arial_only_pass": fig_audit["arial_only_pass"],
            "stripped_base_fonts": fig_audit["stripped_base_fonts"],
        },
    }


def validate_handoff(handoff: dict[str, Any], expected: dict[str, Any] | None = None) -> None:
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
        [
            "uv", "run", "--isolated", "--no-project",
            "--with", "python-flint", "--with", "mpmath",
            "python3", "-B", "certify_rtail_unconditional.py",
        ],
        [
            "uv", "run", "--isolated", "--no-project",
            "--with", "python-flint", "--with", "mpmath",
            "python3", "-B", "certify_continuum_28p0034_to_30.py",
        ],
        [
            "uv", "run", "--isolated", "--no-project",
            "--with", "python-flint", "--with", "mpmath",
            "python3", "-B", "certify_g1c_ir_and_seam.py",
        ],
        [sys.executable, "-B", "lean_verify.py"],
        [sys.executable, "-B", "figures/make_figure.py"],
    ]
    for cmd in cmds:
        print("Running:", " ".join(cmd), flush=True)
        subprocess.run(cmd, cwd=str(HERE), env=env, check=True)
    write_handoff()


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce or verify Wave 25 X-A1-Rtail-Unconditional.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true")
    group.add_argument("--write-handoff", action="store_true")
    group.add_argument("--run-all", action="store_true")
    args = parser.parse_args()

    if args.run_all:
        run_all_stages()
        handoff = _strict_json_load(HANDOFF_PATH)
        validate_handoff(handoff)
        print(f"RUN-ALL PASS: overall_verdict={handoff['verdict_summary']['overall_verdict']}")
        return

    if args.write_handoff:
        handoff = write_handoff()
        validate_handoff(handoff)
        print(f"WROTE HANDOFF: overall_verdict={handoff['verdict_summary']['overall_verdict']}")
        return

    handoff = _strict_json_load(HANDOFF_PATH)
    validate_handoff(handoff)
    assert handoff["figure_audit"]["arial_only_pass"]
    assert handoff["provenance_audit"]["clean_ancestry_no_quarantine"]
    print(
        f"CHECK PASS: overall_verdict={handoff['verdict_summary']['overall_verdict']} "
        f"(certified={handoff['verdict_summary']['certified_ladder_rungs']}, "
        f"smallest_c1={handoff['verdict_summary']['smallest_certified_c1']})"
    )


if __name__ == "__main__":
    main()
