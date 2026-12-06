#!/usr/bin/env python3
"""Deterministic reproduction and --check verifier for Wave 25 B6 dP0/dP1/F0 Quiver C2+C4 Gate."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
from typing import Any

from audit_q1_involution import run_q1_audit
from audit_q2_dp0_quivers import run_q2_audit
from audit_q3_escapes import run_q3_audit
from audit_q4_freed_witten import run_q4_audit
from b6_common import (
    FROZEN_GATE_SHA256,
    GATE_PATH,
    HERE,
    canonical_json_bytes,
    load_strict_json,
    sha256_bytes,
    sha256_file,
    write_strict_json,
)
from figures import PDF_PATH, PNG_PATH, build_figure
from lean_verify import LEAN_FILE, run_q5_audit
from verdict import REQUIRED_PROBES, reduce_verdict

HANDOFF_PATH = HERE / "wave25_handoff.json"
ALLOWED_FONTS = frozenset({"ArialMT", "Arial-BoldMT"})


def verify_pdf_arial_only(pdf_path: Path) -> dict[str, Any]:
    proc = subprocess.run(["pdffonts", str(pdf_path)], capture_output=True, text=True, check=True)
    lines = proc.stdout.splitlines()[2:]
    raw_names = [ln.split()[0] for ln in lines if ln.strip()]
    base_names = sorted({nm.split("+", 1)[-1] for nm in raw_names})
    return {
        "fonts_detected": base_names,
        "arial_only_verified": len(base_names) > 0 and set(base_names).issubset(ALLOWED_FONTS),
    }


def build_handoff(
    q1: dict[str, Any],
    q2: dict[str, Any],
    q3: dict[str, Any],
    q4: dict[str, Any],
    q5: dict[str, Any],
    fig_info: dict[str, Any],
    font_info: dict[str, Any],
    artifact_hashes: dict[str, str],
) -> dict[str, Any]:
    gate = load_strict_json(GATE_PATH)
    gate_sha = sha256_file(GATE_PATH)
    if gate_sha != FROZEN_GATE_SHA256:
        raise ValueError(f"Frozen design_gate.json SHA-256 mismatch: {gate_sha}")

    q6_ok = font_info["arial_only_verified"] and all(len(h) == 64 for h in artifact_hashes.values())
    q6_grade = "VERIFIED_PASS" if q6_ok else "FAIL"

    grades = {
        "Q1_b1_b2_local_involution_classification": q1["grade"],
        "Q2_dp0_caseII_and_caseI_quiver_c2_c4": q2["grade"],
        "Q3_dp1_f0_and_h11minus_escape_hatches": q3["grade"],
        "Q4_freed_witten_and_br2_torsion_check": q4["grade"],
        "Q5_lean_formalization": q5["grade"],
        "Q6_repro_hygiene": q6_grade,
    }
    overall = reduce_verdict(grades)

    payload: dict[str, Any] = {
        "schema": "wave25.B6.dp0_quiver_c2_c4.handoff.v1",
        "lane": gate["lane"],
        "owner": gate["owner"]["handle"],
        "model_family": gate["owner"]["model_family"],
        "baseline_commit": gate["baseline_commit"],
        "quarantined_commits": gate["quarantined_commits"],
        "design_gate_sha256": gate_sha,
        "upstream_commits": {
            "b1_commit": gate["upstream_inputs"]["b1_commit"],
            "b2_commit": gate["upstream_inputs"]["b2_commit"],
        },
        "probe_grades": grades,
        "overall_verdict": overall,
        "q1_summary": {
            "grade": q1["grade"],
            "g2_records_checked": q1["summary"]["g2_records_checked"],
            "g3_survivors_checked": q1["summary"]["g3_survivors_checked"],
            "total_g3_orientifolds": q1["summary"]["total_g3_passing_orientifolds"],
            "case_i_count": q1["summary"]["case_i_s_is_o7_true_count"],
            "case_ii_count": q1["summary"]["case_ii_s_is_o7_false_o7_hitting_S_count"],
        },
        "q2_summary": {
            "grade": q2["grade"],
            "case_ii_pure_d3_solutions": 0,
            "b2_su7_so3_case_ii_anomaly_so": q2["case_ii_s_is_o7_false"]["b2_su7_so3_anomalous_in_case_ii"][
                "anomaly_SO_branch"
            ],
            "b2_su7_so3_case_ii_anomaly_usp": q2["case_ii_s_is_o7_false"]["b2_su7_so3_anomalous_in_case_ii"][
                "anomaly_USp_branch"
            ],
            "case_ii_all_N_ge_2_sym_exotic": q2["case_ii_s_is_o7_false"]["so8_flavor_cancellation"][
                "every_N_ge_2_has_chiral_symmetric_exotic"
            ],
            "case_i_su7_rpv_u1x_charge": q2["case_i_s_is_o7_true"]["N7_SU7_x_SO3_model"][
                "branching_SU7_to_SU5_x_SU2X_x_U1X"
            ]["rpv_operator_5bar_5bar_10_u1x_charge"],
        },
        "q3_summary": {
            "grade": q3["grade"],
            "f0_mod2_3fam_obstructed": q3["f0_compact_o7_orientifolds"]["universal_mod2_3_family_obstruction"],
            "dp1_n5_tree_rpv": q3["dp1_compact_o7_orientifolds"]["N5_SU5_tree_level_rpv_O1"],
            "exchanged_lr232_rpv_forbidden": q3["h11_minus_exchanged_dp0"]["left_right_2_3_2"][
                "all_4_dim4_rpv_forbidden_by_U1_BL"
            ],
            "exchanged_lr232_higgs_bidoublets": q3["h11_minus_exchanged_dp0"]["left_right_2_3_2"][
                "higgs_bidoublets"
            ],
        },
        "q4_summary": {
            "grade": q4["grade"],
            "ks59_active_divisors": q4["champions"]["KS_59_3_02"]["active_toric_divisors"],
            "ks75_active_divisors": q4["champions"]["KS_75_3_08"]["active_toric_divisors"],
            "ks59_br_torsion_index": q4["champions"]["KS_59_3_02"]["mirror_lattice_index_Br_torsion"],
            "ks75_br_torsion_index": q4["champions"]["KS_75_3_08"]["mirror_lattice_index_Br_torsion"],
            "fw_Bstar_integral_mod_torsion": True,
        },
        "q5_summary": {
            "grade": q5["grade"],
            "theorem_count": q5["theorem_count"],
            "mutations_rejected": q5["mutations_rejected"],
            "mutation_count": q5["mutation_count"],
            "warning_count": q5["warning_count"],
            "axioms_used": q5["axioms_used"],
            "lean_file_sha256": q5["lean_file_sha256"],
        },
        "q6_summary": {
            "grade": q6_grade,
            "figure_png_path": fig_info["png_path"],
            "figure_pdf_path": fig_info["pdf_path"],
            "pdf_fonts": font_info["fonts_detected"],
            "arial_only_verified": font_info["arial_only_verified"],
        },
        "artifact_sha256": artifact_hashes,
        "guardrails": gate["guardrails"],
        "explicit_nonclaims": gate["explicit_nonclaims"],
    }
    return {
        "payload": payload,
        "payload_sha256": sha256_bytes(canonical_json_bytes(payload)),
    }


def validate_handoff(handoff: dict[str, Any]) -> None:
    if set(handoff.keys()) != {"payload", "payload_sha256"}:
        raise ValueError("Handoff must contain exactly 'payload' and 'payload_sha256'")
    payload = handoff["payload"]
    if not isinstance(payload, dict):
        raise ValueError("Handoff payload must be a JSON object")
    expected_sha = sha256_bytes(canonical_json_bytes(payload))
    if handoff["payload_sha256"] != expected_sha:
        raise ValueError(f"Handoff payload SHA-256 mismatch: {handoff['payload_sha256']} != {expected_sha}")
    if payload.get("design_gate_sha256") != FROZEN_GATE_SHA256:
        raise ValueError("Handoff design_gate_sha256 does not match frozen gate pin")
    grades = payload.get("probe_grades")
    if not isinstance(grades, dict) or set(grades.keys()) != set(REQUIRED_PROBES):
        raise ValueError("Handoff probe_grades missing required probes")
    recomputed = reduce_verdict(grades)
    if payload.get("overall_verdict") != recomputed:
        raise ValueError(f"Handoff overall_verdict {payload.get('overall_verdict')} != reduced {recomputed}")


def run_all(check_only: bool = False) -> dict[str, Any]:
    q1 = run_q1_audit()
    q2 = run_q2_audit()
    q3 = run_q3_audit()
    q4 = run_q4_audit()
    q5 = run_q5_audit()

    json_outputs = {
        "q1_involution_classification.json": q1,
        "q2_dp0_quivers.json": q2,
        "q3_escape_hatches.json": q3,
        "q4_freed_witten_torsion.json": q4,
        "lean_status.json": q5,
    }

    if check_only:
        for fname, obj in json_outputs.items():
            p = HERE / fname
            if not p.is_file():
                raise FileNotFoundError(f"Missing {fname}")
            rebuilt = (
                json.dumps(obj, indent=2, sort_keys=True, allow_nan=False, ensure_ascii=True) + "\n"
            ).encode("utf-8")
            if p.read_bytes() != rebuilt:
                raise AssertionError(f"Non-deterministic or stale JSON: {fname}")
        fig_info = {
            "png_path": str(PNG_PATH.relative_to(HERE)),
            "pdf_path": str(PDF_PATH.relative_to(HERE)),
            "png_sha256": sha256_file(PNG_PATH),
            "pdf_sha256": sha256_file(PDF_PATH),
        }
        font_info = verify_pdf_arial_only(PDF_PATH)
        artifact_hashes = {fname: sha256_file(HERE / fname) for fname in sorted(json_outputs)}
        artifact_hashes[LEAN_FILE.name] = sha256_file(LEAN_FILE)
        artifact_hashes[fig_info["png_path"]] = fig_info["png_sha256"]
        artifact_hashes[fig_info["pdf_path"]] = fig_info["pdf_sha256"]
        handoff = build_handoff(q1, q2, q3, q4, q5, fig_info, font_info, artifact_hashes)
        validate_handoff(handoff)
        disk = load_strict_json(HANDOFF_PATH)
        validate_handoff(disk)
        if disk != handoff:
            raise AssertionError("wave25_handoff.json mismatch under --check")
        return handoff

    for fname, obj in json_outputs.items():
        write_strict_json(HERE / fname, obj)
    fig_info = build_figure()
    font_info = verify_pdf_arial_only(PDF_PATH)
    artifact_hashes = {fname: sha256_file(HERE / fname) for fname in sorted(json_outputs)}
    artifact_hashes[LEAN_FILE.name] = sha256_file(LEAN_FILE)
    artifact_hashes[fig_info["png_path"]] = fig_info["png_sha256"]
    artifact_hashes[fig_info["pdf_path"]] = fig_info["pdf_sha256"]
    handoff = build_handoff(q1, q2, q3, q4, q5, fig_info, font_info, artifact_hashes)
    validate_handoff(handoff)
    write_strict_json(HANDOFF_PATH, handoff)
    return handoff


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce or verify Wave 25 B6 dP0/dP1/F0 Quiver C2+C4 Gate.")
    parser.add_argument("--check", action="store_true", help="Verify byte-identical reproducibility.")
    args = parser.parse_args()
    h = run_all(check_only=args.check)
    p = h["payload"]
    mode = "CHECK_PASS" if args.check else "BUILT"
    print(f"[{mode}] verdict={p['overall_verdict']} grades={p['probe_grades']} sha={h['payload_sha256'][:16]}")


if __name__ == "__main__":
    main()
