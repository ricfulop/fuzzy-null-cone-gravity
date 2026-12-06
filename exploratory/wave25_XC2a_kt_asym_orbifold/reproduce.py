#!/usr/bin/env python3
"""Deterministic reproduction and --check verifier for Wave 25 X-C2a KT Asymmetric Orbifold Audit."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from typing import Any

from audit_k1_g0 import run_k1_audit
from audit_k2_anomalies import run_k2_audit
from audit_k3_parity import run_k3_audit
from audit_k4_dilaton import run_k4_audit
from figures import PDF_PATH, PNG_PATH, build_figure
from lean_verify import LEAN_FILE, run_k5_audit
from spectra import load_strict_json, sha256_bytes, sha256_file, write_strict_json
from verdict import REQUIRED_PROBES, reduce_verdict

HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"
FROZEN_GATE_SHA256 = "bbb9b95e58e33214f06052e5e857e85799afc8688639e14ee24d28e8f3442b50"
HANDOFF_PATH = HERE / "wave25_handoff.json"
ALLOWED_FONTS = frozenset({"ArialMT", "Arial-BoldMT"})


def canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=True).encode(
        "utf-8"
    )


def verify_pdf_arial_only(pdf_path: Path) -> dict[str, Any]:
    proc = subprocess.run(["pdffonts", str(pdf_path)], capture_output=True, text=True, check=True)
    lines = proc.stdout.splitlines()[2:]
    raw_names = [ln.split()[0] for ln in lines if ln.strip()]
    base_names = sorted({nm.split("+", 1)[-1] for nm in raw_names})
    arial_only = len(base_names) > 0 and set(base_names).issubset(ALLOWED_FONTS)
    return {
        "fonts_detected": base_names,
        "arial_only_verified": arial_only,
    }


def build_handoff_payload(
    k1: dict[str, Any],
    k2: dict[str, Any],
    k3: dict[str, Any],
    k4: dict[str, Any],
    k5: dict[str, Any],
    fig_info: dict[str, Any],
    font_info: dict[str, Any],
    artifact_hashes: dict[str, str],
) -> dict[str, Any]:
    gate = load_strict_json(GATE_PATH)
    gate_sha = sha256_file(GATE_PATH)
    if gate_sha != FROZEN_GATE_SHA256:
        raise ValueError(f"Frozen design_gate.json SHA-256 mismatch: {gate_sha} != {FROZEN_GATE_SHA256}")

    k6_ok = (
        font_info["arial_only_verified"]
        and gate_sha == FROZEN_GATE_SHA256
        and all(len(h) == 64 for h in artifact_hashes.values())
    )
    k6_grade = "VERIFIED_PASS" if k6_ok else "FAIL"

    probe_grades = {
        "K1_c2a_g0_audit": k1["grade"],
        "K2_full_spectrum_gs_anomalies": k2["grade"],
        "K3_c2_dflat_matter_parity": k3["grade"],
        "K4_c1_dilaton_stabilization": k4["grade"],
        "K5_lean_formalization": k5["grade"],
        "K6_repro_hygiene": k6_grade,
    }
    overall_verdict = reduce_verdict(probe_grades)

    r24 = next(
        row
        for row in k4["f2_racetrack_and_coupled_sugra"]["fixed_prefactor_racetrack_scan"]
        if row["alpha_gut_inv"] == 24.0
    )

    payload: dict[str, Any] = {
        "schema": "wave25.XC2a.kt_asym_orbifold.handoff.v1",
        "lane": gate["lane"],
        "auditor": gate["auditor"]["handle"],
        "auditor_model_family": gate["auditor"]["model_family"],
        "upstream_target_commit": gate["upstream_target"]["git_commit"],
        "upstream_builder": gate["upstream_target"]["builder_handle"],
        "baseline_commit": gate["baseline_commit"],
        "quarantined_commits": gate["quarantined_commits"],
        "design_gate_sha256": gate_sha,
        "probe_grades": probe_grades,
        "overall_verdict": overall_verdict,
        "k1_summary": {
            "grade": k1["grade"],
            "pinned_files_matched": k1["all_pinned_sha256_match"],
            "quarantine_clean": k1["quarantine_clean"],
            "isolated_pytest": k1["isolated_pytest_replay"]["summary"],
            "upstream_scope_rows": k1["f1_su5_slice_verification"]["upstream_row_count"],
        },
        "k2_summary": {
            "grade": k2["grade"],
            "models_verified": ["F1", "F2", "F5", "F6"],
            "f1_tr_qa": k2["models"]["F1"]["orthogonal_u1_basis"]["Tr_Q_A"],
            "f2_tr_q3": k2["models"]["F2"]["orthogonal_u1_basis"]["Tr_Q_A"],
            "cubic_traces_exact_count": 80,
            "f1_su3_bar_unique": k2["f1_su3_bar_uniqueness"]["su4_center_and_coupling_unique_up_to_conjugation"],
        },
        "k3_summary": {
            "grade": k3["grade"],
            "total_full_rank_dflat_subsets": k3["summary"]["total_full_rank_dflat_fi_subsets_checked"],
            "full_rank_nontrivial_discrete_on_su5_any_order": k3["summary"][
                "full_rank_nontrivial_discrete_symmetries_any_order"
            ],
            "odd_qchi_theorem_all_4_models": k3["summary"]["odd_qchi_theorem_holds_all_4_models"],
            "f2_min_rpv_singlet_degree": k3["superpotential_and_farkas_audit"]["F2_full_rank"][
                "rpv_dim4_T3_10_T3_5bp_sq"
            ]["min_singlet_degree"],
            "f1_min5_farkas_blocks_rpv_and_exotics": k3["superpotential_and_farkas_audit"]["F1_min5_and_all8"][
                "f1_min5_farkas_Q2_minus_Q3"
            ]["holomorphic_zero_blocks_rpv_and_odd_vectorlike_simultaneously"],
        },
        "k4_summary": {
            "grade": k4["grade"],
            "f1_single_condensate_local_minima": k4["f1_f5_single_condensate_runaway_theorem"][
                "local_minima_count_on_positive_reals"
            ],
            "f2_hb_t2_holomorphically_unliftable": k4["f2_holomorphic_meson_protection"][
                "hb_t2_unliftable_by_any_holomorphic_singlet_monomial"
            ],
            "f2_racetrack_log10_R_at_24": r24["log10_R_required"],
            "f2_racetrack_vb_over_Lambda_b_at_24": r24["vb_req_over_Lambda_b"],
            "f2_coupled_sugra_runaway_to_zero_plus": k4["f2_racetrack_and_coupled_sugra"][
                "coupled_sugra_strictly_decreasing_runaway_to_zero_plus"
            ],
            "f6_su2a_b0_bare": k4["hidden_sector_beta_functions"]["F6"]["b0_bare"]["SU(2)_a"],
        },
        "k5_summary": {
            "grade": k5["grade"],
            "theorem_count": k5["theorem_count"],
            "mutations_rejected": k5["mutations_rejected"],
            "mutation_count": k5["mutation_count"],
            "warning_count": k5["warning_count"],
            "axioms_used": k5["axioms_used"],
            "lean_file_sha256": k5["lean_file_sha256"],
        },
        "k6_summary": {
            "grade": k6_grade,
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
    k1 = run_k1_audit()
    k2 = run_k2_audit()
    k3 = run_k3_audit()
    k4 = run_k4_audit()
    k5 = run_k5_audit()

    json_outputs = {
        "k1_c2a_g0_audit.json": k1,
        "k2_gs_anomalies.json": k2,
        "k3_dflat_parity.json": k3,
        "k4_dilaton_stabilization.json": k4,
        "lean_status.json": k5,
    }

    if check_only:
        for fname, obj in json_outputs.items():
            p = HERE / fname
            if not p.is_file():
                raise FileNotFoundError(f"Missing artifact for --check: {fname}")
            actual_bytes = p.read_bytes()
            rebuilt_bytes = (
                json.dumps(obj, indent=2, sort_keys=True, allow_nan=False, ensure_ascii=True) + "\n"
            ).encode("utf-8")
            if actual_bytes != rebuilt_bytes:
                raise AssertionError(f"Non-deterministic or stale JSON artifact: {fname}")
        if not PNG_PATH.is_file() or not PDF_PATH.is_file():
            raise FileNotFoundError("Missing figure PNG/PDF for --check")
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
        handoff = build_handoff_payload(k1, k2, k3, k4, k5, fig_info, font_info, artifact_hashes)
        validate_handoff(handoff)
        disk_handoff = load_strict_json(HANDOFF_PATH)
        validate_handoff(disk_handoff)
        if disk_handoff != handoff:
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
    handoff = build_handoff_payload(k1, k2, k3, k4, k5, fig_info, font_info, artifact_hashes)
    validate_handoff(handoff)
    write_strict_json(HANDOFF_PATH, handoff)
    return handoff


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce or verify Wave 25 X-C2a KT Asymmetric Orbifold Audit.")
    parser.add_argument("--check", action="store_true", help="Verify byte-identical reproducibility without rewriting.")
    args = parser.parse_args()
    handoff = run_all(check_only=args.check)
    p = handoff["payload"]
    mode = "CHECK_PASS" if args.check else "BUILT"
    print(
        f"[{mode}] verdict={p['overall_verdict']} grades={p['probe_grades']} "
        f"handoff_sha256={handoff['payload_sha256'][:16]}"
    )


if __name__ == "__main__":
    main()
