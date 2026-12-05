"""Single deterministic entry point reproducing all Wave 25 X-C1 audit artifacts.

Usage:
  python3 -B reproduce.py          # regenerate all JSONs, Lean status, figures, and handoff
  python3 -B reproduce.py --check  # verify committed JSON artifacts match live recomputation
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import audit_p1_p2
import audit_p3
import figures
import lean_verify
from verdict import compute_verdict

HERE = Path(__file__).resolve().parent
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
ALLOWED_PDF_FONTS = frozenset({"ArialMT", "Arial-BoldMT"})
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def check_pdf_fonts(pdf_path: Path) -> dict[str, object]:
    proc = subprocess.run(
        [str(PDF_FONTS_BIN), str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    # Skip header (2 lines)
    fonts: list[str] = []
    for ln in lines[2:]:
        raw_name = ln.split()[0]
        base_name = raw_name.split("+", 1)[1] if "+" in raw_name else raw_name
        fonts.append(base_name)
    disallowed = sorted({f for f in fonts if f not in ALLOWED_PDF_FONTS})
    return {
        "pdf": pdf_path.name,
        "fonts_stripped": sorted(set(fonts)),
        "disallowed_fonts": disallowed,
        "arial_only_ok": len(fonts) > 0 and len(disallowed) == 0,
    }


def check_local_hygiene(pdf_path: Path) -> dict[str, object]:
    allowed_ctrl = {0x09, 0x0A, 0x0D}
    banned_hits: list[str] = []
    ctrl_hits: list[str] = []
    for fpath in sorted(HERE.rglob("*")):
        if fpath.is_dir() or "__pycache__" in fpath.parts or fpath.suffix in {".png", ".pdf", ".pyc"}:
            continue
        raw = fpath.read_bytes()
        for b in raw:
            if (b < 0x20 and b not in allowed_ctrl) or b == 0x7F:
                ctrl_hits.append(str(fpath.relative_to(HERE)))
                break
        if BANNED_TOKEN in raw.decode("utf-8").lower():
            banned_hits.append(str(fpath.relative_to(HERE)))
    font_check = check_pdf_fonts(pdf_path)
    quarantine_clean = True
    for bad in ("c3c4dca", "a0a5f68", "417c8be"):
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, "HEAD"],
            cwd=HERE,
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 1:
            quarantine_clean = False
    ok = (
        len(banned_hits) == 0
        and len(ctrl_hits) == 0
        and bool(font_check["arial_only_ok"])
        and quarantine_clean
    )
    return {
        "banned_token_hits": banned_hits,
        "control_byte_hits": ctrl_hits,
        "pdf_font_check": font_check,
        "quarantine_clean": quarantine_clean,
        "hygiene_ok": ok,
    }


def derive_grades(
    p12: dict[str, object],
    p3: dict[str, object],
    lean: dict[str, object],
    hygiene: dict[str, object],
) -> dict[str, str]:
    """Compute per-gate grades strictly from measured audit outputs."""
    p1 = p12["p1"]
    p2 = p12["p2_node"]
    tot = p3["totals"]

    # A1: P1 algebra & Z_2 charges
    a1_ok = (
        bool(p1["sylvester_identity_verified"])
        and bool(p1["upstream_comparison"]["all_match"])
        and p1["z2_charges"]["10"] == 1
        and p1["z2_charges"]["5_7"] == 1
        and p1["z2_charges"]["5_-3"] == 1
        and p1["z2_charges"]["5_2_H"] == 0
        and p1["operator_parities_mod2"]["RPV_dim4_10_5barM_5barM"] == 1
        and p1["operator_parities_mod2"]["RPV_bilinear_5H_5barM"] == 1
    )
    grade_a1 = "VERIFIED_PASS" if a1_ok else "FAIL"

    # A2a: P2 node fibre type & resolved smoothness
    sm = p2["fourfold_smoothness_at_node"]
    if not (sm["smooth_generically"] and sm["no_4612_at_generic_node"] and sm["no_nonflat_fibre_at_generic_node"]):
        grade_a2a = "FAIL"
    elif bool(p2["helix_I7_label_accurate"]):
        grade_a2a = "VERIFIED_PASS"
    else:
        grade_a2a = "PASS_WITH_CORRECTION"

    # A2b: Koszul surjectivity
    a_kos_ok = tot["A_pass_total"] - tot["A_koszul_h1_nonzero"]
    b_kos_ok = tot["B_pass_total"] - tot["B_koszul_h1_nonzero"]
    if a_kos_ok == 0 and b_kos_ok == 0:
        grade_a2b = "FAIL"
    elif tot["A_koszul_h1_nonzero"] == 0 and tot["B_koszul_h1_nonzero"] == 0:
        grade_a2b = "VERIFIED_PASS"
    else:
        grade_a2b = "PASS_WITH_CORRECTION"

    # A2c: Yukawa incidence & max(h0_C2) bias
    if tot["A_any_yukawa_viable"] == 0 and tot["B_any_yukawa_viable"] == 0:
        grade_a2c = "FAIL"
    elif (
        tot["A_zero_yukawa_all_splits"] == 0
        and tot["B_zero_yukawa_all_splits"] == 0
        and tot["A_best_split_zero_yukawa"] == 0
        and tot["B_best_split_zero_yukawa"] == 0
        and tot["B_best_split_non_nef_C2"] == 0
    ):
        grade_a2c = "VERIFIED_PASS"
    else:
        grade_a2c = "PASS_WITH_CORRECTION"

    # A3: Independent P3 dP_2..dP_8 enumeration
    if tot["upstream_count_mismatches"] != 0:
        grade_a3 = "FAIL"
    elif tot["B_extended_extra_hits"] == 0:
        grade_a3 = "VERIFIED_PASS"
    else:
        grade_a3 = "PASS_WITH_CORRECTION"

    # A4: Pure-Init Lean 4.36.0 formalization
    grade_a4 = "VERIFIED_PASS" if bool(lean["pass"]) else "FAIL"

    # A6: Hygiene
    grade_a6 = "VERIFIED_PASS" if bool(hygiene["hygiene_ok"]) else "FAIL"

    return {
        "A1_p1_algebra": grade_a1,
        "A2a_node_fibre_smoothness": grade_a2a,
        "A2b_koszul_realizability": grade_a2b,
        "A2c_yukawa_incidence_filter": grade_a2c,
        "A3_p3_dp_enumeration": grade_a3,
        "A4_lean_formalization": grade_a4,
        "A6_hygiene": grade_a6,
    }


def build_handoff(
    gate: dict[str, object],
    p12: dict[str, object],
    p3: dict[str, object],
    lean: dict[str, object],
    hygiene: dict[str, object],
) -> dict[str, object]:
    grades = derive_grades(p12, p3, lean, hygiene)
    verdict_obj = compute_verdict(grades)
    p1 = p12["p1"]
    p2 = p12["p2_node"]
    tot = p3["totals"]

    dp2_p4 = next(w for w in p3["lean_witnesses"] if w["label"] == "dp2_p4_witness")
    dp2_split = dp2_p4["split"]

    return {
        "audit_id": gate["audit_id"],
        "auditor": gate["auditor"],
        "audited_author": gate["audited_author"],
        "base_commit": gate["base_commit"],
        "design_gate_sha256": hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest(),
        "audited_input_sha256": gate["audited_inputs"]["files_sha256"],
        "verdict": verdict_obj["verdict"],
        "verdict_reason": verdict_obj["reason"],
        "grades": verdict_obj["grades"],
        "grade_tally": verdict_obj["tally"],
        "p1_summary": {
            "ord_f": p1["ord_f"],
            "ord_g": p1["ord_g"],
            "ord_Delta": p1["ord_Delta"],
            "class_sum_KLS": p1["class_sum_KLS"],
            "upstream_all_match": p1["upstream_comparison"]["all_match"],
            "rpv_dim4_parity_mod2": p1["operator_parities_mod2"]["RPV_dim4_10_5barM_5barM"],
            "dim5_qqql_parity_mod2": p1["operator_parities_mod2"]["dim5_QQQL_10_10_10_5barM"],
        },
        "p2_node_summary": {
            "D5_at_node_is_zero": p2["D5_at_node_is_zero"],
            "D6_at_node_is_zero": p2["D6_at_node_is_zero"],
            "ord_z_Delta_at_generic_node": p2["ord_z_Delta_at_generic_node"],
            "ord_t_Delta_along_transverse_curve": p2["ord_t_Delta_along_transverse_curve"],
            "resolved_component_count_generic_node": p2["resolved_fibre_component_count_at_generic_node"],
            "resolved_kodaira_type_generic_node": p2["resolved_kodaira_type_at_generic_node"],
            "control_CH_cap_M5bar_kodaira_type": p2["control_CH_cap_M5bar"]["kodaira_type"],
            "fourfold_smooth_generically": p2["fourfold_smoothness_at_node"]["smooth_generically"],
            "no_4612_at_generic_node": p2["fourfold_smoothness_at_node"]["no_4612_at_generic_node"],
            "no_nonflat_at_generic_node": p2["fourfold_smoothness_at_node"]["no_nonflat_fibre_at_generic_node"],
            "helix_I7_label_accurate": p2["helix_I7_label_accurate"],
        },
        "p3_summary": {
            "weyl_minus_one_counts": [e["minus_one_curves_weyl"] for e in p3["per_n"]],
            "weyl_root_orbit_counts": [e["root_orbit_count"] for e in p3["per_n"]],
            "upstream_count_mismatches": tot["upstream_count_mismatches"],
            "optionA_pass_total": tot["A_pass_total"],
            "optionA_koszul_h1_nonzero": tot["A_koszul_h1_nonzero"],
            "optionA_any_yukawa_viable": tot["A_any_yukawa_viable"],
            "optionA_zero_yukawa_all_splits": tot["A_zero_yukawa_all_splits"],
            "optionA_best_split_zero_yukawa": tot["A_best_split_zero_yukawa"],
            "optionA_joint_clean": tot["A_joint_clean"],
            "optionB_pass_total": tot["B_pass_total"],
            "optionB_koszul_h1_nonzero": tot["B_koszul_h1_nonzero"],
            "optionB_any_yukawa_viable": tot["B_any_yukawa_viable"],
            "optionB_zero_yukawa_all_splits": tot["B_zero_yukawa_all_splits"],
            "optionB_best_split_zero_yukawa": tot["B_best_split_zero_yukawa"],
            "optionB_best_split_non_nef_C2": tot["B_best_split_non_nef_C2"],
            "optionB_best_split_neg_genus_C2": tot["B_best_split_neg_genus_C2"],
            "optionB_joint_clean": tot["B_joint_clean"],
            "optionB_extended_extra_hits_ab7to12": tot["B_extended_extra_hits"],
        },
        "p4_dp2_local_witness": {
            "n": dp2_p4["n"],
            "c": dp2_p4["c"],
            "N": dp2_p4["N"],
            "l": dp2_p4["l"],
            "h1_koszul": dp2_p4["h1_koszul"],
            "points_p": dp2_p4["points_p"],
            "points_so12": dp2_p4["points_so12"],
            "C1": dp2_split["C1"],
            "C2": dp2_split["C2"],
            "h0_C2": dp2_split["h0_C2"],
            "C1_dot_T10": dp2_split["C1_dot_T10"],
            "C1_dot_beta0": dp2_split["C1_dot_beta0"],
            "C1_dot_gamma1": dp2_split["C1_dot_gamma1"],
            "C1_dot_C2": dp2_split["C1_dot_C2"],
            "g_C2": dp2_split["g_C2"],
            "C2_nef": dp2_split["C2_nef"],
            "yukawa_viable": dp2_split["yukawa_viable"],
        },
        "lean_summary": {
            "pure_init": lean["pure_init"],
            "compile_ok": lean["compile_ok"],
            "warnings": lean["warnings"],
            "has_sorry": lean["has_sorry"],
            "has_native_decide": lean["has_native_decide"],
            "theorem_count": lean["theorem_count"],
            "axioms_used": lean["axioms_used"],
            "mutations_tested": lean["mutations_tested"],
            "mutations_rejected": lean["mutations_rejected"],
            "pass": lean["pass"],
        },
        "hygiene_summary": {
            "arial_only_ok": hygiene["pdf_font_check"]["arial_only_ok"],
            "fonts_stripped": hygiene["pdf_font_check"]["fonts_stripped"],
            "quarantine_clean": hygiene["quarantine_clean"],
            "remote_spend_usd": 0,
            "hygiene_ok": hygiene["hygiene_ok"],
        },
        "scope_boundaries": {
            "core_link_status": "Link 3 local P1-P3 mechanism certified with corrections; P4 global base, P5 G4 flux, C1 moduli stabilization, and full C2/C4 stay OPEN here",
            "tier_label": "At most strict Tier A candidate locally (dim-4 RPV forbidden; dim-5 QQQL/udue allowed per Erratum 25)",
        },
    }


def compute_all(draw: bool = True) -> dict[str, dict[str, object]]:
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    mirror = Path(gate["audited_inputs"]["mirror_dir"])
    for fname, expected_sha in gate["audited_inputs"]["files_sha256"].items():
        actual = hashlib.sha256((mirror / fname).read_bytes()).hexdigest()
        if actual != expected_sha:
            raise RuntimeError(f"Pinned upstream input {fname} changed: {actual} != {expected_sha}")

    p12 = audit_p1_p2.run(mirror)
    p3 = audit_p3.run(mirror)
    lean = lean_verify.verify_lean()
    pdf_path = HERE / "figures" / "xc1_dp_audit_summary.pdf"
    if draw:
        _, pdf_path = figures.draw_figures(p3)
    hygiene = check_local_hygiene(pdf_path)
    handoff = build_handoff(gate, p12, p3, lean, hygiene)
    return {
        "p1_p2_audit.json": p12,
        "p3_audit.json": p3,
        "lean_status.json": lean,
        "wave25_handoff.json": handoff,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproduce or check Wave 25 X-C1 audit artifacts.")
    parser.add_argument("--check", action="store_true", help="Verify committed outputs match live replay.")
    args = parser.parse_args()

    recomputed = compute_all(draw=not args.check)
    if args.check:
        for fname, fresh in recomputed.items():
            committed = json.loads((HERE / fname).read_text(encoding="utf-8"))
            if committed != fresh:
                print(f"MISMATCH in {fname}", file=sys.stderr)
                return 1
        print("CHECK PASS: all 4 JSON artifacts match live recomputation exactly.")
        return 0

    for fname, payload in recomputed.items():
        (HERE / fname).write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"REPRODUCE PASS: verdict={recomputed['wave25_handoff.json']['verdict']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
