"""Full post-sweep verification, mutation, handoff-tamper, and figure-hygiene suite for Wave 25 A2."""

from __future__ import annotations

import copy
import json
import os
import subprocess
from pathlib import Path
import pytest

from verdict import compute_verdict

ROOT = Path(__file__).resolve().parent
PDFFONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
ALLOWED_FONTS = {"ArialMT", "Arial-BoldMT"}
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
EXPECTED_FIGURES = [
    "fig1_parseval_escape_vs_lambda",
    "fig2_m2_convergence_and_hankel_tail",
    "fig3_m4_nonlinear_asymmetry_and_tightening",
]


def _load_json(name: str) -> dict:
    return json.loads((ROOT / name).read_text(encoding="utf-8"))


def _validate_handoff_consistency(gate: dict, results: dict, handoff: dict) -> None:
    """Strictly verify every serialized field in handoff.json against results.json and gate."""
    assert handoff["schema_version"] == 1
    assert handoff["track"] == gate["track"]
    assert handoff["lane"] == gate["lane"]
    assert handoff["remote_usd"] == 0.0

    # Recompute verdict from scratch and compare every field
    recomputed = compute_verdict(
        results["verdict"]["task_grades"],
        results["reach_metrics"],
        gate,
    )
    assert handoff["overall_verdict"] == recomputed["overall_verdict"]
    assert handoff["link1_recommendation"] == recomputed["link1_recommendation"]
    assert handoff["c5_sign_upgrade_ready"] == recomputed["c5_sign_upgrade_ready"]
    assert handoff["headline_provenance"] == recomputed["headline_provenance"]
    assert handoff["task_grades"] == recomputed["task_grades"]
    assert handoff["control_exclusions"] == recomputed["control_exclusions"]
    assert handoff["m4_x_max_cutoff_verdict_sensitivity"] == results["m4_x_max_cutoff_verdict_sensitivity"]
    assert handoff["cpu_seconds"] == results["cpu_ledger"]["total_cpu_seconds"]

    # Verify T6 retention was derived from measured M4 interval (never hard-coded)
    assert handoff["headline_provenance"]["t6_retention_source"] == "measured_m4_mhv_interval"
    assert handoff["headline_provenance"]["winning_mhv_estimator"] == "M4_NONLINEAR_SOCP_FINITE_MODEL"
    assert handoff["headline_provenance"]["best_scalar_channel_operator"] == "scalar_stu_g2_over_8pi_GN_Lambda2"

    m1 = results["M1_BRIDGE_LEAN"]
    m2 = results["M2_STRIPPED_IR"]
    m3 = results["M3_DD_STRIP"]
    m4 = results["M4_NONLINEAR_SDP"]
    best_sc_row = m2["best_valid_scalar_at_lambda_1_800"]
    best_dd_g2 = (
        m3["optimized_dd_strip"]["abs_g2_tree_equiv_bound"]
        if m3.get("optimized_dd_strip")
        else m3["published_benchmark_reproduction"]["abs_g2_tree_equiv_bound"]
    )

    expected_headlines = {
        "lean_theorems_verified": m1["theorems_verified"],
        "lean_mutations_killed": m1["mutations_killed"],
        "x21g_single_row_floor_at_1_800": gate["erratum_41_baseline"]["reference_single_row_g0_floor"],
        "x21g_joint_floor_at_1_800": gate["erratum_41_baseline"]["reference_joint_g0_floor"],
        "m2_scalar_published_a0": 65.7,
        "m2_scalar_best_certified_a0": m2["scalar_best_certified_a0"],
        "m2_mhv_best_certified_a0_elim_g2": m2["mhv_best_certified_a0_elim_g2"],
        "m2_scalar_best_abs_g0_at_1_800_ln5": best_sc_row["scalar_abs_g0_tree_bound"],
        "m3_dong_reproduced_eff_log_factor": m3["published_benchmark_reproduction"]["effective_log_replacement_vs_80pi"],
        "m3_dong_reproduced_scalar_g2_over_8pi_GN": m3["published_benchmark_reproduction"]["abs_g2_tree_equiv_bound"],
        "m3_optimized_scalar_g2_over_8pi_GN": best_dd_g2,
        "m4_max_linear_symmetry_error": m4["max_linear_box_symmetry_error"],
        "m4_max_nonlinear_no_born_asymmetry": m4["max_nonlinear_no_born_asymmetry"],
        "m4_max_nonlinear_with_born_asymmetry": m4["max_nonlinear_with_born_asymmetry"],
        "m4_lambda_1_800_linear_abs_g0_min": m4["lambda_1_800_summary"]["linear_box"]["abs_g0_min"],
        "m4_lambda_1_800_nl_born_abs_g0_min": m4["lambda_1_800_summary"]["nonlinear_with_born"]["abs_g0_min"],
        "best_mhv_abs_g0": recomputed["best_mhv_abs_g0"],
        "best_scalar_abs_g2": recomputed["best_scalar_abs_g2"],
        "improvement_factor_vs_x21g_single_row": recomputed["improvement_factor_vs_x21g_single_row"],
    }
    assert set(handoff["headline_numbers"].keys()) == set(expected_headlines.keys())
    for k, exp_v in expected_headlines.items():
        got_v = handoff["headline_numbers"][k]
        if isinstance(exp_v, float):
            assert abs(float(got_v) - exp_v) <= 1e-12 * max(1.0, abs(exp_v)), (
                f"Mismatch on headline field {k}: {got_v} vs {exp_v}"
            )
        else:
            assert got_v == exp_v, f"Mismatch on headline field {k}: {got_v} vs {exp_v}"


def test_results_and_handoff_exist_and_strict_json() -> None:
    gate = _load_json("design_gate.json")
    results = _load_json("results.json")
    handoff = _load_json("handoff.json")
    cpu_ledger = _load_json("cpu_ledger.json")

    for obj in (gate, results, handoff, cpu_ledger):
        text = json.dumps(obj, allow_nan=False)
        assert "NaN" not in text and "Infinity" not in text

    _validate_handoff_consistency(gate, results, handoff)


def test_every_handoff_field_tamper_detected() -> None:
    """Tampering with ANY top-level or headline leaf in handoff.json MUST fail validation."""
    gate = _load_json("design_gate.json")
    results = _load_json("results.json")
    handoff = _load_json("handoff.json")
    _validate_handoff_consistency(gate, results, handoff)

    # Top-level leaf tamper
    top_mutations = [
        ("schema_version", 2),
        ("track", "tampered_track"),
        ("lane", "A9"),
        ("overall_verdict", "SIGN_ESCAPE_FAIL" if handoff["overall_verdict"] != "SIGN_ESCAPE_FAIL" else "SIGN_ESCAPE_T6"),
        ("link1_recommendation", "TAMPERED_REC"),
        ("c5_sign_upgrade_ready", not handoff["c5_sign_upgrade_ready"]),
        ("cpu_seconds", handoff["cpu_seconds"] + 1.0),
        ("remote_usd", 0.01),
    ]
    for key, bad_val in top_mutations:
        bad = copy.deepcopy(handoff)
        bad[key] = bad_val
        with pytest.raises(AssertionError):
            _validate_handoff_consistency(gate, results, bad)

    # Every task_grade leaf tamper
    for t_key, orig_g in handoff["task_grades"].items():
        bad = copy.deepcopy(handoff)
        bad["task_grades"][t_key] = "FAIL" if orig_g != "FAIL" else "PASS"
        with pytest.raises(AssertionError):
            _validate_handoff_consistency(gate, results, bad)

    # Every control_exclusions leaf tamper
    for c_key, orig_b in handoff["control_exclusions"].items():
        bad = copy.deepcopy(handoff)
        bad["control_exclusions"][c_key] = not orig_b
        with pytest.raises(AssertionError):
            _validate_handoff_consistency(gate, results, bad)

    # Every headline_provenance leaf tamper
    for p_key, orig_v in handoff["headline_provenance"].items():
        bad = copy.deepcopy(handoff)
        if isinstance(orig_v, bool):
            bad["headline_provenance"][p_key] = not orig_v
        elif isinstance(orig_v, str):
            bad["headline_provenance"][p_key] = orig_v + "_tampered"
        elif isinstance(orig_v, dict):
            first_k = next(iter(orig_v))
            bad["headline_provenance"][p_key][first_k] = "tampered"
        else:
            bad["headline_provenance"][p_key] = (float(orig_v) + 1.0) if orig_v is not None else 999.0
        with pytest.raises(AssertionError):
            _validate_handoff_consistency(gate, results, bad)

    # Every m4_x_max_cutoff_verdict_sensitivity row tamper
    for idx in range(len(handoff["m4_x_max_cutoff_verdict_sensitivity"])):
        bad = copy.deepcopy(handoff)
        bad["m4_x_max_cutoff_verdict_sensitivity"][idx]["overall_verdict"] = "SIGN_ESCAPE_T6"
        with pytest.raises(AssertionError):
            _validate_handoff_consistency(gate, results, bad)

    # Every headline_numbers leaf tamper
    for h_key, orig_v in handoff["headline_numbers"].items():
        bad = copy.deepcopy(handoff)
        if isinstance(orig_v, bool):
            bad["headline_numbers"][h_key] = not orig_v
        elif isinstance(orig_v, int):
            bad["headline_numbers"][h_key] = orig_v + 1
        else:
            bad["headline_numbers"][h_key] = float(orig_v) * 1.01 + 1e-4
        with pytest.raises(AssertionError):
            _validate_handoff_consistency(gate, results, bad)


def test_input_mutation_changes_physics_outputs() -> None:
    """Mutating a key physics input must measurably change M2/M3/M4 outputs."""
    from dd_strip import evaluate_dd_strip
    from ir_stripped import optimize_mhv_graviton_stripped
    from nonlinear_sdp import _build_ir_safe_row_and_dispersion, evaluate_pair

    # M2 mutation: shrinking q_max raises optimal a0
    m2_a = optimize_mhv_graviton_stripped(q_max=0.75, degree=6, edge_power=3, eliminate_g2=False)
    m2_b = optimize_mhv_graviton_stripped(q_max=0.55, degree=6, edge_power=3, eliminate_g2=False)
    assert m2_a["success"] and m2_b["success"]
    assert m2_b["a0_optimal"] - m2_a["a0_optimal"] > 10.0

    # M3 mutation: shifting Y0 changes the DD-strip graviton bound
    b1 = evaluate_dd_strip(Y0_Lambda=65.0, m_spectral_max=41)
    b2 = evaluate_dd_strip(Y0_Lambda=55.0, m_spectral_max=41)
    assert abs(b1["bound_coeff_per_GN"] - b2["bound_coeff_per_GN"]) > 10.0

    # M4 mutation: at sub-Planckian lambda=0.01, flipping Born sign shifts g0_min & g0_max
    d = _build_ir_safe_row_and_dispersion(J_max=4, N_x=10)
    r_pos = evaluate_pair(d, 0.01, "nonlinear_with_born")
    d_neg = copy.deepcopy(d)
    d_neg["B_born"] = -d["B_born"]
    r_neg = evaluate_pair(d_neg, 0.01, "nonlinear_with_born")
    assert r_pos["ok"] and r_neg["ok"]
    assert abs(r_pos["g0_min"] - r_neg["g0_min"]) > 0.1
    assert abs(r_pos["g0_max"] - r_neg["g0_max"]) > 0.1

    # Super-Planckian lambda=0.1 must cleanly report infeasible with JSON null metrics
    r_super = evaluate_pair(d, 0.1, "nonlinear_with_born")
    assert r_super["ok"] is False
    assert r_super["g0_min"] is None and r_super["g0_max"] is None


def test_physics_headline_invariants() -> None:
    """Verify quantitative invariants across M1-M4."""
    results = _load_json("results.json")
    m1 = results["M1_BRIDGE_LEAN"]
    m2 = results["M2_STRIPPED_IR"]
    m3 = results["M3_DD_STRIP"]
    m4 = results["M4_NONLINEAR_SDP"]

    assert m1["theorems_verified"] >= 12
    assert m1["warnings"] == 0
    assert m1["sorry_count"] == 0
    assert m1["mutations_killed"] >= 4

    assert m2["scalar_best_certified_a0"] is not None
    assert m2["scalar_best_certified_a0"] > 0.0
    assert m2["mhv_best_certified_a0_elim_g2"] is not None
    assert m2["mhv_best_certified_a0_elim_g2"] > 0.0

    assert m3["published_benchmark_reproduction"]["spectral_vs_2d_quad_rel_diff"] < 1e-4
    assert m3["published_benchmark_reproduction"]["g2_wall_layer_fraction"] < 1e-5

    assert m4["max_linear_box_symmetry_error"] < 1e-6
    assert m4["max_dual_certificate_residual"] < 1e-5


def test_figures_arial_only_and_300dpi() -> None:
    """Verify every figure has 300-dpi PNG and Arial-only PDF fonts via pdffonts."""
    fig_dir = ROOT / "figures"
    for stem in EXPECTED_FIGURES:
        png = fig_dir / f"{stem}.png"
        pdf = fig_dir / f"{stem}.pdf"
        assert png.exists(), f"Missing PNG: {png}"
        assert pdf.exists(), f"Missing PDF: {pdf}"

        # Check PNG DPI from pHYs chunk via matplotlib/PIL
        from PIL import Image

        with Image.open(png) as img:
            dpi = img.info.get("dpi", (0, 0))
            assert round(dpi[0]) == 300 and round(dpi[1]) == 300, (
                f"Expected 300 dpi for {png}, got {dpi}"
            )

        # Check pdffonts: strip 6-char subset prefix before '+'
        proc = subprocess.run(
            [str(PDFFONTS_BIN), str(pdf)],
            capture_output=True,
            text=True,
            check=True,
        )
        lines = proc.stdout.splitlines()[2:]
        assert len(lines) >= 1, f"No fonts embedded in {pdf}"
        for ln in lines:
            if not ln.strip():
                continue
            raw_font = ln.split()[0]
            base_font = raw_font.split("+", 1)[1] if "+" in raw_font else raw_font
            assert base_font in ALLOWED_FONTS, (
                f"Non-Arial font '{raw_font}' (base '{base_font}') in {pdf}"
            )


def test_full_folder_hygiene_and_report() -> None:
    """Verify report.md exists with required sections and zero banned tokens/control bytes."""
    report = (ROOT / "report.md").read_text(encoding="utf-8")
    assert "## Honest Open Limits" in report
    for label in ("VERIFIED_PASS", "OPEN"):
        assert label in report

    for path in ROOT.rglob("*"):
        if not path.is_file():
            continue
        if path.suffix in {".png", ".pdf", ".pyc"} or "__pycache__" in path.parts:
            continue
        data = path.read_bytes()
        assert BANNED_TOKEN.encode("ascii") not in data.lower(), (
            f"Banned token found in {path}"
        )
        for b in data:
            if b < 0x20 and b not in (0x09, 0x0A, 0x0D):
                raise AssertionError(f"Control byte {hex(b)} in {path}")
            if b == 0x7F:
                raise AssertionError(f"DEL byte 0x7F in {path}")
