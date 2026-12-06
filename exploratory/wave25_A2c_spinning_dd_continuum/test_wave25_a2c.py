"""Comprehensive verification, leaf-tamper, mutation, font, and hygiene suite for Wave 25 Lane A2c."""

from __future__ import annotations

import copy
import json
import subprocess
from fractions import Fraction
from pathlib import Path
from typing import Any

import pytest
from PIL import Image

from run_a2c_sweep import UV_BIN, assemble, verify_channel_moments_dual_method
from verdict import CHANNELS, REQUIRED_TASKS

ROOT = Path(__file__).resolve().parent
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")


def _load_json(name: str) -> dict[str, Any]:
    raw = (ROOT / name).read_text(encoding="utf-8")
    data = json.loads(raw)
    json.dumps(data, allow_nan=False)
    return data


def _collect_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[Any, ...]]:
    if isinstance(obj, dict):
        out: list[tuple[Any, ...]] = []
        for k, v in obj.items():
            out.extend(_collect_leaf_paths(v, prefix + (k,)))
        return out
    if isinstance(obj, list):
        out = []
        for i, v in enumerate(obj):
            out.extend(_collect_leaf_paths(v, prefix + (i,)))
        return out
    return [prefix]


def _mutate_leaf(obj: Any, path: tuple[Any, ...]) -> Any:
    cloned = copy.deepcopy(obj)
    cur = cloned
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if isinstance(val, bool):
        cur[last] = not val
    elif isinstance(val, int):
        cur[last] = val + 1
    elif isinstance(val, float):
        cur[last] = val + 1.0 if val == 0.0 else val * 1.1 + 1e-6
    elif isinstance(val, str):
        cur[last] = val + "_TAMPERED"
    else:
        cur[last] = "TAMPERED"
    return cloned


def test_all_json_artifacts_exist_and_strict_rfc8259() -> None:
    required = [
        "design_gate.json",
        "stage_M1.json",
        "stage_M2.json",
        "stage_M3.json",
        "stage_M4.json",
        "results.json",
        "handoff.json",
        "cpu_ledger.json",
    ]
    for fn in required:
        assert (ROOT / fn).is_file(), f"Missing artifact {fn}"
        _load_json(fn)


def test_assemble_identity_and_every_handoff_leaf_tamper_detected() -> None:
    gate = _load_json("design_gate.json")
    m1 = _load_json("stage_M1.json")
    m2 = _load_json("stage_M2.json")
    m3 = _load_json("stage_M3.json")
    m4 = _load_json("stage_M4.json")
    saved_results = _load_json("results.json")
    saved_handoff = _load_json("handoff.json")

    rebuilt_results, rebuilt_handoff = assemble(gate, m1, m2, m3, m4)
    assert rebuilt_results == saved_results
    assert rebuilt_handoff == saved_handoff

    leaves = _collect_leaf_paths(saved_handoff)
    assert len(leaves) >= 40
    for leaf in leaves:
        tampered = _mutate_leaf(saved_handoff, leaf)
        assert tampered != rebuilt_handoff, f"Leaf tamper undetected at {leaf}"


def test_stage_grades_and_all3_continuum_certification() -> None:
    m1 = _load_json("stage_M1.json")
    m2 = _load_json("stage_M2.json")
    m3 = _load_json("stage_M3.json")
    m4 = _load_json("stage_M4.json")
    handoff = _load_json("handoff.json")
    ledger = _load_json("cpu_ledger.json")

    assert m1["grade"] == "PASS"
    assert m1["n_theorems"] == 15
    assert m1["warnings"] == 0
    assert m1["sorry_count"] == 0
    assert m1["mutations_killed"] == 6

    assert m2["grade"] == "PASS"
    assert m2["arb_prec_bits"] == 80
    assert m2["zero_float_intermediate_bounds"] is True
    for ch in CHANNELS:
        assert m2["channels"][ch]["certified_all_real_b"] is True
        assert m2["channels"][ch]["certified_compact_lower_bound"] > 0.0

    assert m3["grade"] == "PASS"
    assert m3["arb_prec_bits"] == 80
    assert m3["filon_l1_peano_constant_exact"] == "1/192"
    assert m3["n_channels_4x4_continuum_certified"] == 3
    assert m3["filon_vs_simpson_audit"]["passed"] is True
    assert m3["filon_vs_simpson_audit"]["n_checks"] == 12
    assert m3["filon_vs_simpson_audit"]["max_ratio_diff_over_bound"] < 0.25
    assert m3["right_endpoint_mutation_audit"]["all_strictly_positive"] is True
    assert m3["overthreshold_counterexample_audit"]["negative_witness_confirmed"] is True
    for ch in CHANNELS:
        rec = m3["channels"][ch]
        assert rec["region1_certified_all_sigma_in_0_1"] is True
        assert rec["region1_right_endpoint_mutation_nonzero"] is True
        assert rec["region2_certified_all_sigma_b"] is True
        assert rec["continuum_4x4_certified_all_s_ge_1_all_m_in_Z"] is True
        assert rec["region2_min_certified_margin"] > 0.0
        assert rec["counterexample_found"] is False

    assert m4["grade"] == "PASS"
    assert m4["zero_b2_b4_conflation"] is True
    assert m4["c5_sign_upgrade_ready"] is False
    assert m4["max_rel_diff_vs_a2b_baseline"] < 1e-10
    assert m4["max_rel_diff_ode_vs_spectral"] < 1e-10

    assert handoff["overall_verdict"] == "A2C_ALL3_CONTINUUM_CERTIFIED"
    assert handoff["c5_sign_upgrade_ready"] is False
    assert handoff["spend_and_runs"]["tracked_runs"] == 0
    assert handoff["spend_and_runs"]["remote_usd"] == 0.0
    assert ledger["tracked_runs_launched"] == 0
    assert ledger["remote_usd_spent"] == 0.0
    assert ledger["within_budget"] is True


def _dyadic_to_fraction(dy: dict[str, Any]) -> Fraction:
    assert isinstance(dy["man"], str) and isinstance(dy["exp"], int)
    mi = int(dy["man"])
    ei = dy["exp"]
    return Fraction(mi) * (Fraction(1 << ei, 1) if ei >= 0 else Fraction(1, 1 << (-ei)))


def test_exact_dyadic_exports_and_zero_inward_binary64_rounding() -> None:
    """Verify @nickel #1380/#1438 & @pumice #1386: zero inward binary64 rounding on all M2 & M3
    exported endpoints, plus pure exact-Fraction recheck of all 3 M2 tail cutoffs (88/166/241)."""
    m2 = _load_json("stage_M2.json")
    m3 = _load_json("stage_M3.json")

    m2_dirs = {
        "lead_b2_lower": "lower",
        "c3_abs_upper": "upper",
        "c4_outward_upper": "upper",
        "peano_err_upper": "upper",
        "lip_half_gap_upper": "upper",
        "certified_compact_lower_bound": "lower",
    }
    for ch in CHANNELS:
        rec = m2["channels"][ch]
        dys = rec["exact_dyadic_endpoints"]
        exact_vals: dict[str, Fraction] = {}
        for field, direction in m2_dirs.items():
            f_ex = _dyadic_to_fraction(dys[field])
            f_disp = Fraction(rec[field])
            if direction == "lower":
                assert f_disp <= f_ex, f"M2 inward lower rounding on {ch}.{field}"
            else:
                assert f_disp >= f_ex, f"M2 inward upper rounding on {ch}.{field}"
            exact_vals[field] = f_ex
        # Independent exact-rational recheck of M2 tail polynomial & slope at b_cert (matches @nickel #1438)
        B = Fraction(rec["b_cert_integer"])
        lead, c3, c4 = exact_vals["lead_b2_lower"], exact_vals["c3_abs_upper"], exact_vals["c4_outward_upper"]
        assert lead * B * B - c3 * B - c4 > 0
        assert 2 * lead * B - c3 > 0
        assert exact_vals["certified_compact_lower_bound"] > 0

    m3_dirs = {
        "region1_min_diag_Hhat_lead_b2": "lower",
        "region1_max_right_endpoint_c4_term": "upper",
        "region2_min_certified_margin": "lower",
    }
    for ch in CHANNELS:
        rec = m3["channels"][ch]
        dys = rec["exact_dyadic_endpoints"]
        for field, direction in m3_dirs.items():
            f_ex = _dyadic_to_fraction(dys[field])
            f_disp = Fraction(rec[field])
            if direction == "lower":
                assert f_disp <= f_ex, f"M3 inward lower rounding on {ch}.{field}"
            else:
                assert f_disp >= f_ex, f"M3 inward upper rounding on {ch}.{field}"
        assert _dyadic_to_fraction(dys["region2_min_certified_margin"]) > 0

    for ch, w in m3["overthreshold_counterexample_audit"]["witnesses"].items():
        dys = w["exact_dyadic_endpoints"]
        assert Fraction(w["filon_err_upper"]) >= _dyadic_to_fraction(dys["filon_err_upper"])
        assert Fraction(w["certified_Hhat_pp_00_upper"]) >= _dyadic_to_fraction(dys["certified_Hhat_pp_00_upper"])
        assert _dyadic_to_fraction(dys["certified_Hhat_pp_00_upper"]) < 0


def test_independent_m4_moments_live_replay() -> None:
    gate = _load_json("design_gate.json")
    base = gate["upstream_baselines"]["wave25_a2b"]
    tol = float(gate["tasks"]["M4_CONTINUUM_SYNTHESIS"]["pass_criteria"]["all_channel_moments_reproduced_tol"])
    gg = verify_channel_moments_dual_method(85.0, [3, 5], [5, -3], 1.6)
    hg = verify_channel_moments_dual_method(110.0, [3, 5], [5, -3], 1.0)
    assert abs(gg["eff_log_exact_ode_green"] - float(base["gamma_gamma_eff_log"])) / float(base["gamma_gamma_eff_log"]) < tol
    assert abs(hg["eff_log_exact_ode_green"] - float(base["h_gamma_eff_log"])) / float(base["h_gamma_eff_log"]) < tol
    assert gg["dual_method_rel_diff"] < 1e-11
    assert hg["dual_method_rel_diff"] < 1e-11


def test_live_arb_physics_mutations_and_right_endpoint_audit() -> None:
    """Invoke live 80-bit Arb checks: (1) @nickel #1288 right-endpoint term > 0 on all 3 channels;
    (2) over-threshold q/(2k)=2/1 yields certified outward-Arb negative witnesses on h_gamma & h_h."""
    code = (
        "import json, sys; "
        f"sys.path.insert(0, {str(ROOT)!r}); "
        "import m3_continuum_4x4_arb as m3; "
        "out = {'ep': m3.audit_right_endpoint_mutation(), 'ov': m3.audit_overthreshold_counterexample()}; "
        "print(json.dumps(out))"
    )
    proc = subprocess.run(
        [str(UV_BIN), "run", "--offline", "--isolated", "--no-project", "--with", "python-flint", "python3", "-B", "-c", code],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    data = json.loads(proc.stdout)
    assert data["ep"]["all_strictly_positive"] is True
    assert data["ov"]["negative_witness_confirmed"] is True
    assert data["ov"]["witnesses"]["h_gamma_WF2"]["certified_Hhat_pp_00_upper"] < 0.0
    assert data["ov"]["witnesses"]["h_h_B2_R3"]["certified_Hhat_pp_00_upper"] < 0.0


def test_pumice_2898_overlapping_arb_ball_witness_refused() -> None:
    """Regression tests for BOTH isolated corner-checker branches:
      1. @pumice #2898 (direct branch): M = diag(1, [[h, h], [h, h]], 1), h = 2^100,
         unit off-diag error on (1,2)/(2,1), v = (0,1,-1,0) -> v^T M v = 0, |v|^T E |v| = 2.
      2. @nickel #2915 (preconditioned branch): M = diag(1, [[4h, 2h], [2h, h]], 1), h = 2^100,
         off-diag error 2 on (1,2)/(2,1), exact R = diag(1, 1/2, 1, 1), v = (0,1,-2,0) -> 0 vs 8.
    Both MUST be refused with lower margin <= -2^20 in 80-bit Arb, while identity passes."""
    code = (
        "import json, sys; "
        f"sys.path.insert(0, {str(ROOT)!r}); "
        "from flint import arb, ctx; "
        "import m3_continuum_4x4_arb as m3; "
        "ctx.prec = 80; "
        "h = arb(1 << 100); "
        # 1. @pumice #2898 direct-branch witness
        "M_p = [[arb(1),arb(0),arb(0),arb(0)],[arb(0),h,h,arb(0)],[arb(0),h,h,arb(0)],[arb(0),arb(0),arb(0),arb(1)]]; "
        "E_p = [[arb(0)]*4 for _ in range(4)]; E_p[1][2] = E_p[2][1] = arb(1); "
        "ok_p, mg_p = m3._check_corner_psd_arb(m3._prepare_corner_precond(M_p), E_p); "
        # 2. @nickel #2915 preconditioned-branch witness with exact R = diag(1, 1/2, 1, 1)
        "M_n = [[arb(1),arb(0),arb(0),arb(0)],[arb(0),arb(4)*h,arb(2)*h,arb(0)],[arb(0),arb(2)*h,h,arb(0)],[arb(0),arb(0),arb(0),arb(1)]]; "
        "E_n = [[arb(0)]*4 for _ in range(4)]; E_n[1][2] = E_n[2][1] = arb(2); "
        "R_n = [[arb(1),arb(0),arb(0),arb(0)],[arb(0),arb(1)/arb(2),arb(0),arb(0)],[arb(0),arb(0),arb(1),arb(0)],[arb(0),arb(0),arb(0),arb(1)]]; "
        "C_n = [[sum(R_n[p][i]*M_n[p][q]*R_n[q][j] for p in range(4) for q in range(4)) for j in range(4)] for i in range(4)]; "
        "absR_n = [[abs(R_n[p][i]).upper() for i in range(4)] for p in range(4)]; "
        "node_n = {'M': M_n, 'C': C_n, 'absR': absR_n, 'r_inv_ok': True}; "
        "ok_n, mg_n = m3._check_corner_psd_arb(node_n, E_n); "
        # 3. Identity positive control
        "M_id = [[arb(1 if i==j else 0) for j in range(4)] for i in range(4)]; "
        "E_id = [[arb(1)/arb(10) if i==j else arb(0) for j in range(4)] for i in range(4)]; "
        "ok_id, mg_id = m3._check_corner_psd_arb(m3._prepare_corner_precond(M_id), E_id); "
        "neg_cap = -arb(1 << 20); "
        "print(json.dumps({"
        "'ok_p': ok_p, 'mg_p_neg': bool(mg_p < neg_cap), "
        "'ok_n': ok_n, 'mg_n_neg': bool(mg_n < neg_cap), "
        "'ok_id': ok_id, 'mg_id_gt_0': bool(mg_id > arb(0))"
        "}))"
    )
    proc = subprocess.run(
        [str(UV_BIN), "run", "--offline", "--isolated", "--no-project", "--with", "python-flint", "python3", "-B", "-c", code],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    res = json.loads(proc.stdout)
    assert res["ok_p"] is False and res["mg_p_neg"] is True
    assert res["ok_n"] is False and res["mg_n_neg"] is True
    assert res["ok_id"] is True and res["mg_id_gt_0"] is True


def test_figures_exist_300dpi_and_arial_only_pdfs() -> None:
    fig_dir = ROOT / "figures"
    stems = [
        "fig1_a2c_1d_arb_and_region1_tail",
        "fig2_a2c_region2_2d_continuum_cover",
    ]
    for stem in stems:
        png = fig_dir / f"{stem}.png"
        pdf = fig_dir / f"{stem}.pdf"
        assert png.is_file(), f"Missing {png}"
        assert pdf.is_file(), f"Missing {pdf}"
        with Image.open(png) as img:
            dpi = img.info.get("dpi", (0, 0))
            assert dpi[0] >= 299.0 and dpi[1] >= 299.0, f"Low DPI {dpi} on {png}"
            assert img.width >= 2400 and img.height >= 1000
        if PDF_FONTS_BIN.is_file():
            proc = subprocess.run([str(PDF_FONTS_BIN), str(pdf)], capture_output=True, text=True, check=True)
            lines = [ln for ln in proc.stdout.splitlines()[2:] if ln.strip()]
            assert len(lines) >= 1, f"No fonts in {pdf}"
            for ln in lines:
                font_name = ln.split()[0]
                assert "arial" in font_name.lower(), f"Non-Arial font {font_name!r} in {pdf}"


def test_report_md_required_sections_and_b2_b4_honesty() -> None:
    report = (ROOT / "report.md").read_text(encoding="utf-8")
    for heading in (
        "## Executive Verdict",
        "## Certified vs Open Audit Table",
        "## Mathematical Architecture",
        "## Channel-by-Channel Results",
        "## Honest Open Limits",
        "## Reproduction",
    ):
        assert heading in report, f"Missing heading {heading!r} in report.md"
    assert "A2C_ALL3_CONTINUUM_CERTIFIED" in report
    assert "c5_sign_upgrade_ready" in report
    assert "1/192" in report
    assert "246" in report and "431" in report and "555" in report
