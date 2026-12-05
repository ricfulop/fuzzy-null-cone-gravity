"""End-to-end verification, tamper detection, and physics-mutation tests for Wave 25 Lane A2b."""

from __future__ import annotations

import copy
import json
import re
import struct
import subprocess
from pathlib import Path
from typing import Any

import pytest

import math

from crossing_nonlinear_mhv import build_crossing_data, evaluate_crossing_pair
from run_a2b_sweep import assemble_results_and_handoff
from spinning_dd_strip import evaluate_spinning_dd_strip_point
from verdict import compute_verdict

ROOT = Path(__file__).resolve().parent
FIG_STEMS = (
    "fig1_spinning_dd_phase_and_cusp",
    "fig2_m3_crossing_jmax_and_xmax",
    "fig3_link1_channel_separated_map",
)


def _load_strict_json(path: Path) -> Any:
    raw = path.read_text(encoding="utf-8")
    obj = json.loads(raw)
    # Re-serialize with allow_nan=False to guarantee strict RFC-8259 compliance
    json.dumps(obj, allow_nan=False)
    return obj


def _iter_leaves(obj: Any, prefix: str = "") -> list[tuple[str, Any]]:
    leaves: list[tuple[str, Any]] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            leaves.extend(_iter_leaves(v, f"{prefix}.{k}" if prefix else k))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            leaves.extend(_iter_leaves(v, f"{prefix}[{i}]"))
    else:
        leaves.append((prefix, obj))
    return leaves


def _mutate_leaf(obj: Any, path_expr: str) -> Any:
    clone = copy.deepcopy(obj)
    tokens = re.findall(r"[^.\[\]]+|\[\d+\]", path_expr)
    cur = clone
    for tok in tokens[:-1]:
        cur = cur[int(tok[1:-1])] if tok.startswith("[") else cur[tok]
    last = tokens[-1]
    key: Any = int(last[1:-1]) if last.startswith("[") else last
    val = cur[key]
    if isinstance(val, bool):
        cur[key] = not val
    elif isinstance(val, int):
        cur[key] = val + 1
    elif isinstance(val, float):
        cur[key] = val + 1.25
    elif isinstance(val, str):
        cur[key] = val + "_TAMPERED"
    elif val is None:
        cur[key] = 999.0
    else:
        cur[key] = "TAMPERED"
    return clone


def test_strict_json_and_recomputed_handoff_identity() -> None:
    gate = _load_strict_json(ROOT / "design_gate.json")
    results = _load_strict_json(ROOT / "results.json")
    handoff = _load_strict_json(ROOT / "handoff.json")
    cpu_ledger = _load_strict_json(ROOT / "cpu_ledger.json")
    m1 = _load_strict_json(ROOT / "stage_M1.json")
    m2 = _load_strict_json(ROOT / "stage_M2.json")
    m3 = _load_strict_json(ROOT / "stage_M3.json")

    re_results, re_handoff = assemble_results_and_handoff(gate, m1, m2, m3, cpu_ledger)
    assert re_results == results
    assert re_handoff == handoff
    assert compute_verdict(results["verdict"]["task_grades"], results["metrics"], gate) == results["verdict"]


def test_every_handoff_leaf_tamper_detected() -> None:
    gate = _load_strict_json(ROOT / "design_gate.json")
    handoff = _load_strict_json(ROOT / "handoff.json")
    cpu_ledger = _load_strict_json(ROOT / "cpu_ledger.json")
    m1 = _load_strict_json(ROOT / "stage_M1.json")
    m2 = _load_strict_json(ROOT / "stage_M2.json")
    m3 = _load_strict_json(ROOT / "stage_M3.json")
    _, expected = assemble_results_and_handoff(gate, m1, m2, m3, cpu_ledger)

    leaves = _iter_leaves(handoff)
    assert len(leaves) >= 40
    for leaf_path, _ in leaves:
        tampered = _mutate_leaf(handoff, leaf_path)
        assert tampered != expected, f"Tampering leaf {leaf_path} was not detected"


def test_headline_quantitative_invariants_and_zero_conflation() -> None:
    results = _load_strict_json(ROOT / "results.json")
    handoff = _load_strict_json(ROOT / "handoff.json")

    assert handoff["overall_verdict"] == "A2B_PARTIAL_ADVANCE"
    assert handoff["c5_sign_upgrade_ready"] is False
    assert handoff["remote_usd"] == 0.0
    assert handoff["task_grades"] == {
        "M1_LEAN_STRUCTURAL": "PASS",
        "M2_SPINNING_DD_STRIP": "PARTIAL",
        "M3_CROSSING_NONLINEAR_MHV": "PARTIAL",
        "M4_CHANNEL_SYNTHESIS": "PASS",
    }

    # M1 invariants
    m1 = results["M1_LEAN_STRUCTURAL"]
    assert m1["theorems_verified"] == 12
    assert m1["warnings"] == 0
    assert m1["sorry_count"] == 0
    assert m1["mutations_killed"] == 4
    assert set(m1["axioms_used"]) <= {"propext", "Classical.choice", "Quot.sound"}

    # M2 invariants: 50-digit boost identity + outward-interval 1D Blaschke certs + honest open 4x4 continuum bridge
    m2 = results["M2_SPINNING_DD_STRIP"]
    assert m2["analytic_boost_identity_verification"]["mp50_max_abs_err"] < 1e-45
    assert m2["smooth_bump_obstruction"]["all_smooth_cases_violate_positivity"] is True
    for ch_key in ("gamma_gamma_F4", "h_gamma_WF2", "h_h_B2_R3"):
        ch = m2["certified_channels"][ch_key]
        assert ch["large_s_1d_blaschke_continuum_certified"] is True
        assert ch["finite_s_4x4_grid_psd_and_leakage_checked"] is True
        assert ch["continuum_finite_s_4x4_matrix_certified"] is False
        assert ch["eq_5_37_valid"] is True
        assert ch["g2_wall_layer_fraction"] < 1e-5
        assert ch["g3_wall_layer_fraction"] < 1e-5
        assert ch["min_eig_pp_both_cuts"] > 0.0
        assert ch["min_eig_pm_both_cuts"] > 0.0
        cert1d = ch["large_b_cusp_tail_certificate"]
        assert cert1d["rigorous_interval"] is True
        assert cert1d["certified_all_real_b"] is True
        assert cert1d["certified_compact_lower_bound"] > 0.004
        assert cert1d["simpson_peano_err_upper"] < 1e-5
        assert ch["independent_2d_quad_rel_diff"] < 1e-10
    # Zero continuum inflation and zero B2/B4 operator conflation
    assert results["metrics"]["m2_gg_dd_strip_certified"] is False
    assert results["metrics"]["m2_hg_dd_strip_certified"] is False
    assert results["metrics"]["m2_hh_dd_strip_certified"] is False
    assert results["metrics"]["m2_hh_dd_strip_abs_g0"] is None

    # M3 invariants
    m3 = results["M3_CROSSING_NONLINEAR_MHV"]
    assert m3["t6_positive_retained"] is True
    assert m3["bosonic_positive_retained"] is True
    assert m3["jmax_invariance_broken"] is True
    assert m3["max_dual_certificate_residual"] < 1e-5
    assert m3["max_unitarity_violation"] < 1e-5
    # Unsmeared t=0 null diagnostic must catch false T6 exclusion at J_max=8 and infeasibility at J_max=12
    diag = {row["J_max"]: row for row in m3["unsmeared_t0_null_diagnostic"]}
    assert diag[8]["t6_positive_retained"] is False
    assert diag[8]["result"]["g0_min"] > 2.4041138063191885
    assert diag[12]["result"]["ok"] is False
    assert diag[12]["result"]["lo_status"] == "PrimalInfeasible"
    assert diag[12]["result"]["g0_min"] is None


def test_live_physics_mutations_m2_and_m3() -> None:
    # M2 Mutation 1: changing Y0 measurably changes eff_log and candidate moment
    k_min_85 = 3.0 * math.pi / 85.0
    k_min_100 = 3.0 * math.pi / 100.0
    base_gg = evaluate_spinning_dd_strip_point(
        Y0=85.0,
        modes=[3, 5],
        coeffs=[5.0, -3.0],
        q_max=1.6 * 2.0 * k_min_85,
        spin1=1,
        spin2=1,
        s_grid=(1.0, 10.0),
        m_max=20,
        check_2d_quad=False,
        certify_1d_interval=False,
    )
    shifted_gg = evaluate_spinning_dd_strip_point(
        Y0=100.0,
        modes=[3, 5],
        coeffs=[5.0, -3.0],
        q_max=1.6 * 2.0 * k_min_100,
        spin1=1,
        spin2=1,
        s_grid=(1.0, 10.0),
        m_max=20,
        check_2d_quad=False,
        certify_1d_interval=False,
    )
    assert shifted_gg["abs_g2_over_8pi_GN"] > base_gg["abs_g2_over_8pi_GN"] + 20.0

    # M2 Mutation 2: pushing h_gamma above spin-stability threshold flips finite-grid PSD to negative
    k_min_95 = 3.0 * math.pi / 95.0
    unsafe_hg = evaluate_spinning_dd_strip_point(
        Y0=95.0,
        modes=[3, 5],
        coeffs=[5.0, -3.0],
        q_max=1.6 * 2.0 * k_min_95,
        spin1=2,
        spin2=1,
        s_grid=(1.0, 10.0, 100.0),
        m_max=40,
        check_2d_quad=False,
        certify_1d_interval=False,
    )
    assert unsafe_hg["min_eig_pp_both_cuts"] < -1e-3
    assert unsafe_hg["finite_s_4x4_grid_psd_and_leakage_checked"] is False

    # M3 Mutation 3: J_max coupling, cutoff x_max, and lambda changes shift the nonlinear SOCP interval
    data_j4 = build_crossing_data(J_max=4, N_x=16, x_max=8.0)
    data_x4 = build_crossing_data(J_max=8, N_x=16, x_max=4.0)
    data_x8 = build_crossing_data(J_max=8, N_x=16, x_max=8.0)
    res_j4 = evaluate_crossing_pair(data_j4, lam=1.0 / 800.0, mode="multirow_crossing")
    res_x4 = evaluate_crossing_pair(data_x4, lam=1.0 / 800.0, mode="multirow_crossing")
    res_x8 = evaluate_crossing_pair(data_x8, lam=1.0 / 800.0, mode="multirow_crossing")
    assert res_j4["ok"] and res_x4["ok"] and res_x8["ok"]
    assert abs(res_x8["abs_g0_min"] - res_j4["abs_g0_min"]) > 20.0
    assert res_x4["abs_g0_min"] > 3.0 * res_x8["abs_g0_min"]

    res_strong = evaluate_crossing_pair(data_x8, lam=0.01, mode="multirow_crossing")
    assert res_strong["ok"]
    assert res_strong["abs_g0_min"] < 0.25 * res_x8["abs_g0_min"]


def _png_dpi(path: Path) -> tuple[float, float]:
    data = path.read_bytes()
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    idx = 8
    while idx < len(data):
        length = struct.unpack(">I", data[idx : idx + 4])[0]
        ctype = data[idx + 4 : idx + 8]
        chunk = data[idx + 8 : idx + 8 + length]
        if ctype == b"pHYs" and length == 9:
            ppux, ppuy, unit = struct.unpack(">IIB", chunk)
            assert unit == 1, "PNG pHYs unit must be meters"
            return ppux * 0.0254, ppuy * 0.0254
        idx += 12 + length
    raise AssertionError(f"Missing pHYs DPI chunk in {path}")


def test_figures_300dpi_and_arial_only_pdfs() -> None:
    fig_dir = ROOT / "figures"
    for stem in FIG_STEMS:
        png = fig_dir / f"{stem}.png"
        pdf = fig_dir / f"{stem}.pdf"
        assert png.exists() and png.stat().st_size > 20_000
        assert pdf.exists() and pdf.stat().st_size > 10_000
        dx, dy = _png_dpi(png)
        assert abs(dx - 300.0) < 1.0 and abs(dy - 300.0) < 1.0

        proc = subprocess.run(
            ["/opt/homebrew/bin/pdffonts", str(pdf)],
            capture_output=True,
            text=True,
            check=True,
        )
        font_lines = [ln for ln in proc.stdout.splitlines()[2:] if ln.strip()]
        assert font_lines, f"No embedded fonts found in {pdf}"
        for ln in font_lines:
            font_name = ln.split()[0]
            assert "Arial" in font_name, f"Non-Arial font {font_name!r} in {pdf}"


def test_report_sections_and_strict_hygiene() -> None:
    report = (ROOT / "report.md").read_text(encoding="utf-8")
    for required in (
        "A2B_PARTIAL_ADVANCE",
        "## Honest Open Limits",
        "VERIFIED_PASS",
        "OPEN",
        "CRITICAL",
        "MAJOR",
        "MINOR",
        "CERTIFIED",
        "NUMERICAL",
        "10.06",
        "22.49",
        "19.64",
    ):
        assert required in report, f"Missing required marker {required!r} in report.md"

    banned = chr(111) + chr(114) + chr(120)
    text_suffixes = {".py", ".json", ".md", ".tsv", ".lean", ".txt"}
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or path.suffix not in text_suffixes:
            continue
        raw = path.read_bytes()
        for b in raw:
            if b < 0x20 and b not in (9, 10, 13):
                raise AssertionError(f"Control byte 0x{b:02x} in {path}")
            if b == 0x7F:
                raise AssertionError(f"DEL byte 0x7f in {path}")
        txt = raw.decode("utf-8")
        assert banned not in txt.lower(), f"Banned 3-letter token found in {path}"
