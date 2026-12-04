#!/usr/bin/env python3
"""
Local-CPU pytest verification suite for Bridge F:
  - 4 numerical pillars + 10 global verdicts + 6 adversarial negative tampers
  - Live Lean 4.36.0 proof compilation (comment-stripped sorry/axiom & standard axioms)
  - AST static check (zero remote/GPU calls, zero banned tokens, all 24 figure files & finite JSON)
"""

from __future__ import annotations

import ast
import json
import math
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict

import pytest

BRIDGE_DIR = Path(__file__).resolve().parent
ARTIFACT_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeF-late-nov2026-frontiers-2026-12-01"
)
LEAN_BIN = Path("/Users/ricfulop/.elan/bin/lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
BANNED_TOKEN = "o" + "rx"

FIGURE_STEMS = (
    "fig1_null_cone_clock_obstructions_and_regulators",
    "fig2_free_cumulant_bootstrap_and_sign_problem",
    "fig3_typeII1_bmv_and_hanner_convexity",
    "fig4_wigner6j_horizons_and_spectral_curve_bootstrap",
)


def _strip_lean_comments(src: str) -> str:
    """Strip /- ... -/ block comments and -- line comments from Lean 4 source."""
    out = []
    i = 0
    n = len(src)
    depth = 0
    while i < n:
        if depth == 0 and src[i : i + 2] == "--":
            j = src.find("\n", i)
            i = n if j == -1 else j
            continue
        if src[i : i + 2] == "/-":
            depth += 1
            i += 2
            continue
        if depth > 0 and src[i : i + 2] == "-/":
            depth -= 1
            i += 2
            continue
        if depth == 0:
            out.append(src[i])
        i += 1
    return "".join(out)


def _assert_all_finite(obj: Any, path: str = "root") -> None:
    if isinstance(obj, bool):
        return
    if isinstance(obj, float):
        assert math.isfinite(obj), f"Non-finite float at {path}: {obj}"
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _assert_all_finite(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            _assert_all_finite(item, f"{path}[{idx}]")


@pytest.fixture(scope="module")
def live_results() -> Dict[str, Any]:
    if str(BRIDGE_DIR) not in sys.path:
        sys.path.insert(0, str(BRIDGE_DIR))
    import bridgeF_late_nov2026_lab as lab

    return lab.run_all_pillars(save_json=False)


def test_overall_pass_and_all_verdicts(live_results: Dict[str, Any]) -> None:
    assert live_results["overall_pass"] is True
    assert len(live_results["verdicts"]) == 10
    for name, passed in live_results["verdicts"].items():
        assert passed is True, f"Verdict {name} failed"


def test_pillar1_mogni_silva_zhuk_clocks(live_results: Dict[str, Any]) -> None:
    p1 = live_results["pillar1_null_cone_clocks"]
    assert abs(p1["mogni_slope_q_vs_h"] + 1.0) < 1e-4
    q0 = p1["mogni_radial_uncertainty"][0]["q_min_focusing"]
    q1 = p1["mogni_radial_uncertainty"][-1]["q_min_focusing"]
    assert q1 / q0 > 15.0
    assert abs(p1["mogni_fg_overlap"]) < 1e-6
    assert all(r["accepted_below_1"] for r in p1["mogni_thm61_sub_packets"])

    sb = p1["silva_bounds"]
    assert abs(sb["max_abs_H"] - 1.0 / 3.0) < 1e-6
    assert sb["max_abs_zH"] <= 2.0 + 1e-6
    assert abs(p1["silva_Lambda_log_slope"] - 4.0) < 0.05
    assert abs(sb["area_shift_exact_diff"] - sb["area_shift_8pi_a"]) < 0.05
    assert p1["silva_wick_exp_blowup"]["sig2_1.2"]["diverges"] is True

    zt = p1["zhuk_fresnel_table"]
    assert max(r["symp_residual_max"] for r in zt) < 1e-40
    k1_25 = [r for r in zt if r["s_cell"] == 25.0 and r["K"] == 1][0]
    k2_25 = [r for r in zt if r["s_cell"] == 25.0 and r["K"] == 2][0]
    assert k1_25["Delta_K_Fresnel"] < 1.0 < k2_25["Delta_K_Fresnel"]


def test_pillar2_free_cumulant_ym_and_sign_bypass(live_results: Dict[str, Any]) -> None:
    p2 = live_results["pillar2_free_cumulant_bootstrap"]
    assert p2["orbit_counts"] == {"2": 1, "4": 2, "6": 5, "8": 17, "10": 79}
    assert p2["max_k4_closed_form_err"] < 1e-12
    assert p2["max_diff_from_Su_K8"] < 1e-4
    for d_key, dens in p2["single_matrix_densities"].items():
        assert dens["strictly_nonnegative"] is True, f"Negative density in {d_key}"
        assert dens["moment_err_XX"] < 1e-3, f"Moment mismatch in {d_key}"

    assert p2["large_D_checks"][-1]["abs_diff"] < 1e-9
    last_sign = p2["complex_phase_sign_bypass"][-1]
    assert last_sign["D10_K6_analytic_err"] < 1e-9
    assert last_sign["avg_phase_20_modes"] < 0.05
    assert last_sign["hankel_nonherm_obstruction"] > 0.4
    assert all(r["residual"] < 1e-12 for r in p2["bmn_d3_mass_deformed_k4"])


def test_pillar3_bmv_and_hanner_on_bridgeA(live_results: Dict[str, Any]) -> None:
    p3 = live_results["pillar3_typeII1_bmv_and_hanner"]
    assert p3["min_word_trace_m1_to_7"] > 0.0
    assert p3["klep_schweighofer_S63_CAR32"] > 0.0
    assert p3["min_cm_deriv_k0_to_6"] > 0.0
    assert p3["laplace_measure_fit_max_err"] < 1e-9
    assert p3["planar_moment_expansion_err"] < 1e-12
    assert p3["hanner_all_ok"] is True
    p2_row = [r for r in p3["hanner_rows"] if abs(r["p"] - 2.0) < 1e-9][0]
    assert abs(p2_row["lhs_minus_rhs"]) < 1e-12


def test_pillar4_wigner6j_and_modular_spectral_curve(live_results: Dict[str, Any]) -> None:
    p4 = live_results["pillar4_wigner6j_and_spectral_bootstrap"]
    tscan = p4["wigner_turning_point_scan"]
    assert any(r["V2_cayley_menger"] > 0.0 for r in tscan)
    assert any(r["V2_cayley_menger"] < 0.0 and r["abs_6j"] < 1e-3 for r in tscan)

    lv_exact = 12.0 * (math.pi ** 2) / (math.pi ** 2 + 4.0 * (math.asinh(1.0) ** 2))
    assert abs(p4["anthropic_exact"]["Lambda_V_exact"] - lv_exact) < 1e-12
    c12 = [r for r in p4["modular_lp_sweep"] if r["c"] == 12.0][0]
    c24 = [r for r in p4["modular_lp_sweep"] if r["c"] == 24.0][0]
    assert 2.0 <= c12["Delta1_bound"] < 2.05
    assert 3.4409 < c24["Delta1_bound"] < 3.60

    m_ord = p4["modular_order_monotonicity_c24"]
    assert m_ord[2]["Delta1_bound"] < m_ord[1]["Delta1_bound"] < m_ord[0]["Delta1_bound"]
    assert p4["bridgeC_regime2_lp_sweep"][-1]["sign_oscillating_partial_wave_fraction"] > 0.5


def test_six_negative_tampers(live_results: Dict[str, Any]) -> None:
    tampers = live_results["negative_tampers"]
    assert len(tampers) == 6
    for t_name, info in tampers.items():
        assert info["detected"] is True, f"Tamper {t_name} missed violation"


def test_lean_proofs_compile_and_standard_axioms() -> None:
    assert LEAN_BIN.exists(), f"Missing Lean binary at {LEAN_BIN}"
    for lean_path in (
        BRIDGE_DIR / "bridgeF_late_nov2026.lean",
        ARTIFACT_DIR / "bridgeF_late_nov2026.lean",
    ):
        assert lean_path.exists(), f"Missing Lean file {lean_path}"
        stripped = _strip_lean_comments(lean_path.read_text(encoding="utf-8"))
        assert not re.search(r"\bsorry\b", stripped), f"Found sorry in {lean_path}"
        assert not re.search(r"^\s*axiom\b", stripped, re.MULTILINE), f"Found custom axiom in {lean_path}"

        proc = subprocess.run([str(LEAN_BIN), str(lean_path)], capture_output=True, text=True, check=False)
        assert proc.returncode == 0, f"Lean compile failed on {lean_path}: {proc.stderr}\n{proc.stdout}"
        combined = (proc.stdout or "") + "\n" + (proc.stderr or "")
        assert "warning:" not in combined.lower(), f"Lean emitted warnings on {lean_path}: {combined}"
        axiom_lines = [ln for ln in combined.splitlines() if "depends on axioms:" in ln]
        assert len(axiom_lines) >= 8, f"Expected #print axioms lines, got {axiom_lines}"
        for ln in axiom_lines:
            rhs = ln.split("depends on axioms:", 1)[1].strip()
            used = {tok.strip() for tok in rhs.strip("[]").split(",") if tok.strip()}
            assert used.issubset(ALLOWED_AXIOMS), f"Non-standard axioms {used} in {ln}"


def test_no_remote_gpu_no_banned_token_and_finite_artifacts() -> None:
    # AST static guard against remote GPU / modal imports across Bridge F Python files
    forbidden_modules = {"modal", "runpod"}
    for py_path in sorted(BRIDGE_DIR.glob("*.py")):
        src = py_path.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(py_path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    assert alias.name.split(".")[0] not in forbidden_modules, f"Forbidden import {alias.name} in {py_path}"
            elif isinstance(node, ast.ImportFrom) and node.module:
                assert node.module.split(".")[0] not in forbidden_modules, f"Forbidden import {node.module} in {py_path}"

    # Verify saved JSON and all 24 figure exports exist and contain only finite values
    json_path = ARTIFACT_DIR / "results_bridgeF_late_nov2026.json"
    assert json_path.exists()
    payload = json.loads(json_path.read_text(encoding="utf-8"))
    assert payload["overall_pass"] is True
    _assert_all_finite(payload)

    for folder in (BRIDGE_DIR / "figures", ARTIFACT_DIR / "figures"):
        for stem in FIGURE_STEMS:
            for ext in ("png", "pdf", "svg"):
                fpath = folder / f"{stem}.{ext}"
                assert fpath.exists(), f"Missing figure file {fpath}"
                assert fpath.stat().st_size > 1024, f"Empty/tiny figure file {fpath}"

    # Verify banned token absence across Bridge F code and artifact files
    for root in (BRIDGE_DIR, ARTIFACT_DIR):
        for ext in ("*.py", "*.lean", "*.tsv", "*.md", "*.json"):
            for fp in root.glob(ext):
                text = fp.read_text(encoding="utf-8", errors="ignore").lower()
                assert BANNED_TOKEN not in text, f"Found banned token in {fp}"
