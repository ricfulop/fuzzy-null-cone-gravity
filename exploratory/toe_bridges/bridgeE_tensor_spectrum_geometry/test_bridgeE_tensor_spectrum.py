#!/usr/bin/env python3
"""
Behavioral verification suite for Bridge E:
Tensor-Spectrum Euclidean Geometry, CAT(0) Curvature, & Superposition Bounds.
All checks run locally on CPU and verify live execution, Lean 4.36.0 proofs,
negative tampers, AST zero-remote/GPU hygiene, and persisted JSON/figure outputs.
"""

from __future__ import annotations

import ast
import json
import math
import os
import re
import subprocess
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import bridgeE_tensor_spectrum_lab as lab


BRIDGE_DIR = Path(__file__).resolve().parent
ARTIFACT_DIR = Path(lab.DEFAULT_OUT_JSON).resolve().parent
LEAN_FILE = BRIDGE_DIR / "bridgeE_tensor_spectrum.lean"
LEAN_BIN = "/Users/ricfulop/.elan/bin/lean"

FIGURE_STEMS = [
    "fig1_horizon_mean_width_and_superposition",
    "fig2_free_fermion_crossing_and_rank_tradeoff",
    "fig3_cat0_curvature_and_de_sitter_obstruction",
    "fig4_uq_sl2_corner_cvz_and_superposition",
]


@pytest.fixture(scope="module")
def live_results() -> dict[str, Any]:
    """Execute the full four-pillar Bridge E lab live on CPU."""
    return lab.run_all_pillars()


def _assert_all_finite(obj: Any, path: str = "root") -> None:
    if isinstance(obj, bool) or obj is None or isinstance(obj, str):
        return
    if isinstance(obj, (int, float)):
        assert math.isfinite(float(obj)), f"Non-finite number at {path}: {obj}"
        return
    if isinstance(obj, list):
        for idx, item in enumerate(obj):
            _assert_all_finite(item, f"{path}[{idx}]")
        return
    if isinstance(obj, dict):
        for key, val in obj.items():
            _assert_all_finite(val, f"{path}.{key}")


def test_pillar1_controls_horizon_and_submodularity(live_results: dict[str, Any]) -> None:
    p1 = live_results["pillar1_mean_width_and_horizon"]
    assert p1["max_steiner_control_err"] < 1e-12
    assert p1["max_crofton_control_err"] < 2e-4

    # Area law (~ R^2) vs radial GHZ (~ R^1) separation
    assert 1.90 < p1["slope_H_local_vs_R"] < 2.20
    assert 0.90 < p1["slope_H_GHZ_vs_R"] < 1.10
    assert -1.10 < p1["slope_sphere_deficit_vs_Np"] < -0.90

    last = p1["horizon_scaling"][-1]
    assert last["N_p"] == 1024
    assert last["W_over_R"] > 3.99
    assert last["H_local_bits"] / last["H_GHZ_bits"] > 80.0

    # Prop 5.2 intersecting submodularity vs disjoint regime separation
    sub = p1["submodularity_audit"]
    assert sub["n_intersecting_trials"] == 500
    assert sub["intersecting_violations"] == 0
    assert sub["intersecting_max_excess"] < 1e-9
    assert sub["disjoint_violations"] == 100
    assert sub["disjoint_min_excess"] > 1.0
    assert sub["disjoint_large_cap_violations"] == 0


def test_pillar2_theorem41_crossing_and_tamper(live_results: dict[str, Any]) -> None:
    p2 = live_results["pillar2_free_fermion_crossing"]
    for block in p2["unimodular_checks"]:
        assert abs(block["det_C"]) == 1
        assert block["C_inv_err"] == 0

    assert len(p2["crossing_cases"]) == 13
    assert p2["max_int_crossing_error"] == 0

    asymp = p2["fermion_asymptotics"]
    assert asymp[-1]["H"] == 120
    assert asymp[-1]["D_H"] > 3.0e7
    assert 0.80 < asymp[-1]["ratio"] < 1.0

    tampered = lab.run_pillar2_free_fermion_crossing(flip_sign_tamper=True)
    assert tampered["max_int_crossing_error"] > 100


def test_pillar3_cat0_curvature_and_bmn_entanglement(live_results: dict[str, Any]) -> None:
    p3 = live_results["pillar3_cat0_diagnostics"]
    for row in p3["h2_vs_s2_geodesic"]:
        assert row["H2_norm_excess"] < 0.0
        assert row["S2_intrinsic_norm_excess"] > 0.0
        assert abs(row["S2_chordal_norm_excess"]) < 1e-12

    assert p3["h2_vs_s2_geodesic"][-1]["S2_intrinsic_norm_excess"] == pytest.approx(1.0, abs=1e-12)
    assert p3["cvz_star_max_lean_id_err"] < 1e-12
    assert p3["cvz_star_max_norm_excess"] < -0.3
    assert p3["hamming_square_raw_excess"] == pytest.approx(1.0, abs=1e-12)
    assert p3["hamming_square_norm_excess"] == pytest.approx(1.0, abs=1e-12)

    fuzzy = {f["N"]: f for f in p3["fuzzy_sphere_metrics"]}
    for rec in fuzzy.values():
        assert abs(rec["chord_CAT0_norm_excess"]) < 1e-12
    assert fuzzy[2]["FubiniStudy_CAT0_norm_excess"] == pytest.approx(1.0, abs=1e-12)
    assert fuzzy[12]["FubiniStudy_CAT0_norm_excess"] < -0.4

    bmn_rows = p3["su2_bmn_entanglement"]["rows"]
    assert max(r["E0_rel_diff"] for r in bmn_rows) < 0.01
    assert bmn_rows[-1]["S_X1"] / bmn_rows[0]["S_X1"] > 25.0

    conv = p3["su2_bmn_ncut4_convergence"]
    assert conv["singlet_dim_ncut3"] == 45
    assert conv["singlet_dim_ncut4"] == 159
    c_map = {r["alpha"]: r for r in conv["comparison_rows"]}
    assert set(c_map.keys()) == {0.0, 0.5, 1.0, 1.5, 2.0}
    assert c_map[0.0]["E0_error_reduction_factor"] > 4.0
    assert c_map[2.0]["E0_error_reduction_factor"] > 3.5
    assert 14.0 < c_map[2.0]["S_X1_rel_shift_pct"] < 17.0
    assert 18.0 < c_map[2.0]["abs_M3_rel_shift_pct"] < 22.0
    assert conv["cvz_alpha2_ncut4"] > conv["cvz_alpha2_ncut3"]

    rep_txt = (BRIDGE_DIR / "report.md").read_text(encoding="utf-8")
    assert "BMN Fock Truncation Convergence Caveat" in rep_txt
    assert "159" in rep_txt and "+15.54%" in rep_txt and "+19.74%" in rep_txt


def test_pillar4_cvz_controls_uq_corners_and_plucker(live_results: dict[str, Any]) -> None:
    p4 = live_results["pillar4_cvz_and_uq_corners"]
    for name, ctrl in p4["cvz_controls"].items():
        assert ctrl["abs_err"] < 1e-6, f"CVZ control {name} error too large: {ctrl}"
    assert p4["cvz_controls"]["W3_state"]["measured_E"] == pytest.approx(0.9182958340544896, abs=1e-6)

    uq = p4["uq_states_summary"]
    assert max(r["f_col0_err"] for r in uq) < 1e-12

    k4 = {r["state"]: r for r in uq if r["level_k"] == 4}
    kinf = {r["state"]: r for r in uq if r["level_k"] == "inf"}
    for st in ("s_channel", "j1_fusion", "t_channel", "s_plus_t_equal"):
        assert k4[st]["CVZ_4site_bal"] == pytest.approx(1.0, abs=1e-6)
    assert k4["s_channel"]["CVZ_3grp_12_3_4"] < k4["j1_fusion"]["CVZ_3grp_12_3_4"] < k4["t_channel"]["CVZ_3grp_12_3_4"]

    # Finite-k quantum-group deformation breaks the classical SU(2) Plucker identity S13 = 0
    assert k4["s_plus_t_equal"]["S13"] > 0.5
    assert abs(kinf["s_plus_t_equal"]["S13"]) < 1e-12


def test_negative_tampers_and_verdicts(live_results: dict[str, Any]) -> None:
    tampers = live_results["negative_tampers"]
    expected = [
        "T1_steiner_factor_of_2_bug",
        "T2_hamming_averaged_cuts",
        "T3_theorem41_sign_flip",
        "T4_intrinsic_s2_ds_cat0_violation",
        "T5_disjoint_submodularity_violation",
        "T6_naive_euclidean_instead_of_Gq",
    ]
    for name in expected:
        assert tampers[name]["detected"] is True, f"Tamper {name} was not detected"
    assert all(live_results["verdicts"].values())
    assert live_results["overall_pass"] is True


def test_lean_suite_compiles_without_sorry() -> None:
    raw = LEAN_FILE.read_text(encoding="utf-8")
    stripped = re.sub(r"/-.*?-/", "", raw, flags=re.DOTALL)
    stripped = re.sub(r"--[^\n]*", "", stripped)
    assert re.search(r"\bsorry\b", stripped) is None
    assert re.search(r"\bAdmitted\b", stripped) is None
    assert re.search(r"\baxiom\b", stripped) is None
    assert "Mathlib" not in stripped

    proc = subprocess.run([LEAN_BIN, str(LEAN_FILE)], capture_output=True, text=True, check=False)
    combined = proc.stdout + proc.stderr
    assert proc.returncode == 0, f"Lean failed:\n{combined}"
    assert "warning:" not in combined.lower()
    assert "sorry" not in combined.lower()


def test_code_hygiene_persisted_json_and_figures() -> None:
    forbidden_modules = {"modal", "runpod"}
    banned_tok = "o" + "rx"
    for py_path in sorted(BRIDGE_DIR.glob("*.py")):
        src = py_path.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(py_path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    assert alias.name.split(".")[0] not in forbidden_modules
            elif isinstance(node, ast.ImportFrom) and node.module:
                assert node.module.split(".")[0] not in forbidden_modules

    for doc_path in list(BRIDGE_DIR.glob("*.py")) + list(BRIDGE_DIR.glob("*.lean")) + list(BRIDGE_DIR.glob("*.md")):
        content = doc_path.read_text(encoding="utf-8")
        assert re.search(rf"\b{banned_tok}\b", content, flags=re.IGNORECASE) is None, (
            f"Banned token found in {doc_path}"
        )

    assert os.path.exists(lab.DEFAULT_OUT_JSON)
    persisted = json.loads(Path(lab.DEFAULT_OUT_JSON).read_text(encoding="utf-8"))
    assert persisted["overall_pass"] is True
    assert all(persisted["verdicts"].values())
    _assert_all_finite(persisted)

    for folder in (BRIDGE_DIR / "figures", ARTIFACT_DIR / "figures"):
        for stem in FIGURE_STEMS:
            for ext in ("png", "pdf", "svg"):
                fpath = folder / f"{stem}.{ext}"
                assert fpath.exists(), f"Missing figure file: {fpath}"
                assert fpath.stat().st_size > 1000, f"Figure file unexpectedly tiny: {fpath}"
