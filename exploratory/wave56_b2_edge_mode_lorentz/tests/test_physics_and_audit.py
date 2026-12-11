"""Offline verification tests for Wave 56 Track 1 physics results, proofs, pins, and figures."""
from __future__ import annotations

import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import gigalean_pins
import make_figures
import verdict as gate


def test_assembled_evidence_and_verdict():
    ev = gate.parse((ROOT / "results" / "evidence.json").read_bytes())
    vdoc = gate.parse((ROOT / "results" / "verdict.json").read_bytes())
    live = gate.classify(ev, base_dir=ROOT)
    assert live == vdoc["verdict"]
    assert live == "PARTIAL_ESCAPE_WITH_BOUNDARY_COST"


def test_e1_inv1_and_edge_mode_bounds():
    e1 = json.loads((ROOT / "results" / "e1_edge_modes.json").read_text(encoding="utf-8"))
    inv = e1["inv1_baseline"]
    assert inv["dimension"] == 480
    assert inv["gauss_violations"] == 0
    assert inv["flux0_dim"] == 256 and inv["flux1_dim"] == 224
    assert abs(inv["stress_norm"] - 8.788626737872) < 1e-9
    assert inv["split_reconstruction_err"] == 0.0
    assert inv["comm_g_teven_max"] == 0.0
    assert inv["anticomm_g_todd_max"] == 0.0
    sm = e1["summary_metrics"]
    assert sm["t_even_norm_floor_min_ratio"] >= 1.0 - 1e-9
    assert sm["t_even_qcorner_violating_deform_ratio"] >= 1.0 - 1e-9
    assert sm["t_odd_same_sector_norm_ratio"] >= 1.0 - 1e-9
    assert sm["t_odd_covariant_edge_rotboost_rel"] < 1e-13
    assert sm["t_odd_covariant_edge_boostboost_rel"] > 1.0
    assert sm["u1_control_t_even_floor_ratio"] >= 1.0 - 1e-9
    assert sm["u1_control_t_odd_covariant_rotboost_rel"] < 1e-13


def test_e2_matter_covariant_and_entangling_bounds():
    e2 = json.loads((ROOT / "results" / "e2_matter_covariant.json").read_text(encoding="utf-8"))
    sm = e2["summary_metrics"]
    assert sm["scalar_active_LM_full_shell_ratio"] >= 1.0 - 1e-9
    assert sm["entangling_full_shell_ratio"] >= 1.0 - 1e-9
    assert sm["entangling_interior_edge_amplification_min"] >= 1.0
    assert sm["vector_rotboost_max_rel"] < 1e-13
    assert sm["vector_hermitian_trunc_boostboost_rel"] > 1.0
    assert sm["vector_nonhermitian_coboundary_all15_rel"] < 1e-13
    assert abs(sm["vector_nonhermitian_noncoboundary_boostboost_rel"] - 2.0) < 1e-9


def test_e3_observer_clock_localization_and_headroom():
    e3 = json.loads((ROOT / "results" / "e3_observer_clock.json").read_text(encoding="utf-8"))
    sa = e3["e3a_clock_1d"]["summary_metrics"]
    sb = e3["e3b_clock_3d_covariant"]["summary_metrics"]
    assert sa["commutator_interior_err"] < 1e-12
    assert abs(sa["commutator_boundary_spike_ratio"] - 1.0) < 1e-12
    assert abs(sa["full_op_norm_at_K128_over_lamT"] - 128.0) < 1e-9
    assert sa["headroom_single_rel_min_rel"] < 1e-6
    assert sa["so3_breaking_norm"] > 1.0
    assert sa["so3_exact_fixed_axis_floor_ratio"] >= 1.0 - 1e-9

    assert sb["so3_closure_err"] < 1e-12
    assert sb["hermiticity_err"] < 1e-12
    assert sb["headroom_all15_max_rel"] < 1e-6
    assert sb["headroom_exp_decay_ratio"] < 1e-10
    assert sb["full_op_norm_max_rel"] > 1e6
    assert sb["fixed_axis_scalar_so3_exact_floor_ratio"] >= 1.0 - 1e-9


def test_e4_lean_gigalean_and_figures():
    lean_doc = json.loads((ROOT / "results" / "lean_audit.json").read_text(encoding="utf-8"))
    assert lean_doc["theorems"] >= 24
    assert lean_doc["mutations_killed"] == lean_doc["theorems"]
    assert lean_doc["axioms_used"] == []
    assert lean_doc["imports"] == 0 and lean_doc["sorry"] == 0 and lean_doc["warnings"] == 0
    assert lean_doc["ground_decide_theorems"] == 0

    gl = gigalean_pins.verify_pins_payload(gate.parse((ROOT / "results" / "gigalean_pins.json").read_bytes()))
    assert gl["pins_checked"] >= 3 and gl["sorry_total"] == 0 and gl["axiom_total"] == 0 and gl["vbm_writes"] == 0

    figs = make_figures.audit_figures(ROOT / "figures")
    assert figs["figures_rendered"] == 3 and figs["raster_images_total"] == 0
    gate.hygiene(ROOT)
