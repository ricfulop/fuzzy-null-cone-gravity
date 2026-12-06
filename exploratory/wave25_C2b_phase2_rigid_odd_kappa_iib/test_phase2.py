"""Comprehensive Phase 2 verification & tamper-detection pytest suite (runs under -W error)."""
from __future__ import annotations

import copy
import hashlib
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from crosscheck_independent import run_independent_crosscheck
from figures import verify_pdf_fonts_arial_only
from task_t1_t2_cmv12 import run_task_t1, run_task_t2
from task_t3_t4_ckm94 import run_task_t3, run_task_t4
from task_t5_link4_v3 import run_task_t5
from task_t6_lean import run_lean_verification
from verdict import dumps_strict_json, loads_strict_json, reduce_phase2_verdict

HANDOFF_PATH = HERE / "handoff.json"
LINK4_V3_PATH = HERE / "link4_handoff_v3.json"
SHA256_PATH = HERE / "results_sha256.json"
GATE_PATH = HERE / "design_gate.json"
VERDICT_PATH = HERE / "verdict.py"


@pytest.fixture(scope="module")
def handoff_data() -> dict[str, Any]:
    assert HANDOFF_PATH.exists(), "Run reproduce.py before running test_phase2.py"
    return loads_strict_json(HANDOFF_PATH.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def link4_data() -> dict[str, Any]:
    assert LINK4_V3_PATH.exists(), "Run reproduce.py before running test_phase2.py"
    return loads_strict_json(LINK4_V3_PATH.read_text(encoding="utf-8"))


def test_frozen_gate_and_verdict_hashes_exact(handoff_data: dict[str, Any]) -> None:
    gate_sha = hashlib.sha256(GATE_PATH.read_bytes()).hexdigest()
    verdict_sha = hashlib.sha256(VERDICT_PATH.read_bytes()).hexdigest()
    assert gate_sha == "31fe96bbfd2ab085d4bf40c8d481ea7ae5c3b67091f531629c028972196a40f8"
    assert verdict_sha == "1c9fc85ca243bcea0ae2c2ce79f7c2cb79fe1761c303846d2522ece7b5c79d9a"
    assert handoff_data["provenance"]["design_gate_sha256"] == gate_sha
    assert handoff_data["provenance"]["verdict_py_sha256"] == verdict_sha


def test_t1_gysin_fw_and_cmv12_cubic_anomaly_erratum(handoff_data: dict[str, Any]) -> None:
    t1 = handoff_data["tasks"]["T1"]
    assert t1["status"] == "COMPLETED"
    assert t1["part_a_gysin_spin_parity"]["all_cmv12_kappa_even"] is True
    assert t1["part_b_nonspin_fw_escape"]["fw_half_shift_d4_d5"] == 1
    pc = t1["part_c_cmv12_eq331_332_cubic_anomaly_erratum"]
    assert pc["unique_anomaly_free_coefficients_0811_2936"] == {"c_D": 1, "c_O7": 1}
    assert pc["cmv12_eq46_55_coefficients_with_O7_eq_D8"] == {"c_D": -1, "c_O7": 1}
    assert pc["printed_eq331_332_coefficients_with_O7_eq_D8"] == {"c_D": -1, "c_O7": 0.5}
    assert pc["symbolic_d4_d4_vec"] == [2, 0, 0, 0]
    assert pc["symbolic_d4_d8_vec"] == [4, 6, 4, 2]
    assert pc["symbolic_d5_d5_vec"] == [0, 0, -2, 4]
    assert pc["symbolic_d5_d8_vec"] == [0, 0, 2, -4]
    assert pc["symbolic_I_S_b1_eq46"] == 0
    assert pc["cmv1_su5_cubic_anomaly_true_upstairs"] == 0
    assert pc["cmv1_su5_cubic_anomaly_printed_eq331"] == -8
    assert pc["cmv2_su3_cubic_anomaly_true_upstairs"] == 0
    assert pc["cmv2_su3_cubic_anomaly_printed_eq331"] == -8
    assert pc["at_nu_eq_0_I_A_strictly_even"] is True
    assert pc["at_nu_eq_0_I_A_plus_I_S"] == 0
    # Re-execute T1 live to guarantee deterministic match
    assert run_task_t1() == t1


def test_t2_cmv12_whitney_tadpole_and_bbhl_sugra(handoff_data: dict[str, Any]) -> None:
    t2 = handoff_data["tasks"]["T2"]
    assert t2["status"] == "COMPLETED"
    assert t2["topology"]["h21_minus"] == 106 and t2["topology"]["h21_plus"] == 0
    cfgs = t2["d3_tadpole_and_whitney_conjecture_audit"]["configs"]
    assert cfgs["CMV-1"]["n_D7_deformations"] == 805
    assert cfgs["CMV-2"]["n_D7_deformations"] == 1160
    assert cfgs["CMV-1"]["Q_D3_cover_total"] == -318
    assert cfgs["CMV-2"]["Q_D3_cover_total"] == -606
    # Regression test closing #1691/#1758: X23G double-cover (|Q_cover| > 2n/3) == BBGL quotient (Q_quot > n/3)
    for key in ("pure_whitney", "CMV-1", "CMV-2"):
        c = cfgs[key]
        assert abs(c["x23g_twothirds_bulk_only_cover"] - 2.0 * c["bbgl_third_bulk_only_quot"]) < 1e-5
        assert abs(c["x23g_twothirds_full_fth_cover"] - 2.0 * c["bbgl_third_full_fth_quot"]) < 1e-5
        assert c["passes_bulk_only_x23g_twothirds"] is True
        assert c["passes_bulk_only_bbgl_third"] is True
        assert c["passes_full_whitney_bbgl_third"] is False
        assert c["passes_full_whitney_x23g_twothirds"] is False
    inf_note = t2["d3_tadpole_and_whitney_conjecture_audit"]["inference_note"]
    assert "alpha_TC=2/3 in quotient units" not in inf_note and "|Q_cover| > 2n/3" in inf_note
    assert t2["bbhl_eq421_423_symbolic_audit"]["nsb_3f_DS0_matches_eq421_exactly"] is True
    assert t2["bbhl_eq421_423_symbolic_audit"]["K77_2f_matches_eq422_exactly"] is True
    for vac in ("CMV-1_pinned_gs", "CMV-1_literal_gs_0_04", "CMV-2A", "CMV-2B"):
        assert t2["sugra_vacua"][vac]["hessian_pos_def"] is True
        assert t2["sugra_vacua"][vac]["V_F_Mp4"] < 0.0


def test_t3_ckm94_4rigid_kklt_8x8_hessian_and_lvs(handoff_data: dict[str, Any]) -> None:
    t3 = handoff_data["tasks"]["T3"]
    assert t3["status"] == "COMPLETED"
    topo = t3["topology_and_rigid_basis"]
    assert topo["det_P_rigid"] == 1
    assert topo["odd_kappa_234"] == 3
    assert topo["all_4_basis_divisors_rigid_chi_holo_1"] is True
    kk = t3["kklt_4mod_benchmark"]
    assert kk["mori_curve_volumes"] == [4, 8, 4, 2, 4]
    assert kk["tau_rigid_divisors"] == [16, 100, 16, 60]
    assert kk["hessian_8x8_all_strictly_positive"] is True
    assert kk["hessian_8x8_fd_vs_analytical_max_rel_err"] < 1e-12
    assert len(kk["hessian_saxion_4x4_eigs"]) == 4 and all(e > 0 for e in kk["hessian_saxion_4x4_eigs"])
    assert len(kk["hessian_axion_4x4_eigs"]) == 4 and all(e > 0 for e in kk["hessian_axion_4x4_eigs"])
    assert t3["lvs_benchmark_dP7_plus_anisotropic_K3"]["hessian_pos_def"] is True


def test_t4_ckm94_3gen_chirality_and_orientifold_audit(handoff_data: dict[str, Any]) -> None:
    t4 = handoff_data["tasks"]["T4"]
    assert t4["status"] == "COMPLETED"
    ch = t4["three_gen_chirality_from_odd_kappa"]
    assert ch["I_34_with_flux_D2"] == 3
    assert ch["I_54_with_flux_D3"] == 3
    assert ch["I_15_with_flux_D3_automatic_gc_decoupling"] == 0
    assert ch["K_theory_probe_D2_with_D5_F3"] == 0
    oz6 = t4["orientifold_z6_audit"]
    assert oz6["h21_minus"] == 102 and oz6["h21_plus"] == 4
    assert oz6["O7_1_O7_2_disjoint"] is True
    assert oz6["D3_factorizes_on_z6_orientifold"] is True
    # Regression test closing #1691/#1758: CKM94 SO(8) |Q_cover|=104 > 2*103/3=68.67 passes bulk-only X23G, fails full D7 (127.33)
    so8 = oz6["so8_split_tadpole"]
    assert so8["Q_D3_cover_abs"] == 104 and so8["Q_D3_quot"] == 52.0
    assert so8["passes_bulk_only_bbgl_third"] is True
    assert so8["passes_bulk_only_x23g_twothirds"] is True
    assert so8["passes_full_d7_bbgl_third"] is False
    assert so8["passes_full_d7_x23g_twothirds"] is False
    wh = oz6["whitney_on_D6_plus_SO8_on_D4_tadpole"]
    assert wh["n_D7_whitney"] == 2001
    assert wh["passes_bulk_only_bbgl_third"] is True
    assert wh["passes_bulk_only_x23g_twothirds"] is True
    assert wh["passes_full_whitney_bbgl_third"] is False
    assert wh["passes_full_whitney_x23g_twothirds"] is False


def test_t5_live_eschema_v310_and_link4_corridors(handoff_data: dict[str, Any], link4_data: dict[str, Any]) -> None:
    t5 = handoff_data["tasks"]["T5"]
    assert t5["status"] == "COMPLETED"
    assert t5["gate_5_credit"] == "OPEN"
    assert link4_data["gate_5_credit"] == "OPEN"
    assert set(link4_data["eschema_v310_candidates"].keys()) == {"CMV-1", "CMV-2A", "CMV-2B", "CKM94-KKLT"}
    for cid, doc in link4_data["eschema_v310_candidates"].items():
        assert doc["schema_version"] == 3
        assert doc["aggregate"]["rule_version"] == "3.1.0"
        assert doc["aggregate"]["status"] == "unresolved"
        assert doc["candidate"]["parameters"]["axiverse_scope_verified"] is False
        assert "anisotropic_einstein_frame_kk_scale_estimate" in doc["candidate"]["parameters"]
        assert "history_evidence" in doc["candidate"]["parameters"]
    assert t5["srg_v4_stress_test"]["CMV-2B"]["srg_v4_disposition"] == "UNRESOLVED_BOX_STRADDLE"
    assert t5["bhsr_7887dd4_stress_test"]["CMV-2A_fiber_diff_axion"]["inside_stellar_BHSR_at_MPl"] is True
    assert t5["bhsr_7887dd4_stress_test"]["CMV-2A_fiber_diff_axion"]["inside_stellar_BHSR_at_Ms"] is False
    # Regression test closing #1553/#1575/#1580/#1582 (CMV-2B exact M_Pl and M_s mass export)
    p2b = link4_data["eschema_v310_candidates"]["CMV-2B"]["candidate"]["parameters"]
    assert 4.087767e-76 < p2b["m_a_eV_at_Lambda_UV_MPl"] < 4.087768e-76
    assert 2.62896e-106 < p2b["m_a_eV_at_Lambda_UV_Ms"] < 2.62897e-106
    assert p2b["m_a_eV_at_Lambda_UV_MPl"] <= p2b["m_a_eV_upper_bound_MPl"] <= 4.088e-76
    assert p2b["m_a_eV"]["lower"] == p2b["m_a_eV_at_Lambda_UV_Ms"]
    assert p2b["m_a_eV"]["upper"] == p2b["m_a_eV_at_Lambda_UV_MPl"]
    # Re-run live E-Schema v3.1.0 validation directly
    t5_live, _ = run_task_t5(handoff_data["tasks"]["T2"], handoff_data["tasks"]["T3"], REPO_ROOT)
    assert t5_live["live_eschema_v310_validation"]["all_valid"] is True
    if (REPO_ROOT / ".git").exists():
        assert t5_live["live_eschema_v310_validation"]["c5d2a44_live_executed"] is True


def test_t6_zero_import_crosscheck_and_live_lean(handoff_data: dict[str, Any]) -> None:
    # Verify crosscheck_independent.py has ZERO imports from primary engine modules
    xc_src = (HERE / "crosscheck_independent.py").read_text(encoding="utf-8")
    for forbidden_imp in ("task_t1_t2_cmv12", "task_t3_t4_ckm94", "task_t5_link4_v3", "verdict"):
        assert f"import {forbidden_imp}" not in xc_src
        assert f"from {forbidden_imp}" not in xc_src
    xc_live = run_independent_crosscheck(
        {k: handoff_data["tasks"][k] for k in ("T1", "T2", "T3", "T4", "T5")}
    )
    assert xc_live["all_within_1e10"] is True
    assert xc_live["max_rel_err"] <= 1e-10

    lean_live = run_lean_verification()
    assert lean_live["theorem_count"] >= 28
    assert lean_live["warnings_count"] == 0
    assert lean_live["forbidden_tokens_found"] == 0
    assert lean_live["axioms_strictly_standard"] is True
    assert lean_live["live_mutations_rejected"] >= 7


def test_t6_figures_arial_only_and_reproduce_check() -> None:
    for stem in ("fig1_c2b_phase2_moduli_and_tadpole", "fig2_c2b_phase2_link4_corridors"):
        png = HERE / "figures" / f"{stem}.png"
        pdf = HERE / "figures" / f"{stem}.pdf"
        assert png.exists() and png.stat().st_size > 20_000
        assert pdf.exists() and pdf.stat().st_size > 10_000
        fonts = verify_pdf_fonts_arial_only(pdf)
        assert len(fonts) >= 1
    proc = subprocess.run(
        [sys.executable, "-B", str(HERE / "reproduce.py"), "--check"],
        cwd=str(HERE),
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, f"reproduce.py --check failed:\n{proc.stdout}\n{proc.stderr}"
    assert "REPRODUCE_CHECK_PASS" in proc.stdout


def test_verdict_reducer_matches_handoff(handoff_data: dict[str, Any]) -> None:
    recomputed = reduce_phase2_verdict(handoff_data["task_status"], handoff_data["physics_gates"])
    assert recomputed == handoff_data["verdict_block"]
    assert recomputed["verdict"] == "PHASE2_PARTIAL_CHIRAL_OR_TADPOLE_OPEN"


def _iter_scalar_leaves(obj: Any, path: tuple[Any, ...] = ()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_scalar_leaves(v, path + (k,))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            yield from _iter_scalar_leaves(v, path + (idx,))
    else:
        yield path, obj


def _set_leaf(root: Any, path: tuple[Any, ...], new_val: Any) -> None:
    cur = root
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = new_val


def _mutate_scalar(val: Any) -> Any:
    if isinstance(val, bool):
        return not val
    if isinstance(val, int):
        return val + 1
    if isinstance(val, float):
        return val + 1.0 if val == 0.0 else val * 1.0001
    if isinstance(val, str):
        return val + "_TAMPERED"
    if val is None:
        return "TAMPERED_NON_NULL"
    raise TypeError(f"Unsupported scalar type: {type(val)}")


@pytest.mark.parametrize("rel_name", ["handoff.json", "link4_handoff_v3.json"])
def test_exhaustive_every_scalar_leaf_tamper_detected_by_sha256_manifest(rel_name: str) -> None:
    """Mutating ANY single scalar leaf in handoff.json or link4_handoff_v3.json must break its manifest SHA-256."""
    manifest = loads_strict_json(SHA256_PATH.read_text(encoding="utf-8"))
    expected_sha = manifest["files"][rel_name]
    raw_text = (HERE / rel_name).read_text(encoding="utf-8")
    assert hashlib.sha256(raw_text.encode("utf-8")).hexdigest() == expected_sha
    parsed = loads_strict_json(raw_text)
    leaves = list(_iter_scalar_leaves(parsed))
    assert len(leaves) >= 100
    for path, old_val in leaves:
        tampered = copy.deepcopy(parsed)
        _set_leaf(tampered, path, _mutate_scalar(old_val))
        tampered_sha = hashlib.sha256(dumps_strict_json(tampered).encode("utf-8")).hexdigest()
        assert tampered_sha != expected_sha, f"Tamper at {rel_name}:{path} collided with manifest SHA-256!"
