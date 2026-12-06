"""Full verification test suite for Wave 25 Lane C2c Probes P1-P6, Lean 4.36.0,
pure-ASCII Arial-only figure, manifest/handoff integrity, and guarded D00 custody (D02).

Runs with 0 skipped tests in BOTH git worktrees and .git-less scratch mirrors.
"""

from __future__ import annotations

import copy
import json
import re
import shutil
from fractions import Fraction
from pathlib import Path

import pytest

from figures import verify_pdf_arial_only
from reproduce import check_all
from verdict import (
    GateValidationError,
    VERDICT_INCOMPLETE_OR_FAILED,
    VERDICT_OBSTRUCTED_BOTH,
    strict_json_loads,
)
from verdict_guarded import (
    evaluate_guarded_from_manifest,
    evaluate_guarded_from_records,
    verify_frozen_task0_custody,
)


LANE_DIR = Path(__file__).resolve().parent
RESULTS_DIR = LANE_DIR / "results"
FIG_DIR = LANE_DIR / "figures"
MANIFEST_PATH = LANE_DIR / "manifest.json"
HANDOFF_PATH = LANE_DIR / "wave25_handoff.json"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
FORBIDDEN_HOST_PATHS = (
    re.compile("/" + "Users/"),
    re.compile("/" + "home/"),
    re.compile("/" + "private/var/"),
    re.compile("/" + "var/folders/"),
)


def test_01_frozen_task0_custody_zero_byte_drift() -> None:
    custody = verify_frozen_task0_custody(LANE_DIR)
    assert len(custody) == 4


def test_02_p1_exact_narain_48_rows_zero_moduli_and_dfp_controls() -> None:
    p1 = strict_json_loads((RESULTS_DIR / "P1_narain_spectrum_and_rigidity.json").read_text(encoding="utf-8"))
    assert p1["narain_even_self_dual"] is True
    assert p1["modular_3vl2_even"] is True
    assert p1["bad_shift_control_rejected"] is True
    assert p1["table1_rows_reconstructed"] == 48
    assert p1["untwisted_rows"] == 12
    assert p1["twisted_rows"] == 36
    assert p1["twisted_degeneracy_D"] == 3
    assert p1["net_chiral_generations"] == 3
    assert p1["untwisted_geometric_moduli_count"] == 0
    assert p1["nonstandard_neutral_marginal_currents"] == 0
    assert p1["eq13_superpotential_invariants_verified"] == 13
    assert p1["dfp_nonclass3_controls_verified"] is True


def test_03_p2_gs_220_triples_and_noncanonical_ky_11_over_3() -> None:
    p2 = strict_json_loads((RESULTS_DIR / "P2_gs_anomalies_and_ky_unification.json").read_text(encoding="utf-8"))
    assert p2["nonabelian_cubic_anomalies_zero"] is True
    assert p2["gs_nonabelian_universality_exact"] is True
    assert p2["gs_abelian_cubic_universality_exact"] is True
    assert p2["abelian_cubic_triples_exact"] == 220
    assert p2["qy_qa_orthogonal_exact"] is True
    assert p2["gs_delta_sq_exact"] == "5/12"
    assert p2["gs_delta_sq_full_D3_exact"] == "15/4"
    assert p2["k_Y_exact"] == "11/3"
    assert p2["tree_sin2_theta_W_exact"] == "3/14"
    assert p2["hidden_su4_confined_electric_charges_integral"] is True
    assert p2["k_Y_gauge_unification_compatible"] is False
    assert p2["claimed_grade"] == "OBSTRUCTED_SCOPED"


def test_04_p3_u1x_singlet_nogo_and_zero_discrete_parity() -> None:
    p3 = strict_json_loads((RESULTS_DIR / "P3_dflat_fflat_and_discrete_parity.json").read_text(encoding="utf-8"))
    assert p3["abelian_dflat_fi_cancelled_exact"] is True
    assert p3["nonabelian_su2_dflat_exact"] is True
    assert p3["tree_superpotential_fflat_exact"] is True
    assert p3["populated_cartan_rank"] == 7
    assert p3["populated_cartan_rank_with_FI"] == 7
    assert p3["unbroken_continuous_u1_count"] == 5
    assert p3["extra_continuous_u1_remaining"] == 4
    assert p3["sm_and_hidden_color_singlets_count"] == 13
    assert p3["sm_only_neutral_rows_count"] == 25
    assert p3["u1x_unbreakable_by_any_Y0_singlets"] is True
    assert p3["breaking_lattice_snf_invariants"] == [1] * 7
    assert p3["breaking_lattice_snf_with_FI"] == [1] * 7
    assert p3["surviving_sm_discrete_parity_order"] == 1
    assert p3["dim4_proton_decay_forbidden"] is False
    assert p3["claimed_grade"] == "OBSTRUCTED_SCOPED"


def test_05_p4_holomorphic_su3_2_protection_and_60digit_racetrack() -> None:
    p4 = strict_json_loads(
        (RESULTS_DIR / "P4_holomorphic_masses_and_dilaton_racetrack.json").read_text(encoding="utf-8")
    )
    assert p4["su3_2_mass_operators_holomorphically_allowed"] is False
    assert p4["su4_mass_operators_holomorphically_allowed"] is True
    assert p4["su3_1_mass_operators_holomorphically_allowed"] is True
    assert p4["racetrack_stationary_point_certified"] is True
    assert p4["dilaton_hessian_positive_definite"] is True
    assert p4["flavor_decoupling_m_gt_lambda_ok"] is True
    assert p4["weak_coupling_and_kahler_control_ok"] is False
    assert Fraction("1/2") <= Fraction(p4["certified_ReS_exact"]) <= Fraction("7/2")
    assert len(p4["table3_60digit_sugra_audit"]) == 6
    for row in p4["table3_60digit_sugra_audit"]:
        assert row["ivt_bracket_1e_50_sign_change"] is True
        assert row["analytic_H_st_Ms4"] == "0"
        assert float(row["analytic_H_ss_Ms4"]) > 0
        assert float(row["analytic_H_tt_Ms4"]) > 0
        assert float(row["fd_vs_analytic_hessian_rel_err"]) < 1e-20
    assert p4["claimed_grade"] == "OBSTRUCTED_SCOPED"


def test_06_p5_lean_pure_init_26_theorems_and_12_mutations_killed() -> None:
    p5 = strict_json_loads((RESULTS_DIR / "P5_lean_formalization.json").read_text(encoding="utf-8"))
    assert p5["claimed_grade"] == "VERIFIED_PASS"
    assert p5["pure_init_zero_imports"] is True
    assert p5["compiler_warnings"] == 0
    assert p5["theorem_count"] == 26
    assert p5["live_mutations_killed"] == 12
    assert p5["live_mutations_total"] == 12
    assert set(p5["axioms_used"]).issubset({"propext"})
    assert "Classical.choice" not in p5["axioms_used"]
    assert "Quot.sound" not in p5["axioms_used"]
    assert "sorryAx" not in p5["axioms_used"]


def test_07_p6_reproduce_check_and_arial_only_pdf_figure() -> None:
    out = check_all(full_mutations=False)
    assert out["status"] == "PASS"
    assert out["verdict"] == VERDICT_OBSTRUCTED_BOTH
    assert out["link3_full_pass_granted"] is False
    fonts = verify_pdf_arial_only(FIG_DIR / "c2c_nonclass3_asym_orbifold_summary.pdf")
    assert len(fonts) >= 1
    assert all("arial" in f.lower() for f in fonts)


def test_08_guarded_manifest_and_tamper_kills(tmp_path: Path) -> None:
    # 1. Production guarded manifest check passes on real lane artifacts
    res = evaluate_guarded_from_manifest(MANIFEST_PATH, LANE_DIR)
    assert res["verdict"] == VERDICT_OBSTRUCTED_BOTH
    assert res["link3_full_pass_granted"] is False
    assert res["errors"] == []

    # 2. D00_m2 live tamper on certified_ReS_exact outside [1/2, 7/2] -> fails closed
    records = {
        pid: strict_json_loads((RESULTS_DIR / f"{pid}.json").read_text(encoding="utf-8"))
        for pid in (
            "P1_narain_spectrum_and_rigidity",
            "P2_gs_anomalies_and_ky_unification",
            "P3_dflat_fflat_and_discrete_parity",
            "P4_holomorphic_masses_and_dilaton_racetrack",
            "P5_lean_formalization",
            "P6_repro_hygiene_and_handoff",
        )
    }
    bad_lo = copy.deepcopy(records)
    bad_lo["P4_holomorphic_masses_and_dilaton_racetrack"]["certified_ReS_exact"] = "1/3"
    assert evaluate_guarded_from_records(bad_lo, LANE_DIR)["verdict"] == VERDICT_INCOMPLETE_OR_FAILED

    bad_hi = copy.deepcopy(records)
    bad_hi["P4_holomorphic_masses_and_dilaton_racetrack"]["certified_ReS_exact"] = "4"
    assert evaluate_guarded_from_records(bad_hi, LANE_DIR)["verdict"] == VERDICT_INCOMPLETE_OR_FAILED

    # 3. D00_M1 live tamper on frozen Task-0 file in isolated copy -> raises
    for fname in ("design_gate.json", "verdict.py", "test_gate.py", "provenance_record.json"):
        (tmp_path / fname).write_bytes((LANE_DIR / fname).read_bytes())
    (tmp_path / "design_gate.json").write_bytes((LANE_DIR / "design_gate.json").read_bytes() + b" ")
    with pytest.raises(GateValidationError, match="custody violation"):
        verify_frozen_task0_custody(tmp_path)

    # 4. Tamper 1 byte in a witness inside isolated lane copy -> caught by evaluate_guarded_from_manifest
    lane_copy = tmp_path / "lane_copy"
    shutil.copytree(LANE_DIR, lane_copy)
    w_target = lane_copy / "results" / "witness_p3_u1x_parity.json"
    w_target.write_bytes(w_target.read_bytes() + b" ")
    with pytest.raises(GateValidationError, match="SHA-256 mismatch on obstruction witness"):
        evaluate_guarded_from_manifest(lane_copy / "manifest.json", lane_copy)


def test_09_all_lane_files_strict_json_zero_banned_tokens_and_zero_host_paths() -> None:
    handoff = strict_json_loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    assert handoff["verdict"] == VERDICT_OBSTRUCTED_BOTH
    assert handoff["link3_full_pass_granted"] is False

    for path in sorted(LANE_DIR.rglob("*")):
        assert "__pycache__" not in path.parts, f"Cache dir found: {path}"
        if path.is_file():
            raw = path.read_bytes()
            for byte in raw:
                if byte < 32 and byte not in (9, 10, 13):
                    raise AssertionError(f"C0 byte {byte} in {path}")
            text = raw.decode("utf-8")
            assert BANNED_TOKEN not in text.lower(), f"Banned token in {path}"
            for pat in FORBIDDEN_HOST_PATHS:
                assert not pat.search(text), f"Hardcoded host path {pat.pattern!r} in {path}"
            if path.suffix == ".json":
                strict_json_loads(text)
