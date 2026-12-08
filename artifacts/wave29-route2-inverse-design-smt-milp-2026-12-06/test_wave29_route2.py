"""End-to-end verification test suite for Wave 29 Route II (W29-R2)."""

from __future__ import annotations

import json
import re
from pathlib import Path

import build_constraint_bank
import crosscheck_independent
import reproduce
import solver_engine
import verdict

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"


def test_task0_frozen_files_byte_identical() -> None:
    chk = reproduce.verify_task0_frozen_files()
    assert chk["all_match"] is True, chk["mismatches"]


def test_constraint_bank_schema_and_git_provenance() -> None:
    bank = json.loads((HERE / "constraint_bank.json").read_text(encoding="utf-8"))
    assert len(bank["constraints"]) == 40
    assert verdict.validate_constraint_bank_structure(bank) == []
    prov = build_constraint_bank.verify_git_provenance(bank)
    assert prov["all_verified"] is True, prov["failures"]
    # Strict non-citation check for refuted W26-1
    for c in bank["constraints"]:
        assert not c["commit_sha"].startswith("ab0ae252")
        assert "wave26_1_coupled_multichannel_eft_sdp" not in c["repo_path"]


def test_all_9_audited_cells_and_n5a_unsat_with_complete_muses_and_milp() -> None:
    p3 = json.loads((RESULTS_DIR / "p3_full_cell_matrix.json").read_text(encoding="utf-8"))
    gate = verdict.load_gate(HERE / "design_gate.json")
    for cell_id in gate["paradigm_cells"]["audited_mode_a"] + ["N5a_asymptotic_rolling_quintessence_Strong_dS"]:
        rec = p3["cells"][cell_id]
        assert rec["status"] == "UNSAT"
        assert rec["marco_enumeration_complete"] is True
        assert rec["all_muses_verified_minimal"] is True
        assert rec["all_mcses_verified_reiter"] is True
        assert rec["milp_crosscheck_consistent"] is True
        assert rec["mus_count"] >= 1
        assert len(rec["one_axiom_relaxations"]) == len(rec["active_constraints"])

    # Verify multi-wall cells A1-A7 cannot be rescued by any 1-axiom physics relaxation
    for multi_wall in (
        "A1_metastable_small_h11_KKLT",
        "A2_metastable_KS_PFV_KKLT_large_h11",
        "A3_metastable_LVS_low_h11",
        "A4_metastable_LVS_med_h11_Goldilocks",
        "A5_anticanonical_F11_NHC_Ftheory",
        "A6_nontoric_C1b_Z2_Ftheory",
        "A7_TCS_ETCS_Joyce_G2",
    ):
        assert p3["cells"][multi_wall]["any_physics_1_axiom_rescues"] is False
        assert p3["cells"][multi_wall]["min_physics_mcs_size"] >= 2


def test_all_6_novel_sat_witnesses_interval_verified_with_gap_tags() -> None:
    p2 = json.loads((RESULTS_DIR / "p2_sat_witnesses_and_relaxation.json").read_text(encoding="utf-8"))
    assert p2["sat_cells_count"] == 6
    expected_ids = {
        "N1_non_anticanonical_high_tadpole_Ftheory_CY4",
        "N2_nontoric_noncomponentwise_IIB_KKLT",
        "N3_non_TCS_low_b3_codim7_G2",
        "N4_dark_dimension_mesoscopic_1D",
        "N5b_asymptotic_rolling_quintessence_TCC",
        "N6_nonLagrangian_4D_continuum_UV",
    }
    assert {w["cell_id"] for w in p2["sat_witnesses"]} == expected_ids
    for w in p2["sat_witnesses"]:
        assert w["interval_verified_120dps"] is True
        assert w["z3_substitution_sat"] is True
        assert w["outside_waves_14_28_catalogs"] is True
        assert len(w["microscopic_gap_tags"]) >= 3


def test_n3_g2_hydra_isolates_b3_eq_2_uniquely() -> None:
    # Adding b3 >= 3 to N3 must turn it UNSAT
    v, cl = solver_engine.build_cell_clauses("N3_non_TCS_low_b3_codim7_G2")
    cl_ge3 = dict(cl)
    cl_ge3["TEST_B3_GE_3"] = v["h21_or_b3"] >= 3
    status, _ = solver_engine._z3_check_subset(cl_ge3, list(cl_ge3.keys()))
    assert status == "unsat"


def test_independent_crosscheck_and_lean_and_figures_and_handoff() -> None:
    xc = crosscheck_independent.run_crosscheck()
    assert xc["passed"] is True
    assert xc["ast_audit"]["ast_zero_local_imports"] is True
    assert xc["max_rel_err"] <= 1e-9

    lean = json.loads((RESULTS_DIR / "v1b_lean_status.json").read_text(encoding="utf-8"))
    assert lean["lean_passed"] is True
    assert lean["pure_init_only"] is True
    assert lean["warnings_count"] == 0
    assert lean["sorry_count"] == 0
    assert lean["classical_choice_count"] == 0
    assert lean["native_decide_count"] == 0
    assert lean["theorems_count"] == 22
    assert lean["mutations_rejected"] == 12
    assert lean["mutations_total"] == 12

    figs = json.loads((RESULTS_DIR / "v2_figures_status.json").read_text(encoding="utf-8"))
    assert figs["pdffonts_audit"]["all_arial_only"] is True

    handoff = json.loads((HERE / "wave29_route2_handoff.json").read_text(encoding="utf-8"))
    vs = handoff["verdict_summary"]
    assert vs["verdict"] == "AUDITED_UNSAT_NOVEL_SAT_WITH_EXPLICIT_GAPS"
    assert vs["link3_full_pass_claimed"] is False
    assert vs["link4_day0_pass_claimed"] is False
    assert vs["gate_5_credit"] == "OPEN"
    assert vs["fabricated_proxy_spectrum_used"] is False
    assert handoff["compute_spend_usd"] == 0
    assert handoff["tracked_runs_count"] == 0


def test_hygiene_no_hardcoded_home_paths_or_internal_harness_names() -> None:
    banned_patterns = [
        r"/Users/[a-zA-Z0-9_]+/",
        r"\borx\b",
        r"\bpstack\b",
        r"\bantigravity\b",
        r"\bpoteto\b",
    ]
    for path in HERE.rglob("*"):
        if not path.is_file() or path.suffix in (".pdf", ".png"):
            continue
        if path.name == "test_wave29_route2.py":
            continue
        txt = path.read_text(encoding="utf-8")
        for pat in banned_patterns:
            assert re.search(pat, txt, flags=re.I) is None, f"Banned pattern {pat!r} found in {path.name}"
