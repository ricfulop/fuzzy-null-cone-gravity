"""Comprehensive end-to-end verification tests for Wave 39 Track W39-C."""

from __future__ import annotations

import json
from pathlib import Path

from crosscheck_independent import _verify_self_ast_zero_local_imports
from reproduce import (
    ARTIFACT_REL_FILES,
    ARTIFACTS_DIR,
    BANNED_ACRONYM,
    HOME_PREFIX_1,
    HOME_PREFIX_2,
    resolve_scratch_bundle_dir,
    verify_mirror_parity,
)

TRACK_DIR = Path(__file__).resolve().parent
RESULTS_DIR = TRACK_DIR / "results"


def _load(rel: str) -> dict:
    return json.loads((RESULTS_DIR / rel).read_text(encoding="utf-8"))


def test_pillar1_master_16x6_matrix() -> None:
    p1 = _load("p1_master_16x6_matrix.json")
    assert p1["ingested_bundle_count"] == 25
    assert p1["paradigm_count"] == 16
    assert p1["gate_count"] == 6
    assert p1["total_cells"] == 96
    assert p1["survivor_count"] == 0
    assert p1["survivor_ids"] == []
    assert p1["min_hard_fails_per_paradigm"] == 2
    assert p1["gate_histogram"]["G5"]["FAIL"] == 16
    for g in ("G3", "G4", "G5", "G6"):
        assert p1["gate_histogram"][g]["PASS"] == 0


def test_pillar2_shared_constants_and_cross_wave_lean() -> None:
    p2 = _load("p2_scale_ladder_and_audit.json")
    ca = p2["shared_constants_audit"]
    assert ca["constants_checked_count"] == 11
    assert ca["contradictions_count"] == 0
    assert ca["zero_contradictions"] is True

    pw = p2["pairwise_consistency_audit"]
    assert pw["pairwise_comparisons"] == 300
    assert pw["contradictions_count"] == 0
    assert pw["zero_pairwise_contradictions"] is True

    la = p2["cross_wave_lean_audit"]
    assert la["wave31_38_track_count"] == 23
    assert la["wave31_38_reported_verified_theorems_sum"] == 314
    assert la["wave31_38_live_mutations_rejected_sum"] == 222
    assert la["wave31_38_all_clean_pure_init_4_36_0"] is True
    assert len(p2["scale_obstruction_ladder"]) == 14


def test_pillar3_escape_blueprint_and_three_doors() -> None:
    p3 = _load("p3_escape_blueprint.json")
    ms = p3["master_zero_survivor_summary"]
    assert ms["joint_6gate_survivors"] == 0
    assert ms["even_with_idealized_cc_oracle_survivors"] == 0
    assert ms["gates_with_universal_fail"] == ["G5"]
    assert len(p3["minimal_4d_toe_specification_sheet"]) == 6
    assert p3["escape_doors_count"] == 3
    assert [d["id"] for d in p3["escape_doors"]] == ["D1", "D2", "D3"]
    assert all(d["currently_closed_as_survivor"] is False for d in p3["escape_doors"])


def test_pillar4_wave25_link1_floor_and_frozen_verdict() -> None:
    p4 = _load("p4_wave25_and_verdict.json")
    w25 = p4["wave25_link1_replay"]
    assert w25["all_5_of_5_sha256_verified"] is True
    assert w25["all_3_schemes_exact_fraction_verified"] is True
    assert w25["link1_floor_live_verified"] is True
    assert w25["common_c1_exact"] == "2801/100"
    assert w25["a1c_pure_g2_signed_exact"] == "-3243/125"
    assert w25["a5_c4_mutations_passed"] == 30
    assert w25["erratum60_status"]["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert w25["erratum60_status"]["link1_full_pass_granted"] is False
    assert all(rc == 1 for rc in p4["quarantine_ancestor_exit_codes"].values())
    assert p4["verdict_output"]["verdict"] == "MASTER_NECESSARY_ESCAPE_BLUEPRINT_VERIFIED"

    iface = json.loads((TRACK_DIR / "w39c_interface.json").read_text(encoding="utf-8"))
    assert iface["verdict"] == "MASTER_NECESSARY_ESCAPE_BLUEPRINT_VERIFIED"
    assert iface["governance"]["link1_full_pass"] is False
    assert iface["governance"]["link3_full_pass"] is False
    assert iface["governance"]["link4_day0_pass"] is False
    assert iface["governance"]["gate5_credit"] == "OPEN"
    assert iface["governance"]["fabricated_proxy_spectrum_used"] is False


def test_pure_init_lean_certificate_and_mutations() -> None:
    ld = _load("lean_verification.json")
    assert ld["is_lean_4_36_0"] is True
    assert ld["external_imports_count"] == 0
    assert ld["forbidden_token_hits"] == []
    assert ld["compile_ok"] is True
    assert ld["warnings_count"] == 0
    assert ld["theorem_count"] == 20
    assert ld["theorem_count"] >= 16
    assert ld["forbidden_axioms_found"] == []
    assert ld["live_mutations_rejected"] == 12
    assert ld["live_mutations_rejected"] >= 10
    assert ld["all_mutations_rejected"] is True
    assert ld["lean_gate_passed"] is True


def test_independent_crosscheck_and_ast_zero_local_imports() -> None:
    ast_audit = _verify_self_ast_zero_local_imports()
    assert ast_audit["zero_local_imports_verified"] is True
    assert ast_audit["disallowed_or_local_imports"] == []

    xc = _load("crosscheck_independent.json")
    assert xc["all_checks_passed"] is True
    assert xc["checks_passed"] == xc["checks_total"] == 12


def test_three_figures_300dpi_arial_only() -> None:
    fa = _load("figure_audit.json")
    assert fa["figure_count"] == 3
    assert fa["all_png_ge_300dpi"] is True
    assert fa["all_pdf_arial_only"] is True
    assert fa["palette"] == "Okabe-Ito"
    for rec in fa["figures"]:
        assert (TRACK_DIR / rec["png_relpath"]).is_file()
        assert (TRACK_DIR / rec["pdf_relpath"]).is_file()
        assert rec["pdf_arial_only"] is True
        assert rec["png_ge_300dpi"] is True


def test_hygiene_task0_immutability_and_mirror_parity() -> None:
    ha = _load("hygiene_audit.json")
    assert ha["hygiene_all_passed"] is True
    assert ha["home_path_leak_count"] == 0
    assert ha["banned_acronym_hit_count"] == 0
    assert ha["commit_message_banned_acronym_hit"] is False
    assert ha["strict_rfc8259_json_error_count"] == 0
    assert ha["task0_diff_bytes"] == 0
    assert ha["task0_all_4_sha256_match"] is True
    assert ha["all_quarantine_exit_1"] is True

    parity = verify_mirror_parity()
    assert parity["parity_100_percent"] is True
    assert parity["mismatches"] == []
    assert parity["manifest_mismatches"] == []
    assert parity["file_count"] == len(ARTIFACT_REL_FILES) + 1

    # Direct check on artifacts/ and scratch mirror text files for home paths and banned acronym
    scratch_bundle = resolve_scratch_bundle_dir()
    for root in (ARTIFACTS_DIR, scratch_bundle):
        for fp in root.rglob("*"):
            if fp.is_file() and fp.suffix.lower() in {".md", ".json", ".py", ".lean"}:
                txt = fp.read_text(encoding="utf-8")
                assert HOME_PREFIX_1 not in txt and HOME_PREFIX_2 not in txt, f"Home leak in {fp.name}"
                assert BANNED_ACRONYM not in txt.lower(), f"Banned acronym in {fp.name}"
