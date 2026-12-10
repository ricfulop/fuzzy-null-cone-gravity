"""Full Wave 55 Track 4 test suite verifying 137-vector Schema v5 v4 fortress and Waves 1-55 Master Rollup."""
from __future__ import annotations

from copy import deepcopy
from decimal import Decimal
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import pytest

LANE = Path(__file__).resolve().parents[1]
REPO = LANE.parents[1]
RESULTS = LANE / "results"
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import verdict as v
from gigalean_pin_verifier_v4 import verify_saved as verify_gigalean_saved
from make_figures_v4 import verify_outputs as verify_figure_outputs
from schema_v5_verifier_v4 import build_v4_record


def test_full_137_fortress_and_level7_29_matrix():
    audit = v.parse((RESULTS / "schema_v5_v4_audit.json").read_bytes())
    rm = audit["rejection_matrix"]
    assert rm["level6_hostile_rejected"] == 36 and rm["level6_hostile_total"] == 36
    assert rm["level6_spelling_contracts_verified"] == 3 and rm["level6_spelling_contracts_total"] == 3
    assert rm["level5_rejected"] == 18 and rm["level5_total"] == 18
    assert rm["level4_rejected"] == 10 and rm["level4_total"] == 10
    assert rm["g02_rejected"] == 5 and rm["g02_total"] == 5
    assert rm["g02f_rejected"] == 1 and rm["g02f_total"] == 1
    assert rm["pr103_tampers_rejected"] == 38 and rm["pr103_tampers_total"] == 38
    assert rm["legacy_total_rejected"] == 108 and rm["legacy_total_vectors"] == 108
    assert rm["level7_fixtures_passed"] == 29 and rm["level7_fixtures_total"] == 29
    assert rm["level7_wrong_acceptances"] == 0
    assert rm["level7_wrong_rejections"] == 0
    assert rm["level7_binding_gaps"] == 0
    assert rm["combined_fortress_total"] == 137

    l7 = v.parse((RESULTS / "level7_v4.json").read_bytes())
    assert [r["id"] for r in l7["fixtures"]] == [f"L7-{i:02d}" for i in range(1, 30)]
    assert all(r["outcome"] == "holds" for r in l7["fixtures"])
    by_id = {r["id"]: r for r in l7["fixtures"]}
    assert by_id["L7-05"]["observed"] == "INVALID_FAIL_CLOSED"
    assert by_id["L7-14"]["observed"] == "INVALID_FAIL_CLOSED"
    assert by_id["L7-16"]["observed"] == "INVALID_FAIL_CLOSED"
    assert by_id["L7-17"]["observed"] == "INVALID_FAIL_CLOSED"
    assert by_id["L7-18"]["observed"] == "SCHEMA_V5_V4_VERIFIED"
    assert by_id["L7-19"]["observed"] == "OBSTRUCTED"
    assert by_id["L7-20"]["observed"] == "OBSTRUCTED"
    assert by_id["L7-29"]["observed"] == "INVALID_FAIL_CLOSED"


def test_native_verdict_and_both_clean_b4_controls():
    ver = v.parse((RESULTS / "verdict.json").read_bytes())
    rec = v.parse((RESULTS / "wave55_record.json").read_bytes())
    lean_v4 = v.parse((RESULTS / "lean_audit.json").read_bytes())
    audit = v.parse((RESULTS / "schema_v5_v4_audit.json").read_bytes())
    gl_path = RESULTS / "gigalean_pins_v5.json"
    card_path = RESULTS / "toe_parameter_card_v5.json"
    lean_path = LANE / v.DESIGN["lean"]["source_relpath"]

    assert ver["verdict"] == "SCHEMA_V5_V4_VERIFIED"
    assert ver["rollup_verdict"] == "MASTER_ROLLUP_VERIFIED"
    assert ver["schema_errors"] == []
    assert ver["obstructions"] == []
    assert ver["incomplete"] == []
    assert all(ver["checks"].values())

    rec_pr109 = build_v4_record(
        REPO, source="pr109", lean_audit=lean_v4, gl_summary=audit["gigalean_summary"],
        gl_bytes=gl_path.read_bytes(), figures=rec["figures"],
    )
    res_pr109 = v.reduce_wave55_v4(
        rec_pr109, lean_source_path=lean_path, gigalean_path=gl_path, card_path=card_path, repo=REPO,
    )
    assert res_pr109["verdict"] == "SCHEMA_V5_V4_VERIFIED"


def test_reconciled_waves_1_to_55_master_rollup():
    card = v.parse((RESULTS / "toe_master_card_waves1_55_v4.json").read_bytes())
    assert card["rollup_verdict"] == "MASTER_ROLLUP_VERIFIED"
    assert card["schema_v4_verdict"] == "SCHEMA_V5_V4_VERIFIED"
    assert card["verified_prs"] == list(range(103, 123))
    assert all(card["rollup_groups"].values())

    ld = card["lean_ledger"]
    assert ld["before_103"] == 8792
    assert ld["delta_103_to_120"] == 509
    assert ld["at_120"] == 9301
    assert ld["delta_121"] == 0
    assert ld["delta_122"] == 24
    assert ld["base"] == 9325
    assert ld["historical_unmerged_entry_delta"] == 18
    assert ld["historical_ledger_tally"] == 9343
    assert ld["new"] == 36
    assert ld["total"] == 9361
    assert ld["pr_delta_reconciles"] is True

    b4 = card["claims"]["boundary_4"]
    assert b4["invariants"]["amplitude_external_legs"] == 6
    assert b4["invariants"]["amplitude_kinematic_points"] == 8
    assert b4["checks"]["six_external_legs_eight_kinematic_configs"] is True
    assert b4["checks"]["eight_external_legs_mhv_nmhv"] is False
    assert b4["checks"]["full_precision_blas_bounds"] is True
    assert Decimal(b4["invariants"]["blas_max_abs_exact_decimal"]) == Decimal("1.1431894559424265e-23") <= Decimal("1.15e-23")
    assert Decimal(b4["invariants"]["reference_max_rel_exact_decimal"]) == Decimal("3.8044853542151907e-16") <= Decimal("3.81e-16")


def test_gigalean_v4_pins_and_lean_v4_certificate():
    res = verify_gigalean_saved(RESULTS / "gigalean_pins_v5.json", REPO)
    s = res["summary"]
    assert s["verified_records"] == 12
    assert s["total_declarations"] == 320
    assert s["exact_head_count"] == 7 and s["advanced_signature_preserved_count"] == 5
    assert s["vbm_writes_performed"] == 0
    assert all(row["rejected"] and row["cli_rejected"] for row in res["all_pin_self_tests"].values())

    lean_v4 = v.parse((RESULTS / "lean_audit.json").read_bytes())
    lean_path = LANE / v.DESIGN["lean"]["source_relpath"]
    cert_id = v.verify_lean_audit_v5_v4(lean_v4, lean_source_path=lean_path, canonical_cert_id="wave55_v4")
    assert cert_id == "wave55_v4"
    assert lean_v4["theorems"] == lean_v4["semantic_mutations_killed"] == 36
    assert lean_v4["axioms"] == [] and lean_v4["sorry"] == 0 and lean_v4["external_imports"] == 0 and lean_v4["warnings"] == 0


def test_figures_and_cli_fail_closed_surface():
    fg = verify_figure_outputs()
    assert fg["count"] == 2
    assert fg["all_arial_only"] is True
    assert fg["all_300_dpi"] is True
    assert fg["all_svg_present"] is True
    assert fg["zero_raster_images_in_pdf"] is True
    assert fg["zero_banned_pdf_tokens"] is True

    # CLI without mandatory --gigalean-pins / --card must fail closed (L7-16 & L7-17)
    proc = subprocess.run(
        [sys.executable, "-B", str(LANE / "verdict.py"), str(RESULTS / "wave55_record.json"),
         "--lean-source", str(LANE / v.DESIGN["lean"]["source_relpath"])],
        cwd=LANE, capture_output=True, text=True, check=True,
    )
    out = v.parse(proc.stdout)
    assert out["verdict"] == "INVALID_FAIL_CLOSED"
    assert any("L7-16" in err for err in out["schema_errors"])

    # CLI with invalid duplicate key fails closed
    with TemporaryDirectory(prefix="w55-v4-cli-test-") as tmp:
        bad = Path(tmp) / "dup.json"
        bad.write_text('{"schema": 5, "schema": 5}\n', encoding="utf-8")
        proc2 = subprocess.run(
            [sys.executable, "-B", str(LANE / "verdict.py"), str(bad)],
            cwd=LANE, capture_output=True, text=True, check=True,
        )
        out2 = v.parse(proc2.stdout)
        assert out2["verdict"] == "INVALID_FAIL_CLOSED"
        assert any("duplicate JSON key" in err for err in out2["schema_errors"])
