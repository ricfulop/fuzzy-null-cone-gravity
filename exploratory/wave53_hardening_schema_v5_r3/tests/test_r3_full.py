"""Full Track 1R3 test suite verifying 108/108 isolated rejections, 3 spelling contracts, clean physics, pins, Lean, and figures."""
from __future__ import annotations

from copy import deepcopy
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
from gigalean_pin_verifier_v3 import verify_saved as verify_gigalean_saved
from make_figures_r3 import verify_outputs as verify_figure_outputs
from schema_v5_verifier_v3 import build_upgraded_record


def test_full_108_rejection_matrix_saved_and_consistent():
    audit = v.parse((RESULTS / "schema_v5_r3_audit.json").read_bytes())
    rm = audit["rejection_matrix"]
    assert rm["level6_hostile_rejected"] == 36 and rm["level6_hostile_total"] == 36
    assert rm["level6_spelling_contracts_verified"] == 3 and rm["level6_spelling_contracts_total"] == 3
    assert rm["level5_rejected"] == 18 and rm["level5_total"] == 18
    assert rm["level4_rejected"] == 10 and rm["level4_total"] == 10
    assert rm["g02_rejected"] == 5 and rm["g02_total"] == 5
    assert rm["g02f_rejected"] == 1 and rm["g02f_total"] == 1
    assert rm["pr103_tampers_rejected"] == 38 and rm["pr103_tampers_total"] == 38
    assert rm["total_rejected"] == 108 and rm["total_vectors"] == 108
    assert (
        rm["level6_hostile_rejected"]
        + rm["level5_rejected"]
        + rm["level4_rejected"]
        + rm["g02_rejected"]
        + rm["g02f_rejected"]
        + rm["pr103_tampers_rejected"]
        == 108
    )

    l5 = v.parse((RESULTS / "level5_r3.json").read_bytes())
    assert l5["rejected"] == 18 and l5["survived"] == 0
    assert [r["id"] for r in l5["rows"]] == [f"L{i:02d}" for i in range(1, 19)]

    l6 = v.parse((RESULTS / "level6_r3.json").read_bytes())
    assert l6["total_cases"] == 39
    assert l6["hostile_rejected"] == 36 and l6["hostile_survived"] == 0
    assert l6["spelling_contracts_verified"] == 3
    assert l6["contradictions_closed"] == 8 and l6["cross_file_gaps_closed"] == 11
    assert [r["id"] for r in l6["rows"]] == [f"L6-{i:02d}" for i in range(1, 40)]
    spellings = {r["id"] for r in l6["rows"] if r["v3_accepted"]}
    assert spellings == {"L6-01", "L6-03", "L6-05"}


def test_native_track1r3_artifacts_and_clean_b4_controls():
    verdict_doc = v.parse((RESULTS / "verdict.json").read_bytes())
    record = v.parse((RESULTS / "wave53_record.json").read_bytes())
    lean_r3 = v.parse((RESULTS / "lean_audit.json").read_bytes())
    audit = v.parse((RESULTS / "schema_v5_r3_audit.json").read_bytes())

    assert verdict_doc["verdict"] == "SCHEMA_V5_R3_VERIFIED"
    assert verdict_doc["schema_errors"] == []
    assert verdict_doc["obstructions"] == []
    assert verdict_doc["incomplete"] == []
    assert all(verdict_doc["checks"].values())

    rec_pr109 = build_upgraded_record(
        REPO,
        source="pr109",
        lean_audit=lean_r3,
        gl_summary=audit["gigalean_summary"],
        figures=record["figures"],
    )
    res_pr109 = v.reduce_wave53_r3(rec_pr109, lean_source_path=LANE / v.DESIGN["lean"]["source_relpath"])
    assert res_pr109["verdict"] == "SCHEMA_V5_R3_VERIFIED"


def test_gigalean_v3_pins_and_disclosure_binding():
    res = verify_gigalean_saved(RESULTS / "gigalean_pins_v5.json", REPO)
    s = res["summary"]
    assert s["verified_records"] == 12
    assert s["total_declarations"] == 320
    assert s["pr103_pins"] == 9 and s["entropy_pins"] == 3
    assert s["exact_head_count"] == 7 and s["advanced_signature_preserved_count"] == 5
    assert s["vbm_writes_performed"] == 0
    assert len(res["g02_self_test"]) == 5
    assert "L6-27_disclosure_indexed_head_mismatch" in res["all_pin_self_tests"]
    assert "L6-28_disclosure_target_baseline_mismatch" in res["all_pin_self_tests"]
    assert all(row["rejected"] and row["cli_rejected"] for row in res["all_pin_self_tests"].values())


def test_lean_audit_r3_live_verified_and_tamper_rejected():
    lean_r3 = v.parse((RESULTS / "lean_audit.json").read_bytes())
    lean_path = LANE / v.DESIGN["lean"]["source_relpath"]
    v.verify_lean_audit_v5_r3(lean_r3, lean_source_path=lean_path)
    assert lean_r3["theorems"] == lean_r3["semantic_mutations_killed"] == 36
    assert lean_r3["axioms"] == []
    assert lean_r3["sorry"] == 0 and lean_r3["external_imports"] == 0 and lean_r3["warnings"] == 0

    thm1, thm2 = list(lean_r3["mutations"])[:2]

    # L6-19: swapped theorem entries
    swapped = deepcopy(lean_r3)
    swapped["mutations"][thm1], swapped["mutations"][thm2] = (
        swapped["mutations"][thm2],
        swapped["mutations"][thm1],
    )
    with pytest.raises(ValueError, match="L6-19"):
        v.verify_lean_audit_v5_r3(swapped, lean_source_path=lean_path)

    # L6-20: surviving 'true' mutation killed by live Lean
    surviving = deepcopy(lean_r3)
    surviving["mutations"][thm1]["mutation"] = "true"
    with pytest.raises(ValueError, match="L6-20"):
        v.verify_lean_audit_v5_r3(surviving, lean_source_path=lean_path)

    # L6-21: forged original expression
    forged_orig = deepcopy(lean_r3)
    forged_orig["mutations"][thm1]["original"] = "false"
    with pytest.raises(ValueError, match="L6-21"):
        v.verify_lean_audit_v5_r3(forged_orig, lean_source_path=lean_path)


def test_figures_arial_pdf_svg_300dpi_and_cli_hygiene():
    fg = verify_figure_outputs()
    assert fg["count"] == 3
    assert fg["all_arial_only"] is True
    assert fg["all_300_dpi"] is True
    assert fg["all_svg_present"] is True
    assert fg["zero_raster_images_in_pdf"] is True
    assert fg["zero_banned_pdf_tokens"] is True

    with TemporaryDirectory(prefix="w53-r3-cli-") as tmp:
        bad_dup = Path(tmp) / "dup.json"
        bad_dup.write_text('{"schema": 5, "schema": 5}\n')
        proc = subprocess.run(
            [sys.executable, "-B", str(LANE / "verdict.py"), str(bad_dup)],
            cwd=LANE, capture_output=True, text=True, check=True,
        )
        out = v.parse(proc.stdout)
        assert out["verdict"] == "INVALID_FAIL_CLOSED"
        assert any("duplicate JSON key" in err for err in out["schema_errors"])

        bad_homoglyph = Path(tmp) / "homoglyph.json"
        bad_homoglyph.write_text('{"sch\u0435ma": 5}\n', encoding="utf-8")
        proc2 = subprocess.run(
            [sys.executable, "-B", str(LANE / "verdict.py"), str(bad_homoglyph)],
            cwd=LANE, capture_output=True, text=True, check=True,
        )
        out2 = v.parse(proc2.stdout)
        assert out2["verdict"] == "INVALID_FAIL_CLOSED"
        assert any("non-ASCII" in err for err in out2["schema_errors"])
