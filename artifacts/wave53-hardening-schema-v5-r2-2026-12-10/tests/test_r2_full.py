"""Full Track 1R test suite verifying 71/71 fail-closed rejections, clean physics, pins, Lean, and figures."""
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
from gigalean_pin_verifier_v2 import verify_saved as verify_gigalean_saved
from make_figures_r2 import verify_outputs as verify_figure_outputs
from schema_v5_verifier_v2 import build_upgraded_record, run_level5_18_closure


def test_full_71_rejection_matrix_saved_and_consistent():
    audit = v.parse((RESULTS / "schema_v5_r2_audit.json").read_bytes())
    rm = audit["rejection_matrix"]
    assert rm["level5_rejected"] == 18 and rm["level5_total"] == 18
    assert rm["level4_rejected"] == 10 and rm["level4_total"] == 10
    assert rm["g02_rejected"] == 5 and rm["g02_total"] == 5
    assert rm["pr103_tampers_rejected"] == 38 and rm["pr103_tampers_total"] == 38
    assert rm["total_rejected"] == 71 and rm["total_vectors"] == 71
    assert rm["level5_rejected"] + rm["level4_rejected"] + rm["g02_rejected"] + rm["pr103_tampers_rejected"] == 71

    l5 = v.parse((RESULTS / "level5_r2.json").read_bytes())
    assert l5["rejected"] == 18 and l5["survived"] == 0
    assert l5["pr107_prior_rejected"] == 6 and l5["pr107_prior_survived"] == 12
    assert [r["id"] for r in l5["rows"]] == [f"L{i:02d}" for i in range(1, 19)]
    assert all(r["v2_rejected"] is True and r["v2_survived"] is False for r in l5["rows"])


def test_native_track1r_artifacts_pass_and_reject_all_18_level5():
    card = v.parse((RESULTS / "toe_parameter_card_v5.json").read_bytes())
    gigalean = v.parse((RESULTS / "gigalean_pins_v5.json").read_bytes())
    lean_r2 = v.parse((RESULTS / "lean_audit.json").read_bytes())
    fig_r2 = v.parse((RESULTS / "figure_data.json").read_bytes())
    record = v.parse((RESULTS / "wave53_record.json").read_bytes())
    verdict_doc = v.parse((RESULTS / "verdict.json").read_bytes())
    audit = v.parse((RESULTS / "schema_v5_r2_audit.json").read_bytes())

    assert verdict_doc["verdict"] == "SCHEMA_V5_R2_VERIFIED"
    assert verdict_doc["schema_errors"] == []
    assert verdict_doc["obstructions"] == []
    assert verdict_doc["incomplete"] == []
    assert all(verdict_doc["checks"].values())

    # Confirm PR #109 independent B4a/B4b/B4c physics ALSO passes with Track 1R Lean & figures
    rec_pr109 = build_upgraded_record(
        REPO, source="pr109", lean_audit=lean_r2,
        gl_summary=audit["gigalean_summary"], figures=record["figures"],
    )
    res_pr109 = v.reduce_wave53_r2(rec_pr109, lean_source_path=LANE / v.DESIGN["lean"]["source_relpath"])
    assert res_pr109["verdict"] == "SCHEMA_V5_R2_VERIFIED"

    # Run all 18/18 Level-5 vectors directly on Track 1R native artifacts
    native_l5 = run_level5_18_closure(
        REPO, card, gigalean, audit["gigalean_summary"],
        record_override=record,
        lean_audit_override=lean_r2,
        lean_source_path_override=LANE / v.DESIGN["lean"]["source_relpath"],
        figure_data_override=fig_r2,
    )
    assert native_l5["rejected"] == 18 and native_l5["survived"] == 0


def test_gigalean_v2_pins_and_head_drift_policy():
    res = verify_gigalean_saved(RESULTS / "gigalean_pins_v5.json", REPO)
    s = res["summary"]
    assert s["verified_records"] == 12
    assert s["total_declarations"] == 320
    assert s["pr103_pins"] == 9 and s["entropy_pins"] == 3
    assert s["exact_head_count"] == 7 and s["advanced_signature_preserved_count"] == 5
    assert s["vbm_writes_performed"] == 0
    assert len(res["g02_self_test"]) == 5
    assert all(row["rejected"] and row["cli_rejected"] for row in res["all_pin_self_tests"].values())


def test_lean_audit_r2_self_consistent_on_disk():
    lean_r2 = v.parse((RESULTS / "lean_audit.json").read_bytes())
    lean_path = LANE / v.DESIGN["lean"]["source_relpath"]
    v.verify_lean_audit_v5_r2(lean_r2, lean_source_path=lean_path)
    assert lean_r2["theorems"] == lean_r2["semantic_mutations_killed"] == 28
    assert lean_r2["axioms"] == []
    assert lean_r2["sorry"] == 0 and lean_r2["external_imports"] == 0 and lean_r2["warnings"] == 0

    # Tampering source_sha256 (L07) or emptying mutations (L08) must fail closed
    bad_sha = deepcopy(lean_r2)
    bad_sha["source_sha256"] = "0" * 64
    with pytest.raises(ValueError, match="L07"):
        v.verify_lean_audit_v5_r2(bad_sha, lean_source_path=lean_path)

    bad_mut = deepcopy(lean_r2)
    bad_mut["mutations"] = {}
    with pytest.raises(ValueError, match="L08"):
        v.verify_lean_audit_v5_r2(bad_mut, lean_source_path=lean_path)


def test_figures_arial_vector_300dpi_and_cli_duplicate_key_rejection():
    fg = verify_figure_outputs()
    assert fg["count"] == 3
    assert fg["all_arial_only"] is True
    assert fg["all_300_dpi"] is True
    assert fg["zero_raster_images_in_pdf"] is True
    assert fg["zero_banned_pdf_tokens"] is True

    # CLI verdict.py must fail closed cleanly on duplicate JSON keys
    with TemporaryDirectory(prefix="w53-r2-dup-") as tmp:
        bad = Path(tmp) / "dup.json"
        bad.write_text('{"schema": 5, "schema": 5}\n')
        proc = subprocess.run(
            [sys.executable, "-B", str(LANE / "verdict.py"), str(bad)],
            cwd=LANE, capture_output=True, text=True, check=True,
        )
        out = v.parse(proc.stdout)
        assert out["verdict"] == "INVALID_FAIL_CLOSED"
        assert any("duplicate JSON key" in err for err in out["schema_errors"])
