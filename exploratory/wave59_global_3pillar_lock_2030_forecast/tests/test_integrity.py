"""End-to-end integration and archive integrity tests for Wave 59 Track 4."""
from __future__ import annotations

from pathlib import Path
import sys

LANE = Path(__file__).resolve().parents[1]
REPO = LANE.parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

from verdict import (
    DESIGN,
    TENSIONED,
    digest,
    parse,
    read_verdict,
    verify_hygiene_tree,
    verify_local_sources,
)


def test_disk_evidence_classifies_tensioned():
    res = read_verdict(LANE / "results/evidence.json", repo_root=REPO)
    assert res["verdict"] == TENSIONED
    assert res["core_p1_horizon_pass"] is True
    assert res["core_p2_regge_pass"] is True
    assert res["core_p3_rg_cosmo_pass"] is True
    assert res["as_1loop_obstructed"] is True
    assert res["desy5_unscreened_tensioned"] is True
    assert res["lorentz_codressed_conditional"] is True
    assert res["c2_and_2grav_open"] is True
    assert res["cc_radiative_obstructed"] is True
    assert res["r1_r4_non_conflation_preserved"] is True


def test_provenance_manifest_matches_all_results_and_inputs():
    verify_local_sources(REPO)
    prov = parse((LANE / "results/provenance_manifest.json").read_bytes())
    assert prov["baseline_commit"] == DESIGN["baseline_commit"]
    for rel, expected in prov["results_sha256"].items():
        actual = digest((LANE / rel).read_bytes())
        assert actual == expected, f"digest drift in {rel}"


def test_counterfactuals_cover_all_verdict_tiers():
    cf = parse((LANE / "results/counterfactuals.json").read_bytes())
    assert cf["counterfactuals_count"] >= 6
    verdicts = {row["measured_verdict"] for row in cf["counterfactuals"]}
    assert verdicts == {
        "THREE_PILLAR_INTERSECTION_CONSISTENT",
        "THREE_PILLAR_INTERSECTION_TENSIONED",
        "THREE_PILLAR_INTERSECTION_EMPTY",
    }
    assert cf["live_tamper_suite"]["total_killed"] >= 25
    assert cf["live_tamper_suite"]["total_killed"] == cf["live_tamper_suite"]["total_tested"]


def test_lean_and_gigalean_certificates_clean():
    lean = parse((LANE / "results/lean_audit.json").read_bytes())
    assert lean["lean_version"] == "4.36.0"
    assert lean["public_theorems"] >= 24
    assert lean["mutations_killed"] == lean["public_theorems"]
    assert lean["axioms"] == 0 and lean["sorry"] == 0 and lean["imports"] == 0 and lean["warnings"] == 0
    assert lean["source_sha256"] == digest((LANE / lean["source_path"]).read_bytes())

    pins = parse((LANE / "results/gigalean_pins.json").read_bytes())
    assert pins["pins_checked"] >= 4
    assert pins["vbm_writes"] == 0
    assert pins["total_sorry"] == 0 and pins["total_axioms"] == 0
    assert pins["total_declarations"] > 0


def test_figures_and_hygiene_clean():
    figs = parse((LANE / "results/figures.json").read_bytes())
    assert figs["figures_count"] >= 2
    assert figs["arial_only"] and figs["zero_raster"] and figs["all_300dpi"] and figs["all_svg_present"]
    for row in figs["figures"]:
        stem = row["stem"]
        assert digest((LANE / f"figures/{stem}.pdf").read_bytes()) == row["pdf_sha256"]
        assert digest((LANE / f"figures/{stem}.svg").read_bytes()) == row["svg_sha256"]
        assert digest((LANE / f"figures/{stem}.png").read_bytes()) == row["png_sha256"]
    verify_hygiene_tree(LANE)
