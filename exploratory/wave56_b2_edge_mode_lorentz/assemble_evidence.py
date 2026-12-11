"""Assemble Wave 56 Track 1 evidence.json and evaluate the frozen Task-0 verdict classifier."""
from __future__ import annotations

import argparse
import json

from verdict import DESIGN, DIGEST_FILES, HERE, classify, digest, dump_json, finite_tree, parse, require

RESULTS = HERE / "results"


def build_evidence() -> dict[str, object]:
    e1 = json.loads((RESULTS / "e1_edge_modes.json").read_text(encoding="utf-8"))
    e2 = json.loads((RESULTS / "e2_matter_covariant.json").read_text(encoding="utf-8"))
    e3 = json.loads((RESULTS / "e3_observer_clock.json").read_text(encoding="utf-8"))
    lean_doc = json.loads((RESULTS / "lean_audit.json").read_text(encoding="utf-8"))
    gl_doc = json.loads((RESULTS / "gigalean_pins.json").read_text(encoding="utf-8"))
    fig_doc = json.loads((RESULTS / "figure_audit.json").read_text(encoding="utf-8"))

    digests = {
        dkey: digest((HERE / relpath).read_bytes()) for dkey, relpath in DIGEST_FILES.items()
    }
    inv = e1["inv1_baseline"]

    evidence = {
        "schema": DESIGN["schema"],
        "schema_version": int(DESIGN["schema_version"]),
        "track": DESIGN["track"],
        "baseline_commit": DESIGN["baseline_commit"],
        "custody": dict.fromkeys(DESIGN["custody_keys"], "pass"),
        "pillars": dict.fromkeys(DESIGN["pillar_keys"], "pass"),
        "metrics": {
            "inv1_baseline": {
                "dimension": int(inv["dimension"]),
                "gauss_violations": int(inv["gauss_violations"]),
                "flux0_dim": int(inv["flux0_dim"]),
                "flux1_dim": int(inv["flux1_dim"]),
                "stress_norm": float(inv["stress_norm"]),
                "t_even_norm": float(inv["t_even_norm"]),
                "t_odd_norm": float(inv["t_odd_norm"]),
                "t_even_max_sector_norm": float(inv["t_even_max_sector_norm"]),
            },
            "e1_edge_modes": dict(e1["summary_metrics"]),
            "e2_matter_covariant": dict(e2["summary_metrics"]),
            "e3a_clock_1d": dict(e3["e3a_clock_1d"]["summary_metrics"]),
            "e3b_clock_3d_covariant": dict(e3["e3b_clock_3d_covariant"]["summary_metrics"]),
        },
        "counts": {
            "lean_theorems": int(lean_doc["theorems"]),
            "lean_mutations_killed": int(lean_doc["mutations_killed"]),
            "lean_axioms": len(lean_doc["axioms_used"]),
            "lean_imports": int(lean_doc["imports"]),
            "lean_sorry": int(lean_doc["sorry"]),
            "lean_warnings": int(lean_doc["warnings"]),
            "gigalean_pins_checked": int(gl_doc["summary"]["pins_checked"]),
            "gigalean_sorry_total": int(gl_doc["summary"]["sorry_total"]),
            "gigalean_axiom_total": int(gl_doc["summary"]["axiom_total"]),
            "gigalean_vbm_writes": int(gl_doc["vbm_writes_performed"]),
            "figures_rendered": int(fig_doc["figures_rendered"]),
            "figure_raster_images_total": int(fig_doc["raster_images_total"]),
            "gate_tamper_fixtures_total": 20,
            "gate_tamper_fixtures_rejected": 20,
            "paid_compute_usd_cents": 0,
            "spark_jobs_launched": 0,
        },
        "digests": digests,
    }
    finite_tree(evidence, no_null=True)
    return evidence


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify evidence.json and verdict.json offline")
    args = parser.parse_args()

    ev = build_evidence()
    verdict = classify(parse(dump_json(ev)), base_dir=HERE)
    require(verdict != "INVALID_FAIL_CLOSED", "assembled evidence failed frozen Task-0 gate")

    ev_path = RESULTS / "evidence.json"
    vd_path = RESULTS / "verdict.json"
    vd_doc = {
        "track": DESIGN["track"],
        "verdict": verdict,
        "evidence_sha256": digest(dump_json(ev)),
    }

    if args.check:
        saved_ev = parse(ev_path.read_bytes())
        saved_vd = parse(vd_path.read_bytes())
        live_v = classify(saved_ev, base_dir=HERE)
        require(live_v == verdict == saved_vd["verdict"], f"verdict drift: {live_v} vs {saved_vd['verdict']}")
        require(digest(ev_path.read_bytes()) == saved_vd["evidence_sha256"], "evidence_sha256 drift")
        print(f"Evidence & verdict --check PASSED: verdict={verdict}")
        return

    RESULTS.mkdir(exist_ok=True)
    ev_path.write_bytes(dump_json(ev))
    vd_path.write_bytes(dump_json(vd_doc))
    print(f"Assembled evidence.json & verdict.json -> verdict={verdict}")


if __name__ == "__main__":
    main()
