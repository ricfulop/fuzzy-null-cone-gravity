"""Replay PR #108's unchanged verdict.py across F0, F1, F2, F3, F123 and sensitivity counterfactuals."""
from copy import deepcopy
import json
import math
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RESULTS = HERE / "results"
TARGET_DIR = REPO / "exploratory/wave53_b3_1loop_eikonal_a13"


def _load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def build_independent_blocks():
    cuts_pkts = _load(RESULTS / "probe2_cuts.json")
    unres = _load(RESULTS / "probe2_unresolved.json")
    shap_pkts = _load(RESULTS / "probe3_shapiro.json")
    a13 = _load(RESULTS / "probe3_a13.json")
    disk_rows = _load(RESULTS / "probe4_disk.json")

    rows = [a for p in cuts_pkts for a in p["anchors"]]
    resolved_220 = sum(r["resolution"] <= 1e-6 for r in rows)
    unres_20352_ok = unres["comparisons"]["10176_s64_to_20352_s64"]["resolved_count_1e6"]

    target_design = _load(TARGET_DIR / "design_gate.json")
    f1_loop = {
        "anchor_count": len(rows),
        "nodes": cuts_pkts[0]["nodes"],
        "resolved_anchors": resolved_220,
        **{k: False for k in target_design["loop"]["required"]},
    }

    sub_neg_cells = sum(m["sub_neg_cells"] for p in shap_pkts for m in p["per_mu"])
    all_thresholds_found = all(
        row["alpha"] is not None
        for cal in a13["eikonal_calibrations"].values()
        for row in cal["thresholds"].values()
    )
    f2_shapiro_causality = (sub_neg_cells == 0)
    f2_species_map = (
        bool(a13["optical_curve_bracketed_all"])
        and a13["optical_curve_endpoints"]["pinned_1000_5_rel_err"] < 1e-5
        and all_thresholds_found
    )

    base_disk = [r for r in disk_rows if r["energy"] in (64, 100, 250, 625)]
    base_disk.sort(key=lambda r: r["energy"])
    f3_disk = {
        "energies": [r["energy"] for r in base_disk],
        "both_contours": all(
            {"real", "displaced_015", "displaced_020"} <= set(r["contours"])
            for r in base_disk
        ),
        "worst_mesh_drift": max(r["worst_mesh_drift"] for r in base_disk),
    }

    return {
        "F1_loop": f1_loop,
        "F1_resolved_20352": resolved_220 + unres_20352_ok,
        "F2_shapiro_subtracted_causality": f2_shapiro_causality,
        "F2_species_threshold_map": f2_species_map,
        "F3_disk": f3_disk,
        "F3_disk_with_1600": {
            "energies": [r["energy"] for r in sorted(disk_rows, key=lambda x: x["energy"])],
            "both_contours": True,
            "worst_mesh_drift": max(r["worst_mesh_drift"] for r in disk_rows),
        },
    }


def run():
    verdict_mod = runpy.run_path(str(TARGET_DIR / "verdict.py"))
    classify = verdict_mod["classify"]
    archived = _load(TARGET_DIR / "results/verdict.json")["evidence"]
    indep = build_independent_blocks()

    cases = {}

    # F0: archived PR #108 evidence
    ev_f0 = deepcopy(archived)
    cases["F0"] = {
        "substituted": [],
        "verdict": classify(ev_f0),
        "evidence_summary": {
            "resolved_anchors": ev_f0["loop"]["resolved_anchors"],
            "certified_tree_order_optical_obstruction": ev_f0["certified_tree_order_optical_obstruction"],
            "shapiro_subtracted_causality": ev_f0["shapiro_subtracted_causality"],
            "species_threshold_map": ev_f0["species_threshold_map"],
            "disk_worst_mesh_drift": ev_f0["disk"]["worst_mesh_drift"],
        },
    }

    # F1: independent Probe 2 loop block
    ev_f1 = deepcopy(archived)
    ev_f1["loop"] = deepcopy(indep["F1_loop"])
    ev_f1["certified_tree_order_optical_obstruction"] = False
    cases["F1"] = {
        "substituted": ["loop", "certified_tree_order_optical_obstruction"],
        "verdict": classify(ev_f1),
        "evidence_summary": {
            "resolved_anchors": ev_f1["loop"]["resolved_anchors"],
            "certified_tree_order_optical_obstruction": ev_f1["certified_tree_order_optical_obstruction"],
        },
    }

    # F2: independent Probe 3 Shapiro + A13
    ev_f2 = deepcopy(archived)
    ev_f2["shapiro_subtracted_causality"] = indep["F2_shapiro_subtracted_causality"]
    ev_f2["species_threshold_map"] = indep["F2_species_threshold_map"]
    cases["F2"] = {
        "substituted": ["shapiro_subtracted_causality", "species_threshold_map"],
        "verdict": classify(ev_f2),
        "evidence_summary": {
            "shapiro_subtracted_causality": ev_f2["shapiro_subtracted_causality"],
            "species_threshold_map": ev_f2["species_threshold_map"],
        },
    }

    # F3: independent Probe 4 tanh-sinh / Clenshaw-Curtis disk
    ev_f3 = deepcopy(archived)
    ev_f3["disk"] = deepcopy(indep["F3_disk"])
    cases["F3"] = {
        "substituted": ["disk"],
        "verdict": classify(ev_f3),
        "evidence_summary": {
            "disk_energies": ev_f3["disk"]["energies"],
            "disk_both_contours": ev_f3["disk"]["both_contours"],
            "disk_worst_mesh_drift": ev_f3["disk"]["worst_mesh_drift"],
        },
    }

    # F123: simultaneous independent F1 + F2 + F3
    ev_f123 = deepcopy(archived)
    ev_f123["loop"] = deepcopy(indep["F1_loop"])
    ev_f123["certified_tree_order_optical_obstruction"] = False
    ev_f123["shapiro_subtracted_causality"] = indep["F2_shapiro_subtracted_causality"]
    ev_f123["species_threshold_map"] = indep["F2_species_threshold_map"]
    ev_f123["disk"] = deepcopy(indep["F3_disk"])
    cases["F123"] = {
        "substituted": [
            "loop",
            "certified_tree_order_optical_obstruction",
            "shapiro_subtracted_causality",
            "species_threshold_map",
            "disk",
        ],
        "verdict": classify(ev_f123),
        "evidence_summary": {
            "resolved_anchors": ev_f123["loop"]["resolved_anchors"],
            "certified_tree_order_optical_obstruction": ev_f123["certified_tree_order_optical_obstruction"],
            "shapiro_subtracted_causality": ev_f123["shapiro_subtracted_causality"],
            "species_threshold_map": ev_f123["species_threshold_map"],
            "disk_worst_mesh_drift": ev_f123["disk"]["worst_mesh_drift"],
        },
    }

    # Sensitivity counterfactuals documenting boundary behavior of PR #108's gate
    ev_s1 = deepcopy(ev_f123)
    ev_s1["loop"]["resolved_anchors"] = indep["F1_resolved_20352"]
    ev_s2 = deepcopy(ev_f123)
    ev_s2["certified_tree_order_optical_obstruction"] = True
    ev_s3 = deepcopy(ev_f123)
    ev_s3["disk"] = deepcopy(indep["F3_disk_with_1600"])

    sensitivity = {
        "S1_refined_220_of_220_anchors": {
            "description": "Upgrade resolved_anchors from 212 to 220 using 10176/20352-node s=64 refinement",
            "verdict": classify(ev_s1),
        },
        "S2_closed_2body_tree_optical_obstruction": {
            "description": "Set certified_tree_order_optical_obstruction=True under closed 2-body state-space reading of max|Im delta_0|=1.715",
            "verdict": classify(ev_s2),
        },
        "S3_disk_extended_to_S1600": {
            "description": "Pass extended energy list [64, 100, 250, 625, 1600] into PR #108 verdict.py",
            "verdict": classify(ev_s3),
        },
    }

    return {
        "target_verdict_script": "exploratory/wave53_b3_1loop_eikonal_a13/verdict.py",
        "cases": cases,
        "verdict_map": {k: cases[k]["verdict"] for k in ("F0", "F1", "F2", "F3", "F123")},
        "sensitivity_cases": sensitivity,
    }


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    out = run()
    (RESULTS / "counterfactuals.json").write_text(
        json.dumps(out, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(out["verdict_map"], indent=2))


if __name__ == "__main__":
    main()
