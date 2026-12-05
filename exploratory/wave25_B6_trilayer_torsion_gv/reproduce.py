"""Verify and deterministically check Wave 25 B6 outputs without mutating tracked experiment 43c40da."""

from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import sys
from fractions import Fraction

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(HERE / "lean") not in sys.path:
    sys.path.insert(0, str(HERE / "lean"))

from lean_verify import verify_lean  # noqa: E402
from toric_snf import build_trilayer_mirror_geometry, enumerate_effective_mori_curves  # noqa: E402
import run_b6  # noqa: E402
from verdict import compute_verdict  # noqa: E402


def _strict_load(path: pathlib.Path) -> dict:
    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)),
    )


def verify_committed_outputs() -> dict:
    gate = _strict_load(HERE / "design_gate.json")
    res = _strict_load(HERE / "results" / "b6_results.json")
    lean_doc = _strict_load(HERE / "results" / "lean_status.json")
    handoff = _strict_load(HERE / "wave25_b6_handoff.json")

    assert hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest() == handoff["design_gate_sha256"]
    for key, rel in (
        ("b6_results_json", "results/b6_results.json"),
        ("lean_status_json", "results/lean_status.json"),
        ("figure_png", "figures/b6_trilayer_torsion_racetrack.png"),
        ("figure_pdf", "figures/b6_trilayer_torsion_racetrack.pdf"),
    ):
        assert hashlib.sha256((HERE / rel).read_bytes()).hexdigest() == handoff["pinned_outputs_sha256"][key]

    assert lean_doc["pass"] is True
    fresh_lean = verify_lean(None)
    assert fresh_lean["pass"] is True
    assert fresh_lean["theorems"] == lean_doc["theorems"]
    assert fresh_lean["mutants_killed"] == lean_doc["mutants_killed"] == 5

    b1 = _strict_load(HERE / gate["pinned_inputs"]["b1_to_b2_handoff_json"]["path"])
    b2 = _strict_load(HERE / gate["pinned_inputs"]["b1_handoff_evaluated_json"]["path"])
    b1_by_id = {c["polytope_id"]: c for c in b1["candidates"]}
    b2_by_id = {r["polytope_id"]: r for r in b2["results"]}
    ratio_scan = [float(x) for x in gate["parameters"]["gv_prefactor_ratio_scan"]]
    max_deg = int(gate["parameters"]["mori_combination_max_degree"])
    weak_gs = float(gate["parameters"]["weak_coupling_gs_max"])
    small_w0 = float(gate["parameters"]["small_w0_benchmark_threshold"])

    recomputed = []
    for targ in gate["targets"]:
        pid = targ["polytope_id"]
        ws = b2_by_id[pid]["all_certified_pfv_witnesses"]
        p_samples = [[Fraction(x) for x in w["p"]] for w in ws]
        geom = build_trilayer_mirror_geometry(b1_by_id[pid]["dual_vertices_M"], require_positive_p_samples=p_samples)
        eff = enumerate_effective_mori_curves(geom["mori_generators"], max_deg=max_deg)
        for idx, w in enumerate(ws):
            recomputed.append(run_b6.evaluate_pfv_racetrack(pid, idx, w, geom, eff, ratio_scan, weak_gs, small_w0))

    assert recomputed == res["witness_records"]
    assert handoff["headline"] == res["summary_counts"]
    v = compute_verdict(
        {
            "lean_pass": fresh_lean["pass"],
            "pins_ok": True,
            "total_pfvs_evaluated": len(recomputed),
            "active_racetrack_count": sum(1 for r in recomputed if r["has_active_racetrack_hierarchy"]),
            "all_even_active_racetrack_count": sum(1 for r in recomputed if r["all_even_both"] and r["has_active_racetrack_hierarchy"]),
            "weak_gs_racetrack_count": sum(1 for r in recomputed if r["all_even_both"] and r["passes_weak_gs_and_small_w0"]),
        }
    )
    assert v["overall_verdict"] == handoff["overall_verdict"] == res["overall_verdict"] == "B6-CONDITIONAL-TORSION-HOLD"
    return {"check": "PASS", "overall_verdict": v["overall_verdict"], "records": len(recomputed)}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    _ = parser.parse_args(argv)
    out = verify_committed_outputs()
    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
