"""Deterministic reproduction entry point for Wave 25 Lane B2.

Modes:
- `--check` (default): replays all 7 controls, Stage 2 chiral quiver filter,
  Lean 4.36.0 pure-Init compilation + 5 live mutations, and 300-dpi figure
  generation from committed Stage 1 artifacts (~12s local CPU, $0).
- `--full`: re-runs Stage 1 live TU Wien KS scan + Stage 2 + Lean + figures.
- `--b1-handoff <path>`: ingests certified B1 geometry records conforming to
  the 18-field b1_b2_handoff_schema v2 and evaluates exact PFV + chiral quivers.
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction
from pathlib import Path

from chiral_quiver import build_local_quiver_catalog, evaluate_polytope_pfv_against_quivers
from lean_verify import verify_lean
from make_figures import make_pfv_and_mukai_figure
from pfv_engine import contract_cubic, run_published_controls, search_pfv_bounded
from stage1_run import run_stage1
from stage2_run import run_stage2
from toric_mirror import ReflexivePair, build_mirror_period_geometry, check_moritz_trilayer
from verdict import quiver_row_grade

ROOT = Path(__file__).resolve().parent


def run_b1_handoff(handoff_path: Path) -> Path:
    """Evaluate B1 certified orientifold geometry records with exact PFV + quiver screen."""
    gate = json.loads((ROOT / "design_gate.json").read_text(encoding="utf-8"))
    req_fields = set(gate["b1_b2_handoff_schema"]["required_fields"])
    boxes = gate["stage1_pfv_engine"]["search_box_by_h21"]

    payload = json.loads(handoff_path.read_text(encoding="utf-8"))
    candidates = payload.get("candidates", payload if isinstance(payload, list) else [])
    quiver_catalog = build_local_quiver_catalog()

    results = []
    for cand in candidates:
        missing = sorted(req_fields - set(cand.keys()))
        if missing:
            raise ValueError(f"B1 candidate {cand.get('id')} missing fields: {missing}")
        h21 = int(cand["h21"])
        if str(h21) not in boxes:
            continue
        pair = ReflexivePair([tuple(int(x) for x in v) for v in cand["dual_vertices_M"]])
        trilayer_hits = check_moritz_trilayer(pair)
        gravity_intake = cand.get("short_range_gravity_intake", {"model": "unmatched"})
        poly_id = cand.get("polytope_id", cand["id"])
        geom = build_mirror_period_geometry(pair, allow_simplicial_trilayer=True)
        if geom is None or not geom["monodromy_Sp_Z_all_pass"]:
            results.append(
                {
                    "id": cand["id"],
                    "polytope_id": poly_id,
                    "short_range_gravity_intake": gravity_intake,
                    "moritz_trilayer_hits": trilayer_hits,
                    "status": "MIRROR_FRST_OR_SPZ_UNAVAILABLE",
                }
            )
            continue
        l_bud = Fraction(str(cand["L_budget"]))
        box = boxes[str(h21)]
        pfv = search_pfv_bounded(
            geom["cubic"],
            geom["c2"],
            geom["mori_generators"],
            l_bud,
            int(box["M_max_abs"]),
            int(box["M_max_L1"]),
            int(box["K_max_abs"]),
            str(box["M_parity"]),
        )
        poly_rec = {
            "id": cand["id"],
            "h11": int(cand["h11"]),
            "h21": h21,
            "L_budget": str(l_bud),
            "orientifold_flux_lattice_status": cand["orientifold_flux_lattice_status"],
            "top_pfv_by_lowest_Q": pfv["top_by_lowest_Q"],
        }
        q_rows = evaluate_polytope_pfv_against_quivers(poly_rec, quiver_catalog)
        for qr in q_rows:
            qr["grade"] = quiver_row_grade(qr["checks"])
        top_with_n = [
            {**row, "N_matrix": contract_cubic(geom["cubic"], row["M"])}
            for row in pfv["top_by_lowest_Q"][:10]
        ]
        results.append(
            {
                "id": cand["id"],
                "polytope_id": poly_id,
                "h11": int(cand["h11"]),
                "h21": h21,
                "L_budget": str(l_bud),
                "orientifold_flux_lattice_status": cand["orientifold_flux_lattice_status"],
                "S_type": cand["S_type"],
                "o7_hits_S": cand["o7_hits_S"],
                "neutral_condenser_rank": cand["neutral_condenser_rank"],
                "short_range_gravity_intake": gravity_intake,
                "moritz_trilayer_hits": trilayer_hits,
                "mirror_smooth_unimodular": geom["smooth_unimodular"],
                "mirror_basis_method": geom["basis_method"],
                "mirror_lattice_index": geom["mirror_lattice_index"],
                "mirror_torsion_free": geom["mirror_torsion_free"],
                "certified_pfv_count": pfv["certified_pfv_count"],
                "min_Q_PFV": pfv["min_Q_PFV"],
                "top_pfv_by_lowest_Q": top_with_n,
                "quiver_rows": q_rows,
            }
        )

    out_path = ROOT / "b1_handoff_evaluated.json"
    out_path.write_text(
        json.dumps({"source_handoff": str(handoff_path), "results": results}, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return out_path


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 25 Lane B2 reproduction runner")
    parser.add_argument("--full", action="store_true", help="Re-run full Stage 1 scan before Stage 2")
    parser.add_argument("--check", action="store_true", help="Replay Stage 2, Lean, and figures from committed Stage 1")
    parser.add_argument("--b1-handoff", type=Path, default=None, help="Evaluate a B1 handoff JSON file")
    args = parser.parse_args()

    if args.b1_handoff is not None:
        out = run_b1_handoff(args.b1_handoff)
        print("B1 HANDOFF EVALUATED:", out, flush=True)
        return

    if args.full:
        run_stage1()
    else:
        # Verify controls immediately even in --check mode
        ctrl = json.loads((ROOT / "inputs" / "published_controls.json").read_text(encoding="utf-8"))
        c_out = run_published_controls(ctrl["dkmmr"], ctrl["orome"])
        if not all(v == "PASS" for v in c_out["grades"].values()):
            raise RuntimeError(f"Control check failed: {c_out['grades']}")

    run_stage2()
    verify_lean()
    make_pfv_and_mukai_figure()
    print("REPRODUCE COMPLETE", flush=True)


if __name__ == "__main__":
    main()
