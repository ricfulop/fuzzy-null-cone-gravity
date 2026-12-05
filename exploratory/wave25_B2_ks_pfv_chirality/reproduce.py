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
import hashlib
import json
from fractions import Fraction
from pathlib import Path
from typing import Any

from chiral_quiver import (
    build_b1_intake_quiver_catalog,
    evaluate_polytope_pfv_against_quivers,
    normalize_surface_type,
)
from lean_verify import verify_lean
from make_figures import make_pfv_and_mukai_figure
from pfv_engine import contract_cubic, run_published_controls, search_pfv_bounded
from stage1_run import run_stage1
from stage2_run import run_stage2
from toric_mirror import ReflexivePair, build_mirror_period_geometry, check_moritz_trilayer
from verdict import quiver_row_grade

ROOT = Path(__file__).resolve().parent


def canonical_ks_vertex_hash_id(
    h11: int, h21: int, dual_vertices_m: list[list[int]] | list[tuple[int, ...]]
) -> str:
    """Compute B2's canonical vertex-hash ID matching ks_fetch.py (closes @voxel #710 join)."""
    verts = sorted(tuple(int(x) for x in v) for v in dual_vertices_m)
    digest = hashlib.sha256(repr(verts).encode("utf-8")).hexdigest()[:12]
    return f"ks_h{int(h11)}_{int(h21)}_{digest}"


def classify_b1_lcs_pfv_scope(
    orientifold_status: str,
    h11_minus: int,
    h21_plus: int,
    trilayer_count: int,
) -> str:
    """Classify LCS PFV admissibility under Moritz (2305.06363 Sec. 4.8 Eq. 4.65)."""
    if (
        orientifold_status == "CERTIFIED_H3_MINUS"
        and h11_minus == 0
        and h21_plus == 0
        and trilayer_count >= 1
    ):
        return "CERTIFIED_H3_MINUS_LCS_TRILAYER"
    if h11_minus == 0 and (h21_plus > 0 or trilayer_count == 0):
        return "NON_LCS_SIGN_FLIP_BENCHMARK_ONLY"
    return "CONDITIONAL_REQUIRES_SUBLATTICE_AND_LCS_CHECK"


def run_b1_handoff(handoff_path: Path, out_path: Path | None = None) -> Path:
    """Evaluate B1 certified orientifold geometry records with exact PFV + quiver screen."""
    gate = json.loads((ROOT / "design_gate.json").read_text(encoding="utf-8"))
    req_fields = set(gate["b1_b2_handoff_schema"]["required_fields"])
    boxes = gate["stage1_pfv_engine"]["search_box_by_h21"]

    payload = json.loads(handoff_path.read_text(encoding="utf-8"))
    candidates = payload.get("candidates", payload if isinstance(payload, list) else [])
    quiver_catalog = build_b1_intake_quiver_catalog()

    results = []
    for cand in candidates:
        missing = sorted(req_fields - set(cand.keys()))
        if missing:
            raise ValueError(f"B1 candidate {cand.get('id')} missing fields: {missing}")
        h11 = int(cand["h11"])
        h21 = int(cand["h21"])
        if str(h21) not in boxes:
            continue
        verts_m = [tuple(int(x) for x in v) for v in cand["dual_vertices_M"]]
        pair = ReflexivePair(verts_m)
        trilayer_hits = check_moritz_trilayer(pair)
        gravity_intake = cand.get("short_range_gravity_intake", {"model": "unmatched"})
        if gravity_intake == {"model": "unmatched"}:
            gravity_intake = {"model": "unmatched"}
        poly_id = cand.get("polytope_id", cand["id"])
        b2_vid = canonical_ks_vertex_hash_id(h11, h21, pair.verts_M)
        h11_minus = int(cand["h11_minus"])
        h21_plus = int(cand["h21_plus"])
        h21_minus = int(cand["h21_minus"])
        source_s_type = str(cand["S_type"])
        marked_s_type = normalize_surface_type(source_s_type)
        o7_hits_s = bool(cand["o7_hits_S"])
        moritz_lcs_ok: bool | None = (len(trilayer_hits) > 0) if h11_minus == 0 else None
        lcs_scope = classify_b1_lcs_pfv_scope(
            str(cand["orientifold_flux_lattice_status"]),
            h11_minus,
            h21_plus,
            len(trilayer_hits),
        )
        link4_slots = {
            "thermal_axiverse_delta_neff": "OPEN_no_reheating_or_light_mode_census",
            "axiverse_fa_and_superradiance": "OPEN_no_stabilized_tau_a_or_Lambda_UV",
            "proton_decay_C4": "OPEN_local_GUT_unbroken",
            "short_range_gravity": "OPEN_no_stabilized_KK_scale",
        }
        rec_orient = cand.get("recommended_orientifold") or {}
        b1_mark_key = {
            "polytope_id": poly_id,
            "b2_vertex_hash_id": b2_vid,
            "primal_fan_sha256": cand.get("primal_fan_sha256"),
            "target_ray": cand.get("target_ray"),
            "parity_t": rec_orient.get("parity_t"),
            "S_type": marked_s_type,
            "source_S_type": source_s_type,
            "o7_hits_S": o7_hits_s,
        }
        b1_mark_provenance = {
            "primal_fan_sha256": cand.get("primal_fan_sha256"),
            "target_ray": cand.get("target_ray"),
            "parity_t": rec_orient.get("parity_t"),
            "S_type": marked_s_type,
            "source_S_type": source_s_type,
            "o7_hits_S": o7_hits_s,
            "o3_count": int(cand["o3_count"]),
            "sum_chi_o7": int(cand["sum_chi_o7"]),
            "e3_condenser_count": cand.get("e3_condenser_count"),
            "so8_condenser_count": cand.get("so8_condenser_count"),
            "all_g3_orientifolds_count": cand.get("all_g3_orientifolds_count"),
        }
        if "o3_on_S" in cand:
            b1_mark_provenance["o3_on_S"] = cand["o3_on_S"]
        geom = build_mirror_period_geometry(pair, allow_simplicial_trilayer=True)
        if geom is None or not geom["monodromy_Sp_Z_all_pass"]:
            results.append(
                {
                    "id": cand["id"],
                    "polytope_id": poly_id,
                    "b2_vertex_hash_id": b2_vid,
                    "h11": h11,
                    "h21": h21,
                    "h11_minus": h11_minus,
                    "h21_plus": h21_plus,
                    "h21_minus": h21_minus,
                    "S_type": marked_s_type,
                    "source_S_type": source_s_type,
                    "o7_hits_S": o7_hits_s,
                    "b1_mark_key": b1_mark_key,
                    "b1_mark_provenance": b1_mark_provenance,
                    "short_range_gravity_intake": gravity_intake,
                    "link4_readiness_slots": link4_slots,
                    "moritz_trilayer_hits": trilayer_hits,
                    "moritz_eq465_lcs_compatible": moritz_lcs_ok,
                    "lcs_pfv_scope": lcs_scope,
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
            "h11": h11,
            "h21": h21,
            "h11_minus": h11_minus,
            "S_type": marked_s_type,
            "o7_hits_S": o7_hits_s,
            "b1_mark_key": b1_mark_key,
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
        all_stored = pfv.get("all_stored_by_lowest_Q", pfv["top_by_lowest_Q"])
        all_with_n = (
            [{**row, "N_matrix": contract_cubic(geom["cubic"], row["M"])} for row in all_stored]
            if lcs_scope == "CERTIFIED_H3_MINUS_LCS_TRILAYER"
            else []
        )
        all_even_rows = [
            row
            for row in all_stored
            if all(x % 2 == 0 for x in row["M"]) and all(x % 2 == 0 for x in row["K_pub"])
        ]
        results.append(
            {
                "id": cand["id"],
                "polytope_id": poly_id,
                "b2_vertex_hash_id": b2_vid,
                "h11": h11,
                "h21": h21,
                "h11_minus": h11_minus,
                "h21_plus": h21_plus,
                "h21_minus": h21_minus,
                "L_budget": str(l_bud),
                "orientifold_flux_lattice_status": cand["orientifold_flux_lattice_status"],
                "moritz_eq465_lcs_compatible": moritz_lcs_ok,
                "lcs_pfv_scope": lcs_scope,
                "S_type": marked_s_type,
                "source_S_type": source_s_type,
                "o7_hits_S": o7_hits_s,
                "neutral_condenser_rank": cand["neutral_condenser_rank"],
                "b1_mark_key": b1_mark_key,
                "b1_mark_provenance": b1_mark_provenance,
                "short_range_gravity_intake": gravity_intake,
                "link4_readiness_slots": link4_slots,
                "moritz_trilayer_hits": trilayer_hits,
                "mirror_smooth_unimodular": geom["smooth_unimodular"],
                "mirror_basis_method": geom["basis_method"],
                "mirror_lattice_index": geom["mirror_lattice_index"],
                "mirror_torsion_free": geom["mirror_torsion_free"],
                "certified_pfv_count": pfv["certified_pfv_count"],
                "min_Q_PFV": pfv["min_Q_PFV"],
                "all_even_pfv_count": len(all_even_rows),
                "all_even_min_Q_PFV": all_even_rows[0]["Q_PFV"] if all_even_rows else None,
                "top_pfv_by_lowest_Q": top_with_n,
                "all_certified_pfv_witnesses": all_with_n,
                "quiver_rows": q_rows,
            }
        )

    dest = out_path if out_path is not None else (ROOT / "b1_handoff_evaluated.json")
    source_sha = hashlib.sha256(handoff_path.read_bytes()).hexdigest()
    cert_lcs_hits = [
        r
        for r in results
        if r.get("lcs_pfv_scope") == "CERTIFIED_H3_MINUS_LCS_TRILAYER"
        and int(r.get("certified_pfv_count") or 0) > 0
    ]
    exported_witness_appearances = sum(len(r.get("all_certified_pfv_witnesses") or []) for r in cert_lcs_hits)
    distinct_flux_tuples = {
        (r["b2_vertex_hash_id"], tuple(w["M"]), tuple(w["K_std"]))
        for r in cert_lcs_hits
        for w in (r.get("all_certified_pfv_witnesses") or [])
    }
    dest.write_text(
        json.dumps(
            {
                "schema_version": "wave25_B2_b1_handoff_evaluated_v1",
                "source_handoff": str(handoff_path),
                "source_handoff_sha256": source_sha,
                "evaluated_count": len(results),
                "certified_h3_minus_lcs_trilayer_with_pfv_count": len(cert_lcs_hits),
                "exported_certified_pfv_witness_rows_count": exported_witness_appearances,
                "distinct_certified_pfv_flux_tuples_count": len(distinct_flux_tuples),
                "certified_h3_minus_lcs_trilayer_ids": [
                    {
                        "polytope_id": r["polytope_id"],
                        "b2_vertex_hash_id": r["b2_vertex_hash_id"],
                        "b1_mark_key": r["b1_mark_key"],
                        "L_budget": r["L_budget"],
                        "certified_pfv_count": r["certified_pfv_count"],
                        "min_Q_PFV": r["min_Q_PFV"],
                        "mirror_lattice_index": r["mirror_lattice_index"],
                    }
                    for r in cert_lcs_hits
                ],
                "results": results,
            },
            indent=2,
            allow_nan=False,
        )
        + "\n",
        encoding="utf-8",
    )
    return dest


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
