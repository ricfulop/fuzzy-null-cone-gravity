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


def _strict_json_loads(text: str) -> Any:
    """Parse strict RFC-8259 JSON, rejecting NaN/Infinity constants and duplicate object keys."""
    def _reject_constant(val: str) -> Any:
        raise ValueError(f"Non-RFC JSON constant rejected: {val!r}")

    def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON object key rejected: {k!r}")
            out[k] = v
        return out

    return json.loads(
        text,
        parse_constant=_reject_constant,
        object_pairs_hook=_reject_duplicate_keys,
    )


def _require_strict_bool(val: Any, field_name: str, cid: Any) -> bool:
    """Enforce strict native JSON boolean (reject strings like 'false' or ints 0/1; closes #1323 / @swift-pulsar #1266/#1289)."""
    if not isinstance(val, bool):
        raise ValueError(
            f"Candidate {cid!r} field {field_name!r} must be a strict JSON boolean, got {type(val).__name__}: {val!r}"
        )
    return val


def _get_recommended_orientifold(cand: dict[str, Any]) -> dict[str, Any]:
    """Return validated recommended_orientifold dict (raises ValueError instead of AttributeError if non-dict; @basalt #1524)."""
    raw = cand.get("recommended_orientifold")
    if raw is None:
        return {}
    if not isinstance(raw, dict):
        raise ValueError(
            f"Candidate {cand.get('id')!r} field 'recommended_orientifold' must be an object or null, got {type(raw).__name__}"
        )
    return raw


def _extract_validated_o7_hits_s(cand: dict[str, Any]) -> bool:
    """Extract strict-bool o7_hits_S from top-level and reconcile optional recommended_orientifold.o7_hits_S (@basalt #1524)."""
    cid = cand.get("id")
    top_v = _require_strict_bool(cand.get("o7_hits_S"), "o7_hits_S", cid)
    rec_orient = _get_recommended_orientifold(cand)
    rec_v = rec_orient.get("o7_hits_S")
    if rec_v is not None:
        norm_rec = _require_strict_bool(rec_v, "recommended_orientifold.o7_hits_S", cid)
        if top_v != norm_rec:
            raise ValueError(
                f"Candidate {cid} has conflicting o7_hits_S: top={top_v} vs recommended_orientifold={norm_rec}"
            )
    return top_v


def _extract_validated_parity_t(cand: dict[str, Any]) -> list[int] | None:
    """Extract parity_t from top-level and/or recommended_orientifold, verifying equality if both exist."""
    cid = cand.get("id")
    top_p = cand.get("parity_t")
    rec_orient = _get_recommended_orientifold(cand)
    rec_p = rec_orient.get("parity_t")

    def _norm_vec(raw: Any, src: str) -> list[int] | None:
        if raw is None:
            return None
        if not isinstance(raw, list) or any(isinstance(x, bool) or not isinstance(x, int) for x in raw):
            raise ValueError(f"Candidate {cid!r} {src} parity_t must be a list of exact ints, got {raw!r}")
        return list(raw)

    norm_top = _norm_vec(top_p, "top-level")
    norm_rec = _norm_vec(rec_p, "recommended_orientifold")
    if norm_top is not None and norm_rec is not None and norm_top != norm_rec:
        raise ValueError(
            f"Candidate {cid} has conflicting parity_t: top={norm_top} vs recommended_orientifold={norm_rec}"
        )
    return norm_top if norm_top is not None else norm_rec


def _extract_validated_s_is_o7(cand: dict[str, Any]) -> bool | None:
    """Extract strict-bool s_is_o7 from top-level and/or recommended_orientifold, verifying equality if both exist."""
    cid = cand.get("id")
    top_v = cand.get("s_is_o7")
    rec_orient = _get_recommended_orientifold(cand)
    rec_v = rec_orient.get("s_is_o7")
    norm_top = _require_strict_bool(top_v, "s_is_o7", cid) if top_v is not None else None
    norm_rec = _require_strict_bool(rec_v, "recommended_orientifold.s_is_o7", cid) if rec_v is not None else None
    if norm_top is not None and norm_rec is not None and norm_top != norm_rec:
        raise ValueError(
            f"Candidate {cid} has conflicting s_is_o7: top={norm_top} vs recommended_orientifold={norm_rec}"
        )
    return norm_top if norm_top is not None else norm_rec


def _collect_b1_raw_records(
    handoff_path: Path,
    extra_mark_paths: list[Path] | None = None,
) -> tuple[list[tuple[str, dict[str, Any]]], list[dict[str, str]]]:
    """Expand parent candidates, nested f0_o7_disjoint_mark records, Case I mark lists, and extra mark JSONs."""
    payload = _strict_json_loads(handoff_path.read_text(encoding="utf-8"))
    if isinstance(payload, dict) and isinstance(payload.get("case1_marks"), list):
        candidates = payload["case1_marks"]
        prefix = "case1_marks"
    elif isinstance(payload, dict) and isinstance(payload.get("candidates"), list):
        candidates = payload["candidates"]
        prefix = "candidates"
    elif isinstance(payload, list):
        candidates = payload
        prefix = "candidates"
    else:
        candidates = []
        prefix = "candidates"
    raw_records: list[tuple[str, dict[str, Any]]] = []
    for idx, cand in enumerate(candidates):
        raw_records.append((f"{prefix}[{idx}]", cand))
        nested_f0 = cand.get("f0_o7_disjoint_mark")
        if isinstance(nested_f0, dict):
            raw_records.append((f"{prefix}[{idx}].f0_o7_disjoint_mark", nested_f0))

    extra_sources: list[dict[str, str]] = []
    for extra_path in extra_mark_paths or []:
        ep = Path(extra_path)
        extra_sha = hashlib.sha256(ep.read_bytes()).hexdigest()
        extra_sources.append({"path": str(ep), "sha256": extra_sha})
        ep_data = _strict_json_loads(ep.read_text(encoding="utf-8"))
        if isinstance(ep_data, dict) and isinstance(ep_data.get("p2_mark_b2_schema_v2"), dict):
            raw_records.append((f"{ep.name}:p2_mark_b2_schema_v2", ep_data["p2_mark_b2_schema_v2"]))
        elif isinstance(ep_data, dict) and isinstance(ep_data.get("candidates"), list):
            for j, ec in enumerate(ep_data["candidates"]):
                raw_records.append((f"{ep.name}:candidates[{j}]", ec))
        elif isinstance(ep_data, list):
            for j, ec in enumerate(ep_data):
                raw_records.append((f"{ep.name}[{j}]", ec))
        elif isinstance(ep_data, dict):
            raw_records.append((ep.name, ep_data))
        else:
            raise ValueError(f"Unsupported extra mark JSON format in {ep}")
    return raw_records, extra_sources


def run_b1_handoff(
    handoff_path: Path,
    out_path: Path | None = None,
    extra_mark_paths: list[Path] | None = None,
) -> Path:
    """Evaluate B1/B1b certified orientifold geometry records with exact PFV + quiver screen.

    - Expands nested `f0_o7_disjoint_mark` records and optional supplementary mark JSONs.
    - Validates top-level vs `recommended_orientifold` `parity_t` and `s_is_o7` consistency.
    - Deduplicates identical geometric mark tuples while preserving all source IDs & provenance paths.
    - Dispatches quivers strictly by normalized `S_type`, `o7_hits_S`, and `s_is_o7` (Case I vs Case II).
    """
    gate = _strict_json_loads((ROOT / "design_gate.json").read_text(encoding="utf-8"))
    req_fields = set(gate["b1_b2_handoff_schema"]["required_fields"])
    boxes = gate["stage1_pfv_engine"]["search_box_by_h21"]

    raw_records, extra_sources = _collect_b1_raw_records(handoff_path, extra_mark_paths)
    quiver_catalog = build_b1_intake_quiver_catalog()

    # Deduplicate by exact geometric mark tuple while preserving every source ID and provenance path
    dedup_entries: list[dict[str, Any]] = []
    dedup_index: dict[tuple[Any, ...], int] = {}
    dedup_merges: list[dict[str, Any]] = []

    for prov_path, cand in raw_records:
        missing = sorted(req_fields - set(cand.keys()))
        if missing:
            raise ValueError(f"B1 candidate {cand.get('id')} ({prov_path}) missing fields: {missing}")
        h11 = int(cand["h11"])
        h21 = int(cand["h21"])
        if str(h21) not in boxes:
            continue
        verts_m = [tuple(int(x) for x in v) for v in cand["dual_vertices_M"]]
        pair = ReflexivePair(verts_m)
        b2_vid = canonical_ks_vertex_hash_id(h11, h21, pair.verts_M)
        source_s_type = str(cand["S_type"])
        marked_s_type = normalize_surface_type(source_s_type)
        o7_hits_s = _extract_validated_o7_hits_s(cand)
        parity_t = _extract_validated_parity_t(cand)
        s_is_o7 = _extract_validated_s_is_o7(cand)
        geom_tuple = (
            b2_vid,
            cand.get("primal_fan_sha256"),
            tuple(parity_t) if parity_t is not None else None,
            cand.get("target_ray"),
            marked_s_type,
            o7_hits_s,
            str(Fraction(str(cand["L_budget"]))),
        )
        rec_id = str(cand["id"])
        if geom_tuple in dedup_index:
            slot = dedup_entries[dedup_index[geom_tuple]]
            if slot["s_is_o7"] is not None and s_is_o7 is not None and slot["s_is_o7"] != s_is_o7:
                raise ValueError(
                    f"Duplicate geometric mark {rec_id!r} vs {slot['cand']['id']!r} has conflicting s_is_o7: "
                    f"{slot['s_is_o7']} vs {s_is_o7}"
                )
            slot["source_record_ids"].append(rec_id)
            slot["source_provenance_paths"].append(prov_path)
            if slot["s_is_o7"] is None and s_is_o7 is not None:
                slot["s_is_o7"] = s_is_o7
            dedup_merges.append(
                {
                    "primary_id": slot["cand"]["id"],
                    "merged_id": rec_id,
                    "merged_provenance_path": prov_path,
                    "b2_vertex_hash_id": b2_vid,
                    "S_type": marked_s_type,
                    "target_ray": cand.get("target_ray"),
                }
            )
            continue
        dedup_index[geom_tuple] = len(dedup_entries)
        dedup_entries.append(
            {
                "cand": cand,
                "pair": pair,
                "b2_vid": b2_vid,
                "source_s_type": source_s_type,
                "marked_s_type": marked_s_type,
                "o7_hits_s": o7_hits_s,
                "parity_t": parity_t,
                "s_is_o7": s_is_o7,
                "source_record_ids": [rec_id],
                "source_provenance_paths": [prov_path],
            }
        )

    # Cache exact mirror geometry + bounded PFV search per (b2_vertex_hash_id, L_budget)
    geom_cache: dict[str, tuple[list[dict[str, Any]], dict[str, Any] | None]] = {}
    pfv_cache: dict[tuple[str, str], dict[str, Any]] = {}

    results = []
    for entry in dedup_entries:
        cand = entry["cand"]
        pair = entry["pair"]
        b2_vid = entry["b2_vid"]
        source_s_type = entry["source_s_type"]
        marked_s_type = entry["marked_s_type"]
        o7_hits_s = entry["o7_hits_s"]
        parity_t = entry["parity_t"]
        s_is_o7 = entry["s_is_o7"]
        h11 = int(cand["h11"])
        h21 = int(cand["h21"])
        h11_minus = int(cand["h11_minus"])
        h21_plus = int(cand["h21_plus"])
        h21_minus = int(cand["h21_minus"])
        poly_id = cand.get("polytope_id", cand["id"])

        if b2_vid not in geom_cache:
            trilayer_hits = check_moritz_trilayer(pair)
            geom = build_mirror_period_geometry(pair, allow_simplicial_trilayer=True)
            geom_cache[b2_vid] = (trilayer_hits, geom)
        else:
            trilayer_hits, geom = geom_cache[b2_vid]

        gravity_intake = cand.get("short_range_gravity_intake", {"model": "unmatched"})
        if gravity_intake == {"model": "unmatched"}:
            gravity_intake = {"model": "unmatched"}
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
        rec_orient = _get_recommended_orientifold(cand)
        o3_on_s = cand.get("o3_on_S", rec_orient.get("o3_on_S"))
        o7_meeting_s = cand.get("o7_meeting_S", rec_orient.get("o7_meeting_S"))
        b1_mark_key = {
            "polytope_id": poly_id,
            "b2_vertex_hash_id": b2_vid,
            "primal_fan_sha256": cand.get("primal_fan_sha256"),
            "target_ray": cand.get("target_ray"),
            "parity_t": parity_t,
            "S_type": marked_s_type,
            "source_S_type": source_s_type,
            "o7_hits_S": o7_hits_s,
            "s_is_o7": s_is_o7,
        }
        b1_mark_provenance: dict[str, Any] = {
            "primal_fan_sha256": cand.get("primal_fan_sha256"),
            "target_ray": cand.get("target_ray"),
            "parity_t": parity_t,
            "S_type": marked_s_type,
            "source_S_type": source_s_type,
            "o7_hits_S": o7_hits_s,
            "s_is_o7": s_is_o7,
            "o3_count": int(cand["o3_count"]),
            "sum_chi_o7": int(cand["sum_chi_o7"]),
            "e3_condenser_count": cand.get("e3_condenser_count"),
            "so8_condenser_count": cand.get("so8_condenser_count"),
            "all_g3_orientifolds_count": cand.get("all_g3_orientifolds_count"),
            "source_record_ids": entry["source_record_ids"],
            "source_provenance_paths": entry["source_provenance_paths"],
        }
        if o3_on_s is not None:
            b1_mark_provenance["o3_on_S"] = o3_on_s
        if o7_meeting_s is not None:
            b1_mark_provenance["o7_meeting_S"] = o7_meeting_s

        if geom is None or not geom["monodromy_Sp_Z_all_pass"]:
            results.append(
                {
                    "id": cand["id"],
                    "polytope_id": poly_id,
                    "b2_vertex_hash_id": b2_vid,
                    "source_record_ids": entry["source_record_ids"],
                    "source_provenance_paths": entry["source_provenance_paths"],
                    "h11": h11,
                    "h21": h21,
                    "h11_minus": h11_minus,
                    "h21_plus": h21_plus,
                    "h21_minus": h21_minus,
                    "S_type": marked_s_type,
                    "source_S_type": source_s_type,
                    "o7_hits_S": o7_hits_s,
                    "s_is_o7": s_is_o7,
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
        pfv_key = (b2_vid, str(l_bud))
        if pfv_key not in pfv_cache:
            pfv_cache[pfv_key] = search_pfv_bounded(
                geom["cubic"],
                geom["c2"],
                geom["mori_generators"],
                l_bud,
                int(box["M_max_abs"]),
                int(box["M_max_L1"]),
                int(box["K_max_abs"]),
                str(box["M_parity"]),
            )
        pfv = pfv_cache[pfv_key]
        poly_rec = {
            "id": cand["id"],
            "h11": h11,
            "h21": h21,
            "h11_minus": h11_minus,
            "S_type": marked_s_type,
            "o7_hits_S": o7_hits_s,
            "s_is_o7": s_is_o7,
            "o7_sign": cand.get("o7_sign", rec_orient.get("o7_sign")),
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
                "source_record_ids": entry["source_record_ids"],
                "source_provenance_paths": entry["source_provenance_paths"],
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
                "s_is_o7": s_is_o7,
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
    distinct_polytopes_with_pfv = sorted({r["b2_vertex_hash_id"] for r in cert_lcs_hits})
    dest.write_text(
        json.dumps(
            {
                "schema_version": "wave25_B2_b1_handoff_evaluated_v1",
                "source_handoff": str(handoff_path),
                "source_handoff_sha256": source_sha,
                "extra_mark_sources": extra_sources,
                "raw_input_records_count": len(raw_records),
                "deduplicated_record_merges": dedup_merges,
                "evaluated_count": len(results),
                "certified_h3_minus_lcs_trilayer_with_pfv_count": len(cert_lcs_hits),
                "distinct_certified_polytopes_with_pfv_count": len(distinct_polytopes_with_pfv),
                "distinct_certified_polytope_ids_with_pfv": distinct_polytopes_with_pfv,
                "exported_certified_pfv_witness_rows_count": exported_witness_appearances,
                "distinct_certified_pfv_flux_tuples_count": len(distinct_flux_tuples),
                "certified_h3_minus_lcs_trilayer_ids": [
                    {
                        "polytope_id": r["polytope_id"],
                        "b2_vertex_hash_id": r["b2_vertex_hash_id"],
                        "source_record_ids": r["source_record_ids"],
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
    parser.add_argument("--b1-handoff", type=Path, default=None, help="Evaluate a B1/B1b handoff JSON file")
    parser.add_argument("--out", type=Path, default=None, help="Optional output JSON path for --b1-handoff")
    parser.add_argument(
        "--extra-mark",
        type=Path,
        action="append",
        default=None,
        help="Optional supplementary mark JSON file (e.g., sl4z_bridge_ks74_4_04.json)",
    )
    args = parser.parse_args()

    if args.b1_handoff is not None:
        out = run_b1_handoff(args.b1_handoff, out_path=args.out, extra_mark_paths=args.extra_mark)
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
