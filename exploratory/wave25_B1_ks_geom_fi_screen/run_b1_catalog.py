"""Main tracked compute runner for Wave 25 Lane B1 (v2).

Executes all five frozen gates in strict order:
  G0: Pure-Init Lean 4.36.0 formalization (18 theorems + 6 live mutations).
  G1: Audited X24G calibration controls (orome_AdS, aule_AdS, D1_main, D3).
  G2: Frozen small-h21 (h21 in {2,3,4}, 15 <= h11 <= 80) favorable KS scan ->
      phase-independent P2/dP1 zero-deficit screen -> certified targeted FRST ->
      exact ambient-nef point-contraction certificate (c2.S = 2n - 6 adjunction).
  G3: Exact single-parity h11_- = 0 toric orientifold enumeration + O5-avoidance +
      exact Lefschetz 4*h21_plus = 2*(2+h11+h21) - (N_O3 + sum chi_O7) + Mukai-FI gate.
  G4: Exact certified mirror-dual (kappa_tilde, c2_tilde, Mori cone, L_true) and
      18-field b1_b2_handoff_schema v2 exported to b1_to_b2_handoff.json for Lane B2.

Also executes a dedicated cross-lane X-side audit of all 6 novel PFV polytopes reported
by Lane B2 (pulsar) in stage1_pfv_results.json, saved to pulsar_b2_6_audit.json.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import time
from fractions import Fraction
from pathlib import Path

from figures_b1 import make_catalog_funnel_figure, make_mukai_fi_figure
from ks_sources import (
    fetch_cgi_pair,
    load_dkmmr_control,
    load_hodge_pairs,
    load_mmns_control,
    parse_cgi_polytopes,
    save_manifest,
)
from lean_check import verify_lean
from orientifold_b1 import (
    enumerate_single_parity_orientifolds,
    evaluate_mukai_fi_gate,
    format_b1_b2_schema_v2,
)
from toric_b1 import (
    IntersectionRing,
    ReflexivePolytope,
    build_targeted_frst,
    certify_point_contraction,
    class_rank,
    extract_mirror_geometry,
    inertia_q,
    rank_q,
    screen_2face_p2_and_dp1,
    star_triangulation_certified,
)
from verdict import compute_verdict

HERE = Path(__file__).resolve().parent
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
B2_STAGE1_PATH = SCRATCH_ROOT / "wave25-B2-ks-pfv-chirality-2026-12-04" / "stage1_pfv_results.json"


def _load_gate() -> dict[str, object]:
    return json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))


def _write_json(path: Path, payload: object) -> None:
    path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def _check_host_load(max_load: float, stage: str) -> float:
    load1 = os.getloadavg()[0]
    print(f"[B1][{stage}] 1-min host load = {load1:.2f} (cap {max_load:.1f})", flush=True)
    return load1


def _run_g1_controls(gate: dict[str, object], cache_dir: Path) -> tuple[str, dict[str, object]]:
    """Run all four audited X24G calibration controls from scratch."""
    ctrl_spec = gate["calibration_controls"]
    out: dict[str, object] = {}
    all_ok = True

    for key, mmns_name in (("orome_AdS", "orome"), ("aule_AdS", "aule")):
        exp = ctrl_spec[key]
        raw = load_mmns_control(cache_dir, mmns_name)
        P = ReflexivePolytope(raw["points"], raw["dual_points"])
        scr = screen_2face_p2_and_dp1(P, condenser_rays=raw["pure_rigids_AdS"], find_dp1=False)

        h_map = {i: raw["heights_AdS"][i] for i in P.active}
        cones, walls, vol = star_triangulation_certified(P.points, h_map, P.active, P.normals)
        ring = IntersectionRing(P.points, cones)
        cubes = {s: ring.kappa(s, s, s) for s in P.active}
        c2 = {s: ring.c2_dot(s) for s in P.active}
        sum_chi = sum((cubes[s] + c2[s] for s in raw["o7_rays"]), Fraction(0))
        target_lef = 2 * (2 + P.h11 + P.h21)
        implied_o3 = int(target_lef - sum_chi)
        L_val = Fraction(2 + P.h11 + P.h21, 2)

        mukai_checks = {
            f"dP{n}": bool(evaluate_mukai_fi_gate(n, True)["fi_admissible"])
            for n in (0, 1, 2, 3)
        }

        checks = {
            "hodge_match": (P.h11, P.h21) == (exp["h11"], exp["h21"]),
            "favorable": P.favorable,
            "p2_triangles_match": scr["p2_triangles"] == exp["p2_triangles"],
            "p2_strict_ready_match": scr["p2_strict_ready"] == exp["p2_strict_ready"],
            "L_budget_match": L_val == Fraction(exp["L_budget"]),
            "sum_chi_O7_match": int(sum_chi) == exp["sum_chi_O7"],
            "N_O3_match": implied_o3 == exp["N_O3"] and raw["o3_count"] == exp["N_O3"],
        }
        if "mukai_fi_expected" in exp:
            checks["mukai_fi_match"] = mukai_checks == exp["mukai_fi_expected"]
        ok = all(checks.values())
        all_ok = all_ok and ok
        out[key] = {
            "passed": ok,
            "h11": P.h11,
            "h21": P.h21,
            "lM_dual_points": len(P.dual),
            "p2_triangles": scr["p2_triangles"],
            "p2_strict_ready": scr["p2_strict_ready"],
            "sum_chi_O7": int(sum_chi),
            "N_O3": implied_o3,
            "h21_plus": 0,
            "L_budget": str(L_val),
            "fan_cones": len(cones),
            "fan_volume": vol,
            "mukai_fi_checks": mukai_checks,
            "checks": checks,
        }
        print(
            f"[B1][G1] {key}: pass={ok} p2={scr['p2_triangles']}/{scr['p2_strict_ready']} "
            f"chiO7={int(sum_chi)} O3={implied_o3}",
            flush=True,
        )

    for key in ("D1_main", "D3"):
        exp = ctrl_spec[key]
        raw = load_dkmmr_control(cache_dir, exp["record"], exp["h11"], exp["h21"])
        P = ReflexivePolytope(raw["points"], raw["dual_points"])
        scr = screen_2face_p2_and_dp1(P, condenser_rays=raw["op_rays"], find_dp1=False)
        L_val = Fraction(2 + P.h11 + P.h21, 2)
        checks = {
            "hodge_match": (P.h11, P.h21) == (exp["h11"], exp["h21"]),
            "favorable": P.favorable,
            "p2_triangles_match": scr["p2_triangles"] == exp["p2_triangles"],
            "p2_strict_ready_match": scr["p2_strict_ready"] == exp["p2_strict_ready"],
            "L_budget_match": L_val == Fraction(exp["L_budget"]),
        }
        ok = all(checks.values())
        all_ok = all_ok and ok
        out[key] = {
            "passed": ok,
            "h11": P.h11,
            "h21": P.h21,
            "lM_dual_points": len(P.dual),
            "p2_triangles": scr["p2_triangles"],
            "p2_strict_ready": scr["p2_strict_ready"],
            "L_budget": str(L_val),
            "checks": checks,
        }
        print(
            f"[B1][G1] {key}: pass={ok} p2={scr['p2_triangles']}/{scr['p2_strict_ready']}",
            flush=True,
        )

    return ("PASS" if all_ok else "FAIL"), out


def _evaluate_candidate_frst(P: ReflexivePolytope, hit: dict[str, object]) -> dict[str, object]:
    """Run Stage 2 (certified FRST + point contraction) and Stage 3 (orientifolds + Mukai-FI)."""
    s = int(hit["ray"])
    dp_n = int(hit["dp_n"])
    expected_r = dp_n + 1
    expected_s3 = 9 - dp_n
    # Exact CY3 adjunction: c_2(X) . dP_n = chi_top(dP_n) - S^3 = (n+3) - (9-n) = 2n - 6
    expected_c2 = 2 * dp_n - 6

    cones, walls, vol, _h, seed = build_targeted_frst(
        P,
        target_ray=s,
        star_verts=list(hit["star_verts"]),
        tight_facets=list(hit["tight_facets"]),
    )
    ring = IntersectionRing(P.points, cones)

    cubes: dict[int, Fraction] = {}
    c2: dict[int, Fraction] = {}
    for k in P.active:
        cubes[k] = ring.kappa(k, k, k)
        c2[k] = ring.c2_dot(k)
        if cubes[k].denominator != 1 or c2[k].denominator != 1:
            raise ValueError(f"Non-integral intersection on ray {k}")
        hb = P.braun(k)
        if (2 * cubes[k] + c2[k]) / 12 != hb[0] - hb[1] + hb[2]:
            raise ValueError(f"Braun mismatch on ray {k}")

    nb = ring.neighbours(s)
    idx = [s] + nb
    G = [[ring.kappa(i, j, s) for j in idx] for i in idx]
    keep = [a for a in range(len(idx)) if any(G[a][b] != 0 for b in range(len(idx)))]
    Gk = [[G[a][b] for b in keep] for a in keep]
    idxk = [idx[a] for a in keep]
    meet_S = {idx[a] for a in keep} - {s}
    r = rank_q(Gk)
    npos, nneg, nzero = inertia_q(Gk)

    disjoint_rigids = sorted(set(P.pure_rigid) - meet_S - {s})
    d_rig = class_rank(P.active, P.points, disjoint_rigids)

    surface_match = (
        int(cubes[s]) == expected_s3
        and int(c2[s]) == expected_c2
        and r == expected_r
        and (npos, nneg) == (1, expected_r - 1)
        and (npos + nneg == r)
        and d_rig == P.h11 - expected_r
    )

    contraction = (
        certify_point_contraction(ring, P, cones, walls, s, idxk)
        if surface_match
        else {"status": "SKIPPED_SURFACE_MISMATCH"}
    )
    g2_ok = surface_match and contraction.get("status") == "CERTIFIED"

    orientifolds = (
        enumerate_single_parity_orientifolds(P, ring, s, dp_n, meet_S, cubes, c2)
        if g2_ok
        else []
    )
    g3_passing = [o for o in orientifolds if o["g3_pass"]]
    g3_h21_zero = [o for o in orientifolds if o["g3_pass_h21_zero"]]

    fan_key = json.dumps(sorted(sorted(c) for c in cones), separators=(",", ":"))
    return {
        "surface_type": hit["type"],
        "dp_n": dp_n,
        "target_ray": s,
        "star_verts": list(hit["star_verts"]),
        "tight_facets": list(hit["tight_facets"]),
        "fan_cones": len(cones),
        "fan_volume": vol,
        "fan_seed": seed,
        "fan_sha256": hashlib.sha256(fan_key.encode()).hexdigest(),
        "S3": int(cubes[s]),
        "c2S": int(c2[s]),
        "chi_top_S": int(cubes[s] + c2[s]),
        "gram_rank": r,
        "gram_inertia": [npos, nneg, nzero],
        "meet_S_rays": sorted(meet_S),
        "disjoint_rigid_count": len(disjoint_rigids),
        "disjoint_rigid_rank": d_rig,
        "surface_match": surface_match,
        "contraction": contraction,
        "g2_pass": g2_ok,
        "orientifolds_tested": len(orientifolds),
        "smooth_orientifolds": sum(1 for o in orientifolds if o["smooth_o3_o7"]),
        "g3_passing_orientifolds": g3_passing,
        "g3_h21_zero_count": len(g3_h21_zero),
        "g3_pass": len(g3_passing) > 0,
        "g3_pass_h21_zero": len(g3_h21_zero) > 0,
    }


def _select_diverse_trials(scr: dict[str, object], max_p2: int = 8, max_dp1: int = 2) -> list[dict[str, object]]:
    """Select diverse zero-deficit rays across 2-faces (up to 2 rays/face) so localized NOT_BIG walls are bypassed."""
    p2_zd = [h for h in scr["p2_hits"] if h["zero_deficit"]]
    dp1_zd = [h for h in scr["dp1_hits"] if h["zero_deficit"]]
    trials: list[dict[str, object]] = []
    seen_rays: set[tuple[str, int]] = set()
    face_counts: dict[tuple[int, ...], int] = {}

    # Pass 1: 1 ray per distinct 2-face (up to 4 faces)
    for h in p2_zd:
        ft = tuple(h["tight_facets"])
        if face_counts.get(ft, 0) == 0 and ("P2", h["ray"]) not in seen_rays and len(trials) < min(4, max_p2):
            trials.append(h)
            face_counts[ft] = 1
            seen_rays.add(("P2", h["ray"]))
    # Pass 2: allow a 2nd ray per face / remaining distinct P2 rays up to max_p2
    for h in p2_zd:
        if ("P2", h["ray"]) not in seen_rays and len(trials) < max_p2:
            trials.append(h)
            seen_rays.add(("P2", h["ray"]))
    # Pass 3: dP1 slots
    for h in dp1_zd:
        if ("dP1", h["ray"]) not in seen_rays and len(trials) < max_p2 + max_dp1:
            trials.append(h)
            seen_rays.add(("dP1", h["ray"]))
    return trials


def _rank_best_orientifold(oris: list[dict[str, object]]) -> dict[str, object]:
    """Rank passing orientifolds: h21_plus==0 (CERTIFIED_H3_MINUS) first, then O-plane-disjoint, then max L."""
    return max(
        oris,
        key=lambda o: (
            1 if o["g3_pass_h21_zero"] else 0,
            1 if not o["mukai_fi"]["o_plane_intersects_s"] else 0,
            o["L_budget_float"],
            o["e3_condenser_count"],
        ),
    )


def _evaluate_polytope_best(pid: str, P: ReflexivePolytope, scr: dict[str, object]) -> dict[str, object]:
    trials = _select_diverse_trials(scr, max_p2=8, max_dp1=2)
    best_rec = None
    for hit in trials:
        try:
            rec = _evaluate_candidate_frst(P, hit)
        except Exception as exc:
            rec = {
                "surface_type": hit["type"],
                "dp_n": hit["dp_n"],
                "target_ray": hit["ray"],
                "g2_pass": False,
                "g3_pass": False,
                "g3_pass_h21_zero": False,
                "error": str(exc),
            }
        score = (
            bool(rec.get("g3_pass_h21_zero")),
            bool(rec.get("g3_pass")),
            bool(rec.get("g2_pass")),
        )
        best_score = (
            (
                bool(best_rec.get("g3_pass_h21_zero")),
                bool(best_rec.get("g3_pass")),
                bool(best_rec.get("g2_pass")),
            )
            if best_rec is not None
            else (False, False, False)
        )
        if best_rec is None or score > best_score:
            best_rec = rec
        # Stop early once we find a certified h21_plus==0 orientifold, or (on minimal dual) any G3 pass
        if rec.get("g3_pass_h21_zero") or (rec.get("g3_pass") and len(P.dual) == P.h21 + 5):
            break

    assert best_rec is not None
    best_rec["polytope_id"] = pid
    best_rec["h11"] = P.h11
    best_rec["h21"] = P.h21
    best_rec["lM_dual_points"] = len(P.dual)
    best_rec["trilayer_eligible_lM_ge_h21_plus_6"] = len(P.dual) >= P.h21 + 6
    if best_rec.get("g3_pass"):
        bo = _rank_best_orientifold(best_rec["g3_passing_orientifolds"])
        best_rec["best_orientifold"] = bo
        best_rec["L_budget"] = bo["L_budget"]
        best_rec["L_budget_float"] = bo["L_budget_float"]
        best_rec["h21_plus"] = bo["h21_plus"]
        best_rec["h21_minus"] = bo["h21_minus"]
        best_rec["orientifold_flux_lattice_status"] = bo["orientifold_flux_lattice_status"]
        best_rec["b2_schema_v2"] = format_b1_b2_schema_v2(pid, P, int(best_rec["dp_n"]), bo)
    else:
        L_naive = Fraction(2 + P.h11 + P.h21, 2)
        best_rec["L_budget"] = str(L_naive)
        best_rec["L_budget_float"] = float(L_naive)
        best_rec["h21_plus"] = None
        best_rec["h21_minus"] = None
        best_rec["orientifold_flux_lattice_status"] = "NO_G3_ORIENTIFOLD"
    return best_rec


def _audit_pulsar_b2_6() -> list[dict[str, object]]:
    """Run exact X-side B1 certification on all 6 novel PFV polytopes from Lane B2 (pulsar)."""
    if not B2_STAGE1_PATH.exists():
        return []
    raw = json.loads(B2_STAGE1_PATH.read_text(encoding="utf-8"))
    out = []
    for p in raw.get("polytopes", []):
        if int(p.get("certified_pfv_count", 0)) <= 0:
            continue
        pid = str(p["id"])
        Pm = ReflexivePolytope.from_vertices([tuple(int(x) for x in v) for v in p["vertices_M"]])
        P = ReflexivePolytope.from_vertices(Pm.normals)
        scr = screen_2face_p2_and_dp1(P, find_dp1=False)
        rec = _evaluate_polytope_best(pid, P, scr)
        rec["b2_certified_pfv_count"] = int(p["certified_pfv_count"])
        rec["b2_naive_L_budget"] = str(p["L_budget"])
        rec["p2_triangles"] = scr["p2_triangles"]
        rec["p2_strict_ready"] = scr["p2_strict_ready"]
        out.append(rec)
        print(
            f"[B1][B2-6] {pid} ({P.h11},{P.h21}) lM={len(P.dual)} "
            f"G2={rec['g2_pass']} G3={rec['g3_pass']} "
            f"h21+={rec['h21_plus']} L_true={rec['L_budget']} "
            f"status={rec['orientifold_flux_lattice_status']}",
            flush=True,
        )
    return out


def main() -> None:
    t0 = time.perf_counter()
    gate = _load_gate()
    sl = gate["frozen_ks_slice"]
    cache_dir = Path(sl["cache_dir"])
    cache_dir.mkdir(parents=True, exist_ok=True)
    ledger: list[dict[str, object]] = []

    def record_step(name: str, dt: float, load1: float, notes: str) -> None:
        ledger.append(
            {
                "stage": name,
                "wall_seconds": round(dt, 3),
                "load_1min": round(load1, 2),
                "notes": notes,
            }
        )

    # ---- G0: Lean 4.36.0 formalization
    s0 = time.perf_counter()
    load0 = _check_host_load(gate["compute_budget"]["max_load_1min"], "G0_lean")
    lean_st = verify_lean(write_status=True)
    g0_grade = (
        "PASS"
        if (
            lean_st["compiled"]
            and lean_st["warnings"] == 0
            and lean_st["sorry"] == 0
            and lean_st["theorems_count"] >= gate["gates"]["G0_lean_mukai_fi"]["min_theorems"]
            and lean_st["mutations_rejected"] >= gate["gates"]["G0_lean_mukai_fi"]["min_mutations_rejected"]
        )
        else "FAIL"
    )
    record_step("G0_lean", time.perf_counter() - s0, load0, f"theorems={lean_st['theorems_count']}, mut={lean_st['mutations_rejected']}")
    print(f"[B1][G0] grade={g0_grade} theorems={lean_st['theorems_count']} mutations={lean_st['mutations_rejected']}", flush=True)

    # ---- G1: Audited X24G calibration controls
    s1 = time.perf_counter()
    load1 = _check_host_load(gate["compute_budget"]["max_load_1min"], "G1_controls")
    g1_grade, g1_details = _run_g1_controls(gate, cache_dir)
    record_step("G1_controls", time.perf_counter() - s1, load1, f"grade={g1_grade}")

    # ---- Stage 1: Frozen small-h21 KS polytope scan (all CGI pages cached on disk)
    s2 = time.perf_counter()
    load2 = _check_host_load(gate["compute_budget"]["max_load_1min"], "Stage1_KS_scan")
    hodge_rows = load_hodge_pairs(cache_dir)
    manifest: dict[str, dict[str, object]] = {}

    h21_vals = list(sl["h21_values"])
    h11_min, h11_max = int(sl["h11_min"]), int(sl["h11_max"])
    max_per_pair = int(sl["max_polytopes_per_pair"])
    max_per_h21 = int(sl["max_polytopes_per_h21"])
    max_total = int(sl["max_polytopes_stage1_total"])

    stage1_rows: list[dict[str, object]] = []
    stage1_polytopes: dict[str, tuple[ReflexivePolytope, dict[str, object]]] = {}
    per_h21_counts = {h: 0 for h in h21_vals}
    pairs_queried = 0
    engine_errors: list[str] = []

    for h21 in h21_vals:
        h11_list = sorted({a for a, b, _ in hodge_rows if b == h21 and h11_min <= a <= h11_max})
        for h11 in h11_list:
            if len(stage1_rows) >= max_total or per_h21_counts[h21] >= max_per_h21:
                break
            pairs_queried += 1
            raw_cgi = fetch_cgi_pair(
                h11, h21, max_per_pair, sl["cgi_url_template"], cache_dir, manifest
            )
            entries = parse_cgi_polytopes(raw_cgi, h11, h21)
            for ent in entries:
                if len(stage1_rows) >= max_total or per_h21_counts[h21] >= max_per_h21:
                    break
                pid = f"KS_{h11}_{h21}_{ent['index_in_pair']:02d}"
                try:
                    P = ReflexivePolytope.from_cgi_entry(ent)
                except Exception as exc:
                    engine_errors.append(f"{pid}: {exc}")
                    continue
                per_h21_counts[h21] += 1
                if not P.favorable:
                    stage1_rows.append(
                        {
                            "polytope_id": pid,
                            "h11": P.h11,
                            "h21": P.h21,
                            "lM": len(P.dual),
                            "L_budget": str(Fraction(2 + P.h11 + P.h21, 2)),
                            "favorable": False,
                            "active_rays": len(P.active),
                            "pure_rigid_count": len(P.pure_rigid),
                            "p2_triangles": 0,
                            "p2_strict_ready": 0,
                            "dp1_quads": 0,
                            "dp1_zero_deficit": 0,
                            "g2_status": "NON_FAVORABLE",
                            "g3_status": "SKIPPED",
                        }
                    )
                    continue
                scr = screen_2face_p2_and_dp1(P, find_dp1=True)
                has_zd = (scr["p2_strict_ready"] > 0) or (scr["dp1_zero_deficit"] > 0)
                row = {
                    "polytope_id": pid,
                    "h11": P.h11,
                    "h21": P.h21,
                    "lM": len(P.dual),
                    "L_budget": str(Fraction(2 + P.h11 + P.h21, 2)),
                    "favorable": True,
                    "active_rays": len(P.active),
                    "pure_rigid_count": len(P.pure_rigid),
                    "p2_triangles": scr["p2_triangles"],
                    "p2_strict_ready": scr["p2_strict_ready"],
                    "dp1_quads": scr["dp1_quads"],
                    "dp1_zero_deficit": scr["dp1_zero_deficit"],
                    "g2_status": "QUEUED" if has_zd else "NO_ZERO_DEFICIT_WALL",
                    "g3_status": "PENDING" if has_zd else "SKIPPED",
                }
                stage1_rows.append(row)
                if has_zd:
                    stage1_polytopes[pid] = (P, scr)

    save_manifest(cache_dir, manifest)
    record_step(
        "Stage1_KS_scan",
        time.perf_counter() - s2,
        load2,
        f"pairs={pairs_queried}, parsed={len(stage1_rows)}, zero_deficit={len(stage1_polytopes)}",
    )
    print(
        f"[B1][Stage1] pairs={pairs_queried} parsed={len(stage1_rows)} "
        f"favorable={sum(1 for r in stage1_rows if r['favorable'])} "
        f"zero_deficit={len(stage1_polytopes)} errors={len(engine_errors)}",
        flush=True,
    )

    # ---- Stage 2 & Stage 3: Prioritize lM >= h21 + 6 trilayer-eligible first, then round-robin across h21
    s3 = time.perf_counter()
    load3 = _check_host_load(gate["compute_budget"]["max_load_1min"], "Stage2_3_FRST_Orientifold")
    max_frst = int(sl["max_frst_candidates"])

    trilayer_pids = sorted(
        [pid for pid, (P, _) in stage1_polytopes.items() if len(P.dual) >= P.h21 + 6],
        key=lambda k: (stage1_polytopes[k][0].h21, -stage1_polytopes[k][0].h11, k),
    )
    selected_pids: list[str] = list(trilayer_pids[:max_frst])
    chosen_set = set(selected_pids)

    by_h21: dict[int, list[str]] = {h: [] for h in h21_vals}
    for pid in sorted(
        [k for k in stage1_polytopes if k not in chosen_set],
        key=lambda k: (stage1_polytopes[k][0].h21, -stage1_polytopes[k][0].h11, k),
    ):
        by_h21[stage1_polytopes[pid][0].h21].append(pid)
    while len(selected_pids) < max_frst and any(by_h21.values()):
        for h in h21_vals:
            if by_h21[h] and len(selected_pids) < max_frst:
                selected_pids.append(by_h21[h].pop(0))

    row_by_pid = {r["polytope_id"]: r for r in stage1_rows}
    g2_records: list[dict[str, object]] = []
    g3_survivors: list[dict[str, object]] = []

    for pid in selected_pids:
        P, scr = stage1_polytopes[pid]
        best_rec = _evaluate_polytope_best(pid, P, scr)
        g2_records.append(best_rec)

        row_by_pid[pid]["g2_status"] = "CERTIFIED" if best_rec.get("g2_pass") else "NOT_CERTIFIED"
        row_by_pid[pid]["g3_status"] = (
            best_rec["orientifold_flux_lattice_status"]
            if best_rec.get("g3_pass")
            else "NO_SMOOTH_ORIENTIFOLD_FI"
        )
        if best_rec.get("g3_pass"):
            g3_survivors.append(best_rec)
        print(
            f"[B1][Stage2/3] {pid} ({P.h11},{P.h21}) type={best_rec['surface_type']} "
            f"G2={best_rec.get('g2_pass')} G3={best_rec.get('g3_pass')} "
            f"o3o7_pass={len(best_rec.get('g3_passing_orientifolds', []))} "
            f"h21+={best_rec.get('h21_plus')} L={best_rec.get('L_budget')}",
            flush=True,
        )

    record_step(
        "Stage2_3_FRST_Orientifold",
        time.perf_counter() - s3,
        load3,
        f"tested={len(selected_pids)}, g2_pass={sum(1 for r in g2_records if r.get('g2_pass'))}, "
        f"g3_pass={len(g3_survivors)}, g3_h21_zero={sum(1 for r in g3_survivors if r.get('g3_pass_h21_zero'))}",
    )

    # ---- Dedicated cross-lane B2 6-polytope audit
    s3b = time.perf_counter()
    load3b = _check_host_load(gate["compute_budget"]["max_load_1min"], "B2_6_Polytope_Audit")
    pulsar_b2_6 = _audit_pulsar_b2_6()
    record_step(
        "B2_6_Polytope_Audit",
        time.perf_counter() - s3b,
        load3b,
        f"audited={len(pulsar_b2_6)}, g2={sum(1 for r in pulsar_b2_6 if r['g2_pass'])}, "
        f"g3={sum(1 for r in pulsar_b2_6 if r['g3_pass'])}",
    )

    # ---- Stage 4: Exact Mirror-Dual Period Geometry + 18-Field B2 Schema v2 Handoff
    s4 = time.perf_counter()
    load4 = _check_host_load(gate["compute_budget"]["max_load_1min"], "Stage4_B2_Mirror_Handoff")
    max_handoff = int(sl["max_b2_handoff_candidates"])

    def _rank_survivor(rec):
        bo = rec["best_orientifold"]
        return (
            0 if bo["g3_pass_h21_zero"] else 1,
            0 if not bo["mukai_fi"]["o_plane_intersects_s"] else 1,
            -rec["L_budget_float"],
            rec["h21"],
            rec["polytope_id"],
        )

    ranked_g3 = sorted(g3_survivors, key=_rank_survivor)[:max_handoff]
    b2_candidates: list[dict[str, object]] = []
    for rec in ranked_g3:
        pid = rec["polytope_id"]
        P = stage1_polytopes[pid][0]
        mirror_geom = extract_mirror_geometry(P)
        bo = rec["best_orientifold"]
        schema_v2 = rec["b2_schema_v2"]
        entry = dict(schema_v2)
        entry.update(
            {
                "polytope_id": pid,
                "L_budget_float": rec["L_budget_float"],
                "surface_type": rec["surface_type"],
                "dp_n": rec["dp_n"],
                "target_ray": rec["target_ray"],
                "star_verts": rec["star_verts"],
                "primal_points": [list(p) for p in P.points],
                "primal_vertices": [list(P.points[i]) for i in P.vertices],
                "primal_fan_sha256": rec["fan_sha256"],
                "contraction_status": rec["contraction"]["status"],
                "disjoint_rigid_rank": rec["disjoint_rigid_rank"],
                "e3_condenser_count": bo["e3_condenser_count"],
                "so8_condenser_count": bo["so8_condenser_count"],
                "short_range_gravity_intake": {"model": "unmatched"},
                "recommended_orientifold": bo,
                "all_g3_orientifolds_count": len(rec["g3_passing_orientifolds"]),
                "mirror_geometry": mirror_geom,
            }
        )
        b2_candidates.append(entry)
        print(
            f"[B1][Stage4] Mirror ready for {pid}: mirror_h11={mirror_geom['mirror_h11']} "
            f"fav={mirror_geom['mirror_favorable']} mori={len(mirror_geom['ambient_mori_generators'])} "
            f"L={rec['L_budget']} fi={bo['mukai_fi']['status']} h21+={bo['h21_plus']}",
            flush=True,
        )

    record_step("Stage4_B2_Mirror_Handoff", time.perf_counter() - s4, load4, f"exported={len(b2_candidates)}")

    # ---- Grade computation (strictly from measured results)
    g2_pass_count = sum(1 for r in g2_records if r.get("g2_pass"))
    g3_pass_count = len(g3_survivors)
    g3_h21_zero_count = sum(1 for r in g3_survivors if r.get("g3_pass_h21_zero"))

    if engine_errors:
        g2_grade = "FAIL"
    elif g2_pass_count >= 1:
        g2_grade = "PASS"
    else:
        g2_grade = "SEARCH_EXHAUSTED"

    if g2_grade != "PASS":
        g3_grade = "OPEN"
    elif g3_pass_count >= 1:
        g3_grade = "PASS"
    else:
        g3_grade = "SEARCH_EXHAUSTED"

    if g3_grade != "PASS":
        g4_grade = "OPEN"
    elif len(b2_candidates) == len(ranked_g3) and len(b2_candidates) >= 1:
        g4_grade = "PASS"
    else:
        g4_grade = "FAIL"

    grades = {
        "G0_lean_mukai_fi": g0_grade,
        "G1_controls": g1_grade,
        "G2_stage1_stage2_geom": g2_grade,
        "G3_orientifold_fi": g3_grade,
        "G4_b2_handoff": g4_grade,
    }
    verdict_obj = compute_verdict(grades)

    catalog_summary = {
        "hodge_pairs_queried": pairs_queried,
        "stage1_parsed": len(stage1_rows),
        "stage1_favorable": sum(1 for r in stage1_rows if r["favorable"]),
        "stage1_p2_triangles_total": sum(int(r["p2_triangles"]) for r in stage1_rows),
        "stage1_p2_strict_ready_total": sum(int(r["p2_strict_ready"]) for r in stage1_rows),
        "stage1_dp1_quads_total": sum(int(r["dp1_quads"]) for r in stage1_rows),
        "stage1_dp1_zero_deficit_total": sum(int(r["dp1_zero_deficit"]) for r in stage1_rows),
        "stage1_zero_deficit_polytopes": len(stage1_polytopes),
        "stage1_trilayer_eligible_lM_ge_h21_plus_6": len(trilayer_pids),
        "stage2_frst_tested": len(selected_pids),
        "stage2_g2_certified": g2_pass_count,
        "stage3_g3_certified": g3_pass_count,
        "stage3_g3_certified_h21_plus_zero": g3_h21_zero_count,
        "stage3_o_plane_disjoint_survivors": sum(
            1
            for r in g3_survivors
            if any(not o["mukai_fi"]["o_plane_intersects_s"] for o in r["g3_passing_orientifolds"])
        ),
        "stage4_b2_handoff_count": len(b2_candidates),
        "pulsar_b2_6_audited": len(pulsar_b2_6),
        "pulsar_b2_6_g2_certified": sum(1 for r in pulsar_b2_6 if r["g2_pass"]),
        "pulsar_b2_6_g3_certified": sum(1 for r in pulsar_b2_6 if r["g3_pass"]),
        "pulsar_b2_6_h21_zero": sum(1 for r in pulsar_b2_6 if r["g3_pass_h21_zero"]),
        "engine_errors_count": len(engine_errors),
    }

    results_payload = {
        "schema_version": "wave25-b1-results-v2",
        "track": gate["track"],
        "lane": gate["lane"],
        "base_commit": gate["base_commit"],
        "verdict": verdict_obj,
        "lean_status": lean_st,
        "g1_controls": g1_details,
        "catalog_summary": catalog_summary,
        "g2_records": g2_records,
        "g3_survivors": g3_survivors,
        "pulsar_b2_6_audit": pulsar_b2_6,
        "engine_errors": engine_errors,
        "total_wall_seconds": round(time.perf_counter() - t0, 3),
        "remote_spend_usd": 0.0,
    }

    fig_dir = HERE / "figures"
    f1 = make_mukai_fi_figure(fig_dir)
    f2 = make_catalog_funnel_figure(results_payload, fig_dir)
    results_payload["figures"] = {"mukai_fi": f1, "catalog_funnel": f2}

    _write_json(HERE / "results.json", results_payload)
    _write_json(
        HERE / "pulsar_b2_6_audit.json",
        {
            "schema_version": "wave25-b1-pulsar-6-audit-v1",
            "source_b2_stage1": str(B2_STAGE1_PATH),
            "audited_count": len(pulsar_b2_6),
            "records": pulsar_b2_6,
        },
    )

    b2_handoff = {
        "schema_version": "wave25-b1-to-b2-handoff-v2",
        "b2_schema_version_compatible": "wave25_B2_ks_pfv_chirality_v2",
        "producer_lane": "B1",
        "consumer_lane": "B2",
        "verdict": verdict_obj["verdict"],
        "b2_handoff_ready": verdict_obj["b2_handoff_ready"],
        "candidates_count": len(b2_candidates),
        "certified_h3_minus_count": sum(
            1 for c in b2_candidates if c["orientifold_flux_lattice_status"] == "CERTIFIED_H3_MINUS"
        ),
        "candidates": b2_candidates,
        "pulsar_b2_6_records": [r["b2_schema_v2"] for r in pulsar_b2_6 if "b2_schema_v2" in r],
    }
    _write_json(HERE / "b1_to_b2_handoff.json", b2_handoff)

    b1_handoff = {
        "schema_version": "wave25-b1-handoff-v2",
        "track": gate["track"],
        "lane": "B1",
        "base_commit": gate["base_commit"],
        "verdict": verdict_obj["verdict"],
        "gates": grades,
        "b2_handoff_ready": verdict_obj["b2_handoff_ready"],
        "lean_theorems_count": lean_st["theorems_count"],
        "lean_mutations_rejected": lean_st["mutations_rejected"],
        "controls_passed_count": sum(1 for v in g1_details.values() if v["passed"]),
        "controls_total_count": len(g1_details),
        "stage1_parsed": catalog_summary["stage1_parsed"],
        "stage1_favorable": catalog_summary["stage1_favorable"],
        "stage1_zero_deficit_polytopes": catalog_summary["stage1_zero_deficit_polytopes"],
        "stage2_g2_certified": catalog_summary["stage2_g2_certified"],
        "stage3_g3_certified": catalog_summary["stage3_g3_certified"],
        "stage3_g3_certified_h21_plus_zero": catalog_summary["stage3_g3_certified_h21_plus_zero"],
        "stage4_b2_handoff_count": catalog_summary["stage4_b2_handoff_count"],
        "pulsar_b2_6_g2_certified": catalog_summary["pulsar_b2_6_g2_certified"],
        "pulsar_b2_6_g3_certified": catalog_summary["pulsar_b2_6_g3_certified"],
        "top_b2_candidate_ids": [c["polytope_id"] for c in b2_candidates],
        "max_L_budget_g3": max((c["L_budget_float"] for c in b2_candidates), default=0.0),
        "remote_spend_usd": 0.0,
    }
    _write_json(HERE / "wave25_b1_handoff.json", b1_handoff)

    with (HERE / "catalog_table.tsv").open("w", encoding="utf-8", newline="") as fh:
        cols = [
            "polytope_id", "h11", "h21", "lM", "L_budget", "favorable", "active_rays",
            "pure_rigid_count", "p2_triangles", "p2_strict_ready", "dp1_quads",
            "dp1_zero_deficit", "g2_status", "g3_status",
        ]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for row in stage1_rows:
            w.writerow(row)

    with (HERE / "compute_ledger.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["stage", "wall_seconds", "load_1min", "notes"], delimiter="\t")
        w.writeheader()
        for row in ledger:
            w.writerow(row)

    if os.environ.get("B1_SYNC_SCRATCH", "1") == "1":
        mirror_dir = SCRATCH_ROOT / gate["mirror_slug"]
        mirror_dir.mkdir(parents=True, exist_ok=True)
        for fname in (
            "results.json",
            "pulsar_b2_6_audit.json",
            "b1_to_b2_handoff.json",
            "wave25_b1_handoff.json",
            "lean_status.json",
            "catalog_table.tsv",
            "compute_ledger.tsv",
        ):
            shutil.copy2(HERE / fname, mirror_dir / fname)
        mfig = mirror_dir / "figures"
        mfig.mkdir(parents=True, exist_ok=True)
        for fp in fig_dir.iterdir():
            if fp.is_file():
                shutil.copy2(fp, mfig / fp.name)

    print(
        f"[B1][DONE] verdict={verdict_obj['verdict']} G2={g2_pass_count} "
        f"G3={g3_pass_count} G3_h21zero={g3_h21_zero_count} "
        f"B2_exported={len(b2_candidates)} wall={results_payload['total_wall_seconds']:.1f}s",
        flush=True,
    )


if __name__ == "__main__":
    main()
