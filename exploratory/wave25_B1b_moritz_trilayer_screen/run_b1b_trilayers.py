"""Main runner for Wave 25 Lane B1b: Torsion-Free (det=1) Moritz Trilayer & Hirzebruch F0 Screen.

Executes all 5 frozen gates in strict order:
  G0: Pure-Init Lean 4.36.0 (TrilayerCert.lean, 20 theorems + 6 live mutations).
  G1: 4 exact regression controls (orome_AdS, aule_AdS, KS_75_3_08, KS_59_3_02).
  G2: Fast header-filtered Moritz trilayer census across target Hodge windows (58..80, 4) & (59..80, 3)
      plus anchor seed ks_h58_4_d1056aa39c59 -> torsion-free (det=1) favorable trilayer filter ->
      certified FRST & ambient-nef point-contraction for P2, dP1, AND Hirzebruch F0.
  G3: Exact 15-vector F_2^4 single-parity orientifold screen + O5=0 + O7-disjoint + exact Lefschetz h21_plus=0
      + Moritz Eq. (4.65) LHS==RHS + Lean-certified Mukai-FI (tracking O7-disjoint F0 stars!).
  G4: Exact unimodular (det=1) mirror geometry + dual B1b/B2 vertex-hash ID 18-field B2 v2 handoff.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import time
from fractions import Fraction
from pathlib import Path

from figures_b1b import make_b1b_summary_figure
from ks_sources_b1b import (
    fetch_cgi_pair,
    load_hodge_pairs,
    load_mmns_control,
    parse_cgi_polytopes,
    save_manifest,
)
from lean_check import verify_lean
from orientifold_b1b import (
    enumerate_trilayer_orientifolds,
    format_b1b_b2_schema_v2,
    parity_bits,
)
from toric_b1b import (
    IntersectionRing,
    ReflexivePolytope,
    build_targeted_frst,
    canonical_b2_vertex_hash_id,
    certify_point_contraction,
    check_moritz_trilayer_exact,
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

# Pinned exact dual vertices for the 2 B1 index-2 regression controls
B1_CONTROL_DUALS = {
    "KS_75_3_08": [
        (-5, -3, -1, -2),
        (-4, -2, -1, 0),
        (0, 0, 1, 0),
        (0, 1, 0, 0),
        (1, 0, 0, 0),
        (1, 1, 1, 2),
    ],
    "KS_59_3_02": [
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (0, 0, 1, 0),
        (-2, 0, -1, 0),
        (-2, -1, 0, 0),
        (1, 1, 1, 2),
        (-3, -1, -1, -2),
    ],
}


def _load_gate() -> dict[str, object]:
    return json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))


def _write_json(path: Path, payload: object) -> None:
    path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def _sample_headroom() -> dict[str, float | None]:
    cpu_idle = None
    mem_free = None
    try:
        top_out = subprocess.check_output(["top", "-l", "1", "-n", "0"], text=True, timeout=10)
        m = re.search(r"([0-9.]+)%\s+idle", top_out)
        if m:
            cpu_idle = float(m.group(1))
    except Exception:
        pass
    try:
        mp_out = subprocess.check_output(["memory_pressure"], text=True, timeout=10)
        m = re.search(r"System-wide memory free percentage:\s*([0-9.]+)%", mp_out)
        if m:
            mem_free = float(m.group(1))
    except Exception:
        pass
    return {"cpu_idle_pct": cpu_idle, "memory_free_pct": mem_free}


def _evaluate_surface_hit(P: ReflexivePolytope, hit: dict[str, object]) -> dict[str, object]:
    """Certify FRST, exact surface invariants (P2, dP1, or F0), point-contraction, and all 15 orientifolds."""
    s = int(hit["ray"])
    fam = str(hit["type"])
    if fam == "P2":
        exp_r, exp_s3, exp_c2 = 1, 9, -6
    elif fam in ("dP1", "F0"):
        exp_r, exp_s3, exp_c2 = 2, 8, -4
    else:
        raise ValueError(f"Unsupported surface family: {fam}")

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
        int(cubes[s]) == exp_s3
        and int(c2[s]) == exp_c2
        and r == exp_r
        and (npos, nneg) == (1, exp_r - 1)
        and (npos + nneg == r)
        and d_rig == P.h11 - exp_r
    )
    contraction = (
        certify_point_contraction(ring, P, cones, walls, s, idxk)
        if surface_match
        else {"status": "SKIPPED_SURFACE_MISMATCH"}
    )
    g2_ok = surface_match and contraction.get("status") == "CERTIFIED"
    orientifolds = (
        enumerate_trilayer_orientifolds(P, ring, s, fam, meet_S, cubes, c2)
        if g2_ok
        else []
    )
    g3_h21z = [o for o in orientifolds if o["g3_pass_h21_zero_eq465"]]
    fan_key = json.dumps(sorted(sorted(c) for c in cones), separators=(",", ":"))
    return {
        "surface_type": fam,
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
        "g3_h21_zero_orientifolds": g3_h21z,
        "g3_pass_h21_zero": len(g3_h21z) > 0,
    }


def _find_eq465_parity_vectors(P: ReflexivePolytope) -> list[tuple[int, int, int, int]]:
    """Return all nonzero t in F_2^4 satisfying Moritz Eq. (4.65) even_M == odd_fi_M >= 1."""
    fi_M = [u for u, tset in P.dual_tight.items() if tset and rank_q([P.points[v] for v in tset]) == 1]
    if not fi_M:
        return []
    out = []
    for mask in range(1, 16):
        t = ((mask >> 0) & 1, (mask >> 1) & 1, (mask >> 2) & 1, (mask >> 3) & 1)
        even_M = sum(1 for m in P.dual if (sum(a * b for a, b in zip(m, t)) & 1) == 0)
        odd_fi = sum(1 for u in fi_M if (sum(a * b for a, b in zip(u, t)) & 1) == 1)
        if even_M == odd_fi and odd_fi >= 1:
            out.append(t)
    return out


def _evaluate_trilayer_candidate(
    pid: str,
    P: ReflexivePolytope,
    tri: dict[str, object],
    scr: dict[str, object],
) -> dict[str, object]:
    """Certify P2, dP1, and F0 (explicitly prioritizing O7-disjoint F0 stars!) on a trilayer polytope."""
    b2_id = canonical_b2_vertex_hash_id(P.h11, P.h21, P.normals)
    eq_ts = _find_eq465_parity_vectors(P)
    o7_sets = [
        {i for i in P.active if parity_bits(P.points[i]) == t}
        for t in eq_ts
    ]

    def _is_o7_disj(h: dict[str, object]) -> bool:
        st = {h["ray"]} | set(h["star_verts"])
        return any(not (st & o7s) for o7s in o7_sets) if o7_sets else False

    family_results: dict[str, dict[str, object] | None] = {"P2": None, "dP1": None, "F0": None}
    o7_disj_counts: dict[str, int] = {}

    for fam, key, max_trials in (("P2", "p2_hits", 6), ("F0", "f0_hits", 6), ("dP1", "dp1_hits", 4)):
        zd = [h for h in scr[key] if h["zero_deficit"]]
        disj_zd = [h for h in zd if _is_o7_disj(h)]
        o7_disj_counts[fam] = len(disj_zd)
        # Prioritize O7-disjoint hits first, then diverse distinct rays across faces
        ordered = disj_zd + [h for h in zd if h not in disj_zd]
        trials: list[dict[str, object]] = []
        seen_keys: set[tuple[int, tuple[int, ...]]] = set()
        seen_rays: set[int] = set()
        # Pass 1: distinct rays (up to 4)
        for h in ordered:
            k = (int(h["ray"]), tuple(sorted(h["star_verts"])))
            if h["ray"] not in seen_rays and k not in seen_keys and len(trials) < min(4, max_trials):
                trials.append(h)
                seen_rays.add(int(h["ray"]))
                seen_keys.add(k)
        # Pass 2: allow second star on same ray up to max_trials (important for localized NOT_BIG rays)
        for h in ordered:
            k = (int(h["ray"]), tuple(sorted(h["star_verts"])))
            if k not in seen_keys and len(trials) < max_trials:
                trials.append(h)
                seen_keys.add(k)

        best_fam = None
        for hit in trials:
            try:
                rec = _evaluate_surface_hit(P, hit)
            except Exception as exc:
                rec = {
                    "surface_type": fam,
                    "target_ray": int(hit["ray"]),
                    "g2_pass": False,
                    "g3_pass_h21_zero": False,
                    "g3_h21_zero_orientifolds": [],
                    "error": str(exc),
                }
            has_o7_disj = any(
                len(o["o7_meeting_S"]) == 0 and not o["s_is_o7"]
                for o in rec.get("g3_h21_zero_orientifolds", [])
            )
            has_full_disj = any(o["o_plane_disjoint_S"] for o in rec.get("g3_h21_zero_orientifolds", []))
            score = (
                bool(has_full_disj),
                bool(has_o7_disj),
                bool(rec.get("g3_pass_h21_zero")),
                bool(rec.get("g2_pass")),
            )
            if best_fam is None or score > best_fam[0]:
                best_fam = (score, rec)
            if has_full_disj or (rec.get("g3_pass_h21_zero") and (fam != "F0" or has_o7_disj or len(disj_zd) == 0)):
                break
        family_results[fam] = best_fam[1] if best_fam is not None else None

    # Pick overall primary record (prefer P2 CERTIFIED_H3_MINUS for cleanest rank-1 B2 handoff, else F0, else dP1)
    g2_fams = [f for f in ("P2", "F0", "dP1") if family_results[f] and family_results[f].get("g2_pass")]
    g3_fams = [f for f in ("P2", "F0", "dP1") if family_results[f] and family_results[f].get("g3_pass_h21_zero")]
    primary_fam = (g3_fams[0] if g3_fams else (g2_fams[0] if g2_fams else "P2"))
    primary = family_results[primary_fam] or {"surface_type": primary_fam, "g2_pass": False, "g3_pass_h21_zero": False}

    f0_rec = family_results["F0"]
    has_o7_disj_f0 = bool(
        f0_rec
        and f0_rec.get("g3_pass_h21_zero")
        and any(len(o["o7_meeting_S"]) == 0 and not o["s_is_o7"] for o in f0_rec["g3_h21_zero_orientifolds"])
    )
    has_full_o_disj = any(
        family_results[f]
        and any(o["o_plane_disjoint_S"] for o in family_results[f].get("g3_h21_zero_orientifolds", []))
        for f in ("P2", "F0", "dP1")
    )

    out: dict[str, object] = {
        "polytope_id": pid,
        "b2_vertex_hash_id": b2_id,
        "h11": P.h11,
        "h21": P.h21,
        "trilayer_info": tri,
        "stage1_counts": {
            "p2_strict_ready": scr["p2_strict_ready"],
            "dp1_zero_deficit": scr["dp1_zero_deficit"],
            "f0_zero_deficit": scr["f0_zero_deficit"],
            "o7_disjoint_stars_by_family": o7_disj_counts,
        },
        "g2_families_certified": g2_fams,
        "g3_h21_zero_families_certified": g3_fams,
        "g2_pass": len(g2_fams) > 0,
        "g3_pass_h21_zero": len(g3_fams) > 0,
        "has_o7_disjoint_f0": has_o7_disj_f0,
        "has_full_o_plane_disjoint_S": has_full_o_disj,
        "primary_surface_type": primary_fam,
        "family_results": family_results,
    }

    if out["g3_pass_h21_zero"]:
        best_o = max(
            primary["g3_h21_zero_orientifolds"],
            key=lambda o: (1 if o["o_plane_disjoint_S"] else 0, 1 if len(o["o7_meeting_S"]) == 0 else 0, o["L_budget_float"], o["e3_condenser_count"]),
        )
        out["best_orientifold"] = best_o
        out["L_budget"] = best_o["L_budget"]
        out["L_budget_float"] = best_o["L_budget_float"]
        out["b2_schema_v2"] = format_b1b_b2_schema_v2(
            pid, P, primary_fam, best_o, tri, str(primary["fan_sha256"]), int(primary["target_ray"])
        )
        # Also format F0 O7-disjoint secondary mark if present!
        if has_o7_disj_f0 and f0_rec is not None:
            best_f0_o = next(
                o for o in f0_rec["g3_h21_zero_orientifolds"]
                if len(o["o7_meeting_S"]) == 0 and not o["s_is_o7"]
            )
            out["f0_o7_disjoint_mark"] = format_b1b_b2_schema_v2(
                f"{pid}_F0", P, "F0", best_f0_o, tri, str(f0_rec["fan_sha256"]), int(f0_rec["target_ray"])
            )
    else:
        L_naive = Fraction(2 + P.h11 + P.h21, 2)
        out["L_budget"] = str(L_naive)
        out["L_budget_float"] = float(L_naive)
    return out


def _run_g1_controls(gate: dict[str, object], cache_dir: Path) -> tuple[str, dict[str, object]]:
    ctrl_spec = gate["regression_controls"]
    out: dict[str, object] = {}
    all_ok = True

    for key, mmns_name in (("orome_AdS", "orome"), ("aule_AdS", "aule")):
        exp = ctrl_spec[key]
        raw = load_mmns_control(cache_dir, mmns_name)
        P = ReflexivePolytope(raw["points"], raw["dual_points"])
        scr = screen_2face_p2_and_dp1(P, condenser_rays=raw["pure_rigids_AdS"], find_dp1=False, find_f0=False)
        h_map = {i: raw["heights_AdS"][i] for i in P.active}
        cones, _w, _v = star_triangulation_certified(P.points, h_map, P.active, P.normals)
        ring = IntersectionRing(P.points, cones)
        cubes = {s: ring.kappa(s, s, s) for s in P.active}
        c2 = {s: ring.c2_dot(s) for s in P.active}
        sum_chi = int(sum((cubes[s] + c2[s] for s in raw["o7_rays"]), Fraction(0)))
        implied_o3 = int(2 * (2 + P.h11 + P.h21) - sum_chi)
        ok = (
            (P.h11, P.h21) == (exp["h11"], exp["h21"])
            and scr["p2_triangles"] == exp["p2_triangles"]
            and scr["p2_strict_ready"] == exp["p2_strict_ready"]
            and sum_chi == exp["sum_chi_O7"]
            and implied_o3 == exp["N_O3"]
        )
        all_ok = all_ok and ok
        out[key] = {"passed": ok, "h11": P.h11, "h21": P.h21, "sum_chi_O7": sum_chi, "N_O3": implied_o3}
        print(f"[B1b][G1] {key}: pass={ok} chiO7={sum_chi} O3={implied_o3}", flush=True)

    for key in ("KS_75_3_08", "KS_59_3_02"):
        exp = ctrl_spec[key]
        Pm = ReflexivePolytope.from_vertices(B1_CONTROL_DUALS[key])
        P = ReflexivePolytope.from_vertices(Pm.normals)
        b2_id = canonical_b2_vertex_hash_id(P.h11, P.h21, P.normals)
        tri = check_moritz_trilayer_exact(P)
        scr = screen_2face_p2_and_dp1(P, find_dp1=False, find_f0=False)
        rec = None
        seen_r: set[int] = set()
        for hit in (h for h in scr["p2_hits"] if h["zero_deficit"]):
            if hit["ray"] in seen_r:
                continue
            seen_r.add(int(hit["ray"]))
            cand = _evaluate_surface_hit(P, hit)
            rec = cand
            if cand["g3_pass_h21_zero"]:
                break
            if len(seen_r) >= 8:
                break
        assert rec is not None
        n_h21z = len(rec["g3_h21_zero_orientifolds"])
        ok = (
            b2_id == exp["b2_vertex_hash_id"]
            and (P.h11, P.h21) == (exp["h11"], exp["h21"])
            and tri["mirror_lattice_index"] == exp["mirror_lattice_index"]
            and tri["is_moritz_trilayer"]
            and rec["g3_pass_h21_zero"]
            and n_h21z == exp["certified_h3_minus_orientifolds"]
            and rec["g3_h21_zero_orientifolds"][0]["L_budget"] == exp["L_budget"]
        )
        all_ok = all_ok and ok
        out[key] = {
            "passed": ok,
            "b2_vertex_hash_id": b2_id,
            "mirror_lattice_index": tri["mirror_lattice_index"],
            "certified_h3_minus_orientifolds": n_h21z,
            "L_budget": rec["g3_h21_zero_orientifolds"][0]["L_budget"] if n_h21z else None,
        }
        print(f"[B1b][G1] {key} ({b2_id}): pass={ok} idx_M={tri['mirror_lattice_index']} h21z_oris={n_h21z}", flush=True)

    return ("PASS" if all_ok else "FAIL"), out


def main() -> None:
    t0 = time.perf_counter()
    gate = _load_gate()
    sl = gate["trilayer_target_slice"]
    cache_dir = Path(sl["cache_dir"])
    cache_dir.mkdir(parents=True, exist_ok=True)
    ledger: list[dict[str, object]] = []

    def log_step(stage: str, dt: float, notes: str) -> None:
        hr = _sample_headroom()
        ledger.append(
            {
                "stage": stage,
                "wall_seconds": round(dt, 3),
                "cpu_idle_pct": hr["cpu_idle_pct"],
                "memory_free_pct": hr["memory_free_pct"],
                "notes": notes,
            }
        )

    # ---- G0: Lean 4.36.0
    s0 = time.perf_counter()
    lean_st = verify_lean(write_status=True)
    g0_grade = (
        "PASS"
        if (
            lean_st["compiled"]
            and lean_st["warnings"] == 0
            and lean_st["sorry"] == 0
            and lean_st["theorems_count"] >= gate["gates"]["G0_lean_trilayer_f0"]["min_theorems"]
            and lean_st["mutations_rejected"] >= gate["gates"]["G0_lean_trilayer_f0"]["min_mutations_rejected"]
        )
        else "FAIL"
    )
    log_step("G0_lean", time.perf_counter() - s0, f"theorems={lean_st['theorems_count']}, mut={lean_st['mutations_rejected']}")
    print(f"[B1b][G0] grade={g0_grade} theorems={lean_st['theorems_count']} mut={lean_st['mutations_rejected']}", flush=True)

    # ---- G1: Regression controls
    s1 = time.perf_counter()
    g1_grade, g1_details = _run_g1_controls(gate, cache_dir)
    log_step("G1_controls", time.perf_counter() - s1, f"grade={g1_grade}")

    # ---- Stage 1: Header-filtered favorable torsion-free Moritz trilayer scan
    s2 = time.perf_counter()
    hodge_rows = load_hodge_pairs(cache_dir)
    manifest: dict[str, dict[str, object]] = {}

    seen_b2_ids: set[str] = set()
    stage1_rows: list[dict[str, object]] = []
    tf_candidates: list[tuple[str, ReflexivePolytope, dict[str, object]]] = []
    cgi_scanned = 0
    lM_ge_count = 0
    fav_trilayer_count = 0
    engine_errors: list[str] = []

    def _register_polytope(pid: str, P: ReflexivePolytope, Pm: ReflexivePolytope, source_tag: str) -> None:
        nonlocal fav_trilayer_count
        b2_id = canonical_b2_vertex_hash_id(P.h11, P.h21, P.normals)
        if b2_id in seen_b2_ids:
            return
        seen_b2_ids.add(b2_id)
        tri = check_moritz_trilayer_exact(P)
        is_fav_both = bool(P.favorable and Pm.favorable)
        if is_fav_both and tri["is_moritz_trilayer"]:
            fav_trilayer_count += 1
        row = {
            "polytope_id": pid,
            "b2_vertex_hash_id": b2_id,
            "source": source_tag,
            "h11": P.h11,
            "h21": P.h21,
            "lM": len(P.dual),
            "favorable_X": P.favorable,
            "favorable_mirror": Pm.favorable,
            "facet_interior_M": tri["facet_interior_count_M"],
            "trilayer_axes": tri["trilayer_axes_count"],
            "mirror_lattice_index": tri["mirror_lattice_index"],
            "primal_lattice_index": tri["primal_lattice_index"],
            "torsion_free_eligible": bool(is_fav_both and tri["is_moritz_trilayer"] and tri["mirror_torsion_free"]),
            "g2_status": "PENDING" if (is_fav_both and tri["is_moritz_trilayer"] and tri["mirror_torsion_free"]) else "FILTERED",
            "g3_status": "PENDING" if (is_fav_both and tri["is_moritz_trilayer"] and tri["mirror_torsion_free"]) else "SKIPPED",
        }
        stage1_rows.append(row)
        if row["torsion_free_eligible"]:
            tf_candidates.append((pid, P, tri))

    # 1a. Anchor torsion-free seed from frozen gate
    seed_cfg = sl["anchor_torsion_free_seed"]
    Pm_seed = ReflexivePolytope.from_vertices([tuple(int(x) for x in v) for v in seed_cfg["dual_vertices_M"]])
    P_seed = ReflexivePolytope.from_vertices(Pm_seed.normals)
    _register_polytope("B1B_SEED_58_4", P_seed, Pm_seed, "gate_anchor_seed")
    lM_ge_count += 1

    # 1b. Scan target Hodge windows (header-filtered for lM >= h21 + 6 BEFORE ReflexivePolytope!)
    for win in sl["target_hodge_windows"]:
        h21 = int(win["h21"])
        h11_min, h11_max = int(win["h11_min"]), int(win["h11_max"])
        max_per = int(win["max_per_pair"])
        h11_list = sorted({a for a, b, _ in hodge_rows if b == h21 and h11_min <= a <= h11_max})
        for h11 in h11_list:
            raw_cgi = fetch_cgi_pair(h11, h21, max_per, sl["cgi_url_template"], cache_dir, manifest)
            entries = parse_cgi_polytopes(raw_cgi, h11, h21)
            for ent in entries:
                cgi_scanned += 1
                # Instant header filter: need lM >= h21 + 6 for Moritz trilayers!
                if int(ent["lM"]) < h21 + 6:
                    continue
                lM_ge_count += 1
                pid = f"KS_{h11}_{h21}_{ent['index_in_pair']:02d}"
                try:
                    P = ReflexivePolytope.from_cgi_entry(ent)
                    Pm = ReflexivePolytope.from_vertices(P.normals)
                except Exception as exc:
                    engine_errors.append(f"{pid}: {exc}")
                    continue
                _register_polytope(pid, P, Pm, "tuwien_cgi")

    save_manifest(cache_dir, manifest)
    log_step(
        "Stage1_Trilayer_Scan",
        time.perf_counter() - s2,
        f"cgi={cgi_scanned}, lM>=h21+6={lM_ge_count}, fav_tri={fav_trilayer_count}, tf={len(tf_candidates)}",
    )
    print(
        f"[B1b][Stage1] cgi_scanned={cgi_scanned} lM_ge={lM_ge_count} "
        f"fav_trilayers={fav_trilayer_count} torsion_free={len(tf_candidates)} errors={len(engine_errors)}",
        flush=True,
    )

    # ---- Stage 2 & Stage 3: Certify up to max_trilayer_candidates_g2 torsion-free trilayers
    s3 = time.perf_counter()
    max_g2 = int(sl["max_trilayer_candidates_g2"])
    # Anchor seed first, then highest h11 (largest L_budget!)
    tf_sorted = sorted(
        tf_candidates,
        key=lambda item: (0 if item[0] == "B1B_SEED_58_4" else 1, -item[1].h11, item[1].h21, item[0]),
    )[:max_g2]

    row_by_pid = {r["polytope_id"]: r for r in stage1_rows}
    g2_records: list[dict[str, object]] = []
    g3_survivors: list[dict[str, object]] = []
    for pid, P, tri in tf_sorted:
        scr = screen_2face_p2_and_dp1(P, find_dp1=True, find_f0=True)
        rec = _evaluate_trilayer_candidate(pid, P, tri, scr)
        g2_records.append(rec)
        row_by_pid[pid]["g2_status"] = ",".join(rec["g2_families_certified"]) if rec["g2_pass"] else "NOT_CERTIFIED"
        row_by_pid[pid]["g3_status"] = (
            "CERTIFIED_H3_MINUS" if rec["g3_pass_h21_zero"] else "NO_H21_ZERO_ORIENTIFOLD"
        )
        if rec["g3_pass_h21_zero"]:
            g3_survivors.append(rec)
        print(
            f"[B1b][Stage2/3] {pid} ({rec['b2_vertex_hash_id']}) ({P.h11},{P.h21}) "
            f"G2={rec['g2_families_certified']} G3_h21z={rec['g3_h21_zero_families_certified']} "
            f"o7_disj_F0={rec['has_o7_disjoint_f0']} full_disj={rec['has_full_o_plane_disjoint_S']} L={rec['L_budget']}",
            flush=True,
        )

    log_step(
        "Stage2_3_Contraction_Orientifold",
        time.perf_counter() - s3,
        f"tested={len(tf_sorted)}, g2={sum(1 for r in g2_records if r['g2_pass'])}, g3_h21z={len(g3_survivors)}",
    )

    # ---- Stage 4: Certified Torsion-Free Mirror + Dual-ID B2 Handoff
    s4 = time.perf_counter()
    max_h = int(sl["max_b2_handoff_candidates"])
    ranked_g3 = sorted(
        g3_survivors,
        key=lambda r: (
            0 if r["has_full_o_plane_disjoint_S"] else 1,
            0 if r["has_o7_disjoint_f0"] else 1,
            -r["L_budget_float"],
            r["h21"],
            r["b2_vertex_hash_id"],
        ),
    )[:max_h]

    pid_to_P = {pid: P for pid, P, _ in tf_sorted}
    b2_candidates: list[dict[str, object]] = []
    for rec in ranked_g3:
        pid = rec["polytope_id"]
        P = pid_to_P[pid]
        mir = extract_mirror_geometry(P)
        entry = dict(rec["b2_schema_v2"])
        entry.update(
            {
                "L_budget_float": rec["L_budget_float"],
                "g2_families_certified": rec["g2_families_certified"],
                "g3_h21_zero_families_certified": rec["g3_h21_zero_families_certified"],
                "has_o7_disjoint_f0": rec["has_o7_disjoint_f0"],
                "f0_o7_disjoint_mark": rec.get("f0_o7_disjoint_mark"),
                "primal_vertices": [list(P.points[i]) for i in P.vertices],
                "trilayer_info": rec["trilayer_info"],
                "recommended_orientifold": rec["best_orientifold"],
                "mirror_geometry": mir,
            }
        )
        b2_candidates.append(entry)
        print(
            f"[B1b][Stage4] Mirror ready for {pid} ({entry['b2_vertex_hash_id']}): "
            f"det={mir['divisor_basis_elim_det']} c2={mir['c2_tilde']} mori={len(mir['ambient_mori_generators'])} L={entry['L_budget']}",
            flush=True,
        )

    log_step("Stage4_B2_Dual_ID_Handoff", time.perf_counter() - s4, f"exported={len(b2_candidates)}")

    # ---- Strictly grade-driven verdict
    g2_pass_count = sum(1 for r in g2_records if r["g2_pass"])
    g3_pass_count = len(g3_survivors)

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
    elif len(b2_candidates) == len(ranked_g3) and len(b2_candidates) >= 1 and all(
        c["mirror_lattice_index"] == 1 and c["mirror_geometry"]["divisor_basis_elim_det"] == 1
        for c in b2_candidates
    ):
        g4_grade = "PASS"
    else:
        g4_grade = "FAIL"

    grades = {
        "G0_lean_trilayer_f0": g0_grade,
        "G1_controls": g1_grade,
        "G2_torsion_free_contraction": g2_grade,
        "G3_torsion_free_h21_zero_fi": g3_grade,
        "G4_b2_dual_id_handoff": g4_grade,
    }
    verdict_obj = compute_verdict(grades)

    catalog_summary = {
        "stage1_cgi_scanned": cgi_scanned,
        "stage1_lM_ge_h21_plus_6": lM_ge_count,
        "stage1_unique_lM_ge_polytopes": len(stage1_rows),
        "stage1_favorable_trilayers": fav_trilayer_count,
        "stage1_torsion_free_trilayers": len(tf_candidates),
        "stage2_tested": len(tf_sorted),
        "stage2_g2_certified": g2_pass_count,
        "stage2_f0_certified": sum(1 for r in g2_records if "F0" in r["g2_families_certified"]),
        "stage3_g3_certified_h21_zero": g3_pass_count,
        "stage3_o7_disjoint_f0_survivors": sum(1 for r in g3_survivors if r["has_o7_disjoint_f0"]),
        "stage3_full_o_plane_disjoint_survivors": sum(1 for r in g3_survivors if r["has_full_o_plane_disjoint_S"]),
        "stage4_b2_handoff_count": len(b2_candidates),
        "engine_errors_count": len(engine_errors),
    }

    results_payload = {
        "schema_version": "wave25-b1b-results-v1",
        "track": gate["track"],
        "lane": gate["lane"],
        "base_commit": gate["base_commit"],
        "verdict": verdict_obj,
        "lean_status": lean_st,
        "g1_controls": g1_details,
        "catalog_summary": catalog_summary,
        "g2_records": g2_records,
        "g3_survivors": g3_survivors,
        "engine_errors": engine_errors,
        "total_wall_seconds": round(time.perf_counter() - t0, 3),
        "remote_spend_usd": 0.0,
    }

    fig_dir = HERE / "figures"
    results_payload["figures"] = make_b1b_summary_figure(results_payload, fig_dir)

    _write_json(HERE / "results.json", results_payload)

    b2_handoff = {
        "schema_version": "wave25-b1b-to-b2-handoff-v1",
        "b2_schema_version_compatible": "wave25_B2_ks_pfv_chirality_v2",
        "producer_lane": "B1b",
        "consumer_lane": "B2",
        "verdict": verdict_obj["verdict"],
        "b2_handoff_ready": verdict_obj["b2_handoff_ready"],
        "candidates_count": len(b2_candidates),
        "certified_h3_minus_torsion_free_count": len(b2_candidates),
        "o7_disjoint_f0_count": sum(1 for c in b2_candidates if c["has_o7_disjoint_f0"]),
        "candidates": b2_candidates,
    }
    _write_json(HERE / "b1b_to_b2_handoff.json", b2_handoff)

    b1b_handoff = {
        "schema_version": "wave25-b1b-handoff-v1",
        "track": gate["track"],
        "lane": "B1b",
        "base_commit": gate["base_commit"],
        "verdict": verdict_obj["verdict"],
        "gates": grades,
        "b2_handoff_ready": verdict_obj["b2_handoff_ready"],
        "lean_theorems_count": lean_st["theorems_count"],
        "lean_mutations_rejected": lean_st["mutations_rejected"],
        "controls_passed_count": sum(1 for v in g1_details.values() if v["passed"]),
        "controls_total_count": len(g1_details),
        "stage1_cgi_scanned": catalog_summary["stage1_cgi_scanned"],
        "stage1_favorable_trilayers": catalog_summary["stage1_favorable_trilayers"],
        "stage1_torsion_free_trilayers": catalog_summary["stage1_torsion_free_trilayers"],
        "stage2_g2_certified": catalog_summary["stage2_g2_certified"],
        "stage2_f0_certified": catalog_summary["stage2_f0_certified"],
        "stage3_g3_certified_h21_zero": catalog_summary["stage3_g3_certified_h21_zero"],
        "stage3_o7_disjoint_f0_survivors": catalog_summary["stage3_o7_disjoint_f0_survivors"],
        "stage3_full_o_plane_disjoint_survivors": catalog_summary["stage3_full_o_plane_disjoint_survivors"],
        "stage4_b2_handoff_count": catalog_summary["stage4_b2_handoff_count"],
        "top_b2_vertex_hash_ids": [c["b2_vertex_hash_id"] for c in b2_candidates],
        "max_L_budget_g3": max((c["L_budget_float"] for c in b2_candidates), default=0.0),
        "remote_spend_usd": 0.0,
    }
    _write_json(HERE / "wave25_b1b_handoff.json", b1b_handoff)

    with (HERE / "trilayer_catalog.tsv").open("w", encoding="utf-8", newline="") as fh:
        cols = [
            "polytope_id", "b2_vertex_hash_id", "source", "h11", "h21", "lM",
            "favorable_X", "favorable_mirror", "facet_interior_M", "trilayer_axes",
            "mirror_lattice_index", "primal_lattice_index", "torsion_free_eligible",
            "g2_status", "g3_status",
        ]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for row in stage1_rows:
            w.writerow(row)

    with (HERE / "compute_ledger.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["stage", "wall_seconds", "cpu_idle_pct", "memory_free_pct", "notes"], delimiter="\t")
        w.writeheader()
        for row in ledger:
            w.writerow(row)

    print(
        f"[B1b][DONE] verdict={verdict_obj['verdict']} tf={len(tf_candidates)} "
        f"G2={g2_pass_count} F0={catalog_summary['stage2_f0_certified']} "
        f"G3_h21z={g3_pass_count} o7_disj_F0={catalog_summary['stage3_o7_disjoint_f0_survivors']} "
        f"B2_exported={len(b2_candidates)} wall={results_payload['total_wall_seconds']:.1f}s",
        flush=True,
    )


if __name__ == "__main__":
    main()
