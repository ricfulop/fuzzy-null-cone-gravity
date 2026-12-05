"""Stage 1 orchestrator: DKMMR/MMNS controls + live KS favorable small-h21 PFV scan (v2)."""

from __future__ import annotations

import json
import os
import time
from hashlib import sha256
from pathlib import Path
from typing import Any

from ks_fetch import fetch_ks_slice, parse_ks_text
from pfv_engine import run_published_controls, search_pfv_bounded
from toric_mirror import ReflexivePair, build_mirror_period_geometry
from verdict import controls_grade, stage1_verdict

ROOT = Path(__file__).resolve().parent
DOWNLOAD_DIR = ROOT / "downloads"
PERIOD_SOURCE = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
    "wave24-track24k-k3a-rho-r-orome-pfv-and-quiver-2026-12-04/inputs/period_geometry.json"
)
CONTROLS_LOCAL = ROOT / "inputs" / "published_controls.json"


def _write_json(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, indent=2, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")


def _ensure_controls() -> tuple[dict[str, Any], str]:
    if not CONTROLS_LOCAL.exists():
        raw = json.loads(PERIOD_SOURCE.read_text(encoding="utf-8"))
        dk = raw["dkmmr"]
        om = raw["orome"]
        minimal = {
            "dkmmr": {
                "source": "arXiv:2107.09064 Sec. 6.1 (audited in X24G)",
                "cubic": dk["cubic"],
                "c2": dk["c2"],
                "cone_normals": dk["cone_normals"],
                "M": dk["M"],
                "K": dk["K"],
                "L": dk["L"],
                "ncf": 0,
            },
            "orome": {
                "source": "arXiv:2406.13751 Sec. 5.5 (published single-flux regression only)",
                "cubic": om["cubic"],
                "c2": om["c2"],
                "cone_normals": om["cone_normals"] + om["curve_normals"],
                "M": om["M"],
                "K": om["K"],
                "L_published": 50,
                "ncf": om["ncf"],
            },
        }
        _write_json(CONTROLS_LOCAL, minimal)
    data = json.loads(CONTROLS_LOCAL.read_text(encoding="utf-8"))
    digest = sha256(CONTROLS_LOCAL.read_bytes()).hexdigest()
    return data, digest


def run_stage1() -> dict[str, Any]:
    t0 = time.perf_counter()
    gate = json.loads((ROOT / "design_gate.json").read_text(encoding="utf-8"))
    gate_sha = sha256((ROOT / "design_gate.json").read_bytes()).hexdigest()

    load1 = os.getloadavg()[0]
    if load1 >= gate["compute_budget"]["load_1min_ceiling"]:
        raise RuntimeError(
            f"1-min load {load1:.2f} exceeds ceiling {gate['compute_budget']['load_1min_ceiling']}"
        )

    # 1. Run all 7 frozen controls FIRST
    ctrl_data, ctrl_sha = _ensure_controls()
    ctrl_out = run_published_controls(ctrl_data["dkmmr"], ctrl_data["orome"])
    c_grade = controls_grade(ctrl_out["grades"])
    print("CONTROLS:", ctrl_out["grades"], "->", c_grade, flush=True)
    if c_grade != "PASS":
        raise RuntimeError(f"Controls failed before catalog scan: {ctrl_out['grades']}")

    # 2. Fetch live TU Wien favorable small-h21 KS slices (h21 in {2, 3, 4})
    cfg = gate["stage1_pfv_engine"]["catalog_cohort"]
    boxes = gate["stage1_pfv_engine"]["search_box_by_h21"]
    excluded_hodge_pairs = {(113, 5), (51, 7), (81, 5), (214, 4), (93, 5), (150, 8)}

    sources_rows = [
        "source_id\turl_or_path\tsha256\tnotes",
        f"published_pfv_controls\tinputs/published_controls.json\t{ctrl_sha}\tDKMMR Sec 6.1 (2107.09064) and MMNS orome single-flux regression (2406.13751)",
    ]

    selected_polytopes: list[dict[str, Any]] = []
    slice_stats: dict[str, Any] = {}
    total_cap = int(cfg["total_polytope_cap"])
    per_slice_cap = int(cfg["max_polytopes_per_h21_slice"])
    m_pts_cap = int(cfg["mirror_point_cap_for_exact_frst"])

    for h21 in cfg["h21_slices"]:
        fetch_lim = 250 if h21 == 2 else 400
        raw_path, url, digest = fetch_ks_slice(h21=h21, limit=fetch_lim, download_dir=DOWNLOAD_DIR)
        sources_rows.append(
            f"ks_slice_h21_{h21}\t{url}\t{digest}\tLive TU Wien KS HTTPS query (L={fetch_lim})"
        )
        recs = parse_ks_text(raw_path.read_text(encoding="utf-8", errors="replace"))

        n_parsed = len(recs)
        n_small_mirror = 0
        n_favorable_both = 0
        n_p2_hits = 0
        n_smooth_frst_spz = 0
        slice_selected = 0

        for rec in recs:
            if len(selected_polytopes) >= total_cap or slice_selected >= per_slice_cap:
                break
            if rec["h11_reported"] < int(cfg["h11_min"]):
                continue
            if (rec["h11_reported"], rec["h21_reported"]) in excluded_hodge_pairs:
                continue
            if rec["M_pts_reported"] > m_pts_cap or rec["N_pts_reported"] > 80:
                continue
            n_small_mirror += 1
            try:
                pair = ReflexivePair(rec["vertices_M"])
            except Exception:
                continue
            info = pair.hodge_and_favorability()
            if info["h11_X"] != rec["h11_reported"] or info["h21_X"] != rec["h21_reported"]:
                continue
            if not (info["favorable_X"] and info["favorable_mirror"]):
                continue
            n_favorable_both += 1

            p2_hits = pair.p2_two_face_triangles_on_X()
            if not p2_hits:
                continue
            n_p2_hits += 1

            geom = build_mirror_period_geometry(pair)
            if geom is None or not geom["monodromy_Sp_Z_all_pass"]:
                continue
            n_smooth_frst_spz += 1

            box = boxes[str(h21)]
            t_p = time.perf_counter()
            pfv_res = search_pfv_bounded(
                cubic=geom["cubic"],
                c2=geom["c2"],
                cone_normals=geom["mori_generators"],
                l_budget=geom["L_budget_h11minus0"],
                m_max_abs=int(box["M_max_abs"]),
                m_max_l1=int(box["M_max_L1"]),
                k_max_abs=int(box["K_max_abs"]),
                m_parity=str(box["M_parity"]),
            )
            dt_p = time.perf_counter() - t_p

            selected_polytopes.append(
                {
                    "id": rec["ks_id"],
                    "h11": info["h11_X"],
                    "h21": info["h21_X"],
                    "chi": info["chi_X"],
                    "n_points_N": info["n_points_N"],
                    "n_points_M": info["n_points_M"],
                    "vertices_M": [list(v) for v in pair.verts_M],
                    "L_budget": str(geom["L_budget_h11minus0"]),
                    "L_convention": "Lefschetz_benchmark_(2+h11+h21)/2_assuming_h11_minus=0_h21_plus=0",
                    "orientifold_flux_lattice_status": "COVERING_BENCHMARK_CONDITIONAL",
                    "p2_ray_count": len(p2_hits),
                    "p2_sample_hit": p2_hits[0],
                    "mirror_geometry": {
                        "active_rays_M": geom["active_rays_M"],
                        "basis_rays_M": geom["basis_rays_M"],
                        "eliminated_cone_M": geom["eliminated_cone_M"],
                        "frst_num_cones": geom["frst_num_cones"],
                        "frst_total_volume": geom["frst_total_volume"],
                        "frst_height_trial": geom["frst_height_trial"],
                        "cubic": geom["cubic"],
                        "c2": geom["c2"],
                        "mori_generators": geom["mori_generators"],
                        "monodromy_Sp_Z_all_pass": geom["monodromy_Sp_Z_all_pass"],
                    },
                    "search_box": box,
                    "scan_status": "COMPLETE",
                    "certified_pfv_count": pfv_res["certified_pfv_count"],
                    "pfv_summary": {
                        "m_tested_canonical": pfv_res["m_tested_canonical"],
                        "m_shift_ok": pfv_res["m_shift_ok"],
                        "m_invertible": pfv_res["m_invertible"],
                        "raw_flat_pairs": pfv_res["raw_flat_pairs"],
                        "certified_pfv_count": pfv_res["certified_pfv_count"],
                        "min_Q_PFV": pfv_res["min_Q_PFV"],
                        "max_margin_L_minus_Q": pfv_res["max_margin_L_minus_Q"],
                        "max_cone_margin": pfv_res["max_cone_margin"],
                        "elapsed_sec": round(dt_p, 4),
                    },
                    "top_pfv_by_lowest_Q": pfv_res["top_by_lowest_Q"],
                    "top_pfv_by_cone_margin": pfv_res["top_by_cone_margin"],
                }
            )
            slice_selected += 1
            print(
                f"  [{rec['ks_id']}] (h11={info['h11_X']}, h21={info['h21_X']}, L={geom['L_budget_h11minus0']}), "
                f"P2_rays={len(p2_hits)}, cones={geom['frst_num_cones']}, SpZ=PASS -> "
                f"PFVs={pfv_res['certified_pfv_count']}, min_Q={pfv_res['min_Q_PFV']}, "
                f"max_cone_margin={pfv_res['max_cone_margin']} ({dt_p:.2f}s)",
                flush=True,
            )

        slice_stats[str(h21)] = {
            "parsed": n_parsed,
            "small_mirror_precheck": n_small_mirror,
            "favorable_both": n_favorable_both,
            "p2_triangle_hits": n_p2_hits,
            "smooth_frst_and_SpZ_certified": n_smooth_frst_spz,
            "scanned_complete": slice_selected,
        }

    (ROOT / "sources.tsv").write_text("\n".join(sources_rows) + "\n", encoding="utf-8")

    expected_count = len(selected_polytopes)
    s1_verdict = stage1_verdict(
        ctrl_out["grades"],
        selected_polytopes,
        expected_cohort_count=expected_count if expected_count > 0 else 1,
    )
    total_elapsed = time.perf_counter() - t0
    out = {
        "design_gate_sha256": gate_sha,
        "controls": ctrl_out,
        "slice_stats": slice_stats,
        "expected_cohort_count": expected_count,
        "polytopes_scanned_count": len(selected_polytopes),
        "polytopes_with_pfv_count": sum(1 for p in selected_polytopes if p["certified_pfv_count"] > 0),
        "total_certified_pfv_count": sum(p["certified_pfv_count"] for p in selected_polytopes),
        "orientifold_flux_lattice_scope": "COVERING_BENCHMARK_CONDITIONAL (awaiting explicit B1 orientifold involution sigma for H^3_- certification)",
        "stage1_verdict": s1_verdict,
        "elapsed_sec": round(total_elapsed, 4),
        "load_1min_start": round(load1, 2),
        "polytopes": selected_polytopes,
    }
    _write_json(ROOT / "stage1_pfv_results.json", out)
    print(
        f"STAGE 1 DONE: verdict={s1_verdict}, scanned={out['polytopes_scanned_count']}, "
        f"with_pfv={out['polytopes_with_pfv_count']}, total_pfvs={out['total_certified_pfv_count']}, "
        f"elapsed={total_elapsed:.2f}s",
        flush=True,
    )
    return out


if __name__ == "__main__":
    run_stage1()
