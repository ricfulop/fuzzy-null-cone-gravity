"""MMNS other-chamber P2 regular FRST, isolation, condenser, and O7/FW screening pipeline."""

from fractions import Fraction
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import pickle
import tempfile
import time
import urllib.request

from toric_frst import (
    ReflexivePolytope,
    Ring,
    class_rank,
    contraction_and_isolation_cert,
    dot_int,
    enumerate_p2_triangles,
    exact_surface_screen,
    p2_ads_background_heights,
    p2_lifting_heights,
    star_triangulation_int,
    verify_p2_star_in_frst,
)

MMNS_URL = "https://raw.githubusercontent.com/AndreasSchachner/kklt_de_sitter_vacua/83c2eb2e24fddad696424cf851fb130c67321ffa/data/dS_examples/data.p"
MMNS_SHA256 = "2c1e8871bbcc6c2636599060b4ab11c1082b58a88d75db74633f1ea2c6632b84"

_ALLOWED_PICKLE = {
    ("builtins", "complex"),
    ("builtins", "slice"),
    ("numpy", "dtype"),
    ("numpy", "ndarray"),
    ("numpy._core.multiarray", "_reconstruct"),
    ("numpy._core.multiarray", "scalar"),
    ("numpy._core.numeric", "_frombuffer"),
    ("pandas.core.frame", "DataFrame"),
    ("pandas.core.internals.managers", "BlockManager"),
    ("pandas._libs.internals", "_unpickle_block"),
    ("pandas.core.indexes.base", "_new_Index"),
    ("pandas.core.indexes.base", "Index"),
    ("pandas.core.indexes.range", "RangeIndex"),
}


class _RestrictedUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        module = module.replace("numpy.core.", "numpy._core.")
        if (module, name) not in _ALLOWED_PICKLE:
            raise pickle.UnpicklingError(f"blocked pickle class {module}.{name}")
        return super().find_class(module, name)


def resolve_mmns_data(cache_dir: Path | None = None) -> Path:
    """Locate or download MMNS data.p into an untracked cache dir and verify exact SHA-256."""
    candidates = []
    if os.environ.get("MMNS_DATA_PATH"):
        candidates.append(Path(os.environ["MMNS_DATA_PATH"]))
    if cache_dir is not None:
        candidates.append(cache_dir / "data.p")
    candidates.append(Path("/private/var/folders/g7/r9xzb5952hq5_hd1xl4s79y40000gn/T/opencode/mmns_cache/data.p"))
    candidates.append(Path(tempfile.gettempdir()) / "mmns_cache_b4" / "data.p")

    for p in candidates:
        if p.exists():
            digest = hashlib.sha256(p.read_bytes()).hexdigest()
            if digest == MMNS_SHA256:
                return p

    target = candidates[-1]
    target.parent.mkdir(parents=True, exist_ok=True)
    raw = urllib.request.urlopen(MMNS_URL, timeout=120).read()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != MMNS_SHA256:
        raise ValueError(f"MMNS sha256 mismatch: {digest} != {MMNS_SHA256}")
    target.write_bytes(raw)
    return target


def load_mmns_dataframe(cache_dir: Path | None = None):
    p = resolve_mmns_data(cache_dir)
    raw = gzip.decompress(p.read_bytes())
    return _RestrictedUnpickler(io.BytesIO(raw)).load()


def check_runtime_guards(est_rss_mb: float = 400.0):
    """Check Linux MemAvailable (Spark) and macOS headroom gate (#668, fail-closed per #1224)."""
    import math
    import re
    import subprocess

    meminfo = Path("/proc/meminfo")
    mem_avail_mb = None
    if meminfo.exists():
        for line in meminfo.read_text().splitlines():
            if line.startswith("MemAvailable:"):
                kb = int(line.split()[1])
                mem_avail_mb = kb / 1024.0
                if not math.isfinite(mem_avail_mb) or mem_avail_mb < 2.0 * est_rss_mb:
                    raise RuntimeError(f"MemAvailable {mem_avail_mb:.1f} MB < 2x est RSS {2*est_rss_mb:.1f} MB")
                break
        if mem_avail_mb is None:
            raise RuntimeError("Linux /proc/meminfo missing MemAvailable reading")
    load1 = os.getloadavg()[0] if hasattr(os, "getloadavg") else 0.0
    mem_free_pct = None
    cpu_idle_pct = None
    if os.uname().sysname == "Darwin":
        mp = subprocess.run(["memory_pressure", "-Q"], capture_output=True, text=True)
        if mp.returncode != 0:
            raise RuntimeError(f"macOS memory_pressure failed with exit {mp.returncode}")
        m_mem = re.search(r"System-wide memory free percentage:\s*(\d+(?:\.\d+)?)%", mp.stdout)
        if not m_mem:
            raise RuntimeError("macOS memory_pressure output missing free percentage")
        mem_free_pct = float(m_mem.group(1))
        if not math.isfinite(mem_free_pct) or mem_free_pct < 25.0:
            raise RuntimeError(f"macOS memory_pressure free {mem_free_pct:.1f}% < 25.0% guard")

        tp = subprocess.run(["top", "-l", "1", "-n", "0"], capture_output=True, text=True)
        if tp.returncode != 0:
            raise RuntimeError(f"macOS top failed with exit {tp.returncode}")
        m_cpu = re.search(r"(\d+(?:\.\d+)?)%\s*idle", tp.stdout)
        if not m_cpu:
            raise RuntimeError("macOS top output missing CPU idle percentage")
        cpu_idle_pct = float(m_cpu.group(1))
        if not math.isfinite(cpu_idle_pct) or cpu_idle_pct < 15.0:
            raise RuntimeError(f"macOS CPU idle {cpu_idle_pct:.1f}% < 15.0% guard")
    return {
        "load_1min": round(load1, 2),
        "mem_avail_mb": mem_avail_mb,
        "mac_mem_free_pct": mem_free_pct,
        "mac_cpu_idle_pct": cpu_idle_pct,
    }


def run_stage0_calibration(df, gate: dict) -> dict:
    """Verify polytope Hodge numbers, published O7/O3 budgets, strict-ready P2 counts, and published r>=2 controls."""
    controls = []
    poly_cache = {}
    for spec in gate["cohort"]:
        name = spec["name"]
        row = df.loc[df["name"] == name].iloc[0]
        pts = [tuple(int(x) for x in p) for p in row["points"]]
        dual = [tuple(int(x) for x in p) for p in row["dual points"]]
        P = ReflexivePolytope(pts, dual)
        h11c, h21c = P.hodge()
        assert (h11c, h21c) == (int(row["h11"]), int(row["h21"])) == (spec["h11"], spec["h21"])
        op = sorted(int(i) for i in row["pure rigids AdS"])
        o7s = sorted(int(i) for i in row["O7s"])
        o3_sum = sum(int(a[3]) for a in row["O3s"])
        M_vec = [int(x) for x in row["M vector"]]
        K_vec = [int(x) for x in row["K vector"]]
        Q_flux = -Fraction(sum(m * k for m, k in zip(M_vec, K_vec)), 2)
        L_budget = Fraction(2 + h11c + h21c, 2)

        # Verify published AdS FRST realizes P2 rays only with r >= 2 (negative control)
        h_ads = {i: int(row["heights AdS"][i]) for i in P.active}
        cones_ads, _ = star_triangulation_int(P, h_ads)
        ring_ads = Ring(P.points, cones_ads)

        p2_tris = enumerate_p2_triangles(P, op, h11c)
        strict_tris = [t for t in p2_tris if t["strict_ready"]]
        assert len(strict_tris) == spec["strict_ready_p2_expected"], (
            f"{name}: expected {spec['strict_ready_p2_expected']}, got {len(strict_tris)}"
        )

        # Check ALL strict-ready P2-interior rays in published AdS chamber (exhaustive r >= 2 negative control)
        from toric_frst import rank_q

        strict_rays = sorted({t["ray"] for t in strict_tris})
        ads_ranks = []
        ads_s3s = []
        for r in strict_rays:
            idx = [r] + ring_ads.neighbours(r)
            G_ads = [[ring_ads.kappa(i, j, r) for j in idx] for i in idx]
            keep = [a for a in range(len(idx)) if any(G_ads[a][b] for b in range(len(idx)))]
            rk = rank_q([[G_ads[a][b] for b in keep] for a in keep]) if keep else 0
            ads_ranks.append(rk)
            ads_s3s.append(int(ring_ads.kappa(r, r, r)))
        sample_ray = strict_tris[0]["ray"]
        r_ads = ads_ranks[strict_rays.index(sample_ray)]
        ads_p2_realized = sum(1 for rk, s3 in zip(ads_ranks, ads_s3s) if rk == 1 and s3 == 9)
        assert min(ads_ranks) >= 2 and ads_p2_realized == 0, (
            f"Expected all published AdS strict rays to have rank_G >= 2, got min={min(ads_ranks)}, p2={ads_p2_realized}"
        )

        poly_cache[name] = {
            "P": P,
            "op": op,
            "o7s": o7s,
            "o3_sum": o3_sum,
            "h_ads": h_ads,
            "h11": h11c,
            "h21": h21c,
            "Q_flux": str(Q_flux),
            "L_budget": str(L_budget),
            "strict_tris": strict_tris,
            "all_p2_count": len(p2_tris),
        }
        controls.append({
            "name": name,
            "h11": h11c,
            "h21": h21c,
            "n_active": len(P.active),
            "n_pure_rigid_AdS": len(op),
            "all_p2_triangles": len(p2_tris),
            "strict_ready_p2_triangles": len(strict_tris),
            "ads_strict_rays_checked": len(strict_rays),
            "ads_min_rank_G": min(ads_ranks),
            "ads_max_rank_G": max(ads_ranks),
            "ads_max_S3": max(ads_s3s),
            "ads_p2_realized_count": ads_p2_realized,
            "published_AdS_sample_ray": sample_ray,
            "published_AdS_sample_rank_G": r_ads,
            "L_budget": str(L_budget),
            "Q_literal": str(Q_flux),
            "O3_given": o3_sum,
        })
    return {
        "status": "PASS",
        "controls": controls,
        "poly_cache": poly_cache,
    }


def run_stage1_and_stage2(stage0: dict, report=None) -> dict:
    """Screen all 649 strict-ready P2 triangles across aule, orome, manwe with variants 0 and 1."""
    poly_cache = stage0["poly_cache"]
    total_tris = sum(len(v["strict_tris"]) for v in poly_cache.values())
    done_tris = 0

    s1_rows = []
    by_polytope = {}
    s2_candidates = []
    s2_controls_by_poly = {name: [] for name in poly_cache}

    for name, info in poly_cache.items():
        P: ReflexivePolytope = info["P"]
        op = info["op"]
        op_set = set(op)
        o7s = info["o7s"]
        o7_set = set(o7s)
        h11 = info["h11"]
        tris = info["strict_tris"]

        stats = {
            "strict_ready_triangles": len(tris),
            "distinct_rays": len({t["ray"] for t in tris}),
            "distinct_2faces": len({tuple(t["tight_facets"]) for t in tris}),
            "frst_certified": 0,
            "p2_star_verified": 0,
            "condenser_rank_full_v0": 0,
            "condenser_rank_full_v1": 0,
            "o7_2skel_disjoint_any": 0,
            "star_4_disjoint_o7_count": sum(1 for t in tris if t["ray"] not in o7_set and not (set(t["triangle"]) & o7_set)),
            "max_d_pub_2skel": 0,
            "min_condenser_nbrs": 999,
            "s_in_o7s_count": 0,
            "max_tie_seed": 0,
        }

        for idx_t, t in enumerate(tris):
            s = t["ray"]
            tri = t["triangle"]
            t_set = P.tight[s]
            f2_set = {i for i in P.active if t_set <= P.tight[i]}

            best_variant = None
            best_dp = -1
            variant_summaries = {}

            # Variant 0 & Variant 1: distinct strictly-convex quadratic perturbations off F2
            for var in (0, 1):
                cones = walls = None
                for tie_seed in range(8):
                    h = p2_lifting_heights(P, s, tri, variant=var, op_set=op_set, tie_seed=tie_seed)
                    try:
                        cones, walls = star_triangulation_int(P, h)
                        stats["max_tie_seed"] = max(stats["max_tie_seed"], tie_seed)
                        break
                    except ValueError:
                        if tie_seed == 7:
                            raise
                ok_star, nbrs = verify_p2_star_in_frst(cones, s, tri)
                f2_nbrs = set(nbrs) & f2_set
                ok_p2_2face = ok_star and (f2_nbrs == set(tri))
                surf = exact_surface_screen(P, cones, s, op, o7s)
                ok_p2_full = ok_p2_2face and (surf["S3"] == 9 and surf["c2S"] == -6 and surf["rank_G"] == 1)

                variant_summaries[var] = {
                    "ok_p2_2face": ok_p2_2face,
                    "ok_p2_full": ok_p2_full,
                    "S3": surf["S3"],
                    "c2S": surf["c2S"],
                    "rank_G": surf["rank_G"],
                    "n_nbrs": surf["n_nbrs"],
                    "n_meet": surf["n_meet"],
                    "n_cond_meet": len(surf["cond_meet"]),
                    "cond_meet": surf["cond_meet"],
                    "dp_exact": surf["d_pub"],
                    "o7_hits": surf["o7_meet"],
                    "cones": cones,
                    "walls": walls,
                }
                if surf["d_pub"] > best_dp:
                    best_dp = surf["d_pub"]
                    best_variant = var

            v0 = variant_summaries[0]
            v1 = variant_summaries[1]
            vbest = variant_summaries[best_variant]

            stats["frst_certified"] += 1
            if v0["ok_p2_full"] and v1["ok_p2_full"]:
                stats["p2_star_verified"] += 1
            if v0["dp_exact"] == h11 - 1:
                stats["condenser_rank_full_v0"] += 1
            if v1["dp_exact"] == h11 - 1:
                stats["condenser_rank_full_v1"] += 1
            if not vbest["o7_hits"]:
                stats["o7_2skel_disjoint_any"] += 1
            if s in o7_set:
                stats["s_in_o7s_count"] += 1
            stats["max_d_pub_2skel"] = max(stats["max_d_pub_2skel"], best_dp)
            stats["min_condenser_nbrs"] = min(stats["min_condenser_nbrs"], vbest["n_cond_meet"])

            row_summary = {
                "polytope": name,
                "tri_idx": idx_t,
                "ray": s,
                "triangle": tri,
                "barycentre": t["barycentre"],
                "s_in_o7s": s in o7_set,
                "v0_ok_p2": v0["ok_p2_full"],
                "v0_S3": v0["S3"],
                "v0_rank_G": v0["rank_G"],
                "v0_dp_exact": v0["dp_exact"],
                "v0_n_cond_meet": v0["n_cond_meet"],
                "v0_o7_hits": v0["o7_hits"],
                "v1_ok_p2": v1["ok_p2_full"],
                "v1_S3": v1["S3"],
                "v1_rank_G": v1["rank_G"],
                "v1_dp_exact": v1["dp_exact"],
                "v1_n_cond_meet": v1["n_cond_meet"],
                "v1_o7_hits": v1["o7_hits"],
                "best_variant": best_variant,
                "best_dp_exact": best_dp,
            }
            s1_rows.append(row_summary)

            # Queue ALL full-rank survivors for exact Stage 2 Ring + contraction_cert
            if best_dp == h11 - 1:
                s2_candidates.append((name, idx_t, s, tri, best_variant, vbest["cones"], vbest["walls"]))
            # Also keep deterministic sample controls across distinct rays/2-faces (min 5 per polytope)
            seen_rays = {x[2] for x in s2_controls_by_poly[name]}
            if len(s2_controls_by_poly[name]) < 5 and (s not in seen_rays or idx_t < 5):
                s2_controls_by_poly[name].append((name, idx_t, s, tri, best_variant, vbest["cones"], vbest["walls"]))

            done_tris += 1
            if report and (done_tris % 25 == 0 or done_tris == total_tris):
                report(
                    phase="stage1_frst",
                    step=done_tris,
                    of=total_tris,
                    unit="triangles",
                    m={
                        "polytope": name,
                        "s1_full_rank_hits": len(s2_candidates),
                        "max_dp_seen": stats["max_d_pub_2skel"],
                    },
                )
        by_polytope[name] = stats

    # Build deduplicated Stage 2 checklist (all S1 full-rank hits + >= 15 deterministic sample controls)
    s2_queue = list(s2_candidates)
    seen_keys = {(x[0], x[1]) for x in s2_queue}
    for name, lst in s2_controls_by_poly.items():
        for item in lst:
            if (item[0], item[1]) not in seen_keys:
                s2_queue.append(item)
                seen_keys.add((item[0], item[1]))

    s2_results = []
    for idx_q, (name, idx_t, s, tri, var, cones, walls) in enumerate(s2_queue, start=1):
        info = poly_cache[name]
        P = info["P"]
        ring = Ring(P.points, cones)
        cert = contraction_and_isolation_cert(P, cones, walls, ring, s, info["op"], info["o7s"])
        cert["polytope"] = name
        cert["tri_idx"] = idx_t
        cert["triangle"] = tri
        cert["variant"] = var
        cert["h11_minus_1"] = info["h11"] - 1
        cert["strict_condenser_pass"] = (cert["d_pub"] == info["h11"] - 1)
        cert["p2_topology_exact"] = (cert["S3"] == 9 and cert["c2S"] == -6 and cert["chi_O"] == "1" and cert["rank_G"] == 1)
        cert["o7_disjoint_exact"] = (len(cert["o7_nonzero_pairings"]) == 0 and (s not in info["o7s"]))
        s2_results.append(cert)
        if report and (idx_q == 1 or idx_q % 10 == 0 or idx_q == len(s2_queue)):
            report(
                phase="stage2_exact",
                step=idx_q,
                of=len(s2_queue),
                unit="chambers",
                m={
                    "polytope": name,
                    "d_pub": cert["d_pub"],
                    "rank_G": cert["rank_G"],
                    "S3": cert["S3"],
                    "n_killed": len(cert["killed_surfaces"]),
                    "n_isolated_so_far": sum(1 for r in s2_results if r["isolated"]),
                    "n_o7_disjoint_so_far": sum(1 for r in s2_results if r["o7_disjoint_exact"]),
                },
            )

    n_p2_exact = sum(1 for r in s2_results if r["p2_topology_exact"])
    n_iso = sum(1 for r in s2_results if r["isolated"])
    n_disj = sum(1 for r in s2_results if r["strict_condenser_pass"])
    n_strict_iso = sum(1 for r in s2_results if r["p2_topology_exact"] and r["isolated"] and r["strict_condenser_pass"])
    n_o7_fw = sum(
        1 for r in s2_results
        if r["p2_topology_exact"] and r["isolated"] and r["strict_condenser_pass"]
        and r["o7_disjoint_exact"] and r["fw_compatible_gf2"]
    )
    n_contraction_cert = sum(1 for r in s2_results if r["contraction_status"] == "CERTIFIED")
    n_fw_compat = sum(1 for r in s2_results if r["fw_compatible_gf2"])
    n_o7_disj = sum(1 for r in s2_results if r["o7_disjoint_exact"])

    # Published AdS-background sensitivity control: 1 representative triangle per distinct 2-face
    ads_bg_rows = []
    for name, info in poly_cache.items():
        P = info["P"]
        h_ads = info["h_ads"]
        seen_f2 = set()
        for idx_t, t in enumerate(info["strict_tris"]):
            f2 = tuple(t["tight_facets"])
            if f2 in seen_f2:
                continue
            seen_f2.add(f2)
            s = t["ray"]
            tri = t["triangle"]
            cones = walls = None
            for tie_seed in range(8):
                h_loc = p2_ads_background_heights(P, s, tri, h_ads, tie_seed=tie_seed)
                try:
                    cones, walls = star_triangulation_int(P, h_loc)
                    break
                except ValueError:
                    if tie_seed == 7:
                        raise
            ring = Ring(P.points, cones)
            cert = contraction_and_isolation_cert(P, cones, walls, ring, s, info["op"], info["o7s"])
            ads_bg_rows.append({
                "polytope": name,
                "tri_idx": idx_t,
                "tight_facets": list(f2),
                "ray": s,
                "triangle": tri,
                "S3": cert["S3"],
                "c2S": cert["c2S"],
                "rank_G": cert["rank_G"],
                "d_pub": cert["d_pub"],
                "h11_minus_1": info["h11"] - 1,
                "contraction_status": cert["contraction_status"],
                "n_killed_surfaces": len(cert["killed_surfaces"]),
                "isolated": cert["isolated"],
                "o7_nonzero_pairings": cert["o7_nonzero_pairings"],
                "fw_compatible_gf2": cert["fw_compatible_gf2"],
            })

    return {
        "s1_total_triangles": total_tris,
        "s1_frst_complete": (done_tris == total_tris),
        "s1_by_polytope": by_polytope,
        "s1_full_rank_2skel_count": len(s2_candidates),
        "s1_rows": s1_rows,
        "s2_checked_count": len(s2_results),
        "s2_results": s2_results,
        "ads_background_2face_control": ads_bg_rows,
        "summary": {
            "s0_calibration": stage0["status"],
            "s1_frst_complete": (done_tris == total_tris),
            "n_controls_verified": len(stage0["controls"]),
            "n_full_ring_checked": len(s2_results),
            "n_p2_topology_exact": n_p2_exact,
            "n_contraction_certified": n_contraction_cert,
            "n_isolated_contraction_certified": n_iso,
            "n_disjoint_condensers_full": n_disj,
            "n_strict_isolated_candidates": n_strict_iso,
            "n_o7_disjoint_exact": n_o7_disj,
            "n_fw_compatible_gf2": n_fw_compat,
            "n_o7_disjoint_and_fw_compatible": n_o7_fw,
            "n_ads_bg_2face_controls": len(ads_bg_rows),
            "n_ads_bg_isolated": sum(1 for r in ads_bg_rows if r["isolated"]),
            "n_ads_bg_o7_disjoint": sum(1 for r in ads_bg_rows if not r["o7_nonzero_pairings"] and r["ray"] not in set(poly_cache[r["polytope"]]["o7s"])),
        },
    }
