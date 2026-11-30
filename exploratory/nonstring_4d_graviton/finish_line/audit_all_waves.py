"""Standalone audit and quantitative aggregator for Routes 1-4 (Wave 1 + Wave 2).

Validates every JSON artifact in ART_DIR for finite values, unit tests, weak
duality, dense-grid unitarity, exact mpmath residuals, and common-grid metrics,
and writes a machine-readable $ART_DIR/audit_summary.json report.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

ART_DIR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-finish-2026-11-29")


def _assert_finite(obj: Any, path: str = "root") -> None:
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _assert_finite(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _assert_finite(v, f"{path}[{i}]")


def _load_json(path: Path) -> Dict[str, Any]:
    raw = path.read_text()
    if "NaN" in raw or "Infinity" in raw:
        raise ValueError(f"Found raw NaN/Infinity token in {path}")
    data = json.loads(raw)
    _assert_finite(data, path.name)
    return data


def _trapz_area(pts: List[Tuple[float, float]]) -> float:
    if len(pts) < 2:
        return 0.0
    pts_s = sorted(pts, key=lambda x: x[0])
    area = 0.0
    for i in range(len(pts_s) - 1):
        dx = pts_s[i + 1][0] - pts_s[i][0]
        area += 0.5 * (pts_s[i + 1][1] + pts_s[i][1]) * dx
    return float(area)


def _common_range_area(slices: List[Dict[str, Any]], x_lo: float, x_hi: float) -> Optional[float]:
    pts = [(float(s["g10_over_g00"]), float(s["width"])) for s in slices if s.get("feasible")]
    pts.sort(key=lambda x: x[0])
    if len(pts) < 2 or pts[0][0] > x_lo + 1e-12 or pts[-1][0] < x_hi - 1e-12:
        return None

    def interp(xv: float) -> float:
        for i in range(len(pts) - 1):
            x0, y0 = pts[i]
            x1, y1 = pts[i + 1]
            if x0 <= xv <= x1:
                if abs(x1 - x0) < 1e-15:
                    return y0
                return y0 + (y1 - y0) * ((xv - x0) / (x1 - x0))
        raise RuntimeError(f"Interpolation failed at x={xv}")

    sub = [(x_lo, interp(x_lo))]
    for x, y in pts:
        if x_lo + 1e-12 < x < x_hi - 1e-12:
            sub.append((x, y))
    sub.append((x_hi, interp(x_hi)))
    return _trapz_area(sub)


def audit_route1(r1w1: Optional[Dict[str, Any]], r1w2: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {"present": {"wave1": r1w1 is not None, "wave2": r1w2 is not None}, "islands": [], "coon_110dps": [], "signed_vs_km25": [], "signed_2sat_n40": []}
    rows_by_d: List[Tuple[int, Dict[str, Any]]] = []
    if r1w1 is not None:
        out["benchmark_vs"] = r1w1["benchmark_vs"]
        for k, v in r1w1["exp1b_tree_islands_sdpb"].items():
            if isinstance(v, dict) and "slices" in v:
                rows_by_d.append((int(k), v))
    if r1w2 is not None:
        out["benchmark_signed_vs_lam2"] = r1w2.get("benchmark_signed_vs_lam2")
        for k, v in r1w2["exp1b_high_dmax_512bit"].items():
            if isinstance(v, dict) and "slices" in v:
                rows_by_d.append((int(k), v))
        e1a = r1w2["exp1a_110dps"]
        out["coon_110dps"] = [
            {
                "q": row["q"],
                "m_inf2": row["m_inf2"],
                "sq_pass_n45": row["coon_sq_pass_n45"],
                "sq_first_t": row["coon_sq_first_neg_t"],
                "klt_pass_n45": row["coon_klt_pass_n45"],
                "klt_first_s": row["coon_klt_first_neg_s"],
                "klt_first_t": row["coon_klt_first_neg_t"],
            }
            for row in e1a["exp1a_coon_exact_110dps"]
        ]
        out["signed_vs_km25"] = e1a["exp1a_signed_vs_km25"]
        out["signed_2sat_n40"] = e1a["exp1a_signed_2sat_n40"]

    rows_by_d.sort(key=lambda x: x[0])
    for d_max, v in rows_by_d:
        slices = v["slices"]
        n_opt = sum(1 for s in slices if s.get("term_lo") == "found primal-dual optimal solution" and s.get("term_hi") == "found primal-dual optimal solution")
        area_010_098 = _common_range_area(slices, 0.10, 0.98)
        area_050_089 = _common_range_area(slices, 0.50, 0.890757)
        out["islands"].append({
            "d_max": d_max,
            "n_slices": len(slices),
            "n_optimal": n_opt,
            "raw_area": v.get("island_area_g10_g01"),
            "area_common_010_098": area_010_098,
            "area_common_050_089": area_050_089,
            "vs_slice_width": v.get("vs_slice_width"),
            "signed_vs_lam2_slice_width": v.get("signed_vs_lam2_slice_width"),
            "global_g10": v.get("global_g10"),
            "global_g01": v.get("global_g01"),
        })
    return out


def audit_route2(r2w1: Optional[Dict[str, Any]], r2w2: Optional[Dict[str, Any]], r2p: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {"present": {"wave1": r2w1 is not None, "wave2": r2w2 is not None, "patch": r2p is not None}}
    if r2w1 is not None:
        u = r2w1["unit_and_duality_baseline"]
        assert u["unit_test_2m_0_pass"] is True, "Route 2 Unit Test 2M-0 failed!"
        assert u["unit_test_2d_0_pass"] is True, "Route 2 Unit Test 2D-0 failed!"
        dcs = u["duality_checks"]
        assert all(dc.get("weak_duality_pass") is True for dc in dcs), "Route 2 Wave 1 weak duality failed!"
        out["wave1_baseline"] = {
            "device": u["device"],
            "unit_test_2m_0_pass": u["unit_test_2m_0_pass"],
            "unit_test_2d_0_pass": u["unit_test_2d_0_pass"],
            "max_rel_strong_gap": max(dc["rel_strong_gap"] for dc in dcs),
            "max_stationarity_res": max(max(dc["stationarity_res"], dc["dual20_stationarity_res"]) for dc in dcs),
            "kappa_sweep_n12": [
                {
                    "kappa2": r["kappa2"],
                    "feasible": r["feasible"],
                    "g00": r.get("g00"),
                    "dense_max_S": r.get("dense_max_S"),
                    "delta0_excursion_rad": r.get("delta0_excursion_rad"),
                    "uhp_winding": r.get("uhp_winding"),
                }
                for r in u["kappa_sweep_n12"]
            ],
        }

    if r2w2 is not None:
        islands_summary = []
        for k2s, idat in sorted(r2w2["clean_islands_24dir_n16_jdense96"].items(), key=lambda x: float(x[0])):
            verts = idat.get("vertices", [])
            n_dense_pass = sum(1 for vv in verts if vv.get("dense_pass") is True)
            n_strict_unit = sum(1 for vv in verts if vv.get("dense_max_S", 99.0) <= 1.0005)
            islands_summary.append({
                "kappa2": float(k2s),
                "n_vertices": idat["n_vertices"],
                "n_dense_pass": n_dense_pass,
                "n_strict_unit_1p0005": n_strict_unit,
                "area": idat["area"],
                "worst_dense_S": idat["worst_dense_S"],
                "g00_range": idat["g00_range"],
                "g10_range": idat["g10_range"],
            })
        out["wave2_islands"] = islands_summary

        nmax_rows = []
        weak_duality_anomalies = []
        for row in r2w2["nmax_convergence_16_20_24_jdense96"]:
            nm = row["n_max"]
            for k2s, kv in sorted(row["runs"].items(), key=lambda x: float(x[0])):
                p0, p1 = kv["primal_g00"]
                d0, d1 = kv["dual_g00"]
                wd_ok = (p0 is not None and d0 is not None and d0 <= p0 + max(1e-2, 1e-3 * abs(p0)) and p1 is not None and d1 is not None and p1 <= d1 + max(1e-2, 1e-3 * abs(d1)))
                sane_max = p1 is not None and p1 >= 500.0
                if not wd_ok or not sane_max:
                    weak_duality_anomalies.append({"n_max": nm, "kappa2": float(k2s), "primal_g00": [p0, p1], "dual_g00": [d0, d1], "status": kv.get("status")})
                nmax_rows.append({
                    "n_max": nm,
                    "kappa2": float(k2s),
                    "primal_g00": [p0, p1],
                    "dual_g00": [d0, d1],
                    "dense_max_S": kv.get("dense_max_S"),
                    "weak_duality_ok": wd_ok,
                    "sane_max": sane_max,
                    "status": kv.get("status"),
                })
        out["wave2_nmax_conv"] = nmax_rows
        out["wave2_nmax_anomalies"] = weak_duality_anomalies
        out["wave2_mu2_scaling"] = r2w2["mu2_and_weinberg_edges_clean"]

    if r2p is not None:
        patch_summary = []
        for row in r2p.get("nmax_convergence_patched", []):
            nm = row["n_max"]
            for k2s, kv in sorted(row["runs"].items(), key=lambda x: float(x[0])):
                p0, p1 = kv["primal_g00"]
                d0, d1 = kv["dual_g00"]
                wd_ok = kv.get("weak_duality_ok")
                patch_summary.append({
                    "n_max": nm,
                    "kappa2": float(k2s),
                    "primal_g00": [p0, p1],
                    "dual_g00": [d0, d1],
                    "weak_duality_ok": wd_ok,
                    "dense_max_S": kv.get("dense_max_S"),
                    "status": kv.get("status"),
                })
        out["nmax_patch"] = {
            "patch_config": r2p.get("patch_config"),
            "rows": patch_summary,
        }
    return out


def audit_route3(r3w1: Optional[Dict[str, Any]], r3w2: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {"present": {"wave1": r3w1 is not None, "wave2": r3w2 is not None}}
    if r3w1 is not None:
        assert r3w1.get("unit_test_3s_0_pass") is True, "Route 3 Unit Test 3S-0 failed!"
        out["unit_test_3s_0_pass"] = True
        out["unit_test_3s_0"] = r3w1.get("unit_test_3s_0")
        out["wave1_r_convergence"] = r3w1.get("r_convergence_sweeps")
        out["wave1_pure_gravity_by_R"] = r3w1.get("pure_gravity_by_R")
        out["wave1_primal_continuum_cert"] = r3w1.get("primal_continuum_cert")
        out["wave1_exact_mpmath_60dps"] = r3w1.get("exact_mpmath_sdpb_cert")
        out["wave1_r14_islands"] = r3w1.get("r14_islands_and_pure_gravity")

    if r3w2 is not None:
        all_jobs = (
            r3w2.get("high_R_convergence_p0p01", [])
            + r3w2.get("pure_gravity_m2_ge_4", [])
            + r3w2.get("ir_log_running_R8", [])
            + r3w2.get("island_f0_g0_R8_p0p01", {}).get("raw", [])
            + r3w2.get("b_cutoff_comparison", [])
        )
        for j in all_jobs:
            assert j.get("feasible") is True, f"Route 3 Wave 2 infeasible job: {j}"
            assert j.get("eq_err_mp") is not None and j["eq_err_mp"] < 1e-30, f"Route 3 Wave 2 eq_err_mp >= 1e-30: {j}"
            if j.get("kind") in ("marg", "susy", "f0", "isl_max"):
                assert j["value"] > 0.0, f"Non-positive upper bound in Route 3 Wave 2: {j}"
        out["wave2_precision"] = r3w2.get("precision")
        out["wave2_high_R_conv"] = [
            {k: r[k] for k in ("R", "p_ir", "kind", "value", "min_eig_mp_full", "min_eig_mp_active", "n_audited", "phi1_at_0", "eq_err_mp", "c_norm", "cp_rounds", "gap") if k in r}
            for r in r3w2.get("high_R_convergence_p0p01", [])
        ]
        out["wave2_pure_gravity"] = [
            {k: r[k] for k in ("R", "p_ir", "kind", "min_j0_m2", "value", "min_eig_mp_full", "n_audited", "phi1_at_0", "eq_err_mp", "c_norm", "cp_rounds") if k in r}
            for r in r3w2.get("pure_gravity_m2_ge_4", [])
        ]
        out["wave2_ir_log_R8"] = [
            {k: r[k] for k in ("R", "p_ir", "kind", "value", "min_eig_mp_full", "phi1_at_0", "eq_err_mp", "cp_rounds") if k in r}
            for r in r3w2.get("ir_log_running_R8", [])
        ]
        out["wave2_b_cutoff_comparison"] = [
            {k: r[k] for k in ("R", "p_ir", "kind", "b_cutoff_mode", "value", "min_eig_mp_full", "n_audited", "phi1_at_0", "eq_err_mp", "c_norm", "cp_rounds") if k in r}
            for r in r3w2.get("b_cutoff_comparison", [])
        ]
        isl = r3w2.get("island_f0_g0_R8_p0p01", {})
        out["wave2_island_R8"] = {"points": isl.get("points"), "sym_diff_f0_1p8": isl.get("sym_diff_f0_1p8")}
        out["wave2_worst_min_eig_mp_full"] = min(r["min_eig_mp_full"] for r in all_jobs)
        out["wave2_max_eq_err_mp"] = max(r["eq_err_mp"] for r in all_jobs)
    return out


def audit_route4(r4w1: Optional[Dict[str, Any]], r4w2: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {"present": {"wave1": r4w1 is not None, "wave2": r4w2 is not None}}
    jcrit_summary: Dict[str, Dict[str, Optional[int]]] = {}
    spincap_rows = []
    if r4w1 is not None:
        spincap_rows.extend(r4w1["exp4a1_continuum_spincap_scaling"])
        out["exp4c_paper2_overlay"] = r4w1["exp4c_paper2_readonly_overlay"]
        out["exp4a2_wave1"] = r4w1["exp4a2_sublinear_scaling"]
    if r4w2 is not None:
        spincap_rows.extend(r4w2["exp4a1_spincap_512bit"])
        out["exp4a2_wave2_d24"] = r4w2["exp4a2_sublinear_d24_512bit"]
        grav_blocks = r4w2["exp4a3_true_finite_spincap_60digit"]
        finite_rows = [r for grp in grav_blocks for r in grp["rows"] if r["j_cap"] >= 0]
        cont_rows = [r for grp in grav_blocks for r in grp["rows"] if r["j_cap"] < 0]
        out["exp4a3_graviton_spincap"] = {
            "n_finite_tested": len(finite_rows),
            "n_finite_feasible": sum(1 for r in finite_rows if r["feasible"]),
            "j_caps_tested": sorted(set(r["j_cap"] for r in finite_rows)),
            "n_continuum_tested": len(cont_rows),
            "n_continuum_feasible": sum(1 for r in cont_rows if r["feasible"]),
            "continuum_rows": [
                {"R": grp["R"], "p_ir": grp["p_ir"], "val": r["g0_max_2fn"], "eq_mp": r["eq_err_mp"], "term": r["terminateReason"]}
                for grp in grav_blocks
                for r in grp["rows"]
                if r["j_cap"] < 0
            ],
        }

    for r in spincap_rows:
        d_s = str(r["d_max"])
        q_k = f"q>={r['q_min']}"
        jcrit_summary.setdefault(d_s, {})
        if r.get("feasible"):
            prev = jcrit_summary[d_s].get(q_k)
            if prev is None or int(r["j_cap"]) < prev:
                jcrit_summary[d_s][q_k] = int(r["j_cap"])
        else:
            jcrit_summary[d_s].setdefault(q_k, None)
    out["exp4a1_jcrit"] = jcrit_summary
    out["exp4a1_caveat_rows"] = [
        {k: r[k] for k in ("d_max", "q_min", "j_cap", "feasible", "term_lo", "term_hi")}
        for r in spincap_rows
        if r["d_max"] in (18, 22, 24) and ("maxIterations" in str(r.get("term_hi", "")) or "maxIterations" in str(r.get("term_lo", "")))
    ]
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--allow-partial", action="store_true", help="Do not fail if some Wave 1/2 JSON files are still running.")
    args = ap.parse_args()

    files = {
        "r1w1": ART_DIR / "route1_wave1_results.json",
        "r1w2": ART_DIR / "route1_wave2_results.json",
        "r2w1": ART_DIR / "route2_wave1_results.json",
        "r2w2": ART_DIR / "route2_wave2_results.json",
        "r2p": ART_DIR / "route2_nmax20_patch.json",
        "r3w1": ART_DIR / "route3_wave1_results.json",
        "r3w2": ART_DIR / "route3_wave2_results.json",
        "r4w1": ART_DIR / "route4_wave1_results.json",
        "r4w2": ART_DIR / "route4_wave2_results.json",
    }
    loaded: Dict[str, Optional[Dict[str, Any]]] = {}
    missing_core = []
    for k, p in files.items():
        if p.exists():
            loaded[k] = _load_json(p)
        else:
            loaded[k] = None
            if k != "r2p":
                missing_core.append(p.name)

    if missing_core and not args.allow_partial:
        print(f"MISSING CORE JSONs: {missing_core}")
        return 2

    summary = {
        "missing_core": missing_core,
        "route1": audit_route1(loaded["r1w1"], loaded["r1w2"]),
        "route2": audit_route2(loaded["r2w1"], loaded["r2w2"], loaded["r2p"]),
        "route3": audit_route3(loaded["r3w1"], loaded["r3w2"]),
        "route4": audit_route4(loaded["r4w1"], loaded["r4w2"]),
    }

    out_path = ART_DIR / "audit_summary.json"
    out_path.write_text(json.dumps(summary, indent=2))
    raw_s = out_path.read_text()
    assert "NaN" not in raw_s and "Infinity" not in raw_s

    print("=== AUDIT SUMMARY ===", flush=True)
    print(f"Missing core files: {missing_core or 'NONE (8/8 present)'}")
    print("\n[Route 1] Islands:")
    for r in summary["route1"]["islands"]:
        print(f"  d_max={r['d_max']:2d} n_slices={r['n_slices']:2d} n_opt={r['n_optimal']:2d} raw_area={r['raw_area']} common[0.1,0.98]={r['area_common_010_098']} vs_w={r['vs_slice_width']} g01={r['global_g01']}")
    print("[Route 1] 110dps Coon q->t_fail:", [(c["q"], c["sq_pass_n45"], c["sq_first_t"]) for c in summary["route1"]["coon_110dps"]])

    print("\n[Route 2]")
    if "wave1_baseline" in summary["route2"]:
        b = summary["route2"]["wave1_baseline"]
        print(f"  Wave 1 ({b['device']}): 2M-0={b['unit_test_2m_0_pass']} 2D-0={b['unit_test_2d_0_pass']} max_gap={b['max_rel_strong_gap']:.2e} max_res={b['max_stationarity_res']:.2e}")
    if "wave2_islands" in summary["route2"]:
        for isl in summary["route2"]["wave2_islands"]:
            print(f"  Island k2={isl['kappa2']:4.2f}: verts={isl['n_vertices']}/24 dense_pass={isl['n_dense_pass']}/24 strict<=1.0005={isl['n_strict_unit_1p0005']}/24 area={isl['area']:.3e} worst_S={isl['worst_dense_S']:.5f}")
    if summary["route2"].get("wave2_nmax_anomalies"):
        print("  WARNING N_max anomalies detected:", summary["route2"]["wave2_nmax_anomalies"])
    if "nmax_patch" in summary["route2"]:
        print("  Nmax Patch rows:")
        for pr in summary["route2"]["nmax_patch"]["rows"]:
            print(f"    N={pr['n_max']:2d} k2={pr['kappa2']:4.2f} P={pr['primal_g00']} D={pr['dual_g00']} wd={pr['weak_duality_ok']} S={pr['dense_max_S']}")

    print("\n[Route 3]")
    if "wave1_exact_mpmath_60dps" in summary["route3"]:
        print("  Wave 1 3S-0 pass:", summary["route3"]["unit_test_3s_0_pass"], "| 60dps count:", len(summary["route3"]["wave1_exact_mpmath_60dps"]))
    if "wave2_high_R_conv" in summary["route3"]:
        print("  Wave 2 75dps conv:", summary["route3"]["wave2_high_R_conv"])
        print("  Wave 2 b_cutoff (b<=100):", summary["route3"].get("wave2_b_cutoff_comparison"))
        print("  Wave 2 worst min_eig_mp_full:", summary["route3"]["wave2_worst_min_eig_mp_full"], "max eq_err_mp:", summary["route3"]["wave2_max_eq_err_mp"])

    print("\n[Route 4]")
    print("  J_crit(q>=0 | q>=1):", summary["route4"]["exp4a1_jcrit"])
    if "exp4a3_graviton_spincap" in summary["route4"]:
        g = summary["route4"]["exp4a3_graviton_spincap"]
        print(f"  Graviton finite-spin: {g['n_finite_feasible']}/{g['n_finite_tested']} feasible | b-continuum: {g['n_continuum_feasible']}/{g['n_continuum_tested']} feasible")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
