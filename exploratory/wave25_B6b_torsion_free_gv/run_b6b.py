"""Wave 25 Link 3 Route b Lane B6b zero-slot runner:
Exact-Fraction HKTY Picard-Fuchs genus-0 GV invariants n_q, multi-cover Li_2
racetrack stabilization, and SNF=[1,1,1,1] Freed-Witten torsion-free audit across
all 4 FRST chambers of the 3 B1b->B2 det=1 Moritz trilayer CY3s.

Zero tracked compute slots, <= 2 threads, $0 remote spend.
"""

from __future__ import annotations

import hashlib
import json
import pathlib
import sys
from fractions import Fraction
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(HERE / "lean") not in sys.path:
    sys.path.insert(0, str(HERE / "lean"))

from hkty_gv import (  # noqa: E402
    audit_mori_semigroup_vs_dual_cone,
    evaluate_witness_hkty_racetrack,
    run_reference_benchmarks,
    solve_hkty_gv_nd,
)
from lean_verify import verify_lean  # noqa: E402
from toric_geometry import (  # noqa: E402
    build_4d_mirror_geometry,
    det_q,
    enumerate_dual_kahler_cone,
    extreme_rays_of_kahler_cone,
    search_4d_pfvs_for_geometry,
)
from verdict import compute_verdict  # noqa: E402


def _no_dup_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _strict_load(path: pathlib.Path) -> Any:
    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_no_dup_pairs,
        parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC-8259 {c} in {path}")),
    )


def _sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _verify_sl4z_bridge(bridge: dict[str, Any], nat_verts: list[list[int]], alt_verts: list[list[int]]) -> dict[str, Any]:
    U = [[int(x) for x in row] for row in bridge["sl4z_matrix_U"]]
    det_u = int(det_q(U))
    mapped = {
        tuple(sum(v[i] * U[i][j] for i in range(4)) for j in range(4))
        for v in alt_verts
    }
    nat_set = {tuple(int(x) for x in v) for v in nat_verts}
    return {
        "det_U": det_u,
        "exact_7_vertex_match": (det_u == 1) and (mapped == nat_set) and (len(mapped) == 7),
        "source_b2_id": bridge["source_b2_id"],
        "target_b2_id": bridge["target_b2_id"],
    }


def _evaluate_diagnostic_2x2(
    diag_cfg: dict[str, Any],
    geom28: dict[str, Any],
    erays28: list[tuple[int, ...]],
    nz_gv28: dict[tuple[int, ...], int],
    p_ref28: list[int],
    S_max28: int,
    params: dict[str, Any],
) -> dict[str, Any]:
    M = [int(x) for x in diag_cfg["M"]]
    K = [int(x) for x in diag_cfg["K_pub"]]
    cubic = geom28["cubic"]
    N = [[sum(cubic[a][b][c] * M[c] for c in range(4)) for b in range(4)] for a in range(4)]
    detN = int(det_q(N))
    # Solve N p = K
    from toric_geometry import solve_q

    p = solve_q(N, K)
    q_pfv = Fraction(-sum(M[i] * K[i] for i in range(4)), 2)
    witness = {
        "M": M,
        "K_pub": K,
        "p": [str(x) for x in p],
        "Q_PFV": str(q_pfv),
        "L_budget": "40",
        "all_even_M": all(x % 2 == 0 for x in M),
        "all_even_K": all(x % 2 == 0 for x in K),
    }
    rec = evaluate_witness_hkty_racetrack(
        "KS_74_4_28",
        "KS_74_4_28_diag_2x2",
        -1,
        witness,
        erays28,
        nz_gv28,
        p_ref28,
        S_max28,
        float(params["weak_coupling_gs_max"]),
        float(params["small_w0_dkm_threshold"]),
        float(params["multi_shell_gs_rel_shift_max"]),
        int(params["multi_shell_max_shells"]),
    )
    rec["det_N"] = detN
    rec["K_dot_p_zero"] = sum(Fraction(K[i]) * p[i] for i in range(4)) == 0
    return rec


def make_figure(results_doc: dict[str, Any], out_dir: pathlib.Path) -> tuple[pathlib.Path, pathlib.Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "text.parse_math": False,
        }
    )

    from matplotlib.ticker import FuncFormatter

    records = results_doc["witness_records"]
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=300)
    fig.subplots_adjust(left=0.07, right=0.97, top=0.84, bottom=0.14, wspace=0.32)

    # Panel (a): Q_PFV vs exact HKTY 2-shell g_s across all opposite-sign witnesses
    ax = axes[0]
    groups = [
        ("KS_74_4_28", "#C0392B", "o", "KS_74_4_28 (16-cone, 0/15 pass)"),
        ("KS_74_4_04_native_16cone", "#7F8C8D", "^", "KS_74_4_04 (16-cone, 0/14 pass)"),
        ("KS_74_4_05", "#8E44AD", "D", "KS_74_4_05 (16-cone, 0/3 pass)"),
        ("KS_74_4_04_alt_15cone", "#1B6CA8", "s", "ks_h74_4_8372 (15-cone, 17/68 pass)"),
    ]
    for cid, col, mk, lbl in groups:
        sub = [r for r in records if r["chamber_id"] == cid and r["two_shell_gs"] is not None]
        if sub:
            ax.scatter(
                [r["Q_PFV_float"] for r in sub],
                [r["two_shell_gs"] for r in sub],
                c=col,
                marker=mk,
                s=34,
                alpha=0.82,
                edgecolors="white",
                linewidths=0.4,
                label=lbl,
                zorder=3,
            )

    # Highlight key champions and Case I SU(7)xSO(3) tadpole cap 73/2 = 36.5
    ax.axhline(0.25, color="#117A65", linestyle="--", linewidth=1.2, label="Weak coupling g_s = 0.25")
    ax.axvline(36.5, color="#D35400", linestyle=":", linewidth=1.3, label="Case I SU(7)xSO(3) L_net = 36.5")
    for idx, label_txt, xy_txt in [
        (8, "w[8] (Q=11, g_s=0.166)", (6.2, 0.205)),
        (17, "w[17] (Q=14, g_s=0.159)", (10.5, 0.105)),
        (41, "w[41] (Q=23, g_s=0.160)", (24.5, 0.208)),
    ]:
        hit = next(r for r in records if r["chamber_id"] == "KS_74_4_04_alt_15cone" and r["witness_index"] == idx)
        ax.scatter([hit["Q_PFV_float"]], [hit["two_shell_gs"]], c="#0E6251", s=78, marker="*", zorder=5)
        ax.annotate(
            label_txt,
            xy=(hit["Q_PFV_float"], hit["two_shell_gs"]),
            xytext=xy_txt,
            fontsize=8,
            color="#0E6251",
            arrowprops={"arrowstyle": "->", "color": "#0E6251", "lw": 0.7},
        )
    ax.set_xlabel("PFV Tadpole Charge Q_PFV (L_total = 40)", fontsize=10)
    ax.set_ylabel("Exact HKTY g_s (rho = 1)", fontsize=10)
    ax.set_title("(a) Torsion-Free det=1 Chambers: Exact HKTY Coupling", fontsize=10.5, fontweight="bold")
    ax.set_xlim(5, 41)
    ax.set_ylim(0.08, 0.85)
    ax.grid(alpha=0.25, linewidth=0.6)
    ax.legend(fontsize=7.3, loc="upper right", framealpha=0.92)

    # Panel (b): Multi-shell Li_2 |W_0|_DKM vs g_s for opposite-sign HKTY saddles
    ax = axes[1]
    for cid, col, mk, lbl in groups:
        sub = [
            r
            for r in records
            if r["chamber_id"] == cid
            and r["two_shell_gs"] is not None
            and r["two_shell_w0_dkm"] is not None
            and r["two_shell_w0_dkm"] > 0
        ]
        if sub:
            ax.scatter(
                [r["two_shell_gs"] for r in sub],
                [r["two_shell_w0_dkm"] for r in sub],
                c=col,
                marker=mk,
                s=34,
                alpha=0.82,
                edgecolors="white",
                linewidths=0.4,
                label=cid,
                zorder=3,
            )
    # Overlay multi-shell Newton converged points distinguishing 5-shell LP-complete (11) vs s2-only (2)
    ms_5sh = [
        r
        for r in records
        if r["chamber_id"] == "KS_74_4_04_alt_15cone"
        and r["lp_complete_multi"]
        and r["multi_shell_li2"]["stable_pass"]
    ]
    if ms_5sh:
        ax.scatter(
            [r["multi_shell_li2"]["gs"] for r in ms_5sh],
            [r["multi_shell_li2"]["w0_dkm"] for r in ms_5sh],
            facecolors="none",
            edgecolors="#0E6251",
            linewidths=1.2,
            s=85,
            label=f"Multi-shell Li_2 ({len(ms_5sh)} 5-shell LP-complete)",
            zorder=4,
        )
    ax.axvline(0.25, color="#117A65", linestyle="--", linewidth=1.1)
    ax.axhline(0.01, color="#555555", linestyle=":", linewidth=1.1, label="Small-|W0|_DKM = 1e-2")
    ax.fill_between([0.05, 0.25], 1e-38, 0.01, color="#D5F5E3", alpha=0.35, zorder=1)
    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(FuncFormatter(lambda val, _: f"1e{int(round(np.log10(val)))}" if val > 0 else ""))
    ax.yaxis.set_minor_formatter(FuncFormatter(lambda val, _: ""))
    ax.set_xlabel("Exact HKTY g_s (rho = 1)", fontsize=10)
    ax.set_ylabel("|W_0|_DKM = |W_0| / (2*pi)^2", fontsize=10)
    ax.set_title("(b) Exact GV Superpotential & Multi-Shell Li_2 Stability", fontsize=10.5, fontweight="bold")
    ax.set_xlim(0.12, 0.80)
    ax.set_ylim(1e-38, 1.0)
    ax.grid(alpha=0.25, linewidth=0.6)
    ax.legend(fontsize=7.3, loc="lower right", framealpha=0.92)

    fig.suptitle(
        "Wave 25 B6b: Torsion-Free det=1 CY3s Exact HKTY Picard-Fuchs GV Racetrack Screen",
        fontsize=12,
        fontweight="bold",
        y=0.96,
    )

    png_path = out_dir / "b6b_torsion_free_hkty_gv.png"
    pdf_path = out_dir / "b6b_torsion_free_hkty_gv.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


def run_all() -> dict[str, Any]:
    gate = _strict_load(HERE / "design_gate.json")
    pins_ok = all(
        (HERE / info["path"]).is_file() and _sha256_file(HERE / info["path"]) == info["sha256"]
        for info in gate["pinned_inputs"].values()
    )
    if not pins_ok:
        raise AssertionError("Pinned input SHA-256 verification failed")

    bench = run_reference_benchmarks(gate["hkty_reference_benchmarks"])
    if not bench["all_pass"]:
        raise AssertionError(f"HKTY reference benchmarks failed: {bench}")

    lean_doc = verify_lean(HERE / "results" / "lean_status.json")
    if not lean_doc["pass"]:
        raise AssertionError("Lean 4.36.0 verification failed")

    b1b = _strict_load(HERE / gate["pinned_inputs"]["b1b_to_b2_handoff_json"]["path"])
    b2b = _strict_load(HERE / gate["pinned_inputs"]["b1b_handoff_evaluated_json"]["path"])
    bridge = _strict_load(HERE / gate["pinned_inputs"]["sl4z_bridge_ks74_4_04_json"]["path"])
    b2_gate = _strict_load(HERE / gate["pinned_inputs"]["b2_design_gate_json"]["path"])

    b1b_map = {c["polytope_id"]: c for c in b1b["candidates"]}
    b2b_map = {r["polytope_id"]: r for r in b2b["results"]}

    sl4z_check = _verify_sl4z_bridge(
        bridge,
        b1b_map["KS_74_4_04"]["dual_vertices_M"],
        gate["targets"][2]["dual_vertices_M"],
    )
    if not sl4z_check["exact_7_vertex_match"]:
        raise AssertionError(f"SL(4,Z) bridge failed: {sl4z_check}")

    params = gate["parameters"]
    weak_gs_max = float(params["weak_coupling_gs_max"])
    small_w0_thr = float(params["small_w0_dkm_threshold"])
    rel_shift_max = float(params["multi_shell_gs_rel_shift_max"])
    max_shells = int(params["multi_shell_max_shells"])

    chamber_summaries: dict[str, Any] = {}
    all_records: list[dict[str, Any]] = []
    bad_integrability_total = 0
    non_integer_gv_total = 0
    geom_cache: dict[str, dict[str, Any]] = {}
    erays_cache: dict[str, list[tuple[int, ...]]] = {}
    gv_cache: dict[str, dict[tuple[int, ...], int]] = {}

    for targ in gate["targets"]:
        cid = targ["chamber_id"]
        pid = targ["polytope_id"]
        verts = targ.get("dual_vertices_M") or b1b_map[pid]["dual_vertices_M"]
        geom = build_4d_mirror_geometry([tuple(x) for x in verts])
        if geom["mirror_lattice_index"] != targ["expected_mirror_lattice_index"]:
            raise AssertionError(f"Expected index 1 on {cid}")

        erays = extreme_rays_of_kahler_cone(geom["mori_generators"])
        p_ref = [int(x) for x in targ["p_ref"]]
        S_max = int(targ["S_max"])
        wq = enumerate_dual_kahler_cone(erays, p_ref, S_max)
        gv_res = solve_hkty_gv_nd(geom["glsm_B_matrix"], geom["cubic"], wq, p_ref, S_max)
        bad_integrability_total += gv_res["bad_integrability_count"]
        non_integer_gv_total += gv_res["non_integer_gv_count"]
        if gv_res["bad_integrability_count"] != 0 or gv_res["non_integer_gv_count"] != 0:
            raise AssertionError(f"HKTY integrability/integrality failed on {cid}")

        n_gv = gv_res["n_gv"]
        nz_gv = {q: v for q, v in n_gv.items() if v != 0}
        geom_cache[cid] = geom
        erays_cache[cid] = erays
        gv_cache[cid] = n_gv

        if targ["source"] == "b1b_handoff_evaluated":
            ws = b2b_map[pid]["all_certified_pfv_witnesses"]
        elif targ["source"] == "sl4z_bridge_b2_box":
            box4 = b2_gate["stage1_pfv_engine"]["search_box_by_h21"]["4"]
            ws = search_4d_pfvs_for_geometry(
                geom,
                Fraction(targ["L_true"]),
                int(box4["M_max_abs"]),
                int(box4["M_max_L1"]),
                int(box4["K_max_abs"]),
                str(box4["M_parity"]),
            )
        else:
            raise ValueError(f"Unknown witness source {targ['source']}")

        if len(ws) != int(targ["expected_pfv_count"]):
            raise AssertionError(f"{cid}: expected {targ['expected_pfv_count']} PFVs, got {len(ws)}")

        # Exact N_matrix verification across every witness
        for w in ws:
            M = [int(x) for x in w["M"]]
            n_calc = [[sum(geom["cubic"][a][b][c] * M[c] for c in range(4)) for b in range(4)] for a in range(4)]
            if n_calc != w["N_matrix"]:
                raise AssertionError(f"N_matrix mismatch on {cid}")

        chamber_recs = []
        for idx, w in enumerate(ws):
            rec = evaluate_witness_hkty_racetrack(
                cid, pid, idx, w, erays, nz_gv, p_ref, S_max,
                weak_gs_max, small_w0_thr, rel_shift_max, max_shells,
            )
            chamber_recs.append(rec)
            all_records.append(rec)

        pass_2sh = sum(1 for r in chamber_recs if r["passes_2shell_weak_gs_small_w0"])
        lp_s2_pass = sum(1 for r in chamber_recs if r["passes_2shell_weak_gs_small_w0"] and r["lp_complete_s2"])
        ms_s2_pass = sum(
            1
            for r in chamber_recs
            if r["passes_2shell_weak_gs_small_w0"]
            and r["lp_complete_s2"]
            and r["multi_shell_li2"]["stable_pass"]
        )
        ms_5sh_pass = sum(
            1
            for r in chamber_recs
            if r["passes_2shell_weak_gs_small_w0"]
            and r["lp_complete_multi"]
            and r["multi_shell_li2"]["stable_pass"]
        )
        chamber_summaries[cid] = {
            "chamber_id": cid,
            "polytope_id": pid,
            "b2_vertex_hash_id": targ["b2_vertex_hash_id"],
            "L_true": targ["L_true"],
            "mirror_lattice_index": geom["mirror_lattice_index"],
            "snf_points": geom["snf_points"],
            "frst_num_cones": geom["frst_num_cones"],
            "mori_generators_count": len(geom["mori_generators"]),
            "p_ref": p_ref,
            "S_max": S_max,
            "total_lattice_classes": gv_res["total_lattice_classes"],
            "nonzero_gv_count": gv_res["nonzero_gv_count"],
            "bad_integrability_count": gv_res["bad_integrability_count"],
            "non_integer_gv_count": gv_res["non_integer_gv_count"],
            "pfv_count": len(chamber_recs),
            "all_even_pfvs": sum(1 for r in chamber_recs if r["all_even_both"]),
            "opposite_sign_2shell_count": sum(1 for r in chamber_recs if r["opposite_sign_2shell"]),
            "exact_hkty_weak_gs_small_w0_count": pass_2sh,
            "lp_complete_s2_pass_count": lp_s2_pass,
            "multi_shell_stable_lp_s2_pass_count": ms_s2_pass,
            "multi_shell_stable_lp_5shell_complete_count": ms_5sh_pass,
            "low_action_nonzero_gv_sample": [
                {"q": list(q), "n_q": int(v)}
                for q, v in sorted(nz_gv.items(), key=lambda kv: (sum(kv[0][i] * p_ref[i] for i in range(4)), kv[0]))[:15]
            ],
        }

    # Audit #1297 diagnostic leads & #1346 Mori semigroup vs dual Kahler cone
    diag_leads = {}
    w10_rec = next(r for r in all_records if r["chamber_id"] == "KS_74_4_28" and r["witness_index"] == 10)
    diag_leads["KS_74_4_28_w10"] = {
        "result": w10_rec,
        "mori_semigroup_vs_dual_cone": audit_mori_semigroup_vs_dual_cone(
            geom_cache["KS_74_4_28"]["mori_generators"],
            erays_cache["KS_74_4_28"],
            [Fraction(x) for x in w10_rec["p"]],
            gv_cache["KS_74_4_28"],
            w10_rec["M"],
        ),
        "verdict_vs_1297_toy": "REFUTED_no_s1_over_10_cancellation_A1_32_A2_minus8_eff_ratio_0.5_lt_1",
    }
    nz28 = {q: v for q, v in gv_cache["KS_74_4_28"].items() if v != 0}
    diag_2x2 = _evaluate_diagnostic_2x2(
        gate["diagnostic_leads_1297"]["KS_74_4_28_2x2_alleven"],
        geom_cache["KS_74_4_28"],
        erays_cache["KS_74_4_28"],
        nz28,
        gate["targets"][0]["p_ref"],
        int(gate["targets"][0]["S_max"]),
        params,
    )
    diag_leads["KS_74_4_28_2x2_alleven"] = {
        "result": diag_2x2,
        "verdict_vs_1297_toy": "REFUTED_same_sign_exact_GV_S1_plus32_S2_plus320_no_racetrack",
    }
    w41_rec = next(r for r in all_records if r["chamber_id"] == "KS_74_4_04_alt_15cone" and r["witness_index"] == 41)
    diag_leads["KS_74_4_04_alt_w41"] = {
        "result": w41_rec,
        "verdict_vs_1297_toy": "AMENDED_fiber_sum_cancels_s_eq_1_8_to_3_8_shifts_gs_0.0874_to_0.1610",
    }

    # Aggregate summary counts (strictly separating 2-shell LP coverage [13] vs full 5-shell LP coverage [11])
    pass_cnt = sum(1 for r in all_records if r["passes_2shell_weak_gs_small_w0"])
    lp_s2_cnt = sum(1 for r in all_records if r["passes_2shell_weak_gs_small_w0"] and r["lp_complete_s2"])
    lp_s2_ms_cnt = sum(
        1
        for r in all_records
        if r["passes_2shell_weak_gs_small_w0"]
        and r["lp_complete_s2"]
        and r["multi_shell_li2"]["stable_pass"]
    )
    lp_5sh_ms_cnt = sum(
        1
        for r in all_records
        if r["passes_2shell_weak_gs_small_w0"]
        and r["lp_complete_multi"]
        and r["multi_shell_li2"]["stable_pass"]
    )
    case_i_fit_cnt = sum(
        1
        for r in all_records
        if r["chamber_id"] == "KS_74_4_04_alt_15cone"
        and r["passes_2shell_weak_gs_small_w0"]
        and r["lp_complete_s2"]
        and r["multi_shell_li2"]["stable_pass"]
        and Fraction(r["Q_PFV"]) <= Fraction(73, 2)
    )

    verdict_info = compute_verdict(
        {
            "lean_pass": bool(lean_doc["pass"]),
            "pins_ok": pins_ok,
            "benchmarks_ok": bool(bench["all_pass"]),
            "total_pfvs_evaluated": len(all_records),
            "bad_integrability_count": bad_integrability_total,
            "non_integer_gv_count": non_integer_gv_total,
            "exact_hkty_weak_gs_small_w0_count": pass_cnt,
            "lp_complete_pass_count": lp_s2_cnt,
            "multi_shell_stable_pass_count": lp_5sh_ms_cnt,
        }
    )

    results_doc = {
        "schema": "wave25_b6b_results/1",
        "overall_verdict": verdict_info["overall_verdict"],
        "pins_ok": pins_ok,
        "benchmarks": bench,
        "sl4z_bridge_check": sl4z_check,
        "lean_pass": bool(lean_doc["pass"]),
        "lean_theorems": lean_doc["theorem_count"],
        "lean_mutants_killed": lean_doc["mutants_killed"],
        "chambers": chamber_summaries,
        "diagnostic_leads_1297": diag_leads,
        "summary_counts": {
            "total_pfvs_evaluated": len(all_records),
            "chambers_evaluated": len(chamber_summaries),
            "bad_integrability_count": bad_integrability_total,
            "non_integer_gv_count": non_integer_gv_total,
            "exact_hkty_weak_gs_small_w0_count": pass_cnt,
            "lp_complete_s2_pass_count": lp_s2_cnt,
            "multi_shell_stable_lp_s2_pass_count": lp_s2_ms_cnt,
            "multi_shell_stable_lp_5shell_complete_count": lp_5sh_ms_cnt,
            "case_i_su7xso3_tadpole_compatible_pass_count": case_i_fit_cnt,
            "ks74_28_pass_count": chamber_summaries["KS_74_4_28"]["exact_hkty_weak_gs_small_w0_count"],
            "ks74_04_native_16cone_pass_count": chamber_summaries["KS_74_4_04_native_16cone"]["exact_hkty_weak_gs_small_w0_count"],
            "ks74_04_alt_15cone_pass_count": chamber_summaries["KS_74_4_04_alt_15cone"]["exact_hkty_weak_gs_small_w0_count"],
            "ks74_05_pass_count": chamber_summaries["KS_74_4_05"]["exact_hkty_weak_gs_small_w0_count"],
            "all_even_exact_pass_count": sum(1 for r in all_records if r["all_even_both"] and r["passes_2shell_weak_gs_small_w0"]),
        },
        "witness_records": all_records,
    }

    res_dir = HERE / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    res_path = res_dir / "b6b_results.json"
    res_path.write_text(json.dumps(results_doc, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    png_path, pdf_path = make_figure(results_doc, HERE / "figures")

    handoff_doc = {
        "schema": "wave25_b6b_handoff/1",
        "lane": gate["lane"],
        "overall_verdict": verdict_info["overall_verdict"],
        "scope": verdict_info["scope"],
        "design_gate_sha256": _sha256_file(HERE / "design_gate.json"),
        "verdict_py_sha256": _sha256_file(HERE / "verdict.py"),
        "headline": results_doc["summary_counts"],
        "lean": {
            "lean_version": lean_doc["lean_version"],
            "theorem_count": lean_doc["theorem_count"],
            "mutants_killed": lean_doc["mutants_killed"],
            "no_classical_choice": lean_doc["checks"]["no_classical_choice"],
        },
        "link4_readiness_slots": {
            "thermal_axiverse_delta_neff": "OPEN_no_reheating_or_light_mode_census",
            "axiverse_fa_and_superradiance": "OPEN_no_stabilized_tau_a_or_kahler_volume",
            "proton_decay_C4": "OPEN_case_i_su7xso3_unbroken_rpv_open",
            "short_range_gravity": "OPEN_no_stabilized_KK_scale",
        },
        "pinned_outputs_sha256": {
            "b6b_results_json": _sha256_file(res_path),
            "lean_status_json": _sha256_file(res_dir / "lean_status.json"),
            "figure_png": _sha256_file(png_path),
            "figure_pdf": _sha256_file(pdf_path),
        },
    }
    (HERE / "wave25_b6b_handoff.json").write_text(
        json.dumps(handoff_doc, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return {
        "overall_verdict": verdict_info["overall_verdict"],
        **results_doc["summary_counts"],
    }


if __name__ == "__main__":
    print(json.dumps(run_all()))
