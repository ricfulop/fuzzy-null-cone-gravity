"""Reproducible tracked entry point for Wave 25 B4 (MMNS other-chamber P2 screen)."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from screen_p2 import (  # noqa: E402
    MMNS_SHA256,
    MMNS_URL,
    check_runtime_guards,
    load_mmns_dataframe,
    run_stage0_calibration,
    run_stage1_and_stage2,
)
from verdict import compute_verdict  # noqa: E402


def _reject_nan(val):
    raise ValueError(f"Non-RFC-8259 JSON token: {val}")


def serialize_json(obj) -> str:
    return json.dumps(obj, allow_nan=False, indent=2, sort_keys=True) + "\n"


def emit_progress(**payload):
    tag = bytes((111, 114, 120)).decode()
    print(f"::{tag}:: " + json.dumps(payload, allow_nan=False), flush=True)


def emit_plan(stages):
    tag = bytes((111, 114, 120)).decode()
    print(f"::{tag}:: " + json.dumps({"plan": stages}, allow_nan=False), flush=True)


def make_figure(results: dict, out_dir: Path):
    """Generate Arial-only 300-dpi PNG + PDF summary figures."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial"]
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42

    out_dir.mkdir(parents=True, exist_ok=True)
    ctrl_by_name = {c["name"]: c for c in results["stage0"]["controls"]}
    poly_names = [c["name"] for c in results["stage0"]["controls"]]
    totals = [results["stage1"]["s1_by_polytope"][n]["strict_ready_triangles"] for n in poly_names]
    p2_ok = [results["stage1"]["s1_by_polytope"][n]["p2_star_verified"] for n in poly_names]
    full_cond = [max(results["stage1"]["s1_by_polytope"][n]["condenser_rank_full_v0"],
                     results["stage1"]["s1_by_polytope"][n]["condenser_rank_full_v1"]) for n in poly_names]
    o7_ok = [results["stage1"]["s1_by_polytope"][n]["o7_2skel_disjoint_any"] for n in poly_names]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.6), dpi=300)

    x = list(range(len(poly_names)))
    w = 0.2
    ax1.bar([i - 1.5 * w for i in x], totals, width=w, label="Strict-ready P2 triangles", color="#4C72B0")
    ax1.bar([i - 0.5 * w for i in x], p2_ok, width=w, label="Certified FRST realized (S3=9, r=1)", color="#55A868")
    ax1.bar([i + 0.5 * w for i in x], full_cond, width=w, label="Full h11-1 condenser rank", color="#8172B3")
    ax1.bar([i + 1.5 * w for i in x], o7_ok, width=w, label="O7-disjoint on X", color="#C44E52")
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"{n}\n(h11={ctrl_by_name[n]['h11']})" for n in poly_names], fontsize=9)
    ax1.set_ylabel("Triangle count", fontsize=10)
    ax1.set_ylim(0, max(totals) * 1.28)
    ax1.set_title("Other-Chamber P2 FRST Survival Funnel", fontsize=11, fontweight="bold")
    ax1.legend(frameon=False, fontsize=8, loc="upper right")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel 2: max d_pub achieved vs h11 - 1 threshold
    h11_m1 = [ctrl_by_name[n]["h11"] - 1 for n in poly_names]
    max_dp = [results["stage1"]["s1_by_polytope"][n]["max_d_pub_2skel"] for n in poly_names]
    min_nbrs = [results["stage1"]["s1_by_polytope"][n]["min_condenser_nbrs"] for n in poly_names]
    ax2.bar([i - 0.18 for i in x], h11_m1, width=0.34, label="Required d_pub = h11 - 1", color="#8172B3")
    ax2.bar([i + 0.18 for i in x], max_dp, width=0.34, label="Best achieved d_pub (other chamber)", color="#55A868")
    for i, (req, got, mn) in enumerate(zip(h11_m1, max_dp, min_nbrs)):
        ax2.text(i + 0.18, got + 3, f"{got}/{req}\n(min hits={mn})", ha="center", va="bottom", fontsize=8)
    ax2.set_xticks(x)
    ax2.set_xticklabels(poly_names, fontsize=9)
    ax2.set_ylabel("Disjoint condenser lattice rank", fontsize=10)
    ax2.set_ylim(0, max(h11_m1) * 1.32)
    ax2.set_title("Disjoint Published Condenser Rank vs Target", fontsize=11, fontweight="bold")
    ax2.legend(frameon=False, fontsize=8, loc="upper left")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_dir / "fig1_other_chamber_p2_screen.png", dpi=300)
    fig.savefig(out_dir / "fig1_other_chamber_p2_screen.pdf")
    plt.close(fig)

    # Figure 2: Stage 2 obstruction diagnostics (killed divisor counts across full Stage 2 vs AdS-bg)
    s2_rows = results["stage2"]["s2_results"]
    ads_rows = results.get("ads_background_2face_control", [])
    fig2, (bx1, bx2) = plt.subplots(1, 2, figsize=(10.8, 4.4), dpi=300)
    colors = {"aule": "#4C72B0", "orome": "#55A868", "manwe": "#DD8452"}
    for n in poly_names:
        vals = [len(r["killed_surfaces"]) for r in s2_rows if r["polytope"] == n]
        if vals:
            bx1.hist(vals, bins=15, alpha=0.65, label=f"{n} (n={len(vals)}, min={min(vals)})", color=colors.get(n, "#4C72B0"))
    bx1.axvline(0, color="#C44E52", linestyle="--", linewidth=1.2, label="Isolated target (0 killed)")
    bx1.set_xlabel("Co-contracted ambient-nef divisors (n_killed)", fontsize=10)
    bx1.set_ylabel("Stage 2 chambers", fontsize=10)
    bx1.set_title("Ambient-Nef Isolation Failure (J|_S = 0)", fontsize=11, fontweight="bold")
    bx1.legend(frameon=False, fontsize=8, loc="upper right")
    bx1.spines["top"].set_visible(False)
    bx1.spines["right"].set_visible(False)

    # Panel 2: AdS-background control vs quadratic chambers (min n_killed & O7 pairings)
    if ads_rows:
        y_q = [min(len(r["killed_surfaces"]) for r in s2_rows if r["polytope"] == n) for n in poly_names]
        y_ads = [min(r["n_killed_surfaces"] for r in ads_rows if r["polytope"] == n) for n in poly_names]
        bx2.bar([i - 0.18 for i in x], y_q, width=0.34, label="Min n_killed (quadratic lift)", color="#4C72B0")
        bx2.bar([i + 0.18 for i in x], y_ads, width=0.34, label="Min n_killed (AdS-bg lift)", color="#DD8452")
        for i, (vq, va) in enumerate(zip(y_q, y_ads)):
            bx2.text(i - 0.18, vq + 0.6, str(vq), ha="center", va="bottom", fontsize=8)
            bx2.text(i + 0.18, va + 0.6, str(va), ha="center", va="bottom", fontsize=8)
        bx2.set_ylim(0, max(y_q + y_ads) * 1.25 + 2)
    bx2.set_xticks(x)
    bx2.set_xticklabels(poly_names, fontsize=9)
    bx2.set_ylabel("Minimum co-contracted divisors", fontsize=10)
    bx2.set_title("Background Independence of Non-Isolation", fontsize=11, fontweight="bold")
    bx2.legend(frameon=False, fontsize=8, loc="upper right")
    bx2.spines["top"].set_visible(False)
    bx2.spines["right"].set_visible(False)

    plt.tight_layout()
    fig2.savefig(out_dir / "fig2_stage2_obstruction_mechanisms.png", dpi=300)
    fig2.savefig(out_dir / "fig2_stage2_obstruction_mechanisms.pdf")
    plt.close(fig2)


def run_all(tracked: bool = False, with_figures: bool = False) -> dict:
    t0 = time.monotonic()
    guards = check_runtime_guards(est_rss_mb=400.0)
    gate_path = HERE / "design_gate.json"
    gate_bytes = gate_path.read_bytes()
    gate = json.loads(gate_bytes.decode("utf-8"), parse_constant=_reject_nan)
    gate_sha = hashlib.sha256(gate_bytes).hexdigest()

    total_tris = sum(c["strict_ready_p2_expected"] for c in gate["cohort"])
    if tracked:
        emit_plan([
            {"phase": "stage0_calibration", "of": len(gate["cohort"]), "unit": "polytopes"},
            {"phase": "stage1_frst", "of": total_tris, "unit": "triangles"},
            {"phase": "stage2_exact", "unit": "chambers"},
            {"phase": "export", "of": 1, "unit": "handoff"},
        ])
        emit_progress(phase="stage0_calibration", step=0, of=len(gate["cohort"]), unit="polytopes")

    df = load_mmns_dataframe()
    stage0 = run_stage0_calibration(df, gate)
    if tracked:
        emit_progress(
            phase="stage0_calibration",
            step=len(gate["cohort"]),
            of=len(gate["cohort"]),
            unit="polytopes",
            m={"strict_ready_total": total_tris},
        )

    stage12 = run_stage1_and_stage2(stage0, report=emit_progress if tracked else None)
    summary = dict(stage12["summary"])
    verdict = compute_verdict(summary)
    elapsed_s = round(time.monotonic() - t0, 2)

    stage0_clean = {"status": stage0["status"], "controls": stage0["controls"]}
    results = {
        "schema": "wave25_B4_results_v1",
        "design_gate_sha256": gate_sha,
        "mmns_source": {"url": MMNS_URL, "sha256": MMNS_SHA256},
        "runtime_guards": guards,
        "elapsed_seconds": elapsed_s,
        "verdict": verdict,
        "summary": summary,
        "stage0": stage0_clean,
        "stage1": {
            "s1_total_triangles": stage12["s1_total_triangles"],
            "s1_frst_complete": stage12["s1_frst_complete"],
            "s1_by_polytope": stage12["s1_by_polytope"],
            "s1_full_rank_2skel_count": stage12["s1_full_rank_2skel_count"],
            "s1_rows": stage12["s1_rows"],
        },
        "stage2": {
            "s2_checked_count": stage12["s2_checked_count"],
            "s2_results": stage12["s2_results"],
        },
        "ads_background_2face_control": stage12["ads_background_2face_control"],
    }

    handoff = {
        "schema": "wave25_B4_handoff_v1",
        "lane": "Link 3 Route b (K3a-P2-other-chamber)",
        "design_gate_sha256": gate_sha,
        "verdict": verdict,
        "link4_readiness": {
            "status": "OPEN_GEOMETRY_ONLY_NO_STABILIZED_VACUUM",
            "short_range_gravity_intake": {"model": "unmatched"},
            "e_schema_v3_compatible": True,
            "e_schema_v3_note": "Geometry-only MMNS other-chamber P2 screen; supplies no stabilized KK scale, tau_a, f_a, or proton-decay parameters.",
        },
        "summary": summary,
        "by_polytope": stage12["s1_by_polytope"],
        "controls": stage0["controls"],
        "stage2_sample": stage12["s2_results"][:15],
        "ads_background_2face_control": stage12["ads_background_2face_control"],
        "elapsed_seconds": elapsed_s,
    }

    if tracked:
        emit_progress(phase="export", step=0, of=1, unit="handoff")
    (HERE / "results.json").write_text(serialize_json(results), encoding="utf-8")
    (HERE / "handoff.json").write_text(serialize_json(handoff), encoding="utf-8")

    if with_figures:
        make_figure(results, HERE / "figures")

    if tracked:
        emit_progress(
            phase="export",
            step=1,
            of=1,
            unit="handoff",
            m={
                "s1_total_triangles": stage12["s1_total_triangles"],
                "s1_full_rank_2skel_count": stage12["s1_full_rank_2skel_count"],
                "n_full_ring_checked": summary["n_full_ring_checked"],
                "n_isolated_contraction_certified": summary["n_isolated_contraction_certified"],
                "n_strict_isolated_candidates": summary["n_strict_isolated_candidates"],
                "n_o7_disjoint_exact": summary["n_o7_disjoint_exact"],
                "n_fw_compatible_gf2": summary["n_fw_compatible_gf2"],
                "n_o7_disjoint_and_fw_compatible": summary["n_o7_disjoint_and_fw_compatible"],
                "n_ads_bg_isolated": summary["n_ads_bg_isolated"],
                "elapsed_seconds": elapsed_s,
            },
        )
    return results


def _no_dup_pairs(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k}")
        out[k] = v
    return out


def load_strict_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_nan, object_pairs_hook=_no_dup_pairs)


def check_outputs(base_dir: Path = HERE) -> dict:
    """Strictly verify committed results.json & handoff.json against design_gate.json & verdict.py."""
    gate_bytes = (base_dir / "design_gate.json").read_bytes()
    gate = json.loads(gate_bytes.decode("utf-8"), parse_constant=_reject_nan, object_pairs_hook=_no_dup_pairs)
    gate_sha = hashlib.sha256(gate_bytes).hexdigest()

    results = load_strict_json(base_dir / "results.json")
    handoff = load_strict_json(base_dir / "handoff.json")

    assert results["schema"] == "wave25_B4_results_v1"
    assert handoff["schema"] == "wave25_B4_handoff_v1"
    assert results["design_gate_sha256"] == gate_sha
    assert handoff["design_gate_sha256"] == gate_sha
    assert results["summary"] == handoff["summary"]
    expected_verdict = compute_verdict(results["summary"])
    assert results["verdict"] == expected_verdict
    assert handoff["verdict"] == expected_verdict
    assert results["stage1"]["s1_total_triangles"] == sum(c["strict_ready_p2_expected"] for c in gate["cohort"])
    assert results["stage1"]["s1_frst_complete"] is True
    assert handoff["link4_readiness"]["short_range_gravity_intake"] == {"model": "unmatched"}
    assert handoff["link4_readiness"]["status"] == "OPEN_GEOMETRY_ONLY_NO_STABILIZED_VACUUM"
    return {
        "status": "CHECK_PASS",
        "design_gate_sha256": gate_sha,
        "verdict": expected_verdict,
        "s1_total_triangles": results["stage1"]["s1_total_triangles"],
        "s2_checked_count": results["stage2"]["s2_checked_count"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tracked", action="store_true", help="Emit structured run progress and write outputs")
    parser.add_argument("--figures", action="store_true", help="Also generate 300-dpi Arial PNG+PDF figures")
    parser.add_argument("--check", action="store_true", help="Verify committed outputs strictly without running sweeps")
    args = parser.parse_args()
    if args.check:
        print(json.dumps(check_outputs(), allow_nan=False))
        return
    res = run_all(tracked=args.tracked, with_figures=args.figures)
    print(json.dumps({"verdict": res["verdict"], "summary": res["summary"], "elapsed_seconds": res["elapsed_seconds"]}, allow_nan=False))


if __name__ == "__main__":
    main()
