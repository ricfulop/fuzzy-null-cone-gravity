"""Generate the 300-dpi Arial-only publication figure for Wave 25 Lane B8a-KS74-Kahler-ExtCone.

Panels:
  (A) All-11/11 B1b Case I triangulation-independent exact-Fraction KKLT spread R* across K_ext
      (9/9 h11>=74 obstructed [2.52x..33.67x] vs unique KS_59_3_02 R7/R27 R*=1.000 positive control)
  (B) Globally concave Khovanskii-Teissier alignment (ratio spread & active wall fractions)
      on KS_74_4_04 R11/R13, KS_74_4_28 R69, and KS_59_3_02 R7 across ambient K_V & CY3 cones
  (C) Exact-Fraction contracted-bulk Farkas lower bounds (min t^r on KV & CY3 cones for R11/R69)
      showing D_r W = -t^r W/(2V) = 0 obstruction on all fluxless-SO(8) missing rigid E3s
  (D) Certified K_ext bistellar flop walk (genuine 2-face CY3 flops vs facet flips) & stretched
      tip volumes V_tip alongside chi > 0 => xi_BBHL < 0 standard-LVS sign obstruction.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import pin_loader as pl


def _configure_arial() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.color": "#222222",
            "ytick.color": "#222222",
            "text.color": "#111111",
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.2,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.0,
            "legend.fontsize": 7.8,
        }
    )


def build_figure(lane_dir: Path = pl.LANE_DIR) -> dict[str, Any]:
    _configure_arial()
    k2a = pl.strict_json_loads((lane_dir / "results" / "k2a_lin_equiv_all11.json").read_text(encoding="utf-8"))
    k14 = pl.strict_json_loads((lane_dir / "results" / "b8a_k1_k4_results.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6), dpi=300)
    fig.patch.set_facecolor("white")

    # ---------------- Panel A: All-11/11 Exact Triangulation-Independent Spread R* ----------------
    ax = axes[0, 0]
    recs = sorted(k2a["records"], key=lambda r: (-r["lp_min_kklt_spread_tauS_ge_0"], r["mark_id"]))
    labels = []
    vals = []
    colors = []
    for r in recs:
        short = r["mark_id"].replace("_CASE1_", " ").rsplit("_", 1)[0]
        if r["mark_id"].endswith("303c02cf"):
            short += " (a)"
        elif r["mark_id"].endswith("679d5094"):
            short += " (b)"
        labels.append(short)
        vals.append(r["lp_min_kklt_spread_tauS_ge_0"])
        if not r["triangulation_independent_obstructed"]:
            colors.append("#1B7837")  # green positive control
        elif r["parent_polytope_id"] == "KS_74_4_04":
            colors.append("#B2182B")  # crimson primary champion
        elif r["parent_polytope_id"] == "KS_74_4_28":
            colors.append("#2166AC")  # blue R69 control
        else:
            colors.append("#E08214")  # orange other h11>=74

    y_pos = np.arange(len(labels))
    bars = ax.barh(y_pos, vals, color=colors, edgecolor="#222222", linewidth=0.6, height=0.72)
    ax.axvline(1.0, color="#1B7837", linestyle="--", linewidth=1.1, label="Uniform KKLT alignment (R* = 1)")
    ax.set_xscale("log")
    ax.set_xlim(0.75, 90.0)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlabel("Exact Flop-Invariant Min KKLT Spread R* = max(tau/N) / min(tau/N)")
    ax.set_title("A. All-11/11 Case I Linear-Equivalence Obstruction Across K_ext", fontweight="bold", pad=8)
    for bar, r in zip(bars, recs):
        w = bar.get_width()
        tag = f" {r['exact_min_kklt_spread']} ({w:.2f}x)" if r["exact_min_kklt_spread"] != "1" else " 1 (pos. ctrl)"
        ax.text(w * 1.06, bar.get_y() + bar.get_height() / 2, tag, va="center", ha="left", fontsize=7.2)
    ax.grid(axis="x", linestyle=":", alpha=0.45)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.9)

    # ---------------- Panel B: Concave Khovanskii-Teissier Active Walls & Ratio Spread ----------------
    ax = axes[0, 1]
    ch_order = [
        ("KS_74_4_04_R11_canonical", "KS_74_4_04\nR11"),
        ("KS_74_4_04_R13_canonical", "KS_74_4_04\nR13"),
        ("KS_74_4_28_R69_canonical", "KS_74_4_28\nR69"),
        ("KS_59_3_02_R7_positive_control", "KS_59_3_02\nR7 (ctrl)"),
    ]
    k2b = k14["K2_alignment"]["K2b_chambers"]
    x = np.arange(len(ch_order))
    amb_act_pct = []
    cy3_act_pct = []
    amb_dev = []
    for cid, _ in ch_order:
        u_amb = k2b[cid]["concave_alignment_by_target"]["uniform_so8_6_e3_1"]["ambient_KV"]
        u_cy3 = k2b[cid]["concave_alignment_by_target"]["uniform_so8_6_e3_1"]["cy3_W_ce"]
        amb_act_pct.append(100.0 * u_amb["active_walls_count"] / max(1, u_amb["total_walls_count"]))
        cy3_act_pct.append(100.0 * u_cy3["active_walls_count"] / max(1, u_cy3["total_walls_count"]))
        amb_dev.append(u_amb["max_alignment_deviation"])

    w_bar = 0.34
    b1 = ax.bar(x - w_bar / 2, amb_act_pct, width=w_bar, color="#2166AC", edgecolor="#222222", linewidth=0.6, label="Ambient K_V active walls (%)")
    b2 = ax.bar(x + w_bar / 2, cy3_act_pct, width=w_bar, color="#D6604D", edgecolor="#222222", linewidth=0.6, label="CY3 effective W_ce active walls (%)")
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in ch_order])
    ax.set_ylabel("Walls Driven to Zero at Concave Optimum (%)")
    ax.set_ylim(0, max(100.0, max(amb_act_pct + cy3_act_pct) * 1.25))
    ax.set_title("B. Globally Concave Khovanskii-Teissier Boundary Pinning", fontweight="bold", pad=8)
    for bar, val in zip(b1, amb_act_pct):
        ax.text(bar.get_x() + bar.get_width() / 2, val + 1.5, f"{val:.1f}%", ha="center", va="bottom", fontsize=7.3)
    for bar, val in zip(b2, cy3_act_pct):
        ax.text(bar.get_x() + bar.get_width() / 2, val + 1.5, f"{val:.1f}%", ha="center", va="bottom", fontsize=7.3)
    ax.grid(axis="y", linestyle=":", alpha=0.45)
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.9)

    # ---------------- Panel C: Exact-Fraction Contracted-Bulk Farkas Lower Bounds (R11) ----------------
    ax = axes[1, 0]
    f_r11 = k14["K3_extcone_and_farkas"]["chambers"]["KS_74_4_04_R11_canonical"]["exact_fraction_farkas_presolve"]
    rays_plot = ["ray_16", "ray_24", "ray_40", "ray_82", "ray_78", "ray_79", "ray_80", "ray_81"]
    r_labels = [rk.replace("ray_", "D_") for rk in rays_plot if rk in f_r11]
    kv_lbs = [f_r11[rk]["contracted_bulk_KV"]["exact_lower_bound_float"] for rk in rays_plot if rk in f_r11]
    cy_lbs = [f_r11[rk]["contracted_bulk_CY3"]["exact_lower_bound_float"] for rk in rays_plot if rk in f_r11]
    xr = np.arange(len(r_labels))
    ax.bar(xr - 0.18, kv_lbs, width=0.35, color="#4393C3", edgecolor="#222222", linewidth=0.6, label="Contracted Bulk K_V (v_C >= 1)")
    ax.bar(xr + 0.18, cy_lbs, width=0.35, color="#B2182B", edgecolor="#222222", linewidth=0.6, label="Contracted Bulk CY3 W_ce (v_C >= 1)")
    ax.set_yscale("log")
    ax.set_ylim(10.0, max(kv_lbs) * 18.0)
    ax.set_xticks(xr)
    ax.set_xticklabels(r_labels)
    ax.set_ylabel("Exact-Fraction Farkas Min t^r (Strict > 0)")
    ax.set_title("C. R11 Contracted-Bulk Exact Farkas Bounds (D_r W = 0 Obstructed)", fontweight="bold", pad=8)
    for i, (kv_v, cy_v) in enumerate(zip(kv_lbs, cy_lbs)):
        ax.text(i - 0.18, kv_v * 1.15, f"{kv_v:.0f}", ha="center", va="bottom", fontsize=6.8, rotation=35)
        ax.text(i + 0.18, cy_v * 1.15, f"{cy_v:.0f}", ha="center", va="bottom", fontsize=6.8, rotation=35)
    ax.grid(axis="y", linestyle=":", alpha=0.45)
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, ncol=2)

    # ---------------- Panel D: Stretched Cone Tip Volumes & K_ext Flop Walk Summary ----------------
    ax = axes[1, 1]
    v_amb = [k2b[cid]["stretched_ambient_tip"]["V_tip"] for cid, _ in ch_order]
    v_cy3 = [k2b[cid]["stretched_cy3_tip"]["V_tip"] for cid, _ in ch_order]
    k3_ch = k14["K3_extcone_and_farkas"]["chambers"]
    ax.bar(x - 0.18, v_amb, width=0.35, color="#5E3C99", edgecolor="#222222", linewidth=0.6, label="Stretched Ambient K_V V_tip")
    ax.bar(x + 0.18, v_cy3, width=0.35, color="#E66101", edgecolor="#222222", linewidth=0.6, label="Stretched CY3 W_ce V_tip")
    ax.set_yscale("log")
    ax.set_ylim(1e2, max(v_amb) * 40.0)
    ax.set_xticks(x)
    xlabels_d = []
    for cid, short in ch_order:
        w = k3_ch[cid]["extcone_flop_walk"]
        chi = k14["K1_geometry"]["chambers"][cid]["chi"]
        xlabels_d.append(f"{short}\nchi=+{chi}, {w['chambers_evaluated']} ch ({w['genuine_cy3_2face_flops_found']} 2f)")
    ax.set_xticklabels(xlabels_d, fontsize=7.4)
    ax.set_ylabel("Stretched-Cone Tip Volume V_tip (String Units)")
    ax.set_title("D. Stretched Tip Volumes, BBHL chi>0 (xi<0) & K_ext Flop Walk", fontweight="bold", pad=8)
    for i, (va, vc) in enumerate(zip(v_amb, v_cy3)):
        ax.text(i - 0.18, va * 1.25, f"{va:.1e}", ha="center", va="bottom", fontsize=6.8)
        ax.text(i + 0.18, vc * 1.25, f"{vc:.1e}", ha="center", va="bottom", fontsize=6.8)
    ax.grid(axis="y", linestyle=":", alpha=0.45)
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.9)

    fig.suptitle(
        "Wave 25 Lane B8a-KS74-Kahler-ExtCone: Triangulation-Invariant Alignment Obstructions, Farkas Bounds & K_ext Flops",
        fontsize=11.5,
        fontweight="bold",
        y=0.985,
    )
    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])

    fig_dir = lane_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    png_path = fig_dir / "b8a_kahler_extcone_summary.png"
    pdf_path = fig_dir / "b8a_kahler_extcone_summary.pdf"
    fig.savefig(png_path, dpi=300, facecolor="white")
    fig.savefig(pdf_path, dpi=300, facecolor="white")
    plt.close(fig)

    png_sha, png_bytes = pl.sha256_file(png_path)
    pdf_sha, pdf_bytes = pl.sha256_file(pdf_path)
    return {
        "png_relpath": "figures/b8a_kahler_extcone_summary.png",
        "png_sha256": png_sha,
        "png_bytes": png_bytes,
        "pdf_relpath": "figures/b8a_kahler_extcone_summary.pdf",
        "pdf_sha256": pdf_sha,
        "pdf_bytes": pdf_bytes,
    }


if __name__ == "__main__":
    info = build_figure()
    print(f"Figure built: PNG {info['png_sha256'][:12]} ({info['png_bytes']} B), PDF {info['pdf_sha256'][:12]} ({info['pdf_bytes']} B)")
