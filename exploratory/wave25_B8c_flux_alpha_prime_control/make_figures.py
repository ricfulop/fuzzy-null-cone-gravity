"""Generate 300-dpi Arial-only publication figure for Wave 25 Lane B8c."""
from __future__ import annotations

from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from verdict import loads_strict_json

LANE_DIR = Path(__file__).resolve().parent


def build_figures(lane_dir: Path = LANE_DIR) -> tuple[Path, Path]:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": "#222222",
            "axes.linewidth": 0.9,
            "xtick.direction": "in",
            "ytick.direction": "in",
        }
    )

    c2 = loads_strict_json((lane_dir / "results" / "c2_m_lattice_obstructions.json").read_text(encoding="utf-8"))
    c3 = loads_strict_json((lane_dir / "results" / "c3_bbhl_alpha_prime_control.json").read_text(encoding="utf-8"))
    c4 = loads_strict_json((lane_dir / "results" / "c4_high_l_intake.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.4), dpi=300)
    fig.subplots_adjust(wspace=0.28, left=0.125, right=0.985, top=0.84, bottom=0.14)

    # Panel A: Triangulation-independent M-equivalence KKLT spread R* directly from C2 & C4 exact Fractions
    ax = axes[0]
    b1b_recs = c2["all_11_b1b_marks_exact_m_duals"]
    r106 = c4["ks106_4_17_verified_marks"][0]
    items_a: list[tuple[str, float, str, str]] = [
        ("KS_74_4_04 R11/R13", float(Fraction(b1b_recs[0]["kklt_6_1_spread_exact"])), b1b_recs[0]["kklt_6_1_spread_exact"], "#b2182b"),
        ("KS_75_3_08 R11/R13*", float(Fraction(b1b_recs[7]["kklt_6_1_spread_exact"])), b1b_recs[7]["kklt_6_1_spread_exact"], "#d6604d"),
        ("KS_74_4_05 R20", float(Fraction(b1b_recs[2]["kklt_6_1_spread_exact"])), b1b_recs[2]["kklt_6_1_spread_exact"], "#d6604d"),
        ("KS_74_4_05 R18", float(Fraction(b1b_recs[3]["kklt_6_1_spread_exact"])), b1b_recs[3]["kklt_6_1_spread_exact"], "#d6604d"),
        ("KS_74_4_29 R52b", float(Fraction(b1b_recs[6]["kklt_6_1_spread_exact"])), b1b_recs[6]["kklt_6_1_spread_exact"], "#f4a582"),
        ("KS_106_4_17 R19/R30", float(Fraction(r106["exact_kklt_spread_R_star"])), r106["exact_kklt_spread_R_star"], "#2166ac"),
        ("KS_74_4_28 R69", float(Fraction(b1b_recs[4]["kklt_6_1_spread_exact"])), b1b_recs[4]["kklt_6_1_spread_exact"], "#f4a582"),
        ("KS_74_4_29 R52a", float(Fraction(b1b_recs[5]["kklt_6_1_spread_exact"])), b1b_recs[5]["kklt_6_1_spread_exact"], "#f4a582"),
        ("KS_59_3_02 R7/R27*", float(Fraction(b1b_recs[9]["kklt_6_1_spread_exact"])), b1b_recs[9]["kklt_6_1_spread_exact"], "#1b7837"),
    ]
    labels_a = [x[0] for x in items_a]
    vals_a = [x[1] for x in items_a]
    exact_strs_a = [x[2] for x in items_a]
    colors_a = [x[3] for x in items_a]
    y_pos = np.arange(len(labels_a))
    bars = ax.barh(y_pos, vals_a, color=colors_a, edgecolor="#222222", linewidth=0.7, height=0.62)
    ax.axvline(1.0, color="#1b7837", linestyle="--", linewidth=1.1, label="R* = 1 (aligned control)")
    ax.set_xscale("log")
    ax.set_xlim(0.7, 220.0)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels_a, fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlabel("KKLT (6:1) M-Lattice Spread Lower Bound R*", fontsize=9.5, fontweight="bold")
    ax.set_title("A. Universal K_ext Spread Bounds (*index-2)", fontsize=10.5, fontweight="bold", pad=10)
    for b, v, s in zip(bars, vals_a, exact_strs_a):
        ax.text(v * 1.10, b.get_y() + b.get_height() / 2.0, f"{v:.2f}x ({s})", va="center", ha="left", fontsize=7.5)
    ax.legend(loc="lower right", frameon=True, fontsize=8)

    # Panel B: Exact Fraction contracted-bulk (t^S=0) Farkas dual lower bounds on KS_74_4_04 R11
    ax = axes[1]
    r11 = c2["ks74_04_r11"]
    rays = ["16", "24", "40", "78", "79", "80", "81", "82"]
    cy_bounds = [float(Fraction(r11["farkas_duals_contracted_cy"][k]["min_t_lower_bound"])) for k in rays]
    kv_bounds = [float(Fraction(r11["farkas_duals_contracted_kv"][k]["min_t_lower_bound"])) for k in rays]
    x_pos = np.arange(len(rays))
    w = 0.36
    ax.bar(
        x_pos - w / 2, cy_bounds, width=w, color="#2166ac", edgecolor="#222222", linewidth=0.7,
        label=f"Contracted CY ({r11['contracted_bulk_cy_rows']} rows)",
    )
    ax.bar(
        x_pos + w / 2, kv_bounds, width=w, color="#92c5de", edgecolor="#222222", linewidth=0.7,
        label=f"Contracted KV ({r11['contracted_bulk_kv_rows']} rows)",
    )
    ax.set_yscale("log")
    ax.set_ylim(10.0, 9000.0)
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"R{k}" for k in rays], fontsize=8.5)
    ax.set_ylabel("Exact Farkas Min Kahler Coord t^r >= sum(lam)", fontsize=9.5, fontweight="bold")
    ax.set_title("B. R11 Contracted (t^S=0) Exact Farkas Duals", fontsize=10.5, fontweight="bold", pad=10)
    for i, (vc, vk) in enumerate(zip(cy_bounds, kv_bounds)):
        lbl_c = f"{int(vc)}" if vc == int(vc) else f"{vc:.1f}"
        ax.text(i - w / 2, vc * 1.12, lbl_c, ha="center", va="bottom", fontsize=7.2, color="#1a4e8a")
        ax.text(i + w / 2, vk * 1.12, f"{int(vk)}", ha="center", va="bottom", fontsize=7.2, color="#333333")
    ax.legend(loc="upper left", frameon=True, fontsize=8)

    # Panel C: 80-digit BBHL alpha'^3 volume floor V_min(|xi_hat|/(2V) <= 0.05) vs g_s
    ax = axes[2]
    gs_grid = np.linspace(0.04, 0.21, 100)
    xi_04_abs = abs(c3["bbhl_reference_champions"]["KS_74_4_04_chi_140_w8"]["xi_bbhl"])
    xi_106_abs = abs(c3["bbhl_reference_champions"]["KS_106_4_17_chi_204_w4"]["xi_bbhl"])
    ax.plot(gs_grid, 10.0 * xi_04_abs / (gs_grid ** 1.5), color="#b2182b", linewidth=1.6, label="KS_74_4_04 (chi=+140)")
    ax.plot(gs_grid, 10.0 * xi_106_abs / (gs_grid ** 1.5), color="#2166ac", linewidth=1.6, label="KS_106_4_17 (chi=+204)")
    ax.axhline(200.0, color="#666666", linestyle=":", linewidth=1.1, label="Synthetic V_E = 200 line")

    b6_pts = c3["expects_from_B8c_ks74_04"]
    b1c_pts = c3["expects_from_B8c_ks106_17_conditional"]
    ax.scatter([p["g_s"] for p in b6_pts], [p["V_min_for_alpha_prime_0p05"] for p in b6_pts],
               color="#b2182b", edgecolor="#222222", s=42, zorder=5, label="B6b finalists (04)")
    ax.scatter([p["g_s"] for p in b1c_pts], [p["V_min_for_alpha_prime_0p05"] for p in b1c_pts],
               color="#2166ac", marker="^", edgecolor="#222222", s=46, zorder=5, label="B1c finalists (106)")

    # Annotate the 1:2:3 ladder w[14], w[72], w[4] cleanly
    by_idx = {p["witness_index"]: p for p in b1c_pts}
    for idx, tag, dx, dy in [
        (14, "w[14] Q=18", 0.015, 110.0),
        (72, "w[72] Q=36 (even)", 0.014, 38.0),
        (4, "w[4] Q=14", -0.025, -24.0),
        (64, "w[64] Q=34", 0.012, -135.0),
    ]:
        pt = by_idx[idx]
        ax.annotate(
            tag,
            xy=(pt["g_s"], pt["V_min_for_alpha_prime_0p05"]),
            xytext=(pt["g_s"] + dx, pt["V_min_for_alpha_prime_0p05"] + dy),
            fontsize=7.5,
            arrowprops={"arrowstyle": "-", "color": "#444444", "lw": 0.6},
        )

    ax.set_yscale("log")
    ax.set_xlim(0.035, 0.215)
    ax.set_ylim(30.0, 900.0)
    ax.set_xlabel("String Coupling g_s", fontsize=9.5, fontweight="bold")
    ax.set_ylabel("Min Einstein Vol V_E,min (|xi_hat|/(2V_E) <= 0.05)", fontsize=9.5, fontweight="bold")
    ax.set_title("C. Negative-xi BBHL alpha'^3 Thresholds", fontsize=10.5, fontweight="bold", pad=10)
    ax.legend(loc="upper right", frameon=True, fontsize=7.5)

    fig.suptitle(
        "Wave 25 B8c: M-Lattice Obstructions, Contracted-Bulk Farkas Duals, and Negative-xi BBHL Controls",
        fontsize=12.0,
        fontweight="bold",
        y=0.96,
    )

    fig_dir = lane_dir / "figures"
    fig_dir.mkdir(exist_ok=True)
    png_path = fig_dir / "b8c_flux_alpha_prime_landscape.png"
    pdf_path = fig_dir / "b8c_flux_alpha_prime_landscape.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, dpi=300)
    plt.close(fig)
    return png_path, pdf_path


if __name__ == "__main__":
    p_png, p_pdf = build_figures(LANE_DIR)
    print("FIGURES OK:", p_png.name, p_pdf.name)
