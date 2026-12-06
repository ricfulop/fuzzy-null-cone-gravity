"""Publication-grade Arial-only 300-dpi PNG+PDF figure generator for Wave 25 Lane B1c."""

from __future__ import annotations

import hashlib
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verdict as V


def build_figure(results_path: Path | None = None, out_dir: Path | None = None) -> dict[str, str]:
    res = V.load_strict_json(results_path or (HERE / "results" / "b1c_results.json"))
    fig_dir = out_dir or (HERE / "figures")
    fig_dir.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.edgecolor": "#2C3E50",
            "axes.linewidth": 0.9,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "text.parse_math": False,
        }
    )

    p3 = res["P3_ks106_4_17_exact_hkty_gv"]
    w_all = p3["passing_2shell_witnesses"]
    w_lp = [w for w in w_all if w["is_lp_complete_multishell_finalist"] and not w["all_even_both"]]
    w_ae = [w for w in w_all if w["is_lp_complete_multishell_finalist"] and w["all_even_both"]]
    w_s2 = [w for w in w_all if not w["is_lp_complete_multishell_finalist"]]

    from matplotlib.ticker import FuncFormatter

    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(13.6, 5.4), dpi=300)
    fig.subplots_adjust(left=0.09, right=0.97, top=0.83, bottom=0.14, wspace=0.30)

    # ---- Panel (a): KS_106_4_17 Case I Bulk D7-Flux Headroom vs |W_0|_DKM ----
    def _plot_group(rows, color, marker, size, label, z):
        if not rows:
            return
        xs = [r["case_I_su7_so3_headroom_float"] for r in rows]
        ys = [
            (r["multi_shell_li2"]["w0_dkm"] if r.get("is_lp_complete_multishell_finalist") else r["two_shell_w0_dkm"])
            for r in rows
        ]
        ax0.scatter(xs, ys, c=color, marker=marker, s=size, edgecolors="white", linewidths=0.6, label=label, zorder=z)

    _plot_group(w_s2, "#7F8C8D", "o", 48, "2-shell LP-complete s2 (8 witnesses)", 3)
    _plot_group(w_lp, "#1B6CA8", "s", 64, "5-shell Li2 LP-complete even-M (10 witnesses)", 4)
    _plot_group(w_ae, "#C0392B", "*", 155, "5-shell Li2 ALL-EVEN (2Z)^4x(2Z)^4 (w[72,73])", 5)

    # Reference KS_74_4_04 ceiling (w[8,9]: headroom = 25.5, |W0| = 1.015e-12)
    ax0.axvline(25.5, color="#D35400", linestyle="--", linewidth=1.3, label="KS_74_4_04 max headroom (+25.5, B6b w[8])")
    ax0.scatter([25.5], [1.015e-12], c="#D35400", marker="D", s=58, edgecolors="white", linewidths=0.6, zorder=4)

    annots = [
        (38.5, 6.512e-6, "w[4,5] Q=14\n+38.5, g_s=0.184", (30.2, 2.2e-5), "#1B6CA8"),
        (34.5, 6.512e-6, "w[14,15] Q=18\n+34.5, g_s=0.061", (27.6, 5.5e-7), "#1B6CA8"),
        (16.5, 6.512e-6, "w[72,73] ALL-EVEN\nQ=36, +16.5, g_s=0.122", (6.8, 2.5e-5), "#C0392B"),
        (18.5, 6.156e-8, "w[64,65] Q=34\ng_s=0.046, 6.2e-8", (7.0, 2.0e-9), "#1B6CA8"),
        (18.5, 4.693e-13, "w[62,63] Q=34\n|W0|=4.7e-13", (11.5, 4.5e-12), "#555555"),
    ]
    for x, y, txt, xy_txt, col in annots:
        ax0.annotate(
            txt,
            xy=(x, y),
            xytext=xy_txt,
            fontsize=7.6,
            color=col,
            fontweight="bold" if col == "#C0392B" else "normal",
            arrowprops={"arrowstyle": "->", "color": col, "lw": 0.85, "shrinkA": 2, "shrinkB": 4},
        )

    ax0.set_yscale("log")
    ax0.set_xlim(5.0, 42.5)
    ax0.set_ylim(1.0e-14, 1.5e-4)
    ax0.set_yticks([1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4])
    ax0.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"1e{int(round(math.log10(y)))}" if y > 0 else ""))
    ax0.yaxis.set_minor_formatter(FuncFormatter(lambda y, _: ""))
    ax0.set_xlabel("Remaining Case I SU(7)xSO(3) Bulk D7-Flux Headroom  L_net - Q  (L_net = 52.5)", fontsize=9.5)
    ax0.set_ylabel("Exact HKTY Flux Superpotential  |W_0|_DKM", fontsize=9.5)
    ax0.set_title("(a) KS_106_4_17 Exact-HKTY Champions vs KS_74_4_04 Ceiling", fontsize=10.5, fontweight="bold")
    ax0.grid(True, which="both", linestyle=":", alpha=0.45)
    ax0.legend(loc="lower right", fontsize=7.5, framealpha=0.92)

    # ---- Panel (b): Unconditional Zero-Flux Neutral C1 Rank Under B_CaseI = (1/2)[R_bulk] ----
    marks = res["P2_high_L_moritz_trilayer_screen"]["certified_case1_marks"]
    p2_unique = {}
    for m in marks:
        if m["surface_type"] == "P2" and m["polytope_id"] not in p2_unique:
            p2_unique[m["polytope_id"]] = m

    rows_b = [
        ("KS_74_4_04\n(B1b L=40)", 69, 73, 4, "Blown-up K3 (D^3=-4)"),
        ("KS_86_4_01\n(B1c L=46)", p2_unique["KS_86_4_01"]["b_case1_fw_audit"]["neutral_rank_unconditional_zero_flux"], 85, len(p2_unique["KS_86_4_01"]["b_case1_fw_audit"]["deficit_e3_list"]), "Blown-up K3 (D^3=-3)"),
        ("KS_106_4_17\n(B1c L=56)", p2_unique["KS_106_4_17"]["b_case1_fw_audit"]["neutral_rank_unconditional_zero_flux"], 105, len(p2_unique["KS_106_4_17"]["b_case1_fw_audit"]["deficit_e3_list"]), "Smooth K3 (D^3=0)"),
        ("KS_110_4_03\n(B1c L=58)", p2_unique["KS_110_4_03"]["b_case1_fw_audit"]["neutral_rank_unconditional_zero_flux"], 109, len(p2_unique["KS_110_4_03"]["b_case1_fw_audit"]["deficit_e3_list"]), "Blown-up K3 (D^3=-2)"),
        ("KS_114_4_03\n(B1c L=60)", p2_unique["KS_114_4_03"]["b_case1_fw_audit"]["neutral_rank_unconditional_zero_flux"], 113, len(p2_unique["KS_114_4_03"]["b_case1_fw_audit"]["deficit_e3_list"]), "Smooth K3 (D^3=0)"),
        ("KS_114_4_05\n(B1c L=60)", p2_unique["KS_114_4_05"]["b_case1_fw_audit"]["neutral_rank_unconditional_zero_flux"], 113, len(p2_unique["KS_114_4_05"]["b_case1_fw_audit"]["deficit_e3_list"]), "Smooth K3 (D^3=0)"),
    ]

    y_pos = np.arange(len(rows_b))
    pcts = [100.0 * r[1] / r[2] for r in rows_b]
    colors = ["#117A65" if r[3] == 0 else "#5D6D7E" for r in rows_b]
    bars = ax1.barh(y_pos, pcts, height=0.58, color=colors, edgecolor="#2C3E50", linewidth=0.8, zorder=3)
    ax1.axvline(100.0, color="#117A65", linestyle=":", linewidth=1.2, zorder=2)

    for idx_b, (bar, r) in enumerate(zip(bars, rows_b)):
        lbl_txt = f"{r[1]}/{r[2]} ({r[3]} def.) | {r[4]}"
        ax1.text(
            bar.get_width() - 0.6 if bar.get_width() > 96.5 else bar.get_width() + 0.3,
            bar.get_y() + bar.get_height() / 2.0,
            lbl_txt,
            va="center",
            ha="right" if bar.get_width() > 96.5 else "left",
            fontsize=7.6,
            color="white" if bar.get_width() > 96.5 else "#2C3E50",
            fontweight="bold" if r[3] == 0 else "normal",
        )

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([r[0] for r in rows_b], fontsize=8.4)
    ax1.set_xlim(90.0, 101.2)
    ax1.set_xlabel("Unconditional Zero-Flux Neutral C1 Rank Under B_CaseI = (1/2)[R_bulk] (% of h11 - 1)", fontsize=9.2)
    ax1.set_title("(b) B_CaseI Unimodular E3 Pullback & Mobile K3 Fiber Audit", fontsize=10.5, fontweight="bold")
    ax1.grid(True, axis="x", linestyle=":", alpha=0.45)

    fig.suptitle(
        "Wave 25 Lane B1c: High-h11 KS Census (762 Polytopes) -- KS_106_4_17 (L=56, 105/105 Zero-Deficit FW, All-Even HKTY)",
        fontsize=11.5,
        fontweight="bold",
        y=0.95,
    )

    png_path = fig_dir / "b1c_high_l_ks_landscape.png"
    pdf_path = fig_dir / "b1c_high_l_ks_landscape.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, dpi=300)
    plt.close(fig)
    return {
        "png_path": str(png_path.relative_to(HERE)),
        "png_sha256": hashlib.sha256(png_path.read_bytes()).hexdigest(),
        "pdf_path": str(pdf_path.relative_to(HERE)),
        "pdf_sha256": hashlib.sha256(pdf_path.read_bytes()).hexdigest(),
    }


if __name__ == "__main__":
    info = build_figure()
    print("Built figures:", info)
