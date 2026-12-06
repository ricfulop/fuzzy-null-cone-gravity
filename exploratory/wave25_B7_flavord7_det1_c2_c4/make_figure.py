"""Generate Arial-only 300-dpi 3-panel summary figure (PNG + PDF) for Lane B7-FlavorD7-C2C4."""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch


def _configure_arial() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.bf": "Arial:bold",
            "mathtext.it": "Arial:italic",
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
        }
    )


def render_summary_figure(results: dict[str, Any], out_dir: Path) -> dict[str, str]:
    _configure_arial()
    out_dir.mkdir(parents=True, exist_ok=True)
    png_path = out_dir / "b7_flavord7_case_i_summary.png"
    pdf_path = out_dir / "b7_flavord7_case_i_summary.pdf"

    fig = plt.figure(figsize=(16.5, 5.6), dpi=300, facecolor="white")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.18, 1.25, 1.07], wspace=0.26, left=0.08, right=0.985, top=0.83, bottom=0.14)

    fig.suptitle(
        "Wave 25 B7-FlavorD7-C2C4: Case I Unlock (8/8 Rays), Universal Flavor-D7 No-Go, K3-O7 Whitney & det=1 FW Audit",
        fontsize=12.5,
        fontweight="bold",
        color="#111111",
        y=0.96,
    )
    fig.text(
        0.5,
        0.905,
        "Zero tracked runs ($0) | Verdict: CONDITIONAL_CASE_I_OR_FLAVOR_D7_OPEN | 26 Pure-Init Lean 4.36.0 Thms (12/12 Mut) | All 5 B1b det=1 Champions",
        ha="center",
        va="center",
        fontsize=9.2,
        color="#444444",
    )

    # ---- Panel (a): Exact Case I SU(7)xSO(3) Tadpole Margins (L_all - Q - 7/2) ----
    ax_a = fig.add_subplot(gs[0, 0])
    joins = results["probes"]["P1"]["P1b_alternate_eq465_rays_voxel_1375"]["racetrack_and_pfv_tadpole_joins"]
    label_map = {
        "KS_74_4_04_15cone_Qmin7": "04 (15c Q=7)",
        "KS_74_4_05_native_Qmin9": "05 (nat Q=9)",
        "KS_74_4_04_native_Qmin10": "04 (nat Q=10)",
        "KS_74_4_04_15cone_w8_B6b_HKTY": "04 w[8] (Q=11)",
        "KS_74_4_28_native_Qmin12": "28 (nat Q=12)",
        "KS_74_4_04_15cone_alleven_Q14": "04 w[17] (Q=14)",
        "KS_74_4_05_native_alleven_Q18": "05 even (Q=18)",
        "KS_74_4_04_native_alleven_Q20": "04 even (Q=20)",
        "KS_74_4_04_15cone_w41_racetrack": "04 w[41] (Q=23)",
        "KS_74_4_28_#10_oppsign_racetrack": "28 #10 (Q=32)",
        "KS_74_4_28_#2x2_alleven_racetrack": "28 #2x2 (Q=38)",
    }
    ordered_keys = [
        "KS_74_4_04_15cone_Qmin7",
        "KS_74_4_05_native_Qmin9",
        "KS_74_4_04_native_Qmin10",
        "KS_74_4_04_15cone_w8_B6b_HKTY",
        "KS_74_4_28_native_Qmin12",
        "KS_74_4_04_15cone_alleven_Q14",
        "KS_74_4_05_native_alleven_Q18",
        "KS_74_4_04_native_alleven_Q20",
        "KS_74_4_04_15cone_w41_racetrack",
        "KS_74_4_28_#10_oppsign_racetrack",
        "KS_74_4_28_#2x2_alleven_racetrack",
    ]
    jmap = {j["lead"]: j for j in joins}
    labels = [label_map[k] for k in ordered_keys]
    vals = [float(Fraction(jmap[k]["margin_SU7xSO3_exact_L_minus_7_2"])) for k in ordered_keys]
    colors = [
        "#1b7f4c" if v > 10.0 else ("#2f8f83" if v >= 0.0 else "#c0392b")
        for v in vals
    ]
    y_pos = list(range(len(labels)))[::-1]
    ax_a.barh(y_pos, vals, color=colors, height=0.68, edgecolor="#222222", linewidth=0.5)
    ax_a.axvline(0.0, color="#111111", linewidth=1.1, linestyle="-")
    for y, v in zip(y_pos, vals):
        if v >= 0:
            ax_a.text(v + 0.7, y, f"+{v:.1f}", va="center", ha="left", fontsize=7.8, fontweight="bold", color="#1a1a1a")
        else:
            ax_a.text(v - 0.7, y, f"{v:.1f}", va="center", ha="right", fontsize=7.8, fontweight="bold", color="#b02a1e")
    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(labels, fontsize=8.0)
    ax_a.set_xlim(-8.5, 37.5)
    ax_a.set_xlabel("Exact Case I Net Margin: L_all - Q_PFV - 7/2  (L_bulk = 39.25)", fontsize=8.4, fontweight="bold")
    ax_a.set_title("(a) Case I SU(7)xSO(3) Margins (8/8 Rays Certified)", fontsize=9.6, fontweight="bold", pad=8)
    ax_a.grid(axis="x", linestyle=":", alpha=0.45, color="#888888")
    ax_a.set_axisbelow(True)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)

    # ---- Panel (b): Universal Perturbative Flavor-D7 & Case I Quiver Classification ----
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.set_xlim(0, 10)
    ax_b.set_ylim(0, 10)
    ax_b.axis("off")
    ax_b.set_title("(b) Local Quiver & Arbitrary Flavor-D7 Audit (P2a-P2d)", fontsize=9.6, fontweight="bold", pad=8)

    rows_b = [
        ("dP0 Case II (USp/SO)", "0 / 240 sym-free", "n_S >= 1, n_A <= 2", "OBSTRUCTED", "#fdecea", "#b02a1e"),
        ("dP1 Case II (O-line)", "0 / 288 sym-free", "3F1-F3 = +/-16", "OBSTRUCTED", "#fdecea", "#b02a1e"),
        ("F0 O7-Disjoint (4 O3)", "0 / 4 involutions", "n_S = n_A lock", "OBSTRUCTED", "#fdecea", "#b02a1e"),
        ("F0 Case I (1612 Ph II)", "0 sym-free (3 gen)", "n_S = 2, [H] != 0", "OBSTRUCTED", "#fdecea", "#b02a1e"),
        ("dP1 Case I (Ph IIA/B)", "Requires [H] != 0", "O7 sign & phase", "OPEN ([H]!=0)", "#fef5e7", "#b9770e"),
        ("dP0 Case I (O7-, h=0)", "n_S = 0, n_A = 3", "SU(7)xSO(3) / F=3", "CONDITIONAL", "#e8f8f0", "#1b7f4c"),
    ]

    # Column headers
    ax_b.text(0.15, 9.45, "Orientifold Class", fontsize=8.0, fontweight="bold", color="#222222")
    ax_b.text(4.05, 9.45, "Exotic / Flavor Scan", fontsize=8.0, fontweight="bold", color="#222222")
    ax_b.text(7.55, 9.45, "Status", fontsize=8.0, fontweight="bold", color="#222222")
    ax_b.plot([0.05, 9.95], [9.15, 9.15], color="#333333", linewidth=0.9)

    y_start = 8.35
    dy = 1.25
    for idx, (cls_name, scan_txt, detail_txt, status_txt, bg, fg) in enumerate(rows_b):
        yc = y_start - idx * dy
        box = FancyBboxPatch(
            (0.08, yc - 0.45),
            9.84,
            0.98,
            boxstyle="round,pad=0.06,rounding_size=0.14",
            facecolor=bg,
            edgecolor=fg,
            linewidth=0.85,
        )
        ax_b.add_patch(box)
        ax_b.text(0.25, yc + 0.14, cls_name, fontsize=8.0, fontweight="bold", color="#111111", va="center")
        ax_b.text(0.25, yc - 0.22, detail_txt, fontsize=7.3, color="#444444", va="center")
        ax_b.text(4.05, yc, scan_txt, fontsize=7.9, color="#222222", va="center")
        ax_b.text(7.55, yc, status_txt, fontsize=7.9, fontweight="bold", color=fg, va="center")

    # Bottom highlight box for SO(2)xU(5) F=3 RPV selection rule
    rpv_box = FancyBboxPatch(
        (0.08, 0.12),
        9.84,
        1.25,
        boxstyle="round,pad=0.06,rounding_size=0.14",
        facecolor="#eef5fc",
        edgecolor="#2471a3",
        linewidth=0.9,
    )
    ax_b.add_patch(rpv_box)
    ax_b.text(
        0.28,
        0.98,
        "Case I dP0 SO(2)xU(5) (F=3): Exact Anomaly-Free U(1)_0 RPV Protection",
        fontsize=7.8,
        fontweight="bold",
        color="#1a5276",
        va="center",
    )
    ax_b.text(
        0.28,
        0.48,
        "Tr Q0 = Tr Q0^3 = Tr Q0 SU(5)^2 = 0 | Down Yukawa Q0=0 | Dim-4 RPV Q0=+2 != 0 (forbids RPV)",
        fontsize=6.65,
        color="#1f3a52",
        va="center",
    )

    # ---- Panel (c): Global K3-O7 Rigidity, Whitney Obstruction & det=1 FW Audit (P3-P4) ----
    ax_c = fig.add_subplot(gs[0, 2])
    p4_ch = results["probes"]["P4"]["case_i_4_champions_fw_audit"]
    pids_short = [c["polytope_id"].replace("KS_74_4_", "74_4_") for c in p4_ch]
    o7_fw = [c["o7_fw_Bstar_pass_count"] for c in p4_ch]
    e3_fw = [c["e3_fw_Bstar_pass_count"] for c in p4_ch]
    k3_e3_hits = [c["e3_meeting_k3_count"] for c in results["probes"]["P3"]["case_i_4_champions_k3_whitney_e3"]]

    x = list(range(len(pids_short)))
    w = 0.25
    b1 = ax_c.bar([i - w for i in x], e3_fw, width=w, color="#1f618d", edgecolor="#222222", linewidth=0.5, label="Rigid E3 FW pass (58/58)")
    b2 = ax_c.bar(x, k3_e3_hits, width=w, color="#d35400", edgecolor="#222222", linewidth=0.5, label="E3 touching D_K3 (16-19)")
    b3 = ax_c.bar([i + w for i in x], o7_fw, width=w, color="#1b7f4c", edgecolor="#222222", linewidth=0.5, label="O7 FW pass (17/17; 16 rigid)")

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax_c.text(
                bar.get_x() + bar.get_width() / 2.0,
                h + 1.1,
                f"{int(h)}",
                ha="center",
                va="bottom",
                fontsize=7.5,
                fontweight="bold",
                color="#222222",
            )

    ax_c.set_xticks(x)
    ax_c.set_xticklabels(pids_short, fontsize=8.4, fontweight="bold")
    ax_c.set_ylim(0, 102)
    ax_c.set_ylabel("Divisor Count per (74,4) det=1 CY3", fontsize=8.4, fontweight="bold")
    ax_c.set_title("(c) K3-O7 Mobility & B_CaseI=(1/2)[R_bulk] FW (P3-P4)", fontsize=9.2, fontweight="bold", pad=8)
    ax_c.legend(loc="upper right", fontsize=6.9, frameon=True, facecolor="white", edgecolor="#cccccc")
    ax_c.grid(axis="y", linestyle=":", alpha=0.45, color="#888888")
    ax_c.set_axisbelow(True)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)

    # Callout box inside Panel (c) upper-left whitespace cleanly above all bar labels
    ax_c.text(
        0.025,
        0.965,
        "All 4/4: SNF=[1,1,1,1], Br(X)=0\n"
        "B_common=(1/2)[R_bulk]+D_star0 (b=1)\n"
        "64/64 bulk O7 & 216/232 E3 uncond\n"
        "14/232 E3 odd-flux (mod 4) + 2 open\n"
        "D_K3 Whitney: n_pp=-48/-60 < 0",
        transform=ax_c.transAxes,
        fontsize=6.5,
        va="top",
        ha="left",
        color="#1a1a1a",
        bbox={"boxstyle": "round,pad=0.32", "facecolor": "#f8f9f9", "edgecolor": "#555555", "linewidth": 0.75},
    )

    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, dpi=300)
    plt.close(fig)
    return {"png": str(png_path.relative_to(out_dir.parent)), "pdf": str(pdf_path.relative_to(out_dir.parent))}
