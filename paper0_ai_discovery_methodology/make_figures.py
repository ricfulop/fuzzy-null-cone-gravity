"""Generate the three Arial-only vector publication figures for Paper 0.

Reads real audited telemetry from results/campaign_telemetry_waves1_55.json and
emits deterministic PDF, SVG, and 300-dpi PNG outputs in figures/ using the
colorblind-safe Okabe-Ito palette with zero raster elements in PDF/SVG outputs.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys
import tempfile

sys.dont_write_bytecode = True

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DEFAULT_DATA = HERE / "results" / "campaign_telemetry_waves1_55.json"
DEFAULT_OUT = HERE / "figures"

# Okabe-Ito colorblind-safe palette
BLUE = "#0072B2"
TEAL = "#009E73"
ORANGE = "#E69F00"
VERMILION = "#D55E00"
SKY = "#56B4E9"
PURPLE = "#CC79A7"
INK = "#1F2933"
MUTED = "#52606D"
BORDER = "#CBD2D9"
BG_SOFT = "#F8FAFC"

FIGURE_STEMS = (
    "fig01_ai_discovery_architecture",
    "fig02_campaign_telemetry_and_scale",
    "fig03_series_story_and_reading_map",
)


def configure_style() -> None:
    for env_key, filename in (
        ("PAPER0_ARIAL_REGULAR", "Arial.ttf"),
        ("PAPER0_ARIAL_BOLD", "Arial Bold.ttf"),
    ):
        candidate = Path(
            os.environ.get(
                env_key, str(Path("/System/Library/Fonts/Supplemental") / filename)
            )
        )
        if candidate.is_file():
            font_manager.fontManager.addfont(candidate)

    for weight in ("normal", "bold"):
        font_manager.findfont(
            font_manager.FontProperties(family="Arial", weight=weight),
            fallback_to_default=False,
        )

    matplotlib.rcParams.update(
        {
            "font.family": "Arial",
            "font.sans-serif": ["Arial"],
            "font.size": 8.2,
            "text.color": INK,
            "axes.edgecolor": MUTED,
            "axes.linewidth": 0.75,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.unicode_minus": False,
            "axes.labelsize": 8.0,
            "xtick.labelsize": 7.4,
            "ytick.labelsize": 7.4,
            "xtick.color": INK,
            "ytick.color": INK,
            "pdf.fonttype": 42,
            "pdf.use14corefonts": False,
            "svg.fonttype": "path",
            "svg.hashsalt": "ncqg-paper-zero",
        }
    )


def save_all(fig: plt.Figure, out_dir: Path, stem: str) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext, meta in (
        ("pdf", {"CreationDate": None}),
        ("svg", {"Date": None}),
        ("png", None),
    ):
        path = out_dir / f"{stem}.{ext}"
        fig.savefig(path, dpi=300, metadata=meta, facecolor="white")
        if ext == "svg":
            lines = path.read_text(encoding="utf-8").splitlines()
            path.write_text(
                "\n".join(line.rstrip() for line in lines) + "\n", encoding="utf-8"
            )
    plt.close(fig)


def draw_card(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    accent: str,
    title: str,
    body: str,
    *,
    fill: str = "#FFFFFF",
    title_size: float = 7.7,
    body_size: float = 6.7,
    header_bar: float = 0.022,
    left_stripe: bool = False,
) -> None:
    box = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.004,rounding_size=0.012",
        facecolor=fill,
        edgecolor=accent,
        linewidth=1.05,
        zorder=2,
    )
    ax.add_patch(box)
    if left_stripe:
        stripe = Rectangle(
            (x + 0.002, y + 0.004),
            0.008,
            h - 0.008,
            facecolor=accent,
            edgecolor="none",
            zorder=3,
        )
        ax.add_patch(stripe)
        tx = x + 0.018
        ax.text(
            tx,
            y + h - 0.022,
            title,
            fontsize=title_size,
            fontweight="bold",
            color=INK,
            va="top",
            ha="left",
            zorder=4,
        )
        ax.text(
            tx,
            y + h - 0.052,
            body,
            fontsize=body_size,
            color=MUTED,
            va="top",
            ha="left",
            linespacing=1.28,
            zorder=4,
        )
    else:
        bar = Rectangle(
            (x + 0.003, y + h - header_bar),
            w - 0.006,
            header_bar - 0.002,
            facecolor=accent,
            edgecolor="none",
            zorder=3,
        )
        ax.add_patch(bar)
        ax.text(
            x + w / 2.0,
            y + h - header_bar - 0.014,
            title,
            fontsize=title_size,
            fontweight="bold",
            color=INK,
            va="top",
            ha="center",
            zorder=4,
        )
        ax.text(
            x + w / 2.0,
            y + h - header_bar - 0.044,
            body,
            fontsize=body_size,
            color=MUTED,
            va="top",
            ha="center",
            linespacing=1.28,
            zorder=4,
        )


def draw_arrow(
    ax: plt.Axes,
    start: tuple[float, float],
    end: tuple[float, float],
    *,
    color: str = MUTED,
    rad: float = 0.0,
    style: str = "solid",
    lw: float = 1.15,
) -> None:
    arr = FancyArrowPatch(
        start,
        end,
        connectionstyle=f"arc3,rad={rad}",
        arrowstyle="-|>,head_length=5.0,head_width=2.8",
        color=color,
        linewidth=lw,
        linestyle=style,
        zorder=5,
    )
    ax.add_patch(arr)


def build_fig01_architecture(out_dir: Path) -> None:
    fig = plt.figure(figsize=(6.6, 5.15))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")

    # Panel a header
    ax.text(
        0.02,
        0.975,
        "a   Closed-loop human-steered adversarial discovery architecture",
        fontsize=9.2,
        fontweight="bold",
        color=INK,
        va="top",
        ha="left",
    )

    # Row 1: Stages 1 -> 2 -> 3 (execution container)
    y_top = 0.695
    h_top = 0.215
    draw_card(
        ax,
        0.02,
        y_top,
        0.215,
        h_top,
        BLUE,
        "1. Human Formulation",
        "Set physical question,\nexplicit scope bounds,\nand falsification target.\nSteer next inquiry wave.",
        fill="#F0F7FC",
        body_size=6.55,
    )
    draw_card(
        ax,
        0.265,
        y_top,
        0.215,
        h_top,
        PURPLE,
        "2. Immutable Gate Freeze",
        "Commit acceptance rules,\nverdict code, and custody\nchecks before running.\nZero post-hoc threshold drift.",
        fill="#FDF5F9",
        body_size=6.55,
    )

    # Stage 3 container with 4 execution lanes inside
    s3_x, s3_y, s3_w, s3_h = 0.515, 0.595, 0.465, 0.315
    outer = FancyBboxPatch(
        (s3_x, s3_y),
        s3_w,
        s3_h,
        boxstyle="round,pad=0.004,rounding_size=0.014",
        facecolor="#F2FBF8",
        edgecolor=TEAL,
        linewidth=1.15,
        zorder=2,
    )
    ax.add_patch(outer)
    ax.add_patch(
        Rectangle(
            (s3_x + 0.003, s3_y + s3_h - 0.022),
            s3_w - 0.006,
            0.020,
            facecolor=TEAL,
            edgecolor="none",
            zorder=3,
        )
    )
    ax.text(
        s3_x + s3_w / 2.0,
        s3_y + s3_h - 0.032,
        "3. Isolated Worktree Execution (Parallel Lanes)",
        fontsize=7.7,
        fontweight="bold",
        color=INK,
        va="top",
        ha="center",
        zorder=4,
    )

    lanes = [
        (0.529, 0.740, "Numerical & Symbolic", "Python, SciPy, CVXPY,\n110-160 digit arithmetic"),
        (0.755, 0.740, "Lean 4.36.0 Compiler", "Zero imports, 0 sorry,\n100% live mutation kill"),
        (0.529, 0.612, "GigaLean Read-Only Search", "2.72M files, 83.1M decls,\nSHA-pinned GET, 0 writes"),
        (0.755, 0.612, "Local & On-Prem Compute", "Local CPU + DGX Spark,\n$0 cloud GPU (46 waves)"),
    ]
    for lx, ly, ltitle, lbody in lanes:
        sub = FancyBboxPatch(
            (lx, ly),
            0.212,
            0.112,
            boxstyle="round,pad=0.003,rounding_size=0.010",
            facecolor="#FFFFFF",
            edgecolor="#8AD1BC",
            linewidth=0.85,
            zorder=3,
        )
        ax.add_patch(sub)
        ax.text(
            lx + 0.106,
            ly + 0.097,
            ltitle,
            fontsize=6.9,
            fontweight="bold",
            color=INK,
            va="top",
            ha="center",
            zorder=4,
        )
        ax.text(
            lx + 0.106,
            ly + 0.064,
            lbody,
            fontsize=6.25,
            color=MUTED,
            va="top",
            ha="center",
            linespacing=1.22,
            zorder=4,
        )

    draw_arrow(ax, (0.239, 0.802), (0.261, 0.802), color=BLUE)
    draw_arrow(ax, (0.484, 0.802), (0.511, 0.802), color=PURPLE)

    # Row 2: Stage 6 <- Stage 5 <- Stage 4 (right-to-left under Stages 1-3)
    y_mid = 0.375
    h_mid = 0.175
    draw_card(
        ax,
        0.695,
        y_mid,
        0.285,
        h_mid,
        VERMILION,
        "4. Cross-Family Adversarial Audit",
        "Independent model family rebuilds from\nfirst principles, injects hostile fixtures,\nand classifies Verified, Amended, or Refuted.",
        fill="#FFF5F0",
        body_size=6.45,
    )
    draw_card(
        ax,
        0.375,
        y_mid,
        0.285,
        h_mid,
        ORANGE,
        "5. Fail-Closed Schema Gate",
        "SHA-256 artifact binding, live Lean replay,\ndeterministic figure/TeX build, and clean\nsingle-branch clone custody check.",
        fill="#FFFBF0",
        body_size=6.45,
    )
    draw_card(
        ax,
        0.02,
        y_mid,
        0.320,
        h_mid,
        BLUE,
        "6. Map & Manuscript Promotion",
        "Append audited outcome to 252-node\ncampaign map; promote only scoped claims\nto manuscripts while archiving dead ends.",
        fill="#F0F7FC",
        body_size=6.45,
    )

    # Arrows connecting Row 1 -> Row 2 and across Row 2
    draw_arrow(ax, (0.835, 0.591), (0.835, 0.556), color=TEAL)
    draw_arrow(ax, (0.691, 0.462), (0.664, 0.462), color=VERMILION)
    draw_arrow(ax, (0.371, 0.462), (0.344, 0.462), color=ORANGE)

    # Feedback loop arrow: Refuted/Amended from Stage 4/5 back to Stage 1
    ax.plot(
        [0.470, 0.470, 0.128, 0.128],
        [0.554, 0.618, 0.618, 0.688],
        color=VERMILION,
        linewidth=1.15,
        linestyle="--",
        zorder=4,
    )
    draw_arrow(ax, (0.128, 0.674), (0.128, 0.691), color=VERMILION, style="--", lw=1.15)
    ax.text(
        0.295,
        0.628,
        "Refuted or amended verdict triggers\nnext falsification cycle",
        fontsize=6.45,
        fontweight="bold",
        color=VERMILION,
        ha="center",
        va="bottom",
        linespacing=1.2,
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.4},
        zorder=6,
    )

    # Divider line between Panel a and Panel b
    ax.plot([0.02, 0.98], [0.344, 0.344], color=BORDER, linewidth=0.8)

    # Panel b: Representative verified catches
    ax.text(
        0.02,
        0.328,
        "b   Representative errors and scope gaps caught by cross-family audits",
        fontsize=9.2,
        fontweight="bold",
        color=INK,
        va="top",
        ha="left",
    )

    catches = [
        (
            0.02,
            0.168,
            VERMILION,
            "Boundary-layer Horner recurrence bug",
            "An extra small-parameter factor caused 99.99% pointwise\nerror (masked in a self-consistent unit test); independent\nEuler-reflection code restored 7.41e-12 agreement.",
        ),
        (
            0.51,
            0.168,
            VERMILION,
            "Vacuum integrality & Barrow slope refutation",
            "Linear rescaling gave non-integer half-level count -132,096/7;\nindependent differentiation found Barrow dark-energy slope\nw_a = -0.01283 inside the original fitting box.",
        ),
        (
            0.02,
            0.020,
            ORANGE,
            "Levels 5-7 fail-closed verifier hardening",
            "Adversarial fixtures expanded from 53 to 108/108 rejections;\nLevel-7 stress tests then exposed 4 evidence-binding flaws\nand 2 exact-decimal to binary64 boundary gaps.",
        ),
        (
            0.51,
            0.020,
            BLUE,
            "Exact 18-theorem Lean source-census correction",
            "First-parent source audit counted 9,325 merged declarations\nversus 9,343 historical tally, pinning an exact 18-declaration\ndiscrepancy and blocking unverified rollup closure.",
        ),
    ]
    for cx, cy, col, ctitle, cbody in catches:
        draw_card(
            ax,
            cx,
            cy,
            0.47,
            0.132,
            col,
            ctitle,
            cbody,
            fill="#FFFFFF",
            title_size=7.3,
            body_size=6.35,
            left_stripe=True,
        )

    save_all(fig, out_dir, FIGURE_STEMS[0])


def build_fig02_telemetry(data: dict, out_dir: Path) -> None:
    proj = data["sqlite_telemetry"]["campaign_project"]
    tok = proj["tokens"]
    gc = data["git_census"]
    base = data["dec1_committed_baseline"]

    fig = plt.figure(figsize=(6.6, 5.85))
    gs = fig.add_gridspec(
        2,
        2,
        left=0.115,
        right=0.975,
        bottom=0.095,
        top=0.92,
        hspace=0.45,
        wspace=0.58,
        height_ratios=[1.0, 1.02],
    )

    # Panel a (left): Audited token composition (log scale)
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.text(
        -0.30,
        1.12,
        "a   Campaign token composition (38.70B I/O)",
        transform=ax1.transAxes,
        fontsize=8.4,
        fontweight="bold",
        color=INK,
    )
    cats = [
        "Cache read\n(95.35% I/O)",
        "Fresh input\n(2.57%)",
        "Cache write\n(1.36%)",
        "Reasoning\n(0.38%)",
        "Visible output\n(0.34%)",
    ]
    vals = [
        tok["cache_read_tokens"] / 1e9,
        tok["fresh_uncached_input_tokens"] / 1e9,
        tok["cache_write_tokens"] / 1e9,
        tok["reasoning_tokens"] / 1e9,
        tok["visible_output_tokens"] / 1e9,
    ]
    colors = [BLUE, SKY, PURPLE, VERMILION, TEAL]
    y_pos = np.arange(len(cats))
    ax1.barh(y_pos, vals, color=colors, height=0.62, edgecolor="none")
    ax1.set_xscale("log")
    ax1.set_xlim(0.05, 190.0)
    ax1.set_xticks([0.1, 1.0, 10.0, 100.0])
    ax1.set_xticklabels(["0.1B", "1B", "10B", "100B"], fontsize=7.0)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(cats, fontsize=6.8)
    ax1.invert_yaxis()
    ax1.set_xlabel("Tokens (log scale)", fontsize=7.5)
    ax1.grid(axis="x", linestyle=":", linewidth=0.5, color="#CBD2D9")
    ax1.set_axisbelow(True)
    for idx, val in enumerate(vals):
        lbl = f"{val:.2f}B" if val >= 1.0 else f"{val * 1000:.0f}M"
        ax1.text(
            val * 1.18,
            idx,
            lbl,
            va="center",
            ha="left",
            fontsize=6.8,
            fontweight="bold",
            color=INK,
        )

    # Panel a (right): Three-family specialization (I/O share vs Output vs Reasoning share)
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.text(
        -0.18,
        1.12,
        "Three-family share (I/O vs output vs reasoning)",
        transform=ax2.transAxes,
        fontsize=8.2,
        fontweight="bold",
        color=INK,
    )
    fam_map = {r["family"]: r for r in proj["by_model_family"]}
    fams = ["Gemini", "OpenAI", "Claude"]
    tot_reas = tok["reasoning_tokens"]
    io_pcts = [fam_map[f]["io_share_pct"] for f in fams]
    out_pcts = [fam_map[f]["output_share_pct"] for f in fams]
    reas_pcts = [100.0 * fam_map[f]["reasoning_tokens"] / tot_reas for f in fams]

    x = np.arange(len(fams)) * 1.18
    w = 0.30
    b1 = ax2.bar(x - w, io_pcts, width=w, color=BLUE, label="Total I/O")
    b2 = ax2.bar(x, out_pcts, width=w, color=TEAL, label="Output")
    b3 = ax2.bar(x + w, reas_pcts, width=w, color=VERMILION, label="Reasoning")
    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax2.text(
                bar.get_x() + bar.get_width() / 2.0,
                h + 1.4,
                f"{h:.1f}%",
                ha="center",
                va="bottom",
                fontsize=5.45,
                color=INK,
            )
    ax2.set_xticks(x)
    ax2.set_xticklabels(fams, fontsize=7.5, fontweight="bold")
    ax2.set_ylim(0, 74)
    ax2.set_ylabel("Share of campaign total (%)", fontsize=7.5)
    ax2.grid(axis="y", linestyle=":", linewidth=0.5, color="#CBD2D9")
    ax2.set_axisbelow(True)
    ax2.legend(loc="upper left", frameon=False, fontsize=6.5, ncol=3, columnspacing=0.65, handlelength=1.0)

    # Panel b (bottom-left): Growth of Lean 4.36.0 declarations, PRs, and visual map nodes
    ax3 = fig.add_subplot(gs[1, 0])
    ax3.text(
        -0.30,
        1.12,
        "b   Formal proofs, pull requests, and map nodes",
        transform=ax3.transAxes,
        fontsize=8.4,
        fontweight="bold",
        color=INK,
    )
    # Use day offset from 2026-11-27
    def day_num(iso_date: str) -> int:
        y, m, d = [int(p) for p in iso_date.split("-")]
        if m == 11:
            return d - 27
        return (30 - 27) + d

    dg = gc["daily_growth"]
    days_g = [day_num(r["date"]) for r in dg]
    lean_k = [r["lean_source_declarations"] / 1000.0 for r in dg]
    pr_cnt = [r["merged_pr_commits"] for r in dg]

    # Map nodes deduplicated by commit date (keep max version per day)
    map_by_day: dict[int, int] = {}
    for vm in gc["visual_maps"]:
        dn = day_num(vm["commit_date"])
        map_by_day[dn] = max(map_by_day.get(dn, 0), vm["total_nodes"])
    map_days = sorted(map_by_day)
    map_nodes = [map_by_day[d] for d in map_days]

    l1 = ax3.plot(
        days_g,
        lean_k,
        "-o",
        color=BLUE,
        linewidth=1.7,
        markersize=3.4,
        label="Lean 4.36.0 decls (k)",
    )
    ax3.set_ylabel("Lean declarations (k)", color=BLUE, fontsize=7.3)
    ax3.tick_params(axis="y", labelcolor=BLUE, labelsize=7.0)
    ax3.set_ylim(0, 11.4)
    ax3.set_xlim(-0.3, 13.7)
    ax3.set_xticks([0, 4, 7, 10, 13])
    ax3.set_xticklabels(["Nov 27", "Dec 1", "Dec 4", "Dec 7", "Dec 10"], fontsize=6.9)
    ax3.set_xlabel("Campaign date (2026)", fontsize=7.5)
    ax3.grid(axis="y", linestyle=":", linewidth=0.5, color="#CBD2D9")

    ax3_r = ax3.twinx()
    ax3_r.spines["top"].set_visible(False)
    ax3_r.spines["right"].set_color(MUTED)
    ax3_r.spines["right"].set_linewidth(0.75)
    l2 = ax3_r.plot(
        map_days,
        map_nodes,
        "--s",
        color=TEAL,
        linewidth=1.45,
        markersize=3.3,
        label="Map nodes (v2 to v16)",
    )
    l3 = ax3_r.plot(
        days_g,
        pr_cnt,
        ":^",
        color=ORANGE,
        linewidth=1.55,
        markersize=3.6,
        label="Merged pull requests",
    )
    ax3_r.set_ylabel("Map nodes & merged PRs", color=INK, fontsize=7.2, labelpad=4)
    ax3_r.tick_params(axis="y", labelsize=7.0)
    ax3_r.set_ylim(0, 325)

    # Non-overlapping, non-crossing endpoint callouts with leader lines
    ax3.annotate(
        "9,325",
        xy=(13, 9.325),
        xytext=(9.4, 10.45),
        fontsize=6.6,
        fontweight="bold",
        color=BLUE,
        arrowprops={"arrowstyle": "-", "color": BLUE, "lw": 0.7},
    )
    ax3_r.annotate(
        "252",
        xy=(13, 252),
        xytext=(11.3, 195),
        fontsize=6.6,
        fontweight="bold",
        color=TEAL,
        arrowprops={"arrowstyle": "-", "color": TEAL, "lw": 0.7},
    )
    ax3_r.annotate(
        "121",
        xy=(13, 121),
        xytext=(9.6, 146),
        fontsize=6.6,
        fontweight="bold",
        color="#B87800",
        arrowprops={"arrowstyle": "-", "color": "#B87800", "lw": 0.7},
    )

    lines = l1 + l2 + l3
    labels = [ln.get_label() for ln in lines]
    ax3.legend(lines, labels, loc="upper left", frameon=False, fontsize=6.3)

    # Panel c (bottom-right): Compute shift from legacy cloud GPU to $0 local/on-prem
    ax4 = fig.add_subplot(gs[1, 1])
    ax4.text(
        -0.18,
        1.12,
        "c   Shift to $0 remote cloud GPU spend",
        transform=ax4.transAxes,
        fontsize=8.4,
        fontweight="bold",
        color=INK,
    )
    tr = proj["tracked_runs"]["by_backend_status"]
    local_total = sum(tr.get("local_cpu", {}).values())
    ssh_total = sum(tr.get("on_premise_workstation_ssh", {}).values())
    local_hrs = proj["tracked_runs"]["runtime_hours_by_backend"]["local_cpu"]
    ssh_hrs = proj["tracked_runs"]["runtime_hours_by_backend"]["on_premise_workstation_ssh"]

    regimes = [
        "Cloud GPU\n(opening 9\nwaves)",
        "Cloud GPU\n(final 46\nwaves)",
        "Local CPU\n(tracked\nruns)",
        "On-prem\nDGX Spark\n(SSH runs)",
    ]
    counts = [
        base["legacy_modal_gpu_total_waves1_to_9"],
        0,
        local_total,
        ssh_total,
    ]
    bar_cols = [VERMILION, VERMILION, BLUE, TEAL]
    x4 = np.arange(len(regimes))
    bars4 = ax4.bar(x4, counts, width=0.56, color=bar_cols)
    ax4.set_xticks(x4)
    ax4.set_xticklabels(regimes, fontsize=6.6)
    ax4.set_ylim(0, 1180)
    ax4.set_ylabel("Runs / GPU allocations", fontsize=7.6)
    ax4.grid(axis="y", linestyle=":", linewidth=0.5, color="#CBD2D9")
    ax4.set_axisbelow(True)

    notes = [
        f"{counts[0]}\n(484 Dec 1\n+497 later)",
        "0 runs\n($0.00)",
        f"{local_total}\n({local_hrs:.1f} h)",
        f"{ssh_total}\n({ssh_hrs:.1f} h)",
    ]
    for bar, note, col in zip(bars4, notes, [VERMILION, TEAL, BLUE, TEAL]):
        h = bar.get_height()
        ax4.text(
            bar.get_x() + bar.get_width() / 2.0,
            h + 26,
            note,
            ha="center",
            va="bottom",
            fontsize=6.4,
            fontweight="bold",
            color=col,
            linespacing=1.15,
        )

    ax4.text(
        0.97,
        0.88,
        "$0 remote cloud GPU\nacross final 46 waves",
        transform=ax4.transAxes,
        ha="right",
        va="top",
        fontsize=6.8,
        fontweight="bold",
        color=TEAL,
        bbox={
            "boxstyle": "round,pad=0.35",
            "facecolor": "#F2FBF8",
            "edgecolor": TEAL,
            "linewidth": 0.85,
        },
    )

    save_all(fig, out_dir, FIGURE_STEMS[1])


def build_fig03_series_map(out_dir: Path) -> None:
    fig = plt.figure(figsize=(6.6, 5.55))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")

    # Panel a: Conceptual Reading Order
    ax.text(
        0.02,
        0.980,
        "a   Reading order across the Null-Cone Quantum Gravity series",
        fontsize=9.2,
        fontweight="bold",
        color=INK,
        va="top",
        ha="left",
    )

    # Top entry card: Paper 0
    draw_card(
        ax,
        0.02,
        0.835,
        0.96,
        0.118,
        PURPLE,
        "Paper 0 (This Paper): Why & How Adversarial Multi-Agent Scientific Discovery Works",
        "Motivates null-cone quantum gravity; audits 38.70B tokens across three model families, 9,325+ Lean 4.36.0 declarations,\n"
        "read-only GigaLean search (83.1M decls), 252-node campaign mapping, and $0-cloud verification discipline.",
        fill="#FDF5F9",
        title_size=7.8,
        body_size=6.6,
        header_bar=0.018,
    )

    # Three Acts row
    y_act = 0.575
    h_act = 0.215
    draw_card(
        ax,
        0.02,
        y_act,
        0.300,
        h_act,
        BLUE,
        "Act 1: Papers I, II, VI",
        "Paper I: Finite diamond states,\nclock floor, angular obstructions.\nPaper II: Continuum reduction,\n4-graviton trees, Gaunt defects.\nPaper VI: Exact finite-shell\nLorentz partial-trace obstruction.",
        fill="#F0F7FC",
        title_size=7.6,
        body_size=6.35,
        header_bar=0.020,
    )
    draw_card(
        ax,
        0.350,
        y_act,
        0.300,
        h_act,
        TEAL,
        "Act 2: Paper IV",
        "4D graviton scattering bootstrap,\nspinning positivity & causality.\nExcludes tested non-string tree,\nform-factor, and propagator models.\nBlack-hole absorption entropy\nceiling (0.6016 M_Pl,std).",
        fill="#F2FBF8",
        title_size=7.6,
        body_size=6.35,
        header_bar=0.020,
    )
    draw_card(
        ax,
        0.680,
        y_act,
        0.300,
        h_act,
        ORANGE,
        "Act 3: Paper V",
        "Confronts 40 datasets spanning\ngluons (0.25 GeV) to horizons.\nEarly Roman public S3 archive,\nprospective 2026-2030 tests,\nshared C1a-N1 card, and honest\naccounting of open frontiers.",
        fill="#FFFBF0",
        title_size=7.6,
        body_size=6.35,
        header_bar=0.020,
    )

    # Arrows: Paper 0 -> Act 1 -> Act 2 -> Act 3
    draw_arrow(ax, (0.170, 0.831), (0.170, 0.796), color=PURPLE)
    draw_arrow(ax, (0.324, 0.682), (0.346, 0.682), color=BLUE)
    draw_arrow(ax, (0.654, 0.682), (0.676, 0.682), color=TEAL)

    # Companion volumes row (Paper III & Technical Supplementary)
    y_comp = 0.415
    h_comp = 0.120
    draw_card(
        ax,
        0.02,
        y_comp,
        0.465,
        h_comp,
        SKY,
        "Paper III (Standalone Thermal Matrix Methodology)",
        "Finite-N gauged thermal KMS bootstrap & Cayley-Hamilton closure.\n"
        "99,124-state SU(2) control; SU(3) & fuzzy-sphere thermal bounds.\n"
        "Independent numerical toolset (dynamics not imported into 4D gravity).",
        fill="#F4FAFE",
        title_size=7.3,
        body_size=6.25,
        left_stripe=True,
    )
    draw_card(
        ax,
        0.515,
        y_comp,
        0.465,
        h_comp,
        MUTED,
        "Technical Supplementary (Complete Mathematical Reference)",
        "Fixed-grid constraint responses, 3+1 classical collapse & ringdown,\n"
        "planar radiation benchmarks, archival proofs, and full replay tables.\n"
        "Preserves every intermediate calculation behind Acts 1-3.",
        fill="#F8FAFC",
        title_size=6.85,
        body_size=6.25,
        left_stripe=True,
    )

    # Dashed companion connectors
    draw_arrow(ax, (0.250, 0.571), (0.250, 0.540), color=SKY, style="--", lw=0.95)
    draw_arrow(ax, (0.750, 0.571), (0.750, 0.540), color=MUTED, style="--", lw=0.95)

    # Divider
    ax.plot([0.02, 0.98], [0.388, 0.388], color=BORDER, linewidth=0.8)

    # Panel b: Five-Boundary Ledger
    ax.text(
        0.02,
        0.373,
        "b   Five-boundary scientific status ledger mapped to series papers",
        fontsize=9.2,
        fontweight="bold",
        color=INK,
        va="top",
        ha="left",
    )

    rows = [
        (
            "B1",
            "Vacuum & dark energy",
            "GENUINELY OPEN",
            VERMILION,
            "#FFF1EB",
            "34-61 dex UV cancellation; -132,096/7 integrality & IR gap; 0/9 DESY5 fits",
            "Paper V",
        ),
        (
            "B2",
            "Finite-shell Lorentz",
            "SCOPED / OBSTRUCTED",
            ORANGE,
            "#FFF8E6",
            "Interior 1.4e-12 vs top-shell 164.95; exact partial-trace floor (480-dim slab)",
            "Papers II, V, VI",
        ),
        (
            "B3",
            "One-loop & eikonal",
            "PARTIALLY SCOPED",
            ORANGE,
            "#FFF8E6",
            "160-digit disk secants 1.16-1.83 (S<=1600); crossed/inelastic cuts open",
            "Papers IV, V",
        ),
        (
            "B4",
            "Radiation & 6-pt trees",
            "VERIFIED (FINITE)",
            BLUE,
            "#EAF4FB",
            "Covariant Page spread <= 7.42e-14 (512 rot.); 6-pt Ward = 0; 8-leg open",
            "Papers IV, V",
        ),
        (
            "B5",
            "Four-regulator map",
            "VERIFIED EXACT",
            TEAL,
            "#EBF9F4",
            "Distinct R1 (Galerkin), R2 (Gaunt, 36/1225), R3 (RG +1), R4 (cavity -2)",
            "Papers I, II, V",
        ),
    ]

    # Column headers
    y_hdr = 0.336
    ax.text(0.030, y_hdr, "ID", fontsize=6.8, fontweight="bold", color=MUTED, va="center")
    ax.text(0.075, y_hdr, "Boundary", fontsize=6.8, fontweight="bold", color=MUTED, va="center")
    ax.text(0.242, y_hdr, "Audited status", fontsize=6.8, fontweight="bold", color=MUTED, va="center")
    ax.text(0.422, y_hdr, "Key verified witness & open scope", fontsize=6.8, fontweight="bold", color=MUTED, va="center")
    ax.text(0.972, y_hdr, "Series home", fontsize=6.8, fontweight="bold", color=MUTED, va="center", ha="right")
    ax.plot([0.02, 0.98], [0.320, 0.320], color=BORDER, linewidth=0.7)

    for idx, (bid, bname, status, col, tint, summary, home) in enumerate(rows):
        ry = 0.278 - idx * 0.060
        row_bg = Rectangle(
            (0.02, ry - 0.025),
            0.96,
            0.052,
            facecolor="#FFFFFF" if idx % 2 == 0 else BG_SOFT,
            edgecolor="none",
            zorder=1,
        )
        ax.add_patch(row_bg)
        ax.text(0.030, ry, bid, fontsize=7.3, fontweight="bold", color=col, va="center", zorder=3)
        ax.text(0.075, ry, bname, fontsize=7.0, fontweight="bold", color=INK, va="center", zorder=3)

        # Status pill
        pill = FancyBboxPatch(
            (0.240, ry - 0.016),
            0.168,
            0.032,
            boxstyle="round,pad=0.002,rounding_size=0.008",
            facecolor=tint,
            edgecolor=col,
            linewidth=0.75,
            zorder=2,
        )
        ax.add_patch(pill)
        ax.text(
            0.324,
            ry,
            status,
            fontsize=5.9,
            fontweight="bold",
            color=col,
            va="center",
            ha="center",
            zorder=3,
        )

        ax.text(0.422, ry, summary, fontsize=6.15, color=INK, va="center", zorder=3)
        ax.text(0.972, ry, home, fontsize=6.5, fontweight="bold", color=MUTED, va="center", ha="right", zorder=3)

    save_all(fig, out_dir, FIGURE_STEMS[2])


def build_all(data_path: Path, out_dir: Path) -> None:
    data = json.loads(data_path.read_text(encoding="utf-8"))
    configure_style()
    build_fig01_architecture(out_dir)
    build_fig02_telemetry(data, out_dir)
    build_fig03_series_map(out_dir)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DEFAULT_DATA)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()

    if not args.check:
        build_all(args.data, args.output)
        print(f"Generated {len(FIGURE_STEMS)} vector figures (PDF/SVG/PNG) in {args.output}")
        return 0

    with tempfile.TemporaryDirectory(prefix="paper0-figs-") as scratch:
        rebuilt = Path(scratch)
        build_all(args.data, rebuilt)
        for stem in FIGURE_STEMS:
            for ext in ("pdf", "svg", "png"):
                name = f"{stem}.{ext}"
                if (args.output / name).read_bytes() != (rebuilt / name).read_bytes():
                    raise SystemExit(f"FAIL: figure bytes differ for {name}")
        print(f"Figure reproducibility PASS ({len(FIGURE_STEMS) * 3} files byte-identical)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
