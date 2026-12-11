"""Build two deterministic Arial-only zero-raster vector figures from audit receipts."""
import argparse
import json
import os
from pathlib import Path

for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
             "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

ROOT = Path(__file__).resolve().parent
BLUE = "#1D5B8C"
RUST = "#B2471F"
TEAL = "#226F54"
PLUM = "#7A3B69"
SLATE = "#4A5568"
GOLD = "#C58917"


def configure_arial():
    custom = os.environ.get("AUDIT_ARIAL")
    if custom:
        font_manager.fontManager.addfont(custom)
    font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial",
        "font.size": 8.5,
        "axes.titlesize": 9.0,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.2,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "wave59-audit-x",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.7,
        "axes.unicode_minus": False,
        "savefig.facecolor": "white",
        "legend.frameon": False,
    })


def save_vector_triplet(fig, stem, folder):
    folder.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        meta = {"CreationDate": None} if ext == "pdf" else {"Date": None} if ext == "svg" else {}
        out = folder / f"{stem}.{ext}"
        fig.savefig(out, dpi=300, metadata=meta)
        if ext == "svg":
            out.write_text("\n".join(line.rstrip() for line in out.read_text().splitlines()) + "\n")
    plt.close(fig)


def build_figure_1(probe2, folder):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 3.05), layout="constrained")

    # Panel (a): IR-regulated positive-Hankel all-b upper bound on g4
    ir_block = probe2["positivity_and_tail"]["ir_regulated_positive_hankel"]
    ir_rows = ir_block["rows"]
    logs = [r["log_M_over_mIR"] for r in ir_rows]
    g4_hi = [r["g4_upper_bound"] for r in ir_rows]
    slope = ir_block["asymptotic_log_slope"]

    ax1.plot(logs, g4_hi, color=BLUE, marker="o", ms=4.5, lw=1.7,
             label=f"All-b positive-Hankel upper ({slope:.1f} log)")
    ax1.axhline(probe2["positivity_and_tail"]["finite_lp"]["upper"]["g4"],
                color=RUST, ls="--", lw=1.2, label="PR 157 finite-grid upper (65.24)")
    ax1.axhline(probe2["virasoro_shapiro"]["vs_g4"],
                color=TEAL, ls=":", lw=1.3, label="Virasoro-Shapiro g4 (2.404)")
    ax1.set_xlabel("IR cutoff log(M / mIR)")
    ax1.set_ylabel("Upper bound on g4 (M=1)")
    ax1.set_ylim(-12, 535)
    ax1.set_xlim(1.8, 14.6)
    ax1.grid(axis="y", color="#E2E8F0", lw=0.6)
    ax1.legend(loc="upper left")
    ax1.text(0.01, 1.03, "a   IR-regulated all-b upper bound", transform=ax1.transAxes,
             weight="bold", fontsize=8.8)

    # Panel (b): Black disc alone vs Black Disc + Large-b 4D Eikonal pole recovery
    scans = probe2["black_disc_and_eikonal"]["eikonal_plus_disc_scans"]
    full_eik = sorted(
        [r for r in scans if r["s_min"] == 0.0 and r["regge_mass"] is None and r["g_scale"] == 1.0],
        key=lambda r: r["mIR_over_M"],
    )
    heavy_strong = sorted(
        [r for r in scans if r["s_min"] == 1.0 and r["regge_mass"] is None and r["g_scale"] == 1.0],
        key=lambda r: r["mIR_over_M"],
    )
    heavy_weak = sorted(
        [r for r in scans if r["s_min"] == 1.0 and r["g_scale"] == 0.01],
        key=lambda r: r["mIR_over_M"],
    )

    ax2.axhspan(
        probe2["black_disc_and_eikonal"]["black_disc_pole_min_pct"],
        probe2["black_disc_and_eikonal"]["black_disc_pole_max_pct"],
        color=RUST, alpha=0.28, label="Black disc alone (0.59% to 0.88%)",
    )
    ax2.axhline(100.0, color=SLATE, ls=":", lw=0.9)
    ax2.plot([r["mIR_over_M"] for r in full_eik], [r["disc_plus_eikonal_I0_pct"] for r in full_eik],
             color=BLUE, marker="o", ms=4.2, lw=1.7, label="Disc + 4D eikonal (s >= 0)")
    ax2.plot([r["mIR_over_M"] for r in heavy_strong], [r["disc_plus_eikonal_I0_pct"] for r in heavy_strong],
             color=PLUM, marker="s", ms=4.0, lw=1.4, ls="--", label="Disc + eikonal (s >= M^2, strong)")
    ax2.plot([r["mIR_over_M"] for r in heavy_weak], [r["disc_plus_eikonal_I0_pct"] for r in heavy_weak],
             color=TEAL, marker="^", ms=4.8, lw=1.5, ls="-.", label="Disc + eikonal (s >= M^2, weak)")
    ax2.axvline(0.125, color=GOLD, ls="--", lw=1.2)
    ax2.annotate(
        "X4 > 640/3\n(IR sub. needed)",
        xy=(0.125, 42),
        xytext=(0.075, 36),
        color="#97630B",
        fontsize=6.9,
        ha="left",
        va="center",
        arrowprops={"arrowstyle": "->", "color": GOLD, "lw": 0.9},
    )
    ax2.set_xscale("log")
    ax2.invert_xaxis()
    ax2.set_xlabel("IR screening scale mIR / M (decreasing ->)")
    ax2.set_ylabel("Smeared pole I0 recovered (%)")
    ax2.set_ylim(-3, 108)
    ax2.grid(axis="y", color="#E2E8F0", lw=0.6)
    ax2.legend(loc="lower right", fontsize=6.6)
    ax2.text(0.01, 1.03, "b   Black disc vs disc + large-b eikonal", transform=ax2.transAxes,
             weight="bold", fontsize=8.8)

    save_vector_triplet(fig, "01_all_b_tail_and_eikonal_pole", folder)


def build_figure_2(probe3, probe1, folder):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 3.05), layout="constrained")

    # Panel (a): Two-sided subquadratic UV-arc bounds on c2(t) at q2 = 0.25
    table = probe3["c2_higher_moment_and_arc_bounds"]["arc_bounds_table"]

    def series(alpha):
        rows = sorted([r for r in table if abs(r["alpha"] - alpha) < 1e-6], key=lambda r: r["Lambda"])
        return (
            [r["Lambda"] for r in rows],
            [r["c2_cut_q025"] for r in rows],
            [r["c2_min"] for r in rows],
            [r["c2_max"] for r in rows],
        )

    lam, cut_v, lo18, hi18 = series(1.80)
    _, _, lo15, hi15 = series(1.50)
    _, _, lo20, hi20 = series(2.00)

    ax1.fill_between(lam, lo18, hi18, color=BLUE, alpha=0.22, label="alpha = 1.80 band (exact q2=0.25)")
    ax1.plot(lam, cut_v, color=BLUE, marker="o", ms=3.8, lw=1.6, label="Finite-arc dispersive cut c2_cut")
    ax1.plot(lam, lo15, color=TEAL, ls="--", lw=1.1, label="alpha = 1.50 envelope")
    ax1.plot(lam, hi15, color=TEAL, ls="--", lw=1.1)
    ax1.plot(lam, lo20, color=RUST, ls=":", lw=1.2, label="alpha = 2.00 marginal envelope")
    ax1.plot(lam, hi20, color=RUST, ls=":", lw=1.2)
    ax1.set_xscale("log")
    ax1.set_xlabel("Dispersion arc cutoff Lambda / M^2")
    ax1.set_ylabel("Two-sided c2(-0.25 M^2) band")
    ax1.set_ylim(2.65, 5.15)
    ax1.grid(axis="y", color="#E2E8F0", lw=0.6)
    ax1.legend(loc="lower right", fontsize=6.6)
    ax1.text(0.01, 1.03, "a   UV-arc bounds on c2 (higher n>=2 blind)", transform=ax1.transAxes,
             weight="bold", fontsize=8.8)

    # Panel (b): Live hostile tamper breakdown across PR 157 verification stages
    cases = probe1["tamper"]["cases"]
    stages = ["verdict", "pins", "reproduce", "lean", "custody", "schema"]
    rej = [sum(1 for r in cases if r["stage"] == st and not r["accepted"]) for st in stages]
    acc = [sum(1 for r in cases if r["stage"] == st and r["accepted"]) for st in stages]
    y_pos = np.arange(len(stages))

    ax2.barh(y_pos, rej, color=TEAL, height=0.58, label=f"Rejected ({sum(rej)})")
    ax2.barh(y_pos, acc, left=rej, color=RUST, height=0.58, label=f"Bypass accepted ({sum(acc)})")
    for idx, (rv, av) in enumerate(zip(rej, acc)):
        tot = rv + av
        ax2.text(tot + 0.35, idx, f"{rv} rej / {av} acc", va="center", fontsize=7.3, color="#1A202C")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(stages)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 26.5)
    ax2.set_xlabel("Live hostile tamper mutations (41 total)")
    ax2.grid(axis="x", color="#E2E8F0", lw=0.6)
    ax2.legend(loc="lower right", fontsize=7.2)
    ax2.text(0.01, 1.03, "b   PR 157 hostile tamper audit by stage", transform=ax2.transAxes,
             weight="bold", fontsize=8.8)

    save_vector_triplet(fig, "02_c2_arc_bounds_and_tamper_audit", folder)


def generate(folder=None):
    configure_arial()
    out_folder = Path(folder) if folder else (ROOT / "figures")
    probe1 = json.loads((ROOT / "results/probe1_target.json").read_bytes())
    probe2 = json.loads((ROOT / "results/probe2_positivity.json").read_bytes())
    probe3 = json.loads((ROOT / "results/probe3_loop.json").read_bytes())
    build_figure_1(probe2, out_folder)
    build_figure_2(probe3, probe1, out_folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=ROOT / "figures")
    args = parser.parse_args()
    generate(args.folder)
    print("Figures built in", args.folder)
