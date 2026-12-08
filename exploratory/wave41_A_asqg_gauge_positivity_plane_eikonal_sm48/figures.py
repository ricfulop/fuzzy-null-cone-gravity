"""Render the analytic gauge boundaries and the two benchmark integrals."""

from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

from matplotlib import font_manager, pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

from calculate import eta_numerator


BLUE = "#0072B2"
ORANGE = "#E69F00"
GREEN = "#009E73"
VERMILION = "#D55E00"
INK = "#262626"
EPOCH = datetime(2026, 12, 7, tzinfo=timezone.utc)


def style():
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 9, "axes.labelsize": 9,
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": INK,
        "axes.linewidth": 0.65, "legend.frameon": False, "legend.fontsize": 7.8,
        "pdf.fonttype": 42, "text.color": INK, "axes.labelcolor": INK,
        "xtick.color": INK, "ytick.color": INK, "savefig.dpi": 300,
    })


def panel(ax, letter):
    ax.text(-0.12, 1.05, letter, transform=ax.transAxes, weight="bold", size=11)


def save(fig, prefix):
    fig.savefig(prefix.with_suffix(".png"), dpi=300, metadata={"Software": "Matplotlib"})
    fig.savefig(prefix.with_suffix(".pdf"), metadata={
        "Creator": "Matplotlib", "CreationDate": EPOCH, "ModDate": EPOCH,
    })
    plt.close(fig)


def draw_poles(ax, span):
    b = np.linspace(*span, 2401)
    q = b*b - 3*b + 3
    sep = np.sqrt(3) * abs((b-1)*(b-3)) / 2
    lower = np.clip(q-sep, 0, 5)
    upper = np.clip(q+sep, 0, 5)
    ax.fill_between(b, 0, lower, where=abs(b) > np.sqrt(3), color=ORANGE, alpha=0.55, interpolate=True)
    ax.fill_between(b, 0, lower, where=abs(b) <= np.sqrt(3), color=GREEN, alpha=0.52, interpolate=True)
    ax.fill_between(b, lower, upper, color=BLUE, alpha=0.46)
    ax.fill_between(b, upper, 5, color=GREEN, alpha=0.52)
    ax.axvline(3, lw=0.9, color=INK, linestyle="--")
    ax.plot(1, 1, marker="o", color=INK, markerfacecolor="white", markersize=5, zorder=3)
    ax.set(xlim=span, ylim=(0, 5), xlabel="β", ylabel="α")


def figure_plane(data, path):
    fig, axes = plt.subplots(1, 3, figsize=(10.2, 3.35),
                             gridspec_kw={"width_ratios": [1, 1, 1.15]})
    fig.subplots_adjust(left=.065, right=.985, bottom=.28, top=.90, wspace=.41)
    draw_poles(axes[0], data["plane"]["domain"]["beta_h"])
    draw_poles(axes[1], (-4.5, 5.5))
    for a, letter in zip(axes, "abc"):
        panel(a, letter)

    ax = axes[2]
    for low, high in [(-2, 2.98), (3.02, 5.6)]:
        b = np.linspace(low, high, 1500)
        q = eta_numerator(2/(3-b))
        g = np.divide(96*np.pi, q, out=np.full_like(q, np.nan), where=q > 0)
        ax.plot(b, g, color=BLUE, lw=1.45, linestyle="-" if high < 3 else "--")
    k = data["knorr"]
    ax.axhline(k["g_example"], color=ORANGE, lw=1.1, linestyle=":")
    ax.axvline(3, color=INK, lw=0.9, linestyle="--")
    ax.axvspan(*k["uv_phase_gt_pi_open_beta_at_example_g"], color=ORANGE, alpha=.2)
    ax.scatter([k["minimum_at_beta"]], [k["minimum_positive_g_wrap"]], facecolor="white",
               edgecolor=BLUE, zorder=4, s=19)
    ax.set(xlim=(-2, 5.6), ylim=(0, 1.35), ylabel="UV wrapping threshold g*", xlabel="β  (α = 0)")
    ax.text(-1.75, .53, "g* = 0.5", color=INK, size=7.8)
    fig.legend(handles=[
        Patch(color=GREEN, alpha=.52, label="Real, both positive"),
        Patch(color=BLUE, alpha=.46, label="Complex conjugate"),
        Patch(color=ORANGE, alpha=.55, label="Real, both negative"),
        Line2D([], [], color=INK, lw=.9, linestyle="--", label="Incomplete gauge β = 3"),
        Line2D([], [], color=INK, markerfacecolor="white", marker="o", ls="", label="Both poles match TT"),
    ], loc="lower center", bbox_to_anchor=(.48, .035), ncol=3, handlelength=1.65)
    save(fig, path / "gauge-plane")


def figure_eikonal_cc(data, path):
    fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.05))
    fig.subplots_adjust(left=.105, right=.98, bottom=.19, top=.89, wspace=.38)
    for a, letter in zip(axes, "ab"):
        panel(a, letter)

    ax = axes[0]
    results = data["eikonal"]
    x, cdf = np.array(results["cdf_samples"]).T
    median = results["phase_median_delta_einstein"]
    ax.plot(x, cdf, color=BLUE, lw=1.6)
    ax.plot([0, median, median], [.5, .5, 0], linestyle=":", color=INK, lw=.8)
    ax.scatter([median], [.5], facecolor="white", edgecolor=BLUE, zorder=4, s=23)
    ax.text(1.1, .46, f"Median phase {median:.4f}", color=INK, size=8)
    ax.set(xlim=(0, 6), ylim=(0, 1), xlabel="Einstein eikonal phase δ  (rad)", ylabel="Dispersive moment fraction")
    ax.set_yticks([0, .25, .5, .75, 1])

    ax = axes[1]
    cc = data["cc"]
    amplification = cc["amplification_dex"]
    theta = [float(t) for t in amplification]
    values = list(amplification.values())
    lo, hi = min(theta), max(theta)
    ax.plot([lo, hi], [amplification["1.62"], amplification["3.60"]], color=BLUE, lw=1.6)
    ax.scatter(theta, values, marker="o", facecolor="white", edgecolor=BLUE, zorder=4, s=19)
    ax.axhline(cc["threshold_shifts_dex"]["ew"], color=VERMILION, linestyle="--", lw=1)
    ax.axhline(cc["threshold_shifts_dex"]["qcd"], color=GREEN, linestyle=":", lw=1.15)
    ax.text(2.54, cc["threshold_shifts_dex"]["ew"] + 6, "EW vacuum shift", color=INK, size=7.8)
    ax.text(2.54, cc["threshold_shifts_dex"]["qcd"] - 14, "QCD vacuum shift", color=INK, size=7.8)
    ax.set(xlim=(1.52, 3.75), ylim=(0, 240), xlabel="Input Re θ", ylabel="Amplification or threshold shift (dex)")
    save(fig, path / "eikonal-and-cc")


def generate(data, path: Path):
    style()
    path.mkdir(parents=True, exist_ok=True)
    figure_plane(data, path)
    figure_eikonal_cc(data, path)
