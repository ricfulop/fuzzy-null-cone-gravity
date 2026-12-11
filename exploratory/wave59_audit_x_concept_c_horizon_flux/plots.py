"""Generate two Arial-only zero-raster vector figures (PDF, SVG, 300-dpi PNG) from Probe 2 & 3 receipts."""
import argparse
import json
import math
import os
from pathlib import Path
import sys

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[var] = "1"
sys.dont_write_bytecode = True

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

ROOT = Path(__file__).resolve().parent
COLORS = {
    "DESY5": "#1F5A99",
    "PantheonPlus": "#B54A1C",
    "Union3": "#22664A",
    "C-I": "#1F5A99",
    "C-II": "#B54A1C",
    "C-III": "#22664A",
    "C-2P": "#6E2E7A",
    "CPL": "#333333",
}


def configure_arial():
    custom = os.environ.get("AUDIT_ARIAL")
    if custom:
        font_manager.fontManager.addfont(custom)
    font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial",
        "font.sans-serif": ["Arial"],
        "font.size": 8.5,
        "axes.titlesize": 9.0,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.3,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "wave59-audit-concept-c",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.7,
        "axes.unicode_minus": False,
        "savefig.facecolor": "white",
        "legend.frameon": False,
    })


def save_all(fig, stem, folder):
    folder.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        meta = {"CreationDate": None} if ext == "pdf" else {"Date": None} if ext == "svg" else {}
        out = folder / f"{stem}.{ext}"
        fig.savefig(out, dpi=300, metadata=meta)
        if ext == "svg":
            out.write_text("\n".join(line.rstrip() for line in out.read_text().splitlines()) + "\n")
    plt.close(fig)


def plot_likelihood_c3_c2p(p2, folder):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.1, 3.05), layout="constrained")

    # Panel a: Unboxed C-III profile chi2 relative to PR 158 boxed (beta = -0.5).
    for sample, marker in (("DESY5", "o"), ("PantheonPlus", "s"), ("Union3", "^")):
        rows = p2["stress_2a_unboxed_c3"]["profiles"][sample]
        betas = [r["beta"] for r in rows]
        dchi2 = [r["dchi2_vs_boxed"] for r in rows]
        ax1.plot(
            betas, dchi2, color=COLORS[sample], marker=marker, markersize=3.8,
            linewidth=1.35, label=sample,
        )
    ax1.axvline(-0.5, color="#555555", linestyle="--", linewidth=0.9, label="PR 158 box (-0.5)")
    ax1.axhline(0.0, color="#999999", linestyle=":", linewidth=0.8)
    ax1.set_xlabel("Coupling beta (C-III joint fit)")
    ax1.set_ylabel("Delta chi2 vs boxed (beta = -0.5)")
    ax1.set_xlim(-2.08, -0.20)
    ax1.set_ylim(-1.38, 1.25)
    ax1.annotate(
        "DESY5: -1.10 at beta = -2.0\n(min -1.31 at beta = -3.22)",
        xy=(-2.0, -1.103), xytext=(-1.76, -0.44),
        fontsize=6.9, color=COLORS["DESY5"],
        arrowprops={"arrowstyle": "->", "color": COLORS["DESY5"], "lw": 0.75},
    )
    ax1.legend(loc="upper center", bbox_to_anchor=(0.54, 0.99), ncol=1, frameon=True, facecolor="white", framealpha=0.92, edgecolor="none")
    ax1.text(0.01, 1.03, "a  Unboxed C-III beta profile (joint)", transform=ax1.transAxes, weight="bold")

    # Panel b: Joint Delta chi2 vs LCDM across 1-param C-I/II/III, 2-param C-2P, and CPL.
    samples = ("DESY5", "PantheonPlus", "Union3")
    x = np.arange(len(samples), dtype=float)
    width = 0.155
    series = [
        ("C-I (1p)", [p2["rebuilt"]["panel"][s]["joint"]["C-I"]["chi2"] - p2["rebuilt"]["panel"][s]["joint"]["LCDM"]["chi2"] for s in samples], COLORS["C-I"]),
        ("C-II (1p)", [p2["rebuilt"]["panel"][s]["joint"]["C-II"]["chi2"] - p2["rebuilt"]["panel"][s]["joint"]["LCDM"]["chi2"] for s in samples], COLORS["C-II"]),
        ("C-III (1p)", [p2["rebuilt"]["panel"][s]["joint"]["C-III"]["chi2"] - p2["rebuilt"]["panel"][s]["joint"]["LCDM"]["chi2"] for s in samples], COLORS["C-III"]),
        ("C-2P (2p)", [p2["stress_2b_covariant_c2p"][s]["joint"]["dchi2_vs_lcdm"] for s in samples], COLORS["C-2P"]),
        ("CPL (2p)", [p2["rebuilt"]["panel"][s]["joint"]["CPL"]["chi2"] - p2["rebuilt"]["panel"][s]["joint"]["LCDM"]["chi2"] for s in samples], COLORS["CPL"]),
    ]
    offsets = np.linspace(-2.0 * width, 2.0 * width, len(series))
    for (label, vals, col), off in zip(series, offsets, strict=True):
        ax2.bar(x + off, vals, width=width * 0.92, color=col, label=label, edgecolor="none")
    ax2.axhline(0.0, color="#333333", linewidth=0.7)
    ax2.set_xticks(x, ["DESY5", "Pantheon+", "Union3"])
    ax2.set_ylabel("Joint Delta chi2 vs LCDM")
    ax2.set_ylim(-17.8, 1.5)
    # Annotate C-2P vs CPL gaps cleanly.
    c2p_gaps = [p2["stress_2b_covariant_c2p"][s]["joint"]["dchi2_vs_cpl"] for s in samples]
    c2p_vals = series[3][1]
    for xi, val, gap in zip(x, c2p_vals, c2p_gaps, strict=True):
        ax2.text(
            xi + offsets[3], val - 0.55, f"{gap:+.2f}\nvs CPL",
            ha="center", va="top", fontsize=6.4, color=COLORS["C-2P"], weight="bold",
        )
    ax2.legend(loc="lower right", ncol=2, fontsize=6.7)
    ax2.text(0.01, 1.03, "b  Covariant C-2P closes gap to CPL", transform=ax2.transAxes, weight="bold")

    save_all(fig, "likelihood_unboxed_c2p", folder)


def plot_perturbations_gauge_gsl(p3, folder):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.1, 3.05), layout="constrained")

    # Panel a: Perturbation closure residuals & stress sensitivities (log scale).
    labels = [
        "Sync 00\ncons.",
        "Newt 00\ncons.",
        "Sync vs\nNewt gauge",
        "Mom. xfer\nfs8 shift",
        "Nu shear\nISW ratio",
        "Nu shear\nabs ISW",
    ]
    s = p3["summary"]
    nu_ratio_max = max(v["isw_ratio_rel_shift"] for v in p3["stress_neutrino_shear"].values())
    vals = [
        s["independent_synchronous_max_constraint"],
        s["independent_newtonian_max_constraint"],
        s["synchronous_vs_newtonian_max_rel_diff"],
        s["momentum_transfer_max_fs8_rel_shift"],
        nu_ratio_max,
        s["neutrino_shear_max_isw_rel_shift"],
    ]
    bar_cols = ["#22664A", "#1F5A99", "#1F5A99", "#5B7C99", "#B54A1C", "#A62639"]
    xp = np.arange(len(labels), dtype=float)
    ax1.bar(xp, vals, width=0.58, color=bar_cols, edgecolor="none")
    ax1.set_yscale("log")
    ax1.set_ylim(1e-12, 0.5)
    ax1.axhline(1e-4, color="#666666", linestyle="--", linewidth=0.8, label="Gauge/cons. tol (1e-4)")
    ax1.axhline(1e-2, color="#A62639", linestyle=":", linewidth=0.9, label="Scope threshold (1%)")
    for xi, val in zip(xp, vals, strict=True):
        ax1.text(xi, val * 1.45, f"{val:.1e}", ha="center", va="bottom", fontsize=6.4)
    ax1.set_xticks(xp, labels, fontsize=6.9)
    ax1.set_ylabel("Max dimensionless residual / rel. shift")
    ax1.legend(loc="upper left", fontsize=6.7)
    ax1.text(0.01, 1.03, "a  Gauge closure & stress shifts", transform=ax1.transAxes, weight="bold")

    # Panel b: Cold-interior apparent-horizon GSL min vs tau = T_m / T_A.
    taus = np.linspace(0.15, 1.35, 121)
    for model, ls in (("C-I", "-"), ("C-II", "--"), ("C-III", "-.")):
        q0 = -p3["stress_cold_interior"][model]["tau_crit"]
        # Exact minimum of (1+q)*(1+q/tau) over accelerating epoch occurs at q = q0 (min q).
        gsl_vals = (1.0 + q0) * (1.0 + q0 / taus)
        ax2.plot(
            taus, gsl_vals, color=COLORS[model], linestyle=ls, linewidth=1.4,
            label=f"DESY5 {model} (tau_c={-q0:.3f})",
        )
    ax2.axhline(0.0, color="#333333", linewidth=0.85)
    ax2.axvline(0.30, color="#A62639", linestyle=":", linewidth=0.9, label="PR 158 F2 (tau=0.30)")
    ax2.axvline(1.00, color="#22664A", linestyle="--", linewidth=0.9, label="Equilibrium (tau=1.0)")
    ax2.fill_between(taus, -1.5, 0.0, where=(taus <= 0.535), color="#F5D5D5", alpha=0.35)
    ax2.set_xlabel("Interior temperature ratio, tau = T_m / T_A")
    ax2.set_ylabel("Min GSL rate (1 + q)(1 + q / tau)")
    ax2.set_xlim(0.15, 1.35)
    ax2.set_ylim(-1.25, 0.42)
    ax2.text(0.32, -1.06, "GSL violated\n(tau < |q0|)", fontsize=7.0, color="#8A1C24")
    ax2.legend(loc="lower right", fontsize=6.6, frameon=True, facecolor="white", framealpha=0.94, edgecolor="none")
    ax2.text(0.01, 1.03, "b  Cold-interior entropy wall", transform=ax2.transAxes, weight="bold")

    save_all(fig, "perturbations_gauge_stress", folder)


def generate(folder=None):
    target = ROOT / "figures" if folder is None else Path(folder)
    configure_arial()
    p2 = json.loads((ROOT / "results/probe2.json").read_text())
    p3 = json.loads((ROOT / "results/probe3.json").read_text())
    plot_likelihood_c3_c2p(p2, target)
    plot_perturbations_gauge_gsl(p3, target)
    return ["likelihood_unboxed_c2p", "perturbations_gauge_stress"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder", type=Path, default=ROOT / "figures")
    args = parser.parse_args()
    generate(args.folder)
    print("generated 2 Arial vector figures in", args.folder)
