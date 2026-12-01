#!/usr/bin/env python3
"""Generate 300-dpi Arial-only figures for Wave 7B from results_wave7_smooth_ceiling.json."""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any, Dict, List

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

from wave7_smooth_ceiling_lab import DEFAULT_OUT_DIR

FIG_DIR = Path(os.environ.get("WAVE7_OUT_DIR", str(DEFAULT_OUT_DIR))) / "figures"

OKABE_BLUE = "#0072B2"
OKABE_ORANGE = "#D55E00"
OKABE_GREEN = "#009E73"
OKABE_PURPLE = "#CC79A7"
OKABE_SKY = "#56B4E9"
OKABE_GOLD = "#E69F00"
SLATE = "#333333"
MUTED = "#666666"


def _configure_arial_style() -> None:
    candidates = [
        "/opt/X11/share/system_fonts/Supplemental/Arial.ttf",
        "/opt/X11/share/system_fonts/Supplemental/Arial Bold.ttf",
        "/opt/X11/share/system_fonts/Supplemental/Arial Italic.ttf",
        "/opt/X11/share/system_fonts/Supplemental/Arial Bold Italic.ttf",
        "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
        "/System/Library/Fonts/Supplemental/Arial Italic.ttf",
        "/System/Library/Fonts/Supplemental/Arial Bold Italic.ttf",
    ]
    for path in candidates:
        if os.path.exists(path):
            font_manager.fontManager.addfont(path)

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.default": "rm",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "axes.unicode_minus": False,
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "font.size": 9.5,
            "axes.titlesize": 10.2,
            "axes.labelsize": 9.5,
            "axes.titleweight": "bold",
            "legend.fontsize": 7.8,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linewidth": 0.6,
        }
    )


def _save_multi(fig: plt.Figure, stem: str) -> List[Path]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    paths: List[Path] = []
    for ext in ("png", "pdf", "svg"):
        p = FIG_DIR / f"{stem}.{ext}"
        fig.savefig(p, bbox_inches="tight", dpi=300)
        paths.append(p)
    plt.close(fig)
    return paths


def make_fig1_ramp_scaling(payload: Dict[str, Any]) -> List[Path]:
    s = payload["smooth_ramp_experiments"]
    j8 = s["jmax8_ramp_scan"]
    j10 = s["jmax10_scaling"]

    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.8))
    fig.subplots_adjust(wspace=0.32, top=0.85, bottom=0.14)

    reg_styles = [
        ("linear", "Linear ramp", OKABE_BLUE, "o-"),
        ("cosine_hann", "Cosine Hann", OKABE_GREEN, "s-"),
        ("cinf_bump", "C^inf bump", OKABE_PURPLE, "^-"),
        ("fermi_dirac", "Fermi-Dirac", OKABE_GOLD, "D--"),
    ]

    # Panel (a): Global Frobenius commutator ||[W, K]||_F vs ramp width on j_max=8 & linear j_max=10
    ax = axes[0]
    sharp8 = [r for r in j8 if r["kind"] == "sharp"][0]["frob_comm_l2"]
    ax.axhline(sharp8, color=OKABE_ORANGE, ls=":", lw=1.6, label=f"j_max=8 sharp ({sharp8:.1f})")
    for kind, label, col, fmt in reg_styles:
        rows = sorted([r for r in j8 if r["kind"] == kind], key=lambda x: x["width"])
        ax.plot([r["width"] for r in rows], [r["frob_comm_l2"] for r in rows], fmt, color=col, lw=1.8, ms=5.0, label=label)

    # Also plot j_max=10 linear scaling curve
    lin10 = sorted([r for r in j10 if r["kind"] == "linear"], key=lambda x: x["width"])
    ax.plot([r["width"] for r in lin10], [r["jmax10_frob_comm_l2"] for r in lin10], "o--", color=SLATE, lw=1.6, ms=4.5, label=f"j_max=10 linear (slope {s['jmax10_linear_frob_loglog_slope']:.2f})")
    ax.set_xlabel("Ceiling ramp width Delta")
    ax.set_ylabel("Frobenius commutator ||[W, K]||_F")
    ax.set_ylim(70.0, 315.0)
    ax.set_title("(a) Linear taper minimizes global ||[W, K]||_F")
    ax.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.92)

    # Panel (b): j_max=10 near-ceiling wavepacket defect showing Delta < boost-step threshold vs Delta >= 12 suppression
    ax = axes[1]
    sharp10_d = [r for r in j10 if r["kind"] == "sharp"][0]["jmax10_abs_defect_l2"]
    ax.axhline(sharp10_d, color=OKABE_ORANGE, ls=":", lw=1.6, label=f"Sharp step ({sharp10_d:.1f})")
    for kind, label, col, fmt in reg_styles[:3]:
        rows = sorted([r for r in j10 if r["kind"] == kind], key=lambda x: x["width"])
        ax.semilogy([r["width"] for r in rows], [r["jmax10_abs_defect_l2"] for r in rows], fmt, color=col, lw=1.9, ms=5.2, label=label)

    ax.axvspan(0.0, 8.0, color=OKABE_ORANGE, alpha=0.08)
    ax.text(4.0, 2.2, "Sub-step regime\nDelta < d_omega (~8)", ha="center", fontsize=7.6, color=OKABE_ORANGE)
    ax.annotate(
        "Delta=24: 24x-47x drop\n(0.96 - 1.87)",
        xy=(24.0, 1.35),
        xytext=(11.5, 1.3),
        fontsize=7.6,
        color=SLATE,
        arrowprops=dict(arrowstyle="->", color=SLATE, lw=0.9),
    )
    ax.set_xlabel("Ceiling ramp width Delta (j_max=10)")
    ax.set_ylabel("Wavepacket surviving defect ||D^(W) psi||_2")
    ax.set_ylim(0.5, 95.0)
    ax.set_title("(b) Boost-step threshold vs wide-ramp decay")
    ax.legend(loc="lower left", fontsize=7.5, frameon=True, framealpha=0.92)

    # Panel (c): Discrete Cauchy-Schwarz optimality ratio sum(dw^2) / (D^2 / M) & overshoot tamper
    ax = axes[2]
    for kind, label, col, fmt in reg_styles:
        rows = sorted([r for r in j8 if r["kind"] == kind and r["width"] >= 4.0], key=lambda x: x["width"])
        ax.plot([r["width"] for r in rows], [r["cauchy_schwarz"]["cs_ratio"] for r in rows], fmt, color=col, lw=1.8, ms=5.0, label=label)
    ax.axhline(1.0, color=SLATE, ls="-.", lw=1.3, label="Lean CS bound (=1.0)")
    ov_r = s["negative_controls"]["overshoot_tamper_sum_sq_w8"] / (
        [r for r in j8 if r["kind"] == "linear" and r["width"] == 8.0][0]["cauchy_schwarz"]["cs_lower_bound"]
    )
    ax.plot([8.0], [ov_r], "X", color=OKABE_ORANGE, ms=9.5, label=f"Overshoot tamper ({ov_r:.2f})")
    ax.set_xlabel("Ceiling ramp width Delta")
    ax.set_ylabel("Cauchy-Schwarz ratio M*sum(dw^2)/D^2")
    ax.set_ylim(0.92, 2.70)
    ax.set_title("(c) Discrete Cauchy-Schwarz ramp bound")
    ax.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.92)

    fig.suptitle(
        "Wave 7B Smooth-Ceiling Operators: Frobenius Commutator Optimality, Boost-Step Threshold, and CS Bound",
        fontsize=11.0,
        fontweight="bold",
        y=0.98,
    )
    return _save_multi(fig, "fig1_wave7_smooth_ramp_scaling")


def make_fig2_gsl_pareto(payload: Dict[str, Any]) -> List[Path]:
    gsl = payload["gsl_pareto_frontier"]
    pareto = payload["pareto_summary"]

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9))
    fig.subplots_adjust(wspace=0.28, top=0.84, bottom=0.14)

    # Panel (a): Bounded Type II_1 GSL error across k_clock for sharp vs smooth ceilings
    ax = axes[0]
    pick = [
        ("sharp", 0.0, "Sharp (Delta=0)", OKABE_ORANGE, "s-"),
        ("linear", 8.0, "Linear (Delta=8)", OKABE_SKY, "o--"),
        ("linear", 16.0, "Linear (Delta=16)", OKABE_BLUE, "o-"),
        ("cosine_hann", 16.0, "Cosine (Delta=16)", OKABE_GREEN, "^-"),
        ("cinf_bump", 16.0, "C^inf bump (Delta=16)", OKABE_PURPLE, "D-"),
        ("fermi_dirac", 16.0, "Fermi-Dirac (Delta=16)", OKABE_GOLD, "v--"),
    ]
    curve_map = {(c["kind"], c["width"]): c["rows"] for c in gsl["curves"]}
    for kind, width, label, col, fmt in pick:
        rows = curve_map[(kind, width)]
        ax.semilogy([r["k_clock"] for r in rows], [r["abs_err"] for r in rows], fmt, color=col, lw=1.7, ms=5.0, label=label)

    ax.annotate(
        "Goldilocks k=28:\nC^inf 16 hits 6.7e-4\n(4.9x sharper than sharp)",
        xy=(28.0, 6.70e-4),
        xytext=(5.0, 9.0e-4),
        fontsize=7.6,
        color=OKABE_PURPLE,
        arrowprops=dict(arrowstyle="->", color=OKABE_PURPLE, lw=0.9),
    )
    ax.set_xlabel("Gamma clock shape k_clock (beta=1.25)")
    ax.set_ylabel("|Delta S_II1^(W) - Delta S_gen|")
    ax.set_ylim(4e-4, 0.30)
    ax.set_title("(a) Smooth-ceiling bounded Type II_1 GSL sweep")
    ax.legend(loc="upper right", ncol=2, fontsize=7.0, frameon=True, framealpha=0.92)

    # Panel (b): Covariance vs GSL Pareto frontier at k_clock = 28
    ax = axes[1]
    offsets = {
        ("sharp", 0.0): (3.0, 1.07, False),
        ("linear", 4.0): (-15.0, 1.15, False),
        ("linear", 8.0): (-13.0, 0.78, False),
        ("linear", 16.0): (3.0, 1.07, False),
        ("fermi_dirac", 8.0): (-9.0, 0.75, True),
        ("cosine_hann", 8.0): (-1.0, 1.24, True),
        ("cinf_bump", 8.0): (5.0, 0.88, True),
        ("cosine_hann", 16.0): (-19.0, 1.22, True),
        ("fermi_dirac", 16.0): (4.5, 0.80, True),
        ("cinf_bump", 16.0): (4.0, 1.05, False),
    }
    for p in pareto:
        knd, w = p["kind"], p["width"]
        col = {
            "sharp": OKABE_ORANGE,
            "linear": OKABE_BLUE,
            "cosine_hann": OKABE_GREEN,
            "cinf_bump": OKABE_PURPLE,
            "fermi_dirac": OKABE_GOLD,
        }[knd]
        mkr = "s" if w == 0.0 else ("o" if w <= 8.0 else "D")
        px, py = p["frob_comm_l2"], p["gsl_err_k28"]
        ax.scatter(px, py, color=col, marker=mkr, s=62, zorder=4)
        lbl = f"{knd[:3]}({int(w)})" if w > 0 else "sharp"
        dx, dy, arrow = offsets[(knd, w)]
        if arrow:
            ax.annotate(
                lbl,
                xy=(px, py),
                xytext=(px + dx, py * dy),
                fontsize=7.3,
                color=SLATE,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.7),
            )
        else:
            ax.text(px + dx, py * dy, lbl, fontsize=7.3, color=SLATE)

    # Connect linear progression sharp(0) -> lin(4) -> lin(8) -> lin(16)
    lin_pts = sorted([p for p in pareto if p["kind"] in ("sharp", "linear")], key=lambda x: x["width"])
    ax.plot(
        [p["frob_comm_l2"] for p in lin_pts],
        [p["gsl_err_k28"] for p in lin_pts],
        color=OKABE_BLUE,
        ls=":",
        lw=1.3,
        label="Linear family (w=0->16)",
    )
    ax.set_yscale("log")
    ax.set_xlim(115.0, 238.0)
    ax.set_ylim(4.5e-4, 6.0e-3)
    ax.set_xlabel("Global ceiling commutator ||[W, K]||_F (j_max=8)")
    ax.set_ylabel("GSL error at k_clock=28")
    ax.set_title("(b) Covariance vs GSL Pareto plane (k_clock=28)")
    ax.legend(loc="lower left", fontsize=7.8, frameon=True, framealpha=0.92)

    fig.suptitle(
        "Wave 7B Type II_1 Generalized Second Law under Smooth Nariai Ceilings (E_Nariai = 16*pi)",
        fontsize=11.0,
        fontweight="bold",
        y=0.98,
    )
    return _save_multi(fig, "fig2_wave7_gsl_covariance_pareto")


def main() -> None:
    _configure_arial_style()
    json_path = Path(os.environ.get("WAVE7_OUT_DIR", str(DEFAULT_OUT_DIR))) / "results_wave7_smooth_ceiling.json"
    payload = json.loads(json_path.read_text(encoding="utf-8"))
    for p in make_fig1_ramp_scaling(payload) + make_fig2_gsl_pareto(payload):
        print(f"Wrote {p}")


if __name__ == "__main__":
    main()
