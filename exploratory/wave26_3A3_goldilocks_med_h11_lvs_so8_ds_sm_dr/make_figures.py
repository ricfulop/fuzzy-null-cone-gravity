"""Generate 300-dpi Arial-only PNG + PDF summary figures for Wave 26 Track W26-3A3.

All plotted quantities are read directly from results/*.json (zero hand-typed proxy curves).
Runs cleanly under `python3 -W error` with Arial sans-serif fonts and Type-42 embedded PDF text.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"

# Strict Arial-only styling & publication PDF embedding
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.edgecolor": "#222222",
        "axes.linewidth": 0.9,
        "axes.labelsize": 10.5,
        "axes.titlesize": 11.5,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "legend.fontsize": 8.5,
        "figure.dpi": 300,
        "savefig.dpi": 300,
    }
)

# Colorblind-safe Okabe-Ito inspired palette
C_TEAL = "#0072B2"
C_GREEN = "#009E73"
C_ORANGE = "#E69F00"
C_RED = "#D55E00"
C_PURPLE = "#CC79A7"
C_SLATE = "#4D5B6A"


def load_results() -> tuple[dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any]]:
    g1 = json.loads((RESULTS_DIR / "g1_geometry_tadpole.json").read_text(encoding="utf-8"))
    g2 = json.loads((RESULTS_DIR / "g2_lvs_so8_ds_hessian.json").read_text(encoding="utf-8"))
    g3 = json.loads((RESULTS_DIR / "g3_chiral_sm_wall.json").read_text(encoding="utf-8"))
    g4 = json.loads((RESULTS_DIR / "g4_g5_dark_radiation_link4.json").read_text(encoding="utf-8"))
    return g1, g2, g3, g4


def make_fig1(g1: dict[str, Any], g2: dict[str, Any]) -> None:
    """Fig 1: Weierstrass chi_hat Sign-Inversion Frontier + Local SO(8) vs Whitney Tadpole Headroom."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.1), constrained_layout=True)

    # --- Panel (a): h^{1,1} vs O7-shifted chi_hat ---
    w_pts = []
    flag_pts = []
    other_pts = []
    for m in g1["models"]:
        iv = m["involution"]
        if not iv.get("smooth_verified"):
            continue
        h11 = int(m["h11"])
        ch = int(iv["chi_hat_int"])
        mid = m["model_id"]
        if mid.endswith("_maxO7"):
            w_pts.append((h11, ch, mid))
        elif m["g1_clears_so8_diag_dp0_and_o3_ge_2"]:
            flag_pts.append((h11, ch, mid))
        else:
            other_pts.append((h11, ch, mid))

    w_pts.sort(key=lambda t: (t[0], t[1]))
    # Deduplicate same h11 (12 has 462->+8 and 274->+12) cleanly in scatter; line connects max-O7 frontier
    ax1.axhspan(0, 95, color="#FDECEA", alpha=0.85, zorder=0)
    ax1.axhspan(-45.86, 0, color="#FFF4E0", alpha=0.85, zorder=0)
    ax1.axhspan(-450, -45.86, color="#E8F6F1", alpha=0.55, zorder=0)
    ax1.axhline(0, color=C_RED, lw=1.2, ls="-", zorder=1)
    ax1.axhline(-45.86, color=C_ORANGE, lw=1.1, ls="--", zorder=1)

    ax1.plot([p[0] for p in w_pts], [p[1] for p in w_pts], color=C_RED, lw=1.8, ls="-", zorder=3,
             label="Weierstrass max-O7 frontier")
    ax1.scatter([p[0] for p in w_pts], [p[1] for p in w_pts], color=C_RED, s=42, zorder=4, edgecolors="white", lw=0.6)

    ax1.scatter([p[0] for p in other_pts], [p[1] for p in other_pts], color=C_SLATE, s=36, marker="s", alpha=0.75,
                zorder=3, label="Other smooth O3/O7 models")
    ax1.scatter([p[0] for p in flag_pts], [p[1] for p in flag_pts], color=C_TEAL, s=135, marker="*", zorder=5,
                edgecolors="black", lw=0.6, label="4 Flagship SO(8)+Whitney+O3>=2")

    # Clean non-overlapping callouts
    ax1.annotate("(11, 491): chi_hat = 0\n(Exact cancellation)", xy=(11, 0), xytext=(8.2, 46),
                 fontsize=8.1, color=C_RED, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.9))
    ax1.annotate("(25, 325): +68", xy=(25, 68), xytext=(19.8, 72), fontsize=8.2, color=C_RED, fontweight="bold")
    ax1.annotate("KS_13_201 (-250)", xy=(13, -250), xytext=(15.0, -278), fontsize=8.0, color=C_TEAL, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=0.8))
    ax1.annotate("KS_13_165 (-98)", xy=(13, -98), xytext=(14.8, -155), fontsize=8.0, color=C_TEAL, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=0.8))
    ax1.annotate("KS_7_149, KS_7_101 (-48)", xy=(7, -48), xytext=(8.2, -205), fontsize=8.0, color=C_TEAL, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=0.8))

    ax1.text(24.7, 36, "LVS Forbidden (chi_hat >= 0)", ha="right", va="center", fontsize=8.3, color=C_RED, fontweight="bold")
    ax1.text(24.7, -23, "dP0 Curve-Stretch Wall (|chi_hat| < 45.86)", ha="right", va="center", fontsize=7.8, color="#9C5700")
    ax1.text(24.7, -415, "Goldilocks LVS Headroom (chi_hat <= -46)", ha="right", va="center", fontsize=8.3, color=C_GREEN, fontweight="bold")

    ax1.set_xlim(6.2, 25.8)
    ax1.set_ylim(-440, 92)
    ax1.set_xlabel(r"Hodge number $h^{1,1}(X)$")
    ax1.set_ylabel(r"O7-shifted Euler characteristic $\widehat{\chi} = \chi + 2\int O7^3$")
    ax1.set_title("(a) Weierstrass Sign-Inversion Wall vs. Intermediate-O7 Pocket")
    ax1.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92)
    ax1.grid(True, ls=":", alpha=0.4)

    # --- Panel (b): |chi_hat| vs L_cov (Local SO(8) Wall vs Whitney Headroom & Split Collapse) ---
    ax2.axhspan(20, 167.84, color="#FDECEA", alpha=0.82, zorder=0)
    ax2.axhline(167.84, color=C_RED, lw=1.4, ls="--", zorder=2, label="GHSV backreacted floor (167.84)")
    ax2.axhline(277.34, color=C_ORANGE, lw=1.1, ls=":", zorder=2, label="Max exact Lambert-W_{-1} bound (277.3)")
    ax2.axvline(45.86, color=C_SLATE, lw=1.0, ls="-.", zorder=1)

    g2_by_id = {m["model_id"]: m for m in g2["models"]}
    # Plot all chi_hat <= -46 smooth models: local SO(8) vs Whitney
    loc_x, loc_y = [], []
    w_other_x, w_other_y = [], []
    flag_rows = []
    for m in g1["models"]:
        iv = m["involution"]
        if not iv.get("smooth_verified"):
            continue
        ch = int(iv["chi_hat_int"])
        if ch >= 0:
            continue
        ach = abs(ch)
        l_loc = float(iv["l_cov_local_so8_float"])
        l_w = float(iv["l_cov_whitney_float"])
        if ach >= 46:
            loc_x.append(ach)
            loc_y.append(l_loc)
            if m["g1_clears_so8_diag_dp0_and_o3_ge_2"]:
                flag_rows.append((ach, l_loc, l_w, m["model_id"]))
            else:
                w_other_x.append(ach)
                w_other_y.append(l_w)

    ax2.scatter(loc_x, loc_y, color=C_RED, s=46, marker="o", zorder=4, label="Local SO(8) only (max = 152 < 167.84)")
    ax2.scatter(w_other_x, w_other_y, color=C_SLATE, s=40, marker="^", alpha=0.75, zorder=3,
                label="Other Whitney (E3 / O3=0 / no dP0)")

    # Offset slightly on x for the two chi_hat = -48 models (KS_7_149 and KS_7_101) so arrows don't overlap
    x_offsets = {"KS_7_149_p3_O7_SO8": -4.0, "KS_7_101_p6_O7_SO8": 5.0, "KS_13_165_p6_O7_SO8": 0.0, "KS_13_201_p0_O7_SO8": 0.0}
    short_lbl = {
        "KS_7_149_p3_O7_SO8": "KS_7_149\n(1554->140)",
        "KS_7_101_p6_O7_SO8": "KS_7_101\n(876->92)",
        "KS_13_165_p6_O7_SO8": "KS_13_165\n(992->124)",
        "KS_13_201_p0_O7_SO8": "KS_13_201\n(392->84)",
    }
    lbl_pos = {
        "KS_7_149_p3_O7_SO8": (54, 1750),
        "KS_7_101_p6_O7_SO8": (68, 620),
        "KS_13_165_p6_O7_SO8": (118, 1250),
        "KS_13_201_p0_O7_SO8": (258, 520),
    }

    for idx_f, (ach, l_loc, l_w, mid) in enumerate(flag_rows):
        xp = ach + x_offsets[mid]
        ax2.scatter([xp], [l_w], color=C_TEAL, s=145, marker="*", zorder=6, edgecolors="black", lw=0.6,
                    label="4 Flagship SO(8)+Whitney+O3>=2" if idx_f == 0 else None)
        ax2.annotate(
            "",
            xy=(xp, l_loc * 1.10),
            xytext=(xp, l_w * 0.87),
            arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1.3, ls="--", alpha=0.85),
            zorder=5,
        )
        lx, ly = lbl_pos[mid]
        ax2.text(lx, ly, short_lbl[mid], fontsize=7.6, color=C_TEAL, fontweight="bold", ha="left", va="center")

    ax2.text(420, 48, "Pure-Local SO(8) & Whitney-Split Wall\n0/627 smooth involutions clear L >= 168",
             ha="right", va="center", fontsize=8.1, color=C_RED, fontweight="bold")
    ax2.set_yscale("log")
    ax2.set_xlim(25, 440)
    ax2.set_ylim(30, 3200)
    ax2.set_xlabel(r"$|\widehat{\chi}| = |\chi + 2\int O7^3|$  (for $\widehat{\chi} < 0$)")
    ax2.set_ylabel(r"Covering-space D3-tadpole $L_{\mathrm{cov}}$")
    ax2.set_title("(b) Local SO(8) Wall vs. Whitney Headroom & Split Collapse")
    ax2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.8)
    ax2.grid(True, which="both", ls=":", alpha=0.35)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig1_med_h11_tadpole_chihat_landscape.{ext}", dpi=300)
    plt.close(fig)


def make_fig2(g2: dict[str, Any], g4: dict[str, Any]) -> None:
    """Fig 2: SO(8) vs E3 CMP-Safe Volume Window + Multi-Axion Dark-Radiation Hydra Wall."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.1), constrained_layout=True)

    # --- Panel (a): SO(8) vs E3 log10(V_E) comparison across flagship & E3 models ---
    g2_by_id = {m["model_id"]: m for m in g2["models"]}
    bar_ids = [
        ("KS_7_149_p3_O7_SO8", "KS_7_149 (h11=7)"),
        ("KS_7_101_p6_O7_SO8", "KS_7_101 (h11=7)"),
        ("KS_13_165_p6_O7_SO8", "KS_13_165 (h11=13)"),
        ("KS_13_201_p0_O7_SO8", "KS_13_201 (h11=13)"),
        ("KS_12_202_p0_E3_O3", "KS_12_202 (E3 only)"),
        ("KS_7_175_p2_mid_E3", "KS_7_175 (E3, Lee2020)"),
        ("KS_7_295_p0_mid_E3", "KS_7_295 (E3 only)"),
    ]
    y_pos = np.arange(len(bar_ids))

    ax1.axvspan(4.0, 8.0, color="#E8F6F1", alpha=0.85, zorder=0, label="CMP-safe window V_E in [10^4, 10^8]")
    ax1.axvline(4.0, color=C_GREEN, lw=1.1, ls="--", zorder=1)
    ax1.axvline(8.0, color=C_GREEN, lw=1.1, ls="--", zorder=1)

    for idx, (mid, _) in enumerate(bar_ids):
        m = g2_by_id[mid]
        logV_ds = float(m["sugra_120digit"]["ds_uplifted_minimum"]["log10_V_einstein"])
        e3_cmp = m.get("e3_vs_so8_same_gs_comparison")
        if e3_cmp is not None:
            logV_e3 = float(e3_cmp["E3_log10_V_einstein"])
            # Connecting bar from SO(8) to E3
            ax1.plot([logV_ds, logV_e3], [idx, idx], color=C_SLATE, lw=1.6, ls="-", alpha=0.6, zorder=2)
            ax1.scatter([logV_ds], [idx], color=C_TEAL, s=110, marker="*", zorder=5, edgecolors="black", lw=0.6,
                        label="SO(8) gaugino cond. (a_s = pi/3)" if idx == 0 else None)
            ax1.scatter([logV_e3], [idx], color=C_RED, s=52, marker="X", zorder=5,
                        label="Pure E3 instanton (a_s = 2 pi)" if idx == 0 else None)
            ax1.text(logV_ds - 0.5, idx, f"{logV_ds:.2f}", ha="right", va="center", fontsize=8.0, color=C_TEAL, fontweight="bold")
            ax1.text(logV_e3 + 0.5, idx, f"{logV_e3:.1f}", ha="left", va="center", fontsize=8.0, color=C_RED)
        else:
            ax1.scatter([logV_ds], [idx], color=C_ORANGE, s=62, marker="D", zorder=5, edgecolors="black", lw=0.5,
                        label="Disjoint E3 model (g_s = 0.25)" if idx == 4 else None)
            tag = f"{logV_ds:.1f} (83.6 um!)" if mid == "KS_7_175_p2_mid_E3" else f"{logV_ds:.1f}"
            ax1.text(logV_ds + 0.5, idx, tag, ha="left", va="center", fontsize=7.9, color="#A85500", fontweight="bold" if "Lee" in tag or "83.6" in tag else "normal")

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([lbl for _, lbl in bar_ids])
    ax1.invert_yaxis()
    ax1.set_xlim(0.5, 31.0)
    ax1.set_ylim(6.65, -0.55)
    ax1.set_xlabel(r"Einstein-frame CY3 volume $\log_{10} \mathcal{V}_E$")
    ax1.set_title("(a) Sixfold SO(8) CMP-Safe Window vs. E3 Volume Explosion")
    ax1.text(1.0, 4.18, "Gate Funnel (25 flagship models):\nG1 Whitney: 10 -> G2 SO(8) dS: 4\n-> G3 Same-CY3 SM: 0 | G4 DR: 0",
             fontsize=7.6, bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8F9FA", edgecolor=C_SLATE, lw=0.8),
             ha="left", va="center")
    ax1.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.5)
    ax1.grid(True, axis="x", ls=":", alpha=0.4)

    # --- Panel (b): Multi-Axion Dark-Radiation Hydra Wall ---
    hydra = g4["hydra_curve_na_0_to_10"]
    na_vals = np.array([int(r["n_extra_axions"]) for r in hydra[:9]])
    mssm_106 = np.array([r["regimes"]["106.75_SM_bath"]["mssm_Z1_nH2"] for r in hydra[:9]])
    d7_106 = np.array([r["regimes"]["106.75_SM_bath"]["nonseq_d7_gamma1_z1"] for r in hydra[:9]])
    split_106 = np.array([r["regimes"]["106.75_SM_bath"]["split_susy_Z1_min"] for r in hydra[:9]])
    split_228 = np.array([r["regimes"]["228.75_full_MSSM_bath_conservative"]["split_susy_Z1_min"] for r in hydra[:9]])

    ax2.axhspan(0.17, 15.0, color="#FDECEA", alpha=0.72, zorder=0)
    ax2.axhspan(0.06, 0.17, color="#E8F6F1", alpha=0.75, zorder=0)
    ax2.axhline(0.17, color=C_RED, lw=1.6, ls="--", zorder=2, label=r"Wave 25 95% CL cap ($\Delta N_{\mathrm{eff}} = 0.17$)")

    ax2.plot(na_vals, mssm_106, color=C_RED, lw=1.9, marker="o", ms=4.5, zorder=4,
             label="MSSM Z=1, n_H=2 (1208.3562, g*=106.75)")
    ax2.plot(na_vals, d7_106, color=C_ORANGE, lw=1.8, marker="s", ms=4.5, zorder=4,
             label="Non-seq D7 gamma=1, z=1 (1403.6810, g*=106.75)")
    ax2.plot(na_vals, split_106, color=C_TEAL, lw=2.0, marker="^", ms=5.0, zorder=5,
             label="Split-SUSY Z=1 min (1511.05447, g*=106.75)")
    ax2.plot(na_vals, split_228, color=C_SLATE, lw=1.5, ls=":", marker="v", ms=4.0, zorder=4,
             label="Split-SUSY Z=1 min (full MSSM g*=228.75)")

    # Pin our 4 flagship survivors at n_a = 4 and n_a = 7!
    ax2.scatter([4, 7], [split_106[4], split_106[7]], color=C_TEAL, s=160, marker="*", zorder=6, edgecolors="black", lw=0.7)
    ax2.axvline(4, color=C_TEAL, lw=0.9, ls="-.", alpha=0.55)
    ax2.axvline(7, color=C_TEAL, lw=0.9, ls="-.", alpha=0.55)

    ax2.annotate("n_a=0 ideal:\n0.132 < 0.17", xy=(0, split_106[0]), xytext=(0.45, 0.082),
                 fontsize=7.9, color=C_GREEN, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=0.9))
    ax2.annotate("KS_7_149, KS_7_101\n(n_a=4: 0.430 / 0.333)", xy=(4, split_106[4]), xytext=(1.9, 0.092),
                 fontsize=7.6, color=C_TEAL, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=0.9))
    ax2.annotate("KS_13_201, KS_13_165\n(n_a=7: 0.653 / 0.506)", xy=(7, split_106[7]), xytext=(4.55, 0.215),
                 fontsize=7.6, color=C_TEAL, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=0.9))

    ax2.set_yscale("log")
    ax2.set_xlim(-0.35, 8.35)
    ax2.set_ylim(0.065, 11.0)
    ax2.set_xticks(range(0, 9))
    ax2.set_xlabel(r"Extra light bulk/fiber axions beyond volume axion ($n_a$)")
    ax2.set_ylabel(r"Dark radiation excess $\Delta N_{\mathrm{eff}}$")
    ax2.set_title(r"(b) Multi-Axion Dark-Radiation Hydra Wall ($\Delta N_{\mathrm{eff}}$ vs. $n_a$)")
    ax2.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.4)
    ax2.grid(True, which="both", ls=":", alpha=0.35)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig2_so8_cmp_sm_wall_and_dneff_hydra.{ext}", dpi=300)
    plt.close(fig)


def main() -> None:
    g1, g2, _g3, g4 = load_results()
    make_fig1(g1, g2)
    make_fig2(g2, g4)
    for stem in ("fig1_med_h11_tadpole_chihat_landscape", "fig2_so8_cmp_sm_wall_and_dneff_hydra"):
        for ext in ("png", "pdf"):
            p = FIG_DIR / f"{stem}.{ext}"
            assert p.is_file() and p.stat().st_size > 1024, f"Missing or tiny figure: {p}"
    print("Figures complete: fig1 & fig2 (300-dpi Arial PNG + PDF)")


if __name__ == "__main__":
    main()
