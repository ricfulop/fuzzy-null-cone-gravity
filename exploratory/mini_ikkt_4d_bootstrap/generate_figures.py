"""Generate 4 publication-quality 300-dpi Arial-only PNG, PDF, and SVG figures
for Moonshot 5: Emergent 4D Spacetime, SUSY Confinement Cancellation, 4-Matrix KMS SDP,
and Modal GPU Nonperturbative Mini-IKKT / Spin-2 Graviton Gap.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np

OUT_DIR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01")
FIG_DIR = OUT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Strict Arial-only TrueType configuration (verified via pdffonts)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "axes.unicode_minus": False,
    "axes.linewidth": 0.9,
    "axes.edgecolor": "#333333",
    "xtick.color": "#222222",
    "ytick.color": "#222222",
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "font.size": 9.2,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.2,
    "legend.fontsize": 7.4,
    "legend.frameon": True,
    "legend.framealpha": 0.96,
    "legend.edgecolor": "#CCCCCC",
})

# Okabe-Ito colorblind-safe palette
C = {
    "black": "#111111",
    "blue": "#0072B2",
    "sky": "#56B4E9",
    "orange": "#E69F00",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "gray": "#6E6E6E",
}


def save_all(fig: plt.Figure, stem: str) -> None:
    for ext in ("png", "pdf", "svg"):
        out = FIG_DIR / f"{stem}.{ext}"
        kw = {"dpi": 300} if ext == "png" else {}
        fig.savefig(out, bbox_inches="tight", **kw)
    plt.close(fig)


def plot_fig1(p1: dict) -> None:
    """Figure 1: Exact D=4 SUSY confinement cancellation, static -3/8 Y4/r^3 & thermal attraction,
    and moving-probe 1-loop Schwinger proper-time potential across D=4, 6, 10.
    """
    fig = plt.figure(figsize=(14.4, 4.7), constrained_layout=True)
    gs = GridSpec(1, 3, figure=fig, width_ratios=[1.0, 1.05, 1.05])

    bps_rows = p1["bps_commuting_core"]["rows"]
    ym_rows = p1["ym_core"]["rows"]
    bmn_rows = p1["bmn_fuzzy_core"]["rows"]
    rs = np.array([r["r"] for r in ym_rows])

    # Panel A: Exact +4gr Bosonic vs -4gr Fermionic vs Total SUSY cancellation
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.plot(rs, [r["E_B_zpe"] for r in ym_rows], "-o", color=C["vermilion"], lw=2.0, ms=4.2, label="Bosonic E_B(r) ~ +4 g r")
    ax1.plot(rs, [r["E_F_zpe"] for r in ym_rows], "-s", color=C["blue"], lw=2.0, ms=4.2, label="Fermionic E_F(r) ~ -4 g r")
    ax1.plot(rs, [r["E_SUSY_zpe"] for r in bps_rows], "--", color=C["black"], lw=1.8, label="Commuting BPS: E_B + E_F = 0 (<=1.6e-15)")
    bmn_stable = [r for r in bmn_rows if r["r"] >= 4.0]
    ax1.plot([r["r"] for r in bmn_stable], [r["E_SUSY_zpe"] for r in bmn_stable], "-^", color=C["green"], lw=2.0, ms=4.4, label="BMN Core (r >= 4, stable): E_SUSY < 0")
    ax1.axhline(0.0, color="#666666", lw=0.8, ls=":")
    ax1.annotate("Exact linear\nconfinement cancel:\n+4gr - 4gr = 0", xy=(10.0, 0.0), xytext=(8.5, 22.0),
                 fontsize=7.4, color=C["black"], fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C["black"], lw=1.0))
    ax1.set_xlabel("Block Separation r = |x_3 - x_{12}|")
    ax1.set_ylabel("Zero-Point W-Mode Energy E(r)")
    ax1.set_title("A. D=4 N=1 SUSY Cancellation of Linear Confinement")
    ax1.legend(loc="lower left", fontsize=7.0)
    ax1.grid(True, alpha=0.22)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Static attractive -3/8 Y4/r^3 power law & thermal entropic attraction
    ax2 = fig.add_subplot(gs[0, 1])
    r_pos = np.array([r["r"] for r in ym_rows if r["r"] >= 2.5])
    ym_mag = np.array([-r["E_SUSY_zpe"] for r in ym_rows if r["r"] >= 2.5])
    # Restrict BMN core strictly to r >= 4.0 where min_K_B_cov_eig > 0 (outside tachyonic core boundary r <= 3.0)
    bmn_mag = np.array([-r["E_SUSY_zpe"] for r in bmn_rows if r["r"] >= 4.0])
    r_bmn = np.array([r["r"] for r in bmn_rows if r["r"] >= 4.0])
    ym_th1 = np.array([-r["F_SUSY_by_T"]["1.0"] for r in ym_rows if r["r"] >= 2.5])
    bps_th1 = np.array([-8.0 * 1.0 * math.log(math.tanh(rv / 2.0)) for rv in r_pos])

    ax2.loglog(r_pos, ym_mag, "-o", color=C["blue"], lw=2.0, ms=4.5, label="YM Core: -E_SUSY(r, T=0)")
    ax2.loglog(r_pos, (3.0 / 8.0) * p1["ym_core"]["Y4_core"] / (r_pos ** 3), ":", color=C["blue"], lw=1.5,
               label=f"Asymptote (3/8) Y4_YM / r^3 ({0.375*p1['ym_core']['Y4_core']:.2f}/r^3)")
    ax2.loglog(r_bmn, bmn_mag, "-^", color=C["vermilion"], lw=2.0, ms=4.5, label="BMN Core: -E_SUSY(r, T=0)")
    ax2.loglog(r_bmn, (3.0 / 8.0) * p1["bmn_fuzzy_core"]["Y4_core"] / (r_bmn ** 3), ":", color=C["vermilion"], lw=1.5,
               label=f"Asymptote (3/8) Y4_BMN / r^3 ({0.375*p1['bmn_fuzzy_core']['Y4_core']:.1f}/r^3)")
    ax2.loglog(r_pos, ym_th1, "-s", color=C["green"], lw=1.8, ms=4.0, label="YM Core Thermal -F_SUSY(r, T=1.0)")
    ax2.loglog(r_pos, bps_th1, "--", color=C["gray"], lw=1.3, label="Exact Thermal BPS: -8T ln tanh(r/2T)")
    ax2.set_xlabel("Block Separation r [Log Scale]")
    ax2.set_ylabel("Attractive Interaction Magnitude -V(r) [Log Scale]")
    ax2.set_title("B. Emergent Static 1/r^3 & Thermal Attraction (All < 0)")
    ax2.legend(loc="lower left", fontsize=6.6)
    ax2.grid(True, which="both", alpha=0.22)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Panel C: Moving-probe 1-loop Schwinger proper-time action across D=4, 6, 10
    ax3 = fig.add_subplot(gs[0, 2])
    byD = p1["moving_probe_1loop"]["by_dimension"]
    lat = p1["moving_probe_1loop"]["lattice_determinant_cross_check"]
    v_plot = 0.2
    styles = [("4", "D=4 (4Q: v^2/r^3 + v^4/r^7)", C["vermilion"], "o", "-"),
              ("6", "D=6 (8Q: v^2/r^3 + v^4/r^7)", C["orange"], "s", "--"),
              ("10", "D=10 BFSS (16Q: v^4/r^7 only)", C["blue"], "^", "-.")]
    for D_s, lbl, col, mk, ls in styles:
        samps = [s for s in byD[D_s]["schwinger_samples"] if abs(s["v_E"] - v_plot) < 1e-9]
        bs = np.array([s["b"] for s in samps])
        gams = np.array([-s["Gamma_E_exact"] for s in samps])
        ax3.loglog(bs, gams, ls=ls, marker=mk, color=col, lw=1.9, ms=4.8, label=lbl)
        # Overlay exact spectral determinant verification star at b=4.0
        chk = lat[D_s]
        ax3.scatter([chk["b"]], [-chk["Gamma_E_spectral_det"]], color=C["black"], marker="*", s=85, zorder=8)

    ax3.scatter([], [], color=C["black"], marker="*", s=70, label="Spectral det check (rel_err <= 1.8e-11)")
    ax3.text(4.3, 2.5e-2, "slope -2 (v^2/r^3 metric)", fontsize=7.2, color=C["vermilion"], fontweight="bold")
    ax3.text(4.3, 3.2e-6, "slope -6 (v^4/r^7 graviton)", fontsize=7.2, color=C["blue"], fontweight="bold")
    ax3.set_xlabel("Impact Parameter b (at v_E = 0.2) [Log Scale]")
    ax3.set_ylabel("1-Loop Eikonal Action -Gamma_E(b, v_E) [Log Scale]")
    ax3.set_title("C. Moving-Probe 1-Loop Scaling: D=4 vs D=6 vs D=10")
    ax3.legend(loc="lower left", fontsize=6.7)
    ax3.grid(True, which="both", alpha=0.22)
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)

    save_all(fig, "fig1_susy_confinement_cancellation_and_veff")


def plot_fig2(p2: dict, val: dict) -> None:
    """Figure 2: Certified 4-Matrix SU(2) & SU(3) KMS SDP bounds vs Modal GPU HMC (36/36 enclosed)
    and Pure SO(4) YM deg-8 collapse across temperature.
    """
    fig = plt.figure(figsize=(12.6, 5.0), constrained_layout=True)
    gs = GridSpec(1, 2, figure=fig, width_ratios=[1.22, 1.0])

    # Panel A: KMS certified energy intervals vs Modal GPU <H> across all 5 regimes at T=1.0
    ax1 = fig.add_subplot(gs[0, 0])
    kms_map = {}
    for r in p2["free_g0_T1"]:
        if r["symmetry"] == "so4":
            kms_map[("free_g0", r["N"], r["mode"])] = r
    for r in p2["isotropic_so4_ym"] + p2["anisotropic_and_myers_so3z2"]:
        if r["T"] == 1.0:
            kms_map[(r["regime"], r["N"], r["mode"])] = r
    gpu_map = {r["tag"]: r for r in val["runs_1d"]}

    regimes = [
        ("Free g=0\nSO(4)", ("free_g0", 2, "closed_deg8"), ("free_g0", 3, "closed_deg6"), "val_1d_g0_N2_T1", "val_1d_g0_N3_T1"),
        ("Pure YM\nSO(4)", ("pure_ym_so4", 2, "closed_deg8"), ("pure_ym_so4", 3, "closed_deg8"), "kms_chk_1d_pureYM_N2_T1", "kms_chk_1d_pureYM_N3_T1"),
        ("Massive YM\nSO(4)", ("massive_ym_so4", 2, "closed_deg8"), ("massive_ym_so4", 3, "closed_deg8"), "kms_chk_1d_massYM_N2_T1", "kms_chk_1d_massYM_N3_T1"),
        ("Aniso\nmu0=2, mus=1", ("aniso_heavy_time", 2, "closed_deg6"), ("aniso_heavy_time", 3, "closed_deg6"), "kms_chk_1d_aniso_N2_T1", "kms_chk_1d_aniso_N3_T1"),
        ("3+1 Myers\nalpha=2.0", ("myers_3plus1_a2.0", 2, "closed_deg6"), ("myers_3plus1_a2.0", 3, "closed_deg6"), "kms_chk_1d_myers20_N2_T1", "kms_chk_1d_myers20_N3_T1"),
    ]
    xs = np.arange(len(regimes))
    # Shift by +45 so negative Myers H_min = -39.53 renders cleanly on symlog!
    for i, (lbl, k2, k3, g2, g3) in enumerate(regimes):
        for dx, kkey, gtag, col, mk in [(-0.17, k2, g2, C["blue"], "o"), (0.17, k3, g3, C["vermilion"], "s")]:
            kr = kms_map[kkey]["bounds"]["H"]
            lo, hi = kr["min"], kr["max"]
            gv = gpu_map[gtag]["observables"]["H_virial"]["mean"]
            ax1.vlines(i + dx, lo, hi, color=col, lw=2.6, alpha=0.72)
            ax1.scatter([i + dx, i + dx], [lo, hi], color=col, marker="_", s=90, linewidths=2.2)
            ax1.scatter([i + dx], [gv], color=C["black"], marker=mk, s=44, zorder=8, edgecolors="white", linewidths=0.7)

    # Legend proxies
    ax1.plot([], [], color=C["blue"], lw=2.6, label="SU(2) Certified KMS SDP [H_min, H_max]")
    ax1.plot([], [], color=C["vermilion"], lw=2.6, label="SU(3) Certified KMS SDP [H_min, H_max]")
    ax1.scatter([], [], color=C["black"], marker="o", s=38, label="Modal GPU HMC <H> (SU(2))")
    ax1.scatter([], [], color=C["black"], marker="s", s=38, label="Modal GPU HMC <H> (SU(3))")
    ax1.axhline(0.0, color="#666666", lw=0.8, ls=":")
    ax1.set_yscale("symlog", linthresh=10.0)
    ax1.set_ylim(-60.0, 9000.0)
    ax1.set_xticks(xs)
    ax1.set_xticklabels([r[0] for r in regimes], fontsize=8.1)
    ax1.set_ylabel("Thermal Energy <H>(T=1.0) [SymLog Scale]")
    ax1.set_title("A. 4-Matrix Certified KMS Bounds vs Modal GPU HMC (36/36 Enclosed)")
    ax1.legend(loc="upper left", fontsize=7.1, ncol=1)
    ax1.grid(True, axis="y", alpha=0.22)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Pure SO(4) 4-Matrix YM temperature sweep (deg-6 vs deg-8 collapse)
    ax2 = fig.add_subplot(gs[0, 1])
    iso = p2["isotropic_so4_ym"]
    n2_p = sorted([r for r in iso if r["regime"] == "pure_ym_so4" and r["N"] == 2 and r["mode"] == "closed_deg8"], key=lambda r: r["T"])
    n3_p = sorted([r for r in iso if r["regime"] == "pure_ym_so4" and r["N"] == 3 and r["mode"] == "closed_deg8"], key=lambda r: r["T"])
    n3_d6 = [r for r in iso if r["regime"] == "pure_ym_so4" and r["N"] == 3 and r["mode"] == "closed_deg6"][0]

    Ts = np.array([r["T"] for r in n2_p])
    ax2.fill_between(Ts, [r["bounds"]["H"]["min"] for r in n2_p], [r["bounds"]["H"]["max"] for r in n2_p],
                     color=C["blue"], alpha=0.14, label="SU(2) Pure 4D YM deg-8 band")
    ax2.plot(Ts, [r["bounds"]["H"]["min"] for r in n2_p], "^-", color=C["blue"], lw=1.6, ms=5.0)
    ax2.plot(Ts, [r["bounds"]["H"]["max"] for r in n2_p], "v-", color=C["blue"], lw=1.6, ms=5.0)

    ax2.fill_between(Ts, [r["bounds"]["H"]["min"] for r in n3_p], [r["bounds"]["H"]["max"] for r in n3_p],
                     color=C["vermilion"], alpha=0.14, label="SU(3) Pure 4D YM deg-8 band")
    ax2.plot(Ts, [r["bounds"]["H"]["min"] for r in n3_p], "^--", color=C["vermilion"], lw=1.6, ms=5.0)
    ax2.plot(Ts, [r["bounds"]["H"]["max"] for r in n3_p], "v--", color=C["vermilion"], lw=1.6, ms=5.0)

    ax2.scatter([1.0], [n3_d6["bounds"]["H"]["max"]], color=C["purple"], marker="v", s=65, zorder=7,
                label=f"SU(3) deg-6 H_max = {n3_d6['bounds']['H']['max']:.0f} (15.4x looser)")
    ax2.scatter([1.0], [gpu_map["kms_chk_1d_pureYM_N2_T1"]["observables"]["H_virial"]["mean"]],
                color=C["blue"], marker="*", s=120, edgecolors="black", linewidths=0.7, zorder=9, label="GPU HMC SU(2) <H> = 9.36")
    ax2.scatter([1.0], [gpu_map["kms_chk_1d_pureYM_N3_T1"]["observables"]["H_virial"]["mean"]],
                color=C["vermilion"], marker="*", s=120, edgecolors="black", linewidths=0.7, zorder=9, label="GPU HMC SU(3) <H> = 26.02")

    ax2.annotate("15.4x collapse\n(1669 -> 108.5)", xy=(1.0, 120.0), xytext=(1.22, 650.0),
                 fontsize=7.6, color=C["purple"], fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C["purple"], lw=1.1))
    ax2.set_yscale("log")
    ax2.set_xlim(0.35, 2.15)
    ax2.set_ylim(0.45, 3200.0)
    ax2.set_xlabel("Temperature T")
    ax2.set_ylabel("Energy Bounds <H>(T) [Log Scale]")
    ax2.set_title("B. Pure 4-Matrix SO(4) Yang-Mills: deg-8 Tightening & GPU Match")
    ax2.legend(loc="lower right", fontsize=6.8)
    ax2.grid(True, which="both", alpha=0.22)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    save_all(fig, "fig2_4mat_kms_bounds_and_gpu_crosscheck")


def plot_fig3(prod: dict) -> None:
    """Figure 3: Spontaneous SO(4) restoration vs (3+1)D Myers fuzzy-sphere transition (Bosonic & Exact SUSY)
    and Lorentzian-regulated KNT causal band-diagonalization + honest sign-problem decay.
    """
    fig = plt.figure(figsize=(14.6, 4.7), constrained_layout=True)
    gs = GridSpec(1, 3, figure=fig, width_ratios=[0.95, 1.15, 1.05])
    runs0 = prod["runs_0d"]

    # Panel A: Isotropic Euclidean 4D IKKT l1/l4 vs 1/N (Bosonic vs Exact Dynamical SUSY)
    ax1 = fig.add_subplot(gs[0, 0])
    iso_bos = sorted([r for r in runs0 if r["tag"].startswith("iso_bos_")], key=lambda r: r["config"]["N"])
    iso_sus = sorted([r for r in runs0 if r["tag"].startswith("iso_susy_")], key=lambda r: r["config"]["N"])

    invN_b = np.array([1.0 / r["config"]["N"] for r in iso_bos])
    rat_b = np.array([r["observables"]["anisotropy_l1_over_l4"] for r in iso_bos])
    invN_s = np.array([1.0 / r["config"]["N"] for r in iso_sus])
    rat_s = np.array([r["observables"]["anisotropy_l1_over_l4"] for r in iso_sus])

    ax1.semilogy(invN_b, rat_b, "-o", color=C["blue"], lw=2.1, ms=5.5, label="Bosonic Pure 4D IKKT (N=4,8,12,16)")
    ax1.semilogy(invN_s, rat_s, "--s", color=C["vermilion"], lw=2.1, ms=5.5, label="Exact SUSY det M >= 0 (N=4,6,8)")
    ax1.axhline(1.0, color=C["gray"], ls=":", lw=1.2, label="Isotropic SO(4) limit (l1/l4 = 1)")
    for x, y, r in zip(invN_b, rat_b, iso_bos):
        if r["config"]["N"] == 16:
            ax1.text(x - 0.005, y * 1.25, f"N=16 ({y:.2f})", ha="center", va="bottom", fontsize=6.7, color=C["blue"])
        elif r["config"]["N"] == 12:
            ax1.text(x + 0.004, y * 0.78, f"N=12\n({y:.2f})", ha="center", va="top", fontsize=6.7, color=C["blue"])
        else:
            ax1.text(x, y * 0.72, f"N={r['config']['N']}\n({y:.2f})", ha="center", va="top", fontsize=6.7, color=C["blue"])
    for x, y, r in zip(invN_s, rat_s, iso_sus):
        ax1.text(x, y * 1.18, f"N={r['config']['N']} ({y:.1f})", ha="center", va="bottom", fontsize=6.7, color=C["vermilion"])
    ax1.set_xlim(0.0, 0.29)
    ax1.set_ylim(0.75, 190.0)
    ax1.set_xlabel("Inverse Matrix Size 1 / N")
    ax1.set_ylabel("Extent Anisotropy Ratio <l_1> / <l_4> [Log Scale]")
    ax1.set_title("A. Isotropic 4D IKKT: SO(4) Restoration & SUSY Inflation")
    ax1.legend(loc="lower right", fontsize=6.9)
    ax1.grid(True, which="both", alpha=0.22)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: (3+1)D Myers fuzzy-sphere transition: spatial vs temporal extent & SUSY lower threshold
    ax2 = fig.add_subplot(gs[0, 1])
    def _sweep(prefix: str):
        rows = [r for r in runs0 if r["tag"].startswith(prefix)]
        rows.sort(key=lambda r: float(r["tag"].split("_at")[1]))
        ats = np.array([float(r["tag"].split("_at")[1]) for r in rows])
        l1 = np.array([r["observables"]["eigs3_desc"][0]["mean"] for r in rows])
        l3 = np.array([r["observables"]["eigs3_desc"][2]["mean"] for r in rows])
        t00 = np.array([r["observables"]["T00"]["mean"] for r in rows])
        return ats, l1, l3, t00

    at_b8, l1_b8, l3_b8, t0_b8 = _sweep("myers_bos_N8_")
    at_b12, l1_b12, l3_b12, t0_b12 = _sweep("myers_bos_N12_")
    at_s6, l1_s6, l3_s6, t0_s6 = _sweep("myers_susy_N6_")
    at_s8, l1_s8, l3_s8, t0_s8 = _sweep("myers_susy_N8_")

    ax2.semilogy(at_b8, l1_b8, "-o", color=C["blue"], lw=2.0, ms=4.6, label="Bosonic N=8 spatial l_1")
    ax2.semilogy(at_b8, l3_b8, ":o", color=C["sky"], lw=1.4, ms=3.5, label="Bosonic N=8 spatial l_3")
    ax2.semilogy(at_b8, t0_b8, "--^", color=C["blue"], lw=1.5, ms=4.2, label="Bosonic N=8 temporal T_00")
    ax2.semilogy(at_s8, l1_s8, "-s", color=C["vermilion"], lw=2.1, ms=5.0, label="Exact SUSY N=8 spatial l_1")
    ax2.semilogy(at_s8, t0_s8, "--v", color=C["vermilion"], lw=1.5, ms=4.2, label="Exact SUSY N=8 temporal T_00")
    ax2.semilogy(at_b12, l1_b12, "-D", color=C["green"], lw=1.5, ms=3.8, alpha=0.85, label="Bosonic N=12 spatial l_1")
    ax2.annotate("SUSY nucleates earlier\n(at=1.4: -M3/N^2 10.3x higher)", xy=(1.4, 3.68), xytext=(0.12, 12.0),
                 fontsize=7.1, color=C["vermilion"], fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C["vermilion"], lw=1.0))
    ax2.annotate("3+1 split > 1000:1\n(l_1~l_2~l_3 >> T_00)", xy=(3.6, 19.6), xytext=(2.05, 0.08),
                 fontsize=7.1, color=C["blue"], fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C["blue"], lw=1.0))
    ax2.set_ylim(0.01, 60.0)
    ax2.set_xlabel("Scaled Spatial Myers Flux alpha * sqrt(N)")
    ax2.set_ylabel("Extent Eigenvalues (Spatial l_i vs Temporal T_00) [Log]")
    ax2.set_title("B. (3+1)D Fuzzy-Sphere Nucleation: Bosonic vs Exact SUSY")
    ax2.legend(loc="lower left", fontsize=6.4, ncol=2)
    ax2.grid(True, which="both", alpha=0.22)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Panel C: Lorentzian-regulated KNT causal band-diagonalization + honest phase-factor inset
    ax3 = fig.add_subplot(gs[0, 2])
    knt_c1 = sorted([r for r in runs0 if r["tag"].startswith("knt_lor_") and r["tag"].endswith("c0_1.00")], key=lambda r: r["config"]["N"])
    knt_c025 = sorted([r for r in runs0 if r["tag"].startswith("knt_lor_") and r["tag"].endswith("c0_0.25")], key=lambda r: r["config"]["N"])
    cols_N = {4: C["sky"], 8: C["blue"], 12: C["green"], 16: C["vermilion"]}
    mks_N = {4: "o", 8: "s", 12: "^", 16: "D"}

    for r in knt_c1:
        N = r["config"]["N"]
        prof = np.array(r["knt_causal_profile"]["band_profile_by_offset"])
        prof_norm = prof / prof[0]
        frac_sep = np.arange(N) / float(N - 1)
        ax3.semilogy(frac_sep, prof_norm, "-", marker=mks_N[N], color=cols_N[N], lw=1.9, ms=4.2,
                     label=f"KNT c0=1.0, N={N} (edge={prof_norm[-1]:.3f})")
    r16_w = [r for r in knt_c025 if r["config"]["N"] == 16][0]
    p16w = np.array(r16_w["knt_causal_profile"]["band_profile_by_offset"])
    ax3.semilogy(np.arange(16) / 15.0, p16w / p16w[0], "--D", color=C["gray"], lw=1.4, ms=3.5,
                 label=f"Weak c0=0.25, N=16 (edge={p16w[-1]/p16w[0]:.3f})")

    ax3.set_ylim(0.02, 4.8)
    ax3.set_xlabel("Normalized Time-Slice Separation |a - b| / (N - 1)")
    ax3.set_ylabel("Normalized Matrix Profile <|X_i(a,b)|^2> / <|X_i(a,a)|^2>")
    ax3.set_title("C. KNT Causal Band-Diagonal Locality & Sign Problem")
    ax3.legend(loc="lower left", fontsize=6.6)
    ax3.grid(True, which="both", alpha=0.22)
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)

    # Honest sign-problem inset cleanly in upper right headroom (above y=1 curves!)
    ax_in = ax3.inset_axes([0.52, 0.62, 0.45, 0.34], facecolor="white")
    ax_in.patch.set_alpha(0.95)
    Ns_k = [r["config"]["N"] for r in knt_c1]
    ph_abs = [r["lorentzian_phase_diag"]["abs_avg_phase"] for r in knt_c1]
    ph_se = [r["lorentzian_phase_diag"]["re_exp_iSL"]["se"] for r in knt_c1]
    ax_in.errorbar(Ns_k, ph_abs, yerr=ph_se, fmt="-o", color=C["purple"], lw=1.5, ms=4.0, capsize=2.5)
    ax_in.axhline(0.004, color=C["gray"], ls=":", lw=1.0)
    ax_in.set_title("|<exp(i S_L)>| Sign Problem", fontsize=7.2, pad=2.0)
    ax_in.set_xlabel("N", fontsize=7.0, labelpad=1.0)
    ax_in.set_xticks(Ns_k)
    ax_in.set_ylim(-0.002, 0.030)
    ax_in.tick_params(labelsize=6.6)
    ax_in.text(10.0, 0.017, "Noise floor\nfor N >= 8", fontsize=6.4, color=C["purple"], fontweight="bold")
    ax_in.grid(True, alpha=0.22)
    ax_in.spines["top"].set_visible(False)
    ax_in.spines["right"].set_visible(False)

    save_all(fig, "fig3_ikkt4d_symmetry_breaking_bosonic_susy_knt")


def plot_fig4(prod: dict) -> None:
    """Figure 4: Spin-2 graviton-like quadrupole vs spin-0/1 effective mass-gap ratios
    in 0D Mini-IKKT (Bosonic & Exact SUSY) and real (0+1)D Euclidean-time spectral correlators.
    """
    fig = plt.figure(figsize=(13.2, 5.0), constrained_layout=True)
    gs = GridSpec(1, 2, figure=fig, width_ratios=[1.08, 1.0])
    runs0 = prod["runs_0d"]
    runs1 = prod["runs_1d"]

    # Panel A: 0D Mini-IKKT effective mass ratio m2/m0 (using within-chain single-sector variance!) across Myers sweep
    ax1 = fig.add_subplot(gs[0, 0])

    def _m20_within(prefix: str):
        rows = [r for r in runs0 if r["tag"].startswith(prefix)]
        rows.sort(key=lambda r: float(r["tag"].split("_at")[1]))
        ats, m20, m21 = [], [], []
        for r in rows:
            sp = r["spin_susceptibilities"]
            c0w = sp["chi0_raw"]["within_chain_mean"] / sp["chi0_gauss_ref"]
            c1w = sp["chi1_raw"]["within_chain_mean"] / sp["chi1_gauss_ref"]
            c2w = sp["chi2_raw"]["within_chain_mean"] / sp["chi2_gauss_ref"]
            ats.append(float(r["tag"].split("_at")[1]))
            m20.append(math.sqrt(max(c0w, 1e-12) / max(c2w, 1e-12)))
            m21.append(math.sqrt(max(c1w, 1e-12) / max(c2w, 1e-12)))
        return np.array(ats), np.array(m20), np.array(m21)

    for pref, lbl, col, mk, ls in [
        ("myers_bos_N4_", "Bosonic N=4 (m2/m0)", C["sky"], "o", "-"),
        ("myers_bos_N8_", "Bosonic N=8 (m2/m0)", C["blue"], "s", "-"),
        ("myers_susy_N4_", "Exact SUSY N=4 (m2/m0)", C["orange"], "^", "--"),
        ("myers_susy_N6_", "Exact SUSY N=6 (m2/m0)", C["vermilion"], "D", "--"),
        ("myers_susy_N8_", "Exact SUSY N=8 (m2/m0)", C["purple"], "v", "-."),
    ]:
        ats, m20, _ = _m20_within(pref)
        # Keep clean single-sector points (note N=8 at=1.8 sits right on the first-order phase coexistence ridge)
        ax1.plot(ats, m20, ls=ls, marker=mk, color=col, lw=1.9, ms=5.0, label=lbl)

    # Also mark pure isotropic bosonic N=12, 16 at at=0
    iso16 = [r for r in runs0 if r["tag"] == "iso_bos_N16"][0]
    ax1.scatter([0.0], [iso16["spin_susceptibilities"]["m2_over_m0_eff"]], color=C["black"], marker="*", s=110, zorder=9,
                label=f"Pure YM N=16: m2/m0 = {iso16['spin_susceptibilities']['m2_over_m0_eff']:.3f}")

    ax1.axhline(1.0, color=C["gray"], ls=":", lw=1.2, label="Free Gaussian reference (m2/m0 = 1.0)")
    ax1.axhspan(0.55, 1.0, color=C["green"], alpha=0.07)
    ax1.text(2.15, 0.70, "Spin-2 softer than Spin-0\n(m2/m0 < 1 in YM phase)", fontsize=7.4, color=C["green"], fontweight="bold")
    # Find exact N=8 at=1.8 value so it sits unclipped inside the plot!
    at_b8_arr, m20_b8_arr, _ = _m20_within("myers_bos_N8_")
    idx_ridge = int(np.argmin(np.abs(at_b8_arr - 1.8)))
    y_ridge = float(m20_b8_arr[idx_ridge])
    ax1.annotate(f"1st-order coexistence\nspike (N=8: {y_ridge:.2f})", xy=(1.8, y_ridge), xytext=(0.45, y_ridge - 0.15),
                 fontsize=7.2, color=C["blue"], fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C["blue"], lw=1.0))
    ax1.set_xlim(-0.15, 3.78)
    ax1.set_ylim(0.55, max(2.2, y_ridge + 0.35))
    ax1.set_xlabel("Scaled Spatial Myers Flux alpha * sqrt(N)")
    ax1.set_ylabel("Effective Mass Ratio m_2 / m_0 = sqrt(chi_0_norm / chi_2_norm)")
    ax1.set_title("A. 0D Mini-IKKT Spin-2 / Spin-0 Ratio (Within-Chain Single Sector)")
    ax1.legend(loc="upper right", fontsize=6.7, ncol=1)
    ax1.grid(True, alpha=0.22)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Real (0+1)D Euclidean-Time Spectral Mass Gaps m0, m1, m2 at N=4 and N=8 (T=0.5)
    ax2 = fig.add_subplot(gs[0, 1])
    n4_1d = sorted([r for r in runs1 if r["config"]["N"] == 4], key=lambda r: r["config"]["alpha"])
    n8_1d = sorted([r for r in runs1 if r["config"]["N"] == 8], key=lambda r: r["config"]["alpha"])

    for rows, N_lbl, ls, alpha_ln in [(n4_1d, "N=4", "-", 1.0), (n8_1d, "N=8", "--", 0.92)]:
        als = np.array([r["config"]["alpha"] for r in rows])
        m0 = np.array([r["correlators_and_gaps"]["J0_scalar"]["m_gap"] for r in rows])
        e0 = np.array([r["correlators_and_gaps"]["J0_scalar"]["m_gap_se"] for r in rows])
        m1 = np.array([r["correlators_and_gaps"]["J1_shift"]["m_gap"] for r in rows])
        e1 = np.array([r["correlators_and_gaps"]["J1_shift"]["m_gap_se"] for r in rows])
        m2 = np.array([r["correlators_and_gaps"]["J2_quadrupole"]["m_gap"] for r in rows])
        e2 = np.array([r["correlators_and_gaps"]["J2_quadrupole"]["m_gap_se"] for r in rows])
        ax2.errorbar(als, m0, yerr=e0, fmt=f"{ls}o", color=C["vermilion"], lw=1.9, ms=5.0, capsize=3.0, alpha=alpha_ln,
                     label=f"{N_lbl}: J=0 Scalar m_0")
        ax2.errorbar(als, m1, yerr=e1, fmt=f"{ls}s", color=C["orange"], lw=1.7, ms=4.6, capsize=3.0, alpha=alpha_ln,
                     label=f"{N_lbl}: J=1 Shift m_1")
        ax2.errorbar(als, m2, yerr=e2, fmt=f"{ls}^", color=C["blue"], lw=2.1, ms=5.4, capsize=3.0, alpha=alpha_ln,
                     label=f"{N_lbl}: J=2 Quadrupole m_2")

    ax2.annotate("YM phase (a=0): m_2 < m_1 < m_0\n(N=4: 4.17 vs 5.14; N=8: 5.22 vs 6.34)\nLightest mode, yet strictly gapped",
                 xy=(0.0, 4.17), xytext=(0.14, 3.12), fontsize=7.0, color=C["blue"], fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C["blue"], lw=1.0))
    ax2.annotate("Fuzzy sphere softens J=0\n(N=4 m_0: 5.14 -> 3.55),\nJ=2 stays gapped (~3.99)",
                 xy=(1.8, 3.55), xytext=(0.98, 6.28), fontsize=7.0, color=C["vermilion"], fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C["vermilion"], lw=1.0))
    ax2.set_xlim(-0.12, 1.98)
    ax2.set_ylim(2.05, 7.15)
    ax2.set_xlabel("Spatial Myers Coupling alpha (mu_0 = mu_s = 1, g = 1, T = 0.5)")
    ax2.set_ylabel("Spectral Mass Gap m_J (from Pedestal-Free dC Correlator)")
    ax2.set_title("B. (0+1)D Real Spectral Gaps: J=2 Lightest at a=0, Remains Gapped")
    ax2.legend(loc="lower left", fontsize=6.7, ncol=2)
    ax2.grid(True, alpha=0.22)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    save_all(fig, "fig4_spin2_graviton_gap_and_susceptibility")


def main() -> None:
    p1 = json.loads((OUT_DIR / "results_part1_susy_interblock.json").read_text())
    p2 = json.loads((OUT_DIR / "results_part2_4mat_kms.json").read_text())
    val = json.loads((OUT_DIR / "results_part3_modal_validation.json").read_text())
    prod = json.loads((OUT_DIR / "results_part3_modal_production.json").read_text())
    plot_fig1(p1)
    plot_fig2(p2, val)
    plot_fig3(prod)
    plot_fig4(prod)
    print(f"Generated 4 figures (PNG/PDF/SVG) in {FIG_DIR}")


if __name__ == "__main__":
    main()
