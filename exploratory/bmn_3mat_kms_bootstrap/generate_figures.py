"""Generate publication-quality 300-dpi Arial-only PNG, PDF, and SVG figures
for 3-matrix SU(2)/SU(3) Yang-Mills / BMN thermal KMS bootstrap & SU(2) ED.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np

OUT_DIR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front2-3mat-bmn-kms-2026-11-30")
FIG_DIR = OUT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
KMS_JSON = OUT_DIR / "results_3mat_bmn_kms.json"
ED_JSON = OUT_DIR / "results_su2_3mat_ed.json"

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
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 7.6,
    "legend.frameon": True,
    "legend.framealpha": 0.96,
    "legend.edgecolor": "#CCCCCC",
})

COLORS = {
    "exact": "#111111",
    "ungauged": "#D55E00",
    "o_howe": "#009E73",
    "o_deg2": "#CC79A7",
    "deg6": "#56B4E9",
    "deg8": "#0072B2",
    "n3": "#E69F00",
    "n2": "#0072B2",
    "bmn": "#D55E00",
    "gray": "#777777",
}


def save_all(fig: plt.Figure, stem: str) -> None:
    for ext in ("png", "pdf", "svg"):
        out = FIG_DIR / f"{stem}.{ext}"
        kw = {"dpi": 300} if ext == "png" else {}
        fig.savefig(out, bbox_inches="tight", **kw)
    plt.close(fig)


def plot_fig1(kms: dict, ed: dict) -> None:
    """Figure 1: Free g=0 coset closure & Pure 3-matrix Yang-Mills (mu=0, g=1)."""
    fig = plt.figure(figsize=(11.8, 5.1), constrained_layout=True)
    gs = GridSpec(1, 2, figure=fig, width_ratios=[1.05, 1.15])

    # Panel A: g=0 coset & adjoint closure at T=1.0 for N=2 and N=3
    ax1 = fig.add_subplot(gs[0, 0])
    abl = kms["g0_ablation_T1"]
    variants = ["ungauged", "o_howe", "o_deg2", "closed_deg6", "closed_deg8"]
    vlabels = ["Ungauged\n(Adjoint)", "O(3D) Howe\n(Invalid C2=0)", "O(3D) deg-2\n(Coset Blowup)", "Closed\ndeg-6", "Closed\ndeg-8"]
    vcols = [COLORS["ungauged"], COLORS["o_howe"], COLORS["o_deg2"], COLORS["deg6"], COLORS["deg8"]]

    x_base = np.arange(len(variants))
    width = 0.34
    for N_key, offset, hatch in [("2", -0.18, ""), ("3", 0.18, "//")]:
        ex = abl[N_key]["E_exact_T1"]
        for vi, (var, col) in enumerate(zip(variants, vcols)):
            d = abl[N_key]["variants"][var]
            lo = max(d["min"], 0.12)
            hi = d["max"]
            xp = x_base[vi] + offset
            if abs(hi - lo) < 0.05 * ex:
                ax1.plot([xp - 0.13, xp + 0.13], [hi, hi], color=col, lw=2.6)
                ax1.scatter([xp], [hi], color=col, s=36, zorder=5)
            else:
                ax1.bar(
                    xp, hi - lo, bottom=lo, width=width,
                    color=col, alpha=0.25 if N_key == "2" else 0.15,
                    edgecolor=col, linewidth=1.4, hatch=hatch,
                )
                ax1.plot([xp - 0.15, xp + 0.15], [lo, lo], color=col, lw=2.0)
                ax1.plot([xp - 0.15, xp + 0.15], [hi, hi], color=col, lw=2.0)
            if var == "o_howe" and N_key == "3":
                ax1.annotate("Undercuts!\n(15.76 < 16.52)", xy=(xp, hi), xytext=(xp - 0.42, 34.0),
                             fontsize=7.3, color=COLORS["o_howe"], fontweight="bold",
                             arrowprops=dict(arrowstyle="->", color=COLORS["o_howe"], lw=1.0))
            if var == "o_deg2":
                ax1.text(xp, hi * 1.15, f"{hi:.0f}", ha="center", va="bottom", fontsize=7.4, color=col, fontweight="bold")
            if var == "closed_deg8" and N_key == "3":
                ax1.text(xp, hi * 1.13, f"{hi:.1f}", ha="center", va="bottom", fontsize=7.4, color=col, fontweight="bold")
            if var == "closed_deg8" and N_key == "2":
                ax1.text(xp, lo * 0.80, f"[{lo:.1f}, {hi:.1f}]", ha="center", va="top", fontsize=6.8, color=col, fontweight="bold")

    ax1.axhline(abl["2"]["E_exact_T1"], color="#004488", ls="--", lw=1.3, label=f"Exact SU(2) g=0 (E={abl['2']['E_exact_T1']:.3f})")
    ax1.axhline(abl["3"]["E_exact_T1"], color="#994400", ls=":", lw=1.5, label=f"Exact SU(3) g=0 (E={abl['3']['E_exact_T1']:.3f})")
    ax1.text(0.02, 0.03, "Solid bars: SU(2)   |   Hatched bars: SU(3)", transform=ax1.transAxes,
             fontsize=7.3, color="#444444", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#DDDDDD", alpha=0.9))
    ax1.set_yscale("log")
    ax1.set_ylim(0.12, 3500.0)
    ax1.set_xticks(x_base)
    ax1.set_xticklabels(vlabels, fontsize=8.0)
    ax1.set_ylabel("Energy Bounds E(T=1.0) [Log Scale]")
    ax1.set_title("A. Free 3-Matrix SU(2) & SU(3) Coset / Adjoint Obstructions (T=1.0)")
    ax1.legend(loc="upper right", fontsize=7.5)
    ax1.grid(True, axis="y", alpha=0.22, which="both")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Pure 3-matrix Yang-Mills (mu=0, g=1) ED vs SU(2)/SU(3) KMS bounds
    ax2 = fig.add_subplot(gs[0, 1])
    ed_rows = ed["pure_ym_mu0_g1"]["thermal_Ncut32"]["rows"]
    Ts_ed = np.array([r["T"] for r in ed_rows])
    Es_ed = np.array([r["E"] for r in ed_rows])
    CV_ed = np.array([r["C_V"] for r in ed_rows])

    ax2.plot(Ts_ed, Es_ed, "-o", color=COLORS["exact"], lw=2.2, ms=5.0, label="SU(2) ED <H>(T) (99,124 states)", zorder=6)
    ax2.plot(Ts_ed, 4.5 * Ts_ed, "--", color=COLORS["gray"], lw=1.2, label="SU(2) Classical Equipartition (4.5 T)")

    n2_deg8 = kms["pure_ym_mu0_g1_kms"]["N2"]["closed_deg8"]["rows"]
    Ts_k2 = np.array([r["T"] for r in n2_deg8])
    H_min_2 = np.array([r["H"]["min"] for r in n2_deg8])
    H_max_2 = np.array([r["H"]["max"] for r in n2_deg8])
    ax2.fill_between(Ts_k2, H_min_2, H_max_2, color=COLORS["n2"], alpha=0.14, label="SU(2) KMS closed_deg8 band")
    ax2.plot(Ts_k2, H_min_2, "^-", color=COLORS["n2"], lw=1.3, ms=5.0, label="SU(2) KMS H_min (> 0.47)")
    ax2.plot(Ts_k2, H_max_2, "v-", color=COLORS["n2"], lw=1.3, ms=5.0)

    r3_6 = kms["pure_ym_mu0_g1_kms"]["N3"]["closed_deg6"]["rows"][0]
    r3_8 = kms["pure_ym_mu0_g1_kms"]["N3"]["closed_deg8"]["rows"][0]
    ax2.scatter([1.05], [r3_6["H"]["max"]], color=COLORS["deg6"], marker="v", s=55, zorder=7, label=f"SU(3) deg-6 H_max ({r3_6['H']['max']:.0f})")
    ax2.plot([1.05, 1.05], [r3_8["H"]["min"], r3_8["H"]["max"]], color=COLORS["n3"], lw=2.8, zorder=7)
    ax2.scatter([1.05, 1.05], [r3_8["H"]["min"], r3_8["H"]["max"]], color=COLORS["n3"], marker="s", s=34, zorder=8,
                label=f"SU(3) deg-8 T=1.0 [{r3_8['H']['min']:.2f}, {r3_8['H']['max']:.1f}]")

    ax2.set_yscale("log")
    ax2.set_xlim(0.15, 2.15)
    ax2.set_ylim(0.3, 4500.0)
    ax2.set_xlabel("Temperature T")
    ax2.set_ylabel("Thermal Energy <H>(T) [Log Scale]")
    ax2.set_title("B. Pure 3-Matrix Yang-Mills (mu=0, g=1): ED & KMS Bounds")
    ax2.legend(loc="upper right", fontsize=7.0, ncol=1)
    ax2.grid(True, axis="both", alpha=0.22, which="both")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Clean non-overlapping inset in upper-left space (y ~ 20..1000 is clear for T < 1.0)
    ax_in = ax2.inset_axes([0.11, 0.56, 0.36, 0.33], facecolor="white")
    ax_in.patch.set_alpha(0.94)
    ax_in.plot(Ts_ed, CV_ed, "-s", color=COLORS["bmn"], lw=1.6, ms=3.5, label="C_V(T)")
    ax_in.axhline(4.5, color=COLORS["gray"], ls=":", lw=1.0, label="4.5")
    ax_in.set_title("SU(2) ED Specific Heat C_V(T)", fontsize=7.4, pad=2.5)
    ax_in.set_xlabel("T", fontsize=7.2, labelpad=1.5)
    ax_in.set_ylim(0.0, 5.2)
    ax_in.set_xlim(0.15, 2.10)
    ax_in.tick_params(labelsize=6.8)
    ax_in.grid(True, alpha=0.22)
    ax_in.spines["top"].set_visible(False)
    ax_in.spines["right"].set_visible(False)

    save_all(fig, "fig1_coset_closure_and_pure_ym")


def plot_fig2(kms: dict, ed: dict) -> None:
    """Figure 2: BMN fuzzy-sphere nucleation, melting, finite-N separation, and KMS bounds."""
    fig = plt.figure(figsize=(14.2, 4.7), constrained_layout=True)
    gs = GridSpec(1, 3, figure=fig, width_ratios=[1.0, 1.0, 1.12])

    # Panel A: SU(2) ED nucleation & melting curves across T and alpha
    ax1 = fig.add_subplot(gs[0, 0])
    bmn_ed = ed["bmn_mu1_g1_sweep"]
    alphas_plot = [("0.0", "#7F7F7F", ":"), ("1.0", "#56B4E9", "--"), ("1.5", "#009E73", "-."), ("1.75", "#E69F00", "-"), ("2.0", "#D55E00", "-")]
    for al_s, col, ls in alphas_plot:
        rows = bmn_ed[al_s]["rows"]
        Ts = [r["T"] for r in rows]
        M3s = [-r["M3"] for r in rows]
        ax1.plot(Ts, M3s, ls=ls, marker="o", ms=3.6, lw=1.8, color=col, label=f"alpha = {al_s}")
    ax1.set_xlabel("Temperature T")
    ax1.set_ylabel("Myers Flux Order Parameter -<M3>(T)")
    ax1.set_title("A. SU(2) ED Fuzzy-Sphere Nucleation & Melting")
    ax1.legend(loc="center right", fontsize=7.5)
    ax1.grid(True, alpha=0.22)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Finite-N M_3^4 <= kappa_N Y_4^3 separation (N=2 vs N=3 vs N=inf)
    ax2 = fig.add_subplot(gs[0, 1])
    y4_grid = np.linspace(1.0, 220.0, 300)
    m3_max_n2 = ((3.0 / 16.0) * (y4_grid ** 3)) ** 0.25
    m3_max_n3 = ((3.0 / 4.0) * (y4_grid ** 3)) ** 0.25
    ax2.plot(y4_grid, m3_max_n2, "-", color=COLORS["n2"], lw=2.0, label="N=2 sharp bound (kappa_2 = 3/16)")
    ax2.plot(y4_grid, m3_max_n3, "--", color=COLORS["n3"], lw=2.0, label="N=3 sharp bound (kappa_3 = 3/4 = 4*kappa_2)")
    ax2.fill_between(y4_grid, m3_max_n2, m3_max_n3, color=COLORS["n3"], alpha=0.14, label="SU(3)-only region (forbidden for SU(2))")

    for al_s, mk, col in [("1.5", "o", "#009E73"), ("1.75", "s", "#E69F00"), ("2.0", "D", "#D55E00")]:
        rows = bmn_ed[al_s]["rows"]
        ax2.plot([r["Y4"] for r in rows], [-r["M3"] for r in rows], marker=mk, ms=4.0, lw=1.0, color=col, label=f"SU(2) ED (alpha={al_s})")
    ax2.scatter([12.0], [6.0], color="#B22222", marker="*", s=110, zorder=8, label="SU(3) Spin-1 S^2_{N=3} (Y4=12, |M3|=6)")
    ax2.scatter([12.0], [(3.0 / 16.0 * (12.0 ** 3)) ** 0.25], color=COLORS["n2"], marker="*", s=85, zorder=8)
    ax2.set_xlabel("Yang-Mills Commutator Squared <Y4>")
    ax2.set_ylabel("Myers Flux Magnitude |<M3>|")
    ax2.set_title("B. Finite-N Myers-YM Separation (N=2 vs N=3)")
    ax2.legend(loc="upper left", fontsize=6.8)
    ax2.set_xlim(0.0, 185.0)
    ax2.set_ylim(0.0, 48.0)
    ax2.grid(True, alpha=0.22)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Panel C: Certified KMS closed_deg8 bounds vs SU(2) ED across T at alpha=1.5 & 2.0
    ax3 = fig.add_subplot(gs[0, 2])
    bmn_k = kms["bmn_mu1_g1_kms"]
    for al_key, al_str, dx, col in [("alpha_1.5", "1.5", -0.05, COLORS["n2"]), ("alpha_2.0", "2.0", 0.05, COLORS["bmn"])]:
        rows2 = bmn_k[al_key]["N2_closed_deg8"]["rows"]
        rows3 = bmn_k[al_key]["N3_closed_deg8"]["rows"]
        Ts_2 = np.array([r["T"] for r in rows2]) + dx
        hmin2 = [r["H"]["min"] for r in rows2]
        hmax2 = [r["H"]["max"] for r in rows2]
        hmin3 = [r["H"]["min"] for r in rows3]
        hmax3 = [r["H"]["max"] for r in rows3]
        ax3.vlines(Ts_2 - 0.02, hmin2, hmax2, color=col, lw=2.3, alpha=0.88, label=f"SU(2) KMS deg-8 (a={al_str})")
        ax3.scatter(Ts_2 - 0.02, hmin2, color=col, marker="^", s=34)
        ax3.scatter(Ts_2 - 0.02, hmax2, color=col, marker="v", s=34)

        ax3.vlines(Ts_2 + 0.02, hmin3, hmax3, color=col, lw=1.6, ls="--", alpha=0.68, label=f"SU(3) KMS deg-8 (a={al_str})")
        ax3.scatter(Ts_2 + 0.02, hmin3, color=col, marker="^", s=26, facecolors="none")
        ax3.scatter(Ts_2 + 0.02, hmax3, color=col, marker="v", s=26, facecolors="none")

        ed_rows = bmn_ed[al_str]["rows"]
        ax3.plot([r["T"] for r in ed_rows], [r["E"] for r in ed_rows], "-o", color=col, lw=1.5, ms=4.2, label=f"SU(2) ED <H> (a={al_str})")

    ax3.axhline(0.0, color="#444444", lw=0.8, ls=":")
    ax3.text(1.06, -44.0, "SU(3) H_min = -43.5", fontsize=7.0, color=COLORS["bmn"], va="top", ha="center", fontweight="bold")
    ax3.text(1.00, -11.0, "SU(2) H_min = -9.4", fontsize=7.0, color=COLORS["bmn"], va="top", ha="right")
    ax3.set_xlim(0.05, 2.22)
    ax3.set_ylim(-64.0, 355.0)
    ax3.set_xlabel("Temperature T")
    ax3.set_ylabel("Energy Bounds <H>(T)")
    ax3.set_title("C. Certified BMN KMS Bounds vs SU(2) ED (deg-8)")
    ax3.legend(loc="upper center", fontsize=6.5, ncol=2)
    ax3.grid(True, alpha=0.22)
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)

    save_all(fig, "fig2_bmn_fuzzy_nucleation_melting")


def plot_fig3(kms: dict) -> None:
    """Figure 3: Emergent SU(3) 2x2+1x1 Born-Oppenheimer W-boson Veff(r, T)."""
    bo = kms["su3_2x2_plus_1x1_born_oppenheimer"]
    ym_rows = bo["ym_core_rows"]
    bmn_rows = bo["bmn_fuzzy_core_rows"]
    rs = np.array([r["r"] for r in ym_rows])

    fig = plt.figure(figsize=(11.4, 4.7), constrained_layout=True)
    gs = GridSpec(1, 2, figure=fig)

    # Panel A: Linear confining W-boson energy E_W(r) vs bare 4 g r
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.plot(rs, 4.0 * rs, "--", color=COLORS["gray"], lw=1.4, label="Asymptotic Bosonic Confinement 4 g r")
    ax1.plot(rs, [r["E_W_zpe"] for r in ym_rows], "-o", color=COLORS["n2"], lw=2.0, ms=4.5, label="Pure YM Core E_W(r, T=0)")
    ax1.plot(rs, [r["E_W_thermal"] for r in ym_rows], "-s", color=COLORS["deg6"], lw=1.7, ms=4.2, label="Pure YM Core E_W(r, T=1.0)")
    ax1.plot(rs, [r["E_W_zpe"] for r in bmn_rows], "-^", color=COLORS["bmn"], lw=1.8, ms=4.5, label="BMN Fuzzy Core E_W(r, T=0)")
    ax1.set_xlabel("Block Separation r = |x_3 - x_{12}|")
    ax1.set_ylabel("Transverse W-Boson Energy E_W(r)")
    ax1.set_title("A. SU(3) 2x2 + 1x1 Bosonic W-Boson Confinement")
    ax1.legend(loc="upper left", fontsize=7.6)
    ax1.grid(True, alpha=0.22)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Residual quantum & thermal interaction dV(r) = V_W(r) - 4 g r
    ax2 = fig.add_subplot(gs[0, 1])
    # Restrict dF_thermal and BMN dV_zpe to r >= 2.0 / 1.5 outside the soft-mode core boundary so no vertical clipping occurs
    ym_ge15 = [r for r in ym_rows if r["r"] >= 1.5]
    bmn_ge15 = [r for r in bmn_rows if r["r"] >= 1.5]
    ym_df = [r for r in ym_rows if r["r"] >= 2.0]
    rs_15 = np.array([r["r"] for r in ym_ge15])

    ax2.plot(rs_15, [r["dV_zpe"] for r in ym_ge15], "-o", color=COLORS["n2"], lw=2.0, ms=4.5, label="Pure YM Delta V_ZPE(r) = E_W - 4r")
    ax2.plot(rs_15, [bo["asymp_c1_ym"] / r for r in rs_15], ":", color=COLORS["n2"], lw=1.4, label=f"1/r Asymptote (<R2>/3r = {bo['asymp_c1_ym']:.3f}/r)")
    ax2.plot([r["r"] for r in bmn_ge15], [r["dV_zpe"] for r in bmn_ge15], "-^", color=COLORS["bmn"], lw=1.8, ms=4.5, label="BMN Core Delta V_ZPE(r) (r >= 1.5)")
    ax2.plot([r["r"] for r in ym_df], [r["dF_thermal"] for r in ym_df], "-s", color=COLORS["o_howe"], lw=2.0, ms=4.5, label="Thermal Free Energy Delta F_W(r, T=1.0) (r >= 2.0)")
    ax2.axhline(0.0, color="#333333", lw=0.9, ls="--")
    ax2.set_xlim(1.3, 10.2)
    ax2.set_ylim(-1.95, 3.25)
    ax2.annotate("T=1.0 entropic attraction\n(dF = -1.50 at r=2.0)", xy=(2.0, -1.50), xytext=(3.15, -1.45),
                 fontsize=7.5, color=COLORS["o_howe"], fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=COLORS["o_howe"], lw=1.1))
    ax2.annotate("Paramagnetic Zeeman dip\n([X1, X2] softening)", xy=(3.0, 0.278), xytext=(3.75, 0.88),
                 fontsize=7.3, color=COLORS["bmn"],
                 arrowprops=dict(arrowstyle="->", color=COLORS["bmn"], lw=1.0))
    ax2.set_xlabel("Block Separation r = |x_3 - x_{12}|")
    ax2.set_ylabel("Residual Potential Delta V(r) = V_W(r) - 4 g r")
    ax2.set_title("B. Residual 1-Loop Repulsion vs Short-Range Thermal Attraction")
    ax2.legend(loc="upper right", fontsize=7.2)
    ax2.grid(True, alpha=0.22)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    save_all(fig, "fig3_su3_interblock_veff")


def main() -> None:
    kms = json.loads(KMS_JSON.read_text())
    ed = json.loads(ED_JSON.read_text())
    plot_fig1(kms, ed)
    plot_fig2(kms, ed)
    plot_fig3(kms)
    print(f"Generated 3 figures (PNG/PDF/SVG) in {FIG_DIR}")


if __name__ == "__main__":
    main()
