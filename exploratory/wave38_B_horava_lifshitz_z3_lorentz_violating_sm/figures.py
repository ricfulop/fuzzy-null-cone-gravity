"""Publication-quality 300-dpi Arial-only Okabe-Ito figures for Wave 38 Track W38-B."""
from __future__ import annotations

import json
import math
from pathlib import Path
import subprocess
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from strict_json import sha256_file, write_strict_json

TRACK_DIR = Path(__file__).resolve().parent
RESULTS_DIR = TRACK_DIR / "results"
FIGURES_DIR = TRACK_DIR / "figures"

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_VERMILION = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_SKY = "#56B4E9"
OI_PURPLE = "#CC79A7"
OI_BLACK = "#1A1A1A"
OI_GREY = "#7F7F7F"


def _configure_arial_style() -> None:
    """Enforce Arial-only TrueType embedding (pdf.fonttype=42) with zero fallback fonts."""
    matplotlib.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.sf": "Arial",
            "mathtext.default": "regular",
            "axes.unicode_minus": False,
            "axes.labelsize": 9.5,
            "axes.linewidth": 0.9,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 7.6,
            "legend.frameon": True,
            "legend.framealpha": 0.94,
            "legend.edgecolor": "#CCCCCC",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.dpi": 300,
        }
    )


def audit_pdf_fonts(pdf_path: Path) -> dict[str, Any]:
    """Run pdffonts on pdf_path and assert 100% Arial-only embedded fonts."""
    proc = subprocess.run(
        ["pdffonts", str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    font_rows: list[dict[str, str]] = []
    non_arial: list[str] = []
    unembedded: list[str] = []
    for ln in lines[2:]:
        parts = ln.split()
        if len(parts) < 6:
            continue
        # pdffonts columns: name | type (1-2 tokens) | encoding | emb | sub | uni | obj | gen
        fname = parts[0]
        emb = parts[-5]
        ftype = " ".join(parts[1:-6])
        font_rows.append({"name": fname, "type": ftype, "embedded": emb})
        if "arial" not in fname.lower():
            non_arial.append(fname)
        if emb.lower() != "yes":
            unembedded.append(fname)
    ok = len(font_rows) > 0 and len(non_arial) == 0 and len(unembedded) == 0
    return {
        "pdf": pdf_path.name,
        "fonts": font_rows,
        "non_arial_fonts": non_arial,
        "unembedded_fonts": unembedded,
        "arial_only_embedded_verified": ok,
    }


def _make_figure1(p1: dict[str, Any]) -> tuple[Path, Path]:
    """Figure 1: Projectable z=3 instability & BKS RG (a) vs Khronometric post-GW170817 vise (b)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.7), constrained_layout=True)

    # --- Panel a: Projectable IR gradient instability & BKS (2310.07841) theta_1(u_s) ---
    lam_left = np.linspace(-1.5, 0.315, 250)
    lam_right = np.linspace(1.015, 3.0, 350)

    cs2_left = -(1.0 - lam_left) / (1.0 - 3.0 * lam_left)
    cs2_right = -(1.0 - lam_right) / (1.0 - 3.0 * lam_right)

    ax1.axvspan(1.0 / 3.0, 1.0, color=OI_VERMILION, alpha=0.15, label="Ghost window (1/3 < λ < 1)")
    ax1.axhline(0.0, color=OI_BLACK, lw=0.8, ls="--")
    ax1.axvline(1.0 / 3.0, color=OI_VERMILION, lw=0.9, ls=":")
    ax1.axvline(1.0, color=OI_VERMILION, lw=0.9, ls=":")

    ax1.plot(lam_left, cs2_left, color=OI_BLUE, lw=2.1, label="Unitary IR c_s^2 < 0 (gradient unstable)")
    ax1.plot(lam_right, cs2_right, color=OI_BLUE, lw=2.1)
    ax1.fill_between(lam_left, cs2_left, 0.0, color=OI_SKY, alpha=0.18)
    ax1.fill_between(lam_right, cs2_right, 0.0, color=OI_SKY, alpha=0.18)

    # Cleanly placed ghost-window label well below the inset
    ax1.text(
        0.665,
        -0.55,
        "IR Ghost\nK_s < 0",
        ha="center",
        va="center",
        fontsize=8.3,
        color=OI_VERMILION,
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.22", "fc": "white", "ec": OI_VERMILION, "alpha": 0.90},
    )

    ax1.annotate(
        "λ -> 1+:\nΛ_p -> 0\n(strong coupling)",
        xy=(1.03, -0.02),
        xytext=(1.88, -0.86),
        fontsize=7.7,
        color=OI_BLACK,
        arrowprops={"arrowstyle": "->", "color": OI_BLACK, "lw": 0.95},
        bbox={"boxstyle": "round,pad=0.28", "fc": "white", "ec": OI_GREY, "alpha": 0.95},
    )

    ax1.set_xlim(-1.5, 3.0)
    ax1.set_ylim(-1.15, 0.58)
    ax1.set_xlabel("Kinetic parameter λ (dimensionless)")
    ax1.set_ylabel("Projectable IR scalar speed squared  c_s^2 / η")
    ax1.legend(loc="lower left", fontsize=7.4)
    ax1.grid(True, alpha=0.25, lw=0.5)
    ax1.text(-0.12, 1.03, "a", transform=ax1.transAxes, fontsize=12, fontweight="bold", va="bottom")

    # Inset in Panel a: Barvinsky et al. (2310.07841) theta_1(u_s) = -3*(2*u_s - 3)/(40*pi^2*u_s)
    ins = ax1.inset_axes([0.59, 0.57, 0.38, 0.39])
    u_grid = np.logspace(-2.0, 3.1, 400)
    th1_grid = -3.0 * (2.0 * u_grid - 3.0) / (40.0 * np.pi**2 * u_grid)
    ins.axhline(0.0, color=OI_BLACK, lw=0.7, ls="--")
    ins.axvline(1.5, color=OI_ORANGE, lw=0.9, ls=":")
    ins.plot(u_grid, th1_grid, color=OI_PURPLE, lw=1.4)
    fps = p1["projectable"]["barvinsky_2310_07841_fixed_points"]
    for fp in fps:
        col = OI_GREEN if fp["asymptotically_free"] and fp["can_flow_out_of_rho_eq_1"] else (
            OI_BLUE if fp["asymptotically_free"] else OI_VERMILION
        )
        ins.scatter([fp["u_s"]], [fp["theta_1_exact"]], s=20, color=col, zorder=5, edgecolors="white", linewidths=0.4)
    ins.annotate(
        "A (FP5)",
        xy=(21.6, -0.0141),
        xytext=(2.4, -0.047),
        fontsize=6.6,
        color=OI_GREEN,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": OI_GREEN, "lw": 0.75},
    )
    ins.annotate(
        "B (FP6)",
        xy=(440.4, -0.0151),
        xytext=(55.0, 0.024),
        fontsize=6.6,
        color=OI_VERMILION,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 0.75},
    )
    ins.text(1.75, 0.043, "u_s = 3/2", fontsize=6.3, color=OI_ORANGE, fontweight="bold")
    ins.set_xscale("log")
    ins.set_xlim(1e-2, 1.5e3)
    ins.set_ylim(-0.06, 0.06)
    ins.set_xlabel("u_s (2310.07841)", fontsize=7.0)
    ins.set_ylabel("θ_1", fontsize=7.2)
    ins.tick_params(labelsize=6.5)
    ins.set_facecolor("white")

    # --- Panel b: Non-projectable khronometric (alpha, gamma) post-GW170817 vise (beta = +1.4e-15) ---
    beta = 1.4e-15
    mP = 2.435323e18
    la = np.linspace(-18.0, -2.0, 320)
    lg = np.linspace(-18.0, 0.0, 320)
    LA, LG = np.meshgrid(la, lg)
    A = 10.0**LA
    G = 10.0**LG

    cS2 = (2.0 - A) * (G + beta) / (A * (1.0 - beta) * (2.0 + 3.0 * G + beta))
    cS = np.sqrt(np.maximum(cS2, 1e-300))
    alpha1 = -4.0 * (A - 2.0 * beta) / (1.0 - beta)
    alpha2 = ((A - 2.0 * beta) / (2.0 - A)) * (
        1.0 - (A - 2.0 * beta) * (1.0 + beta + 2.0 * G) / ((1.0 - beta) * (beta + G))
    )
    bbn_dev = np.abs((A + 3.0 * G + beta) / (2.0 + 3.0 * G + beta))
    m_ae = mP / np.sqrt(1.0 - 0.5 * A)
    msc = np.where(
        cS2 * (1.0 - beta) < 1.0,
        np.sqrt(A) * m_ae * (cS**1.5) * ((1.0 - beta) ** 0.75),
        np.sqrt(A) * m_ae * (cS ** (-0.5)) * ((1.0 - beta) ** (-0.25)),
    )

    surv_no_cher = (
        (bbn_dev < 0.125)
        & (np.abs(alpha1) < 1e-4)
        & (np.abs(alpha2) < 4e-7)
        & (G <= 0.05)
    )
    surv_with_cher = surv_no_cher & (cS2 >= 1.0)

    ax2.contourf(LA, LG, surv_no_cher.astype(float), levels=[0.5, 1.5], colors=[OI_SKY], alpha=0.25)
    ax2.contourf(LA, LG, surv_with_cher.astype(float), levels=[0.5, 1.5], colors=[OI_GREEN], alpha=0.35)

    cs_msc = ax2.contour(
        LA,
        LG,
        np.log10(np.maximum(msc, 1e-30)),
        levels=[10.0, 13.0, 15.0],
        colors=[OI_BLUE, OI_PURPLE, OI_VERMILION],
        linewidths=[1.2, 1.2, 1.5],
        linestyles=["--", "-.", "-"],
    )
    ax2.clabel(
        cs_msc,
        fmt={10.0: "M_sc=10^10 GeV", 13.0: "10^13 GeV", 15.0: "10^15 GeV"},
        fontsize=7.2,
        inline=True,
    )

    ax2.axhline(math.log10(2.0 / 21.0), color=OI_ORANGE, lw=1.3, ls="-", label="BBN bound (γ = 2/21)")
    ax2.axvline(math.log10(2.5e-5), color=OI_VERMILION, lw=1.3, ls=":", label="PPN |α_1| = 10^-4")
    ax2.axvline(math.log10(2.0 * beta), color=OI_BLACK, lw=1.1, ls="--", label="Zero-PPN α = 2β (GW170817)")
    diag = np.linspace(-18.0, -4.6, 100)
    ax2.plot(diag, diag, color=OI_GREEN, lw=1.2, ls="-", label="Cherenkov edge c_S = 1")

    ax2.scatter(
        [math.log10(2.5e-5)],
        [math.log10(2.5e-5)],
        s=60,
        marker="*",
        color=OI_VERMILION,
        zorder=8,
        edgecolors=OI_BLACK,
        linewidths=0.5,
    )
    ax2.annotate(
        "Max M_sc = 1.22 x 10^16 GeV\n(< 2.0 x 10^16 GeV Crab bound)",
        xy=(math.log10(2.5e-5), math.log10(2.5e-5)),
        xytext=(-13.8, -3.5),
        fontsize=7.3,
        color=OI_VERMILION,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 1.0},
        bbox={"boxstyle": "round,pad=0.25", "fc": "white", "ec": OI_VERMILION, "alpha": 0.95},
    )

    ax2.set_xlim(-18.0, -2.5)
    ax2.set_ylim(-18.0, -0.3)
    ax2.set_xlabel("log10(α)   [β = +1.4 x 10^-15 post-GW170817]")
    ax2.set_ylabel("log10(γ)")
    ax2.legend(loc="lower right", fontsize=6.9)
    ax2.grid(True, alpha=0.25, lw=0.5)
    ax2.text(-0.12, 1.03, "b", transform=ax2.transAxes, fontsize=12, fontweight="bold", va="bottom")

    pdf_path = FIGURES_DIR / "fig1_projectable_vs_khronometric_gw170817_vise.pdf"
    png_path = FIGURES_DIR / "fig1_projectable_vs_khronometric_gw170817_vise.png"
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return pdf_path, png_path


def _make_figure2(p1: dict[str, Any], p2: dict[str, Any], p3: dict[str, Any]) -> tuple[Path, Path]:
    """Figure 2: Coupled 1-loop 48-Weyl SM speed-of-light RG crucible (a) & M_* / CC vise (b)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.7), constrained_layout=True)

    # --- Panel a: Coupled 48-Weyl SM limiting-speed RG trajectories from 10^16 GeV to m_Z ---
    hist = p2["sm48_speed_rg"]["plot_trajectory_1e16"]
    log_mu = np.array([h["log10_mu_GeV"] for h in hist])
    scale_opt1 = 1.0e-2
    dc_qg = np.abs(np.array([h["delta_q_minus_g"] for h in hist])) * scale_opt1
    dc_qgam = np.abs(np.array([h["delta_q_minus_gamma"] for h in hist])) * scale_opt1
    dc_egam = np.abs(np.array([h["delta_e_minus_gamma"] for h in hist])) * scale_opt1
    dc_Ht = np.abs(np.array([h["delta_H_minus_tR"] for h in hist])) * scale_opt1
    dc_grav = np.full_like(log_mu, 1.0e-2)

    ax1.plot(log_mu, np.log10(dc_grav), color=OI_BLACK, lw=1.6, ls=":", label="Graviton / sterile ν_R (0.00 dex run)")
    ax1.plot(log_mu, np.log10(dc_qgam), color=OI_VERMILION, lw=2.0, label="Quark - Photon  |Δc_(q,γ)|")
    ax1.plot(log_mu, np.log10(dc_egam), color=OI_BLUE, lw=2.0, ls="--", label="Electron - Photon  |Δc_(e,γ)|")
    ax1.plot(log_mu, np.log10(dc_Ht), color=OI_PURPLE, lw=1.7, ls="-.", label="Higgs - Top  |Δc_(H,tR)|")
    ax1.plot(log_mu, np.log10(dc_qg), color=OI_GREEN, lw=2.0, label="Quark - Gluon  |Δc_(q,g)|")

    ax1.axhline(math.log10(1.0 / (4.0 * math.pi**2)), color=OI_ORANGE, lw=1.3, ls="-", label="Shift quad. div. 1/(4π^2) (1805.10299)")

    ax1.axhline(-15.0, color=OI_GREY, lw=1.1, ls="--")
    ax1.axhline(-20.0, color=OI_BLUE, lw=1.1, ls=":")
    ax1.axhline(-23.0, color=OI_VERMILION, lw=1.2, ls="-")
    ax1.axhspan(-26.0, -23.0, color=OI_GREEN, alpha=0.14)

    ax1.text(2.2, -14.2, "GW170817 & cons. e-γ (~10^-15)", fontsize=7.2, color=OI_BLACK)
    ax1.text(2.2, -19.2, "Strict e-γ SME (~10^-20)", fontsize=7.2, color=OI_BLUE)
    ax1.text(2.2, -22.2, "UHECR / nuclear q-γ (~10^-23)", fontsize=7.2, color=OI_VERMILION, fontweight="bold")

    # Vertical double-arrow cleanly in the open middle region displaying the > 20 dex gap
    ax1.annotate(
        "",
        xy=(8.8, -23.0),
        xytext=(8.8, -2.2),
        arrowprops={"arrowstyle": "<->", "color": OI_VERMILION, "lw": 1.4},
    )
    ax1.text(
        9.2,
        -10.2,
        "> 20 dex gap\n(SM RG runs < 1.3 dex\nover M_P -> m_Z)",
        fontsize=7.5,
        fontweight="bold",
        color=OI_VERMILION,
        bbox={"boxstyle": "round,pad=0.28", "fc": "white", "ec": OI_VERMILION, "alpha": 0.95},
    )

    ax1.set_xlim(1.9, 16.2)
    ax1.set_ylim(-25.5, 0.2)
    ax1.set_xlabel("RG energy scale  log10(μ / GeV)   [IR m_Z <-- UV M_*]")
    ax1.set_ylabel("log10 |Δc_ij(μ)|")
    ax1.legend(loc="lower right", fontsize=6.6)
    ax1.grid(True, alpha=0.25, lw=0.5)
    ax1.text(-0.12, 1.03, "a", transform=ax1.transAxes, fontsize=12, fontweight="bold", va="bottom")

    # --- Panel b: Scale conflict on M_* + z=3 sextic vacuum energy & EW/QCD latent heat ---
    log_ms = np.linspace(4.0, 18.4, 300)
    ms = 10.0**log_ms
    mP = 2.435323e18
    x_ratio = (ms / mP) ** 2
    dc_ps_opt = (1.0 / (24.0 * np.pi**2)) * x_ratio * np.maximum(np.log(1.0 / np.maximum(x_ratio, 1e-60)), 1.0)
    dc_quad = np.full_like(log_ms, 1.0 / (4.0 * np.pi**2))

    ax2.plot(log_ms, np.log10(dc_quad), color=OI_VERMILION, lw=2.0, ls="-", label="Actual 1-loop shift quad. div. (1805.10299)")
    ax2.plot(log_ms, np.log10(dc_ps_opt), color=OI_BLUE, lw=2.0, ls="--", label="Optimistic log-only floor (if guest absent)")

    ax2.axhline(-23.0, color=OI_GREEN, lw=1.2, ls=":")
    ax2.text(
        7.8,
        -24.6,
        "SME q-γ <= 10^-23  (opt. M_* <= 1.65 x 10^7 GeV)",
        fontsize=6.9,
        color=OI_GREEN,
        fontweight="bold",
    )

    ax2.axvline(math.log10(1.2177e16), color=OI_PURPLE, lw=1.6, ls="-.", label="Khronon max M_sc = 1.22 x 10^16 GeV")
    ax2.axvline(math.log10(2.0e16), color=OI_ORANGE, lw=1.6, ls="-", label="Crab universal M_LV = 2.0 x 10^16 GeV")
    ax2.axvspan(math.log10(1.2177e16), 18.4, color=OI_PURPLE, alpha=0.12)

    ax2r = ax2.twinx()
    X_mp = mP / ms
    t4 = X_mp**4
    J_val = np.where(X_mp > 1e3, (X_mp**6) / 6.0, ((1.0 + t4) ** 1.5 - 1.0) / 6.0)
    rho_vac = 65.0 * (ms**4) * J_val / (4.0 * np.pi**2)
    dex_vac = np.log10(rho_vac / 2.546e-47)
    ax2r.plot(log_ms, dex_vac, color=OI_BLACK, lw=1.8, ls="-", alpha=0.88, label="z=3 UV vac. energy dex (right axis)")
    ax2r.axhline(54.67, color=OI_SKY, lw=1.1, ls="--")
    ax2r.axhline(43.80, color=OI_GREY, lw=1.1, ls=":")

    # Clean non-overlapping right-side annotations well separated from the SME line
    ax2r.text(9.6, 57.5, "EW latent heat (+54.67 dex, 0.00 screened)", fontsize=6.8, color=OI_BLUE)
    ax2r.text(12.2, 46.2, "QCD bag (+43.80 dex)", fontsize=6.8, color=OI_GREY)

    ax2.set_xlim(4.0, 18.4)
    ax2.set_ylim(-29.0, 0.5)
    ax2r.set_ylim(0.0, 165.0)
    ax2.set_xlabel("Horava-Lifshitz UV scale  log10(M_* / GeV)")
    ax2.set_ylabel("Induced SM speed split  log10 |Δc_SM|", color=OI_BLUE)
    ax2r.set_ylabel("Vacuum-energy overshoot  log10(|ρ| / ρ_Λ)", color=OI_BLACK)

    # Place combined legend in the completely open middle-left region (x in 4.2..11.5, y_left in -15..-6)
    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2r.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="center left", bbox_to_anchor=(0.01, 0.56), fontsize=6.3)
    ax2.grid(True, alpha=0.22, lw=0.5)
    ax2.text(-0.12, 1.03, "b", transform=ax2.transAxes, fontsize=12, fontweight="bold", va="bottom")

    pdf_path = FIGURES_DIR / "fig2_sm48_lv_percolation_rg_and_vac_energy_vise.pdf"
    png_path = FIGURES_DIR / "fig2_sm48_lv_percolation_rg_and_vac_energy_vise.png"
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return pdf_path, png_path


def generate_all_figures() -> dict[str, Any]:
    """Generate both publication figures and audit Arial-only PDF font embedding."""
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    _configure_arial_style()

    p1 = json.loads((RESULTS_DIR / "p1_results.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_results.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_results.json").read_text(encoding="utf-8"))

    f1_pdf, f1_png = _make_figure1(p1)
    f2_pdf, f2_png = _make_figure2(p1, p2, p3)

    audits = [audit_pdf_fonts(f1_pdf), audit_pdf_fonts(f2_pdf)]
    all_arial_ok = all(a["arial_only_embedded_verified"] for a in audits)

    summary = {
        "figure_count": 2,
        "dpi": 300,
        "palette": "Okabe-Ito",
        "font_audits": audits,
        "all_figures_arial_only_embedded": all_arial_ok,
        "files": {
            f1_pdf.name: sha256_file(f1_pdf),
            f1_png.name: sha256_file(f1_png),
            f2_pdf.name: sha256_file(f2_pdf),
            f2_png.name: sha256_file(f2_png),
        },
    }
    write_strict_json(RESULTS_DIR / "figure_font_audit.json", summary)
    if not all_arial_ok:
        raise RuntimeError(f"Non-Arial or unembedded PDF fonts detected: {audits}")
    return summary


if __name__ == "__main__":
    out = generate_all_figures()
    print(json.dumps(out, indent=2))
