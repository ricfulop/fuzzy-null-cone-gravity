"""Publication-quality Arial-only zero-raster vector figures (PDF + 300-dpi PNG + SVG) for Wave 57 Track 2."""
from __future__ import annotations

import argparse
import math
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from PIL import Image

from verdict import HERE, parse, require

RESULTS = HERE / "results"
FIGS = HERE / "figures"

NAVY = "#1d3557"
VERMILION = "#c4451c"
TEAL = "#2a7b6f"
AMBER = "#b87a00"
PURPLE = "#6c3f8a"
SLATE = "#4a5568"
GRID = "#dce2ea"


def initialize_arial() -> None:
    face = font_manager.FontProperties(family="Arial")
    font_manager.findfont(face, fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "mathtext.default": "regular",
        "mathtext.fallback": "none",
        "font.size": 9.5,
        "axes.labelsize": 10.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.axisbelow": True,
        "axes.edgecolor": "#2c3540",
        "axes.labelcolor": "#1a202c",
        "text.color": "#1a202c",
        "xtick.color": "#1a202c",
        "ytick.color": "#1a202c",
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "wave57b5holst",
        "figure.dpi": 120,
    })


def save_figure(fig: plt.Figure, stem: str) -> None:
    FIGS.mkdir(exist_ok=True)
    fig.savefig(FIGS / f"{stem}.pdf", metadata={"CreationDate": None})
    svg_path = FIGS / f"{stem}.svg"
    fig.savefig(svg_path, metadata={"Date": None})
    svg_path.write_text("\n".join(ln.rstrip() for ln in svg_path.read_text().splitlines()) + "\n")
    fig.savefig(FIGS / f"{stem}.png", dpi=300)
    plt.close(fig)


def plot_fig1(m1: dict, m2: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1), layout="constrained")

    # Panel (a): Axial-torsion prefactor f(gamma, alpha_H)
    g = np.logspace(-3, 3, 500)
    f_min = (g**2) / (g**2 + 1.0)
    f_p25 = f_min * (1.0 - 0.5 / g - 0.25**2)
    f_m25 = f_min * (1.0 + 0.5 / g - 0.25**2)
    f_ny = np.ones_like(g)

    ax1.semilogx(g, f_min, color=NAVY, lw=2.2, label=r"Minimal ($\alpha_H = 0$): $\gamma^2 / (\gamma^2 + 1)$")
    ax1.semilogx(g, f_ny, color=SLATE, lw=1.5, ls="--", label=r"Nieh-Yan / EC limit ($\alpha_H = -1/\gamma$): 1")
    ax1.semilogx(g, f_m25, color=TEAL, lw=1.6, ls="-.", label=r"Non-minimal ($\alpha_H = -0.25$)")
    ax1.semilogx(g, f_p25, color=VERMILION, lw=1.6, ls=":", label=r"Non-minimal ($\alpha_H = +0.25$)")

    g_u1 = float(m1["barbero_immirzi"]["gamma_0_U1"])
    g_su2 = float(m1["barbero_immirzi"]["gamma_0_SU2"])
    p_u1 = float(m1["barbero_immirzi"]["prefactor_minimal_U1"])
    p_su2 = float(m1["barbero_immirzi"]["prefactor_minimal_SU2"])
    ax1.scatter([g_u1, g_su2], [p_u1, p_su2], color=[AMBER, VERMILION], s=42, zorder=5)
    ax1.annotate(
        f"$\\gamma_0$(U(1)) = {g_u1:.4f}\n$\\gamma_0$(SU(2)) = {g_su2:.4f}",
        xy=(g_su2, p_su2),
        xytext=(1.6, 0.22),
        fontsize=8.3,
        arrowprops={"arrowstyle": "->", "color": "#2c3540", "lw": 0.9},
        bbox={"boxstyle": "round,pad=0.25", "fc": "#f8fafc", "ec": "#cbd5e0", "lw": 0.8},
    )
    ax1.set_ylim(-0.35, 1.35)
    ax1.set_xlabel(r"Barbero-Immirzi parameter $\gamma$")
    ax1.set_ylabel(r"Axial-torsion prefactor $f(\gamma, \alpha_H)$")
    ax1.set_title(r"(a) Exact Axial-Torsion Bridge $f(\gamma, \alpha_H)$")
    ax1.grid(True, which="major", color=GRID, lw=0.7)
    ax1.legend(frameon=False, fontsize=8.0, loc="upper left")

    # Panel (b): C1a-N1 threshold staircase B_tot(k) (minimal vs canonical non-minimal)
    st = m2["threshold_staircase_fp"]
    logk = [math.log10(float(r["scale_GeV"])) for r in st]
    b_min = [float(r["B_tot_minimal"]) for r in st]
    b_non = [float(r["B_tot_nonminimal"]) for r in st]

    ax2.axhspan(0.0, 45.0, color="#fde8e8", alpha=0.65, label=r"Screening ($B_{\mathrm{tot}} > 0$, no UV FP)")
    ax2.axhline(0.0, color=VERMILION, lw=1.1, ls="--")
    ax2.axhline(-26.0, color=AMBER, lw=1.0, ls=":", label=r"Wetterich $\lambda$-pole edge ($B_{\mathrm{mat}} = 20$)")
    ax2.step(logk, b_min, where="post", color=VERMILION, lw=2.1, marker="o", ms=4.0,
             label=r"C1a-N1 minimal ($\xi = 0$)")
    ax2.step(logk, b_non, where="post", color=NAVY, lw=2.1, marker="s", ms=4.0,
             label=r"C1a-N1 non-minimal ($\xi_H=1, \xi_S=34.3$)")
    ax2.annotate(r"$M_D$: FP lost" + "\n(minimal)", xy=(math.log10(2.302e8), -25.0), xytext=(2.4, -88.0),
                 fontsize=8.0, color=VERMILION,
                 arrowprops={"arrowstyle": "->", "color": VERMILION, "lw": 0.9})
    ax2.annotate(r"$M_Q$: $B_{\mathrm{tot}} > 0$", xy=(math.log10(2.763e9), 3.0), xytext=(11.2, 16.0),
                 fontsize=8.0, color=VERMILION,
                 arrowprops={"arrowstyle": "->", "color": VERMILION, "lw": 0.9})
    ax2.annotate(r"$M_S$: $\xi_S = 34.3$" + "\nrestores UV FP", xy=(8.0, -270.8), xytext=(9.6, -210.0),
                 fontsize=8.0, color=NAVY,
                 arrowprops={"arrowstyle": "->", "color": NAVY, "lw": 0.9})
    ax2.set_xlim(1.3, 17.2)
    ax2.set_ylim(-295.0, 42.0)
    ax2.set_xlabel(r"RG scale $\log_{10}(k / \mathrm{GeV})$")
    ax2.set_ylabel(r"1-loop Newton coefficient $B_{\mathrm{tot}}(k)$")
    ax2.set_title("(b) C1a-N1 Thresholds: Minimal vs Non-Minimal")
    ax2.grid(True, which="major", color=GRID, lw=0.7)
    ax2.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor="#cbd5e0",
               fontsize=7.3, loc="center right", bbox_to_anchor=(0.99, 0.57))

    save_figure(fig, "01_holst_torsion_and_frg_flow")


def plot_fig2(m1: dict, m2: dict, m3: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1), layout="constrained")

    # Panel (a): Running gamma(k) from M_Z to 10 M_P across Holst FRG drivers
    tr = m2["trajectories"]
    curves = [
        ("nonminimal_litim_dr", r"Daum-Reuter ($\beta_\gamma > 0$ → +∞)", TEAL, "-"),
        ("nonminimal_litim_hr", r"Harst-Reuter Litim ($\beta_\gamma < 0$ → $0^+$)", NAVY, "-"),
        ("nonminimal_exp_hr", r"Harst-Reuter Exp. ($\beta_\gamma < 0$ → $0^+$)", PURPLE, "--"),
        ("nonminimal_litim_bs", r"Benedetti-Speziale Lor. (→ 0)", VERMILION, "-."),
    ]
    for key, label, col, ls in curves:
        row = tr[key]
        lk = [float(x) for x in row["sampled_log10_k_GeV"]]
        gam = [float(x) for x in row["sampled_gamma"]]
        ax1.plot(lk, gam, color=col, ls=ls, lw=1.9, label=label)

    gam_bs_fp = math.sqrt(5.0 / 23.0)
    ax1.axhline(gam_bs_fp, color=AMBER, lw=1.1, ls=":", label="BS Lor. IR-attr. √(5/23) = 0.466")
    lam_sp_lk = math.log10(float(m2["lambda_sp_W411_GeV"]))
    mp_lk = math.log10(2.43536e18)
    ax1.axvline(lam_sp_lk, color=SLATE, lw=1.0, ls="--")
    ax1.axvline(mp_lk, color="#1a202c", lw=1.0, ls=":")
    ax1.text(lam_sp_lk - 0.15, 0.51, r"$\Lambda_{\mathrm{sp}}(411)$", ha="right", va="top", fontsize=8.0, color=SLATE)
    ax1.text(mp_lk + 0.08, 0.51, r"$M_P$", ha="left", va="top", fontsize=8.0, color="#1a202c")
    ax1.set_xlim(14.5, 19.55)
    ax1.set_ylim(-0.02, 0.54)
    ax1.set_xlabel(r"RG scale $\log_{10}(k / \mathrm{GeV})$")
    ax1.set_ylabel(r"Running Barbero-Immirzi $\gamma(k)$")
    ax1.set_title(r"(a) Scheme-Dependent Running $\gamma(k)$ Above $\Lambda_{\mathrm{sp}}$")
    ax1.grid(True, which="major", color=GRID, lw=0.7)
    ax1.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor="#cbd5e0",
               fontsize=7.4, loc="lower left")

    # Panel (b): Axial-torsion contact scale Lambda_AA vs gamma and LHC/EWPO limits
    lhc = m3["lhc_torsion"]
    sw = lhc["minimal_sweep"]
    gs = [float(r["gamma"]) for r in sw]
    lams_elp = [float(r["lambda_aa_elp_TeV"]) for r in sw]
    lams_tor = [float(r["lambda_torsion_TeV"]) for r in sw]

    ax2.loglog(gs, lams_elp, color=NAVY, lw=2.2, label=r"Minimal $\Lambda_{AA}$ (ELP q-l convention)")
    ax2.loglog(gs, lams_tor, color=TEAL, lw=1.6, ls="--", label=r"Minimal $\Lambda_{\mathrm{torsion}}$ (direct EFT)")

    # Excluded non-minimal curve at |alpha_H| = 1e15 showing where LHC 40 TeV cuts
    mp_TeV = 2.43536e15
    alpha_excl = float(lhc["excluded_alpha_H_min_at_gamma_SU2"])
    lams_nonmin = [
        math.sqrt(16.0 * math.pi / 3.0) * mp_TeV
        / math.sqrt(abs((x**2 / (x**2 + 1.0)) * (1.0 - 2.0 * alpha_excl / x - alpha_excl**2)))
        for x in gs
    ]
    ax2.loglog(gs, lams_nonmin, color=VERMILION, lw=1.5, ls="-.",
               label=f"Non-minimal $|\\alpha_H|$ = {alpha_excl:.1e}")

    ax2.axhspan(1.0, 40.0, color="#fde8e8", alpha=0.75, label="LHC ATLAS/CMS excluded (≤ 40 TeV)")
    ax2.axhline(40.0, color=VERMILION, lw=1.1, ls="-")
    ax2.axhline(20.0, color=AMBER, lw=0.9, ls="--")

    g_u1 = float(m1["barbero_immirzi"]["gamma_0_U1"])
    g_su2 = float(m1["barbero_immirzi"]["gamma_0_SU2"])
    ax2.scatter([g_u1, g_su2], [float(lhc["lambda_aa_gamma_U1_TeV"]), float(lhc["lambda_aa_gamma_SU2_TeV"])],
                color=[AMBER, VERMILION], s=40, zorder=5)
    ax2.annotate(
        r"Canonical $\gamma_0$:" + "\n" + r"~4×$10^{16}$ TeV" + "\n" + r"($10^{15}$× above LHC)",
        xy=(g_su2, float(lhc["lambda_aa_gamma_SU2_TeV"])),
        xytext=(3.5, 4e11),
        fontsize=8.0,
        arrowprops={"arrowstyle": "->", "color": "#2c3540", "lw": 0.9},
        bbox={"boxstyle": "round,pad=0.25", "fc": "#f8fafc", "ec": "#cbd5e0", "lw": 0.8},
    )
    ax2.set_xlim(1e-4, 1e4)
    ax2.set_ylim(1.0, 1e21)
    ax2.set_xlabel(r"Barbero-Immirzi parameter $\gamma$")
    ax2.set_ylabel("Axial-torsion contact scale (TeV)")
    ax2.set_title("(b) LHC Axial-Torsion Limits vs Minimal Window")
    ax2.grid(True, which="major", color=GRID, lw=0.7)
    ax2.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor="#cbd5e0",
               fontsize=7.5, loc="center left", bbox_to_anchor=(0.01, 0.43))

    save_figure(fig, "02_r3_r4_running_and_lhc_bounds")


def plot_fig3(m3: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1), layout="constrained")

    lvk = m3["lvk_ringdown"]["lvk_detailed"]
    names = [r["event"] for r in lvk]
    x = np.arange(len(names))
    f220 = [float(r["f_220_source_Hz"]) for r in lvk]
    fc_non = [float(r["f_c_nonextensive_Hz"]) for r in lvk]
    fc_nat = [float(r["f_c_natural_Hz"]) for r in lvk]

    # Panel (a): Frequency separation (log scale)
    ax1.axhspan(20.0, 500.0, color="#ebf4ff", alpha=0.85, label="LIGO sensitivity band (20-500 Hz)")
    w = 0.25
    ax1.bar(x - w, fc_non, width=w, color=VERMILION, label=r"Non-extensive control ($\gamma_\eta^{\mathrm{eff}} = 1$)")
    ax1.bar(x, f220, width=w, color=NAVY, label=r"Observed Kerr $f_{220}$ (source)")
    ax1.bar(x + w, fc_nat, width=w, color=TEAL, label=r"Extensive natural UV ($\gamma_{\eta,1} = 1$)")
    ax1.set_yscale("log")
    ax1.set_ylim(1.0, 1e62)
    ax1.set_xticks(x, names)
    ax1.set_ylabel("Frequency (Hz)")
    ax1.set_title("(a) LVK Ringdown vs Corner Frequency Scale")
    ax1.grid(True, axis="y", which="major", color=GRID, lw=0.7)
    ax1.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor="#cbd5e0",
               fontsize=7.3, loc="upper left", ncol=2, columnspacing=0.9)
    ax1.text(0.50, 0.72, r"Extensive scaling lifts $f_c$ by √$N_{\mathrm{punc}}$ ≈ $10^{40}$ above $f_{220}$",
             transform=ax1.transAxes, ha="center", va="center", fontsize=7.8, color=TEAL,
             bbox={"boxstyle": "round,pad=0.25", "fc": "#f8fafc", "ec": "#cbd5e0", "lw": 0.8})

    # Panel (b): Lower bounds on gamma_{eta,1} vs parameterized transfer coupling kappa_map
    kappas = np.logspace(-4, 4, 40)
    styles = [(NAVY, "-", r"GW250114 ($|\delta f_{220}|$ ≤ 0.05)"),
              (TEAL, "--", r"GW150914 ($|\delta f_{220}|$ ≤ 0.10)"),
              (PURPLE, "-.", r"GW190521 ($|\delta f_{220}|$ ≤ 0.20)")]
    ev_map = {r["event"]: r for r in lvk}
    order = ["GW250114", "GW150914", "GW190521"]
    for ev_name, (col, ls, lab) in zip(order, styles, strict=True):
        base_unit = float(ev_map[ev_name]["gamma_eta1_min_unit_transfer"])
        ax2.loglog(kappas, kappas * base_unit, color=col, ls=ls, lw=2.0, label=lab)

    # Highlight GW250114 kinematic band floor and UV naturalness scale
    band_gw25 = float(ev_map["GW250114"]["gamma_eta1_min_band"])
    ax2.axhline(band_gw25, color=AMBER, lw=1.2, ls=":", label=r"Kinematic band floor ($\Omega_c > \omega_{220}$)")
    ax2.axhline(1.0, color=VERMILION, lw=1.4, ls="-", label=r"Natural UV stiffness $\gamma_{\eta,1} = 1$")
    ax2.fill_between(kappas, 1e-85, kappas * float(ev_map["GW250114"]["gamma_eta1_min_unit_transfer"]),
                     color="#fde8e8", alpha=0.45)
    ax2.set_xlim(1e-4, 1e4)
    ax2.set_ylim(1e-85, 1e4)
    ax2.set_xlabel(r"Assumed transfer coupling $\kappa_{\mathrm{map}}$ (unmodeled)")
    ax2.set_ylabel(r"Lower bound on UV stiffness $\gamma_{\eta,1}$")
    ax2.set_title(r"(b) LVK Bounds on Per-Puncture Stiffness $\gamma_{\eta,1}$")
    ax2.grid(True, which="major", color=GRID, lw=0.7)
    ax2.legend(frameon=False, fontsize=7.6, loc="center left")
    ax2.text(0.97, 0.22, r"Margin ~$10^{78}$ at $\kappa_{\mathrm{map}} = 1$" + "\n(transfer map unmodeled)",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=7.9,
             bbox={"boxstyle": "round,pad=0.25", "fc": "#f8fafc", "ec": "#cbd5e0", "lw": 0.8})

    save_figure(fig, "03_lvk_ringdown_corner_stiffness")


def verify_figures() -> dict:
    stems = [
        "01_holst_torsion_and_frg_flow",
        "02_r3_r4_running_and_lhc_bounds",
        "03_lvk_ringdown_corner_stiffness",
    ]
    details = []
    for stem in stems:
        pdf = FIGS / f"{stem}.pdf"
        png = FIGS / f"{stem}.png"
        svg = FIGS / f"{stem}.svg"
        require(pdf.is_file() and png.is_file() and svg.is_file(), f"missing figure outputs for {stem}")

        fonts_out = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        require(bool(fonts_out), f"no embedded fonts found in {pdf.name}")
        font_names = []
        for ln in fonts_out:
            parts = ln.split()
            require("Arial" in parts[0] and parts[-5] == "yes", f"non-Arial or unembedded font in {pdf.name}: {ln}")
            font_names.append(parts[0])

        img_out = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
        require(len(img_out) == 0, f"raster XObject found in {pdf.name}: {img_out}")

        svg_txt = svg.read_text(encoding="utf-8")
        require("<image" not in svg_txt and "Arial" in svg_txt, f"SVG vector/Arial check failed: {svg.name}")

        with Image.open(png) as im:
            dpi = im.info.get("dpi", (0, 0))
            require(all(abs(float(x) - 300.0) < 0.2 for x in dpi), f"PNG dpi != 300 in {png.name}: {dpi}")
            size = list(im.size)

        details.append({
            "stem": stem,
            "fonts": font_names,
            "raster_images": 0,
            "png_size_px": size,
            "png_dpi": [round(float(x), 2) for x in dpi],
            "svg_vector_arial_ok": True,
        })
    return {
        "count": len(stems),
        "all_arial_only": True,
        "all_zero_raster": True,
        "all_300dpi": True,
        "all_svg_present": True,
        "figures": details,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()

    if not args.check:
        initialize_arial()
        m1 = parse((RESULTS / "pillar_m1.json").read_bytes())
        m2 = parse((RESULTS / "pillar_m2.json").read_bytes())
        m3 = parse((RESULTS / "pillar_m3.json").read_bytes())
        plot_fig1(m1, m2)
        plot_fig2(m1, m2, m3)
        plot_fig3(m3)

    audit = verify_figures()
    print(
        f"Figures {'verified' if args.check else 'generated and verified'}: "
        f"{audit['count']} figures, Arial-only={audit['all_arial_only']}, "
        f"zero-raster={audit['all_zero_raster']}, 300dpi={audit['all_300dpi']}."
    )
    for item in audit["figures"]:
        print(f"  {item['stem']}: fonts={item['fonts']}, png={item['png_size_px']} @ {item['png_dpi']} dpi")


if __name__ == "__main__":
    main()
