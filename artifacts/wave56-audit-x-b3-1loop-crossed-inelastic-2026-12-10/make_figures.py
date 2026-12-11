"""Generate and verify 2 publication-grade Arial-only zero-raster vector figures for Wave 56 Track 2A."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import DESIGN, require

FIGS = HERE / "figures"
RESULTS = HERE / "results"
TARGET_RESULTS = REPO / DESIGN["target"]["lane"] / "results"

PALETTE = {
    "navy": "#1c3d6e",
    "rust": "#b84a14",
    "teal": "#1e7a6d",
    "slate": "#4d5b6a",
    "gold": "#c4841d",
    "grid": "#dde3ea",
    "ink": "#1a222b",
}


def init_style() -> None:
    face = font_manager.FontProperties(family="Arial")
    font_manager.findfont(face, fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 10.0,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "legend.fontsize": 8.3,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.axisbelow": True,
        "axes.edgecolor": PALETTE["ink"],
        "axes.labelcolor": PALETTE["ink"],
        "text.color": PALETTE["ink"],
        "xtick.color": PALETTE["ink"],
        "ytick.color": PALETTE["ink"],
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "w56xb3",
        "figure.dpi": 120,
    })


def save_figure(fig: plt.Figure, stem: str) -> None:
    FIGS.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGS / f"{stem}.pdf", metadata={"CreationDate": None})
    svg_path = FIGS / f"{stem}.svg"
    fig.savefig(svg_path, metadata={"Date": None})
    svg_path.write_text("\n".join(ln.rstrip() for ln in svg_path.read_text().splitlines()) + "\n")
    fig.savefig(FIGS / f"{stem}.png", dpi=300)
    plt.close(fig)


def make_figure_01() -> None:
    p2 = json.loads((RESULTS / "probe2.json").read_text())
    p3 = json.loads((RESULTS / "probe3.json").read_text())

    fwd = p2["blocks_and_forward"]["forward_cuts"]
    heavy = p3["probe3b"]["heavy_angular_and_coupled"]
    rec = p2["deficit_reconciliation"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.2), layout="constrained")

    # Panel (a): Full vs IR-subtracted heavy-bump forward cut angular support
    a_full = [r["alpha"] for r in fwd]
    f_full = [r["truncated_fraction"] for r in fwd]
    a_hvy = [r["alpha"] for r in heavy]
    f_hvy_2j = [r["heavy_hhpp_2j12_fraction"] for r in heavy]
    f_hvy_patch = [r["heavy_hhpp_fwd_patch_fraction"] for r in heavy]

    ax1.loglog(a_full, f_full, marker="o", ms=4.5, lw=1.8, color=PALETTE["navy"],
               label="Full graviton cut: 2J <= 12 / full (PR #139 match)")
    ax1.loglog(a_hvy, f_hvy_2j, marker="s", ms=4.5, lw=1.8, color=PALETTE["rust"],
               label="IR-subtracted heavy bump: 2J <= 12 / full")
    ax1.loglog(a_hvy, f_hvy_patch, marker="^", ms=4.5, lw=1.6, ls="--", color=PALETTE["teal"],
               label="IR-subtracted heavy bump: forward patch / full")
    ax1.set_xlabel("Normalized squared energy, alpha = s / M^2")
    ax1.set_ylabel("Captured fraction of full-angle cut")
    ax1.set_title("(a) Angular truncation vs forward-patch support")
    ax1.set_ylim(1e-11, 2.5)
    ax1.grid(which="major", color=PALETTE["grid"], lw=0.65)
    ax1.legend(frameon=False, loc="lower left")

    # Panel (b): Forensic reconciliation of the alpha=1000 deficit error scales (log10)
    hg = rec["hg_pp_2j2_comparison"]
    hh = rec["hh_pp_2j0_comparison"]
    labels = [
        "PR #139 vs W53\n(hg_pp, 2J=2)\n[same block]",
        "Horner bug shift\n(hg_pp, 2J=2)\n[w46_amp]",
        "hh_pp 2J=0\nfixed sinpi(eg)\n[lvl1->lvl2]",
        "hh_pp 2J=0\nPR #139 bug\n[vs true]",
        "PR #139 report\n(hh_pp vs hg_pp)\n[sector mixup]",
        "hh_pp 2J=0\nbuggy sinpi(yg)\n[lvl1->lvl2]",
    ]
    vals = [
        hg["pr139_vs_w53_rel_diff"],
        hg["horner_bug_rel_shift"],
        hh["fixed_sinpi_lvl1_to_lvl2_abs_err"] / abs(hh["fixed_sinpi_lvl2"]),
        hh["pr139_buggy_vs_true_fixed_rel_err"],
        rec["pr139_report_quoted_1p28e5_rel_diff"],
        hh["buggy_sinpi_lvl1_to_lvl2_abs_err"] / abs(hh["buggy_sinpi_lvl2"]),
    ]
    colors = [
        PALETTE["teal"],
        PALETTE["slate"],
        PALETTE["teal"],
        PALETTE["gold"],
        PALETTE["rust"],
        PALETTE["rust"],
    ]
    y_pos = np.arange(len(labels))
    bars = ax2.barh(y_pos, vals, color=colors, height=0.58)
    ax2.set_xscale("log")
    ax2.set_yticks(y_pos, labels)
    ax2.set_xlim(1e-15, 2e-3)
    ax2.set_xlabel("Relative discrepancy / drift at alpha = 1000")
    ax2.set_title("(b) Forensic root cause of the 1.28e-5 deficit gap")
    ax2.grid(axis="x", color=PALETTE["grid"], lw=0.65)
    for bar, v in zip(bars, vals):
        ax2.text(v * 1.45, bar.get_y() + bar.get_height() / 2.0, f"{v:.2e}",
                 va="center", ha="left", fontsize=8.0, color=PALETTE["ink"])

    save_figure(fig, "01_audit_rebuild_and_reconciliation")


def make_figure_02() -> None:
    p3 = json.loads((RESULTS / "probe3.json").read_text())
    pr_cut = json.loads((TARGET_RESULTS / "cut_controls.json").read_text())

    p3a = p3["probe3a"]
    p3b = p3["probe3b"]["causal_bw_ews"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.2), layout="constrained")

    # Panel (a): Probe 3a UV convergence of IR-subtracted heavy Regge dispersion vs PR #139 cubic-growth pole toy
    uv_heavy = [r["uv_endpoint"] for r in p3a["heavy_regge_uv_convergence"]]
    re_heavy = [r["disp_real_at_nu0p5"] for r in p3a["heavy_regge_uv_convergence"]]
    uv_pole = [r["uv_endpoint"] for r in pr_cut["dispersion"]["rows"]]
    re_pole = [r["real"] for r in pr_cut["dispersion"]["rows"]]

    ax1.semilogx(uv_pole, re_pole, marker="o", ms=5.0, lw=1.8, color=PALETTE["rust"],
                 label="PR #139 massless pole toy (Im M ~ s^3, diverges)")
    ax1.semilogx(uv_heavy, re_heavy, marker="s", ms=5.0, lw=1.9, color=PALETTE["navy"],
                 label="IR-subtracted heavy Regge cut (q^2=0.25, slope 1.71 < 2)")
    c2_lo = [r["c2_pm1_bracket"][0] for r in p3a["heavy_regge_uv_convergence"]]
    c2_hi = [r["c2_pm1_bracket"][1] for r in p3a["heavy_regge_uv_convergence"]]
    ax1.fill_between(uv_heavy, c2_lo, c2_hi, color=PALETTE["navy"], alpha=0.14,
                     label="Heavy Regge c2 = +/- 1 bracket (nu = 0.5)")
    ax1.set_xlabel("UV dispersion endpoint, Lambda_UV (M^2 units)")
    ax1.set_ylabel("Twice-subtracted Re M_disp at nu = 0.5")
    ax1.set_title("(a) IR-subtracted heavy-cut dispersion on open strip")
    ax1.set_ylim(-1.2, 56.0)
    ax1.grid(which="major", color=PALETTE["grid"], lw=0.65)
    ax1.legend(frameon=False, loc="upper left")

    # Panel (b): Probe 3b Causal Breit-Wigner / Herglotz UHP phase redefinitions vs EWS eigenvalues
    bw = p3b["bw_width_scan"]
    phi_p = [r["phi_prime_at_resonance"] for r in bw]
    q_conj = [r["q_conj_min_eig_fd"] for r in bw]
    q_left = [r["q_left_min_eig_fd"] for r in bw]
    q_el = [r["elastic_projected_min_conj"] for r in bw]

    ax2.semilogx(phi_p, q_el, marker="^", ms=5.0, lw=1.8, color=PALETTE["teal"],
                 label="Elastic-subspace block P_el Q_conj P_el (nonneg shift)")
    ax2.semilogx(phi_p, q_left, marker="o", ms=4.5, lw=1.7, ls="--", color=PALETTE["gold"],
                 label="One-sided causal outgoing W(E) S(E) (min eig >= 0)")
    ax2.semilogx(phi_p, q_conj, marker="s", ms=5.0, lw=1.9, color=PALETTE["rust"],
                 label="Two-sided causal W(E) S(E) W(E)^dag (unbounded < 0)")
    ax2.axhline(0.0, color=PALETTE["slate"], lw=0.9, ls=":")
    ax2.set_xlabel("Causal Breit-Wigner phase derivative, phi'(E0) = 4 / Gamma")
    ax2.set_ylabel("Minimum EWS eigenvalue (M^-1 units)")
    ax2.set_title("(b) Causal UHP Breit-Wigner phases vs EWS ambiguity")
    ax2.set_ylim(-12.8, 2.4)
    ax2.grid(which="major", color=PALETTE["grid"], lw=0.65)
    ax2.legend(frameon=False, loc="lower left")

    save_figure(fig, "02_escape_hatches_dispersion_ews")


def check_figures() -> None:
    stems = ("01_audit_rebuild_and_reconciliation", "02_escape_hatches_dispersion_ews")
    for stem in stems:
        pdf = FIGS / f"{stem}.pdf"
        svg = FIGS / f"{stem}.svg"
        png = FIGS / f"{stem}.png"
        require(pdf.is_file() and svg.is_file() and png.is_file(), f"missing figure files for {stem}")

        fonts = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        require(bool(fonts), f"no fonts found in {pdf.name}")
        for line in fonts:
            parts = line.split()
            require("Arial" in parts[0], f"non-Arial font in {pdf.name}: {line}")
            require(parts[-5] == "yes", f"unembedded font in {pdf.name}: {line}")

        images = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
        require(not images, f"raster image XObject found in {pdf.name}: {images}")

        svg_txt = svg.read_text()
        require("<image" not in svg_txt and "Arial" in svg_txt, f"SVG vector/font check failed: {svg.name}")

        with Image.open(png) as img:
            dpi = img.info.get("dpi", (0, 0))
            require(all(abs(x - 300.0) < 0.2 for x in dpi), f"PNG DPI not 300 for {png.name}: {dpi}")
            require(img.size[0] >= 3000 and img.size[1] >= 1200, f"unexpected PNG dimensions: {img.size}")

    print("Figures check PASSED: 2/2 PDFs (Arial-only embedded, 0 raster images), 2/2 SVGs, 2/2 300-dpi PNGs.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()

    if args.write:
        init_style()
        make_figure_01()
        make_figure_02()
        check_figures()
    elif args.check:
        check_figures()
    else:
        parser.error("specify --write or --check")


if __name__ == "__main__":
    main()
