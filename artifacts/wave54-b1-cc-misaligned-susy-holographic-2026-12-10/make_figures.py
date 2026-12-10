"""Generate four Arial-only Okabe-Ito vector figures (PDF + 300-dpi PNG) and figure_data.json for Wave 54 Track 2."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, patches, pyplot as plt
import numpy as np
from PIL import Image

from verdict import DESIGN, HERE, digest, finite_tree, parse, require, verify_b1a, verify_b1b, verify_figure_data

RESULTS = HERE / "results"
FIGURES = HERE / "figures"

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_VERMILION = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_PURPLE = "#CC79A7"
OI_SKY = "#56B4E9"
OI_GREY = "#4D4D4D"


def _theme() -> None:
    font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial",
        "font.size": 8.5,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.6,
        "ytick.labelsize": 7.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.axisbelow": True,
        "axes.grid": True,
        "grid.alpha": 0.18,
        "legend.frameon": True,
        "legend.facecolor": "white",
        "legend.framealpha": 0.94,
        "legend.edgecolor": "#cccccc",
        "pdf.fonttype": 42,
        "savefig.dpi": 300,
        "axes.formatter.use_mathtext": False,
    })


def _panel(ax, letter: str) -> None:
    ax.text(-0.13, 1.04, letter, transform=ax.transAxes, weight="bold", fontsize=10.5, ha="left", va="bottom")


def _inspect_pdf(pdf_path: Path) -> tuple[list[str], int]:
    out_f = subprocess.check_output(["pdffonts", str(pdf_path)], text=True)
    fonts = []
    for ln in out_f.splitlines()[2:]:
        cols = ln.split()
        if cols:
            fonts.append(cols[0])
    out_i = subprocess.check_output(["pdfimages", "-list", str(pdf_path)], text=True)
    img_rows = [ln for ln in out_i.splitlines()[2:] if ln.strip()]
    return fonts, len(img_rows)


def _save_fig(fig, basename: str) -> dict:
    FIGURES.mkdir(parents=True, exist_ok=True)
    pdf_p = FIGURES / f"{basename}.pdf"
    png_p = FIGURES / f"{basename}.png"
    fig.savefig(pdf_p, format="pdf")
    fig.savefig(png_p, format="png", dpi=300)
    plt.close(fig)

    fonts, n_imgs = _inspect_pdf(pdf_p)
    req_font = DESIGN["figures"]["required_font_substring"].lower()
    require(bool(fonts) and all(req_font in f.lower() for f in fonts), f"non-Arial font in {basename}: {fonts}")
    require(n_imgs == 0, f"raster image detected inside vector PDF {basename}: count={n_imgs}")
    with Image.open(png_p) as im:
        dpi_info = im.info.get("dpi", (300, 300))
        dpi_val = int(round(min(dpi_info)))
    require(dpi_val >= DESIGN["figures"]["required_png_dpi"], f"PNG DPI < 300 for {basename}: {dpi_val}")
    return {
        "basename": basename,
        "pdf": f"figures/{basename}.pdf",
        "png": f"figures/{basename}.png",
        "pdf_sha256": digest(pdf_p.read_bytes()),
        "png_sha256": digest(png_p.read_bytes()),
        "png_dpi": dpi_val,
        "embedded_fonts": fonts,
        "pdf_image_count": n_imgs,
    }


def _draw_fig1(b1a: dict):
    """Figure 1: Misaligned SUSY alternating Regge tower, 120-digit exponential cancellation, and symmetric KLT control."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.55), layout="constrained")
    _panel(ax1, "a")
    _panel(ax2, "b")

    # Panel a: Alternating net degeneracies log10|a_n| vs level n (boson vs fermion excess) + symmetric KLT control
    samples = b1a["so16_10d_tower"]["sample_levels"]
    ns_b = [r["two_n"] / 2.0 for r in samples if r["sign_a_n"] > 0]
    ys_b = [r["log10_abs_a_n"] for r in samples if r["sign_a_n"] > 0]
    ns_f = [r["two_n"] / 2.0 for r in samples if r["sign_a_n"] < 0]
    ys_f = [r["log10_abs_a_n"] for r in samples if r["sign_a_n"] < 0]

    sym_s = b1a["symmetric_klt_control"]["sample_levels"]
    ns_sym = [r["n"] for r in sym_s]
    ys_sym = [r["log10_delta_d"] for r in sym_s]

    n_curve = np.linspace(1.0, 500.0, 200)
    c_tot = b1a["so16_10d_tower"]["C_tot_analytic"]
    ax1.plot(ns_b, ys_b, "o", color=OI_BLUE, ms=4.2, zorder=5, label="Heterotic SO(16)^2 boson excess (+)")
    ax1.plot(ns_f, ys_f, "s", color=OI_VERMILION, ms=4.5, mfc="white", mew=1.2, zorder=4, label="Heterotic SO(16)^2 fermion excess (-)")
    ax1.plot(ns_sym, ys_sym, "^-", color=OI_ORANGE, ms=4.0, lw=1.2, label="Symmetric KLT (Delta d)^2 >= 0 (0 flips)")
    ax1.plot(n_curve, (c_tot * np.sqrt(n_curve) - 5.5 * np.log(n_curve) - 4.4) / math.log(10.0), "--", color=OI_GREY, lw=1.0, label="Hagedorn C_tot = 2 pi (2 + sqrt 2)")
    ax1.set_xlabel("Regge level n = M_n^2 / M_*^2")
    ax1.set_ylabel("log10 |Delta d(n)|")
    ax1.set_xlim(-10, 520)
    ax1.set_ylim(0, 235)
    ax1.legend(loc="lower right", fontsize=6.2)

    # Inset showing exact alternating +/- boson/fermion excess for low Regge levels n = 0..5
    ax_in = ax1.inset_axes([0.07, 0.60, 0.43, 0.36])
    low = [r for r in samples if r["two_n"] <= 10]
    lx = [r["two_n"] / 2.0 for r in low]
    ly = [r["sign_a_n"] * r["log10_abs_a_n"] for r in low]
    lcols = [OI_BLUE if r["sign_a_n"] > 0 else OI_VERMILION for r in low]
    ax_in.bar(lx, ly, width=0.36, color=lcols, edgecolor="none")
    ax_in.axhline(0.0, color="black", lw=0.7)
    ax_in.set_xlim(-0.4, 5.4)
    ax_in.set_ylim(-17.5, 17.5)
    ax_in.set_xticks([0, 1, 2, 3, 4, 5])
    ax_in.tick_params(labelsize=6.0, pad=1.5)
    ax_in.set_xlabel("n (inset: signed log10)", fontsize=6.0, labelpad=1.5)
    ax_in.set_facecolor("white")
    ax_in.grid(True, alpha=0.2)

    # Panel b: 120-digit Schwinger proper-time cancellation vs hard truncation and detuned control
    abel = b1a["so16_10d_tower"]["abel_reg_str_m0_at_t2_grid"]
    t2s = [r["t2"] for r in abel]
    peaks = [r["log10_peak_term"] for r in abel]
    sums = [math.log10(abs(r["sum"])) for r in abel]
    cancs = [r["cancel_decades"] for r in abel]

    ax2.plot(t2s, peaks, "o-", color=OI_VERMILION, lw=1.5, ms=4.5, label="Peak level term log10 max |a_n q^n|")
    ax2.plot(t2s, sums, "s-", color=OI_BLUE, lw=1.5, ms=4.5, label="Net regulated sum log10 |g(tau_2)|")
    ax2.fill_between(t2s, sums, peaks, color=OI_SKY, alpha=0.22, label=f"Cancellation (up to {max(cancs):.1f} dex)")
    det_l10 = b1a["detuned_control"]["log10_abs_str_m0_detuned"]
    ax2.scatter([0.08], [det_l10], color=OI_PURPLE, marker="D", s=45, zorder=6, label=f"Detuned control (delta=1e-3: {det_l10:.1f})")
    ax2.invert_xaxis()
    ax2.set_xlabel("Schwinger modular parameter tau_2 (UV -> right)")
    ax2.set_ylabel("log10 magnitude (120-digit mpmath)")
    ax2.set_ylim(0, 44)
    ax2.legend(loc="upper left", fontsize=6.3)
    return fig


def _draw_fig2(b1a: dict):
    """Figure 2: UV vs IR vacuum-energy separation on C1a-N1 and EFT decoupling suppression."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.65), layout="constrained")
    _panel(ax1, "a")
    _panel(ax2, "b")

    # Panel a: Vacuum energy budget in decades above rho_Lambda_obs = 2.51e-47 GeV^4
    m4 = b1a["modular_4d_c1a_n1_tower"]
    ir = b1a["ir_ssb_separation"]
    labels = [
        "GR Planck cutoff\n(W49 baseline)",
        "4D C^inf UV 1-loop\n(a_0 = -129)",
        "PQ SSB rung\n(1e12 GeV, W49)",
        "PQ R5 tree\n(f_a=1.90e11)",
        "Singlet S SSB\n(1e10 GeV)",
        "EW Higgs SSB\n(246.2 GeV)",
        "QCD chiral\n(0.15 GeV)",
    ]
    vals = [
        DESIGN["constants"]["gr_overshoot_MP_log10"],
        m4["log10_rho_uv_cinf_over_rhoL"],
        ir["log10_total_ir_leak_over_rhoL"],
        ir["pq_r5_fa_log10_over_rhoL"],
        ir["rungs"][2]["log10_abs_over_rhoL"],
        ir["ew_only_log10_over_rhoL"],
        ir["qcd_only_log10_over_rhoL"],
    ]
    colors = [OI_GREY, OI_BLUE, OI_VERMILION, OI_ORANGE, OI_PURPLE, OI_SKY, OI_GREEN]
    y = np.arange(len(labels))
    bars = ax1.barh(y, vals, color=colors, height=0.62, edgecolor="white", lw=0.6)
    ax1.axvline(0.0, color="black", lw=1.0, ls="--")
    for b, v in zip(bars, vals):
        ax1.text(v + 1.8, b.get_y() + b.get_height() / 2.0, f"+{v:.1f}", va="center", ha="left", fontsize=7.0)
    ax1.set_yticks(y, labels, fontsize=7.0)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 142)
    ax1.set_xlabel("log10(|Delta rho| / rho_Lambda,obs) [decades]")

    # Panel b: EFT decoupling suppression log10(v_i^2 / Lambda_sp^2) vs IR leak
    rungs = ir["rungs"]
    r_names = ["QCD\n(0.15 GeV)", "EW\n(246 GeV)", "Singlet S\n(1e10 GeV)", "PQ\n(1e12 GeV)"]
    dec_l10 = [math.log10(r["decoupling_v2_over_Lsp2"]) for r in rungs]
    leak_l10 = [r["log10_abs_over_rhoL"] for r in rungs]
    ax2.scatter(dec_l10, leak_l10, s=65, c=[OI_GREEN, OI_SKY, OI_PURPLE, OI_VERMILION], edgecolor="black", lw=0.7, zorder=5)
    offsets = [(1.8, -1.5), (1.8, -5.5), (-12.5, -7.5), (-11.5, 1.5)]
    for x, yv, txt, (dx, dy) in zip(dec_l10, leak_l10, r_names, offsets):
        ax2.annotate(txt, (x, yv), xytext=(x + dx, yv + dy), fontsize=6.9,
                     arrowprops={"arrowstyle": "-", "color": OI_GREY, "lw": 0.7})
    ax2.axvline(-8.0, color=OI_GREY, ls=":", lw=1.0, label="Decoupling threshold 1e-8")
    ax2.axhline(0.0, color="black", ls="--", lw=1.0, label="Observed rho_Lambda (0 dex)")
    ax2.set_xlabel("log10(v_IR^2 / Lambda_sp^2) [UV-IR EFT suppression]")
    ax2.set_ylabel("Post-inflationary IR leak [decades above rho_Lambda]")
    ax2.set_xlim(-38, -2)
    ax2.set_ylim(-6, 106)
    ax2.legend(loc="lower right", fontsize=6.6)
    return fig


def _draw_fig3(b1b: dict):
    """Figure 3: Type II_1 / k_dS models in the DESI DR2 (w0, wa) plane and BAO+Planck Delta chi^2."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.8), layout="constrained")
    _panel(ax1, "a")
    _panel(ax2, "b")

    # Panel a: (w0, wa) plane with published DESI DR2 + CMB + {Pantheon+, Union3, DESY5} 1-sigma & 2-sigma ellipses
    pub_specs = DESIGN["b1b"]["desi_dr2_published_projections"]
    ell_cfg = [
        ("DESI_CMB_PantheonPlus", "DESI+CMB+Pantheon+", OI_SKY),
        ("DESI_CMB_Union3", "DESI+CMB+Union3", OI_ORANGE),
        ("DESI_CMB_DESY5", "DESI+CMB+DESY5", OI_GREEN),
    ]
    for key, lbl, col in ell_cfg:
        sp = pub_specs[key]
        s0, sa, rho = sp["w0_sigma"], sp["wa_sigma"], sp["rho_w0_wa"]
        cov = np.array([[s0 * s0, rho * s0 * sa], [rho * s0 * sa, sa * sa]])
        evals, evecs = np.linalg.eigh(cov)
        angle = math.degrees(math.atan2(evecs[1, 1], evecs[0, 1]))
        for level_chi2, alpha, ls in ((2.30, 0.25, "-"), (6.18, 0.10, "--")):
            w = 2.0 * math.sqrt(level_chi2 * evals[1])
            h = 2.0 * math.sqrt(level_chi2 * evals[0])
            e = patches.Ellipse((sp["w0_mean"], sp["wa_mean"]), w, h, angle=angle,
                                facecolor=col, edgecolor=col, alpha=alpha, lw=1.1, ls=ls)
            ax1.add_patch(e)
            e_edge = patches.Ellipse((sp["w0_mean"], sp["wa_mean"]), w, h, angle=angle,
                                     facecolor="none", edgecolor=col, lw=1.1, ls=ls,
                                     label=lbl if level_chi2 == 2.30 else None)
            ax1.add_patch(e_edge)

    ax1.axvline(-1.0, color=OI_GREY, ls=":", lw=0.9)
    ax1.axhline(0.0, color=OI_GREY, ls=":", lw=0.9)

    ms = b1b["models"]
    pts = [
        ("H1_rigid_II1_kdS", "H1 rigid II_1 / LCDM", OI_GREY, "s", (0.04, -0.22)),
        ("H2b_running_vacuum_RVM", "H2b RVM", OI_PURPLE, "P", (-0.30, -0.22)),
        ("H3_future_event_HDE_c1", "H3 HDE (c=1)", OI_VERMILION, "o", (0.04, 0.06)),
        ("H3b_future_event_HDE_free", "H3b HDE (free)", OI_VERMILION, "^", (-0.11, -0.23)),
        ("H4_granda_oliveros_noEDE", "H4 Granda-Oliveros", OI_BLUE, "D", (0.05, 0.07)),
        ("H6_barrow_HDE", "H6 Barrow HDE", OI_ORANGE, "v", (0.05, 0.12)),
    ]
    for k, lbl, col, mk, (dx, dy) in pts:
        w0, wa = ms[k]["w0"], ms[k]["wa"]
        ax1.scatter([w0], [wa], color=col, marker=mk, s=48, edgecolor="black", lw=0.6, zorder=6)
        ax1.annotate(lbl, (w0, wa), xytext=(w0 + dx, wa + dy), fontsize=6.4,
                     arrowprops={"arrowstyle": "-", "color": OI_GREY, "lw": 0.6})

    ax1.text(-0.56, 0.56, "HDE / Barrow quadrant\n(w_a > 0: wrong sign)", fontsize=6.5, color=OI_VERMILION, ha="center")
    ax1.annotate(
        "DESI DR2 preferred\n(w_0 > -1, w_a < 0)",
        xy=(-0.67, -0.78),
        xytext=(-0.54, -0.25),
        fontsize=6.4,
        color=OI_GREEN,
        ha="center",
        arrowprops={"arrowstyle": "->", "color": OI_GREEN, "lw": 0.8},
    )
    ax1.set_xlim(-1.38, -0.35)
    ax1.set_ylim(-1.95, 0.88)
    ax1.set_xlabel("Present equation of state w_0")
    ax1.set_ylabel("Evolution parameter w_a")
    ax1.legend(loc="lower left", fontsize=6.1)

    # Panel b: Delta chi^2 on 13-pt DESI DR2 BAO+Planck & DESI+CMB+DESY5 projection
    short = [
        ("H1_rigid_II1_kdS", "H1 rigid II_1"),
        ("H2b_running_vacuum_RVM", "H2b RVM"),
        ("H4_granda_oliveros_noEDE", "H4 Granda-Oliv."),
        ("H6_barrow_HDE", "H6 Barrow HDE"),
        ("H3b_future_event_HDE_free", "H3b HDE free"),
        ("H3_future_event_HDE_c1", "H3 HDE c=1"),
        ("H5_ckn_II1_grav", "H5 CKN GRAV"),
        ("H2_hubble_horizon_tracking", "H2 Hubble H^2"),
    ]
    y = np.arange(len(short))
    bao_v = [ms[k]["T5_delta_chi2_bao_planck"] for k, _ in short]
    d5_v = [ms[k]["desi_proj_dchi2"]["DESI_CMB_DESY5"] for k, _ in short]
    ax2.barh(y - 0.18, bao_v, height=0.34, color=OI_BLUE, label="DESI DR2 BAO+Planck (13-pt)")
    ax2.barh(y + 0.18, d5_v, height=0.34, color=OI_VERMILION, label="DESI+CMB+DESY5 (2D proj.)")
    ax2.axvline(5.991, color="black", ls="--", lw=1.0, label="95% CL gate (5.991)")
    ax2.set_xscale("log")
    ax2.set_xlim(1.0, 3500.0)
    ax2.set_yticks(y, [lbl for _, lbl in short], fontsize=7.0)
    ax2.invert_yaxis()
    ax2.set_xlabel("Delta chi^2 relative to CPL (log scale)")
    ax2.legend(loc="upper right", fontsize=6.2)
    return fig


def _draw_fig4(b1a_sum: dict, b1b_sum: dict, b1b: dict):
    """Figure 4: Combined Boundary 1 obstruction scorecard across W2 tests (T1..T5) and W4 traps."""
    fig, ax = plt.subplots(1, 1, figsize=(7.6, 3.85), layout="constrained")

    models = DESIGN["b1b"]["required_models"]
    row_labels = [
        "H1 rigid Type II_1 (k_dS)",
        "H2 Hubble horizon (H^2)",
        "H2b Running Vacuum (RVM)",
        "H3 Li HDE (c = 1)",
        "H3b Li HDE (c free)",
        "H4 Granda-Oliveros (no EDE)",
        "H5 Type II_1 CKN (GRAV)",
        "H5b Type II_1 CKN (UNIV)",
        "H6 Barrow fractal HDE",
    ]
    col_labels = [
        "T1\ng-2",
        "T2\nCasimir",
        "T3\nMICROSCOPE",
        "T4\nLocality/W26",
        "T5\nBAO+Planck",
        "DESI+SN\n(<=2 sig)",
        "Grav.\nloop",
        "Eternal\ninfl.",
        "Non-circ.\n(n_fit=0)",
    ]
    ax.grid(False)
    for r_i, mkey in enumerate(models):
        mr = b1b_sum["models"][mkey]
        raw = b1b["models"][mkey]
        cells = [
            mr["T1_pass"],
            mr["T2_pass"],
            mr["T3_pass"],
            mr["T4_pass"],
            mr["T5_bao_pass"],
            mr["T5_published_all_2sigma"],
            not raw["graviton_trap_fires"],
            not raw["eternal_inflation_trap_fires"],
            not raw["non_circularity_trap_fires"],
        ]
        for c_i, ok in enumerate(cells):
            col = OI_GREEN if ok else OI_VERMILION
            ax.add_patch(
                patches.Rectangle((c_i - 0.45, r_i - 0.40), 0.90, 0.80, facecolor=col, alpha=0.88, edgecolor="white", lw=0.8)
            )
            txt = "PASS" if ok else "FAIL"
            ax.text(c_i, r_i, txt, ha="center", va="center", color="white", fontsize=6.8, weight="bold")

    ax.axvline(5.5, color="black", lw=1.6)
    ax.set_xlim(-0.5, len(col_labels) - 0.5)
    ax.set_ylim(-0.5, len(models) - 0.5)
    ax.invert_yaxis()
    ax.set_xticks(range(len(col_labels)), col_labels, fontsize=7.2)
    ax.set_yticks(range(len(models)), row_labels, fontsize=7.4)
    ax.set_xlabel(
        "Left: W2 / DESI DR2 tests  |  Right: W4 structural traps (9/9 models fire 3/3 traps; B1a partially scoped, B1b obstructed)",
        fontsize=7.3,
    )
    return fig


def build_all(check_only: bool = False) -> dict:
    _theme()
    b1a = parse((RESULTS / "b1a_misaligned_susy.json").read_bytes())
    b1b = parse((RESULTS / "b1b_holographic_desi.json").read_bytes())
    b1a_sum = verify_b1a(b1a)
    b1b_sum = verify_b1b(b1b)

    if check_only:
        saved = parse((RESULTS / "figure_data.json").read_bytes())
        verify_figure_data(saved, b1a_sum, b1b_sum, root=HERE)
        # Re-check pdffonts & pdfimages live on every PDF
        for row in saved["figures"]:
            pdf_p = HERE / row["pdf"]
            fonts, n_imgs = _inspect_pdf(pdf_p)
            require(fonts == row["embedded_fonts"], f"font list drift in {row['basename']}")
            require(n_imgs == 0, f"raster image detected in {row['basename']}")
        return saved

    fig_rows = [
        _save_fig(_draw_fig1(b1a), "fig1_b1a_misaligned_susy_tower"),
        _save_fig(_draw_fig2(b1a), "fig2_b1a_uv_ir_vacuum_separation"),
        _save_fig(_draw_fig3(b1b), "fig3_b1b_holographic_desi_w0wa"),
        _save_fig(_draw_fig4(b1a_sum, b1b_sum, b1b), "fig4_b1_obstruction_scorecard"),
    ]
    fig_data = {
        "schema": DESIGN["schema"],
        "figures": fig_rows,
        "b1a_anchors": {
            "log10_rho_uv_cinf_over_rhoL": b1a_sum["log10_rho_uv_cinf_over_rhoL"],
            "log10_total_ir_leak_over_rhoL": b1a_sum["log10_total_ir_leak_over_rhoL"],
            "max_decoupling_ratio_v2_over_Lsp2": b1a_sum["max_decoupling_ratio_v2_over_Lsp2"],
            "C_tot_10d": b1a_sum["C_tot_10d"],
            "C_eff_4d": b1a_sum["C_eff_4d"],
        },
        "b1b_anchors": {
            "max_w2_tests_passed": b1b_sum["max_w2_tests_passed"],
            "min_w4_traps_fired": b1b_sum["min_w4_traps_fired"],
            "model_w0_wa_dchi2": {
                mn: {
                    "w0": mr["w0"],
                    "wa": mr["wa"],
                    "T5_delta_chi2_bao_planck": mr["T5_delta_chi2_bao_planck"],
                    "w2_tests_passed": mr["w2_tests_passed"],
                    "w4_traps_fired": mr["w4_traps_fired"],
                }
                for mn, mr in b1b_sum["models"].items()
            },
        },
    }
    finite_tree(fig_data, no_null=True)
    verify_figure_data(fig_data, b1a_sum, b1b_sum, root=HERE)
    (RESULTS / "figure_data.json").write_text(
        json.dumps(fig_data, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    return fig_data


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify saved figures, Arial fonts, 0 PDF raster images, and figure_data.json")
    args = parser.parse_args()
    doc = build_all(check_only=args.check)
    verb = "Verified" if args.check else "Generated and verified"
    print(f"{verb} {len(doc['figures'])} Arial-only vector figures (0 PDF raster images, 300-dpi PNGs, anchored to B1a/B1b).")


if __name__ == "__main__":
    main()
