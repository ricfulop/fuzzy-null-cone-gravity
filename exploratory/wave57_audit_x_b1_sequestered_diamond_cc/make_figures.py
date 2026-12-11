"""Generate two publication-grade Arial-only zero-raster vector figures (PDF + SVG + 300-dpi PNG)."""

from hashlib import sha256
import json
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"

# Colorblind-safe Okabe-Ito palette
C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_GOLD = "#E69F00"
C_DARK = "#222222"
C_GRAY = "#666666"


def configure_arial_style():
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.default": "regular",
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.0,
            "axes.linewidth": 0.9,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )


def verify_and_hash_figure(stem):
    pdf = FIG_DIR / f"{stem}.pdf"
    svg = FIG_DIR / f"{stem}.svg"
    png = FIG_DIR / f"{stem}.png"

    font_lines = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
    fonts = [row.split()[0].split("+")[-1] for row in font_lines if row.strip()]
    assert fonts and all("Arial" in row and "TrueType" in row for row in font_lines if row.strip()), font_lines

    img_lines = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
    assert not any(row.strip() for row in img_lines), img_lines

    svg_text = svg.read_text(encoding="utf-8")
    assert "Arial" in svg_text and "<image" not in svg_text

    from PIL import Image
    with Image.open(png) as im:
        dpi = tuple(float(x) for x in im.info["dpi"])
        size = tuple(im.size)
        assert all(abs(d - 300.0) < 0.05 for d in dpi), dpi

    return {
        "fonts": fonts,
        "pdf_rasters": 0,
        "svg_has_image": False,
        "png_size": list(size),
        "png_dpi": list(dpi),
        "sha256": {
            "pdf": sha256(pdf.read_bytes()).hexdigest(),
            "svg": sha256(svg.read_bytes()).hexdigest(),
            "png": sha256(png.read_bytes()).hexdigest(),
        },
    }


def make_figure1_canonical_vs_cpl(p3):
    """Figure 1: Uncapped canonical scalar vs CPL fit and 4096-Sobol truncation bias (DESY5+DESI)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.3), gridspec_kw={"width_ratios": [1.15, 1.0]})

    # Panel A: DESY5+DESI Delta chi^2 comparison across canonical scalar models vs CPL
    d3a = p3["stress_3a_uncapped_and_cosine"]["DESY5"]
    lcdm = d3a["lcdm_chi2"]
    cpl_dc = d3a["cpl_chi2"] - lcdm
    pr141_dc = d3a["pr141_capped_thawing_chi2"] - lcdm

    labels = [
        "PR 141 Thawing\n(m/H0=1, f<=1)",
        "Quad m/H0=1.0\n(uncapped, Vb>0)",
        "Quad m/H0=0.5\n(AdS Vb=-1.84)",
        "Cosine Hilltop\n(PNGB Vb=0)",
        "Cosine Hilltop\n(AdS Vb=-9.10)",
        "CPL Phantom\n(w0, wa free)",
    ]
    q10 = next(r for r in d3a["quadratic_mass_scan"] if r["m_over_H0"] == 1.0)["unconstrained_opt"]["delta_chi2"]
    q05 = next(r for r in d3a["quadratic_mass_scan"] if r["m_over_H0"] == 0.5)["unconstrained_opt"]["delta_chi2"]
    cpos = d3a["cosine_positive_Vbase_opt"]["delta_chi2"]
    cads = d3a["cosine_ads_offset_Vbase_opt"]["delta_chi2"]

    vals = [pr141_dc, q10, q05, cpos, cads, cpl_dc]
    colors = [C_GRAY, C_SKY, C_BLUE, C_GREEN, C_GOLD, C_ORANGE]
    y_pos = np.arange(len(labels))

    bars = ax1.barh(y_pos, vals, color=colors, height=0.62, edgecolor=C_DARK, linewidth=0.7)
    ax1.axvline(cpl_dc, color=C_ORANGE, linestyle="--", linewidth=1.1, alpha=0.85)
    ax1.axvline(0.0, color=C_DARK, linewidth=0.8)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels)
    ax1.invert_yaxis()
    ax1.set_xlabel("Delta chi^2 relative to flat LCDM / rigid (DESI DR2 + DESY5)")
    ax1.set_title("A. Canonical Ghost-Free Scalars (w >= -1) vs CPL", fontweight="bold", pad=10)
    ax1.set_xlim(-17.2, 0.8)
    ax1.grid(axis="x", linestyle=":", alpha=0.45)

    for bar, val in zip(bars, vals):
        gap = val - cpl_dc
        txt = f"{val:.2f}" if abs(gap) < 1e-3 else f"{val:.2f} (+{gap:.2f})"
        ax1.text(val + 0.30, bar.get_y() + bar.get_height() / 2.0, txt, va="center", ha="left", fontsize=8.0, color="white", fontweight="bold")

    ax1.text(cpl_dc + 0.15, 0.15, "CPL min\n(-14.14)", color=C_ORANGE, fontsize=7.8, va="top", ha="left", fontweight="bold")

    # Panel B: 4096-Sobol boundary-truncation bias on rd_om_DESY5 thawing (capped f<=1 vs uncapped f<=10)
    p3c = p3["stress_3c_posterior_audit"]
    cap = p3c["capped_frac_le_1"]["intervals_68"]
    unc = p3c["uncapped_frac_le_10"]["intervals_68"]

    # Plot coupled theta*+r_d Delta chi^2 shift AND 4096-Sobol (w0, wa) 68% error bars cleanly!
    # Use Panel B for the 4096-Sobol (w0, wa) 68% credible box + coupled theta*+r_d comparison inset?
    # Better: dedicated crisp (w0, wa) plane showing PR 141 capped 68% box vs Uncapped 4096-Sobol 68% box + Cosine/CPL points!
    w0_c, wa_c = cap["w0"], cap["wa"]
    w0_u, wa_u = unc["w0"], unc["wa"]

    ax2.errorbar(
        [w0_c["q50"]],
        [wa_c["q50"]],
        xerr=[[w0_c["q50"] - w0_c["q16"]], [w0_c["q84"] - w0_c["q50"]]],
        yerr=[[wa_c["q50"] - wa_c["q16"]], [wa_c["q84"] - wa_c["q50"]]],
        fmt="s",
        color=C_GRAY,
        capsize=4,
        markersize=6.5,
        linewidth=1.8,
        label="Thawing f <= 1 cap (ESS 922)",
    )
    ax2.errorbar(
        [w0_u["q50"]],
        [wa_u["q50"]],
        xerr=[[w0_u["q50"] - w0_u["q16"]], [w0_u["q84"] - w0_u["q50"]]],
        yerr=[[wa_u["q50"] - wa_u["q16"]], [wa_u["q84"] - wa_u["q50"]]],
        fmt="o",
        color=C_BLUE,
        capsize=4,
        markersize=7.0,
        linewidth=2.0,
        label="Thawing uncapped (ESS 2027)",
    )

    # Mark cosine hilltop optima and CPL best fit on DESY5+DESI
    cp_bf = d3a["cosine_positive_Vbase_opt"]["best_fit"]
    ca_bf = d3a["cosine_ads_offset_Vbase_opt"]["best_fit"]
    cpl_bf = p3["baseline_rebuild"]["fits"]["rd_om_DESY5"]["cpl"]["best_fit"]
    ax2.scatter([cp_bf[2]], [cp_bf[3]], marker="^", s=70, color=C_GREEN, edgecolor=C_DARK, zorder=5, label="Cosine PNGB (Vb = 0)")
    ax2.scatter([ca_bf[2]], [ca_bf[3]], marker="D", s=62, color=C_GOLD, edgecolor=C_DARK, zorder=5, label="Cosine AdS (Vb < 0)")
    ax2.scatter([cpl_bf[2]], [cpl_bf[3]], marker="*", s=130, color=C_ORANGE, edgecolor=C_DARK, zorder=6, label="CPL best fit (DESY5)")
    ax2.scatter([-1.0], [0.0], marker="x", s=65, color=C_DARK, linewidths=1.8, zorder=5, label="Flat LCDM / rigid")

    ax2.annotate(
        "Cap cuts >57% of\nposterior (w0 +0.032,\nwa width 2.18x)",
        xy=(w0_u["q50"], wa_u["q50"]),
        xytext=(-1.01, -0.42),
        fontsize=7.8,
        color=C_BLUE,
        arrowprops={"arrowstyle": "->", "color": C_BLUE, "lw": 1.0},
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#F2F7FB", "edgecolor": C_BLUE, "lw": 0.7},
    )

    ax2.set_xlim(-1.02, -0.74)
    ax2.set_ylim(-0.84, 0.08)
    ax2.set_xlabel("Effective w0 (z = 0)")
    ax2.set_ylabel("Effective wa (z = 0 tangent)")
    ax2.set_title("B. 4096-Sobol Truncation Bias & Scalar Trajectory", fontweight="bold", pad=10)
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC")

    fig.tight_layout(w_pad=2.2)
    for ext in ("pdf", "svg"):
        fig.savefig(FIG_DIR / f"canonical_scalar_vs_cpl.{ext}")
    fig.savefig(FIG_DIR / "canonical_scalar_vs_cpl.png", dpi=300)
    plt.close(fig)


def make_figure2_orbifold_diamond(p2, p3):
    """Figure 2: Asymmetric/chiral orbifold mod-8 breaking vs mod-2 barrier + S1/S3b audit probes."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.3), gridspec_kw={"width_ratios": [1.1, 1.0]})

    # Panel A: Massless supertrace a0 and mod-8 / mod-2 barriers across Narain shifts vs Chiral Z3/Z2 orbifolds
    orb = p2["asymmetric_orbifold_stress_test"]["chiral_models"]
    m_z3a_gen = next(m for m in orb if m["name"] == "Z3_chiral_A_generic_T5")
    m_z3a_5e = next(m for m in orb if m["name"] == "Z3_chiral_A_5enh_T5")
    m_z3b = next(m for m in orb if m["name"] == "Z3_chiral_B_generic_T5")
    m_z2a = next(m for m in orb if m["name"] == "Z2_chiral_A_generic_T5")

    cats = [
        "10D SO(16)xSO(16)\nParent",
        "4D Z3 Narain\nShifts (17 cases)",
        "4D Chiral Z2-A\n(R^2=16, SS)",
        "4D Chiral Z3-B\n(R^2=36, SS)",
        "4D Chiral Z3-A\n(generic T5)",
        "4D Chiral Z3-A\n(5 enh. circles)",
        "Target C1a-N1\n(a0 = -129, ODD)",
    ]
    a0_vals = [-2112, -2016, m_z2a["a0"], m_z3b["a0"], m_z3a_gen["a0"], m_z3a_5e["a0"], -129]
    residues = ["0 mod 8", "0 mod 8", "0 mod 8", "0 mod 8", "2 mod 8", "6 mod 8", "1 mod 2 (ODD)"]
    cols = [C_GRAY, C_SKY, C_BLUE, C_BLUE, C_GREEN, C_GREEN, C_ORANGE]
    y = np.arange(len(cats))

    bars = ax1.barh(y, a0_vals, color=cols, height=0.60, edgecolor=C_DARK, linewidth=0.7)
    ax1.axvline(-129, color=C_ORANGE, linestyle="--", linewidth=1.1, alpha=0.85)
    ax1.axvline(0.0, color=C_DARK, linewidth=0.8)
    ax1.set_yticks(y)
    ax1.set_yticklabels(cats)
    ax1.invert_yaxis()
    ax1.set_xlim(-2550, 120)
    ax1.set_xlabel("Massless supertrace a0 = n_B(0) - n_F(0)")
    ax1.set_title("A. Chiral Orbifolds Break Mod-8 but Hit Mod-2 Wall", fontweight="bold", pad=10)
    ax1.grid(axis="x", linestyle=":", alpha=0.45)

    for bar, val, res, col in zip(bars, a0_vals, residues, cols):
        if val <= -1000:
            ax1.text(val + 35, bar.get_y() + bar.get_height() / 2.0, f"{val} ({res})", va="center", ha="left", fontsize=7.8, color="white", fontweight="bold")
        else:
            ax1.text(val - 35, bar.get_y() + bar.get_height() / 2.0, f"{val} ({res})", va="center", ha="right", fontsize=7.8, color=col, fontweight="bold")

    # Panel B: S3b physically coupled theta*+r_d vs PR 141 uncoupled theta (Delta chi^2 shifts across SN samples)
    coupled = p3["stress_3b_coupled_theta_rd"]["camb_calibrated_zdrag"]
    base = p3["baseline_rebuild"]["fits"]

    datasets = ["DESY5", "Union3", "PantheonPlus"]
    x = np.arange(len(datasets))
    w = 0.19

    thaw_unc = [base["theta_" + s]["thawing"]["delta_chi2"] for s in datasets]
    thaw_cpl = [coupled[s]["thawing"]["delta_chi2"] for s in datasets]
    cpl_unc = [base["theta_" + s]["cpl"]["delta_chi2"] for s in datasets]
    cpl_cpl = [coupled[s]["cpl"]["delta_chi2"] for s in datasets]

    ax2.bar(x - 1.5 * w, thaw_unc, width=w, color=C_SKY, edgecolor=C_DARK, lw=0.7, label="Thawing (PR 141 free r_d)")
    ax2.bar(x - 0.5 * w, thaw_cpl, width=w, color=C_BLUE, edgecolor=C_DARK, lw=0.7, label="Thawing (coupled r_d)")
    ax2.bar(x + 0.5 * w, cpl_unc, width=w, color=C_GOLD, edgecolor=C_DARK, lw=0.7, label="CPL (PR 141 free r_d)")
    ax2.bar(x + 1.5 * w, cpl_cpl, width=w, color=C_ORANGE, edgecolor=C_DARK, lw=0.7, label="CPL (coupled r_d)")

    ax2.axhline(0.0, color=C_DARK, linewidth=0.8)
    ax2.set_xticks(x)
    ax2.set_xticklabels(["DESY5\n(N=1829)", "Union3\n(N=22)", "Pantheon+\n(N=1590)"])
    ax2.set_ylabel("Delta chi^2 relative to rigid LCDM")
    ax2.set_ylim(-17.8, 1.2)
    ax2.set_title("B. Coupled theta* + r_d(wb, wm) Calibration Shift", fontweight="bold", pad=10)
    ax2.grid(axis="y", linestyle=":", alpha=0.45)

    for xi, (tu, tc, cu, cc) in enumerate(zip(thaw_unc, thaw_cpl, cpl_unc, cpl_cpl)):
        ax2.text(xi - 0.85 * w, tc - 0.35, f"{tc - tu:+.2f}", ha="center", va="top", fontsize=7.4, color=C_BLUE, fontweight="bold")
        ax2.text(xi + 1.55 * w, cc - 0.35, f"{cc - cu:+.2f}", ha="center", va="top", fontsize=7.4, color=C_ORANGE, fontweight="bold")

    ax2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC")

    fig.tight_layout(w_pad=2.2)
    for ext in ("pdf", "svg"):
        fig.savefig(FIG_DIR / f"orbifold_diamond_probes.{ext}")
    fig.savefig(FIG_DIR / "orbifold_diamond_probes.png", dpi=300)
    plt.close(fig)


def run():
    configure_arial_style()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    p2 = json.loads((ROOT / "results/probe2_s1_s2.json").read_text())
    p3 = json.loads((ROOT / "results/probe3_s3_cosmology.json").read_text())
    make_figure1_canonical_vs_cpl(p3)
    make_figure2_orbifold_diamond(p2, p3)
    manifest = {
        "canonical_scalar_vs_cpl": verify_and_hash_figure("canonical_scalar_vs_cpl"),
        "orbifold_diamond_probes": verify_and_hash_figure("orbifold_diamond_probes"),
    }
    (ROOT / "results/figures.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


if __name__ == "__main__":
    out = run()
    print("Figures PASS:", json.dumps(out, indent=2))
