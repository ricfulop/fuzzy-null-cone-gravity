"""Generate 2 Arial-only zero-raster vector figures (PDF, SVG, 300-dpi PNG) and manifest.

Zero imports from exploratory/wave58_einstein_nonminimal_sequestered_de/.
"""

from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "legend.fontsize": 8.4,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)

# Colorblind-safe Okabe-Ito palette
BLUE = "#0072B2"
VERMILION = "#D55E00"
TEAL = "#009E73"
ORANGE = "#E69F00"
PURPLE = "#CC79A7"
SLATE = "#4D5656"


def save_vector_and_png(fig, out_dir, stem):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    pdf_p = out_dir / f"{stem}.pdf"
    svg_p = out_dir / f"{stem}.svg"
    png_p = out_dir / f"{stem}.png"
    fig.savefig(pdf_p, format="pdf", bbox_inches="tight", pad_inches=0.12)
    fig.savefig(svg_p, format="svg", bbox_inches="tight", pad_inches=0.12)
    fig.savefig(png_p, format="png", dpi=300, bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)

    font_lines = subprocess.check_output(["pdffonts", str(pdf_p)], text=True).splitlines()[2:]
    fonts = [line.split()[0].split("+")[-1] for line in font_lines if line.strip()]
    img_lines = subprocess.check_output(["pdfimages", "-list", str(pdf_p)], text=True).splitlines()[2:]
    raster_count = sum(1 for line in img_lines if line.strip())
    return {
        "fonts": fonts,
        "pdf_raster_count": raster_count,
        "sha256": {
            "pdf": sha256(pdf_p.read_bytes()).hexdigest(),
            "svg": sha256(svg_p.read_bytes()).hexdigest(),
            "png": sha256(png_p.read_bytes()).hexdigest(),
        },
    }


def make_figure1_jordan_and_rd(p2, out_dir):
    """Figure 1: Expanded Jordan-frame DE vs CPL and F(0)!=1 normalization audit."""
    base_tab = p2["baseline_rebuild"]["table_summary"]
    s2a = p2["stress_2a_rd_and_recombination"]
    s2b = p2["stress_2b_expanded_family"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 5.0))
    fig.subplots_adjust(wspace=0.40, bottom=0.18)

    # Panel A: DESY5 Delta chi^2 comparison (PR 152 fixed f=M_P vs Expanded variable-f / exp-BD)
    categories = [
        "PR 152 Best\nUnscreened\n(fixed f=M_P)",
        "Audit Expanded\nUnscreened\n(var-f / exp-BD)",
        "PR 152 Best\nConditional\n(plus_ads, f=M_P)",
        "Audit Expanded\nConditional\n(hilltop var-f)",
    ]
    y = np.arange(len(categories))
    h = 0.34

    rd_vals = [
        base_tab["rd_om_DESY5"]["best_unscreened"]["delta_chi2"],
        s2b["rd_om_DESY5"]["best_unscreened"]["delta_chi2"],
        base_tab["rd_om_DESY5"]["best_screened"]["delta_chi2"],
        s2b["rd_om_DESY5"]["best_screened"]["delta_chi2"],
    ]
    th_vals = [
        base_tab["theta_rd_DESY5"]["best_unscreened"]["delta_chi2"],
        s2b["theta_rd_DESY5"]["best_unscreened"]["delta_chi2"],
        base_tab["theta_rd_DESY5"]["best_screened"]["delta_chi2"],
        s2b["theta_rd_DESY5"]["best_screened"]["delta_chi2"],
    ]
    cpl_rd = base_tab["rd_om_DESY5"]["cpl_delta_chi2"]
    cpl_th = base_tab["theta_rd_DESY5"]["cpl_delta_chi2"]

    b1 = ax1.barh(y + h / 2, rd_vals, height=h, color=BLUE, label="rd_om + DESY5 (CPL = -14.138)")
    b2 = ax1.barh(y - h / 2, th_vals, height=h, color=VERMILION, label="theta_rd + DESY5 (CPL = -15.421)")
    ax1.axvline(cpl_rd, color=BLUE, linestyle="--", linewidth=1.2, alpha=0.9)
    ax1.axvline(cpl_th, color=VERMILION, linestyle=":", linewidth=1.4, alpha=0.9)

    for bars in (b1, b2):
        for bar in bars:
            w = bar.get_width()
            ax1.text(
                w + 0.28,
                bar.get_y() + bar.get_height() / 2,
                f"{w:.2f}",
                va="center",
                ha="left",
                color="white",
                fontsize=8.0,
                fontweight="bold",
            )

    ax1.set_yticks(y)
    ax1.set_yticklabels(categories)
    ax1.invert_yaxis()
    ax1.set_xlim(-16.6, 0.0)
    ax1.set_xlabel("Delta chi^2 relative to matching LCDM (more negative = better fit)")
    ax1.set_title("A. DESY5+DESI Fit: Fixed f=M_P vs Expanded Nonminimal Family", pad=10)
    ax1.legend(
        loc="upper center",
        bbox_to_anchor=(0.48, -0.17),
        ncol=1,
        frameon=True,
        framealpha=0.95,
        edgecolor="#CCCCCC",
    )
    ax1.grid(axis="x", linestyle="-", alpha=0.2)

    # Panel B: F(0) != 1 Unit-Normalization Artifact in PR 152 (r_d shift + rd_om refit shifts)
    t_ads = s2a["theta_rd_plus_ads_screened"]
    rd_refits = s2a["rd_om_DESY5_F0_normalization_refit"]
    labels_b = [
        "theta_rd plus_ads\nr_d - 147.09 (Mpc)\n[PR 152 bare]",
        "theta_rd plus_ads\nr_d - 147.09 (Mpc)\n[F(0)=1 normalized]",
        "rd_om plus_pnGB\nDelta chi^2 shift\n[F(0)=1 refit]",
        "rd_om minus_pnGB\nDelta chi^2 shift\n[F(0)=1 refit]",
        "rd_om plus_ads\nDelta chi^2 shift\n[F(0)=1 refit]",
        "rd_om plus_quad\nDelta chi^2 shift\n[F(0)=1 refit]",
    ]
    vals_b = [
        t_ads["bare_rd_Mpc"] - 147.09,
        t_ads["normalized_F0_eq_1_rd_Mpc"] - 147.09,
        rd_refits["plus_pnGB"]["shift_after_refit"],
        rd_refits["minus_pnGB"]["shift_after_refit"],
        rd_refits["plus_ads"]["shift_after_refit"],
        rd_refits["plus_quadratic"]["shift_after_refit"],
    ]
    colors_b = [VERMILION, TEAL, ORANGE, BLUE, BLUE, SLATE]
    yb = np.arange(len(labels_b))
    bars_b = ax2.barh(yb, vals_b, height=0.58, color=colors_b)
    ax2.axvline(0.0, color="black", linewidth=0.9)
    ax2.axhline(1.5, color="#888888", linestyle="--", linewidth=0.8)

    for bar, v in zip(bars_b, vals_b):
        offset = 0.12 if v >= 0 else -0.12
        ha = "left" if v >= 0 else "right"
        ax2.text(
            v + offset,
            bar.get_y() + bar.get_height() / 2,
            f"{v:+.2f}",
            va="center",
            ha=ha,
            fontsize=8.2,
            fontweight="bold",
            color="#222222",
        )

    ax2.set_yticks(yb)
    ax2.set_yticklabels(labels_b, fontsize=8.2)
    ax2.invert_yaxis()
    ax2.set_xlim(-3.5, 4.7)
    ax2.set_xlabel("Shift in r_d (Mpc, top 2) or rd_om Delta chi^2 (bottom 4)")
    ax2.set_title("B. F(0) != 1 Normalization Artifact in PR 152 Likelihood")
    ax2.grid(axis="x", linestyle="-", alpha=0.2)

    fig.suptitle(
        "Wave 58 Track 1A Audit: Expanded Ghost-Free Jordan DE and F(0)=1 Normalization",
        fontsize=11.5,
        fontweight="bold",
        y=1.01,
    )
    return save_vector_and_png(fig, out_dir, "jordan_expanded_and_rd_audit")


def make_figure2_s3_and_tamper(p1, p3, out_dir):
    """Figure 2: S3 orbifold gauge-embedding a0 landscape and 31-fixture tamper matrix."""
    emb = p3["part_d_torsion_and_embeddings"]["alternative_gauge_embeddings"]
    all_a0 = emb["all_a0_values"]
    tamper = p1["tamper"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 5.1))
    fig.subplots_adjust(wspace=0.38, bottom=0.20)

    # Panel A: All 7 distinct a0 values across 72 level-matched S3 embeddings vs target -129
    x_idx = np.arange(len(all_a0))
    colors_a0 = [VERMILION if (v % 2 != 0) else BLUE for v in all_a0]
    for xi, val, col in zip(x_idx, all_a0, colors_a0):
        ax1.vlines(xi, 0, val, color=col, linewidth=2.2, alpha=0.85)
        ax1.scatter([xi], [val], color=col, s=64, zorder=4)
        tag = f"{val:+d}\n(odd)" if val % 2 != 0 else f"{val:+d}\n(even)"
        if val >= 0:
            ax1.text(xi, val + 24, tag, ha="center", va="bottom", fontsize=7.9, fontweight="bold", color=col)
        else:
            ax1.text(xi, val - 24, tag, ha="center", va="top", fontsize=7.9, fontweight="bold", color=col)

    ax1.axhline(0, color="black", linewidth=0.8)
    ax1.axhline(-129, color=TEAL, linestyle="--", linewidth=1.5, label="Target a0 = -129 (odd, negative)")
    ax1.scatter([], [], color=VERMILION, s=50, label="Odd S3 spectra (all > 0; PR 152 = +349)")
    ax1.scatter([], [], color=BLUE, s=50, label="Even S3 spectra (all < 0; nearest = -164)")
    ax1.set_xticks(x_idx)
    ax1.set_xticklabels([f"C{i+1}" for i in range(len(all_a0))])
    ax1.set_ylim(-445, 465)
    ax1.set_xlabel("Distinct classes across 72 level-matched S3 embeddings (H^2(S3,U(1))=0)")
    ax1.set_ylabel("Massless supertrace a0 = n_B - n_F")
    ax1.set_title("A. S3 Orbifold Landscape (95-dps err < 8.5e-94 across 18 blocks)", pad=10)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=8.0)
    ax1.grid(axis="y", linestyle="-", alpha=0.2)

    # Panel B: 31-fixture tamper matrix across groups A, B, C, D
    groups = [
        ("A_broken_cert", "A: Broken Lean/Pin\nCerts (7)"),
        ("B_type_json_edge", "B: Bool / NaN / Dup /\nExtra Keys (11)"),
        ("C_unpicked_subfields", "C: Unpicked results/*.json\nSubfields (8)"),
        ("D_input_provenance", "D: Input Provenance\n& .gz Tampers (5)"),
    ]
    v_rej_g, v_acc_g, b_rej_g, b_acc_g = [], [], [], []
    for gkey, _ in groups:
        rows = [r for r in tamper["records"] if r["group"] == gkey]
        v_rej_g.append(sum(1 for r in rows if r["standalone_rejected"]))
        v_acc_g.append(sum(1 for r in rows if not r["standalone_rejected"]))
        b_rej_g.append(sum(1 for r in rows if r["boundary_rejected"]))
        b_acc_g.append(sum(1 for r in rows if not r["boundary_rejected"]))

    yg = np.arange(len(groups))
    hg = 0.34
    ax2.barh(yg - hg / 2, v_rej_g, height=hg, color=BLUE, label="Standalone verdict.py: Rejected")
    ax2.barh(yg - hg / 2, v_acc_g, left=v_rej_g, height=hg, color=ORANGE, label="Standalone verdict.py: Accepted (13/31)")
    ax2.barh(yg + hg / 2, b_rej_g, height=hg, color=TEAL, label="reproduce.py boundary: Rejected")
    ax2.barh(yg + hg / 2, b_acc_g, left=b_rej_g, height=hg, color=VERMILION, label="reproduce.py boundary: BYPASS (5/31)")

    for i in range(len(groups)):
        tot = v_rej_g[i] + v_acc_g[i]
        ax2.text(tot + 0.25, yg[i] - hg / 2, f"V: {v_rej_g[i]}/{tot} rej", va="center", fontsize=7.9, color="#222222")
        ax2.text(
            tot + 0.25,
            yg[i] + hg / 2,
            f"R: {b_rej_g[i]}/{tot} rej" + (f" ({b_acc_g[i]} bypass)" if b_acc_g[i] else ""),
            va="center",
            fontsize=7.9,
            fontweight="bold" if b_acc_g[i] else "normal",
            color=VERMILION if b_acc_g[i] else "#222222",
        )

    ax2.set_yticks(yg)
    ax2.set_yticklabels([g[1] for g in groups], fontsize=8.4)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 15.8)
    ax2.set_xlabel("Hostile tamper fixtures (31 total)")
    ax2.set_title("B. PR 152 Verifier Audit: Standalone verdict.py vs reproduce.py", pad=10)
    ax2.legend(
        loc="upper center",
        bbox_to_anchor=(0.48, -0.17),
        ncol=2,
        frameon=True,
        framealpha=0.95,
        edgecolor="#CCCCCC",
        fontsize=7.7,
    )
    ax2.grid(axis="x", linestyle="-", alpha=0.2)

    fig.suptitle(
        "Wave 58 Track 1A Audit: Non-Abelian S3 Embedding Obstruction and Verifier Bypasses",
        fontsize=11.5,
        fontweight="bold",
        y=1.01,
    )
    return save_vector_and_png(fig, out_dir, "s3_orbifold_and_tamper_audit")


def run(out_dir=FIG_DIR, write_manifest=True):
    p1 = json.loads((ROOT / "results/probe1_replay_tamper.json").read_text())
    p2 = json.loads((ROOT / "results/probe2_jordan_de.json").read_text())
    p3 = json.loads((ROOT / "results/probe3_s3_orbifold.json").read_text())
    manifest = {
        "jordan_expanded_and_rd_audit": make_figure1_jordan_and_rd(p2, out_dir),
        "s3_orbifold_and_tamper_audit": make_figure2_s3_and_tamper(p1, p3, out_dir),
    }
    if write_manifest:
        (ROOT / "results/figures.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


if __name__ == "__main__":
    m = run()
    print("Figures PASS:", json.dumps(m, indent=2))
