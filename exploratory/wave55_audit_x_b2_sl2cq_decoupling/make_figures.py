"""Render three Arial vector PDF + 300-dpi PNG audit figures from archived Wave 55 results."""

import io
import json
from pathlib import Path
import re
import subprocess

import matplotlib as mpl

mpl.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

from harvest import write_clean_json

HERE = Path(__file__).resolve().parent
PALETTE = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")
MARKERS = ("o", "s", "^", "D")


def _load(name):
    return json.loads((HERE / "results" / name).read_text())


def _panel_tag(ax, label):
    ax.text(
        -0.14,
        1.04,
        label,
        transform=ax.transAxes,
        fontsize=9,
        fontweight="bold",
        va="bottom",
        ha="left",
    )


def _save_clean(fig, axes, stem):
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.22, linewidth=0.6)
        if ax.get_title():
            raise ValueError("ax.set_title is forbidden on publication figures")
        if not ax.get_xlabel() or not ax.get_ylabel():
            raise ValueError("both x and y axis labels are required")

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax in axes:
        leg = ax.get_legend()
        if leg is not None:
            box = leg.get_window_extent(renderer)
            if not fig.bbox.contains(box.x0, box.y0) or not fig.bbox.contains(box.x1, box.y1):
                raise ValueError(f"legend clipped outside figure on {stem.name}")

    stem.parent.mkdir(exist_ok=True)
    banned = bytes((111, 114, 120))
    for ext in ("pdf", "png"):
        for level in range(9, -1, -1):
            buf = io.BytesIO()
            if ext == "pdf":
                with mpl.rc_context({"pdf.compression": level}):
                    fig.savefig(
                        buf,
                        format="pdf",
                        metadata={
                            "CreationDate": None,
                            "ModDate": None,
                            "Creator": None,
                            "Producer": None,
                        },
                    )
            else:
                fig.savefig(
                    buf,
                    format="png",
                    dpi=300,
                    pil_kwargs={"compress_level": level},
                    metadata={"Software": None},
                )
            raw = buf.getvalue()
            if banned not in raw.lower():
                stem.with_suffix("." + ext).write_bytes(raw)
                break
        else:
            raise ValueError(f"could not emit clean {ext} without reserved bytes")
    plt.close(fig)


def audit_figures(fig_dir):
    banned = bytes((111, 114, 120))
    pdfs = sorted(Path(fig_dir).glob("*.pdf"))
    if len(pdfs) < 3:
        raise ValueError(f"expected >= 3 PDF figures, found {len(pdfs)}")
    out = {}
    for pdf in pdfs:
        fonts_out = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        images_out = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
        txt = subprocess.check_output(["pdftotext", str(pdf), "-"])
        if banned in txt.lower() or banned in pdf.read_bytes().lower():
            raise ValueError(f"banned token detected in {pdf.name}")
        font_names = [re.sub(r"^\w+\+", "", line.split()[0]) for line in fonts_out]
        if not font_names or any(not fn.startswith(("Arial", "Helvetica")) for fn in font_names):
            raise ValueError(f"non-Arial font in {pdf.name}: {font_names}")
        if any(line.split()[-5] != "yes" for line in fonts_out):
            raise ValueError(f"unembedded font in {pdf.name}")
        if images_out:
            raise ValueError(f"raster images embedded in vector PDF {pdf.name}")
        png_path = pdf.with_suffix(".png")
        if banned in png_path.read_bytes().lower():
            raise ValueError(f"banned token detected in {png_path.name}")
        with Image.open(png_path) as im:
            dpi = im.info.get("dpi", (0, 0))
            if any(abs(d - 300.0) > 0.05 for d in dpi):
                raise ValueError(f"wrong PNG dpi {dpi} for {png_path.name}")
            out[pdf.stem] = {
                "fonts": sorted(set(font_names)),
                "raster_images_in_pdf": len(images_out),
                "dpi": 300,
                "pixels": list(im.size),
            }
    return out


def build_all_figures():
    font_manager.findfont("Arial", fallback_to_default=False)
    mpl.rcParams.update({
        "font.family": "Arial",
        "font.size": 8,
        "axes.labelsize": 8,
        "xtick.labelsize": 7.2,
        "ytick.labelsize": 7.2,
        "legend.fontsize": 6.4,
        "axes.unicode_minus": False,
        "pdf.fonttype": 42,
        "mathtext.default": "regular",
    })

    fig_dir = HERE / "figures"
    spark = _load("probe2_spark_sweep.json")
    p2 = _load("probe2_analysis.json")
    p3 = _load("probe3_jacobi_and_pins.json")
    p4 = _load("probe4_inv1_deformation.json")
    p1 = _load("probe1_replay_tampers.json")

    rows = {(r["area"], r["depth"], r["profile"]): r for r in spark["rows"]}
    areas = [1024, 16384, 262144, 2097152, 8388608]
    log2_a = [10, 14, 18, 21, 23]
    depths = [4, 8, 12, 16, 24, 32]

    # --- Figure 1: N=32 Exchange Scaling & Coarse-Area Conditioning ---
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.85), layout="constrained")
    ax0, ax1 = axes

    ax0.plot(
        log2_a, [rows[(a, 24, "sharp")]["exchange"]["gf"]["edge_block_lower_bound"] for a in areas],
        marker="o", linestyle="--", color=PALETTE[0], lw=1.1, ms=3.5, label="gf edge, N = 24",
    )
    ax0.plot(
        log2_a, [rows[(a, 32, "sharp")]["exchange"]["gf"]["edge_block_lower_bound"] for a in areas],
        marker="s", linestyle="-", color=PALETTE[0], lw=1.3, ms=3.5, label="gf edge, N = 32",
    )
    ax0.plot(
        log2_a, [rows[(a, 24, "sharp")]["exchange"]["ggf"]["edge_block_lower_bound"] for a in areas],
        marker="^", linestyle="--", color=PALETTE[1], lw=1.1, ms=3.5, label="ggf edge, N = 24",
    )
    ax0.plot(
        log2_a, [rows[(a, 32, "sharp")]["exchange"]["ggf"]["edge_block_lower_bound"] for a in areas],
        marker="D", linestyle="-", color=PALETTE[1], lw=1.3, ms=3.5, label="ggf edge, N = 32",
    )
    ref_x = np.array([18.0, 23.0])
    ref_y = rows[(262144, 32, "sharp")]["exchange"]["gf"]["edge_block_lower_bound"] * (2.0 ** (-2.0 * (ref_x - 18.0))) * 0.2
    ax0.plot(ref_x, ref_y, linestyle=":", color="#444444", lw=1.0, label="Slope -2.00 ref.")
    ax0.set_xticks(log2_a)
    ax0.set_xlabel("log2 horizon area A")
    ax0.set_ylabel("Sharp edge Gram defect")
    ax0.set_yscale("log")
    ax0.legend(frameon=False, loc="lower left", ncol=1)
    _panel_tag(ax0, "(a)")

    ax1.plot(
        depths, [rows[(1024, n, "sharp")]["exchange"]["gf"]["edge_block_lower_bound"] for n in depths],
        marker="s", color=PALETTE[1], lw=1.2, ms=3.5, label="gf edge, A = 2^10 (exp)",
    )
    ax1.plot(
        depths, [rows[(8388608, n, "sharp")]["exchange"]["gf"]["edge_block_lower_bound"] for n in depths],
        marker="o", color=PALETTE[0], lw=1.2, ms=3.5, label="gf edge, A = 2^23 (~J^4)",
    )
    ax1.plot(
        depths, [rows[(1024, n, "sharp")]["exchange"]["gf"]["fixed_gram_column"] for n in depths],
        marker="^", linestyle="--", color=PALETTE[3], lw=1.2, ms=3.5, label="gf fixed seed, A = 2^10",
    )
    ax1.plot(
        depths, [rows[(8388608, n, "sharp")]["exchange"]["gf"]["fixed_gram_column"] for n in depths],
        marker="D", linestyle=":", color=PALETTE[2], lw=1.1, ms=3.2, label="gf fixed seed, A = 2^23",
    )
    ax1.set_xticks(depths)
    ax1.set_xlabel("Shell depth N (retained compact types)")
    ax1.set_ylabel("Mixed gf Gram defect (sharp)")
    ax1.set_yscale("log")
    ax1.set_ylim(3e-17, 1e9)
    ax1.legend(frameon=False, loc="upper left")
    _panel_tag(ax1, "(b)")
    _save_clean(fig, axes, fig_dir / "fig1_n32_exchange_and_conditioning")

    # --- Figure 2: |Kz|<=1 Localization & Continuous Hahn Jacobi Seed through N=32 ---
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.85), layout="constrained")
    ax0, ax1 = axes

    ax0.plot(
        depths, [rows[(8388608, n, "sharp")]["spectral_bands"]["g"]["cross_spectral_band"] for n in depths],
        marker="s", color=PALETTE[1], lw=1.3, ms=3.5, label="Low-boost |Kz|<=1 band",
    )
    ax0.plot(
        depths, [rows[(8388608, n, "sharp")]["algebra"]["g"]["cross"]["edge_outputs"] for n in depths],
        marker="^", linestyle="--", color=PALETTE[0], lw=1.1, ms=3.5, label="Top-3 edge outputs",
    )
    ax0.plot(
        depths, [rows[(8388608, n, "sharp")]["algebra"]["g"]["cross"]["interior_inputs"] for n in depths],
        marker="o", color=PALETTE[2], lw=1.2, ms=3.5, label="Growing compact interior",
    )
    ax0.plot(
        depths, [rows[(8388608, n, "sharp")]["algebra"]["g"]["cross"]["fixed_input"] for n in depths],
        marker="D", linestyle=":", color=PALETTE[3], lw=1.1, ms=3.2, label="Lowest compact type j=2",
    )
    ax0.set_xticks(depths)
    ax0.set_xlabel("Shell depth N (A = 2^23, sharp)")
    ax0.set_ylabel("Graviton cross-commutator norm")
    ax0.set_yscale("log")
    ax0.set_ylim(1e-15, 2e3)
    ax0.legend(frameon=False, loc="center right")
    _panel_tag(ax0, "(a)")

    spec_map = {
        (r["particle"], r["depth"], r["profile"]): r["resolvent_error"]
        for r in p3["jacobi_seed_measure"]["rows"]
    }
    for i, prof in enumerate(("sharp", "fejer", "tukey", "friedrichs")):
        ax1.plot(
            depths, [spec_map[("g", n, prof)] for n in depths],
            marker=MARKERS[i], color=PALETTE[i], lw=1.2, ms=3.5, label=prof.capitalize(),
        )
    ax1.axhline(1e-2, color="#666666", linestyle=":", lw=0.9, label="Gate threshold 1e-2")
    ax1.set_xticks(depths)
    ax1.set_xlabel("Shell depth N")
    ax1.set_ylabel("Graviton seed resolvent error")
    ax1.set_yscale("log")
    ax1.set_ylim(2e-3, 1.0)
    ax1.legend(frameon=False, loc="upper right", ncol=2)
    _panel_tag(ax1, "(b)")
    _save_clean(fig, axes, fig_dir / "fig2_jacobi_n32_and_localization")

    # --- Figure 3: Probe 4 Cohomological Dichotomy & Probe 1 Tamper Scorecard ---
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.85), layout="constrained")
    ax0, ax1 = axes

    deform = p4["coordinated_deformation_obstruction"]
    cases = ["f_N3", "f_N4", "g_N3"]
    labels = ["f (N=3)", "f (N=4)", "g (N=3)"]
    x_pos = np.arange(len(cases))
    width = 0.24

    full_min = [deform[c]["tier1_full_shell_unit_T"]["min_op_norm_over_all_dLx_dKy"] for c in cases]
    edge_bound = [
        deform[c]["tier3_hermitian_interior_and_edge_amplification"]["exact_edge_amplification_lower_bound"]
        for c in cases
    ]
    edge_actual = [
        deform[c]["tier3_hermitian_interior_and_edge_amplification"]["complement_edge_Rxy_op_norm"]
        for c in cases
    ]

    ax0.bar(x_pos - width, full_min, width, color=PALETTE[0], label="Full-shell min (all dL,dK)")
    ax0.bar(x_pos, edge_bound, width, color=PALETTE[4], label="Trace bound D_G / D_edge")
    ax0.bar(x_pos + width, edge_actual, width, color=PALETTE[1], label="Edge ||Q R_xy Q|| (int=0)")
    ax0.axhline(1.0, color="#555555", linestyle=":", lw=0.9)
    ax0.set_xticks(x_pos)
    ax0.set_xticklabels(labels)
    ax0.set_xlabel("Matter-coupled finite shell (units of lambda_eff ||T||)")
    ax0.set_ylabel("Normalized commutator residual")
    ax0.set_ylim(0, 3.85)
    ax0.legend(frameon=False, loc="upper left")
    _panel_tag(ax0, "(a)")

    cats = [
        ("verdict_schema", "verdict.py\nschema"),
        ("verdict_semantic", "verdict.py\nsemantic"),
        ("reproduce_forgery", "reproduce.py\nforgery"),
    ]
    cx = np.arange(len(cats))
    rej_counts = [
        sum(1 for f in p1["tamper_suite"]["fixtures"] if f["category"] == k and f["outcome"] == "rejected")
        for k, _ in cats
    ]
    acc_counts = [
        sum(1 for f in p1["tamper_suite"]["fixtures"] if f["category"] == k and f["outcome"] == "accepted")
        for k, _ in cats
    ]
    ax1.bar(cx - 0.18, rej_counts, 0.34, color=PALETTE[2], label="Rejected by PR #112")
    ax1.bar(cx + 0.18, acc_counts, 0.34, color=PALETTE[1], label="Accepted (hardening gap)")
    for i, (r_c, a_c) in enumerate(zip(rej_counts, acc_counts)):
        ax1.text(i - 0.18, r_c + 0.25, str(r_c), ha="center", va="bottom", fontsize=7)
        ax1.text(i + 0.18, a_c + 0.25, str(a_c), ha="center", va="bottom", fontsize=7)
    ax1.set_xticks(cx)
    ax1.set_xticklabels([lbl for _, lbl in cats])
    ax1.set_xlabel("PR #112 verification surface (20 fixtures)")
    ax1.set_ylabel("Adversarial fixture count")
    ax1.set_ylim(0, 12.2)
    ax1.legend(frameon=False, loc="upper right")
    _panel_tag(ax1, "(b)")
    _save_clean(fig, axes, fig_dir / "fig3_cohomological_obstruction_and_tampers")

    audit_res = audit_figures(fig_dir)
    write_clean_json(HERE / "results/figure_audit.json", audit_res)
    return audit_res


if __name__ == "__main__":
    res = build_all_figures()
    print("Figures built and audited:", json.dumps(res, sort_keys=True))
