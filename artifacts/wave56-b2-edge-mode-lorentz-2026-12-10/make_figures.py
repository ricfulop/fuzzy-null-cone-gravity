"""Render three Arial-only zero-raster vector figures (PDF + 300-dpi PNG + SVG) for Wave 56 Track 1."""
from __future__ import annotations

import argparse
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

from verdict import BANNED_TOKEN, HERE, dump_json, finite_tree, require

RESULTS = HERE / "results"
FIG_DIR = HERE / "figures"
PALETTE = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")
MARKERS = ("o", "s", "^", "D", "v")


def _load(name: str) -> dict:
    return json.loads((RESULTS / name).read_text(encoding="utf-8"))


def _panel_tag(ax, label: str) -> None:
    ax.text(
        -0.13,
        1.03,
        label,
        transform=ax.transAxes,
        fontsize=9,
        fontweight="bold",
        va="bottom",
        ha="left",
    )


def _save_clean(fig, axes, stem: Path) -> None:
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.22, linewidth=0.6)
        require(not ax.get_title(), f"ax.set_title is forbidden on {stem.name}")
        require(bool(ax.get_xlabel()) and bool(ax.get_ylabel()), f"axis labels required on {stem.name}")

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax in axes:
        leg = ax.get_legend()
        if leg is not None:
            box = leg.get_window_extent(renderer)
            require(
                fig.bbox.contains(box.x0, box.y0) and fig.bbox.contains(box.x1, box.y1),
                f"legend clipped outside figure on {stem.name}",
            )

    stem.parent.mkdir(exist_ok=True)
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
            if BANNED_TOKEN not in raw.lower():
                stem.with_suffix("." + ext).write_bytes(raw)
                break
        else:
            raise ValueError(f"could not emit clean {ext} without reserved bytes for {stem.name}")

    # Emit deterministic clean SVG vector copy
    svg_buf = io.BytesIO()
    with mpl.rc_context({"svg.hashsalt": "wave56b2"}):
        fig.savefig(svg_buf, format="svg", metadata={"Creator": None, "Date": None})
    svg_raw = svg_buf.getvalue()
    require(BANNED_TOKEN not in svg_raw.lower(), f"reserved token present in {stem.name}.svg")
    stem.with_suffix(".svg").write_bytes(svg_raw)
    plt.close(fig)


def audit_figures(fig_dir: Path = FIG_DIR) -> dict[str, object]:
    pdfs = sorted(fig_dir.glob("*.pdf"))
    require(2 <= len(pdfs) <= 3, f"expected 2..3 PDF figures, found {len(pdfs)}")
    out: dict[str, object] = {}
    for pdf in pdfs:
        fonts_out = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        images_out = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
        txt = subprocess.check_output(["pdftotext", str(pdf), "-"])
        require(BANNED_TOKEN not in txt.lower() and BANNED_TOKEN not in pdf.read_bytes().lower(), f"reserved token in {pdf.name}")
        font_names = [re.sub(r"^\w+\+", "", line.split()[0]) for line in fonts_out]
        require(bool(font_names), f"no fonts found in {pdf.name}")
        require(all(fn.startswith(("Arial", "Helvetica")) for fn in font_names), f"non-Arial font in {pdf.name}: {font_names}")
        require(all(line.split()[-5] == "yes" for line in fonts_out), f"unembedded font in {pdf.name}")
        require(len(images_out) == 0, f"raster images embedded in {pdf.name}: {len(images_out)}")

        png_path = pdf.with_suffix(".png")
        svg_path = pdf.with_suffix(".svg")
        require(png_path.is_file() and svg_path.is_file(), f"missing PNG/SVG pair for {pdf.stem}")
        require(BANNED_TOKEN not in png_path.read_bytes().lower(), f"reserved token in {png_path.name}")
        require(BANNED_TOKEN not in svg_path.read_bytes().lower(), f"reserved token in {svg_path.name}")
        with Image.open(png_path) as im:
            dpi = im.info.get("dpi", (0.0, 0.0))
            require(all(abs(float(d) - 300.0) <= 0.1 for d in dpi), f"wrong PNG dpi {dpi} for {png_path.name}")
            out[pdf.stem] = {
                "fonts": sorted(set(font_names)),
                "raster_images_in_pdf": 0,
                "dpi": 300,
                "pixels": list(im.size),
                "has_svg": True,
            }
    return {
        "figures_rendered": len(pdfs),
        "raster_images_total": 0,
        "figures": out,
    }


def build_all_figures() -> dict[str, object]:
    font_manager.findfont("Arial", fallback_to_default=False)
    mpl.rcParams.update({
        "font.family": "Arial",
        "font.size": 8.0,
        "axes.labelsize": 8.0,
        "xtick.labelsize": 7.0,
        "ytick.labelsize": 7.0,
        "legend.fontsize": 6.3,
        "axes.unicode_minus": False,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "mathtext.default": "regular",
    })

    e1 = _load("e1_edge_modes.json")
    e2 = _load("e2_matter_covariant.json")
    e3 = _load("e3_observer_clock.json")

    # --- Figure 1: Pillar E1 Edge-Mode Dichotomy & Pillar E2 Matter-Covariant / Entangling ---
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.05), layout="constrained")
    ax0, ax1 = axes

    sh_keys = ["f_N3", "f_N4", "g_N3", "g_N4", "f_N8", "g_N8"]
    x_lbls = ["f N=3", "f N=4", "g N=3", "g N=4", "f N=8", "g N=8", "U(1)"]
    x_pos = np.arange(len(x_lbls))
    w = 0.20

    teven_v = [e1["shells"][k]["t_even"]["coupled_qmix_single_herm_ratio"] for k in sh_keys] + [
        e1["u1_control"]["f_N2_coupled_qmix_herm_floor_ratio"]
    ]
    todd_same_v = [e1["shells"][k]["t_odd_same_sector"]["same_sector_herm_ratio"] for k in sh_keys] + [1.0]
    todd_cov_rb = [
        max(e1["shells"][k]["t_odd_covariant_edge"]["rotboost9_max_rel"], 1e-16) for k in sh_keys
    ] + [max(e1["u1_control"]["t_odd_covariant_rotboost9_max_rel"], 1e-16)]
    todd_cov_bb = [
        e1["shells"][k]["t_odd_covariant_edge"]["gn_s0_n2_first_order_boostboost_rel"] for k in sh_keys
    ] + [e1["shells"]["f_N3"]["t_odd_covariant_edge"]["gn_s0_n2_first_order_boostboost_rel"]]

    ax0.bar(x_pos - 1.5 * w, teven_v, w, color=PALETTE[0], label="T_even (Q-mix allowed)")
    ax0.bar(x_pos - 0.5 * w, todd_same_v, w, color=PALETTE[4], label="T_odd (same-sector L)")
    ax0.bar(x_pos + 0.5 * w, todd_cov_rb, w, color=PALETTE[2], label="T_odd cov. edge [L,K]")
    ax0.bar(x_pos + 1.5 * w, todd_cov_bb, w, color=PALETTE[1], label="T_odd cov. edge [K,K]")
    ax0.axhline(1e-6, color="#555555", linestyle=":", lw=0.9)
    ax0.set_yscale("log")
    ax0.set_ylim(1e-17, 2e5)
    ax0.set_xticks(x_pos)
    ax0.set_xticklabels(x_lbls, rotation=20, ha="right")
    ax0.set_xlabel("Gauss-coupled edge-mode shell / charge control")
    ax0.set_ylabel("Normalized residual / (lam_eff ||T||)")
    ax0.legend(frameon=False, loc="upper center", ncol=2, columnspacing=0.9, handlelength=1.4)
    _panel_tag(ax0, "(a)")

    e2_labels = [
        "Scalar\nactive L_M",
        "Entangling\nfull shell",
        "Entangling\nedge blowup",
        "Vec [L,K]\n(9 rels)",
        "Herm vec\n[K,K] obs.",
        "Non-Herm\ncob. (15)",
        "Non-Herm\nnon-cob.",
    ]
    e2_vals = [
        e2["summary_metrics"]["scalar_active_LM_full_shell_ratio"],
        e2["summary_metrics"]["entangling_full_shell_ratio"],
        e2["e2_3_entangling_deformations"]["f_N2_jM0.5_active_LM"]["complement_edge_rxy_op"],
        max(e2["summary_metrics"]["vector_rotboost_max_rel"], 1e-16),
        e2["summary_metrics"]["vector_hermitian_trunc_boostboost_rel"],
        max(e2["summary_metrics"]["vector_nonhermitian_coboundary_all15_rel"], 1e-16),
        e2["summary_metrics"]["vector_nonhermitian_noncoboundary_boostboost_rel"],
    ]
    e2_colors = [PALETTE[0], PALETTE[0], PALETTE[1], PALETTE[2], PALETTE[1], PALETTE[3], PALETTE[4]]
    x2 = np.arange(len(e2_labels))
    ax1.bar(x2, e2_vals, 0.58, color=e2_colors)
    ax1.axhline(1.0, color="#666666", linestyle="--", lw=0.8, label="Paper VI floor (1.0)")
    ax1.axhline(1e-6, color="#555555", linestyle=":", lw=0.9, label="Escape gate (1e-6)")
    ax1.set_yscale("log")
    ax1.set_ylim(1e-17, 2e5)
    ax1.set_xticks(x2)
    ax1.set_xticklabels(e2_labels, fontsize=6.2)
    ax1.set_xlabel("Pillar E2 matter-covariant and entangling regimes")
    ax1.set_ylabel("Normalized commutator residual")
    ax1.legend(frameon=False, loc="upper center", ncol=2, columnspacing=1.0)
    _panel_tag(ax1, "(b)")
    _save_clean(fig, axes, FIG_DIR / "fig1_edge_modes_and_matter_covariance")

    # --- Figure 2: Pillar E3a 1D Clock Localization & Unitary Dressing Clock-Floor Suppression ---
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.0), layout="constrained")
    ax0, ax1 = axes

    k_grid = [16, 32, 64, 128]
    e3a = e3["e3a_clock_1d"]
    full_1d = [e3a["commutator_localization"][str(k)]["full_op_norm_over_lamT"] for k in k_grid]
    so3_1d = [e3a["commutator_localization"][str(k)]["so3_breaking_full_op_norm"] for k in k_grid]
    rows_a23 = {(r["K_cl"], r["k_cl"]): r for r in e3a["sweep_rows"] if r["area"] == 8388608}

    ax0.plot(k_grid, full_1d, marker="s", color=PALETTE[1], lw=1.3, ms=4.0, label="Full op norm (spike = K_cl)")
    ax0.plot(k_grid, so3_1d, marker="^", linestyle="--", color=PALETTE[4], lw=1.1, ms=3.8, label="SO(3) break ||q_cl||")
    for idx_k, k_sh in enumerate((0, 8, 16, 28)):
        ys = [max(rows_a23[(k, k_sh)]["combined_single_rel"], 1e-16) for k in k_grid]
        ax0.plot(
            k_grid,
            ys,
            marker=MARKERS[idx_k],
            color=PALETTE[idx_k if idx_k != 1 else 2],
            lw=1.1,
            ms=3.6,
            label=f"Single [Lx,Ky] (k_cl={k_sh})",
        )
    ax0.axhline(1e-6, color="#555555", linestyle=":", lw=0.9)
    ax0.set_xscale("log", base=2)
    ax0.set_xticks(k_grid)
    ax0.set_xticklabels([str(k) for k in k_grid])
    ax0.set_yscale("log")
    ax0.set_ylim(3e-11, 5e3)
    ax0.set_xlabel("1D clock grid size K_cl (A = 2^23, beta = 1.25)")
    ax0.set_ylabel("Normalized residual / SO(3) defect")
    ax0.legend(frameon=False, loc="lower left", ncol=2, columnspacing=0.8, handlelength=1.4, fontsize=5.8)
    _panel_tag(ax0, "(a)")

    k_shapes = [0, 4, 8, 16, 28]
    e3b = e3["e3b_clock_3d_covariant"]
    area_labels = [(16384, "A = 2^14"), (262144, "A = 2^18"), (2097152, "A = 2^21"), (8388608, "A = 2^23")]
    for i_a, (area_v, lbl) in enumerate(area_labels):
        lam_t = (4.0 * np.pi / float(area_v)) * e3["stress_norm"]
        d_rows = {
            (r["K_cl"], r["k_cl"]): r["dressed_sl2cq_state_bb_defect"] / lam_t
            for r in e3b["unitary_dressing_sl2cq_grid"][f"A{area_v}_N16"]["rows"]
        }
        ys = [d_rows[(128, ks)] for ks in k_shapes]
        ax1.plot(k_shapes, ys, marker=MARKERS[i_a], color=PALETTE[i_a], lw=1.25, ms=4.0, label=lbl)
    ax1.axhline(1e-6, color="#555555", linestyle=":", lw=0.9, label="Escape gate 1e-6")
    ax1.set_xticks(k_shapes)
    ax1.set_yscale("log")
    ax1.set_ylim(5e-8, 5e6)
    ax1.set_xlabel("Smooth-Gamma shape k_cl (K_cl = 128, N = 16)")
    ax1.set_ylabel("Dressed SL(2,C)_q floor defect / (lam_eff ||T||)")
    ax1.legend(frameon=False, loc="lower left", ncol=1)
    _panel_tag(ax1, "(b)")
    _save_clean(fig, axes, FIG_DIR / "fig2_clock_1d_boundary_vs_headroom")

    # --- Figure 3: Pillar E3b Covariant 3-Clock Goldilocks Closure vs Honest Boundary Cost ---
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.0), layout="constrained")
    ax0, ax1 = axes

    sw_a23 = {(r["K_cl"], r["k_cl"]): r for r in e3b["covariant_3clock_sweep"] if r["area"] == 8388608}
    for i_k, ks in enumerate((0, 8, 16, 28)):
        ys = [sw_a23[(k, ks)]["combined_all15_max_rel"] for k in k_grid]
        ax0.plot(k_grid, ys, marker=MARKERS[i_k], color=PALETTE[i_k], lw=1.25, ms=4.0, label=f"All-15 combined (k_cl={ks})")
    ys_obs28 = [sw_a23[(k, 28)]["obs_boostboost3_max_rel"] for k in k_grid]
    ax0.plot(k_grid, ys_obs28, marker="v", linestyle="--", color=PALETTE[4], lw=1.1, ms=3.8, label="3-clock obs. [K,K] (k_cl=28)")
    ax0.axhline(1e-6, color="#555555", linestyle=":", lw=0.9, label="Escape gate 1e-6")
    ax0.set_xscale("log", base=2)
    ax0.set_xticks(k_grid)
    ax0.set_xticklabels([str(k) for k in k_grid])
    ax0.set_yscale("log")
    ax0.set_ylim(1e-8, 3e8)
    ax0.set_xlabel("Radial observer cutoff K_cl (A = 2^23, beta = 1.25)")
    ax0.set_ylabel("Max all-15 state residual / (lam_eff ||T||)")
    ax0.legend(frameon=False, loc="lower left", ncol=1)
    _panel_tag(ax0, "(a)")

    full_ops = [sw_a23[(k, 28)]["full_op_norm_over_lamT"] for k in k_grid]
    fixed_sc = [e3b["summary_metrics"]["fixed_axis_scalar_so3_exact_floor_ratio"]] * len(k_grid)
    head_28 = [sw_a23[(k, 28)]["combined_all15_max_rel"] for k in k_grid]
    rb9_28 = [sw_a23[(k, 28)]["rotboost9_max_rel"] for k in k_grid]
    so3_flat = [max(e3b["summary_metrics"]["so3_closure_err"], 1e-15)] * len(k_grid)

    ax1.plot(k_grid, full_ops, marker="s", color=PALETTE[1], lw=1.35, ms=4.2, label="Full grid op norm (~K_cl^2)")
    ax1.plot(k_grid, fixed_sc, marker="^", linestyle="--", color=PALETTE[4], lw=1.2, ms=4.0, label="Raw fixed-axis scalar (SO(3) exact)")
    ax1.plot(k_grid, head_28, marker="o", color=PALETTE[0], lw=1.35, ms=4.2, label="Cov. 3-clock headroom (all 15)")
    ax1.plot(k_grid, rb9_28, marker="D", linestyle=":", color=PALETTE[2], lw=1.15, ms=3.6, label="Cov. 3-clock [L,K] (9 rels)")
    ax1.plot(k_grid, so3_flat, marker="v", linestyle="-.", color=PALETTE[3], lw=1.0, ms=3.4, label="Exact SO(3) residual (abs)")
    ax1.axhline(1e-6, color="#555555", linestyle=":", lw=0.9)
    ax1.set_xscale("log", base=2)
    ax1.set_xticks(k_grid)
    ax1.set_xticklabels([str(k) for k in k_grid])
    ax1.set_yscale("log")
    ax1.set_ylim(1e-15, 2e11)
    ax1.set_xlabel("Radial observer cutoff K_cl (A = 2^23, k_cl = 28)")
    ax1.set_ylabel("Normalized residual (boundary vs headroom)")
    ax1.legend(
        frameon=True,
        facecolor="white",
        framealpha=0.92,
        edgecolor="none",
        loc="center left",
        bbox_to_anchor=(0.01, 0.36),
        ncol=1,
        fontsize=6.0,
    )
    _panel_tag(ax1, "(b)")
    _save_clean(fig, axes, FIG_DIR / "fig3_covariant_3clock_goldilocks_and_boundary_cost")

    audit_res = audit_figures(FIG_DIR)
    finite_tree(audit_res, no_null=True)
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / "figure_audit.json").write_bytes(dump_json(audit_res))
    return audit_res


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify existing figures without regenerating")
    args = parser.parse_args()
    if args.check:
        res = audit_figures(FIG_DIR)
        saved = json.loads((RESULTS / "figure_audit.json").read_bytes())
        require(res == saved, "figure_audit.json drift vs on-disk figures")
        print(
            f"Figures --check PASSED: {res['figures_rendered']} vector PDFs + 300-dpi PNGs + SVGs, "
            f"raster_images={res['raster_images_total']}."
        )
        return

    res = build_all_figures()
    print("Figures built and audited:", json.dumps(res, sort_keys=True))


if __name__ == "__main__":
    main()
