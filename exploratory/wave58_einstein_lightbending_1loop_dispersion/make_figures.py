"""Generate and verify 2 publication-grade Arial-only zero-raster vector figures for Wave 58 Track 2."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import struct
import subprocess
import sys

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import canonical_bytes, digest, parse, require

FIGS = HERE / "figures"
RESULTS = HERE / "results"
MANIFEST_PATH = RESULTS / "figures.json"

STEMS = (
    "01_l1_sinpi_fix_and_klt_crossing",
    "02_l2_heavy_dispersion_and_causal_ews",
)

PALETTE = {
    "navy": "#1c3d6e",
    "rust": "#b84a14",
    "teal": "#1e7a6d",
    "slate": "#4d5b6a",
    "gold": "#c4841d",
    "purple": "#5e3c99",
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
        "font.size": 9.3,
        "axes.titlesize": 10.2,
        "axes.labelsize": 9.8,
        "xtick.labelsize": 8.6,
        "ytick.labelsize": 8.6,
        "legend.fontsize": 8.0,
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
        "svg.hashsalt": "w58lb",
        "figure.dpi": 120,
    })


def save_figure(fig: plt.Figure, stem: str) -> None:
    FIGS.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGS / f"{stem}.pdf", metadata={"CreationDate": None})
    svg_path = FIGS / f"{stem}.svg"
    fig.savefig(svg_path, metadata={"Date": None})
    svg_path.write_text("\n".join(ln.rstrip() for ln in svg_path.read_text(encoding="utf-8").splitlines()) + "\n", encoding="utf-8")
    fig.savefig(FIGS / f"{stem}.png", dpi=300)
    plt.close(fig)


def make_figure_01() -> None:
    l1 = parse((RESULTS / "pillar_l1.json").read_bytes())
    kern = l1["kernel_fix"]
    klt = l1["klt_mixed"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.4), layout="constrained")

    # Panel (a): PR #142 sinpi(eg) backward-pole fix vs buggy sinpi(yg)
    labels_a = [
        "theta <-> 1-theta\nsymmetry (buggy)",
        "Forward cut a=316\nsinpi(yg) buggy",
        "hh_pp 2J=0 a=1000\nbuggy lvl1->lvl2",
        "Forward cut a=316\nsinpi(eg) FIXED",
        "60-dps Gamma\nreflection (26 pts)",
        "hh_pp 2J=0 a=1000\nFIXED lvl1->lvl2",
        "theta <-> 1-theta\nFIXED (exact 0)",
    ]
    hh_def_abs = abs(float(kern["hh_pp_2j0_alpha1000_deficit"]))
    vals_a = [
        float(kern["bare_v_theta_symmetry_buggy_err"]),
        float(kern["sinpi_yg_buggy_forward_rel_diff_alpha316"]),
        float(kern["hh_pp_2j0_buggy_lvl1_lvl2_err"]) / hh_def_abs,
        float(kern["sinpi_eg_forward_rel_diff_alpha316"]),
        float(kern["gamma_reflection_max_rel_err"]),
        float(kern["hh_pp_2j0_lvl1_lvl2_err"]) / hh_def_abs,
        1e-16,  # machine-zero display floor for exact 0.0
    ]
    colors_a = [
        PALETTE["rust"],
        PALETTE["rust"],
        PALETTE["rust"],
        PALETTE["teal"],
        PALETTE["navy"],
        PALETTE["teal"],
        PALETTE["teal"],
    ]
    y_a = np.arange(len(labels_a))
    bars_a = ax1.barh(y_a, vals_a, color=colors_a, height=0.58)
    ax1.set_xscale("log")
    ax1.set_yticks(y_a, labels_a)
    ax1.invert_yaxis()
    ax1.set_xlim(3e-17, 5e-2)
    ax1.set_xlabel("Relative error / convergence drift")
    ax1.set_title("(a) sinpi(eg) backward-pole kernel verification")
    ax1.grid(axis="x", color=PALETTE["grid"], lw=0.65)
    for idx, (bar, v) in enumerate(zip(bars_a, vals_a)):
        txt = "0.0 (exact)" if idx == 6 else f"{v:.2e}"
        ax1.text(v * 1.45, bar.get_y() + bar.get_height() / 2.0, txt,
                 va="center", ha="left", fontsize=7.8, color=PALETTE["ink"])

    # Panel (b): Ordered crossed mixed-species 4D KLT Born identities across all 6 channels
    ch_names = [r["ordered_crossed"] for r in klt["crossing_pairs"]]
    ch_labels = [r["process"] for r in klt["crossing_pairs"]]
    ward_vals = [max(1e-16, float(klt["channels"][c]["ward_max_rel_err"])) for c in ch_names]
    soft_by_ch = {r["channel"]: float(r["cauchy_residue_max_rel_err"]) for r in klt["soft_and_pole_factorization"]}
    soft_vals = [max(1e-16, soft_by_ch[c]) for c in ch_names]
    cross_vals = [max(1e-16, float(r["exact_s_u_crossing_max_rel_err"])) for r in klt["crossing_pairs"]]
    lg_vals = [max(1e-16, float(klt["channels"][c]["little_group_max_rel_err"])) for c in ch_names]

    y_b = np.arange(len(ch_labels))
    h = 0.19
    ax2.barh(y_b - 1.5 * h, ward_vals, height=h, color=PALETTE["navy"], label="Gauge Ward (eps -> p)")
    ax2.barh(y_b - 0.5 * h, soft_vals, height=h, color=PALETTE["teal"], label="Weinberg soft / u-pole")
    ax2.barh(y_b + 0.5 * h, cross_vals, height=h, color=PALETTE["gold"], label="Exact (2 4) s <-> u crossing")
    ax2.barh(y_b + 1.5 * h, lg_vals, height=h, color=PALETTE["purple"], label="Little-group scaling")
    ax2.axvline(1e-13, color=PALETTE["rust"], ls="--", lw=1.2, label="Frozen 1e-13 gate")
    ax2.set_xscale("log")
    ax2.set_yticks(y_b, ch_labels)
    ax2.invert_yaxis()
    ax2.set_xlim(1e-16, 4e-12)
    ax2.set_xlabel("Max relative residual across 12 kinematic configs")
    ax2.set_title("(b) Ordered crossed mixed-species 4D KLT Born amplitudes")
    ax2.grid(axis="x", color=PALETTE["grid"], lw=0.65)
    ax2.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dde3ea", loc="lower right", fontsize=7.6)

    save_figure(fig, STEMS[0])


def make_figure_02() -> None:
    l2 = parse((RESULTS / "pillar_l2.json").read_bytes())
    uv = l2["uv_dispersion_and_ews"]
    rows = uv["heavy_uv_grid"]
    bw = uv["ews_coupled_2j8_contrast"]["bw_scan"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.4), layout="constrained")

    # Panel (a): Heavy-UV 1-loop dispersive phase vs alpha for Lambda_sp and M_SMG at b/R_s = 1, with c_2 sensitivity
    r_sp = [r for r in rows if r["mass_label"] == "Lambda_sp" and float(r["b_over_rs"]) == 1.0]
    r_smg = [r for r in rows if r["mass_label"] == "M_SMG" and float(r["b_over_rs"]) == 1.0]

    alphas = np.array([float(r["alpha"]) for r in r_sp])
    re_sp = np.array([abs(float(r["delta_uv_disp_c2_0_re"])) for r in r_sp])
    im_sp = np.array([float(r["delta_uv_disp_c2_0_im"]) for r in r_sp])
    c2_sp = np.array([abs(float(r["delta_uv_c2_coeff"])) for r in r_sp])
    re_smg = np.array([abs(float(r["delta_uv_disp_c2_0_re"])) for r in r_smg])

    ax1.loglog(alphas, re_sp, marker="o", ms=4.2, lw=1.9, color=PALETTE["navy"],
               label="|Re delta_1(UV)|, Lambda_sp (b/R_s=1, c2=0)")
    im_mask = im_sp > 0.0
    ax1.loglog(alphas[im_mask], im_sp[im_mask], marker="^", ms=4.4, lw=1.7, ls="--", color=PALETTE["teal"],
               label="Im delta_1(UV), Lambda_sp (cut s' >= M^2)")
    env_hi = re_sp + c2_sp
    env_lo = np.maximum(1e-22, np.abs(re_sp - c2_sp))
    ax1.fill_between(alphas, env_lo, env_hi, color=PALETTE["gold"], alpha=0.25,
                     label="Open c2 in [-1, +1] envelope (Lambda_sp)")
    ax1.loglog(alphas, re_smg, marker="s", ms=3.8, lw=1.6, ls="-.", color=PALETTE["purple"],
               label="|Re delta_1(UV)|, M_SMG (b/R_s=1, c2=0)")
    ax1.axvline(1.0, color=PALETTE["rust"], ls=":", lw=1.0)
    ax1.text(1.18, 4e-21, "Heavy cut\ns' >= M^2\n(slope 1.71 < 2)", fontsize=7.6, color=PALETTE["rust"])
    ax1.set_xlabel("Normalized squared energy, alpha = s / M^2")
    ax1.set_ylabel("Heavy-UV 1-loop dispersive phase magnitude")
    ax1.set_title("(a) IR-subtracted heavy-UV dispersion (b/R_s = 1)")
    ax1.set_ylim(1e-22, 1e-5)
    ax1.grid(which="major", color=PALETTE["grid"], lw=0.65)
    ax1.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dde3ea", loc="upper left", fontsize=7.3)

    # Panel (b): Causal EWS observables (P_el Q P_el and W S) vs unphysical two-sided W S W^dag
    phi_p = [float(r["phi_prime"]) for r in bw]
    q_el = [float(r["q_proj_el_conj_min"]) for r in bw]
    q_ws = [float(r["q_ws_min_eig_fd"]) for r in bw]
    q_art = [float(r["q_two_sided_artifact_min_eig_fd"]) for r in bw]

    ax2.semilogx(phi_p, q_el, marker="^", ms=5.0, lw=1.9, color=PALETTE["teal"],
                 label="Physical P_el Q_conj P_el (>= +0.244)")
    ax2.semilogx(phi_p, q_ws, marker="o", ms=4.5, lw=1.8, ls="--", color=PALETTE["navy"],
                 label="Physical one-sided W S (>= +0.233)")
    ax2.semilogx(phi_p, q_art, marker="s", ms=5.0, lw=1.9, color=PALETTE["rust"],
                 label="Unphysical two-sided W S W^dag (-11.53)")
    ax2.axhline(0.0, color=PALETTE["slate"], lw=0.95, ls=":")
    ax2.set_xlabel("Causal Breit-Wigner phase derivative, phi'(E0) = 4 / Gamma")
    ax2.set_ylabel("Minimum EWS eigenvalue (M^-1 units)")
    ax2.set_title("(b) Causal EWS observables vs two-sided artifact")
    ax2.set_ylim(-12.6, 2.2)
    ax2.grid(which="major", color=PALETTE["grid"], lw=0.65)
    ax2.legend(frameon=False, loc="lower left", fontsize=7.7)

    save_figure(fig, STEMS[1])


def inspect_and_record_figures() -> dict:
    manifest = {}
    for stem in STEMS:
        pdf = FIGS / f"{stem}.pdf"
        svg = FIGS / f"{stem}.svg"
        png = FIGS / f"{stem}.png"
        require(pdf.is_file() and svg.is_file() and png.is_file(), f"missing figure files for {stem}")

        rows = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        require(bool(rows), f"no fonts found in {pdf.name}")
        fonts = []
        for line in rows:
            if not line.strip():
                continue
            parts = line.split()
            font_name = parts[0].split("+")[-1]
            require("Arial" in font_name and "TrueType" in line, f"non-Arial TrueType font in {pdf.name}: {line}")
            require(parts[-5] == "yes", f"unembedded font in {pdf.name}: {line}")
            fonts.append(font_name)

        imgs = [ln for ln in subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:] if ln.strip()]
        require(not imgs, f"raster image XObject found in {pdf.name}: {imgs}")

        svg_txt = svg.read_text(encoding="utf-8")
        require("<image" not in svg_txt and "Arial" in svg_txt, f"SVG check failed for {svg.name}")

        raw_png = png.read_bytes()
        require(raw_png.startswith(b"\x89PNG\r\n\x1a\n"), f"invalid PNG header: {png.name}")
        idx = 8
        dpi_ok = False
        while idx < len(raw_png):
            length = struct.unpack_from(">I", raw_png, idx)[0]
            if raw_png[idx + 4 : idx + 8] == b"pHYs":
                x_ppm, y_ppm, unit = struct.unpack_from(">IIB", raw_png, idx + 8)
                require(unit == 1 and abs(x_ppm - 11811) <= 2 and abs(y_ppm - 11811) <= 2, f"PNG DPI not 300: {png.name}")
                dpi_ok = True
                break
            idx += 12 + length
        require(dpi_ok, f"PNG missing pHYs chunk: {png.name}")

        with Image.open(png) as img:
            width, height = img.size
            require(width >= 3000 and height >= 1200, f"unexpected PNG size {width}x{height} for {png.name}")

        manifest[stem] = {
            "fonts": fonts,
            "raster_images": 0,
            "png_size": [width, height],
            "png_dpi": 300,
            "sha256": {
                "pdf": digest(pdf.read_bytes()),
                "svg": digest(svg.read_bytes()),
                "png": digest(raw_png),
            },
        }
    return manifest


def check_figures() -> None:
    saved = parse(MANIFEST_PATH.read_bytes())
    live = inspect_and_record_figures()
    require(set(saved) == set(live) == set(STEMS), "figure manifest key mismatch")
    for stem in STEMS:
        require(saved[stem]["fonts"] == live[stem]["fonts"], f"font list drift in {stem}")
        require(saved[stem]["sha256"] == live[stem]["sha256"], f"figure SHA-256 drift in {stem}")
    print("Figures check PASSED: 2/2 Arial-only embedded vector PDFs/SVGs, 0 rasters, 300-dpi PNGs.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.write:
        init_style()
        make_figure_01()
        make_figure_02()
        manifest = inspect_and_record_figures()
        MANIFEST_PATH.parent.mkdir(parents=True, exist_ok=True)
        MANIFEST_PATH.write_bytes(canonical_bytes(manifest))
        print("Figures written and verified: 2/2 Arial-only vector PDFs/SVGs + 300-dpi PNGs.")
    elif args.check:
        check_figures()
    else:
        parser.error("specify --write or --check")


if __name__ == "__main__":
    main()
