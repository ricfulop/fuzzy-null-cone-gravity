"""Generate and verify 3 publication-grade Arial-only zero-raster vector figures for Wave 59 Track 2."""
from __future__ import annotations

import argparse
import math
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
    "01_ab1_codressed_scaling_and_scope_walls",
    "02_ab1_ab2_microcausality_and_ir_limit",
    "03_ab2_regge_precursors_and_track2a_ews",
)

PALETTE = {
    "navy": "#1c3d6e",
    "rust": "#b84a14",
    "teal": "#1e7a6d",
    "slate": "#4d5b6a",
    "gold": "#c4841d",
    "purple": "#5e3c99",
    "crimson": "#9e1b32",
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
        "font.size": 9.2,
        "axes.titlesize": 10.0,
        "axes.labelsize": 9.6,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 7.6,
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
        "svg.hashsalt": "w59ab",
        "figure.dpi": 120,
    })


def save_figure(fig: plt.Figure, stem: str) -> None:
    FIGS.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGS / f"{stem}.pdf", metadata={"CreationDate": None})
    svg_path = FIGS / f"{stem}.svg"
    fig.savefig(svg_path, metadata={"Date": None})
    svg_path.write_text(
        "\n".join(ln.rstrip() for ln in svg_path.read_text(encoding="utf-8").splitlines()) + "\n",
        encoding="utf-8",
    )
    fig.savefig(FIGS / f"{stem}.png", dpi=300)
    plt.close(fig)


def make_figure_01() -> None:
    ab1 = parse((RESULTS / "pillar_ab1.json").read_bytes())
    grid = ab1["grid_30"]
    und = ab1["undressed_controls"]
    sw = ab1["scope_walls"]
    k_aud = ab1["pure_k_truncation_dd_vs_float64"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.5), layout="constrained")

    # Panel (a): Co-dressed (A, K) scaling vs fixed-K turnover, undressed breakdown & q>=0 explosion
    areas = sorted({int(r["A"]) for r in grid})
    a_arr = np.array(areas, dtype=float)
    styles = [
        (512, PALETTE["teal"], "o", "-", "Co-dressed K=512 (slope -1.000)"),
        (256, PALETTE["navy"], "^", "--", "Co-dressed K=256 (slope -1.000)"),
        (128, PALETTE["purple"], "s", "-.", "Co-dressed K=128 (DD resolvent)"),
        (64, PALETTE["gold"], "D", ":", "Co-dressed K=64 (fixed-K turnover)"),
    ]
    for k_val, col, mk, ls, lbl in styles:
        ys = [float(next(r["excited_max_norm"] for r in grid if int(r["A"]) == a and int(r["K"]) == k_val)) for a in areas]
        ax1.loglog(a_arr, ys, marker=mk, ms=4.5, lw=1.8, ls=ls, color=col, label=lbl)

    # Mark undressed negative control and physical q>=0 projection explosion at A=2^23
    ax1.scatter([2**23], [float(und["a23_k128_faithful_exc_norm"])], color=PALETTE["rust"], marker="X", s=65, zorder=6,
                label="Undressed shared clock (2.06e5)")
    ax1.scatter([2**23], [float(sw["shape4_j4_a23_k128"]["physical_q_ge0_max_norm"])], color=PALETTE["crimson"], marker="*", s=85, zorder=6,
                label="Physical q >= 0 proj. shape=4 (1.05e6)")
    ax1.axhline(1e-5, color=PALETTE["slate"], ls="--", lw=1.0, label="1e-5 target")
    ax1.set_xlabel("Normalized horizon area, A / l_P^2")
    ax1.set_ylabel("Normalized Lorentz residual, eps_L(A, K) / lambda")
    ax1.set_title("(a) Co-dressed boost scaling vs fixed-K and q >= 0 walls")
    ax1.set_ylim(5e-8, 2e7)
    ax1.grid(which="major", color=PALETTE["grid"], lw=0.65)
    ax1.legend(frameon=True, facecolor="white", framealpha=0.94, edgecolor="#dde3ea", loc="upper left", fontsize=6.9)

    # Panel (b): Pure-K truncation (DD vs float64 eigh noise) vs O(K^2) full operator norm & l=3 wall
    ks_all = np.array([int(r["K"]) for r in k_aud], dtype=float)
    dd_raw = np.array([float(r["dd_resolvent_raw"]) for r in k_aud])
    f64_raw = np.array([float(r["float64_eigh_raw"]) for r in k_aud])
    op_rows = sw["full_operator_norm_lanczos_a23"]
    ks_op = np.array([int(r["k_rank"]) for r in op_rows], dtype=float)
    op_norm = np.array([float(r["norm_opnorm"]) for r in op_rows])
    l3_rows = sw["angular_wall_l3_a23"]
    ks_l3 = np.array([int(r["K"]) for r in l3_rows], dtype=float)
    l3_norm = np.array([float(r["max_norm"]) for r in l3_rows])

    ax2.loglog(ks_op, op_norm, marker="s", ms=4.8, lw=1.9, color=PALETTE["crimson"],
               label="Full operator norm (O(K^1.98), 8.18e9)")
    ax2.loglog(ks_l3, l3_norm, marker="^", ms=4.6, lw=1.7, ls="--", color=PALETTE["rust"],
               label="Angular wall l=3 (permanent 3.18e7)")
    ax2.loglog(ks_all, f64_raw, marker="D", ms=4.4, lw=1.5, ls=":", color=PALETTE["gold"],
               label="Pure-K raw: float64 eigh noise floor")
    ax2.loglog(ks_all, dd_raw, marker="o", ms=4.8, lw=1.9, color=PALETTE["teal"],
               label="Pure-K raw: 31-digit DD resolvent")
    ax2.set_xlabel("Observer clock rank, K")
    ax2.set_ylabel("Residual magnitude (norm or raw as labeled)")
    ax2.set_title("(b) Interior K-truncation decay vs operator-norm & l=3 walls")
    ax2.set_ylim(1e-30, 5e10)
    ax2.grid(which="major", color=PALETTE["grid"], lw=0.65)
    ax2.legend(frameon=True, facecolor="white", framealpha=0.94, edgecolor="#dde3ea", loc="lower left", fontsize=7.0)

    save_figure(fig, STEMS[0])


def make_figure_02() -> None:
    ab1 = parse((RESULTS / "pillar_ab1.json").read_bytes())
    ab23 = parse((RESULTS / "pillar_ab2_ab3.json").read_bytes())
    micro = ab1["spacelike_microcausality"]
    ir = ab23["flat_space_ir_limit"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.5), layout="constrained")

    # Panel (a): Spacelike commutator leakage [O_dress(x), O_dress(y)] vs A/l_P^2 at K=512
    m_rows = sorted((r for r in micro["grid_rows"] if int(r["K"]) == 512), key=lambda r: int(r["A"]))
    a_m = np.array([float(r["A"]) for r in m_rows])
    lin_y = np.array([float(r["grav_linear_comm"]) for r in m_rows])
    nl_y = np.array([float(r["grav_nonlinear_mass_shell_comm"]) for r in m_rows])

    ax1.loglog(a_m, lin_y, marker="o", ms=4.8, lw=1.9, color=PALETTE["navy"],
               label="ADM/DG linear dressing (slope -1.000)")
    ax1.loglog(a_m, nl_y, marker="^", ms=4.8, lw=1.9, ls="--", color=PALETTE["teal"],
               label="PR #150 nonlinear mass-shell (slope -1.999)")
    ax1.axhline(float(micro["k_boundary_k32"]), color=PALETTE["rust"], ls=":", lw=1.4,
                label=f"Bilateral K=32 ceiling ({float(micro['k_boundary_k32']):.2e})")
    ax1.axhline(float(micro["halfline_q_ge0_wall_floor_k512"]), color=PALETTE["gold"], ls="-.", lw=1.3,
                label=f"Half-line q >= 0 wall floor ({float(micro['halfline_q_ge0_wall_floor_k512']):.2e})")
    ax1.axhline(max(1e-16, float(micro["k_boundary_k512"])), color=PALETTE["slate"], ls=":", lw=1.2,
                label="Bilateral K=512 ceiling (< 1e-16)")
    ax1.set_xlabel("Normalized horizon area, A / l_P^2")
    ax1.set_ylabel("Spacelike commutator norm, ||[O_dress(x), O_dress(y)] psi||")
    ax1.set_title("(a) Spacelike commutator leakage in flat-space limit")
    ax1.set_ylim(3e-17, 1.0)
    ax1.grid(which="major", color=PALETTE["grid"], lw=0.65)
    ax1.legend(frameon=True, facecolor="white", framealpha=0.94, edgecolor="#dde3ea", loc="lower left", fontsize=7.2)

    # Panel (b): Flat-space 2-to-2 IR Lorentz-violation decay vs undressed & q>=0 controls
    b_rows = ir["boost_covariance_rows_k512"]
    h_rows = ir["horizon_deflection_rows"]
    a_b = np.array([float(r["A"]) for r in b_rows])
    lv_cod = np.array([float(r["s_rel_ir_lv_codressed"]) for r in b_rows])
    def_y = np.array([float(r["ir_deflection_rel_shift"]) for r in h_rows])

    ax2.loglog(a_b, def_y, marker="s", ms=4.6, lw=1.8, color=PALETTE["purple"],
               label=f"Horizon 1PM deflection shift (slope {float(ir['ir_horizon_deflection_exponent']):.3f})")
    ax2.loglog(a_b, lv_cod, marker="o", ms=4.8, lw=1.9, color=PALETTE["teal"],
               label=f"Co-dressed S_rel boost LV, K=512 (slope {float(ir['ir_lv_codressed_area_exponent']):.3f})")
    ax2.axhline(float(ir["undressed_ir_lv_a26_nonvanishing"]), color=PALETTE["rust"], ls="--", lw=1.6,
                label=f"Undressed S_rel control (non-vanishing {float(ir['undressed_ir_lv_a26_nonvanishing']):.3f})")
    ax2.scatter([2**23], [float(ir["scope_wall_smatrix_contrast"]["physical_q_ge0_shape4_smatrix_lv"])],
                color=PALETTE["crimson"], marker="*", s=85, zorder=6,
                label="Physical q >= 0 proj. S_rel LV (O(1) breakdown)")
    ax2.set_xlabel("Normalized horizon area, A / l_P^2")
    ax2.set_ylabel("2-to-2 relational S-matrix IR LV residual, eps_IR")
    ax2.set_title("(b) 2-to-2 S_rel flat-space IR limit (fixed E/M_P, b M_P)")
    ax2.set_ylim(5e-9, 2.0)
    ax2.grid(which="major", color=PALETTE["grid"], lw=0.65)
    ax2.legend(frameon=True, facecolor="white", framealpha=0.94, edgecolor="#dde3ea", loc="lower left", fontsize=7.1)

    save_figure(fig, STEMS[1])


def make_figure_03() -> None:
    ab23 = parse((RESULTS / "pillar_ab2_ab3.json").read_bytes())
    reg = ab23["regge_comparison"]
    wp = ab23["ews_and_precursors"]["wavepacket_precursors"]
    ews = ab23["ews_and_precursors"]
    t2a = ab23["track2a_energy_dependent_codressing_ews"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.5), layout="constrained")

    # Panel (a): Smooth Friedrichs vs Sharp Boxcar local Regge slope on s' in [48, 128]
    s_mid = np.array([float(x) for x in reg["local_s_grid_mid"]])
    sl_sm = np.array([float(x) for x in reg["local_slope_smooth"]])
    sl_sh = np.array([float(x) for x in reg["local_slope_sharp"]])

    ax1.plot(s_mid, sl_sh, lw=1.15, color=PALETTE["rust"], alpha=0.88,
             label=f"Sharp boxcar truncation (spikes +{float(reg['sharp_local_max_slope']):.2f} / {float(reg['sharp_local_min_slope']):.1f})")
    ax1.plot(s_mid, sl_sm, lw=2.1, color=PALETTE["teal"],
             label=f"Smooth C^inf Friedrichs (max {float(reg['smooth_local_max_slope']):.3f} < 2)")
    ax1.axhline(2.0, color=PALETTE["crimson"], ls="--", lw=1.3, label="Twice-subtracted Regge bound (slope = 2)")
    ax1.axhline(float(reg["smooth_slope_q2_0p25"]), color=PALETTE["navy"], ls=":", lw=1.2,
                label=f"Paper IV / PR #153 asymptotic ({float(reg['smooth_slope_q2_0p25']):.4f})")
    ax1.set_xlabel("Heavy-cut squared energy, s' / M^2 (at q^2 = 0.25 M^2)")
    ax1.set_ylabel("Local effective Regge slope, d ln Im M / d ln s'")
    ax1.set_title("(a) Smooth Friedrichs vs sharp truncation Regge slope")
    ax1.set_xlim(48.0, 128.0)
    ax1.set_ylim(-18.5, 7.0)
    ax1.grid(which="major", color=PALETTE["grid"], lw=0.65)
    ax1.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dde3ea", loc="lower right", fontsize=7.1)

    # Panel (b): Direct time-domain causal wavepacket scattering & EWS summary
    t_s = np.array([float(x) for x in wp["t_sample"]])
    in_a = np.maximum(1e-10, np.array([float(x) for x in wp["in_profile_abs"]]))
    sm_a = np.maximum(1e-10, np.array([float(x) for x in wp["smooth_out_abs"]]))
    sh_a = np.maximum(1e-10, np.array([float(x) for x in wp["sharp_out_abs"]]))

    ax2.semilogy(t_s, sh_a, lw=1.45, color=PALETTE["rust"],
                 label=f"Sharp cutoff out (precursor {float(wp['sharp_precursor_weight']):.2e})")
    ax2.semilogy(t_s, sm_a, lw=2.0, color=PALETTE["teal"],
                 label=f"Smooth Friedrichs out (precursor {float(wp['smooth_precursor_weight']):.2e})")
    ax2.semilogy(t_s, in_a, lw=1.4, ls="--", color=PALETTE["navy"],
                 label="Causal incoming pulse (t in [0, 4])")
    ax2.axvspan(-6.0, -0.5, color=PALETTE["rust"], alpha=0.09, label="Acausal precursor zone (t < -0.5)")
    ax2.axvline(0.0, color=PALETTE["slate"], ls=":", lw=1.0)

    note = (
        f"EWS delays:\n"
        f"Smooth P_el Q P_el >= +{float(ews['smooth_ews_proj_el_min_delay']):.3f}\n"
        f"Sharp boxcar min = {float(ews['sharp_ews_min_delay']):.1f}\n"
        f"Track 2A U_dress(E) rot = {float(t2a['energy_dependent_real_axis_rotation']['min_proj_el_eig']):.1f}\n"
        f"Track 2A signed W S = {float(t2a['signed_base_with_weak_uhp_dressing']['ws_min_eig']):.2f}"
    )
    ax2.text(
        0.03, 0.04, note, transform=ax2.transAxes, fontsize=7.0,
        va="bottom", ha="left", color=PALETTE["ink"],
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#cbd5e1", alpha=0.94),
    )
    ax2.set_xlabel("Observer clock time, t (M^-1 units)")
    ax2.set_ylabel("Wavepacket amplitude, |f(t)|")
    ax2.set_title("(b) Causal wavepacket precursors & EWS delay contrast")
    ax2.set_xlim(-6.0, 8.0)
    ax2.set_ylim(1e-7, 25.0)
    ax2.grid(which="major", color=PALETTE["grid"], lw=0.65)
    ax2.legend(frameon=True, facecolor="white", framealpha=0.94, edgecolor="#dde3ea", loc="upper right", fontsize=6.9)

    save_figure(fig, STEMS[2])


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
    print(f"Figures check PASSED: {len(STEMS)}/{len(STEMS)} Arial-only embedded vector PDFs/SVGs, 0 rasters, 300-dpi PNGs.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.write:
        init_style()
        make_figure_01()
        make_figure_02()
        make_figure_03()
        manifest = inspect_and_record_figures()
        MANIFEST_PATH.parent.mkdir(parents=True, exist_ok=True)
        MANIFEST_PATH.write_bytes(canonical_bytes(manifest))
        print(f"Figures written and verified: {len(STEMS)}/{len(STEMS)} Arial-only vector PDFs/SVGs + 300-dpi PNGs.")
    elif args.check:
        check_figures()
    else:
        parser.error("specify --write or --check")


if __name__ == "__main__":
    main()
