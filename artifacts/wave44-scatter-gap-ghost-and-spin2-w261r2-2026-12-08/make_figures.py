"""Generate publication-quality Arial-only PDF and 300-dpi PNG figures for W44-SCATTER.

Reads results/s1_gap_ghost_moments.json and results/s2_spin2_photon_scattering.json,
writes figures/fig1_s1_gap_ghost_amplification.{pdf,png} and
figures/fig2_s2_scattering_and_w261r2.{pdf,png}, and audits embedded fonts via pdffonts
and DPI via PIL.
"""
from __future__ import annotations

import math
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
from matplotlib.ticker import FuncFormatter
from PIL import Image

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402

# Colorblind-safe Okabe-Ito palette
COL = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "navy": "#1B365D",
    "slate": "#4A5568",
    "gray": "#8C96A0",
}


def _fmt_pow10(val: float, _pos: Any = None) -> str:
    if val <= 0:
        return "0"
    exp = math.log10(val)
    if abs(exp - round(exp)) < 1e-6:
        k = int(round(exp))
        if k == 0:
            return "1"
        if k == 1:
            return "10"
        if k == -1:
            return "0.1"
        return f"1e{k}"
    return f"{val:.2g}"


def _fmt_symlog(val: float, _pos: Any = None) -> str:
    if val == 0:
        return "0"
    sgn = "-" if val < 0 else "+"
    aval = abs(val)
    exp = math.log10(aval)
    if abs(exp - round(exp)) < 1e-6:
        k = int(round(exp))
        return f"{sgn}1e{k}"
    return f"{val:.1e}"


def _fmt_area(val: float, _pos: Any = None) -> str:
    iv = int(round(val))
    if iv >= 1024 and iv % 1024 == 0:
        return f"{iv // 1024}k"
    return str(iv)


def _style_ax(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, which="major", linestyle=":", linewidth=0.5, color="#CBD5E0", alpha=0.8)
    ax.set_axisbelow(True)


def make_fig1_s1(s1: dict[str, Any]) -> dict[str, Any]:
    plt = C.setup_matplotlib()
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.85), dpi=300)
    fig.subplots_adjust(left=0.065, right=0.985, bottom=0.145, top=0.87, wspace=0.31)

    # --- Panel (a): task_map M_m(A) across m = 0..4 ---
    ax = axes[0]
    _style_ax(ax)
    rows_tm = s1["scale_maps"]["task_map"]["rows"]
    areas = np.array([r["area"] for r in rows_tm], dtype=float)
    slopes_tm = s1["scale_maps"]["task_map"]["top4_log_log_slopes"]
    m_styles = [
        ("0", COL["slate"], "o", "m=0 (slope -1.00)"),
        ("1", COL["sky"], "s", "m=1 (log A)"),
        ("2", COL["blue"], "^", f"m=2 (slope +{slopes_tm['2']:.2f})"),
        ("3", COL["orange"], "D", f"m=3 (slope +{slopes_tm['3']:.2f})"),
        ("4", COL["vermilion"], "v", f"m=4 (slope +{slopes_tm['4']:.2f})"),
    ]
    for ms, col, mk, lbl in m_styles:
        vals = np.array([r["M_laurent"][ms] for r in rows_tm], dtype=float)
        ax.loglog(areas, vals, color=col, marker=mk, markersize=3.8, linewidth=1.4, label=lbl)
        # Highlight 192-bit Arb direct-pole certified rungs (A <= 1024) with open ring
        arb_mask = areas <= 1024.5
        ax.loglog(
            areas[arb_mask],
            vals[arb_mask],
            linestyle="none",
            marker="o",
            markersize=6.2,
            markerfacecolor="none",
            markeredgecolor=col,
            markeredgewidth=0.75,
        )
    ax.set_title("(a) Task map: M_m(A) = sum |r_j| / z_j^m", fontweight="bold", pad=7)
    ax.set_xlabel("Horizon area rung A  (ring = 192-bit Arb pole-certified)")
    ax.set_ylabel("Dispersive ghost moment M_m(A)  [M_P units]")
    ax.set_xscale("log", base=2)
    ax.set_xticks([128, 512, 2048, 8192, 32768])
    ax.xaxis.set_major_formatter(FuncFormatter(_fmt_area))
    ax.set_ylim(1e-8, 3e35)
    ax.set_yticks([1e-6, 1e0, 1e6, 1e12, 1e18, 1e24, 1e30])
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_pow10))
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, edgecolor="#CBD5E0", fontsize=6.6)

    # --- Panel (b): Fixed UV cutoffs & MPS(3,2) blowup ---
    ax = axes[1]
    _style_ax(ax)
    rows_mp = s1["scale_maps"]["fixed_MP"]["rows"]
    rows_smg = s1["scale_maps"]["fixed_Lambda_SMG"]["rows"]
    m2_mp = np.array([r["M_laurent"]["2"] for r in rows_mp], dtype=float)
    m3_mp = np.array([r["M_laurent"]["3"] for r in rows_mp], dtype=float)
    m2_smg = np.array([r["M_laurent"]["2"] for r in rows_smg], dtype=float)
    mps_mp = np.array([abs(r["mps32_j2_hh_dimless"]) for r in rows_mp], dtype=float)
    mps_smg = np.array([abs(r["mps32_j2_hh_dimless"]) for r in rows_smg], dtype=float)

    ax.loglog(areas, m2_mp, color=COL["blue"], marker="^", markersize=3.6, label="fixed M_P: M_2 (~A^2)")
    ax.loglog(areas, m3_mp, color=COL["navy"], marker="D", markersize=3.4, linestyle="--", label="fixed M_P: M_3 (~A^4)")
    ax.loglog(areas, m2_smg, color=COL["orange"], marker="s", markersize=3.5, label="fixed Lambda_SMG: M_2 (~A^2)")
    ax.loglog(areas, mps_mp, color=COL["purple"], marker="o", markersize=3.5, linestyle=":", label="|Delta_MPS| fixed M_P (~A^4)")
    ax.loglog(areas, mps_smg, color=COL["vermilion"], marker="v", markersize=4.0, linewidth=1.6, label="|Delta_MPS| Lambda_SMG (~A^4)")

    # W26-1R2 pure_g2 rejection floor (~318)
    ax.axhline(318.0, color=COL["green"], linestyle="-.", linewidth=1.15)
    ax.text(
        1800.0,
        45.0,
        "W26-1R2 g_2 reject (~318)",
        color=COL["green"],
        fontsize=6.5,
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.2", "facecolor": "white", "edgecolor": "none", "alpha": 0.85},
    )
    ax.annotate(
        "3.05e6 at A=65536\n(fails 8/10 W26-1R2)",
        xy=(65536, mps_smg[-1]),
        xytext=(2400, 1.5e-2),
        fontsize=6.5,
        color=COL["vermilion"],
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#FFF5F5", "edgecolor": COL["vermilion"], "lw": 0.6},
        arrowprops={"arrowstyle": "->", "color": COL["vermilion"], "lw": 1.0, "connectionstyle": "arc3,rad=0.18"},
    )

    ax.set_title("(b) Fixed-cutoff blowup & MPS(3,2) J=2 shift", fontweight="bold", pad=7)
    ax.set_xlabel("Horizon area rung A")
    ax.set_ylabel("Moment or |Delta_MPS(3,2)| magnitude")
    ax.set_xscale("log", base=2)
    ax.set_xticks([128, 512, 2048, 8192, 32768])
    ax.xaxis.set_major_formatter(FuncFormatter(_fmt_area))
    ax.set_ylim(1e-6, 5e14)
    ax.set_yticks([1e-6, 1e-3, 1e0, 1e3, 1e6, 1e9, 1e12])
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_pow10))
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#CBD5E0", fontsize=6.2)

    # --- Panel (c): IR-truncated ghost moments converging to O(1) continuum wrong-sign cut ---
    ax = axes[2]
    _style_ax(ax)
    cont_mp = s1["scale_maps"]["fixed_MP"]["continuum_wrong_sign_cut_at_top_lam2"]
    for ms, col, mk, lbl in [
        ("0", COL["slate"], "o", "m=0"),
        ("1", COL["sky"], "s", "m=1"),
        ("2", COL["blue"], "^", "m=2"),
        ("3", COL["orange"], "D", "m=3"),
        ("4", COL["vermilion"], "v", "m=4"),
    ]:
        denom = float(cont_mp[ms])
        ratios = np.array([r["ir_truncated_M"][ms] / denom for r in rows_mp], dtype=float)
        ax.semilogx(areas, ratios, color=col, marker=mk, markersize=3.8, linewidth=1.35, label=f"{lbl} (top={ratios[-1]:.3f})")

    ax.axhline(1.0, color="#2D3748", linestyle="--", linewidth=1.0, label="Continuum cut d nu_inf(t)")
    ax.set_title("(c) IR-cut ghosts (z_j >= 1e-4 L^2) -> O(1) cut", fontweight="bold", pad=7)
    ax.set_xlabel("Horizon area rung A  (fixed M_P)")
    ax.set_ylabel("Ratio M_m^trunc(A) / M_m^cont")
    ax.set_xscale("log", base=2)
    ax.set_xticks([128, 512, 2048, 8192, 32768])
    ax.xaxis.set_major_formatter(FuncFormatter(_fmt_area))
    ax.set_ylim(0.0, 1.12)
    ax.set_yticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, edgecolor="#CBD5E0", fontsize=6.4)

    saved = C.save_clean_figure(fig, C.FIGURES / "fig1_s1_gap_ghost_amplification")
    plt.close(fig)
    return saved


def make_fig2_s2(s2: dict[str, Any]) -> dict[str, Any]:
    plt = C.setup_matplotlib()
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.85), dpi=300)
    fig.subplots_adjust(left=0.065, right=0.985, bottom=0.145, top=0.87, wspace=0.31)

    # --- Panel (a): Multi-spin optical dual floors vs IR elastic box absorption b_J ---
    ax = axes[0]
    _style_ax(ax)
    mb = s2["mechanisms"]["mech_b_regge_continuum"]
    spins = np.array([0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20], dtype=float)
    b_j = np.array([mb["ir_b_J"][str(int(j))] for j in spins], dtype=float)
    a_j_sq = np.array([mb["ir_a_J"][str(int(j))] ** 2 for j in spins], dtype=float)
    floor_w43 = s2["optical_duals"]["two_spin_w43_fusion_a"]["max_absorption_floor_float"]
    floor_mm = s2["optical_duals"]["multispin_J0_20"]["minimax_absorption_floor_float"]
    floor_sum = s2["optical_duals"]["multispin_J0_20"]["sum_absorption_floor_float"]

    ax.semilogy(spins, b_j, color=COL["blue"], marker="o", markersize=4.2, linewidth=1.6, label="Box absorption b_J (mech b, c)")
    ax.semilogy(spins, a_j_sq, color=COL["green"], marker="s", markersize=3.8, linestyle="--", linewidth=1.3, label="Elastic threshold a_J^2")
    ax.axhline(floor_sum, color=COL["purple"], linestyle=":", linewidth=1.2, label=f"11-spin sum floor ({floor_sum:.1f})")
    ax.axhline(floor_mm, color=COL["vermilion"], linestyle="-.", linewidth=1.2, label=f"11-spin minimax 4 H_20^2 ({floor_mm:.2f})")
    ax.axhline(floor_w43, color=COL["orange"], linestyle="--", linewidth=1.2, label=f"W43-FUSION-A 625/36 ({floor_w43:.2f})")

    ax.set_title("(a) IR optical absorption b_J vs dual floors", fontweight="bold", pad=7)
    ax.set_xlabel("Even partial-wave spin J  (s / M^2 = 1e-4)")
    ax.set_ylabel("Order-s^2 coefficient  (dimensionless)")
    ax.set_xticks([0, 4, 8, 12, 16, 20])
    ax.set_ylim(8.0, 5e4)
    ax.set_yticks([1e1, 1e2, 1e3, 1e4])
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_pow10))
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.675), frameon=True, framealpha=0.94, edgecolor="#CBD5E0", fontsize=6.1)

    # --- Panel (b): Coupled multi-channel partial-wave unitarity min eig vs s/M^2 ---
    ax = axes[1]
    _style_ax(ax)
    mech_specs = [
        ("mech_a_mandelstam_ds", COL["vermilion"], "x", "--", "Mech (a): Mandelstam DS (FAIL)"),
        ("mech_b_regge_continuum", COL["blue"], "o", "-", "Mech (b): Pole-free Regge (PASS)"),
        ("mech_c_hybrid_finite_width", COL["green"], "^", ":", "Mech (c): Hybrid finite-width (PASS)"),
    ]
    for mkey, col, mk, ls, lbl in mech_specs:
        erows = s2["mechanisms"][mkey]["unitarity_energy_rows"]
        xs = np.array([r["s_over_M2"] for r in erows], dtype=float)
        ys = np.array([r["min_eig_all"] for r in erows], dtype=float)
        ax.plot(xs, ys, color=col, marker=mk, markersize=4.2 if mk == "x" else 3.4, linestyle=ls, linewidth=1.4, label=lbl)

    ax.axhline(0.0, color="#1A202C", linewidth=1.0)
    ax.axhspan(-5e-9, 0.0, color=COL["vermilion"], alpha=0.09)
    ax.text(2e-8, -2.2e-12, "Unitarity violation (min eig < 0)", color=COL["vermilion"], fontsize=6.4, fontweight="bold")
    ax.annotate(
        "Mech (a): -8.29e-11\n(s=25.5 M^2, C-, J=20)",
        xy=(25.5, -8.2938e-11),
        xytext=(3e-6, -9e-10),
        fontsize=6.3,
        color=COL["vermilion"],
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#FFF5F5", "edgecolor": COL["vermilion"], "lw": 0.6},
        arrowprops={"arrowstyle": "->", "color": COL["vermilion"], "lw": 0.95},
    )

    ax.set_title("(b) Coupled (hh, h-g, gg) unitarity J = 0..20", fontweight="bold", pad=7)
    ax.set_xlabel("Center-of-mass energy s / M_UV^2")
    ax.set_ylabel("min eig(Im F_J - F_J^dag F_J)")
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=1e-13, linscale=0.3)
    ax.set_xticks([1e-8, 1e-6, 1e-4, 1e-2, 1e0, 1e2])
    ax.xaxis.set_major_formatter(FuncFormatter(_fmt_pow10))
    ax.set_ylim(-5e-9, 5e-6)
    ax.set_yticks([-1e-10, -1e-12, 0.0, 1e-12, 1e-10, 1e-8, 1e-6])
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_symlog))
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#CBD5E0", fontsize=6.1)

    # --- Panel (c): Live W26-1R2 gate margins across g2_hat scan ---
    ax = axes[2]
    _style_ax(ax)
    g2_rows = s2["scans"]["coupled_only_g2_scan"]
    g2_vals = np.array([r["g2_hat"] for r in g2_rows], dtype=float)
    sc_m = np.array([r["min_single_margin"] for r in g2_rows], dtype=float)
    cm_m = np.array([r["min_coupled_margin"] for r in g2_rows], dtype=float)

    # Shade exact live W26-1R2 zones
    ax.axvspan(-335.0, -315.0, color=COL["vermilion"], alpha=0.14)
    ax.axvspan(-315.0, -275.0, color=COL["orange"], alpha=0.18)
    ax.axvspan(-275.0, 30.0, color=COL["green"], alpha=0.10)

    ax.plot(g2_vals, sc_m, color=COL["blue"], marker="o", markersize=4.0, linewidth=1.5, label="Min single-channel margin")
    ax.plot(g2_vals, cm_m, color=COL["vermilion"], marker="s", markersize=4.0, linewidth=1.5, linestyle="--", label="Min coupled-SDP margin")
    ax.axhline(0.0, color="#1A202C", linewidth=1.0)

    # Plot live mech_b & mech_c points at g2_hat = +2.0
    mb_sc = s2["mechanisms"]["mech_b_regge_continuum"]["w26_1r2_live_response"]["min_single_channel_margin"]
    mb_cm = s2["mechanisms"]["mech_b_regge_continuum"]["w26_1r2_live_response"]["min_coupled_margin"]
    ax.scatter([2.0], [mb_sc], color=COL["green"], edgecolor="#1A202C", s=44, zorder=6, label="Mech (b, c): ADMISSIBLE")
    ax.scatter([2.0], [mb_cm], color=COL["green"], edgecolor="#1A202C", s=44, zorder=6)

    ax.text(-135.0, 240.0, "ADMISSIBLE\n(mech b, c)", color=COL["green"], fontsize=6.7, fontweight="bold", ha="center")
    ax.annotate(
        "COUPLED\nSDP ONLY",
        xy=(-295.0, 145.0),
        xytext=(-235.0, 190.0),
        color="#975A16",
        fontsize=6.1,
        fontweight="bold",
        ha="center",
        arrowprops={"arrowstyle": "->", "color": "#975A16", "lw": 0.85},
    )
    ax.text(
        -135.0,
        -60.0,
        "S1 ghost shift (-3.05e6): REJECT (8/10)\nbeta_hat boundary: 10.0 OK -> 10.4 REJECT",
        fontsize=6.0,
        color=COL["slate"],
        ha="center",
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#F7FAFC", "edgecolor": "#CBD5E0", "lw": 0.7},
    )

    ax.set_title("(c) Live W26-1R2 gate margins (M = 3.29e15 GeV)", fontweight="bold", pad=7)
    ax.set_xlabel("Dimensionless photon Wilson ratio g2_hat")
    ax.set_ylabel("W26-1R2 gate margin  (> 0 passes)")
    ax.set_xlim(-335.0, 25.0)
    ax.set_ylim(-88.0, 310.0)
    ax.set_xticks([-320, -240, -160, -80, 0])
    ax.legend(loc="lower right", bbox_to_anchor=(0.99, 0.24), frameon=True, framealpha=0.94, edgecolor="#CBD5E0", fontsize=6.0)

    saved = C.save_clean_figure(fig, C.FIGURES / "fig2_s2_scattering_and_w261r2")
    plt.close(fig)
    return saved


def audit_figures(fig_stems: list[str]) -> dict[str, Any]:
    reports: dict[str, Any] = {}
    all_ok = True
    for stem in fig_stems:
        pdf_path = C.FIGURES / f"{stem}.pdf"
        png_path = C.FIGURES / f"{stem}.png"
        proc = subprocess.run(
            ["pdffonts", str(pdf_path)],
            capture_output=True,
            text=True,
            check=True,
        )
        lines = [ln.strip() for ln in proc.stdout.splitlines()[2:] if ln.strip()]
        fonts = []
        arial_only = len(lines) > 0
        all_embedded = len(lines) > 0
        for ln in lines:
            parts = ln.split()
            fname = parts[0].split("+", 1)[-1]
            # pdffonts columns from right: ... emb sub uni obj gen
            emb = parts[-5] if len(parts) >= 6 else "no"
            fonts.append({"name": fname, "embedded": emb})
            if "arial" not in fname.lower():
                arial_only = False
            if emb != "yes":
                all_embedded = False
        fonts.sort(key=lambda d: d["name"])

        with Image.open(png_path) as im:
            dpi = im.info.get("dpi", (0, 0))
            width, height = im.size
        dpi_ok = abs(float(dpi[0]) - 300.0) < 1.0 and abs(float(dpi[1]) - 300.0) < 1.0
        pdf_clean = C.BANNED_TOKEN.encode() not in pdf_path.read_bytes().lower()
        png_clean = C.BANNED_TOKEN.encode() not in png_path.read_bytes().lower()
        ok = bool(arial_only and all_embedded and dpi_ok and pdf_clean and png_clean)
        all_ok = all_ok and ok
        reports[stem] = {
            "pdf": pdf_path.name,
            "png": png_path.name,
            "fonts": fonts,
            "arial_only": arial_only,
            "all_embedded": all_embedded,
            "png_dpi": [round(float(dpi[0]), 2), round(float(dpi[1]), 2)],
            "png_size_px": [int(width), int(height)],
            "dpi_300_ok": dpi_ok,
            "pdf_banned_token_free": pdf_clean,
            "png_banned_token_free": png_clean,
            "ok": ok,
        }
    return {"all_figures_ok": all_ok, "figures": reports}


def main() -> dict[str, Any]:
    s1 = C.read_json(C.RESULTS / "s1_gap_ghost_moments.json")
    s2 = C.read_json(C.RESULTS / "s2_spin2_photon_scattering.json")
    make_fig1_s1(s1)
    make_fig2_s2(s2)
    audit = audit_figures([
        "fig1_s1_gap_ghost_amplification",
        "fig2_s2_scattering_and_w261r2",
    ])
    C.write_json(C.RESULTS / "figures_audit.json", audit)
    C.record_decision(
        "F",
        "Generated Arial-only PDF + 300-dpi PNG figures for Pillar S1 and Pillar S2",
        "Visualizes S1 IR amplification (A^3/A^6/A^9 task map, A^2/A^4/A^6 fixed cutoffs, O(1) continuum cut) "
        "and S2 multi-spin duals, coupled partial-wave unitarity across mechanisms (a)-(c), and live W26-1R2 gate zones",
        f"all_figures_ok={audit['all_figures_ok']}; figures={sorted(audit['figures'].keys())}",
    )
    if not audit["all_figures_ok"]:
        raise RuntimeError(f"Figure audit failed: {audit}")
    return audit


if __name__ == "__main__":
    res = main()
    print(C.dumps_strict(res))
