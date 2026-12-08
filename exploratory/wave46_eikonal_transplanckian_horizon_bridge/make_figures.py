"""Publication-quality Arial-only PDF and 300-dpi PNG figures for Wave 46 Track 3
(W46-EIKONAL-BRIDGE).

Generates 3 multi-panel figures directly from results/e1_*, e2_*, e3_*.json:
  1. figures/fig1_e1_acv_eikonal_unitarity_causality.{pdf,png}
  2. figures/fig2_e2_tidal_vs_horizon_crossover.{pdf,png}
  3. figures/fig3_e3_principal3d_horizon_bridge.{pdf,png}

Audits every PDF via pdffonts (Arial-only) and every PNG via PIL (300 dpi),
verifies zero banned bytes in every output file, and writes results/figures_audit.json.
"""
from __future__ import annotations

import math
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
from PIL import Image

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402

# Colorblind-safe Okabe-Ito palette
C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_GOLD = "#E69F00"
C_DARK = "#222222"
C_GRAY = "#777777"
C_RED = "#B22222"


def _audit_pdf_fonts(pdf_path: Path) -> list[str]:
    if not shutil.which("pdffonts"):
        return []
    res = subprocess.run(["pdffonts", str(pdf_path)], capture_output=True, text=True, check=True)
    fonts: list[str] = []
    for line in res.stdout.splitlines()[2:]:
        parts = line.split()
        if parts:
            name = parts[0]
            if "+" in name:
                name = name.split("+", 1)[1]
            fonts.append(name)
    return sorted(set(fonts))


def _audit_png(png_path: Path) -> dict[str, Any]:
    with Image.open(png_path) as img:
        w, h = img.size
        dpi = img.info.get("dpi", (0, 0))
    return {"width": w, "height": h, "dpi": [round(float(dpi[0]), 1), round(float(dpi[1]), 1)]}


def _make_fig1(plt, e1: dict[str, Any]) -> dict[str, str]:
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.7), dpi=150)

    # Panel (a): Born unitarity violation vs Eikonal restoration across sqrt(s) in [0.01, 10] M_P
    ax = axes[0]
    rows = e1["primary_energy_sweep"]
    es = np.array([r["sqrt_s_M_P"] for r in rows], dtype=float)
    born_max = np.array([r["max_born_dag_s_ge_Rs"] for r in rows], dtype=float)
    eik_max = np.array([r["max_s_eik_dag_s_ge_Rs"] for r in rows], dtype=float)

    ax.axhline(1.0, color=C_DARK, lw=0.9, ls="--", label="Unitarity bound (1.0)")
    ax.loglog(es, born_max, "s--", color=C_ORANGE, ms=3.8, lw=1.4, label="Unresummed Born max eig(S^dag S)")
    ax.loglog(es, eik_max, "o-", color=C_BLUE, ms=3.8, lw=1.6, label="ACV Eikonal exp(2i delta) <= 1")
    ax.axvline(0.35, color=C_GRAY, lw=0.8, ls=":")
    ax.axvline(8.0, color=C_GREEN, lw=0.8, ls=":")
    ax.text(0.40, 140.0, "0.35 M_P\n(Born wall)", fontsize=6.2, color=C_GRAY)
    ax.text(6.6, 5500.0, "8 M_P\n(A=128)", fontsize=6.2, color=C_GREEN, ha="right")
    ax.set_xlabel("Center-of-Mass Energy sqrt(s) / M_P")
    ax.set_ylabel("Max Eigenvalue of S^dag S (b >= R_s)")
    ax.set_title("(a) Eikonal Unitarity Restoration")
    ax.set_ylim(0.5, 3e4)
    ax.legend(loc="upper left", frameon=True, framealpha=0.93, fontsize=6.1)
    ax.grid(True, which="both", alpha=0.22, lw=0.5)

    # Panel (b): Complex eikonal phase Re delta and Im delta vs b / R_s at 1 M_P & 10 M_P
    ax = axes[1]
    p1 = e1["plot_profiles"]["sqs_1p0"]
    p10 = e1["plot_profiles"]["sqs_10p0"]
    b1 = np.array(p1["b_over_Rs"], dtype=float)
    b10 = np.array(p10["b_over_Rs"], dtype=float)
    ax.loglog(b10, p10["Re_delta_hh"], "-", color=C_BLUE, lw=1.6, label="Re delta_hh (10 M_P)")
    ax.loglog(b10, p10["Re_delta_hpsi"], ":", color=C_SKY, lw=1.5, label="Re delta_h-psi (10 M_P)")
    ax.loglog(b10, np.maximum(p10["Im_delta_hh"], 1e-18), "--", color=C_ORANGE, lw=1.4, label="Im delta_hh (10 M_P)")
    ax.loglog(b1, p1["Re_delta_hh"], "-.", color=C_GREEN, lw=1.3, label="Re delta_hh (1 M_P)")
    ax.loglog(b1, np.maximum(p1["Im_delta_hh"], 1e-18), ":", color=C_PURPLE, lw=1.3, label="Im delta_hh (1 M_P)")
    ax.set_xlabel("Impact Parameter b / R_s(s)")
    ax.set_ylabel("Eikonal Phase Magnitude (rad)")
    ax.set_title("(b) 5-Channel Complex Phase Profile")
    ax.set_ylim(1e-6, 1e2)
    ax.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=5.9)
    ax.grid(True, which="both", alpha=0.22, lw=0.5)

    # Panel (c): CEMZ Shapiro time delay d(Re delta)/dE > 0 vs negative GB control
    ax = axes[2]
    p035 = e1["plot_profiles"]["sqs_0p35"]
    b035 = np.array(p035["b_over_Rs"], dtype=float)
    neg_val = e1["cemz_negative_control"]["min_dReDelta_dE_eigenvalue"]
    ax.axhline(0.0, color=C_DARK, lw=0.9)
    ax.plot(b10, p10["dReDelta_dE_3x3_min"], "-", color=C_BLUE, lw=1.6, label="min eig dRe(delta)/dE (10 M_P)")
    ax.plot(b1, p1["dReDelta_dE_3x3_min"], "--", color=C_GREEN, lw=1.5, label="min eig dRe(delta)/dE (1 M_P)")
    ax.plot(b035, p035["dReDelta_dE_3x3_min"], "-.", color=C_GOLD, lw=1.4, label="min eig dRe(delta)/dE (0.35 M_P)")
    ax.axhline(neg_val, color=C_RED, lw=1.2, ls=":", label=f"Bare GB neg. ctrl ({neg_val:.2f})")
    ax.fill_between([1.0, 300.0], -5.0, 0.0, color=C_RED, alpha=0.08)
    ax.text(12.0, -0.45, "Superluminal advance (< 0)", fontsize=6.1, color=C_RED)
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=0.1)
    ax.set_xlim(1.0, 300.0)
    ax.set_ylim(-3.5, 160.0)
    ax.set_xlabel("Impact Parameter b / R_s(s)")
    ax.set_ylabel("CEMZ Delay d(Re delta)/dE (M_P^-1)")
    ax.set_title("(c) CEMZ Causality vs Negative Control")
    ax.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=5.8)
    ax.grid(True, alpha=0.24, lw=0.5)

    fig.tight_layout(w_pad=1.5)
    out = C.save_clean_figure(fig, C.FIGURES / "fig1_e1_acv_eikonal_unitarity_causality")
    plt.close(fig)
    return out


def _make_fig2(plt, e2: dict[str, Any]) -> dict[str, str]:
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.7), dpi=150)

    # Panel (a): Length-scale trajectories at M_UV = 4.01e17 GeV (SM48 species ceiling)
    ax = axes[0]
    r_sp = e2["muv_rungs"][-1]
    pc = r_sp["plot_curve"]
    es = np.array(pc["sqrt_s_M_P"], dtype=float)
    rs = np.array(pc["R_s_M_P_inv"], dtype=float)
    bi = np.array(pc["b_I_M_P_inv"], dtype=float)
    babs1 = np.array(pc["b_abs_Im1_M_P_inv"], dtype=float)
    babs2 = np.array(pc["b_abs_2Im1_M_P_inv"], dtype=float)
    luv = r_sp["ell_UV_M_P_inv"]
    e_luv = r_sp["sqrt_s_Rs_eq_ell_UV_M_P"]
    e_bh = r_sp["sqrt_s_BH_Im1_M_P"]

    ax.loglog(es, rs, "-", color=C_DARK, lw=1.7, label="Schwarzschild R_s(s)")
    ax.axhline(luv, color=C_GREEN, lw=1.2, ls="--", label="UV length ell_UV = 1/M_UV")
    ax.loglog(es, bi, "-.", color=C_SKY, lw=1.3, label="Regge width b_I(s)")
    mask1 = babs1 > 0
    mask2 = babs2 > 0
    ax.loglog(es[mask1], babs1[mask1], "-", color=C_BLUE, lw=1.6, label="b_abs (Im delta = 1)")
    ax.loglog(es[mask2], babs2[mask2], ":", color=C_ORANGE, lw=1.3, label="b_abs (2 Im delta = 1)")
    ax.plot([e_luv], [luv], "s", color=C_GREEN, ms=5.0, zorder=5)
    ax.plot([e_bh], [r_sp["R_s_at_BH_Im1_M_P_inv"]], "o", color=C_RED, ms=5.5, zorder=6)
    ax.axvspan(e_bh, es[-1], color=C_ORANGE, alpha=0.10)
    ax.annotate(
        f"sqrt(s_BH)\n= {e_bh:.0f} M_P",
        xy=(e_bh, r_sp["R_s_at_BH_Im1_M_P_inv"]),
        xytext=(e_bh * 0.08, r_sp["R_s_at_BH_Im1_M_P_inv"] * 4.0),
        fontsize=6.0,
        color=C_RED,
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.9),
        bbox=dict(boxstyle="round,pad=0.2", fc="#F7F7F7", ec=C_GRAY, lw=0.5),
    )
    ax.set_xlabel("Center-of-Mass Energy sqrt(s) / M_P")
    ax.set_ylabel("Length Scale (M_P^-1)")
    ax.set_title("(a) Crossover at M_UV = 4.01e17 GeV")
    ax.set_ylim(1e-2, 1e4)
    ax.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=5.6)
    ax.grid(True, which="both", alpha=0.22, lw=0.5)

    # Panel (b): Crossover scales across all 4 M_UV rungs
    ax = axes[1]
    rungs = e2["muv_rungs"]
    muvs = np.array([r["M_UV_GeV"] for r in rungs], dtype=float)
    e_on = np.array([r["sqrt_s_onset_Im1_M_P"] for r in rungs], dtype=float)
    e_lu = np.array([r["sqrt_s_Rs_eq_ell_UV_M_P"] for r in rungs], dtype=float)
    e_bi = np.array([r["sqrt_s_Rs_eq_bI_M_P"] for r in rungs], dtype=float)
    e_bhs = np.array([r["sqrt_s_BH_Im1_M_P"] for r in rungs], dtype=float)

    ax.loglog(muvs, e_bhs, "o-", color=C_RED, ms=4.8, lw=1.6, label="sqrt(s_BH): R_s = b_abs (Im=1)")
    ax.loglog(muvs, e_bi, "^--", color=C_BLUE, ms=4.2, lw=1.3, label="R_s = b_I (Regge width)")
    ax.loglog(muvs, e_lu, "s-.", color=C_GREEN, ms=4.2, lw=1.4, label="R_s = ell_UV = 4 pi M_P^2 / M_UV")
    ax.loglog(muvs, e_on, "d:", color=C_PURPLE, ms=4.0, lw=1.2, label="Central onset Im delta(0) = 1")
    ax.set_xlabel("UV Continuum Scale M_UV (GeV)")
    ax.set_ylabel("Crossover Energy sqrt(s) / M_P")
    ax.set_title("(b) Four-Rung Horizon Dominance Scales")
    ax.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=5.8)
    ax.grid(True, which="both", alpha=0.22, lw=0.5)

    # Panel (c): Classical eikonal breakdown diagnostics around b ~ R_s(s)
    ax = axes[2]
    b_fine = np.geomspace(0.45, 10.0, 120)
    pm_param = 1.0 / (b_fine ** 2)
    ratio_31 = (2.0 / 3.0) / (b_fine ** 2)
    th_1pm = 2.0 / b_fine

    ax.axvspan(0.45, 1.0, color=C_RED, alpha=0.14, label="Collapse interior (b < R_s)")
    ax.axvspan(1.0, 1.5 * math.sqrt(3.0), color=C_GOLD, alpha=0.12, label="Capture collar (R_s..2.60 R_s)")
    ax.axvline(1.0, color=C_RED, lw=1.1, ls="--")
    ax.loglog(b_fine, pm_param, "-", color=C_BLUE, lw=1.6, label="PM parameter (R_s / b)^2")
    ax.loglog(b_fine, th_1pm, "--", color=C_DARK, lw=1.4, label="1PM deflection Theta_1PM (rad)")
    ax.loglog(b_fine, ratio_31, "-.", color=C_ORANGE, lw=1.5, label="3PM/1PM ratio (2/3)(R_s/b)^2")
    ax.axhline(1.0, color=C_GRAY, lw=0.8, ls=":")
    ax.set_xlim(0.45, 10.0)
    ax.set_ylim(5e-3, 10.0)
    ax.set_xlabel("Impact Parameter b / R_s(s)")
    ax.set_ylabel("Dimensionless PM / Deflection Scale")
    ax.set_title("(c) Classical Collapse Breakdown Boundary")
    ax.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=5.6)
    ax.grid(True, which="both", alpha=0.22, lw=0.5)

    fig.tight_layout(w_pad=1.5)
    out = C.save_clean_figure(fig, C.FIGURES / "fig2_e2_tidal_vs_horizon_crossover")
    plt.close(fig)
    return out


def _make_fig3(plt, e3: dict[str, Any]) -> dict[str, str]:
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.7), dpi=150)

    # Panel (a): O(A^-2) PRINCIPAL3D commutator defect vs O(A^0), O(A^-1), O(A^-2) scales at b = R_s
    ax = axes[0]
    lad = e3["principal3d_ladder_comparison"]
    rows = lad["rungs"]
    areas = np.array([r["A_Pl"] for r in rows], dtype=float)
    c1 = np.array([r["P3D_comm_single_OA2"] for r in rows], dtype=float)
    c2 = np.array([r["P3D_comm_two_OA2"] for r in rows], dtype=float)
    hopf = np.array([r["P3D_hopf_noncocomm_OA1"] for r in rows], dtype=float)
    q1 = np.array([r["quantum_1loop_rel_ellP2_over_Rs2_OA1"] for r in rows], dtype=float)
    uvt = np.array([r["uv_tidal_SM48_ellUV2_over_Rs2_OA1"] for r in rows], dtype=float)
    q2 = np.array([r["quantum_2loop_ellP4_over_Rs4_OA2"] for r in rows], dtype=float)
    a_min = lad["A_Pl_min_SM48_BH_Rs_ge_ell_UV"]

    ax.loglog(areas, uvt, "^-", color=C_GOLD, ms=3.5, lw=1.3, label="UV tidal (ell_UV/R_s)^2 ~ O(A^-1)")
    ax.loglog(areas, hopf, "d:", color=C_PURPLE, ms=3.3, lw=1.2, label="P3D Hopf |Delta-Delta^op| ~ O(A^-1)")
    ax.loglog(areas, q1, "s--", color=C_GREEN, ms=3.5, lw=1.4, label="1-loop rel. ell_P^2/R_s^2 = 4pi/A")
    ax.loglog(areas, c2, "o-", color=C_BLUE, ms=3.8, lw=1.6, label="P3D 2p comm. defect (slope -2.00)")
    ax.loglog(areas, c1, "o--", color=C_SKY, ms=3.2, lw=1.2, label="P3D 1p comm. defect ~ O(A^-2)")
    ax.loglog(areas, q2, ":", color=C_DARK, lw=1.2, label="2-loop (ell_P^2/R_s^2)^2 = 16pi^2/A^2")
    ax.axvline(a_min, color=C_RED, lw=1.0, ls="-.")
    ax.text(a_min * 1.15, 22.0, "SM48 BH min\nA = 11,650", fontsize=5.9, color=C_RED)
    ax.set_xlabel("Horizon Area A = 16 pi G_N s (Planck units)")
    ax.set_ylabel("Dimensionless Scale at b = R_s(s)")
    ax.set_title("(a) P3D O(A^-2) vs PM/Quantum/Tidal")
    ax.set_ylim(1e-8, 3e2)
    ax.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=5.3)
    ax.grid(True, which="both", alpha=0.22, lw=0.5)

    # Panel (b): W45-PRINCIPAL3D local area exponent alpha(A) vs analytic 1 - 1/(sqrt(A)+2)
    ax = axes[1]
    sp = e3["species_bound_vs_area_exponent"]
    alpha_ser = np.array(sp["W45_PRINCIPAL3D_alpha_local_series"], dtype=float)
    a_mids = np.sqrt(areas[:-1] * areas[1:])
    a_fine = np.geomspace(128.0, 1e6, 200)
    alpha_an = 1.0 - 1.0 / (np.sqrt(a_fine) + 2.0)

    ax.axhline(1.0, color=C_DARK, lw=0.9, ls="--", label="Exact area law (alpha = 1)")
    ax.semilogx(a_mids, alpha_ser, "o-", color=C_BLUE, ms=4.2, lw=1.4, label="W45-PRINCIPAL3D local alpha")
    ax.semilogx(a_fine, alpha_an, "--", color=C_ORANGE, lw=1.3, label="Boundary law 1 - 1/(sqrt(A)+2)")
    ax.plot([a_mids[-1]], [alpha_ser[-1]], "*", color=C_RED, ms=8.5, zorder=6, label=f"Top rung ({alpha_ser[-1]:.6f})")
    ax.set_xlabel("Horizon Area Midpoint A (Planck units)")
    ax.set_ylabel("Local Entropy Exponent alpha = d log S / d log A")
    ax.set_title("(b) Horizon Area Exponent Convergence")
    ax.set_ylim(0.85, 1.07)
    ax.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=5.9)
    ax.grid(True, alpha=0.24, lw=0.5)

    # Panel (c): Species-cell area bound vs W45-FERMIONSCAT certified species ceilings
    ax = axes[2]
    labels = [
        "Raw P3D\n(Planck cell)",
        "BH Saturation\n(200 ln 2)",
        "N_f = 48 Weyl\n(4.81e17 GeV)",
        "Full SM48\n(4.01e17 GeV)",
    ]
    cell_areas = [
        1.0,
        sp["BH_species_cell_min_area_Pl"],
        sp["Nf48_species_cell_area_Pl"],
        sp["SM48_species_cell_area_Pl"],
    ]
    colors = [C_ORANGE, C_GOLD, C_GREEN, C_BLUE]
    y_pos = np.arange(len(labels))
    ax.barh(y_pos, cell_areas, color=colors, height=0.58, edgecolor=C_DARK, linewidth=0.6)
    ax.axvline(sp["BH_species_cell_min_area_Pl"], color=C_RED, lw=1.1, ls="--")
    ax.set_xscale("log")
    ax.set_xlim(0.5, 6e3)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=6.4)
    ax.set_xlabel("Effective Horizon Cell Area (Planck Areas ell_P^2)")
    ax.set_title("(c) SM48 Species-Cell Headroom (> 6.6x)")
    notes = [
        "1.0 (138.6x over)",
        f"{cell_areas[1]:.1f} (BH min)",
        f"{cell_areas[2]:.1f} ({sp['Nf48_area_headroom_over_BH_min']:.2f}x)",
        f"{cell_areas[3]:.1f} ({sp['SM48_area_headroom_over_BH_min']:.2f}x)",
    ]
    for idx, (v, txt) in enumerate(zip(cell_areas, notes)):
        ax.text(v * 1.15, idx, txt, va="center", fontsize=5.9, color=C_DARK)
    ax.grid(True, axis="x", alpha=0.24, lw=0.5)

    fig.tight_layout(w_pad=1.5)
    out = C.save_clean_figure(fig, C.FIGURES / "fig3_e3_principal3d_horizon_bridge")
    plt.close(fig)
    return out


def build_all_figures() -> dict[str, Any]:
    e1 = C.read_json(C.RESULTS / "e1_acv_eikonal_resummation.json")
    e2 = C.read_json(C.RESULTS / "e2_tidal_horizon_crossover.json")
    e3 = C.read_json(C.RESULTS / "e3_principal3d_horizon_bridge.json")
    plt = C.setup_matplotlib()

    created = {
        "fig1": _make_fig1(plt, e1),
        "fig2": _make_fig2(plt, e2),
        "fig3": _make_fig3(plt, e3),
    }

    audit: dict[str, Any] = {}
    all_ok = True
    for key, files in created.items():
        pdf_p = C.FIGURES / files["pdf"]
        png_p = C.FIGURES / files["png"]
        fonts = _audit_pdf_fonts(pdf_p)
        arial_only = len(fonts) > 0 and all("arial" in f.lower() for f in fonts)
        png_info = _audit_png(png_p)
        dpi_ok = png_info["dpi"][0] >= 299.0 and png_info["dpi"][1] >= 299.0
        tok_b = C.BANNED_TOKEN.encode("ascii")
        clean_bytes = (tok_b not in pdf_p.read_bytes().lower()) and (tok_b not in png_p.read_bytes().lower())
        ok = pdf_p.exists() and png_p.exists() and arial_only and dpi_ok and clean_bytes
        all_ok = all_ok and ok
        audit[key] = {
            "pdf": files["pdf"],
            "png": files["png"],
            "pdf_fonts": fonts,
            "arial_only": arial_only,
            "png_info": png_info,
            "dpi_300_ok": dpi_ok,
            "clean_bytes": clean_bytes,
            "ok": ok,
        }

    out = {
        "schema_version": "w46_eikonal_bridge_figures_v1",
        "figures": audit,
        "all_figures_ok": all_ok,
    }
    C.write_json(C.RESULTS / "figures_audit.json", out)
    C.record_decision(
        "FIGS",
        "Built and audited 3 multi-panel Arial-only PDF and 300-dpi PNG figures",
        "Generated all figures directly from results/e1_*, e2_*, e3_*.json and audited with pdffonts and PIL",
        f"all_figures_ok={all_ok}; fonts={sorted({f for v in audit.values() for f in v['pdf_fonts']})}",
    )
    return out


if __name__ == "__main__":
    res = build_all_figures()
    print(C.dumps_strict(res))
    if not res["all_figures_ok"]:
        raise SystemExit(1)
