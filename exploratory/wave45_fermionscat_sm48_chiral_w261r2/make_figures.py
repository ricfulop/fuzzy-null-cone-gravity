"""Publication-quality Arial-only PDF and 300-dpi PNG figures for Wave 45 Track 3 (W45-FERMIONSCAT).

Generates 3 multi-panel figures directly from results/p1_*, p2_*, p3_*.json:
  1. figures/fig1_p1_chiral_5channel_unitarity.{pdf,png}
  2. figures/fig2_p2_species_scale_ceiling.{pdf,png}
  3. figures/fig3_p3_w261r2_taylor_and_boundaries.{pdf,png}

Audits every PDF via pdffonts (Arial-only) and every PNG via PIL (300 dpi),
and verifies zero banned bytes in every output file. Writes results/figures_audit.json.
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


def _make_fig1(plt, p1: dict[str, Any]) -> dict[str, str]:
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.65), dpi=150)

    # Panel (a): Clean unshifted UV partial waves vs legacy tu_factor negative artifact (J = 0..40)
    ax = axes[0]
    tu = p1["tu_factor_elimination_audit"]
    js = [int(k) for k in sorted(tu["clean_min_by_J"].keys(), key=int)]
    clean_vals = [max(tu["clean_min_by_J"][str(J)], 1e-24) for J in js]
    leg_vals = [tu["legacy_min_by_J"][str(J)] for J in js]
    ax.axhline(0.0, color=C_DARK, lw=0.8, ls="-")
    ax.plot(js, clean_vals, "o-", color=C_BLUE, ms=3.4, lw=1.4, label="Clean unshifted f_UV (all >= 0)")
    ax.plot(js, leg_vals, "s--", color=C_ORANGE, ms=3.2, lw=1.2, label="Legacy tu_factor (20 spins < 0)")
    ax.set_yscale("symlog", linthresh=1e-23)
    ax.set_xlabel("Bosonic Spin J (even, J = 0..40)")
    ax.set_ylabel("Min UV Im T_J (M_P = 1)")
    ax.set_title("(a) Zero tu_factor High-Spin Artifact")
    ax.axvline(30, color=C_GRAY, lw=0.8, ls=":")
    ax.text(30.6, 1e-18, "Diag\nJ>30", fontsize=6.5, color=C_GRAY)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=6.6)
    ax.grid(True, alpha=0.25, lw=0.5)

    # Panel (b): Half-integer fermionic partial waves at alpha = 5.5 (h-psi beta=3 & gamma-psi)
    ax = axes[1]
    twoj_hp = C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["twoJ_hpsi_beta3"]
    j_hp = [x / 2.0 for x in twoj_hp]
    twoj_gp = C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["twoJ_gpsi_half"]
    j_gp = [x / 2.0 for x in twoj_gp]
    mb_c = p1["mechanisms"]["mech_b_sm48_pole_free"]["sample_alpha55_curves"]
    mc_c = p1["mechanisms"]["mech_c_sm48_hybrid"]["sample_alpha55_curves"]
    ax.semilogy(j_hp, mb_c["hpsi_beta3_nl_eig"], "o-", color=C_BLUE, ms=2.8, lw=1.3, label="mech_b: h-psi (beta=3) NL eig")
    ax.semilogy(j_hp, mc_c["hpsi_beta3_nl_eig"], "^--", color=C_GREEN, ms=2.8, lw=1.2, label="mech_c: h-psi (beta=3) NL eig")
    ax.semilogy(j_gp, mb_c["gpsi_12_im_T"], "s:", color=C_GOLD, ms=2.5, lw=1.1, label="mech_b: gamma-psi (1/2) Im T_J")
    ax.set_xlabel("Half-Integer Fermionic Spin J (1/2..59/2)")
    ax.set_ylabel("Im T_J - |T_J|^2  at s = 5.5 M_UV^2")
    ax.set_title("(b) Half-Integer Unitarity (A3g Corridor)")
    ax.text(11.5, 4.5e-9, "Max b_tilde = 60 << 16,812 (A3g)", fontsize=6.5, color=C_DARK,
            bbox=dict(boxstyle="round,pad=0.25", fc="#F7F7F7", ec=C_GRAY, lw=0.5))
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=6.4)
    ax.grid(True, alpha=0.25, lw=0.5)

    # Panel (c): Fixed-t < 0 Regge growth exponents across all 9 channels (strictly < 2.0)
    ax = axes[2]
    ch_order = ["hh_pp", "gg_pp", "psipsi_pp", "hg_pp", "hg_pm", "hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32"]
    ch_labels = ["hh", "gg", "psi-psi", "hg++", "hg+-", "h-psi 3/2", "h-psi 5/2", "g-psi 1/2", "g-psi 3/2"]
    eb = [p1["mechanisms"]["mech_b_sm48_pole_free"]["regge_fixed_t"]["channel_exponents"][c] for c in ch_order]
    ec = [p1["mechanisms"]["mech_c_sm48_hybrid"]["regge_fixed_t"]["channel_exponents"][c] for c in ch_order]
    x = np.arange(len(ch_order))
    w_bar = 0.36
    ax.bar(x - w_bar / 2, eb, width=w_bar, color=C_BLUE, label="mech_b (pole-free)")
    ax.bar(x + w_bar / 2, ec, width=w_bar, color=C_ORANGE, label="mech_c (hybrid)")
    ax.axhline(2.0, color="#B22222", lw=1.2, ls="--", label="s^2 Regge bound (2.0)")
    ax.set_xticks(x)
    ax.set_xticklabels(ch_labels, rotation=38, ha="right", fontsize=6.5)
    ax.set_ylim(0.0, 2.25)
    ax.set_ylabel("Fixed-t Regge Exponent (t = -0.5 M^2)")
    ax.set_title("(c) All-Channel Regge Softening (< 2.0)")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=6.4)
    ax.grid(True, axis="y", alpha=0.25, lw=0.5)

    fig.tight_layout(w_pad=1.5)
    out = C.save_clean_figure(fig, C.FIGURES / "fig1_p1_chiral_5channel_unitarity")
    plt.close(fig)
    return out


def _make_fig2(plt, p2: dict[str, Any]) -> dict[str, str]:
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.65), dpi=150)

    # Panel (a): Coupled SM48 & N_f=48 binding UV eigenvalue (2 Im F_2 - F_2^dag F_2) vs M_UV
    ax = axes[0]
    m_vals = np.array(p2["plot_curves"]["M_UV_GeV"])
    y_sm = np.array(p2["plot_curves"]["binding_uv20_eig_2ImF_SM48"])
    y_f48 = np.array(p2["plot_curves"]["binding_uv20_eig_2ImF_Nf48"])
    lsp_sm = p2["exact_species_ceilings_primary"]["full_SM48_cW_73_30"]["lambda_sp_GeV"]
    lsp_f = p2["exact_species_ceilings_primary"]["fermions_Nf48_cW_6_5"]["lambda_sp_GeV"]
    half_mp = 0.5 * float(C.M_P_GEV_Q)

    ax.axhline(0.0, color=C_DARK, lw=0.9)
    ax.plot(m_vals, y_sm, "-", color=C_BLUE, lw=1.6, label="Full SM48 (c_W = 73/30)")
    ax.plot(m_vals, y_f48, "--", color=C_GREEN, lw=1.5, label="48 Weyl fermions (c_W = 6/5)")
    ax.axvline(lsp_sm, color=C_BLUE, lw=0.9, ls=":")
    ax.axvline(lsp_f, color=C_GREEN, lw=0.9, ls=":")
    ax.axvline(half_mp, color=C_ORANGE, lw=1.0, ls="-.", label="W26-1R2 0.5 M_P wall")
    ax.plot([lsp_sm, lsp_f], [0.0, 0.0], "o", color="#B22222", ms=4.5, zorder=5)
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=1e-3)
    ax.set_xlabel("UV Scale M_UV (GeV)")
    ax.set_ylabel("Binding UV eig(2 Im F_2 - F_2^dag F_2)")
    ax.set_title("(a) Coupled SM48 Unitarity Zero-Crossings")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=6.2)
    ax.grid(True, alpha=0.25, lw=0.5)

    # Panel (b): Exact 1/sqrt(N_f) species-scale law across N_f in {1, 4, 16, 48, 96, 192}
    ax = axes[1]
    nf_rows = p2["nf_scaling_law"]["rows"]
    nfs = np.array([r["N_f"] for r in nf_rows], dtype=float)
    l_ann = np.array([r["lambda_sp_over_M_P_pure_ann"] for r in nf_rows], dtype=float)
    l_full = np.array([r["lambda_sp_over_M_P_full"] for r in nf_rows], dtype=float)
    nf_fine = np.geomspace(1.0, 220.0, 100)
    c_fit = l_ann[0] * math.sqrt(nfs[0])
    ax.loglog(nf_fine, c_fit / np.sqrt(nf_fine), "-", color=C_DARK, lw=1.1, alpha=0.75, label="Exact C / sqrt(N_f) law")
    ax.loglog(nfs, l_ann, "o", color=C_BLUE, ms=5.0, label="s-channel annihilation (err 3.9e-13)")
    ax.loglog(nfs, l_full, "s--", color=C_ORANGE, ms=4.2, lw=1.1, label="Full coupled (t-pole + s-ann)")
    ax.axvline(48, color=C_GREEN, lw=0.9, ls=":")
    ax.text(52, 0.45, "SM48\nN_f=48", fontsize=6.6, color=C_GREEN)
    ax.set_xlabel("Number of Chiral Weyl Fermions N_f")
    ax.set_ylabel("Species Ceiling Lambda_sp / M_P")
    ax.set_title("(b) Exact 1/sqrt(N_f) Scaling Law")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=6.2)
    ax.grid(True, which="both", alpha=0.22, lw=0.5)

    # Panel (c): Scale hierarchy & multi-horizon sensitivity (log GeV horizontal bars)
    ax = axes[2]
    h_rows = p2["multi_horizon_sensitivity_table"]
    h_map = {r["alpha_max"]: r for r in h_rows}
    labels = [
        "Lambda_SMG",
        "1e17 GeV rung",
        "SM48 (alpha<=100.5)",
        "SM48 (alpha<=20.5)",
        "N_f=48 (alpha<=20.5)",
        "W26-1R2 0.5 M_P",
        "Planck M_P",
    ]
    vals = [
        float(C.LAMBDA_SMG_GEV_Q),
        1e17,
        h_map[100.5]["lambda_sp_SM48_GeV"],
        lsp_sm,
        lsp_f,
        half_mp,
        float(C.M_P_GEV_Q),
    ]
    colors = [C_GREEN, C_SKY, C_PURPLE, C_BLUE, C_BLUE, C_GOLD, C_ORANGE]
    y_pos = np.arange(len(labels))
    ax.barh(y_pos, vals, color=colors, height=0.62, edgecolor=C_DARK, linewidth=0.5)
    ax.set_xscale("log")
    ax.set_xlim(1e15, 2.5e19)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=6.7)
    ax.set_xlabel("Energy Scale (GeV)")
    ax.set_title("(c) SM48 Scale Hierarchy & Horizons")
    for idx, v in enumerate(vals):
        ax.text(v * 1.12, idx, f"{v:.2e}", va="center", fontsize=6.1, color=C_DARK)
    ax.grid(True, axis="x", alpha=0.25, lw=0.5)

    fig.tight_layout(w_pad=1.5)
    out = C.save_clean_figure(fig, C.FIGURES / "fig2_p2_species_scale_ceiling")
    plt.close(fig)
    return out


def _make_fig3(plt, p3: dict[str, Any]) -> dict[str, str]:
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.65), dpi=150)

    # Panel (a): All 10 live W26-1R2 margins for mech_b (strict & matched) and mech_c (strict)
    ax = axes[0]
    sb = p3["live_w261r2_scores"]["mech_b_sm48_pole_free"]["primary_strict_c_hh_0_dimensionless_M"]
    mb = p3["live_w261r2_scores"]["mech_b_sm48_pole_free"]["primary_matched_R4_c_hh_dimensionless_M"]
    sc = p3["live_w261r2_scores"]["mech_c_sm48_hybrid"]["primary_strict_c_hh_0_dimensionless_M"]

    sc_keys = sorted(sb["single_channel_margins"].keys())
    cm_keys = sorted(sb["coupled_multichannel_margins"].keys())
    all_keys = sc_keys + cm_keys
    label_map = {
        "A1c_gg_2x2_rn_wgc": "A1c:gg_2x2",
        "A1c_lin_beta": "A1c:lin_beta",
        "A1c_pure_g2": "A1c:pure_g2",
        "A5_cartesian_rn_wgc": "A5:cart_rn_wgc",
        "A5_single_g2": "A5:single_g2",
        "W26_1R_hgamma_beta2_univ": "hg:beta2_univ",
        "W26_1R_witness_pure_g2": "C:pure_g2",
        "W26_1R_witness_rn_wgc_2x2": "C:rn_wgc_2x2",
        "W26_1R_witness_rn_wgc_4x4": "C:rn_wgc_4x4",
        "W26_1R_witness_rn_wgc_5x5": "C:rn_wgc_5x5",
    }
    short_names = [label_map.get(k, k[:15]) for k in all_keys]

    def _vals(resp):
        return [resp["single_channel_margins"][k] for k in sc_keys] + [resp["coupled_multichannel_margins"][k] for k in cm_keys]

    vb = _vals(sb)
    vbm = _vals(mb)
    vc = _vals(sc)
    y = np.arange(len(all_keys))
    h = 0.26
    ax.barh(y - h, vb, height=h, color=C_BLUE, label="mech_b (c_hh=0)")
    ax.barh(y, vbm, height=h, color=C_SKY, label="mech_b (c_hh=g0)")
    ax.barh(y + h, vc, height=h, color=C_ORANGE, label="mech_c (c_hh=0)")
    ax.set_xscale("log")
    ax.set_xlim(80.0, 4200.0)
    ax.set_yticks(y)
    ax.set_yticklabels(short_names, fontsize=6.1)
    ax.set_xlabel("Live W26-1R2 Positive Margin (all > 0)")
    ax.set_title("(a) All 10 Live W26-1R2 Bounds")
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), frameon=True, framealpha=0.95, fontsize=5.9)
    ax.grid(True, axis="x", alpha=0.25, lw=0.5)

    # Panel (b): Exact 2D (c_4psi, |c_hpsi|) W26-1R2 exclusion boundary (exact slope = +780)
    ax = axes[1]
    eb = p3["exclusion_boundaries"]
    c4_b = np.array([r["c_4psi"] for r in eb["boundary_2d_line_mech_b"]]) / 1e3
    ch_b = np.array([r["c_hpsi_max"] for r in eb["boundary_2d_line_mech_b"]]) / 1e6
    ch_c = np.array([r["c_hpsi_max"] for r in eb["boundary_2d_line_mech_c"]]) / 1e6
    ax.plot(c4_b, ch_b, "o-", color=C_BLUE, ms=3.4, lw=1.5, label="mech_b boundary (slope +780)")
    ax.plot(c4_b, ch_c, "--", color=C_ORANGE, lw=1.3, label="mech_c boundary (slope +780)")
    ax.fill_between(c4_b, 0.0, ch_b, color=C_GREEN, alpha=0.14, label="ADMISSIBLE")
    ax.fill_between(c4_b, ch_b, ch_b.max() * 1.15, color=C_ORANGE, alpha=0.12, label="REJECT_COUPLED_SDP")
    # Mark physical SM48 points (c_4psi = 1 -> 0.001e3, c_hpsi ~ 0.8e-6 * 1e6)
    ax.plot([0.001], [0.0008], "*", color="#B22222", ms=8.5, zorder=6, label="SM48 physical (mech_b & c)")
    ax.set_xlabel("c_4psi (thousands, M^-2 M_P^-2 units)")
    ax.set_ylabel("|c_hpsi| max (millions, M^-6 M_P^-2 units)")
    ax.set_ylim(0.0, ch_b.max() * 1.12)
    ax.set_title("(b) Live (c_4psi, |c_hpsi|) Exclusion Wall")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=5.8)
    ax.grid(True, alpha=0.25, lw=0.5)

    # Panel (c): 1D rn_wgc_5x5 margin profiles vs |c_hpsi| and negative c_4psi
    ax = axes[2]
    prof = eb["plot_profiles"]
    ch_x = np.array(prof["c_hpsi_vals"]) / 1e6
    mb_y = np.array(prof["rn_wgc_5x5_vs_chpsi_mech_b"])
    mc_y = np.array(prof["rn_wgc_5x5_vs_chpsi_mech_c"])
    ch_max_b = eb["mech_b_c_hpsi_max_at_phys_c4psi"]["c_hpsi_max"] / 1e6
    ax.axhline(0.0, color=C_DARK, lw=0.9)
    ax.plot(ch_x, mb_y, "-", color=C_BLUE, lw=1.6, label="mech_b rn_wgc_5x5 margin")
    ax.plot(ch_x, mc_y, "--", color=C_ORANGE, lw=1.4, label="mech_c rn_wgc_5x5 margin")
    ax.axvline(ch_max_b, color="#B22222", lw=1.0, ls=":")
    ax.plot([ch_max_b], [0.0], "o", color="#B22222", ms=4.5, zorder=5)
    ax.annotate(
        f"|c_hpsi|_max = {ch_max_b:.2f}e6\n(c_4psi_min = -23,487)",
        xy=(ch_max_b, 0.0),
        xytext=(1.2, 130.0),
        fontsize=6.2,
        color=C_DARK,
        arrowprops=dict(arrowstyle="->", color="#B22222", lw=0.9),
        bbox=dict(boxstyle="round,pad=0.25", fc="#F7F7F7", ec=C_GRAY, lw=0.5),
    )
    ax.set_xlabel("|c_hpsi| (millions, M^-6 M_P^-2 units)")
    ax.set_ylabel("Live W26-1R2 rn_wgc_5x5 Margin")
    ax.set_title("(c) Coupled SDP Exclusion Crossing")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=6.2)
    ax.grid(True, alpha=0.25, lw=0.5)

    fig.tight_layout(w_pad=1.5)
    out = C.save_clean_figure(fig, C.FIGURES / "fig3_p3_w261r2_taylor_and_boundaries")
    plt.close(fig)
    return out


def build_all_figures() -> dict[str, Any]:
    p1 = C.read_json(C.RESULTS / "p1_chiral_5channel_smatrix.json")
    p2 = C.read_json(C.RESULTS / "p2_species_scale_unitarity.json")
    p3 = C.read_json(C.RESULTS / "p3_live_w261r2_scoring.json")
    plt = C.setup_matplotlib()

    created = {
        "fig1": _make_fig1(plt, p1),
        "fig2": _make_fig2(plt, p2),
        "fig3": _make_fig3(plt, p3),
    }

    audit: dict[str, Any] = {}
    all_ok = True
    for key, files in created.items():
        pdf_p = C.FIGURES / files["pdf"]
        png_p = C.FIGURES / files["png"]
        fonts = _audit_pdf_fonts(pdf_p)
        arial_only = (len(fonts) > 0 and all("arial" in f.lower() for f in fonts))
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
        "schema_version": "w45_fermionscat_figures_v1",
        "figures": audit,
        "all_figures_ok": all_ok,
    }
    C.write_json(C.RESULTS / "figures_audit.json", out)
    return out


if __name__ == "__main__":
    res = build_all_figures()
    print(C.dumps_strict(res))
    if not res["all_figures_ok"]:
        raise SystemExit(1)
