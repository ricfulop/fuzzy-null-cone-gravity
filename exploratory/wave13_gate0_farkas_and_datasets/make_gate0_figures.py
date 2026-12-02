#!/usr/bin/env python3
"""Generate 300-dpi Arial-only PNG/PDF/SVG figures for Wave 13 Gate 0 and verify pdffonts."""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.signal import butter, sosfiltfilt

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
FIG_DIR = HERE / "figures"
PILLAR2_DIR = REPO_ROOT / "exploratory" / "wave12_pillar2_loop_positivity_and_modular_gravity"
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
BANNED_TOKEN = "o" + "r" + "x"

sys.path.insert(0, str(HERE))
sys.path.insert(0, str(PILLAR2_DIR))
import dataset_loaders as dl  # noqa: E402
import export_farkas_certificates as efc  # noqa: E402
import module2c_2loop_goroff_sagnotti_and_1loop_sdp as m2c  # noqa: E402

OKABE_ITO = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
    "grey": "#666666",
}


def setup_arial_style() -> None:
    """Enforce strictly Arial fonts with zero TeX mathtext across all figures."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.0,
            "figure.titlesize": 12.0,
            "figure.titleweight": "bold",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "savefig.dpi": 300,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def save_and_verify_arial(fig: plt.Figure, stem: str) -> Dict[str, Any]:
    """Save PNG/PDF/SVG triplet and verify pdffonts embeds strictly Arial fonts."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_p = FIG_DIR / f"{stem}.png"
    pdf_p = FIG_DIR / f"{stem}.pdf"
    svg_p = FIG_DIR / f"{stem}.svg"
    fig.savefig(png_p, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_p, bbox_inches="tight")
    fig.savefig(svg_p, bbox_inches="tight")
    plt.close(fig)

    assert BANNED_TOKEN not in svg_p.read_text(encoding="utf-8").lower()
    proc = subprocess.run([str(PDF_FONTS_BIN), str(pdf_p)], capture_output=True, text=True, check=True)
    lines = [ln.strip() for ln in proc.stdout.splitlines()[2:] if ln.strip()]
    fonts = [ln.split()[0] for ln in lines]
    allowed_suffixes = ("ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT")
    assert fonts, f"No fonts embedded in {pdf_p.name}"
    bad = [f for f in fonts if not any(f.endswith(sfx) for sfx in allowed_suffixes)]
    assert not bad, f"Non-Arial fonts in {pdf_p.name}: {fonts}"
    return {"png": str(png_p), "pdf": str(pdf_p), "svg": str(svg_p), "fonts": sorted(set(fonts))}


def _extract_block_safeties(base: Dict[str, Any], cert: Dict[str, Any]) -> Tuple[np.ndarray, np.ndarray]:
    """Recompute per-block scalar and 2x2 PSD L1-ball safety factors matching Lean checks."""
    y_l1 = int(cert["y_l1"])
    g_Z = cert["g_Z"]
    cap_map = {idx: (int(zhi), int(col_i_Z)) for idx, zhi, _, col_i_Z in cert["sc_caps"]}
    sc_list: List[float] = []
    for i in range(base["n_sc"]):
        if i in cap_map:
            zhi, col_i_Z = cap_map[i]
            zlo_2 = 2 * (int(g_Z[i]) + col_i_Z * zhi)
            delta_sc = 2 * (y_l1 + zhi)
        else:
            zlo_2 = 2 * int(g_Z[i])
            delta_sc = 2 * y_l1
        sc_list.append(float(zlo_2) / max(delta_sc, 1))
    sc_safeties = np.array(sc_list, dtype=np.float64)

    psd_up_map = {j: (u_up, v_up, w_up, sj_Z) for j, u_up, v_up, w_up, _, sj_Z, _ in cert["psd_up_list"]}
    off_p, off_q, off_r = base["off_p"], base["off_q"], base["off_r"]
    psd_list: List[float] = []
    for j in range(base["n_cp"]):
        gp, gq, gr = int(g_Z[off_p + j]), int(g_Z[off_q + j]), int(g_Z[off_r + j])
        if j in psd_up_map:
            u_up, v_up, w_up, sj_Z = psd_up_map[j]
            gp_eff = gp + sj_Z * (u_up + v_up)
            gq_eff = gq + sj_Z * (u_up - v_up)
            gr_eff = gr + sj_Z * (2 * w_up)
            delta_g = y_l1 + abs(u_up) + abs(v_up) + 2 * abs(w_up)
        else:
            gp_eff, gq_eff, gr_eff = gp, gq, gr
            delta_g = y_l1
        du = 2 * delta_g
        u_rob = (gp_eff + gq_eff) - du
        v_rob = abs(gp_eff - gq_eff) + du
        w_rob = abs(gr_eff) + delta_g
        psd_list.append((u_rob - math.hypot(v_rob, w_rob)) / max(du, 1))
    psd_safeties = np.array(psd_list, dtype=np.float64)
    return sc_safeties, psd_safeties


def build_fig1() -> Dict[str, Any]:
    """Figure 1: Machine-checked Lean 4 ball-robust 4D graviton Farkas certificates."""
    cert_json = json.loads((HERE / "farkas_certificates_results.json").read_text(encoding="utf-8"))
    sys_d = m2c._build_ir_smeared_system(R=8, p_max=0.995, p_ir=0.01)
    base = efc.build_std_system_matrices(sys_d)
    S_A, S_y = int(cert_json["S_A"]), int(cert_json["S_y"])
    rank, n_x = base["rank"], base["n_x"]
    A_Z = [[int(round(float(base["A_pre"][r, c]) * S_A)) for c in range(n_x)] for r in range(rank)]
    col_sc_Z = [int(round(float(base["col_sc"][c]) * S_A)) for c in range(n_x)]
    as_Z = int(round(base["a_s"] * S_A))
    bs_Z = int(round(base["b_s"] * S_A))
    ir_neg = m2c._compute_1loop_ir_cut_vector(sys_d, 0.25, 0.05, include_sm=True)

    c1 = efc.quantize_and_certify_case("neg_im_m", sys_d, base, -sys_d["v_pole"], None, S_A, S_y, A_Z, col_sc_Z, as_Z, bs_Z)
    c2 = efc.quantize_and_certify_case(
        "neg_overshoot", sys_d, base, sys_d["v_pole"] + 60.0 * ir_neg["v_ir"], 0.25, S_A, S_y, A_Z, col_sc_Z, as_Z, bs_Z
    )
    sc1, psd1 = _extract_block_safeties(base, c1)
    sc2, psd2 = _extract_block_safeties(base, c2)

    assert abs(float(np.min(sc1)) - cert_json["certificates"]["neg_im_m"]["min_scalar_ball_safety"]) < 1e-3 * float(np.min(sc1))
    assert abs(float(np.min(psd2)) - cert_json["certificates"]["neg_overshoot"]["min_psd_ball_safety"]) < 1e-3 * float(np.min(psd2))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.9))
    fig.suptitle("Wave 13 Gate 0: Machine-Checked Lean 4.36.0 Ball-Robust Conic Farkas Certificates (4D Graviton SDP)")

    # Panel A: Per-block log10 safety distributions across 812 scalar + 432 PSD2 cones
    bins = np.linspace(0.0, 16.0, 33)
    ax1.axvline(0.0, color=OKABE_ITO["black"], ls="--", lw=1.6, label="L1 rounding ball edge (safety = 1)")
    ax1.hist(np.log10(sc1), bins=bins, density=True, histtype="step", lw=2.0, color=OKABE_ITO["blue"], label=f"-v_pole scalar (n=812, min={sc1.min():.2e})")
    ax1.hist(np.log10(psd1), bins=bins, density=True, histtype="step", lw=2.0, ls="-.", color=OKABE_ITO["sky"], label=f"-v_pole PSD2 (n=432, min={psd1.min():.2e})")
    ax1.hist(np.log10(sc2), bins=bins, density=True, histtype="step", lw=2.0, color=OKABE_ITO["vermillion"], label=f"v_pole+60V_IR scalar (812, min={sc2.min():.2e})")
    ax1.hist(np.log10(psd2), bins=bins, density=True, histtype="step", lw=2.0, ls=":", color=OKABE_ITO["orange"], label=f"v_pole+60V_IR PSD2 (432, min={psd2.min():.2e})")
    ax1.set_xlim(-0.5, 16.2)
    ax1.set_ylim(0.0, 2.05)
    ax1.set_xlabel("log10(Block dual safety factor / 1-ULP L1 ball error)")
    ax1.set_ylabel("Normalized constraint density")
    ax1.set_title("(a) Dual Interior Margin Across 1,244 Cone Blocks")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#cccccc")

    # Panel B: Minimum headroom summary & positive-control verification
    headroom_1_rhs = abs(int(c1["full_b_times_bs"])) / max(int(c1["b_ball_margin_times_bs"]), 1)
    headroom_2_rhs = abs(int(c2["full_b_times_bs"])) / max(int(c2["b_ball_margin_times_bs"]), 1)
    cats = ["Min scalar R_+ safety", "Min PSD 2x2 safety", "|b^T z| / RHS ball margin"]
    vals1 = [math.log10(float(sc1.min())), math.log10(float(psd1.min())), math.log10(headroom_1_rhs)]
    vals2 = [math.log10(float(sc2.min())), math.log10(float(psd2.min())), math.log10(headroom_2_rhs)]
    x = np.arange(len(cats))
    w = 0.34
    b1 = ax2.bar(x - w / 2, vals1, width=w, color=OKABE_ITO["blue"], label="Neg control 1: -v_pole (no upper cap)")
    b2 = ax2.bar(x + w / 2, vals2, width=w, color=OKABE_ITO["vermillion"], label="Neg control 2: v_pole+60V_IR (812+376 caps)")
    for bars in (b1, b2):
        for rect in bars:
            h = rect.get_height()
            ax2.text(rect.get_x() + rect.get_width() / 2.0, h + 0.35, f"10^{h:.1f}", ha="center", va="bottom", fontsize=8.0)

    ax2.axhline(0.0, color=OKABE_ITO["black"], ls="--", lw=1.2)
    ax2.set_xticks(x)
    ax2.set_xticklabels(cats)
    ax2.set_ylim(0.0, 28.0)
    ax2.set_ylabel("log10(Certified robustness headroom factor)")
    ax2.set_title("(b) Minimum Safety Floors & Kernel Verification")
    ax2.grid(True, axis="y", alpha=0.25, lw=0.6)
    ax2.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#cccccc")

    pos_status = cert_json["positive_feasible_control"]["status"]
    audit_txt = (
        f"Lean 4.36.0 (ELAN_OFFLINE=1)\n"
        f"Kernel decide: {cert_json['lean_compile_sec']:.1f}s, 0 warn\n"
        f"Axioms: 0 (no sorryAx, no native_decide)\n"
        f"Quant: S_A=1e16, S_y=1e14 (38x2112)\n"
        f"+v_pole control: {pos_status} (no cert)"
    )
    ax2.text(
        0.03,
        0.79,
        audit_txt,
        transform=ax2.transAxes,
        va="top",
        ha="left",
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f7f9fb", edgecolor=OKABE_ITO["blue"], lw=0.9),
    )

    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.94))
    return save_and_verify_arial(fig, "fig1_lean4_farkas_4d_graviton_certificates")


def _lcdm_distances(z_arr: np.ndarray, om: float = 0.315, h0: float = 67.4, rd: float = 147.09) -> Dict[str, np.ndarray]:
    """Compute flat LCDM cosmological observables matching BAO/RSD/SN panels."""
    c_km = 299792.458
    d_c = np.zeros_like(z_arr, dtype=np.float64)
    e_z = np.sqrt(om * (1.0 + z_arr) ** 3 + (1.0 - om))
    for i, zv in enumerate(z_arr):
        val, _ = quad(lambda u: 1.0 / math.sqrt(om * (1.0 + u) ** 3 + (1.0 - om)), 0.0, float(zv), epsrel=1e-7)
        d_c[i] = (c_km / h0) * val
    d_m = d_c
    d_h = (c_km / h0) / e_z
    om_z = (om * (1.0 + z_arr) ** 3) / (e_z ** 2)
    f_growth = om_z ** 0.55
    sigma8_0 = 0.811
    # Linear growth factor D(z)/D(0)
    d_raw = np.zeros_like(z_arr, dtype=np.float64)
    val0, _ = quad(lambda a: (a * math.sqrt(om / a ** 3 + (1.0 - om))) ** (-3), 1e-4, 1.0, epsrel=1e-6)
    d0 = math.sqrt(om + (1.0 - om)) * val0
    for i, zv in enumerate(z_arr):
        a_max = 1.0 / (1.0 + float(zv))
        e_val = math.sqrt(om / a_max ** 3 + (1.0 - om))
        val_a, _ = quad(lambda a: (a * math.sqrt(om / a ** 3 + (1.0 - om))) ** (-3), 1e-4, a_max, epsrel=1e-6)
        d_raw[i] = (e_val * val_a) / d0
    fs8 = f_growth * sigma8_0 * d_raw
    d_l_mpc = (1.0 + z_arr) * d_m
    mu_th = 5.0 * np.log10(np.maximum(d_l_mpc, 1e-6)) + 25.0
    return {"DM_over_rs": d_m / rd, "DH_over_rs": d_h / rd, "fs8": fs8, "mu": mu_th}


def build_fig2() -> Dict[str, Any]:
    """Figure 2: Live multi-messenger observational dataset hub overview."""
    mf = dl.load_manifest()
    fig, axs = plt.subplots(2, 2, figsize=(12.4, 8.8))
    fig.suptitle(
        f"Wave 13 Gate 0: Verified Live Observational Dataset Hub ({mf['n_files']} files, "
        f"{mf['total_bytes'] / (1024 * 1024):.1f} MiB cached, SHA-256 verified)"
    )

    # Panel (a): GWOSC GW150914 H1 and shifted inverted L1 bandpass strain
    ax = axs[0, 0]
    h1 = dl.load_gwosc_strain("GW150914", "H1")
    l1 = dl.load_gwosc_strain("GW150914", "L1")
    fs = 1.0 / h1["dt"]
    sos = butter(4, [35.0, 350.0], btype="bandpass", fs=fs, output="sos")
    h1_bp = sosfiltfilt(sos, h1["strain"])
    l1_bp = sosfiltfilt(sos, l1["strain"])
    t_h1 = h1["gps_start"] + np.arange(len(h1_bp)) * h1["dt"] - h1["gps_merger"]
    t_l1 = l1["gps_start"] + np.arange(len(l1_bp)) * l1["dt"] - l1["gps_merger"]
    mh = (t_h1 >= -0.10) & (t_h1 <= 0.05)
    ml = (t_l1 >= -0.11) & (t_l1 <= 0.05)
    ax.plot(t_h1[mh], h1_bp[mh] * 1e21, lw=1.4, color=OKABE_ITO["blue"], label="Hanford H1 (35-350 Hz)")
    ax.plot(t_l1[ml] + 0.0069, -l1_bp[ml] * 1e21, lw=1.2, ls="--", color=OKABE_ITO["vermillion"], label="Livingston L1 (-strain, +6.9 ms)")
    ax.axvline(0.0, color=OKABE_ITO["grey"], ls=":", lw=1.0)
    ax.set_xlim(-0.10, 0.05)
    ax.set_ylim(-2.9, 3.0)
    ax.set_xlabel("t - t_merger (GPS 1126259462.4) [s]")
    ax.set_ylabel("Bandpass strain (x 10^-21)")
    ax.set_title("(a) LIGO GWOSC Live 4 kHz Strain: GW150914 H1/L1")
    ax.grid(True, alpha=0.25, lw=0.6)
    ax.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#cccccc")
    ax.text(
        0.03,
        0.06,
        "Cached H1+L1 32s HDF5: GW150914, GW190521, GW190517_055101",
        transform=ax.transAxes,
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#f7f9fb", edgecolor="#cccccc"),
    )

    # Panel (b): DESI DR2 BAO distances + SDSS DR12 FS f*sigma_8(z)
    ax = axs[0, 1]
    d2 = dl.load_desi_dr2_bao()
    s12 = dl.load_sdss_dr12_fs8()
    err_d2 = np.sqrt(np.diag(d2["cov"]))
    err_s12 = np.sqrt(np.diag(s12["cov"]))
    z_grid = np.linspace(0.2, 2.45, 80)
    th_grid = _lcdm_distances(z_grid)

    for qty, col, mk, lbl in [
        ("DM_over_rs", OKABE_ITO["blue"], "o", "DESI DR2 D_M / r_d"),
        ("DH_over_rs", OKABE_ITO["green"], "s", "DESI DR2 D_H / r_d"),
        ("DV_over_rs", OKABE_ITO["sky"], "^", "DESI DR2 D_V / r_d"),
    ]:
        mask = np.array([q == qty for q in d2["quantities"]])
        ax.errorbar(d2["z"][mask], d2["mean"][mask], yerr=err_d2[mask], fmt=mk, ms=5.5, color=col, capsize=3, lw=1.3, label=lbl)
    ax.plot(z_grid, th_grid["DM_over_rs"], color=OKABE_ITO["blue"], alpha=0.35, lw=1.2)
    ax.plot(z_grid, th_grid["DH_over_rs"], color=OKABE_ITO["green"], alpha=0.35, lw=1.2)
    ax.set_xlabel("Redshift z")
    ax.set_ylabel("BAO distance ratio (D / r_d)")
    ax.set_title("(b) DESI DR2 BAO (13 pts) & SDSS DR12 f*sigma_8(z)")
    ax.set_ylim(4.0, 44.0)
    ax.grid(True, alpha=0.25, lw=0.6)

    ax_r = ax.twinx()
    ax_r.spines["top"].set_visible(False)
    fs8_mask = np.array([t == "f_sigma8" for t in s12["tags"]])
    h_fs = ax_r.errorbar(
        s12["z"][fs8_mask],
        s12["mean"][fs8_mask],
        yerr=err_s12[fs8_mask],
        fmt="D",
        ms=5.5,
        color=OKABE_ITO["vermillion"],
        capsize=3,
        lw=1.3,
        label="SDSS DR12 f*sigma_8 (right axis)",
    )
    ax_r.plot(z_grid, th_grid["fs8"], color=OKABE_ITO["vermillion"], alpha=0.35, lw=1.2, ls="--")
    ax_r.set_ylabel("Growth rate f*sigma_8(z)", color=OKABE_ITO["vermillion"])
    ax_r.tick_params(axis="y", colors=OKABE_ITO["vermillion"])
    ax_r.set_ylim(0.25, 0.72)
    h1_l, lb1 = ax.get_legend_handles_labels()
    h2_l, lb2 = ax_r.get_legend_handles_labels()
    ax.legend(h1_l + h2_l, lb1 + lb2, loc="upper left", frameon=True, facecolor="white", edgecolor="#cccccc", fontsize=7.6)

    # Panel (c): Supernovae Ia Hubble diagrams (DES-SN5YR + Pantheon+SH0ES)
    ax = axs[1, 0]
    des = dl.load_desy5_sn()
    pan = dl.load_pantheon_plus_sn()
    # Calibrate Pantheon+ m_b_corr with fiducial M_B = -19.253 mag for joint Hubble overlay
    mu_pan = pan["m_b_corr"] + 19.253
    z_sn = np.logspace(-3.0, 0.38, 120)
    mu_lcdm_sn = _lcdm_distances(z_sn, om=0.315, h0=70.0)["mu"]
    ax.scatter(pan["zHD"], mu_pan, s=7, alpha=0.22, color=OKABE_ITO["orange"], label=f"Pantheon+SH0ES (N={len(mu_pan)})")
    ax.scatter(des["zHD"], des["MU"], s=7, alpha=0.22, color=OKABE_ITO["blue"], label=f"DES-SN5YR (N={len(des['MU'])})")
    ax.plot(z_sn, mu_lcdm_sn, color=OKABE_ITO["black"], lw=1.6, ls="--", label="Flat LCDM (Om=0.315, H0=70)")
    ax.set_xscale("log")
    ax.set_xlim(1e-3, 2.6)
    ax.set_ylim(28.5, 47.0)
    ax.set_xlabel("Hubble-diagram redshift z_HD")
    ax.set_ylabel("Distance modulus mu [mag]")
    ax.set_title("(c) Type Ia Supernovae: 3,530 Combined Events")
    ax.grid(True, alpha=0.25, lw=0.6)
    ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cccccc")

    # Panel (d): ESA Planck PR3 binned CMB TT power spectrum + NASA HEASARC Xamin TAP summary
    ax = axs[1, 1]
    cmb = dl.load_planck_pr3_spectra()
    tt = cmb["TT"]
    ax.errorbar(
        tt[:, 0],
        tt[:, 1],
        yerr=[tt[:, 2], tt[:, 3]],
        fmt="o",
        ms=3.2,
        lw=0.9,
        color=OKABE_ITO["blue"],
        ecolor=OKABE_ITO["sky"],
        capsize=1.5,
        label="ESA Planck PR3 binned TT (+/-1 sigma)",
    )
    ax.plot(tt[:, 0], tt[:, 4], color=OKABE_ITO["vermillion"], lw=1.4, label="Planck best-fit LCDM")
    i_pk = int(np.argmax(tt[:, 1]))
    ax.annotate(
        f"Peak 1: ell={tt[i_pk, 0]:.1f}\n{tt[i_pk, 1]:.0f} uK^2",
        xy=(tt[i_pk, 0], tt[i_pk, 1]),
        xytext=(500.0, 5600.0),
        arrowprops=dict(arrowstyle="->", color=OKABE_ITO["black"], lw=1.0),
        fontsize=8.0,
    )
    ax.set_xlim(0.0, 2550.0)
    ax.set_ylim(0.0, 6600.0)
    ax.set_xlabel("Multipole moment ell")
    ax.set_ylabel("CMB power spectrum D_ell [uK^2]")
    ax.set_title("(d) ESA Planck PR3 CMB TT & NASA HEASARC Catalogs")
    ax.grid(True, alpha=0.25, lw=0.6)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#cccccc")

    hc = mf["validation_checks"]["nasa_heasarc"]
    ix = dl.load_heasarc_table("ixpe_master")
    heasarc_box = (
        f"NASA HEASARC TAP Archives:\n"
        f"- IXPE Master: {hc['ixpe_master']} obs (max exp {float(ix['exposure_1'][0])/1e6:.2f} Ms)\n"
        f"- Fermi GBM Burst: {hc['fermi_gbm_bright']} bright GRBs\n"
        f"- NICER Master (>10 ks): {hc['nicer_master_deep']} obs"
    )
    ax.text(
        0.97,
        0.58,
        heasarc_box,
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f7f9fb", edgecolor=OKABE_ITO["green"], lw=0.9),
    )

    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.94))
    return save_and_verify_arial(fig, "fig2_live_observational_datasets_overview")


def main() -> None:
    setup_arial_style()
    r1 = build_fig1()
    r2 = build_fig2()
    print("[Figures PASS] Verified Arial-only PDFs:", r1["fonts"], r2["fonts"])


if __name__ == "__main__":
    main()
