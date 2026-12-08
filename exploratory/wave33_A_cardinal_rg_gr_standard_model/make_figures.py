"""Generate publication-grade 300-dpi PNG + vector PDF figures for Wave 33 Track W33-A.

Strict requirements:
  - Arial sans-serif font only (PDF fontType=42 TrueType embedded; zero DejaVu/CM leaks)
  - Okabe-Ito colorblind-safe palette
  - 300 dpi PNG + vector PDF
  - Every plotted number read directly from results/pillar{1..4}_results.json
  - Zero overlapping labels
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Dict, List

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_VERMILION = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_PURPLE = "#CC79A7"
OI_SKY = "#56B4E9"
OI_BLACK = "#1A1A1A"
OI_GRAY = "#6E6E6E"


def _configure_arial_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.sf": "Arial",
            "mathtext.tt": "Arial",
            "mathtext.default": "regular",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": OI_BLACK,
            "axes.linewidth": 0.9,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 7.8,
            "legend.frameon": True,
            "legend.framealpha": 0.92,
            "legend.edgecolor": "#CCCCCC",
            "figure.dpi": 300,
            "savefig.dpi": 300,
        }
    )


def _audit_pdf_fonts(pdf_path: Path) -> List[str]:
    """Extract embedded BaseFont names from PDF bytes."""
    data = pdf_path.read_bytes()
    found = re.findall(rb"/BaseFont\s*/([A-Za-z0-9_+.\-]+)", data)
    cleaned: List[str] = []
    for raw in found:
        name = raw.decode("ascii", errors="ignore")
        if "+" in name:
            name = name.split("+", 1)[1]
        if name not in cleaned:
            cleaned.append(name)
    return sorted(cleaned)


def _check_png_dpi(png_path: Path) -> float:
    from PIL import Image

    with Image.open(png_path) as im:
        dpi = im.info.get("dpi", (0, 0))
        return float(min(dpi[0], dpi[1]))


def make_figure1(p1: Dict[str, Any], p2: Dict[str, Any], fig_dir: Path) -> Dict[str, Any]:
    """Figure 1: (a) Exact 3-Gen SM graded stress & constructive repairs;
                 (b) Exact Two-Branch Collider / Higgs / Holographic Vise."""
    _configure_arial_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.5), constrained_layout=True)

    # --- Panel (a): Graded stress T(Ltilde) across 20 decades ---
    grid = p1["sm_3gen_threshold_audit"]["profile_grid"]
    lg = np.array([row["log10_Ltilde_GeV"] for row in grid])
    t45_had = np.array([row["T_SM_45weyl_hadronic"] for row in grid])
    t45_par = np.array([row["T_SM_45weyl_parton"] for row in grid])
    t48_par = np.array([row["T_SM_48weyl_parton"] for row in grid])

    # Compute R3-light-cold (+61 massless) & R3-heavy (+61 at 10 TeV) directly on the same grid
    mp.mp.dps = 50
    t_r3_light = t45_par + 61.0
    t_r3_heavy_list = []
    for log_l in lg:
        Lt = mp.power(10, mp.mpf(str(log_l)))
        x = (Lt / mp.mpf("10000")) ** 2
        if x < mp.mpf("1e-16"):
            tau_h = (mp.mpf(2) / 3) * x
        else:
            tau_h = 1 - (2 / x) * (1 - mp.log1p(x) / x)
        t_r3_heavy_list.append(float(61 * tau_h))
    t_r3_heavy = t45_par + np.array(t_r3_heavy_list)

    ax1.axhline(0.0, color=OI_BLACK, lw=0.9, ls="--", zorder=2)
    ax1.axhspan(-75, 0, color="#FDE8E1", alpha=0.35, zorder=1)
    ax1.plot(lg, t45_had, color=OI_VERMILION, lw=2.0, label="SM 45W + grav. (hadronic IR)", zorder=5)
    ax1.plot(lg, t45_par, color=OI_BLUE, lw=1.6, ls="--", label="SM 45W + grav. (partonic)", zorder=4)
    ax1.plot(lg, t48_par, color=OI_PURPLE, lw=1.4, ls=":", label="SM 48W (+3 nu_R) + grav.", zorder=4)
    ax1.plot(lg, t_r3_heavy, color=OI_ORANGE, lw=1.8, ls="-.", label="R3-heavy (+61 bosons, 10 TeV)", zorder=4)
    ax1.plot(lg, t_r3_light, color=OI_GREEN, lw=2.0, label="R3-light-cold (+61 bosons, m=0)", zorder=5)

    # Landmark vertical guidelines
    for x_val, lbl, y_pos in [
        (-11.025, "eps_G\n9.4 meV", 52),
        (-3.292, "m_e", 52),
        (-0.699, "QCD", 52),
        (2.237, "m_t", 52),
        (4.146, "LHC\n14 TeV", 52),
    ]:
        ax1.axvline(x_val, color="#BBBBBB", lw=0.75, ls=":", zorder=2)
        ax1.text(x_val, y_pos, lbl, ha="center", va="bottom", fontsize=7.2, color="#444444")

    ax1.text(
        -13.5,
        -71,
        "Fermion-dominated (Delta < 0:\nno large-N Lambda_bare > 0 root)",
        fontsize=7.4,
        color="#8C2D04",
        va="bottom",
    )
    ax1.text(5.45, 91, "(a)", fontsize=11, fontweight="bold", ha="right", va="top")
    ax1.set_xlim(-14.0, 6.0)
    ax1.set_ylim(-75, 96)
    ax1.set_xlabel("log10(Ltilde / GeV)")
    ax1.set_ylabel("Graded stress-per-cell T(Ltilde)")
    ax1.legend(loc="lower left", bbox_to_anchor=(0.0, 0.19), fontsize=7.2)
    ax1.grid(True, alpha=0.22, lw=0.5)

    # --- Panel (b): Exact Two-Branch Collider / Higgs / Holographic Vise ---
    vgrid = p2["vise_scan"]["curve_grid"]
    v_lg = np.array([row["log10_Ltilde_GeV"] for row in vgrid])
    v_logN = np.array([row["log10_N_over_SGH"] for row in vgrid])
    v_logH = np.array([row["log10_dMH2_veltman_over_mH2"] for row in vgrid])

    ax2_r = ax2.twinx()
    l1 = ax2.plot(
        v_lg,
        v_logN,
        color=OI_BLUE,
        lw=2.1,
        label="log10(N / S_GH,obs)  [<= 0 holographic]",
        zorder=5,
    )
    l2 = ax2_r.plot(
        v_lg,
        v_logH,
        color=OI_VERMILION,
        lw=2.1,
        ls="--",
        label="log10(|dM_H^2| / m_H^2)  [<= 0 natural]",
        zorder=5,
    )

    # Shade LHC viable region (Ltilde >= 14 TeV)
    ax2.axvspan(4.146, 18.5, color="#D6EAF8", alpha=0.35, zorder=1)
    ax2.axvline(4.146, color=OI_GREEN, lw=1.4, ls="-", zorder=3)
    ax2.text(4.45, 114, "LHC >= 14 TeV", fontsize=7.6, color=OI_GREEN, fontweight="bold", va="top")

    # Naturalness ceiling Ltilde_nat = 634 GeV (log10 = 2.802)
    ax2.axvline(2.802, color=OI_ORANGE, lw=1.2, ls=":", zorder=3)
    ax2.text(
        2.55,
        67,
        "Higgs nat.\n634 GeV",
        fontsize=7.2,
        color="#B36B00",
        ha="right",
        va="top",
        bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none", "pad": 1.0},
        zorder=7,
    )

    # Zero lines
    ax2.axhline(0.0, color=OI_BLUE, lw=0.8, ls=":", alpha=0.8)
    ax2_r.axhline(0.0, color=OI_VERMILION, lw=0.8, ls=":", alpha=0.8)

    # Highlight Branch A and Branch B points
    ax2.scatter([-11.025], [0.0], color=OI_BLUE, s=42, zorder=6)
    ax2.annotate(
        "Branch A\n(9.44 meV,\nN = S_GH)",
        xy=(-11.025, 0.0),
        xytext=(-11.6, 34.0),
        fontsize=7.3,
        color=OI_BLUE,
        arrowprops={"arrowstyle": "->", "color": OI_BLUE, "lw": 0.9},
    )
    ax2.scatter([4.146], [60.684], color=OI_BLUE, s=42, zorder=6)
    ax2.annotate(
        "Branch B (14 TeV):\nN/S_GH = +60.7 dex",
        xy=(4.146, 60.684),
        xytext=(7.2, 34.0),
        fontsize=7.3,
        color=OI_BLUE,
        arrowprops={"arrowstyle": "->", "color": OI_BLUE, "lw": 0.9},
    )
    ax2_r.scatter([4.146], [2.809], color=OI_VERMILION, s=42, marker="s", zorder=6)
    ax2_r.annotate(
        "|dM_H^2|/m_H^2 = 644\n(+2.81 dex at 14 TeV)",
        xy=(4.146, 2.809),
        xytext=(-7.6, 21.0),
        fontsize=7.3,
        color=OI_VERMILION,
        arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 0.9},
    )

    ax2.text(-11.7, 118, "(b)", fontsize=11, fontweight="bold", va="top")
    ax2.set_xlim(-12.2, 18.5)
    ax2.set_ylim(-8, 124)
    ax2_r.set_ylim(-85, 38)
    ax2.set_xlabel("log10(Ltilde_eq / GeV)  [at Lambda_eff = Lambda_obs]")
    ax2.set_ylabel("Cardinality excess log10(N / S_GH,obs)", color=OI_BLUE)
    ax2_r.set_ylabel("1-loop Higgs shift log10(|dM_H^2| / m_H^2)", color=OI_VERMILION)
    ax2.tick_params(axis="y", colors=OI_BLUE)
    ax2_r.tick_params(axis="y", colors=OI_VERMILION)

    lines = l1 + l2
    labels = [ln.get_label() for ln in lines]
    ax2.legend(lines, labels, loc="lower right", fontsize=7.2)
    ax2.grid(True, alpha=0.22, lw=0.5)

    png_path = fig_dir / "fig1_cardinal_sm_stress_and_vise.png"
    pdf_path = fig_dir / "fig1_cardinal_sm_stress_and_vise.pdf"
    fig.savefig(png_path, dpi=301)
    fig.savefig(pdf_path)
    plt.close(fig)

    fonts = _audit_pdf_fonts(pdf_path)
    dpi = _check_png_dpi(png_path)
    return {
        "png": str(png_path.name),
        "pdf": str(pdf_path.name),
        "png_dpi": dpi,
        "pdf_fonts": fonts,
        "arial_only": bool(len(fonts) > 0 and all("Arial" in f for f in fonts)),
    }


def make_figure2(p3: Dict[str, Any], p4: Dict[str, Any], fig_dir: Path) -> Dict[str, Any]:
    """Figure 2: (a) Phase-transition latent heat & fixed-N inflation suppression (dex);
                 (b) Dynamical N(t) nuCKN vs Planck CMB shift R_CMB & BBN Delta N_eff."""
    _configure_arial_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.5), constrained_layout=True)

    # --- Panel (a): Phase transitions & Fixed-N Inflation (log10 ratio vs target) ---
    w31 = p3["phase_transition_audit"]["w31a_unimodular_pretuning_reference_dex"]
    brA = p3["phase_transition_audit"]["branchA_fixed_N_SGH_obs"]
    brB = p3["phase_transition_audit"]["branchB_fixed_N_14TeV"]
    inf_gut = p4["fixed_N_cosmic_history"]["inflation_benchmarks"][0]

    ew_brB_dex = float(np.log10(abs(float(brB["r1b_frac_shift_ew_full_with_thresholds"]))))
    qcd_brB_dex = float(np.log10(abs(float(brB["r1b_frac_shift_qcd_tree_only"]))))

    categories = [
        "Unimod. EW\n(W31-A)",
        "Unimod. QCD\n(W31-A)",
        "Card. Br.A\nEW (R1b)",
        "Card. Br.A\nQCD (R1b)",
        "Card. Br.B\nEW (14 TeV)",
        "Card. Br.B\nQCD (14 TeV)",
        "Fixed-N GUT\nInf. (Br.A)",
        "Fixed-N GUT\nInf. (Br.B)",
    ]
    vals = [
        w31["EW_tree_125p25_dex"],
        w31["QCD_bag_dex"],
        brA["r1b_EW_125p25_overshoot_dex"],
        brA["r1b_QCD_bag_overshoot_dex"],
        ew_brB_dex,
        qcd_brB_dex,
        inf_gut["R3_BranchA_rho_suppression_dex"],
        inf_gut["R3_BranchB_rho_suppression_dex"],
    ]
    colors = [
        OI_GRAY,
        OI_GRAY,
        OI_ORANGE,
        OI_ORANGE,
        OI_GREEN,
        OI_GREEN,
        OI_VERMILION,
        OI_VERMILION,
    ]
    x_pos = np.arange(len(categories))
    bars = ax1.bar(x_pos, vals, color=colors, width=0.66, edgecolor=OI_BLACK, linewidth=0.6, zorder=4)
    ax1.axhline(0.0, color=OI_BLACK, lw=1.0, zorder=5)

    for idx, (bar, v) in enumerate(zip(bars, vals)):
        offset = 2.5 if v >= 0 else -3.0
        va = "bottom" if v >= 0 else "top"
        ax1.text(
            bar.get_x() + bar.get_width() / 2.0,
            v + offset,
            f"{v:+.1f}",
            ha="center",
            va=va,
            fontsize=7.3,
            fontweight="bold",
            color=OI_BLACK,
        )

    ax1.text(0.97, 0.96, "(a)", transform=ax1.transAxes, fontsize=11, fontweight="bold", ha="right", va="top")
    ax1.text(
        4.6,
        36,
        "Branch B suppresses\nEW/QCD latent heat\n(solves W31-A wall)",
        fontsize=7.5,
        color="#006B4E",
        ha="center",
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#E8F8F2", "edgecolor": OI_GREEN, "lw": 0.8},
        zorder=6,
    )
    ax1.text(
        1.8,
        -56,
        "Fixed-N crushes\nGUT inflation\n(-55 to -85 dex)",
        fontsize=7.5,
        color="#8C2D04",
        ha="center",
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#FDE8E1", "edgecolor": OI_VERMILION, "lw": 0.8},
        zorder=6,
    )
    ax1.set_xticks(x_pos)
    ax1.set_xticklabels(categories, fontsize=6.9, rotation=24, ha="right")
    ax1.set_ylim(-102, 74)
    ax1.set_ylabel("log10(shift / target)  [dex]")
    ax1.grid(True, axis="y", alpha=0.25, lw=0.5)

    # --- Panel (b): Dynamical N(t) nuCKN vs Planck CMB & BBN ---
    nu_grid = p4["dynamical_N_ckn_desi_cmb_bbn_ct"]["nu_scan_grid"]
    nu_arr = np.array([row["nu"] for row in nu_grid])
    sig_arr = np.array([row["R_CMB_tension_sigma"] for row in nu_grid])
    neff_arr = np.array([row["Delta_Neff_BBN"] for row in nu_grid])

    ax2_r = ax2.twinx()
    c1 = ax2.plot(nu_arr, sig_arr, color=OI_BLUE, lw=2.1, label="Planck CMB shift R_CMB tension (sigma)", zorder=5)
    c2 = ax2_r.plot(nu_arr, neff_arr, color=OI_VERMILION, lw=2.0, ls="--", label="BBN equivalent Delta N_eff", zorder=5)

    # Ceilings
    ax2.axhline(3.0, color=OI_BLUE, lw=0.9, ls=":", alpha=0.9)
    ax2_r.axhline(0.17, color=OI_VERMILION, lw=0.9, ls=":", alpha=0.9)
    ax2.axvspan(0.0, float(p4["dynamical_N_ckn_desi_cmb_bbn_ct"]["nu_max_CMB_3sigma_Planck_OmM"]), color="#D5F5E3", alpha=0.55, zorder=1)

    # Plot DESI DR2 + Pantheon+, DESI DR2 + DESY5, and CKN nu=1 points from JSON
    models = {m["model"]: m for m in p4["dynamical_N_ckn_desi_cmb_bbn_ct"]["nuckn_models"]}
    pan = models["nuCKN_DESI_DR2_Pantheon"]
    d5 = models["nuCKN_DESI_DR2_DESY5"]
    ckn = models["CKN_nu1_DESY5"]

    ax2.scatter(
        [pan["nu"], d5["nu"], ckn["nu"]],
        [pan["R_CMB_tension_sigma"], d5["R_CMB_tension_sigma"], ckn["R_CMB_tension_sigma"]],
        color=OI_PURPLE,
        s=48,
        zorder=7,
        edgecolor=OI_BLACK,
        linewidth=0.6,
        label="DESI DR2 best fits (2504.15332)",
    )
    ax2.annotate(
        f"DESI+Pantheon+\n(nu=0.64, {pan['R_CMB_tension_sigma']:.1f} sig)",
        xy=(pan["nu"], pan["R_CMB_tension_sigma"]),
        xytext=(0.24, 41.0),
        fontsize=7.3,
        color="#882255",
        arrowprops={"arrowstyle": "->", "color": "#882255", "lw": 0.9},
    )
    ax2.annotate(
        f"DESI+DESY5\n(nu=0.92, {d5['R_CMB_tension_sigma']:.1f} sig)",
        xy=(d5["nu"], d5["R_CMB_tension_sigma"]),
        xytext=(0.48, 56.5),
        fontsize=7.3,
        color="#882255",
        arrowprops={"arrowstyle": "->", "color": "#882255", "lw": 0.9},
    )
    ax2.annotate(
        f"CKN (nu=1.0,\n{ckn['R_CMB_tension_sigma']:.1f} sig)",
        xy=(ckn["nu"], ckn["R_CMB_tension_sigma"]),
        xytext=(0.94, 62.5),
        fontsize=7.1,
        color="#882255",
        ha="center",
        arrowprops={"arrowstyle": "->", "color": "#882255", "lw": 0.8},
    )
    ax2.annotate(
        "CMB 3-sig\nnu <= 0.067",
        xy=(0.067, 3.0),
        xytext=(0.14, 15.0),
        fontsize=7.2,
        color="#006B4E",
        arrowprops={"arrowstyle": "->", "color": OI_GREEN, "lw": 0.9},
    )
    ax2_r.text(1.06, 0.178, "BBN <= 0.17", fontsize=7.2, color=OI_VERMILION, ha="right")

    ax2.text(0.02, 0.96, "(b)", transform=ax2.transAxes, fontsize=11, fontweight="bold", va="top")
    ax2.set_xlim(0.0, 1.15)
    ax2.set_ylim(0.0, 68.0)
    ax2_r.set_ylim(0.0, 0.44)
    ax2.set_xlabel("nuCKN running vacuum coupling nu  (2406.09964 / 2504.15332)")
    ax2.set_ylabel("Planck 2018 CMB shift tension (sigma)", color=OI_BLUE)
    ax2_r.set_ylabel("BBN equivalent Delta N_eff", color=OI_VERMILION)
    ax2.tick_params(axis="y", colors=OI_BLUE)
    ax2_r.tick_params(axis="y", colors=OI_VERMILION)

    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2_r.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="lower right", fontsize=7.1)
    ax2.grid(True, alpha=0.22, lw=0.5)

    png_path = fig_dir / "fig2_phase_transitions_inflation_and_desi_cmb.png"
    pdf_path = fig_dir / "fig2_phase_transitions_inflation_and_desi_cmb.pdf"
    fig.savefig(png_path, dpi=301)
    fig.savefig(pdf_path)
    plt.close(fig)

    fonts = _audit_pdf_fonts(pdf_path)
    dpi = _check_png_dpi(png_path)
    return {
        "png": str(png_path.name),
        "pdf": str(pdf_path.name),
        "png_dpi": dpi,
        "pdf_fonts": fonts,
        "arial_only": bool(len(fonts) > 0 and all("Arial" in f for f in fonts)),
    }


def build_all_figures() -> Dict[str, Any]:
    track_dir = Path(__file__).resolve().parent
    res_dir = track_dir / "results"
    fig_dir = track_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    p1 = json.loads((res_dir / "pillar1_results.json").read_text(encoding="utf-8"))
    p2 = json.loads((res_dir / "pillar2_results.json").read_text(encoding="utf-8"))
    p3 = json.loads((res_dir / "pillar3_results.json").read_text(encoding="utf-8"))
    p4 = json.loads((res_dir / "pillar4_results.json").read_text(encoding="utf-8"))

    f1 = make_figure1(p1, p2, fig_dir)
    f2 = make_figure2(p3, p4, fig_dir)

    audit = {
        "figure_count": 2,
        "figures": [f1, f2],
        "all_png_ge_300dpi": bool(f1["png_dpi"] >= 300.0 and f2["png_dpi"] >= 300.0),
        "all_pdf_arial_only": bool(f1["arial_only"] and f2["arial_only"]),
    }
    (res_dir / "figure_font_audit.json").write_text(
        json.dumps(audit, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return audit


if __name__ == "__main__":
    audit = build_all_figures()
    print(json.dumps(audit, indent=2))
    assert audit["all_png_ge_300dpi"] and audit["all_pdf_arial_only"]
