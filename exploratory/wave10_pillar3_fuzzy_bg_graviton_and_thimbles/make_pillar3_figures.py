#!/usr/bin/env python3
"""Generate 3 Arial-only publication figures for Wave 10 Pillar 3."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "axes.unicode_minus": False,
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 8.5,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
    }
)

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def save_triplet(fig: plt.Figure, stem: str) -> None:
    """Save figure as 300-dpi PNG, PDF, and SVG."""
    for ext in ("png", "pdf", "svg"):
        fig.savefig(FIG_DIR / f"{stem}.{ext}", bbox_inches="tight", dpi=300)
    plt.close(fig)


def make_fig1(d3a: dict) -> None:
    """Figure 1: Fuzzy spin-2 mass scaling vs X=0 gap, and D=4,6,10 1-loop supertrace protection."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.8))

    s2 = d3a["s2_spectrum_d4"]
    n_s2 = np.array([r["N"] for r in s2], dtype=float)
    gap_s2 = np.array([r["spin2_lowest_R1"] for r in s2], dtype=float)

    prod = d3a["s2xs2_spectrum_d6"]
    n_pr = np.array([r["N"] for r in prod], dtype=float)
    gap_pr = np.array([r["spin2_lowest_R1"] for r in prod], dtype=float)

    n_line = np.linspace(2.8, 28.0, 100)
    ax1.loglog(n_line, 8.0 / (n_line**2 - 1.0), "--", color="#1f77b4", alpha=0.55, lw=1.3, label="8 / (N^2 - 1) analytic")
    ax1.loglog(n_line, 4.0 / (n_line - 1.0), "--", color="#d62728", alpha=0.55, lw=1.3, label="4 / (N - 1) analytic")
    ax1.loglog(n_s2, gap_s2, "o", color="#1f77b4", ms=6.5, label="S^2_N spin-2 lowest (R=1)")
    ax1.loglog(n_pr, gap_pr, "s", color="#d62728", ms=6.5, label="S^2 x S^2 spin-2 lowest (R=1)")
    ax1.axhline(1.0, color="#333333", ls=":", lw=1.8, label="Wave 8/9 X=0 vacuum gap (m^2 = 1)")

    ax1.text(
        0.04,
        0.06,
        "Exact N^2 - 1 gauge zero modes verified:\n"
        "max ||K_tot G||_F <= 6.1e-13 (S^2_10)\n"
        "max ||K_tot G||_F <= 1.5e-14 (S^2_5 x S^2_5)",
        transform=ax1.transAxes,
        fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f7f9fb", edgecolor="#b0bec5"),
    )
    ax1.set_title("A. Physical Spin-2 Gap Vanishes on Fuzzy Backgrounds")
    ax1.set_xlabel("Matrix rank N")
    ax1.set_ylabel("Lowest physical spin-2 eigenvalue (R = 1 units)")
    ax1.set_xlim(2.6, 29.0)
    ax1.set_ylim(0.05, 2.2)
    ax1.grid(True, which="both", alpha=0.22)
    ax1.legend(loc="upper right", frameon=True)

    # Panel B: 1-loop |V_eff(m0^2)| across D=4,6,10
    st = {(r["background"], r["D"]): r for r in d3a["one_loop_supertraces"]}
    m0_vals = np.array([v["m0_sq"] for v in st[("S2_N4", 4)]["V_eff_by_m0_sq"]], dtype=float)
    styles = [
        (("S2_N4", 4), "-o", "#7f7f7f", "S^2_4  D=4  (STr M^4 / ||F||^2 = +3)"),
        (("S2_N4", 6), "-^", "#ff7f0e", "S^2_4  D=6  (STr M^4 / ||F||^2 = +2)"),
        (("S2_N4", 10), "-D", "#1f77b4", "S^2_4  D=10 (STr M^4 = STr M^6 = 0)"),
        (("S2xS2_2x2", 6), "--s", "#d62728", "S^2_2 x S^2_2  D=6  (STr M^4 / ||F||^2 = +2)"),
        (("S2xS2_2x2", 10), "--P", "#2ca02c", "S^2_2 x S^2_2  D=10 (STr M^4 = STr M^6 = 0)"),
    ]
    for key, fmt, col, lbl in styles:
        y = np.array([abs(v["V_eff_1loop"]) for v in st[key]["V_eff_by_m0_sq"]], dtype=float)
        ax2.loglog(m0_vals, y, fmt, color=col, lw=1.6, ms=6, label=lbl)

    ax2.annotate(
        "975x suppression\n(D=6 vs D=10 at m0^2=25)",
        xy=(25.0, 5.97e-5),
        xytext=(3.2, 2.2e-4),
        arrowprops=dict(arrowstyle="->", color="#2ca02c", lw=1.2),
        fontsize=8.3,
        color="#1b5e20",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f1f8e9", edgecolor="#81c784"),
    )
    ax2.set_title("B. 1-Loop Effective Potential Protection at Critical D = 10")
    ax2.set_xlabel("IR regulator mass squared m0^2")
    ax2.set_ylabel("|V_eff,1-loop(m0^2)|")
    ax2.set_ylim(2e-5, 25.0)
    ax2.grid(True, which="both", alpha=0.22)
    ax2.legend(loc="lower left", frameon=True, fontsize=8.0)

    fig.tight_layout(w_pad=2.5)
    save_triplet(fig, "fig1_fuzzy_spin2_and_supertrace")


def make_fig2(d3b: dict) -> None:
    """Figure 2: N=2 Stokes/det(M)=0 poles and 3D bos_flow vs full_flow thimble phase/bias."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.9))

    sl = d3b["stokes_and_singular_poles_1d"][0]  # eps=0.60, mf=0.50
    sg = sl["stokes_grid"]
    gx = np.array(sg["x"])
    gy = np.array(sg["y"])
    im_diff = np.array(sg["im_seff_minus_im0"])
    log_edet = np.array(sg["log10_abs_edet"])

    cf = ax1.contourf(gx, gy, log_edet, levels=24, cmap="viridis", alpha=0.72)
    ax1.contour(gx, gy, im_diff, levels=[0.0], colors=["white"], linewidths=1.8, linestyles="--")

    y0_re = [r["s_re"] for r in sl["y0_exact_fermion_zeros"]]
    y0_im = [r["s_im"] for r in sl["y0_exact_fermion_zeros"]]
    yi_re = [r["s_re"] for r in sl["y_integrated_detM_zeros"] if abs(r["s_re"]) <= 1.2 and abs(r["s_im"]) <= 1.0]
    yi_im = [r["s_im"] for r in sl["y_integrated_detM_zeros"] if abs(r["s_re"]) <= 1.2 and abs(r["s_im"]) <= 1.0]
    sad_re = [r["s_re"] for r in sl["bosonic_critical_points"] if abs(r["s_re"]) <= 1.2 and abs(r["s_im"]) <= 1.0]
    sad_im = [r["s_im"] for r in sl["bosonic_critical_points"] if abs(r["s_re"]) <= 1.2 and abs(r["s_im"]) <= 1.0]

    ax1.scatter(yi_re, yi_im, marker="x", s=65, lw=2.0, color="#ff5252", zorder=5, label="D_bar(s)=0 poles (y-integrated)")
    ax1.scatter(y0_re, y0_im, marker="P", s=75, color="#ffab40", edgecolor="black", zorder=6, label="y=0 det M=0 zeros (+i mf/2sqrt2, -i mf/sqrt2)")
    ax1.scatter(sad_re, sad_im, marker="o", s=55, color="white", edgecolor="black", zorder=6, label="Bosonic saddles")

    for key, col, lbl in (
        ("thimble_1d_bos_pos", "#00e5ff", "Bosonic holomorphic thimble"),
        ("thimble_1d_bos_neg", "#00e5ff", None),
        ("thimble_1d_full_pos", "#ffeb3b", "Full det(M) flow (singular drift)"),
        ("thimble_1d_full_neg", "#ffeb3b", None),
    ):
        p = sl[key]
        ax1.plot(p["path_re"], p["path_im"], color=col, lw=2.0, label=lbl, zorder=4)

    cbar = fig.colorbar(cf, ax=ax1, fraction=0.046, pad=0.04)
    cbar.set_label("log10 |D_bar(s,s,s)|")
    ax1.set_title("A. N=2 Complex s-Plane: Stokes Contour and det M = 0 Poles")
    ax1.set_xlabel("Re(s)   [eps = 0.60, mf = 0.50]")
    ax1.set_ylabel("Im(s)")
    ax1.set_xlim(-1.15, 1.15)
    ax1.set_ylim(-0.95, 0.95)
    ax1.legend(loc="lower left", fontsize=7.6, frameon=True, framealpha=0.9)

    # Panel B: Average phase boost and Cauchy accuracy across eps
    recs = sorted(d3b["thimble_flow_comparison_mf0p5"], key=lambda r: r["eps"])
    eps_arr = np.array([r["eps"] for r in recs], dtype=float)
    ph_12d = np.array([r["raw_12d_mc_avg_phase"] for r in recs], dtype=float)
    ph_3d = np.array([r["raw_3d_avg_phase"] for r in recs], dtype=float)
    ph_bos = np.array([r["bos_flow"]["avg_phase"] for r in recs], dtype=float)
    err_bos = np.array([r["bos_flow"]["err_vs_exact"] for r in recs], dtype=float)
    err_full = np.array([r["full_flow"]["err_vs_exact"] for r in recs], dtype=float)

    ax2.plot(eps_arr, ph_bos, "-o", color="#1f77b4", lw=2.0, ms=7, label="3D bos_flow thimble phase (err <= 0.0051)")
    ax2.plot(eps_arr, ph_3d, "--s", color="#ff7f0e", lw=1.6, ms=6, label="Raw 3D real contour phase")
    ax2.plot(eps_arr, ph_12d, ":^", color="#555555", lw=1.6, ms=6, label="Raw 12D MC reweighting phase")

    ax2_r = ax2.twinx()
    ax2_r.semilogy(eps_arr, err_full, "-d", color="#d62728", lw=1.6, ms=6, alpha=0.85, label="full_flow error (pole breakdown)")
    ax2_r.semilogy(eps_arr, err_bos, "--v", color="#2ca02c", lw=1.5, ms=5.5, alpha=0.85, label="bos_flow error vs exact")
    ax2_r.set_ylabel("Max observable error vs exact quadrature (log)", color="#b71c1c")
    ax2_r.tick_params(axis="y", labelcolor="#b71c1c")
    ax2_r.set_ylim(2e-4, 200.0)

    boost_12d = ph_bos[0] / max(ph_12d[0], 1e-12)
    boost_3d = ph_bos[0] / max(ph_3d[0], 1e-12)
    ax2.annotate(
        f"{boost_12d:.1f}x vs 12D / {boost_3d:.1f}x vs 3D\nat eps=0.1 (err={err_bos[0]:.4f})",
        xy=(0.1, ph_bos[0]),
        xytext=(0.14, 0.27),
        arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.2),
        fontsize=8.1,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#e3f2fd", edgecolor="#64b5f6"),
    )
    ax2.set_title("B. Thimble Phase Recovery vs Fermion-Zero Bias (mf = 0.50)")
    ax2.set_xlabel("NT contour angle eps")
    ax2.set_ylabel("Average sign-problem phase |<e^(i theta)>|")
    ax2.set_xlim(0.05, 1.05)
    ax2.set_ylim(0.0, 1.08)
    ax2.grid(True, alpha=0.22)

    lines1, labels1 = ax2.get_legend_handles_labels()
    lines2, labels2 = ax2_r.get_legend_handles_labels()
    ax2.legend(lines1 + lines2, labels1 + labels2, loc="upper left", ncol=1, fontsize=7.5, frameon=True, framealpha=0.94)

    fig.tight_layout(w_pad=2.5)
    save_triplet(fig, "fig2_n2_thimble_stokes_and_phase")


def make_fig3(d3c: dict) -> None:
    """Figure 3: Planar Myers SDP + U(8) HMC condensation and spin-2/spin-0 susceptibility ratio."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.9))

    # Panel A: SO(3)xZ2 m2=2.0 M3 bracket + U(8) HMC hysteresis (plotted vs alpha_p1 = 2*alpha_hmc)
    sdp_m2 = [r for r in d3c["so3z2_myers_L6_sdp"]["m2_2.0"] if r["M3"]["min"] is not None]
    a_sdp = np.array([r["alpha"] for r in sdp_m2], dtype=float)
    m3_lo = np.array([r["M3"]["min"] for r in sdp_m2], dtype=float)
    m3_hi = np.array([r["M3"]["max"] for r in sdp_m2], dtype=float)

    hmc2 = d3c["u8_hmc_myers_transition"]["m2_2.0"]
    a_hmc_p1 = np.array([r["alpha_prong1_equiv"] for r in hmc2], dtype=float)
    m3_fuz = np.array([r["M3_fuzzy"] for r in hmc2], dtype=float)
    m3_dis = np.array([r["M3_disordered"] for r in hmc2], dtype=float)

    ax1.fill_between(a_sdp, m3_lo, m3_hi, color="#90caf9", alpha=0.45, label="Planar L=6 SO(3)xZ2 SDP bracket (m2=2)")
    ax1.plot(a_sdp, m3_lo, "-", color="#1565c0", lw=1.4)
    ax1.plot(a_sdp, m3_hi, "-", color="#1565c0", lw=1.4)
    ax1.plot(a_hmc_p1, m3_fuz, "o-", color="#d62728", lw=1.8, ms=6, label="U(8) HMC fuzzy branch (m2=2)")
    ax1.plot(a_hmc_p1, m3_dis, "s--", color="#2ca02c", lw=1.8, ms=6, label="U(8) HMC disordered branch (m2=2)")
    ax1.axvline(np.sqrt(2.0), color="#4a148c", ls=":", lw=1.6, label="Planar / classical onset alpha_p1 = sqrt(2)")

    ax1.text(
        0.04,
        0.04,
        "U(8) condensation brackets:\n"
        "m2=2.0: alpha_hmc in [0.70, 0.75] (a_p1 in [1.4, 1.5])\n"
        "m2=4.0: alpha_hmc in [0.90, 1.00] (a_p1 in [1.8, 2.0])\n"
        "SUSY OD m2=0: s0_sq_min = D/2 = 2, 3, 5",
        transform=ax1.transAxes,
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#fffde7", edgecolor="#fbc02d"),
    )
    ax1.set_title("A. Myers Fuzzy-Sphere Condensation: SDP vs U(8) HMC")
    ax1.set_xlabel("Myers coupling alpha_p1 (= 2 * alpha_hmc)")
    ax1.set_ylabel("Parity-odd Chern-Simons trace M3")
    ax1.set_xlim(-0.04, 1.78)
    ax1.set_ylim(-52.0, 6.0)
    ax1.grid(True, alpha=0.22)
    ax1.legend(loc="center left", bbox_to_anchor=(0.02, 0.42), fontsize=7.8, frameon=True)

    # Panel B: chi2 / chi0 susceptibility ratio across transition
    l4_m2 = [r for r in d3c["so2_z2_z2_chi_lr_sdp"]["L4_m2_2.0"] if r["solved"]]
    l6_m2 = [r for r in d3c["so2_z2_z2_chi_lr_sdp"]["L6_safe_m2_2.0_alpha_le_0p4"] if r["solved"]]
    hmc4 = d3c["u8_hmc_myers_transition"]["m2_4.0"]

    ax2.plot([r["alpha"] for r in l4_m2], [r["chi2_over_chi0"] for r in l4_m2], "-o", color="#1f77b4", lw=1.8, ms=6, label="SO(2)xZ2xZ2 L=4 SDP (m2=2.0)")
    ax2.plot([r["alpha"] for r in l6_m2], [r["chi2_over_chi0"] for r in l6_m2], "D-", color="#0d47a1", lw=2.0, ms=7, label="SO(2)xZ2xZ2 L=6 safe SDP (alpha<=0.4)")
    ax2.plot([r["alpha_prong1_equiv"] for r in hmc2], [r["within_all"]["chi2_over_chi0"] for r in hmc2], "s--", color="#d62728", lw=1.7, ms=6, label="U(8) HMC chi2/chi0 (m2=2.0)")
    ax2.plot([r["alpha_prong1_equiv"] for r in hmc4], [r["within_all"]["chi2_over_chi0"] for r in hmc4], "^:", color="#2ca02c", lw=1.7, ms=6, label="U(8) HMC chi2/chi0 (m2=4.0)")
    ax2.axhline(1.0 / 3.0, color="#555555", ls="-.", lw=1.3, label="Free Gaussian ratio chi2/chi0 = 1/3")

    ax2.annotate(
        "L=6 SDP restricted to alpha<=0.4\n(high-alpha Clarabel stiffness)",
        xy=(0.4, l6_m2[-1]["chi2_over_chi0"]),
        xytext=(0.02, 0.04),
        arrowprops=dict(arrowstyle="->", color="#0d47a1", lw=1.1),
        fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#e8eaf6", edgecolor="#7986cb"),
    )
    ax2.set_title("B. Spin-2 / Spin-0 Susceptibility Ratio Across Condensation")
    ax2.set_xlabel("Myers coupling alpha_p1 (= 2 * alpha_hmc)")
    ax2.set_ylabel("Quadrupole-to-scalar ratio chi2 / chi0")
    ax2.set_xlim(-0.05, 2.38)
    ax2.set_ylim(0.0, 0.56)
    ax2.grid(True, alpha=0.22)
    ax2.legend(loc="upper right", fontsize=7.6, frameon=True)

    fig.tight_layout(w_pad=2.5)
    save_triplet(fig, "fig3_planar_sdp_and_hmc_transition")


def main() -> None:
    d3a = json.loads((BASE_DIR / "module3a_results.json").read_text())
    d3b = json.loads((BASE_DIR / "module3b_results.json").read_text())
    d3c = json.loads((BASE_DIR / "module3c_results.json").read_text())
    make_fig1(d3a)
    make_fig2(d3b)
    make_fig3(d3c)
    print("Generated 3 figure triplets in", FIG_DIR)


if __name__ == "__main__":
    main()
