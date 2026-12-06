"""Generate 300-dpi Arial-only 2-panel publication figure for X-A3b-G0a-E1 audit."""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from verdict import load_json_strict

LANE_DIR = Path(__file__).resolve().parent
FIG_DIR = LANE_DIR / "figures"


def generate_figure() -> tuple[Path, Path]:
    res = load_json_strict(LANE_DIR / "results.json")
    p2 = res["P2"]
    p3 = res["P3"]
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.labelsize": 9.3,
            "ytick.labelsize": 9.3,
            "axes.labelsize": 10.3,
            "axes.titlesize": 11.0,
            "legend.fontsize": 8.4,
        }
    )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.2), dpi=300)
    fig.patch.set_facecolor("white")

    # ------------------------------------------------------------------ Panel A
    E = 1.1
    s = 4.0 * E * E
    th = np.linspace(0.22, math.pi - 0.22, 300)
    t_arr = -2.0 * E * E * (1.0 - np.cos(th))
    u_arr = -2.0 * E * E * (1.0 + np.cos(th))

    m_gh_1 = (s * s) / np.abs(t_arr)
    m_gh_3 = (u_arr * u_arr) / np.abs(t_arr)
    m_gg_u = (u_arr * u_arr) / s
    m_gg_t = (t_arr * t_arr) / s

    ax1.semilogy(th, m_gh_1, "-", color="#0B5394", lw=2.1, label="γh -> γh (λ = ±1): s^2 / |t|")
    ax1.semilogy(th, m_gh_3, "--", color="#3D85C6", lw=1.9, label="γh -> γh (λ = ±3): u^2 / |t|")
    ax1.semilogy(th, m_gg_u, "-.", color="#38761D", lw=1.8, label="γγ -> hh (u-branch): u^2 / s")
    ax1.semilogy(th, m_gg_t, ":", color="#B45F06", lw=2.0, label="γγ -> hh (t-branch): t^2 / s")

    # Mark target's 4 sweep angles on the λ=±1 curve
    sweep_th = np.array([0.5, 0.9, 1.7, 2.6])
    sweep_t = -2.0 * E * E * (1.0 - np.cos(sweep_th))
    ax1.semilogy(sweep_th, (s * s) / np.abs(sweep_t), "o", color="#CC0000", ms=5.5, zorder=5,
                 label="G0a 4 sweep angles (128 tuples)")

    ax1.set_title("A. Exact KLT Tree Amplitudes & Phase/Ward Closure", fontweight="bold", pad=10)
    ax1.set_xlabel("CM scattering angle θ (rad, E = 1.1)")
    ax1.set_ylabel("|M|  (log scale, κ/2 = 1)")
    ax1.set_xlim(0.15, math.pi - 0.15)
    ax1.set_ylim(2e-3, 1.2e3)
    ax1.grid(True, which="major", linestyle=":", alpha=0.45, color="#888888")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.93, edgecolor="#CCCCCC")

    note_a = (
        "Independent P2 Closure (beyond modulus-only G0a):\n"
        f"• Feynman vs KLT (32 configs): <= {p2['max_feyn_vs_klt_rel_err']:.2e}\n"
        f"• 32 kinematics / 1,024 tuples vs kit: <= {p2['klt_32pts_max_rel_err']:.2e}\n"
        f"• 24/24 helicity-flip zeros (Feynman): <= {p2['max_flip_zero_feyn']:.2e}\n"
        f"• Exact phases af/ak = exp(i(h3-h4)φ): <= {p2['max_azimuthal_phase_err']:.2e}\n"
        f"• 12/12 Ward IDs: γ <= {p2['max_photon_ward_rel_err']:.1e}, h <= {p2['max_graviton_ward_rel_err']:.2e}"
    )
    ax1.text(
        0.03,
        0.04,
        note_a,
        transform=ax1.transAxes,
        fontsize=7.8,
        va="bottom",
        ha="left",
        bbox={"boxstyle": "round,pad=0.42", "facecolor": "#F7F9FC", "edgecolor": "#B8C7DC", "lw": 0.9},
    )

    # ------------------------------------------------------------------ Panel B
    floor = 1e-16
    items = [
        ("Photon U(1) Ward ID (6 legs)", max(p2["max_photon_ward_rel_err"], floor), p2["max_photon_ward_rel_err"], "#0B5394"),
        ("Wider De Donder ξ in [-2.5, 11]", max(p3["wider_xi_sweep_max_rel_err"], floor), p3["wider_xi_sweep_max_rel_err"], "#0B5394"),
        ("Feynman vs KLT modulus (32 cfg)", max(p2["max_feyn_vs_klt_rel_err"], floor), p2["max_feyn_vs_klt_rel_err"], "#0B5394"),
        ("Graviton Diffeo Ward ID (6 legs)", max(p2["max_graviton_ward_rel_err"], floor), p2["max_graviton_ward_rel_err"], "#0B5394"),
        ("EH sign flip (S_EH = +1)", max(p3["eh_sign_flip_rel_err"], floor), p3["eh_sign_flip_rel_err"], "#0B5394"),
        ("Mut 1: drop γγhh contact (pt)", p3["mutation_no_contact_rel_err"], p3["mutation_no_contact_rel_err"], "#CC0000"),
        ("Mut 3: drop γ exchange (new)", p3["mutation_no_photon_exchange_rel_err"], p3["mutation_no_photon_exchange_rel_err"], "#CC0000"),
        ("Mut 2: drop hhh vertex (pt)", p3["mutation_no_hhh_rel_err"], p3["mutation_no_hhh_rel_err"], "#CC0000"),
    ]
    labels = [it[0] for it in items]
    plot_vals = [it[1] for it in items]
    true_vals = [it[2] for it in items]
    colors = [it[3] for it in items]
    y_pos = np.arange(len(items))

    ax2.barh(y_pos, plot_vals, height=0.58, color=colors, edgecolor="#222222", linewidth=0.75)
    ax2.set_xscale("log")
    ax2.set_xlim(3e-17, 1.5e2)
    ax2.axvline(1e-12, color="#38761D", linestyle="--", lw=1.3, label="G0a PASS gate (1e-12)")
    ax2.axvline(1e-3, color="#B45F06", linestyle="-.", lw=1.3, label="Mutation gate (1e-3)")

    ax2.set_title("B. Invariance & Ward Precision vs 3 Diagram Mutations", fontweight="bold", pad=10)
    ax2.set_xlabel("Relative error / Ward residual (log scale)")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels)
    ax2.grid(True, axis="x", linestyle=":", alpha=0.45, color="#888888")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.93, edgecolor="#CCCCCC")

    for yi, pv, tv in zip(y_pos, plot_vals, true_vals):
        txt = "0.00e+00" if tv == 0.0 else (f"{tv:.3f}" if tv >= 1e-2 else f"{tv:.2e}")
        ax2.text(pv * 1.45, yi, txt, va="center", ha="left", fontsize=8.4, fontweight="bold", color="#222222")

    fig.tight_layout(w_pad=2.4)
    pdf_path = FIG_DIR / "xa3b_g0a_e1_audit.pdf"
    png_path = FIG_DIR / "xa3b_g0a_e1_audit.png"
    fig.savefig(pdf_path, format="pdf", dpi=300, bbox_inches="tight")
    fig.savefig(png_path, format="png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    return pdf_path, png_path


if __name__ == "__main__":
    p_pdf, p_png = generate_figure()
    print(f"Wrote {p_pdf} and {p_png}")
