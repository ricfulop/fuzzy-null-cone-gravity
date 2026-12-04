#!/usr/bin/env python3
"""Generate Arial-only Figure 1 summarizing Wave 14 Gate 0 Farkas robustness and covariance hardening."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def main() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "axes.unicode_minus": False,
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
        }
    )

    farkas = json.loads((HERE / "hardened_farkas_results.json").read_text(encoding="utf-8"))
    manifest = json.loads((HERE / "datasets_manifest.json").read_text(encoding="utf-8"))

    c1 = farkas["certificates"]["neg_wrong_sign_pole"]
    c2 = farkas["certificates"]["neg_outside_g0_50"]
    pos = farkas["positive_feasible_vs_control"]

    bao = manifest["validation_checks"]["bao_and_rsd"]
    sne = manifest["validation_checks"]["supernovae_ia"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.4), constrained_layout=True)

    # Panel A: Hardened Lean 4 Farkas safety ratios over exact Fraction rounding ball
    groups = [
        f"Wrong-Sign Pole Control\n(Clarabel AlmostSolved, t = {c1['clarabel_t_margin']:.2e})",
        f"Outside-Island g0=50 Control\n(Clarabel Solved, t = {c2['clarabel_t_margin']:.1f})",
    ]
    metrics = [
        ("Min SC Safety / Ball", "min_sc_safety_over_ball", "#1b6ca8"),
        ("Min PSD Safety / Ball", "min_psd_safety_over_ball", "#2a9d8f"),
        ("RHS Headroom / Ball", "rhs_headroom_over_ball", "#e76f51"),
    ]
    x = np.arange(len(groups))
    width = 0.24
    for idx, (label, key, color) in enumerate(metrics):
        vals = [c1[key], c2[key]]
        bars = ax1.bar(x + (idx - 1) * width, vals, width=width * 0.92, label=label, color=color, edgecolor="#222222", linewidth=0.7)
        for b, v in zip(bars, vals):
            ax1.text(
                b.get_x() + b.get_width() / 2.0,
                v * 1.45,
                f"{v:.2e}",
                ha="center",
                va="bottom",
                fontsize=8.2,
                fontweight="bold",
                color="#1a1a1a",
            )

    ax1.axhline(1.0, color="#b22222", linestyle="--", linewidth=1.4, label="Ball-Robustness Threshold (= 1.0)")
    ax1.set_yscale("log")
    ax1.set_ylim(0.25, 4e16)
    ax1.set_xticks(x)
    ax1.set_xticklabels(groups, fontsize=9.2)
    ax1.set_ylabel("Exact Integer Margin / Ball-Error Bound (log scale)")
    ax1.set_title("A. Lean 4.36.0 Rational Cone (D >= 1) Farkas Safety Headroom", fontweight="bold", pad=10)
    ax1.grid(axis="y", which="major", alpha=0.28, linestyle=":")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=8.4, bbox_to_anchor=(0.99, 0.08))

    ax1.text(
        0.98,
        0.97,
        (
            f"Scale S_A = 1e15, S_Y = 1e12, eA = {c1['eA_int']}, eB = {c1['eB_int']}\n"
            f"Pos. Ctrl (2*zeta(3)): Solved, t = {pos['t_margin']:.3f} (Feasible, No Cert)\n"
            "Axioms: [propext, Classical.choice, Quot.sound], 0 sorry"
        ),
        transform=ax1.transAxes,
        ha="right",
        va="top",
        fontsize=8.1,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f7f9fb", edgecolor="#cbd5e1"),
    )

    # Panel B: Dataset Covariance Hardening Audit
    labels_b = [
        "DESI DR2 BAO (13x13)",
        "DESI DR1 BAO (12x12)",
        "SDSS DR12 FS (9x9)",
        f"DES-SN5YR raw cov_sys\n({sne['des_cov_sys_neg_eig_count']} neg eigs)",
        "DES-SN5YR cov_tot\n(sys + diag stat^2)",
        f"Pantheon+ STAT+SYS sym\n(raw asym {sne['pantheon_cov_raw_max_asym']:.1e})",
    ]
    eigs = [
        bao["desi_dr2_cov_min_eig"],
        bao["desi_dr1_cov_min_eig"],
        bao["sdss_dr12_fs_cov_min_eig"],
        sne["des_cov_sys_min_eig"],
        sne["des_cov_tot_min_eig"],
        sne["pantheon_cov_sym_min_eig"],
    ]
    y_pos = np.arange(len(labels_b))[::-1]
    colors_b = ["#c0392b" if v < 0 else "#1f7a8c" for v in eigs]

    bars_b = ax2.barh(y_pos, eigs, height=0.58, color=colors_b, edgecolor="#222222", linewidth=0.7)
    ax2.axvline(0.0, color="#111111", linewidth=1.2)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels_b, fontsize=8.8)
    ax2.set_xlabel("Minimum Covariance Eigenvalue (lambda_min)")
    ax2.set_title("B. 27-File Dataset Hub: Strict SPD & Symmetry Enforcement", fontweight="bold", pad=10)
    ax2.set_xlim(-0.0115, 0.0325)
    ax2.grid(axis="x", alpha=0.28, linestyle=":")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    for b, v in zip(bars_b, eigs):
        tag = f"{v:+.2e} (REJECT)" if v < 0 else f"{v:+.2e} (SPD)"
        if v < 0:
            ax2.text(v - 0.0005, b.get_y() + b.get_height() / 2.0, tag, ha="right", va="center", fontsize=8.2, fontweight="bold", color="#900c3f")
        else:
            ax2.text(v + 0.0005, b.get_y() + b.get_height() / 2.0, tag, ha="left", va="center", fontsize=8.2, fontweight="bold", color="#0f4c5c")

    ax2.text(
        0.98,
        0.48,
        (
            f"Verified cache: {manifest['n_files']} files ({manifest['total_bytes'] / (1024**2):.2f} MiB)\n"
            "SHA-256 pinned, Cholesky SPD verified\n"
            f"Planck PR3: 83 TT (Peak l={manifest['validation_checks']['esa_planck_pr3']['first_acoustic_peak_ell']:.1f})\n"
            "GWOSC H1+L1 (3 events), HEASARC (3)"
        ),
        transform=ax2.transAxes,
        ha="right",
        va="center",
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f7f9fb", edgecolor="#cbd5e1"),
    )

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        out_path = FIG_DIR / f"fig1_wave14_hardened_farkas_and_cov_audit.{ext}"
        fig.savefig(out_path, dpi=300)
        if ext == "svg":
            svg_txt = out_path.read_text(encoding="utf-8")
            assert BANNED_TOKEN not in svg_txt.lower(), "Banned token in SVG output"
    plt.close(fig)


if __name__ == "__main__":
    main()
    print("[Wave 14 Figure PASS] Generated fig1_wave14_hardened_farkas_and_cov_audit.{png,pdf,svg}")
