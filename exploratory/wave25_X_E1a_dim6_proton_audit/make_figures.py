"""Publication-grade 300-dpi Arial-only 4-panel diagnostic figure for X25-E1a-PROTON."""

from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
SUMMARY_PATH = ROOT / "results" / "audit_summary.json"
FIG_DIR = ROOT / "figures"
PNG_PATH = FIG_DIR / "x25_e1a_dim6_proton_audit.png"
PDF_PATH = FIG_DIR / "x25_e1a_dim6_proton_audit.pdf"
PDFFONTS_BIN = "/opt/homebrew/bin/pdffonts"


def verify_pdf_fonts(pdf_path: Path) -> list[str]:
    proc = subprocess.run(
        [PDFFONTS_BIN, str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    fonts = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if parts:
            fonts.append(parts[0])
    if not fonts:
        raise AssertionError("No fonts detected in PDF")
    for f in fonts:
        base = f.split("+")[-1]
        if not base.startswith("Arial"):
            raise AssertionError(f"Non-Arial font embedded in PDF: {f}")
    return fonts


def make_figure() -> dict:
    summary = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))
    rge = summary["rge_and_scaling_60d"]
    anchors = rge["anchors"]
    probes = summary["boundary_and_tamper_probes"]

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "axes.labelsize": 9.5,
            "axes.titlesize": 10.5,
            "legend.fontsize": 7.8,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8), dpi=300)
    fig.patch.set_facecolor("white")

    # Panel A: Physical vs Inverted M_X(alpha_G^-1) corridor + MSSM & SM anchors
    ax = axes[0, 0]
    a_grid = np.linspace(20.0, 60.0, 200)
    m_ref = 1e16
    a_ref = 38.0
    m_sk_phys = m_ref * (2.4e34 / 1e35) ** 0.25 * np.sqrt(a_ref / a_grid)
    m_hk10_phys = m_ref * (7.8e34 / 1e35) ** 0.25 * np.sqrt(a_ref / a_grid)
    m_sk_inv = m_ref * (2.4e34 / 1e35) ** 0.25 * np.sqrt(a_grid / a_ref)
    m_hk10_inv = m_ref * (7.8e34 / 1e35) ** 0.25 * np.sqrt(a_grid / a_ref)

    ax.fill_between(a_grid, m_sk_phys, m_hk10_phys, color="#0072B2", alpha=0.20, label="Physical HK10 band")
    ax.plot(a_grid, m_sk_phys, color="#0072B2", lw=2.0, label="Physical Super-K (2.4e34 yr)")
    ax.plot(a_grid, m_hk10_phys, color="#0072B2", lw=1.4, ls="--", label="Physical Hyper-K 10yr (7.8e34 yr)")
    ax.plot(a_grid, m_sk_inv, color="#D55E00", lw=1.6, ls=":", label="Inverted P4 Super-K")
    ax.plot(a_grid, m_hk10_inv, color="#D55E00", lw=1.4, ls="-.", label="Inverted P4 Hyper-K 10yr")
    ax.axvline(38.0, color="#666666", lw=0.9, ls="--", alpha=0.7)

    for anc in anchors:
        is_mssm = anc["anchor"].startswith("MSSM")
        color = "#009E73" if is_mssm else "#CC79A7"
        marker = "o" if is_mssm else "s"
        if 1e15 <= anc["scale_GeV_60d"] <= 1.2e17:
            ax.scatter(
                [anc["alpha_G_inv_60d"]],
                [anc["scale_GeV_60d"]],
                color=color,
                marker=marker,
                s=52,
                zorder=6,
                edgecolor="black",
                linewidth=0.6,
            )
            short = anc["anchor"].replace("MSSM_1TeV:", "MSSM ").replace("SM_nonSUSY:", "SM ")
            if "MSSM alpha1=alpha2" in short:
                ax.annotate(
                    short,
                    (anc["alpha_G_inv_60d"], anc["scale_GeV_60d"]),
                    xytext=(28.5, 4.0e15),
                    fontsize=7.4,
                    color="#222222",
                    fontweight="bold",
                    arrowprops={"arrowstyle": "->", "color": "#444444", "lw": 0.75},
                )
            elif short == "SM alpha2=alpha3":
                ax.annotate(
                    short,
                    (anc["alpha_G_inv_60d"], anc["scale_GeV_60d"]),
                    xytext=(42.5, 1.25e17),
                    fontsize=7.4,
                    color="#222222",
                )
            else:
                dy = 1.22 if "alpha2=alpha3" in short else 1.20
                ax.annotate(
                    short,
                    (anc["alpha_G_inv_60d"], anc["scale_GeV_60d"]),
                    xytext=(anc["alpha_G_inv_60d"] + 1.1, anc["scale_GeV_60d"] * dy),
                    fontsize=7.4,
                    color="#222222",
                )

    ax.set_yscale("log")
    ax.set_xlim(20, 60)
    ax.set_ylim(3e15, 1.8e17)
    ax.set_xlabel("Unified inverse coupling alpha_G^-1")
    ax.set_ylabel("Mediator mass M_X [GeV] (tau_ref = 1e35 yr)")
    ax.set_title("A. Physical vs Inverted Dim-6 Corridor & Anchors", fontweight="bold", loc="left")
    ax.grid(True, which="both", ls=":", alpha=0.35)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, ncol=1)

    # Panel B: Physical vs Inverted lifetimes & Yoo et al. lattice benchmark
    ax = axes[0, 1]
    mssm_ancs = [a for a in anchors if a["anchor"].startswith("MSSM")]
    labels = [a["anchor"].replace("MSSM_1TeV:", "MSSM\n") for a in mssm_ancs] + ["Yoo et al.\nSU(5) A_R=2.5\n(1e16, a^-1=38)"]
    x = np.arange(len(labels))
    phys_vals = [a["tau_physical_yr_60d"] for a in mssm_ancs] + [
        rge["yoo_minimal_su5_lattice_benchmarks"]["A_R_2.5"]["tau_SU5_yr"]
    ]
    inv_vals = [a["tau_inverted_yr_60d"] for a in mssm_ancs] + [1.0e35]

    w = 0.36
    ax.bar(x - w / 2, phys_vals, width=w, color="#0072B2", edgecolor="black", lw=0.6, label="Physical / Yoo SU(5)")
    ax.bar(x + w / 2, inv_vals, width=w, color="#E69F00", edgecolor="black", lw=0.6, label="Inverted P4 / tau_ref=1e35")
    ax.axhline(2.4e34, color="#D55E00", lw=1.6, ls="-", label="Super-K 90% CL (2.4e34 yr)")
    ax.axhline(7.8e34, color="#009E73", lw=1.6, ls="--", label="Hyper-K 10yr 90% CL (7.8e34 yr)")
    ax.axhline(1.0e35, color="#666666", lw=1.2, ls=":", label="Hyper-K 20yr (1.0e35 yr, CL unstated)")
    ax.set_yscale("log")
    ax.set_ylim(1e34, 2.5e37)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.0)
    ax.set_ylabel("Partial lifetime tau/B(p -> e+ pi0) [yr]")
    ax.set_title("B. MSSM Scaling Flip & Yoo et al. Lattice Benchmark", fontweight="bold", loc="left")
    ax.grid(True, axis="y", which="both", ls=":", alpha=0.35)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.3)
    ax.text(
        -w / 2,
        4.416e34 * 1.10,
        "FLIPPED",
        ha="center",
        va="bottom",
        fontsize=7.0,
        fontweight="bold",
        color="#B22222",
    )
    ax.text(
        3.0 - w / 2,
        2.30e36 * 1.18,
        "23.0x",
        ha="center",
        va="bottom",
        fontsize=7.6,
        fontweight="bold",
        color="#0072B2",
    )

    # Panel C: Major Findings E1A-F01 (binary64 ULP offset) & E1A-F02 (rel_tol tamper bypass)
    ax = axes[1, 0]
    off_sk = abs(probes["binary64_offsets_yr"]["exact_SK_minus_float64_SK"])
    off_hk10 = abs(probes["binary64_offsets_yr"]["exact_HK10_minus_float64_HK10"])
    off_hk20 = abs(probes["binary64_offsets_yr"]["exact_HK20_minus_float64_HK20"])
    tamper_shift = 2.0e22

    cats = [
        "E1A-F01:\nSK 2.4e34\nint - f64 (+)",
        "E1A-F01:\nHK10 7.8e34\nf64 - int (+)",
        "E1A-F01:\nHK20 1.0e35\nint - f64 (+)",
        "E1A-F02:\nrel_tol=1e-12\nsilent tamper",
    ]
    vals = [off_sk, off_hk10, off_hk20, tamper_shift]
    colors = ["#D55E00", "#D55E00", "#E69F00", "#CC3311"]
    bars = ax.bar(np.arange(len(cats)), vals, color=colors, edgecolor="black", lw=0.7, width=0.55)
    ax.set_yscale("log")
    ax.set_ylim(2e17, 2e23)
    ax.set_xticks(np.arange(len(cats)))
    ax.set_xticklabels(cats, fontsize=8.0)
    ax.set_ylabel("Boundary shift magnitude [yr]")
    ax.set_title("C. Live Major Defects: E1A-F01 & E1A-F02 Magnitudes", fontweight="bold", loc="left")
    ax.grid(True, axis="y", which="both", ls=":", alpha=0.35)
    note_labels = ["+1.31e18 yr\n(SK misclass)", "-3.83e18 yr\n(HK10 misclass)", "+3.14e18 yr\n(ref offset)", "+2.00e22 yr\n(0 mismatches!)"]
    for b, lbl in zip(bars, note_labels):
        ax.text(
            b.get_x() + b.get_width() / 2.0,
            b.get_height() * 1.25,
            lbl,
            ha="center",
            va="bottom",
            fontsize=7.3,
            fontweight="bold",
            color="#222222",
        )

    # Panel D: 60-digit independent relative residuals across anchors, corridor, and gains
    ax = axes[1, 1]
    res_labels = [
        "SM a1=a2\n(tau_p)",
        "SM a1=a3\n(tau_p)",
        "SM a2=a3\n(tau_p)",
        "MSSM a1=a2\n(tau_p)",
        "MSSM a1=a3\n(tau_p)",
        "MSSM a2=a3\n(tau_p)",
        "81 Corridor\n(max rel)",
        "Scale Gain\n(10yr/20yr)",
    ]
    res_vals = [a["rel_err_tau_phys_exact_b2"] for a in anchors] + [
        rge["max_rel_err_corridor_81_rows"],
        max(rge["scale_gain_10yr_rel_err"], rge["scale_gain_20yr_rel_err"]),
    ]
    res_vals = [max(v, 1e-17) for v in res_vals]
    x_d = np.arange(len(res_labels))
    ax.bar(x_d, res_vals, color="#009E73", edgecolor="black", lw=0.6, width=0.58)
    ax.axhline(1e-12, color="#D55E00", lw=1.4, ls="--", label="Target handoff rel_tol (1e-12)")
    ax.axhline(2.22e-16, color="#555555", lw=1.0, ls=":", label="Float64 machine eps (2.22e-16)")
    ax.set_yscale("log")
    ax.set_ylim(5e-18, 5e-12)
    ax.set_xticks(x_d)
    ax.set_xticklabels(res_labels, fontsize=7.5, rotation=22, ha="right")
    ax.set_ylabel("Relative error vs 60-digit exact -19/6")
    ax.set_title("D. 60-Digit Independent Replay Residuals (All <= 3.02e-14)", fontweight="bold", loc="left")
    ax.grid(True, axis="y", which="both", ls=":", alpha=0.35)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)

    fig.suptitle(
        "X25-E1a-PROTON Independent Cross-Family Audit (AMENDED-WITH-MAJOR-CORRECTIONS: 0C / 2M / 3m, 16 Lean Thms)",
        fontsize=12.0,
        fontweight="bold",
        y=0.985,
    )
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.962))

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(PNG_PATH, dpi=300)
    fig.savefig(PDF_PATH, dpi=300)
    plt.close(fig)

    fonts = verify_pdf_fonts(PDF_PATH)
    return {
        "png_path": str(PNG_PATH),
        "pdf_path": str(PDF_PATH),
        "dpi": 300,
        "pdf_fonts": fonts,
    }


if __name__ == "__main__":
    print(json.dumps(make_figure(), indent=2, sort_keys=True))
