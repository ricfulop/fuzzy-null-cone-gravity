"""Arial-only 300-dpi PNG + PDF figure generator for Wave 25 X-C1-P4/P5."""
from __future__ import annotations

from pathlib import Path
import re
import subprocess
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

LANE_DIR = Path(__file__).resolve().parent
PDF_PATH = LANE_DIR / "fig_xc1_p4_audit.pdf"
PNG_PATH = LANE_DIR / "fig_xc1_p4_audit.png"
PDFFONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
ALLOWED_FONTS = {"ArialMT", "Arial-BoldMT"}

COEFF_ORDER = ["b2", "b1", "beta0", "gamma0", "gamma1", "gamma2", "gamma3", "gamma4"]


def _configure_arial_rc() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "text.usetex": False,
            "axes.unicode_minus": False,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
        }
    )


def verify_pdffonts_arial(pdf_path: Path = PDF_PATH) -> list[str]:
    """Verify embedded PDF fonts are strictly ArialMT / Arial-BoldMT using pdffonts."""
    if not PDFFONTS_BIN.is_file():
        raise FileNotFoundError(f"pdffonts missing at {PDFFONTS_BIN}")
    proc = subprocess.run(
        [str(PDFFONTS_BIN), str(pdf_path)],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"pdffonts failed: {proc.stderr}")
    lines = proc.stdout.strip().splitlines()
    if len(lines) < 3:
        raise RuntimeError(f"Unexpected pdffonts output:\n{proc.stdout}")
    fonts: list[str] = []
    for line in lines[2:]:
        parts = line.split()
        if not parts:
            continue
        raw_name = parts[0]
        base_name = re.sub(r"^[A-Z]{6}\+", "", raw_name)
        fonts.append(base_name)
        if base_name not in ALLOWED_FONTS:
            raise AssertionError(
                f"Disallowed PDF font {raw_name!r} (base {base_name!r}); allowed={sorted(ALLOWED_FONTS)}"
            )
    if not fonts:
        raise AssertionError("No fonts detected in PDF")
    return sorted(set(fonts))


def generate_audit_figure(results: dict[str, Any]) -> dict[str, Any]:
    """Build two-panel summary figure (300-dpi PNG and vector PDF) from exact results."""
    _configure_arial_rc()

    b2_coeffs = results["B2_base_loci_and_restriction_surjectivity"]["coefficients"]
    names = COEFF_ORDER
    dim_s = [b2_coeffs[k]["dim_h0_S"] for k in names]
    dim_im = [b2_coeffs[k]["dim_im_rho"] for k in names]
    dim_coker = [b2_coeffs[k]["dim_coker_rho"] for k in names]
    dim_b = [b2_coeffs[k]["dim_h0_B"] for k in names]
    p_margin = [b2_coeffs[k]["D_on_P_fibre"] for k in names]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=300)
    fig.patch.set_facecolor("white")

    # Panel A: Local H0(S, D|_S) vs Global Restriction Image Im(rho_D)
    x = np.arange(len(names))
    w = 0.36
    bars_s = ax1.bar(
        x - w / 2,
        dim_s,
        width=w,
        color="#4C78A8",
        edgecolor="#222222",
        linewidth=0.6,
        label="dim H0(S, D|_S) local",
    )
    im_colors = ["#D62728" if k == "gamma0" else "#2CA02C" for k in names]
    bars_im = ax1.bar(
        x + w / 2,
        dim_im,
        width=w,
        color=im_colors,
        edgecolor="#222222",
        linewidth=0.6,
        label="dim Im(rho_D) global",
    )
    for idx, k in enumerate(names):
        y_top = max(dim_s[idx], dim_im[idx])
        if dim_coker[idx] > 0:
            ax1.annotate(
                f"coker={dim_coker[idx]}\n(54/58)",
                xy=(x[idx] + w / 2, dim_im[idx]),
                xytext=(x[idx] + 0.15, dim_s[idx] + 6.5),
                ha="center",
                va="bottom",
                fontsize=7.5,
                fontweight="bold",
                color="#B22222",
                arrowprops={"arrowstyle": "->", "color": "#B22222", "lw": 0.9},
            )
        else:
            ax1.text(
                x[idx],
                y_top + 1.2,
                f"{dim_im[idx]}",
                ha="center",
                va="bottom",
                fontsize=7.5,
                color="#222222",
            )

    ax1.set_xticks(x)
    ax1.set_xticklabels(names, fontsize=8.5)
    ax1.set_ylim(0, 74)
    ax1.set_ylabel("Exact dimension over Q / F_p", fontsize=9.5)
    ax1.set_title("A. Global-to-S Restriction Image (coker = 4 on gamma0)", fontsize=10, fontweight="bold")
    ax1.grid(axis="y", linestyle=":", alpha=0.5)
    ax1.legend(loc="upper left", frameon=True, fontsize=8)

    # Panel B: P = F1 Fibre Degree Margin (a - b - c) vs Global H0(B, D)
    ax2.axvline(0, color="#333333", linestyle="--", linewidth=1.0)
    ax2.axvspan(-1.6, 0.0, color="#FDE8E8", alpha=0.7)
    for idx, k in enumerate(names):
        is_g0 = k == "gamma0"
        color = "#D62728" if is_g0 else "#1F77B4"
        marker = "D" if is_g0 else "o"
        ax2.scatter(p_margin[idx], dim_b[idx], s=70 if is_g0 else 48, color=color, marker=marker, zorder=4)
        dx = 0.12 if not is_g0 else 0.12
        dy = 0
        if k == "b1":
            dy = 6
        elif k == "b2":
            dy = -3
        elif k == "gamma2":
            dy = 5
        elif k == "beta0":
            dy = -5
        elif k == "gamma3":
            dy = 5
        elif k == "gamma4":
            dy = -3
        label_txt = f"{k} ({p_margin[idx]}, {dim_b[idx]})"
        ax2.text(
            p_margin[idx] + dx,
            dim_b[idx] + dy,
            label_txt,
            fontsize=8,
            fontweight="bold" if is_g0 else "normal",
            color=color,
            va="center",
        )

    ax2.set_xlim(-1.5, 2.3)
    ax2.set_ylim(-10, 275)
    ax2.set_xlabel("Fibre intersection on P = H - S - G: (a - b - c)", fontsize=9.5)
    ax2.set_ylabel("Exact global dim H0(B, D)", fontsize=9.5)
    ax2.set_title("B. Fixed-Component Screen on P = F1 (gamma0 < 0)", fontsize=10, fontweight="bold")
    ax2.grid(True, linestyle=":", alpha=0.5)
    ax2.text(
        -0.75,
        150,
        "Forced base\ncomponent P\n(ord_P = 1)",
        ha="center",
        va="center",
        fontsize=8,
        fontweight="bold",
        color="#B22222",
    )

    b6_info = results["B6_lean_certificates"]
    b5_info = results["B5_p5_g4_flux_and_tadpole"]
    b5a_lean = b5_info.get("B5a_lean_certificates", {})
    b5b_lean = b5_info.get("B5b_lean_certificates", {})
    tot_thms = (
        b6_info["theorem_count"]
        + b5a_lean.get("theorem_count", 0)
        + b5b_lean.get("theorem_count", 0)
    )
    tot_mut_killed = (
        b6_info["mutations_killed_count"]
        + b5a_lean.get("mutations_killed_count", 0)
        + b5b_lean.get("mutations_killed_count", 0)
    )
    tot_mut_total = (
        b6_info["mutations_total"]
        + b5a_lean.get("mutations_total", 0)
        + b5b_lean.get("mutations_total", 0)
    )
    b5_grade = b5_info["grade"]
    overall = results["verdict"]["verdict"]
    fig.suptitle(
        f"Wave 25 X-C1-P4/P5 Audit: {overall} | B1,B3,B6 PASS | B2,B4 CORR_NEEDED | B5 {b5_grade} | Lean 4.36: {tot_thms} thms, {tot_mut_killed}/{tot_mut_total} muts",
        fontsize=9.0,
        fontweight="bold",
        y=0.98,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.93])

    fig.savefig(PNG_PATH, dpi=300)
    fig.savefig(PDF_PATH)
    plt.close(fig)

    fonts = verify_pdffonts_arial(PDF_PATH)
    return {
        "png_path": PNG_PATH.name,
        "pdf_path": PDF_PATH.name,
        "dpi": 300,
        "pdffonts_verified": fonts,
    }
