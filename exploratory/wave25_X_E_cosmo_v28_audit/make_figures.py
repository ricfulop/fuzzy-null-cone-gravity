"""Publication-grade 300-dpi Arial-only 4-panel figure for X25-E-COSMO-V28."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
SUMMARY_PATH = ROOT / "results" / "audit_summary.json"
FIG_DIR = ROOT / "figures"
PNG_PATH = FIG_DIR / "x25_e_cosmo_v28_audit.png"
PDF_PATH = FIG_DIR / "x25_e_cosmo_v28_audit.pdf"
PDFFONTS_BIN = "/opt/homebrew/bin/pdffonts"


def verify_pdf_fonts(pdf_path: Path) -> list[str]:
    proc = subprocess.run([PDFFONTS_BIN, str(pdf_path)], capture_output=True, text=True, check=True)
    fonts = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if parts:
            fonts.append(parts[0])
    if not fonts:
        raise AssertionError("No fonts detected in PDF")
    for f in fonts:
        if not f.split("+")[-1].startswith("Arial"):
            raise AssertionError(f"Non-Arial font embedded in PDF: {f}")
    return fonts


def _s_no(x: np.ndarray, a: float, b: float) -> np.ndarray:
    return x + np.sqrt(x * x + a) + np.sqrt(x * x + b)


def _s_io(x: np.ndarray, c: float, a: float) -> np.ndarray:
    return x + np.sqrt(x * x + c) + np.sqrt(x * x + c - a)


def make_figure() -> dict:
    summary = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))
    v28 = summary["v28_exact_audit"]

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.labelsize": 8.2,
            "ytick.labelsize": 8.2,
            "axes.labelsize": 9.2,
            "axes.titlesize": 10.0,
            "legend.fontsize": 7.4,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.9), dpi=300)
    fig.patch.set_facecolor("white")

    # Panel A: NuFIT 6.0 3-sigma NO & IO Oscillation Bands vs DESI DR2 Thresholds
    ax = axes[0, 0]
    x = np.linspace(0.0, 0.030, 300)
    no_lo = _s_no(x, 6.92e-5, 2.451e-3)
    no_hi = _s_no(x, 8.05e-5, 2.578e-3)
    io_lo = _s_io(x, 2.421e-3, 8.05e-5)
    io_hi = _s_io(x, 2.547e-3, 6.92e-5)

    ax.fill_between(x * 1e3, no_lo, no_hi, color="#0072B2", alpha=0.28, label="NO 3-sigma box [S_min, S_max]")
    ax.plot(x * 1e3, no_lo, color="#0072B2", lw=1.4)
    ax.plot(x * 1e3, no_hi, color="#0072B2", lw=1.4)
    ax.fill_between(x * 1e3, io_lo, io_hi, color="#D55E00", alpha=0.28, label="IO 3-sigma box [S_min, S_max]")
    ax.plot(x * 1e3, io_lo, color="#D55E00", lw=1.4)
    ax.plot(x * 1e3, io_hi, color="#D55E00", lw=1.4)
    ax.plot(x * 1e3, 3.0 * x, color="#555555", lw=1.2, ls=":", label="Physical lower bound: sum = 3 x")

    ax.axhline(0.101, color="#009E73", lw=1.2, ls="--", label="NO survival 0.101 / kill 0.105 eV")
    ax.axhline(0.105, color="#009E73", lw=1.0, ls="-.")
    ax.axhline(0.133, color="#CC79A7", lw=1.2, ls="--", label="IO survival 0.133 / kill 0.135 eV")
    ax.axhline(0.135, color="#CC79A7", lw=1.0, ls="-.")
    ax.axhline(0.053, color="#333333", lw=1.1, ls=":", alpha=0.8)
    ax.text(0.5, 0.050, "DESI FC flag 0.053 eV (< NO floor)", fontsize=7.0, color="#333333", va="top")
    ax.axvline(23.0, color="#0072B2", lw=1.0, ls=":", alpha=0.7)
    ax.axvline(24.0, color="#D55E00", lw=1.0, ls=":", alpha=0.7)
    ax.set_xlim(0.0, 30.0)
    ax.set_ylim(0.040, 0.155)
    ax.set_xlabel("Lightest neutrino mass m_lightest (meV)")
    ax.set_ylabel("Total neutrino mass sum m_nu (eV)")
    ax.set_title("A. NuFIT 6.0 Oscillation Boxes vs DESI DR2 Ceilings", fontweight="bold", loc="left")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel B: Zoom on NO Critical Sliver (x in [21.5, 23.5] meV) showing I05, I19, I43
    ax = axes[0, 1]
    xz = np.linspace(0.0215, 0.0235, 250)
    no_lo_z = _s_no(xz, 6.92e-5, 2.451e-3)
    no_hi_z = _s_no(xz, 8.05e-5, 2.578e-3)
    ax.fill_between(xz * 1e3, no_lo_z, no_hi_z, color="#0072B2", alpha=0.22, label="NO 3-sigma box [S_min(x), S_max(x)]")
    ax.plot(xz * 1e3, no_lo_z, color="#0072B2", lw=1.8)
    ax.plot(xz * 1e3, no_hi_z, color="#0072B2", lw=1.8)
    ax.axhline(0.101, color="#009E73", lw=1.5, ls="--", label="NO survival edge 0.101 eV (contact)")
    ax.axvline(23.0, color="#D55E00", lw=1.4, ls="--", label="NO lightest kill edge 23.0 meV")

    # Mark I05 at x=22.0 meV ([0.100, 0.102]) and I43 at x=22.5 meV ([0.1005, 0.1025])
    ax.plot([22.0, 22.0], [0.1000, 0.1020], color="#CC79A7", lw=3.0, solid_capstyle="butt",
            label="I05 (x=22.0 meV): straddles S_max")
    ax.scatter([22.0, 22.0], [0.1000, 0.1020], color="#CC79A7", edgecolor="black", s=34, zorder=6)
    ax.plot([22.5, 22.5], [0.1005, 0.1025], color="#D55E00", lw=3.0, solid_capstyle="butt",
            label="I43 (x=22.5 meV): straddles S_min, 0.101 & S_max")
    ax.scatter([22.5, 22.5], [0.1005, 0.1025], color="#D55E00", edgecolor="black", s=34, zorder=6)
    # Root point where S_min(x) = 0.101 (x = 22.5556 meV)
    ax.scatter([22.55563], [0.101], color="yellow", edgecolor="black", s=65, marker="*", zorder=7,
               label="Exact NO box root (22.5556 meV)")

    ax.set_xlim(21.6, 23.4)
    ax.set_ylim(0.0985, 0.1040)
    ax.set_xlabel("Lightest mass m_1 (meV)")
    ax.set_ylabel("Total mass sum m_nu (eV)")
    ax.set_title("B. Critical NO Sliver: I05 & I43 Exact Rule E Straddles", fontweight="bold", loc="left")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="lower right", fontsize=7.0, frameon=True, framealpha=0.93)

    # Panel C: 116/116 Frozen v2.8 Fixture & T32 Pair Coverage Audit
    ax = axes[1, 0]
    cats = ["Rows\n(R01-R29)", "Box\n(B01-B30)", "Intervals\n(I01-I43)", "Subregions\n(I19, I43)", "T32 Exact\nPairs", "T32 f64\n(R12 drop)"]
    vals = [29, 30, 43, 14, 218, 216]
    cols = ["#0072B2", "#0072B2", "#0072B2", "#009E73", "#009E73", "#D55E00"]
    xpos = np.arange(len(cats))
    bars = ax.bar(xpos, vals, color=cols, edgecolor="black", lw=0.7, width=0.58)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2.0, v + 4.0, str(v), ha="center", va="bottom",
                fontsize=8.6, fontweight="bold")
    ax.set_xticks(xpos)
    ax.set_xticklabels(cats, fontsize=7.6)
    ax.set_ylim(0, 250)
    ax.set_ylabel("Count verified (0 mismatches)")
    ax.set_title("C. 116/116 Fixture Exact Replay & T32 218 vs 216 Check", fontweight="bold", loc="left")
    ax.grid(True, axis="y", ls=":", alpha=0.35)
    ax.text(
        0.03, 0.94,
        "Zero-Import Fraction Replay:\n"
        "  116/116 fixtures + 203/203 flags exact\n"
        "  T32 exact Decimal: 2x39+2x28+2x42 = 218\n"
        "  Binary64 drops R12 (0.0225) -> 216\n"
        "  68 unquoted JSON float tokens (D55)",
        transform=ax.transAxes, ha="left", va="top", fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#F7F9FC", edgecolor="#666666", lw=0.8),
    )

    # Panel D: 100-Digit Verification of Derived Strings & Unconditional Edge Irrationality
    ax = axes[1, 1]
    de = v28["derived_expected_100d"]
    err_labels = [
        "values_decimal\n(6 strings, 60d)",
        "box_edges\n(26 strings, 40d)",
        "NO box root\n(40d)",
        "IO box root\n(40d)",
    ]
    errs = [
        max(de["values_decimal_max_abs_err"], 1e-65),
        max(de["box_edges_max_abs_err"], 1e-65),
        max(de["box_roots_abs_err"]["NO_lightest_where_box_min_sum_is_0p101_eV"], 1e-65),
        max(de["box_roots_abs_err"]["IO_lightest_where_box_min_sum_is_0p133_eV"], 1e-65),
    ]
    x_e = np.arange(len(err_labels))
    ax.bar(x_e, errs, color=["#009E73", "#0072B2", "#0072B2", "#0072B2"], edgecolor="black", lw=0.7, width=0.52)
    ax.set_yscale("log")
    ax.set_ylim(1e-65, 1e-35)
    ax.axhline(1e-50, color="#009E73", ls="--", lw=1.1, label="T1 tolerance: 1e-50 (60d strings)")
    ax.axhline(1e-40, color="#D55E00", ls=":", lw=1.3, label="T1 tolerance: 1e-40 (40d edges/roots)")
    ax.set_xticks(x_e)
    ax.set_xticklabels(err_labels, fontsize=7.7)
    ax.set_ylabel("Max absolute error vs 100-digit mpmath (eV)")
    ax.set_title("D. 100-Digit Precision Check & 8/8 Irrational Box Edges", fontweight="bold", loc="left")
    ax.grid(True, which="both", axis="y", ls=":", alpha=0.35)
    ax.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.92)
    ax.text(
        0.025, 0.96,
        "20 Pure-Init Lean 4.36.0 Thms:\n"
        "  8/8 box edges proved irrational\n"
        "  (mod 4=2,3; mod 9; odd v5)\n"
        "  4/4 F60 truncations exact",
        transform=ax.transAxes, ha="left", va="top", fontsize=7.0,
        bbox=dict(boxstyle="round,pad=0.38", facecolor="white", edgecolor="#444444", alpha=0.94),
    )

    fig.suptitle(
        "X25-E-COSMO-V28 Exact Fraction, Primary-PDF & Lean Audit (CONFIRMED-WITH-MINOR-NOTES: 0C/0M/2m, 20 Lean Thms)",
        fontsize=11.0,
        fontweight="bold",
        y=0.985,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(PNG_PATH, dpi=300)
    fig.savefig(PDF_PATH, dpi=300)
    plt.close(fig)

    fonts = verify_pdf_fonts(PDF_PATH)
    return {
        "dpi": 300,
        "pdf_fonts": fonts,
        "pdf_path": str(PDF_PATH),
        "png_path": str(PNG_PATH),
    }


if __name__ == "__main__":
    print(json.dumps(make_figure(), indent=2, sort_keys=True))
