"""Generate Arial-only 300-dpi PNG+PDF diagnostic figure for Wave 25 X-E-QCD audit."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from run_audit import mp_solve_qcd_row_50digit

AUDIT_DIR = Path(__file__).resolve().parent
FIG_DIR = AUDIT_DIR / "figures"
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "xtick.color": "#222222",
        "ytick.color": "#222222",
        "text.color": "#111111",
    }
)


def verify_arial_only(pdf_path: Path) -> list[str]:
    if not PDF_FONTS_BIN.exists():
        raise FileNotFoundError(f"pdffonts not found at {PDF_FONTS_BIN}")
    proc = subprocess.run(
        [str(PDF_FONTS_BIN), str(pdf_path)], capture_output=True, text=True, check=True
    )
    fonts: list[str] = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if parts:
            font_name = parts[0]
            fonts.append(font_name)
            base = font_name.split("+")[-1]
            if "Arial" not in base:
                raise RuntimeError(f"Non-Arial font embedded in {pdf_path.name}: {font_name}")
    if not fonts:
        raise RuntimeError(f"No embedded fonts detected in {pdf_path.name}")
    return fonts


def build_figure(results: dict) -> dict:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    q3 = results["probes"]["Q3_50digit_misalignment_and_harmonic_variance"]
    q5 = results["probes"]["Q5_lean4_formalization"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=300)
    fig.patch.set_facecolor("white")

    # ---- Panel (a): 60-Digit QCD Axion CDI Ceilings H_iso(f_a) across f_I/f_a
    fa_grid = np.logspace(10, 17, 71)
    base_h = np.array([mp_solve_qcd_row_50digit(float(fa), 1.0)["H_iso_GeV"] for fa in fa_grid])

    styles = [
        (0.01, "#718096", ":", "f_I / f_a = 0.01"),
        (0.1, "#3182CE", "--", "f_I / f_a = 0.1"),
        (1.0, "#2F855A", "-", "f_I / f_a = 1.0 (standard)"),
        (10.0, "#DD6B20", "-.", "f_I / f_a = 10.0"),
    ]
    for xi, col, ls, lbl in styles:
        ax1.plot(fa_grid, base_h * xi, color=col, linestyle=ls, linewidth=1.8, label=lbl)

    # Mark Petretti et al. Sec. 5.1 benchmarks at f_I = f_a
    bmarks = q3["sec51_benchmarks"]
    bm_pts = [
        (1e10, bmarks["fa_1e10_xi1"]["H_iso_GeV"], "Hilltop 1e10\n(pi-th=4.59e-6)"),
        (1e12, bmarks["fa_1e12_xi1"]["H_iso_GeV"], "Ref 1e12\n(1.94e7 GeV)"),
        (1e17, bmarks["fa_1e17_xi1"]["H_iso_GeV"], "1e17\n(2.73e9 GeV)"),
    ]
    for fx, hy, _ in bm_pts:
        ax1.scatter([fx], [hy], color="#C53030", s=34, zorder=5, edgecolor="white", linewidth=0.6)

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(1e10, 1e17)
    ax1.set_ylim(1e-1, 1e12)
    ax1.set_xlabel("Axion Decay Constant f_a [GeV]", fontsize=10, fontweight="bold")
    ax1.set_ylabel("Conditional CDI Ceiling H_iso [GeV]", fontsize=10, fontweight="bold")
    ax1.set_title("(a) 60-Digit Independent Replay: 564-Row QCD Axion CDI Corridor", fontsize=10.2, fontweight="bold", pad=10)
    ax1.grid(True, which="major", linestyle="-", alpha=0.22, color="#888888")
    ax1.set_axisbelow(True)
    ax1.legend(loc="lower right", fontsize=8.3, frameon=True, facecolor="white", edgecolor="#CCCCCC")
    ax1.text(
        0.03,
        0.96,
        "Hilltop (f_a=1e10): pi - theta_i = 4.59e-6\n"
        "float64 r_iso error = 1.03e-9 (Q3-F0)\n"
        "f_a=1e12 ref diff <= 2.97e-15\n"
        "Harmonic vs linear on ceiling <= 1.98e-11",
        transform=ax1.transAxes,
        ha="left",
        va="top",
        fontsize=8.0,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#FFFBEB", "edgecolor": "#D69E2E", "linewidth": 0.8},
    )

    # ---- Panel (b): Pinned 0b6a2d4 vs Live Tip b5df557 Defect Scorecard
    probe_labels = [
        "Q1: PDF & Rev-2\nProvenance",
        "Q2: Verdict D13/D14\nContract",
        "Q3: 60-Digit 564-Row\n& Hilltop Solver",
        "Q4: Headroom Guards\n& Handoff Tamper",
        f"Q5: Lean 4.36.0\n({q5['theorem_count']} thms, {q5['mutations_killed']}/{q5['mutations_total']} mut)",
    ]
    probe_keys = [
        "Q1_primary_source_and_provenance",
        "Q2_verdict_and_boundary_contract",
        "Q3_50digit_misalignment_and_harmonic_variance",
        "Q4_headroom_guards_and_handoff_integrity",
        "Q5_lean4_formalization",
    ]

    closed_counts = []
    live_crit = []
    live_maj = []
    live_min = []
    for k in probe_keys:
        flist = results["probes"][k]["findings"]
        closed_counts.append(sum(1 for f in flist if not f.get("live_in_b5df557", True)))
        live_crit.append(sum(1 for f in flist if f.get("live_in_b5df557", True) and f["severity"] == "CRITICAL"))
        live_maj.append(sum(1 for f in flist if f.get("live_in_b5df557", True) and f["severity"] == "MAJOR"))
        live_min.append(sum(1 for f in flist if f.get("live_in_b5df557", True) and f["severity"] == "MINOR"))

    y = np.arange(len(probe_labels))
    h = 0.56
    ax2.barh(y, live_crit, height=h, color="#C53030", edgecolor="#742A2A", linewidth=0.7, label="LIVE in b5df557: CRITICAL (1)")
    left1 = list(live_crit)
    ax2.barh(y, live_maj, left=left1, height=h, color="#DD6B20", edgecolor="#7B341E", linewidth=0.7, label="LIVE in b5df557: MAJOR (1)")
    left2 = [a + b for a, b in zip(left1, live_maj)]
    ax2.barh(y, live_min, left=left2, height=h, color="#D69E2E", edgecolor="#744210", linewidth=0.7, label="LIVE in b5df557: MINOR (2)")
    left3 = [a + b for a, b in zip(left2, live_min)]
    ax2.barh(y, closed_counts, left=left3, height=h, color="#A0AEC0", edgecolor="#4A5568", linewidth=0.7, hatch="//", label="CLOSED in b5df557 (3)")

    notes = [
        "LIVE CRIT: reproduce.py:355 rev-1 hash\nCLOSED: dup-key JSON & raw json.load",
        "CLOSED: D13 1e-12 & D14 n_II=1.0\nLIVE MIN: D decoupled from f_a",
        "LIVE MAJ: hilltop r_iso 1.03e-9\nLIVE MIN: hardcoded 7/3 exponent",
        "VERIFIED_PASS (headroom + tamper)",
        "VERIFIED_PASS (0 warn, 0 sorry)",
    ]
    totals = [a + b for a, b in zip(left3, closed_counts)]
    for idx, (tot, note) in enumerate(zip(totals, notes)):
        color = "#2F855A" if tot == 0 else "#1A202C"
        weight = "bold" if tot == 0 else "normal"
        ax2.text(tot + 0.14, idx, note, va="center", ha="left", fontsize=7.8, color=color, fontweight=weight, linespacing=1.22)

    ax2.set_yticks(y)
    ax2.set_yticklabels(probe_labels, fontsize=8.7)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 7.6)
    ax2.set_xticks([0, 1, 2, 3])
    ax2.set_xlabel("Verified Findings: Live in b5df557 vs Closed from 0b6a2d4", fontsize=9.8, fontweight="bold")
    ax2.set_title("(b) Pre-Sweep Audit Verdict: HOLD_PRESWEEP_FIXES_REQUIRED", fontsize=10.2, fontweight="bold", pad=10)
    ax2.grid(axis="x", linestyle="-", alpha=0.22, color="#888888")
    ax2.set_axisbelow(True)
    ax2.legend(loc="lower right", fontsize=7.9, frameon=True, facecolor="white", edgecolor="#CCCCCC")

    fig.suptitle(
        "Wave 25 X-E-QCD Cross-Family Pre-Sweep Audit (@swift-prism 0b6a2d4 & b5df557, $0 spend)",
        fontsize=12,
        fontweight="bold",
        y=0.98,
    )
    plt.tight_layout(rect=[0, 0.01, 1, 0.94])

    png_path = FIG_DIR / "xe_qcd_prelaunch_audit.png"
    pdf_path = FIG_DIR / "xe_qcd_prelaunch_audit.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, dpi=300)
    plt.close(fig)

    fonts = verify_arial_only(pdf_path)
    return {
        "png": str(png_path.relative_to(AUDIT_DIR)),
        "pdf": str(pdf_path.relative_to(AUDIT_DIR)),
        "dpi": 300,
        "pdf_fonts_verified": fonts,
        "arial_only": True,
    }


def main() -> None:
    results = json.loads((AUDIT_DIR / "results.json").read_text(encoding="utf-8"))
    print(json.dumps(build_figure(results), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
