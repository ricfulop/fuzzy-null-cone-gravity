#!/usr/bin/env python3
"""Generate 300-dpi Arial-only 4-panel verification figure for X25-A3B-G0B-POLES."""
from __future__ import annotations

import hashlib
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
RESULTS_PATH = HERE / "results" / "audit_results.json"
FIG_DIR = HERE / "figures"
PNG_PATH = FIG_DIR / "fig1_a3b_g0b_poles_audit.png"
PDF_PATH = FIG_DIR / "fig1_a3b_g0b_poles_audit.pdf"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.default": "regular",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.unicode_minus": False,
    "axes.linewidth": 0.9,
    "font.size": 9.5,
})


def build_figure(results_path: pathlib.Path = RESULTS_PATH) -> dict[str, str]:
    res = json.loads(results_path.read_text(encoding="ascii"))
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8), dpi=300)
    fig.subplots_adjust(left=0.075, right=0.975, top=0.915, bottom=0.08, wspace=0.25, hspace=0.33)
    fig.suptitle(
        "X25-A3B-G0B-POLES: Cross-Family (Gemini -> Opus) Audit of A3b G0b Graviton & Photon Poles (e96ade31)",
        fontsize=12.0,
        fontweight="bold",
        y=0.968,
    )

    # ---------------- Panel A: N=8 vs N=4 Circle Aliasing (G0B-F02) ----------------
    ax = axes[0, 0]
    p3 = res["P3_regrade_and_r8_contour"]
    rr = np.array([float(x["rel_r"]) for x in p3["contour_graviton_b1_n8"]])
    e8 = np.array([float(x["measured_err"]) for x in p3["contour_graviton_b1_n8"]])
    e4 = np.array([float(x["measured_err"]) for x in p3["contour_graviton_b1_n4"]])
    ep = np.array([float(x["m4_min_err"]) for x in p3["contour_photon_n8_zero_aliasing"]])

    r_line = np.logspace(-5.1, -1.9, 100)
    rho_g = 3.0 / 11.0
    ax.loglog(r_line, (r_line / rho_g) ** 8, "-", color="#1f5aa6", lw=1.8, label="Exact N=8 law: (r / (3/11))^8")
    ax.loglog(rr, e8, "o", color="#1f5aa6", ms=6.5, zorder=5, label="Measured N=8 on M4(beta^1)")
    ax.loglog(r_line, (r_line / rho_g) ** 4, "--", color="#c95b1e", lw=1.5, label="N=4 slope: (r / (3/11))^4")
    ax.loglog(rr, e4, "s", color="#c95b1e", ms=5.5, zorder=5, label="Measured N=4 on M4(beta^1)")
    ax.loglog(rr, ep, "^-", color="#1b7f4b", lw=1.4, ms=5.5, label="Photon pole N=8 (zero aliasing, 60d)")

    ax.axhline(1e-20, color="#666666", ls=":", lw=1.0)
    ax.text(1.3e-5, 2.5e-20, "1e-20 gate", fontsize=8.0, color="#444444")
    ax.plot([1e-5], [2.002e-19], "D", color="#a31c24", ms=6.5, zorder=6)
    ax.annotate(
        "D64 dps=30\n(2.0e-19, precision)",
        xy=(1e-5, 2.002e-19),
        xytext=(2.2e-5, 3e-27),
        fontsize=8.0,
        color="#a31c24",
        arrowprops={"arrowstyle": "->", "color": "#a31c24", "lw": 0.9},
    )
    ax.set_xlim(7e-6, 1.8e-2)
    ax.set_ylim(1e-62, 1e-3)
    ax.set_xlabel("Relative circle radius r / |z*|")
    ax.set_ylabel("Relative residue error")
    ax.set_title("A. Exact N=8 O(r^8) Aliasing vs D75 r^4 Text (G0B-F02)", fontsize=10.2, fontweight="bold")
    ax.grid(True, which="major", alpha=0.25, lw=0.6)
    ax.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.92)

    # ---------------- Panel B: Pole Residuals Across All 4 Records ----------------
    ax = axes[0, 1]
    labels = ["D64 grav\ndps=30", "D73 grav\ndps=40", "pre_d77 ph\ndps=40", "D79 ph\ndps=40"]
    x = np.arange(len(labels))
    w = 0.25
    # Values (floor 1e-48 for exact-0 / <1e-25 display where appropriate)
    m_main = np.array([2.002e-19, 3.267e-28, 2.0, 3.2332e-34])       # |c-1| or |r0-1|
    m_mix = np.array([4.7143e-28, 8.9869e-37, 1.6629e-37, 1.6629e-37])  # beta0/beta2 or beta_lin
    m_prod = np.array([6.4118e-37, 2.2933e-46, 2.0, 3.6549e-34])      # |Im c| or |c2 - c_mm c_pp|

    def neg_log10(arr: np.ndarray) -> np.ndarray:
        return -np.log10(np.clip(arr, 1e-50, 1e2))

    # Plot -log10(residual) so higher bars = tighter precision (clean visual, zero clipping issues)
    b1 = ax.bar(x - w, neg_log10(m_main), width=w, color="#1f5aa6", label="|c-1| (grav) / |r0-1| (ph)")
    b2 = ax.bar(x, neg_log10(m_mix), width=w, color="#2a8c5c", label="max beta0/2 (grav) / beta_lin (ph)")
    b3 = ax.bar(x + w, neg_log10(m_prod), width=w, color="#c95b1e", label="|Im c| (grav) / |c2-c_mm c_pp| (ph)")

    ax.axhline(20.0, color="#a31c24", ls="--", lw=1.1, label="Pass threshold 1e-20 (20 digits)")
    ax.axhline(18.0, color="#666666", ls=":", lw=1.0, label="c2 threshold 1e-18 (18 digits)")
    ax.axhline(0.0, color="#222222", lw=0.8)

    for bars, raw_vals in ((b1, m_main), (b2, m_mix), (b3, m_prod)):
        for bar, val in zip(bars, raw_vals):
            h = bar.get_height()
            txt = "2.0" if val >= 1.0 else f"{val:.1e}".replace("e-0", "e-")
            y_pos = h + 1.0 if h >= 0 else 1.2
            ax.text(bar.get_x() + bar.get_width() / 2.0, y_pos, txt, ha="center", va="bottom", fontsize=6.6, rotation=90)

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_ylim(-2.5, 58.0)
    ax.set_ylabel("-log10(residual)  [digits of agreement]")
    ax.set_title("B. Exact-Fraction Regrade Across All 4 G0b Pole Records", fontsize=10.2, fontweight="bold")
    ax.grid(True, axis="y", alpha=0.25, lw=0.6)
    ax.legend(loc="upper left", fontsize=7.2, frameon=True, framealpha=0.92, ncol=1)

    # ---------------- Panel C: Complex c-Plane Sign-Blindness & G0B-F01 ----------------
    ax = axes[1, 0]
    th = np.linspace(0, 2 * np.pi, 360)
    ax.plot(np.cos(th), np.sin(th), "-", color="#888888", lw=1.2, label="Unit circle |c| = 1")
    ax.axhline(0, color="#cccccc", lw=0.8)
    ax.axvline(0, color="#cccccc", lw=0.8)

    pts = [
        (1.0, 0.0, "#1b7f4b", "o", "(+1, +1): D73/D79\nUnique signed PASS", (0.10, -0.52)),
        (-1.0, 0.0, "#c95b1e", "s", "(-1, -1): Passes ALL 4\nphoton flags (sign-blind)", (-1.85, 0.72)),
        (0.0, 1.0, "#a31c24", "D", "(+i, +i): Passes graviton\nc_ok (G0B-F01); fails conj", (0.28, 1.12)),
        (0.0, -1.0, "#555555", "x", "(-i, -i): Passes G0B-F01;\nfails conj & c2 = +1", (0.28, -1.26)),
    ]
    for px, py, col, mk, note, xy_txt in pts:
        ax.plot([px], [py], mk, color=col, ms=8.5, mew=1.8, zorder=6)
        ax.annotate(
            note,
            xy=(px, py),
            xytext=xy_txt,
            fontsize=7.6,
            color=col,
            fontweight="bold" if px > 0.5 else "normal",
            arrowprops={"arrowstyle": "->", "color": col, "lw": 0.9, "shrinkA": 2, "shrinkB": 5},
        )
    ax.set_xlim(-1.90, 1.90)
    ax.set_ylim(-1.48, 1.48)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Re(c)")
    ax.set_ylabel("Im(c)")
    ax.set_title("C. Sign-Blindness & G0B-F01 Phase Geometry (Lean Thms 15-16)", fontsize=10.2, fontweight="bold")
    ax.grid(True, alpha=0.2, lw=0.6)

    # ---------------- Panel D: Audit & Pure-Init Lean Scorecard ----------------
    ax = axes[1, 1]
    cats = [
        "Pinned Target SHA-256s",
        "Strict RFC-8259 JSONs",
        "Pure-Init Lean 4.36 Thms",
        "G0b Targeted Pytest",
        "strict_json Edge Probes",
        "Lean Live Mutations",
        "60d Kinematics Ensemble",
        "Target Live Mutations",
    ]
    vals = [
        res["P1_provenance_pins_and_suite"]["pinned_file_count"],
        res["P1_provenance_pins_and_suite"]["strict_json_count"],
        res["P5_lean_verification"]["theorem_count"],
        res["P1_provenance_pins_and_suite"]["isolated_g0b_pytest_passed"],
        len(res["P4_adversarial_and_strict_json"]["strict_json_probes"]),
        len(res["P5_lean_verification"]["mutations"]),
        res["P2_zero_import_60d_spinor_bcfw"]["kinematics_tested"],
        len(res["P4_adversarial_and_strict_json"]["target_mutations"]),
    ]
    tags = [
        "95/95 PASS",
        "27/27 PASS",
        "24/24 (0 Classical.choice)",
        f"{vals[3]}/{vals[3]} PASS (-W error)",
        "11/11 PASS",
        "7/7 KILLED",
        "6/6 (<1e-55 err)",
        "4/4 KILLED",
    ]
    colors = ["#1f5aa6", "#1f5aa6", "#1b7f4b", "#1f5aa6", "#2a8c5c", "#1b7f4b", "#2a8c5c", "#c95b1e"]
    y = np.arange(len(cats))
    ax.barh(y, vals, color=colors, height=0.62, alpha=0.88)
    for yi, v, tg in zip(y, vals, tags):
        ax.text(v + 1.8, yi, tg, va="center", ha="left", fontsize=8.0, fontweight="bold", color="#222222")
    ax.set_yticks(y)
    ax.set_yticklabels(cats, fontsize=8.3)
    ax.invert_yaxis()
    ax.set_xlim(0, 134)
    ax.set_xlabel("Verified count")
    ax.set_title("D. X25-A3B-G0B-POLES Verification & Lean Scorecard", fontsize=10.2, fontweight="bold")
    ax.grid(True, axis="x", alpha=0.25, lw=0.6)

    box_txt = (
        f"Verdict: {res['verdict']['verdict']}\n"
        f"Findings: 0 CRIT / 0 MAJ / 2 MIN (G0B-F01, G0B-F02)\n"
        f"Lean: 24 Pure-Init thms, 9 axiom-free, 0 Classical.choice\n"
        f"Mirror diff: rc=0 | Runs: 0 | Spend: $0"
    )
    ax.text(
        0.97, 0.05, box_txt, transform=ax.transAxes, ha="right", va="bottom", fontsize=7.4,
        bbox={"boxstyle": "round,pad=0.38", "facecolor": "#f7f9fc", "edgecolor": "#1f5aa6", "lw": 0.9},
    )

    fig.savefig(PNG_PATH, dpi=300)
    fig.savefig(PDF_PATH, dpi=300)
    plt.close(fig)

    return {
        "png_sha256": hashlib.sha256(PNG_PATH.read_bytes()).hexdigest(),
        "pdf_sha256": hashlib.sha256(PDF_PATH.read_bytes()).hexdigest(),
    }


if __name__ == "__main__":
    shas = build_figure()
    print("PNG sha256:", shas["png_sha256"])
    print("PDF sha256:", shas["pdf_sha256"])
