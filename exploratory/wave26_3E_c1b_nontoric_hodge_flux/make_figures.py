"""Publication-grade Arial-only 300-dpi figure generator and pdffonts verifier for Wave 26 Track W26-3E."""
from __future__ import annotations

from fractions import Fraction as Fr
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from verdict import strict_load_json_file

FIG_DIR = LANE_DIR / "figures"
PDF_PATH = FIG_DIR / "w26_3E_hodge_flux_summary.pdf"
PNG_PATH = FIG_DIR / "w26_3E_hodge_flux_summary.png"
GATE_PATH = LANE_DIR / "design_gate.json"
RESULTS_PATH = LANE_DIR / "results.json"

# Okabe-Ito colorblind-safe palette
C_BLUE = "#0072B2"
C_VERM = "#D55E00"
C_TEAL = "#009E73"
C_AMBER = "#E69F00"
C_PURPLE = "#CC79A7"
C_SLATE = "#4D4D4D"
C_SKY = "#56B4E9"


def _fval(s: str) -> float:
    return float(Fr(s))


def verify_pdffonts_arial_only(pdf_path: Path, gate: dict[str, Any]) -> dict[str, Any]:
    pdffonts_bin = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
    if not Path(pdffonts_bin).exists():
        raise FileNotFoundError(f"pdffonts binary not found at {pdffonts_bin}")
    proc = subprocess.run([pdffonts_bin, str(pdf_path)], capture_output=True, text=True, check=True)
    lines = proc.stdout.splitlines()
    fonts_found: list[str] = []
    for line in lines[2:]:
        parts = line.split()
        if parts:
            fonts_found.append(parts[0])
    forbidden_subs = gate["figure_requirements"]["forbidden_font_substrings"]
    forbidden_found: list[str] = []
    for line in lines[2:]:
        for sub in forbidden_subs:
            if sub.lower() in line.lower():
                forbidden_found.append(f"{sub} in {line.strip()}")
    non_arial = [f for f in fonts_found if "arial" not in f.lower()]
    if non_arial:
        forbidden_found.extend([f"non-Arial font: {f}" for f in non_arial])
    arial_only_ok = len(fonts_found) > 0 and len(forbidden_found) == 0
    return {
        "pdf_path": "figures/w26_3E_hodge_flux_summary.pdf",
        "png_path": "figures/w26_3E_hodge_flux_summary.png",
        "dpi": 300,
        "fonts_found": fonts_found,
        "arial_only_pdffonts_verified": arial_only_ok,
        "forbidden_fonts_found": forbidden_found,
    }


def generate_summary_figure(doc: dict[str, Any], gate: dict[str, Any]) -> dict[str, Any]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    # Strictly enforce Arial TrueType embedding; avoid matplotlib mathtext (which loads DejaVu/CM)
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.unicode_minus": False,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "axes.labelsize": 10.5,
            "axes.titlesize": 11.2,
            "legend.fontsize": 8.6,
        }
    )

    bases = doc["bases"]
    short_ids = [b["short_id"] for b in bases]
    caps = [_fval(b["chi_Y4"]) / 12.0 for b in bases]
    alg_vals = [_fval(b["G4_alg_squared"]) for b in bases]

    # Extract best k=0, k=5 (SU5_avg), and k=1 (BHV_DT) per base from results
    k0_best: list[float] = []
    k5_best: list[float] = []
    bhv1_best: list[float] = []
    b7_cfgs: list[tuple[str, float, str]] = []

    for b in bases:
        sid = b["short_id"]
        if sid in ("B0", "B5", "B6"):
            h3 = b["configurations_audited"][-1]
            k0_best.append(_fval(h3["regimes"]["SU5_avg"]["k=0"]["babai_upper_G4_sq"]))
            k5_best.append(_fval(h3["regimes"]["SU5_avg"]["k=5"]["babai_upper_G4_sq"]))
            bhv1_best.append(_fval(h3["regimes"]["BHV_DT"]["k=1"]["babai_upper_G4_sq"]))
        else:
            fac1 = b["configurations_audited"][1]
            k0_best.append(_fval(fac1["regimes"]["SU5_avg"]["k=0"]["min_G4_sq_within_tadpole"]))
            k5_best.append(_fval(fac1["regimes"]["SU5_avg"]["k=5"]["exact_min_G4_sq_above_cap"]))
            bhv1_best.append(_fval(fac1["regimes"]["BHV_DT"]["k=1"]["babai_upper_G4_sq"]))

            # Collect B7 breakdown for panel (b) sorted cleanly in ascending G4^2
            b7_cfgs = [
                ("Algebraic continuous (k=0)", _fval(b["G4_alg_squared"]), C_SKY),
                ("Continuous BHV DT-split (k=1)", _fval(fac1["regimes"]["BHV_DT"]["k=1"]["continuous_min_G4_sq"]), C_SKY),
                ("Fac1 H1+H2 geom. k=0 (N_D3=+17)", _fval(fac1["regimes"]["SU5_avg"]["k=0"]["min_G4_sq_within_tadpole"]), C_TEAL),
                ("Fac3 H1+H2 geom. k=0 (N_D3=-11)", _fval(b["configurations_audited"][3]["regimes"]["SU5_avg"]["k=0"]["exact_min_G4_sq_above_cap"]), C_BLUE),
                ("Fac1 H1+H2 geom. k=5 (N_D3=-13, exotics)", _fval(fac1["regimes"]["SU5_avg"]["k=5"]["exact_min_G4_sq_above_cap"]), C_VERM),
                ("Fac4 H1+H2 geom. k=0 (N_D3=-15)", _fval(b["configurations_audited"][4]["regimes"]["SU5_avg"]["k=0"]["exact_min_G4_sq_above_cap"]), C_BLUE),
                ("Fac1 H1+H5 geom. k=0 (N_D3=-31)", _fval(b["configurations_audited"][6]["regimes"]["SU5_avg"]["k=0"]["exact_min_G4_sq_above_cap"]), C_BLUE),
                ("Fac1 H1+H3a geom. k=0 (N_D3=-69)", _fval(b["configurations_audited"][5]["regimes"]["SU5_avg"]["k=0"]["babai_upper_G4_sq"]), C_BLUE),
                ("Fac1 H1+H2 BHV DT k=1 (0 sols<=182)", _fval(fac1["regimes"]["BHV_DT"]["k=1"]["babai_upper_G4_sq"]), C_AMBER),
            ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.6), gridspec_kw={"width_ratios": [1.05, 1.15]})
    fig.patch.set_facecolor("white")

    # ---- Panel (a): Cross-base log-scale G4^2 comparison ----
    x = np.arange(len(short_ids))
    w = 0.19
    ax1.bar(x - 1.5 * w, alg_vals, width=w, color=C_SKY, edgecolor="#222222", linewidth=0.6, label="C1b algebraic G4_alg^2 (rational)")
    ax1.bar(
        x - 0.5 * w,
        k0_best,
        width=w,
        color=[C_BLUE, C_BLUE, C_BLUE, C_TEAL],
        edgecolor="#222222",
        linewidth=0.6,
        label="Geometric k=0 (unbroken SU(5); B7 N_D3=+17)",
    )
    ax1.bar(x + 0.5 * w, k5_best, width=w, color=C_VERM, edgecolor="#222222", linewidth=0.6, label="Geometric k=5 (G4.A(C1)=0; +/-2 triplet exotics)")
    ax1.bar(x + 1.5 * w, bhv1_best, width=w, color=C_AMBER, edgecolor="#222222", linewidth=0.6, label="Geometric BHV DT-split k=1 (0 CVP sols<=cap)")

    # Tadpole cap step markers per base with crisp white pill labels
    for i, cap in enumerate(caps):
        ax1.plot([i - 0.42, i + 0.42], [cap, cap], color="#111111", linewidth=2.2, linestyle="--", zorder=6)
        ax1.text(
            i,
            cap * 1.18 if i == 3 else cap * 0.72,
            f"cap={cap:.1f}",
            ha="center",
            va="bottom" if i == 3 else "top",
            fontsize=7.9,
            fontweight="bold",
            color="#111111",
            bbox={"boxstyle": "round,pad=0.14", "facecolor": "white", "edgecolor": "#CCCCCC", "linewidth": 0.5, "alpha": 0.92},
            zorder=7,
        )
    ax1.plot([], [], color="#111111", linewidth=2.2, linestyle="--", label="D3 tadpole cap chi(Y4)/12 (N_D3 = 0)")

    # Annotate B7 k=0 realization cleanly in open white space
    ax1.annotate(
        "B7 k=0 PASS\nG4^2 = 148\n(N_D3 = +17)",
        xy=(3 - 0.5 * w, 148),
        xytext=(2.32, 16),
        ha="center",
        fontsize=8.2,
        fontweight="bold",
        color=C_TEAL,
        bbox={"boxstyle": "round,pad=0.28", "facecolor": "#F2FBF7", "edgecolor": C_TEAL, "linewidth": 0.9},
        arrowprops={"arrowstyle": "->", "color": C_TEAL, "lw": 1.3, "connectionstyle": "arc3,rad=-0.15"},
        zorder=8,
    )

    ax1.set_yscale("log")
    ax1.set_ylim(1.2, 220000)
    ax1.set_xticks(x)
    ax1.set_xticklabels(
        [
            "B0 (dP2)\nchi/24=549/4",
            "B5 (dP3)\nchi/24=473/4",
            "B6 (dP4)\nchi/24=397/4",
            "B7 (dP4 Opt.B)\nchi/24=91",
        ]
    )
    ax1.set_ylabel("Flux Norm G4^2 (log scale)")
    ax1.set_title("(a) Exact Tadpole Cap vs Geometric (2,2) CVP Bounds", fontweight="bold", pad=10)
    ax1.grid(axis="y", linestyle=":", alpha=0.45, color="#888888")
    ax1.set_axisbelow(True)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#CCCCCC", fontsize=8.1)

    # ---- Panel (b): B7 configuration anatomy ----
    labels_b = [t[0] for t in b7_cfgs]
    vals_b = [t[1] for t in b7_cfgs]
    cols_b = [t[2] for t in b7_cfgs]
    y_pos = np.arange(len(labels_b))

    ax2.barh(y_pos, vals_b, height=0.64, color=cols_b, edgecolor="#222222", linewidth=0.6)
    ax2.axvline(182.0, color="#111111", linewidth=2.0, linestyle="--", zorder=5)
    ax2.text(
        192.0,
        0.15,
        "B7 tadpole cap\nchi(Y4)/12 = 182\n(N_D3 = 0)",
        fontsize=8.3,
        fontweight="bold",
        color="#111111",
        va="top",
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": "#DDDDDD", "alpha": 0.92},
    )

    for yi, v in enumerate(vals_b):
        if yi == 2:
            # Place 148 inside the right end of the teal bar so it never touches x=182
            ax2.text(v - 8.0, yi, "148", va="center", ha="right", fontsize=8.8, fontweight="bold", color="white")
        else:
            ax2.text(v + 7.5, yi, f"{v:.1f}" if v < 20 else f"{int(round(v))}", va="center", ha="left", fontsize=8.6, color="#111111")

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels_b, fontsize=8.6)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 610)
    ax2.set_xlabel("Exact Flux Norm G4^2 on B7 (Flat Option B)")
    ax2.set_title("(b) B7 Smooth Irreducible BCV Cycle Families & Mod-5 Wall", fontweight="bold", pad=10)
    ax2.grid(axis="x", linestyle=":", alpha=0.45, color="#888888")
    ax2.set_axisbelow(True)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Callout box for universal Theta mod-5 theorem
    ax2.text(
        0.98,
        0.24,
        "Universal H^4(Y4, Z) Mod-5 Theorem:\n"
        "5*(G4.A(C1)) + 2*k == 0 (mod 5)\n"
        "-> G4.A(C1)=0 forces 5|k unconditionally\n"
        "-> BHV k=1 injects A(C1)_perp^2 = 7.02",
        transform=ax2.transAxes,
        ha="right",
        va="bottom",
        fontsize=8.1,
        color="#222222",
        bbox={"boxstyle": "round,pad=0.38", "facecolor": "#FFF8EE", "edgecolor": C_VERM, "linewidth": 0.9},
    )

    fig.suptitle(
        "Wave 26 Track W26-3E: Explicit Geometric (2,2) Hodge Realization on Smooth Non-Toric Z_2 Fourfolds (Verdict: SCOPED_OBSTRUCTION)",
        fontsize=11.4,
        fontweight="bold",
        y=0.985,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.945])

    fig.savefig(PDF_PATH, dpi=300)
    fig.savefig(PNG_PATH, dpi=300)
    plt.close(fig)

    return verify_pdffonts_arial_only(PDF_PATH, gate)


if __name__ == "__main__":
    gate = strict_load_json_file(GATE_PATH)
    if not RESULTS_PATH.exists():
        import audit_hodge_flux as aud

        doc = aud.run_full_audit()
    else:
        doc = strict_load_json_file(RESULTS_PATH)
    fver = generate_summary_figure(doc, gate)
    print("Figure verification:", fver)
    assert fver["arial_only_pdffonts_verified"] is True, f"Arial-only check failed: {fver}"
