"""Generate Arial-only 300-dpi PNG+PDF diagnostic figure for Wave 25 X-D1-Pilot audit."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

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
    p4 = results["probes"]["P4_kernel_refresh_and_24i_anchor"]
    p5 = results["probes"]["P5_lean4_formalization"]
    p1 = results["probes"]["P1_stats_and_verdict"]
    p2 = results["probes"]["P2_driver_guards_and_ledger"]
    p3 = results["probes"]["P3_d4c_sidecar_contract"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.2), dpi=300)
    fig.patch.set_facecolor("white")

    # ---- Panel (a): Cross-Family Kernel & Radial Scaling Parity (P4 VERIFIED_PASS)
    metrics = [
        "Action |dS|",
        "log|Pf| |dL|",
        "Force rel",
        "Phase |dw|",
        "HH vs LU",
        "Scale log|Pf|",
    ]
    n4_rows = p4["per_N"]["N4"]["config_rows"]
    n5_rows = p4["per_N"]["N5"]["config_rows"]
    n4_vals = [
        max(max(r["action_abs"] for r in n4_rows), 1e-16),
        max(max(r["logabs_abs"] for r in n4_rows), 1e-16),
        max(max(r["force_rel"] for r in n4_rows), 1e-16),
        max(max(r["phase_abs"] for r in n4_rows), 1e-16),
        max(max(r["hh_vs_lu_logabs_abs"] for r in n4_rows), 1e-16),
        max(p4["per_N"]["N4"]["radial_scaling_max_errors"]["logabs_abs"], 1e-16),
    ]
    n5_vals = [
        max(max(r["action_abs"] for r in n5_rows), 1e-16),
        max(max(r["logabs_abs"] for r in n5_rows), 1e-16),
        max(max(r["force_rel"] for r in n5_rows), 1e-16),
        max(max(r["phase_abs"] for r in n5_rows), 1e-16),
        max(max(r["hh_vs_lu_logabs_abs"] for r in n5_rows), 1e-16),
        max(p4["per_N"]["N5"]["radial_scaling_max_errors"]["logabs_abs"], 1e-16),
    ]

    x = np.arange(len(metrics))
    w = 0.36
    ax1.bar(x - w / 2, n4_vals, width=w, color="#2B6CB0", edgecolor="#1A365D", linewidth=0.7, label="SU(4) (d=15, dim=240)")
    ax1.bar(x + w / 2, n5_vals, width=w, color="#2F855A", edgecolor="#1C4532", linewidth=0.7, label="SU(5) (d=24, dim=384)")
    ax1.axhline(1e-12, color="#C53030", linestyle="--", linewidth=1.3, label="Audit pass bar (1e-12)")
    ax1.axhline(2e-9, color="#718096", linestyle=":", linewidth=1.1, label="Pilot preflight bar (2e-9)")
    ax1.set_yscale("log")
    ax1.set_ylim(1e-16, 1e-7)
    ax1.set_xticks(x)
    ax1.set_xticklabels(metrics, rotation=20, ha="right", fontsize=9)
    ax1.set_ylabel("Max Absolute / Relative Discrepancy", fontsize=10, fontweight="bold")
    ax1.set_title("(a) P4 Kernel & Radial Parity: Octonion-Clifford vs 24I (PASS)", fontsize=10.5, fontweight="bold", pad=10)
    ax1.grid(axis="y", which="major", linestyle="-", alpha=0.22, color="#888888")
    ax1.set_axisbelow(True)
    ax1.legend(loc="upper left", fontsize=8.2, frameon=True, facecolor="white", edgecolor="#CCCCCC")
    ax1.text(
        0.98,
        0.95,
        "24I N=4 anchor: bit-exact (0.0)\nWard target: 18d = 432 (N=5)",
        transform=ax1.transAxes,
        ha="right",
        va="top",
        fontsize=8.3,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#F0FFF4", "edgecolor": "#2F855A", "linewidth": 0.8},
    )

    # ---- Panel (b): Probe Scorecard & Live-Reproduced Pre-Launch Defects
    probe_labels = [
        "P1: Stats & Verdict\n(pilot_stats + analyse)",
        "P2: Driver, Guards\n& Ledger (run_pilot)",
        "P3: D4c Sidecar\nContract (sidecar+export)",
        "P4: Octonion Kernel,\nRefresh & 24I Anchor",
        f"P5: Lean 4.36.0\n({p5['theorem_count']} thms, {p5['mutations_killed']}/{p5['mutations_total']} mut)",
    ]
    probe_keys = [
        "P1_stats_and_verdict",
        "P2_driver_guards_and_ledger",
        "P3_d4c_sidecar_contract",
        "P4_kernel_refresh_and_24i_anchor",
        "P5_lean4_formalization",
    ]
    crit_counts = []
    maj_counts = []
    min_counts = []
    for k in probe_keys:
        flist = results["probes"][k]["findings"]
        crit_counts.append(sum(1 for f in flist if f["severity"] == "CRITICAL"))
        maj_counts.append(sum(1 for f in flist if f["severity"] == "MAJOR"))
        min_counts.append(sum(1 for f in flist if f["severity"] == "MINOR"))

    y = np.arange(len(probe_labels))
    h = 0.56
    ax2.barh(y, crit_counts, height=h, color="#C53030", edgecolor="#742A2A", linewidth=0.7, label="CRITICAL (3)")
    ax2.barh(y, maj_counts, left=crit_counts, height=h, color="#DD6B20", edgecolor="#7B341E", linewidth=0.7, label="MAJOR (7)")
    left_min = [c + m for c, m in zip(crit_counts, maj_counts)]
    ax2.barh(y, min_counts, left=left_min, height=h, color="#D69E2E", edgecolor="#744210", linewidth=0.7, label="MINOR (2)")

    annotations = [
        "NaN->QUALIFIES; inf JSON crash\n8 vs 9 blks; snr_double=None dropped",
        "+240s dbl-count; 1.5GB->180MB guard\nmid-chunk cap race; load1 bypass",
        "|D|=4e-16->|C|=3.1e30; D=0 crash\nC: -3/8->0 drop; N=4 hardcode",
        "VERIFIED_PASS (<= 6.32e-14)",
        "VERIFIED_PASS (0 warn, 0 sorry)",
    ]
    for idx, (tot, note) in enumerate(zip([c + m + n for c, m, n in zip(crit_counts, maj_counts, min_counts)], annotations)):
        color = "#2F855A" if tot == 0 else "#1A202C"
        weight = "bold" if tot == 0 else "normal"
        ax2.text(tot + 0.16, idx, note, va="center", ha="left", fontsize=7.9, color=color, fontweight=weight, linespacing=1.22)

    ax2.set_yticks(y)
    ax2.set_yticklabels(probe_labels, fontsize=8.8)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 9.6)
    ax2.set_xticks([0, 1, 2, 3, 4])
    ax2.set_xlabel("Live-Reproduced Pre-Launch Defects (count)", fontsize=10, fontweight="bold")
    ax2.set_title("(b) Pre-Launch Audit Verdict: HOLD_PRELAUNCH_FIXES_REQUIRED", fontsize=10.5, fontweight="bold", pad=10)
    ax2.grid(axis="x", linestyle="-", alpha=0.22, color="#888888")
    ax2.set_axisbelow(True)
    ax2.legend(loc="lower right", fontsize=8.2, frameon=True, facecolor="white", edgecolor="#CCCCCC")

    fig.suptitle(
        "Wave 25 X-D1-Pilot Cross-Family Pre-Launch Audit (@swift-quartz 5fc8892, $0 remote spend)",
        fontsize=12,
        fontweight="bold",
        y=0.98,
    )
    plt.tight_layout(rect=[0, 0.01, 1, 0.94])

    png_path = FIG_DIR / "xd1_pilot_prelaunch_audit.png"
    pdf_path = FIG_DIR / "xd1_pilot_prelaunch_audit.pdf"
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
    meta = build_figure(results)
    print(json.dumps(meta, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
