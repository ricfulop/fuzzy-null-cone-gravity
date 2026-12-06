"""Generate publication-grade 300-dpi Arial-only 2-panel audit figure for X-B6b."""

from __future__ import annotations

import hashlib
import math
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import dumps_json_strict, load_json_strict  # noqa: E402


def make_audit_figure(results_path: pathlib.Path | None = None) -> tuple[pathlib.Path, pathlib.Path]:
    res_path = results_path or (HERE / "audit_results.json")
    doc = load_json_strict(res_path)
    p3 = doc["probes"]["P3"]
    p5 = doc["probes"]["P5"]
    p6 = doc["probes"]["P6"]

    opp13 = p3["opp_sign_13_audit"]
    opp_5sh = [r for r in opp13 if r["lp_5shell_complete_at_S12"]]
    opp_s2_only = [r for r in opp13 if not r["lp_5shell_complete_at_S12"]]
    same_passes = p3["same_sign_missed_weak_coupling_passes"]
    w2 = next(x for x in same_passes if x["witness_index"] == 2)
    d2 = next(x for x in same_passes if x["witness_index"] == -1)

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "text.parse_math": False,
        }
    )

    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.4), dpi=300)
    fig.subplots_adjust(left=0.065, right=0.975, top=0.83, bottom=0.14, wspace=0.28)

    # ------------------------------------------------------------------
    # Panel (a): Coupling g_s vs Tadpole Charge Q_PFV (XB6B-M1 Recovery)
    # ------------------------------------------------------------------
    ax = axes[0]
    ax.scatter(
        [float(r["Q_PFV"]) for r in opp_5sh],
        [r["gs_80dps"] for r in opp_5sh],
        c="#1B6CA8",
        marker="o",
        s=52,
        edgecolors="white",
        linewidths=0.6,
        label="ks_h74_4_8372: 11 opp-sign (5-shell LP, Re(tau)=0)",
        zorder=4,
    )
    ax.scatter(
        [float(r["Q_PFV"]) for r in opp_s2_only],
        [r["gs_80dps"] for r in opp_s2_only],
        c="#E67E22",
        marker="D",
        s=54,
        edgecolors="white",
        linewidths=0.6,
        label="ks_h74_4_8372: w[12,13] (s2-only at S_max=12; S13 OK)",
        zorder=4,
    )
    # Newly recovered KS_74_4_28 same-sign racetracks (XB6B-M1)
    ax.scatter(
        [float(w2["Q_PFV"]), float(d2["Q_PFV"])],
        [w2["five_shell_80dps"]["gs"], d2["five_shell_80dps"]["gs"]],
        c="#C0392B",
        marker="*",
        s=155,
        edgecolors="#641E16",
        linewidths=0.7,
        label="XB6B-M1 recovered: KS_74_4_28 (same-sign, Re(tau)!=0)",
        zorder=6,
    )
    # Hollow rings for full Kahler-covariant D_tau W = 0 check
    ax.scatter(
        [float(w2["Q_PFV"]), float(d2["Q_PFV"])],
        [w2["five_shell_80dps"]["covariant_DW"]["gs"], d2["five_shell_80dps"]["covariant_DW"]["gs"]],
        facecolors="none",
        edgecolors="#922B21",
        marker="o",
        s=95,
        linewidths=1.2,
        label="Full covariant D_tau W = 0 check (still <= 0.25)",
        zorder=5,
    )

    ax.axhline(0.25, color="#117A65", linestyle="--", linewidth=1.2, label="Weak-coupling cap g_s = 0.25")
    ax.axvline(36.5, color="#D35400", linestyle=":", linewidth=1.3, label="Case I SU(7)xSO(3) cap L_net = 36.5")
    ax.axvline(40.0, color="#7F8C8D", linestyle="-.", linewidth=1.0, label="Total tadpole cap L_true = 40")

    ax.annotate(
        "KS_74_4_28 w[2]\nQ=19, Re(tau)=10\ng_s=0.1195 (DW=0: 0.1228)\nCase I margin +17.5",
        xy=(float(w2["Q_PFV"]), w2["five_shell_80dps"]["gs"]),
        xytext=(21.5, 0.088),
        fontsize=7.6,
        fontweight="bold",
        color="#922B21",
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#FDEDEC", "edgecolor": "#C0392B", "lw": 0.8},
        arrowprops={"arrowstyle": "->", "color": "#C0392B", "lw": 1.0},
        zorder=7,
    )
    ax.annotate(
        "#1297 all-even #2x2\nQ=38 (<=40, >36.5)\nRe(tau)=5, g_s=0.2389",
        xy=(float(d2["Q_PFV"]), d2["five_shell_80dps"]["gs"]),
        xytext=(24.8, 0.264),
        fontsize=7.5,
        color="#922B21",
        bbox={"boxstyle": "round,pad=0.28", "facecolor": "#FDEDEC", "edgecolor": "#C0392B", "lw": 0.7},
        arrowprops={"arrowstyle": "->", "color": "#C0392B", "lw": 0.9},
        zorder=7,
    )
    ax.annotate(
        "w[8,9] Q=11, g_s=0.1670",
        xy=(11.0, 0.16698),
        xytext=(7.8, 0.197),
        fontsize=7.5,
        color="#154360",
        arrowprops={"arrowstyle": "->", "color": "#1B6CA8", "lw": 0.8},
        zorder=7,
    )

    ax.set_xlabel("PFV Tadpole Charge Q_PFV (L_true = 40)", fontsize=10)
    ax.set_ylabel("80-Digit Multi-Shell Li_2 String Coupling g_s", fontsize=10)
    ax.set_title("(a) Exact Coupling vs Tadpole: XB6B-M1 Nonzero-Axion Recovery", fontsize=10.5, fontweight="bold")
    ax.set_xlim(7.0, 41.5)
    ax.set_ylim(0.075, 0.345)
    ax.grid(alpha=0.25, linewidth=0.6)
    ax.legend(fontsize=6.9, loc="upper left", framealpha=0.94)

    # ------------------------------------------------------------------
    # Panel (b): |W_0|_DKM vs g_s + Independent Audit & Custody Summary
    # ------------------------------------------------------------------
    ax = axes[1]
    ax.fill_between([0.10, 0.25], 1e-24, 1e-2, color="#D5F5E3", alpha=0.35, zorder=1)
    ax.scatter(
        [r["gs_80dps"] for r in opp_5sh],
        [r["w0_dkm_80dps"] for r in opp_5sh],
        c="#1B6CA8",
        marker="o",
        s=55,
        edgecolors="white",
        linewidths=0.6,
        label="Verified opp-sign 5-shell LP (11, rel diff < 1e-15)",
        zorder=4,
    )
    ax.scatter(
        [r["gs_80dps"] for r in opp_s2_only],
        [r["w0_dkm_80dps"] for r in opp_s2_only],
        c="#E67E22",
        marker="D",
        s=55,
        edgecolors="white",
        linewidths=0.6,
        label="Verified opp-sign w[12,13] (S_max=13 5th shell OK)",
        zorder=4,
    )
    ax.scatter(
        [w2["five_shell_80dps"]["gs"], d2["five_shell_80dps"]["gs"]],
        [w2["five_shell_80dps"]["w0_dkm"], d2["five_shell_80dps"]["w0_dkm"]],
        c="#C0392B",
        marker="*",
        s=155,
        edgecolors="#641E16",
        linewidths=0.7,
        label="XB6B-M1 recovered KS_74_4_28 (w[2] & #2x2)",
        zorder=6,
    )
    # Covariant D_tau W = 0 comparison for all 13 + 2
    ax.scatter(
        [r["covariant_DW_gs"] for r in opp13]
        + [w2["five_shell_80dps"]["covariant_DW"]["gs"], d2["five_shell_80dps"]["covariant_DW"]["gs"]],
        [r["covariant_DW_w0_dkm"] for r in opp13]
        + [w2["five_shell_80dps"]["covariant_DW"]["w0_dkm"], d2["five_shell_80dps"]["covariant_DW"]["w0_dkm"]],
        facecolors="none",
        edgecolors="#566573",
        marker="o",
        s=42,
        linewidths=0.9,
        alpha=0.85,
        label="Full D_tau W = 0 shift (all 15 stay weak-coupled)",
        zorder=3,
    )

    ax.axvline(0.25, color="#117A65", linestyle="--", linewidth=1.2)
    ax.axhline(0.01, color="#555555", linestyle=":", linewidth=1.1, label="Small-|W0|_DKM cap = 1e-2")

    ax.annotate(
        "w[2] (Q=19)\ng_s=0.1195\n|W0|=3.21e-4",
        xy=(w2["five_shell_80dps"]["gs"], w2["five_shell_80dps"]["w0_dkm"]),
        xytext=(0.106, 1.5e-8),
        fontsize=7.5,
        fontweight="bold",
        color="#922B21",
        arrowprops={"arrowstyle": "->", "color": "#C0392B", "lw": 0.9},
        zorder=7,
    )
    ax.annotate(
        "#2x2 (Q=38, all-even)\ng_s=0.2389, |W0|=3.21e-4",
        xy=(d2["five_shell_80dps"]["gs"], d2["five_shell_80dps"]["w0_dkm"]),
        xytext=(0.186, 1.8e-6),
        fontsize=7.4,
        color="#922B21",
        arrowprops={"arrowstyle": "->", "color": "#C0392B", "lw": 0.9},
        zorder=7,
    )
    ax.annotate(
        "w[12,13] (S_max=13 OK)\ng_s=0.1698, |W0|=8.22e-21",
        xy=(0.16977, 8.224e-21),
        xytext=(0.104, 1.4e-22),
        fontsize=7.3,
        color="#A04000",
        arrowprops={"arrowstyle": "->", "color": "#E67E22", "lw": 0.9},
        zorder=7,
    )

    # Compact audit summary box placed cleanly in lower-right whitespace
    summary_text = (
        "X-B6b Verdict: AUDIT_AMENDED_MAJOR (0C/2M/4m/6P/2O)\n"
        "- P1-P3 GV: 4,349/4,349 exact (0 err); 13/13 opp-sign 0.0 diff\n"
        "- XB6B-M1: Re(tau)!=0 recovers KS_74_4_28 w[2] & #2x2\n"
        f"- XB6B-M2: {p5['handoff_unchecked_by_reproduce_count']}/{p5['handoff_total_leaves']} handoff leaves + 4 inputs unchecked (rc=0)\n"
        f"- P6 Lean 4.36.0: {p6['theorem_count']} Pure-Init thms, 0 Choice, {p6['mutations_failed']}/{p6['mutations_total']} muts"
    )
    ax.text(
        0.98,
        0.035,
        summary_text,
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.7,
        family="Arial",
        color="#1C2833",
        bbox={"boxstyle": "round,pad=0.38", "facecolor": "#F8F9F9", "edgecolor": "#5D6D7E", "lw": 0.85, "alpha": 0.96},
        zorder=8,
    )

    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(FuncFormatter(lambda val, _: f"1e{int(round(math.log10(val)))}" if val > 0 else ""))
    ax.yaxis.set_minor_formatter(FuncFormatter(lambda val, _: ""))
    ax.set_xlabel("80-Digit Multi-Shell Li_2 String Coupling g_s", fontsize=10)
    ax.set_ylabel("|W_0|_DKM = |W_0| / (2*pi)^2", fontsize=10)
    ax.set_title("(b) Superpotential Scale & Audit Summary (dW=0 vs DW=0)", fontsize=10.5, fontweight="bold")
    ax.set_xlim(0.10, 0.275)
    ax.set_ylim(1e-24, 5e-1)
    ax.grid(alpha=0.25, linewidth=0.6)
    ax.legend(fontsize=6.6, loc="center right", bbox_to_anchor=(0.985, 0.44), framealpha=0.95)

    fig.suptitle(
        "Wave 25 X-B6b Independent Audit of B6b (fcc57db5): Core GV Confirmed, Nonzero-Axion Racetracks & Custody Amended",
        fontsize=11.5,
        fontweight="bold",
        y=0.955,
    )

    png_path = HERE / "xb6b_audit_overview.png"
    pdf_path = HERE / "xb6b_audit_overview.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)

    # Pin figure SHA-256 into handoff.json if present
    ho_path = HERE / "handoff.json"
    if ho_path.is_file():
        ho = load_json_strict(ho_path)
        ho["pinned_artifacts_sha256"]["figure_png"] = hashlib.sha256(png_path.read_bytes()).hexdigest()
        ho["pinned_artifacts_sha256"]["figure_pdf"] = hashlib.sha256(pdf_path.read_bytes()).hexdigest()
        ho_path.write_text(dumps_json_strict(ho), encoding="utf-8")
    return png_path, pdf_path


if __name__ == "__main__":
    p_png, p_pdf = make_audit_figure()
    print(f"Wrote {p_png.name} and {p_pdf.name}")
