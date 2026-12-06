"""Generate 300-dpi Arial-only audit figure for X-A3b-G0cG1 (PNG + PDF)."""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"


def make_figure() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=300)
    fig.patch.set_facecolor("white")

    # ------------------------------------------------------------------ Panel (a): G0c 16-sector dimensions
    labels = [
        "(-1,-1,-2,-2)\nAll-minus",
        "(+1,+1,+2,+2)\nAll-plus",
        "(-1,-1,+2,+2)\nSplit (-/+)",
        "(+1,+1,-2,-2)\nSplit (+/-)",
        "4 Elastic MHV\n(h gamma -> h gamma)",
        "4 Single-flip h\n(+-1,+-1,+-2,-+2)",
        "4 Single-flip gamma\n(+-1,-+1,+-2,+-2)",
    ]
    y_pos = np.arange(len(labels))
    raw_mono = np.array([6, 6, 1, 1, 0, 0, 0])
    unsym_dim = np.array([3, 3, 1, 1, 0, 0, 0])
    bose_dim = np.array([2, 2, 1, 1, 0, 0, 0])

    h = 0.25
    ax1.barh(y_pos - h, raw_mono, height=h, color="#C7D3E3", edgecolor="#4A607A", linewidth=0.7, label="Raw multigraph monomials")
    ax1.barh(y_pos, unsym_dim, height=h, color="#6B9AC4", edgecolor="#2C4F6E", linewidth=0.7, label="Mod Schouten (unsymmetrized)")
    ax1.barh(y_pos + h, bose_dim, height=h, color="#1D4E89", edgecolor="#0F2D52", linewidth=0.7, label="Bose-symmetric global dim")

    for idx in range(len(labels)):
        if raw_mono[idx] > 0:
            ax1.text(raw_mono[idx] + 0.12, y_pos[idx] - h, f"{raw_mono[idx]}", va="center", fontsize=8.5, color="#333333")
            ax1.text(unsym_dim[idx] + 0.12, y_pos[idx], f"{unsym_dim[idx]}", va="center", fontsize=8.5, color="#2C4F6E")
            ax1.text(bose_dim[idx] + 0.12, y_pos[idx] + h, f"{bose_dim[idx]}", va="center", fontsize=8.5, fontweight="bold", color="#0F2D52")
        else:
            ax1.text(0.14, y_pos[idx], "0 (Hakimi-Havel forbidden)", va="center", fontsize=8.3, color="#9E2A2B", fontweight="bold")

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels, fontsize=8.5)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 7.6)
    ax1.set_xlabel("Exact global dimension at mass dim 8 (spinor deg 12)", fontsize=9.5, fontweight="bold")
    ax1.set_title("(a) G0c Global 16-Sector Dim-8 Contact Basis", fontsize=10.5, fontweight="bold", pad=10)
    ax1.grid(axis="x", linestyle="--", alpha=0.35, color="#888888")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=8.0)

    box_a = (
        "Global Symbolic + Lean 4.36.0 Cert:\n"
        "Upper bound = 2+2+1+1 = 6 (0 sampling)\n"
        "9x6 covariant R^2 F^2 rank = 6\n"
        "det(M_6x6) = -i/2; 0/1152 mismatches\n"
        "Elastic dim-8 contacts = 0 identically"
    )
    ax1.text(
        0.98, 0.04, box_a,
        transform=ax1.transAxes, ha="right", va="bottom", fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#F0F5FA", edgecolor="#1D4E89", linewidth=0.9),
    )

    # ------------------------------------------------------------------ Panel (b): G1 K_a = s + a cut-weight window
    a_grid = np.linspace(-1.25, 1.05, 400)
    t_over_m2 = -0.30
    w_s = 1.0 + a_grid                    # (M^2 + a) / M^2 at threshold X = 0
    w_u = 1.0 + t_over_m2 - a_grid        # (M^2 + t - a) / M^2 at threshold X = 0

    ax2.axvspan(-1.0, 1.0 + t_over_m2, color="#D8F3DC", alpha=0.55, label="Positive window: -1 < a/M^2 < 1 + t/M^2")
    ax2.axhline(0.0, color="#444444", linewidth=0.9, linestyle="-")
    ax2.axvline(0.0, color="#777777", linewidth=0.8, linestyle=":")
    ax2.plot(a_grid, w_s, color="#1D4E89", linewidth=2.0, label="s-cut threshold weight: (M^2 + a) / M^2")
    ax2.plot(a_grid, w_u, color="#C85A17", linewidth=2.0, linestyle="--", label="u-cut threshold weight: (M^2 + t - a) / M^2")

    ax2.scatter([-1.0, 1.0 + t_over_m2], [0.0, 0.0], color="#1B4332", s=34, zorder=5)
    ax2.scatter([0.0], [1.0 + t_over_m2], color="#777777", s=24, zorder=5)
    ax2.annotate("a = 0 (4 a beta^2 = 0)", xy=(0.0, 0.0), xytext=(-0.72, -0.24),
                 fontsize=7.9, color="#444444", arrowprops=dict(arrowstyle="->", color="#666666", lw=0.85))

    ax2.set_xlim(-1.25, 1.05)
    ax2.set_ylim(-1.12, 2.45)
    ax2.set_xlabel("Mixing parameter a / M^2  (shown at t / M^2 = -0.30)", fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("Threshold cut weight / M^2  (at s' = u' = M^2)", fontsize=9.5, fontweight="bold")
    ax2.set_title("(b) G1 K_a = s + a Positivity Window & 6-Class Audit", fontsize=10.5, fontweight="bold", pad=10)
    ax2.grid(True, linestyle="--", alpha=0.35, color="#888888")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=7.8)

    box_b = (
        "G1 Zero-Import Audit (c7a81a8a):\n"
        "7/7 symbolic crossing; 6/6 P*Pbar = |P_JW|^2\n"
        "6/6 Wigner d^J poly verified through J <= 20\n"
        "G1-m1: flip(-1,+1) |P|/ha = s*t^2 (1/t^2 pole)\n"
        "Lean 4.36.0: 24 pure-Init thms, 8/8 mut killed"
    )
    ax2.text(
        0.50, 0.03, box_b,
        transform=ax2.transAxes, ha="center", va="bottom", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.42", facecolor="#F4FAF5", edgecolor="#2D6A4F", linewidth=0.9),
    )

    fig.suptitle(
        "X-A3b-G0cG1 Cross-Family Audit (@photon c7a81a8a): Global Dim-8 Contact Basis & 6-Class Dispersive Structure",
        fontsize=11.5, fontweight="bold", y=0.985,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "xa3b_g0c_g1_audit.png"
    pdf_path = FIG_DIR / "xa3b_g0c_g1_audit.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, dpi=300)
    plt.close(fig)
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    make_figure()
