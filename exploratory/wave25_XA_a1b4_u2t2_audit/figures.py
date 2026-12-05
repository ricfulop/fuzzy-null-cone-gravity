"""Generate 300-dpi Arial-only PNG+PDF summary figure for Wave 25 X-A1b4-U2T2."""
from __future__ import annotations

import pathlib
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
FIG_DIR = AUDIT_DIR / "figures"

# Strict Arial-only font hygiene (zero mathtext '$' characters anywhere)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": 300,
    "text.usetex": False,
})


def _F_same(beta: np.ndarray) -> np.ndarray:
    L = np.log((1.0 + beta) / (1.0 - beta))
    return (1.0 - beta**2) * (1.0 + beta**2) * ((1.0 + beta**2) * L - 2.0 * beta) / 8.0


def _F_opp(beta: np.ndarray) -> np.ndarray:
    L = np.log((1.0 + beta) / (1.0 - beta))
    return (
        6.0 * beta**5 - 56.0 * beta**3 + 66.0 * beta
        - 3.0 * (1.0 - beta**2) * (11.0 - 2.0 * beta**2 - beta**4) * L
    ) / 24.0


def _F_avg(beta: np.ndarray) -> np.ndarray:
    return 0.5 * (_F_same(beta) + _F_opp(beta))


def build_figure() -> dict[str, object]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "xa_a1b4_u2t2_audit.png"
    pdf_path = FIG_DIR / "xa_a1b4_u2t2_audit.pdf"

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.1), dpi=300)
    fig.subplots_adjust(left=0.075, right=0.975, top=0.86, bottom=0.14, wspace=0.28)
    fig.suptitle(
        "Wave 25 X-A1b4-U2T2 Cross-Family Audit: A1b-4 Signed Ratios & U2-T2/T3 Exact Cross Sections",
        fontsize=12,
        fontweight="bold",
        y=0.96,
    )

    # ------------------------------------------------------------------
    # Panel A: Signed amplitude ratios (A1b-4) & Non-transverse Ward (U2-T2)
    # ------------------------------------------------------------------
    labels = [
        "g(s|t,u)\nO(1)",
        "g(s|t,u)\nO(beta^2)",
        "g(u|s,t)\nO(1)",
        "g(u|s,t)\nO(beta^2)",
        "h(s,t,u)\nO(beta)",
        "f(s,t,u)\nO(beta^2)",
    ]
    x = np.arange(len(labels))
    w = 0.25

    hmrv_mp = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
    mm_wald = [1.0, 1.0, 1.0, 1.0, -1.0, 1.0]
    riem_mp = [1.0, -174.0 / 1.0, 1.0, 1.0, 1.0, 1.2]
    # Better: show signed ratio for (1) HMRV mostly-plus Weyl (+1 all 6),
    # (2) mostly-minus exact V_min + Wald W (-1 flip in h!),
    # (3) 7cf6eea raw at phi=0 (-1 all 4 due to azimuthal pol(pi,pi) flip + double-sign cancel!)
    target_phi0 = [-1.0, -1.0, -1.0, -1.0, -1.0, -1.0]

    b1 = ax1.bar(x - w, hmrv_mp, width=w, color="#1b6ca8", edgecolor="#222222", linewidth=0.6,
                 label="HMRV (-,+,+,+) Weyl (exact +1)")
    b2 = ax1.bar(x, mm_wald, width=w, color="#d95f02", edgecolor="#222222", linewidth=0.6,
                 label="(+,-,-,-) exact V_min + Wald W (h flips -1)")
    b3 = ax1.bar(x + w, target_phi0, width=w, color="#7570b3", edgecolor="#222222", linewidth=0.6,
                 label="7cf6eea raw at phi=0 (double-sign + pol flip)")

    ax1.axhline(0.0, color="#222222", linewidth=0.9)
    ax1.axhline(1.0, color="#1b6ca8", linestyle="--", linewidth=0.8, alpha=0.65)
    ax1.axhline(-1.0, color="#888888", linestyle=":", linewidth=0.8, alpha=0.65)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8.5)
    ax1.set_ylim(-1.68, 1.65)
    ax1.set_ylabel("Exact Signed Ratio  M / M_HMRV(2.12)", fontsize=9.5, fontweight="bold")
    ax1.set_title("A. A1b-4 Dual-Signature Signed Ratios (Point A: s=100, t=-80, u=-20)",
                  fontsize=9.5, fontweight="bold", pad=8)
    ax1.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92)
    ax1.grid(axis="y", linestyle=":", alpha=0.35)

    # Annotate the h-flip cleanly under bar 4-5, well separated from the bottom-left U2-T2 box
    ax1.annotate(
        "Single sign flip\n(no V_min cancel)",
        xy=(4.0, -1.03),
        xytext=(4.38, -1.52),
        ha="center",
        fontsize=7.5,
        fontweight="bold",
        color="#b23a00",
        arrowprops={"arrowstyle": "->", "color": "#b23a00", "lw": 1.0},
    )
    ax1.text(
        0.02, 0.025,
        "U2-T2 (9aa3812) non-transverse Ward:\n"
        "  xi.k2 != 0 -> T = 738 (sym), 10450/9 (gen)\n"
        "  With sqrt(-g) trace -> T = 0 (TT diff = 0)",
        transform=ax1.transAxes,
        fontsize=7.2,
        va="bottom",
        ha="left",
        bbox={"boxstyle": "round,pad=0.30", "facecolor": "#fff7e6", "edgecolor": "#cc8400", "lw": 0.8},
    )

    # ------------------------------------------------------------------
    # Panel B: Exact h gamma -> f fbar cross section F(beta) = 32 pi sigma
    #          Threshold beta^3 / beta^5 vs refuted beta^1, and UV plateau
    # ------------------------------------------------------------------
    beta = np.geomspace(0.02, 0.9995, 500)
    f_same = _F_same(beta)
    f_opp = _F_opp(beta)
    f_avg = 0.5 * (f_same + f_opp)

    ax2.loglog(beta, f_same, color="#1b6ca8", linewidth=2.0, label="F_same (h+ g+): (1/3) beta^3 -> 0")
    ax2.loglog(beta, f_opp, color="#d95f02", linewidth=2.0, label="F_opp (h- g+): (8/15) beta^5 -> 2/3")
    ax2.loglog(beta, f_avg, color="#1b9e77", linewidth=1.8, linestyle="--", label="F_avg (unpol): (1/6) beta^3 -> 1/3")

    # Reference threshold power laws
    b_ref = np.geomspace(0.02, 0.30, 80)
    ax2.loglog(b_ref, (1.0 / 3.0) * b_ref**3, color="#1b6ca8", linestyle=":", linewidth=1.1, alpha=0.8)
    ax2.loglog(b_ref, (8.0 / 15.0) * b_ref**5, color="#d95f02", linestyle=":", linewidth=1.1, alpha=0.8)
    ax2.loglog(b_ref, 0.12 * b_ref**1, color="#cc0000", linestyle="-.", linewidth=1.4,
               label="Refuted U2-T3 gate slope: ~ beta^1")

    # UV constant plateaus
    ax2.axhline(2.0 / 3.0, color="#d95f02", linestyle=":", linewidth=0.9, alpha=0.6)
    ax2.axhline(1.0 / 3.0, color="#1b9e77", linestyle=":", linewidth=0.9, alpha=0.6)
    ax2.text(0.57, 1.35, "UV: F_opp -> 2/3, F_avg -> 1/3\n(ZERO leading log(s/m^2))",
             fontsize=7.6, color="#333333", fontweight="bold", ha="center", va="bottom")

    # Mark the 3 exact 45-digit quadrature audit points
    b_pts = np.array([0.2, 0.8, 0.99])
    ax2.scatter(b_pts, _F_avg(b_pts), color="#1b9e77", edgecolor="#111111", s=26, zorder=5)

    ax2.set_xlim(0.02, 1.08)
    ax2.set_ylim(1e-9, 9.5)
    ax2.set_xlabel("Fermion CM velocity  beta = sqrt(1 - 4 m^2 / s)", fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("F(beta) = 32 pi sigma(h gamma -> f fbar)  [kappa=e=Q=1]", fontsize=9.2, fontweight="bold")
    ax2.set_title("B. Exact h gamma -> f fbar Cross Section & Pre-Run U2-T3 Refutation",
                  fontsize=9.5, fontweight="bold", pad=8)
    ax2.legend(loc="lower right", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.94)
    ax2.grid(True, which="both", linestyle=":", alpha=0.35)

    ax2.text(
        0.03, 0.96,
        "Exact factorization: |M_hg|^2 = (kappa^2/8) p_T^2 |M_QED|^2\n"
        "Dispersive moments [alpha Q^2 / (pi M_P^2 m^{2n-2})]:\n"
        "  I_2 = (1/45, 7/180, 11/360)   [same : opp = 4 : 7]\n"
        "  I_3 = (13/6300, 13/6300)      [opp - same = 0 exact]",
        transform=ax2.transAxes,
        fontsize=7.2,
        va="top",
        ha="left",
        bbox={"boxstyle": "round,pad=0.30", "facecolor": "#eef6fc", "edgecolor": "#1b6ca8", "lw": 0.8},
    )

    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, dpi=300, metadata={"CreationDate": None})
    plt.close(fig)

    # Verify Arial-only PDF fonts via pdffonts
    pdffonts_out = subprocess.check_output(["pdffonts", str(pdf_path)], text=True)
    font_names: list[str] = []
    for line in pdffonts_out.splitlines()[2:]:
        parts = line.split()
        if parts:
            font_names.append(parts[0])
    # Strip subset prefix like ABCDEF+ArialMT -> ArialMT
    base_fonts = [fn.split("+", 1)[-1] for fn in font_names]
    allowed = {"ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT"}
    arial_only = bool(base_fonts) and all(bf in allowed for bf in base_fonts)

    return {
        "png_path": str(png_path.relative_to(AUDIT_DIR)),
        "pdf_path": str(pdf_path.relative_to(AUDIT_DIR)),
        "pdf_fonts_base": sorted(set(base_fonts)),
        "arial_only_verified": arial_only,
    }


if __name__ == "__main__":
    import json
    print(json.dumps(build_figure(), indent=2, sort_keys=True))
