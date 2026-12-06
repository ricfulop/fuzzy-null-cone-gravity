"""Generate 300-dpi Arial-only audit figure for Wave 25 X25-C3."""

from __future__ import annotations

from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"


def make_figures() -> tuple[Path, Path]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams["font.family"] = "Arial"
    plt.rcParams["font.sans-serif"] = ["Arial"]
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42
    plt.rcParams["axes.unicode_minus"] = False

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7), dpi=300)

    # Panel A: Operator screen matrix across Z3 (1,0,1,2), Z4 (1,1,2,2), Z4 (2,2,0,0), MSSM B3
    models = [
        "SU(5) x Z3\n(1,0,1,2)",
        "SU(5) x Z4\n(1,1,2,2)",
        "SU(5) x Z4\n(2,2,0,0) [=Z2]",
        "MSSM B3\n(0,2,1,2,2,1,2)",
    ]
    ops = [
        "Yukawas + mu",
        "Dim-4 UDD\nforbid",
        "Dim-4 QLd/LLe\nforbid",
        "Dim-4 LHu\nforbid",
        "Dim-5 QQQL\nforbid",
        "Majorana\n(LHu)^2",
        "Dirac nu\nLHu N",
        "Anom-free\n(+3 RHN)",
    ]
    # 1 = PASS/ALLOWED (green), 0 = FORBIDDEN/NOT-MET (amber/red as labeled)
    mat = np.array(
        [
            [1, 1, 1, 1, 0, 0, 1, 1],  # Z3 (1,0,1,2)
            [1, 1, 1, 1, 0, 0, 1, 1],  # Z4 (1,1,2,2)
            [1, 1, 1, 1, 0, 1, 1, 1],  # Z4 (2,2,0,0)
            [1, 1, 0, 0, 1, 1, 1, 1],  # MSSM B3
        ],
        dtype=float,
    )
    labels = [
        ["YES", "FORB", "FORB", "FORB", "allow", "forb", "YES", "YES"],
        ["YES", "FORB", "FORB", "FORB", "allow", "forb", "YES", "YES"],
        ["YES", "FORB", "FORB", "FORB", "allow", "YES", "YES", "YES"],
        ["YES", "FORB", "allow", "allow", "FORB", "YES", "YES", "YES"],
    ]

    cmap = matplotlib.colors.ListedColormap(["#f5b7b1", "#abebc6"])
    ax1.imshow(mat, cmap=cmap, aspect="auto", vmin=0, vmax=1)
    for i in range(len(models)):
        for j in range(len(ops)):
            ax1.text(
                j,
                i,
                labels[i][j],
                ha="center",
                va="center",
                fontsize=8.2,
                fontweight="bold",
                color="#1c2833",
            )
    ax1.set_xticks(range(len(ops)))
    ax1.set_xticklabels(ops, fontsize=7.6, rotation=24, ha="right", fontweight="bold")
    ax1.set_yticks(range(len(models)))
    ax1.set_yticklabels(models, fontsize=8.4, fontweight="bold")
    ax1.set_title("A. Exact Z3 vs Z4 operator & anomaly audit", fontsize=10.8, fontweight="bold")
    ax1.set_xticks(np.arange(-0.5, len(ops), 1), minor=True)
    ax1.set_yticks(np.arange(-0.5, len(models), 1), minor=True)
    ax1.grid(which="minor", color="#ffffff", lw=2.0)
    ax1.tick_params(which="minor", bottom=False, left=False)

    # Panel B: Kimura 1608.07219 V5 non-toric CY4 topological tadpole budget chi(Y4)/24
    cats = ["P3 x V5: O(2,1)^2\n(Z4, Sec. 2.5)", "P2 x V5: O(3,2)\n(Z3, Sec. 2.4)"]
    chi_24 = [32, 57]
    colors = ["#2980b9", "#27ae60"]
    bars = ax2.bar(cats, chi_24, color=colors, width=0.52, edgecolor="#1c2833", lw=1.2)
    for bar, chi_val, c2sq in zip(bars, [768, 1368], [736, 936]):
        h = bar.get_height()
        ax2.text(
            bar.get_x() + bar.get_width() / 2.0,
            h + 1.8,
            f"chi/24 = {int(h)}\n(chi = {chi_val}, Todd4 = 2)",
            ha="center",
            va="bottom",
            fontsize=8.8,
            fontweight="bold",
            color="#1c2833",
        )
    ax2.set_ylim(0, 72)
    ax2.set_ylabel("Smooth CY4 D3 tadpole budget chi(Y4) / 24", fontsize=9.8, fontweight="bold")
    ax2.set_title("B. Kimura 1608.07219 non-toric V5 CY4 budgets", fontsize=10.8, fontweight="bold")
    ax2.grid(axis="y", alpha=0.3)
    ax2.tick_params(axis="x", labelsize=9.2)

    fig.tight_layout()
    png_path = FIG_DIR / "z3_z4_operator_and_tadpole_audit.png"
    pdf_path = FIG_DIR / "z3_z4_operator_and_tadpole_audit.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


if __name__ == "__main__":
    p, q = make_figures()
    print(f"Wrote {p} and {q}")
