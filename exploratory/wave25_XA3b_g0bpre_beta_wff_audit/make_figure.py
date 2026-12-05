"""Publication-quality 300-dpi Arial-only 2-panel audit figure for X-A3b-G0bPre."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

from verdict import load_json_strict

HERE = Path(__file__).resolve().parent
RESULTS_PATH = HERE / "results.json"
PDF_PATH = HERE / "figure_a3b_g0bpre_audit.pdf"
PNG_PATH = HERE / "figure_a3b_g0bpre_audit.png"


def build_figure(results: dict[str, Any] | None = None) -> tuple[Path, Path]:
    if results is None:
        results = load_json_strict(RESULTS_PATH)

    p2 = results["probes"]["P2"]
    p3 = results["probes"]["P3"]
    p4 = results["probes"]["P4"]

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "mathtext.default": "regular",
        }
    )

    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(13.6, 5.6),
        gridspec_kw={"width_ratios": [1.18, 1.0], "wspace": 0.28},
    )

    # ------------------------------------------------------------------
    # Panel A: Audit Precision Floor vs Preregistered Gate & Live Mutations
    # ------------------------------------------------------------------
    floor_eps = 1e-16

    def _clamp(v: float) -> float:
        return max(floor_eps, float(v))

    items = [
        ("P2: Serialized match (P1/P2)", _clamp(max(p2["max_diff_serialized_P1"], p2["max_diff_serialized_P2"])), "pass", None),
        ("P2: Cubic/quartic (A3, A4)", _clamp(max(p2["max_cubic_A3_rel"], p2["max_quartic_A4_rel"])), "pass", None),
        ("P2: All-32 closed forms", _clamp(p2["max_closed_form_rel_err"]), "pass", None),
        ("P2: CEMZ s^3 cancellation", _clamp(p2["cemz_s3_cancellation_max_rel_err"]), "pass", None),
        ("P3: Photon U(1) Ward (42x)", _clamp(max(p3["ward_u1_max_rel"].values())), "exact0", "exact 0"),
        ("P3: Graviton TT Ward (42x)", _clamp(max(p3["ward_diff_tt_max_rel"].values())), "pass", None),
        ("P3: Graviton gen Ward (42x)", _clamp(max(p3["ward_diff_gen_max_rel"].values())), "pass", None),
        ("P3: Wider xi & S_EH sweep", _clamp(max(max(p3["xi_sweep_max_rel"].values()), max(p3["s_eh_flip_max_rel"].values()))), "pass", None),
        ("P3: (-,+,+,+) vs (+,-,-,-)", _clamp(p3["mostly_plus_vs_mostly_minus_parity"]["L_plus_vs_L_minus_rel_diff"]), "exact0", "exact 0"),
        ("P4: W -> R_low EOM inv.", _clamp(p4["mutation_W_to_Rlow_max_rel_diff"]), "pass", None),
        ("Mut: No-HHH 6th-ch A1", _clamp(p4["mutation_no_hhh"]["flip_m1m3_6th"]["amp_rel_err_beta1"]), "mut", None),
        ("Mut: Wrong +beta sign", _clamp(p4["mutation_wrong_beta_sign"]["ghgh_flip_wrong_sign_rel_err"]), "mut", None),
        ("Mut: No-contact diff Ward", _clamp(p4["mutation_no_contact"]["elastic_m1"]["diff_ward_broken_beta1"]), "mut", None),
    ]

    labels = [x[0] for x in items]
    vals = [x[1] for x in items]
    kinds = [x[2] for x in items]
    notes = [x[3] for x in items]
    y = np.arange(len(items))

    colors = {
        "pass": "#1f6aa5",
        "exact0": "#1b8a5a",
        "mut": "#c0392b",
    }
    bar_colors = [colors[k] for k in kinds]

    ax1.barh(y, vals, height=0.64, color=bar_colors, edgecolor="#222222", linewidth=0.55, zorder=3)
    ax1.set_xscale("log")
    ax1.set_xlim(4e-17, 2e4)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.6)
    ax1.invert_yaxis()
    ax1.axvline(1e-12, color="#222222", linestyle="--", linewidth=1.1, zorder=4)
    ax1.text(2.2e-12, 0.35, "Gate tol\n1e-12", fontsize=8.0, color="#222222", va="top", ha="left", zorder=5)
    ax1.grid(axis="x", which="major", linestyle=":", alpha=0.45, zorder=0)
    ax1.set_xlabel("Relative residual or mutation break (log scale)", fontsize=9.2, fontweight="bold")
    ax1.set_title("A. O(beta^0,1,2) Precision, Ward Identities & Live Mutations", fontsize=10.2, fontweight="bold", pad=10)

    for yi, v, k, nt in zip(y, vals, kinds, notes):
        txt = nt if nt else f"{v:.2e}"
        ax1.text(
            v * 1.55,
            yi,
            txt,
            va="center",
            ha="left",
            fontsize=7.6,
            color="#111111",
            fontweight="bold" if k == "mut" else "normal",
            zorder=6,
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.6, "alpha": 0.88},
        )

    leg_handles = [
        mpatches.Patch(facecolor="#1f6aa5", edgecolor="#222222", label="PASS (< 1e-12)"),
        mpatches.Patch(facecolor="#1b8a5a", edgecolor="#222222", label="PASS (exact 0)"),
        mpatches.Patch(facecolor="#c0392b", edgecolor="#222222", label="Live mutation killed"),
    ]
    ax1.legend(
        handles=leg_handles,
        loc="upper right",
        fontsize=7.8,
        frameon=True,
        facecolor="white",
        edgecolor="#cccccc",
    )

    # ------------------------------------------------------------------
    # Panel B: 4x4 Jacob-Wick Matrix {-3, -1, +1, +3}^2 (gh -> gh)
    # ------------------------------------------------------------------
    jw_vals = [-3, -1, 1, 3]
    jw_lbls = ["-3\n(-1,+2)", "-1\n(+1,+2)", "+1\n(-1,-2)", "+3\n(+1,-2)"]

    # Category grid:
    # 0 = zero at all orders (beta^0,1,2)
    # 1 = elastic A0 + A2
    # 2 = flip -1<->+1 (A1 + A2)
    # 3 = 6th channel -1<->-3, +1<->+3 (pure A1, omitted in amendment_01)
    cat = np.zeros((4, 4), dtype=int)
    text_grid = [["" for _ in range(4)] for _ in range(4)]

    for r_i, lo in enumerate(jw_vals):
        for c_i, li in enumerate(jw_vals):
            if li == lo:
                cat[r_i, c_i] = 1
                if abs(li) == 1:
                    text_grid[r_i][c_i] = "A0, A2\ns^2/(-t)\nA2/A0=-4tu"
                else:
                    text_grid[r_i][c_i] = "A0, A2\nu^2/(-t)\nA2/A0=-4ts"
            elif {li, lo} == {-1, 1}:
                cat[r_i, c_i] = 2
                text_grid[r_i][c_i] = "A1, A2\n|A1|=2t^2\n2(s^2+u^2)/t"
            elif (li, lo) in {(-1, -3), (-3, -1), (1, 3), (3, 1)}:
                cat[r_i, c_i] = 3
                text_grid[r_i][c_i] = "A1 ONLY\n|A1|=2s(-u)\n6th ch (M1)"
            else:
                cat[r_i, c_i] = 0
                text_grid[r_i][c_i] = "0\n(A0=A1=A2=0)"

    cell_colors = {
        0: "#eef1f4",
        1: "#cfe5f7",
        2: "#d8f0dc",
        3: "#fde2b8",
    }

    ax2.set_xlim(-0.5, 3.5)
    ax2.set_ylim(3.5, -0.5)
    for r_i in range(4):
        for c_i in range(4):
            kind = int(cat[r_i, c_i])
            rect = mpatches.Rectangle(
                (c_i - 0.5, r_i - 0.5),
                1.0,
                1.0,
                facecolor=cell_colors[kind],
                edgecolor="#444444",
                linewidth=0.9,
                zorder=2,
            )
            ax2.add_patch(rect)
            if kind == 3:
                hl = mpatches.Rectangle(
                    (c_i - 0.46, r_i - 0.46),
                    0.92,
                    0.92,
                    facecolor="none",
                    edgecolor="#c0392b",
                    linestyle="--",
                    linewidth=1.8,
                    zorder=4,
                )
                ax2.add_patch(hl)
            ax2.text(
                c_i,
                r_i,
                text_grid[r_i][c_i],
                ha="center",
                va="center",
                fontsize=7.5,
                fontweight="bold" if kind in (1, 2, 3) else "normal",
                color="#7a1c14" if kind == 3 else "#111111",
                zorder=5,
            )

    ax2.set_xticks(range(4))
    ax2.set_xticklabels(jw_lbls, fontsize=8.4)
    ax2.set_yticks(range(4))
    ax2.set_yticklabels(jw_lbls, fontsize=8.4)
    ax2.set_xlabel("Incoming Jacob-Wick lambda_in (h_gamma, h_h)", fontsize=9.0, fontweight="bold")
    ax2.set_ylabel("Outgoing Jacob-Wick lambda_out (h_gamma, h_h)", fontsize=9.0, fontweight="bold")
    ax2.set_title("B. 4x4 gamma h -> gamma h Orbits & Omitted 6th Channel", fontsize=10.2, fontweight="bold", pad=10)

    b_handles = [
        mpatches.Patch(facecolor="#cfe5f7", edgecolor="#444444", label="Elastic (A0, A2)"),
        mpatches.Patch(facecolor="#d8f0dc", edgecolor="#444444", label="Flip -1<->+1 (A1, A2)"),
        mpatches.Patch(facecolor="#fde2b8", edgecolor="#c0392b", linestyle="--", linewidth=1.3, label="6th ch: A1 only (M1 at 0e8f906f; closed afa9730)"),
        mpatches.Patch(facecolor="#eef1f4", edgecolor="#444444", label="Vanishes (A0=A1=A2=0)"),
    ]
    ax2.legend(
        handles=b_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.17),
        ncol=2,
        fontsize=7.3,
        frameon=True,
        facecolor="white",
        edgecolor="#cccccc",
    )

    fig.suptitle(
        "X-A3b-G0bPre Cross-Family Audit (photon 0e8f906f / 29bda6c1) -- AUDIT_AMENDED_MAJOR (0C/1M[closed afa9730]/4m/6P/2O)",
        fontsize=10.6,
        fontweight="bold",
        y=0.98,
    )
    fig.subplots_adjust(left=0.20, right=0.98, top=0.87, bottom=0.23, wspace=0.32)

    fig.savefig(PDF_PATH, format="pdf", dpi=300)
    fig.savefig(PNG_PATH, format="png", dpi=300)
    plt.close(fig)
    return PDF_PATH, PNG_PATH


if __name__ == "__main__":
    pdf, png = build_figure()
    print(f"FIGURE_DONE: {pdf.name} ({pdf.stat().st_size} B), {png.name} ({png.stat().st_size} B)")
