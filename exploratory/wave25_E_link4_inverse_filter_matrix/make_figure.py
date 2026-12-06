"""Generate 300-dpi Arial-only publication figure for Wave 25 E-Matrix."""

from __future__ import annotations

import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as patches  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

TRACK_DIR = pathlib.Path(__file__).resolve().parent
if str(TRACK_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_DIR))

import classifier as clf  # noqa: E402

OUT_PNG = TRACK_DIR / "figures" / "link4_inverse_filter_matrix.png"
OUT_PDF = TRACK_DIR / "figures" / "link4_inverse_filter_matrix.pdf"
RESULTS_JSON = TRACK_DIR / "results" / "survival_matrix.json"

STATUS_SHORT = {
    "COMPATIBLE": "PASS",
    "EXCLUDED": "EXCL",
    "UNRESOLVED": "UNRES",
    "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW": "OPEN-WIN",
    "OPEN": "OPEN",
    "TEMPLATE_CHECK_REQUIRED": "TMPL-REQ",
}

STATUS_COLOR = {
    "COMPATIBLE": "#009E73",
    "EXCLUDED": "#D55E00",
    "UNRESOLVED": "#E69F00",
    "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW": "#0072B2",
    "OPEN": "#56B4E9",
    "TEMPLATE_CHECK_REQUIRED": "#CFCFCF",
}

CLASS_LABELS = {
    "Route_b_KS_B1_B2_B5": "Route b KS\n(B1/B2/B5)",
    "C1_Ftheory_Z2_Bisection": "C1 F-theory\n(Z2 over P4)",
    "C2b_NonDiag_Fibered_IIB": "C2b Fibered IIB\n(Poly 249)",
    "C3_Kimura_V5_Z3_Z4": "C3 F-theory V5\n(Z3 / Z4)",
    "C2a_KT_Z6_Asymmetric_Orbifold": "C2a Het. Z6\n(KT F1)",
}

CORR_LABELS = [
    "E1a\np->e+pi0",
    "E1b\np->K+nu",
    "r + Axion\nCDI",
    "BHSR\nf_a / m_a",
    "Thermal\ndN_eff",
    "DESI DR2\nSum m_nu",
    "Gravity\n2D Box",
    "Gate 5\nAgg.",
]


def _configure_arial() -> None:
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial"]
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42
    plt.rcParams["mathtext.fontset"] = "custom"
    plt.rcParams["mathtext.rm"] = "Arial"
    plt.rcParams["mathtext.it"] = "Arial:italic"
    plt.rcParams["mathtext.bf"] = "Arial:bold"
    plt.rcParams["axes.linewidth"] = 1.0


def build_figures() -> None:
    _configure_arial()
    data = clf.load_strict_json(str(RESULTS_JSON))
    matrix_rows = data["link3_model_class_matrix"]
    bhsr_bands = data["backward_day0_corridors_50d"]["e3_unquenched_bhsr_tau_kill_bands"]
    corridors_50d = data["backward_day0_corridors_50d"]["tensor_cdi_neutrino_ceilings"]

    fig = plt.figure(figsize=(14.2, 7.2), dpi=300)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.38, 1.0], height_ratios=[1.05, 1.0], wspace=0.28, hspace=0.42)
    ax_a = fig.add_subplot(gs[:, 0])
    ax_b1 = fig.add_subplot(gs[0, 1])
    ax_b2 = fig.add_subplot(gs[1, 1])

    # Panel A: 5 x 8 fail-closed Link 3 x Link 4 survival matrix
    n_rows = len(matrix_rows)
    n_cols = len(clf.CORRIDOR_IDS) + 1
    ax_a.set_xlim(0, n_cols)
    ax_a.set_ylim(0, n_rows)
    ax_a.invert_yaxis()

    for r_idx, row in enumerate(matrix_rows):
        statuses = [row["physical_corridors"][cid]["status"] for cid in clf.CORRIDOR_IDS]
        statuses.append("OPEN")
        agg_label = "G5 OPEN"
        for c_idx, st in enumerate(statuses):
            color = STATUS_COLOR.get(st, "#E69F00")
            if c_idx == n_cols - 1:
                color = "#E69F00"
            rect = patches.Rectangle(
                (c_idx + 0.04, r_idx + 0.08),
                0.92,
                0.84,
                facecolor=color,
                edgecolor="#222222",
                linewidth=0.8,
                alpha=0.88,
            )
            ax_a.add_patch(rect)
            txt = agg_label if c_idx == n_cols - 1 else STATUS_SHORT[st]
            if row["class_id"] == "C2b_NonDiag_Fibered_IIB" and c_idx == 3:
                txt = "OPEN\n(2e23 eV*)"
            elif row["class_id"] == "C2b_NonDiag_Fibered_IIB" and c_idx == 2:
                txt = "UNRES\n(UV FAIL)"
            elif row["class_id"] in ("C1_Ftheory_Z2_Bisection", "C3_Kimura_V5_Z3_Z4") and c_idx == 1:
                txt = "UNRES\n(dim-5 ON)"
            ax_a.text(
                c_idx + 0.5,
                r_idx + 0.5,
                txt,
                ha="center",
                va="center",
                fontsize=7.8,
                fontweight="bold",
                color="#111111",
            )

    ax_a.set_xticks(np.arange(n_cols) + 0.5)
    ax_a.set_xticklabels(CORR_LABELS, fontsize=8.3, fontweight="bold")
    ax_a.xaxis.tick_top()
    ax_a.set_yticks(np.arange(n_rows) + 0.5)
    ax_a.set_yticklabels([CLASS_LABELS[r["class_id"]] for r in matrix_rows], fontsize=8.8, fontweight="bold")
    ax_a.tick_params(length=0)
    for spine in ax_a.spines.values():
        spine.set_visible(False)
    ax_a.set_title(
        "A. Fail-Closed Link 3 x Link 4 Survival Matrix (AMD-10, Gate 5: OPEN)",
        fontsize=10.8,
        fontweight="bold",
        pad=26,
        loc="left",
    )
    ax_a.text(
        0.0,
        n_rows + 0.25,
        "*C2b conditional: heavy KKLT axion 2.17e23 eV avoids BHSR; BCLS24 r=[0.006, 0.0086] fails UV stretch.",
        fontsize=7.8,
        color="#333333",
    )

    # Panel B1: E3 Unquenched BHSR tau_a kill bands vs Lambda_UV
    y_pos = np.arange(len(bhsr_bands))
    for idx, band in enumerate(bhsr_bands):
        lo = band["tau_a_kill_lo"]
        hi = band["tau_a_kill_hi"]
        ax_b1.barh(
            idx,
            hi - lo,
            left=lo,
            height=0.52,
            color="#D55E00",
            edgecolor="#222222",
            linewidth=0.8,
            alpha=0.88,
        )
        ax_b1.text(
            hi + 0.35,
            idx,
            f"[{lo:.2f}, {hi:.2f}]",
            va="center",
            ha="left",
            fontsize=8.0,
            fontweight="bold",
            color="#222222",
        )

    ax_b1.axvline(12.0, color="#009E73", linestyle="--", linewidth=1.6, label="C2b KKLT tau=12 (Nc=8)")
    ax_b1.set_yticks(y_pos)
    ax_b1.set_yticklabels([f"L_UV={b['lambda_uv_label']} GeV" for b in bhsr_bands], fontsize=8.5, fontweight="bold")
    ax_b1.set_xlim(9.5, 37.5)
    ax_b1.set_xlabel("Kahler modulus tau_a (E3 5-BH m=1 union, unquenched)", fontsize=8.8, fontweight="bold")
    ax_b1.set_title("B1. Backward Day-0 BHSR E3 Kill Corridors", fontsize=10.3, fontweight="bold", loc="left")
    ax_b1.grid(axis="x", linestyle=":", alpha=0.5)
    ax_b1.legend(loc="upper left", bbox_to_anchor=(0.14, 0.98), fontsize=7.8, frameon=True)

    # Panel B2: DESI DR2 Two-Tier Physical Oscillation-Prior Windows vs Degenerate Flags (E-cosmo v2)
    no_box3 = clf.NEUTRINO_NO_BOX3_FLOOR_EV * 1000.0
    no_lo = clf.NEUTRINO_NO_FLOOR_EV * 1000.0
    no_hi = clf.NEUTRINO_NO_CEIL_EV * 1000.0
    no_kill = clf.NEUTRINO_NO_KILL_CEIL_EV * 1000.0
    io_box3 = clf.NEUTRINO_IO_BOX3_FLOOR_EV * 1000.0
    io_lo = clf.NEUTRINO_IO_FLOOR_EV * 1000.0
    io_hi = clf.NEUTRINO_IO_CEIL_EV * 1000.0
    io_kill = clf.NEUTRINO_IO_KILL_CEIL_EV * 1000.0

    ax_b2.barh(1, no_lo - no_box3, left=no_box3, height=0.45, color="#B0B0B0", edgecolor="#222222", alpha=0.88, label="Marginal (no credit)")
    ax_b2.barh(1, no_hi - no_lo, left=no_lo, height=0.45, color="#009E73", edgecolor="#222222", alpha=0.88)
    ax_b2.barh(1, no_kill - no_hi, left=no_hi, height=0.45, color="#E69F00", edgecolor="#222222", alpha=0.92, label="Conv. buffer (unres.)")
    ax_b2.barh(0, io_lo - io_box3, left=io_box3, height=0.45, color="#B0B0B0", edgecolor="#222222", alpha=0.88)
    ax_b2.barh(0, io_hi - io_lo, left=io_lo, height=0.45, color="#56B4E9", edgecolor="#222222", alpha=0.88)
    ax_b2.barh(0, io_kill - io_hi, left=io_hi, height=0.45, color="#E69F00", edgecolor="#222222", alpha=0.92)
    ax_b2.axvline(64.2, color="#D55E00", linestyle="--", linewidth=1.7, label="64.2 meV (flag only)")
    ax_b2.text(no_kill + 2.5, 1, f"[{no_lo:.1f}, {no_hi:.0f}] surv | >{no_kill:.0f} kill", va="center", fontsize=7.9, fontweight="bold")
    ax_b2.text(io_kill + 2.5, 0, f"[{io_lo:.1f}, {io_hi:.0f}] surv | >{io_kill:.0f} kill", va="center", fontsize=7.9, fontweight="bold")

    ax_b2.set_yticks([0, 1])
    ax_b2.set_yticklabels(["IO (NuFIT6)", "NO (NuFIT6)"], fontsize=8.8, fontweight="bold")
    ax_b2.set_ylim(-0.6, 1.85)
    ax_b2.set_xlim(45.0, 228.0)
    ax_b2.set_xlabel("Sum m_nu [meV] (95% CL, DESI DR2 + CMB)", fontsize=8.8, fontweight="bold")
    ax_b2.set_title("B2. E-cosmo v2.9 Two-Tier Neutrino Corridors (#784/#2633/#9249)", fontsize=10.1, fontweight="bold", loc="left")
    ax_b2.grid(axis="x", linestyle=":", alpha=0.5)
    ax_b2.legend(loc="upper right", fontsize=7.3, frameon=True, ncol=2)

    fig.subplots_adjust(left=0.11, right=0.97, top=0.86, bottom=0.10)
    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=300)
    fig.savefig(OUT_PDF, dpi=300)
    plt.close(fig)
    print(f"Wrote {OUT_PNG} and {OUT_PDF}")


if __name__ == "__main__":
    build_figures()
