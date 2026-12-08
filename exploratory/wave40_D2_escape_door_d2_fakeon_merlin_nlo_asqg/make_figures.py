"""Publication figure generator and pdffonts Arial-only verifier for Wave 40 Track W40-D2.

Produces 2 multi-panel 300-dpi PNG + vector PDF figures in:
  artifacts/wave40-D2-escape-door-d2-fakeon-merlin-nlo-asqg-2026-12-07/figures/
Enforces strict Arial-only fonts (verified via `pdffonts`) and Okabe-Ito colorblind-safe palette.
"""

from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
RESULTS_DIR = TRACK_DIR / "results"
ARTIFACT_DIR = REPO_ROOT / "artifacts" / "wave40-D2-escape-door-d2-fakeon-merlin-nlo-asqg-2026-12-07"
FIG_DIR = ARTIFACT_DIR / "figures"
AUDIT_JSON = RESULTS_DIR / "figure_audit.json"

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_VERMILION = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_SKY = "#56B4E9"
OI_PURPLE = "#CC79A7"
OI_DARK = "#222222"
OI_GRAY = "#666666"


def configure_arial_rc() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "mathtext.sf": "Arial",
        "mathtext.tt": "Arial",
        "mathtext.default": "regular",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": False,
        "axes.edgecolor": OI_DARK,
        "axes.linewidth": 0.9,
        "xtick.color": OI_DARK,
        "ytick.color": OI_DARK,
        "text.color": OI_DARK,
        "axes.labelcolor": OI_DARK,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.0,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


def _load(name: str) -> dict[str, Any]:
    return json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"))


def make_fig1(p1: dict[str, Any], p2: dict[str, Any]) -> tuple[Path, Path]:
    fig, axes = plt.subplots(1, 3, figsize=(15.8, 4.9), gridspec_kw={"wspace": 0.30})
    fig.subplots_adjust(left=0.055, right=0.985, top=0.86, bottom=0.15)

    # --- Panel (a): Fakeon vs Merlin Acausality Timescales (SM48) ---
    ax = axes[0]
    sweep = p1["merlin_exact_first_sheet_sweep"]
    m2_arr = np.array([r["m2_over_mp"] for r in sweep], dtype=float)
    dt_fk = np.array([r["dt_fakeon_tree_in_reduced_tp"] for r in sweep], dtype=float)
    dt_merlin = np.array([r["dt_merlin_in_reduced_tp"] for r in sweep], dtype=float)

    ax.loglog(m2_arr, dt_merlin, color=OI_VERMILION, lw=2.2, marker="o", ms=4.5,
              label="Merlin reversed window (1 / Gamma_2)")
    ax.loglog(m2_arr, dt_fk, color=OI_BLUE, lw=2.0, ls="--", marker="s", ms=4.0,
              label="Fakeon tree window (1 / m_2)")

    # Reference benchmarks
    m2_w35 = 0.720906
    m2_inf = 3.07967e-6
    ax.axvline(m2_w35, color=OI_GREEN, ls=":", lw=1.4)
    ax.axvline(m2_inf, color=OI_PURPLE, ls=":", lw=1.4)

    ax.annotate("W35-C2 RG\nm_2 = 0.721 M_P", xy=(m2_w35, 2e11), xytext=(8e-3, 1.5e11),
                fontsize=7.8, color=OI_GREEN, fontweight="bold", va="center",
                arrowprops={"arrowstyle": "->", "color": OI_GREEN, "lw": 1.1})
    ax.annotate("Inflationary bound\nm_chi = 7.5e12 GeV", xy=(m2_inf, 4e5), xytext=(2.5e-5, 2.5e7),
                fontsize=7.8, color=OI_PURPLE, fontweight="bold",
                arrowprops={"arrowstyle": "->", "color": OI_PURPLE, "lw": 1.1})

    ax.set_xlabel("Spin-2 mass ratio m_2 / M_P")
    ax.set_ylabel("Acausality timescale (reduced Planck times, t_P)")
    ax.set_title("(a) SM48 Acausality Windows: Merlin vs Fakeon", fontweight="bold", pad=8)
    ax.set_xlim(1.8e-6, 3.5)
    ax.set_ylim(0.2, 5e18)
    ax.grid(True, which="major", alpha=0.28, lw=0.6)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="#cccccc")

    # --- Panel (b): Kubo-Kugo Anti-Instability + Matsui Fakeon Wake Inset ---
    ax = axes[1]
    mask = m2_arr >= 1e-3
    m2_b = m2_arr[mask]
    z_sum = np.array([r["Z_plus_Zstar"] for r in sweep], dtype=float)[mask]
    c_cont = np.array([r["continuum_C"] for r in sweep], dtype=float)[mask]

    ax.semilogx(m2_b, z_sum, color=OI_VERMILION, lw=2.3, marker="o", ms=5.0,
                label="Ghost residue Z + Z* = 1 + C")
    ax.semilogx(m2_b, c_cont, color=OI_BLUE, lw=2.0, ls="--", marker="^", ms=4.8,
                label="SM48 continuum weight C")
    ax.axhline(1.0, color=OI_DARK, ls=":", lw=1.3, label="Bare ghost threshold (Z + Z* = 1)")
    ax.axhspan(0.0, 1.0, color="#eeeeee", alpha=0.65, zorder=0)
    ax.text(0.007, 0.14, "Decay region (< 1)\nNEVER reached\n(defect < 6e-57)",
            fontsize=7.4, color=OI_GRAY, style="italic")

    ax.axvline(m2_w35, color=OI_GREEN, ls=":", lw=1.3)
    ax.annotate("Z+Z* = 1.969\n(C = 0.969)", xy=(m2_w35, 1.9685), xytext=(0.035, 1.58),
                fontsize=7.8, color=OI_VERMILION, fontweight="bold",
                arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 1.0})

    ax.set_xlabel("Spin-2 mass ratio m_2 / M_P")
    ax.set_ylabel("Spectral residue / continuum weight")
    ax.set_title("(b) Kubo-Kugo Anti-Instability & Matsui Wake", fontweight="bold", pad=8)
    ax.set_xlim(5e-3, 2.8)
    ax.set_ylim(0.0, 2.25)
    ax.grid(True, which="major", alpha=0.28, lw=0.6)
    ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.59), frameon=True, framealpha=0.92, edgecolor="#cccccc")

    # Clean inset in lower right, well below the y = 1.0 and C(m_2=2) curves
    ins = ax.inset_axes([0.55, 0.095, 0.41, 0.24])
    wake = p1["matsui_interferometric_trilemma"]["wake_curve"]
    delays = np.array([w["delay_over_tau"] for w in wake], dtype=float)
    fk_adv = np.abs(np.array([w["fakeon_dphi_B_given_A_acausal"] for w in wake], dtype=float))
    c_adv = np.abs(np.array([w["causal_dphi_B_given_A"] for w in wake], dtype=float))
    ins.plot(delays, fk_adv, color=OI_PURPLE, lw=1.7, marker="d", ms=3.5, label="Fakeon |B|A|")
    ins.plot(delays, c_adv, color=OI_DARK, lw=1.2, ls="--", label="Causal B|A = 0")
    ins.set_title("Matsui fringe (m_2 tau=2)", fontsize=6.8, pad=2, fontweight="bold")
    ins.set_xlabel("Delay / tau", fontsize=6.6, labelpad=1)
    ins.set_ylabel("|dPhi_adv|", fontsize=6.6, labelpad=1)
    ins.tick_params(labelsize=6.3)
    ins.set_ylim(-0.003, 0.029)
    ins.legend(loc="upper right", fontsize=5.8, frameon=True, framealpha=0.92)
    ins.grid(True, alpha=0.25, lw=0.5)

    # --- Panel (c): Dual-IHO Undamped Oscillatory 1/r Potential vs Stelle Yukawa ---
    ax = axes[2]
    r_grid = np.linspace(0.05, 20.0, 400)
    v_stelle = 1.0 - (4.0 / 3.0) * np.exp(-r_grid) + (1.0 / 3.0) * np.exp(-r_grid)
    v_diho = 1.0 - (4.0 / 3.0) * np.cos(r_grid) + (1.0 / 3.0) * np.exp(-r_grid)

    ax.axhline(1.0, color=OI_GRAY, ls=":", lw=1.3, label="Newtonian GR (V / V_GR = 1)")
    ax.plot(r_grid, v_stelle, color=OI_GREEN, lw=2.1, ls="--",
            label="Stelle Yukawa (recovers 1/r)")
    ax.plot(r_grid, v_diho, color=OI_VERMILION, lw=2.1,
            label="Dual-IHO PV (1 - 4/3 cos(mu_2 r))")
    ax.axhline(0.0, color=OI_DARK, lw=0.7, alpha=0.6)

    ax.text(10.0, -1.10,
            "Dual-IHO obstructions (all mu_2 > 0):\n"
            "- Undamped 1/r osc. & O(mu_2 r) force\n"
            "- Physical t-channel pole in (-s, 0)\n"
            "- SM48 UV Landau pole: 17.6 M_P (mu_2=2M_P)",
            fontsize=7.3, ha="center", va="bottom",
            bbox={"boxstyle": "round,pad=0.30", "facecolor": "#fff7ee", "edgecolor": OI_VERMILION, "lw": 0.9})

    ax.set_xlabel("Dimensionless radius mu_2 r (or m_2 r)")
    ax.set_ylabel("Static potential ratio V(r) / V_GR(r)")
    ax.set_title("(c) Dual-IHO Oscillatory 1/r vs Stelle Potential", fontweight="bold", pad=8)
    ax.set_xlim(0.0, 20.0)
    ax.set_ylim(-1.18, 3.25)
    ax.grid(True, which="major", alpha=0.28, lw=0.6)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#cccccc")

    fig.suptitle(
        "Wave 40 Track W40-D2 — Branch A Quadratic Gravity + 48-Weyl SM: Parameter-Space Obstructions",
        fontsize=11.8, fontweight="bold", y=0.97,
    )

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "fig1_branch_a_fakeon_merlin_dualiho_trilemma.png"
    pdf_path = FIG_DIR / "fig1_branch_a_fakeon_merlin_dualiho_trilemma.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


def make_fig2(p3: dict[str, Any], p4: dict[str, Any]) -> tuple[Path, Path]:
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.1), gridspec_kw={"wspace": 0.30})
    fig.subplots_adjust(left=0.055, right=0.985, top=0.85, bottom=0.16)

    # --- Panel (a): Harmonic-Gauge Lorentzian Graviton Spectral Function (Pure vs SM48) ---
    ax = axes[0]
    spec_pure = p3["lorentzian_spectral_sm48"]["harmonic_gauge_spectral_pure"]["points"]
    spec_sm48 = p3["lorentzian_spectral_sm48"]["harmonic_gauge_spectral_sm48"]["points"]
    x_pure = np.array([pt["omega_over_MP"] for pt in spec_pure], dtype=float)
    r_pure = np.array([pt["rho_TT"] for pt in spec_pure], dtype=float)
    x_sm48 = np.array([pt["omega_over_MP"] for pt in spec_sm48], dtype=float)
    r_sm48 = np.array([pt["rho_TT"] for pt in spec_sm48], dtype=float)

    ax.loglog(x_sm48, r_sm48, color=OI_BLUE, lw=2.3, marker="o", ms=4.5,
              label="Harmonic ASQG + SM48 (IR 69/20)")
    ax.loglog(x_pure, r_pure, color=OI_SKY, lw=2.0, ls="--", marker="s", ms=4.0,
              label="Pure gravity 2507.22169 (IR 61/60)")

    ax.annotate("3.39x IR boost\nrho_TT > 0 all w\nUHP min = +0.260",
                xy=(0.05, r_sm48[1]), xytext=(0.015, 0.025),
                fontsize=7.7, color=OI_BLUE, fontweight="bold",
                arrowprops={"arrowstyle": "->", "color": OI_BLUE, "lw": 1.1})

    ax.text(0.012, 5.5e-6,
            "Harmonic gauge beta_h = +1 ONLY\n"
            "Knorr SM48 wrap wall: g_* < 96*pi/395 = 0.764\n"
            "Scalar rho_0 < 0; bg rho_gbar(0) = -111/190",
            fontsize=7.1, va="bottom", ha="left",
            bbox={"boxstyle": "round,pad=0.28", "facecolor": "#f4f8fc", "edgecolor": OI_BLUE, "lw": 0.85})

    ax.set_xlabel("Dimensionless frequency omega / M_P")
    ax.set_ylabel("Spectral density rho_TT(omega) [M_P^-2]")
    ax.set_title("(a) Lorentzian ASQG + SM48 Spectral Density", fontweight="bold", pad=8)
    ax.set_xlim(8e-3, 130.0)
    ax.set_ylim(2e-6, 45.0)
    ax.grid(True, which="major", alpha=0.28, lw=0.6)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#cccccc")

    # --- Panel (b): 2510.09572 NLO Yukawa Theta_y(g) (45W vs 48W + NNLO band) ---
    ax = axes[1]
    g_scan = p3["nlo_yukawa_sm48"]["g_scan_sm48"]
    g_vals = np.array([row["g"] for row in g_scan], dtype=float)
    th_lo = np.array([row["theta_y_LO"] for row in g_scan], dtype=float)
    th_q2 = np.array([row["theta_y_quad_2loop"] for row in g_scan], dtype=float)
    th_48 = np.array([row["theta_y_NLO_7x7"] for row in g_scan], dtype=float)

    ax.axhline(0.0, color=OI_DARK, lw=1.0, ls="-")
    ax.plot(g_vals, th_lo, color=OI_GRAY, lw=1.5, ls=":", label="LO graviton (-1.3 g, irrelevant)")
    ax.plot(g_vals, th_q2, color=OI_ORANGE, lw=1.9, ls="--", label="2-loop quad SM48 (+46.94 g^2)")
    ax.plot(g_vals, th_48, color=OI_BLUE, lw=2.4, label="NLO 7x7 SM48 (+16/15 shift)")

    # Plot NNLO MC 16%-84% error bars at the SM48 and SM45 evaluation points
    evals = p3["nlo_yukawa_sm48"]["evaluations"]
    for key, col, mk, lbl in [
        ("SM48_at_g0p1142_ALR_Lorentzian", OI_GREEN, "o", "SM48 ALR g*=0.114"),
        ("SM48_at_g0p1594_shifted", OI_PURPLE, "s", "SM48 shift g*=0.159"),
        ("SM48_at_g0p17", OI_VERMILION, "o", "SM48 g*=0.170"),
        ("SM45_at_g0p17", OI_GRAY, "^", "SM45 ref g*=0.170"),
    ]:
        ev = evals[key]
        gv = ev["g"]
        med = ev["theta_y_NNLO_mc_median"]
        lo_e = med - ev["theta_y_NNLO_mc_p16"]
        hi_e = ev["theta_y_NNLO_mc_p84"] - med
        ax.errorbar([gv], [med], yerr=[[lo_e], [hi_e]], fmt=mk, color=col,
                    ms=5.0, capsize=3.2, lw=1.5, label=f"{lbl}: +{med:.2f}")

    ax.text(0.006, -0.78,
            "Euclidean NLO survives SM48 (100% MC > 0)\n"
            "BUT minimal-vertex f_y > 0 needs eta > 28/13 > 2\n"
            "& 2405.08862 clashes at beta_h = +1",
            fontsize=7.0, va="bottom", ha="left",
            bbox={"boxstyle": "round,pad=0.26", "facecolor": "#fff9ee", "edgecolor": OI_ORANGE, "lw": 0.85})

    ax.set_xlabel("Dimensionless Newton coupling g")
    ax.set_ylabel("Yukawa critical exponent Theta_y(g)")
    ax.set_title("(b) NLO Yukawa Relevance (SM45 vs SM48)", fontweight="bold", pad=8)
    ax.set_xlim(0.0, 0.24)
    ax.set_ylim(-0.85, 1.78)
    ax.grid(True, which="major", alpha=0.28, lw=0.6)
    ax.legend(loc="upper left", fontsize=6.9, frameon=True, framealpha=0.94, edgecolor="#cccccc")

    # --- Panel (c): 6-Criterion Escape Door D2 Scorecard Matrix ---
    ax = axes[2]
    schemes_order = [
        ("A1_anselmi_fakeon", "A1 Fakeon"),
        ("A2_donoghue_menezes_merlin", "A2 Merlin"),
        ("A3_buoninfante_hidden_partner", "A3 Hidden Partner"),
        ("A4_kuntz_pt_qg", "A4 PT-QG"),
        ("A5_kumar_marto_dual_iho", "A5 Dual-IHO"),
        ("B1_lorentzian_nlo_asqg_sm48", "B1 Lor. NLO ASQG"),
    ]
    crit_order = [
        ("clears_lorentzian_unitarity", "Unit."),
        ("clears_microcausality_and_interferometry", "Caus."),
        ("clears_curved_bg_and_stability", "Curv."),
        ("clears_dispersion_positivity_and_vertices", "Disp."),
        ("clears_sm48_subplanckian_uv_completion", "SM48 UV"),
        ("clears_cc_catastrophe", "CC (G5)"),
    ]
    ev_schemes = p4["evidence_input"]["schemes"]
    n_rows = len(schemes_order)
    n_cols = len(crit_order)

    for r_idx, (s_key, _) in enumerate(schemes_order):
        rec = ev_schemes[s_key]
        is_branch_b = s_key.startswith("B1_")
        for c_idx, (c_key, _) in enumerate(crit_order):
            val = rec[c_key]
            if val:
                color = OI_GREEN
                txt = "PASS"
            elif is_branch_b and c_key != "clears_cc_catastrophe":
                color = OI_ORANGE
                txt = "GAP*"
            else:
                color = OI_VERMILION
                txt = "FAIL"
            rect = mpatches.Rectangle(
                (c_idx, n_rows - 1 - r_idx), 1.0, 1.0,
                facecolor=color, edgecolor="white", linewidth=1.8, alpha=0.88,
            )
            ax.add_patch(rect)
            ax.text(c_idx + 0.5, n_rows - 0.5 - r_idx, txt,
                    ha="center", va="center", color="white", fontsize=8.0, fontweight="bold")

    # Separator line between Branch A and Branch B
    ax.axhline(1.0, color=OI_DARK, lw=2.2)

    ax.set_xlim(0, n_cols)
    ax.set_ylim(0, n_rows)
    ax.set_xticks(np.arange(n_cols) + 0.5)
    ax.set_xticklabels([lbl for _, lbl in crit_order], fontsize=8.2, fontweight="bold")
    ax.set_yticks(np.arange(n_rows) + 0.5)
    ax.set_yticklabels([lbl for _, lbl in reversed(schemes_order)], fontsize=8.2, fontweight="bold")
    ax.tick_params(length=0)
    ax.set_title("(c) Escape Door D2 6-Criterion Scorecard", fontweight="bold", pad=8)
    ax.set_xlabel("*GAP: truncation/gauge clash (beta_h=+1 vs <=-1); non-pert. flow open",
                  fontsize=7.2, labelpad=6, style="italic")

    fig.suptitle(
        "Wave 40 Track W40-D2 — Branch B Lorentzian NLO ASQG + SM48 & Frozen Verdict: HOLD_EXACT_OPEN_GAP",
        fontsize=11.6, fontweight="bold", y=0.96,
    )

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "fig2_branch_b_lorentzian_nlo_asqg_sm48_crucible.png"
    pdf_path = FIG_DIR / "fig2_branch_b_lorentzian_nlo_asqg_sm48_crucible.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


def audit_pdf_fonts(pdf_path: Path) -> dict[str, Any]:
    proc = subprocess.run(
        ["pdffonts", str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    lines = proc.stdout.strip().splitlines()
    fonts: list[dict[str, str]] = []
    for ln in lines[2:]:
        parts = ln.split()
        if len(parts) >= 8:
            # Parse from right because `type` can contain spaces (e.g., "CID TrueType")
            fonts.append({
                "name": parts[0],
                "type": " ".join(parts[1:-6]),
                "encoding": parts[-6],
                "emb": parts[-5],
                "sub": parts[-4],
                "uni": parts[-3],
            })
    arial_only = (len(fonts) > 0) and all("Arial" in f["name"] and f["emb"] == "yes" for f in fonts)
    return {
        "pdf": pdf_path.name,
        "font_count": len(fonts),
        "fonts": fonts,
        "arial_only_embedded": arial_only,
    }


def generate_and_audit_all() -> dict[str, Any]:
    configure_arial_rc()
    p1 = _load("p1_fakeon_merlin_sm48.json")
    p2 = _load("p2_partner_pt_dualiho_cc.json")
    p3 = _load("p3_lorentzian_nlo_asqg_sm48.json")
    p4 = _load("p4_wave25_and_verdict.json")

    png1, pdf1 = make_fig1(p1, p2)
    png2, pdf2 = make_fig2(p3, p4)

    audit1 = audit_pdf_fonts(pdf1)
    audit2 = audit_pdf_fonts(pdf2)

    out = {
        "figure_count": 2,
        "dpi": 300,
        "palette": "Okabe-Ito colorblind-safe",
        "figures": [
            {
                "png": f"artifacts/wave40-D2-escape-door-d2-fakeon-merlin-nlo-asqg-2026-12-07/figures/{png1.name}",
                "pdf": f"artifacts/wave40-D2-escape-door-d2-fakeon-merlin-nlo-asqg-2026-12-07/figures/{pdf1.name}",
                "png_bytes": png1.stat().st_size,
                "pdf_bytes": pdf1.stat().st_size,
                "pdffonts": audit1,
            },
            {
                "png": f"artifacts/wave40-D2-escape-door-d2-fakeon-merlin-nlo-asqg-2026-12-07/figures/{png2.name}",
                "pdf": f"artifacts/wave40-D2-escape-door-d2-fakeon-merlin-nlo-asqg-2026-12-07/figures/{pdf2.name}",
                "png_bytes": png2.stat().st_size,
                "pdf_bytes": pdf2.stat().st_size,
                "pdffonts": audit2,
            },
        ],
        "all_pdfs_arial_only_embedded": audit1["arial_only_embedded"] and audit2["arial_only_embedded"],
    }
    AUDIT_JSON.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    res = generate_and_audit_all()
    print(f"Figures generated: {res['figure_count']}, all_arial_only={res['all_pdfs_arial_only_embedded']}")
    for fig_rec in res["figures"]:
        print(" ", fig_rec["pdffonts"])
    if not res["all_pdfs_arial_only_embedded"]:
        raise SystemExit(1)
