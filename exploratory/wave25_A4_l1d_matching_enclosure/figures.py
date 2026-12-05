"""Generate 300-dpi Arial-only publication figures (PNG + PDF) for Wave 25 A4a.

All text uses Arial (ArialMT / Arial-BoldMT verified via pdffonts) with ONLY glyphs
present in macOS Arial (zero missing-glyph warnings under -W error, zero TeX/$ mathtext).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.edgecolor": "#222222",
    "axes.linewidth": 0.9,
    "xtick.color": "#222222",
    "ytick.color": "#222222",
    "text.color": "#111111",
    "font.size": 9.5,
})


def _sci_tick(x: float, _pos: int) -> str:
    if x <= 0:
        return "0"
    exp = int(round(math.log10(x)))
    if abs(x - 10.0 ** exp) / (10.0 ** exp) < 1e-6:
        if exp == 0:
            return "1"
        if exp == 1:
            return "10"
        return f"1e{exp}"
    return f"{x:.1e}"


def _load_json(rel: str) -> dict:
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def make_fig1(m1: dict, m2: dict) -> list[Path]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7), dpi=300)

    # --- Panel (a): Exact rho_3(E), rho_4(E) vs 2*ln(M_s/E) and 17C bound 21 ---
    ln_e = np.linspace(-10.0, -4.2587, 300)
    c0_3 = m1["G1d_arb_enclosures"]["rho_constants"]["c0_g3_in_minus2lnE_convention"]["mid"]
    c0_4 = m1["G1d_arb_enclosures"]["rho_constants"]["c0_g4_in_minus2lnE_convention"]["mid"]
    rho3 = -2.0 * ln_e + c0_3
    rho4 = -2.0 * ln_e + c0_4
    naive_2ln = -2.0 * ln_e + 2.0 * math.log(2.0)

    ax1.axhspan(21.0, 22.5, color="#FADBD8", alpha=0.55, zorder=0)
    ax1.axhline(21.0, color="#C0392B", linestyle="--", linewidth=1.3, label="17C unproved |ρ| ≤ 21 hypothesis")
    ax1.plot(ln_e, naive_2ln, color="#7F8C8D", linestyle=":", linewidth=1.8, label="Leading log 2 ln(M_s/E) (21.386 at -10)")
    ax1.plot(ln_e, rho3, color="#1F618D", linewidth=2.2, label="Exact T6 ρ_3(E) = 2 ln(M_s/E) - 0.7082")
    ax1.plot(ln_e, rho4, color="#117A65", linewidth=2.2, label="Exact T6 ρ_4(E) = 2 ln(M_s/E) - 1.1082")

    ax1.scatter([-10.0, -10.0, -10.0], [naive_2ln[0], rho3[0], rho4[0]],
                color=["#7F8C8D", "#1F618D", "#117A65"], s=28, zorder=5)
    ax1.annotate("21.386 (> 21)", xy=(-10.0, 21.386), xytext=(-9.45, 21.65),
                 fontsize=8.2, color="#555555", fontweight="bold")
    ax1.annotate("20.678 (< 21)", xy=(-10.0, 20.678), xytext=(-8.25, 20.05),
                 arrowprops=dict(arrowstyle="->", color="#1F618D", lw=0.9),
                 fontsize=8.2, color="#1F618D", fontweight="bold")
    ax1.annotate("20.278 (< 21)", xy=(-10.0, 20.278), xytext=(-9.85, 16.45),
                 arrowprops=dict(arrowstyle="->", color="#117A65", lw=0.9),
                 fontsize=8.2, color="#117A65", fontweight="bold")

    ax1.set_xlim(-10.25, -4.05)
    ax1.set_ylim(7.8, 22.45)
    ax1.set_xlabel("IR scale ln(E / M_gap)", fontweight="bold")
    ax1.set_ylabel("Scheme-conversion multiplier ρ_k(E)", fontweight="bold")
    ax1.set_title("(a) Exact D=4 Type II T6 scheme multipliers (G1b-G1d)", fontweight="bold", pad=8)
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="lower left", fontsize=7.8, framealpha=0.95)

    # --- Panel (b): E20 mode hierarchy & certified Arb truncation budgets ---
    h = m2["e20_mode_hierarchy_audit"]
    tb = m2["certified_tail_budgets"]["E20"]
    s_err = m2["c211_verification"]["max_s_duality_abs_err_upper"]

    labels = [
        "17C 1-mode omission\n(M=2 + diag, X17C)",
        "NEW M >= 3 + off-diag\nshift (A4a exact)",
        "Certified E20 Arb\ntotal radius (M <= 8)",
        "Cusp tail bound\n(τ_2 > 12)",
        "C(2,1,1) pure tail\nbound (M >= 9)",
        "Eisenstein Bessel\ntail bound (N > 8)",
        "S-duality residual\n|C(τ) - C(-1/τ)|",
        "C(2,1,1) mixed tail\nbound (M > 8)",
        "Narain lattice tail\n(|m|, |n| > 5)",
    ]
    vals = [
        abs(h["e20_x17c_2mode_arb"]["mid"] - h["e20_17c_1mode_arb"]["mid"]),
        abs(h["e20_higher_modes_M_ge_3_shift_arb"]["mid"]),
        h["e20_all_modes_certified_arb"]["rad"],
        tb["cusp_tail"],
        tb["c211_pure_tail"],
        tb["eisenstein_tail"],
        s_err,
        tb["c211_mixed_tail"],
        tb["lattice_tail"],
    ]
    colors = [
        "#E67E22", "#8E44AD", "#1F618D", "#2E86C1", "#2874A6",
        "#148F77", "#117A65", "#1E8449", "#5D6D7E",
    ]
    y_pos = np.arange(len(labels))
    bars = ax2.barh(y_pos, vals, color=colors, height=0.66, edgecolor="#222222", linewidth=0.5)
    ax2.set_xscale("log")
    ax2.set_xlim(1e-44, 5e0)
    ax2.xaxis.set_major_formatter(FuncFormatter(_sci_tick))
    ax2.axvline(1e-8, color="#C0392B", linestyle="--", linewidth=1.2, label="Frozen G2a/G2b radius gate (1e-8)")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels, fontsize=7.8)
    ax2.invert_yaxis()
    ax2.set_xlabel("Absolute contribution / certified upper bound in E20", fontweight="bold")
    ax2.set_title("(b) Closing X17C Sec. 5: E20 mode shifts & Arb budgets", fontweight="bold", pad=8)
    ax2.grid(True, axis="x", linestyle=":", alpha=0.45)

    for bar, v in zip(bars, vals):
        ax2.text(v * 2.5, bar.get_y() + bar.get_height() / 2.0, f"{v:.2e}",
                 va="center", ha="left", fontsize=7.4, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=7.8, framealpha=0.95)

    fig.tight_layout(pad=1.5)
    out_paths = [
        FIG_DIR / "fig1_rho_and_c211_convergence.png",
        FIG_DIR / "fig1_rho_and_c211_convergence.pdf",
    ]
    for p in out_paths:
        fig.savefig(p, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_paths


def make_fig2(m1: dict, m2: dict, m3: dict) -> list[Path]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7), dpi=300)

    # --- Panel (a): T6 tree vs genus-1 vs exact N=8 shift vs 24E pure-GR dressing mismatch ---
    contacts = ["g0", "g2", "g3", "g4"]
    x = np.arange(len(contacts))
    w = 0.20

    tree_vals = [abs(m2["t6_gap_coefficients"]["tree_at_gap"][k]["mid"]) for k in contacts]
    g1_vals = [abs(m2["t6_gap_coefficients"]["genus1_keyhole_at_gap"][k]["mid"]) for k in contacts]
    dg_n8 = [
        1e-18,
        1e-18,
        abs(m1["G1d_arb_enclosures"]["delta_g_n8_endpoints"]["lnE_minus10"]["g3"]["mid"]),
        abs(m1["G1d_arb_enclosures"]["delta_g_n8_endpoints"]["lnE_minus10"]["g4"]["mid"]),
    ]
    disc_vals = [
        abs(m1["G1d_arb_enclosures"]["n8_vs_24e_row_discrepancy"]["effective_delta_g_via_Cbare_inv_lnE_minus10"][k]["mid"])
        for k in contacts
    ]

    ax1.bar(x - 1.5 * w, tree_vals, width=w, color="#2C3E50", label="T6 tree at M_gap = M_s/2")
    ax1.bar(x - 0.5 * w, g1_vals, width=w, color="#2E86C1", label="T6 genus-1 keyhole (g_s = 0.1)")
    ax1.bar(x + 0.5 * w, dg_n8, width=w, color="#117A65", label="Exact N=8 shift |Δg_k| (ln E = -10)")
    ax1.bar(x + 1.5 * w, disc_vals, width=w, color="#C0392B", label="24E pure-GR dressing mismatch |δg_eff|")

    ax1.axhline(64.0, color="#7D3C98", linestyle="--", linewidth=1.2, label="24E certified g3, g4 budget (64)")
    ax1.set_yscale("log")
    ax1.set_ylim(1e-8, 400.0)
    ax1.yaxis.set_major_formatter(FuncFormatter(_sci_tick))
    ax1.set_xticks(x)
    ax1.set_xticklabels(["g0 (R^4)", "g2 (D^4 R^4)", "g3 (D^6 R^4)", "g4 (D^8 R^4)"], fontweight="bold")
    ax1.set_ylabel("Magnitude in M_gap = 1 units", fontweight="bold")
    ax1.set_title("(a) T6 Wilson hierarchy vs 24E pure-GR dressing audit", fontweight="bold", pad=8)
    ax1.grid(True, axis="y", linestyle=":", alpha=0.45)

    ax1.text(0 + 0.5 * w, 2.0e-8, "0", ha="center", va="bottom", fontsize=7.6, color="#117A65", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#117A65", lw=0.6))
    ax1.text(1 + 0.5 * w, 2.0e-8, "0", ha="center", va="bottom", fontsize=7.6, color="#117A65", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#117A65", lw=0.6))
    ax1.annotate("35x Δg3", xy=(2 + 1.5 * w, disc_vals[2]), xytext=(1.85, 0.09),
                 arrowprops=dict(arrowstyle="->", color="#C0392B", lw=0.9),
                 fontsize=7.8, color="#C0392B", fontweight="bold")
    ax1.annotate("709x Δg4", xy=(3 + 1.5 * w, disc_vals[3]), xytext=(2.82, 0.035),
                 arrowprops=dict(arrowstyle="->", color="#C0392B", lw=0.9),
                 fontsize=7.8, color="#C0392B", fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.2, framealpha=0.95)

    # --- Panel (b): Track 24M C5 v2.2 certified inner-radius margins across R1..R4 ---
    rows = ["R1", "R2", "R3", "R4"]
    xr = np.arange(len(rows))
    wr = 0.20
    sl_n8 = m3["corner_slack_diagnostics"]["t6_n8_exact"]["corners"]
    sl_sn = m3["corner_slack_diagnostics"]["t6_n8_plus_24e_disc_sensitivity"]["corners"]

    n8_m10 = [sl_n8["lnE_minus10"][r]["mag_over_inner_radius"] for r in rows]
    sn_m10 = [sl_sn["lnE_minus10"][r]["mag_over_inner_radius"] for r in rows]
    n8_m42 = [sl_n8["lnE_minus4p2587"][r]["mag_over_inner_radius"] for r in rows]
    sn_m42 = [sl_sn["lnE_minus4p2587"][r]["mag_over_inner_radius"] for r in rows]

    ax2.bar(xr - 1.5 * wr, n8_m10, width=wr, color="#1F618D", label="Exact N=8 box (ln E = -10)")
    ax2.bar(xr - 0.5 * wr, sn_m10, width=wr, color="#C0392B", label="+24E mismatch sensitivity (ln E = -10)")
    ax2.bar(xr + 0.5 * wr, n8_m42, width=wr, color="#5DADE2", label="Exact N=8 box (ln E = -4.2587)")
    ax2.bar(xr + 1.5 * wr, sn_m42, width=wr, color="#F1948A", label="+24E mismatch sensitivity (ln E = -4.2587)")

    ax2.axhline(1.0, color="#1E8449", linestyle="--", linewidth=1.3, label="Certified C5 v2.2 inner-island wall (1.0)")
    ax2.set_yscale("log")
    ax2.set_ylim(1e-4, 5.0)
    ax2.yaxis.set_major_formatter(FuncFormatter(_sci_tick))
    ax2.set_xticks(xr)
    ax2.set_xticklabels(["R1\n(cf3, b=1/4)", "R2\n(cf3, b=1/16)", "R3\n(cf5, b=1/4)", "R4\n(cf5, b=1/16)"], fontweight="bold")
    ax2.set_ylabel("|Target moment| / (r_inner / λ)", fontweight="bold")
    ax2.set_title("(b) Track 24M C5 v2.2 headroom at λ = 1/800 (all PASS)", fontweight="bold", pad=8)
    ax2.grid(True, axis="y", linestyle=":", alpha=0.45)

    ax2.annotate("Max ratio 3.24e-3\n(309x inside inner wall)",
                 xy=(1 - 0.5 * wr, sn_m10[1]), xytext=(1.35, 0.045),
                 arrowprops=dict(arrowstyle="->", color="#222222", lw=0.9),
                 fontsize=8.0, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.3", fc="#F8F9F9", ec="#999999"))
    ax2.legend(loc="upper right", fontsize=7.2, framealpha=0.95)

    fig.tight_layout(pad=1.5)
    out_paths = [
        FIG_DIR / "fig2_t6_c5_v22_margins_and_discrepancy.png",
        FIG_DIR / "fig2_t6_c5_v22_margins_and_discrepancy.pdf",
    ]
    for p in out_paths:
        fig.savefig(p, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_paths


def run() -> list[str]:
    m1 = _load_json("results/m1_cusp_matching.json")
    m2 = _load_json("results/m2_modular_enclosure.json")
    m3 = _load_json("results/m3_c5_v22_classify.json")
    paths = make_fig1(m1, m2) + make_fig2(m1, m2, m3)
    return [str(p.relative_to(ROOT)) for p in paths]


if __name__ == "__main__":
    out = run()
    print("Generated figures:", out)
