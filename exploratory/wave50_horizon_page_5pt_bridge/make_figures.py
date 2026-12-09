"""Render deterministic 300-dpi PNG and Arial-only vector PDF figures for Wave 50 Track 3A."""
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures"
OUT.mkdir(exist_ok=True)
DPI = 300

ARIAL = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
if ARIAL.is_file():
    font_manager.fontManager.addfont(ARIAL)
font_manager.findfont("Arial", fallback_to_default=False)

plt.rcParams.update({
    "font.family": "Arial",
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.cal": "Arial",
    "mathtext.sf": "Arial",
    "mathtext.tt": "Arial",
    "font.size": 8,
    "axes.labelsize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "savefig.dpi": DPI,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
})

BLUE = "#0072B2"
ORANGE = "#D55E00"
GREEN = "#009E73"
PURPLE = "#CC79A7"
SKY = "#56B4E9"
VERMILION = "#B2182B"
GRAY = "#555555"


def read_res(name):
    return json.loads((HERE / "results" / f"{name}.json").read_text(encoding="utf-8"))


def save_fig(fig, name):
    fig.savefig(OUT / f"{name}.png", dpi=DPI)
    fig.savefig(OUT / f"{name}.pdf", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def make_fig1_h1():
    h1 = read_res("h1")
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.65), layout="constrained")

    # Panel a: Unitary Type II_1 Page curve (W=411 & W=292) vs QES envelope & non-unitary Hawking bath
    ax = axes[0]
    t411 = h1["page_curve_by_species"]["W_411"]["trajectory"]
    t292 = h1["page_curve_by_species"]["W_292"]["trajectory"]
    steps = [r["step"] for r in t411]
    ax.plot(steps, [r["S_QES_min_bound"] for r in t411], color=GRAY, lw=1.0, ls=":", label="QES min-bound")
    ax.plot(steps, [r["S_hawking_nonunitary"] for r in t411], color=VERMILION, lw=1.1, ls="-.", label="Non-unitary Hawking")
    ax.plot(steps, [r["S_page_1993_analytic"] for r in t411], color=SKY, lw=1.0, ls="--", label="Page (1993)")
    ax.plot(steps, [r["S_rad"] for r in t292], color=ORANGE, marker="s", ms=3.0, lw=1.1, label="Unitary W=292 (SM48)")
    ax.plot(steps, [r["S_rad"] for r in t411], color=BLUE, marker="o", ms=3.2, lw=1.25, label="Unitary W=411 (C1a-N1)")
    ax.set(xlabel="Evaporation step (qubits emitted)", ylabel="Radiation entropy (nats)", ylim=(-0.2, 6.0))
    ax.legend(frameon=False, fontsize=5.3, loc="upper left")

    # Panel b: Grand-canonical Type II_1 c_log = -3/2 across W=292 and W=411
    ax = axes[1]
    for key, col, mk, lbl in (
        ("W_292", ORANGE, "s", "W=292 GC-II1"),
        ("W_411", BLUE, "o", "W=411 GC-II1"),
    ):
        blk = h1["c_log_analysis"][key]
        rows = blk["rows"]
        x = np.log([r["A_actual"] for r in rows])
        y = np.array([r["S_GC_II1_minus_SBH"] for r in rows])
        y_shift = y - y[0]
        ax.plot(x, y_shift, color=col, marker=mk, ms=3.5, lw=1.2, label=f"{lbl} (c={blk['c_log_gc_ii1']:.3f})")
    x_ref = np.linspace(8.0, 12.1, 50)
    ax.plot(x_ref, -1.5 * (x_ref - x_ref[0]), color=GRAY, lw=0.9, ls="--", label="Exact -3/2 slope")
    ax.plot(x_ref, -2.0 * (x_ref - x_ref[0]), color=PURPLE, lw=0.85, ls=":", label="Fixed-N -2 slope")
    ax.set(xlabel="ln(A / l_P^2)", ylabel="Delta(S - A/4) (nats)")
    ax.legend(frameon=False, fontsize=5.4, loc="lower left")

    # Panel c: Principal3D finite-area convergence residual & species ceiling rungs
    ax = axes[2]
    p3d_rows = h1["principal3d_high_area"]["control_rungs"] + h1["principal3d_high_area"]["high_area_rungs"]
    areas = [r["area"] for r in p3d_rows]
    sub1 = [r["single_subdominance_ratio"] for r in p3d_rows]
    sub2 = [r["two_subdominance_ratio"] for r in p3d_rows]
    ax.plot(areas, sub1, color=GREEN, marker="o", ms=3.5, lw=1.2, label="1-particle IR residual")
    ax.plot(areas, sub2, color=PURPLE, marker="^", ms=3.3, lw=1.1, ls="--", label="2-particle coproduct")
    ax.axhline(0.01, color=VERMILION, lw=0.85, ls=":", label="1% convergence gate")
    a_min_292 = h1["species_sectors"]["W_292"]["A_min_planck"]
    a_min_411 = h1["species_sectors"]["W_411"]["A_min_planck"]
    ax.axvline(a_min_292, color=ORANGE, lw=0.85, ls=":", label="A_min (W=292)")
    ax.axvline(a_min_411, color=BLUE, lw=0.85, ls="-.", label="A_min (W=411)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set(xlabel="Horizon area A / l_P^2", ylabel="Subdominance ratio", ylim=(1e-5, 5.0))
    ax.legend(frameon=False, fontsize=5.1, loc="lower left")

    for lbl, ax_i in zip(("a", "b", "c"), axes):
        ax_i.text(-0.15, 1.03, lbl, fontweight="bold", transform=ax_i.transAxes, ha="right")
    save_fig(fig, "fig1_horizon_page_h1")


def make_fig2_h2():
    h2 = read_res("h2")
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.65), layout="constrained")

    # Panel a: 5-point soft S^(0), S^(1), collinear, and BMS residuals vs 1e-12 gate & negative control
    ax = axes[0]
    cats = ["hhhhh", "hhh_gg", "hhh_psipsi", "hh_g_psipsi", "BMS/Coll", "NegCtrl"]
    s0_vals = [
        max(h2["soft_theorems"]["hhhhh"]["mhv"]["s0_rel_err"], h2["soft_theorems"]["hhhhh"]["split"]["s0_rel_err"]),
        max(h2["soft_theorems"]["hhh_gg"]["mhv"]["s0_rel_err"], h2["soft_theorems"]["hhh_gg"]["split"]["s0_rel_err"]),
        max(h2["soft_theorems"]["hhh_psipsi"]["mhv"]["s0_rel_err"], h2["soft_theorems"]["hhh_psipsi"]["split"]["s0_rel_err"]),
        max(h2["soft_theorems"]["hh_g_psipsi"]["mhv"]["soft_photon_s0_rel_err"], h2["soft_theorems"]["hh_g_psipsi"]["split"]["soft_photon_s0_rel_err"]),
        h2["double_soft_bms"]["opposite_helicity_bms_rel_err"],
        h2["negative_control"]["injected_soft_rel_err"],
    ]
    s1_vals = [
        max(h2["soft_theorems"]["hhhhh"]["mhv"]["s1_rel_err"], h2["soft_theorems"]["hhhhh"]["split"]["s1_rel_err"]),
        max(h2["soft_theorems"]["hhh_gg"]["mhv"]["s1_rel_err"], h2["soft_theorems"]["hhh_gg"]["split"]["s1_rel_err"]),
        max(h2["soft_theorems"]["hhh_psipsi"]["mhv"]["s1_rel_err"], h2["soft_theorems"]["hhh_psipsi"]["split"]["s1_rel_err"]),
        max(h2["soft_theorems"]["hh_g_psipsi"]["mhv"]["soft_graviton_s1_rel_err"], h2["soft_theorems"]["hh_g_psipsi"]["split"]["soft_graviton_s1_rel_err"]),
        max(
            h2["collinear_factorization"][s][h]["collinear_rel_err"]
            for s in ("hhhhh", "hhh_gg", "hhh_psipsi", "hh_g_psipsi")
            for h in ("mhv", "split")
        ),
        np.nan,
    ]
    x_pos = np.arange(len(cats))
    w = 0.36
    floor_v = 1e-22
    y0 = [max(v, floor_v) for v in s0_vals]
    y1 = [max(v, floor_v) if not np.isnan(v) else np.nan for v in s1_vals]
    ax.bar(x_pos[:5] - w / 2, y0[:5], width=w, color=BLUE, label="S^(0) / BMS")
    ax.bar(x_pos[:5] + w / 2, y1[:5], width=w, color=GREEN, label="S^(1) / Coll")
    ax.bar([x_pos[5]], [min(y0[5], 1e4)], width=0.5, color=VERMILION, label="Tampered ctrl")
    ax.axhline(1e-12, color=ORANGE, lw=0.95, ls="--", label="1e-12 gate")
    ax.set_yscale("log")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(["5h", "3h2g", "3h2f", "2hg2f", "BMS", "Ctrl"], fontsize=6.5)
    ax.set(ylabel="Max relative error", ylim=(1e-20, 1e5))
    ax.legend(frameon=False, fontsize=5.1, loc="upper left")

    # Panel b: Massive C^infty Regge partial-wave positive norms (n=1,2,3) vs negative control
    ax = axes[1]
    lvls = h2["massive_regge_factorization"]["levels"]
    for idx_l, (lvl, col) in enumerate(zip(lvls, (BLUE, GREEN, ORANGE))):
        n_v = lvl["n"]
        norms = lvl["pw_norms"][: 2 * n_v - 1]
        js = [4 + k for k in range(len(norms))]
        ax.plot(js, norms, color=col, marker="o", ms=3.8, lw=1.2, label=f"Level n={n_v} (M^2={n_v}u)")
    neg_n = h2["negative_control"]["injected_min_residue_norm"]
    ax.scatter([4], [neg_n], color=VERMILION, marker="x", s=32, zorder=5, label="Wrong-sign ctrl")
    ax.axhline(0.0, color=GRAY, lw=0.8, ls=":")
    ax.set(xlabel="Spin J (Wigner d^J_{4,4})", ylabel="Partial-wave residue norm", ylim=(-1.15, 1.15))
    ax.legend(frameon=False, fontsize=5.3, loc="lower right")

    # Panel c: Multi-Regge high-energy growth exponent < 2 across all 4 sectors
    ax = axes[2]
    mr = h2["multiregge"]
    es = np.array(mr["energies"])
    sec_styles = (
        ("hhhhh", BLUE, "o", "hhhhh"),
        ("hhh_gg", GREEN, "s", "hhh_gg"),
        ("hhh_psipsi", ORANGE, "^", "hhh_psipsi"),
        ("hh_g_psipsi", PURPLE, "d", "hh_g_psipsi"),
    )
    for sec, col, mk, lbl in sec_styles:
        cinf_m = np.array(mr[sec]["mhv"]["cinf_magnitudes"])
        gr_m = np.array(mr[sec]["mhv"]["gr_magnitudes"])
        exp_c = mr[sec]["mhv"]["cinf_regge_exponent"]
        ax.plot(es, cinf_m / cinf_m[0], color=col, marker=mk, ms=3.2, lw=1.15, label=f"{lbl} (a={exp_c:.2f})")
        if sec == "hhhhh":
            ax.plot(es, gr_m / gr_m[0], color=GRAY, lw=0.95, ls="--", label="GR tree (a=2.00)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([15, 25, 40, 65, 100])
    ax.set_xticklabels(["15", "25", "40", "65", "100"])
    ax.minorticks_off()
    ax.set(xlabel="Energy E / M", ylabel="Normalized |M_5(E) / M_5(15)|")
    ax.legend(frameon=False, fontsize=5.1, loc="upper left")

    for lbl, ax_i in zip(("a", "b", "c"), axes):
        ax_i.text(-0.15, 1.03, lbl, fontweight="bold", transform=ax_i.transAxes, ha="right")
    save_fig(fig, "fig2_5pt_cinf_factorization_h2")


def make_fig3_h3():
    h1 = read_res("h1")
    h3 = read_res("h3")
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.65), layout="constrained")

    # Panel a: Unified physical energy scale ladder (GeV) for W=292 vs W=411
    ax = axes[0]
    w292 = h3["ledgers"]["W_292"]
    w411 = h3["ledgers"]["W_411"]
    mp_gev = 2.43536e18
    m_smg_gev = 3.29e15
    names = ["M_SMG", "L_sp(411)", "L_sp(292)", "M_P", "s_BH^(1/2)\n(292)", "s_BH^(1/2)\n(411)"]
    vals = [
        m_smg_gev,
        w411["lambda_sp_GeV"],
        w292["lambda_sp_GeV"],
        mp_gev,
        w292["sqrt_s_BH_onset_M_P"] * mp_gev,
        w411["sqrt_s_BH_onset_M_P"] * mp_gev,
    ]
    cols = [GRAY, BLUE, ORANGE, GREEN, SKY, PURPLE]
    y_pos = np.arange(len(names))
    ax.barh(y_pos, [math.log10(v) for v in vals], color=cols, height=0.58)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(names, fontsize=6.5)
    ax.set(xlabel="log10(Scale / GeV)", xlim=(14.5, 24.5))
    for yp, v in zip(y_pos, vals):
        ax.text(math.log10(v) + 0.12, yp, f"{math.log10(v):.2f}", va="center", fontsize=5.8)

    # Panel b: Horizon cell & area budget comparison (W=292 vs W=411)
    ax = axes[1]
    metrics = ["a_cell\n(10^4 l_P^2)", "A_min\n(10^5 l_P^2)", "S_BH\n(10^5)", "Headroom\n(x 200ln2)"]
    v292 = [
        w292["a_cell_planck"] / 1e4,
        w292["A_min_planck"] / 1e5,
        w292["S_BH_at_A_min"] / 1e5,
        w292["headroom_vs_200ln2"] / 100.0,
    ]
    v411 = [
        w411["a_cell_planck"] / 1e4,
        w411["A_min_planck"] / 1e5,
        w411["S_BH_at_A_min"] / 1e5,
        w411["headroom_vs_200ln2"] / 100.0,
    ]
    xp = np.arange(len(metrics))
    bw = 0.35
    ax.bar(xp - bw / 2, v292, width=bw, color=ORANGE, label="SM48 (W=292)")
    ax.bar(xp + bw / 2, v411, width=bw, color=BLUE, label="C1a-N1 (W=411)")
    ax.set_xticks(xp)
    ax.set_xticklabels(["a_cell\n(1e4)", "A_min\n(1e5)", "S_BH\n(1e5)", "Headrm\n(100x)"], fontsize=6.2)
    ax.set(ylabel="Dimensionless scale value", ylim=(0.0, 14.5))
    ax.legend(frameon=False, fontsize=5.4, loc="upper left")

    # Panel c: Page-time fraction & monotonic coarse-grained GSL across evaporation
    ax = axes[2]
    traj = h1["page_curve_by_species"]["W_411"]["trajectory"]
    frac_t = np.linspace(0.0, 1.0, 100)
    # Semiclassical Schwarzschild S_BH(t)/S_0 = (1 - t/t_evap)^(2/3); Page time at (1 - t_P/t_ev)^(2/3) = 1/2
    s_bh_norm = (1.0 - frac_t) ** (2.0 / 3.0)
    s_qes_norm = np.minimum(s_bh_norm, 1.0 - s_bh_norm)
    f_page = w411["page_half_entropy_fraction"]
    ax.plot(frac_t, s_bh_norm, color=GRAY, lw=1.0, ls=":", label="S_BH(t)/S_0")
    ax.plot(frac_t, s_qes_norm, color=BLUE, lw=1.3, label="S_QES(t)/S_0")
    ax.axvline(f_page, color=VERMILION, lw=0.95, ls="--", label=f"t_Page/t_ev={f_page:.4f}")
    # Overlay normalized coarse-grained S_gen_coarse from W=411 Page trajectory
    t_steps = np.array([r["step"] / 8.0 for r in traj])
    s_gen_n = np.array([r["S_gen_coarse"] / traj[0]["S_gen_coarse"] for r in traj])
    ax.plot(t_steps, s_gen_n, color=GREEN, marker="o", ms=3.0, lw=1.1, label="S_gen,coarse/S_0")
    ax.set(xlabel="Normalized time t / t_evap", ylabel="Normalized entropy", ylim=(-0.05, 1.85))
    ax.legend(frameon=False, fontsize=5.1, loc="upper left")

    for lbl, ax_i in zip(("a", "b", "c"), axes):
        ax_i.text(-0.15, 1.03, lbl, fontweight="bold", transform=ax_i.transAxes, ha="right")
    save_fig(fig, "fig3_unified_scale_ledger_h3")


def main():
    make_fig1_h1()
    make_fig2_h2()
    make_fig3_h3()
    print(json.dumps({"rendered": ["fig1_horizon_page_h1", "fig2_5pt_cinf_factorization_h2", "fig3_unified_scale_ledger_h3"]}))


if __name__ == "__main__":
    main()
