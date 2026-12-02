"""Generate the 3 publication-quality Arial-only figure triplets for Wave 11 Pillar 2."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import pillar2_common as common


def configure_arial_matplotlib() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.edgecolor": "#222222",
            "axes.linewidth": 0.9,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.2,
            "xtick.labelsize": 8.2,
            "ytick.labelsize": 8.2,
            "legend.fontsize": 7.8,
            "figure.titlesize": 11.5,
            "figure.titleweight": "bold",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "text.parse_math": False,
            "axes.formatter.use_mathtext": False,
        }
    )


def plain_log_fmt(val: float, _pos: int) -> str:
    """Format log/symlog axis ticks cleanly in plain Arial without mathtext."""
    if val == 0:
        return "0"
    if val < 0:
        return "-" + plain_log_fmt(-val, _pos)
    exp = math.log10(val)
    if abs(exp - round(exp)) < 1e-6:
        e = int(round(exp))
        if -2 <= e <= 2:
            if e >= 0:
                return str(10**e)
            return f"{val:.{abs(e)}f}"
        return f"10^{e}"
    if 0.05 <= val < 10.0:
        return f"{val:g}"
    return f"{val:.1e}"


def save_triplet(fig: plt.Figure, out_dir: Path, stem: str) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        kwargs = {"dpi": 300} if ext == "png" else {}
        path = out_dir / f"{stem}.{ext}"
        fig.savefig(path, bbox_inches="tight", **kwargs)
        if ext == "svg":
            common.assert_no_forbidden_tokens(path.read_text(encoding="utf-8"), label=str(path))
    plt.close(fig)


def make_fig1(mod2a: dict, out_dir: Path) -> None:
    scaling = mod2a["spin2_scaling_comparison"]
    n_vals = np.array(scaling["s4_n_values"], dtype=float)
    s4_gaps = np.array(scaling["s4_spin2_gaps_R1"], dtype=float)
    s2xs2_gaps = np.array(scaling["s2xs2_matched_gaps_R1"], dtype=float)

    n_tan = np.array(
        [r["n"] for r in mod2a["s4_spectra_n1_to_3"] if r["tangent_spin2_35p_cov_R1"] is not None],
        dtype=float,
    )
    tan_gaps = np.array(
        [r["tangent_spin2_35p_cov_R1"] for r in mod2a["s4_spectra_n1_to_3"] if r["tangent_spin2_35p_cov_R1"] is not None],
        dtype=float,
    )

    supp = mod2a["d10_suppression_summary"]
    n_labels = [f"n={r['n']}\n(N={r['N']})" for r in supp]
    veff_d6 = np.array([abs(r["V_eff_D6_m0sq25"]) for r in supp], dtype=float)
    veff_d10 = np.array([abs(r["V_eff_D10_m0sq25"]) for r in supp], dtype=float)
    ratios = [r["suppression_ratio_D6_over_D10_m0sq25"] for r in supp]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7))
    fig.subplots_adjust(wspace=0.33)

    # Panel A: R=1 spin-2 gap scaling
    n_curve = np.linspace(1.0, 4.4, 120)
    ax1.loglog(n_curve, 8.0 / (n_curve * (n_curve + 4.0)), "-", color="#1f4e79", lw=1.9, label="S4_N quadrupole (2,0): 8/(n(n+4))")
    ax1.loglog(n_vals, s4_gaps, "o", color="#1f4e79", ms=6.5, zorder=5)

    n_tan_curve = np.linspace(2.0, 4.4, 80)
    ax1.loglog(n_tan_curve, 32.0 / (n_tan_curve * (n_tan_curve + 4.0)), "--", color="#6c3483", lw=1.6, label="S4_N tangent (2,2)=35': 32/(n(n+4))")
    ax1.loglog(n_tan, tan_gaps, "s", color="#6c3483", ms=6.0, zorder=5)

    ax1.loglog(n_curve, 4.0 / (n_curve * (n_curve + 2.0)), ":", color="#b94a00", lw=1.9, label="S2 x S2 (matched n+1): 4/(N-1)")
    ax1.loglog(n_vals, s2xs2_gaps, "^", color="#b94a00", ms=6.5, zorder=5)

    for xv, yv in zip(n_vals, s4_gaps):
        ax1.annotate(f"{yv:.3f}", xy=(xv, yv), xytext=(5, 4), textcoords="offset points", fontsize=7.5, color="#1f4e79")

    ax1.set_title("A. Fuzzy S4_N Spin-2 Gap Scaling at Fixed Radius R=1")
    ax1.set_xlabel("SO(5) Spinor Orbital Cutoff n  (Matrix Rank N = 4, 10, 20, 35)")
    ax1.set_ylabel("Lowest Spin-2 Hessian Eigenvalue (R=1)")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xticks(n_vals)
    ax1.set_xticklabels(["1\n(N=4)", "2\n(N=10)", "3\n(N=20)", "4\n(N=35)"])
    ax1.xaxis.set_minor_formatter(FuncFormatter(lambda _v, _p: ""))
    ax1.yaxis.set_major_formatter(FuncFormatter(plain_log_fmt))
    ax1.yaxis.set_minor_formatter(FuncFormatter(lambda _v, _p: ""))
    ax1.set_xlim(0.88, 4.7)
    ax1.set_ylim(0.10, 8.0)
    ax1.grid(True, which="both", ls="--", alpha=0.32)
    ax1.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94)
    ax1.text(
        0.04,
        0.96,
        f"Log-log slope vs n: {scaling['s4_log_gap_vs_log_n_slope']:.3f}\nMax err vs 8/(n(n+4)) <= 8.9e-16\nGauge zero modes: N^2 - 1 (exact)",
        transform=ax1.transAxes,
        va="top",
        fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f5f8fc", edgecolor="#bfd0e6"),
    )

    # Panel B: D=6 vs D=10 1-loop supertrace protection & V_eff suppression
    x = np.arange(len(supp))
    width = 0.34
    bars_d6 = ax2.bar(x - width / 2, veff_d6, width, color="#c0392b", alpha=0.88, label="D=6 (STr(M^4)/||F||^2 = +2.000)")
    bars_d10 = ax2.bar(x + width / 2, veff_d10, width, color="#1b7837", alpha=0.90, label="D=10 IKKT (STr(M^4,M^6) = 0)")
    ax2.set_yscale("log")
    ax2.set_ylim(2e-5, 1200.0)
    ax2.yaxis.set_major_formatter(FuncFormatter(plain_log_fmt))
    ax2.yaxis.set_minor_formatter(FuncFormatter(lambda _v, _p: ""))
    ax2.set_xticks(x)
    ax2.set_xticklabels(n_labels)
    ax2.set_ylabel("|V_eff^(1-loop)| at Mass Regulator m0^2 = 25")
    ax2.set_title("B. Unique D=10 1-Loop Supertrace Protection on S4_N")
    ax2.grid(True, axis="y", ls="--", alpha=0.32)
    ax2.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94)

    for idx, (b6, b10, ratio) in enumerate(zip(bars_d6, bars_d10, ratios)):
        y6 = b6.get_height()
        y10 = b10.get_height()
        ax2.text(b6.get_x() + b6.get_width() / 2, y6 * 1.22, f"{y6:.3f}", ha="center", va="bottom", fontsize=7.5, color="#8e241b", fontweight="bold")
        ax2.text(b10.get_x() + b10.get_width() / 2, y10 * 1.25, f"{y10:.2e}", ha="center", va="bottom", fontsize=7.2, color="#145a28")
        ax2.annotate(
            f"{ratio:.0f}x\nsuppr.",
            xy=(x[idx] + width / 2, y10 * 1.9),
            xytext=(x[idx] + width / 2, y6 * 0.55 if idx > 0 else 0.03),
            ha="center",
            fontsize=7.5,
            fontweight="bold",
            color="#1b7837",
            arrowprops=dict(arrowstyle="->", color="#1b7837", lw=0.9),
        )

    ax2.text(
        0.03,
        0.79,
        "D=10 exact cancellation on S4_N:\nSTr(M^0)=0, STr(M^2)=0\n|STr(M^4)| <= 1.8e-10, |STr(M^6)| <= 9.3e-9",
        transform=ax2.transAxes,
        va="top",
        fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f4fbf6", edgecolor="#b8dfc2"),
    )

    save_triplet(fig, out_dir, "fig1_s4_spin2_and_d10_supertrace")


def make_fig2(mod2a: dict, mod2b: dict, out_dir: Path) -> None:
    krein_rows = mod2a["lorentzian_finite_n_krein_audit"]
    semi = mod2a["semiclassical_so41_flrw_brst_audit"]
    cs_audit = mod2b["test1_chiral_6d_cs_induction_audit"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7))
    fig.subplots_adjust(wspace=0.30)

    # Panel A: Lorentzian Krein Ghost Audit
    labels = [f"S4 n={r['n']}\n(N={r['N']})" for r in krein_rows] + ["4D Spin-2\n(10 -> TT)", "4D Spin-1\n(null vs k^2=+1)"]
    raw_ghosts = [r["unconstrained_negative_control"]["n_neg_ghosts"] for r in krein_rows] + [
        semi["unconstrained_spin2_10comp"]["n_neg_ghosts"],
        1,
    ]
    brst_offshell = [r["constrained_V_L_inertia"]["n_neg"] for r in krein_rows] + [0, 0]
    phys_pos = [r["pure_spatial_TT_subspace"]["dim"] for r in krein_rows] + [
        semi["on_shell_spin2_brst_tt"]["n_physical_helicities"],
        semi["spin1_brst_checks"]["null_on_shell_4d"]["n_pos_physical"],
    ]

    x = np.arange(len(labels))
    w = 0.26
    ax1.bar(x - w, raw_ghosts, w, color="#c0392b", alpha=0.88, label="Unconstrained timelike ghosts (< 0)")
    ax1.bar(x, brst_offshell, w, color="#e67e22", alpha=0.88, label="V_L = ker(C_lor) off-shell spacelike ghosts")
    ax1.bar(x + w, phys_pos, w, color="#1f78b4", alpha=0.90, label="Physical positive-norm modes (G_kin = +1.0)")

    ax1.set_yscale("symlog", linthresh=2.0)
    ax1.set_ylim(0, 2.5e4)
    ax1.set_yticks([0, 1, 10, 100, 1000, 10000])
    ax1.yaxis.set_major_formatter(FuncFormatter(plain_log_fmt))
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=7.9)
    ax1.set_ylabel("Mode Count (symlog scale)")
    ax1.set_title("A. Lorentzian Krein Norm: Ghost Negative Control vs BRST")
    ax1.grid(True, axis="y", ls="--", alpha=0.32)
    ax1.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.5)

    for i, (g_raw, g_off, p_cnt) in enumerate(zip(raw_ghosts, brst_offshell, phys_pos)):
        ax1.text(x[i] - w, g_raw * 1.15 + 0.25 if g_raw > 2 else g_raw + 0.25, str(g_raw), ha="center", va="bottom", fontsize=7.2, color="#8e241b")
        ax1.text(x[i], g_off * 1.15 + 0.25 if g_off > 2 else g_off + 0.25, str(g_off), ha="center", va="bottom", fontsize=7.2, color="#9e5208")
        ax1.text(x[i] + w, p_cnt * 1.15 + 0.25 if p_cnt > 2 else p_cnt + 0.25, str(p_cnt), ha="center", va="bottom", fontsize=7.2, color="#144e78", fontweight="bold")

    ax1.text(
        0.97,
        0.73,
        "Sylvester inertia (n=1,2,3):\nn_neg(V_L) = n_pos(K_gh_Lor)\nSpatial TT G_kin = +1.0 (0 ghosts)\nOn-shell 4D spin-2: 2 TT, 0 ghosts\nH^4_n radial scalar: -R^2 (aux.)",
        transform=ax1.transAxes,
        ha="right",
        va="top",
        fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f5f8fc", edgecolor="#bfd0e6"),
    )

    # Panel B: Pure D=10 IKKT Pfaffian Phase / Emergent Myers CS Audit
    a_int = cs_audit["N6_X0_internal_VEV_chiral_6D"]["alpha_CS_ind_euc_phase_pf"]
    a_cpl = cs_audit["N6_X0_coupled_H_chiral_6D"]["alpha_CS_ind_euc_phase_pf"]
    a_s24 = cs_audit["N4_S2_4_X0_nonzero_6D_flux"]["alpha_CS_ind_euc_phase_pf"]
    curves = [
        ("N6_static_X0_0_chiral_6D", "Static X0=0 + chiral 6D flux (No-Go)", "#1f4e79", "o-"),
        ("N6_missing_X9_0_X0_int", "<10D chiral X9=0 + X0 != 0 (No-Go)", "#6c757d", "s--"),
        ("N6_commuting_6D_X0_int", "Commuting 6D + X0 != 0 (No-Go)", "#8e44ad", "d:"),
        ("N6_X0_internal_VEV_chiral_6D", f"X0_int != 0 + 6D flux (alpha_CS = {a_int:+.2f})", "#1b7837", "^-"),
        ("N6_X0_coupled_H_chiral_6D", f"X0_coupled != 0 + 6D flux (alpha_CS = {a_cpl:+.2f})", "#d95f02", "v-"),
        ("N4_S2_4_X0_nonzero_6D_flux", f"S2_4 + X0 != 0 + 6D flux (alpha_CS = {a_s24:+.2f})", "#c0392b", "P-"),
    ]
    for key, label, color, fmt in curves:
        rows = cs_audit[key]["sweep_rows"]
        lams = np.array([r["lam"] for r in rows], dtype=float)
        phases = np.array([r["phase_im_log_pf"] for r in rows], dtype=float)
        ax2.plot(lams, phases, fmt, color=color, lw=1.6, ms=4.5, label=label)

    ax2.axhline(0.0, color="#333333", lw=0.8, ls="-")
    ax2.axvline(0.0, color="#333333", lw=0.8, ls="-")
    ax2.set_title("B. Pure D=10 IKKT Pfaffian Phase Im log Pf(D_F) vs Scale lam")
    ax2.set_xlabel("3D Spatial Background Scaling Factor lam  (X_a -> lam * X_a)")
    ax2.set_ylabel("Tracked Pfaffian Phase  Im log Pf(D_F)  [rad]")
    ax2.set_xlim(-0.16, 0.16)
    ax2.set_ylim(-1.82, 1.82)
    ax2.grid(True, ls="--", alpha=0.32)
    ax2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.1)
    ax2.text(
        0.03,
        0.04,
        "Conjugation No-Go: Pf(X0,-Xa,XI) = Pf(-X0,Xa,XI) = Pf^*\n"
        "=> Real |Pf| is strictly even in X_a (zero Euclidean V_eff cubic)\n"
        "=> Static X0=0, <10D, commuting 6D, N=2,3 all yield alpha_CS = 0\n"
        "Gate 0 3D PV control: c3 = 0.37500 vs 0.375 (8.7e-6 err)",
        transform=ax2.transAxes,
        va="bottom",
        fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff9f2", edgecolor="#e6c8a8"),
    )

    save_triplet(fig, out_dir, "fig2_lorentzian_ghost_audit_and_induced_cs")


def make_fig3(mod2b: dict, mod2c: dict, out_dir: Path) -> None:
    gn = mod2b["test2_one_loop_emergent_gn"]
    fuzzy6 = gn["fuzzy_6d_compactifications"]
    landau = gn["magnetized_t6_landau_tower"]
    a1 = gn["heat_kernel_a1_coefficients"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7))
    fig.subplots_adjust(wspace=0.32)

    # Panel A: 1-loop induced 1/(16 pi G_N^ind) at UV-finite conformal xi=1/6 + inset of a_1 weights
    non_ctrl = [r for r in fuzzy6 if r["label"] != "Commuting_diag_N4_control"]
    ctrl = [r for r in fuzzy6 if r["label"] == "Commuting_diag_N4_control"][0]

    bar_labels = [
        "S2_2 x S2_2\n(N=4, d=15)",
        "S2_2 x S2_3\n(N=6, d=35)",
        "S2_3 x S2_3\n(N=9, d=80)",
        "Mag. T^6\nLandau tower",
        "Commuting\nN=4 (ctrl)",
    ]
    jensen_vals = [r["inv16piGN_xi16_analytic_jensen"] * 1e3 for r in non_ctrl] + [
        landau["inv16piGN_xi16_landau"] * 1e3,
        abs(ctrl["inv16piGN_xi16_analytic_jensen"]) * 1e3,
    ]
    quad_vals = [r["inv16piGN_xi16_quad_Lam1000"] * 1e3 for r in non_ctrl] + [
        np.nan,
        ctrl["inv16piGN_xi16_quad_Lam1000"] * 1e3,
    ]

    x = np.arange(len(bar_labels))
    w = 0.35
    b1 = ax1.bar(
        x - w / 2,
        jensen_vals,
        w,
        color=["#1b7837", "#1b7837", "#1b7837", "#2c7fb8", "#7f8c8d"],
        alpha=0.90,
        label="Jensen / Landau (xi=1/6)",
    )
    valid_q = [i for i, v in enumerate(quad_vals) if not np.isnan(v)]
    ax1.bar(
        x[valid_q] + w / 2,
        [quad_vals[i] for i in valid_q],
        w,
        color="#74c476",
        edgecolor="#1b7837",
        lw=0.8,
        label="Schwinger quad (Lam^2=1e3)",
    )

    ax1.axhline(0.0, color="#222222", lw=0.8)
    ax1.set_xticks(x)
    ax1.set_xticklabels(bar_labels, fontsize=7.8)
    ax1.set_ylabel("Induced 1 / (16 pi G_N^ind M_KK^2)  [x 10^-3]")
    ax1.set_title("A. Emergent 4D Newton Constant G_N^ind > 0 (UV-Finite xi=1/6)")
    ax1.set_ylim(0.0, 62.0)
    ax1.grid(True, axis="y", ls="--", alpha=0.32)
    ax1.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.4)

    for i, bar in enumerate(b1):
        val = jensen_vals[i]
        txt = f"{val:.2f}" if i < 4 else "1.8e-13"
        ax1.text(bar.get_x() + bar.get_width() / 2, val + 0.8, txt, ha="center", va="bottom", fontsize=7.4, fontweight="bold" if i < 4 else "normal")

    # Small inset cleanly to the right of the legend and above all bar labels
    inset = ax1.inset_axes([0.56, 0.58, 0.42, 0.33])
    a1_names = ["G+gh", "MW", "Scal.", "xi=0", "xi=1/6"]
    a1_vals = [
        a1["gauge_vector_plus_2ghosts"],
        a1["mw_10d_spinor_4weyl"],
        a1["scalar_minimal_xi0"],
        a1["total_10d_ikkt_multiplet_xi0"],
        a1["total_10d_ikkt_multiplet_xi16"],
    ]
    a1_cols = ["#c0392b", "#1f4e79", "#2980b9", "#1b7837", "#7f8c8d"]
    inset.bar(np.arange(len(a1_names)), a1_vals, color=a1_cols, width=0.58)
    inset.axhline(0.0, color="#222222", lw=0.7)
    inset.set_xticks(np.arange(len(a1_names)))
    inset.set_xticklabels(a1_names, fontsize=6.4)
    inset.set_yticks([-0.67, 0.0, 0.67, 1.0])
    inset.set_yticklabels(["-2/3", "0", "+2/3", "+1"], fontsize=6.4)
    inset.set_title("Heat-kernel a_1 weights (G_N^-1)", fontsize=7.0, pad=2)
    inset.grid(True, axis="y", ls=":", alpha=0.4)

    # Panel B: DOF scaling bulk S4_n vs 2D horizon S2_{n+1} and X_5=0 equatorial slice
    rows_2c = mod2c["dof_scaling_table"]
    cosmo = mod2c["cosmological_paper2_and_nds_comparison"]
    exps = cosmo["fitted_asymptotic_exponents_n200_to_3200"]

    n_arr = np.array([r["n"] for r in rows_2c], dtype=float)
    end_s4 = np.array([r["dim_End_S4"] for r in rows_2c], dtype=float)
    hilb_s4 = np.array([r["dim_H_S4"] for r in rows_2c], dtype=float)
    end_s2 = np.array([r["dim_End_S2_hor"] for r in rows_2c], dtype=float)
    eq_slice = np.array([r["dim_slice_equator_S4"] for r in rows_2c], dtype=float)

    ax2.loglog(n_arr, end_s4, "o-", color="#c0392b", lw=1.7, ms=4.5, label=f"S4_n bulk End(H_n) ~ n^6/36 (slope {exps['dim_End_S4_exponent']:.2f})")
    ax2.loglog(n_arr, hilb_s4, "s-", color="#1f4e79", lw=1.7, ms=4.5, label=f"S4_n bulk dim H_n ~ n^3/6 (slope {exps['dim_H_S4_exponent']:.2f})")
    ax2.loglog(n_arr, end_s2, "^-", color="#1b7837", lw=1.8, ms=5.0, label=f"Embedded 2D S2_(n+1) End ~ n^2 (slope {exps['dim_End_S2_horizon_exponent']:.2f})")
    ax2.loglog(n_arr, eq_slice, "d--", color="#d95f02", lw=1.6, ms=4.5, label=f"Fixed-X5 equator slice ~ n^2/4 (slope {exps['dim_equator_slice_S4_exponent']:.2f})")

    ax2.set_title("B. Covariant S4_n Bulk (n^3, n^6) vs 2D Horizon Area Law (n^2)")
    ax2.set_xlabel("Orbital Cutoff Quantum Number n")
    ax2.set_ylabel("Hilbert / Matrix Operator Dimension")
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.xaxis.set_major_formatter(FuncFormatter(plain_log_fmt))
    ax2.xaxis.set_minor_formatter(FuncFormatter(lambda _v, _p: ""))
    ax2.yaxis.set_major_formatter(FuncFormatter(plain_log_fmt))
    ax2.yaxis.set_minor_formatter(FuncFormatter(lambda _v, _p: ""))
    ax2.set_xlim(0.9, 170)
    ax2.set_ylim(1.0, 1e13)
    ax2.grid(True, which="both", ls="--", alpha=0.32)
    ax2.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.3)

    reg_a = cosmo["regime_A_n_eq_R_dS_over_lP"]
    reg_b = cosmo["regime_B_dim_H_eq_N_dS_holographic_matrix"]
    ax2.text(
        0.03,
        0.72,
        f"Cosmological Regimes (R_dS/l_P = 1.02e61):\n"
        f"A (n=R_dS/l_P): S2_hor End = 1.04e122 ({reg_a['ratio_S2_horizon_End_to_N_punc']:.3f} N_punc)\n"
        f"   S4 bulk End = 10^{reg_a['log10_S4_bulk_dim_End_n6_over_36']:.1f} (+{reg_a['log10_S4_bulk_End_excess_over_k_dS']:.1f} dec > k_dS)\n"
        f"B (dim H_n = N_dS = 3.45e61): n_bulk = {reg_b['n_bulk_for_dim_H_eq_N_dS']:.2e},\n"
        f"   L_nc/l_P = {reg_b['implied_L_nc_R_over_sqrt_n_lP']:.2e} (step {reg_b['orbital_step_spacing_R_over_n_lP']:.2e}), End=k_dS",
        transform=ax2.transAxes,
        va="top",
        fontsize=6.9,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f5f8fc", edgecolor="#bfd0e6"),
    )

    save_triplet(fig, out_dir, "fig3_emergent_gn_and_horizon_dof_scaling")


def main() -> None:
    configure_arial_matplotlib()
    mod2a = json.loads((THIS_DIR / "module2a_results.json").read_text(encoding="utf-8"))
    mod2b = json.loads((THIS_DIR / "module2b_results.json").read_text(encoding="utf-8"))
    mod2c = json.loads((THIS_DIR / "module2c_results.json").read_text(encoding="utf-8"))
    out_dir = THIS_DIR / "figures"

    make_fig1(mod2a, out_dir)
    make_fig2(mod2a, mod2b, out_dir)
    make_fig3(mod2b, mod2c, out_dir)

    common.append_decision(
        phase="figures",
        decision="Generated 3 Arial-only figure triplets in figures/",
        why="Visualize S4 spin-2 scaling & D=10 protection, Lorentzian BRST & CS no-go, and emergent G_N > 0 & n^3 vs n^2 DOF scaling",
        evidence="figures/fig1..fig3.{png,pdf,svg}",
        result="3 triplets saved as 300-dpi PNG, PDF, and SVG with plain-Arial FuncFormatter ticks",
    )
    print("Generated 3 figure triplets in", out_dir)


if __name__ == "__main__":
    main()
