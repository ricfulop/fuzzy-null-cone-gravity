#!/usr/bin/env python3
"""Wave 13 Track 1 figures: four multi-panel figures built only from the module JSON outputs.

Every figure is written as a 300-dpi PNG, an SVG (text kept as text) and a PDF with embedded
TrueType Arial; ``track1_common.save_fig_triplet`` refuses any PDF whose fonts are not exactly
ArialMT / Arial-BoldMT and any SVG containing a dollar sign (mathtext).
"""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any, Dict, List

PKG_DIR = Path(__file__).resolve().parent
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

import track1_common as tc  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import NullLocator  # noqa: E402

OI = {"black": "#000000", "orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73", "yellow": "#F0E442",
      "blue": "#0072B2", "vermillion": "#D55E00", "purple": "#CC79A7", "grey": "#666666"}
WIDTH, HEIGHT = 7.4, 4.9


def _letter(ax: Any, s: str) -> None:
    ax.text(-0.2, 1.06, s, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom", ha="left")


def _floor(v: float, eps: float = 1e-17) -> float:
    return max(abs(float(v)), eps)


def _load(name: str) -> Dict[str, Any]:
    return tc.load_json_strict(PKG_DIR / name)


def _fmt_log(v: float, _pos: Any = None) -> str:
    """Plain-text log tick label (matplotlib's default log labels are mathtext)."""
    if v <= 0 or not math.isfinite(v):
        return ""
    e = math.log10(v)
    if abs(e - round(e)) < 1e-9:
        e = int(round(e))
        return f"{v:g}" if -2 <= e <= 3 else f"1e{e}"
    return f"{v:g}"


def _fmt_symlog(v: float, _pos: Any = None) -> str:
    if v == 0:
        return "0"
    s = "-" if v < 0 else ""
    return s + _fmt_log(abs(v))


def _plain_ticks(fig: Any) -> Any:
    """Replace every log/symlog tick formatter by plain text so no mathtext reaches PDF or SVG."""
    from matplotlib.ticker import FuncFormatter, NullFormatter
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            sc = axis.get_scale()
            if sc == "log":
                axis.set_major_formatter(FuncFormatter(_fmt_log))
                axis.set_minor_formatter(NullFormatter())
            elif sc == "symlog":
                axis.set_major_formatter(FuncFormatter(_fmt_symlog))
                axis.set_minor_formatter(NullFormatter())
    return fig


def _save(fig: Any, stem: str) -> Dict[str, Any]:
    return tc.save_fig_triplet(_plain_ticks(fig), stem)


# ----------------------------------------------------------------------------------------------
# Figure 1: spin-2 common Galerkin-Gaunt action
# ----------------------------------------------------------------------------------------------
def figure1() -> Dict[str, Any]:
    d = _load("module1_results.json")
    fig, axs = plt.subplots(2, 3, figsize=(WIDTH, HEIGHT), constrained_layout=True)
    ax = axs[0, 0]
    ex = d["spin2_exact_channel_examples"]
    labels = ["2Y20\nL=2", "2Y22\nL=2", "2Y20+i 2Y30\nL=3", "2Y20\nL=4"][: len(ex)]
    x = np.arange(len(ex))
    s0 = [r["relative_missing_spin0_float"] for r in ex]
    s4 = [r["relative_missing_spin4_float"] for r in ex]
    ax.bar(x - 0.19, s0, 0.36, color=OI["blue"], label="spin-0 channel")
    ax.bar(x + 0.19, s4, 0.36, color=OI["vermillion"], label="spin-4 channel")
    for xi, r in zip(x, ex):
        ax.text(xi - 0.19, r["relative_missing_spin0_float"] + 0.03, r["relative_missing_spin0"], ha="center",
                fontsize=6.5, rotation=90, va="bottom")
    ax.text(x[-1] + 0.19, 0.03, "0", ha="center", fontsize=6.5, rotation=90, va="bottom")
    ax.set_xticks(x, labels, fontsize=6.4)
    ax.set_ylim(0, 1.6)
    ax.set_ylabel("missing fraction, repeated projection")
    ax.text(0.02, 0.97, "complete Gaunt: 0 in both channels", transform=ax.transAxes, fontsize=7, va="top")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.9), frameon=False)
    _letter(ax, "a")

    rows = d["spin2_numeric_L_scan"]["rows"]
    L = [r["L"] for r in rows]
    ax = axs[0, 1]
    ax.semilogy(L, [_floor(r["rel_defect_spin0"]) for r in rows], "o-", ms=3, color=OI["blue"],
                label="spin-0 defect (proj.)")
    ax.semilogy(L, [_floor(r["rel_defect_spin4"]) for r in rows], "s-", ms=3, color=OI["vermillion"],
                label="spin-4 defect (proj.)")
    ax.semilogy(L, [_floor(r["complete_err_vs_ref"]) for r in rows], "^-", ms=3, color=OI["green"],
                label="complete vs L=26")
    ax.semilogy(L, [_floor(r["projected_spin0_err_vs_ref"]) for r in rows], "v--", ms=3, color=OI["grey"],
                label="projected vs L=26")
    ax.set_xlabel("angular band L")
    ax.set_ylabel("relative quartic error")
    ax.legend(frameon=False, fontsize=6.4, loc="lower left")
    _letter(ax, "b")

    ax = axs[0, 2]
    ax.semilogy(L, [_floor(r["W3_finite_L"]) for r in rows], "o-", ms=3, color=OI["blue"], label="|W3| at band L")
    ax.semilogy(L, [_floor(r["Q_flux3"]) for r in rows], "x", ms=5, color=OI["orange"], label="|Q-flux|")
    ax.semilogy(L, [_floor(r["W3_plus_flux3"]) for r in rows], "s-", ms=3, color=OI["green"], label="|W3 + Q-flux|")
    ax.semilogy(L, [_floor(r["W3_continuum"]) for r in rows], "^:", ms=3, color=OI["grey"], label="|W3| continuum")
    ax.set_xlabel("angular band L")
    ax.set_ylabel("third-order Ward residual")
    ax.legend(frameon=False, fontsize=6.4, loc="center left", bbox_to_anchor=(0.0, 0.42))
    _letter(ax, "c")

    ax = axs[1, 0]
    ax.semilogy(L, [_floor(r["closure_defect_norm"]) for r in rows], "o-", ms=3, color=OI["purple"],
                label="projected closure defect")
    ax.semilogy(L, [_floor(r["closure_defect_plus_flux_norm"]) for r in rows], "s-", ms=3, color=OI["green"],
                label="defect + Q-flux")
    ax.set_xlabel("angular band L")
    ax.set_ylabel("norm of [A1, A2] defect")
    ax.legend(frameon=False, fontsize=7, loc="lower left", bbox_to_anchor=(0.0, 0.2))
    _letter(ax, "d")

    ax = axs[1, 1]
    tw = d["corner_area_functional_tower"]
    eps = [r["eps"] for r in tw["rows"]]
    ax.loglog(eps, [r["complete_tower_err"] for r in tw["rows"]], "o-", color=OI["green"],
              label=f"complete, slope {tw['loglog_slope_complete_tower_err']:.2f}")
    ax.loglog(eps, [r["projected_tower_err"] for r in tw["rows"]], "s-", color=OI["vermillion"],
              label=f"projected, slope {tw['loglog_slope_projected_tower_err']:.2f}")
    ax.set_xlabel("corner amplitude ε")
    ax.set_xticks(eps)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_ylabel("area functional error")
    ax.legend(frameon=False, fontsize=7, loc="lower right")
    _letter(ax, "e")

    ax = axs[1, 2]
    ch = d["spin2_exact_diffeomorphism_checks"]
    names = ["trace-free\nonly", "rotation", "full\ntensor", "full, wrong\nsign"]
    vals = [ch["tracefree_only_closure_obstruction_max_abs"], ch["rotation_closure_on_sigma_alone_max_abs"],
            ch["full_tensor_closure_max_abs"], ch["full_tensor_closure_wrong_sign_max_abs"]]
    cols = [OI["orange"], OI["green"], OI["green"], OI["vermillion"]]
    ax.bar(np.arange(4), [max(v, 1e-16) for v in vals], color=cols)
    ax.set_yscale("log")
    ax.set_ylim(1e-17, 1e2)
    for i, v in enumerate(vals):
        ax.text(i, max(v, 1e-16) * 2.5, "0 (exact)" if v == 0 else f"{v:.3g}", ha="center", fontsize=7)
    ax.set_xticks(np.arange(4), names, fontsize=7)
    ax.set_ylabel("max |closure residual|")
    _letter(ax, "f")
    return _save(fig, "fig1_spin2_common_regulator")


# ----------------------------------------------------------------------------------------------
# Figure 2: helicity amplitudes, crossing and dispersive positivity
# ----------------------------------------------------------------------------------------------
def _sdp_state(entry: Any) -> int:
    """0 feasible, 1 Farkas-infeasible, 2 unbounded, 3 inconclusive, 4 not applicable."""
    if entry is None:
        return 4
    if "feasible" in entry:
        return 0 if entry["feasible"] else 1
    st = entry.get("status", "")
    if st in ("Solved", "AlmostSolved"):
        return 0
    if st == "DualInfeasible":
        return 2
    return 3


def figure2() -> Dict[str, Any]:
    d = _load("module2_results.json")
    fig, axs = plt.subplots(2, 3, figsize=(WIDTH, HEIGHT), constrained_layout=True)
    ax = axs[0, 0]
    cols = [OI["blue"], OI["orange"], OI["green"]]
    for r, c in zip(d["lehmann"]["rows"], cols):
        Ls = sorted(int(k) for k in r["errors_by_L"])
        es = [r["errors_by_L"][str(k)] for k in Ls]
        keep = [(Lk, e) for Lk, e in zip(Ls, es) if e > 1e-13]
        ax.semilogy([k for k, _ in keep], [e for _, e in keep], "o", ms=2.5, color=c,
                    label=f"μ²/s = {r['mu2_over_s']:g}")
        L0, e0 = keep[len(keep) // 3]
        xx = np.array([keep[0][0], keep[-1][0]])
        ax.semilogy(xx, e0 * np.exp(r["predicted_dlog_err_dL"] * (xx - L0)), "-", lw=0.8, color=c)
    ax.set_xlabel("partial-wave cutoff L")
    ax.set_ylabel("|M_L - M| at z = 0.5")
    ax.legend(frameon=False, fontsize=6.6, loc="upper right", handletextpad=0.3, title="lines: predicted rate",
              title_fontsize=6.2)
    _letter(ax, "a")

    ax = axs[0, 1]
    q = d["optical"]["q_deformed"]
    ks = [r["k"] for r in q]
    ax.loglog(ks, [r["optical_identity_rel_defect"] for r in q], "o-", ms=7, mfc="none", mew=1.4,
              color=OI["purple"], label="U_q weights, L = 64")
    ax.loglog(ks, [r["unitary_truncation_identity_rel_defect"] for r in q], "s--", ms=3.5, color=OI["orange"],
              label="unitary truncation\n2J+1 ≤ k+1")
    ax.axhline(d["optical"]["max_rel_identity_err"], color=OI["green"], lw=1.0, ls=":")
    ax.text(ks[0], d["optical"]["max_rel_identity_err"] * 3, "classical cutoff L, all L", fontsize=6.8,
            color=OI["green"])
    ax.set_xlabel("level k")
    ax.set_ylabel("optical-identity relative defect")
    ax.set_ylim(1e-13, 1)
    ax.legend(frameon=False, fontsize=6.6, loc="center")
    _letter(ax, "b")

    ax = axs[0, 2]
    ws = d["optical"]["wrong_sign_rows"]
    s = [r["s"] for r in ws]
    ax.plot(s, [r["ImM1_forward"] for r in ws], "-", color=OI["blue"], label="physical sign")
    ax.plot(s, [r["ImM1_forward_wrong_sign"] for r in ws], "--", color=OI["vermillion"], label="wrong-sign PV")
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=1.0)
    ax.axvline(d["optical"]["wrong_sign_s_pv"], color=OI["grey"], lw=0.8, ls=":")
    ax.axhline(0.0, color="black", lw=0.6)
    ax.set_xlabel("s / s_ref")
    ax.set_ylabel("Im M(s, t=0), one loop")
    ax.legend(frameon=False, fontsize=6.8, loc="lower left", handlelength=1.4)
    _letter(ax, "c")

    ax = axs[1, 0]
    ap = d["all_plus"]["rows"]
    lab = [str(r["L"]) for r in ap]
    st = [0.0 if r["s_t_crossing_residual"] == "0" else 1.0 for r in ap]
    ax.bar(np.arange(len(ap)), st, color=[OI["vermillion"] if v else OI["green"] for v in st])
    for i, r in enumerate(ap):
        if not st[i]:
            ax.text(i, 0.04, "0", ha="center", fontsize=6.5)
    broken = [i for i in range(len(ap)) if st[i]]
    if broken:
        ax.text(0.5 * (broken[0] + broken[-1]), 1.05, "defect 5(s²-t²)/3", ha="center", fontsize=6.8)
    ax.set_xticks(np.arange(len(ap)), lab)
    ax.set_ylim(0, 1.35)
    ax.set_yticks([0, 1], ["exact", "broken"])
    ax.set_xlabel("partial-wave cutoff L, all-plus sector")
    ax.set_ylabel("s-t crossing")
    _letter(ax, "d")

    ax = axs[1, 1]
    sdp = d["dispersive_sdp"]
    rows_lab: List[str] = []
    grid: List[List[int]] = []
    base = sdp["baseline_full_system"]
    rows_lab.append("Wave 12 baseline")
    grid.append([_sdp_state(base["pole"]), _sdp_state(base["inverted_pole"]), _sdp_state(base["a3sq_max"])])
    lsc = sdp["L_scan"]
    rows_lab.append(f"no tail, L={lsc[0]['L']}..{lsc[-1]['L']}")
    grid.append([max(_sdp_state(r["pole"]) for r in lsc), max(_sdp_state(r["inverted_pole"]) for r in lsc), 4])
    for r in sdp["q_deformed"]:
        rows_lab.append(f"U_q k={r['k']}")
        grid.append([_sdp_state(r["pole"]), _sdp_state(r["inverted_pole"]),
                     _sdp_state(r.get("a3sq_max")) if r["pole"]["feasible"] else 4])
    for r in sdp["wrong_sign_pv"]:
        rows_lab.append(f"PV m²={r['m2_PV']:g}")
        grid.append([_sdp_state(r["pole"]), _sdp_state(r["inverted_pole"]), _sdp_state(r["a3sq_max"])])
    cmap = ListedColormap([OI["green"], OI["vermillion"], OI["orange"], "#BBBBBB", "#F2F2F2"])
    ax.imshow(np.array(grid), cmap=cmap, vmin=-0.5, vmax=4.5, aspect="auto")
    ax.set_xticks([0, 1, 2], ["pole", "inverted\npole", "max a3²"], fontsize=7)
    ax.set_yticks(np.arange(len(rows_lab)), rows_lab, fontsize=6.6)
    ax.tick_params(length=0)
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
    handles = [Patch(color=OI["green"], label="feasible / bounded"), Patch(color=OI["vermillion"], label="Farkas infeasible"),
               Patch(color=OI["orange"], label="unbounded"), Patch(color="#BBBBBB", label="inconclusive"),
               Patch(color="#F2F2F2", label="not run")]
    ax.legend(handles=handles, frameon=False, fontsize=6.0, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    _letter(ax, "e")

    ax = axs[1, 2]
    hs = d["helicity_soc"]["rows"]
    lab = [str(r["k"]) if r["k"] != "classical" else "classical" for r in hs]
    xx = np.arange(len(hs))
    ax.semilogy(xx, [math.sqrt(r["a3sq"]) for r in hs], "o-", ms=7, mfc="none", mew=1.4, color=OI["blue"],
                label="sqrt(a3sq)")
    ax.semilogy(xx, [abs(r["a3"]) for r in hs], "s-", color=OI["orange"], label="|a3|")
    ax.semilogy(xx, [r["min_eig_S"] for r in hs], "^-", ms=3.5, color=OI["green"], label="min eig of helicity matrix")
    ax.set_xticks(xx, lab, fontsize=6.6, rotation=30)
    ax.set_xlabel("U_q level k")
    ax.set_ylabel("helicity-sector moment")
    ax.legend(frameon=False, fontsize=6.8, loc="center left")
    _letter(ax, "f")
    return _save(fig, "fig2_amplitudes_crossing_positivity")


# ----------------------------------------------------------------------------------------------
# Figure 3: pulled-back corner states and corner-algebra closure
# ----------------------------------------------------------------------------------------------
def figure3() -> Dict[str, Any]:
    d = _load("module3_results.json")
    fig, axs = plt.subplots(2, 3, figsize=(WIDTH, HEIGHT), constrained_layout=True)
    ax = axs[0, 0]
    sh = d["shear_spectra_regulated"]
    ax.plot([2, 30], [4.0 / 3.0, 4.0 / 3.0], "-", color=OI["black"], lw=1.2, label="exact 4/3, l ≥ 2")
    ax.plot([0, 1], [0, 0], "D", color=OI["black"], ms=4, label="exact 0, l = 0, 1")
    for e, c in zip(sh["eps_list"], [OI["sky"], OI["blue"], OI["purple"]]):
        rr = [r for r in sh["rows"] if r["eps_over_R"] == e]
        ax.plot([r["l"] for r in rr], [r["C_nn"] for r in rr], "o", ms=3, color=c, label=f"regulated, ε/R = {e:g}")
    neg = d["scalar_mode_negative_control"]["rows"][-1]
    ax.set_xlabel("multipole l")
    ax.set_ylabel("C_l^nn R²/G (area density)")
    ax.set_ylim(-0.1, 1.6)
    ax.set_xlim(-0.8, 31)
    ax.text(0.98, 0.04, f"trace-mode control: C_0 = {neg['C_nn_l0_to_4_physical_sign'][0]:.1f}\n"
            f"at ε/R = {neg['eps_over_R']:g} (log-divergent)", transform=ax.transAxes, ha="right", fontsize=6.4)
    ax.legend(frameon=False, fontsize=6.3, loc="center right", bbox_to_anchor=(1.0, 0.5))
    _letter(ax, "a")

    ax = axs[0, 1]
    had = d["pulled_back_area_spectrum"]["position_space_hadamard_check"]
    g = np.linspace(0.03, 1.0, 300)
    ax.plot(g, -(16.0 / 3.0) * (1 + 3 * np.cos(np.pi * g)) / (4 * np.pi), "-", color=OI["blue"],
            label="flat spectrum, l ≥ 2")
    ax.plot([r["gamma_over_pi"] for r in had], [r["direct_G_over_R2"] for r in had], "o", color=OI["vermillion"],
            ms=4, label="direct TT Wightman")
    ax.axhline(0, color="black", lw=0.5)
    ax.set_xlabel("angular separation γ/π")
    ax.set_ylabel("<h_rr h_rr> R²/G")
    ax.legend(frameon=False, fontsize=6.8, loc="upper left")
    _letter(ax, "b")

    ax = axs[0, 2]
    caps = d["pulled_back_area_spectrum"]["cap_area_variance"]
    a = np.linspace(0.002, 1.0, 400) * np.pi
    om = 2 * np.pi * (1 - np.cos(a))
    closed = (4.0 / 3.0) * (om - om ** 2 / (4 * np.pi) - 0.75 * np.pi * np.sin(a) ** 4)
    ax.plot(a / np.pi, closed, "-", color=OI["black"], label="exact pullback")
    small = a / np.pi <= 0.17
    ax.plot(a[small] / np.pi, (4.0 / 3.0) * om[small], ":", color=OI["grey"], label="white noise")
    for Lsel, c in ((4, OI["sky"]), (16, OI["blue"])):
        xs, ys = [], []
        for cp in caps:
            if Lsel in cp["band_L"]:
                xs.append(cp["alpha_over_pi"])
                ys.append(cp["band_L_partial_sum_over_GR2"][cp["band_L"].index(Lsel)])
        ax.plot(xs, ys, "o", ms=3.5, color=c, label=f"band L = {Lsel}")
    w10 = d["wave10_comparison"]
    w10_full = w10["mean_ratio_to_hemisphere"] * math.pi / 3.0
    ax.plot([1.0], [w10_full], "*", ms=9, color=OI["vermillion"], label="Wave 10 monopole")
    ax.set_ylim(0, 2.45)
    ax.set_xlabel("cap half-angle α/π")
    ax.set_ylabel("Var(δA_cap) / (G R²)")
    ax.legend(frameon=False, fontsize=6.2, loc="upper center", ncol=2, columnspacing=0.8, handletextpad=0.4,
              handlelength=1.5)
    _letter(ax, "c")

    ax = axs[1, 0]
    sy = d["area_expansion_symplectic_spectrum"]
    ls = [r["l"] for r in sy["rows"]]
    ax.plot(ls, [r["nu"] for r in sy["rows"]], "o-", ms=3, color=OI["blue"], label="ν_l (exact)")
    ax.axhline(sy["nu_large_l"], color=OI["orange"], ls="--", lw=1.0, label="sqrt(32/(3π²)) = 1.0396")
    ax.axhline(1.0, color=OI["grey"], ls=":", lw=1.0, label="pure state")
    ax.set_xlabel("multipole l")
    ax.set_ylabel("symplectic eigenvalue of (n, κ)")
    ax.set_ylim(0.98, 1.16)
    ax.legend(frameon=False, fontsize=6.8, loc="upper right")
    _letter(ax, "d")

    ax = axs[1, 1]
    ent = sy["band_L_corner_entropy"]
    ax.plot([e["L"] for e in ent], [e["S_over_(L+1)^2"] for e in ent], "o-", color=OI["purple"],
            label="S_L / (L+1)²")
    ax.axhline(sy["entropy_per_mode_large_l_nats"], color=OI["orange"], ls="--", lw=1.0,
               label=f"S(ν_∞) = {sy['entropy_per_mode_large_l_nats']:.4f} nats")
    ax.set_xlabel("angular band L")
    ax.set_ylabel("corner entropy per mode (nats)")
    ax.legend(frameon=False, fontsize=7, loc="upper right")
    _letter(ax, "e")

    ax = axs[1, 2]
    jn = d["band_L_jacobiator_numeric"]["rows"]
    ax.semilogy([r["L"] for r in jn], [r["relative"] for r in jn], "o-", color=OI["green"],
                label="band-L Jacobiator")
    fz = d["fuzzy_sphere_bracket"]["rows"]
    ax.semilogy([r["N"] for r in fz], [r["bracket_rel_err"] for r in fz], "s-", color=OI["blue"],
                label="fuzzy-sphere bracket")
    uq = [r for r in d["uq_corner_algebra"]["q_fuzzy_su2_defect_rows"] if r["two_j"] == 2]
    ax.semilogy([r["k"] + 2 for r in uq], [r["su2_commutator_defect_rel"] for r in uq], "^-", color=OI["vermillion"],
                label="q-fuzzy su(2) defect")
    ax.set_xscale("log")
    ax.set_xlabel("corner resolution (L, N or k+2)")
    ax.set_ylabel("relative closure deformation")
    ax.legend(frameon=False, fontsize=6.4, loc="lower right", bbox_to_anchor=(1.0, 0.04), handlelength=1.4)
    _letter(ax, "f")
    return _save(fig, "fig3_pulled_back_corner_states")


# ----------------------------------------------------------------------------------------------
# Figure 4: single-Hamiltonian Euclidean-Lorentzian transfer operator
# ----------------------------------------------------------------------------------------------
def figure4() -> Dict[str, Any]:
    d = _load("module4_results.json")
    fig, axs = plt.subplots(2, 3, figsize=(WIDTH, HEIGHT), constrained_layout=True)
    b = d["two_hamiltonian_bch"]
    dl = np.array(b["delta"])
    ax = axs[0, 0]
    ax.loglog(dl, [_floor(v) for v in b["err_lie_trotter"]], "o-", ms=3, color=OI["blue"],
              label=f"Lie-Trotter, slope {b['slope_lie_trotter']:.2f}")
    ax.loglog(dl, [_floor(v) for v in b["err_strang"]], "s-", ms=3, color=OI["orange"],
              label=f"Strang, slope {b['slope_strang']:.2f}")
    ax.loglog(dl, [_floor(v) for v in b["err_single_H_lie_trotter"]], "^:", ms=3, color=OI["green"],
              label="single H, both splittings")
    ax.loglog(dl, [_floor(v) for v in b["err_single_H_strang"]], "v:", ms=3, color=OI["green"])
    ax.set_xlabel("step d = Δτ = Δt")
    ax.set_ylabel("||T_split - T_joint||")
    ax.legend(frameon=False, fontsize=6.4, loc="lower right", bbox_to_anchor=(1.0, 0.1))
    _letter(ax, "a")

    ax = axs[0, 1]
    ax.semilogx(dl, b["bch_ratio_lie_trotter"], "o-", ms=3, color=OI["blue"], label="Lie-Trotter / d² term")
    ax.semilogx(dl, b["bch_ratio_strang"], "s--", ms=3, color=OI["orange"], label="Strang / d³ term")
    ax.axhline(1.0, color=OI["grey"], ls=":", lw=1.0)
    ax.set_ylim(0, 1.12)
    ax.set_xlabel("step d")
    ax.set_ylabel("error / leading BCH term")
    ax.legend(frameon=False, fontsize=6.6, loc="lower left")
    _letter(ax, "b")

    cs = d["constraint_slices"]
    ax = axs[0, 2]
    t = np.array(cs["t"])
    ax.semilogy(t, [_floor(v, 1e-16) for v in cs["leak_t_mismatched_free"]], "-", color=OI["vermillion"],
                label="window of H2")
    ax.semilogy(t, [_floor(v, 1e-16) for v in cs["leak_t_mismatched_E"]], "-", color=OI["orange"],
                label="window of H_E")
    ax.semilogy(t, [_floor(v, 1e-16) for v in cs["leak_t_matched"]], "-", color=OI["green"],
                label="window of H_L (matched)")
    ax.set_xlabel("Lorentzian time t (units 1/ω)")
    ax.set_ylabel("area-window leakage under H_L")
    ax.legend(frameon=False, fontsize=6.6, loc="center right")
    _letter(ax, "c")

    ax = axs[1, 0]
    g3 = np.array(cs["g3_values"])
    ax.loglog(g3, [_floor(v, 1e-16) for v in cs["max_leak_mismatched_free"]], "^-", ms=4, color=OI["vermillion"],
              label="window of H2")
    ax.loglog(g3, [_floor(v, 1e-16) for v in cs["max_leak_mismatched_E"]], "o-", ms=4, color=OI["orange"],
              label=f"window of H_E, slope {cs['leakage_slope_vs_g3_mismatched_E_small_g3']:.2f}")
    ax.loglog(g3, [_floor(v, 1e-16) for v in cs["max_leak_matched"]], "s-", ms=4, color=OI["green"],
              label="matched")
    ax.set_xlabel("cubic coupling g3")
    ax.set_ylabel("max leakage, 0 ≤ t ≤ 10")
    ax.legend(frameon=False, fontsize=6.4, loc="lower right", bbox_to_anchor=(1.0, 0.1))
    _letter(ax, "d")

    ax = axs[1, 1]
    ge = d["ground_energy_scan"]
    ext = ge["extended_scan"]
    n_spec = list(ge["N_max"])

    def _joined(key: str) -> Any:
        n_ext = [n for n in ext["N_max"] if n > n_spec[-1]]
        e_ext = [e for n, e in zip(ext["N_max"], ext[key]) if n > n_spec[-1]]
        return n_spec + n_ext, list(ge[key]) + e_ext

    for key, c, mk, lab in (("E0_complete_quartic", OI["green"], "s", "complete 3/35"),
                            ("E0_projected_quartic", OI["blue"], "^", "projected 69/1225"),
                            ("E0_cubic_only", OI["vermillion"], "o", "cubic only"),
                            ("E0_wrong_sign_quartic", OI["purple"], "v", "wrong-sign quartic")):
        nn, ee = _joined(key)
        ax.plot(nn, ee, mk + "-", ms=2.8, lw=1.0, color=c, label=lab)
    ax.axvline(n_spec[-1], ymin=0.36, color=OI["grey"], ls=":", lw=0.8)
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=1.0)
    ax.set_ylim(-3e10, 30)
    ax.set_xlabel("Fock truncation N_max")
    ax.set_ylabel("ground energy E0 (units ω)")
    ax.legend(frameon=False, fontsize=6.0, loc="lower left", handlelength=1.3)
    _letter(ax, "e")

    ax = axs[1, 2]
    kg = d["krein_gupta_bleuler"]
    n3 = kg["negative_control_3_J_self_adjoint_non_hermitian"]
    tau = np.array(kg["tau"])
    ax.plot(tau, kg["krein_norm_positive_control"], "-", lw=1.4, color=OI["green"], label="Gupta-Bleuler control")
    ax.plot(tau, kg["krein_norm_constraint_violating"], "o", ms=2.5, color=OI["vermillion"], label="ω_L ≠ ω_0")
    ax.plot(tau, n3["krein_norm_T_tau_v1"], "s", ms=2.5, color=OI["purple"], label="J-self-adjoint, H ≠ H†")
    ax.plot(tau, kg["krein_norm_constraint_violating_analytic"], "-", lw=0.8, color=OI["black"], label="analytic")
    ax.plot(tau, n3["krein_norm_T_tau_v1_analytic"], "-", lw=0.8, color=OI["black"])
    ax.axhline(0, color="black", lw=0.5)
    ax.set_ylim(-0.27, 0.03)
    ax.set_xlabel("Euclidean time τ (units 1/ω)")
    ax.set_ylabel("Krein norm of T(τ) v1")
    ax.legend(frameon=False, fontsize=6.4, loc="lower right")
    _letter(ax, "f")
    return _save(fig, "fig4_transfer_operator")


def make_all(include_fig4: bool = True) -> Dict[str, Any]:
    tc.apply_arial_style()
    out = {"fig1": figure1(), "fig2": figure2(), "fig3": figure3()}
    if include_fig4 and (PKG_DIR / "module4_results.json").exists():
        out["fig4"] = figure4()
    plt.close("all")
    return out


if __name__ == "__main__":
    res = make_all()
    for k, v in res.items():
        print(k, v)
