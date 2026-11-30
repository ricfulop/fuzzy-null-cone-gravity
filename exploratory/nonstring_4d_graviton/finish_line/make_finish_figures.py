"""Generate all 5 publication figures for Routes 1-4 (Wave 1 + Wave 2) into $ART_DIR/figures/.

Standalone matplotlib script using Okabe-Ito colorblind-safe styling,
300 DPI PNG + vector PDF output, zero runtime coupling to paper1/ or paper2/.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ART_DIR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-finish-2026-11-29")
FIG_DIR = ART_DIR / "figures"

PAL = {
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "black": "#1A1A1A",
    "grey": "#6E6E6E",
    "lightgrey": "#D9D9D9",
}


def apply_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "DejaVu Sans", "Arial"],
        "mathtext.fontset": "stixsans",
        "font.size": 8.5,
        "axes.labelsize": 9.0,
        "axes.titlesize": 9.5,
        "axes.titleweight": "bold",
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linewidth": 0.6,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
    })


def _load(name: str) -> Optional[Dict[str, Any]]:
    p = ART_DIR / name
    if not p.exists():
        return None
    return json.loads(p.read_text())


def _save_fig(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        out = FIG_DIR / f"{stem}.{ext}"
        fig.savefig(out, dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 1: Route 1 Tree-Level 4D Graviton Classification
# ---------------------------------------------------------------------------


def make_fig1(r1w1: Dict[str, Any], r1w2: Dict[str, Any]) -> None:
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(10.2, 4.3), constrained_layout=True)

    # Panel (a): 110-digit Coon t-channel failure scaling
    coon_rows = r1w2["exp1a_110dps"]["exp1a_coon_exact_110dps"]
    qs = [r["q"] for r in coon_rows]
    m_inf2 = [r["m_inf2"] for r in coon_rows]
    sq_val = [abs(r["coon_sq_first_neg_t"]["val_rel"]) for r in coon_rows]
    klt_val = [abs(r["coon_klt_first_neg_t"]["val_rel"]) for r in coon_rows]

    ax_a.loglog(m_inf2, sq_val, "o-", color=PAL["vermillion"], lw=2.0, ms=6.0, label=r"Squared Coon ($t$-chan first neg $(n,J)$)")
    ax_a.loglog(m_inf2, klt_val, "s--", color=PAL["blue"], lw=1.6, ms=5.0, label=r"Coon-KLT ($t$-chan first neg)")

    offsets = [
        (6, 7), (6, 7), (6, 7), (5, 9), (-34, -14), (7, 7), (7, 6), (-46, 15)
    ]
    for r, dxdy in zip(coon_rows, offsets):
        info = r["coon_sq_first_neg_t"]
        lbl = f"q={r['q']:.2f}\n({info['n']},{info['J']})" if r["q"] in (0.5, 0.85, 0.95, 0.99) else f"({info['n']},{info['J']})"
        ax_a.annotate(
            lbl,
            xy=(r["m_inf2"], abs(info["val_rel"])),
            xytext=dxdy,
            textcoords="offset points",
            fontsize=6.8,
            color=PAL["vermillion"],
        )

    ax_a.axhline(1e-16, color=PAL["grey"], ls=":", lw=1.0, label=r"Float64 noise floor ($10^{-16}$)")
    ax_a.set_xlabel(r"Coon accumulation scale $M_\infty^2 / M^2 = 1/(1-q)$")
    ax_a.set_ylabel(r"Relative partial-wave negativity $|c_{n,J}^{(t)}| / c_{n,0}^{(t)}$")
    ax_a.set_title("(a) 110-Digit Coon Partial-Wave Unitarity Breakdown")
    ax_a.legend(loc="lower left", frameon=True, framealpha=0.9)

    # Panel (b): 512-bit SDPB Tree Island + VS & Signed-VS + Inset
    isl_map: Dict[int, Dict[str, Any]] = {}
    for k, v in r1w1["exp1b_tree_islands_sdpb"].items():
        if isinstance(v, dict) and "slices" in v:
            isl_map[int(k)] = v
    for k, v in r1w2["exp1b_high_dmax_512bit"].items():
        if isinstance(v, dict) and "slices" in v:
            isl_map[int(k)] = v

    d20 = isl_map[20]["slices"]
    x20 = [s["g10_over_g00"] for s in d20]
    y20_lo = [s["g01_min"] for s in d20]
    y20_hi = [s["g01_max"] for s in d20]

    d24 = isl_map[24]["slices"]
    x24 = [s["g10_over_g00"] for s in d24]
    y24_lo = [s["g01_min"] for s in d24]
    y24_hi = [s["g01_max"] for s in d24]

    ax_b.fill_between(x24, y24_lo, y24_hi, color=PAL["sky"], alpha=0.28, label=r"512-bit SDPB island ($d_{\max}=24$)")
    ax_b.plot(x24, y24_lo, "-", color=PAL["blue"], lw=1.8)
    ax_b.plot(x24, y24_hi, "-", color=PAL["blue"], lw=1.8)
    ax_b.plot(x20, y20_lo, "--", color=PAL["grey"], lw=1.1, label=r"$d_{\max}=20$ boundary")
    ax_b.plot(x20, y20_hi, "--", color=PAL["grey"], lw=1.1)

    d28 = isl_map[28]["slices"]
    ax_b.plot(
        [s["g10_over_g00"] for s in d28],
        [s["g01_min"] for s in d28],
        "^",
        color=PAL["black"],
        ms=5.5,
        label=r"$d_{\max}=28$ exact lower bound",
    )

    x_grid = np.linspace(0.0, 1.0, 50)
    ax_b.plot(x_grid, 1.5 * x_grid, ":", color=PAL["vermillion"], lw=1.2, label=r"Tree EFT bound $g_{01} \leq \frac{3}{2} g_{10}$")

    vs = r1w1["benchmark_vs"]
    ax_b.scatter([vs["g10_over_g00"]], [vs["g01_over_g00"]], marker="*", s=130, color=PAL["vermillion"], zorder=6, label=r"Virasoro-Shapiro ($0.863, 1.202$)")

    svs_rows = r1w2["exp1a_110dps"]["exp1a_signed_vs_km25"]
    ax_b.scatter(
        [r["g10_over_g00"] for r in svs_rows],
        [r["g01_over_g00"] for r in svs_rows],
        marker="D",
        s=34,
        color=PAL["green"],
        zorder=5,
        label=r"Signed-VS ($\lambda=2,3,4$)",
    )
    two_sat = r1w2["exp1a_110dps"]["exp1a_signed_2sat_n40"]
    ax_b.scatter(
        [r["max_g10_point"]["g10_over_g00"] for r in two_sat],
        [r["max_g10_point"]["g01_over_g00"] for r in two_sat],
        marker="o",
        s=28,
        facecolor="none",
        edgecolor=PAL["purple"],
        lw=1.4,
        zorder=5,
        label=r"2-sat signed-VS ($n\leq 40$)",
    )

    ax_b.set_xlim(0.0, 1.03)
    ax_b.set_ylim(-0.04, 1.54)
    ax_b.set_xlabel(r"$g_{10} / g_{00}$")
    ax_b.set_ylabel(r"$g_{01} / g_{00}$")
    ax_b.set_title("(b) 4D Tree Graviton Island & Non-String Unitary Rays")
    ax_b.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.7)

    # Inset: convergence of vs_slice_width across d_max=8..28
    ax_in = ax_b.inset_axes([0.62, 0.08, 0.35, 0.27])
    ds = sorted(isl_map.keys())
    widths = [isl_map[d]["vs_slice_width"] for d in ds]
    ax_in.plot(ds, widths, "o-", color=PAL["blue"], lw=1.4, ms=3.5)
    ax_in.set_title("VS slice width vs $d_{\\max}$", fontsize=7.0, fontweight="normal", pad=2)
    ax_in.tick_params(labelsize=6.5)
    ax_in.set_xticks(ds)
    ax_in.set_ylim(0.493, 0.511)

    _save_fig(fig, "fig1_route1_tree_classification")


# ---------------------------------------------------------------------------
# Figure 2: Route 2 Full Non-Perturbative 4D Graviton S-Matrix Bootstrap
# ---------------------------------------------------------------------------


def make_fig2(r2w1: Dict[str, Any], r2w2: Optional[Dict[str, Any]], r2p: Optional[Dict[str, Any]]) -> None:
    fig = plt.figure(figsize=(10.6, 5.2), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.0])
    ax_isl = fig.add_subplot(gs[:, 0])
    ax_mu = fig.add_subplot(gs[0, 1])
    ax_res = fig.add_subplot(gs[1, 1])

    # Left panel: 24-dir (g00, g10) islands from Route 2 Wave 2
    if r2w2 is not None:
        isl_dict = r2w2["clean_islands_24dir_n16_jdense96"]
        colors = [PAL["black"], PAL["blue"], PAL["green"], PAL["orange"], PAL["vermillion"], PAL["purple"]]
        for idx, (k2s, idat) in enumerate(sorted(isl_dict.items(), key=lambda x: float(x[0]))):
            verts = idat.get("vertices", [])
            if len(verts) < 3:
                continue
            pts = np.array([[v["g00"], v["g10"]] for v in verts])
            cen = pts.mean(axis=0)
            ang = np.arctan2(pts[:, 1] - cen[1], pts[:, 0] - cen[0])
            pts = pts[np.argsort(ang)]
            pts = np.vstack([pts, pts[0]])
            n_dp = sum(1 for v in verts if v.get("dense_pass"))
            col = colors[idx % len(colors)]
            lbl = rf"$\kappa^2={float(k2s):g}$ ({n_dp}/24, $S_{{\max}}={idat['worst_dense_S']:.3f}$)"
            ax_isl.plot(pts[:, 0], pts[:, 1], "-", color=col, lw=1.7, label=lbl)
            ax_isl.fill(pts[:, 0], pts[:, 1], color=col, alpha=0.07)
        ax_isl.set_xscale("symlog", linthresh=1.0)
        ax_isl.set_yscale("symlog", linthresh=10.0)
        ax_isl.set_xlabel(r"$g_{00}$ (symlog scale)")
        ax_isl.set_ylabel(r"$g_{10}$ (symlog scale)")
        ax_isl.set_title(r"(a) 24-Direction Non-Perturbative Islands ($N_{\max}=16, J_{\mathrm{dense}}=96$)")
        ax_isl.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=6.6)
    else:
        ax_isl.text(0.5, 0.5, "Awaiting route2_wave2_results.json", ha="center", va="center", transform=ax_isl.transAxes)

    # Top-right: mu2 Weinberg IR-pinch edge scaling
    mu_rows = (r2w2["mu2_and_weinberg_edges_clean"] if r2w2 is not None else r2w1["mu2_and_weinberg_scaling"])
    mu_rows = sorted(mu_rows, key=lambda r: r["mu2"], reverse=True)
    mu2s = np.array([r["mu2"] for r in mu_rows])
    k2u = np.array([r["kappa2_max_undressed"] for r in mu_rows])
    k2d = np.array([r["kappa2_max_ir_dressed"] for r in mu_rows])
    if r2w2 is not None:
        e_lo = np.array([r["edges_undressed"]["0.98"]["g00"][0] for r in mu_rows])
        e_hi = np.array([r["edges_undressed"]["0.98"]["g00"][1] for r in mu_rows])
        e_mid = 0.5 * (e_lo + e_hi)
        mu2_e = mu2s
    else:
        valid_e = [(r["mu2"], 0.5 * sum(r["edge_undressed_g00"])) for r in mu_rows if all(v is not None for v in r["edge_undressed_g00"])]
        mu2_e = np.array([v[0] for v in valid_e])
        e_mid = np.array([v[1] for v in valid_e])

    ax_mu.semilogx(mu2s, k2u, "o-", color=PAL["blue"], lw=1.8, label=r"Undressed $\kappa^2_{\max}(\mu^2)$")
    ax_mu.semilogx(mu2s, k2d, "s--", color=PAL["green"], lw=1.6, label=r"IR-dressed $\kappa^2_{\max}(\mu^2)$")
    ax_mu.invert_xaxis()
    ax_mu.set_ylim(10.5, 36.5)
    ax_mu.set_xlabel(r"IR regulator $\mu^2$ (decreasing $\rightarrow$ IR limit)")
    ax_mu.set_ylabel(r"Max Planck coupling $\kappa^2_{\max}$")
    ax_mu.set_title(r"(b) Weinberg IR-Pinch Scaling & $0.98\,\kappa^2_{\max}$ Edge $g_{00}$")
    ax_mu2 = ax_mu.twinx()
    ax_mu2.spines["top"].set_visible(False)
    if len(mu2_e) > 0:
        ax_mu2.loglog(mu2_e, e_mid, "^:", color=PAL["vermillion"], lw=1.5, ms=5.0, label=r"0.98-edge mid $g_{00}$ (right)")
        ax_mu2.set_ylim(8e3, 2.5e6)
    ax_mu.set_xticks([0.05, 0.02, 0.01, 0.005])
    ax_mu.set_xticklabels(["0.05", "0.02", "0.01", "0.005"])
    ax_mu.minorticks_off()
    ax_mu2.set_ylabel(r"$0.98$-edge $g_{00}$ midpoint", color=PAL["vermillion"])
    ax_mu2.tick_params(axis="y", labelcolor=PAL["vermillion"])
    h1, l1 = ax_mu.get_legend_handles_labels()
    h2, l2 = ax_mu2.get_legend_handles_labels()
    ax_mu.legend(h1 + h2, l1 + l2, loc="lower right", fontsize=6.5, frameon=True, framealpha=0.92)

    # Bottom-right: Complex UHP resonance poles (S0, S2) across Nmax=16, 20, 24
    poles_plotted = False
    if r2w2 is not None:
        nm_list = list(r2w2["nmax_convergence_16_20_24_jdense96"])
        size_map = {16: 28, 20: 44, 24: 58}
        s2_narrow = []
        for src_run in nm_list:
            nm_v = int(src_run["n_max"])
            sz = size_map.get(nm_v, 38)
            for k2s, kv in sorted(src_run["runs"].items(), key=lambda x: float(x[0])):
                for side in ("resonances_min_g00", "resonances_max_g00"):
                    res = kv.get(side)
                    if not res:
                        continue
                    for spin_key, mark, col in (("S0", "o", PAL["blue"]), ("S2", "D", PAL["vermillion"])):
                        for pl in res.get(spin_key, {}).get("refined_poles", []):
                            ax_res.scatter([pl["re_s"]], [pl["im_s"]], marker=mark, s=sz, color=col, alpha=0.72, edgecolors="white", linewidths=0.4)
                            poles_plotted = True
                            if spin_key == "S2" and pl["re_s"] > 4.0 and pl["im_s"] < 1.0:
                                s2_narrow.append((nm_v, float(k2s), pl["re_s"], pl["im_s"], pl["gamma_over_M"]))
        ax_res.axvline(0.0, color=PAL["grey"], ls=":", lw=1.0)
        for nm_v, k2v, re_s, im_s, gm in sorted(s2_narrow, key=lambda x: x[2])[:2]:
            ax_res.annotate(
                f"N={nm_v}, $\\kappa^2$={k2v:g}\n$s={re_s:.2f}+{im_s:.2f}i$ ($\\Gamma/M={gm:.3f}$)",
                xy=(re_s, im_s),
                xytext=(max(0.8, re_s - 4.2), im_s + 3.8),
                arrowprops=dict(arrowstyle="->", color=PAL["vermillion"], lw=0.9),
                bbox=dict(boxstyle="round,pad=0.22", fc="#FFF4EE", ec=PAL["vermillion"], lw=0.7),
                fontsize=6.0,
            )
        ax_res.scatter([], [], marker="o", s=40, color=PAL["blue"], label=r"$S_0(s)=0$ UHP zero")
        ax_res.scatter([], [], marker="D", s=40, color=PAL["vermillion"], label=r"$S_2(s)=0$ UHP zero")
        ax_res.set_xlabel(r"$\mathrm{Re}(s_R) = M_R^2$")
        ax_res.set_ylabel(r"$\mathrm{Im}(s_R)$ on UHP")
        ax_res.set_title(r"(c) Complex-Plane UHP Zeros ($N_{\max}=16,20,24$; 0 Subthreshold)")
        ax_res.legend(loc="upper left", fontsize=6.6, frameon=True, framealpha=0.92)
    if not poles_plotted:
        # Fallback plot: excursion and Nmax convergence
        ks = [r["kappa2"] for r in r2w1["unit_and_duality_baseline"]["kappa_sweep_n12"] if r["feasible"]]
        d0s = [r["delta0_excursion_rad"] for r in r2w1["unit_and_duality_baseline"]["kappa_sweep_n12"] if r["feasible"]]
        ax_res.plot(ks, d0s, "o-", color=PAL["blue"], lw=1.8)
        ax_res.set_xlabel(r"$\kappa^2$")
        ax_res.set_ylabel(r"$\Delta\delta_0$ (rad)")
        ax_res.set_title(r"(c) S-Wave Phase Excursion $\Delta\delta_0(\kappa^2)$")

    _save_fig(fig, "fig2_route2_nonperturbative_4d")


# ---------------------------------------------------------------------------
# Figure 3: Route 3 Spinning 4D Graviton Positivity via SDPB
# ---------------------------------------------------------------------------


def make_fig3(r3w1: Dict[str, Any], r3w2: Optional[Dict[str, Any]]) -> None:
    fig = plt.figure(figsize=(10.6, 4.9), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.0])
    ax_conv = fig.add_subplot(gs[:, 0])
    ax_isl = fig.add_subplot(gs[0, 1])
    ax_ir = fig.add_subplot(gs[1, 1])

    # Panel (a): Clarabel float64 vs MP-SDPB convergence with R at p_IR=0.01
    zg_p01 = []
    for blk in r3w1["r_convergence_sweeps"]:
        for r in blk["rows"]:
            if abs(r["p_ir"] - 0.01) < 1e-6:
                zg_p01.append(r)
    zg_p01.sort(key=lambda r: r["R"])
    rs_zg = [r["R"] for r in zg_p01]
    ax_conv.semilogy(rs_zg, [r["g0_max_marg"] for r in zg_p01], "o--", color=PAL["sky"], lw=1.5, label=r"$g_0^{\max}$ marg (float64 Clarabel)")
    ax_conv.semilogy(rs_zg, [r["g0_max_susy"] for r in zg_p01], "s--", color=PAL["orange"], lw=1.5, label=r"$g_0^{\max}$ SUSY (float64 Clarabel)")
    ax_conv.semilogy(rs_zg, [r["f0_max_marg"] for r in zg_p01], "^--", color=PAL["lightgrey"], markeredgecolor=PAL["grey"], lw=1.4, label=r"$f_0^{\max}$ (float64 Clarabel)")

    # Combine Wave 1 60-digit MP-SDPB (R=6,8) and Wave 2 75-digit MP-SDPB (R=10,12 + PG)
    mp_rows: List[Dict[str, Any]] = []
    for r in r3w1.get("exact_mpmath_sdpb_cert", []):
        if r.get("feasible"):
            mp_rows.append({"R": r["R"], "kind": r["kind"], "value": r["value"], "group": "conv", "src": "w1"})
    if r3w2 is not None:
        # Prefer Wave 2 75-digit pure-mpmath audit wherever both exist
        w2_conv = [r for r in r3w2["high_R_convergence_p0p01"] if r.get("feasible")]
        w2_keys = {(r["R"], r["kind"]) for r in w2_conv}
        mp_rows = [m for m in mp_rows if (m["R"], m["kind"]) not in w2_keys] + w2_conv

    for kind, col, mark, lbl in (
        ("marg", PAL["blue"], "o", r"$g_0^{\max}$ marg (60/75-digit MP-SDPB)"),
        ("susy", PAL["vermillion"], "s", r"$g_0^{\max}$ SUSY (60/75-digit MP-SDPB)"),
        ("f0", PAL["purple"], "^", r"$f_0^{\max}$ (60/75-digit MP-SDPB)"),
    ):
        pts = sorted([m for m in mp_rows if m["kind"] == kind], key=lambda x: x["R"])
        if pts:
            ax_conv.semilogy([p["R"] for p in pts], [p["value"] for p in pts], f"{mark}-", color=col, lw=2.1, ms=6.2, label=lbl)

    if r3w2 is not None:
        pg_susy = sorted([r for r in r3w2["pure_gravity_m2_ge_4"] if r["kind"] == "susy" and r.get("feasible")], key=lambda x: x["R"])
        if pg_susy:
            ax_conv.semilogy([p["R"] for p in pg_susy], [p["value"] for p in pg_susy], "D-", color=PAL["green"], lw=1.8, ms=5.8, label=r"Pure gravity ($m_{J=0}^2 \geq 4$) SUSY (75-dig)")
        bcut_susy = sorted([r for r in r3w2.get("b_cutoff_comparison", []) if r.get("feasible")], key=lambda x: x["R"])
        if bcut_susy:
            ax_conv.semilogy([p["R"] for p in bcut_susy], [p["value"] for p in bcut_susy], "x:", color=PAL["black"], lw=1.6, ms=6.2, label=r"$g_0^{\max}$ SUSY ($b \leq 1/p_{\mathrm{IR}}=100$, 75-dig)")

    ax_conv.axhline(2.4041, color=PAL["black"], ls=":", lw=1.2, label="Type II superstring floor (2.4041)")
    ax_conv.set_xlabel(r"Derivative truncation order $R$ ($p_{\mathrm{IR}} = 0.01$)")
    ax_conv.set_ylabel(r"Wilson coupling bound (log scale)")
    ax_conv.set_title(r"(a) Float64 Wall vs 60/75-Digit MP-SDPB Convergence")
    ax_conv.set_xticks([6, 8, 10, 12, 14])
    ax_conv.set_ylim(0.85, 145.0)
    ax_conv.legend(loc="upper right", ncol=2, fontsize=5.9, frameon=True, framealpha=0.92)

    # Panel (b) top: 2D (f0, g0) island
    isl14 = r3w1["r14_islands_and_pure_gravity"]["island_f0_g0"]["points"]
    f14 = [p["f0"] for p in isl14]
    ax_isl.fill_between(f14, [p["g0_min"] for p in isl14], [p["g0_max"] for p in isl14], color=PAL["sky"], alpha=0.28, label=r"$R=14$ Clarabel $(f_0, g_0)$ island")
    ax_isl.plot(f14, [p["g0_min"] for p in isl14], "--", color=PAL["blue"], lw=1.1)
    ax_isl.plot(f14, [p["g0_max"] for p in isl14], "--", color=PAL["blue"], lw=1.1)

    if r3w2 is not None:
        isl8 = sorted([p for p in r3w2["island_f0_g0_R8_p0p01"]["points"] if p.get("g0_min") is not None and p.get("g0_max") is not None], key=lambda x: x["f0"])
        if isl8:
            f8 = [p["f0"] for p in isl8]
            ax_isl.fill_between(f8, [p["g0_min"] for p in isl8], [p["g0_max"] for p in isl8], color=PAL["vermillion"], alpha=0.14)
            ax_isl.plot(f8, [p["g0_max"] for p in isl8], "o-", color=PAL["vermillion"], lw=1.8, ms=4.5, label=r"$R=8$ 75-digit MP-SDPB $(f_0, g_0)$")
            ax_isl.plot(f8, [p["g0_min"] for p in isl8], "o-", color=PAL["vermillion"], lw=1.8, ms=4.5)
    f_line = np.linspace(-3.5, 3.5, 50)
    ax_isl.plot(f_line, 2.0 * np.abs(f_line), ":", color=PAL["black"], lw=1.1, label=r"Causal bound $g_0 \geq 2|f_0|$")
    ax_isl.set_xlabel(r"$f_0$")
    ax_isl.set_ylabel(r"$g_0$")
    ax_isl.set_title(r"(b) 2D Spinning Island $(f_0, g_0)$ at $p_{\mathrm{IR}}=0.01$")
    ax_isl.legend(loc="upper center", fontsize=6.3, frameon=True, framealpha=0.92)

    # Panel (b) bottom: R=8 IR-log running
    r8_zg = []
    for blk in r3w1["r_convergence_sweeps"]:
        if blk["R"] == 8:
            r8_zg = sorted(blk["rows"], key=lambda r: r["p_ir"], reverse=True)
    ln_inv_p = [math.log(1.0 / r["p_ir"]) for r in r8_zg]
    ax_ir.plot(ln_inv_p, [r["g0_max_susy"] for r in r8_zg], "s--", color=PAL["orange"], lw=1.4, label=r"$g_0^{\max,\mathrm{SUSY}}$ Clarabel $R=8$")
    ax_ir.plot(ln_inv_p, [r["f0_max_marg"] for r in r8_zg], "^--", color=PAL["grey"], lw=1.2, label=r"$f_0^{\max}$ Clarabel $R=8$")

    if r3w2 is not None:
        # Combine W2 p_ir in {0.03, 0.003, 0.001} with 75-digit W2 p_ir=0.01 points (fallback W1)
        r8_mp_susy = {r["p_ir"]: r["value"] for r in r3w2["ir_log_running_R8"] if r["kind"] == "susy" and r["feasible"]}
        r8_mp_f0 = {r["p_ir"]: r["value"] for r in r3w2["ir_log_running_R8"] if r["kind"] == "f0" and r["feasible"]}
        for r in r3w2.get("high_R_convergence_p0p01", []):
            if r["R"] == 8 and r.get("feasible") and r["kind"] in ("susy", "f0"):
                (r8_mp_susy if r["kind"] == "susy" else r8_mp_f0)[r["p_ir"]] = r["value"]
        for r in r3w1.get("exact_mpmath_sdpb_cert", []):
            if r["R"] == 8 and r["feasible"] and r["kind"] == "susy" and r["p_ir"] not in r8_mp_susy:
                r8_mp_susy[r["p_ir"]] = r["value"]
            if r["R"] == 8 and r["feasible"] and r["kind"] == "f0" and r["p_ir"] not in r8_mp_f0:
                r8_mp_f0[r["p_ir"]] = r["value"]
        ps_s = sorted(r8_mp_susy.keys(), reverse=True)
        ps_f = sorted(r8_mp_f0.keys(), reverse=True)
        ax_ir.plot([math.log(1.0 / p) for p in ps_s], [r8_mp_susy[p] for p in ps_s], "s-", color=PAL["vermillion"], lw=1.9, label=r"$g_0^{\max,\mathrm{SUSY}}$ 75-dig")
        ax_ir.plot([math.log(1.0 / p) for p in ps_f], [r8_mp_f0[p] for p in ps_f], "^-", color=PAL["purple"], lw=1.8, label=r"$f_0^{\max}$ 75-dig")

    ax_ir.set_xlabel(r"IR cutoff logarithm $\ln(1/p_{\mathrm{IR}})$")
    ax_ir.set_ylabel(r"$R=8$ bound")
    ax_ir.set_title(r"(c) $R=8$ Universal $\ln(1/p_{\mathrm{IR}})$ Graviton Pole Running")
    ax_ir.legend(loc="upper left", fontsize=6.2, frameon=True, framealpha=0.92, ncol=2)

    _save_fig(fig, "fig3_route3_spinning_graviton_sdpb")


# ---------------------------------------------------------------------------
# Figure 4: Route 4 Spin-Cap Theorem & Paper II Moyal Overlay
# ---------------------------------------------------------------------------


def make_fig4(r4w1: Dict[str, Any], r4w2: Dict[str, Any]) -> None:
    fig = plt.figure(figsize=(10.6, 5.0), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.12, 1.0])
    ax_j = fig.add_subplot(gs[:, 0])
    ax_sub = fig.add_subplot(gs[0, 1])
    ax_p2 = fig.add_subplot(gs[1, 1])

    # Panel (a): Pure-massive J_crit(d_max) vs graviton-coupled 0/45 theorem
    sc_rows = r4w1["exp4a1_continuum_spincap_scaling"] + r4w2["exp4a1_spincap_512bit"]
    jcrit_q0: Dict[int, int] = {}
    jcrit_q1: Dict[int, int] = {}
    for r in sc_rows:
        if r.get("feasible"):
            d = int(r["d_max"])
            jc = int(r["j_cap"])
            if r["q_min"] == 0:
                jcrit_q0[d] = jc if d not in jcrit_q0 else min(jcrit_q0[d], jc)
            elif r["q_min"] == 1:
                jcrit_q1[d] = jc if d not in jcrit_q1 else min(jcrit_q1[d], jc)

    ds0 = sorted(jcrit_q0.keys())
    ds1 = sorted(jcrit_q1.keys())
    ax_j.plot(ds0, [jcrit_q0[d] for d in ds0], "o-", color=PAL["blue"], lw=2.0, ms=6.0, label=r"Massive-only $J_{\mathrm{crit}}(d_{\max})$ ($q\geq 0$)")
    ax_j.plot(ds1, [jcrit_q1[d] for d in ds1], "s--", color=PAL["sky"], lw=1.7, ms=5.5, label=r"Massive-only $J_{\mathrm{crit}}(d_{\max})$ ($q\geq 1, J\geq 2$)")

    d_ref = np.array([6, 24], dtype=float)
    ax_j.plot(d_ref, d_ref, ":", color=PAL["grey"], lw=1.2, label=r"Linear reference $J_{\mathrm{crit}} = d_{\max}$")

    # Show 45 infeasible finite-Jcap graviton tests as red crosses at J=40..44 band
    ax_j.axhline(40.0, color=PAL["vermillion"], ls="-.", lw=1.4, label=r"Graviton-coupled finite $J_{\mathrm{cap}}\leq 40$: 0/45 feasible!")
    ax_j.annotate(
        "60-digit graviton-coupled [h1,h3,fwd3]:\n0/45 feasible for ALL finite $J_{\\mathrm{cap}} \\leq 40$\n5/5 optimal with $b$-continuum ($eq\\leq 4.2\\times 10^{-49}$)",
        xy=(14.0, 40.0),
        xytext=(6.5, 31.0),
        arrowprops=dict(arrowstyle="->", color=PAL["vermillion"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.35", fc="#FFF4EE", ec=PAL["vermillion"], lw=0.9),
        fontsize=6.9,
        color=PAL["black"],
    )
    ax_j.set_xlabel(r"Null-constraint order $d_{\max}$")
    ax_j.set_ylabel(r"Critical Spin Cap $J_{\mathrm{crit}}$")
    ax_j.set_ylim(2, 45)
    ax_j.set_xticks(sorted(set(ds0)))
    ax_j.set_title(r"(a) 512-bit $J_{\mathrm{crit}}(d_{\max})$ vs 60-Digit Graviton $b$-Continuum")
    ax_j.legend(loc="lower right", fontsize=6.6, frameon=True, framealpha=0.92)

    # Top-right: Exp 4A-2 Sublinear Regge collapse
    sub_all = r4w1["exp4a2_sublinear_scaling"] + r4w2["exp4a2_sublinear_d24_512bit"]
    for sig, tail, col, mark, lbl in (
        (1.0, False, PAL["blue"], "o-", r"$\sigma=1.0$ (no tail)"),
        (0.9, False, PAL["sky"], "s--", r"$\sigma=0.9$ (no tail)"),
        (0.75, True, PAL["green"], "^-", r"$\sigma=0.75$ (+ UV tail)"),
        (0.5, True, PAL["orange"], "D--", r"$\sigma=0.50$ (+ UV tail)"),
    ):
        pts = sorted([r for r in sub_all if abs(r["sigma"] - sig) < 1e-6 and r["with_tail"] == tail and r["feasible"]], key=lambda x: x["d_max"])
        if pts:
            ax_sub.semilogy([p["d_max"] for p in pts], [p["g10_over_g00"][1] for p in pts], mark, color=col, lw=1.6, ms=5.0, label=lbl)
    # Mark d=24 0/6 infeasible wall
    ax_sub.axvline(24, color=PAL["vermillion"], ls=":", lw=1.4, label=r"$d_{\max}=24$: 0/6 feasible")
    ax_sub.set_xlabel(r"$d_{\max}$")
    ax_sub.set_ylabel(r"Upper bound $(g_{10}/g_{00})_{\max}$")
    ax_sub.set_xticks([8, 12, 16, 20, 24])
    ax_sub.set_title(r"(b) Sublinear $J_{\max}(n) \propto n^{\sigma}$ Exponential Collapse")
    ax_sub.legend(loc="lower left", fontsize=6.2, frameon=True, framealpha=0.92, ncol=2)

    # Bottom-right: Read-only Paper II Bondi-Sachs + Moyal overlay
    p2 = r4w1["exp4c_paper2_readonly_overlay"]
    traj = [r for r in p2["moyal_trajectory"] if r["theta_patch"] > 0.0]
    thetas = [r["theta_patch"] for r in traj]
    ratios = [r["ratio_pppp_over_mmpp"] for r in traj]
    ax_p2.semilogx(thetas, ratios, "o-", color=PAL["purple"], lw=1.9, ms=5.5, label=r"Paper II Moyal $|\epsilon_{++++}| / |\epsilon_{--++}|$")
    ax_p2.axhline(0.50, color=PAL["black"], ls="--", lw=1.3, label=r"Local Lorentz cone $|f_0|/g_0 \leq 0.50$")
    ax_p2.annotate(
        f"Distinct Moyal star-product regulator\nFoliation spread = {p2['moyal_foliation_spread_theta0p05']:.2e} at $\\theta=0.05$",
        xy=(0.03, 0.6775),
        xytext=(0.0002, 0.535),
        arrowprops=dict(arrowstyle="->", color=PAL["purple"], lw=1.0),
        bbox=dict(boxstyle="round,pad=0.3", fc="#FAF2F7", ec=PAL["purple"], lw=0.8),
        fontsize=6.5,
    )
    ax_p2.set_ylim(0.45, 0.73)
    ax_p2.set_xlabel(r"Noncommutativity $\theta_{\mathrm{patch}}$ (Moyal NCQFT, Paper II read-only)")
    ax_p2.set_ylabel(r"$|\epsilon_4^{++++}| / |\epsilon_4^{--++}|$")
    ax_p2.set_title(r"(c) Paper II Moyal Regulator Overlay vs Causal EFT Cone")
    ax_p2.legend(loc="upper right", fontsize=6.4, frameon=True, framealpha=0.92)

    _save_fig(fig, "fig4_route4_spincap_and_paper2")


# ---------------------------------------------------------------------------
# Figure 5: Four-Route Synthesis Quantitative Scorecard
# ---------------------------------------------------------------------------


def make_fig5(
    r1w2: Dict[str, Any],
    r2w2: Optional[Dict[str, Any]],
    r3w1: Dict[str, Any],
    r3w2: Optional[Dict[str, Any]],
    r4w1: Dict[str, Any],
    r4w2: Dict[str, Any],
) -> None:
    fig, axs = plt.subplots(2, 2, figsize=(10.6, 6.8), constrained_layout=True)

    # Panel 1: Route 1 verdict (d_max tightening vs signed-VS & Coon exclusion)
    ax = axs[0, 0]
    ds = [8, 12, 16, 20, 24, 28]
    r1w1 = _load("route1_wave1_results.json")
    isl_map = {}
    if r1w1:
        for k, v in r1w1["exp1b_tree_islands_sdpb"].items():
            if isinstance(v, dict) and "vs_slice_width" in v:
                isl_map[int(k)] = v
    for k, v in r1w2["exp1b_high_dmax_512bit"].items():
        if isinstance(v, dict) and "vs_slice_width" in v:
            isl_map[int(k)] = v
    ds_avail = [d for d in ds if d in isl_map]
    widths = [isl_map[d]["vs_slice_width"] for d in ds_avail]
    g01_hi = [isl_map[d]["global_g01"][1] for d in ds_avail]
    ax.plot(ds_avail, g01_hi, "o-", color=PAL["blue"], lw=1.9, label=r"Global $(g_{01}/g_{00})_{\max}$")
    ax.plot(ds_avail, widths, "s--", color=PAL["green"], lw=1.7, label=r"VS slice width $\Delta(g_{01}/g_{00})$")
    ax.set_title("Route 1 (Tree Level): Non-String Tree Corner Persists", fontsize=9.0)
    ax.set_xlabel(r"$d_{\max}$ (512-bit SDPB)")
    ax.set_ylabel("Dimensionless Wilson ratio")
    ax.set_xticks(ds_avail)
    ax.text(
        0.04, 0.30,
        "• Coon $q=0.50..0.99$: 8/8 fail (110dps)\n• Signed-VS & 2-sat strictly interior\n• $d_{\\max}=28$ $g_{01}^{\\max}=1.4275$ finite width 0.4956",
        transform=ax.transAxes, fontsize=7.0,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F4F8FB", ec=PAL["blue"], lw=0.8),
    )
    ax.legend(loc="center right", fontsize=6.7, frameon=True)

    # Panel 2: Route 2 verdict (Island growth vs k2 + Weinberg edge pinch)
    ax = axs[0, 1]
    if r2w2 is not None:
        mu_rows = sorted(r2w2["mu2_and_weinberg_edges_clean"], key=lambda r: r["mu2"], reverse=True)
        mu2s = [r["mu2"] for r in mu_rows]
        edges_mid = [0.5 * sum(r["edges_undressed"]["0.98"]["g00"]) for r in mu_rows]
        ax.loglog(mu2s, edges_mid, "^-", color=PAL["vermillion"], lw=1.9, ms=6.0, label=r"0.98-edge $g_{00}(\mu^2)$")
        ax.invert_xaxis()
        ax.set_xticks([0.05, 0.02, 0.01, 0.005])
        ax.set_xticklabels(["0.05", "0.02", "0.01", "0.005"])
        ax.minorticks_off()
        ax.set_xlabel(r"IR cutoff $\mu^2$ (Weinberg limit $\rightarrow 0$)")
        ax.set_ylabel(r"Peak $g_{00}$ near $\kappa^2_{\max}$ edge")
        ax.text(
            0.04, 0.52,
            "• GPU 2M-0 & 2D-0 pass ($\\mathrm{gap}\\leq 1.2\\times 10^{-4}$)\n• 24/24 vertices across $\\kappa^2=0..5$\n• Pinch edge rises $1.4\\times 10^4 \\rightarrow 1.34\\times 10^6$",
            transform=ax.transAxes, fontsize=7.0,
            bbox=dict(boxstyle="round,pad=0.35", fc="#FFF4EE", ec=PAL["vermillion"], lw=0.8),
        )
        ax.legend(loc="lower right", fontsize=6.7, frameon=True)
    ax.set_title("Route 2 (Full 4D): Elastic Island & Weinberg Pinch", fontsize=9.0)

    # Panel 3: Route 3 verdict (MP-SDPB breakthrough)
    ax = axs[1, 0]
    mp_susy: Dict[int, float] = {}
    for r in r3w1.get("exact_mpmath_sdpb_cert", []):
        if r["kind"] == "susy" and r["feasible"]:
            mp_susy[r["R"]] = r["value"]
    pg_map: Dict[int, float] = {}
    bcut_map: Dict[int, float] = {}
    if r3w2 is not None:
        for r in r3w2["high_R_convergence_p0p01"]:
            if r["kind"] == "susy" and r["feasible"]:
                mp_susy[r["R"]] = r["value"]
        for r in r3w2.get("pure_gravity_m2_ge_4", []):
            if r["kind"] == "susy" and r["feasible"]:
                pg_map[r["R"]] = r["value"]
        for r in r3w2.get("b_cutoff_comparison", []):
            if r["feasible"]:
                bcut_map[r["R"]] = r["value"]
    rs_mp = sorted(mp_susy.keys())
    ax.plot(rs_mp, [mp_susy[r] for r in rs_mp], "s-", color=PAL["vermillion"], lw=2.1, ms=6.5, label=r"60/75-digit MP-SDPB $g_0^{\max,\mathrm{SUSY}}$")
    if pg_map:
        rs_pg = sorted(pg_map.keys())
        ax.plot(rs_pg, [pg_map[r] for r in rs_pg], "D--", color=PAL["green"], lw=1.7, ms=5.5, label=r"Pure gravity $m_{J=0}^2 \geq 4$ (75-dig)")
    ax.axhline(2.4041, color=PAL["black"], ls=":", lw=1.3, label="Type II superstring floor (2.4041)")
    ax.set_xticks(rs_mp)
    ax.set_xlabel(r"Derivative order $R$ ($p_{\mathrm{IR}}=0.01$)")
    ax.set_ylabel(r"SUSY 4-graviton bound $g_0^{\max}$")
    ax.set_title("Route 3 (Spinning 4D Graviton): Float64 Wall Broken", fontsize=9.0)
    chain_str = r" \rightarrow ".join(f"{mp_susy[r]:.2f}" for r in rs_mp)
    pg_str = r" \rightarrow ".join(f"{pg_map[r]:.2f}" for r in sorted(pg_map.keys())) if pg_map else ""
    bcut_line = f"\n• $b \\leq 1/p_{{IR}}=100$ at $R=10$: {bcut_map[10]:.4f} (matches {mp_susy[10]:.4f})" if (10 in bcut_map and 10 in mp_susy) else ""
    pg_line = f"\n• Pure gravity ($m_{{J=0}}^2\\geq 4$): ${pg_str}$ (below string!)" if pg_str else ""
    ax.text(
        0.34, 0.48,
        f"• 60/75-dig SUSY: ${chain_str} > 2.4041${bcut_line}{pg_line}",
        transform=ax.transAxes, fontsize=6.5,
        bbox=dict(boxstyle="round,pad=0.35", fc="#FFF4EE", ec=PAL["vermillion"], lw=0.8),
    )
    ax.legend(loc="upper right", fontsize=6.4, frameon=True)

    # Panel 4: Route 4 verdict (Finite spin-cap theorem & Moyal contrast)
    ax = axs[1, 1]
    grav_blocks = r4w2["exp4a3_true_finite_spincap_60digit"]
    labels_g = [f"R={g['R']}\np={g['p_ir']}" for g in grav_blocks]
    vals_cont = [next(r["g0_max_2fn"] for r in g["rows"] if r["j_cap"] < 0) for g in grav_blocks]
    xs_g = np.arange(len(labels_g))
    ax.bar(xs_g, vals_cont, width=0.55, color=PAL["green"], alpha=0.85, label=r"$b$-continuum ($j_{\mathrm{cap}}=-1$): 5/5 optimal")
    ax.set_xticks(xs_g)
    ax.set_xticklabels(labels_g, fontsize=7.5)
    ax.set_ylim(0.0, 138.0)
    ax.set_ylabel(r"$g_0^{\max}$ (2-fn grv+crossing, 60-digit)")
    ax.set_title("Route 4: Finite Spin Caps Forbidden Without $b$-Continuum", fontsize=9.0)
    ax.text(
        0.04, 0.72,
        "• Finite $J_{\\mathrm{cap}}\\leq 40$ + gravity: 0/45 feasible!\n• Restoring $b$-continuum: 5/5 optimal ($eq\\leq 4.2\\times 10^{-49}$)\n• Sublinear Regge collapses at $d_{\\max}=24$ (0/6)",
        transform=ax.transAxes, fontsize=6.8,
        bbox=dict(boxstyle="round,pad=0.35", fc="#EEF9F5", ec=PAL["green"], lw=0.8),
    )
    ax.legend(loc="upper right", fontsize=6.7, frameon=True)

    _save_fig(fig, "fig5_synthesis_four_routes_scorecard")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--allow-partial", action="store_true")
    args = ap.parse_args()

    apply_style()
    r1w1 = _load("route1_wave1_results.json")
    r1w2 = _load("route1_wave2_results.json")
    r2w1 = _load("route2_wave1_results.json")
    r2w2 = _load("route2_wave2_results.json")
    r2p = _load("route2_nmax20_patch.json")
    r3w1 = _load("route3_wave1_results.json")
    r3w2 = _load("route3_wave2_results.json")
    r4w1 = _load("route4_wave1_results.json")
    r4w2 = _load("route4_wave2_results.json")

    if not args.allow_partial:
        missing = [n for n, d in (
            ("route1_wave1_results.json", r1w1),
            ("route1_wave2_results.json", r1w2),
            ("route2_wave1_results.json", r2w1),
            ("route2_wave2_results.json", r2w2),
            ("route3_wave1_results.json", r3w1),
            ("route3_wave2_results.json", r3w2),
            ("route4_wave1_results.json", r4w1),
            ("route4_wave2_results.json", r4w2),
        ) if d is None]
        if missing:
            raise FileNotFoundError(f"Missing Wave JSONs for full figures: {missing}")

    if r1w1 and r1w2:
        make_fig1(r1w1, r1w2)
    if r2w1:
        make_fig2(r2w1, r2w2, r2p)
    if r3w1:
        make_fig3(r3w1, r3w2)
    if r4w1 and r4w2:
        make_fig4(r4w1, r4w2)
    if r1w2 and r3w1 and r4w1 and r4w2:
        make_fig5(r1w2, r2w2, r3w1, r3w2, r4w1, r4w2)

    print(f"Generated figures in {FIG_DIR}:")
    for p in sorted(FIG_DIR.glob("fig*")):
        print(f"  {p.name} ({p.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
