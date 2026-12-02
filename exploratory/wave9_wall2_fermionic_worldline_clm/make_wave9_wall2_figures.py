#!/usr/bin/env python3
"""Generate publication-quality Arial-only figures for Wave 9 Wall 2."""

from __future__ import annotations

import json
import math
import shutil
from pathlib import Path
from typing import Any, Dict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_DIR = Path(__file__).resolve().parent
SCRATCH_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave9-wall2-fermionic-worldline-clm-2026-12-01"
)
FIG_REPO = REPO_DIR / "figures"
FIG_SCR = SCRATCH_DIR / "figures"

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 8.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "figure.dpi": 300,
        "savefig.dpi": 300,
    }
)


def _save_both(fig: plt.Figure, stem: str) -> None:
    FIG_REPO.mkdir(parents=True, exist_ok=True)
    FIG_SCR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        out_r = FIG_REPO / f"{stem}.{ext}"
        fig.savefig(out_r, bbox_inches="tight", dpi=300)
        shutil.copy2(out_r, FIG_SCR / f"{stem}.{ext}")
    plt.close(fig)


def make_fig1(cal: Dict[str, Any], p1: Dict[str, Any]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6))
    fig.subplots_adjust(hspace=0.33, wspace=0.27, top=0.91, bottom=0.07)
    fig.suptitle(
        "Prong 1: Unquenched Fermionic NT Lorentzian CLM Calibration, Dual Audit & Spectra",
        fontsize=13,
        fontweight="bold",
        y=0.97,
    )

    ax = axes[0, 0]
    hmc_map = {r["tag"]: r for r in cal["prong1_fermion_rw_hmc"]}
    tr_x, tr_y, tr_ex, tr_ey = [], [], [], []
    un_x, un_y, un_ex, un_ey = [], [], [], []
    for r in cal["prong1_fermion_clm_calibrations"]:
        if r["tag"].startswith("neg_sing_") or r.get("diverged", False):
            continue
        hmc = hmc_map.get("hmc_" + r["tag"])
        if hmc is None or hmc["avg_phase"] < 0.08:
            continue
        hx, hxe = hmc["t0"]["re_mean"], hmc["t0"]["re_se"]
        cy, cye = r["holomorphic_moments"]["t0"]["re_mean"], r["holomorphic_moments"]["t0"]["re_se"]
        if r["CLM_TRUSTED"]:
            tr_x.append(hx); tr_y.append(cy); tr_ex.append(hxe); tr_ey.append(cye)
        else:
            un_x.append(hx); un_y.append(cy); un_ex.append(hxe); un_ey.append(cye)
    all_v = tr_x + tr_y + un_x + un_y
    lo = min(all_v) - 0.08 if all_v else 0.0
    hi = max(all_v) + 0.08 if all_v else 1.0
    ax.plot([lo, hi], [lo, hi], "--", color="#5d6d7e", lw=1.3, label="Exact CLM = Reweighted HMC")
    if tr_x:
        ax.errorbar(tr_x, tr_y, xerr=tr_ex, yerr=tr_ey, fmt="o", color="#117864", ms=6, capsize=3, label="CLM_TRUSTED (D=4, N=2..4)")
    if un_x:
        ax.errorbar(un_x, un_y, xerr=un_ex, yerr=un_ey, fmt="s", mfc="white", mec="#c0392b", ecolor="#c0392b", ms=6, capsize=3, label="CLM_UNTRUSTED (failed audit)")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("Exact Reweighted HMC <Tr X0^2 / N>_re")
    ax.set_ylabel("Fermionic NT CLM <Tr X0^2 / N>_re")
    ax.set_title("A. D=4 Unquenched Calibration vs Reweighted HMC")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    ax = axes[0, 1]
    runs = p1["runs"] + [r for r in cal["prong1_fermion_clm_calibrations"] if r["tag"].startswith("neg_sing_")]
    pts = {"D4": ([], []), "D6": ([], []), "D10": ([], []), "neg": ([], [])}
    for r in runs:
        if r.get("diverged", False) or r["config"].get("c_f", 0.0) == 0.0:
            continue
        p_val = min(float(r["nns"]["p_drift"]), 18.0)
        s_val = max(float(r["fermion_singular_audit"].get("sigma_min_p01", 1e-4)), 1e-4)
        key = "neg" if r["tag"].startswith("neg_sing_") else f"D{r['config']['D']}"
        pts[key][0].append(p_val)
        pts[key][1].append(s_val)
    ax.axvspan(3.0, 19.0, ymin=0.0, ymax=1.0, color="#eafaf1", alpha=0.35)
    for key, col, mk, lbl in [
        ("D4", "#1b4f72", "o", "D=4 SUSY (c_f=1)"),
        ("D6", "#2e86c1", "^", "D=6 SUSY (c_f=1)"),
        ("D10", "#117864", "D", "D=10 MW (c_f=0.5)"),
        ("neg", "#c0392b", "X", "Small-m_f neg. controls (0.01/0.02)"),
    ]:
        if pts[key][0]:
            ax.semilogy(pts[key][0], pts[key][1], mk, color=col, ms=6.2 if key != "neg" else 8.0, alpha=0.82, linestyle="none", label=lbl)
    ax.axvline(3.0, color="#c0392b", lw=1.4, ls="--", label="NNS trust floor (p = 3)")
    ax.axhline(5e-3, color="#7d3c98", lw=1.3, ls=":", label="sigma_min,p01 floor (5e-3)")
    ax.set_xlabel("NNS drift tail exponent p_drift (capped at 18)")
    ax.set_ylabel("Fermion matrix sigma_min (1st percentile)")
    ax.set_title("B. Dual Trust Audit: NNS Tail vs Singular-Drift Floor")
    ax.set_xlim(0.5, 19.0)
    ax.set_ylim(3e-4, 1.0)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.6)

    ax = axes[1, 0]
    Ns = [4, 6, 8]
    for D_val, contour, cf_lbl, target_mf, col, fmt in [
        (10, "nt", "D=10 Bosonic (c_f=0)", 0.0, "#7f8c8d", "o--"),
        (10, "euc", "D=10 MW euc (m_f=2.0)", 2.0, "#117864", "D-"),
        (10, "nt", "D=10 MW NT (m_f=2.0)", 2.0, "#0b5345", "s-"),
        (6, "nt", "D=6 Bosonic (c_f=0)", 0.0, "#5dade2", "o:"),
        (6, "euc", "D=6 SUSY euc (m_f=1.0)", 1.0, "#2471a3", "^-"),
        (6, "nt", "D=6 SUSY NT (m_f=1.0)", 1.0, "#1b4f72", "v--"),
    ]:
        xs, ys, es = [], [], []
        for N in Ns:
            cands = [
                r for r in p1["runs"]
                if r["config"]["D"] == D_val and r["config"]["N"] == N
                and abs(r["config"]["eps"] - 1.00) < 1e-6
                and r["CLM_TRUSTED"]
                and (
                    (target_mf == 0.0 and r["config"]["c_f"] == 0.0)
                    or (target_mf > 0.0 and r["config"]["c_f"] > 0.0 and r["config"]["ferm_contour"] == contour and abs(r["config"]["m_f"] - target_mf) < 1e-6)
                )
            ]
            if cands:
                r = cands[0]
                l3 = r["spatial_inertia_herm"]["eigenvalues"][2]["mean"]
                l4 = max(r["spatial_inertia_herm"]["eigenvalues"][3]["mean"], 1e-12)
                se3 = r["spatial_inertia_herm"]["eigenvalues"][2]["se"]
                se4 = r["spatial_inertia_herm"]["eigenvalues"][3]["se"]
                ratio = l3 / l4
                xs.append(N)
                ys.append(ratio)
                es.append(ratio * math.hypot(se3 / max(l3, 1e-12), se4 / l4))
        if xs:
            ax.errorbar(xs, ys, yerr=es, fmt=fmt, color=col, lw=1.8, ms=6, capsize=3, label=cf_lbl)
    ax.axhline(1.0, color="#7f8c8d", lw=1.0, ls=":")
    ax.set_xticks(Ns)
    ax.set_xlabel("Matrix size N (eps = 1.00, all CLM_TRUSTED)")
    ax.set_ylabel("Spatial inertia ratio lambda_3 / lambda_4")
    ax.set_title("C. SO(D-1) -> SO(3) Breaking Test in D=6 & D=10")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.6)

    ax = axes[1, 1]
    labels, vals, errs, colors = [], [], [], []
    specs = [
        ("D4 Bos\nN12", lambda r: r["config"]["D"] == 4 and r["config"]["N"] == 12 and r["config"]["c_f"] == 0.0 and abs(r["config"]["eps"] - 1.0) < 1e-6, "#7f8c8d"),
        ("D4 SUSY\nN8 m1.0", lambda r: r["config"]["D"] == 4 and r["config"]["N"] == 8 and r["config"]["c_f"] == 1.0 and r["config"]["ferm_contour"] == "nt" and abs(r["config"]["eps"] - 1.0) < 1e-6 and abs(r["config"]["m_f"] - 1.0) < 1e-6, "#1b4f72"),
        ("D4 SUSY\nN8 (e.6)", lambda r: r["config"]["D"] == 4 and r["config"]["N"] == 8 and r["config"]["c_f"] == 1.0 and r["config"]["ferm_contour"] == "nt" and abs(r["config"]["eps"] - 0.6) < 1e-6 and abs(r["config"]["m_f"] - 1.0) < 1e-6, "#2e86c1"),
        ("D6 Bos\nN8", lambda r: r["config"]["D"] == 6 and r["config"]["N"] == 8 and r["config"]["c_f"] == 0.0 and abs(r["config"]["eps"] - 1.0) < 1e-6, "#95a5a6"),
        ("D6 SUSY\nN8 m1.0", lambda r: r["config"]["D"] == 6 and r["config"]["N"] == 8 and r["config"]["c_f"] == 1.0 and r["config"]["ferm_contour"] == "nt" and abs(r["config"]["eps"] - 1.0) < 1e-6 and abs(r["config"]["m_f"] - 1.0) < 1e-6, "#117864"),
        ("D10 Bos\nN8", lambda r: r["config"]["D"] == 10 and r["config"]["N"] == 8 and r["config"]["c_f"] == 0.0 and abs(r["config"]["eps"] - 1.0) < 1e-6, "#bdc3c7"),
        ("D10 MW\nN8 m2.0", lambda r: r["config"]["D"] == 10 and r["config"]["N"] == 8 and r["config"]["c_f"] == 0.5 and r["config"]["ferm_contour"] == "nt" and abs(r["config"]["eps"] - 1.0) < 1e-6 and abs(r["config"]["m_f"] - 2.0) < 1e-6, "#0b5345"),
        ("D10 MW\nN8 (e.6)", lambda r: r["config"]["D"] == 10 and r["config"]["N"] == 8 and r["config"]["c_f"] == 0.5 and r["config"]["ferm_contour"] == "euc" and abs(r["config"]["eps"] - 0.6) < 1e-6 and abs(r["config"]["m_f"] - 2.0) < 1e-6, "#148f77"),
    ]
    for lbl, pred, col in specs:
        hits = [r for r in p1["runs"] if r["CLM_TRUSTED"] and pred(r)]
        if not hits:
            continue
        r = hits[0]
        labels.append(lbl)
        vals.append(r["spin2_vs_spin0"]["m2_over_m0_susceptibility"])
        errs.append(r["spin2_vs_spin0"]["m2_over_m0_susceptibility_se"])
        colors.append(col)
    xi = np.arange(len(labels))
    ax.axhspan(0.0, 0.15, color="#abebc6", alpha=0.40, label="Massless spin-2 target (< 0.15)")
    if len(labels) > 0:
        ax.bar(xi, vals, yerr=errs, width=0.58, color=colors, edgecolor="#1c2833", capsize=3.5, alpha=0.88)
        ax.set_xticks(xi)
        ax.set_xticklabels(labels, fontsize=7.6)
    ax.axhline(1.0, color="#7f8c8d", lw=0.9, ls=":")
    ax.set_ylabel("Spin-2 / Spin-0 gap ratio m_2 / m_0")
    ax.set_title("D. Trusted Fermionic vs Bosonic Spin-2 Gap (Largest N)")
    ax.set_ylim(0.0, max(vals + [1.25]) * 1.22)
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    _save_both(fig, "fig1_fermionic_nt_clm_calibration_and_audit")


def make_fig2(p2: Dict[str, Any]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6))
    fig.subplots_adjust(hspace=0.33, wspace=0.27, top=0.91, bottom=0.07)
    fig.suptitle(
        "Prong 2: (0+1)D Worldline Hopping Causal Chain in Gauge-Cooled NT Lorentzian CLM",
        fontsize=13,
        fontweight="bold",
        y=0.97,
    )

    runs = p2["runs"]

    ax = axes[0, 0]
    khs = [0.0, 0.25, 1.0, 2.5, 5.0]
    x_idx = np.arange(len(khs))
    kh_lbls = [f"{k:.2f}" for k in khs]
    for N, Nt, col, fmt in [
        (4, 8, "#85c1e9", "o--"),
        (8, 8, "#2e86c1", "s--"),
        (12, 8, "#1b4f72", "D--"),
        (8, 16, "#117864", "s-"),
        (12, 16, "#0b5345", "D-"),
    ]:
        xs, ys = [], []
        for idx, kh in enumerate(khs):
            hits = [r for r in runs if r["config"]["N"] == N and r["config"]["Nt"] == Nt and abs(r["config"]["kappa_hop"] - kh) < 1e-6 and abs(r["config"]["eps"] - 0.60) < 1e-6 and not r.get("diverged", False)]
            if hits:
                xs.append(idx)
                ys.append(min(float(hits[0]["nns"]["p_drift"]), 30.0))
        if xs:
            ax.plot(xs, ys, fmt, color=col, lw=1.8, ms=5.5, label=f"N={N}, Nt={Nt}")
    ax.axhline(3.0, color="#c0392b", lw=1.4, ls="--", label="NNS trust floor (p = 3)")
    ax.set_xlabel("Worldline hopping stiffness kappa_hop (eps = 0.60)")
    ax.set_ylabel("NNS drift tail exponent p_drift (capped at 30)")
    ax.set_title("A. Worldline NNS Trust Audit Across N, Nt & kappa_hop")
    ax.set_xticks(x_idx)
    ax.set_xticklabels(kh_lbls)
    ax.set_ylim(0.0, 27.5)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, ncol=2)

    ax = axes[0, 1]
    Ns = [4, 6, 8, 12]
    for kh, col, fmt in [
        (0.0, "#7f8c8d", "o--"),
        (0.25, "#2e86c1", "^-"),
        (1.0, "#117864", "s-"),
        (2.5, "#d35400", "D-"),
        (5.0, "#922b21", "v-"),
    ]:
        xs, ys, es = [], [], []
        for N in Ns:
            hits = [r for r in runs if r["config"]["N"] == N and r["config"]["Nt"] == 16 and abs(r["config"]["kappa_hop"] - kh) < 1e-6 and abs(r["config"]["eps"] - 0.60) < 1e-6 and r["CLM_TRUSTED"]]
            if hits:
                xs.append(N)
                ys.append(hits[0]["causality_locality"]["w_band_over_N_mean"])
                es.append(hits[0]["causality_locality"]["w_band_over_N_se"])
        if xs:
            ax.errorbar(xs, ys, yerr=es, fmt=fmt, color=col, lw=1.8, ms=5.5, capsize=3, label=f"kappa_hop = {kh:.2f}")
    ax.axhline(1.0 / math.sqrt(6.0), color="#7d3c98", lw=1.3, ls="--", label="Uniform matrix (0.408)")
    ax.plot(Ns, [1.0 / n for n in Ns], ":", color="#1c2833", lw=1.3, label="Ideal 1/N causal scaling")
    ax.set_xticks(Ns)
    ax.set_xlabel("Matrix size N (Nt = 16, eps = 0.60)")
    ax.set_ylabel("Spatial band width w_band / N")
    ax.set_title("B. Spatial Band Localization vs N and Worldline Hopping")
    ax.set_ylim(0.0, 0.48)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, ncol=2, fontsize=7.6)

    ax = axes[1, 0]
    for kh, col in [(0.25, "#2e86c1"), (1.0, "#117864"), (5.0, "#c0392b")]:
        hits = [r for r in runs if r["config"]["N"] == 12 and r["config"]["Nt"] == 16 and abs(r["config"]["kappa_hop"] - kh) < 1e-6 and abs(r["config"]["eps"] - 0.60) < 1e-6 and r["CLM_TRUSTED"]]
        if not hits:
            continue
        wc = hits[0]["worldline_correlators"]
        c0 = np.asarray(wc["J0_so3"]["C_mean"], dtype=np.float64)
        c2 = np.asarray(wc["J2_so3"]["C_mean"], dtype=np.float64)
        dt_arr = np.arange(len(c0))
        c0_n = np.where(c0 > 0.0, c0 / max(c0[0], 1e-18), np.nan)
        c2_n = np.where(c2 > 0.0, c2 / max(c2[0], 1e-18), np.nan)
        ax.semilogy(dt_arr, c0_n, "o--", color=col, lw=1.4, ms=4.5, alpha=0.80, label=f"Spin-0 kh={kh:.2f}")
        ax.semilogy(dt_arr, c2_n, "s-", color=col, lw=2.0, ms=4.8, label=f"Spin-2 kh={kh:.2f}")
    ax.set_xlabel("Worldline separation Delta t (Nt = 16, N = 12, eps = 0.60)")
    ax.set_ylabel("Normalized correlator C(Delta t) / C(0)")
    ax.set_title("C. Worldline Temporal Correlator Decay (Spin-2 vs Spin-0)")
    ax.set_ylim(1e-3, 1.35)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, ncol=2, fontsize=7.6)

    ax = axes[1, 1]
    ax.axhspan(0.0, 0.15, color="#abebc6", alpha=0.40, label="Gapless spin-2 target (< 0.15)")
    for N, col, fmt in [(4, "#5dade2", "o--"), (6, "#2e86c1", "^-"), (8, "#117864", "s-"), (12, "#922b21", "D-")]:
        xs, ys, es = [], [], []
        for idx, kh in enumerate(khs):
            hits = [r for r in runs if r["config"]["N"] == N and r["config"]["Nt"] == 16 and abs(r["config"]["kappa_hop"] - kh) < 1e-6 and abs(r["config"]["eps"] - 0.60) < 1e-6 and r["CLM_TRUSTED"]]
            if hits:
                xs.append(idx)
                ys.append(hits[0]["worldline_correlators"]["m2_over_m0_susceptibility"])
                es.append(hits[0]["worldline_correlators"]["m2_over_m0_susceptibility_se"])
        if xs:
            ax.errorbar(xs, ys, yerr=es, fmt=fmt, color=col, lw=1.9, ms=5.8, capsize=3, label=f"m2/m0 susc (N={N}, Nt=16)")
    xs_d, ys_d = [], []
    for idx, kh in enumerate(khs):
        hits = [r for r in runs if r["config"]["N"] == 12 and r["config"]["Nt"] == 16 and abs(r["config"]["kappa_hop"] - kh) < 1e-6 and abs(r["config"]["eps"] - 0.60) < 1e-6 and r["CLM_TRUSTED"]]
        if hits and hits[0]["worldline_correlators"].get("m2_over_m0_dir01") is not None:
            xs_d.append(idx)
            ys_d.append(hits[0]["worldline_correlators"]["m2_over_m0_dir01"])
    if xs_d:
        ax.plot(xs_d, ys_d, "X:", color="#1c2833", lw=1.7, ms=7, label="m2/m0 direct C(0)/C(1) (N=12)")
    ax.axhline(1.0, color="#7f8c8d", lw=0.9, ls=":")
    ax.set_xlabel("Worldline hopping stiffness kappa_hop (eps = 0.60)")
    ax.set_ylabel("Spin-2 / Spin-0 gap ratio m_2 / m_0")
    ax.set_title("D. Worldline Spin-2 vs Spin-0 Gap Ratio Across N & kappa_hop")
    ax.set_xticks(x_idx)
    ax.set_xticklabels(kh_lbls)
    ax.set_ylim(0.0, 2.05)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.6)

    _save_both(fig, "fig2_worldline_hopping_causality_and_spin2")


def main() -> None:
    cal = json.loads((REPO_DIR / "wave9_wall2_calibration_results.json").read_text(encoding="utf-8"))
    p1 = json.loads((REPO_DIR / "prong1_fermionic_clm_results.json").read_text(encoding="utf-8"))
    p2 = json.loads((REPO_DIR / "prong2_worldline_clm_results.json").read_text(encoding="utf-8"))
    make_fig1(cal, p1)
    make_fig2(p2)
    print("Generated Wave 9 Wall 2 figures cleanly in repo and scratch.")


if __name__ == "__main__":
    main()
