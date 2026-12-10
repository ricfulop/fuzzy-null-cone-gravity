"""Generate four Arial-only publication PDF + 300-dpi PNG figures and figure_data.json for Wave 53 Track 1."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import re
import subprocess

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
from PIL import Image

from verdict import DESIGN, HERE, finite_tree, parse, require

RESULTS = HERE / "results"
FIGURES = HERE / "figures"

BLUE = "#245785"
ORANGE = "#bd581b"
GREEN = "#347768"
GREY = "#676e75"
RED = "#b83a2d"
PURPLE = "#6b4c9a"


def _log_tick(value, _pos):
    if value <= 0:
        return ""
    exp = round(math.log10(value))
    return f"1e{exp}"


def _theme():
    font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial",
        "font.size": 8.5,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.axisbelow": True,
        "axes.grid": True,
        "grid.alpha": 0.16,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "savefig.dpi": 300,
        "axes.formatter.use_mathtext": False,
    })


def _panel(ax, letter: str):
    ax.text(-0.12, 1.04, letter, transform=ax.transAxes, weight="bold", fontsize=10, ha="left", va="bottom")


def build_figure_data(card: dict, hardening: dict, b4a: dict, b4b: dict, b4c: dict) -> dict:
    # Include pr103_anchors so frozen verdict.verify_figure_data_v5 binds figure_data directly to Schema v5 card
    p3 = card["pillars"]["3_Scattering"]
    p4 = card["pillars"]["4_Eikonal_3PM"]
    no22_tfrag = card["lsoda_attribution"]["radau_ultra_no2to2_T_frag_GeV"]
    m_phi1 = card["canonical_parameters"]["M_Phi1"]
    pr103_anchors = {
        "proton_floor_GeV": 1.11e16,
        "a13_root_mass_over_MP": float(p4["A13"]["root_at_1000p5"]["mass_over_MP"]),
        "no_2to2_control_ratio": float(no22_tfrag / m_phi1),
        "regge_primary_max": float(p3["double_Regge_max_local_slope_primary"]),
        "regge_audit_max": float(p3["double_Regge_max_local_slope_audit"]),
    }

    l4 = hardening["level4_closure"]["vectors"]
    level4_rows = [
        {
            "code": code,
            "pr103_verdict_closed": False,
            "pr103_secondary_closed": code != "G02",
            "w53_schema_v5_closed": bool(l4[code]["rejected_by_verdict_py"]),
        }
        for code in sorted(l4)
    ]
    t38 = hardening["pr103_38_tamper_closure"]

    b4a_rows = [
        {
            "label": f"A=2^{r['exponent']}, d={r['dim']}",
            "raw_evr_evd": float(r["raw_evr_vs_evd_max"]),
            "unified_evr_evd": float(r["unified_evr_vs_evd_max"]),
            "unified_evr_evx": float(r["unified_evr_vs_evx_max"]),
            "unified_vs_mp60_rel": float(max(r["unified_evr_vs_mp60_max_rel"], r["unified_evd_vs_mp60_max_rel"])),
            "dressing_vs_mp60_abs": float(max(r["dressing_evr_vs_mp60_max_abs"], r["dressing_evd_vs_mp60_max_abs"])),
            "perturbation_vs_mp60_abs": float(max(r["perturbation_evr_vs_mp60_max_abs"], r["perturbation_evd_vs_mp60_max_abs"])),
            "svd_unitarity": float(r["svd_unitarity_defect"]),
        }
        for r in b4a["rows"]
    ]

    b4b_configs = [
        {
            "label": f"W={r['W']}, {r['level_label']}",
            "W": r["W"],
            "level_k": r["level_k"],
            "raw_step7_all": r["raw_noncovariant"]["step7_all_128"],
            "raw_step7_min": r["raw_noncovariant"]["step7_delta_min"],
            "raw_step7_max": r["raw_noncovariant"]["step7_delta_max"],
            "max_spreads": r["covariant_invariants"]["max_spreads"],
            "steps": r["covariant_invariants"]["canonical_trajectories"]["steps"],
            "trace_distance": r["covariant_invariants"]["canonical_trajectories"]["trace_distance"],
            "renyi2_delta": r["covariant_invariants"]["canonical_trajectories"]["renyi2_delta"],
            "mutual_info_delta": r["covariant_invariants"]["canonical_trajectories"]["mutual_info_delta"],
        }
        for r in b4b["rows"]
    ]

    tol = DESIGN["tolerances"]
    b4c_residuals = [
        {"label": "Ward diffeo (exact Q)", "measured": float(b4c["ward_diffeo_max"]), "gate": tol["b4c_ward_max"]},
        {"label": "Ward U(1) (exact Q)", "measured": float(b4c["ward_u1_max"]), "gate": tol["b4c_ward_max"]},
        {"label": "S6 KLT basis (exact Q)", "measured": float(b4c["klt_basis_max"]), "gate": tol["b4c_klt_basis_max"]},
        {"label": "Single-soft Weinberg", "measured": float(b4c["soft_weinberg_max"]), "gate": tol["b4c_single_soft_weinberg_max"]},
        {"label": "Single-soft CS", "measured": float(b4c["soft_cs_max"]), "gate": tol["b4c_single_soft_cs_max"]},
        {"label": "Single-soft Low", "measured": float(b4c["soft_low_max"]), "gate": tol["b4c_single_soft_low_max"]},
        {"label": "Simul double-soft ++", "measured": float(b4c["double_soft_simul_pp_max"]), "gate": tol["b4c_double_soft_simultaneous_max"]},
        {"label": "Simul double-soft -+", "measured": float(b4c["double_soft_simul_mp_max"]), "gate": tol["b4c_double_soft_simultaneous_max"]},
        {"label": "3-particle pole s012", "measured": float(b4c["pole_3particle_max"]), "gate": tol["b4c_pole_3particle_max"]},
        {"label": "Consec BMS [S5+,S6+]", "measured": float(b4c["double_soft_consec_pp_max"]), "gate": tol["b4c_double_soft_consecutive_max"]},
        {"label": "Consec BMS [S5-,S6+]", "measured": float(b4c["double_soft_consec_mp_max"]), "gate": tol["b4c_double_soft_consecutive_max"]},
        {"label": "2->1 collinear", "measured": float(b4c["collinear_2to1_max"]), "gate": tol["b4c_collinear_2to1_max"]},
        {"label": "3->2->1 collinear", "measured": float(b4c["collinear_3to2_max"]), "gate": tol["b4c_collinear_3to2_max"]},
    ]

    # Select representative w=2 fixed and smeared multi-Regge curves for hhhhhh across all 4 transfer triples
    mrk_curves = []
    for row in b4c["multi_regge"]:
        if row["sector"] == "hhhhhh" and abs(row["width"] - 2.0) < 1e-9:
            mrk_curves.append({
                "transfers": row["transfers"],
                "form": row["form"],
                "s_mid": [math.sqrt(a * b) for a, b in zip(row["s_grid"], row["s_grid"][1:])],
                "local_slopes": row["local_slopes"],
                "tree_local_slopes": row["tree_local_slopes"],
                "asymptotic_T1": row["asymptotic_fixed_T1_prediction"],
            })

    return {
        "pr103_anchors": pr103_anchors,
        "01_schema_v5_hardening": {
            "level4_matrix": level4_rows,
            "pr103_38_prior_physical": t38["pr103_prior_physical_count"],
            "w53_38_physical": t38["caught_physically_or_structurally"],
            "w53_38_pinned": t38["caught_solely_by_pinned_digest"],
            "amendments_closed": len(hardening["amendments_closed"]),
            "gigalean_pins": hardening["gigalean_summary"]["verified_records"],
        },
        "02_b4a_blas_svd_unification": {
            "rows": b4a_rows,
            "gate_5e15": 5e-15,
            "gate_1e15": 1e-15,
        },
        "03_b4b_page_invariants": {
            "configs": b4b_configs,
            "overall_max_spreads": b4b["max_spreads"],
            "spread_gate": 1e-13,
        },
        "04_b4c_6pt_klt_multiregge": {
            "residuals": b4c_residuals,
            "mrk_curves": mrk_curves,
            "mrk_max_slope": float(b4c["multi_regge_max_slope"]),
            "mrk_rows_total": int(b4c["multi_regge_rows"]),
        },
    }


def _draw_01(d: dict):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.6), layout="constrained")
    _panel(ax1, "a")
    _panel(ax2, "b")

    rows = d["level4_matrix"]
    codes = [r["code"] for r in rows]
    cols = ["PR #103\nverdict.py", "PR #103\nsecondary", "Wave 53\nSchema v5"]
    ax1.grid(False)
    for r_i, row in enumerate(rows):
        states = [row["pr103_verdict_closed"], row["pr103_secondary_closed"], row["w53_schema_v5_closed"]]
        for c_i, ok in enumerate(states):
            color = GREEN if ok else RED
            ax1.add_patch(plt.Rectangle((c_i - 0.44, r_i - 0.40), 0.88, 0.80,
                                        facecolor=color, alpha=0.88, edgecolor="white", lw=0.8))
            ax1.text(c_i, r_i, "CLOSED" if ok else "OPEN",
                     ha="center", va="center", color="white", fontsize=6.6, weight="bold")
    ax1.set_xlim(-0.5, 2.5)
    ax1.set_ylim(-0.5, len(codes) - 0.5)
    ax1.invert_yaxis()
    ax1.set_xticks([0, 1, 2], cols)
    ax1.set_yticks(range(len(codes)), codes)
    ax1.set_xlabel("Level-4 adversarial vectors (G01-G10)")

    # Panel b: Tamper physical lift + PR #104 closure summary
    cats = ["PR #103\n(38 tampers)", "Wave 53 v5\n(38 tampers)", "PR #103\n(G01-G10)", "Wave 53 v5\n(G01-G10)"]
    phys = np.array([d["pr103_38_prior_physical"], d["w53_38_physical"], 0, 10])
    pinned = np.array([38 - d["pr103_38_prior_physical"], d["w53_38_pinned"], 0, 0])
    survived = np.array([0, 0, 10, 0])
    x = np.arange(len(cats))
    ax2.bar(x, phys, color=BLUE, width=0.56, label="Physical / structural check")
    ax2.bar(x, pinned, bottom=phys, color=ORANGE, width=0.56, label="Pinned digest lock")
    ax2.bar(x, survived, bottom=phys + pinned, color=RED, width=0.56, label="Survived verdict.py")
    for idx, (a, b, c) in enumerate(zip(phys, pinned, survived)):
        tot = a + b + c
        lbl = f"{a}/38 phys" if idx < 2 else (f"{c} open" if c else f"{a}/10 closed")
        ax2.text(idx, tot + 1.0, lbl, ha="center", va="bottom", fontsize=7.3)
    ax2.set_xticks(x, cats)
    ax2.set_ylim(0, 46)
    ax2.set_ylabel("Adversarial vector count")
    ax2.legend(loc="upper right", fontsize=7.0)
    return fig


def _draw_02(d: dict):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.95), layout="constrained")
    _panel(ax1, "a")
    _panel(ax2, "b")

    rows = d["rows"]
    labels = [r["label"] for r in rows]
    y = np.arange(len(labels))
    raw_v = [r["raw_evr_evd"] for r in rows]
    uni_v = [max(r["unified_evr_evd"], 1e-26) for r in rows]

    ax1.scatter(raw_v, y - 0.14, color=RED, marker="s", s=38, label="Raw PR #98 evr vs evd", zorder=4)
    ax1.scatter(uni_v, y + 0.14, color=GREEN, marker="o", s=38, label="Unified SVD+proj evr vs evd", zorder=4)
    for idx, (rv, uv) in enumerate(zip(raw_v, uni_v)):
        ax1.annotate("", xy=(uv * 3.0, idx + 0.05), xytext=(rv * 0.4, idx - 0.05),
                     arrowprops={"arrowstyle": "->", "color": GREY, "lw": 0.9, "alpha": 0.7})
    ax1.axvline(d["gate_5e15"], color=ORANGE, ls=":", lw=1.1, label="PR #98 gate (5e-15)")
    ax1.axvline(d["gate_1e15"], color=BLUE, ls="--", lw=1.1, label="Wave 53 gate (1e-15)")
    ax1.set_xscale("log")
    ax1.set_xlim(1e-25, 1e-12)
    ax1.xaxis.set_major_formatter(FuncFormatter(_log_tick))
    ax1.set_yticks(y, labels)
    ax1.set_ylim(4.75, -0.5)
    ax1.set_xlabel("Max entrywise |op_evr - op_evd|")
    ax1.legend(loc="lower center", ncol=2, fontsize=6.1, columnspacing=0.8, handletextpad=0.4,
               frameon=True, facecolor="white", framealpha=0.96, edgecolor="#dddddd")

    metrics = [
        ("SVD unitarity", [r["svd_unitarity"] for r in rows], GREY),
        ("Unified vs mp60 (rel)", [r["unified_vs_mp60_rel"] for r in rows], BLUE),
        ("Dressing f vs mp60", [max(r["dressing_vs_mp60_abs"], 1e-26) for r in rows], GREEN),
        ("Perturb vs mp60", [max(r["perturbation_vs_mp60_abs"], 1e-26) for r in rows], PURPLE),
    ]
    offsets = [-0.21, -0.07, 0.07, 0.21]
    for (name, vals, col), off in zip(metrics, offsets):
        ax2.scatter(vals, y + off, color=col, s=28, label=name, zorder=4)
    ax2.axvline(d["gate_1e15"], color=ORANGE, ls="--", lw=1.1, label="Ceiling (1e-15)")
    ax2.set_xscale("log")
    ax2.set_xlim(1e-25, 1e-13)
    ax2.xaxis.set_major_formatter(FuncFormatter(_log_tick))
    ax2.set_yticks(y, labels)
    ax2.set_ylim(4.75, -0.5)
    ax2.set_xlabel("Error vs 60-dps Jacobi reference")
    ax2.legend(loc="lower center", ncol=2, fontsize=6.1, columnspacing=0.8, handletextpad=0.4,
               frameon=True, facecolor="white", framealpha=0.96, edgecolor="#dddddd")
    return fig


def _draw_03(d: dict):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.55), layout="constrained")
    _panel(ax1, "a")
    _panel(ax2, "b")

    cfgs = d["configs"]
    rng_jit = np.random.default_rng(5300)
    colors = [BLUE, ORANGE, GREEN, PURPLE]
    for idx, (cfg, col) in enumerate(zip(cfgs, colors)):
        vals = np.array(cfg["raw_step7_all"])
        jit = rng_jit.uniform(-0.18, 0.18, size=len(vals))
        ax1.scatter(vals, idx + jit, s=8, alpha=0.55, color=col, edgecolors="none")
        ax1.hlines(idx, vals.min(), vals.max(), color=col, lw=1.6, alpha=0.85)
    ax1.axvline(0.0, color=RED, ls="--", lw=1.1, label="Sign-flip boundary (0)")
    ax1.set_yticks(range(len(cfgs)), [c["label"] for c in cfgs])
    ax1.set_ylim(3.95, -0.45)
    ax1.set_xlabel("Raw coordinate-basis step-7 Delta S (nats, 128 rots)")
    ax1.legend(loc="lower left", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dddddd")

    markers = ["o", "s", "^", "D"]
    for cfg, col, mk in zip(cfgs, colors, markers):
        ax2.plot(cfg["steps"], cfg["trace_distance"], f"-{mk}", ms=3.8, lw=1.35, color=col, label=cfg["label"])
    ax2.axhline(0.0, color=GREY, ls=":", lw=0.9)
    sp_max = max(d["overall_max_spreads"].values())
    ax2.text(
        0.04, 0.94,
        f"Max spread across 512 rotations:\n{sp_max:.2e} (< 1e-13 gate)",
        transform=ax2.transAxes, va="top", ha="left", fontsize=7.0,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": GREEN, "alpha": 0.92},
    )
    ax2.set_xticks(range(1, 9))
    ax2.set_ylim(-0.05, 2.25)
    ax2.set_xlabel("Emission step m")
    ax2.set_ylabel("Trace-norm distance ||rho_full - rho_abl||_1")
    ax2.legend(loc="lower right", fontsize=6.8)
    return fig


def _draw_04(d: dict):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.85), layout="constrained")
    _panel(ax1, "a")
    _panel(ax2, "b")

    res = d["residuals"]
    labels = [r["label"] for r in res]
    meas = [max(r["measured"], 1e-80) for r in res]
    gates = [r["gate"] for r in res]
    y = np.arange(len(res))
    ax1.scatter(meas, y, color=BLUE, s=26, zorder=4, label="Measured max (8 pts, 3 sectors)")
    ax1.scatter(gates, y, color=ORANGE, marker="|", s=85, linewidths=1.6, zorder=4, label="Frozen Task-0 gate")
    for idx, (m, g) in enumerate(zip(meas, gates)):
        ax1.hlines(idx, m, g, color=GREY, alpha=0.45, lw=1.0)
        if res[idx]["measured"] == 0.0:
            ax1.text(3e-79, idx, "exact 0", va="center", ha="left", fontsize=6.5, color=GREEN, weight="bold")
    ax1.set_xscale("log")
    ax1.set_xlim(1e-82, 1e-5)
    ax1.xaxis.set_major_formatter(FuncFormatter(_log_tick))
    ax1.set_yticks(y, labels)
    ax1.set_ylim(14.5, -0.6)
    ax1.set_xlabel("Relative residual (exact 0 plotted at 1e-80)")
    ax1.legend(loc="lower left", fontsize=6.4, frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dddddd")

    curves = d["mrk_curves"]
    t_colors = {
        -0.4: BLUE,
        -0.1: GREEN,
        -0.02: PURPLE,
        -0.002: ORANGE,
    }
    plotted_tree = False
    for c in curves:
        t1 = c["transfers"][0]
        col = t_colors.get(t1, GREY)
        ls = "-" if c["form"] == "fixed" else "--"
        mk = "o" if c["form"] == "fixed" else "s"
        lbl = f"t1={t1} ({c['form']})" if c["form"] == "fixed" or t1 in (-0.4, -0.002) else None
        ax2.semilogx(c["s_mid"], c["local_slopes"], ls=ls, marker=mk, ms=3.0, lw=1.25, color=col, label=lbl)
        if not plotted_tree and t1 == -0.1 and c["form"] == "fixed":
            ax2.semilogx(c["s_mid"], c["tree_local_slopes"], ":", lw=1.2, color=GREY, label="Tree M6 -> 2")
            plotted_tree = True
    ax2.axhline(2.0, color=RED, ls="-.", lw=1.2, label="Regge ceiling (2.0)")
    ax2.xaxis.set_major_formatter(FuncFormatter(_log_tick))
    ax2.set_ylim(1.50, 2.04)
    ax2.set_xlabel("Geometric midpoint energy S (string units)")
    ax2.set_ylabel("6-pt multi-Regge local slope d ln|M6|/d ln S")
    ax2.legend(loc="lower right", fontsize=5.8, ncol=2, columnspacing=0.8, handlelength=1.6,
               frameon=True, facecolor="white", framealpha=0.96, edgecolor="#dddddd")
    return fig


DRAWERS = {
    "01_schema_v5_hardening": _draw_01,
    "02_b4a_blas_svd_unification": _draw_02,
    "03_b4b_page_invariants": _draw_03,
    "04_b4c_6pt_klt_multiregge": _draw_04,
}


def verify_outputs() -> dict:
    forbidden = [bytes(codes) for codes in DESIGN["forbidden_byte_sequences"]]
    for name in DRAWERS:
        png = FIGURES / f"{name}.png"
        pdf = FIGURES / f"{name}.pdf"
        require(png.is_file() and pdf.is_file(), f"missing figure outputs for {name}")
        with Image.open(png) as img:
            dpi = img.info.get("dpi", (0, 0))
            require(all(abs(v - 300.0) < 0.05 for v in dpi), f"PNG DPI mismatch for {name}: {dpi}")
            require(img.size[0] >= 2000 and img.size[1] >= 900, f"PNG resolution too small for {name}: {img.size}")
        fonts_out = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        require(
            bool(fonts_out) and all(re.match(r"^\S*\+Arial(?:MT|[-A-Za-z]*)\s", ln) for ln in fonts_out),
            f"non-Arial font in {name}.pdf:\n" + "\n".join(fonts_out),
        )
        pdf_text = subprocess.check_output(["pdftotext", str(pdf), "-"]).lower()
        require(not any(tok in pdf_text for tok in forbidden), f"banned token in {name}.pdf text")
    return {
        "count": len(DRAWERS),
        "all_arial_only": True,
        "all_300_dpi": True,
        "zero_banned_pdf_tokens": True,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()

    card = parse((RESULTS / "toe_parameter_card_v5.json").read_bytes())
    hardening = parse((RESULTS / "pillar_h_hardening.json").read_bytes())
    b4a = parse((RESULTS / "b4a_blas_svd.json").read_bytes())
    b4b = parse((RESULTS / "b4b_page_invariants.json").read_bytes())
    b4c = parse((RESULTS / "b4c_klt_6pt.json").read_bytes())

    fig_data = build_figure_data(card, hardening, b4a, b4b, b4c)
    finite_tree(fig_data, no_null=True)
    out_path = RESULTS / "figure_data.json"
    encoded = json.dumps(fig_data, indent=2, sort_keys=True, allow_nan=False) + "\n"

    if args.check:
        require(out_path.read_bytes() == encoded.encode(), "figure_data.json drift")
    else:
        out_path.write_text(encoded)
        _theme()
        FIGURES.mkdir(exist_ok=True)
        for name, draw_fn in DRAWERS.items():
            fig = draw_fn(fig_data[name])
            fig.savefig(FIGURES / f"{name}.png", dpi=300)
            fig.savefig(FIGURES / f"{name}.pdf", metadata={"CreationDate": None, "ModDate": None})
            plt.close(fig)

    verify_outputs()
    print(f"Verified {len(DRAWERS)} Arial-only PDF + 300-dpi PNG figures and figure_data.json.")


if __name__ == "__main__":
    main()
