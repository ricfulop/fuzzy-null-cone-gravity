"""Generate three Arial-only publication PDF + 300-dpi PNG figures and figure_data.json."""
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

from verdict import GATE, HERE, finite_tree, parse, require

RESULTS = HERE / "results"
FIGURES = HERE / "figures"

BLUE = "#245785"
ORANGE = "#bd581b"
GREEN = "#347768"
GREY = "#676e75"
LIGHT_RED = "#d95f02"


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
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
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


def build_figure_data(probe_a: dict, probe_b: dict, probe_c: dict, probe_d: dict) -> dict:
    t38 = probe_a["tamper_38_replay"]["vectors"]
    families = [
        ("Legacy T1-T4", [f"T{i}" for i in range(1, 5)]),
        ("Escalated E01-E18", [f"E{i:02}" for i in range(1, 19)]),
        ("Level-3 F01-F10", [f"F{i:02}" for i in range(1, 11)]),
        ("Horizon H01-H06", [f"H{i:02}" for i in range(1, 7)]),
    ]
    tamper_breakdown = []
    for label, codes in families:
        phys = sum(1 for c in codes if t38[c]["caught_by_physical_or_structural_check"])
        pinned = sum(1 for c in codes if t38[c]["caught_solely_by_pinned_digest"])
        tamper_breakdown.append({"family": label, "physical_or_structural": phys, "pinned_digest_only": pinned})

    l4 = probe_a["level4_tampers"]["vectors"]
    level4_rows = [
        {
            "code": code,
            "target": l4[code]["target"],
            "survived_verdict_py": bool(l4[code]["survived_verdict_py"]),
            "rejected_secondary": bool(l4[code]["secondary_check"]["rejected"]),
        }
        for code in sorted(l4)
    ]

    no22 = probe_b["no2to2_hp"]
    ref_t = float(no22["radau_ultra_no2to2_T_frag_GeV"])
    solver_rows = []
    for name in ("Radau_ultra", "Radau_hp", "BDF_hp", "DOP853_hp", "LSODA_hp"):
        t_val = float(no22["solvers"][name]["T_frag_GeV"])
        solver_rows.append({
            "label": name.replace("_", " "),
            "T_frag_GeV": t_val,
            "rel_diff_vs_radau_ultra": abs(t_val - ref_t) / ref_t,
        })
    solver_rows.append({
        "label": "PR #103 Spark",
        "T_frag_GeV": float(no22["pr103_archived_no2to2_T_frag_GeV"]),
        "rel_diff_vs_radau_ultra": float(no22["rel_diff_radau_ultra_vs_pr103"]),
    })
    solver_rows.append({
        "label": "R5 BDF archive",
        "T_frag_GeV": float(no22["r5_archived_no2to2_T_frag_GeV"]),
        "rel_diff_vs_radau_ultra": float(no22["rel_diff_radau_ultra_vs_r5"]),
    })

    sp = probe_b["species11"]
    cal = sp["calibration_scaling"]
    mp = 2.43536e18
    pr103_card = parse((HERE.parents[1] / GATE["target_lane"] / "results/toe_parameter_card.json").read_bytes())

    rge = probe_b["rge18"]
    amd = probe_b["amd98"]
    area = probe_b["area_kA"]
    tol = GATE["numerical_tolerances"]

    parity_rows = [
        {"metric": "18-pt RGE M_U", "measured_rel": max(rge["max_rel_diff_vs_pr103"]["M_U"], 1e-16), "tolerance": tol["rge_rel"]},
        {"metric": "18-pt RGE min_lambda_H", "measured_rel": max(rge["max_rel_diff_vs_pr103"]["min_lambda_H"], 1e-16), "tolerance": tol["rge_rel"]},
        {"metric": "98 AMD-01 margins", "measured_rel": max(amd["max_margin_rel_diff_vs_pr103"], 1e-16), "tolerance": tol["amd_margin_rel"]},
        {"metric": "15 area k(A) defects", "measured_rel": max(max(area["max_rel_diff_vs_pr103"].values()), 1e-16), "tolerance": tol["area_defect_rel"]},
        {"metric": "11 species roots", "measured_rel": max(sp["max_rel_diff_large_alpha_vs_pr103"], sp["max_rel_diff_small_alpha_vs_pr103"], 1e-16), "tolerance": tol["species_large_alpha_rel"]},
        {"metric": "no_2to2 vs PR #103", "measured_rel": max(no22["rel_diff_radau_ultra_vs_pr103"], 1e-16), "tolerance": tol["no2to2_archive_rel"]},
    ]

    return {
        "01_tamper_and_level4": {
            "pr103_tamper_breakdown": tamper_breakdown,
            "level4_matrix": level4_rows,
        },
        "02_no2to2_and_species": {
            "no2to2_solvers": solver_rows,
            "solver_tol": tol["no2to2_solver_agreement_rel"],
            "archive_tol": tol["no2to2_archive_rel"],
            "species_rows": [
                {"alpha": r["alpha"], "mass_over_MP": r["mass_over_MP"]} for r in sp["rows"]
            ],
            "W48_W411_over_MP": pr103_card["calibration"]["W48_W411_GeV"] / mp,
            "Cinf_W411_over_MP": pr103_card["calibration"]["Cinf_W411_GeV"] / mp,
            "A_min_W48_411": cal["A_min_W48_411"],
        },
        "03_spark_parity_and_area": {
            "parity_rows": parity_rows,
            "area_rows": [
                {
                    "A": r["A"],
                    "comm_defect": r["comm_defect"],
                    "adapted_intertwiner_defect": r["adapted_intertwiner_defect"],
                    "leakage": r["leakage"],
                }
                for r in area["rows"]
            ],
            "regge_pr103": probe_a["pr102_pr103_consistency"]["regge_source_distinction"]["pr103_value"],
            "regge_pr102": probe_a["pr102_pr103_consistency"]["regge_source_distinction"]["pr102_value"],
            "repair_closure_count": sum(
                1 for r in probe_d["counterfactuals"]["repair_sets"].values()
                if r["verdict"] == GATE["target_closure_verdict"]
            ),
            "gigalean_verified": probe_c["gigalean"]["total_records"],
        },
    }


def _draw_01(d: dict):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.35), layout="constrained")
    _panel(ax1, "a")
    _panel(ax2, "b")

    rows = d["pr103_tamper_breakdown"]
    labels = [r["family"] for r in rows]
    phys = np.array([r["physical_or_structural"] for r in rows])
    pinned = np.array([r["pinned_digest_only"] for r in rows])
    y = np.arange(len(labels))
    ax1.barh(y, phys, color=BLUE, height=0.55, label="Physical / structural check")
    ax1.barh(y, pinned, left=phys, color=ORANGE, height=0.55, label="Pinned SHA-256 digest only")
    for idx, (p, q) in enumerate(zip(phys, pinned)):
        ax1.text(p + q + 0.4, idx, f"{p + q}", va="center", ha="left", fontsize=8)
    ax1.set_yticks(y, labels)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 21)
    ax1.set_xticks([0, 5, 10, 15, 20])
    ax1.set_xlabel("Rejected PR #103 tamper vectors (count)")
    ax1.legend(loc="lower right", fontsize=7.5)

    l4 = d["level4_matrix"]
    codes = [r["code"] for r in l4]
    # 0 = survived (alert), 1 = rejected (closed)
    grid = np.array([
        [0 if r["survived_verdict_py"] else 1, 1 if r["rejected_secondary"] else 0]
        for r in l4
    ], dtype=float)
    ax2.grid(False)
    for r_i in range(len(codes)):
        for c_i in range(2):
            closed = grid[r_i, c_i] == 1.0
            color = GREEN if closed else LIGHT_RED
            ax2.add_patch(plt.Rectangle((c_i - 0.44, r_i - 0.40), 0.88, 0.80, facecolor=color, alpha=0.85, edgecolor="white", lw=0.8))
            ax2.text(
                c_i, r_i, "CLOSED" if closed else "SURVIVED",
                ha="center", va="center", color="white", fontsize=7.0, weight="bold",
            )
    ax2.set_xlim(-0.5, 1.5)
    ax2.set_ylim(-0.5, len(codes) - 0.5)
    ax2.invert_yaxis()
    ax2.set_xticks([0, 1], ["PR #103 verdict.py", "Secondary checker"])
    ax2.set_yticks(range(len(codes)), codes)
    ax2.set_xlabel("Level-4 adversarial disposition (G01-G10)")
    return fig


def _draw_02(d: dict):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.35), layout="constrained")
    _panel(ax1, "a")
    _panel(ax2, "b")

    srows = [r for r in d["no2to2_solvers"] if r["label"] != "Radau ultra"]
    labels = [r["label"] for r in srows]
    vals = [max(r["rel_diff_vs_radau_ultra"], 1e-16) for r in srows]
    colors = [BLUE if i < 4 else GREEN for i in range(len(srows))]
    y = np.arange(len(labels))
    ax1.barh(y, vals, color=colors, height=0.55)
    for idx, r in enumerate(srows):
        if r["rel_diff_vs_radau_ultra"] == 0.0:
            ax1.scatter([1.5e-16], [idx], color=BLUE, s=26, zorder=5)
            ax1.text(3.0e-16, idx, "0.0 (exact match)", va="center", ha="left", fontsize=7.2, color=BLUE)
    ax1.axvline(d["solver_tol"], color=ORANGE, ls="--", lw=1.1, label="5-solver tol (1e-8)")
    ax1.axvline(d["archive_tol"], color=GREY, ls=":", lw=1.1, label="Archive tol (1e-6)")
    ax1.set_xscale("log")
    ax1.set_xlim(1e-16, 1e-5)
    ax1.xaxis.set_major_formatter(FuncFormatter(_log_tick))
    ax1.set_yticks(y, labels)
    ax1.invert_yaxis()
    ax1.set_xlabel("Relative deviation from Radau ultra T_frag")
    ax1.legend(loc="upper right", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.95, edgecolor="none")

    xs = [r["alpha"] for r in d["species_rows"]]
    ys = [r["mass_over_MP"] for r in d["species_rows"]]
    ax2.loglog(xs, ys, "-o", color=BLUE, ms=3.5, lw=1.4, label="W292 horizon root (Spark)")
    ax2.axhline(d["W48_W411_over_MP"], color=GREEN, ls="--", lw=1.1, label="W411 W48 scale")
    ax2.axhline(d["Cinf_W411_over_MP"], color=ORANGE, ls=":", lw=1.1, label="W411 smooth scale")
    ax2.scatter([1000.5], [ys[-1]], color=ORANGE, s=36, zorder=5)
    ax2.annotate(
        "0.004308 M_P",
        xy=(1000.5, ys[-1]),
        xytext=(160.0, ys[-1] * 0.62),
        arrowprops={"arrowstyle": "->", "color": GREY, "lw": 0.8},
        fontsize=7.5,
    )
    ax2.xaxis.set_major_formatter(FuncFormatter(_log_tick))
    ax2.yaxis.set_major_formatter(FuncFormatter(_log_tick))
    ax2.set_ylim(2e-3, 0.45)
    ax2.set_xlabel("Horizon alpha (dimensionless)")
    ax2.set_ylabel("Mass scale (reduced Planck units)")
    ax2.legend(loc="upper right", fontsize=7.0)
    return fig


def _draw_03(d: dict):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.35), layout="constrained")
    _panel(ax1, "a")
    _panel(ax2, "b")

    prows = d["parity_rows"]
    labels = [r["metric"] for r in prows]
    meas = [r["measured_rel"] for r in prows]
    tols = [r["tolerance"] for r in prows]
    y = np.arange(len(labels))
    ax1.scatter(meas, y, color=BLUE, s=34, zorder=4, label="Independent Spark max rel diff")
    ax1.scatter(tols, y, color=ORANGE, marker="|", s=110, linewidths=1.8, zorder=4, label="Frozen audit tolerance")
    for idx, (m, t) in enumerate(zip(meas, tols)):
        ax1.hlines(idx, m, t, color=GREY, alpha=0.55, lw=1.2)
    ax1.set_xscale("log")
    ax1.set_xlim(1e-17, 1e-4)
    ax1.xaxis.set_major_formatter(FuncFormatter(_log_tick))
    ax1.set_yticks(y, labels)
    ax1.set_ylim(-0.6, len(labels) - 0.35)
    ax1.invert_yaxis()
    ax1.set_xlabel("Relative discrepancy vs PR #103 (floor 1e-16)")
    ax1.legend(loc="upper left", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.95, edgecolor="none")

    arows = d["area_rows"]
    areas = [r["A"] for r in arows]
    ax2.loglog(areas, [r["comm_defect"] for r in arows], "-o", ms=3.0, color=BLUE, label="Commutator O(A^-2)")
    ax2.loglog(areas, [r["adapted_intertwiner_defect"] for r in arows], "-s", ms=2.6, color=GREEN, label="Adapted intertwiner O(A^-2)")
    ax2.loglog(areas, [r["leakage"] for r in arows], "--^", ms=2.8, color=ORANGE, label="Boost leakage O(A^-1)")
    ax2.xaxis.set_major_formatter(FuncFormatter(_log_tick))
    ax2.yaxis.set_major_formatter(FuncFormatter(_log_tick))
    ax2.set_xlabel("Horizon area A (Planck areas)")
    ax2.set_ylabel("60-digit operator norm")
    ax2.legend(loc="lower left", fontsize=7.0)
    return fig


DRAWERS = {
    "01_tamper_and_level4": _draw_01,
    "02_no2to2_and_species": _draw_02,
    "03_spark_parity_and_area": _draw_03,
}


def verify_outputs(fig_data: dict) -> None:
    forbidden = [bytes(codes) for codes in GATE["forbidden_byte_sequences"]]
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
        # Also verify PDF extracted text contains zero banned tokens
        pdf_text = subprocess.check_output(["pdftotext", str(pdf), "-"]).lower()
        require(not any(tok in pdf_text for tok in forbidden), f"banned token in {name}.pdf text")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()

    probe_a = parse((RESULTS / "probe_a.json").read_bytes())
    probe_b = parse((RESULTS / "probe_b.json").read_bytes())
    probe_c = parse((RESULTS / "probe_c.json").read_bytes())
    probe_d = parse((RESULTS / "probe_d.json").read_bytes())

    fig_data = build_figure_data(probe_a, probe_b, probe_c, probe_d)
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

    verify_outputs(fig_data)
    print(f"Verified {len(DRAWERS)} Arial-only PDF + 300-dpi PNG figures and figure_data.json.")


if __name__ == "__main__":
    main()
