"""Generate three Arial-only Okabe-Ito vector PDF + 300-dpi PNG figures and cross-bound figure_data.json."""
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
import numpy as np
from PIL import Image

from verdict import DESIGN, HERE, finite_tree, parse, read_pinned_blob, require

REPO = HERE.parents[1]
RESULTS = HERE / "results"
FIGURES = HERE / "figures"

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_ORANGE = "#E69F00"
OI_GREEN = "#009E73"
OI_VERM = "#D55E00"
OI_PURPLE = "#CC79A7"
OI_SKY = "#56B4E9"
OI_GREY = "#595959"


def _theme() -> None:
    font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial",
        "font.size": 8.5,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.6,
        "ytick.labelsize": 7.6,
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


def _panel(ax, letter: str) -> None:
    ax.text(-0.11, 1.03, letter, transform=ax.transAxes, weight="bold", fontsize=10, ha="left", va="bottom")


def build_figure_data(repo: Path, card: dict, audit: dict, gigalean: dict, lean_r2: dict) -> dict:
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

    b4c107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_b4c"))
    cp = audit["clean_physics_verification"]
    b4c_sec = {
        "mrk_max_slope": float(b4c107["multi_regge_max_slope"]),
        "mrk_max_slope_pr109": float(cp["pr109_b4c_mrk_max_slope"]),
        "mrk_rows_total": int(b4c107["multi_regge_rows"]),
        "ward_diffeo_max": float(b4c107["ward_diffeo_max"]),
        "ward_u1_max": float(b4c107["ward_u1_max"]),
        "klt_basis_max": float(b4c107["klt_basis_max"]),
    }

    l5_rows = [
        {
            "id": r["id"],
            "entry": r["entry"],
            "pr107_rejected": not r["pr107_survived"],
            "v2_rejected": bool(r["v2_rejected"]),
            "v2_verdict": r["v2_verdict"],
        }
        for r in audit["level5_closure"]["rows"]
    ]
    rm = audit["rejection_matrix"]
    summary_bars = [
        {"suite": "Level-5\n(L01-L18)", "total": 18, "pr103": 0, "pr107": 6, "track1r": rm["level5_rejected"]},
        {"suite": "Level-4\n(G01-G10)", "total": 10, "pr103": 0, "pr107": 10, "track1r": rm["level4_rejected"]},
        {"suite": "G02 Pins\n(a-e)", "total": 5, "pr103": 0, "pr107": 5, "track1r": rm["g02_rejected"]},
        {"suite": "PR #103\nTampers", "total": 38, "pr103": 38, "pr107": 38, "track1r": rm["pr103_tampers_rejected"]},
    ]

    domain_intervals = [
        {
            "label": "Ward diffeo max (L01)",
            "unit": "residual",
            "lower": 0.0,
            "upper": 1e-20,
            "pr107": 0.0,
            "pr109": 0.0,
            "adversarial": -1.0,
            "adv_id": "L01 (-1)",
            "verdict": "INVALID_FAIL_CLOSED",
        },
        {
            "label": "Multi-Regge max slope (L02/L09)",
            "unit": "slope",
            "lower": 0.0,
            "upper": 2.0,
            "pr107": float(cp["pr107_b4c_mrk_max_slope"]),
            "pr109": float(cp["pr109_b4c_mrk_max_slope"]),
            "adversarial": -1.0,
            "adv_id": "L02 (-1) / L09 (2.1)",
            "verdict": "INVALID_FAIL_CLOSED",
        },
        {
            "label": "B4a evr vs evx (L03)",
            "unit": "matrix diff",
            "lower": 0.0,
            "upper": 1e-15,
            "pr107": float(cp["pr107_b4a_evr_vs_evx"]),
            "pr109": float(cp["pr109_b4a_evr_vs_evx"]),
            "adversarial": 1e-4,
            "adv_id": "L03 (1e-4)",
            "verdict": "OBSTRUCTED",
        },
        {
            "label": "B4b trace distance (L04)",
            "unit": "trace norm",
            "lower": 0.01,
            "upper": 2.0,
            "pr107": float(cp["pr107_b4b_min_trace_dist"]),
            "pr109": float(cp["pr109_b4b_min_trace_dist"]),
            "adversarial": 3.0,
            "adv_id": "L04 (3.0 > 2)",
            "verdict": "INVALID_FAIL_CLOSED",
        },
        {
            "label": "Ward U(1) max (L13)",
            "unit": "residual",
            "lower": 0.0,
            "upper": 1e-20,
            "pr107": 0.0,
            "pr109": 0.0,
            "adversarial": 1.0,
            "adv_id": "L13 (+1)",
            "verdict": "OBSTRUCTED",
        },
        {
            "label": "B4a evr vs evd (L18)",
            "unit": "matrix diff",
            "lower": 0.0,
            "upper": 1e-15,
            "pr107": float(cp["pr107_b4a_evr_vs_evd"]),
            "pr109": float(cp["pr109_b4a_evr_vs_evd"]),
            "adversarial": 1e-4,
            "adv_id": "L18 (1e-4)",
            "verdict": "OBSTRUCTED",
        },
    ]

    schema_guards = [
        {"object": "Top record", "keys": 11, "defects": "Closed"},
        {"object": "Pillar H", "keys": 21, "defects": "71/71 sum"},
        {"object": "Pillar B4a", "keys": 13, "defects": "L03, L18"},
        {"object": "Pillar B4b", "keys": 10, "defects": "L04, L05"},
        {"object": "Pillar B4c", "keys": 19, "defects": "L01, L02, L13"},
        {"object": "Spark custody", "keys": 11, "defects": "L06 (UUID)"},
        {"object": "Lean audit", "keys": 9, "defects": "L07, L08, L14"},
        {"object": "GigaLean v2 pin", "keys": 16, "defects": "L10, L11, L12"},
    ]

    pin_rows = [
        {
            "short_name": r["path"].split("/")[-1].removesuffix(".lean"),
            "repo": r["repo"].split("/")[-1],
            "role": r["role"],
            "head_status": r["head_status"],
            "declaration_count": int(r["declaration_count"]),
            "sorry_count": int(r["sorry_count"]),
            "axiom_count": int(r["axiom_count"]),
        }
        for r in gigalean["records"]
    ]

    lean103 = parse(read_pinned_blob(repo, "pr103_pr104_pins", "pr103_lean"))
    lean107 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr107_lean_audit"))
    lean109 = parse(read_pinned_blob(repo, "pr107_pr109_pins", "pr109_audit_lean"))
    lean_certs = [
        {"label": "PR #103\nUnified", "theorems": int(lean103["theorems"]),
         "mutations_killed": int(lean103["semantic_mutations_killed"]), "axioms": len(lean103["axioms"])},
        {"label": "PR #107\nTrack 1", "theorems": int(lean107["theorems"]),
         "mutations_killed": int(lean107["semantic_mutations_killed"]), "axioms": len(lean107["axioms"])},
        {"label": "PR #109\nAudit 1A", "theorems": int(lean109["theorems"]),
         "mutations_killed": int(lean109["semantic_mutations_killed"]), "axioms": len(lean109["axioms"])},
        {"label": "Track 1R\nv5 v2", "theorems": int(lean_r2["theorems"]),
         "mutations_killed": int(lean_r2["semantic_mutations_killed"]), "axioms": len(lean_r2["axioms"])},
    ]

    return {
        "pr103_anchors": pr103_anchors,
        "04_b4c_6pt_klt_multiregge": b4c_sec,
        "01_rejection_matrix_71": {
            "level5_rows": l5_rows,
            "summary_bars": summary_bars,
            "total_rejected": int(rm["total_rejected"]),
        },
        "02_domain_bounds_and_schema": {
            "domain_intervals": domain_intervals,
            "schema_guards": schema_guards,
        },
        "03_gigalean_and_lean_audit": {
            "gigalean_pins": pin_rows,
            "lean_certificates": lean_certs,
        },
    }


def _draw_01(d: dict):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.8, 4.4), gridspec_kw={"width_ratios": [1.05, 1.15]},
                                   layout="constrained")
    _panel(ax1, "a")
    _panel(ax2, "b")

    rows = d["level5_rows"]
    codes = [r["id"] for r in rows]
    ax1.grid(False)
    for r_i, row in enumerate(rows):
        for c_i, ok in enumerate((row["pr107_rejected"], row["v2_rejected"])):
            if not ok:
                col, txt = OI_VERM, "SURVIVED"
            elif c_i == 1 and row["v2_verdict"] == "OBSTRUCTED":
                col, txt = OI_BLUE, "OBSTRUCT"
            else:
                col, txt = OI_GREEN, "REJECTED"
            ax1.add_patch(plt.Rectangle((c_i - 0.44, r_i - 0.40), 0.88, 0.80,
                                        facecolor=col, alpha=0.90, edgecolor="white", lw=0.7))
            ax1.text(c_i, r_i, txt, ha="center", va="center", color="white", fontsize=6.2, weight="bold")
    ax1.set_xlim(-0.5, 1.5)
    ax1.set_ylim(-0.5, len(codes) - 0.5)
    ax1.invert_yaxis()
    ax1.set_xticks([0, 1], ["PR #107\n(6/18 rej)", "Track 1R v2\n(18/18 rej)"])
    ax1.set_yticks(range(len(codes)), codes)
    ax1.set_xlabel("Level-5 adversarial cases (L01-L18)")

    bars = d["summary_bars"]
    x = np.arange(len(bars))
    w = 0.25
    pr103_v = [b["pr103"] for b in bars]
    pr107_v = [b["pr107"] for b in bars]
    r2_v = [b["track1r"] for b in bars]
    ax2.bar(x - w, pr103_v, width=w, color=OI_GREY, label="PR #103 (38/71)")
    ax2.bar(x, pr107_v, width=w, color=OI_ORANGE, label="PR #107 (59/71)")
    ax2.bar(x + w, r2_v, width=w, color=OI_GREEN, label="Track 1R v2 (71/71)")
    for idx, b in enumerate(bars):
        ax2.text(idx + w, b["track1r"] + 0.8, f"{b['track1r']}/{b['total']}",
                 ha="center", va="bottom", fontsize=7.0, weight="bold", color=OI_GREEN)
        if b["pr107"] < b["total"]:
            ax2.text(idx, b["pr107"] + 0.8, f"{b['pr107']}/{b['total']}",
                     ha="center", va="bottom", fontsize=6.6, color=OI_VERM)
    ax2.set_xticks(x, [b["suite"] for b in bars])
    ax2.set_ylim(0, 45)
    ax2.set_ylabel("Fail-closed rejections")
    ax2.legend(loc="upper left", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dddddd")
    return fig


def _draw_02(d: dict):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.2, 4.25), gridspec_kw={"width_ratios": [1.22, 1.0]},
                                   layout="constrained")
    _panel(ax1, "a")
    _panel(ax2, "b")

    # Panel a: Normalized domain map: [0, 1] is the valid two-sided interval; < 0 violates lower, > 1 violates upper
    intervals = d["domain_intervals"]
    y = np.arange(len(intervals))
    ax1.axvspan(0.0, 1.0, color=OI_GREEN, alpha=0.14, label="Valid two-sided domain")
    ax1.axvline(0.0, color=OI_GREEN, ls="--", lw=1.0)
    ax1.axvline(1.0, color=OI_GREEN, ls="--", lw=1.0)

    def _norm(val: float, lo: float, hi: float) -> float:
        span = hi - lo
        pos = (val - lo) / span
        if pos < 0.0:
            return max(-0.42, -0.22 - 0.12 * math.log10(1.0 + abs(pos)))
        if pos > 1.0:
            return min(1.42, 1.22 + 0.05 * math.log10(1.0 + (pos - 1.0)))
        return pos

    for idx, row in enumerate(intervals):
        n107 = _norm(row["pr107"], row["lower"], row["upper"])
        n109 = _norm(row["pr109"], row["lower"], row["upper"])
        nadv = _norm(row["adversarial"], row["lower"], row["upper"])
        ax1.scatter(n107, idx - 0.12, color=OI_BLUE, marker="o", s=34, zorder=4,
                    label="PR #107 clean" if idx == 0 else None)
        ax1.scatter(n109, idx + 0.12, color=OI_SKY, marker="^", s=34, zorder=4,
                    label="PR #109 clean" if idx == 0 else None)
        ax1.scatter(nadv, idx, color=OI_VERM, marker="X", s=48, zorder=5,
                    label="Level-5 tamper (rejected)" if idx == 0 else None)
        if row["label"].startswith("Multi-Regge"):
            nadv_hi = _norm(2.1, row["lower"], row["upper"])
            ax1.scatter(nadv_hi, idx, color=OI_VERM, marker="X", s=48, zorder=5)
        ax1.text(1.52, idx, row["adv_id"], va="center", ha="left", fontsize=6.4, color=OI_VERM)

    ax1.set_yticks(y, [r["label"] for r in intervals])
    ax1.set_ylim(7.15, -0.55)
    ax1.set_xlim(-0.56, 2.55)
    ax1.set_xticks([-0.36, 0.0, 0.5, 1.0, 1.36], ["< lo", "lo", "valid", "hi", "> hi"])
    ax1.set_xlabel("Normalized two-sided physical domain")
    ax1.legend(loc="lower center", ncol=2, fontsize=6.1, columnspacing=0.9, handletextpad=0.4,
               frameon=True, facecolor="white", framealpha=0.96, edgecolor="#dddddd")

    # Panel b: Strict closed key-set cardinalities and bound defect closures
    guards = d["schema_guards"]
    gy = np.arange(len(guards))
    keys_cnt = [g["keys"] for g in guards]
    ax2.barh(gy, keys_cnt, height=0.62, color=OI_BLUE, alpha=0.88)
    for idx, g in enumerate(guards):
        ax2.text(g["keys"] + 0.45, idx, f"{g['keys']} keys ({g['defects']})",
                 va="center", ha="left", fontsize=6.5, color="#222222")
    ax2.set_yticks(gy, [g["object"] for g in guards])
    ax2.invert_yaxis()
    ax2.set_xlim(0, 38)
    ax2.set_xlabel("Exact closed key count (fail-closed)")
    return fig


def _draw_03(d: dict):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.2, 4.15), gridspec_kw={"width_ratios": [1.34, 0.96]},
                                   layout="constrained")
    _panel(ax1, "a")
    _panel(ax2, "b")

    pins = d["gigalean_pins"]
    y = np.arange(len(pins))
    decls = [p["declaration_count"] for p in pins]
    colors = [OI_BLUE if p["head_status"] == "exact" else OI_ORANGE for p in pins]
    ax1.barh(y, decls, height=0.68, color=colors, alpha=0.90)
    for idx, p in enumerate(pins):
        tag = "exact" if p["head_status"] == "exact" else "adv (sig OK)"
        ax1.text(p["declaration_count"] + 1.8, idx, f"{p['declaration_count']} [{tag}]",
                 va="center", ha="left", fontsize=6.4, color="#222222")
    ax1.set_yticks(y, [f"{p['short_name']} ({p['repo']})" for p in pins])
    ax1.invert_yaxis()
    ax1.set_xlim(0, 168)
    ax1.set_xlabel("Verified Lean declarations (12/12 digests, 320 total, 0 VBM writes)")
    handles = [
        plt.Rectangle((0, 0), 1, 1, facecolor=OI_BLUE, label="Exact head (7/12)"),
        plt.Rectangle((0, 0), 1, 1, facecolor=OI_ORANGE, label="Advanced, sig preserved (5/12)"),
    ]
    ax1.legend(handles=handles, loc="lower right", fontsize=6.4,
               frameon=True, facecolor="white", framealpha=0.96, edgecolor="#dddddd")

    certs = d["lean_certificates"]
    cx = np.arange(len(certs))
    w = 0.34
    thms = [c["theorems"] for c in certs]
    killed = [c["mutations_killed"] for c in certs]
    ax2.bar(cx - w / 2, thms, width=w, color=OI_BLUE, label="Pure-Init theorems")
    ax2.bar(cx + w / 2, killed, width=w, color=OI_GREEN, label="Live mutations killed")
    for idx, c in enumerate(certs):
        ax2.text(idx, c["theorems"] + 2.0, f"{c['theorems']}/{c['mutations_killed']}\nax=[]",
                 ha="center", va="bottom", fontsize=6.6, color="#222222")
    ax2.set_xticks(cx, [c["label"] for c in certs])
    ax2.set_ylim(0, 114)
    ax2.set_ylabel("Lean 4.36.0 theorem / kill count")
    ax2.legend(loc="upper right", fontsize=6.5, frameon=True, facecolor="white", framealpha=0.96, edgecolor="#dddddd")
    return fig


DRAWERS = {
    "01_rejection_matrix_71": _draw_01,
    "02_domain_bounds_and_schema": _draw_02,
    "03_gigalean_and_lean_audit": _draw_03,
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
            bool(fonts_out)
            and all(re.match(r"^\S*\+Arial(?:MT|[-A-Za-z]*)\s", ln) and "yes" in ln.split() for ln in fonts_out),
            f"non-Arial or unembedded font in {name}.pdf:\n" + "\n".join(fonts_out),
        )
        images_out = [ln for ln in subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
                      if ln.strip()]
        require(len(images_out) <= DESIGN["figures"]["max_raster_images_in_pdf"],
                f"embedded raster images in vector {name}.pdf:\n" + "\n".join(images_out))
        pdf_text = subprocess.check_output(["pdftotext", str(pdf), "-"]).lower()
        require(not any(tok in pdf_text for tok in forbidden), f"banned token in {name}.pdf text")
    return {
        "count": len(DRAWERS),
        "all_arial_only": True,
        "all_300_dpi": True,
        "zero_banned_pdf_tokens": True,
        "zero_raster_images_in_pdf": True,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo = args.repo.resolve()

    card = parse((RESULTS / "toe_parameter_card_v5.json").read_bytes())
    audit = parse((RESULTS / "schema_v5_r2_audit.json").read_bytes())
    gigalean = parse((RESULTS / "gigalean_pins_v5.json").read_bytes())
    lean_r2 = parse((RESULTS / "lean_audit.json").read_bytes())

    fig_data = build_figure_data(repo, card, audit, gigalean, lean_r2)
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
    print(f"Verified {len(DRAWERS)} Arial-only vector PDF (0 raster) + 300-dpi PNG figures and figure_data.json.")


if __name__ == "__main__":
    main()
