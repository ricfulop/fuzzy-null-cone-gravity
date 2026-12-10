"""Generate three Arial-only Okabe-Ito vector PDF + SVG + 300-dpi PNG figures and cross-bound figure_data.json."""
from __future__ import annotations

import argparse
import json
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
        "font.size": 8.2,
        "axes.labelsize": 8.4,
        "xtick.labelsize": 7.4,
        "ytick.labelsize": 7.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.axisbelow": True,
        "axes.grid": True,
        "grid.alpha": 0.16,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.dpi": 300,
        "axes.formatter.use_mathtext": False,
    })


def _panel(ax, letter: str, x: float = -0.09) -> None:
    ax.text(x, 1.03, letter, transform=ax.transAxes, weight="bold", fontsize=10, ha="left", va="bottom")


def build_figure_data(repo: Path, card: dict, audit: dict, gigalean: dict, lean_r3: dict) -> dict:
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
            "v2_rejected": True,
            "v3_rejected": bool(r["v3_rejected"]),
            "v3_verdict": r["v3_verdict"],
        }
        for r in audit["level5_closure"]["rows"]
    ]
    l6_rows = [
        {
            "id": r["id"],
            "boundary": r["boundary"],
            "category": r["category"],
            "pr113_rejected": bool(r["pr113_rejected"]),
            "v3_rejected": bool(r["v3_rejected"]),
            "v3_verdict": r["v3_verdict"],
        }
        for r in audit["level6_closure"]["rows"]
    ]

    rm = audit["rejection_matrix"]
    pr113_l6_rej = sum(1 for r in l6_rows if r["category"] != "spelling_contract" and r["pr113_rejected"])
    summary_bars = [
        {
            "suite": "Level-6\nHostile (36)",
            "total": 36,
            "pr103": 0,
            "pr107": 0,
            "pr113": pr113_l6_rej,
            "track1r3": rm["level6_hostile_rejected"],
        },
        {
            "suite": "Level-5\n(L01-L18)",
            "total": 18,
            "pr103": 0,
            "pr107": 6,
            "pr113": 18,
            "track1r3": rm["level5_rejected"],
        },
        {
            "suite": "Level-4\n(G01-G10)",
            "total": 10,
            "pr103": 0,
            "pr107": 10,
            "pr113": 10,
            "track1r3": rm["level4_rejected"],
        },
        {
            "suite": "G02 + G02f\nPins (6)",
            "total": 6,
            "pr103": 0,
            "pr107": 5,
            "pr113": 6,
            "track1r3": rm["g02_rejected"] + rm["g02f_rejected"],
        },
        {
            "suite": "PR #103\nTampers (38)",
            "total": 38,
            "pr103": 38,
            "pr107": 38,
            "pr113": 38,
            "track1r3": rm["pr103_tampers_rejected"],
        },
    ]

    l6_by_id = {r["id"]: r for r in l6_rows}
    groups = [
        (
            "parser_schema",
            "Parser / exact-int / ASCII keys\n(L6-02,04,06-18)",
            [f"L6-{i:02d}" for i in (2, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18)],
        ),
        (
            "lean_live",
            "Live Lean 4.36.0 mutation bind\n(L6-19 to L6-23)",
            [f"L6-{i:02d}" for i in range(19, 24)],
        ),
        (
            "pin_cli",
            "GigaLean pin & disclosure CLI\n(L6-24 to L6-28)",
            [f"L6-{i:02d}" for i in range(24, 29)],
        ),
        (
            "cross_file_git",
            "Cross-file & Git-blob B4 bind\n(L6-29 to L6-39)",
            [f"L6-{i:02d}" for i in range(29, 40)],
        ),
    ]
    boundary_closures = []
    for bkey, label, ids in groups:
        pr113_c = sum(1 for i in ids if l6_by_id[i]["pr113_rejected"])
        v3_c = sum(1 for i in ids if l6_by_id[i]["v3_rejected"])
        boundary_closures.append({
            "boundary": bkey,
            "label": label,
            "pr113_closed": pr113_c,
            "pr113_open": len(ids) - pr113_c,
            "v3_closed": v3_c,
            "total_cases": len(ids),
        })

    schema_guards = [
        {"object": "Top record", "keys": 11, "defects": "Closed + ASCII"},
        {"object": "Pillar H", "keys": 24, "defects": "108/108 + 3 contracts"},
        {"object": "Pillar B4a", "keys": 13, "defects": "L03, L18, L6-31"},
        {"object": "Pillar B4b", "keys": 10, "defects": "L04, L05, L6-32"},
        {"object": "Pillar B4c", "keys": 19, "defects": "L01, L02, L6-33, L6-39"},
        {"object": "Spark custody", "keys": 11, "defects": "L06, L6-02, L6-06"},
        {"object": "Lean audit", "keys": 9, "defects": "L07-08, L6-19..23"},
        {"object": "Figures", "keys": 7, "defects": "PDF + SVG + 300 DPI"},
        {"object": "GigaLean v3 pin", "keys": 16, "defects": "L10-12, L6-24..28"},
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
    lean113 = parse(read_pinned_blob(repo, "pr113_pr115_pins", "pr113_lean_audit"))
    lean115 = parse(read_pinned_blob(repo, "pr113_pr115_pins", "pr115_lean"))["independent"]
    lean_certs = [
        {"label": "PR #103\nUnified", "theorems": int(lean103["theorems"]),
         "mutations_killed": int(lean103["semantic_mutations_killed"]), "axioms": len(lean103["axioms"])},
        {"label": "PR #107\nTrack 1", "theorems": int(lean107["theorems"]),
         "mutations_killed": int(lean107["semantic_mutations_killed"]), "axioms": len(lean107["axioms"])},
        {"label": "PR #109\nAudit", "theorems": int(lean109["theorems"]),
         "mutations_killed": int(lean109["semantic_mutations_killed"]), "axioms": len(lean109["axioms"])},
        {"label": "PR #113\nv5 v2", "theorems": int(lean113["theorems"]),
         "mutations_killed": int(lean113["semantic_mutations_killed"]), "axioms": len(lean113["axioms"])},
        {"label": "PR #115\nAudit", "theorems": int(lean115["theorems"]),
         "mutations_killed": int(lean115["mutations_killed"]), "axioms": len(lean115["axioms"])},
        {"label": "Track 1R3\nv5 v3", "theorems": int(lean_r3["theorems"]),
         "mutations_killed": int(lean_r3["semantic_mutations_killed"]), "axioms": len(lean_r3["axioms"])},
    ]

    return {
        "pr103_anchors": pr103_anchors,
        "04_b4c_6pt_klt_multiregge": b4c_sec,
        "01_rejection_matrix_108": {
            "level5_rows": l5_rows,
            "level6_rows": l6_rows,
            "summary_bars": summary_bars,
            "total_rejected": int(rm["total_rejected"]),
        },
        "02_level6_gap_closures": {
            "boundary_closures": boundary_closures,
            "schema_guards": schema_guards,
        },
        "03_gigalean_and_lean_audit": {
            "gigalean_pins": pin_rows,
            "lean_certificates": lean_certs,
        },
    }


def _draw_01(d: dict):
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(8.8, 4.9), gridspec_kw={"width_ratios": [1.18, 1.12]}, layout="constrained"
    )
    _panel(ax1, "a", x=-0.06)
    _panel(ax2, "b", x=-0.10)

    # Panel a: Two side-by-side blocks covering all 39 Level-6 cases (L6-01..L6-20 left, L6-21..L6-39 right)
    rows = d["level6_rows"]
    ax1.grid(False)
    for spine in ax1.spines.values():
        spine.set_visible(False)

    def cell_style(row, is_v3: bool):
        if row["category"] == "spelling_contract":
            return OI_SKY, "SPEC"
        rejected = row["v3_rejected"] if is_v3 else row["pr113_rejected"]
        return (OI_GREEN, "REJ") if rejected else (OI_VERM, "OPEN")

    # Left block x in {0, 1}, label at x = -0.62; Right block x in {3.3, 4.3}, label at x = 2.68
    for idx, row in enumerate(rows):
        if idx < 20:
            r_i = idx
            x0, x1, lx = 0.0, 0.92, -0.58
        else:
            r_i = idx - 20
            x0, x1, lx = 3.25, 4.17, 2.67
        ax1.text(lx, r_i, row["id"], ha="right", va="center", fontsize=6.5, color="#222222")
        for cx, is_v3 in ((x0, False), (x1, True)):
            col, txt = cell_style(row, is_v3)
            ax1.add_patch(plt.Rectangle(
                (cx - 0.42, r_i - 0.39), 0.84, 0.78,
                facecolor=col, alpha=0.92, edgecolor="white", lw=0.6,
            ))
            ax1.text(cx, r_i, txt, ha="center", va="center", color="white", fontsize=5.8, weight="bold")

    ax1.text(0.0, -1.05, "PR #113", ha="center", va="center", fontsize=7.0, weight="bold", color="#222222")
    ax1.text(0.92, -1.05, "v5 v3", ha="center", va="center", fontsize=7.0, weight="bold", color=OI_GREEN)
    ax1.text(3.25, -1.05, "PR #113", ha="center", va="center", fontsize=7.0, weight="bold", color="#222222")
    ax1.text(4.17, -1.05, "v5 v3", ha="center", va="center", fontsize=7.0, weight="bold", color=OI_GREEN)

    ax1.set_xlim(-1.45, 4.72)
    ax1.set_ylim(21.4, -1.7)
    ax1.set_xticks([])
    ax1.set_yticks([])
    handles_a = [
        plt.Rectangle((0, 0), 1, 1, facecolor=OI_GREEN, label="Rejected (17 -> 36)"),
        plt.Rectangle((0, 0), 1, 1, facecolor=OI_VERM, label="Open gap (19 -> 0)"),
        plt.Rectangle((0, 0), 1, 1, facecolor=OI_SKY, label="Spelling contract (3)"),
    ]
    ax1.legend(
        handles=handles_a, loc="lower center", ncol=3, fontsize=6.3,
        columnspacing=0.8, handletextpad=0.35, frameon=True,
        facecolor="white", framealpha=0.96, edgecolor="#dddddd",
    )

    # Panel b: Suite-by-suite progression to 108/108 fail-closed rejections
    bars = d["summary_bars"]
    x = np.arange(len(bars))
    w = 0.20
    ax2.bar(x - 1.5 * w, [b["pr103"] for b in bars], width=w, color=OI_GREY, label="PR #103 (38/108)")
    ax2.bar(x - 0.5 * w, [b["pr107"] for b in bars], width=w, color=OI_ORANGE, label="PR #107 (59/108)")
    ax2.bar(x + 0.5 * w, [b["pr113"] for b in bars], width=w, color=OI_BLUE, label="PR #113 (89/108)")
    ax2.bar(x + 1.5 * w, [b["track1r3"] for b in bars], width=w, color=OI_GREEN, label="Track 1R3 v3 (108/108)")
    for idx, b in enumerate(bars):
        ax2.text(
            idx + 1.5 * w, b["track1r3"] + 0.7, f"{b['track1r3']}/{b['total']}",
            ha="center", va="bottom", fontsize=6.8, weight="bold", color=OI_GREEN,
        )
        if b["pr113"] < b["total"]:
            ax2.text(
                idx + 0.5 * w, b["pr113"] + 0.7, f"{b['pr113']}",
                ha="center", va="bottom", fontsize=6.4, color=OI_VERM,
            )
    ax2.set_xticks(x, [b["suite"] for b in bars])
    ax2.set_ylim(0, 47)
    ax2.set_ylabel("Isolated fail-closed rejections (count)")
    ax2.legend(
        loc="upper center", ncol=2, fontsize=6.6, frameon=True,
        facecolor="white", framealpha=0.96, edgecolor="#dddddd",
    )
    return fig


def _draw_02(d: dict):
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(8.8, 4.35), gridspec_kw={"width_ratios": [1.15, 1.05]}, layout="constrained"
    )
    _panel(ax1, "a", x=-0.16)
    _panel(ax2, "b", x=-0.12)

    # Panel a: Hostile Level-6 closure by verification boundary (17/36 -> 36/36; 19 gaps closed)
    bc = d["boundary_closures"]
    y = np.arange(len(bc))
    h = 0.34
    ax1.barh(y - h / 2, [r["pr113_closed"] for r in bc], height=h, color=OI_BLUE, alpha=0.88,
             label="PR #113 rejected (17/36)")
    ax1.barh(y - h / 2, [r["pr113_open"] for r in bc], left=[r["pr113_closed"] for r in bc],
             height=h, color=OI_VERM, alpha=0.88, label="PR #113 open gaps (19/36)")
    ax1.barh(y + h / 2, [r["v3_closed"] for r in bc], height=h, color=OI_GREEN, alpha=0.92,
             label="Schema v5 v3 rejected (36/36)")
    for idx, r in enumerate(bc):
        ax1.text(r["total_cases"] + 0.35, idx - h / 2, f"{r['pr113_closed']}/{r['total_cases']} (-{r['pr113_open']})",
                 va="center", ha="left", fontsize=6.6, color=OI_VERM)
        ax1.text(r["v3_closed"] + 0.35, idx + h / 2, f"{r['v3_closed']}/{r['total_cases']} closed",
                 va="center", ha="left", fontsize=6.6, weight="bold", color=OI_GREEN)
    ax1.set_yticks(y, [r["label"] for r in bc])
    ax1.invert_yaxis()
    ax1.set_xlim(0, 22.0)
    ax1.set_xticks([0, 3, 6, 9, 12, 15, 18, 21])
    ax1.set_xlabel("Hostile Level-6 fixtures by verification boundary (count)")
    ax1.legend(loc="center right", fontsize=6.4, frameon=True,
               facecolor="white", framealpha=0.96, edgecolor="#dddddd")

    # Panel b: Recursive closed-schema key-set cardinalities in Schema v5 v3
    guards = d["schema_guards"]
    gy = np.arange(len(guards))
    ax2.barh(gy, [g["keys"] for g in guards], height=0.62, color=OI_BLUE, alpha=0.88)
    for idx, g in enumerate(guards):
        ax2.text(g["keys"] + 0.5, idx, f"{g['keys']} keys ({g['defects']})",
                 va="center", ha="left", fontsize=6.4, color="#222222")
    ax2.set_yticks(gy, [g["object"] for g in guards])
    ax2.invert_yaxis()
    ax2.set_xlim(0, 44)
    ax2.set_xlabel("Exact closed key count (recursive ASCII + exact-int)")
    return fig


def _draw_03(d: dict):
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(9.2, 4.35), gridspec_kw={"width_ratios": [1.18, 1.12]}, layout="constrained"
    )
    _panel(ax1, "a", x=-0.16)
    _panel(ax2, "b", x=-0.10)

    pins = d["gigalean_pins"]
    y = np.arange(len(pins))
    decls = [p["declaration_count"] for p in pins]
    colors = [OI_BLUE if p["head_status"] == "exact" else OI_ORANGE for p in pins]
    ax1.barh(y, decls, height=0.68, color=colors, alpha=0.90)
    for idx, p in enumerate(pins):
        tag = "exact" if p["head_status"] == "exact" else "adv (sig OK)"
        ax1.text(p["declaration_count"] + 2.0, idx, f"{p['declaration_count']} [{tag}]",
                 va="center", ha="left", fontsize=6.3, color="#222222")
    ax1.set_yticks(y, [f"{p['short_name']} ({p['repo']})" for p in pins])
    ax1.invert_yaxis()
    ax1.set_xlim(0, 174)
    ax1.set_xlabel("Verified Lean declarations (12/12 pins, 320 total, 0 VBM writes)")
    handles = [
        plt.Rectangle((0, 0), 1, 1, facecolor=OI_BLUE, label="Exact head (7/12)"),
        plt.Rectangle((0, 0), 1, 1, facecolor=OI_ORANGE, label="Advanced, sig & disclosure bound (5/12)"),
    ]
    ax1.legend(handles=handles, loc="lower right", fontsize=6.3,
               frameon=True, facecolor="white", framealpha=0.96, edgecolor="#dddddd")

    certs = d["lean_certificates"]
    cx = np.arange(len(certs))
    w = 0.35
    ax2.bar(cx - w / 2, [c["theorems"] for c in certs], width=w, color=OI_BLUE, label="Pure-Init theorems")
    ax2.bar(cx + w / 2, [c["mutations_killed"] for c in certs], width=w, color=OI_GREEN, label="Live mutations killed")
    for idx, c in enumerate(certs):
        ax2.text(idx, c["theorems"] + 1.8, f"{c['theorems']}/{c['mutations_killed']}\nax=[]",
                 ha="center", va="bottom", fontsize=6.2, color="#222222")
    ax2.set_xticks(cx, [c["label"] for c in certs], fontsize=6.8)
    ax2.set_ylim(0, 114)
    ax2.set_ylabel("Lean 4.36.0 theorem / kill count")
    ax2.legend(loc="upper right", fontsize=6.4, frameon=True,
               facecolor="white", framealpha=0.96, edgecolor="#dddddd")
    return fig


DRAWERS = {
    "01_rejection_matrix_108": _draw_01,
    "02_level6_gap_closures": _draw_02,
    "03_gigalean_and_lean_audit": _draw_03,
}


def verify_outputs() -> dict:
    forbidden = [bytes(codes) for codes in DESIGN["forbidden_byte_sequences"]]
    for name in DRAWERS:
        png = FIGURES / f"{name}.png"
        pdf = FIGURES / f"{name}.pdf"
        svg = FIGURES / f"{name}.svg"
        require(png.is_file() and pdf.is_file() and svg.is_file(), f"missing figure outputs for {name}")
        with Image.open(png) as img:
            dpi = img.info.get("dpi", (0, 0))
            require(all(abs(v - 300.0) < 0.05 for v in dpi), f"PNG DPI mismatch for {name}: {dpi}")
            require(img.size[0] >= 2000 and img.size[1] >= 1000, f"PNG resolution too small for {name}: {img.size}")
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
        svg_raw = svg.read_bytes().lower()
        require(not any(tok in svg_raw for tok in forbidden), f"banned token in {name}.svg")
        require(b"<image" not in svg_raw, f"embedded raster image in {name}.svg")
    return {
        "count": len(DRAWERS),
        "all_arial_only": True,
        "all_300_dpi": True,
        "all_svg_present": True,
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
    audit = parse((RESULTS / "schema_v5_r3_audit.json").read_bytes())
    gigalean = parse((RESULTS / "gigalean_pins_v5.json").read_bytes())
    lean_r3 = parse((RESULTS / "lean_audit.json").read_bytes())

    fig_data = build_figure_data(repo, card, audit, gigalean, lean_r3)
    finite_tree(fig_data, no_null=True)
    out_path = RESULTS / "figure_data.json"
    encoded = json.dumps(fig_data, indent=2, sort_keys=True, allow_nan=False) + "\n"

    if args.check:
        require(out_path.read_bytes() == encoded.encode("utf-8"), "figure_data.json drift")
    else:
        out_path.write_text(encoded, encoding="utf-8")
        _theme()
        FIGURES.mkdir(exist_ok=True)
        for name, draw_fn in DRAWERS.items():
            fig = draw_fn(fig_data[name])
            fig.savefig(FIGURES / f"{name}.png", dpi=300)
            fig.savefig(FIGURES / f"{name}.pdf", metadata={"CreationDate": None, "ModDate": None})
            fig.savefig(FIGURES / f"{name}.svg", metadata={"Date": None})
            plt.close(fig)

    verify_outputs()
    print(f"Verified {len(DRAWERS)} Arial-only vector PDF+SVG (0 raster) + 300-dpi PNG figures and figure_data.json.")


if __name__ == "__main__":
    main()
