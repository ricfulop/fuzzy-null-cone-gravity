"""Render the two Arial-only vector figures for Wave 55 Track 4 from verified JSON artifacts."""
from __future__ import annotations

import argparse
import datetime
import json
from pathlib import Path
import re
import subprocess

import matplotlib as mpl
mpl.use("Agg")

from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import StrMethodFormatter
from PIL import Image

from verdict import DESIGN, HERE, dump_json, finite_tree, parse, read_pinned_blob, require

REPO = HERE.parents[1]
RESULTS = HERE / "results"
OUT = HERE / "figures"
STEMS = tuple(DESIGN["figures"]["stems"])

# Colorblind-safe Okabe-Ito palette
BLUE = "#0072B2"
SKY = "#56B4E9"
TEAL = "#009E73"
GOLD = "#E69F00"
VERMILION = "#D55E00"
PURPLE = "#CC79A7"
INK = "#1A1A1A"
MUTED = "#555555"
GRID = "#E5E7EB"


def _save(fig, stem: str) -> None:
    OUT.mkdir(exist_ok=True)
    meta = {"Creator": "Wave 55 Track 4 closure"}
    epoch = datetime.datetime(2000, 1, 1, tzinfo=datetime.timezone.utc)
    fig.savefig(OUT / f"{stem}.pdf", metadata=meta | {"CreationDate": epoch, "ModDate": epoch})
    svg_path = OUT / f"{stem}.svg"
    fig.savefig(svg_path, metadata=meta | {"Date": "2000-01-01"})
    svg_path.write_text("\n".join(ln.rstrip() for ln in svg_path.read_text(encoding="utf-8").splitlines()) + "\n", encoding="utf-8")
    fig.savefig(OUT / f"{stem}.png", dpi=300, metadata={"Software": "Wave 55 Track 4 closure"})
    plt.close(fig)


def build_figure_data(repo: Path = REPO) -> dict:
    audit_v4 = parse((RESULTS / "schema_v5_v4_audit.json").read_bytes())
    rollup = parse((RESULTS / "toe_master_card_waves1_55_v4.json").read_bytes())
    gl_doc = parse((RESULTS / "gigalean_pins_v5.json").read_bytes())
    lean_v4 = parse((RESULTS / "lean_audit.json").read_bytes())
    card_v4 = parse((RESULTS / "toe_parameter_card_v5.json").read_bytes())
    pr120_fig = parse(read_pinned_blob(repo, "pr120_pr122_pins", "pr120_figure_data"))
    pr122_card = parse(read_pinned_blob(repo, "pr120_pr122_pins", "pr122_master_card"))

    rm = audit_v4["rejection_matrix"]
    prog = rollup["schema_fortress_progression"]
    ld = rollup["lean_ledger"]

    def short_pin(path: str) -> str:
        return Path(path).stem

    gigalean_rows = [
        {
            "axiom_count": r["axiom_count"],
            "declaration_count": r["declaration_count"],
            "head_status": r["head_status"],
            "repo": r["repo"],
            "role": r["role"],
            "short_name": short_pin(r["path"]),
            "sorry_count": r["sorry_count"],
        }
        for r in gl_doc["records"]
    ]

    lean_certs = [
        {"label": "PR #107 (B4)", "theorems": 36, "mutations_killed": 36, "axioms": 0},
        {"label": "PR #113 (v2)", "theorems": 28, "mutations_killed": 28, "axioms": 0},
        {"label": "PR #120 (v3)", "theorems": 36, "mutations_killed": 36, "axioms": 0},
        {"label": "PR #122 (L7)", "theorems": 24, "mutations_killed": 24, "axioms": 0},
        {
            "label": "Wave 55 T4 (v4)",
            "theorems": lean_v4["theorems"],
            "mutations_killed": lean_v4["semantic_mutations_killed"],
            "axioms": len(lean_v4["axioms"]),
        },
    ]

    pr122_l7 = pr122_card["schema_l7_outcomes"]
    fig_data = {
        "01_schema_v5_fortress_v1_to_v4": {
            "fortress_progression": [
                {"version": "v1", "label": "v1 (PR #107)", "total": prog["v1"]},
                {"version": "v2", "label": "v2 (PR #113)", "total": prog["v2"]},
                {"version": "v3", "label": "v3 (PR #120)", "total": prog["v3"]},
                {"version": "v4", "label": "v4 (W55 T4)", "total": prog["v4"]},
            ],
            "level7_v3_outcomes": {
                "total": 29,
                "holds": pr122_l7.get("holds", 0),
                "binding_gap": pr122_l7.get("binding_gap", 0),
                "wrong_acceptance": pr122_l7.get("wrong_acceptance", 0),
                "wrong_rejection": pr122_l7.get("wrong_rejection", 0),
            },
            "level7_v4_outcomes": {
                "total": rm["level7_fixtures_total"],
                "holds": rm["level7_fixtures_passed"],
                "binding_gap": rm["level7_binding_gaps"],
                "wrong_acceptance": rm["level7_wrong_acceptances"],
                "wrong_rejection": rm["level7_wrong_rejections"],
            },
            "suite_breakdown": [
                {"suite": "PR #103 tampers", "passed": rm["pr103_tampers_rejected"], "total": rm["pr103_tampers_total"]},
                {"suite": "Level-4 + G02", "passed": rm["level4_rejected"] + rm["g02_rejected"], "total": 15},
                {"suite": "Level-5", "passed": rm["level5_rejected"], "total": rm["level5_total"]},
                {"suite": "Level-6 + G02f", "passed": rm["level6_hostile_rejected"] + rm["g02f_rejected"], "total": 37},
                {"suite": "Level-7", "passed": rm["level7_fixtures_passed"], "total": rm["level7_fixtures_total"]},
            ],
        },
        "02_lean_census_and_gigalean_pins": {
            "census_checkpoints": [
                {"step": 0, "label": "Pre-#103", "count": ld["before_103"]},
                {"step": 1, "label": "PR #120", "count": ld["at_120"]},
                {"step": 2, "label": "PR #122", "count": ld["base"]},
                {"step": 3, "label": "W55 T4", "count": ld["total"]},
            ],
            "historical_unmerged_delta": ld["historical_unmerged_entry_delta"],
            "historical_ledger_tally": ld["historical_ledger_tally"],
            "gigalean_pins": gigalean_rows,
            "lean_certificates": lean_certs,
        },
        "04_b4c_6pt_klt_multiregge": pr120_fig["04_b4c_6pt_klt_multiregge"],
        "pr103_anchors": pr120_fig["pr103_anchors"],
    }
    finite_tree(fig_data, no_null=True)
    return fig_data


def plot_fortress(fig_data: dict) -> None:
    sec = fig_data["01_schema_v5_fortress_v1_to_v4"]
    fig, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(7.4, 3.2), gridspec_kw={"width_ratios": [1.18, 1.0]})
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.22, top=0.84, wspace=0.34)

    # Panel a: Stacked fortress progression v1 -> v2 -> v3 -> v4 (53 -> 71 -> 108 -> 137)
    labels = [r["label"] for r in sec["fortress_progression"]]
    x = [0, 1, 2, 3]
    s_base = [53, 53, 53, 53]
    s_l5 = [0, 18, 18, 18]
    s_l6 = [0, 0, 37, 37]
    s_l7 = [0, 0, 0, 29]

    w = 0.54
    ax_l.bar(x, s_base, width=w, color=BLUE, label="PR #103 + L4 + G02 (53)")
    ax_l.bar(x, s_l5, width=w, bottom=s_base, color=SKY, label="Level-5 (18)")
    b2 = [a + b for a, b in zip(s_base, s_l5)]
    ax_l.bar(x, s_l6, width=w, bottom=b2, color=GOLD, label="Level-6 + G02f (37)")
    b3 = [a + b for a, b in zip(b2, s_l6)]
    ax_l.bar(x, s_l7, width=w, bottom=b3, color=TEAL, label="Level-7 hardened (29)")

    totals = [r["total"] for r in sec["fortress_progression"]]
    for xi, tot in zip(x, totals):
        ax_l.text(xi, tot + 3.0, f"{tot}", ha="center", va="bottom", fontweight="bold", fontsize=8.5, color=INK)

    ax_l.set_xticks(x)
    ax_l.set_xticklabels(labels, fontsize=7.8)
    ax_l.set_ylim(0, 162)
    ax_l.set_ylabel("Verified fail-closed vectors (count)", fontsize=8.2)
    ax_l.yaxis.grid(True, color=GRID, lw=0.6)
    ax_l.set_axisbelow(True)
    ax_l.legend(loc="upper left", frameon=False, fontsize=6.7, handlelength=1.1, labelspacing=0.25)

    # Panel b: Level-7 29-fixture audit comparison (v3 REFUTED vs v4 VERIFIED)
    v3 = sec["level7_v3_outcomes"]
    v4 = sec["level7_v4_outcomes"]
    cats = ["Invariant\nheld", "Decimal\nedge gap", "Wrong\nacceptance"]
    y = [0, 1, 2]
    h = 0.34
    v3_vals = [v3["holds"], v3["binding_gap"], v3["wrong_acceptance"]]
    v4_vals = [v4["holds"], v4["binding_gap"], v4["wrong_acceptance"]]

    ax_r.barh([yi - h / 2 for yi in y], v3_vals, height=h, color=VERMILION, alpha=0.82, label="v3 (PR #120: REFUTED)")
    ax_r.barh([yi + h / 2 for yi in y], v4_vals, height=h, color=TEAL, label="v4 (W55 T4: VERIFIED)")
    for yi, a_val, b_val in zip(y, v3_vals, v4_vals):
        ax_r.text(a_val + 0.6, yi - h / 2, str(a_val), va="center", ha="left", fontsize=7.8, color=VERMILION)
        ax_r.text(b_val + 0.6, yi + h / 2, str(b_val), va="center", ha="left", fontsize=7.8, fontweight="bold", color=TEAL)

    ax_r.set_yticks(y)
    ax_r.set_yticklabels(cats, fontsize=7.8)
    ax_r.invert_yaxis()
    ax_r.set_xlim(0, 35)
    ax_r.set_xlabel("Level-7 fixtures out of 29 (count)", fontsize=8.2)
    ax_r.xaxis.grid(True, color=GRID, lw=0.6)
    ax_r.set_axisbelow(True)
    ax_r.legend(loc="lower right", frameon=False, fontsize=6.9, handlelength=1.1)

    fig.text(0.02, 0.93, "a   Schema v5 fail-closed fortress (53 to 137)", fontweight="bold", fontsize=9.0)
    fig.text(0.55, 0.93, "b   Level-7 closure (v3 vs v4)", fontweight="bold", fontsize=9.0)
    fig.text(0.09, 0.03, "All 108 legacy vectors + 3 permitted spellings + 29 Level-7 fixtures + 2 clean B4 controls verified in isolated subprocesses.",
             fontsize=6.9, color=MUTED)
    _save(fig, STEMS[0])


def plot_census_and_pins(fig_data: dict, rollup: dict) -> None:
    sec = fig_data["02_lean_census_and_gigalean_pins"]
    ld = rollup["lean_ledger"]
    run = ld["checkpoint_totals"]

    fig, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(7.4, 3.25), gridspec_kw={"width_ratios": [1.35, 1.0]})
    fig.subplots_adjust(left=0.11, right=0.97, bottom=0.23, top=0.84, wspace=0.33)

    # Panel a: Full first-parent Lean source census trajectory PR #102..#122 + W55 T4
    xs = [102, *range(103, 123), 123]
    ys = [
        run["before_103"]["source_theorems"],
        *(run[str(pr)]["source_theorems"] for pr in range(103, 123)),
        ld["total"],
    ]
    ax_l.plot(xs[:-1], ys[:-1], "o-", color=BLUE, ms=2.6, lw=1.4, label="First-parent source census")
    ax_l.plot(xs[-2:], ys[-2:], "o-", color=TEAL, ms=3.8, lw=1.8, label=f"Wave 55 T4 (+{ld['new']} theorems)")
    ax_l.plot(122, ld["historical_ledger_tally"], marker="D", mfc="white", mec=VERMILION, ms=5.0, linestyle="None",
              label=f"+{ld['historical_unmerged_entry_delta']} historical tally ({ld['historical_ledger_tally']:,})")

    ax_l.annotate(f"Pre-#103: {ld['before_103']:,}", (102, ld["before_103"]),
                  xytext=(103.5, 8795), fontsize=7.2, color=INK)
    ax_l.annotate(f"#120: {ld['at_120']:,}", (120, ld["at_120"]),
                  xytext=(107.8, 9295), fontsize=7.2, color=BLUE,
                  arrowprops={"arrowstyle": "-", "color": BLUE, "lw": 0.6})
    ax_l.annotate(f"#122: {ld['base']:,}", (122, ld["base"]),
                  xytext=(116.8, 9160), fontsize=7.2, color=BLUE,
                  arrowprops={"arrowstyle": "-", "color": BLUE, "lw": 0.6})
    ax_l.annotate(f"Historical: {ld['historical_ledger_tally']:,}", (122, ld["historical_ledger_tally"]),
                  xytext=(104.2, 9390), fontsize=7.0, color=VERMILION,
                  arrowprops={"arrowstyle": "-", "color": VERMILION, "lw": 0.6})
    ax_l.annotate(f"W55 T4: {ld['total']:,}", (123, ld["total"]),
                  xytext=(112.2, 9468), fontsize=7.4, fontweight="bold", color=TEAL,
                  arrowprops={"arrowstyle": "-", "color": TEAL, "lw": 0.7})

    ax_l.set_xlim(101.2, 124.2)
    ax_l.set_ylim(8740, 9540)
    ax_l.set_xticks([102, 107, 113, 120, 123])
    ax_l.set_xticklabels(["Pre-103", "#107", "#113", "#120", "W55 T4"], fontsize=7.2)
    ax_l.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ax_l.set_ylabel("Lean 4.36.0 declarations (count)", fontsize=8.2)
    ax_l.set_xlabel("Merged PR milestone (excluding artifacts/)", fontsize=8.0)
    ax_l.yaxis.grid(True, color=GRID, lw=0.6)
    ax_l.set_axisbelow(True)
    ax_l.legend(loc="lower right", frameon=False, fontsize=6.5, handlelength=1.2)

    # Panel b: Live read-only GigaLean pin declarations by role & head status (12 pins, 320 decls)
    pins = sec["gigalean_pins"]
    pr103_exact = sum(p["declaration_count"] for p in pins if p["role"] == "pr103_pin" and p["head_status"] == "exact")
    pr103_adv = sum(p["declaration_count"] for p in pins if p["role"] == "pr103_pin" and p["head_status"] != "exact")
    ent_exact = sum(p["declaration_count"] for p in pins if p["role"] == "b4b_entropy_pin" and p["head_status"] == "exact")
    ent_adv = sum(p["declaration_count"] for p in pins if p["role"] == "b4b_entropy_pin" and p["head_status"] != "exact")

    y_pos = [0, 1]
    bh = 0.42
    ax_r.barh(y_pos, [pr103_exact, ent_exact], height=bh, color=BLUE, label="Exact head (7 pins)")
    ax_r.barh(y_pos, [pr103_adv, ent_adv], left=[pr103_exact, ent_exact], height=bh, color=SKY,
              label="Advanced, sig. preserved (5 pins)")

    ax_r.text(pr103_exact / 2, 0, str(pr103_exact), ha="center", va="center", color="white", fontsize=7.5, fontweight="bold")
    ax_r.text(pr103_exact + pr103_adv / 2, 0, str(pr103_adv), ha="center", va="center", color=INK, fontsize=7.5, fontweight="bold")
    ax_r.text(pr103_exact + pr103_adv + 6, 0, f"{pr103_exact + pr103_adv}", ha="left", va="center", fontsize=7.8, fontweight="bold", color=INK)
    ax_r.text(ent_exact / 2, 1, str(ent_exact), ha="center", va="center", color="white", fontsize=7.5, fontweight="bold")
    ax_r.text(ent_exact + 6, 1, f"{ent_exact}", ha="left", va="center", fontsize=7.8, fontweight="bold", color=INK)

    ax_r.set_yticks(y_pos)
    ax_r.set_yticklabels(["PR #103 pins\n(9 files)", "B4b entropy\n(3 files)"], fontsize=7.6)
    ax_r.invert_yaxis()
    ax_r.set_xlim(0, 315)
    ax_r.set_ylim(1.62, -0.58)
    ax_r.set_xlabel("Verified indexed declarations (count)", fontsize=8.0)
    ax_r.xaxis.grid(True, color=GRID, lw=0.6)
    ax_r.set_axisbelow(True)
    ax_r.legend(loc="lower right", frameon=False, fontsize=6.7, handlelength=1.1, bbox_to_anchor=(1.0, 0.08))

    fig.text(0.02, 0.93, "a   Reconciled Lean 4.36.0 source census", fontweight="bold", fontsize=9.0)
    fig.text(0.58, 0.93, "b   Live read-only GigaLean coverage", fontweight="bold", fontsize=9.0)
    fig.text(0.05, 0.03,
             "Deterministic census over 20 merged PRs (#103 to #122) + 36 new theorems; 12/12 live GigaLean pins (320 decls, 0 sorries, 0 axioms, 0 VBM writes).",
             fontsize=6.7, color=MUTED)
    _save(fig, STEMS[1])


def verify_outputs() -> dict:
    forbidden = [bytes(codes) for codes in DESIGN["forbidden_byte_sequences"]]
    for stem in STEMS:
        pdf = OUT / f"{stem}.pdf"
        svg = OUT / f"{stem}.svg"
        png = OUT / f"{stem}.png"
        require(pdf.is_file() and svg.is_file() and png.is_file(), f"missing figure output for {stem}")

        fonts = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        require(bool(fonts), f"{stem}: no fonts in PDF")
        for line in fonts:
            require(bool(re.search(r"^\S*Arial\S*\s+CID TrueType", line)), f"{stem}: non-Arial font in PDF: {line}")

        imgs = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()
        require(len(imgs) == 2, f"{stem}: raster image present in PDF")

        svg_text = svg.read_text(encoding="utf-8")
        require(not re.search(r"<(?:svg:)?image\b", svg_text), f"{stem}: raster image present in SVG")
        require(not any(tok in svg_text.lower().encode("utf-8") for tok in forbidden), f"{stem}: forbidden token in SVG")

        pdf_raw = pdf.read_bytes().lower()
        require(not any(tok in pdf_raw for tok in forbidden), f"{stem}: forbidden token in PDF")

        with Image.open(png) as im:
            im.verify()
            dpi = im.info.get("dpi", (0, 0))
            require(all(abs(x - 300.0) <= 0.05 for x in dpi), f"{stem}: PNG DPI != 300 ({dpi})")

    return {
        "count": len(STEMS),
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

    fig_data = build_figure_data(repo=repo)
    fig_data_path = RESULTS / "figure_data.json"
    encoded = dump_json(fig_data)

    if args.check:
        require(fig_data_path.read_bytes() == encoded, "figure_data.json drift")
    else:
        fig_data_path.write_bytes(encoded)
        font_manager.findfont("Arial", fallback_to_default=False)
        mpl.rcParams.update({
            "font.family": "Arial",
            "font.size": 8.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "svg.fonttype": "path",
            "svg.hashsalt": "wave55-v4-closure",
            "text.color": INK,
        })
        rollup = parse((RESULTS / "toe_master_card_waves1_55_v4.json").read_bytes())
        plot_fortress(fig_data)
        plot_census_and_pins(fig_data, rollup)

    summary = verify_outputs()
    print(
        f"Figures {'verified' if args.check else 'built'}: {summary['count']} figures, "
        f"Arial-only embedded, 0 rasters in PDF/SVG, 300-dpi PNGs, 0 banned tokens."
    )


if __name__ == "__main__":
    main()
