"""Render the audited rollup from its machine-readable card."""

import argparse
import datetime
import json
from pathlib import Path
import re
import subprocess

import matplotlib as mpl
mpl.use("Agg")

from matplotlib import font_manager, pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import StrMethodFormatter
from PIL import Image

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures"
STEMS = ("01_schema_scorecard", "02_boundary_status", "03_lean_and_gigalean")
BLUE, SKY, TEAL, GOLD, RED, INK = "#0072B2", "#56B4E9", "#009E73", "#E69F00", "#D55E00", "#171717"


def save(fig, stem):
    data = {"Creator": "Wave 55 rollup"}
    epoch = datetime.datetime(2000, 1, 1, tzinfo=datetime.timezone.utc)
    fig.savefig(OUT / f"{stem}.pdf", metadata=data | {"CreationDate": epoch, "ModDate": epoch})
    svg = OUT / f"{stem}.svg"
    fig.savefig(svg, metadata=data | {"Date": "2000-01-01"})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    fig.savefig(OUT / f"{stem}.png", dpi=300, metadata={"Software": "Wave 55 rollup"})
    plt.close(fig)


def scorecard(card):
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 2.85),
                                     gridspec_kw={"width_ratios": [1.1, 1]})
    fig.subplots_adjust(left=.11, right=.95, bottom=.22, top=.87, wspace=.60)
    prior = card["prior_schema_rejections"]
    vals = list(prior.values())
    left.barh(list(prior), vals, color=[SKY, BLUE, TEAL], height=.58)
    left.invert_yaxis()
    left.set(xlim=(0, 125), xlabel="Hostile regressions rejected (count)")
    for i, n in enumerate(vals):
        left.text(n + 3, i, str(n), va="center")
    outcomes = card["schema_l7_outcomes"]
    labels = ["Invariant held", "Binding gap", "Wrong acceptance"]
    amounts = [outcomes.get(k, 0) for k in ("holds", "binding_gap", "wrong_acceptance")]
    right.barh(labels, amounts, color=[TEAL, GOLD, RED], height=.58)
    right.invert_yaxis()
    right.set(xlim=(0, 30), xlabel="Fresh Level-7 fixtures (count)")
    for i, n in enumerate(amounts):
        right.text(n + .6, i, str(n), va="center")
    fig.text(.03, .95, "a   Archived rejection matrices", weight="bold")
    fig.text(.55, .95, "b   Level-7 verdict   " + card["schema_verdict"], weight="bold")
    save(fig, STEMS[0])


def status(card):
    fig, ax = plt.subplots(figsize=(7.2, 3.55))
    fig.subplots_adjust(left=.025, right=.975, top=.98, bottom=.06)
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    fields = [
        ("5", "Four regulator dictionary", "Parenthesization", "—"),
        ("4", "Finite B4a/b/c checks", "Eight external legs", "Schema v1, v2, v3"),
        ("3", "Eight anchors, disk secants", "Crossed / inelastic cuts", "Horner formula"),
        ("2", "Interior & trace bound", "Joint continuum limit", "—"),
        ("1", "UV cancellation", "Vacuum energy", "Integrality / Barrow sign"),
    ]
    cols = (("Boundary", .02, .15, INK), ("Certified in scope", .17, .25, TEAL),
            ("Open or amended", .43, .26, GOLD), ("Refuted claim", .70, .29, RED))
    for title, x, width, color in cols:
        ax.add_patch(Rectangle((x, .777), width - .015, .084, color=color, alpha=.18))
        ax.text(x+.005, .82, title, va="center", weight="bold", fontsize=8.6)
    for i, row in enumerate(fields):
        y = .70 - i * .118
        ax.axhline(y - .057, xmin=.018, xmax=.974, color="#dddddd", lw=.55)
        for (_, x, _, _), value in zip(cols, row):
            ax.text(x+.005, y, value, va="center", fontsize=8.8)
    ax.text(.024, .95, f"{len(card['verified_prs'])} pinned PRs     /     {card['artifact_pin_count']} archived artifact digests",
            fontsize=11, weight="bold")
    ax.text(.024, .105, "Finish Line A: pinned C1a-N1 benchmark", fontsize=8.8, weight="bold")
    ax.text(.024, .038, "Phase 2: 40 datasets, six figures and four staged papers",
            fontsize=8.8)
    save(fig, STEMS[1])


def ledger(card):
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 3.0),
                                     gridspec_kw={"width_ratios": [1.45, 1]})
    fig.subplots_adjust(left=.118, right=.965, top=.84, bottom=.22, wspace=.33)
    data = card["lean_ledger"]
    run = data["checkpoint_totals"]
    ids = [102, *range(103, 121), 121]
    counts = [run["before_103"]["source_theorems"],
              *(run[str(pr)]["source_theorems"] for pr in range(103, 121)), data["total"]]
    left.plot(ids, counts, "o-", color=BLUE, markersize=2.4, lw=1.2)
    left.plot(121, data["claimed_base_plus_new"], marker="D", mfc="white", mec=RED, ms=5)
    left.annotate(f"{data['claimed_base_plus_new']:,} claimed + new", (121, data["claimed_base_plus_new"]),
                  xytext=(115.7, 9410), va="center", ha="center", fontsize=8,
                  arrowprops={"arrowstyle": "-", "color": RED, "lw": .7})
    left.annotate(f"{data['total']:,} counted + new", (121, data["total"]),
                  xytext=(115.0, 9050), va="center", fontsize=8,
                  arrowprops={"arrowstyle": "-", "color": BLUE, "lw": .7})
    left.set(xlim=(101, 122.2), ylim=(8740, 9450), xticks=[103, 107, 113, 120],
             xlabel="Merged PR sequence + Wave 55 certificate", ylabel="Lean source declarations (count)")
    left.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    live = card["schema_replay"]
    right.barh([0], [7], color=BLUE, height=.36)
    right.barh([0], [5], left=[7], color=SKY, height=.36)
    right.text(3.5, 0, "7 exact", color="white", ha="center", va="center", fontsize=8)
    right.text(9.5, 0, "5 advanced", color=INK, ha="center", va="center", fontsize=8)
    right.text(0, .38, f"{live['live_declarations']} indexed declarations", fontsize=8)
    right.text(0, -.47, "Advanced heads preserve signatures", fontsize=8)
    right.set(xlim=(0, live["live_pins"]), ylim=(-.75, .75), yticks=[], xticks=[0, 4, 8, 12],
              xlabel="Read-only GigaLean pins (count)")
    fig.text(.025, .94, "a   Lean 4.36.0 ledger", weight="bold")
    fig.text(.615, .94, "b   Live index snapshot", weight="bold")
    save(fig, STEMS[2])


def verify():
    for stem in STEMS:
        pdf = OUT / f"{stem}.pdf"
        fonts = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        if not fonts or any(not re.search(r"^\S*Arial\S*\s+CID TrueType", line) for line in fonts):
            raise ValueError(f"{stem}: expected Arial TrueType embedding")
        if len(subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()) != 2:
            raise ValueError(f"{stem}: raster object in PDF")
        svg = (OUT / f"{stem}.svg").read_text()
        if re.search(r"<(?:svg:)?image\b", svg):
            raise ValueError(f"{stem}: raster object in SVG")
        with Image.open(OUT / f"{stem}.png") as png:
            png.verify()
            if any(abs(n - 300) > .01 for n in png.info["dpi"]):
                raise ValueError(f"{stem}: incorrect PNG resolution")
    print("3 figures: Arial embedded, 0 rasters in vector output, 300-dpi PNGs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not args.check:
        font_manager.findfont("Arial", fallback_to_default=False)
        mpl.rcParams.update({
            "font.family": "Arial", "font.size": 8.5, "axes.spines.top": False,
            "axes.spines.right": False, "pdf.fonttype": 42, "svg.fonttype": "path",
            "svg.hashsalt": "wave55-master", "text.color": INK,
        })
        OUT.mkdir(exist_ok=True)
        card = json.loads((HERE / "results/toe_master_card_waves1_55.json").read_bytes())
        scorecard(card)
        status(card)
        ledger(card)
    verify()


if __name__ == "__main__":
    main()
