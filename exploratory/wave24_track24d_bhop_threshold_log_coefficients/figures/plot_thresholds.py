"""Draw the Stage 1 LP demand and the flat Wilson-line reference supplies."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib import pyplot as plt

ROOT = Path(__file__).resolve().parents[1]


def main():
    arial = Path("/System/Library/Fonts/Supplemental")
    for filename in ("Arial.ttf", "Arial Bold.ttf"):
        font_manager.fontManager.addfont(arial/filename)
    plt.rcParams.update({"font.family":"Arial","font.size":9, "axes.spines.top":False,
                         "axes.spines.right":False, "pdf.fonttype":42, "axes.unicode_minus":False})
    results = json.loads((ROOT/"results.json").read_text())
    thresholds = json.loads((ROOT/"thresholds.json").read_text())
    reference = thresholds["flat_shift_supply"]["0.7"]
    labels = ["Uniform, g_s = 0.3", "Uniform, g_s = 1", "Uniform, g_s = 2",
              "Joint-grid LP minimum", "Fixed-scale LP minimum"]
    values = [reference[g]["2"] for g in ("0.3","1","2")]
    values += [results["sample_min"]["BHOP"]["objective"],results["legacy_min"]["BHOP"]["objective"]]
    fig, ax = plt.subplots(figsize=(6.7,2.7),layout="constrained")
    bars = ax.barh(labels, values, color=["#6B879D"]*3+["#CE7B29"]*2, height=0.62)
    ax.invert_yaxis()
    ax.bar_label(bars, fmt="%.3f",padding=5)
    ax.set_xlim(0, max(values)*1.20)
    ax.set_xlabel("Threshold log (dimensionless)")
    ax.grid(axis="x",alpha=0.22)
    ax.set_axisbelow(True)
    path = ROOT/"figures"/"gauge_demand_and_flat_supply"
    fig.savefig(path.with_suffix(".png"),dpi=300)
    fig.savefig(path.with_suffix(".pdf"))
    plt.close(fig)


if __name__ == "__main__":
    main()
