"""Plot the unrenormalized QHQ edge and a separate pair-only UV control."""

from datetime import datetime, timezone
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt

ROOT = Path(__file__).resolve().parent
ARIAL = Path("/System/Library/Fonts/Supplemental")
for name in ("Arial.ttf", "Arial Bold.ttf"):
    font_manager.fontManager.addfont(ARIAL / name)
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.unicode_minus": False, "text.usetex": False})


def main():
    data = json.loads((ROOT / "edge_and_uv.json").read_text())
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.0, 2.55), layout="constrained")
    navy, orange, grey = "#19527d", "#a73b16", "#646464"
    rows = data["rows"]
    left.plot([r["B_ext"] for r in rows], [r["edge"] for r in rows], "o-",
              color=navy, linewidth=1.3, markersize=4, label="Probe-visible edge")
    left.axhline(6.5, color=grey, lw=0.9, ls="--", label="Bare pair edge")
    left.axhline(6, color=grey, lw=0.9, ls=":", label="Retained budget")
    left.legend(frameon=False, loc="lower left", fontsize=7)
    left.set_ylim(0, 7.8)
    left.set_ylabel("Excluded energy (cost units)")
    pair = data["vacuum_pair_uv"]
    for name, label, style, color in [
        ("chi0", "Raw static force susceptibility", "o-", orange),
        ("subtracted_ImZ", "Subtracted reactive response", "s--", navy),
    ]:
        reference = abs(pair[0][name])
        right.plot([r["B_ext"] for r in pair], [abs(r[name])/reference for r in pair],
                   style, color=color, linewidth=1.3, markersize=4, label=label)
    right.set_ylim(0, 36)
    right.set_ylabel("Magnitude relative to cutoff 26")
    for axis, letter in ((left, "a"), (right, "b")):
        axis.set_xlabel("Extended budget (cost units)")
        axis.set_xticks([26, 40, 60, 80, 104, 112])
        axis.text(0.02, 0.96, letter, transform=axis.transAxes, weight="bold", va="top")
    # Offset the two panel labels from any legend entry.
    right.legend(frameon=False, loc="upper left", bbox_to_anchor=(0, 0.9), fontsize=7)
    fixed = datetime(2026, 12, 3, tzinfo=timezone.utc)
    fig.savefig(ROOT / "cutoff_response.png", dpi=300)
    fig.savefig(ROOT / "cutoff_response.pdf", metadata={"CreationDate": fixed, "ModDate": fixed})
    plt.close(fig)


if __name__ == "__main__":
    main()
