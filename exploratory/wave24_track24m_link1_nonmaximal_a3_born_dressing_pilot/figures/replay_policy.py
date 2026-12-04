"""Count records that qualify as benchmarks by their declared evidence policy."""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def counts(mode):
    data = json.loads((ROOT / f"c5/replay_{mode}.json").read_text())
    return Counter(entry["result"]["replay_policy"] for entry in data["records"].values()
                   if entry["result"]["scope"] == "REPLAY-BENCHMARK")


def draw(output):
    with tempfile.TemporaryDirectory(dir=ROOT) as cache:
        os.environ["MPLCONFIGDIR"] = cache
        import matplotlib as mpl
        mpl.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.font_manager import fontManager
        fontManager.addfont("/System/Library/Fonts/Supplemental/Arial.ttf")
        mpl.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
                             "axes.spines.top": False, "axes.spines.right": False})
        fig, ax = plt.subplots(figsize=(5.5, 2.75), layout="constrained")
        groups = ("commit-backed", "byte-only")
        for j, (mode, display, color) in enumerate((
            ("git", "Git checkout", "#0072B2"), ("archive", "Git-free archive", "#E69F00")
        )):
            vals = [counts(mode)[key] for key in groups]
            bars = ax.bar([i + (j - 0.5) * 0.34 for i in range(2)], vals, width=0.31,
                          label=display, color=color)
            ax.bar_label(bars, padding=3)
        ax.set_xticks([0, 1], ["Commit-backed", "Byte-only"])
        ax.set_ylabel("Qualified benchmark records")
        ax.set_ylim(0, 27)
        ax.set_yticks([0, 5, 10, 15, 20, 25])
        ax.grid(axis="y", color="#e1e1e1", linewidth=0.5)
        ax.set_axisbelow(True)
        ax.legend(frameon=False, loc="upper right", ncol=2)
        fig.savefig(output / "replay_policy.png", dpi=300)
        fig.savefig(output / "replay_policy.pdf", metadata={"CreationDate": None, "ModDate": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=ROOT / "figures")
    draw(parser.parse_args().output)
