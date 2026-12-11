"""Build two publication-size vector figures and 300 dpi previews."""
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import HERE
from verdict import parse


def build(output):
    with TemporaryDirectory(prefix="wave58-plot-") as tmp:
        os.environ.setdefault("MPLCONFIGDIR", tmp)
        draw(output)


def draw(output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    arial = os.environ.get("WAVE58_ARIAL")
    if arial is None:
        mac_arial = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
        if mac_arial.is_file():
            arial = str(mac_arial)
    if arial is not None:
        font_manager.fontManager.addfont(arial)
    matplotlib.rcParams.update({
        "font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "svg.fonttype": "none",
        "svg.hashsalt": "wave58", "axes.spines.top": False, "axes.spines.right": False,
        "axes.unicode_minus": False, "legend.frameon": False,
    })
    font_manager.findfont("Arial", fallback_to_default=False)

    def save(fig, name):
        fig.tight_layout()
        fig.savefig(output / (name+".pdf"), metadata={"CreationDate": None, "ModDate": None})
        svg = output / (name+".svg")
        fig.savefig(svg, metadata={"Date": None})
        svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
        fig.savefig(output / (name+".png"), dpi=300)
        plt.close(fig)

    diamond = parse((HERE / "results/diamond.json").read_bytes())
    rows = diamond["log_slope"]
    fig, ax = plt.subplots(figsize=(3.45, 2.32))
    ax.loglog([v["radius_over_planck"] for v in rows], [v["entropy_loss"] for v in rows],
              "o-", color="#0072B2", label="Entropy slope loss")
    ax.loglog([v["radius_over_planck"] for v in rows], [v["conditional_response_gain"] for v in rows],
              "s--", color="#D55E00", markerfacecolor="none", label="Conditional area-response gain")
    ax.set_xlabel("Diamond radius (Planck lengths)")
    ax.set_ylabel("Fractional correction")
    ax.legend()
    save(fig, "diamond_log_response")

    lorentz = parse((HERE / "results/lorentz.json").read_bytes())
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.65), sharey=True)
    styles = {
        "hard": ("Hard cap", "#282828", "o", "-"),
        "faithful": ("Faithful lift", "#D55E00", "s", "--"),
        "tapered": ("Smooth window", "#0072B2", "^", ":"),
        "factorized": ("Co-dressed control", "#009E73", "d", "-."),
    }
    states = ("low_spin", "excited", "entangled")
    for ax, x, fixed, val, label in zip(
        axes, ("K", "A"), ("A", "K"), (2**23, 128),
        ("Radial basis size K", "Cavity area (Planck areas)"),
    ):
        rows = sorted((r for r in lorentz["grid"] if r[fixed] == val), key=lambda r: r[x])
        for mode, (name, color, marker, line) in styles.items():
            y = [max(max(row["modes"][mode][state]["relations"]) for state in states) for row in rows]
            ax.loglog([row[x] for row in rows], y, color=color, marker=marker, linestyle=line,
                      linewidth=1.1, markersize=4, markerfacecolor="none", label=name)
        ax.axhline(1e-5, color="#666666", linewidth=.7, linestyle="--")
        ax.set_xlabel(label)
    axes[0].set_ylabel("Maximum normalized residual")
    axes[1].legend(loc="center right")
    save(fig, "lorentz_scaling")


if __name__ == "__main__":
    build(HERE / "figures")
