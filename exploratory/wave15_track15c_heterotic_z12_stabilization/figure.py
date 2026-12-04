"""Draw the deterministic threshold and worldsheet control curves."""

import json
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FuncFormatter


ROOT = Path(__file__).resolve().parent
ARIAL = Path("/System/Library/Fonts/Supplemental/Arial.ttf")


def main():
    font_manager.fontManager.addfont(ARIAL)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "svg.hashsalt": "wave15c",
        "axes.spines.top": False, "axes.spines.right": False, "savefig.facecolor": "white",
        "axes.linewidth": 0.65, "axes.labelpad": 6,
    })
    report = json.loads((ROOT/"effective_results.json").read_text())
    control = report["stabilization_controls"]["visible_alpha_1_over_25_control"]
    curve = control["curve"]
    t = [p["t"] for p in curve]
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(4.85, 3.32), layout="constrained")
    axes[0].plot(t, [p["D8_gap_ratio"] for p in curve], color="#0072B2", linewidth=1.6)
    axes[1].plot(t, [p["degree_two_exponential"] for p in curve], color="#D55E00", linewidth=1.6)
    axes[0].set_ylim(0, 0.65)
    axes[0].set_ylabel("D8 strong-scale ratio")
    axes[1].set_yscale("log")
    axes[1].set_yticks([1e-9, 1e-8, 1e-7, 1e-6, 1e-5])
    axes[1].set_ylim(3e-10, 1e-5)
    axes[1].yaxis.set_major_formatter(FuncFormatter(lambda val, _: f"{val:.0e}"))
    axes[1].set_ylabel("Degree-two instanton factor")
    axes[1].set_xlabel("Primitive curve area t (string units)")
    for name, axis in zip(("a", "b"), axes):
        axis.set_xlim(0.97, 1.82)
        axis.axvline(t[-1], color="#6C6C6C", linestyle="--", linewidth=0.8)
        axis.annotate(name, (0.02, 0.94), xycoords="axes fraction", va="top")
    axes[0].annotate("gs = 1", (t[-1]+0.013, 0.55), va="center", color="#555555")
    (ROOT/"figures").mkdir(exist_ok=True)
    svg = ROOT/"figures/conditional_scales.svg"
    fig.savefig(svg, metadata={"Date": None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
    checker = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
    with TemporaryDirectory() as work:
        pdf = Path(work)/"conditional_scales.pdf"
        fig.savefig(pdf, metadata={"CreationDate": None})
        audit = subprocess.run([checker, str(pdf)], check=True, text=True, capture_output=True).stdout
    font_rows = audit.splitlines()[2:]
    assert len(font_rows) == 1 and "+ArialMT " in font_rows[0] and "yes" in font_rows[0]
    (ROOT/"figures/font_audit.txt").write_text(audit)
    print(audit, end="")
    plt.close(fig)


if __name__ == "__main__":
    main()
