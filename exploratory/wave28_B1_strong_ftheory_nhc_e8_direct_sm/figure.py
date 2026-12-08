"""Render the exact geometry and conditional throat screens at print size."""

import argparse
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt

from reproduce import ARTIFACTS


def draw(results, directory):
    arial = font_manager.findfont("Arial", fallback_to_default=False)
    if font_manager.FontProperties(fname=arial).get_name() != "Arial":
        raise ValueError("Figure requires Arial")
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 9,
        "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.alpha": 0.23, "axes.axisbelow": True,
        "axes.unicode_minus": False, "figure.dpi": 300,
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.0), layout="constrained",
                                  gridspec_kw={"width_ratios": [1.1, 1]})
    fig.set_constrained_layout_pads(w_pad=0.08, h_pad=0.04, wspace=0.12)
    weak = results["weak_fano_controls"][0]
    bundle = results["p2_projective_bundles"][18]
    repair = results["B17_line_blowup"]
    bases = [weak, bundle, repair]
    indices = list(range(len(bases)))
    ax1.barh(indices, [b["picard_rank"] for b in bases], color="#d8dee5",
             label="Picard rank")
    ax1.barh(indices, [b.get("rigid_toric_rank", b.get("rigid_prime_rank")) for b in bases],
             color="#23678e", height=0.42, label="Rigid divisor rank")
    ax1.set_yticks(indices, ["P39", "E8 bundle", "E8 line blow-up"])
    ax1.invert_yaxis()
    ax1.grid(axis="y", visible=False)
    ax1.set(xlim=(0, 8.8), xticks=[0, 2, 4, 6, 8], xlabel="Divisor-class rank")
    ax1.legend(loc="lower right", frameon=True, fontsize=7)
    ax1.text(-0.02, 1.03, "a", transform=ax1.transAxes, fontsize=11)
    ranks = [results["p2_projective_bundles"][n]["dual_coxeter"] for n in (6, 7, 9, 12, 18)]
    ranks.append(results["rigid_divisor_tuning"]["split_I_m_star_Nc_upper"])
    indices = list(range(len(ranks)))
    colors = ["#23678e"] * 5 + ["#727a82"]
    ax2.barh(indices, ranks, color=colors, height=0.6)
    for i, value in enumerate(ranks):
        ax2.text(value + 1, i, str(value), va="center", fontsize=8)
    cutoff = results["conditional_throat_screen"]["minimum_integer_Nc"]
    ax2.axvline(cutoff, color="#a45318", linestyle="--", linewidth=1)
    ax2.text(cutoff - 2, -0.62, str(cutoff), ha="right", va="center", color="#783a13")
    ax2.set_yticks(indices, ["SO(8)", "F4", "E6", "E7", "E8", "D-type ceiling"])
    ax2.invert_yaxis()
    ax2.grid(axis="y", visible=False)
    ax2.set(xlim=(0, 75), xticks=[0, 20, 40, 60], xlabel="Dual Coxeter number")
    ax2.text(-0.02, 1.03, "b", transform=ax2.transAxes, fontsize=11)
    fig.savefig(directory / "audit.png", dpi=300, metadata={"Software": "W28 B1"})
    fig.savefig(directory / "audit.pdf", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    results = json.loads((ARTIFACTS / "results.json").read_text())
    with TemporaryDirectory() as temporary:
        directory = Path(temporary)
        draw(results, directory)
        fonts = subprocess.check_output(["pdffonts", str(directory / "audit.pdf")], text=True)
        rows = fonts.splitlines()[2:]
        if not rows or any(not re.search(r"Arial", row) or
                           not re.search(r"\byes\s+yes\s+", row) for row in rows):
            raise SystemExit(f"Unexpected PDF fonts:\n{fonts}")
        for name in ("audit.png", "audit.pdf"):
            generated = (directory / name).read_bytes()
            output = ARTIFACTS / name
            if args.check and output.read_bytes() != generated:
                raise SystemExit(f"Figure drift: {name}")
            if not args.check:
                output.write_bytes(generated)
        print(fonts.strip())


if __name__ == "__main__":
    main()
