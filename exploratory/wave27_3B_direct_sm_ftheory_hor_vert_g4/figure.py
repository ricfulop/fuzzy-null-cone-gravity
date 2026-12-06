"""Render a deterministic Arial-only summary of the exact audit."""
import argparse
from io import BytesIO
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

HERE = Path(__file__).resolve().parent


def render(results):
    font = font_manager.findfont("Arial", fallback_to_default=False)
    assert font_manager.FontProperties(fname=font).get_name() == "Arial"
    plt.rcParams.update({"font.family": "Arial", "font.size": 8,
                         "pdf.fonttype": 42, "pdf.use14corefonts": False})
    fig = plt.figure(figsize=(7.1, 3.12), facecolor="white")
    grid = fig.add_gridspec(1, 2, width_ratios=[1.05, 1], wspace=0.33,
                            left=0.09, right=0.975, bottom=0.25, top=0.84)
    left, right = [fig.add_subplot(grid[0, i]) for i in range(2)]
    left.text(-0.14, 1.08, "a", transform=left.transAxes, fontsize=10, weight="bold")
    right.text(-0.14, 1.08, "b", transform=right.transAxes, fontsize=10, weight="bold")
    glue = results["gluing"][0]
    prime_labels = list(glue["primary_discriminant"])
    positions = range(len(prime_labels))
    orders = [glue["primary_discriminant"][p]["x_class_order"] for p in prime_labels]
    bars = left.bar(positions, orders, width=0.63,
                    color=["#a8b5c2", "#a8b5c2", "#216690", "#216690"], zorder=3)
    left.bar_label(bars, padding=3)
    left.set_xticks(positions, prime_labels)
    left.set_xlabel("Prime component")
    left.set_ylabel("Shifted projection class order")
    left.set_ylim(0, 95)
    left.set_yticks([0, 20, 40, 60, 80])
    vacua = results["stabilization"]
    dims = [r["real_hessian_dimension_kahler"] for r in vacua]
    flats = [r["ungauged_flat_axion_lower_bound"] for r in vacua]
    total = right.bar([0, 1], dims, width=0.60, color="#a8b5c2", zorder=3,
                      label="Real Kähler fields")
    lower = right.bar([0, 1], flats, width=0.60, color="#216690", zorder=4, label="Exactly flat (at least)")
    right.bar_label(total, padding=3, zorder=5)
    right.bar_label(lower, label_type="center", color="white", zorder=5)
    right.set_xticks([0, 1], ["One point", "Two points"])
    right.set_xlabel("Base blowup")
    right.set_ylabel("Number of directions")
    right.set_ylim(0, 8)
    right.set_yticks([0, 2, 4, 6, 8])
    right.legend(loc="upper left", frameon=False, fontsize=7)
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#e2e7eb", linewidth=0.7, zorder=0)
        ax.tick_params(length=3, color="#525f68")
    outputs = {}
    for fmt in ("png", "pdf"):
        buffer = BytesIO()
        metadata = ({"CreationDate": None, "ModDate": None, "Creator": "W27-3B"}
                    if fmt == "pdf" else {"Software": "W27-3B"})
        fig.savefig(buffer, format=fmt, dpi=300, metadata=metadata)
        outputs[fmt] = buffer.getvalue()
    plt.close(fig)
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for fmt, content in render(json.loads((HERE / "results.json").read_text())).items():
        output = HERE / f"summary.{fmt}"
        if args.check:
            if output.read_bytes() != content:
                raise SystemExit(f"Summary {fmt} does not match")
        else:
            output.write_bytes(content)
    if args.check:
        print("Both figure files replay byte-identically")


if __name__ == "__main__":
    main()
