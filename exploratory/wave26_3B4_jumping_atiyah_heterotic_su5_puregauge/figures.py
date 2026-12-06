"""Render the exact audit summary with an embedded Arial face."""
from datetime import datetime, timezone
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib import pyplot as plt


def render(results, destination):
    configured = os.environ.get("ARIAL_TTF")
    if configured:
        font_manager.fontManager.addfont(configured)
    path = font_manager.findfont("Arial", fallback_to_default=False)
    assert font_manager.FontProperties(fname=path).get_name() == "Arial"
    matplotlib.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42,
                                "pdf.use14corefonts": False, "text.usetex": False})
    fig, ax = plt.subplots(figsize=(7.05, 2.55))
    ax.set_axis_off()
    pinned = results["pinned_pair"]
    jump = pinned["jump"]
    matter = pinned["matter"]
    published = results["published_su5_cross_check"]
    rows = [
        ("Full Atiyah map", "Bicubic rank-two extension", f'{jump["full_atiyah_rank"]} / {jump["h21"]}'),
        ("Hidden charged matter", "Bicubic with trivial hidden E8", str(matter["flat_e8_charged_multiplets"])),
        ("Hidden charged matter", "Bicubic with the extension in hidden E7", f'{matter["e7_multiplets_56"]} multiplets (56)'),
        ("Equivariant Higgs", "Bouchard–Donagi SU(5) quotient", f'{published["higgs_pairs"]} doublet pair'),
        ("Stationary mass matrix", "Bicubic with trivial hidden E8", "Uncalibrated"),
    ]
    table = ax.table(cellText=rows, colLabels=["Gate", "Configuration", "Result"],
                     cellLoc="left", colLoc="left", colWidths=[.28, .50, .22],
                     bbox=[.005, .03, .99, .93])
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    for (row, _), cell in table.get_celld().items():
        cell.set_linewidth(.55)
        cell.set_edgecolor("#c7d2dd")
        if row == 0:
            cell.set_facecolor("#294554")
            cell.set_text_props(color="white", weight="bold")
        else:
            cell.set_facecolor("#edf4f7" if row % 2 else "#ffffff")
            cell.set_text_props(color="#203543")
    fig.subplots_adjust(left=.035, right=.965, top=.94, bottom=.06)
    fig.savefig(destination / "summary.png", dpi=300, metadata={"Software": "Matplotlib"})
    epoch = datetime(2026, 1, 1, tzinfo=timezone.utc)
    fig.savefig(destination / "summary.pdf", dpi=300,
                metadata={"CreationDate": epoch, "ModDate": epoch, "Title": "W26-3B4 audit"})
    plt.close(fig)
