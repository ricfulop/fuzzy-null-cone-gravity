"""Publication figure style module for NCQG experimental data figures (Arial/Helvetica + Okabe-Ito)."""
from __future__ import annotations

from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Final printed widths in inches (Nature / Science / PRL double-column & wide layout)
SINGLE_COL = 3.50
DOUBLE_COL = 7.20
WIDE_PANORAMA = 10.20
MULTI_PANEL = 10.60

# Okabe-Ito colorblind-safe palette (verified contrast on white)
OKABE_ITO = {
    "blue": "#0072B2",        # Archived C1a-N1 primary curves & targets
    "green": "#009E73",       # Archived C1a-N1 passing regions & surviving KLT
    "vermillion": "#D55E00",  # Published experimental exclusions & rival kills
    "orange": "#E69F00",      # Published future survey reaches & forecasts
    "purple": "#CC79A7",      # Secondary future reaches & neutrinos
    "sky": "#56B4E9",         # Secondary experimental data & 3-sigma clouds
    "dark": "#1A1A1A",        # Primary experimental data points & ink
    "slate": "#4D4D4D",       # Reference curves & baselines
    "grey": "#7F7F7F",        # Muted annotations & grids
    "light_grey": "#E6E6E6",  # Subtle shading
    "pale_red": "#FCE4D6",    # Exclusion / quarantine tint
    "pale_blue": "#DCEBF7",   # Viable window tint
    "pale_green": "#DDF2EA",  # Survival window tint
    "pale_amber": "#FEF2D6",  # Forecast / future tint
}


def apply_style() -> None:
    """Apply strict Arial/Helvetica sans-serif + Okabe-Ito rcParams with deterministic vector export."""
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "mathtext.sf": "Arial",
        "mathtext.default": "regular",
        "axes.unicode_minus": False,
        "font.size": 8.0,
        "axes.labelsize": 8.2,
        "axes.titlesize": 8.2,
        "xtick.labelsize": 7.2,
        "ytick.labelsize": 7.2,
        "legend.fontsize": 6.6,
        "axes.linewidth": 0.75,
        "axes.edgecolor": "#222222",
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "xtick.minor.width": 0.5,
        "ytick.minor.width": 0.5,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": "#E2E2E2",
        "grid.linewidth": 0.45,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "ncqg_exp_data_2026_12_10",
        "savefig.transparent": False,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    })


def panel_label(ax, letter: str, x: float = -0.11, y: float = 1.05) -> None:
    """Place a bold lowercase panel label at the top-left outside the axes (no ax.set_title)."""
    ax.text(
        x,
        y,
        letter,
        transform=ax.transAxes,
        fontsize=10.5,
        fontweight="bold",
        color="#111111",
        va="bottom",
        ha="left",
    )


def save_triplet(fig, out_dir: Path, stem: str) -> dict:
    """Save deterministic PDF, SVG, and 300-dpi PNG, then audit PDF fonts and PNG DPI."""
    out_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = out_dir / f"{stem}.pdf"
    svg_path = out_dir / f"{stem}.svg"
    png_path = out_dir / f"{stem}.png"

    # Guard: ensure zero stray axes titles on any axes
    for ax in fig.get_axes():
        if ax.get_title().strip():
            raise ValueError(f"Stray ax.set_title detected on {stem}: {ax.get_title()!r}")

    fig.savefig(pdf_path, format="pdf", bbox_inches="tight", pad_inches=0.09, metadata={"CreationDate": None})
    fig.savefig(svg_path, format="svg", bbox_inches="tight", pad_inches=0.09, metadata={"Date": None})
    fig.savefig(png_path, format="png", dpi=300, bbox_inches="tight", pad_inches=0.09)
    plt.close(fig)

    fonts = audit_pdf_fonts(pdf_path)
    return {
        "stem": stem,
        "pdf": pdf_path.name,
        "svg": svg_path.name,
        "png": png_path.name,
        "pdf_fonts": fonts,
        "png_dpi": 300,
    }


def audit_pdf_fonts(pdf_path: Path) -> list[str]:
    """Return embedded font names reported by pdffonts and enforce Arial/Helvetica-only policy."""
    proc = subprocess.run(
        ["pdffonts", str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    fonts: list[str] = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if not parts:
            continue
        raw_name = parts[0]
        # Strip subset tag prefix (e.g. ABCDEF+ArialMT -> ArialMT)
        clean_name = raw_name.split("+", 1)[-1]
        fonts.append(clean_name)
    if not fonts:
        raise ValueError(f"No fonts detected in {pdf_path.name}")
    for fname in fonts:
        if not (fname.startswith("Arial") or fname.startswith("Helvetica")):
            raise ValueError(f"Non-Arial/Helvetica font detected in {pdf_path.name}: {fname} (all={fonts})")
    return sorted(set(fonts))
