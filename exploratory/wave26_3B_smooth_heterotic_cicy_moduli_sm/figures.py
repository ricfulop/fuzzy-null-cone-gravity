"""Deterministic Arial-only summary, at final size and 300 dpi."""

import io
import os
import shutil
import tempfile
from pathlib import Path


def render(results):
    # Keep the font cache private to this execution and below this deliverable.
    with tempfile.TemporaryDirectory(prefix=".fonts-", dir=Path(__file__).resolve().parent) as cache:
        previous = os.environ.get("MPLCONFIGDIR")
        # Seed Matplotlib 3.10's cache when the local cache is present. The
        # temporary copy remains disposable and never enters the deliverable.
        existing = Path(previous) if previous else Path.home() / ".matplotlib"
        font_index = existing / "fontlist-v390.json"
        if font_index.is_file():
            shutil.copyfile(font_index, Path(cache) / font_index.name)
        os.environ["MPLCONFIGDIR"] = cache
        try:
            return draw(results)
        finally:
            if previous is None:
                del os.environ["MPLCONFIGDIR"]
            else:
                os.environ["MPLCONFIGDIR"] = previous


def draw(results):
    from matplotlib import rc_context
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.font_manager import FontProperties, findfont

    regular = FontProperties(fname=findfont("Arial", fallback_to_default=False))
    bold = FontProperties(fname=findfont(FontProperties(family="Arial", weight="bold"),
                                         fallback_to_default=False))
    ink, muted, dark_red, line = "#14253a", "#40546c", "#872e2a", "#ccd5df"
    fig = Figure(figsize=(7.2, 3.85), facecolor="white")
    FigureCanvasAgg(fig)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set_axis_off()
    moduli = results["moduli"]
    geo = results["geometry"]
    fields = results["spectrum"]["physical_multiplicities"]

    def write(x, y, text, *, size=10, color=ink, weight="normal"):
        ax.text(x, y, text, transform=ax.transAxes, va="center", fontsize=size,
                color=color, fontproperties=bold if weight == "bold" else regular)

    write(.055, .89, "Split tetraquadric heterotic model", size=19, weight="bold")
    write(.055, .80, "CICY 7862 quotient  /  BCL split bundle  /  one hidden condensate", color=muted)
    ax.plot([.055, .945], [.73, .73], color=line, lw=1, transform=ax.transAxes)
    rows = [
        ("Visible matter", f"{fields['Q']} families, {fields['H_u']} Higgs pair, "
                           f"{fields['T_u'] + fields['T_d']} Higgs triplets"),
        ("Visible gauge sector", f"{geo['slope_rank']} massive Abelian vectors, 1 extra massless U(1)"),
        ("Visible Atiyah map", f"Rank {moduli['visible_atiyah_rank']} on "
                               f"{moduli['complex_structure_directions_unlifted_by_visible_atiyah_map']} directions"),
        ("Dilaton and Kähler sector", f"At least {moduli['physical_ST_axions_at_least']} flat axions "
                                     "in the frozen potential"),
    ]
    for i, (label, value) in enumerate(rows):
        y = .65 - i * .115
        write(.055, y, label, weight="bold")
        write(.385, y, value)
    ax.plot([.055, .945], [.23, .23], color=line, lw=1, transform=ax.transAxes)
    write(.055, .145, results["verdict"], size=13, color=dark_red, weight="bold")
    write(.385, .145, "Link 4 scoring withheld", color=muted)

    files = {}
    with rc_context({"pdf.fonttype": 42, "pdf.use14corefonts": False, "text.usetex": False}):
        for ext in ("png", "pdf"):
            buffer = io.BytesIO()
            metadata = {"Software": "W26-3B"} if ext == "png" else {
                "Title": "Split tetraquadric heterotic model",
                "Creator": "W26-3B",
                "CreationDate": None,
                "ModDate": None,
            }
            fig.savefig(buffer, format=ext, dpi=300, metadata=metadata)
            files[f"summary.{ext}"] = buffer.getvalue()
    return files
