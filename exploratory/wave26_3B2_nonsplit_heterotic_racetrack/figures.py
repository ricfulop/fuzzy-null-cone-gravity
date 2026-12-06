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
    fig = Figure(figsize=(7.35, 4.36), facecolor="white")
    FigureCanvasAgg(fig)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set_axis_off()
    geo, visible, hidden = (results[k] for k in ("geometry", "visible", "hidden"))
    spectrum, phase = (results[k] for k in ("spectrum", "phase"))

    def write(x, y, text, *, size=10, color=ink, weight="normal"):
        ax.text(x, y, text, transform=ax.transAxes, va="center", fontsize=size,
                color=color, fontproperties=bold if weight == "bold" else regular)

    write(.055, .905, "Non-split tetraquadric and hidden racetrack", size=19, weight="bold")
    write(.055, .825, "W26-3B2   /   Equivariant BCL monad and hidden E6 × SU(2) × U(1)", color=muted)
    ax.plot([.055, .945], [.765, .765], color=line, lw=1, transform=ax.transAxes)
    rows = [
        ("Visible spectrum",
         f"{spectrum['three_generation_fields']['Q']} families, "
         f"{spectrum['Higgs_doublet_pair_counts'][0]} Higgs pair, "
         f"{spectrum['SM_chiral_exotics']} chiral exotics"),
        ("Visible gauge and Atiyah",
         f"{visible['visible_massless_extra_u1']} extra massless U(1), Atiyah rank "
         f"{visible['visible_atiyah_rank_monad']} of {geo['hodge_quotient'][1]}"),
        ("Hidden Bianchi and matter",
         f"{sum(hidden['fivebrane_quotient_multiplicities'])} curve orbits, "
         f"{sum(hidden['downstairs_A1_doublets_by_charge'].values())} hidden SU(2) doublets"),
        ("Classical common stability", "Rank-two visible subbundle forced to zero slope"),
        ("Two-term potential",
         f"At least {phase['two_condensates']['exact_flat_directions_at_least']} physical flat axions"),
    ]
    for i, (label, value) in enumerate(rows):
        y = .674 - i * .103
        write(.055, y, label, weight="bold")
        write(.39, y, value)
    ax.plot([.055, .945], [.165, .165], color=line, lw=1, transform=ax.transAxes)
    write(.055, .092, results["verdict"], size=13, color=dark_red, weight="bold")
    write(.39, .092, "Link 4 scoring withheld", color=muted)

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = [item.get_window_extent(renderer) for item in ax.texts]
    for j, box in enumerate(boxes):
        assert fig.bbox.contains(box.x0, box.y0) and fig.bbox.contains(box.x1, box.y1)
        assert not any(box.overlaps(prior) for prior in boxes[:j])

    files = {}
    with rc_context({"pdf.fonttype": 42, "pdf.use14corefonts": False, "text.usetex": False}):
        for ext in ("png", "pdf"):
            buffer = io.BytesIO()
            metadata = {"Software": "W26-3B2"} if ext == "png" else {
                "Title": "Non-split tetraquadric and hidden racetrack",
                "Creator": "W26-3B2",
                "CreationDate": None,
                "ModDate": None,
            }
            fig.savefig(buffer, format=ext, dpi=300, metadata=metadata)
            files[f"summary.{ext}"] = buffer.getvalue()
    return files
