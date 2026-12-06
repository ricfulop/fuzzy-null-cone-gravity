"""Render an audit summary without plot points for unknown pole data."""

from datetime import datetime, timezone

from matplotlib import font_manager
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
import matplotlib as mpl


def render_summary(results, png, pdf):
    arial = font_manager.findfont(
        font_manager.FontProperties(family="Arial"), fallback_to_default=False
    )
    assert font_manager.FontProperties(fname=arial).get_name() == "Arial"
    font = font_manager.FontProperties(fname=arial)
    style = {"pdf.fonttype": 42, "font.family": "Arial", "text.usetex": False}
    with mpl.rc_context(style):
        fig = Figure(figsize=(6.95, 2.55), dpi=300, facecolor="white")
        FigureCanvasAgg(fig)
        rows = (
            ("Soft mass, exact classical EOM", "10 / 10 zero" if not any(
                results["soft_tree"]["eom_residual_coefficients"]
            ) else "Nonzero residual", True),
            ("Polarized bosonic continuation, EOM", "10 / 10 zero" if not any(
                results["polarized_bosonic_tree"]["eom_residual_coefficients"]
            ) else "Nonzero residual", True),
            ("Spin-2 residue, Ward identity and ghosts", "Open", False),
            ("Spin 3 and 4 physical masses and residues", "Open", False),
        )

        def put(x, y, label, size, color):
            fig.text(x, y, label, fontproperties=font, fontsize=size, color=color, va="center")

        put(0.055, 0.888, "W27-2A  |  Lorentzian IKKT product saddle audit", 13, "#162b37")
        for index, (name, value, verified) in enumerate(rows):
            y = 0.69 - index * 0.149
            put(0.055, y, name, 10, "#162b37")
            put(0.77, y, value, 10, "#15665f" if verified else "#6b4f25")
        verdict = results["verdict"].replace("_", " ")
        put(0.055, 0.09, verdict, 9, "#485d6b")
        fig.canvas.draw()
        boxes = [text.get_window_extent() for text in fig.texts]
        assert all(fig.bbox.contains(*box.min) and fig.bbox.contains(*box.max) for box in boxes)
        assert not any(a.overlaps(b) for i, a in enumerate(boxes) for b in boxes[i+1:])

        date = datetime(2026, 12, 6, tzinfo=timezone.utc)
        fig.savefig(png, format="png", dpi=300, metadata={"Software": "W27-2A"})
        fig.savefig(pdf, format="pdf", metadata={"CreationDate": date, "ModDate": date})
