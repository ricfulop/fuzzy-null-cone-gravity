"""Render the audit status and the conditional Hessian inertia."""
import os
from pathlib import Path
from tempfile import TemporaryDirectory


def render(directory, document):
    # Keep the font cache with the disposable output of this invocation.
    with TemporaryDirectory(dir=directory) as cache:
        os.environ["MPLCONFIGDIR"] = cache
        import matplotlib

        matplotlib.use("Agg")
        from matplotlib import font_manager
        from matplotlib import pyplot as plt

        mac_font = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
        if mac_font.is_file():
            font_manager.fontManager.addfont(str(mac_font))
        font = font_manager.findfont("Arial", fallback_to_default=False)
        assert font_manager.FontProperties(fname=font).get_name() == "Arial"
        with plt.rc_context({"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42}):
            fig, (left, right) = plt.subplots(
                1, 2, figsize=(7.1, 2.85), gridspec_kw={"width_ratios": [1.45, 1]},
                layout="constrained"
            )
            left.axis("off")
            left.set_title("a   Global candidate", loc="left", weight="bold", pad=14)
            rows = [
                ("Smooth-family topology", "Reproduced"),
                ("Literal quiver specialization", "2 singular O7 points"),
                ("Bulk flux and visible flavor", "Unverified"),
                ("Day-0 Link 4", document["link4"]["status"].title()),
            ]
            for n, (label, state) in enumerate(rows):
                y = .96 - n*.22
                left.text(0, y, label, weight="bold", va="top")
                left.text(0, y-.09, state, color="#8a371f" if n in (1, 3) else "#333333", va="top")
            eigenvalues = document["reduced_lvs"]["positive_energy"]["reduced_mass_squared_eigenvalues"]
            counts = [sum(float(x) > 0 for x in eigenvalues), eigenvalues.count("0")]
            right.barh(["Positive", "Zero"], counts, color=["#277079", "#9c4b25"], height=.53)
            for y, count in enumerate(counts):
                right.text(count + .12, y, str(count), va="center")
            right.set_xlim(0, 5.7)
            right.set_xticks(range(6))
            right.set_xlabel("Eigenvalue count")
            right.invert_yaxis()
            right.spines[["top", "right", "left"]].set_visible(False)
            right.tick_params(axis="y", length=0)
            right.set_title("b   Reduced Kähler Hessian", loc="left", weight="bold", pad=14)
            fig.savefig(directory / "summary.png", dpi=300, metadata={"Software": "Matplotlib"})
            fig.savefig(directory / "summary.pdf", dpi=300,
                        metadata={"CreationDate": None, "ModDate": None})
            plt.close(fig)
