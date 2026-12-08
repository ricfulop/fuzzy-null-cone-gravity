"""Plot the computed complex-ray growth and the leading CEMZ eigenvalues."""
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager


def render(result, output):
    font = Path(os.environ.get("ARIAL_TTF", "/System/Library/Fonts/Supplemental/Arial.ttf"))
    font_manager.fontManager.addfont(font)
    family = font_manager.FontProperties(fname=font).get_name()
    if family != "Arial":
        raise ValueError(f"Arial required, received {family}")
    metadata = {"Title": "Continuum gravity audit", "CreationDate": None, "ModDate": None}
    with plt.rc_context({"font.family": family, "font.size": 8, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.7, "savefig.dpi": 300}):
        fig, (left, right) = plt.subplots(1, 2, figsize=(7.1, 3.0), layout="constrained")
        rays = [row for row in result["entire_rays"] if row["radius"] <= 1.4]
        r = [row["radius"] for row in rays]
        for key, label, color, ls in (
            ("exp_linear_damping_ray", "Linear exp., positive real", "#0072B2", "--"),
            ("exp_linear_growth_ray", "Linear exp., negative real", "#0072B2", "-"),
            ("modesto_positive_real_ray", "Modesto, positive real", "#A44900", "--"),
            ("modesto_pi_over_8_ray", "Modesto, angle 22.5°", "#A44900", "-"),
        ):
            left.plot(r, [row[key] for row in rays], label=label, color=color, ls=ls)
        left.set_yscale("symlog", linthresh=1)
        left.set_ylabel("ln |Normalized propagator|")
        left.set_xlabel("Momentum radius |z| (dimensionless)")
        left.set_yticks([-1, 0, 1, 10, 100, 1000, 10000, 100000],
                        ["−1", "0", "1", "10", "100", "1,000", "10,000", "100,000"])
        left.legend(loc="upper left", frameon=False, fontsize=7)

        right.axhline(0, color="#777777", lw=0.8)
        for a, color in ((1, "#0072B2"), (4000000, "#A44900")):
            rows = [row for row in result["eikonal"] if row["A"] == a and row["b_times_M"] >= 10]
            right.plot([row["b_times_M"] for row in rows],
                       [float(row["lower_eigenvalue"]) for row in rows],
                       color=color, lw=1.2,
                       label=f"A = {a:,}")
        right.set_xscale("log")
        right.set_yscale("symlog", linthresh=10)
        right.set_xlabel("Impact parameter bM (dimensionless)")
        right.set_ylabel("Lower phase eigenvalue / (2Gs)")
        right.set_yticks([-100, -10, 0, 10], ["−100", "−10", "0", "10"])
        right.legend(loc="lower right", frameon=False, fontsize=7)
        for label, ax in zip(("a", "b"), (left, right)):
            ax.text(0, 1.01, label, transform=ax.transAxes, fontsize=10)
        fig.savefig(output / "analytic_checks.png", metadata={"Software": "Matplotlib"})
        fig.savefig(output / "analytic_checks.pdf", metadata=metadata)
        plt.close(fig)
