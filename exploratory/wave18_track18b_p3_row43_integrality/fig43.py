"""Figure: row-43 obstruction finder (Arial only, 300-dpi PNG + vector PDF).

Panel a: x.S for every certified surface on the explicit row-43 members;
non-integral values (the obstruction) are drawn as filled red diamonds.
Panel b: the family line x_n = (n/3) G + c2/2 for n = 0, 3, ..., 18
(N_D3 is fractional for 3 not dividing n): N_D3 against n, marked by status.
All numbers are read from analysis43.json.  No mathtext is used.
"""
import json
from fractions import Fraction as Fr
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False, "text.usetex": False,
                     "axes.unicode_minus": False})
BLUE, RED, GREY = "#2c6fbb", "#c0392b", "#7f7f7f"


def main():
    ana = json.loads((HERE / "analysis43.json").read_text())["row43_six_dim"]
    surf = ana["surfaces"]
    cert = ana["certified_surfaces"]
    names = sorted(cert, key=lambda k: (Fr(surf[k]["x_S"]).denominator == 1, k))
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 3.0), gridspec_kw={"width_ratios": [1.35, 1]})
    for i, k in enumerate(names):
        v = Fr(surf[k]["x_S"])
        integral = v.denominator == 1
        ax.plot(float(v), i, marker="o" if integral else "D", ms=5,
                color=BLUE if integral else RED, mfc="white" if integral else RED, mew=1.2)
        if not integral:
            ax.annotate(f"{v.numerator}/{v.denominator}", (float(v), i), xytext=(6, -3),
                        textcoords="offset points", color=RED, fontsize=7)
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels([n.replace("_", " ") for n in names], fontsize=7)
    ax.set_xlabel("x.S  (x = G4 + c2/2; integer if x is integral)")
    lo = min(float(Fr(surf[k]["x_S"])) for k in names)
    hi = max(float(Fr(surf[k]["x_S"])) for k in names)
    for t in range(int(lo) - 1, int(hi) + 2):
        ax.axvline(t, color=GREY, lw=0.3, alpha=0.5, zorder=0)
    ax.text(0.0, 1.02, "a", transform=ax.transAxes, fontsize=10, fontweight="bold")
    fam = ana["family_line"]
    style = {"in L": ("s", BLUE, BLUE), "open": ("o", GREY, "white"), "obstructed": ("D", RED, RED)}
    seen = set()
    for n in range(0, 19, 3):
        rec = fam[str(n)]
        status = "in L" if rec["order"] == 1 else ("obstructed" if rec["obstructed_by"] else "open")
        m, c, f = style[status]
        bx.plot(n, float(Fr(rec["N_D3"])), marker=m, color=c, mfc=f, ms=6, mew=1.2, ls="none",
                label=status if status not in seen else None)
        seen.add(status)
    bx.annotate("paper point n = 3", (3, 43), xytext=(10, 6), textcoords="offset points", fontsize=7,
                va="bottom")
    bx.set_ylim(5, 50)
    bx.set_xlabel("number of families n  (G_n = (n/3) G)")
    bx.set_ylabel("N_D3 = chi/24 - G_n^2/2")
    bx.set_xticks(range(0, 19, 3))
    bx.legend(frameon=False, fontsize=7, loc="lower left")
    bx.text(0.0, 1.02, "b", transform=bx.transAxes, fontsize=10, fontweight="bold")
    fig.tight_layout()
    for ext, kw in (("pdf", {"metadata": {"CreationDate": None}}), ("png", {"dpi": 300})):
        fig.savefig(HERE / f"fig_row43_obstruction.{ext}", **kw)


if __name__ == "__main__":
    main()
