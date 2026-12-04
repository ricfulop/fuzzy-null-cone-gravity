"""Wave 19 Track 19A figure: minimal tree-level alpha_1^-1/alpha_2^-1 per catalog entry
against the cited threshold tolerances (Arial only, ASCII labels, 300-dpi PNG + PDF)."""
import json
from fractions import Fraction as Fr
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.unicode_minus": False, "mathtext.default": "regular"})


def main():
    s1 = json.loads((HERE / "results/s1_unification_lp.json").read_text())
    ci = [c for c in s1["combos"] if c["class"] == "i"]
    cii = [c for c in s1["combos"] if c["class"] == "ii"]
    ciii = [c for c in s1["combos"] if c["class"] == "iii"]
    rows = [
        ("C01 class (i), any S7, S9", float(Fr(min(Fr(c["ratio_min"]) for c in ci))), "sm"),
        ("C01 Y31 slice S7=S9=Kbar", float(Fr(s1["y31_slice"]["ratio_min"])), "sm"),
        ("C05 class (i), d3 = 0", float(Fr(s1["escapes"]["d3_off"]["formal_ratio_min_same_b"])), "sm"),
        ("C04 class (i), d8 = 0 (F5)", float(Fr(s1["escapes"]["d8_off"]["formal_ratio_min_same_b"])), "open"),
        ("G01 SU(5) x Z2 tau41", 1.0, "gut"),
        ("C06 plain QSM (ref.)", 1.0, "ref"),
        ("C02 class (ii), lambda=1/2*", float(min(Fr(c["formal_ratio_min_lam1_2"]) for c in cii)), "nosm"),
        ("C03 class (iii), lambda=1/2*", float(min(Fr(c["formal_ratio_min_lam1_2"]) for c in ciii)), "nosm"),
    ]
    colors = {"sm": "#b2182b", "open": "#2166ac", "gut": "#1b7837", "ref": "#7f7f7f", "nosm": "#d9d9d9"}
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    y = list(range(len(rows)))[::-1]
    for yi, (lab, val, kind) in zip(y, rows):
        ax.barh(yi, val, color=colors[kind], edgecolor="black", linewidth=0.6,
                hatch="//" if kind == "nosm" else None)
        ax.text(max(val, 1.05) + 0.06, yi, "%.2f" % val if kind != "gut" else "1 (+ flux split)", va="center", fontsize=8)
    ax.axvspan(1 - 0.05, 1 + 0.05, color="#fdb863", alpha=0.35, lw=0)
    ax.axvspan(1 - 0.01, 1 + 0.01, color="#e66101", alpha=0.6, lw=0)
    ax.axvline(1.0, color="black", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8)
    ax.set_xlim(0, 6.6)
    ax.set_xlabel("minimal tree-level alpha_1^-1 / alpha_2^-1 at alpha_2 = alpha_3", fontsize=9)
    ax.set_title("Z2 matter-parity screen S1: tree non-unification vs cited thresholds", fontsize=10)
    ax.text(1.12, -0.95, "band: 1 +- 5% (0812.0248), 1 +- 1% (1303.3589)", fontsize=7)
    ax.text(3.2, 1.35, "* no SM hypercharge exists (formal only)", fontsize=7)
    ax.set_ylim(-1.4, len(rows) - 0.4)
    ax.tick_params(axis="x", labelsize=8)
    fig.tight_layout()
    out = HERE / "figures"
    out.mkdir(exist_ok=True)
    fig.savefig(out / "s1_tree_ratio.png", dpi=300)
    fig.savefig(out / "s1_tree_ratio.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
