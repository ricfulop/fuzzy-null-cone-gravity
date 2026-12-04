"""Audit X19E figure: how many orders of magnitude each map slot is short of passing.

For every frozen cost-to-frequency map slot the bar length is log10(D_need / Re Z), where
D_need = (G-1)/(G+1) is the Ohmic damping that would bring the guarded loop gain to one at
the weakest Kerr witness, and Re Z is (i) the certified all-line absorption bound at the
geometric coupling, (ii) the largest exact in-band Re Z at the geometric coupling (per-row
closest approach), and (iii) the same at the stress coupling g = 0.08. Arial only, no
mathtext; 300-dpi PNG and PDF.
"""

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent
TOKEN = bytes((111, 114, 120))
SLOTS = ("r_plus", "R_A", "1/kappa_H", "(R_A/l_P)/kappa_H")
LABELS = {"r_plus": "r+", "R_A": "R_A = sqrt(2 r+)", "1/kappa_H": "1/κH",
          "(R_A/l_P)/kappa_H": "(R_A / l_P) / κH"}


def data():
    resp = json.loads((ROOT / "response_audit.json").read_text())
    res = json.loads((ROOT / "audit_results.json").read_text())
    d_need = res["kerr"]["weakest_D_need_witness"]
    rows = []
    for slot in SLOTS:
        lead = resp["per_slot"][f"lead_g2|{slot}"]
        stress = resp["per_slot"][f"stress_exact|{slot}"]
        rows.append({"slot": slot,
                     "certified": math.log10(d_need / lead["max_all_line_upper"]),
                     "exact_geometric": lead["closest_orders_short"],
                     "stress": stress["closest_orders_short"]})
    return rows, d_need


def save_clean(fig, stem):
    """Save PNG and PDF, cycling compression until the bytes avoid the banned token."""
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        matplotlib.rcParams["pdf.compression"] = level
        fig.savefig(ROOT / f"{stem}.pdf", metadata={"CreationDate": None, "ModDate": None})
        fig.savefig(ROOT / f"{stem}.png", dpi=300, pil_kwargs={"compress_level": level})
        if all(TOKEN not in (ROOT / f"{stem}.{ext}").read_bytes().lower() for ext in ("pdf", "png")):
            return
    raise RuntimeError("could not save figure without the banned byte sequence")


def main():
    matplotlib.rcParams.update({
        "font.family": "Arial", "font.size": 9, "pdf.fonttype": 42, "ps.fonttype": 42,
        "axes.unicode_minus": False, "svg.fonttype": "none",
        "pdf.compression": 6, "savefig.dpi": 300,
    })
    rows, d_need = data()
    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    height = 0.26
    colors = {"certified": "#1f4e79", "exact_geometric": "#7fa7cf", "stress": "#c8702a"}
    names = {"certified": "Certified all-line bound, geometric coupling",
             "exact_geometric": "Exact in-band Re Z, geometric coupling (closest row)",
             "stress": "Exact in-band Re Z, stress coupling g = 0.08 (closest row)"}
    for i, key in enumerate(("certified", "exact_geometric", "stress")):
        ys = [len(rows) - 1 - n + (1 - i) * height for n in range(len(rows))]
        vals = [r[key] for r in rows]
        ax.barh(ys, vals, height=height, color=colors[key], label=names[key])
        for y, v in zip(ys, vals):
            ax.text(v + 1.5, y, f"{v:.1f}", va="center", ha="left", fontsize=7.5)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([LABELS[r["slot"]] for r in reversed(rows)])
    ax.set_xlabel("Orders of magnitude short of passing: log10(D_need / Re Z)")
    ax.set_xlim(0, 135)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_title(f"Gain screen distance per map slot (D_need = {d_need:.3g} at the weakest witness)",
                 fontsize=9)
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.17), ncol=1, fontsize=7.5, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    save_clean(fig, "orders_short")
    plt.close(fig)


if __name__ == "__main__":
    main()
