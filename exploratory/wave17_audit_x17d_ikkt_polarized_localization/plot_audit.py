"""X17D figure: (a) sector-level agreement of Track 17D's two rules with this audit's trapezoid table;
(b) which detectors catch each injected common-mode mutation.  Arial only, no mathtext, 300 dpi PNG + PDF.
Reads results/comparison.json and results/mutations.json; writes audit_overview.png / audit_overview.pdf.
"""
from __future__ import annotations

import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))

def load_json(path):
    with open(path) as fh:
        return json.load(fh)

plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42, "axes.unicode_minus": False,
                     "text.usetex": False, "font.size": 8})


SHORT = {"M1_J_range_upper_plus1_shared": "M1 J range +1 (shared)",
         "M2_exponent_swap_3_1": "M2 exponents 3 and 1 swapped",
         "M3_h_without_1_over_a": "M3 h(a) without 1/a",
         "M4_kfactorial_for_prod_n_factorial_in_coefficient": "M4 k! in place of prod n_a!",
         "M5_jacobian_8_once_not_per_modulus": "M5 extra Jacobian 8^(k-2)",
         "M6_chamber_reflection_factor_dropped": "M6 reflection factor dropped",
         "M7_pair_uses_2J_for_J": "M7 pair factor uses 2J for J",
         "M8_Q_weight_mean_not_product": "M8 Q weight (Na+Nb)/2N"}


def exp_label(v, _pos=None):
    return "1e" + str(int(round(math.log10(v)))) if v > 0 else "0"


def main():
    comp = load_json(os.path.join(HERE, "results", "comparison.json"))
    muts = load_json(os.path.join(HERE, "results", "mutations.json"))["results"]
    rows = [e for e in comp["sectors"] if e["k"] > 1]
    floor = 1e-16
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw={"width_ratios": [1.35, 1]})
    xs = list(range(len(rows)))
    ax.scatter(xs, [max(e["rel_dev_z_gauss"], floor) for e in rows], s=14, marker="o", color="#1f4e79",
               label="17D tensor Gauss-Legendre")
    ax.scatter(xs, [max(e["rel_dev_z_adaptive"], floor) for e in rows], s=14, marker="^", color="#c55a11",
               label="17D adaptive cubature")
    ax.scatter(xs, [max(e["audit_step_change"], floor) for e in rows], s=12, marker="_", color="#555555",
               label="audit step x1.25 change")
    ax.set_yscale("log")
    ax.set_ylim(1e-15, 1e-5)
    ax.yaxis.set_major_locator(FixedLocator([10.0 ** p for p in range(-15, -4, 2)]))
    ax.yaxis.set_major_formatter(FuncFormatter(exp_label))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xticks(xs)
    ax.set_xticklabels([f"N{e['N']} {e['sector']} \u03a9={e['omega']:g}" for e in rows], rotation=90, fontsize=5.5)
    ax.set_ylabel("relative deviation of sector Z from audit")
    ax.set_title("(a) sector agreement, multi-modulus sectors", fontsize=8)
    ax.legend(loc="upper left", fontsize=6, frameon=False)
    ax.grid(axis="y", color="#dddddd", lw=0.5)
    names = [n for n in muts if n != "M0_baseline"]
    cols = [("D1 17D two-rule gap > 1%", lambda r: r.get("D1_flags_at_1pct")),
            ("D2 17D N=2 anchors", lambda r: (not r["D2_anchor_passed"]) if "D2_anchor_passed" in r else None),
            ("D3 17D exact residues", lambda r: None if "D3_N3_pass" not in r else
             (not r["D3_N3_pass"]) or (r.get("D3_N4_pass") is False)),
            ("D4 audit trapezoid 1e-6", lambda r: r.get("D4_flags_at_1e-6"))]
    for i, n in enumerate(names):
        for j, (_, fn) in enumerate(cols):
            v = fn(muts[n])
            color = "#2e7d32" if v else ("#c62828" if v is False else "#9e9e9e")
            text = "caught" if v else ("missed" if v is False else "n/a")
            bx.add_patch(plt.Rectangle((j, len(names) - 1 - i), 0.96, 0.92, color=color))
            bx.text(j + 0.48, len(names) - 1 - i + 0.46, text, ha="center", va="center", color="white", fontsize=6.5)
    bx.set_xlim(0, len(cols))
    bx.set_ylim(0, len(names))
    bx.set_xticks([j + 0.48 for j in range(len(cols))])
    bx.set_xticklabels([c[0] for c in cols], rotation=30, ha="right", fontsize=6)
    bx.set_yticks([len(names) - 1 - i + 0.46 for i in range(len(names))])
    bx.set_yticklabels([SHORT[n] for n in names], fontsize=6)
    bx.tick_params(length=0)
    for s in bx.spines.values():
        s.set_visible(False)
    bx.set_title("(b) injected mutations vs detectors", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "audit_overview.png"), dpi=300)
    fig.savefig(os.path.join(HERE, "audit_overview.pdf"))


if __name__ == "__main__":
    main()
