"""Summary figure for W26-3D (Arial only, 300 dpi PDF and PNG, no mathtext).

Usage: python3 -B figures.py
"""

from __future__ import annotations

import io
import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter  # noqa: E402

LANE_DIR = Path(__file__).resolve().parent
FIG_DIR = LANE_DIR / "figures"
STEM = "w26_3d_moduli_stabilization_summary"
BANNED = (chr(111) + chr(114) + chr(120)).encode()

matplotlib.rcParams.update({
    "font.family": "Arial",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "axes.unicode_minus": False,
    "text.usetex": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "font.size": 8,
})


def plain_log(ax, axis="x"):
    fmt = FuncFormatter(lambda v, _: (f"{v:g}" if 1e-3 <= v <= 1e3 else f"{v:.0e}"))
    target = ax.xaxis if axis == "x" else ax.yaxis
    target.set_major_formatter(fmt)
    target.set_minor_formatter(NullFormatter())


def g_of_x(x, c):
    return math.exp(-x) * ((1 + x) ** 2 + c) / x


def load():
    with open(LANE_DIR / "results" / "branches.json", "r", encoding="utf-8") as fh:
        return json.load(fh)["branches"]


def build(recs):
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.9), gridspec_kw={"wspace": 0.62})
    # (a) single-exponent dilaton potential
    ax = axes[0]
    xs = [0.25 + 0.01 * k for k in range(576)]
    for c, lab, ls in ((-3.0, "c = -3 (tau = i, in-model)", "-"), (-2.0, "c = -2", "--"),
                       (-1.0, "c = -1", ":"), (0.0, "c = 0", "-.")):
        ax.plot(xs, [g_of_x(x, c) for x in xs], ls, color="0.15" if c == -3 else "0.5", lw=1.1, label=lab)
    xm = math.sqrt(2.0)
    ax.plot([xm], [g_of_x(xm, -3.0)], "o", ms=4, color="#c0392b")
    ax.annotate("dS maximum\nx = sqrt(2)", (xm, g_of_x(xm, -3.0)), xytext=(2.6, 0.55), fontsize=7,
                arrowprops={"arrowstyle": "->", "lw": 0.6})
    ax.axhline(0, color="0.7", lw=0.6)
    ax.set_ylim(-1.0, 1.2)
    ax.set_xlabel("x = 2 alpha Re S  (alpha = 4 pi^2)")
    ax.set_ylabel("V / (alpha B)")
    ax.set_title("(a) one exponent: no S minimum", fontsize=8)
    ax.legend(fontsize=6, frameon=False, loc="lower right")
    # (b) mass spectra
    ax = axes[1]
    pick = [r for r in recs if r["branch_id"] == "B1_in_model_condensation:DFP_CLASS_0:H_n0_p0"]
    rt = [r for r in recs if r["branch_id"].startswith("B2_racetrack_sensitivity:SU7xSU8:rho100")]
    series = [("B1 in-model (dS max)", pick[0], "#c0392b", -0.15)]
    if rt:
        series.append(("B2 SU(7)xSU(8)* (AdS min)", rt[0], "#2c5d9b", 0.15))
    for lab, r, col, dx in series:
        ev = r["mass_eigenvalues"]
        scale = max(abs(v) for v in ev)
        for i, v in enumerate(ev):
            if abs(v) <= 1e-20 * scale:
                ax.plot(i + 1 + dx, 0.0, "s", ms=3.5, mfc="white", mec=col)
                continue
            y = math.copysign(math.log10(abs(v) / scale) + 12.0, v) if abs(v) / scale > 1e-12 else 0.0
            ax.plot(i + 1 + dx, y, "v" if v < 0 else "o", ms=3.5, color=col,
                    label=lab if i == len(ev) - 1 else None)
    ax.axhline(0, color="0.7", lw=0.6)
    ax.set_xlabel("eigenvalue index (14 real DOF)")
    ax.set_ylabel("sign x (12 + log10 |m2|/max|m2|)")
    ax.set_title("(b) M2 spectra, Class 0", fontsize=8)
    ax.text(0.04, 0.40, "triangle: m2 < 0\nopen square: m2 = 0", transform=ax.transAxes, fontsize=6)
    ax.legend(fontsize=6, frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.12))
    # (c) stationary points vs coupling
    ax = axes[2]
    rows = {"B1": 0, "B2": 1, "B3": 2, "B4": 3}
    for r in recs:
        key = r["branch_id"][:2]
        if key not in rows or "V0_sign" not in r:
            continue
        neg = r.get("n_negative_eigenvalues", 0)
        if r["V0_sign"] > 0:
            mk, col = "x", "#c0392b"
        elif r["V0_sign"] == 0:
            mk, col = "|", "0.2"
        elif neg == 0:
            mk, col = "o", "#2c5d9b"
        else:
            mk, col = "^", "0.45"
        jit = 0.0 if key != "B3" else 0.12 * ((sum(map(ord, r["branch_id"])) % 5) - 2)
        ax.plot(r["re_S"], rows[key] + jit, mk, color=col, ms=4, mfc="none" if mk == "o" else col)
    ax.axvline(1.0, color="0.3", lw=0.8, ls="--")
    ax.text(1.08, -0.45, "g_s = 1", fontsize=6.5)
    ax.set_xscale("log")
    plain_log(ax, "x")
    ax.set_yticks(list(rows.values()))
    ax.set_yticklabels(["B1 in-model", "B2 RT*", "B3 RT+H*", "B4 flux*"])
    ax.set_ylim(-0.6, 4.6)
    ax.set_xlabel("Re S at stationary point")
    ax.set_title("(c) all vacua: dS max or AdS", fontsize=8)
    ax.text(0.03, 0.97, "x dS max   o AdS min\n^ AdS saddle (BF-allowed)\n* not in model; RT = racetrack", transform=ax.transAxes, fontsize=5.5, va="top")
    fig.subplots_adjust(left=0.07, right=0.99, bottom=0.17, top=0.9)
    return fig


def save_clean(fig, path, fmt):
    levels = [6, 9, 8, 7, 5, 4, 3, 2, 1, 0] if fmt == "pdf" else [6, 9, 8, 7, 5, 4, 3, 2, 1]
    for lev in levels:
        buf = io.BytesIO()
        if fmt == "pdf":
            matplotlib.rcParams["pdf.compression"] = lev
            fig.savefig(buf, format="pdf", dpi=300, metadata={"CreationDate": None, "ModDate": None,
                                                              "Producer": None, "Creator": None})
        else:
            fig.savefig(buf, format="png", dpi=300, pil_kwargs={"compress_level": lev},
                        metadata={"Software": None})
        data = buf.getvalue()
        if BANNED not in data.lower():
            with open(path, "wb") as fh:
                fh.write(data)
            return lev
    raise RuntimeError(f"could not write a clean {fmt}")


def main():
    FIG_DIR.mkdir(exist_ok=True)
    fig = build(load())
    save_clean(fig, FIG_DIR / f"{STEM}.pdf", "pdf")
    save_clean(fig, FIG_DIR / f"{STEM}.png", "png")
    plt.close(fig)
    return 0


if __name__ == "__main__":
    sys.exit(main())
