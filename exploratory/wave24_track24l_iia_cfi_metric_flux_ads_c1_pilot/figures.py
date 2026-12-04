"""Figures for Track 24L (Arial only, no mathtext). Reads spectrum.json and control.json."""
import io
import common
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator

matplotlib.rcParams.update({
    "font.family": "Arial", "font.sans-serif": ["Arial"], "mathtext.default": "regular",
    "axes.unicode_minus": False, "pdf.fonttype": 42, "ps.fonttype": 42, "text.usetex": False,
    "axes.spines.top": False, "axes.spines.right": False, "font.size": 9,
})
BANNED = bytes([111, 114, 120])
INK = "#222222"
BLUE = "#2E6FBA"
RED = "#C8412B"
GREY = "#8A8A8A"


def clean(b):
    return BANNED not in b.lower()


def save(fig, stem):
    for kind in ("png", "pdf"):
        ok = False
        for level in range(9, -1, -1):
            buf = io.BytesIO()
            if kind == "png":
                fig.savefig(buf, format="png", dpi=300, pil_kwargs={"compress_level": level},
                            metadata={"Software": None})
            else:
                matplotlib.rcParams["pdf.compression"] = level
                fig.savefig(buf, format="pdf", metadata={"Creator": None, "Producer": None, "CreationDate": None})
            data = buf.getvalue()
            if clean(data):
                ok = True
                break
        if not ok:
            raise RuntimeError("banned bytes in " + stem + "." + kind)
        with open(common.path(stem + "." + kind), "wb") as f:
            f.write(data)
    plt.close(fig)


def log_ticks(ax, axis, vals):
    loc = FixedLocator(vals)
    fmt = FixedFormatter([("%g" % v) for v in vals])
    if axis == "x":
        ax.xaxis.set_major_locator(loc); ax.xaxis.set_major_formatter(fmt); ax.xaxis.set_minor_locator(NullLocator())
    else:
        ax.yaxis.set_major_locator(loc); ax.yaxis.set_major_formatter(fmt); ax.yaxis.set_minor_locator(NullLocator())


def fig_spectrum():
    sp = common.load_json("spectrum.json")
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    hs = [r["h"] for r in sp["per_h"]]
    for k, r in enumerate(sp["per_h"]):
        ms = [float(x) for x in r["m2L2"]]
        nz = [m for m in ms if abs(m) > 1e-20]
        ax.scatter([r["h"]] * len(nz), nz, s=10, color=BLUE, zorder=3, linewidths=0,
                   label="massive modes" if k == 0 else None)
        ax.scatter([r["h"]], [0.0], s=22, color=RED, zorder=4, marker="D", linewidths=0,
                   label="exact zero mode z0, (Im S, Im U) ~ (1, -4, -4, -4)" if k == 0 else None)
    ax.axhline(-2.25, color=INK, lw=0.8, ls="--", label="BF bound, m²L² = -9/4")
    ax.axhline(0.0, color=GREY, lw=0.5)
    ax.legend(frameon=False, fontsize=8, loc="center", bbox_to_anchor=(0.5, 0.47))
    ax.set_xscale("log")
    log_ticks(ax, "x", hs)
    ax.set_xlabel("flux parameter h  (h0 = -12 h, q = h - 2)")
    ax.set_ylabel("m²L²  (14 real closed-string modes)")
    ax.set_ylim(-3.6, 33)
    ax.set_title("CFI 6.2 SUSY AdS spectrum: BF-stable, one massless axion at every h", fontsize=9, loc="left")
    fig.tight_layout()
    save(fig, "fig_spectrum")


def fig_control():
    c = common.load_json("control.json")
    rows = c["per_h"]
    hs = [r["h"] for r in rows]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 3.4))
    a1.plot(hs, [float(r["m_KK2_L2"]) for r in rows], color=BLUE, marker="o", ms=3.5, lw=1.2, label="spin-2 KK upper bound")
    a1.axhline(4.0, color=RED, lw=0.9, ls="--")
    a1.axhline(100.0, color=INK, lw=0.9, ls=":")
    a1.text(4.2, 5.0, "supremum 4 over the whole flux family", fontsize=7.5, color=RED)
    a1.text(4.2, 120, "frozen threshold 100", fontsize=7.5, color=INK)
    a1.set_xscale("log"); a1.set_yscale("log")
    log_ticks(a1, "x", [4, 8, 16, 32, 96, 192])
    log_ticks(a1, "y", [1, 2, 4, 10, 30, 100, 300])
    a1.set_ylim(1, 400)
    a1.set_xlabel("h")
    a1.set_ylabel("m_KK² L²")
    a1.set_title("KK versus AdS: no separation", fontsize=9, loc="left")
    a2.plot(hs, [float(r["g_s"]) for r in rows], color=BLUE, marker="o", ms=3.5, lw=1.2, label="g_s")
    a2.plot(hs, [float(r["alphaprime_R6_over_6"]) for r in rows], color=RED, marker="s", ms=3.5, lw=1.2, label="α' R6 / 6")
    a2.axhline(0.3, color=BLUE, lw=0.8, ls=":")
    a2.axhline(0.1, color=RED, lw=0.8, ls=":")
    a2.set_xscale("log"); a2.set_yscale("log")
    log_ticks(a2, "x", [4, 8, 16, 32, 96, 192])
    log_ticks(a2, "y", [0.01, 0.03, 0.1, 0.3, 1, 3])
    a2.set_ylim(0.01, 4)
    a2.set_xlabel("h")
    a2.set_title("coupling and curvature (pass at h >= 96)", fontsize=9, loc="left")
    a2.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    save(fig, "fig_control")


if __name__ == "__main__":
    fig_spectrum()
    fig_control()
