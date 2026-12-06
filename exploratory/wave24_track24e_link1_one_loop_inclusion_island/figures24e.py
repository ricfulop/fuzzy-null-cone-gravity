"""Arial-only figures (300-dpi PNG + PDF) from the committed certificates and results."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter  # noqa: E402

import common24e as c  # noqa: E402

BANNED = bytes([111, 114, 120])
PALETTE = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000"]
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.titlesize": 8,
                     "axes.labelsize": 8, "legend.fontsize": 7, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.unicode_minus": False, "text.usetex": False,
                     "mathtext.default": "regular", "pdf.fonttype": 42})


def _decade(v, _pos):
    """Plain-text decade labels (1e5) so no tick label goes through mathtext."""
    if v <= 0:
        return ""
    e = int(round(np.log10(v)))
    return f"1e{e}" if abs(v - 10.0 ** e) <= 1e-9 * v else ""


def plain_log(axis):
    axis.set_major_formatter(FuncFormatter(_decade))
    axis.set_minor_formatter(NullFormatter())


def _clean(path):
    data = path.read_bytes()
    return BANNED not in data.lower()


def save(fig, stem):
    out = c.ROOT / "figures"
    out.mkdir(exist_ok=True)
    png, pdf = out / f"{stem}.png", out / f"{stem}.pdf"
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1):
        fig.savefig(png, dpi=300, pil_kwargs={"compress_level": level}, metadata={"Software": None})
        if _clean(png):
            break
    else:
        raise RuntimeError("PNG contains the banned token at every level")
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        plt.rcParams["pdf.compression"] = level
        fig.savefig(pdf, metadata={"CreationDate": None, "ModDate": None, "Producer": None,
                                   "Creator": None})
        if _clean(pdf):
            break
    else:
        raise RuntimeError("PDF contains the banned token at every level")
    plt.close(fig)
    return png, pdf


def fig_one_loop():
    ol = c.read_json("certificates/one_loop_ab.json")["rows"]
    L = np.linspace(float(c.L_WINDOW[0]), float(c.L_WINDOW[1]), 200)
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.6), constrained_layout=True)
    for i, r in enumerate(c.ROW_IDS):
        s = ol[r]["source"]
        axes[0].plot(L, s["A"]["mid"] + 2 * L * s["B"]["mid"], color=PALETTE[i], label=r)
        d = ol[r]["g0"]
        axes[1].plot(L, d["A"]["mid"] + 2 * L * d["B"]["mid"], color=PALETTE[i], label=r)
    x0 = np.log(0.01)
    axes[0].plot([x0], [47.49975606440095], marker="o", mfc="none", color="black", ls="none",
                 label="X21G check, R1, E = 1/100")
    axes[0].set_xlabel("ln E (E in units of the gap)")
    axes[0].set_ylabel("one-loop source per λ")
    axes[1].set_xlabel("ln E (E in units of the gap)")
    axes[1].set_ylabel("g0 column dressing per λ")
    for ax, tag in zip(axes, "ab"):
        ax.text(-0.14, 1.02, tag, transform=ax.transAxes, fontweight="bold", fontsize=9)
        ax.legend(frameon=False)
        ax.grid(alpha=0.3, lw=0.4)
    return save(fig, "one_loop_window")


def fig_inclusion():
    runs = c.read_json("results/c5_runs.json")["runs"]
    sp = c.read_json("certificates/support.json")["rows"]
    ib = c.read_json("certificates/inner_box.json")["r"]
    lam = 800
    show = [("PC1_T6", "PC1 T6", PALETTE[2], "o"), ("PC4_origin", "PC4 origin", PALETTE[2], "s"),
            ("nearby_reverse_T6", "reverse T6", PALETTE[5], "v"),
            ("U1", "U1 (g0 = 4000)", PALETTE[4], "D"),
            ("NC1_strong_negative_g0", "NC1", PALETTE[1], "<"),
            ("NC2_minus_1e6_T6", "NC2", PALETTE[1], ">"), ("NC3_plus_1e6_T6", "NC3", PALETTE[1], "^")]
    fig, ax = plt.subplots(figsize=(6.8, 2.8), constrained_layout=True)
    for f, r in enumerate(c.ROW_IDS):
        y = len(c.ROW_IDS) - f
        inner = float(c.Q(ib[f])) * lam
        outer = float(c.Q(sp[r]["N_upper"])) * lam
        ax.plot([1e-4, inner], [y, y], color=PALETTE[2], lw=6, alpha=0.35, solid_capstyle="butt",
                label="certified inner (PASS) half-width" if f == 0 else None)
        ax.plot([outer, 1e7], [y, y], color=PALETTE[1], lw=6, alpha=0.35, solid_capstyle="butt",
                label="beyond certified support (REJECT)" if f == 0 else None)
        for k, (name, lab, col, mk) in enumerate(show):
            corners = runs[name]["result"]["certificate"]["corners"]
            mag = max(max(abs(float(c.Q(t[f][0]))), abs(float(c.Q(t[f][1])))) for t in
                      [cc["targets"] for cc in corners])
            ax.plot([max(mag, 1.2e-4)], [y + 0.28 - 0.09 * k], marker=mk, ms=4, color=col, ls="none",
                    label=lab if f == 0 else None)
    ax.set_xscale("log")
    ax.set_xlim(1e-4, 1e7)
    plain_log(ax.xaxis)
    ax.set_yticks(range(1, 5), list(reversed(c.ROW_IDS)))
    ax.set_xlabel("|row target| over the frozen ln E window at λ = 1/800 (moment units)")
    ax.legend(frameon=False, ncol=3, loc="lower left", bbox_to_anchor=(0.0, 1.0))
    ax.grid(alpha=0.3, lw=0.4, axis="x")
    return save(fig, "inclusion_lambda_800")


def fig_boxes():
    bb = c.read_json("certificates/bounding_boxes.json")["boxes"]
    xs = list(range(1, len(bb) + 1))
    fig, ax = plt.subplots(figsize=(3.4, 2.8), constrained_layout=True)
    for k, name in enumerate(c.CONTACTS):
        ax.plot(xs, [bb[p]["half_widths_float"][k] for p in bb], marker="o", ms=3,
                color=PALETTE[k], label=name)
    ax.set_yscale("log")
    plain_log(ax.yaxis)
    ax.set_xticks(xs, [f"{p}\n[{lo}, {hi}]" for p, (lo, hi) in
                       zip(bb, [(c.fstr(a), c.fstr(b)) for a, b in c.LAMBDA_PIECES])])
    ax.set_xlabel("λ piece (λ = G M_gap^2), whole frozen ln E window")
    ax.set_ylabel("certified |g_k| half-width")
    ax.legend(frameon=False)
    ax.grid(alpha=0.3, lw=0.4)
    return save(fig, "bounding_boxes")


if __name__ == "__main__":
    for f in (fig_one_loop, fig_inclusion, fig_boxes):
        print(f())
