"""Figures for the X16F audit: Arial only, 300-dpi PNG + PDF, no mathtext."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, NullLocator

from audit_common import HERE, load

plt.rcParams.update({"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.unicode_minus": False, "text.usetex": False, "axes.spines.top": False,
                     "axes.spines.right": False, "mathtext.default": "regular"})
FIG = HERE / "figures"
BLUE, ORANGE, GREY, RED = "#2b6cb0", "#dd6b20", "#718096", "#c53030"


def plain_log(ax, ticks):
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_minor_formatter(NullFormatter())


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def echo_figure():
    r = load("echo_audit_results.json")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4), gridspec_kw={"width_ratios": [1.15, 1]})
    ax = axes[0]
    rows = []
    for ev, tag in (("GW150914", "GW150914"), ("GW190519_153544", "GW190519")):
        e = r[ev]
        d = e["domains"]
        rows += [(f"{tag}: 16F nominal (gated on-source, ungated slides)", e["replicate"]["rank_gated_vs_ungated_bg_4096"]["p"], RED),
                 (f"{tag}: gate on raw strain, gate-matched slides", d["raw"]["gated_vs_gate_matched_bg"]["p"], BLUE),
                 (f"{tag}: gate after whitening, gate-matched slides", d["whitened"]["gated_vs_gate_matched_bg"]["p"], BLUE),
                 (f"{tag}: lines notched, gate-matched slides", d["notched"]["gated_vs_gate_matched_bg"]["p"], BLUE),
                 (f"{tag}: no gate, ungated slides", d["raw"]["ungated_vs_ungated_bg"]["p"], GREY)]
        rd = e.get("ringdown_subtraction", {}).get("variants", {}).get("1.0")
        if rd:
            rows.append((f"{tag}: IMR ringdown subtracted, no gate", rd["raw"]["ungated_rank"]["p"], ORANGE))
    y = list(range(len(rows)))[::-1]
    for yy, (label, p, col) in zip(y, rows):
        ax.plot([p], [yy], "o", color=col, ms=5)
    ax.set_yticks(y)
    ax.set_yticklabels([lab for lab, _, _ in rows], fontsize=6.5)
    plain_log(ax, [0.001, 0.01, 0.1, 1.0])
    ax.set_xlim(0.001, 1.0)
    ax.set_ylim(-0.8, len(rows) - 0.2)
    for ev, col, tag in (("GW150914", BLUE, "GW150914"), ("GW190519_153544", GREY, "GW190519")):
        e = r[ev]["independence"]
        ax.axvline(e["min_resolvable_p"], color=col, lw=0.8, ls=":")
        ax.text(e["min_resolvable_p"] * 0.93, -0.6, f"{tag} floor 1/(N+1), N = {e['independent_per_detector']}",
                rotation=90, fontsize=5.5, color=col, ha="right", va="bottom")
    ax.axvline(0.0027, color=RED, lw=0.8, ls="--")
    ax.text(0.0025, -0.6, "dossier threshold 0.0027", rotation=90, fontsize=5.5, color=RED, ha="right", va="bottom")
    ax.set_xlabel("slide rank p (log scale)")
    ax.set_title("a  Rank by background construction", loc="left", fontsize=9, fontweight="bold")

    ax = axes[1]
    scan = r["GW150914"]["gate_width_scan"]
    labels = []
    for i, kind in enumerate(("raw", "whitened")):
        pts = [s for s in scan if s["domain"] == kind]
        xs = [s["on"] for s in pts]
        ps = [s["gate_matched_rank"]["p"] for s in pts]
        ax.plot(xs, ps, "o" if kind == "raw" else "s", color=(BLUE, ORANGE)[i], ms=4,
                label=("gate on raw strain" if kind == "raw" else "gate after whitening"))
        if kind == "raw":
            labels = [(s["on"], s["gate_matched_rank"]["p"]) for s in pts
                      if (s["inner_s"], s["ramp_s"]) == (0.12, 0.12)]
    for xv, pv in labels:
        ax.plot([xv], [pv], "*", color=RED, ms=9, zorder=0)
        ax.annotate("16F gate 0.12/0.12 s", (xv, pv), textcoords="offset points", xytext=(-10, -12), fontsize=6,
                    color=RED)
    ax.axhline(0.05, color=GREY, lw=0.8, ls=":")
    ax.set_xlabel("on-source statistic (GW150914)")
    ax.set_ylabel("gate-matched slide p")
    ax.set_ylim(0, 1)
    ax.legend(fontsize=6.5, frameon=False, loc="upper right")
    ax.set_title("b  GW150914 gate-width scan (7 widths)", loc="left", fontsize=9, fontweight="bold")
    fig.tight_layout()
    save(fig, "echo_gate_artefact")


def cosmo_figure():
    cal = load("cosmo_calibration_results.json")
    fits = load("cosmo_fit_results.json")
    comp = load("cosmo_compressed_results.json")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3))
    ax = axes[0]
    bars = []
    for sn, tag in (("DES-SN5YR", "DES"), ("Pantheon+", "P+")):
        bars += [(f"{tag} BAO+SN+BBN, no CMB", comp[f"{sn}|none_BBN"]["Q"], GREY),
                 (f"{tag} + compressed CMB (this audit)", comp[f"{sn}|compressed"]["Q"], ORANGE),
                 (f"{tag} + plik-lite TTTEEE + low-l", fits[f"{sn}|TTTEEE|AL_free=False|wave15|acc=1.0"]["Q"], BLUE)]
        for key, lab in ((f"{sn}|TT|AL_free=False|wave15|acc=1.0", "TT only + low-l"),
                         (f"{sn}|TTTEEE|AL_free=True|wave15|acc=1.0", "TTTEEE, A_L free")):
            if key in fits:
                bars.append((f"{tag} {lab}", fits[key]["Q"], "#4a5568"))
    y = list(range(len(bars)))[::-1]
    ax.barh(y, [b[1] for b in bars], color=[b[2] for b in bars], height=0.65)
    for yy, (_, q, _) in zip(y, bars):
        ax.text(q + 0.2, yy, f"{q:.2f}", va="center", fontsize=6.5)
    ax.set_yticks(y)
    ax.set_yticklabels([b[0] for b in bars], fontsize=6.5)
    ax.set_xlim(0, 1.18 * max(b[1] for b in bars))
    ax.set_xlabel("Q = chi2(non-phantom) - chi2(CPL)")
    ax.set_title("a  What carries Q", loc="left", fontsize=9, fontweight="bold")

    ax = axes[1]
    rows = []
    for sn, tag, col in (("DES-SN5YR", "DES", BLUE), ("Pantheon+", "P+", ORANGE)):
        c = cal[sn]
        rows.append((f"{tag} chi-bar2, Lambda corner", c["chibar2_p_corner"]["Q_exact"], None, col, "s"))
        for name, v in c["nulls"].items():
            rows.append((f"{tag} nonlinear null: {name}", v["Q_exact"]["p"], v["Q_exact"]["p95"], col, "o"))
    y = list(range(len(rows)))[::-1]
    for yy, (lab, p, ci, col, mk) in zip(y, rows):
        if ci is not None:
            ax.plot(ci, [yy, yy], "-", color=col, lw=1.0)
        ax.plot([p], [yy], mk, color=col, ms=4.5)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=6)
    plain_log(ax, [0.0001, 0.001, 0.01, 0.1])
    ax.set_xlim(2e-5, 0.3)
    ax.axvline(0.00135, color=RED, lw=0.8, ls="--")
    ax.text(0.0014, y[0] + 0.3, "3 sigma one-sided", fontsize=6, color=RED)
    ax.set_xlabel("calibrated p for the observed Q (log scale)")
    ax.set_title("b  Null calibration", loc="left", fontsize=9, fontweight="bold")
    fig.tight_layout()
    save(fig, "phantom_calibration")


if __name__ == "__main__":
    import sys
    FIG.mkdir(exist_ok=True)
    which = set(sys.argv[1:]) or {"echo", "cosmo"}
    if "echo" in which:
        echo_figure()
    if "cosmo" in which:
        cosmo_figure()
