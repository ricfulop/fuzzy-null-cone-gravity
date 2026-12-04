"""Arial-only text-SVG figures for the X15E audit (no mathtext).

Writes figures/phantom_lr_audit.svg and figures/diamond_threshold_audit.svg. Each figure is also
rendered to a temporary PDF that is audited with pdffonts and then deleted, so only text SVG
is kept. The font audit is written to figures/figures_manifest.json.
"""

from __future__ import annotations

import json
import subprocess
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

from audit_common import HERE, dump, read_json, RESULTS  # noqa: E402

FIG = HERE / "figures"
plt.rcParams.update({
    "font.family": "Arial", "font.sans-serif": ["Arial"], "mathtext.fontset": "custom",
    "mathtext.rm": "Arial", "mathtext.it": "Arial", "mathtext.bf": "Arial", "text.usetex": False,
    "svg.fonttype": "none", "pdf.fonttype": 42, "axes.unicode_minus": False, "font.size": 9,
    "axes.spines.top": False, "axes.spines.right": False})

INK, BLUE, ORANGE, GREY, GREEN = "#222222", "#1f5fa8", "#d1701e", "#8a8a8a", "#2e8540"


def plain_log_axis(ax):
    """Log y axis with plain-text tick labels (no mathtext)."""
    ax.yaxis.set_major_locator(LogLocator(base=10))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())


def survival(x, w):
    x = np.asarray(x, float)
    return w[1] * chi2.sf(x, 1) + w[2] * chi2.sf(x, 2)


def phantom_figure(res):
    cos = res["cosmology"]
    sim = res["cosmology_null_simulation"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), constrained_layout=True)
    ax = axes[0]
    xs = np.linspace(0.0, 12.0, 400)
    w = cos["DES-SN5YR"]["chibar"]["weights_chi2_0_1_2"]
    ax.semilogy(xs, survival(xs, [0.5, 0.5, 0.0]), color=BLUE, lw=1.4, label="face law ½χ²(0) + ½χ²(1)")
    ax.semilogy(xs, survival(xs, w), color=ORANGE, lw=1.4, label="vertex chi-bar² (least favourable)")
    ax.semilogy(xs, chi2.sf(xs, 2), color=GREY, lw=1.2, ls="--", label="naive χ²(2)")
    for null, marker, col in (("plugin_nonphantom", "o", BLUE), ("lcdm_vertex", "s", ORANGE)):
        d = np.sort(np.asarray(sim["DES-SN5YR"][null]["distribution"]))
        n = len(d)
        surv = 1.0 - np.arange(n) / n
        keep = d > 1e-6
        ax.semilogy(d[keep], surv[keep], marker, ms=2.2, mfc="none", mec=col, mew=0.6, ls="none",
                    label=f"simulated, {'plug-in face' if null.startswith('plugin') else 'ΛCDM vertex'} null")
    obs_d = cos["DES-SN5YR"]["phantom_nested_delta_chi2"]
    obs_p = cos["Pantheon+"]["phantom_nested_delta_chi2"]
    ax.axvline(obs_d, color=INK, lw=0.9)
    ax.axvline(obs_p, color=INK, lw=0.9, ls=":")
    ax.text(obs_d + 0.15, 0.25, "DES-SN5YR\nobserved", fontsize=7, color=INK)
    ax.text(obs_p + 0.15, 0.25, "Pantheon+\nobserved", fontsize=7, color=INK)
    ax.set_ylim(1e-4, 1.2)
    ax.set_xlim(0, 12)
    plain_log_axis(ax)
    ax.set_xlabel("nested phantom likelihood ratio Δχ²")
    ax.set_ylabel("tail probability")
    ax.set_title("a  DES-SN5YR null calibration", loc="left", fontsize=9)
    ax.legend(fontsize=6.3, frameon=False, loc="lower left")

    ax = axes[1]
    labels = ["full", "no fσ8", "no CMB"]
    x = np.arange(3)
    for k, (sn, col) in enumerate((("DES-SN5YR", BLUE), ("Pantheon+", GREEN))):
        c = cos[sn]
        vals = [c["phantom_nested_delta_chi2"], c["robustness"]["no_fsigma8"]["phantom_nested_delta_chi2"],
                c["robustness"]["no_cmb"]["phantom_nested_delta_chi2"]]
        bars = ax.bar(x + (k - 0.5) * 0.36, vals, 0.34, color=col, label=sn)
        for b, v in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, v + 0.15, f"{v:.2f}", ha="center", fontsize=7, color=INK)
    ax.set_xticks(x, labels)
    ax.set_ylabel("nonphantom minus unrestricted CPL Δχ²")
    ax.set_title("b  which data block drives the phantom preference", loc="left", fontsize=9)
    ax.legend(fontsize=7, frameon=False)
    return fig


def diamond_figure(res):
    d = res["diamond_r8"]
    fig, ax = plt.subplots(figsize=(4.6, 3.0), constrained_layout=True)
    rows = [r for r in d["phase1_casimir"] if r["b_D"] is not None]
    b = [r["b_D"] for r in rows]
    phys = [r["physical"]["rel_distance"] for r in rows]
    inv = [r["inverted"]["rel_distance"] for r in rows]
    tr = d["bisection_physical"]["trace"]
    ax.semilogy(b, phys, "o-", color=BLUE, ms=3.5, lw=1.2, label="physical sign, phase-1 distance")
    ax.semilogy([t[0] for t in tr], [t[1] for t in tr], "x", color=BLUE, ms=4, label="bisection on Casimir labels")
    ax.semilogy(b, inv, "s-", color=ORANGE, ms=3.5, lw=1.2, label="inverted sign")
    ax.axhline(1e-6, color=GREY, lw=0.8, ls="--")
    ax.axhline(1e-4, color=GREY, lw=0.8, ls=":")
    ax.text(35.2, 1.4e-6, "feasible below 1e-6", fontsize=6.5, color=GREY)
    ax.text(35.2, 1.4e-4, "excluded above 1e-4", fontsize=6.5, color=GREY)
    lo = d["bisection_physical"]["largest_infeasible_label"]
    ax.axvline(lo, color=INK, lw=0.8)
    ax.text(lo + 0.3, 6e-4, f"b_D* in ({lo:.5f}, {d['bisection_physical']['smallest_feasible_label']:.5f}]",
            fontsize=6.5, color=INK)
    plain_log_axis(ax)
    ax.set_xlabel("diamond threshold b_D (Casimir label)")
    ax.set_ylabel("relative phase-1 distance")
    ax.set_title("R = 8 cone feasibility under the diamond mask", loc="left", fontsize=9)
    ax.legend(fontsize=6.3, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.88))
    return fig


def audit_fonts(fig):
    with tempfile.TemporaryDirectory() as tmp:
        pdf = Path(tmp) / "check.pdf"
        fig.savefig(pdf)
        out = subprocess.run(["pdffonts", str(pdf)], capture_output=True, text=True, check=True).stdout
    names = [line.split()[0] for line in out.splitlines()[2:] if line.strip()]
    return names, all("Arial" in n for n in names) and len(names) > 0


def main():
    res = read_json(RESULTS)
    FIG.mkdir(exist_ok=True)
    manifest = {}
    for name, builder in (("phantom_lr_audit", phantom_figure), ("diamond_threshold_audit", diamond_figure)):
        fig = builder(res)
        fonts, ok = audit_fonts(fig)
        path = FIG / f"{name}.svg"
        fig.savefig(path, metadata={"Date": None})
        plt.close(fig)
        text = path.read_text(encoding="utf-8")
        manifest[name] = {"svg": f"figures/{name}.svg", "pdffonts": fonts, "arial_only": ok,
                          "dollar_signs_in_svg_text": text.count("$"),
                          "font_families_in_svg": sorted(set(
                              seg.split(";")[0].split(":")[1].strip().strip("'\"")
                              for seg in text.split("font-family")[1:] if ":" in seg.split(";")[0]))}
    dump(FIG / "figures_manifest.json", manifest)
    print(json.dumps(manifest, indent=1))


if __name__ == "__main__":
    main()
