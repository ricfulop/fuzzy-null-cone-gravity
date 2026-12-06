"""Arial-only figures (300-dpi PNG + PDF with embedded TrueType) from results/analysis.json."""
from __future__ import annotations

import json
import resource
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import x24i  # noqa: E402

plt.rcParams.update({"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.unicode_minus": False, "text.usetex": False, "mathtext.fontset": "custom",
                     "mathtext.rm": "Arial", "mathtext.it": "Arial", "mathtext.bf": "Arial:bold",
                     "axes.spines.top": False, "axes.spines.right": False})
FIG = HERE / "figures"
C = {"24I": "#1f5fa8", "audit": "#c2541b", "F1": "#7a7a7a", "F2": "#2a8a4a", "F3": "#8a2a7a",
     "pre": "#7a7a7a", "aligned": "#1f5fa8"}
plain = FuncFormatter(lambda v, _: f"{v:g}")


TOKEN = bytes((111, 114, 120))
LEVELS = (6, 9, 1, 3, 0)


def _clean(path):
    return TOKEN not in path.read_bytes().lower()


def save(fig, name):
    """Write PNG and PDF; re-encode losslessly at another compression level if the banned byte
    sequence appears by chance in a compressed stream. PDF CreationDate is dropped."""
    FIG.mkdir(exist_ok=True)
    png, pdf = FIG / f"{name}.png", FIG / f"{name}.pdf"
    for level in LEVELS:
        fig.savefig(png, dpi=300, bbox_inches="tight", pil_kwargs={"compress_level": level})
        if _clean(png):
            break
    else:
        raise RuntimeError(f"{png.name}: banned byte sequence at every PNG compression level")
    for level in LEVELS:
        with plt.rc_context({"pdf.compression": level}):
            fig.savefig(pdf, bbox_inches="tight", metadata={"CreationDate": None})
        if _clean(pdf):
            break
    else:
        raise RuntimeError(f"{pdf.name}: banned byte sequence at every PDF compression level")
    plt.close(fig)


def log_axis(ax):
    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(plain)
    ax.yaxis.set_minor_formatter(NullFormatter())


def phase_decay(a):
    cost, inp = a["cost"], a["cost"]["inputs"]
    fig, ax = plt.subplots(figsize=(4.6, 3.3))
    m24 = a["su4_24i_pooled"]
    ax.errorbar([2], [1.0], fmt="s", color="k", ms=4, label="SU(2) exact (Pf >= 0)")
    ax.errorbar([2.95], [a["su3_24i"]["mean_sign"]], [a["su3_24i"]["se_24i_blocked"]], fmt="o",
                color=C["24I"], ms=4, capsize=2, label="24I chains")
    ax.errorbar([3.95], [m24["abs"]], [m24["se"]], fmt="o", color=C["24I"], ms=4, capsize=2)
    if "su3_indep_pooled" in a:
        p = a["su3_indep_pooled"]
        ax.errorbar([3.05], [p["mean"]], [p["se"]], fmt="D", color=C["audit"], ms=4, capsize=2,
                    label="audit chains")
    if "su4_indep" in a:
        ax.errorbar([4.05], [a["su4_indep"]["abs"]], [a["su4_indep"]["se"]], fmt="D", color=C["audit"],
                    ms=4, capsize=2)
    Ns = [4, 5, 6, 8]
    for key, lab in (("F1_24I_su3_only", "F1: 24I form, SU(3) only"),
                     ("F2_N2m4_fit_N3_N4", "F2: 24I form, fit N = 3, 4"),
                     ("F3_free_intercept_N3_N4", "F3: free intercept, N = 3, 4")):
        q = [cost[key][str(N)]["m_q16_50_84"] for N in Ns]
        col = C[key[:2]]
        ax.plot(Ns, [x[1] for x in q], "-", color=col, lw=1.2, label=lab)
        ax.fill_between(Ns, [x[0] for x in q], [x[2] for x in q], color=col, alpha=0.15, lw=0)
    log_axis(ax)
    ax.set_xlabel("N (SU(N))")
    ax.set_ylabel("|<Pf / |Pf|>|  (phase average)")
    ax.set_xticks([2, 3, 4, 5, 6, 8])
    ax.set_title(f"Phase decay; F1 predicted m4 = {cost['F1_predicted_m4']:.3f}, "
                 f"pooled 24I + audit {inp['m4']:.3f}", fontsize=8)
    ax.legend(fontsize=6.5, frameon=False, loc="lower left")
    save(fig, "phase_decay")


def cost_plot(a):
    cost = a["cost"]
    fig, ax = plt.subplots(figsize=(4.6, 3.3))
    Ns = [5, 6, 8, 12]
    for key, lab in (("F1_24I_su3_only", "F1"), ("F2_N2m4_fit_N3_N4", "F2 (central)"),
                     ("F3_free_intercept_N3_N4", "F3")):
        col = C[key[:2]]
        for var, ls in (("central", "-"), ("pessimistic", ":")):
            q = [cost[key][str(N)][var]["core_h_snr5_q16_50_84"] for N in Ns]
            ax.plot(Ns, [x[1] for x in q], ls, color=col, lw=1.2,
                    label=f"{lab}, {var}" if key != "F1_24I_su3_only" or var == "central" else f"{lab}, {var}")
    ax.axhline(24, color="k", lw=0.8, ls="--")
    ax.axhline(80, color="k", lw=0.8, ls="-.")
    ax.text(12, 24, " 24 h (SU(5) ceiling)", fontsize=6.5, va="bottom", ha="right")
    ax.text(12, 80, " 80 h (SU(6) ceiling)", fontsize=6.5, va="bottom", ha="right")
    log_axis(ax)
    ax.set_xticks(Ns)
    ax.set_xlabel("N (SU(N))")
    ax.set_ylabel("core-hours per start for phase SNR 5")
    ax.set_title("Plain reweighting cost (cubic LU scaling, measured SU(4) timing)", fontsize=8)
    ax.legend(fontsize=6, frameon=False, loc="upper left")
    save(fig, "cost_projection")


def cutoff_plot(a):
    fr = a["frozen_recomputation"]
    names = ["phase", "ward", "radius", "radius2", "commutator_ratio", "gap3", "gap4"] + [
        f"lambda{k}" for k in range(1, 11)]
    fig, axes = plt.subplots(2, 1, figsize=(6.4, 4.2), sharex=True)
    for ax, chain in zip(axes, ("su4_spread", "su4_commuting")):
        for j, (defn, mk) in enumerate((("pre", "o"), ("aligned", "s"))):
            for i, r in enumerate(fr[f"radial_{defn}"][chain]):
                ratio = []
                for nm in names:
                    dlt, err, _ = r["details"][nm]
                    ratio.append(abs(dlt) / max(3.5 * err, 0.005))
                x = [k + (j - 0.5) * 0.3 + (i - 0.5) * 0.12 for k in range(len(names))]
                ax.plot(x, ratio, mk, ms=3, color=C[defn], alpha=0.9 if i else 0.5,
                        label=f"{defn}, cut {r['cutoff']:.3f}" if chain == "su4_spread" else None)
        ax.axhline(1, color="k", lw=0.8, ls="--")
        ax.set_ylabel("|shift| / max(3.5 SE, 0.005)")
        ax.set_title(chain.replace("_", " "), fontsize=8)
    axes[1].set_xticks(range(len(names)))
    axes[1].set_xticklabels(names, rotation=60, fontsize=7)
    axes[0].legend(fontsize=6, frameon=False, ncol=2)
    save(fig, "cutoff_definitions")


def ward_plot(a):
    wb = a["ward_blindness"]["su4"]
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.8))
    for k, obs in enumerate(("commutator_ratio", "gap3", "gap4")):
        rows = [b for b in wb["angular_bins"] if b["observable"] == obs and b["column"] == "aligned"]
        axes[0].plot([b["bin"] + 0.2 * (k - 1) for b in rows], [b["z"] for b in rows], "o", ms=3,
                     color=(C["F1"], C["24I"], C["audit"])[k], label=obs, zorder=2)
    axes[0].axhspan(-3.5, 3.5, color="0.9", lw=0, zorder=0)
    axes[0].set_xlabel("angular quintile bin")
    axes[0].set_ylabel("(4 S_B - 270) / SE in bin")
    axes[0].legend(fontsize=6, frameon=False)
    fr = wb["fake_reweighting"]
    axes[1].bar(range(len(fr)), [abs(f["gap3_shift_z"]) for f in fr], color=C["audit"], label="|gap3 shift| / SE")
    axes[1].bar(range(len(fr)), [abs(f["ward_z"]) for f in fr], color=C["24I"], width=0.4, label="|Ward z|")
    axes[1].axhline(3.5, color="k", lw=0.8, ls="--")
    axes[1].set_xticks(range(len(fr)))
    axes[1].set_xticklabels([f["weights"] for f in fr], rotation=30, fontsize=6, ha="right")
    log_axis(axes[1])
    axes[1].set_ylabel("|z|")
    axes[1].legend(fontsize=6, frameon=False)
    fig.suptitle("SU(4): Ward identity holds in every angular bin and under arbitrary angular weights",
                 fontsize=8)
    save(fig, "ward_blindness")


def su4_compare(a):
    if "su4_indep" not in a:
        return
    dz = a["su4_indep"]["dist_z"]
    fig, ax = plt.subplots(figsize=(6.0, 2.6))
    keys = sorted(dz, key=lambda k: (k.rstrip("0123456789"), int(k[len(k.rstrip("0123456789")):] or 0)))
    ax.axhspan(-3, 3, color="0.9", lw=0, zorder=0)
    ax.axhline(0, color="k", lw=0.5, zorder=1)
    ax.bar(range(len(keys) + 1), [a["su4_indep"]["z_abs_vs_24i"]] + [dz[k] for k in keys], color=C["audit"],
           zorder=2)
    ax.axhline(3.5, color="k", lw=0.6, ls="--")
    ax.axhline(-3.5, color="k", lw=0.6, ls="--")
    ax.set_xticks(range(len(keys) + 1))
    ax.set_xticklabels(["|phase|"] + keys, rotation=60, fontsize=7)
    ax.set_ylabel("z (audit - 24I)")
    ax.set_title("Independent SU(4) chains vs 24I pooled estimates", fontsize=8)
    save(fig, "su4_independent_comparison")


def main():
    t0, c0, w0 = time.process_time(), resource.getrusage(resource.RUSAGE_CHILDREN), time.time()
    load, _ = x24i.wait_for_load()
    a = json.loads((HERE / "results" / "analysis.json").read_text())
    for f in (phase_decay, cost_plot, cutoff_plot, ward_plot, su4_compare):
        f(a)
    c1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = time.process_time() - t0 + (c1.ru_utime - c0.ru_utime)
    with (HERE / "results" / "cpu_ledger.jsonl").open("a") as fh:
        fh.write(json.dumps({"stage": "analysis", "job": "figures", "cpu_s": cpu, "wall_s": time.time() - w0,
                             "load1": load, "unix_time": time.time()}, allow_nan=False, sort_keys=True) + "\n")
    print(f"figures cpu {cpu:.1f}s")


if __name__ == "__main__":
    main()
