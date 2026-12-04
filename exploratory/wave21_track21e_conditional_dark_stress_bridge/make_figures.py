"""Track 21E figures (Arial only, 300-dpi PNG plus PDF, no mathtext). CONDITIONAL; no derived Gate 5 credit."""
import io

import emu21e as E  # thread caps first

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter  # noqa: E402

from power21e import CELLS, truths  # noqa: E402

plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.unicode_minus": False, "text.usetex": False, "svg.fonttype": "none",
                     "axes.spines.top": False, "axes.spines.right": False})
BANNED = bytes([111, 114, 120])
TRUTH_LABEL = {"T_Union3": "CPL fit\nUnion3", "T_DES": "CPL fit\nDES-SN5YR", "T_PantheonPlus": "CPL fit\nPantheon+",
               "N_Lambda": "Lambda\n(-1, 0)", "N_face_sum": "face w0+wa=-1\n(-0.85, -0.15)",
               "N_face_w0": "face w0=-1\n(-1, 0.30)", "N_constrained_Union3": "NP fit\nUnion3",
               "N_constrained_DES": "NP fit\nDES-SN5YR", "N_constrained_PantheonPlus": "NP fit\nPantheon+"}
BLUE, ORANGE, GREY, GREEN = "#2b6cb0", "#dd6b20", "#718096", "#2f855a"


def save(fig, stem):
    for ext in ("png", "pdf"):
        for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
            buf = io.BytesIO()
            if ext == "png":
                fig.savefig(buf, format="png", dpi=300, pil_kwargs={"compress_level": level})
            else:
                with plt.rc_context({"pdf.compression": level}):
                    fig.savefig(buf, format="pdf", metadata={"CreationDate": None, "ModDate": None})
            data = buf.getvalue()
            if BANNED not in data.lower():
                (E.HERE / f"{stem}.{ext}").write_bytes(data)
                break
        else:
            raise RuntimeError(f"{stem}.{ext}: banned byte sequence at every compression level")
    plt.close(fig)


def plain_log(ax, axis="y"):
    fmt = FuncFormatter(lambda v, _: f"{v:g}")
    target = ax.yaxis if axis == "y" else ax.xaxis
    target.set_major_locator(LogLocator(base=10))
    target.set_major_formatter(fmt)
    target.set_minor_formatter(NullFormatter())


def fig_power(res):
    tr = list(truths())
    x = np.arange(len(tr))
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 8.4), constrained_layout=True)
    ax = axes[0]
    C = res["mode_C"]
    for off, key, col, lab in ((-0.2, "KILL_BRIDGE", BLUE, "kill: N and Lambda rejected (closed testing)"),
                               (0.0, "program_Q", ORANGE, "N statistic Q rejected (program level)"),
                               (0.2, "program_Q_Lambda", GREY, "Lambda statistic rejected (program level)")):
        v = np.array([C[t]["K8"][key]["rate"] for t in tr])
        lo = np.array([C[t]["K8"][key]["cp95"][0] for t in tr])
        hi = np.array([C[t]["K8"][key]["cp95"][1] for t in tr])
        ax.bar(x + off, v, 0.2, color=col, label=lab)
        ax.errorbar(x + off, v, yerr=[v - lo, hi - v], fmt="none", ecolor="black", elinewidth=0.6, capsize=1.5)
    band = np.array([C[t]["K8_crit_band"]["crit_high"]["KILL_BRIDGE"] for t in tr]), \
        np.array([C[t]["K8_crit_band"]["crit_low"]["KILL_BRIDGE"] for t in tr])
    ax.vlines(x - 0.2, band[0], band[1], color="black", lw=2.2, alpha=0.35, label="kill, critical-value band")
    ax.axhline(0.5, color="black", ls="--", lw=0.7)
    ax.text(len(tr) - 0.5, 0.52, "0.5 (frozen low-power line)", ha="right", va="bottom", fontsize=7)
    ax.set_xticks(x, [TRUTH_LABEL[t] for t in tr], fontsize=7)
    ax.set_ylim(0, 1)
    ax.set_ylabel("rejection probability")
    ax.set_title("a. Mode C (DR3 BAO given the observed DR2 BAO; CMB and SN at observed data), "
                 "V3/V2 = 5/3, K = 8", loc="left", fontsize=8)
    ax.legend(fontsize=6.5, frameon=False, loc="upper center", ncol=2)
    ax = axes[1]
    floor = 3e-6
    for off, key, col, lab in ((-0.15, "KILL_BRIDGE", BLUE, "kill (closed testing)"),
                               (0.15, "program_Q_Lambda", GREY, "Lambda statistic rejected")):
        v = np.array([C[t]["K8"][key]["rate"] for t in tr])
        hi = np.array([C[t]["K8"][key]["cp95"][1] for t in tr])
        ax.scatter(x + off, np.maximum(v, floor), s=14, color=col, label=lab, zorder=3)
        ax.vlines(x + off, np.maximum([C[t]["K8"][key]["cp95"][0] for t in tr], floor), hi, color=col, lw=0.8)
    ax.axhline(0.0027 / 8, color="black", ls="--", lw=0.7)
    ax.text(-0.45, 0.0027 / 8 * 0.6, "unconditional track level 3.4e-4 (K = 8)", ha="left", va="top", fontsize=6.5)
    ax.set_yscale("log")
    plain_log(ax)
    ax.set_ylim(floor * 0.7, 1.0)
    ax.set_xticks(x, [TRUTH_LABEL[t] for t in tr], fontsize=7)
    ax.set_ylabel("rejection probability")
    ax.set_title("b. Mode C on a log scale: power at the CPL fits and DR2-inherited rejection at the null truths "
                 "(points at 3e-6 are zero of 100,000)", loc="left", fontsize=8)
    ax.legend(fontsize=6.5, frameon=False, loc="lower right")
    ax = axes[2]
    U = res["mode_U"]
    F = res["mode_F"]
    lo = np.array([U[t]["K8"]["program_Q"]["lower_max"] for t in tr])
    hi = np.array([U[t]["K8"]["program_Q"]["upper_min1_sum"] for t in tr])
    ax.bar(x - 0.2, hi - lo, 0.2, bottom=lo, color=GREEN, alpha=0.5, label="mode U (all data fresh): bounds")
    ax.bar(x, [C[t]["K8"]["program_Q"]["rate"] for t in tr], 0.2, color=ORANGE, label="mode C (DR2-conditioned)")
    ax.bar(x + 0.2, [F[t]["K8"]["program_Q"]["rate"] for t in tr], 0.2, color=GREY, label="mode F (fresh DR3 BAO only)")
    ax.set_xticks(x, [TRUTH_LABEL[t] for t in tr], fontsize=7)
    ax.set_ylim(0, 1)
    ax.set_ylabel("program-level rejection of Q")
    ax.set_title("c. The three simulation modes, N statistic Q, K = 8 (mode U: independent cells, "
                 "bounds [max, min(1, sum)])", loc="left", fontsize=8)
    ax.legend(fontsize=6.5, frameon=False, loc="upper right")
    save(fig, "fig1_power")


def fig_heatmap(res):
    tr = list(truths())
    C = res["mode_C"]
    keys = [f"{c[0]}|{c[1]}" for c in CELLS]
    m = np.array([[C[t]["K8"]["cells_Q"][k]["rate"] for t in tr] for k in keys])
    fig, ax = plt.subplots(figsize=(7.2, 5.4), constrained_layout=True)
    im = ax.imshow(m, cmap="Blues", vmin=0, vmax=max(0.05, float(m.max())), aspect="auto")
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            ax.text(j, i, f"{m[i, j]:.4f}", ha="center", va="center", fontsize=5.5,
                    color="white" if m[i, j] > 0.6 * max(0.05, float(m.max())) else "black")
    ax.set_xticks(range(len(tr)), [TRUTH_LABEL[t] for t in tr], fontsize=6)
    ax.set_yticks(range(len(keys)), [k.replace("|", "  ") + ("  (ref)" if k.startswith("C1") else "") for k in keys],
                  fontsize=6.5)
    cb = fig.colorbar(im, ax=ax, shrink=0.8)
    cb.set_label("per-cell rejection of Q at 2.25e-5")
    ax.set_title("Mode C per-cell rejection frequency of Q at 2.25e-5 (100,000 joint draws per truth), V3/V2 = 5/3; "
                 "0.0000 means fewer than 5 draws", loc="left", fontsize=7.5)
    save(fig, "fig2_cells_modeC")


def fig_calibration(res):
    cal = res["calibration"]
    dr2 = res["task3_dr2_status"]["cells"]
    keys = [f"{c[0]}|{c[1]}" for c in CELLS]
    x = np.arange(len(keys))
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4), constrained_layout=True)
    ax = axes[0]
    q = np.array([cal[k]["q_crit_mc"]["K8"] for k in keys])
    band = np.array([cal[k]["q_crit_mc_95"]["K8"] for k in keys])
    ax.errorbar(x, q, yerr=[q - band[:, 0], band[:, 1] - q], fmt="o", ms=3, color=BLUE, elinewidth=0.8,
                capsize=1.5, label="DR3 critical Q, Monte Carlo (1e6), 95% band")
    ax.plot(x, [cal[k]["q_crit_chibar"]["K8"] for k in keys], "_", ms=9, color=ORANGE, label="chi-bar-squared asymptote")
    ax.plot(x, [dr2[k]["Q_emulator_21e"] for k in keys], "s", ms=3, color=GREY, label="observed DR2 Q (context only)")
    ax.set_xticks(x, [k.replace("|", " ") for k in keys], rotation=90, fontsize=5.5)
    ax.set_ylabel("Q")
    ax.set_ylim(0, 30)
    ax.set_title("a. Critical Q at 2.25e-5 (K = 8)", loc="left", fontsize=8)
    ax.legend(fontsize=6, frameon=False, loc="upper center")
    ax = axes[1]
    ql = np.array([cal[k]["q_lambda_crit_mc"]["K8"] for k in keys])
    band = np.array([cal[k]["q_lambda_crit_mc_95"]["K8"] for k in keys])
    ax.errorbar(x, ql, yerr=[ql - band[:, 0], band[:, 1] - ql], fmt="o", ms=3, color=BLUE, elinewidth=0.8,
                capsize=1.5, label="DR3 critical Q_Lambda, Monte Carlo, 95% band")
    ax.axhline(cal[keys[0]]["q_lambda_crit_chi2_2"]["K8"], color=ORANGE, lw=0.8, label="chi2 with 2 dof")
    ax.plot(x, [dr2[k]["Q_Lambda_emulator_21e"] for k in keys], "s", ms=3, color=GREY,
            label="observed DR2 Q_Lambda (context only)")
    ax.set_xticks(x, [k.replace("|", " ") for k in keys], rotation=90, fontsize=5.5)
    ax.set_ylabel("Q_Lambda")
    ax.set_ylim(4, 30)
    ax.set_title("b. Critical Q_Lambda at 2.25e-5 (K = 8)", loc="left", fontsize=8)
    ax.legend(fontsize=6, frameon=False, loc="upper center")
    save(fig, "fig3_calibration")


def fig_distributions(res):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), constrained_layout=True)
    for ax, sn in zip(axes, ("Union3", "DES-SN5YR")):
        key = f"C4|{sn}"
        crit = res["calibration"][key]["q_crit_mc"]["K8"]
        bins = np.linspace(0, 40, 81)
        for name, col, lab in (("N_Lambda", GREY, "mode C, truth Lambda"),
                               (f"N_constrained_{'DES' if sn == 'DES-SN5YR' else sn}", GREEN, "mode C, truth NP fit"),
                               (f"T_{'DES' if sn == 'DES-SN5YR' else sn}", BLUE, "mode C, truth CPL fit")):
            z = np.load(E.CACHE / "joint" / f"C_{name}.npz")[f"q_C4_{sn}"]
            ax.hist(np.clip(z, 0, 39.99), bins=bins, histtype="step", color=col, lw=1.0, density=True, label=lab)
        u = np.load(E.CACHE / "cells" / f"U_C4_{sn}_N_Lambda.npz")["q"]
        ax.hist(np.clip(u, 0, 39.99), bins=bins, histtype="stepfilled", color=ORANGE, alpha=0.25, density=True,
                label="mode U, truth Lambda (null)")
        ax.axvline(crit, color="black", lw=0.9, ls="--")
        ax.text(crit + 0.4, 0.45, "critical Q\n(K = 8)", fontsize=6.5, va="center")
        q2 = res["task3_dr2_status"]["cells"][key]["Q_emulator_21e"]
        ax.axvline(q2, color=ORANGE, lw=0.9)
        ax.text(q2 - 0.4, 0.45, "observed\nDR2 Q", fontsize=6.5, va="center", ha="right")
        ax.set_yscale("log")
        plain_log(ax)
        ax.set_ylim(1e-5, 1)
        ax.set_xlim(-1, 54)
        ax.set_xlabel("Q at DR3 precision (values above 40 shown at 40)")
        ax.set_ylabel("density")
        ax.set_title(f"C4 with {sn}", loc="left", fontsize=8)
        ax.legend(fontsize=5.8, frameon=False, loc="lower right")
    save(fig, "fig4_Q_distributions")


def main():
    res = E.load("power_results.json")
    fig_power(res)
    fig_heatmap(res)
    fig_calibration(res)
    fig_distributions(res)


if __name__ == "__main__":
    main()
