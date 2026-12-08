"""Figures for W29-R3B (Arial only, no mathtext; PDF + 300-dpi PNG + SVG).

fig1_area_law_entropy           corner S_max per unit area versus A, and subdivision (gluing) excess
fig2_boost_defect_vs_746        Prop 3 probe defect, IR-graviton leakage, KMS-weighted defect,
                                and the defect / II_1-entropy trade-off, against 5 sqrt(109)/7
fig3_sewing_positivity_ir_lock  Temperley-Lieb sewing Gram, N-diamond chains, Wave 12 IR lock
All numbers are read from results/*.json produced by m1-m5 (deterministic, no seeds).
"""
from __future__ import annotations

import math

import common as C  # noqa: E402

plt = C.setup_matplotlib()

OKABE = {"black": "#000000", "orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73",
         "yellow": "#F0E442", "blue": "#0072B2", "red": "#D55E00", "purple": "#CC79A7", "grey": "#7F7F7F"}
WIDTH = 7.2


def panel_label(ax, letter):
    ax.text(-0.14, 1.04, letter, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")


def fig1(m4):
    areas = m4["T2_areas"]
    s = m4["T2_S_max"]
    ex = m4["T2_exponents"]
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.6))
    ax = axes[0]
    series = [
        ("B_q", "B_q_k_of_A", OKABE["blue"], "o", "B_q: SU(2)_k, k = 2 floor(sqrt A)"),
        ("B_q2", "B_q_k2", OKABE["sky"], "s", "B_q: SU(2)_2 (fixed k)"),
        ("B_q4", "B_q_k4", OKABE["green"], "^", "B_q: SU(2)_4 (fixed k)"),
        ("A", "A_nc1", OKABE["orange"], "D", "A: bounded clock charges, n_c = 1"),
        ("B_cl", "B_cl", OKABE["purple"], "v", "B_cl: classical SU(2)"),
        ("bulk", "bulk_radiation", OKABE["red"], None, "undeformed bulk radiation"),
    ]
    for _key, name, color, marker, label in series:
        dens = [v / a for v, a in zip(s[name], areas)]
        alpha = ex[name]["alpha_fit"]
        ax.plot(areas, dens, color=color, marker=marker, ls="-" if marker else "--",
                label=f"{label} (alpha = {alpha:.3f})", mfc="white" if name == "B_cl" else color)
    bulk = m4["T2_bulk_mode_sum"]
    ax.plot(bulk["A"], [v / a for v, a in zip(bulk["S"], bulk["A"])], ls="none", marker="o", mfc="none",
            color=OKABE["red"], label=f"Dirichlet cavity mode sums (alpha = {bulk['alpha_fit']:.3f})")
    ax.axhline(0.25, color=OKABE["black"], ls=":", lw=0.9, label="Double Entropic Bound A/4")
    ax.set_xscale("log")
    ax.set_yscale("log")
    C.plain_log_axis(ax, "x")
    C.plain_log_axis(ax, "y")
    ax.set_xlabel("corner area A (Planck units, G = hbar = 1)")
    ax.set_ylabel("S_max / A (nats per Planck area)")
    ax.legend(loc="upper center", frameon=False, ncol=2, handlelength=1.8, bbox_to_anchor=(0.5, -0.17),
              columnspacing=0.8)
    ax.set_ylim(5e-3, 2.0)
    panel_label(ax, "a")

    ax = axes[1]
    rows = [r for r in m4["T2_subdivision"] if int(r["N_out"]) == 128]
    x = [(int(r["n_d"]) - 1) * int(r["m_int"]) for r in rows]
    order = sorted(range(len(x)), key=lambda i: x[i])

    def excess(a_key, b_key):
        return [math.log(int(rows[i][a_key])) - math.log(int(rows[i][b_key])) for i in order]

    xs = [x[i] for i in order]
    ax.plot(xs, excess("A_glued", "A_single"), color=OKABE["orange"], marker="D", label="A: charge matching (free interface labels)")
    ax.plot(xs, excess("B_q_glued", "B_q_single"), color=OKABE["blue"], marker="o", label="B_q: SU(2)_k fusion-category gluing")
    ax.plot(xs, excess("A_cyc_glued", "A_cyc_single"), color=OKABE["green"], marker="^", ls="--", label="A_cyc: Z_2 fusion-category gluing")
    bcl = excess("B_cl_glued", "B_cl_single")
    ax.plot(xs, bcl, color=OKABE["purple"], marker="v", mfc="white", ls=":", label="B_cl: interface spins cut at j_max")
    ax.set_xlabel("internal interface cells (n_d - 1) m_int, outer cells N_out = 128")
    ax.set_ylabel("ln(dim glued / dim single corner) (nats)")
    ax.text(0.98, 0.12, f"B_cl deficit down to {min(bcl):.1e} nats", transform=ax.transAxes, ha="right", fontsize=6,
            color=OKABE["purple"])
    ax.legend(loc="upper center", frameon=False, ncol=1, bbox_to_anchor=(0.5, -0.17))
    panel_label(ax, "b")
    fig.tight_layout()
    return fig


def fig2(m1, m2, m3):
    b = m1["b"]
    areas = m2["area_T3"]
    fig, axes = plt.subplots(2, 2, figsize=(WIDTH, 5.4))
    ax = axes[0, 0]
    ax.axhline(b, color=OKABE["black"], lw=0.8, ls="-")
    ax.text(areas[0], b + 0.15, "Paper II Prop 3 baseline 5 sqrt(109)/7 = 7.457362", fontsize=6, va="bottom")
    fam = m2["nonkms_families"]
    ax.plot(areas, m2["P_series_KMS"], color=OKABE["red"], marker="o", label="A: geometric KMS clock (beta = 2 pi)")
    ax.plot(areas, fam["boltzmann_beta_1"]["P_series"], color=OKABE["orange"], marker="s", label="A: Boltzmann clock, beta = 1 (non-geometric)")
    ax.plot(areas, fam["uniform_tracial_fibre"]["P_series"], color=OKABE["sky"], marker="D", label="A: uniform (tracial) clock fibre")
    ax.plot(areas, fam["gamma_h28"]["P_series"], color=OKABE["purple"], marker="^", label="A: headroom clock (Gamma, Gaussian)")
    adm = m3["admissible"]
    ax.plot(areas, [v if v is not None else float("nan") for v in adm["C0"]["P_series"]], color=OKABE["blue"], marker="v",
            label="C0 = B_q = B_cl (Brown-York ceiling)")
    ax.plot(areas, m2["A_cyc"]["P_series"], color=OKABE["green"], marker="x", ls="--", label="A_cyc (cyclic clock)")
    ax.set_xscale("log")
    C.plain_log_axis(ax, "x")
    ax.set_ylim(-0.3, 8.6)
    ax.set_xlabel("corner area A (Planck units)")
    ax.set_ylabel("probe defect ||D_xy psi|| (dimensionless)")
    ax.legend(loc="center right", frameon=False, bbox_to_anchor=(1.0, 0.56))
    panel_label(ax, "a")

    ax = axes[0, 1]
    ax.axhline(m1["single_graviton_jcut2_defect"], color=OKABE["black"], lw=0.6, ls=":")
    ax.plot(areas, adm["C0"]["E_series"], color=OKABE["blue"], marker="v", label="C0 = B_q = B_cl")
    ax.plot(areas, m2["E_series_KMS"], color=OKABE["red"], marker="o", ls="--", label="A, every clock law")
    ax.plot(areas, adm["C0"]["E_series_single_spectator"], color=OKABE["grey"], marker="s", mfc="white", ls=":",
            label="C0, one k = 1 spectator only")
    ax.plot(areas, m2["A_cyc"]["E_series"], color=OKABE["green"], marker="x", ls="--", label="A_cyc (KMS-noncovariant)")
    ax.set_xscale("log")
    C.plain_log_axis(ax, "x")
    ax.set_ylim(-0.15, 2.6)
    ax.set_xlabel("corner area A (Planck units)")
    ax.set_ylabel("IR-graviton leakage E = max ||D^(11) phi||")
    ax.legend(loc="center right", frameon=False, bbox_to_anchor=(1.0, 0.42))
    panel_label(ax, "b")

    ax = axes[1, 0]
    ax.plot(areas, [math.log10(v) for v in m2["K_series"]], color=OKABE["red"], marker="o", label="A: KMS-trace RMS defect")
    ax.plot(areas, [math.log10(v) for v in m2["K_trace_bound_series"]], color=OKABE["red"], ls=":", lw=0.9,
            label="A: trace bound sqrt(tau(L_z^2)) = 2")
    klog = adm["C0"]["K_log10"]
    flags = adm["C0"]["K_is_upper_bound"]
    floor_y = -200.0
    ex = [(a, v) for a, f, v in zip(areas, flags, klog) if not f]
    ub = [(a, v) for a, f, v in zip(areas, flags, klog) if f]
    ax.plot([p[0] for p in ex], [p[1] for p in ex], color=OKABE["blue"], marker="v", label="C0 = B_q = B_cl, exact")
    shown = [(a, max(v, floor_y)) for a, v in ub]
    ax.plot([p[0] for p in shown], [p[1] for p in shown], color=OKABE["blue"], marker="v", mfc="white", ls="--",
            label="C0 = B_q = B_cl, upper bound")
    for a, v in ub:
        if v < floor_y:
            ax.annotate("", xy=(a, floor_y - 12), xytext=(a, floor_y), arrowprops={"arrowstyle": "->", "lw": 0.6, "color": OKABE["blue"]})
    off = [v for _a, v in ub if v < floor_y]
    if off:
        ax.text(areas[-1], floor_y + 18, f"off scale: log10 bound to {min(off):.0f}", fontsize=5.5, ha="right", color=OKABE["blue"])
    ax.axhline(math.log10(0.01 * b), color=OKABE["grey"], lw=0.7, ls="-.", label="threshold 0.01 b")
    ax.set_xscale("log")
    C.plain_log_axis(ax, "x")
    ax.set_ylim(floor_y - 15, 15)
    ax.set_xlabel("corner area A (Planck units)")
    ax.set_ylabel("log10 RMS defect in the geometric KMS state")
    ax.legend(loc="center right", frameon=False, bbox_to_anchor=(1.0, 0.5))
    panel_label(ax, "c")

    ax = axes[1, 1]
    entries = [("geometric KMS, beta = 2 pi", 0.0, m2["P_series_KMS"][-1], OKABE["red"], "o")]
    styles = [("boltzmann_beta_2", "Boltzmann beta = 2", OKABE["orange"], "s"),
              ("boltzmann_beta_1", "Boltzmann beta = 1", OKABE["orange"], "D"),
              ("boltzmann_beta_0.5", "Boltzmann beta = 1/2", OKABE["orange"], "^"),
              ("boltzmann_beta_0.125", "Boltzmann beta = 1/8", OKABE["orange"], "v"),
              ("boltzmann_beta_0.03125", "Boltzmann beta = 1/32", OKABE["orange"], "<"),
              ("uniform_tracial_fibre", "uniform (tracial fibre)", OKABE["sky"], "o"),
              ("gamma_h28", "Gamma h^28 e^-h", OKABE["purple"], "s"),
              ("gauss_c20_w2", "Gaussian centre 20, width 2", OKABE["green"], "D")]
    for key, lab, color, marker in styles:
        entries.append((lab, fam[key]["entropy_deficit_nats"][-1], fam[key]["P_series"][-1], color, marker))
    for lab, xval, yval, color, marker in entries:
        ax.plot([max(xval, 1e-2)], [yval], marker=marker, color=color, ls="none", ms=4.5, label=lab)
    bound = 4 * C.TWO_PI - math.log(2.0)
    ax.axvline(bound, color=OKABE["purple"], ls="--", lw=0.8)
    ax.text(bound / 1.12, 0.5, f"headroom bound 8 pi - ln 2 = {bound:.1f} nats", fontsize=6, color=OKABE["purple"],
            rotation=90, va="bottom", ha="right")
    ax.axhline(b, color=OKABE["black"], lw=0.6)
    ax.set_xscale("log")
    C.plain_log_axis(ax, "x")
    ax.set_xlim(5e-3, 5e4)
    ax.set_ylim(-0.3, 8.6)
    ax.set_xlabel("II_1 entropy deficit S_rel(clock || KMS) (nats; KMS drawn at 0.01)")
    ax.set_ylabel("probe defect at A = 65536")
    ax.legend(loc="upper right", frameon=False, fontsize=5.5, bbox_to_anchor=(1.0, 0.85))
    panel_label(ax, "d")
    fig.tight_layout()
    return fig


def fig3(m4, m5):
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 3.1))
    ax = axes[0]
    colors = {"8": OKABE["blue"], "10": OKABE["green"], "12": OKABE["red"]}
    for npts, data in sorted(m4["gram_delta_scan"].items(), key=lambda kv: int(kv[0])):
        ax.plot(data["delta"], data["lambda_min_rel"], color=colors[npts], lw=0.9, label=f"{npts} interface points")
    for k in range(1, 11):
        d = 2 * math.cos(math.pi / (k + 2))
        ax.axvline(d, color=OKABE["grey"], lw=0.4, ls=":")
    ax.axhline(0.0, color=OKABE["black"], lw=0.5)
    ax.set_xlabel("loop value delta = [2]_q (Jones values dotted)")
    ax.set_ylabel("lambda_min / max|lambda| of sewing Gram")
    ax.set_ylim(-0.09, 0.01)
    ax.legend(loc="lower right", frameon=False)
    panel_label(ax, "a")

    ax = axes[1]
    groups = {}
    for r in m4["chain"]:
        if r["points"] != 10:
            continue
        key = (r["kind"], r["k"], round(r["delta"], 6))
        groups.setdefault(key, []).append((r["N"], r["lambda_min_rel"]))
    style = {"jones": ("-", "o"), "classical": ("--", "s"), "generic": (":", "x")}
    palette = [OKABE["blue"], OKABE["green"], OKABE["orange"], OKABE["sky"], OKABE["purple"], OKABE["red"], OKABE["black"]]
    for i, ((kind, k, delta), vals) in enumerate(sorted(groups.items(), key=lambda t: (t[0][0], t[0][2]))):
        vals.sort()
        lab = f"k = {k} (delta = {delta:.3f})" if kind == "jones" else (f"classical delta = 2" if kind == "classical" else f"generic delta = {delta}")
        ax.plot([v[0] for v in vals], [v[1] for v in vals], ls=style[kind][0], marker=style[kind][1], color=palette[i % len(palette)], label=lab)
    ax.set_yscale("symlog", linthresh=1e-14)
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, NullLocator
    ticks = [-1e-4, -1e-8, -1e-12, 0.0, 1e-12, 1e-8]
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_minor_locator(NullLocator())

    def plain(value, _pos):
        if value == 0:
            return "0"
        exp = int(round(math.log10(abs(value))))
        return ("-" if value < 0 else "") + f"1e{exp}"

    ax.yaxis.set_major_formatter(FuncFormatter(plain))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.axhline(0.0, color=OKABE["black"], lw=0.5)
    ax.set_xlabel("number of sewn diamonds N (10 interface points)")
    ax.set_ylabel("lambda_min / max|lambda| of T_sew^(N)")
    ax.legend(loc="upper right", frameon=False, fontsize=5.0)
    panel_label(ax, "b")

    ax = axes[2]
    sw = m5["sweep"]
    ax.plot([r["log10_Lambda"] for r in sw], [r["log10_k_lock"] for r in sw], color=OKABE["blue"], marker="o", ms=2.5,
            label="corner-algebra lock, slope -1 (max |e + 1| = %.0e)" % m5["elasticity_max_abs_dev"])
    lam_line = [-132.0 + i * 0.5 for i in range(271)]
    const = math.log10(3 * math.pi / m5["gamma_BI"])
    ax.plot(lam_line, [const - x for x in lam_line], color=OKABE["blue"], ls=":", lw=0.8,
            label="same lock for any input Lambda (no selection)")
    ax.plot([math.log10(m5["Lambda_obs_lP2"])], [m5["log10_kdS_target"]], marker="*", ms=8, color=OKABE["red"], ls="none",
            label="Wave 12 k_dS = 1.191e123")
    cand = m5["lambda_free_candidates"][0]
    ax.plot([math.log10(cand["implied_Lambda_lP2"])], [cand["log10_k"]], marker="D", color=OKABE["orange"], ls="none",
            label="Lambda-free root ln D_k^2 = k/2")
    ax.set_xlabel("log10 (Lambda l_P^2) input")
    ax.set_ylabel("log10 k_lock")
    ax.set_xlim(-132, 3)
    ax.set_ylim(-5, 135)
    ax.legend(loc="upper center", frameon=False, fontsize=5.0, bbox_to_anchor=(0.45, -0.2))
    panel_label(ax, "c")
    fig.tight_layout()
    return fig


def main() -> list:
    m1 = C.read_json(C.RESULTS / "m1_baseline.json")
    m2 = C.read_json(C.RESULTS / "m2_construction_A.json")
    m3 = C.read_json(C.RESULTS / "m3_construction_B_defect.json")
    m4 = C.read_json(C.RESULTS / "m4_sewing_entropy.json")
    m5 = C.read_json(C.RESULTS / "m5_ir_lock.json")
    written = []
    for stem, maker, args in (("fig1_area_law_entropy", fig1, (m4,)),
                              ("fig2_boost_defect_vs_746", fig2, (m1, m2, m3)),
                              ("fig3_sewing_positivity_ir_lock", fig3, (m4, m5))):
        fig = maker(*args)
        written += C.save_figure(fig, C.FIGURES / stem)
        plt.close(fig)
    C.write_json(C.RESULTS / "figures_manifest.json",
                 {"files": sorted(written), "sha256": {f: C.sha256_file(C.FIGURES / f) for f in sorted(written)}})
    return written


if __name__ == "__main__":
    print(main())
