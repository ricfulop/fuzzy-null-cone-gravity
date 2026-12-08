"""Figures for W44-LORENTZ3D (Arial only, PDF plus 300-dpi PNG, no mathtext).

fig1_comm15_scaling      worst deformed-commutator defect against area, and p^2 times the defect against the
                         closed-form constants 42 (graviton pair) and 10 (graviton-fermion pair)
fig2_unitarity           IR Hermiticity lower bound (p-independent) with the compact-star diagnostics, and the
                         best normalized margin of Lorentz-star-invariant forms per module
fig3_sewing_area         ghost counts per area for the three sign conventions, and the local area exponent
fig4_theorem_a           ||D|| against ||L|| for all 144 Theorem A instances, and ||D||/||L|| per boost direction
Reads results/verdict.json and results/s4_theorem_a_3d.json only.
"""
from __future__ import annotations

import math

import common as C  # noqa: E402

COL = {"A": "#0072B2", "B": "#D55E00", "B1": "#009E73"}
NAME = {"A": "3D-A  q = exp(i π/p)", "B": "3D-B  q = exp(-π/p)", "B1": "3D-B1  q = exp(-1/p)  (diagnostic)"}
MOD_COL = {"graviton": "#0072B2", "weyl": "#D55E00", "graviton_graviton": "#009E73", "graviton_weyl": "#CC79A7"}
MOD_NAME = {"graviton": "graviton (k0 = 2)", "weyl": "Weyl fermion (k0 = 1/2)", "graviton_graviton": "graviton x graviton",
            "graviton_weyl": "graviton x Weyl"}
DIR_MARK = {("x", "y"): "o", ("x", "z"): "s", ("y", "x"): "^", ("y", "z"): "v", ("z", "x"): "D", ("z", "y"): "P"}


def panel_label(ax, text):
    ax.text(-0.14, 1.04, text, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")


def fig1(plt, ver):
    dig = ver["digest"]["designs"]
    areas = C.AREAS
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.7))
    ax = axes[0]
    for kind in C.KINDS:
        d = dig[kind]
        ax.plot(areas, d["gg_worst_by_rung"], "-o", color=COL[kind], label=NAME[kind] + "  gg", ms=3)
        ax.plot(areas, d["gf_worst_by_rung"], "--s", color=COL[kind], label=NAME[kind] + "  gf", ms=2.6, mfc="white")
    sec = ver["digest"]["A_secondary_level"]
    ax.plot(areas, sec["gg_worst_by_rung"], ":", color="#555555", label="3D-A secondary level p2  gg")
    floor = max(dig[k]["exact_commutators_max_abs"] for k in C.KINDS)
    ax.axhline(floor, color="#999999", lw=0.8, ls="-.")
    ax.text(areas[-1], floor * 0.25, f"11 exact pairs: max {floor:.1e}", fontsize=6, color="#555555", ha="right",
            va="top")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    C.plain_log2_axis(ax, "x")
    C.plain_log_axis(ax, "y")
    ax.set_ylim(1e-18, 30)
    ax.tick_params(axis="x", labelrotation=45)
    ax.set_xlabel("area A (Planck units)")
    ax.set_ylabel("worst defect over the 15 commutators")
    ax.set_title("Deformed pairs [Lx,Ly], [Kx,Ky], [Lx,Ky], [Ly,Kx]")
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.13), frameon=False, ncol=1, fontsize=5.2)
    panel_label(ax, "a")
    ax = axes[1]
    for kind in C.KINDS:
        d = dig[kind]
        p_of = [C.p_primary(a) for a in areas]
        scale = 1.0 if kind == "B1" else math.pi ** 2
        ax.plot(areas, [v * p * p / scale for v, p in zip(d["gg_worst_by_rung"], p_of)], "-o", color=COL[kind], ms=3,
                label=NAME[kind] + "  gg")
        ax.plot(areas, [v * p * p / scale for v, p in zip(d["gf_worst_by_rung"], p_of)], "--s", color=COL[kind], ms=2.6,
                mfc="white", label=NAME[kind] + "  gf")
    for const, text in ((42.0, "42 = x(4x² - 1)/6 at x = 4"), (10.0, "10 = x(4x² - 1)/6 at x = 5/2")):
        ax.axhline(const, color="#999999", lw=0.8, ls="-.")
        ax.text(areas[-1], const * 1.06, text, fontsize=6, color="#555555", ha="right")
    ax.set_xscale("log", base=2)
    C.plain_log2_axis(ax, "x")
    ax.tick_params(axis="x", labelrotation=45)
    ax.set_ylim(0, 50)
    ax.set_xlabel("area A (Planck units)")
    ax.set_ylabel("p² x worst defect / c")
    ax.set_title("|δ(x)| = x(4x² - 1) c / (6 p²) + O(p^-4);  c = π² (3D-A, 3D-B), c = 1 (3D-B1)", fontsize=6.5)
    panel_label(ax, "b")
    fig.tight_layout()
    out = C.save_figure(fig, C.FIGURES / "fig1_comm15_scaling")
    plt.close(fig)
    return out


def fig2(plt, ver):
    dig = ver["digest"]["designs"]
    areas = C.AREAS
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.7))
    ax = axes[0]
    mods = ("f", "g", "gf", "gg")
    shades = {"f": "#56B4E9", "g": "#0072B2", "gf": "#E69F00", "gg": "#D55E00"}
    rows = C.read_json(C.RESULTS / "s2_unitarity.json")
    for mod in mods:
        vals = [r["ir"][mod]["lb"] for r in rows["A"]["rows"]]
        valsb = [r["ir"][mod]["lb"] for r in rows["B"]["rows"]]
        ax.plot(areas, vals, "-o", color=shades[mod], ms=3, label=f"lower bound 2 max|a - b|, {mod} (3D-A)")
        ax.plot(areas, valsb, "none", marker="x", color=shades[mod], ms=4)
    ax.plot(areas, dig["A"]["ir"]["compact_L_two_particle_defect_by_rung"], ":", color="#333333", marker=".",
            label="3D-A compact star, gg rotation defect")
    ax.plot(areas, dig["A"]["lorentz_star_wrong_orientation_by_rung"], "--", color="#777777",
            label="3D-A Lorentz star, coproduct-orientation residual")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    C.plain_log2_axis(ax, "x")
    C.plain_log_axis(ax, "y")
    ax.set_ylim(1e-3, 40)
    ax.tick_params(axis="x", labelrotation=45)
    ax.set_xlabel("area A (Planck units)")
    ax.set_ylabel("||(X - X†) ψ|| lower bound / residual")
    ax.set_title("IR Hermiticity: K_z bound is p-independent (x = 3D-B)")
    ax.legend(loc="lower left", frameon=False, fontsize=5.2)
    panel_label(ax, "a")
    ax = axes[1]
    order = ("dirac", "g", "v", "g_dirac", "dirac_dirac", "g_g")
    width = 0.38
    for j, kind in enumerate(("A", "B")):
        margins = [dig[kind]["uv"]["lorentz_margin_by_module_top"][m] for m in order]
        xs = [i + (j - 0.5) * width for i in range(len(order))]
        ax.bar(xs, margins, width=width, color=COL[kind], label=NAME[kind] + ": Lorentz star")
        ax.axhline(dig[kind]["uv"]["compact_margin_min"], color=COL[kind], ls="--", lw=0.8)
    ax.text(len(order) - 0.6, dig["B"]["uv"]["compact_margin_min"] + 0.02, "compact star: min margin > 0",
            fontsize=6, ha="right", color="#333333")
    for i, m in enumerate(order):
        sing = dig["A"]["uv"]["singlet_dim_top"][m]
        forms = dig["A"]["uv"]["lorentz_forms_top"][m]
        label = f"{forms} form" + ("" if forms == 1 else "s") + f"\n{sing} singlet" + ("" if sing == 1 else "s")
        ax.text(i, -0.6, label, fontsize=5.2, ha="center", va="top")
        if sing:
            ax.text(i, -0.03, "max ~ 0:\nPSD, rank 2", fontsize=5.2, ha="center", va="top")
    ax.axhline(0.0, color="black", lw=0.6)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(["(1/2,0)+(0,1/2)", "graviton", "(1/2,1/2)", "g x Dirac", "Dirac x Dirac", "g x g"],
                       rotation=20, fontsize=6)
    ax.set_ylim(-0.85, 0.25)
    ax.set_ylabel("best min eigenvalue of a unit invariant form")
    ax.set_title("UV: no positive-definite Lorentz-star form (top rung)")
    ax.legend(loc="upper left", frameon=False, fontsize=5.5)
    panel_label(ax, "b")
    fig.tight_layout()
    out = C.save_figure(fig, C.FIGURES / "fig2_unitarity")
    plt.close(fig)
    return out


def fig3(plt, ver):
    dig = ver["digest"]["designs"]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6))
    ax = axes[0]
    s = dig["A"]["sewing"]
    labels = ["naive Fermi loop", "full-word Koszul", "graded tensor product"]
    pure = [s["naive_ghosts_per_area"], s["fullword_ghosts_per_area"], s["graded_ghosts_per_area"]]
    mixed = [s["mixed_naive_ghosts_per_area"], s["mixed_fullword_ghosts_per_area"], s["mixed_graded_ghosts_per_area"]]
    xs = range(len(labels))
    ax.bar([x - 0.2 for x in xs], pure, width=0.38, color="#0072B2", label="fermion sectors n_L, n_R <= 8")
    ax.bar([x + 0.2 for x in xs], mixed, width=0.38, color="#E69F00", label="graviton + fermion sectors n <= 6")
    for x, v in zip(xs, pure):
        ax.text(x - 0.2, v + 15, str(v), ha="center", fontsize=6)
    for x, v in zip(xs, mixed):
        ax.text(x + 0.2, v + 15, str(v), ha="center", fontsize=6)
    ax.set_xticks(list(xs))
    ax.set_xticklabels(labels, fontsize=6.5)
    ax.set_ylim(0, 1150)
    ax.set_ylabel("negative-norm states per area (all designs)")
    ax.set_title("Koszul-graded sewing of the doubled corner")
    ax.legend(loc="upper right", frameon=False)
    panel_label(ax, "a")
    ax = axes[1]
    areas = C.AREAS[1:]
    for kind in C.KINDS:
        ax.plot(areas, dig[kind]["area"]["alpha_local_series"], "-o", color=COL[kind], ms=3 if kind != "B1" else 2,
                label=NAME[kind])
    ax.axhline(1.0, color="#999999", lw=0.8, ls="-.")
    ax.set_xscale("log", base=2)
    C.plain_log2_axis(ax, "x")
    ax.tick_params(axis="x", labelrotation=45)
    ax.set_xlabel("area A (Planck units)")
    ax.set_ylabel("local exponent α = d log S / d log A")
    ax.set_title(f"Area law with 48 chiral fermions: α = {dig['A']['area']['alpha_local_top']:.4f} at the top rung")
    ax.legend(loc="lower right", frameon=False)
    panel_label(ax, "b")
    fig.tight_layout()
    out = C.save_figure(fig, C.FIGURES / "fig3_sewing_area")
    plt.close(fig)
    return out


def fig4(plt, s4):
    rows = s4["rows"]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.7))
    ax = axes[0]
    seen = set()
    for r in rows:
        key = (r["module"], r["state"])
        lab = None
        if key not in seen:
            seen.add(key)
            lab = MOD_NAME[r["module"]] + (", trace state" if r["state"] == "trace" else ", BW state")
        ax.plot(r["l_norm"], r["d_norm"], marker="o" if r["state"] == "bw" else "x", ls="none",
                color=MOD_COL[r["module"]], ms=3, mfc="none" if r["state"] == "bw" else None, label=lab)
    top = max(r["d_norm"] for r in rows) * 1.08
    ax.plot([0, top], [0, top], color="black", lw=0.7, label="||D|| = ||L||")
    ax.set_xlim(0, top)
    ax.set_ylim(0, top)
    ax.set_xlabel("||L_b||_ρ")
    ax.set_ylabel("||D||_ρ,  D = [K_a, Y] + i L_b")
    ax.set_title("Theorem A in 3+1D: 144 instances, all above the diagonal")
    ax.legend(loc="upper left", frameon=False, fontsize=5.2)
    panel_label(ax, "a")
    ax = axes[1]
    for module in ("graviton", "weyl"):
        for (a, b), mark in DIR_MARK.items():
            pts = sorted((r["p"], r["d_norm"] / r["l_norm"]) for r in rows
                         if r["module"] == module and r["state"] == "bw" and r["boost"] == a and r["rotation"] == b)
            ax.plot([p for p, _ in pts], [v for _, v in pts], ls="-", lw=0.6, marker=mark, ms=3, mfc="none",
                    color=MOD_COL[module],
                    label=(f"{MOD_NAME[module]}" if (a, b) == ("x", "y") else None))
    for (a, b), mark in DIR_MARK.items():
        ax.plot([], [], ls="none", marker=mark, color="#555555", mfc="none", label=f"boost {a}, rotation {b}")
    ax.axhline(1.0, color="black", lw=0.7)
    ax.set_xlabel("level p (q-GN comparison modules)")
    ax.set_ylabel("||D||_ρ / ||L_b||_ρ  (BW state)")
    ax.set_title("Six boost/rotation instances coincide (spread < 1e-14)")
    ax.legend(loc="upper right", frameon=False, fontsize=5.0, ncol=2)
    ax.set_ylim(0.98, 1.16)
    panel_label(ax, "b")
    fig.tight_layout()
    out = C.save_figure(fig, C.FIGURES / "fig4_theorem_a")
    plt.close(fig)
    return out


def main() -> list:
    plt = C.setup_matplotlib()
    ver = C.read_json(C.RESULTS / "verdict.json")
    s4 = C.read_json(C.RESULTS / "s4_theorem_a_3d.json")
    written = []
    written += fig1(plt, ver)
    written += fig2(plt, ver)
    written += fig3(plt, ver)
    written += fig4(plt, s4)
    return written


if __name__ == "__main__":
    print(main())
