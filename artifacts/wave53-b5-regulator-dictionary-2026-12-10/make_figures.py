"""Render four Arial-only vector PDFs and 300-dpi PNGs from verified Boundary 5 records."""
from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
import re
import subprocess

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import FuncFormatter
from PIL import Image

from verdict import GATE, HERE, canonical, digest, parse, require

RESULTS = HERE / "results"
FIGURES = HERE / "figures"
FIG_DATA_OUT = RESULTS / "figure_data.json"

BLUE = "#245785"
ORANGE = "#bd581b"
GREEN = "#347768"
PURPLE = "#6c4f8c"
RED = "#a93226"
GREY = "#676e75"


def log_tick(value: float, _pos) -> str:
    if value <= 0:
        return ""
    exp = round(math.log10(value))
    if abs(math.log10(value) - exp) > 1e-6:
        return ""
    return f"1e{exp}"


def configure_theme() -> None:
    font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 8.5,
            "axes.labelsize": 8.5,
            "xtick.labelsize": 7.5,
            "ytick.labelsize": 7.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.axisbelow": True,
            "axes.grid": True,
            "grid.alpha": 0.16,
            "legend.frameon": False,
            "pdf.fonttype": 42,
            "savefig.dpi": 300,
            "axes.formatter.use_mathtext": False,
        }
    )


def panel_tag(ax, letter: str) -> None:
    ax.text(-0.12, 1.04, letter, transform=ax.transAxes, weight="bold", fontsize=10, ha="left", va="bottom")


def build_figure_data(packet: dict) -> dict:
    b5a = packet["pillar_b5a"]
    b5b = packet["pillar_b5b"]
    return {
        "01_r1_r2_gaunt_residuals": {
            "L": b5a["bandlimits"],
            "scalar_q": [r["quartic"]["relative_missing_norm"] for r in b5a["scalar_boundary_residuals"]],
            "scalar_s": [r["sextic"]["relative_missing_norm"] for r in b5a["scalar_boundary_residuals"]],
            "scalar_o": [r["octic"]["relative_missing_norm"] for r in b5a["scalar_boundary_residuals"]],
            "spin2_q_s0": [r["quartic_s0_channel"]["relative_missing_norm"] for r in b5a["spin2_tensor_residuals"]],
            "spin2_q_s4": [r["quartic_s4_channel"]["relative_missing_norm"] for r in b5a["spin2_tensor_residuals"]],
            "fixed_p2_q": [r["quartic"]["relative_missing_norm"] for r in b5a["scalar_fixed_P2_residuals"]],
            "fixed_p2_s": [r["sextic"]["relative_missing_norm"] for r in b5a["scalar_fixed_P2_residuals"]],
            "fixed_p2_o": [r["octic"]["relative_missing_norm"] for r in b5a["scalar_fixed_P2_residuals"]],
        },
        "02_einstein_angular_density": {
            "eps": [r["eps"] for r in b5a["einstein_angular_density"]["eps_scan"]],
            "pade_width": [r["pade_rel_bracket_width"] for r in b5a["einstein_angular_density"]["eps_scan"]],
            "r2_err_by_L": {
                str(L): [r["R2_rel_errors_by_L"][str(L)] for r in b5a["einstein_angular_density"]["eps_scan"]]
                for L in (2, 4, 6, 8, 12, 16)
            },
            "series_orders": [r["order"] for r in b5a["einstein_angular_density"]["L2_series_orders"]],
            "series_r1_abs": [abs(float(Fraction(r["R1"]))) for r in b5a["einstein_angular_density"]["L2_series_orders"]],
            "series_r2_abs": [abs(float(Fraction(r["R2"]))) for r in b5a["einstein_angular_density"]["L2_series_orders"]],
        },
        "03_r3_r4_scale_and_horizon": {
            "r3_names": [r["name"] for r in b5b["r3_thresholds"]],
            "r3_E": [r["energy_GeV"] for r in b5b["r3_thresholds"]],
            "r3_kappaC": [r["kappa_compton_4pi_MP2_over_E2"] for r in b5b["r3_thresholds"]],
            "r3_kH": [r["horizon_level_kH"] for r in b5b["r3_thresholds"]],
            "r4_A": [r["A_ellP2"] for r in b5b["r4_horizon_rungs"]],
            "r4_k": [r["level_k"] for r in b5b["r4_horizon_rungs"]],
            "r4_EC": [r["E_compton_GeV"] for r in b5b["r4_horizon_rungs"]],
            "r4_EH": [r["E_horizon_GeV"] for r in b5b["r4_horizon_rungs"]],
            "r4_admitted": [r["admitted_W48"] for r in b5b["r4_horizon_rungs"]],
            "A_min_W48": b5b["area_floors"]["recalibrated_W48_A_min_ellP2"],
            "k_min_W48": b5b["area_floors"]["recalibrated_W48_k_min"],
            "Lambda_sp": b5b["Lambda_sp_W48_GeV"],
            "M_U": [r["energy_GeV"] for r in b5b["r3_thresholds"] if r["name"] == "M_U"][0],
        },
        "04_dynamical_counterexamples": {
            "C_comm": b5b["counterexamples"]["C4_commutator_decay_inversion"]["asymptotic_C_comm_p2"],
            "MP_GeV": b5b["MP_GeV"],
            "r3_E": [r["energy_GeV"] for r in b5b["r3_thresholds"][1:]],
            "r3_kH": [r["horizon_level_kH"] for r in b5b["r3_thresholds"][1:]],
            "r4_EH": [r["E_horizon_GeV"] for r in b5b["r4_horizon_rungs"]],
            "r4_comm": [r["comm_defect"] for r in b5b["r4_horizon_rungs"]],
            "MZ": b5b["r3_thresholds"][1]["energy_GeV"],
            "MU": b5b["r3_thresholds"][8]["energy_GeV"],
            "c3": b5b["counterexamples"]["C3_gauge_unification_failure"],
        },
    }


def draw_01(d: dict):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 3.3), layout="constrained")
    panel_tag(a, "a")
    panel_tag(b, "b")

    L = d["L"]
    a.plot(L, d["spin2_q_s4"], "-s", ms=4.5, lw=1.4, color=RED, label="Spin-2 quartic (s=4 channel)")
    a.plot(L, d["scalar_o"], "-^", ms=4.5, lw=1.3, color=PURPLE, label="Scalar octic (u = P_L)")
    a.plot(L, d["scalar_q"], "-o", ms=4.5, lw=1.4, color=BLUE, label="Scalar quartic (u = P_L)")
    a.plot(L, d["spin2_q_s0"], "--D", ms=4.0, lw=1.3, color=GREEN, label="Spin-2 quartic (s=0 channel)")
    a.set_xticks(L)
    a.set(xlabel="Harmonic bandlimit L (N = L + 1)", ylabel="Relative residual ||Q_L|| / ||full||", ylim=(0.0, 1.08), xlim=(1.5, 16.5))
    a.legend(loc="lower right", fontsize=7.0)

    b.plot(L, d["fixed_p2_q"], "-o", ms=4.5, lw=1.5, color=BLUE, label="Quartic (p=4, exact for L >= 4)")
    b.plot(L, d["fixed_p2_s"], "-s", ms=4.5, lw=1.5, color=ORANGE, label="Sextic (p=6, exact for L >= 6)")
    b.plot(L, d["fixed_p2_o"], "-^", ms=4.5, lw=1.5, color=GREEN, label="Octic (p=8, exact for L >= 8)")
    b.annotate("L=2: 12/35", xy=(2, d["fixed_p2_q"][0]), xytext=(4.4, 0.58), fontsize=7.0, color=BLUE,
               arrowprops={"arrowstyle": "->", "color": BLUE, "lw": 0.8})
    b.annotate("L=4: 324/4081", xy=(4, d["fixed_p2_s"][2]), xytext=(5.6, 0.28), fontsize=7.0, color=ORANGE,
               arrowprops={"arrowstyle": "->", "color": ORANGE, "lw": 0.8})
    b.annotate("L=6: 5184/339625", xy=(6, d["fixed_p2_o"][3]), xytext=(7.8, 0.13), fontsize=7.0, color=GREEN,
               arrowprops={"arrowstyle": "->", "color": GREEN, "lw": 0.8})
    b.set_xticks(L)
    b.set(xlabel="Harmonic bandlimit L (fixed u = P_2)", ylabel="Relative residual ||Q_L|| / ||full||", ylim=(-0.03, 0.74), xlim=(1.5, 16.5))
    b.legend(loc="upper right", fontsize=7.0)
    return fig


def draw_02(d: dict):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 3.3), layout="constrained")
    panel_tag(a, "a")
    panel_tag(b, "b")

    eps = d["eps"]
    styles = [
        ("2", BLUE, "-o", "L = 2"),
        ("4", ORANGE, "-s", "L = 4"),
        ("6", GREEN, "-^", "L = 6"),
        ("8", PURPLE, "-D", "L = 8"),
        ("12", RED, "--v", "L = 12"),
        ("16", GREY, ":x", "L = 16"),
    ]
    for key, color, fmt, lbl in styles:
        a.semilogy(eps, d["r2_err_by_L"][key], fmt, ms=3.8, lw=1.2, color=color, label=lbl)
    a.yaxis.set_major_formatter(FuncFormatter(log_tick))
    a.set(xlabel="Conformal deformation amplitude eps", ylabel="Relative error |R1 - R2(L)| / R1", ylim=(1e-41, 1.0), xlim=(0.0, 0.53))
    a.legend(loc="lower right", ncol=2, fontsize=6.8)

    orders = d["series_orders"]
    b.semilogy(orders, d["series_r1_abs"], "-o", ms=4.5, lw=1.4, color=BLUE, label="Paper I exact |c_n| (R1)")
    b.semilogy(orders, d["series_r2_abs"], "--s", ms=4.0, lw=1.3, color=ORANGE, label="L=2 projected |c_n| (R2)")
    b.axvline(3.5, color=GREY, ls=":", lw=1.0)
    b.text(3.7, 3.0, "n >= 4 diverge\n(diff = -216/1225)", fontsize=6.8, color=GREY, va="top")
    b.set_xticks(orders)
    b.yaxis.set_major_formatter(FuncFormatter(log_tick))
    b.set(xlabel="Taylor order n in eps^n (L = 2)", ylabel="Coefficient magnitude |c_n|", ylim=(1e-4, 5.0))
    b.legend(loc="lower left", fontsize=7.0)
    return fig


def draw_03(d: dict):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 3.3), layout="constrained")
    panel_tag(a, "a")
    panel_tag(b, "b")

    E = d["r3_E"]
    a.loglog(E, d["r3_kH"], "-o", ms=4.0, lw=1.4, color=BLUE, label="Horizon k_H(E) = 8 pi^2 M_P^2 / E^2 (slope -2)")
    a.loglog(E, d["r3_kappaC"], "--s", ms=3.5, lw=1.2, color=GREEN, label="Compton 4 pi M_P^2 / E^2 (slope -2)")
    a.loglog(E, E, ":", lw=1.4, color=ORANGE, label="Naive k = E / (1 GeV) (opposite slope +1)")
    a.axhline(d["k_min_W48"], color=RED, ls="-.", lw=0.9, label="Species floor k(A_min) = 2.94e5")
    for idx, label, tx, ty in (
        (1, "M_Z", 4e3, 1e35),
        (7, "f_a", 1e13, 1e19),
        (8, "M_U", 1e12, 1e2),
        (9, "Lambda_sp", 2e17, 2e9),
    ):
        a.annotate(label, xy=(E[idx], d["r3_kH"][idx]), xytext=(tx, ty),
                   fontsize=6.6, color=BLUE, ha="center",
                   arrowprops={"arrowstyle": "->", "color": BLUE, "lw": 0.6})
    a.xaxis.set_major_formatter(FuncFormatter(log_tick))
    a.yaxis.set_major_formatter(FuncFormatter(log_tick))
    a.set(xlabel="RG energy scale E (GeV)", ylabel="Dimensionless level k", xlim=(0.1, 1e19), ylim=(1e-1, 1e43))
    a.legend(loc="upper right", fontsize=6.3)

    A = d["r4_A"]
    EH = d["r4_EH"]
    EC = d["r4_EC"]
    adm = d["r4_admitted"]
    sub_A = [x for x, f in zip(A, adm, strict=True) if not f]
    sub_EH = [y for y, f in zip(EH, adm, strict=True) if not f]
    adm_A = [x for x, f in zip(A, adm, strict=True) if f]
    adm_EH = [y for y, f in zip(EH, adm, strict=True) if f]
    b.loglog(sub_A, sub_EH, "o-", ms=4.0, lw=1.2, color=ORANGE, label="Sub-species rungs (11: E_H > Lambda_sp)")
    b.loglog(adm_A, adm_EH, "s-", ms=4.5, lw=1.4, color=BLUE, label="Admitted rungs (4: E_H <= Lambda_sp)")
    b.loglog(A, EC, "--", lw=1.1, color=GREEN, label="Compton E_C(A) = 4 sqrt(pi) M_P / sqrt(A)")
    b.axvline(d["A_min_W48"], color=RED, ls="-.", lw=1.0, label="A_min(411) = 1.177e6")
    b.axhline(d["Lambda_sp"], color=GREY, ls="--", lw=0.9, label="Lambda_sp = 3.989e16 GeV")
    b.axhline(d["M_U"], color=PURPLE, ls=":", lw=1.0, label="M_U = 1.679e16 GeV")
    b.xaxis.set_major_formatter(FuncFormatter(log_tick))
    b.yaxis.set_major_formatter(FuncFormatter(log_tick))
    b.set(xlabel="Horizon area A (Planck areas)", ylabel="Matched energy scale (GeV)", xlim=(600, 3e7), ylim=(6e14, 3.5e18))
    b.legend(loc="lower left", fontsize=6.0, frameon=True, facecolor="white", framealpha=0.94, edgecolor="none")
    return fig


def draw_04(d: dict):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 3.3), layout="constrained")
    panel_tag(a, "a")
    panel_tag(b, "b")

    C = d["C_comm"]
    E = d["r3_E"]
    phys = [C / ((k + 2.0) ** 2) for k in d["r3_kH"]]
    naive = [C / ((e + 2.0) ** 2) for e in E]
    a.loglog(E, phys, "-o", ms=3.8, lw=1.4, color=BLUE, label="Physical horizon-matched (slope +4)")
    a.loglog(E, naive, "--s", ms=3.8, lw=1.4, color=ORANGE, label="Naive k = E / (1 GeV) (slope -2)")
    a.loglog(d["r4_EH"], d["r4_comm"], "^", ms=4.0, color=GREEN, label="Pinned 15 R4 cavity rungs (60 dps)")
    a.annotate("65.6 dex gap\nat M_Z", xy=(d["MZ"], phys[0]), xytext=(1e4, 1e-70), fontsize=6.8, color=RED,
               arrowprops={"arrowstyle": "->", "color": RED, "lw": 0.8})
    a.annotate("20.0 dex gap\nat M_U", xy=(d["MU"], naive[7]), xytext=(2e11, 1e-47), fontsize=6.8, color=RED,
               arrowprops={"arrowstyle": "->", "color": RED, "lw": 0.8})
    a.xaxis.set_major_formatter(FuncFormatter(log_tick))
    a.yaxis.set_major_formatter(FuncFormatter(log_tick))
    a.set(xlabel="Energy scale E (GeV)", ylabel="Commutator defect norm", xlim=(30, 1e19), ylim=(1e-74, 1e0))
    a.legend(loc="lower right", fontsize=6.5)

    c3 = d["c3"]
    mz_inv = c3["inv_alpha_at_MZ"]
    naive_inv = c3["inv_alpha_1loop_SM_at_k_Amax_GeV"]
    alpha_u_inv = 1.0 / 0.028925267557244578
    xs = [0, 1, 2]
    b.plot(xs, [mz_inv["alpha1_inv"], naive_inv["alpha1_inv"], alpha_u_inv], "-o", ms=5, lw=1.4, color=BLUE, label="alpha_1^-1 (U(1)_Y)")
    b.plot(xs, [mz_inv["alpha2_inv"], naive_inv["alpha2_inv"], alpha_u_inv], "-s", ms=5, lw=1.4, color=GREEN, label="alpha_2^-1 (SU(2)_L)")
    b.plot(xs, [mz_inv["alpha3_inv"], naive_inv["alpha3_inv"], alpha_u_inv], "-^", ms=5, lw=1.4, color=ORANGE, label="alpha_3^-1 (SU(3)_c)")
    b.annotate("Spread = 31.53\n(4.0e9x below M_U)", xy=(1, naive_inv["alpha1_inv"]), xytext=(0.68, 59.5),
               fontsize=6.8, color=RED, arrowprops={"arrowstyle": "->", "color": RED, "lw": 0.8})
    b.annotate("C1a-N1 unified\n(res = 1.5e-13)", xy=(2, alpha_u_inv), xytext=(1.42, 49.0),
               fontsize=6.8, color=BLUE, arrowprops={"arrowstyle": "->", "color": BLUE, "lw": 0.8})
    b.set_xticks(xs, ["M_Z\n(91.2 GeV)", "Naive k(2^24)\n(4.19e6 GeV)", "C1a-N1 M_U\n(1.68e16 GeV)"])
    b.set(ylabel="Inverse gauge coupling alpha_i^-1", ylim=(0, 68), xlim=(-0.25, 2.35))
    b.legend(loc="lower right", fontsize=7.0)
    return fig


DRAWERS = {
    "01_r1_r2_gaunt_residuals": draw_01,
    "02_einstein_angular_density": draw_02,
    "03_r3_r4_scale_and_horizon": draw_03,
    "04_dynamical_counterexamples": draw_04,
}


def verify_figures(names: list[str]) -> None:
    forbidden = [bytes(codes) for codes in GATE["forbidden_byte_sequences"]]
    for name in names:
        png = FIGURES / f"{name}.png"
        pdf = FIGURES / f"{name}.pdf"
        require(png.is_file() and pdf.is_file(), f"missing figure output for {name}")
        with Image.open(png) as img:
            dpi = img.info.get("dpi", (0, 0))
            require(img.size == (2280, 990), f"unexpected PNG size for {name}: {img.size}")
            require(all(abs(x - 300.0) < 0.05 for x in dpi), f"PNG DPI != 300 for {name}: {dpi}")
        fonts_out = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        require(bool(fonts_out), f"no embedded fonts found in {pdf.name}")
        for line in fonts_out:
            require(
                bool(re.match(r"^\S*\+Arial(?:MT|[-A-Za-z]*)\s", line)),
                f"non-Arial font in {pdf.name}: {line}",
            )
        txt = subprocess.check_output(["pdftotext", str(pdf), "-"]).lower()
        require(not any(tok in txt for tok in forbidden), f"banned text token found in {pdf.name}")


def main(checking: bool = False) -> None:
    packet = parse((RESULTS / "regulator_dictionary_packet.json").read_bytes())
    fig_data = build_figure_data(packet)
    blob = (json.dumps(fig_data, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    if checking:
        require(FIG_DATA_OUT.is_file(), f"missing {FIG_DATA_OUT}")
        saved = parse(FIG_DATA_OUT.read_bytes())
        require(digest(canonical(saved)) == digest(canonical(fig_data)), "figure_data.json drift")
    else:
        FIGURES.mkdir(exist_ok=True)
        FIG_DATA_OUT.write_bytes(blob)
        configure_theme()
        for name, fn in DRAWERS.items():
            fig = fn(fig_data[name])
            fig.savefig(FIGURES / f"{name}.png", dpi=300)
            fig.savefig(FIGURES / f"{name}.pdf", metadata={"CreationDate": None, "ModDate": None})
            plt.close(fig)
    verify_figures(list(DRAWERS))
    print(f"Verified {len(DRAWERS)} Arial-only PDFs + 300-dpi PNGs (0 banned pdftotext tokens).")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    main(p.parse_args().check)
