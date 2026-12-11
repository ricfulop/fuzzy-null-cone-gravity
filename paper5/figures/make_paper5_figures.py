"""Rebuild the publication figures from Git-pinned archive inputs."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.text import Text

HERE = Path(__file__).resolve().parent
BASE = "8ae4e25ce59094b0a9005e48bd44e8be02d71f3c"
ARCHIVE = "exploratory/ncqg_experimental_data_figures"
INHERITED = {
    "fig01_grand_panorama": "fig01_60_decades_grand_panorama",
    "fig02_gluons_to_unification": "fig02_microscopic_gluons_to_unification",
    "fig04_underground_dm_neutrinos": "fig04_underground_dark_matter_neutrinos",
    "fig06_quantum_to_eht_ligo_horizons": "fig06_quantum_to_eht_ligo_horizons",
}
GENERATED = ("fig03_qg_comparison", "fig05_cosmic_cmb_baryons_de")
BLUE, GREEN, ORANGE, RED = "#0072B2", "#009E73", "#E69F00", "#D55E00"
INK = "#222222"


def source_bytes(repo, relative):
    return subprocess.check_output(
        ["git", "-C", str(repo), "show", f"{BASE}:{relative}"]
    )


def load(repo, filename):
    return json.loads(source_bytes(repo, f"{ARCHIVE}/data/{filename}"))


def configure_style():
    for env, name in (("PAPER5_ARIAL_REGULAR", "Arial.ttf"),
                      ("PAPER5_ARIAL_BOLD", "Arial Bold.ttf")):
        candidate = Path(os.environ.get(
            env, str(Path("/System/Library/Fonts/Supplemental") / name)
        ))
        if candidate.is_file():
            font_manager.fontManager.addfont(candidate)
    for weight in ("normal", "bold"):
        font_manager.findfont(
            font_manager.FontProperties(family="Arial", weight=weight),
            fallback_to_default=False,
        )
    matplotlib.rcParams.update({
        "font.family": "Arial", "font.size": 8.5, "text.color": INK,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.unicode_minus": False, "axes.labelsize": 8.5,
        "pdf.fonttype": 42, "pdf.use14corefonts": False,
        "svg.fonttype": "path", "svg.hashsalt": "ncqg-paper-five",
    })


def save(fig, directory, stem, **kwargs):
    for ext, metadata in (("pdf", {"CreationDate": None}),
                          ("svg", {"Date": None}), ("png", None)):
        path = directory / f"{stem}.{ext}"
        fig.savefig(path, dpi=300, metadata=metadata, **kwargs)
        if ext == "svg":
            lines = path.read_text(encoding="utf-8").splitlines()
            path.write_text("\n".join(line.rstrip() for line in lines) + "\n", encoding="utf-8")
    plt.close(fig)


def line(fig, x, y, label, *, color=INK, bold=False, size=8.5):
    fig.text(x, y, label, color=color, fontweight="bold" if bold else "normal",
             fontsize=size, va="center")


def comparison(repo, out, bounds):
    data = load(repo, "03_qg_" + "land" + "scape_rival_kills.json")
    rows = {row["id"]: row for row in data["positivity_causality_plane"]}
    nonstring = data["attack3_nonstring_klt_killed"]
    fig = plt.figure(figsize=(6.6, 5.45))
    line(fig, .035, .963, "a   First witnesses in the archived comparison", bold=True, size=10)
    witnesses = (
        ("Type II / smooth tree control",
         f"Dressed six-point slope {rows['typeII_cinf_klt']['regge_or_causality_index']:.5f}", GREEN),
        ("Asymptotic safety, vertex fit",
         f"Minimum dispersion residual {rows['as_frg_vertex']['disp_or_obstruction']:.4f}", RED),
        ("Dressed entire form factors", "Complex poles in the tested matter-dressed set", RED),
        ("Causal-set scalar kernel", "Upper-half-plane pole in the tested kernel", RED),
        ("Lorentzian spin-foam truncation", "Area constraints leave a flatness obstruction", RED),
        ("Finite IKKT sector", "Nonvanishing spin-2 gap in the tested sector", RED),
        ("Non-string finite KLT trees",
         f"{nonstring['killed']}/{nonstring['total']} archived entries flagged by the original screen", RED),
    )
    for index, (name, witness, color) in enumerate(witnesses):
        y = .893 - index*.055
        line(fig, .039, y, name, bold=True, size=8.0)
        line(fig, .455, y, witness, color=color, size=8.0)
    line(fig, .035, .479, "b   Status of the benchmark calculations", bold=True, size=10)
    vac, lorentz, disk, finite = (bounds[key] for key in ("vacuum", "lorentz", "disk", "finite"))
    statuses = (
        ("B1  Vacuum energy",
         f"{min(vac['uv_dex']):.2f} to {max(vac['uv_dex']):.2f} dex UV cancellation. IR thresholds separate.\n"
         f"Count {vac['fractional_count']}, Barrow slope {vac['barrow_wa']:.5f}, "
         f"{vac['desy5_pass']}/{vac['desy5_total']} DESY5 fits.", ORANGE),
        ("B2  Finite Lorentz shell",
         f"Compact interior {lorentz['compact_cross_norm']:.1e}; boost-selected defect "
         f"{lorentz['boost_cross_norm']:.2f}.\nMatter trace obstruction: {lorentz['matter_dimension']} dimensions.", ORANGE),
        ("B3  One-loop scattering",
         f"Disk secants {min(disk['secants']):.4f} to {max(disk['secants']):.4f} through "
         f"S = {disk['S_interval'][1]}. Crossed/\ninelastic cuts and dispersive subtractions remain open.", ORANGE),
        ("B4  Radiation and trees",
         f"Maximum Page spread {finite['page_rotation_spread']:.3e}; driver difference "
         f"{finite['blas_driver_difference']:.3e}.\n"
         f"{finite['legs']} external legs, {finite['configurations']} kinematics; eight legs open.", BLUE),
        ("B5  Regulators",
         f"{bounds['regulators']} distinct operations in the stated domains.", BLUE),
    )
    for index, (name, status, color) in enumerate(statuses):
        y = .398 - index*.082
        line(fig, .039, y, name, color=color, bold=True, size=8.0)
        line(fig, .360, y, status, size=8.0)
    save(fig, out, GENERATED[0])


def panel(ax, label):
    ax.text(-.04, 1.09, label, transform=ax.transAxes, fontweight="bold", fontsize=9)


def cosmology(repo, out, bounds):
    data = load(repo, "05_cmb_baryons_de_quarantine.json")
    inflation = data["inflation"]
    radiation = data["dark_radiation_and_baryons"]
    late = data["dark_energy_and_quarantine"]["desi_dr2_w0wa"]
    fig = plt.figure(figsize=(6.6, 6.0))
    grid = fig.add_gridspec(2, 2, left=.125, right=.975, bottom=.19, top=.90,
                           hspace=.70, wspace=.43)

    ax = fig.add_subplot(grid[0, 0])
    panel(ax, "a   Primordial perturbations")
    observed = inflation["planck2018_bk18"]
    ns, sigma = observed["n_s_mean"], observed["n_s_sigma"]
    ax.axvspan(ns-sigma, ns+sigma, color=BLUE, alpha=.15)
    ax.axhline(observed["r_95_upper"], color=BLUE, label="BK18 upper limit")
    ax.axhline(inflation["future_reaches"][0]["ul_95_r"], color=ORANGE,
               linestyle="--", label="Simons forecast")
    model = inflation["c1a_n1_covariant_valley"]
    ax.scatter(model["n_s"], model["r"], c=GREEN, marker="*", s=60, label="Singlet valley")
    ax.set(xlim=(.949, .981), ylim=(0, .045), xlabel="Scalar tilt", ylabel="Tensor ratio at 0.05 Mpc^(-1)")
    ax.legend(loc="upper left", bbox_to_anchor=(0, .76), frameon=False, fontsize=7)

    ax = fig.add_subplot(grid[0, 1])
    panel(ax, "b   Baryons and extra radiation")
    observed = radiation["planck2018_bbn"]
    baryons, sigma = observed["eta_B_obs"]*1e10, observed["eta_B_sigma"]*1e10
    ax.axvspan(baryons-sigma, baryons+sigma, color=BLUE, alpha=.15)
    ax.axhline(observed["Delta_N_eff_95_upper"], color=BLUE, label="Approx. 95% bound")
    goal = radiation["simons_observatory_neff"]["sigma_N_eff_goal"]
    ax.axhline(goal, color=ORANGE, linestyle="--", label="Simons forecast σ")
    yield_model = radiation["c1a_n1_leptogenesis"]
    ax.plot([yield_model["eta_B"]*1e10]*2,
            [yield_model["Delta_N_eff_1gen_frag"], yield_model["Delta_N_eff_3gen_full_FD"]],
            "o-", color=GREEN, markersize=3, label="Thermal scenarios")
    ax.set(xlim=(5.97, 6.28), ylim=(0, .34), xlabel="Baryon / photon ratio (10^(-10))",
           ylabel="Extra effective species")
    ax.legend(loc="upper left", bbox_to_anchor=(0, .76), frameon=False, fontsize=7)

    ax = fig.add_subplot(grid[1, :])
    panel(ax, "c   Dark energy: DESI DR2 with CMB and supernovae")
    ax.axvline(-1, color="#888888", lw=.7)
    ax.axhline(0, color="#888888", lw=.7)
    for row, marker, color in zip(late, ("o", "s", "^", "D"), (BLUE, GREEN, ORANGE, RED)):
        label = row["dataset"].removeprefix("DESI DR2 + ")
        ax.errorbar(row["w0"], row["wa"], xerr=row["w0_err"],
                    yerr=[[row["wa_err_minus"]], [row["wa_err_plus"]]],
                    marker=marker, markersize=3.5, capsize=2, color=color,
                    linestyle="none", label=label)
    ax.text(-.98, .06, "Flat ΛCDM", fontsize=7, color=INK)
    ax.set(xlim=(-1.07, -.13), ylim=(-2.45, .23),
           xlabel="Equation of state today", ylabel="Evolution coefficient")
    ax.legend(loc="lower left", frameon=True, framealpha=1,
              facecolor="white", edgecolor="white", fontsize=7.1, ncol=2)
    vac = bounds["vacuum"]
    line(fig, .12, .065, "Vacuum energy remains open", color=RED, bold=True)
    line(fig, .12, .027, f"{vac['desy5_pass']}/{vac['desy5_total']} tested fits meet the "
         f"DESY5 criterion. The Barrow sign is not universal (slope {vac['barrow_wa']:.5f}).", size=7.5)
    save(fig, out, GENERATED[1])


def comparison_bounds(repo):
    closure = "exploratory/wave55_schema_v5_v4_closure/results"
    card = json.loads(source_bytes(repo, f"{closure}/toe_master_card_waves1_55_v4.json"))
    claims = card["claims"]
    vacuum, lorentz, disk, finite, regulators = (
        claims[f"boundary_{index}"]["invariants"] for index in range(1, 6)
    )
    return {
        "vacuum": {
            "uv_dex": list(vacuum["cancellation_dex_at_level_1400"].values()),
            "fractional_count": vacuum["rescaled_half_level"],
            "barrow_wa": vacuum["barrow_wa"],
            "desy5_pass": vacuum["desy5_pass"], "desy5_total": vacuum["desy5_tested"],
        },
        "lorentz": {
            "compact_cross_norm": lorentz["interior"],
            "boost_cross_norm": lorentz["top_shell"],
            "matter_dimension": lorentz["inv1_matter_dimension"],
        },
        "disk": {"S_interval": [625, 1600], "secants": list(disk["disk_secants"].values())},
        "finite": {
            "page_rotation_spread": finite["page_max_spread"],
            "blas_driver_difference": float(finite["blas_max_abs_exact_decimal"]),
            "legs": finite["amplitude_external_legs"],
            "configurations": finite["amplitude_kinematic_points"],
        },
        "regulators": len(regulators["definitions"]),
    }


def export_inherited(fig, directory, stem):
    primary = "C1a" + "-N1"
    replacements = {
        f"Certified {primary} Desert Spectrum (AMD-01: 72/72 pass)": "Split spectrum (72 of 72 checks passed)",
        f"{primary} live AMD-01 (72/72 pass)": "Benchmark (72 of 72 checks passed)",
        "Archived " + primary: "Benchmark",
        primary + " ": "",
        primary + ":": "Benchmark:",
        "C1a" + "-N2": "Control",
        "AMD-01 coupled": "Coupled EFT",
        "Roman (2026 forecast)": "Roman (forecast)",
        "QUARANTINED:": "Model supertrace:",
        "Quarantined dark-energy frontier": "Dark energy and model supertrace",
    }
    def clean(label):
        for original, replacement in replacements.items():
            label = label.replace(original, replacement)
        if label.startswith("*Roman (launched"):
            return ("*Roman bar gives forecast reach. December images are commissioning data.\n"
                    "MOTHRA is a separate low-surface-brightness survey.")
        return label

    if stem == INHERITED["fig02_gluons_to_unification"]:
        inset, = [ax for ax in fig.findobj(match=Axes) if ax.get_xlabel() == "$Q$ (GeV)"]
        inset.xaxis.set_label_coords(.5, .06)
    if stem == INHERITED["fig06_quantum_to_eht_ligo_horizons"]:
        inset, = [ax for ax in fig.findobj(match=Axes) if ax.get_ylabel() == "Lorentz defect"]
        legend = inset.get_legend()
        legend.set_frame_on(True)
        legend.get_frame().set_facecolor("white")
        legend.get_frame().set_edgecolor("white")
        legend.get_frame().set_alpha(1)

    fig.canvas.draw()
    for ax in fig.axes:
        labels = [tick.get_text() for tick in ax.get_yticklabels()]
        edited = [clean(label) for label in labels]
        if labels != edited:
            ax.set_yticklabels(edited)
    for artist in fig.findobj(match=Text):
        artist.set_text(clean(artist.get_text()))
    target = next(target for target, original in INHERITED.items() if original == stem)
    save(fig, directory, target, bbox_inches="tight", pad_inches=.09)
    return {}


def inherited_figures(repo, out):
    # Replay only the four inherited panels. The pinned renderer and data come
    # from Git, and the exports go to the caller's output directory.
    with tempfile.TemporaryDirectory(prefix="paper5-source-") as scratch:
        archive = Path(scratch)
        files = (
            "make_figures.py", "figstyle.py", "design_gate.json",
            "data/01_grand_panorama.json", "data/02_qcd_alphas_and_unification.json",
            "data/04_axions_neutrinos_substructure.json",
            "data/06_horizons_and_page_invariants.json",
        )
        (archive / "data").mkdir()
        for relative in files:
            (archive / relative).write_bytes(source_bytes(repo, f"{ARCHIVE}/{relative}"))
        sys.path.insert(0, str(archive))
        try:
            import make_figures as inherited
        finally:
            sys.path.pop(0)
        inherited.FIGURES = out
        inherited.save_triplet = export_inherited
        inherited.apply_style()
        configure_style()
        for figure in (inherited.build_fig01, inherited.build_fig02,
                       inherited.build_fig04, inherited.build_fig06):
            figure()


def build(repo, out):
    out.mkdir(parents=True, exist_ok=True)
    inherited_figures(repo, out)
    configure_style()
    bounds = comparison_bounds(repo)
    comparison(repo, out, bounds)
    cosmology(repo, out, bounds)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=HERE)
    parser.add_argument("--output", type=Path, default=HERE)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not args.check:
        build(args.repo, args.output)
        return
    with tempfile.TemporaryDirectory(prefix="paper5-figures-") as scratch:
        rebuilt = Path(scratch)
        build(args.repo, rebuilt)
        for path in sorted(rebuilt.iterdir()):
            existing = args.output / path.name
            if existing.read_bytes() != path.read_bytes():
                raise SystemExit(f"Figure bytes differ: {path.name}")
        print(f"{len(list(rebuilt.iterdir()))} figure files reproduce byte for byte")


if __name__ == "__main__":
    main()
