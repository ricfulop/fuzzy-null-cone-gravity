"""Render the Markdown summary from the numerical records."""
from pathlib import Path

from summarize import CONTOURS, read


def line(items):
    return "| " + " | ".join(items) + " |"


def fmt(x, decimals=3):
    return f"{float(x):.{decimals}f}" if x is not None else "—"


def metrics(r, side):
    return f'{fmt(r[side]["phase"])} ± {fmt(r[side]["phase_se"])}'


def short_root(root):
    if root is None:
        return "—"
    return f'{fmt(root["f"], 6)} / {fmt(root["R_over_r"], 4)}'


def main():
    a = read("summary.json")
    names = ["Euclidean SU(3)", "Euclidean SU(4)", "Euclidean SU(5)",
             "Lorentzian SU(4), 0.5", "Lorentzian SU(4), 1.0", "Lorentzian SU(4), 1.25"]
    report = [
        "# Wave 26 Track 2B", "",
        f'**{a["verdict"]}**. **link2_full_pass_granted = false**. The exact-Jacobian contour '
        "met the kernel and boundary controls. The learned contours did not deliver a qualified "
        "sign-problem improvement. The independent planar calculation reproduced the published "
        "SO(4) and SO(7) third-order values. SO(3) has the lowest free energy within the "
        "literature-guided extent window. The unrestricted ranking of extended stationary roots "
        "selects an extreme SO(2) branch.", "",
        "## Held-out contour results", "",
        "| Benchmark | Phase modulus, real → trained (1 SE each) | Denominator SNR, real → trained | Map + log det / real evaluation | Complex evaluation / real evaluation |",
        "| --- | --- | --- | ---: | ---: |",
    ]
    for label, (name, _) in zip(names, CONTOURS):
        x = read(name+".json")
        report.append(line([label, f'{metrics(x, "real")} → {metrics(x, "deformed")}',
                            f'{fmt(x["real"]["snr"])} → {fmt(x["deformed"]["snr"])}',
                            f'{100*x["timing"]["map_over_reference"]:.3f}%',
                            f'{fmt(x["timing"]["combined_ratio"])}×']))
    d = a["local_validations"]
    e3 = read("euclidean_su3.json")
    e4 = read("euclidean_su4.json")
    error = max(t["paired_error"] for t in d["toy"])

    def differences(r):
        active = r["active_control"]
        return ", ".join(fmt(v, 2) for v in [active["partition_change_z"], *active["obs_change_z"]])

    report += [
        "", f'The maximum analytical-versus-dense log-det difference was '
        f'{d["max_complex_logdet_error"]:.3e} across {d["jacobian_checks"]} tests. '
        f'The maximum real/deformed toy quadrature difference was {error:.3e}. '
        f'The SU(3) conditional-Gaussian holdouts crossed the sign boundary '
        f'{e3["sign_flips_by_start"][0]} and {e3["sign_flips_by_start"][1]} times. '
        f'The partition, Ward and angular insertion differences for the fixed nonzero chart were '
        f'{differences(e3)} standard errors for SU(3) and {differences(e4)} for SU(4). '
        'The exact Ward values are 144 and 270. Euclidean phase errors are wider than in X24I.',
        "", "## Independent planar PMS results", "",
        "Each populated cell shows free-energy density / extent ratio R/r. An empty order-two cell "
        "means the scan found no physically extended stationary point. Every root and covariance "
        "curve is retained in [gem_results.json](gem_results.json). Exact coefficients are in [gem_polynomials.json](gem_polynomials.json).",
        "", "| d | Order 2 roots found | Order 2 extended | Order 3 lowest extended | Order 3 extent window |",
        "| ---: | ---: | ---: | ---: | ---: |",
    ]
    for x, y in zip(a["gem_order2"], a["gem_order3"]):
        report.append(line([str(x["d"]), "Singular" if x["d"] == 10 else str(x["roots"]),
                            short_root(x["lowest_extended_root"]), short_root(y["lowest_extended_root"]),
                            short_root(y["comparison_window_root"])]))
    report += ["", f'Maximum refined PMS residual {a["max_pms_residual"]:.3e}.',
               "", "| Dimensional control | Order 2 roots | Order 3 lowest extended root |",
               "| --- | ---: | ---: |"]
    g = read("gem_results.json")
    for label in a["dimensional_calibrations"]:
        b, c = [r for r in g if r["label"] == label]
        root = next((x for x in c["roots"] if x["strictly_extended"]), None)
        report.append(line([label, str(len(b["roots"])), short_root(root)]))
    report += ["", "![Finite-N phase and planar free energy](summary.png)", "",
               ("E denotes Euclidean. L denotes Lorentzian and includes the temporal cutoff. "
                "Phase error bars are one block-jackknife standard error. Planar points are results "
               "of the truncated calculations. [Vector figure](summary.pdf)"), "",
               "[Methods, benchmarks and replay](methods.md) · [Evidence hashes](manifest.json)", ""]
    Path("report.md").write_text("\n".join(report))


if __name__ == "__main__":
    main()
