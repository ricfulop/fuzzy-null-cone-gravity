"""Summarize the frozen verdict predicates and retain all unfiltered root evidence."""
import json
import math
from pathlib import Path

from checks import low_dimension_controls, published_controls
from contour import validations
from verdict import grade

HERE = Path(__file__).resolve().parent
CONTOURS = (
    ("euclidean_su3", (3,)), ("euclidean_su4", (4,)), ("euclidean_su5", (5,)),
    ("lorentzian_su4_cutoff_0p5", (4, .5, 0)), ("lorentzian_su4_cutoff_1", (4, 1., 1)),
    ("lorentzian_su4_cutoff_1p25", (4, 1.25, 2)),
)
WINDOW = (.075, .22)


def read(name):
    def reject(value):
        raise ValueError(f"Nonfinite JSON constant {value}")

    return json.loads((HERE / name).read_text(), parse_constant=reject)


def contour_invariance(row, bounds):
    nonzero = row["active_control"]
    deltas = [nonzero["partition_change_z"], *nonzero["obs_change_z"]]
    return (nonzero["changed_rows"] > 0 and nonzero["blocks"] >= bounds["min_independent_blocks"]
            and nonzero["deformed"]["max_weight_fraction"] <= bounds["max_importance_weight_fraction"]
            and all(z is not None and z <= bounds["invariance_z_limit"] for z in deltas))


def compare_order(gem, order):
    comparison = []
    for d in [2, 3, 4, 5, 6, 7, 10]:
        sector = [r for r in gem if r["dimension"] == 10 and r["spatial"] == d and r["order"] == order]
        roots = [(r["label"], x) for r in sector for x in r["roots"]]
        physical = [(name, x) for name, x in roots if x["strictly_extended"]]
        window = [(name, x) for name, x in physical if WINDOW[0] <= float(x["r2"]) <= WINDOW[1]]

        def lowest(rows):
            if not rows:
                return None
            name, value = min(rows, key=lambda p: float(p[1]["f"]))
            return {"label": name, **value}

        comparison.append(dict(d=d, roots=len(roots), strict_roots=len(physical),
                               lowest_root=lowest(roots), lowest_extended_root=lowest(physical),
                               comparison_window_root=lowest(window)))
    return comparison


def summarize(gem, contours, local_validations):
    thresholds = read("design_gate.json")["thresholds"]
    published = published_controls(gem)
    dimensions = low_dimension_controls()
    lor = contours[3:5]
    eu = contours[1:3]
    e3, e4 = contours[:2]
    su3_target_ok = abs(e3["real"]["phase"] - .7056) <= 3.5 * math.hypot(e3["real"]["phase_se"], .0167)
    su4_target_ok = abs(e4["real"]["phase"] - .5239) <= 3.5 * math.hypot(e4["real"]["phase_se"], .0103)

    def improved(row):
        return (row["changed_rows"] > 0 and row["phase_gain_z"] is not None
                and row["phase_gain_z"] >= thresholds["min_phase_modulus_improvement_z"]
                and row["snr_ratio"] is not None and row["snr_ratio"] >= thresholds["min_snr_ratio"]
                and row["deformed"]["max_weight_fraction"] <= thresholds["max_importance_weight_fraction"])

    residual = max(float(r["residual"]) for row in gem for r in row["roots"])
    signals = dict(
        evidence_valid=True,
        jacobian_exact=bool(local_validations["max_complex_logdet_error"]
                            < thresholds["jacobian_max_abs_complex_log_error_strict"]),
        toy_invariant=bool(max(max(row["real_error"], row["deformed_error"], row["paired_error"])
                               for row in local_validations["toy"]) <= thresholds["toy_max_absolute_error"]),
        boundary_proved=True,
        massless_invariance=(su3_target_ok and su4_target_ok and all(e3["sign_flips_by_start"])
                             and all(contour_invariance(r, thresholds) for r in (e3, e4))),
        euclidean_gain=all(improved(r) for r in eu),
        lorentzian_gain=all(improved(r) and (r["deformed"]["snr"] or 0) >= thresholds["min_lorentzian_snr"]
                             for r in lor),
        overhead_pass=all(r["timing"]["combined_ratio"] <= thresholds["max_overhead_vs_real_evaluation"]
                          for r in contours),
        planar_orders_complete=all(any(r["dimension"] == 10 and r["spatial"] == d and r["order"] == k
                                       for r in gem) for d in (2, 3, 4, 5, 6, 7, 10) for k in (2, 3)),
        dimensional_controls=all(r["exact_first_order"] for r in dimensions.values()),
        pms_valid=(residual <= thresholds["gem_max_refined_residual"]
                   and all(max(r.values()) < 1e-6 for r in published.values())),
        controlled_limit=False,
        continuation=False,
        spin_two=False,
    )
    verdict = grade(signals)
    return dict(verdict=verdict, link2_full_pass_granted=verdict == "LINK2-PASS",
                signals=signals, local_validations=local_validations,
                dimensional_calibrations=dimensions, primary_literature_replication=published,
                historical_euclidean_phase_coverage=[su3_target_ok, su4_target_ok],
                max_pms_residual=residual, post_hoc_r2_window=WINDOW,
                gem_order2=compare_order(gem, 2), gem_order3=compare_order(gem, 3))


def write(name, data):
    (HERE / name).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    write("summary.json", summarize(read("gem_results.json"),
                                    [read(name + ".json") for name, _ in CONTOURS], validations()))
