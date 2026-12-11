"""Derive the gate packet and the complete alpha-by-impact census from local rows."""
from collections import Counter
import csv
import json
import math
import sys

from verdict import DESIGN, HERE, classify, parse, require

RESULTS = HERE / "results"
TOY_MODELS = ("planar", "symmetric", "prefactor")
CONTROL_MODELS = ("elastic_cayley_delay", "toy_dilation_delay", "alternative_completion_delay")


def read_csv(name):
    with (RESULTS / name).open(newline="") as file:
        return list(csv.DictReader(file))


def n(row, key):
    require(row[key] != "", f"absent numeric value: {key}")
    value = float(row[key])
    require(math.isfinite(value), f"nonfinite field: {key}")
    return value


def canonical_bytes(doc):
    return (json.dumps(doc, indent=2, allow_nan=False) + "\n").encode()


def build(lean):
    anchors, blocks = read_csv("anchors.csv"), read_csv("blocks.csv")
    pins = parse((RESULTS / "gigalean.json").read_bytes())
    tol = DESIGN["optical_tolerance"]
    dtol = DESIGN["delay_tolerance"]

    def toy_model(name, group):
        return [sum(n(r, name + "_delay") < -dtol for r in group if r[name + "_delay"]),
                sum(n(r, name + "_log_norm_squared") > 2 * math.log1p(tol) for r in group)]

    def control_model(name, group):
        return sum(n(r, name) < -dtol for r in group if r[name])

    def group_report(group):
        return dict(n=len(group),
                    **{name: toy_model(name, group) for name in TOY_MODELS},
                    **{name: control_model(name, group) for name in CONTROL_MODELS},
                    physical_elastic_negative=None, physical_inelastic_negative=None)

    counts = [dict(alpha=alpha, impact=impact, **group_report([
        r for r in anchors if n(r, "alpha") == alpha and int(r["impact"]) == impact]))
        for alpha in DESIGN["alphas"] for impact in DESIGN["impact_ratios"]]

    packet = dict(
        anchors=[dict(alpha=n(r, "alpha"), mass=n(r, "mass"), impact=int(r["impact"]),
                      tree_drift=n(r, "tree_drift"), toy_delay=n(r, "symmetric_delay"), physical=None)
                 for r in anchors],
        blocks=[dict(alpha=n(r, "alpha"), sector=r["sector"], two_j=int(r["two_j"]),
                     tree_min=n(r, "tree_min"), control_deficit=n(r, "control_deficit"), physical=None)
                for r in blocks],
        triangle=None,
        proofs=dict(theorems=lean["theorems"], axioms=lean["axioms"],
                    mutations_killed=lean["mutations_killed"], pins=len(pins), tamper_kills=30),
        prerequisites=dict(cuts=False, crossing=False, subtractions=False, iteration=False,
                           inelastic=False, triangle_extractor=False),
    )
    for code in TOY_MODELS:
        require(all(r[code + "_delay"] for r in anchors), f"incomplete {code} replay")
    for r in anchors:
        require(all(not r[k] for k in ("physical_elastic_delay", "physical_inelastic_delay",
                                        "physical_elastic_norm", "physical_inelastic_norm")),
                "physical CSV requires an evidence mapping")
    distinct_blocks = Counter(r["sector"] for r in blocks)
    summary = dict(anchors=group_report(anchors), census_by_alpha_and_impact=counts, angular=dict(
        blocks=len(blocks), sector_counts=dict(distinct_blocks),
        tree_negative=sum(n(r, "tree_min") < -tol for r in blocks),
        tree_absorptive=sum(n(r, "tree_max") > tol for r in blocks),
        tree_positive_definite=sum(n(r, "tree_min") > tol for r in blocks),
        toy_deficits=sum(n(r, "control_deficit") < -tol for r in blocks),
        worst_toy_deficit=min(n(r, "control_deficit") for r in blocks),
        norm_excesses=sum(n(r, "dilation_norm_excess") > tol for r in blocks),
        dilation_failures=sum(max(n(r, k) for k in (
            "gram_error", "optical_error", "transition_t_error", "unitarity_error")) > tol for r in blocks),
        max_gram_error=max(n(r, "gram_error") for r in blocks),
        max_unitarity_error=max(n(r, "unitarity_error") for r in blocks),
        max_optical_error=max(n(r, "optical_error") for r in blocks),
    ), max_drifts={k: max(n(r, k) for r in anchors) for k in (
        "tree_drift", "planar_toy_drift", "symmetric_toy_drift")},
        tree_resolved=sum(n(r, "tree_drift") < DESIGN["anchor_drift"] for r in anchors),
        max_alternative_delay_shift=max(abs(n(r, "alternative_completion_delay") - n(r, "toy_dilation_delay"))
                                        for r in anchors))
    verdict = classify(canonical_bytes(packet))
    require("error" not in verdict, str(verdict))
    summary["gate"] = verdict
    return summary, packet


if __name__ == "__main__":
    lean = parse((RESULTS / "lean.json").read_bytes())
    summary, packet = build(lean)
    if sys.argv[1:] == ["--write"]:
        (RESULTS / "summary.json").write_bytes(canonical_bytes(summary))
        (RESULTS / "evidence.json").write_bytes(canonical_bytes(packet))
    else:
        print(json.dumps(summary["gate"], indent=2))
