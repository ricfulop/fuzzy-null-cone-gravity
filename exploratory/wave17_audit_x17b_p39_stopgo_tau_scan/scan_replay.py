"""Replay the audited scanner on an explicit panel and a broader family-18 panel.

This is a replay, using code from the clean archived subject, rather than the
independent fan/lattice calculations in independent.py.
"""
from fractions import Fraction
from itertools import product
import json
import os
from pathlib import Path
import random
import sys
import time

HERE = Path(__file__).resolve().parent
SOURCE = HERE / ".replay"
sys.path.insert(0, str(SOURCE))
import frst
import polytopes3d as ks
import reproduce
import tau_scan

SEED = 517018
SPOT = [356, 410, 420, 744, 768, 769, 770, 2313, 2336, 1700, 1822,
        2004, 2698, 1832, 4006, 4294, 4283, 754, 755, 2202]
CAP = 500
NEW = 120


def load_rows():
    raw = SOURCE / "results" / "tau_scan_raw.jsonl"
    rows = [json.loads(line) for line in raw.read_text().splitlines()]
    assert len({r["index"] for r in rows}) == len(rows)
    return {row["index"]: row for row in rows}


def bounds(row):
    return [Fraction(f["tau_mori_lb"]) for f in row["frsts"] if f["projective"]]


def gate():
    while os.getloadavg()[0] > 24:
        print("CPU load above 24, backing off", flush=True)
        time.sleep(30)


def extended(data, row):
    idx = row["index"]
    poly = frst.Polytope3(ks.boundary_points(data[idx]))
    autos = frst.automorphisms(poly.points, poly.vertices)
    prior = {frst.canonical(tuple(map(tuple, f["cones"])), autos)
             for f in row["frsts"] if f["projective"]}
    if row["mode"] == "exhaustive":
        return {"index": idx, "method": "original exhaustive, spot replayed",
                "prior": len(prior), "new": [], "nonregular": 0}
    facets = poly.all_fine_star()
    assert [len(f) for f in facets] == row["facet_counts"]
    rng = random.Random(SEED + idx)
    exhaustive = row["fine_star_upper"] <= CAP
    if exhaustive:
        choices = product(*facets)
    else:
        # Shuffle the finite product without replacement. This is a different
        # seeded distribution from the original first-kept lifting sampler.
        choices = list(product(*facets))
        rng.shuffle(choices)
    seen = set(prior)
    new = []
    nonregular = 0
    for choice in choices:
        cones = tuple(sorted(triangle for facet in choice for triangle in facet))
        key = frst.canonical(cones, autos)
        if key in seen:
            continue
        seen.add(key)
        gate()
        r = tau_scan.analyse(poly, cones, 18)
        if not r["projective"]:
            nonregular += 1
            continue
        new.append({"cones": cones, "lb": r["tau_mori_lb"], "ub": r["tau_mori"],
                    "exact": r["certified"]})
        if not exhaustive and len(new) >= NEW:
            break
    return {"index": idx, "method": "exhaustive" if exhaustive else "seeded facet product",
            "prior": len(prior), "new": new, "nonregular": nonregular,
            "seed": None if exhaustive else SEED + idx}


def main():
    rows = load_rows()
    data = ks.load_list()
    selection = sorted((p for p in rows.values() if p["kbar3"] == 18),
                       key=lambda p: (min(bounds(p)), p["index"]))[:10]
    assert len(SPOT) == len(set(SPOT))
    spot = []
    for idx in SPOT:
        gate()
        new = tau_scan.scan_polytope(data, idx, rows[idx]["kbar3"])
        agree = reproduce.strip(new) == reproduce.strip(rows[idx])
        assert agree, idx
        spot.append({"index": idx, "matched": agree, "classes": len(bounds(new)),
                     "minimum_lb": str(min(bounds(new)))})
        print("Spot", spot[-1], flush=True)
    extended_rows = []
    for row in selection:
        item = extended(data, row)
        print("Extended", item["index"], item["method"], len(item["new"]),
              min((Fraction(r["lb"]) for r in item["new"]), default=None), flush=True)
        extended_rows.append(item)
    output = {"spot_replay": spot, "extended_rows": extended_rows}
    (HERE / "sampling.json").write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
