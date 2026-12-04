"""Child process for mutation_probe.py: run a (possibly mutated) COPY of Track 17D's code.

Usage: python3 -I mutation_child.py <copy_dir> <out_json>
Only the copy directory is put on sys.path; nothing from 17D is imported into this folder.
Stages run cheapest first and the JSON is rewritten after each one, so a parent that stops
this process at its time limit still reads every completed stage ("stages_done").
"""
import json
import sys
from math import inf

copy_dir, out_path = sys.argv[1], sys.argv[2]
sys.path.insert(0, copy_dir)

import localization as L  # noqa: E402  (17D copy)
import residues as Rz      # noqa: E402  (17D copy)
import anchors as A        # noqa: E402  (17D copy)

out = {"stages_done": []}


def dump(stage):
    out["stages_done"].append(stage)
    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=1, allow_nan=False)


# Stage 1: 17D's N = 2 anchors (T1-T5 + irreducible-coefficient rows); needs 17D's N = 2 residues.
exact = dict(Rz.run((2,)))
ctrl = A.run(exact["2"])
out["anchors"] = {"passed": bool(ctrl["passed"]), "max_relative_error": float(ctrl["max_relative_error"]),
                  "T1_max_general": max(r["general_gauss_relative_error"] for r in ctrl["T1"]),
                  "irrep_max": max(r["relative_error"] for r in ctrl["irrep"]),
                  "T3_exact_equal": bool(ctrl["T3"]["exact_equal"])}
dump("anchors")

# Stage 2: 17D's real-Omega sectors, both rules, N = 3, 4.
out["real"], out["sectors"] = [], []
for n in (3, 4):
    for omega in L.OMEGAS:
        tot = {"gauss": [0.0, 0.0], "adaptive": [0.0, 0.0]}
        for sizes in L.partitions(n):
            row = L.sector(sizes, omega, inf)
            for name in ("gauss", "adaptive"):
                tot[name][0] += row["methods"][name]["Z"]
                tot[name][1] += row["methods"][name]["numerator"]
            out["sectors"].append({"N": n, "omega": omega, "sector": "(" + ",".join(map(str, sorted(sizes))) + ")",
                                   "z_gauss": row["methods"]["gauss"]["Z"] / L.base(n),
                                   "z_adaptive": row["methods"]["adaptive"]["Z"] / L.base(n)})
        zg, mg = tot["gauss"]
        za, ma = tot["adaptive"]
        out["real"].append({"N": n, "omega": omega, "Z_gauss_over_base": zg / L.base(n),
                            "Z_adaptive_over_base": za / L.base(n),
                            "trphi2_gauss": mg / zg, "trphi2_adaptive": ma / za,
                            "Z_gap": abs(zg - za) / max(abs(zg), abs(za)),
                            "trphi2_gap": abs(mg / zg - ma / za) / max(abs(mg / zg), abs(ma / za))})
dump("real")

# Stages 3-4: 17D's exact residues at N = 3, then N = 4.
out["residues"] = {}
for n in (3, 4):
    exact.update(Rz.run((n,)))
    key = str(n)
    out["residues"][key] = {"total": exact[key]["total_over_base"], "target": exact[key]["eq_2_4_over_base"],
                            "signed_gap": exact[key]["signed_gap"],
                            "sectors": {"+".join(map(str, r["partition"])): r["Z_over_base"]
                                        for r in exact[key]["sectors"]}}
    if n == 3:
        out["residues"]["published_N3_equal"] = bool(exact["3"].get("published_sectors_equal"))
    dump(f"residues_N{n}")
