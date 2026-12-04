"""Task 3 spectrum scan: 256 equivariant twists x 3 Wilson lines per frozen candidate.

Reads results/cohomology_exact.json; writes results/scan.json with, per model, the GUT-level
upstairs spectrum, the number of C2-PASS configurations, every C2-PASS configuration (fields),
the published BCL configuration and a histogram of failure reasons.
"""
from __future__ import annotations

import json
import os
import sys
from collections import Counter

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from candidates import AGLP_7862_Z2Z2, BCL_PUBLISHED_WILSON, BCL_V0, BCL_V0_PUBLISHED_TWIST  # noqa: E402
from spectrum import c2_matter, downstairs, required_bundles, totals, twist_choices, wilson_choices  # noqa: E402

CH = [(0, 0), (0, 1), (1, 0), (1, 1)]


def load_table():
    with open(os.path.join(HERE, "results", "cohomology_exact.json")) as fh:
        return json.load(fh)["table"]


def model_table(ks, tab):
    out = {}
    for label, k in required_bundles(ks).items():
        key = ",".join(str(x) for x in k)
        chars = tab[key]["chars"]
        out[label] = {c: chars[f"{c[0]},{c[1]}"] for c in CH}
    return out


def upstairs(table):
    """GUT-level upstairs multiplicities (sum over characters) per sector."""
    up = {}
    for label, chars in table.items():
        h = [sum(chars[c][q] for c in CH) for q in range(4)]
        if any(h):
            up["_".join(map(str, label))] = h
    return up


def scan_model(ks, tab):
    table = model_table(ks, tab)
    passes = []
    reasons = Counter()
    for w2 in wilson_choices():
        for chis in twist_choices(5):
            fields = downstairs(table, chis, w2)
            v, why = c2_matter(fields)
            if v == "PASS":
                passes.append({"w2": list(w2), "chis": [list(c) for c in chis], "fields": fields})
            else:
                reasons[";".join(sorted(why))] += 1
    return table, passes, reasons


def main():
    tab = load_table()
    models = dict(AGLP_7862_Z2Z2)
    models["bcl_v0"] = BCL_V0
    res = {}
    for name, ks in models.items():
        table, passes, reasons = scan_model(ks, tab)
        entry = {"upstairs": upstairs(table), "n_configs": 768, "n_c2_pass": len(passes),
                 "c2_pass_configs": passes,
                 "top_failure_reasons": reasons.most_common(8)}
        if name == "bcl_v0":
            w2 = BCL_PUBLISHED_WILSON["W2"]
            chis = tuple(BCL_V0_PUBLISHED_TWIST)
            f = downstairs(table, chis, w2)
            v, why = c2_matter(f)
            entry["published_config"] = {"w2": list(w2), "chis": [list(c) for c in chis],
                                         "verdict": v, "reasons": why, "totals": totals(f), "fields": f}
        res[name] = entry
        print(name, "C2-PASS configs:", len(passes), "of 768;", "upstairs:", entry["upstairs"] if len(entry["upstairs"]) < 0 else "")
    with open(os.path.join(HERE, "results", "scan.json"), "w") as fh:
        json.dump(res, fh, indent=0, sort_keys=True, allow_nan=False)
    v = res["bcl_v0"]["published_config"]
    print("BCL published config:", v["verdict"], v["reasons"], v["totals"])


if __name__ == "__main__":
    main()
