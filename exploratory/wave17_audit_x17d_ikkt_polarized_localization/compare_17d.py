"""X17D Probe 1 (comparison): this audit's trapezoid sector table vs Track 17D's sectors.tsv and handoff.json.

17D files are read with `git show 7b7c4ac:<path>` (read-only).  17D reports absolute Z_SU; dividing by
P_N = (2 pi)^{(10N+11)(N-1)/2} / (sqrt(N) prod_{k<N} k!) puts both tables in the same units.
Writes results/comparison.json and sector_table.tsv (the audit's own table with 17D deviations).
"""
from __future__ import annotations

import csv
import io
import json
import math
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))

def load_json(path):
    with open(path) as fh:
        return json.load(fh)

COMMIT = "7b7c4ac1a5a345471edb6777768ae80fc818e019"
FOLDER = "exploratory/wave17_track17d_ikkt_polarized_localization"


def git_show(name):
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True,
                         check=True).stdout.strip()
    return subprocess.run(["git", "show", f"{COMMIT}:{FOLDER}/{name}"], cwd=top, capture_output=True, text=True,
                          check=True).stdout


def P(N):
    return (2 * math.pi) ** ((10 * N + 11) * (N - 1) / 2) / (math.sqrt(N) * math.prod(math.factorial(k) for k in range(1, N)))


def rel(a, b):
    return abs(a - b) / abs(b)


def main():
    mine = load_json(os.path.join(HERE, "results", "trapezoid.json"))
    sec = {(s["N"], s["omega"], s["sector"]): dict(s) for s in mine["sectors"]}
    # Omega = 8: replace the primary (step x1.0) multi-modulus sectors by the refined step x0.65 values
    # (results/refine_omega8.json, cross-checked against 40-digit mpmath for two-block sectors).
    for r in load_json(os.path.join(HERE, "results", "refine_omega8.json"))["rows"]:
        s = sec[(r["N"], 8.0, r["sector"])]
        s["z_primary"], s["z"], s["trphi2_sector"] = s["z"], r["z_step0p65"], r["trphi2_step0p65"]
        s["refined"] = True
    tot = {}
    for t in mine["totals"]:
        rows_t = [s for s in sec.values() if (s["N"], s["omega"]) == (t["N"], t["omega"])]
        z = sum(s["z"] for s in rows_t)
        tot[(t["N"], t["omega"])] = {"Z_SU_over_PN": z, "trphi2_SU": sum(s["z"] * s["trphi2_sector"] for s in rows_t) / z}
    rows17 = list(csv.DictReader(io.StringIO(git_show("sectors.tsv")), delimiter="\t"))
    handoff = json.loads(git_show("handoff.json"))
    table = {}
    for r in rows17:
        N, om = int(r["N"]), float(r["omega"])
        lab = "(" + ",".join(sorted(r["partition"].split("+"), key=int)) + ")"
        key = (N, om, lab)
        m = sec[key]
        z17 = float(r["Z_SU"]) / P(N)
        t17 = float(r["moment_SU"])
        e = table.setdefault(key, {"N": N, "omega": om, "sector": lab, "k": m["k"], "z_audit": m["z"],
                                   "trphi2_audit": m["trphi2_sector"],
                                   "audit_step_change": m["rel_change_step1p25"],
                                   "audit_value": "trapezoid step x0.65 (refined)" if m.get("refined")
                                   else "trapezoid step x1.0 (primary)"})
        e[f"z_17d_{r['method']}"] = z17
        e[f"trphi2_17d_{r['method']}"] = t17
        e[f"rel_dev_z_{r['method']}"] = rel(z17, m["z"])
        e[f"abs_dev_trphi2_{r['method']}"] = abs(t17 - m["trphi2_sector"])
        e[f"rel_dev_trphi2_{r['method']}"] = rel(t17, m["trphi2_sector"])
        err = float(r["Z_estimated_abs_error"]) / P(N)
        e[f"dev_over_17d_error_z_{r['method']}"] = abs(z17 - m["z"]) / err if err > 0 else None
    totals = []
    for t in handoff["totals"]:
        N, om = t["N"], t["omega"]
        a = tot[(N, om)]
        row = {"N": N, "omega": om, "Z_SU_over_PN_audit": a["Z_SU_over_PN"], "trphi2_SU_audit": a["trphi2_SU"]}
        for meth in ("gauss", "adaptive"):
            z17 = t["methods"][meth]["Z_SU"] / P(N)
            m17 = t["methods"][meth]["moment_SU"]
            row[f"Z_17d_{meth}"] = z17
            row[f"trphi2_17d_{meth}"] = m17
            row[f"rel_dev_Z_{meth}"] = rel(z17, a["Z_SU_over_PN"])
            row[f"rel_dev_trphi2_{meth}"] = rel(m17, a["trphi2_SU"])
        totals.append(row)
    rows = sorted(table.values(), key=lambda e: (e["N"], e["omega"], e["k"], e["sector"]))
    summary = {
        "n_sector_rows": len(rows),
        "max_rel_dev_z_gauss": max(e["rel_dev_z_gauss"] for e in rows),
        "max_rel_dev_z_adaptive": max(e["rel_dev_z_adaptive"] for e in rows),
        "max_rel_dev_trphi2_gauss": max(e["rel_dev_trphi2_gauss"] for e in rows),
        "max_rel_dev_trphi2_adaptive": max(e["rel_dev_trphi2_adaptive"] for e in rows),
        "max_rel_dev_Z_total_gauss": max(t["rel_dev_Z_gauss"] for t in totals),
        "max_rel_dev_Z_total_adaptive": max(t["rel_dev_Z_adaptive"] for t in totals),
        "max_rel_dev_trphi2_total_gauss": max(t["rel_dev_trphi2_gauss"] for t in totals),
        "max_rel_dev_trphi2_total_adaptive": max(t["rel_dev_trphi2_adaptive"] for t in totals),
        "max_audit_step_change": max(e["audit_step_change"] for e in rows),
        "max_dev_over_17d_error_z_gauss": max(e["dev_over_17d_error_z_gauss"] or 0.0 for e in rows),
        "max_dev_over_17d_error_z_adaptive": max(e["dev_over_17d_error_z_adaptive"] or 0.0 for e in rows),
    }
    with open(os.path.join(HERE, "results", "comparison.json"), "w") as fh:
        json.dump({"P_N_units": "Z_SU / P_N", "summary": summary, "sectors": rows, "totals": totals}, fh,
                  indent=1, allow_nan=False)
    cols = ["N", "omega", "sector", "k", "z_audit", "trphi2_audit", "z_17d_gauss", "z_17d_adaptive",
            "rel_dev_z_gauss", "rel_dev_z_adaptive", "rel_dev_trphi2_gauss", "rel_dev_trphi2_adaptive"]
    with open(os.path.join(HERE, "sector_table.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for e in rows:
            fh.write("\t".join(repr(e[c]) if isinstance(e[c], float) else str(e[c]) for c in cols) + "\n")
    print(json.dumps(summary, indent=1))
    for t in totals:
        print(t["N"], t["omega"], "%.15g" % t["Z_SU_over_PN_audit"], "%.12g" % t["trphi2_SU_audit"],
              "%.2e %.2e %.2e %.2e" % (t["rel_dev_Z_gauss"], t["rel_dev_Z_adaptive"], t["rel_dev_trphi2_gauss"],
                                       t["rel_dev_trphi2_adaptive"]))


if __name__ == "__main__":
    main()
