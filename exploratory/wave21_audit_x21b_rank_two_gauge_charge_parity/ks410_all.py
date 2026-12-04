"""Probe 6 extension (auditor's computation): the lattice test and the vertical-integrality screen
on every Sage 410 T2 equality row of ks410_rows.json whose survivor loci are nonempty (34 rows),
both branches.  Writes ks410_all.json.  About 70 CPU seconds per row on one core.
Usage: python3 ks410_all.py                  (all rows)
       python3 ks410_all.py --only-undecided (rerun rows with an undecided branch, merge)
Rows decided by full residue enumeration give identical results under the lifting search, which
only replaces boxes too large to enumerate (controls.py checks the two methods agree).
"""
import pathlib
import json
import os
import time

from probe6 import ks410_analysis, vertical_screen
from sweep_check import massive_theta_dim
from toric import ks410

HERE = os.path.dirname(os.path.abspath(__file__))
PATH = os.path.join(HERE, "ks410_rows.json")


def one(i, K):
    t0 = time.time()
    L, res = ks410_analysis(i, PATH)
    rec = {"index": i, "row": res["row"], "rank_M": res["rank_M"], "chi": res["chi"],
           "massive_theta_dim": massive_theta_dim(K, res["row"]["W2"], res["row"]["W3"],
                                                  res["row"]["alpha"], res["row"]["beta"])}
    for br in ("massless", "massive"):
        sol = res[br].pop("_sol")
        scr = vertical_screen(L, sol)
        rec[br] = branch_record(res[br], scr)
    rec["seconds"] = round(time.time() - t0, 1)
    return rec


def branch_record(r, scr):
    loc = scr.get("local", {})
    return {"verdict": r["verdict"], "rank_rows": r["rank_rows"], "rational_consistent": r["rational_consistent"],
            "phi_integral_on_M_exists": r.get("phi_integral_on_M_exists"),
            "lambda_in_M_exists": r.get("lambda_in_M_exists"), "family_rank": scr.get("family_rank"),
            "vertical_integral_candidate_exists": scr.get("vertical_integral_candidate_exists"),
            "failing_primes": sorted(int(p) for p, v in loc.items() if v.get("passing") == 0 or v.get("exists") is False),
            "skipped_primes": sorted(int(p) for p, v in loc.items() if v.get("skipped")),
            "lifted_primes": sorted(int(p) for p, v in loc.items() if v.get("method") == "lifting")}


def summarize(out, seconds):
    return {"rows_tested": len(out),
            "massless_vertical_candidates": sum(1 for r in out if r["massless"]["vertical_integral_candidate_exists"]),
            "massive_vertical_candidates": sum(1 for r in out if r["massive"]["vertical_integral_candidate_exists"]),
            "undecided": sum(1 for r in out for b in ("massless", "massive")
                             if r[b]["vertical_integral_candidate_exists"] is None),
            "lambda_in_M": sum(1 for r in out for b in ("massless", "massive") if r[b]["lambda_in_M_exists"]),
            "excluded_on_M_dual": sum(1 for r in out for b in ("massless", "massive")
                                      if r[b]["verdict"] == "EXCLUDED-ON-LATTICE"),
            "rationally_inconsistent": sum(1 for r in out for b in ("massless", "massive")
                                           if not r[b]["rational_consistent"]),
            "theta_dims": sorted(set(r["massive_theta_dim"] for r in out)),
            "seconds": seconds}


def only_undecided():
    K = [int(x) for x in ks410().kbar_vec]
    data = json.loads(pathlib.Path(os.path.join(HERE, "ks410_all.json")).read_text(encoding="utf-8"))
    t_all = time.time()
    redo = [r["index"] for r in data["rows"] if any(r[b]["vertical_integral_candidate_exists"] is None
                                                     for b in ("massless", "massive"))]
    for i in redo:
        rec = one(i, K)
        data["rows"][i] = rec
        print(i, "redo", {b: (rec[b]["vertical_integral_candidate_exists"], rec[b]["failing_primes"],
                              rec[b]["lifted_primes"]) for b in ("massless", "massive")}, rec["seconds"], flush=True)
    data["summary"] = summarize(data["rows"], round(data["summary"]["seconds"] + time.time() - t_all, 1))
    data["rerun_with_lifting"] = redo
    return data


def main():
    rows = json.loads(pathlib.Path(PATH).read_text(encoding="utf-8"))
    good = [r for r in rows if r["survivor_loci_nonempty"]]
    K = [int(x) for x in ks410().kbar_vec]
    out = []
    t_all = time.time()
    for i in range(len(good)):
        rec = one(i, K)
        out.append(rec)
        print(i, rec["rank_M"], rec["chi"], rec["massive_theta_dim"],
              {b: (rec[b]["verdict"], rec[b]["vertical_integral_candidate_exists"], rec[b]["failing_primes"])
               for b in ("massless", "massive")}, rec["seconds"], flush=True)
    return {"base": "Sage 410 T2", "source_rows": "ks410_rows.json (survivor_loci_nonempty)",
            "summary": summarize(out, round(time.time() - t_all, 1)), "rows": out}


if __name__ == "__main__":
    import sys
    r = only_undecided() if "--only-undecided" in sys.argv else main()
    with open(os.path.join(HERE, "ks410_all.json"), "w") as fh:
        json.dump(r, fh, indent=1, allow_nan=False, default=str)
    print(json.dumps(r["summary"], indent=1))
