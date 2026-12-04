"""Probe 6 driver (auditor's computation): writes probe6_results.json.

1. P^3 row of Track 21B (W2 = W3 = 3H, alpha = 2H, beta = 0), massless branch: lattice test and
   vertical-integrality screen; massive-branch gauging dimension (zero on h^{1,1} = 1).
2. Sage 410 T2 (tau_* hit base, errata 19 and 22), equality row chosen from ks410_rows.json
   (fewest fixed components, then fewest non-nef coefficients, then smallest |beta|): both
   branches, the vertical screen on each solution family, the equality-face certificate and the
   degrees of every curve the I x A survivor uses, including the Higgs curve D2.
Usage: python3 probe6_run.py   (about 5 CPU minutes on one core)
"""
import pathlib
import json
import os
import time

from chow import P3
from probe6 import FluxLattice, ks410_analysis, vertical_screen
from sweep_check import massive_theta_dim
from toric import ks410

HERE = os.path.dirname(os.path.abspath(__file__))


def clean(d):
    return {k: v for k, v in d.items() if not k.startswith("_")}


def main():
    t0 = time.time()
    out = {}
    L = FluxLattice(P3(), {"H": 3}, {"H": 3}, {"H": 2}, {})
    a = L.analyse("massless")
    out["P3"] = {"row": {"W2": "3H", "W3": "3H", "alpha": "2H", "beta": "0"}, "rank_M": L.r, "chi": str(L.chi),
                 "massless": {**clean(a), "vertical_screen": vertical_screen(L, L._last)},
                 "massive_theta_dim": massive_theta_dim([4], [3], [3], [2], [0])}
    out["P3"]["seconds"] = round(time.time() - t0, 1)

    t1 = time.time()
    L2, res = ks410_analysis(0, os.path.join(HERE, "ks410_rows.json"))
    rows = json.loads(pathlib.Path(os.path.join(HERE, "ks410_rows.json")).read_text(encoding="utf-8"))
    good = [r for r in rows if r["survivor_loci_nonempty"]]
    good.sort(key=lambda r: (sum(len(v) for v in r["fixed"].values()), len(r["nonnef"]), sum(abs(x) for x in r["beta"])))
    row = good[0]
    t = ks410()
    K = [int(x) for x in t.kbar_vec]
    higgs_cls = [3 * k - 2 * x + y for k, x, y in zip(K, row["alpha"], row["beta"])]
    ks = {"base": "Sage 410 T2", "rank_M": res["rank_M"], "chi": res["chi"], "row": res["row"],
          "certificate": row["certificate"], "J_pos": row["J_pos"],
          "curve_degrees_at_J_pos": {**row["curve_degrees_at_J_pos"],
                                     "D2_Higgs": str(t.triple(row["W2"], higgs_cls, row["J_pos"]))},
          "c2_squared": None,
          "massive_theta_dim": massive_theta_dim(K, row["W2"], row["W3"], row["alpha"], row["beta"])}
    for br in ("massless", "massive"):
        sol = res[br].pop("_sol")
        ks[br] = {**clean(res[br]), "vertical_screen": vertical_screen(L2, sol)}
    ks["c2_squared"] = ks["massless"]["vertical_screen"]["c2_sq"]
    ks["seconds"] = round(time.time() - t1, 1)
    out["KS410"] = ks
    out["rows_in_ks410_rows_json"] = len(rows)
    out["rows_with_survivor_loci"] = len(good)
    out["rows_with_D2_Higgs_degree_positive"] = sum(
        1 for r in good if t.triple(r["W2"], [3 * k - 2 * x + y for k, x, y in zip(K, r["alpha"], r["beta"])],
                                    r["J_pos"]) > 0)
    return out


if __name__ == "__main__":
    r = main()
    with open(os.path.join(HERE, "probe6_results.json"), "w") as fh:
        json.dump(r, fh, indent=1, allow_nan=False, default=str)
    print(json.dumps({k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items()
                                                                if kk in ("rank_M", "chi", "seconds")})
                      for k, v in r.items()}, indent=1, default=str))
