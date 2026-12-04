"""Task 4: export self-contained rows for the T6 membership witnesses, so the tests can re-check them
exactly without the state cache.

For each model (island16C, islandT6) the union of the support ids of its five vertex witnesses is
written to certs/t6rows_<model>.json together with that model's source vector and contact matrix
(floats, exact as dyadics). Each witness's ids index the union through `positions`.

    python t6export.py --cache DIR
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

import inside as ins
import outside as od
import t6genus1 as t6
import t6member as tm

HERE = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True)
    a = ap.parse_args()
    mem = json.loads((HERE / "results" / "t6_membership.json").read_text())
    S, _ = od.load(a.cache, 300.0, 1000)
    g1 = t6.compute()
    models = dict(island16C=ins.model_from_cache(S), islandT6=tm.t6_model(S, g1["lambda_T6"]))
    for name, model in models.items():
        info = mem["models"][name]
        tr = next(t for t in info["tries"] if t["half_width"] == info["membership_half_width"])
        files = [v["witness_file"] for v in tr["vertices"]]
        recs = [json.loads((HERE / f).read_text()) for f in files]
        N = sorted({i for r in recs for i in r["ids"][0]})
        B = sorted({i for r in recs for i in r["ids"][1]})
        R = model["rays"]
        out = dict(model=name, witnesses=files, ids=[N, B],
                   nn=R.nn[N].tolist(), psd=R.psd[B].tolist(), cn=R.cn[N].tolist(), cp=R.cp[B].tolist(),
                   meta_n=[list(R.meta_n[i]) for i in N], meta_b=[list(R.meta_b[i]) for i in B],
                   source=np.asarray(model["source"], dtype=float).tolist(), C=np.asarray(model["C"], dtype=float).tolist(),
                   config={k: v for k, v in model["config"].items() if k != "counts"})
        (HERE / "certs" / f"t6rows_{name}.json").write_text(json.dumps(out, allow_nan=False) + "\n")
        print(name, len(N), len(B), flush=True)


if __name__ == "__main__":
    main()
