"""Cache-based re-verification of every committed certificate against the current code (audit record).

The test suite re-checks each outside certificate's Farkas arithmetic, class-V membership, Arb tail
and robust inequality from the committed files. It does not recompute the explicit support sigma,
which needs the explicit states (about 120-230 MB per model, kept outside the repository).
Likewise, only the centre and T6 witnesses ship their rows. This script closes both gaps from the
state cache:

  outside_*.json  sigma_explicit_upper and sigma_explicit_robust_upper are recomputed exactly
                  (certify.support_upper on the certificate's own model: grid factor, j0, cap power)
                  and must equal the stored values.
  inside_*.json   the witness is re-checked with 16C's exact checker (moment equalities, scalar boxes,
                  lower and capped upper 2x2 PSD cones) on the full model rows. The stored per-state
                  metadata (kind, J, x) must match the rows at the stored ids.

results/recheck.json records each file's sha256, the outcome, and a sha256 of each state set
(rows and caps), so the record pins the certificates to the states they were checked on.

    python recheck.py --cache DIR
"""
from __future__ import annotations

import argparse
import hashlib
import json
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np

import certify as cf
import inside as ins
import outside as od
import separator as sep

rp16 = ins.rp16
HERE = Path(__file__).resolve().parent
OUT = HERE / "results" / "recheck.json"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def states_sha(S):
    h = hashlib.sha256()
    for k in ("sc_rows", "sc_cap", "bl_rows", "bl_cap", "sc_meta", "bl_meta"):
        h.update(np.ascontiguousarray(S[k]).tobytes())
    return h.hexdigest()


class Models:
    """One loaded state set at a time (they are large)."""

    def __init__(self, cache):
        self.cache, self.key, self.S, self.tails, self.hashes, self.model = cache, None, None, None, {}, None

    def get(self, factor, j0):
        key = (factor, j0)
        if key != self.key:
            self.S = self.tails = self.model = None
            sep.CASE["factor"] = factor
            self.S, self.tails = od.load(self.cache, 300.0, j0)
            self.key = key
            self.hashes[od.cache_tag(300.0, j0)] = states_sha(self.S)
        sep.CASE["factor"] = factor
        return self.S, self.tails

    def inside_model(self, factor, j0):
        S, _ = self.get(factor, j0)
        if self.model is None:
            self.model = ins.model_from_cache(S)
        return self.model


def check_outside(models, p):
    c = json.loads(p.read_text())
    m = c["model"]
    S, tails = models.get(m["factor"], m["j0"])
    Sx, _ = od.recap(S, tails, m.get("cap_power", 4))
    y = [F(v) for v in c["y"]]
    Yint, D = cf.common_den(y)
    t0 = time.time()
    sig = cf.support_upper(Yint, D, Sx["sc_rows"], Sx["sc_cap"], Sx["bl_rows"], Sx["bl_cap"])
    sig_rob = cf.support_upper(Yint, D, Sx["sc_rows"], Sx["sc_cap"], Sx["bl_rows"], Sx["bl_cap"], rel=c["robust_rel"])
    ok = sig == F(c["sigma_explicit_upper"]) and sig_rob == F(c["sigma_explicit_robust_upper"])
    return dict(kind="outside", sigma_match=sig == F(c["sigma_explicit_upper"]),
                robust_match=sig_rob == F(c["sigma_explicit_robust_upper"]), ok=bool(ok),
                states=od.cache_tag(300.0, m["j0"]), seconds=round(time.time() - t0, 1))


def check_inside(models, p):
    rec = json.loads(p.read_text())
    m = rec["model"]
    model = models.inside_model(m.get("factor", 4), m["j0"])
    R = model["rays"]
    N, B = rec["ids"]
    meta_ok = (rec["meta_n"] == [list(R.meta_n[i]) for i in N] and rec["meta_b"] == [list(R.meta_b[i]) for i in B])
    t0 = time.time()
    try:
        check_ok = bool(rp16.check(model, dict(ids=rec["ids"], free=rec["free"], fixed=rec["fixed"],
                                               weights=rec["weights"], screen=rec["screen"])))
    except AssertionError:
        check_ok = False
    fixed_ok = [F(rec["fixed"][str(i)]) for i in range(4)] == [F(v) for v in rec["wilson"]]
    return dict(kind="inside", exact_check=check_ok, meta_match=bool(meta_ok), wilson_match=fixed_ok,
                ok=bool(check_ok and meta_ok and fixed_ok and rec["verdict"] == "EXACT_WITNESS"),
                states=od.cache_tag(300.0, m["j0"]), seconds=round(time.time() - t0, 1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True)
    a = ap.parse_args()
    files = sorted(HERE.glob("certs/outside_*.json")) + sorted(HERE.glob("certs/inside_*.json"))

    def model_key(p):
        m = json.loads(p.read_text())["model"]
        return (m.get("factor", 4), m["j0"], p.name)

    files.sort(key=model_key)  # one state load per model
    prev = json.loads(OUT.read_text()) if OUT.exists() else dict(files={}, states_sha256={})
    models = Models(a.cache)
    for p in files:
        name = str(p.relative_to(HERE))
        digest = sha(p)
        old = prev["files"].get(name)
        if old and old["sha256"] == digest and old["ok"]:
            continue
        res = (check_outside if p.name.startswith("outside_") else check_inside)(models, p)
        prev["files"][name] = dict(sha256=digest, **res)
        prev["states_sha256"].update(models.hashes)
        prev["summary"] = dict(files=len(prev["files"]), ok=sum(v["ok"] for v in prev["files"].values()))
        OUT.write_text(json.dumps(prev, indent=1, sort_keys=True, allow_nan=False) + "\n")
        print(name, json.dumps(res), flush=True)
    print("summary", json.dumps(prev.get("summary")), flush=True)


if __name__ == "__main__":
    main()
