"""Task 4: T6 control-point membership in the complete-spin island, decided by exact witnesses.

The T6 point g_T6 = tree + genus-one (t6genus1.py, at M_gap = M_KK = M_s/2) carries scheme-conversion
uncertainties (log L <-> mu = E constants, IR dressing of contacts, omitted Fourier modes of C_{2,1,1})
that are all far below 1e-3 in M_gap units. Membership is decided for the whole box
B_h = c + [-h, h]^4 around the dyadic rounding c of g_T6: B_h lies in the convex hull of the
simplex V_h = {v0 = c - h(1,1,1,1), v_i = v0 + 8 h e_i}, so exact witnesses at the five vertices prove
that every point of B_h is inside (the island is convex in g: all constraints are linear in (w, g)).
Box half-widths h are tried from the largest down (default 1/4, 1/32, 1/128); the largest h whose
five vertices all have exact witnesses is the reported membership box. Every scheme-conversion
shift smaller than h in each coordinate is then covered.

Two models, both with every spin J >= 0 (explicit J <= J_A(x) rows of H(300, 1000)):
  island16C : 16C's lambda = 0.02174 and SM light content (the Task 1 island itself);
  islandT6  : lambda_T6 = G_4 M_gap^2 = g_s^2/8 = 1/800 and the N = 8 light content
              (70 scalars, 56 Weyl, 28 vectors, 8 gravitinos; supertrace 0, rational term 0),
              caps rescaled by lambda_16C / lambda_T6, source and contacts rebuilt.
A witness with J <= J_A(x) stays a witness for every spin completion.

    python t6member.py --cache DIR [--jmax 400]
"""
from __future__ import annotations

import argparse
import json
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np

import csmodel as cs
import inside as ins
import outside as od
import separator as sep
import t6genus1 as t6

ic = cs.ic
HERE = Path(__file__).resolve().parent
N8 = dict(scalars=70, weyl=56, vectors=28, gravitinos=8)
HS = (F(1, 4), F(1, 32), F(1, 128))


def t6_model(S, lam):
    lam16 = ic.LAM
    md, bd = ic.matter_one_loop.__defaults__, ic.bose_minus_fermi.__defaults__
    try:
        ic.LAM = lam
        ic.matter_one_loop.__defaults__ = (N8,)
        ic.bose_minus_fermi.__defaults__ = (N8,)
        src, C = sep.source_and_contacts()
        bmf = ic.bose_minus_fermi()
    finally:
        ic.LAM = lam16
        ic.matter_one_loop.__defaults__, ic.bose_minus_fermi.__defaults__ = md, bd
    model = ins.model_from_cache(S)
    R = model["rays"]
    ratio = lam16 / lam
    model["rays"] = ic.Rays(R.nn, R.psd, R.cn * ratio, R.cp * ratio, R.bn, R.bp, R.meta_n, R.meta_b)
    model.update(source=src, C=C)
    model["config"] = dict(model["config"], lam=lam, counts=N8, bose_minus_fermi_with_gravity=bmf)
    return model


def vertices(c, h):
    v0 = [ci - h for ci in c]
    out = [v0]
    for i in range(4):
        v = list(v0)
        v[i] += 8 * h
        out.append(v)
    return out


def dyadic(v, bits=14):
    return F(round(v * 2 ** bits), 2 ** bits)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True)
    ap.add_argument("--jmax", type=int, default=None)
    a = ap.parse_args()
    S, _ = od.load(a.cache, 300.0, 1000)
    g1 = t6.compute()
    tot = g1["total_modular_at_gap"]
    c = [dyadic(tot[k]) for k in ("g0", "g2", "g3", "g4")]
    ids = None
    if a.jmax is not None:
        ids = (np.flatnonzero(S["sc_meta"][:, 1] <= a.jmax), np.flatnonzero(S["bl_meta"][:, 1] <= a.jmax))
    models = dict(island16C=ins.model_from_cache(S), islandT6=t6_model(S, g1["lambda_T6"]))
    out = dict(center_dyadic=[str(v) for v in c], half_widths_tried=[str(h) for h in HS], jmax=a.jmax, t6=g1, models={})
    for name, model in models.items():
        tries = []
        for h in HS:
            recs = []
            for iv, v in enumerate(vertices(c, h)):
                t0 = time.time()
                rec = ins.witness(model, v, ids=ids)
                slim = {k: rec[k] for k in ("verdict", "solve", "centering", "support") if k in rec}
                slim.update(point=[str(x) for x in v], seconds=round(time.time() - t0, 1))
                if rec.get("verdict") == "EXACT_WITNESS":
                    wpath = HERE / "certs" / f"t6_{name}_h{h.denominator}_v{iv}.json"
                    wpath.write_text(json.dumps(dict(model=name, half_width=str(h), **{k: rec[k] for k in ("ids", "fixed", "weights", "free", "screen")}),
                                                allow_nan=False) + "\n")
                    slim["witness_file"] = str(wpath.relative_to(HERE))
                recs.append(slim)
                print(name, str(h), json.dumps(slim), flush=True)
                if rec.get("verdict") != "EXACT_WITNESS":
                    break
            ok = len(recs) == 5 and all(r["verdict"] == "EXACT_WITNESS" for r in recs)
            tries.append(dict(half_width=str(h), vertices=recs, box_inside=ok))
            if ok:
                break
        best = next((t["half_width"] for t in tries if t["box_inside"]), None)
        cfg = {k: v for k, v in model["config"].items() if k != "counts"}
        cfg["counts"] = model["config"].get("counts", "SM (16C)")
        out["models"][name] = dict(config=cfg, tries=tries, box_inside=best is not None, membership_half_width=best)
    (HERE / "results" / "t6_membership.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
