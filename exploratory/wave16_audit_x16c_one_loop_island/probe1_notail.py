"""Probe 1a: are 16C's witnesses dependent on the unbounded Bessel surrogate?

(i)  tail_usage: weight that each replayed 16C witness puts on the 177/353 uncapped
     Bessel blocks, and their share of the B2 moment rows.
(ii) notail: re-search exact witnesses on the SAME model with the Bessel blocks removed,
     i.e. only capped explicit states with every spin J <= J_cap on the declared mass grid.
     The float search and rational repair reuse 16C's vendored find(); every witness is
     then accepted only by the audit's own checker (x16c_exact.check_primal) on the
     no-tail model, and stored under witnesses/.
(iii) refute_outside: 16C's moment-only outside endpoint on a ray, re-tested with every
     spin J <= 1200 (tail kept, screen off, as in 16C's outside certificate).

Usage: python probe1_notail.py tail_usage | notail [label ...] | refute_outside | g0range
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction

import numpy as np

import x16c_exact as X

POINTS = {
    # label: (case, fixed, screen)
    "r10_8x_g0_10": (dict(r=10, q0=.0004, E=.01, p_min=.01, factor=8, J=600), {0: Fraction(10)}, True),
    "gate2_16x": (dict(r=8, q0=1e-4, E=.01, p_min=.01, factor=16, J=192, gate2=True), {0: Fraction("75.85")}, False),
    "gate2_16x_J600": (dict(r=8, q0=1e-4, E=.01, p_min=.01, factor=16, J=600, gate2=True), {0: Fraction("75.85")}, False),
}


def scan_case(r, q0, ratio):
    E = float(np.sqrt(q0 / ratio))
    return dict(r=r, q0=q0, ratio=ratio, E=E, p_min=float(max(.01, E)), factor=4, J=600)


try:
    from probe2_replay import SCAN_PICKS
except Exception:  # pragma: no cover
    SCAN_PICKS = []
for r, q0, ratio in SCAN_PICKS:
    POINTS[f"scan_{r}_{q0:g}_{ratio}"] = (scan_case(r, q0, ratio), {}, True)


def save(stage, key, payload):
    p = X.HERE / "results" / "probe1_notail.json"
    data = json.loads(p.read_text()) if p.exists() else {}
    data.setdefault(stage, {})[key] = payload
    p.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")


def tail_share(model, rec):
    R = model["rays"]
    N, B = (np.array(v, dtype=int) for v in rec["ids"])
    q = np.array([float(Fraction(v)) for v in rec["weights"]])
    ns, nb = len(N), len(B)
    a, b, w = q[ns:ns + nb], q[ns + nb:ns + 2 * nb], q[ns + 2 * nb:ns + 3 * nb]
    tail = np.array([R.meta_b[i][0] == "tail" for i in B])
    P = R.psd[B]
    ct = (a[tail, None] * P[tail, 0] + b[tail, None] * P[tail, 1] + w[tail, None] * P[tail, 2]).sum(0)
    tot = ct + (a[~tail, None] * P[~tail, 0] + b[~tail, None] * P[~tail, 1] + w[~tail, None] * P[~tail, 2]).sum(0) \
        + (q[:ns, None] * R.nn[N]).sum(0)
    w_ = model["sm"].width
    return dict(tail_blocks=int(tail.sum()), tail_blocks_used=int(((a + b) > 0)[tail].sum()),
                tail_share_B2_max=float(np.max(np.abs(ct[:w_])) / np.max(np.abs(tot[:w_]))),
                tail_share_moment_norm=float(np.linalg.norm(ct) / np.linalg.norm(tot)),
                tail_trace_weight=float((a + b)[tail].sum()))


def tail_usage():
    names = ["certificates/gate2_16.json", "certificates/witness8x.json", "boundary_witnesses/center.json"]
    names += [f"certificates/scan_{r}_{q0:g}_{k}.json" for r, q0, k in SCAN_PICKS]
    cache = {}
    case_b = X.load16c("island_boundary.json")["case"]
    for name in names:
        rec = X.load16c(name)
        case = rec.get("case", case_b)
        key = json.dumps(case, sort_keys=True)
        if key not in cache:
            cache.clear()
            cache[key] = X.make_model(case)
        out = tail_share(cache[key], rec)
        print(name, json.dumps(out), flush=True)
        save("tail_usage", name, out)


def notail(labels):
    import reproduce as rp
    for label in labels:
        case, fixed, screen = POINTS[label]
        t0 = time.time()
        model = X.make_model(case, tail=False)
        assert not np.any(~np.isfinite(model["rays"].cp)), "tail removed"
        J = case["J"]
        tries = [(2, 2, J), (1, 2, J), (1, 1, J)]
        rec = rp.find(model, fixed=fixed, screen=screen, tries=tries)
        res = dict(case=case, fixed={str(k): str(v) for k, v in fixed.items()}, screen=screen,
                   attempts=rec["attempts"], seconds=round(time.time() - t0, 1))
        if "weights" in rec:
            chk = X.check_primal(model, rec)
            res.update(audit_check=chk["all_exact"], wilson=chk["wilson"], n_tail_blocks=chk["n_tail_blocks"],
                       screen_norm2=chk.get("screen_norm2"), n_scalar=chk["n_scalar"], n_block=chk["n_block"],
                       min_scalar_relative_slack=chk["min_scalar_relative_slack"])
            if chk["all_exact"]:
                path = X.HERE / "witnesses" / f"notail_{label}.json"
                path.write_text(json.dumps(dict(case=case, tail=False, ids=rec["ids"], free=rec["free"],
                                                fixed=rec["fixed"], weights=rec["weights"], screen=screen),
                                           separators=(",", ":"), allow_nan=False) + "\n")
                res["witness"] = str(path.relative_to(X.HERE))
        else:
            res.update(audit_check=False, wilson=None)
        print(label, json.dumps({k: res[k] for k in ("audit_check", "wilson", "seconds")}), flush=True)
        save("notail", label, res)


def refute_outside(index=0, J=1200):
    """16C's moment-only 'outside' endpoint, with every spin J <= 1200 (tail kept, screen off)."""
    import reproduce as rp
    details = X.load16c("island_boundary.json")
    case = dict(details["case"], J=J)
    ray = details["rays"][index]
    center = {i: Fraction(v) for i, v in enumerate(details["center"])}
    t_out = Fraction(ray["outside"])
    fixed = {k: center[k] + t_out * ray["direction"][k] for k in center}
    t0 = time.time()
    model = X.make_model(case)
    rec = rp.find(model, fixed=fixed, screen=False, tries=[(2, 2, J), (1, 2, J), (1, 1, J)])
    res = dict(case=case, ray_index=index, direction=ray["direction"], t_outside_16c=ray["outside"],
               attempts=rec["attempts"], seconds=round(time.time() - t0, 1))
    if "weights" in rec:
        chk = X.check_primal(model, rec)
        res.update(audit_check=chk["all_exact"], n_tail_blocks_used=chk["n_tail_blocks_used"],
                   max_spin=int(max([model["rays"].meta_n[i][1] for i in rec["ids"][0]]
                                    + [model["rays"].meta_b[i][1] or 0 for i in rec["ids"][1]])))
        if chk["all_exact"]:
            path = X.HERE / "witnesses" / f"refute_outside_ray{index:02}_J{J}.json"
            path.write_text(json.dumps(dict(case=case, ids=rec["ids"], free=rec["free"], fixed=rec["fixed"],
                                            weights=rec["weights"], screen=False),
                                       separators=(",", ":"), allow_nan=False) + "\n")
            res["witness"] = str(path.relative_to(X.HERE))
    else:
        res["audit_check"] = False
    print(json.dumps({k: res.get(k) for k in ("audit_check", "attempts", "seconds")}), flush=True)
    save("refute_outside", f"ray{index:02}_J{J}", res)


def g0range(label="scan_8_2.5e-05_2", values=("-2", "-1", "0", "2", "5", "10")):
    """Does the uncapped Bessel surrogate change which g0 values are reachable? Same scan case and
    screen as 16C's witness; fixed g0 on a grid; with and without the tail. A point counts as
    reached only if the audit checker accepts an exact witness; a failed search is numerical evidence."""
    import reproduce as rp
    case = POINTS[label][0]
    out = {}
    for tail in (True, False):
        model = X.make_model(case, tail=tail)
        rows = []
        for v in values:
            t0 = time.time()
            rec = rp.find(model, fixed={0: Fraction(v)}, screen=True, tries=[(2, 2, case["J"]), (1, 1, case["J"])])
            ok = bool("weights" in rec and X.check_primal(model, rec)["all_exact"])
            rows.append(dict(g0=v, exact_witness=ok, phase=[a["phase"] for a in rec["attempts"]],
                             seconds=round(time.time() - t0, 1)))
            print(tail, json.dumps(rows[-1]), flush=True)
        out["bessel_tail" if tail else "no_tail"] = rows
    save("g0range", label, dict(case=case, screen=True, rows=out))


if __name__ == "__main__":
    stage = sys.argv[1]
    if stage == "tail_usage":
        tail_usage()
    elif stage == "notail":
        notail(sys.argv[2:] or list(POINTS))
    elif stage == "g0range":
        g0range()
    elif stage == "refute_outside":
        refute_outside(*(int(a) for a in sys.argv[2:]))
