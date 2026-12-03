"""Probe 2: exact replay of selected Track 16C certificates with the audit's own checker.

Usage: python probe2_replay.py [primal|brackets|mutations|zero_extension|all]
Writes results/probe2_replay.json (merged per stage).
"""
from __future__ import annotations

import copy
import json
import sys
import time
from fractions import Fraction

import numpy as np

import x16c_exact as X

SCAN_PICKS = [  # (R, q0, ratio): all four extreme corners at both q0 ends, plus interior points
    (8, 2.5e-05, 2), (8, 2.5e-05, 16), (10, 2.5e-05, 2), (10, 2.5e-05, 16),
    (8, 0.0008, 2), (8, 0.0008, 16), (10, 0.0008, 2), (10, 0.0008, 16),
    (8, 0.0004, 4), (10, 0.0001, 3), (8, 0.00015, 12), (10, 0.0003, 6),
]
BRACKET_PICKS = [0, 6, 12, 18]


def scan_name(r, q0, ratio):
    return f"certificates/scan_{r}_{q0:g}_{ratio}.json"


def out_path():
    return X.HERE / "results" / "probe2_replay.json"


def save(stage, payload):
    p = out_path()
    data = json.loads(p.read_text()) if p.exists() else {}
    data[stage] = payload
    p.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")


def primal():
    names = ["certificates/gate2_1.json", "certificates/gate2_16.json", "certificates/witness8x.json"]
    names += [scan_name(*k) for k in SCAN_PICKS]
    rows = []
    cache = {}
    for name in names:
        t0 = time.time()
        rec = X.load16c(name)
        case = rec["case"]
        key = json.dumps(case, sort_keys=True)
        if key not in cache:
            cache.clear()
            cache[key] = X.make_model(case)
        res = X.check_primal(cache[key], rec)
        res.update(name=name, sha256=X.blob_sha256(name), case=case, seconds=round(time.time() - t0, 1))
        print(json.dumps({k: res[k] for k in ("name", "all_exact", "n_tail_blocks_used", "wilson", "seconds")}), flush=True)
        rows.append(res)
    save("primal", rows)


def brackets():
    import reproduce as rp
    details = X.load16c("island_boundary.json")
    case = details["case"]
    model = X.make_model(case)
    center = {i: Fraction(v) for i, v in enumerate(details["center"])}
    rows = []
    cen = X.load16c("boundary_witnesses/center.json")
    cres = X.check_primal(model, cen)
    rows.append(dict(kind="center", all_exact=cres["all_exact"], wilson=cres["wilson"],
                     n_tail_blocks_used=cres["n_tail_blocks_used"]))
    for i in BRACKET_PICKS:
        t0 = time.time()
        ray = details["rays"][i]
        d = ray["direction"]
        t_in, t_out = Fraction(ray["inside"]), Fraction(ray["outside"])
        wit = X.load16c(ray["inside_witness"])
        wres = X.check_primal(model, wit)
        fixed_ok = {int(k): Fraction(v) for k, v in wit["fixed"].items()} == {k: center[k] + t_in * d[k] for k in center}
        y = [Fraction(v) for v in ray["y"]]
        sup = X.capped_support(model["rays"], y)
        g_out = {k: center[k] + t_out * d[k] for k in center}
        lhs = X.pairing(y, X.rhs_vector(model, g_out))
        deficit = lhs - sup if sup is not None else None
        # exact crossing parameter of the separator: t* = (sup - y.rhs(center)) / y.C d
        ycd = X.pairing(y, [sum((X.fr(model["C"][r, k]) * d[k] for k in range(4)), Fraction(0))
                            for r in range(len(model["source"]))])
        tstar = (sup - X.pairing(y, X.rhs_vector(model, center))) / ycd if (sup is not None and ycd > 0) else None
        # screen ellipsoid crossing along the ray (exact quadratic)
        W = X.wave_matrix()
        c0 = [sum((X.fr(row[k]) * center[k] for k in range(4)), Fraction(0)) for row in W]
        c1 = [sum((X.fr(row[k]) * d[k] for k in range(4)), Fraction(0)) for row in W]
        qa, qb, qc = sum(v * v for v in c1), 2 * sum(u * v for u, v in zip(c0, c1)), sum(v * v for v in c0) - Fraction(1, 16)
        disc = qb * qb - 4 * qa * qc
        t_screen = (-qb + disc ** 0.5) / (2 * qa)  # float is enough for a location statement
        screen_at = lambda t: sum((u + t * v) ** 2 for u, v in zip(c0, c1))
        rows.append(dict(kind="ray", index=i, direction=d, inside=str(t_in), outside=str(t_out),
                         screened_outside=ray.get("screened_outside"),
                         inside_witness_exact=wres["all_exact"], inside_fixed_matches=bool(fixed_ok),
                         inside_tail_blocks_used=wres["n_tail_blocks_used"],
                         inside_screen_norm2=wres.get("screen_norm2"),
                         support_matches_16c=(sup == Fraction(ray["cap_support_upper"])) if sup is not None else False,
                         outside_deficit_positive=bool(deficit is not None and deficit > 0),
                         outside_deficit_float=float(deficit) if deficit is not None else None,
                         separator_crossing_t=float(tstar) if tstar is not None else None,
                         y_nonzero_rows=[k for k, v in enumerate(y) if v],
                         screen_crossing_t=float(t_screen),
                         inside_over_screen_crossing=float(t_in) / float(t_screen),
                         screen_norm2_at_inside=float(screen_at(t_in)),
                         moment_outside_over_inside=float(t_out / t_in),
                         seconds=round(time.time() - t0, 1)))
        print(json.dumps(rows[-1]), flush=True)
    # every ray: screen crossing location versus the bracket (exact quadratic, all 24 rays)
    allrays = []
    for ray in details["rays"]:
        d = ray["direction"]
        W = X.wave_matrix()
        c0 = [sum((X.fr(row[k]) * center[k] for k in range(4)), Fraction(0)) for row in W]
        c1 = [sum((X.fr(row[k]) * d[k] for k in range(4)), Fraction(0)) for row in W]
        qa, qb, qc = sum(v * v for v in c1), 2 * sum(u * v for u, v in zip(c0, c1)), sum(v * v for v in c0) - Fraction(1, 16)
        t_screen = (-float(qb) + float(qb * qb - 4 * qa * qc) ** 0.5) / (2 * float(qa))
        t_in, t_so = float(Fraction(ray["inside"])), float(Fraction(ray["screened_outside"]))
        allrays.append(dict(direction=d, inside=t_in, screened_outside=t_so, screen_crossing=t_screen,
                            moment_outside=float(Fraction(ray["outside"])),
                            screen_crossing_in_bracket=bool(t_in <= t_screen <= t_so),
                            width_rel=(t_so - t_in) / t_so))
    save("brackets", dict(case=case, picks=rows, all_rays_screen=allrays))


def mutations():
    """Mutate certificate entries; the audit checker must reject each."""
    rec = X.load16c("certificates/witness8x.json")
    model = X.make_model(rec["case"])
    base = X.check_primal(model, rec)
    muts = []

    def run(label, f):
        r = copy.deepcopy(rec)
        f(r)
        res = X.check_primal(model, r)
        muts.append(dict(label=label, rejected=not res["all_exact"],
                         flags={k: res.get(k) for k in ("equations_exact", "scalar_cap_ok", "block_lower_ok",
                                                         "block_cap_ok", "screen_ok", "indices_ok")}))
        print(json.dumps(muts[-1]), flush=True)

    run("fixed g0 10 -> 10001/1000", lambda r: r["fixed"].__setitem__("0", "10001/1000"))
    run("first scalar weight + 2^-200", lambda r: r["weights"].__setitem__(0, str(Fraction(r["weights"][0]) + Fraction(1, 2 ** 200))))
    ns = len(r0 := rec["ids"][0])
    nb = len(rec["ids"][1])

    def flip_w(r):
        k = next(k for k in range(nb) if Fraction(r["weights"][ns + 2 * nb + k]) != 0)
        a = Fraction(r["weights"][ns + k]); b = Fraction(r["weights"][ns + nb + k])
        r["weights"][ns + 2 * nb + k] = str(2 * (a * b) ** 0.5 + 1 if a * b > 0 else Fraction(1))
    run("block off-diagonal pushed outside the PSD cone", flip_w)
    run("first scalar id shifted to a neighbouring ray", lambda r: r["ids"][0].__setitem__(0, r["ids"][0][0] + 1))

    def over_cap(r):
        c = X.fr(model["rays"].cn[rec["ids"][0][0]])
        r["weights"][0] = str(c + Fraction(1, 10 ** 30))
    run("first scalar weight above its cap", over_cap)
    save("mutations", dict(base_all_exact=base["all_exact"], mutations=muts))


def zero_extension():
    """Gate 2 16x: 16C's system has spins 0..192 only. Re-index the same certificate into the
    complete-spin J <= 600 system (same masses, smearing and Bessel tail) by ray metadata and
    re-check it exactly. Extra spins enter with zero weight; rows do not depend on the spin set."""
    rec = X.load16c("certificates/gate2_16.json")
    case = rec["case"]
    small = X.make_model(case)
    big_case = dict(case, J=600)
    big = X.make_model(big_case)
    Rs, Rb = small["rays"], big["rays"]
    idx_n = {m: i for i, m in enumerate(Rb.meta_n)}
    idx_b = {m: i for i, m in enumerate(Rb.meta_b)}
    ids_n = [idx_n[Rs.meta_n[i]] for i in rec["ids"][0]]
    ids_b = [idx_b[Rs.meta_b[i]] for i in rec["ids"][1]]
    same_rows = bool(np.array_equal(Rs.nn[rec["ids"][0]], Rb.nn[ids_n])
                     and np.array_equal(Rs.psd[rec["ids"][1]], Rb.psd[ids_b])
                     and np.array_equal(small["source"], big["source"]) and np.array_equal(small["C"], big["C"]))
    moved = dict(rec, ids=[ids_n, ids_b], case=big_case)
    res = X.check_primal(big, moved)
    n_extra = int(sum(1 for m in Rb.meta_n if m[1] is not None and m[1] > 192)
                  + sum(1 for m in Rb.meta_b if m[1] is not None and m[1] > 192))
    out = dict(J=600, all_exact=bool(res["all_exact"]), identical_rows_after_reindex=same_rows,
               fixed=res["fixed"], wilson=res.get("wilson"), n_scalar_rays_J600=int(len(Rb.nn)),
               n_block_rays_J600=int(len(Rb.psd)), n_rays_with_J_above_192=n_extra,
               n_rays_with_J_above_192_in_16c_system=int(sum(1 for m in Rs.meta_n + Rs.meta_b
                                                           if m[1] is not None and m[1] > 192)))
    print(json.dumps(out), flush=True)
    save("gate2_zero_extension", out)


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "all"
    for s in (("primal", "brackets", "mutations", "zero_extension") if stage == "all" else (stage,)):
        globals()[s]()
