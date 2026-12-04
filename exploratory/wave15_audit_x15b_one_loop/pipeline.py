"""Verdict pipeline shared by the audit probes.

Order: (1) exact Farkas certificate on the capped B3+reference relaxation,
(2) exact repaired primal witness (with the 15B partial-wave screen),
(3) phase-I distance thresholds (<= 1e-6 feasible, >= 1e-4 infeasible).
"""

from __future__ import annotations

from fractions import Fraction as F

import numpy as np

import exact as ex
import ircore as ic
import solver as so

WAVE_EQ = ic.wave_rows(channels=("equal",))[0]
BALL = F(1, 10 ** 9)


def restricted_system(B, mode, cut=None, extra=False):
    r = B["config"]["r"]
    rows = ex.restricted_rows(r)
    R = B["rays"]
    fin = np.isfinite(R.cp)
    keep_n = np.ones(len(R.nn), bool) if cut is None else R.bn <= cut
    keep_b = fin if cut is None else fin & (R.bp <= cut)
    rr = np.vstack([R.nn[keep_n][:, rows], R.psd[keep_b][:, 0, rows], R.psd[keep_b][:, 1, rows]])
    caps = np.r_[R.cn[keep_n], R.cp[keep_b], R.cp[keep_b]]
    imp = np.r_[R.bn[keep_n], R.bp[keep_b], R.bp[keep_b]]
    meta = [R.meta_n[i] for i in np.flatnonzero(keep_n)] + \
           [("eq",) + R.meta_b[i][1:] for i in np.flatnonzero(keep_b)] + \
           [("opp",) + R.meta_b[i][1:] for i in np.flatnonzero(keep_b)]
    C = B["cols"][mode]
    if extra and B["extras"] is not None:
        C = np.column_stack([C, B["extras"]])
    # uncapped (tail) rays must have zero restricted moments for this relaxation to be valid
    tail = R.psd[~fin][:, :, rows]
    assert not np.any(tail), "tail rays touch restricted rows"
    return rr, caps, imp, meta, B["source"][rows], C[rows]


def farkas(B, mode, cut=None, extra=False, y=None, ball=BALL):
    rr, caps, imp, meta, b, C = restricted_system(B, mode, cut, extra)
    info = {}
    if y is None:
        yf, info = so.farkas_lp(rr, caps, b, C)
        if yf is None:
            return None, dict(info, exact_deficit=None)
        y = ex.exact_separator(yf, C)
    else:
        # reuse a fixed rational separator: must still annihilate this system's contacts
        for j in range(C.shape[1]):
            if ex.exact_dot(C[:, j], y) != 0:
                return y, dict(info, exact_deficit=None, note="separator does not annihilate contacts")
    plain = ex.exact_deficit(rr, caps, b, y, ball=F(0))
    robust = ex.exact_deficit(rr, caps, b, y, ball=ball)
    wi = robust["worst_index"]
    info.update(exact_deficit=float(plain["deficit"]), exact_deficit_positive=plain["deficit"] > 0,
                robust_deficit=float(robust["deficit"]), robust_positive=robust["deficit"] > 0,
                rhs_pairing=float(plain["rhs_pairing"]), cap_budget=float(plain["budget"]),
                adverse_rays=plain["adverse"], rows=len(rr),
                worst_cost=float(robust["worst_cost"]),
                worst_ray=None if wi is None else [str(meta[wi][0]), meta[wi][1], float(meta[wi][2])],
                worst_impact=None if wi is None else float(imp[wi]))
    return y, info


def witness(B, mode, wave_limit=0.25, extra=False):
    R = B["rays"]
    C = B["cols"][mode]
    if extra and B["extras"] is not None:
        C = np.column_stack([C, B["extras"]])
    wave = WAVE_EQ if not extra else np.hstack([WAVE_EQ, np.zeros((len(WAVE_EQ), C.shape[1] - 4))])
    info, x = so.joint(R.nn, R.psd, R.cn, R.cp, B["source"], C, wave=wave, wave_limit=wave_limit, phase=False)
    out = dict(solve=info)
    if info["status"] in ("Solved", "AlmostSolved") and np.all(np.isfinite(x)):
        try:
            w, rinfo = ex.repair(R.nn, R.psd, R.cn, R.cp, B["source"], C, x)
            chk = ex.check_witness(R.nn, R.psd, R.cn, R.cp, B["source"], C, w, wave=wave, wave_limit=wave_limit)
            out.update(repair=dict(max_correction=rinfo["max_correction"]), check={k: chk[k] for k in (
                "all_exact", "equalities_exact", "scalar_min_slack", "psd_min_minor", "cap_min_minor",
                "wave_norm", "wilson")})
        except ZeroDivisionError as err:
            out["repair_error"] = str(err)
    return out


def phase1(B, mode, extra=False):
    R = B["rays"]
    C = B["cols"][mode]
    if extra and B["extras"] is not None:
        C = np.column_stack([C, B["extras"]])
    info, _ = so.joint(R.nn, R.psd, R.cn, R.cp, B["source"], C, phase=True)
    return info


def verdict(B, mode, extra=False, do_phase=True):
    y, far = farkas(B, mode, extra=extra)
    rec = dict(farkas=far)
    if far.get("exact_deficit") is not None and far["exact_deficit_positive"]:
        rec["verdict"] = "INFEASIBLE_EXACT_FARKAS"
    else:
        wit = witness(B, mode, extra=extra)
        rec["witness"] = wit
        if wit.get("check", {}).get("all_exact"):
            rec["verdict"] = "FEASIBLE_EXACT_WITNESS"
    if do_phase or "verdict" not in rec:
        ph = phase1(B, mode, extra=extra)
        rec["phase1"] = ph
        if "verdict" not in rec:
            d = ph.get("phase")
            rec["verdict"] = ("FEASIBLE_PHASE1" if d is not None and d <= 1e-6 else
                              "INFEASIBLE_PHASE1" if d is not None and d >= 1e-4 else "UNRESOLVED")
    return y, rec
