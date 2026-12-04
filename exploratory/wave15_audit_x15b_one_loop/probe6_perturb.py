"""Probe 6: perturbativity of the exact witnesses and the heterotic-tree benchmark.

(a) Normalisation: the audit's contact partial-wave rows a_J = lam c_J s^(n+4) / (2(2J+1)) are
    re-derived by direct Gauss-Legendre projection a_J = (1/32 pi) int dz d^J(z) M(s, z) with
    M = 8 pi G s^4 P (equal) or 8 pi G u^4 P (opposite, d^J_44), G = lam, independently of the
    exact Legendre/Jacobi coefficient routine.
(b) Norms of every witness (Track 15B's two, the audit's own) in both channels, at the 15B sample
    energies and on a continuous scan s in (0, 1], against elastic unitarity (|a_J| <= 1, |Re a_J| <= 1/2).
(c) Membership of g0 = 2 zeta(3) + 1 (heterotic tree, gap units, 8 pi G stripped) and nearby values:
    g0 fixed, the other three contacts free, both-channel sampled wave norm <= 0.25, q0 = 4e-4, E = 0.01, R = 8, cut-matched, Gate 2 spins.
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_jacobi, eval_legendre, zeta

import exact as ex
import ircore as ic
import pipeline as pl
import solver as so

HERE = Path(__file__).resolve().parent
WAVE_OP = ic.wave_rows(channels=("opposite",))[0]
WAVE_LIMIT = 0.25  # Track 15B's sampled screen, applied here to both channels jointly


def contact_poly(name, s, t):
    u = -s - t
    x2 = s * s + t * t + u * u
    return {"g0": 1.0 + 0 * s, "g2": x2, "g3": s * t * u, "g4": x2 * x2}[name]


def normalisation():
    z, w = leggauss(60)
    worst = 0.0
    rows = []
    for s in (0.5, 0.75, 1.0):
        t = -s * (1 - z) / 2
        u = -s * (1 + z) / 2
        for j in (0, 2, 4):
            row = [ic.LAM * s ** 4 * np.sum(w * eval_legendre(j, z) * contact_poly(n, s, t)) / 4 for n in ic.NAMES]
            rows.append(("equal", s, j, row))
        for j in range(4, 9):
            d = ((1 + z) / 2) ** 4 * eval_jacobi(j - 4, 0, 8, z)
            # opposite channel: s joins opposite helicities; the stripped factor is u^4 = s^4 ((1+z)/2)^4
            row = [ic.LAM * s ** 4 * np.sum(w * d * ((1 + z) / 2) ** 4 * contact_poly(n, s, t)) / 4 for n in ic.NAMES]
            rows.append(("opposite", s, j, row))
    eq, op = ic.wave_rows(channels=("equal",)), ic.wave_rows(channels=("opposite",))
    table = {("equal",) + lab[1:]: r for r, lab in zip(eq[0], eq[1])}
    table.update({("opposite",) + lab[1:]: r for r, lab in zip(op[0], op[1])})
    for ch, s, j, row in rows:
        ref = table[(ch, s, j)]
        err = np.max(np.abs(np.asarray(row) - ref)) / max(1e-300, np.max(np.abs(ref)))
        worst = max(worst, float(err))
    return dict(max_rel_err_quadrature_vs_rows=worst, samples=len(rows))


def continuous(g, n=200):
    s_grid = np.linspace(1.0 / n, 1.0, n)
    eq_rows, _ = ic.wave_rows(channels=("equal",), energies=tuple(s_grid))
    op_rows, _ = ic.wave_rows(channels=("opposite",), energies=tuple(s_grid))
    a = (eq_rows @ g).reshape(n, 3)
    b = (op_rows @ g).reshape(n, 5)
    return dict(max_abs_equal=float(np.max(np.abs(a))), max_abs_opposite=float(np.max(np.abs(b))),
                argmax_s_equal=float(s_grid[np.argmax(np.max(np.abs(a), axis=1))]),
                max_fixed_s_norm=float(np.max(np.sqrt(np.sum(a ** 2, axis=1) + np.sum(b ** 2, axis=1)))))


def witnesses():
    p2 = json.loads((HERE / "results" / "probe2.json").read_text())
    out = []
    for rec in p2["15b_on_15b_assembled"]:
        out.append(dict(source="15B", R=rec["R"], refinement=8, wilson=rec["check"]["wilson"]))
    for rec in p2["own_witnesses"]:
        chk = rec.get("check", rec)
        out.append(dict(source="audit", R=rec["R"], refinement=rec.get("refinement"), wilson=chk["wilson"]))
    for rec in out:
        g = np.asarray(rec["wilson"], float)
        a, b = pl.WAVE_EQ @ g, WAVE_OP @ g
        rec.update(sampled_equal=float(np.linalg.norm(a)), sampled_opposite=float(np.linalg.norm(b)),
                   sampled_combined=float(np.linalg.norm(np.r_[a, b])), max_single=float(np.max(np.abs(np.r_[a, b]))),
                   **continuous(g))
        rec["ratio_to_re_bound_half"] = rec["max_abs_equal"] / 0.5
    return out


def membership(values=None, factor=8, q0=4e-4):
    het = float(2 * zeta(3) + 1)
    values = values or [het, float(2 * zeta(3)), 0.0, 23.274744412637425, -25.0]
    B = ic.build(r=8, q0=q0, E=0.01, factor=factor)
    R = B["rays"]
    C = B["cols"]["cut_matched"]
    out = []
    for g0 in values:
        src = B["source"] - g0 * C[:, 0]
        Cr = C[:, 1:]
        rows = ex.restricted_rows(8)
        far = None
        fin = np.isfinite(R.cp)
        rr = np.vstack([R.nn[:, rows], R.psd[fin][:, 0, rows], R.psd[fin][:, 1, rows]])
        caps = np.r_[R.cn, R.cp[fin], R.cp[fin]]
        yf, info = so.farkas_lp(rr, caps, src[rows], Cr[rows])
        if yf is not None:
            y = ex.exact_separator(yf, Cr[rows])
            far = float(ex.exact_deficit(rr, caps, src[rows], y)["deficit"])
        rec = dict(g0=g0, q0=q0, refinement=factor, farkas_deficit=far)
        wave_all = np.vstack([pl.WAVE_EQ, WAVE_OP])
        offset = wave_all[:, 0] * g0
        if far is None or far <= 0:
            info, x = so.joint(R.nn, R.psd, R.cn, R.cp, src, Cr, wave=wave_all[:, 1:], wave_limit=WAVE_LIMIT,
                               phase=False, wave_offset=offset)
            rec["solve"] = info.get("status")
            if info["status"] in ("Solved", "AlmostSolved"):
                try:
                    wts, _ = ex.repair(R.nn, R.psd, R.cn, R.cp, src, Cr, x)
                    chk = ex.check_witness(R.nn, R.psd, R.cn, R.cp, src, Cr, wts)
                    gx = [F(g0)] + [w for w in wts[-3:]]
                    amps = [sum((ex.to_frac(r) * gi for r, gi in zip(row, gx)), F(0)) for row in wave_all]
                    nsq = sum(a * a for a in amps)
                    g = np.r_[g0, chk["wilson"]]
                    rec.update(all_exact=chk["all_exact"], wilson=[float(v) for v in g],
                               wave_norm_both_channels=float(nsq) ** 0.5,
                               wave_ok_exact=bool(nsq <= F(WAVE_LIMIT) ** 2),
                               wave_norm_equal=float(np.linalg.norm(pl.WAVE_EQ @ g)),
                               wave_norm_opposite=float(np.linalg.norm(WAVE_OP @ g)))
                except ZeroDivisionError as err:
                    rec["repair_error"] = str(err)
            if not rec.get("all_exact"):
                ph = so.joint(R.nn, R.psd, R.cn, R.cp, src, Cr, wave=wave_all[:, 1:], wave_limit=WAVE_LIMIT,
                              phase=True, wave_offset=offset)[0]
                rec["phase1"] = ph.get("phase")
        rec["verdict"] = ("INFEASIBLE_EXACT_FARKAS" if far is not None and far > 0 else
                          "FEASIBLE_EXACT_WITNESS" if rec.get("all_exact") and rec.get("wave_ok_exact") else
                          "FEASIBLE_PHASE1" if rec.get("phase1") is not None and rec["phase1"] <= 1e-6 else
                          "INFEASIBLE_PHASE1" if rec.get("phase1") is not None and rec["phase1"] >= 1e-4 else
                          "UNRESOLVED")
        out.append(rec)
        print({k: v for k, v in rec.items() if k != "wilson"}, flush=True)
    return dict(heterotic_g0=het, type2_g0=float(2 * zeta(3)), points=out)


def main():
    what = sys.argv[1:] or ["norm", "member"]
    res = {}
    path = HERE / "results" / "probe6.json"
    if path.exists():
        res = json.loads(path.read_text())
    if "norm" in what:
        res["normalisation"] = normalisation()
        res["witnesses"] = witnesses()
        print(json.dumps(res["normalisation"]), flush=True)
        for w in res["witnesses"]:
            print({k: v for k, v in w.items() if k != "wilson"}, flush=True)
    if "member" in what:
        res["membership"] = membership()
    path.write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
