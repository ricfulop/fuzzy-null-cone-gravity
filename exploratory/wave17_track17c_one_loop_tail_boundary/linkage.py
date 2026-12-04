"""Task 3 (numerical): real-part linkage of the exact witnesses and the unitarity disk.

Partial waves of the stripped equal-helicity amplitude f (16C units: 8 pi G stripped, M_gap = 1):
    a_J(s) = (lam s^4 / 4) int_{-1}^{1} P_J(z) f(s, t(z)) dz,  t = -s(1-z)/2,  u = -s(1+z)/2,
    S_J = 1 + 2 i a_J,  |S_J| <= 1  <=>  (Re a_J)^2 + (Im a_J - 1/2)^2 <= 1/4   (so |Re a_J| <= 1/2).
16C's row f2 = -oint f ds/2 pi i is unsubtracted, i.e. the model assumes f -> 0 at large s for fixed t.
Then f has the Roy-like (fixed-t, unsubtracted) representation in the same IR scheme
    f = f_light + sum_{eq states} w P_J'(1 + 2t/x) / (x (x - s)) + sum_{opp states} w P^(0,8)_{J'-4}(1 + 2t/x) / (x (x - u)),
(the row normalisation of ircore.equal_rows / opposite_rows: cf3 entries P/x^2 and -P/(x (q0 - x))), and the
Wilson coefficients g are outputs of the sum rules, not extra terms. The witness's spectral data
therefore determine Re a_J(s) at every s below the gap. Evaluated here, per exact witness:
    B (dispersive)  Re a_J = Born_J + heavy s-channel + heavy u-channel, every off-diagonal Legendre and Jacobi
                    overlap integrated (theta-uniform Gauss-Legendre panels per mass node),
    A (EFT)         Re a_J = Born_J + contacts(g_witness) (truncated at g4),
    Born_J = -lam s H_J (1 + (-1)^J)  (16C finite-transfer Born eigenvalue, ircore.born_equal),
at s in {1/4, 1/2, 3/4} and J in {0, 2, 4}. Below the gap every heavy state has x >= 1 > s, Im a_J has no
heavy part, and |Re a_J| <= 1/2 is a necessary unitarity condition independent of the O(lam^2) light Im a_J.
Light-loop real parts are O(lam^2) and omitted. Above the gap (s >= 1) the u-channel projection of a state
with x < s evaluates P^(0,8)_{J'-4} at z' = 1 - 2 s/x < -1, which grows like exp((J'-4) arccosh|z'|): reported
as log10 of the largest such value among the witness's states (the obstruction to a convergent linkage there).

    python linkage.py certs/inside_b300_j1000_center.json [...]   -> results/linkage.json
"""
from __future__ import annotations

import json
import time
from fractions import Fraction as F
from math import acos, log10, pi
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss, legval

import csmodel as cs

ic = cs.ic
HERE = Path(__file__).resolve().parent
S_BELOW = (0.25, 0.5, 0.75)
S_ABOVE = (2.0, 8.0)
JS = (0, 2, 4)


def harmonic(j):
    return sum(1.0 / k for k in range(1, j + 1))


def born(J, s, lam):
    return -lam * s * harmonic(J) * (1 + (-1) ** J)


def contact(J, s, g, lam, n=40):
    z, w = leggauss(n)
    sig2 = s * s * (3 + z * z) / 2
    stu = s ** 3 * (1 - z * z) / 4
    f = g[0] + g[1] * sig2 + g[2] * stu + g[3] * sig2 * sig2
    return lam * s ** 4 / 4 * float(np.sum(w * legval(z, [0] * J + [1]) * f))


def theta_rule(c, jmax, order=24):
    """Nodes z in [-1, 1] with weights, uniform panels in theta' = arccos(1 - c (1 - z))."""
    th1 = acos(max(-1.0, 1 - 2 * c))
    npan = max(8, int(np.ceil((jmax + 9) * th1 / (2 * pi))))
    xs, ws = leggauss(order)
    edges = np.linspace(0.0, th1, npan + 1)
    mid, half = (edges[:-1] + edges[1:]) / 2, (edges[1:] - edges[:-1]) / 2
    th = (mid[:, None] + half[:, None] * xs).ravel()
    wt = (half[:, None] * ws).ravel()
    v = np.cos(th)
    z = 1 - (1 - v) / c
    return z, wt * np.sin(th) / c, v


def node_values(x, s, eq_js, opp_js):
    """For one mass node: int P_J(z) P_J'(v) dz / (x(x-s)) and int P_J(z) P^(0,8)_{J'-4}(v) / (x(x+s(1+z)/2)) dz,
    v = 1 - s(1-z)/x, for J in JS and the listed J'."""
    jmax = max([0, *eq_js, *opp_js])
    z, wz, v = theta_rule(s / x, jmax)
    PJ = {J: legval(z, [0] * J + [1]) for J in JS}
    ks = wz / (x * (x - s))
    ku = wz / (x * (x + s * (1 + z) / 2))
    out_eq, out_op = {}, {}
    want_eq, want_op = set(eq_js), set(opp_js)
    for jj, val in ic.jacobi_iter(jmax, 0, 0, v):
        if jj in want_eq:
            out_eq[jj] = {J: float(np.sum(PJ[J] * val * ks)) for J in JS}
    if opp_js:
        for n, val in ic.jacobi_iter(max(opp_js) - 4, 0, 8, v):
            if n + 4 in want_op:
                out_op[n + 4] = {J: float(np.sum(PJ[J] * val * ku)) for J in JS}
    return out_eq, out_op


def log10_jacobi(n, zp, a=0, b=8):
    """log10 |P^(a,b)_n(zp)| by the three-term recurrence with running rescaling (no overflow)."""
    p0, p1, lg = 1.0, (a + 1) + (a + b + 2) * (zp - 1) / 2, 0.0
    if n == 0:
        return 0.0
    for k in range(2, n + 1):
        c = 2 * k + a + b
        p2 = ((c - 1) * (c * (c - 2) * zp + a * a - b * b) * p1 - 2 * (k + a - 1) * (k + b - 1) * c * p0) / (2 * k * (k + a + b) * (c - 2))
        p0, p1 = p1, p2
        m = abs(p1)
        if m > 1e100:
            p0, p1, lg = p0 / m, p1 / m, lg + log10(m)
    return lg + log10(abs(p1)) if p1 != 0 else -float("inf")


def evaluate(witness_path):
    rec = json.loads(Path(witness_path).read_text())
    lam = cs.LAM
    g = [float(F(rec["fixed"][str(i)])) for i in range(4)]
    q = [float(F(v)) for v in rec["weights"]]
    ns, nb = len(rec["meta_n"]), len(rec["meta_b"])
    states = {}  # x -> {"eq": {J: w}, "opp": {J: w}}
    for (kind, j, xv), w in zip(rec["meta_n"], q[:ns]):
        d = states.setdefault(float(xv), {"eq": {}, "opp": {}})
        d["eq" if kind == "eq" else "opp"][int(j)] = w
    for k, (kind, j, xv) in enumerate(rec["meta_b"]):
        d = states.setdefault(float(xv), {"eq": {}, "opp": {}})
        d["eq"][int(j)] = d["eq"].get(int(j), 0.0) + q[ns + k]
        d["opp"][int(j)] = d["opp"].get(int(j), 0.0) + q[ns + nb + k]
    rows = []
    t0 = time.time()
    for s in S_BELOW:
        hs = {J: 0.0 for J in JS}
        hu = {J: 0.0 for J in JS}
        for x, d in states.items():
            ve, vo = node_values(x, s, sorted(d["eq"]), sorted(d["opp"]))
            for jj, w in d["eq"].items():
                for J in JS:
                    hs[J] += lam * s ** 4 / 4 * w * ve[jj][J]
            for jj, w in d["opp"].items():
                for J in JS:
                    hu[J] += lam * s ** 4 / 4 * w * vo[jj][J]
        for J in JS:
            b = born(J, s, lam)
            disp = b + hs[J] + hu[J]
            eft = b + contact(J, s, g, lam)
            rows.append(dict(J=J, s=s, born=b, heavy_s_channel=hs[J], heavy_u_channel=hu[J], re_dispersive=disp,
                             re_eft=eft, eft_minus_dispersive=eft - disp, re_bound_ok=bool(abs(disp) <= 0.5)))
    above = []
    for s in S_ABOVE:
        worst, nbelow = -float("inf"), 0
        for x, d in states.items():
            if x < s:
                for jj in d["opp"]:
                    nbelow += 1
                    if jj >= 4:
                        worst = max(worst, log10_jacobi(jj - 4, 1 - 2 * s / x))
        above.append(dict(s=s, u_states_below_s=nbelow, log10_max_abs_jacobi=worst if nbelow else None))
    return dict(witness=Path(witness_path).name, wilson=g, seconds=round(time.time() - t0, 1), rows=rows,
                all_below_gap_bounds_ok=all(r["re_bound_ok"] for r in rows), above_gap=above)


if __name__ == "__main__":
    import sys
    out = dict(scope="numerical; Roy-like unsubtracted fixed-t representation below the gap; light-loop parts O(lam^2) omitted; "
                     "necessary unitarity condition |Re a_J| <= 1/2 at s in {1/4, 1/2, 3/4}, J in {0, 2, 4}",
               evaluations=[])
    for p in sys.argv[1:]:
        e = evaluate(p)
        out["evaluations"].append(e)
        for r in e["rows"]:
            print(e["witness"], r["J"], r["s"], "disp", f"{r['re_dispersive']:.4g}", "eft", f"{r['re_eft']:.4g}", r["re_bound_ok"], flush=True)
        print(e["witness"], json.dumps(e["above_gap"]), flush=True)
    (HERE / "results" / "linkage.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
