"""Part B, gate G4: joint |a3| bound per lambda piece, or a certified obstruction, plus diagnostics.

Pure-GR pilot model (no N=8 matter): t_f = lambda X_f(l) + sum_k C_fk(lambda, l) g_k + c_f A, with
X_f = S_A + l S_B + H_f (H_f from h10/enclosure.json), A = a3^2 >= 0, c = exact G2 coefficients.
Four rows, five unknowns. If every C(lambda, l) of a piece is regular (G3: tiled Krawczyk with
rho <= 1/4) and c != 0, then n = (-C^-1 c, 1) spans a null direction: (g - A C^-1 c, A) has the same
targets as (g, 0). With the pure-GR origin inside the inner set (G0), every A >= 0 is realized at
each (lambda, l): the island is unbounded in a3 and no finite joint bound exists (OPEN-structural).
Corner enclosures of y = C^-1 c use the same preconditioned Krawczyk step as 24E (exact rationals).
Diagnostics (CONDITIONAL, never graded): g = 0 slice outer bound and inner reach; box-conditional
bound with g restricted to 24E's a3 = 0 boxes (circular).
"""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import common24j as c  # noqa: E402

SAMPLE_A = (1, 100, 10**4, 10**6, 10**8)


def sqrt_up(x, digits=10**6):
    """Rational upper bound of sqrt(x) on a 1/digits grid."""
    x = Q(x)
    n = isqrt(int(x * digits * digits)) + 1
    return Q(n, digits)


def sqrt_down(x, digits=10**6):
    x = Q(x)
    if x <= 0:
        return Q(0)
    return Q(isqrt(int(x * digits * digits)), digits)


def mat_inv(m):
    n = len(m)
    a = [[Q(v) for v in row] + [Q(int(i == j)) for j in range(n)] for i, row in enumerate(m)]
    for col in range(n):
        p = next(r for r in range(col, n) if a[r][col] != 0)
        a[col], a[p] = a[p], a[col]
        piv = a[col][col]
        a[col] = [v / piv for v in a[col]]
        for r in range(n):
            if r != col and a[r][col] != 0:
                f = a[r][col]
                a[r] = [x - f * y for x, y in zip(a[r], a[col])]
    return [row[n:] for row in a]


def null_direction(model, cvec, lam, ell):
    """Exact enclosure of y = C^-1 c for every C in [C](lam, ell) (point lam, ell), or None."""
    Cint = [[c.column(model, r, k, c.I(lam), c.I(ell)) for k in range(4)] for r in c.ROW_IDS]
    Cmid = [[float((x.lo + x.hi) / 2) for x in row] for row in Cint]
    R = [[c.round_down(Q(float(v)), 10**12) for v in row] for row in np.linalg.inv(np.array(Cmid))]
    D = []
    for i in range(4):
        row = []
        for j in range(4):
            acc = c.I(0)
            for f in range(4):
                acc = acc + R[i][f] * Cint[f][j]
            row.append((c.I(1 if i == j else 0) - acc).mag())
        D.append(row)
    Df = np.array([[float(x) for x in row] for row in D])
    dvec = np.linalg.solve(np.eye(4) - Df, np.ones(4))
    if not np.all(dvec > 0):
        return None
    d = [c.round_up(Q(float(x)), 10**9) for x in dvec]
    if not all(sum(D[i][j] * d[j] for j in range(4)) < d[i] for i in range(4)):
        return None
    inv = mat_inv([[Q(int(i == j)) - D[i][j] for j in range(4)] for i in range(4)])
    if not all(x >= 0 for row in inv for x in row):
        return None
    Rc = [sum(R[i][f] * cvec[f] for f in range(4)) for i in range(4)]
    v = [abs(x) for x in Rc]
    yhat = [sum(inv[i][j] * v[j] for j in range(4)) for i in range(4)]
    spread = [sum(D[i][j] * yhat[j] for j in range(4)) for i in range(4)]
    rho = max(sum(D[i][j] * d[j] for j in range(4)) / d[i] for i in range(4))
    return {"y": [c.I(Rc[i] - spread[i], Rc[i] + spread[i]) for i in range(4)], "rho_bound": rho}


def piece_analysis(model, N, r, H, cvec, g3, g0, pid, lam_lo, lam_hi):
    lam = c.I(lam_lo, lam_hi)
    ell = c.I(*c.ELL_WINDOW)
    X = {f: [model[f]["SA"] + c.I(l) * model[f]["SB"] + H[f] for l in c.ELL_WINDOW] for f in c.ROW_IDS}
    Xmag = {f: max(x.mag() for x in X[f]) for f in c.ROW_IDS}
    active = [f for f in c.ROW_IDS if cvec[c.ROW_IDS.index(f)] > 0]
    cof = {f: cvec[c.ROW_IDS.index(f)] for f in c.ROW_IDS}
    # g = 0 slice: outer (necessary) bound and inner (certified) reach over the whole piece
    slice_outer = min((N[f] / lam_lo + lam_hi * Xmag[f]) / cof[f] for f in active)
    slice_outer_row = min(active, key=lambda f: (N[f] / lam_lo + lam_hi * Xmag[f]) / cof[f])
    slice_inner = min((r[f] / lam_hi - lam_hi * Xmag[f]) / cof[f] for f in active)
    inactive_ok = all(r[f] / lam_hi - lam_hi * Xmag[f] > c.MARGIN for f in c.ROW_IDS if f not in active)
    # box-conditional: g in 24E's a3 = 0 outer box of the piece (circular, diagnostic)
    M = [Q(x) for x in c.read_json("inputs/24e/bounding_boxes.json")["boxes"][pid]["half_widths"]]
    box_cond = min((N[f] / lam_lo + lam_hi * Xmag[f]
                    + sum(c.column(model, f, k, lam, ell).mag() * M[k] for k in range(4))) / cof[f]
                   for f in active)
    # null direction at the four corners
    corners = []
    for lv in (lam_lo, lam_hi):
        for el in c.ELL_WINDOW:
            nd = null_direction(model, cvec, lv, el)
            if nd is None:
                corners.append({"lambda": c.fstr(lv), "l": c.fstr(el), "certified": False})
                continue
            y = nd["y"]
            witnesses = [{"A": str(A), "abs_a3": float(A) ** 0.5,
                          "g_enclosure_float": [[float(-A * yi.hi), float(-A * yi.lo)] for yi in y]}
                         for A in SAMPLE_A]
            corners.append({"lambda": c.fstr(lv), "l": c.fstr(el), "certified": True,
                            "rho_bound": float(nd["rho_bound"]),
                            "y_enclosure": [yi.pair() for yi in y],
                            "y_float": [[float(yi.lo), float(yi.hi)] for yi in y],
                            "ray_witnesses": witnesses})
    regular = bool(g3["boxes"][pid]["regular_C_certified"])
    origin_inner = Q(g0["pieces"][pid]["min_slack"]) > c.MARGIN
    c_nonzero = max(abs(x) for x in cvec) > c.MARGIN
    ray = regular and origin_inner and c_nonzero and all(cn["certified"] for cn in corners)
    # negative control: A = 2 x slice outer bound at g = 0 is excluded piece-wide by its row
    f = slice_outer_row
    A_x = 2 * slice_outer
    nc_margin = cof[f] * A_x - lam_hi * Xmag[f] - N[f] / lam_lo
    return {
        "lambda": [c.fstr(lam_lo), c.fstr(lam_hi)],
        "finite_joint_bound": None,
        "unbounded_ray_certified": ray, "regular_C_certified": regular,
        "origin_inner_certified": origin_inner, "c_nonzero": c_nonzero,
        "null_direction_corners": corners,
        "diagnostics_conditional": {
            "slice_g0_outer_A_upper": c.fstr(c.round_up(slice_outer, 10**6)),
            "slice_g0_outer_abs_a3_upper": c.fstr(sqrt_up(slice_outer)),
            "slice_g0_outer_row": slice_outer_row,
            "slice_g0_inner_A_reach": c.fstr(c.round_down(slice_inner, 10**6)),
            "slice_g0_inner_abs_a3_reach": c.fstr(sqrt_down(slice_inner)),
            "slice_g0_inner_rows_without_a3_clear": inactive_ok,
            "box_conditional_A_upper": c.fstr(c.round_up(box_cond, 10**6)),
            "box_conditional_abs_a3_upper": c.fstr(sqrt_up(box_cond)),
            "label": "CONDITIONAL: slice bounds fix g = 0; box bound assumes 24E's a3 = 0 boxes",
        },
        "controls": {
            "NC_beyond_slice": {"A": c.fstr(c.round_up(A_x, 10**6)), "row": f,
                                "piecewise_exclusion_margin_lower": c.fstr(c.round_down(nc_margin, 10**6)),
                                "observed": "EXCLUDED" if nc_margin > c.MARGIN else "NOT-EXCLUDED",
                                "expected": "EXCLUDED"},
            "NC_beyond_on_null_ray": {"observed": "NOT-EXCLUDED" if ray else "UNKNOWN", "expected": "NOT-EXCLUDED"},
            "PC_bosonic_conditional": {"A": "1", "observed": "SATISFIED" if Q(1) <= min(slice_outer, box_cond)
                                       and Q(1) <= slice_inner else "VIOLATED", "expected": "SATISFIED"},
            "PC_DGV_conditional": {"A": "0", "observed": "SATISFIED" if Q(0) <= min(slice_outer, box_cond)
                                   else "VIOLATED", "expected": "SATISFIED"},
        },
    }


def run():
    model = c.load_model()
    N, r = c.load_support(), c.load_inner_r()
    h10 = c.read_json("h10/enclosure.json")
    H = {f: c.I(Q(h10["H_primary"][f]["lo"]), Q(h10["H_primary"][f]["hi"])) for f in c.ROW_IDS}
    tr = c.read_json("pilot/transcription.json")
    cvec = [Q(tr["G2"]["coefficients"][f]) for f in c.ROW_IDS]
    g3 = c.read_json("pilot/g3_replay.json")
    pieces = {pid: piece_analysis(model, N, r, H, cvec, g3, h10, pid, lo, hi)
              for pid, (lo, hi) in zip(c.PIECE_IDS, c.LAMBDA_PIECES)}
    x01 = {"lambda_1/1600": 52.7, "lambda_1/100": 13.2}
    return {"model": "pure GR (S + H), four frozen rows, unknowns (g0, g2, g3, g4, A = a3^2)",
            "a3sq_column": [c.fstr(x) for x in cvec], "pieces": pieces,
            "x24h_indicative_abs_a3": x01,
            "comparison_note": "X24H's 52.7-13.2 is a g = 0 slice bound on R3 under the swapped map; under the "
                               "frozen convention the slice bound runs through R1/R2 and no joint bound exists "
                               "in either transcription (four rows, five unknowns)"}


if __name__ == "__main__":
    res = c.guarded("B", "g4_bounds", run)
    c.write_json("pilot/g4.json", res)
    for pid, p in res["pieces"].items():
        print(pid, p["unbounded_ray_certified"], p["diagnostics_conditional"]["slice_g0_outer_abs_a3_upper"],
              p["diagnostics_conditional"]["slice_g0_inner_abs_a3_reach"],
              p["diagnostics_conditional"]["box_conditional_abs_a3_upper"], file=sys.stderr)
