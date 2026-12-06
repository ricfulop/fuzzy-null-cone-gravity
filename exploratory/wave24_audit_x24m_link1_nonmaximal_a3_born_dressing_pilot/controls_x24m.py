"""Probe 3 (controls): independent sympy rechecks of 24M's N1 controls and C1 cancellations,
plus a float sample of the N=8 one-loop row recovery against the pinned 24E enclosures.

Nothing here imports 24M code.  24M's reported values are read from its committed
pilot/checks.json (via git show) only for comparison.
"""
import argparse
import hashlib
import json
import math
import subprocess

import numpy as np
import sympy as sp

import common as c

s, t, u, q, z, A, w, v, cc = sp.symbols("s t u q z A w v c")
X_SYM = s ** 2 + t ** 2 + u ** 2
Y_SYM = s * t * u
FIXED = {t: -q, u: q - s}                      # frozen map: t = -q held fixed, s dispersive
PIN_ONE_LOOP = ("certificates/one_loop_ab.json",
                "1adc9a1141d1537e6830ca6ea884fd1c66f9c3f5981ec799ad859bbdba6bfbff")


def git_show(rev, path):
    return subprocess.run(["git", "show", f"{rev}:{path}"], cwd=c.REPO, capture_output=True,
                          check=True).stdout


def beta_mean(expr, a, b):
    """Exact normalized Beta(3,3) mean of expr(q) on [a, b] (expr polynomial or 1/q)."""
    tt = sp.symbols("tt")
    return sp.nsimplify(sp.integrate(30 * tt ** 2 * (1 - tt) ** 2 * expr.subs(q, a + (b - a) * tt), (tt, 0, 1)))


def bkz_612(scale=1):
    """BKZ (6.11)-(6.12): f contains scale*A s_B u_B / t_B, u_B = -s_B - t_B.  Residue of f/t_B at t_B = 0,
    then (1/m^2 + d/ds_B) at s_B = 0 picks the A coefficient (m_gap = 1)."""
    sb, tb = sp.symbols("sb tb")
    f = scale * A * sb * (-sb - tb) / tb
    res = sp.residue(f / tb, tb, 0)
    val = (res + sp.diff(res, sb)).subs(sb, 0)
    return sp.simplify(val / A)


def channel_column(mapped=True):
    """A t u / s (corrected map) or A s u / t (swapped map, t = -q fixed) under oint ds/(2 pi i) s^-k."""
    term = (t * u / s) if mapped else (s * u / t)
    term = sp.together(term.subs(FIXED))
    out = []
    for _, (k, a, b) in {"R1": (1, c.A_MIN, sp.Rational(1, 4)), "R2": (1, c.A_MIN, sp.Rational(1, 16)),
                         "R3": (3, c.A_MIN, sp.Rational(1, 4)), "R4": (3, c.A_MIN, sp.Rational(1, 16))}.items():
        res = sp.simplify(sp.residue(term / s ** k, s, 0))
        a = sp.Rational(a.numerator, a.denominator)
        out.append(beta_mean(res, a, b) if res != 0 else sp.Integer(0))
    return out


def crossed(k, weight, qv=sp.Rational(1, 4)):
    expr = weight * qv * s * (s - qv) / (s ** (k + 1) * (s - qv) ** k)
    return sp.residue(expr, s, 0), sp.residue(expr, s, qv)


def soft_z4():
    """z^4 Taylor coefficient of stu (s log s + u log u) at fixed t = -q (s = c + z, u = c - z, q = 2c)."""
    expr = (-2 * cc) * (cc + z) * (cc - z) * ((cc + z) * sp.log(cc + z) + (cc - z) * sp.log(cc - z))
    ser = sp.series(expr, z, 0, 6).removeO()
    return sp.simplify(ser.coeff(z, 4))


def c1_bare(poly_expr):
    """Exact C1 tree column: Phi[[z^6] P] with s = q/2 + z, t = -q, u = q/2 - z."""
    e = sp.expand(poly_expr.subs({s: q / 2 + z, t: -q, u: q / 2 - z}))
    c6 = sp.Poly(e, z).coeff_monomial(z ** 6)
    weight = sp.diff((v ** 5 * (1 - v) ** 5), v, 3)
    a, b = sp.Rational(1, 2500), sp.Rational(1, 4)
    return sp.integrate(sp.expand(weight * c6.subs(q, a + (b - a) * v)), (v, 0, 1))


CONTACTS = {"h_x2": X_SYM ** 2, "h_xy": X_SYM * Y_SYM, "h_x3": X_SYM ** 3, "h_y2": Y_SYM ** 2,
            "h_x2y": X_SYM ** 2 * Y_SYM, "h_x4": X_SYM ** 4, "h_xy2": X_SYM * Y_SYM ** 2,
            "g_nm_0": 2 * Y_SYM ** 2, "g_nm_x": 2 * X_SYM * Y_SYM ** 2}
GR_SOURCES = {  # BKZ v2 (F33), (F34) after stripping (4pi)^-2 (kappa/2)^4 and the helicity factors
    "F33_all_plus_h": -X_SYM / 120,
    "F34_single_minus_2stu2g": 2 * Y_SYM ** 2 * X_SYM / (360 * Y_SYM ** 2),
}


def bare_rows():
    """Exact bare MHV rows: oint P(s, -q) s^-k ds/(2 pi i) = [s^(k-1)] P, Beta(3,3)-smeared."""
    polys = {"g0": sp.Integer(1), "g2": X_SYM, "g3": Y_SYM, "g4": X_SYM ** 2}
    rows = {}
    for rid, (k, b) in {"R1": (1, sp.Rational(1, 4)), "R2": (1, sp.Rational(1, 16)),
                        "R3": (3, sp.Rational(1, 4)), "R4": (3, sp.Rational(1, 16))}.items():
        vals = []
        for name, p in polys.items():
            e = sp.expand(p.subs(FIXED))
            coeff = sp.Poly(e, s).coeff_monomial(s ** (k - 1)) if e.has(s) or k == 1 else (e if k == 1 else 0)
            vals.append(str(beta_mean(sp.sympify(coeff), sp.Rational(1, 2500), b)))
        rows[rid] = vals
    return rows


def circular_zero_slice(rows, column, eps=sp.Rational(1, 10 ** 6)):
    """Measured negative control for erratum 65: a box on (g0, g2, g3, g4) derived at the a3 = 0 slice
    cannot bound a3.  With C the exact 4x4 bare-row matrix and c the a3^2 column, every a3 is solved by
    g(a3) = C^-1 (T - a3^2 c) when det C != 0, so the rows alone leave a3 free.  A 'bound' obtained by
    requiring g(a3) to stay in a box of half-width eps around the zero-slice solution g(0) is
    a3^2 <= eps / max_i |(C^-1 c)_i|.  The control runs that pipeline on two different targets T and
    flags circularity when the derived bound is identical (it depends only on the box width, never on
    the data) while a3 itself stays unconstrained by the rows."""
    C = sp.Matrix([[sp.Rational(x) for x in rows[r]] for r in ("R1", "R2", "R3", "R4")])
    cvec = sp.Matrix([sp.Rational(x) for x in column])
    det = C.det()
    if det == 0:
        return {"det_C": "0", "flagged": False}
    w = C.LUsolve(cvec)
    if all(x == 0 for x in w):  # no a3 dependence at all: nothing for a box to be circular about
        return {"det_C": str(det), "Cinv_c": [str(x) for x in w], "flagged": False}

    def derived_bound(T):
        g0 = C.LUsolve(T)
        # largest a3^2 with |g(a3) - g(0)|_inf <= eps, by exact bisection-free algebra per component
        caps = [eps / abs(wi) for wi in w if wi != 0]
        a2 = min(caps)
        g_at = g0 - a2 * w
        assert max(abs(x) for x in (g_at - g0)) == eps
        return a2

    T1 = C * sp.Matrix([1, 2, 3, 4])
    T2 = C * sp.Matrix([sp.Rational(-7, 3), sp.Rational(5, 11), 13, sp.Rational(-1, 17)])
    b1, b2 = derived_bound(T1), derived_bound(T2)
    free = all((C * (C.LUsolve(T1 - a * a * cvec)) + a * a * cvec - T1) == sp.zeros(4, 1)
               for a in (0, 1, sp.Rational(7, 2)))
    return {"det_C": str(det), "Cinv_c": [str(x) for x in w], "eps": str(eps),
            "derived_a3sq_bound_target1": str(b1), "derived_a3sq_bound_target2": str(b2),
            "rows_admit_every_a3": bool(free),
            "flagged": bool(det != 0 and any(x != 0 for x in w) and b1 == b2 and free)}


# ------------------------------------------------------------------ N=8 float sample

def float_source(row, part, order=24):
    k, b = {"R1": (1, 0.25), "R2": (1, 1 / 16), "R3": (3, 0.25), "R4": (3, 1 / 16)}[row]
    a = 1 / 2500
    xg, wg = np.polynomial.legendre.leggauss(order)

    def nodes(edges):
        e = np.asarray(edges, float)
        mid, half = (e[:-1] + e[1:]) / 2, (e[1:] - e[:-1]) / 2
        return (mid[:, None] + half[:, None] * xg).ravel(), (half[:, None] * wg).ravel()
    th, wth = nodes(np.linspace(0.0, math.pi, 25))
    # graded near y = 0: 1/q has a pole at y = -a/(b - a), just outside the interval
    y, wy = nodes([0.0, 1e-5, 1e-4, 1e-3, 1e-2, 0.03, 0.06, 0.1] + list(np.linspace(0.1, 1.0, 19)[1:]))
    qq = a + (b - a) * y
    r = 1 - qq / 2
    ss = qq[:, None] / 2 + r[:, None] * np.exp(1j * th)[None, :]
    tt = -qq[:, None] + 0 * ss
    uu = qq[:, None] - ss
    # rotated logs keep the principal cut off the closed arc, so Gauss-Legendre converges exponentially
    ls = np.log(-1j * ss) - 1j * math.pi / 2
    lu = np.log(1j * uu) + 1j * math.pi / 2
    lt = np.log(-tt + 0j)
    if part == "A":
        f = (uu * lt * ls + tt * ls * lu + ss * lt * lu) / (ss * tt * uu) / math.pi
    else:
        f = (ss * ls + tt * lt + uu * lu) / (ss * tt * uu) / math.pi
    jac = r[:, None] * np.exp(1j * th)[None, :] * wth[None, :]
    arc = np.real((f / ss ** k * jac).sum(axis=1)) / math.pi
    return float(np.dot(arc, 30 * y ** 2 * (1 - y) ** 2 * wy))


def n8_sample():
    raw = git_show(c.C24E, f"{c.DIR_24E}/{PIN_ONE_LOOP[0]}")
    sha_ok = hashlib.sha256(raw).hexdigest() == PIN_ONE_LOOP[1]
    pinned = json.loads(raw)["rows"]
    out, inside, worst = {}, 0, 0.0
    for row in ("R1", "R2", "R3", "R4"):
        for part in ("A", "B"):
            val = float_source(row, part)
            lo, hi = (float(sp.Rational(pinned[row]["source"][part][x])) for x in ("lo", "hi"))
            dev = 0.0 if lo <= val <= hi else min(abs(val - lo), abs(val - hi))
            worst = max(worst, dev)
            inside += dev <= 1e-9
            out[f"{row}_{part}"] = {"auditor_float": val, "pinned_lo": lo, "pinned_hi": hi,
                                    "outside_by": dev}
    # corner recovery sample: the affine row value lambda (A + ell B) at the 8 lambda/ell corners of P1 and P4
    corners = 0
    agree = 0
    for row in ("R1", "R3"):
        for lam in (1 / 1600, 1 / 100):
            for ell in (float(c.ELL_WINDOW[0]), float(c.ELL_WINDOW[1])):
                mine = lam * (out[f"{row}_A"]["auditor_float"] + ell * out[f"{row}_B"]["auditor_float"])
                plo = lam * (out[f"{row}_A"]["pinned_lo"] + ell * out[f"{row}_B"]["pinned_hi"])
                phi = lam * (out[f"{row}_A"]["pinned_hi"] + ell * out[f"{row}_B"]["pinned_lo"])
                corners += 1
                agree += (plo - 1e-9 <= mine <= phi + 1e-9)
    return {"pinned_sha256_verified": sha_ok, "entries": out, "entries_within_1e-9": inside,
            "entries_total": len(out), "max_outside": worst, "corner_checks": corners, "corner_agree": agree}


def main():
    reported = json.loads(git_show(c.C24M["results"], f"{c.DIR_24M}/pilot/checks.json"))["N1"]
    quad, factor_two = bkz_612(), bkz_612(2)
    col = channel_column(True)
    swapped = channel_column(False)
    crossed_out = {}
    for k in (2, 3, 4):
        for wt in (10, 2):
            r0, rq = crossed(k, wt)
            crossed_out[f"k{k}_w{wt}"] = [str(r0), str(rq)]
    soft = soft_z4()
    contacts = {name: str(c1_bare(p)) for name, p in CONTACTS.items()}
    sources = {name: str(c1_bare(sp.cancel(p))) for name, p in GR_SOURCES.items()}
    weight = sp.diff((v ** 5 * (1 - v) ** 5), v, 3)
    a, b = sp.Rational(1, 2500), sp.Rational(1, 4)
    moments = {n: str(sp.integrate(sp.expand(weight * (a + (b - a) * v) ** n), (v, 0, 1))) for n in range(4)}
    brows = bare_rows()
    circ = circular_zero_slice(brows, col)
    neg = {  # negative controls: each must FAIL (i.e. differ from the passing value) as required
        "factor_two_fails": factor_two != quad,
        "dropped_crossed_pole_detected": any(sp.Rational(v0) != 0 for v0, _ in crossed_out.values()),
        "swapped_map_detected": [str(x) for x in swapped] != [str(x) for x in col],
        "circular_zero_slice_box_flagged": circ["flagged"],
    }
    out = {
        "bkz_612_coefficient": str(quad), "factor_two_coefficient": str(factor_two),
        "corrected_column": [str(x) for x in col],
        "swapped_column_exact": [str(x) for x in swapped],
        "swapped_column_float": [float(x) for x in swapped],
        "crossed_residues_q_quarter": crossed_out,
        "crossed_sums_zero": all(sp.Rational(x0) + sp.Rational(x1) == 0 for x0, x1 in crossed_out.values()),
        "soft_z4": str(soft),
        "c1_bare_contacts": contacts, "c1_gr_sources": sources, "c1_smearing_moments": moments,
        "bare_rows": brows,
        "negative_controls": neg,
        "circular_zero_slice": circ,
        "n8_sample": n8_sample(),
    }
    out["agreement_with_24M"] = {
        "quadratic": reported["quadratic_coefficient"] == out["bkz_612_coefficient"],
        "factor_two": reported["factor_two_coefficient"] == out["factor_two_coefficient"],
        "column": reported["corrected_column"] == out["corrected_column"],
        "crossed": reported["crossed_residues"] == crossed_out,
        "soft_z4": reported["soft_z4"] == out["soft_z4"],
        "bare_rows": reported["n8"]["bare_rows"] == brows,
    }
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    c.wait_load()
    res = main()
    if args.write:
        c.write_json("results/controls.json", res)
    else:
        print(c.dumps(res), end="")
