"""Rows whose massive (Stueckelberg) branch passes the vertical screen (auditor's computation).

For each Sage 410 T2 row in ks410_all.json with a massive-branch vertical candidate, rebuild the
integral solution family lambda(t) = GM^-1 (phi0 + sum t_i k_i) in M (x) Q and record:
  * the screen's sample t, lambda.lambda and lambda.c2;
  * Theta(t), the gauging functional on the base generators (nonzero for a genuinely massive U(1)');
  * G4(t) = lambda(t) + c2/2, the quadratic form G4.G4 on the family and its signature;
  * a further necessary test for a supersymmetric vacuum without anti-D3 branes: G4 self-dual
    gives G4.G4 >= 0, and N_D3 = chi/24 - G4.G4/2 must be a non-negative integer, so
    0 <= G4.G4 <= chi/12.  When the family form is positive definite the solutions lie in a
    bounded ellipsoid and are enumerated exactly; otherwise a box |t_i| <= BOX is scanned and the
    result is labelled as a box scan.
  * the discrete remnant: the Stueckelberg couplings Theta_a = G4 . (6 omega_1 . D_a) leave Z_g,
    g = gcd(Theta_a), acting on the raw (sixths) U(1)' charges.  The I x A survivor's LQD, LLE, UDD
    and LH_u carry raw charge +-6, so they stay forbidden only if g does not divide 6.
  * the glue window: for a primitive self-dual G4 = G_vert + G_perp (G_perp orthogonal to the
    vertical span, possibly glued), both parts are primitive (2,2), so G_vert.G_vert >= 0 and
    G_perp.G_perp >= 0 (Hodge-Riemann) and G_vert.G_vert <= chi/12.  G_vert must still come from
    phi in M-dual, i.e. an integral t, so the integral t in the window (integrality of lambda not
    required) are the only vertical projections any glued flux can have.
This is an extra filter beyond the brief's lattice-membership test; it does not decide whether
lambda lies in H^4(Y, Z) (the saturation of M), which stays the open gap.
Usage: python3 candidates.py [--rows 30,31]   -> candidates.json (written after every row)
"""
import itertools
import pathlib
import json
import math
import os
import time

import sympy as sp

from probe6 import ks410_analysis, vertical_screen

HERE = os.path.dirname(os.path.abspath(__file__))
PATH = os.path.join(HERE, "ks410_rows.json")
BOX = 6
WINDOW_CAP = 5_000_000
VOLUME_GUARD = 2e7


def lll_gram(A, delta=None):
    """Exact LLL reduction of a positive-definite rational Gram matrix A (list of lists of Fractions).
    Returns (B, G): B is an integer unimodular matrix whose rows are the reduced basis vectors in the
    original coordinates, and G = B A B^T is their Gram matrix (size-reduced, Lovasz delta = 3/4)."""
    from fractions import Fraction as Fq
    delta = Fq(3, 4) if delta is None else delta
    k = len(A)
    B = [[int(i == j) for j in range(k)] for i in range(k)]
    G = [row[:] for row in A]

    def gso():
        mu = [[Fq(0)] * k for _ in range(k)]
        bn = [Fq(0)] * k
        for i in range(k):
            for j in range(i):
                mu[i][j] = (G[i][j] - sum(mu[j][m] * mu[i][m] * bn[m] for m in range(j))) / bn[j]
            bn[i] = G[i][i] - sum(mu[i][m] ** 2 * bn[m] for m in range(i))
        return mu, bn

    def reduce(i, j, r):          # b_i <- b_i - r b_j
        B[i] = [B[i][a] - r * B[j][a] for a in range(k)]
        gii = G[i][i] - 2 * r * G[i][j] + r * r * G[j][j]
        for m in range(k):
            if m != i:
                G[i][m] = G[m][i] = G[i][m] - r * G[j][m]
        G[i][i] = gii

    i = 1
    while i < k:
        for j in range(i - 1, -1, -1):
            mu, _ = gso()
            r = round(mu[i][j])
            if r:
                reduce(i, j, r)
        mu, bn = gso()
        if bn[i] >= (delta - mu[i][i - 1] ** 2) * bn[i - 1]:
            i += 1
        else:
            B[i], B[i - 1] = B[i - 1], B[i]
            G[i], G[i - 1] = G[i - 1], G[i]
            for row in G:
                row[i], row[i - 1] = row[i - 1], row[i]
            i = max(i - 1, 1)
    return B, G


def fincke_pohst(H, center, R, cap):
    """All integer t with (t - c)^T H (t - c) <= R (H positive definite).  The lattice Z^k is first
    LLL-reduced exactly with respect to H (t = B^T s, B unimodular), which makes the form
    well-conditioned; the s are then enumerated coordinate by coordinate along the exact rational
    decomposition B H B^T = U^T diag(q) U (U unit upper triangular, |u_ij| <= 1/2 after size
    reduction), after an exact integer shift that puts the centre within 1/2 of the origin (the raw
    centre can have 30+ digit coordinates, where floating-point centres would cancel catastrophically).
    Only the interval centres and half-widths are taken in floating point, widened by a slack; every
    returned point is re-checked exactly by the caller.  Returns (points, capped)."""
    from fractions import Fraction as Fq
    k = H.shape[0]
    fq = lambda x: Fq(int(sp.Rational(x).p), int(sp.Rational(x).q))
    A0 = [[fq(H[i, j]) for j in range(k)] for i in range(k)]
    c0 = [fq(x) for x in center]
    Bm, A = lll_gram(A0)
    Bs = sp.Matrix(Bm)
    assert abs(Bs.det()) == 1
    c_full = [fq(x) for x in (Bs.T.inv() * sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in c0]))]
    shift = [round(x) for x in c_full]                 # exact integer shift: s = shift + s', |c'_i| <= 1/2
    c = [x - z for x, z in zip(c_full, shift)]
    q = [Fq(0)] * k
    u = [[Fq(0)] * k for _ in range(k)]
    for i in range(k):
        q[i] = A[i][i] - sum(q[m] * u[m][i] ** 2 for m in range(i))
        assert q[i] > 0
        for j in range(i + 1, k):
            u[i][j] = (A[i][j] - sum(q[m] * u[m][i] * u[m][j] for m in range(i))) / q[i]
        u[i][i] = Fq(1)
    out = []
    qf = [float(x) for x in q]
    uf = [[float(x) for x in row] for row in u]
    cf = [float(x) for x in c]
    slack = 1e-7 * (1 + float(R))

    def rec(i, t, rem):
        if len(out) > cap:
            return
        if i < 0:
            out.append([sum(Bm[m][a] * (t[m] + shift[m]) for m in range(k)) for a in range(k)])
            return
        mid = cf[i] - sum(uf[i][j] * (t[j] - cf[j]) for j in range(i + 1, k))
        half = math.sqrt(max(rem + slack, 0.0) / qf[i]) * (1 + 1e-9) + 1e-6
        for v in range(math.floor(mid - half), math.ceil(mid + half) + 1):
            y = v - mid
            r2 = rem - qf[i] * y * y
            if r2 < -slack:
                continue
            t[i] = v
            rec(i - 1, t, r2)
            if len(out) > cap:
                return

    rec(k - 1, [0] * k, float(R))
    return out[:cap], len(out) > cap


def ellipsoid_volume(H, R):
    k = H.shape[0]
    return float(math.pi ** (k / 2) / math.gamma(k / 2 + 1) * float(R) ** (k / 2) / math.sqrt(float(H.det())))


def family(L, sol):
    A, g, dual, prim = sol
    phi0, ker = dual
    GM = sp.Matrix(L.GM)
    GMi = GM.inv()
    lam0 = GMi * sp.Matrix(phi0)
    lams = [GMi * sp.Matrix(k) for k in ker]
    c2m = sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in L.mcoords(L.c2)])
    return GM, lam0, lams, c2m


def analyse_row(i):
    t0 = time.time()
    L, res = ks410_analysis(i, PATH)
    sol = res["massive"]["_sol"]
    scr = vertical_screen(L, sol)
    GM, lam0, lams, c2m = family(L, sol)
    k = len(lams)
    chi = sp.Rational(L.chi.numerator, L.chi.denominator)
    G0 = lam0 + c2m / 2
    lin = [2 * (G0.T * GM * l)[0] for l in lams]
    H = sp.Matrix(k, k, lambda a, b: (lams[a].T * GM * lams[b])[0])
    const = (G0.T * GM * G0)[0]
    posdef = bool(k > 0 and H.is_positive_definite)          # exact (sympy, rational entries)
    c2c2 = (c2m.T * GM * c2m)[0]
    from fractions import Fraction as Fq0
    _, Gred = lll_gram([[Fq0(int(H[a, b].p), int(H[a, b].q)) for b in range(k)] for a in range(k)]) if k else (None, [])
    try:
        import numpy as np
        eig_red = sorted(float(e) for e in np.linalg.eigvalsh(np.array([[float(x) for x in row] for row in Gred]))) if k else []
    except ImportError:
        eig_red = None
    max_digits = max((len(str(abs(H[a, b].p))) for a in range(k) for b in range(k)), default=0)

    def lam_of(t):
        return lam0 + sum((ti * l for ti, l in zip(t, lams)), sp.zeros(L.r, 1))

    from fractions import Fraction as Fq
    fq = lambda x: Fq(int(sp.Rational(x).p), int(sp.Rational(x).q))
    lq0 = fq((lam0.T * GM * lam0)[0])
    llin = [fq(2 * (lam0.T * GM * l)[0]) for l in lams]
    lquad = [[fq((lams[a].T * GM * lams[b])[0]) for b in range(k)] for a in range(k)]
    lc0 = fq((lam0.T * GM * c2m)[0])
    lcl = [fq((l.T * GM * c2m)[0]) for l in lams]
    gconst, glin = fq(const), [fq(x) for x in lin]
    gH = [[fq(H[a, b]) for b in range(k)] for a in range(k)]

    def integral(t):
        """lambda(t).lambda(t) in Z and Wu: lambda.lambda + lambda.c2 even (exact rationals)."""
        ll = lq0 + sum(llin[a] * t[a] for a in range(k)) + sum(lquad[a][b] * t[a] * t[b] for a in range(k) for b in range(k))
        sm = ll + lc0 + sum(lcl[a] * t[a] for a in range(k))
        return ll.denominator == 1 and sm.denominator == 1 and sm.numerator % 2 == 0

    def g4sq(t):
        return gconst + sum(glin[a] * t[a] for a in range(k)) + sum(gH[a][b] * t[a] * t[b] for a in range(k) for b in range(k))

    bound = fq(chi / 12)
    chiq = fq(chi)

    def theta(t):
        lam = lam_of(t)
        return [sp.Rational(v) for v in L.theta_of_lambda([sp.Rational(x) for x in lam]).values()]

    def point(t, v):
        th = theta(t)
        integral_theta = all(x.q == 1 for x in th)
        g = int(sp.igcd(*[int(x) for x in th])) if integral_theta and any(th) else None
        return {"t": list(t), "G4_squared": str(v), "N_D3": str(chiq / 24 - v / 2), "theta": [str(x) for x in th],
                "theta_integral": integral_theta, "remnant_order_g": g,
                "dim4_forbidden_by_Zg": (g is not None and 6 % g != 0)}

    sols, scanned, mode, window, volume = [], 0, None, 0, None
    if posdef:
        mode = "ellipsoid (exact, Fincke-Pohst)"
        Hi = H.inv()
        center = -Hi * sp.Matrix(lin) / 2
        m0 = g4sq([fq(x) for x in center])
        R = bound - m0
        volume = ellipsoid_volume(H, R) if R >= 0 else 0.0
        if R >= 0 and volume > VOLUME_GUARD:
            mode = f"ellipsoid volume {volume:.3g} too large to enumerate: not exhaustive"
        elif R >= 0:
            pts, capped = fincke_pohst(H, center, R, WINDOW_CAP)
            if capped:
                mode = f"ellipsoid window exceeds cap {WINDOW_CAP}: not exhaustive"
            for t in pts:
                scanned += 1
                v = g4sq(t)
                if 0 <= v <= bound:
                    window += 1
                    if integral(t):
                        sols.append(point(t, v))
        min_g4sq = str(m0)
    else:
        mode = f"box |t_i| <= {BOX} (not exhaustive)"
        min_g4sq = None
        for t in itertools.product(range(-BOX, BOX + 1), repeat=k):
            scanned += 1
            v = g4sq(t)
            if 0 <= v <= bound:
                window += 1
                if integral(t):
                    sols.append(point(t, v))
    sample = scr.get("sample")
    theta = None
    if sample:
        lam = lam_of(sample[0])
        theta = {g: str(v) for g, v in L.theta_of_lambda([sp.Rational(x) for x in lam]).items()}
    return {"index": i, "row": res["row"], "chi": str(chi), "c2_sq": str(c2c2), "family_rank": k,
            "screen_sample": sample, "theta_at_sample": theta,
            "theta_nonzero_at_sample": bool(theta) and any(sp.Rational(v) != 0 for v in theta.values()),
            "family_form_numerator_digits_max": max_digits,
            "reduced_form_eigenvalues_numerical": [round(e, 6) for e in eig_red] if eig_red is not None else None,
            "family_form_positive_definite_exact": posdef,
            "min_G4_squared_over_reals": min_g4sq, "tadpole_bound_G4_squared": str(bound),
            "search_mode": mode, "points_scanned": scanned, "glue_window_points": window,
            "ellipsoid_volume_estimate": volume,
            "window_count_over_volume": (round(window / volume, 4) if volume else None),
            "tadpole_compatible_integral_points": len(sols), "examples": sols[:5],
            "remnant_orders_at_tadpole_points": sorted(set(str(p["remnant_order_g"]) for p in sols)),
            "points_passing_tadpole_and_remnant": sum(1 for p in sols if p["dim4_forbidden_by_Zg"]),
            "seconds": round(time.time() - t0, 1)}


def main(only=None):
    data = json.loads(pathlib.Path(os.path.join(HERE, "ks410_all.json")).read_text(encoding="utf-8"))
    idx = [r["index"] for r in data["rows"] if r["massive"]["vertical_integral_candidate_exists"]]
    path = os.path.join(HERE, "candidates.json")
    prev = {}
    if only is not None and os.path.exists(path):
        prev = {r["index"]: r for r in json.loads(pathlib.Path(path).read_text(encoding="utf-8"))["rows"]}
    out = []
    for i in idx:
        if only is not None and i not in only and i in prev:
            out.append(prev[i])
            continue
        rec = analyse_row(i)
        out.append(rec)
        print(i, rec["family_rank"], rec["theta_nonzero_at_sample"], rec["family_form_positive_definite_exact"],
              rec["min_G4_squared_over_reals"], rec["tadpole_bound_G4_squared"], rec["search_mode"],
              rec["ellipsoid_volume_estimate"], rec["glue_window_points"],
              rec["tadpole_compatible_integral_points"], rec["points_passing_tadpole_and_remnant"],
              rec["remnant_orders_at_tadpole_points"], rec["seconds"], flush=True)
        write(path, idx, out)
    return write(path, idx, out)


def write(path, idx, out):
    r = {"rows_with_massive_candidates": idx, "rows": out,
         "rows_with_tadpole_compatible_points": [x["index"] for x in out if x["tadpole_compatible_integral_points"]],
         "rows_passing_tadpole_and_remnant": [x["index"] for x in out if x["points_passing_tadpole_and_remnant"]],
         "rows_not_exhaustive": [x["index"] for x in out if "not exhaustive" in x["search_mode"]]}
    with open(path, "w") as fh:
        json.dump(r, fh, indent=1, allow_nan=False, default=str)
    return r


if __name__ == "__main__":
    import sys
    only = [int(x) for x in sys.argv[sys.argv.index("--rows") + 1].split(",")] if "--rows" in sys.argv else None
    r = main(only)
    print(json.dumps({k: v for k, v in r.items() if k != "rows"}, indent=1))
