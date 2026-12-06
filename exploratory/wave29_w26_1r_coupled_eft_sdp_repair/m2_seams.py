"""M2: native coordinates, the exact cell cover and direct evaluation at the zone seams.

The zero-cutoff certificate (w2r_engine.py) composes every witness over cells in the common
coordinate B = (2J+1) sqrt(x).  This module checks that construction from outside:

  kappa_enclosure            kappa(x) = arcsin(sqrt x)/sqrt x is increasing (positive Taylor
                             coefficients) and the recorded upper bounds at x = 1/10 and
                             x = 400/403^2 enclose the mpmath values.
  native_coordinates         every channel's native Bessel coordinate 2N sqrt(x), N = n + (a+b+1)/2,
                             is recomputed from the kernel definitions below and matches the
                             engine's ledger (equal to B except h-psi P3 and the (4,5) u-cut, +3 sqrt x).
  cell_cover_proof           exact: the R_low x-bins tile [0, 1] for every J <= 200 and witness, and
                             for J >= 201 the tail cells cover x in (0, 1] with closed B-ranges.
  cell_sylvester             every cell of every witness is recomposed from results/w2r_cells.json.
  direct_seam_points         at points on and on both sides of B = 20, the gamma-gamma b_tail
                             (130, 165), the angular images of those seams, x = 1/10 and J = 200/201,
                             every block entry is evaluated independently (Jacobi coefficients from
                             the hypergeometric series, exact rational integration of the polynomial
                             part, Arb integration of the low-degree rational remainder).  At each
                             point and witness: every LDL^T pivot of the C = +1 block is positive for
                             all 32 off-diagonal sign patterns, the h-gamma and h-psi envelopes are
                             positive, the gamma-gamma scalars are positive, and every cell that
                             contains the point has ingredient bounds that hold at the point.

    python m2_seams.py        write results/m2_seams.json
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
from typing import Any

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import mpmath  # noqa: E402
from flint import acb, arb, ctx, fmpq, fmpq_poly  # noqa: E402

import compose as CM  # noqa: E402
import verdict as V  # noqa: E402
import w2r_core as C  # noqa: E402  (functional coefficient specs only)

RESULTS = LANE / "results"
PREC_BITS = 512
X0 = Q(1, 10)
X20 = Q(400, 403 * 403)
OFF_NAMES = ("H12_flip", "M13_s", "u13_hg", "M24_s", "u24_hg", "M34_s", "M45_s", "u45_hpsi")
LB_NAMES = ("I2", "K2", "K3", "I3", "H0", "H4", "P3", "m11", "m22")
UB_NAMES = ("rho",) + OFF_NAMES


# ---------------------------------------------------------------------------
# Independent kernel construction
# ---------------------------------------------------------------------------
def fq(q: Q) -> fmpq:
    return fmpq(q.numerator, q.denominator)


def a_of(v: fmpq | Q | int) -> arb:
    if isinstance(v, int):
        return arb(v)
    if isinstance(v, Q):
        return arb(v.numerator) / arb(v.denominator)
    return arb(int(v.p)) / arb(int(v.q))


@lru_cache(maxsize=None)
def jacobi_y(n: int, a: int, b: int) -> fmpq_poly:
    """P_n^(a,b)(1 - 2y) = C(n+a, n) 2F1(-n, n+a+b+1; a+1; y), as a polynomial in y."""
    if n < 0:
        return fmpq_poly([0])
    c = fmpq(math.comb(n + a, n))
    coeffs = []
    for k in range(n + 1):
        coeffs.append(c)
        c = c * fmpq((k - n) * (n + a + b + 1 + k), (k + a + 1) * (k + 1))
    return fmpq_poly(coeffs)


Y = fmpq_poly([0, 1])
ONE = fmpq_poly([1])
QY = fmpq_poly([1, -1])       # q = 1 - y
UY = fmpq_poly([1, 1])        # u = 1 + y


def om_poly(coeffs: list[str], ks: tuple[int, ...]) -> fmpq_poly:
    """(1 - p)^3 sum_i c_i p^(ks[i])."""
    s = fmpq_poly([0])
    for c, k in zip(coeffs, ks):
        s += fq(Q(c)) * fmpq_poly([0] * k + [1])
    return s * fmpq_poly([1, -1]) ** 3


def gg_phis(spec_name: str) -> dict[str, fmpq_poly]:
    sp = C.GG_COUPLED_SPECS[spec_name]
    return {"g": om_poly(sp["cg"], (1, 2, 3, 4, 5, 6, 7, 8)), "f": om_poly(sp["cf"], (1, 2, 3, 4, 5, 6, 7, 8)),
            "h": om_poly(sp["ch"], (2, 3, 4, 5, 6, 7, 8)), "0": om_poly(sp["c0"], (1, 2, 3, 4, 5, 6, 7, 8)),
            "b": om_poly(sp["cb"], (3, 4, 5, 6, 7, 8))}


PHI_UNIV = fmpq_poly([0, 23, 30, 395]) * fmpq_poly([1, -1]) ** 6
PSI5 = fmpq_poly([0] * 5 + [5544]) * fmpq_poly([1, -1]) ** 6
PSI4 = fmpq_poly([0] * 4 + [2310]) * fmpq_poly([1, -1]) ** 6


def gg_kernels(J: int) -> dict[str, tuple[fmpq_poly, int, int]]:
    """Gamma-gamma kernels N(y) / ((1-y)^a (1+y)^b) at spin J (definitions as in W26-1 Eq. (3.7),
    with the A1c sign of I_beta2,3)."""
    L = J * (J + 1)
    f0 = jacobi_y(J, 0, 0)
    f04 = jacobi_y(J - 2, 0, 4)
    f22 = jacobi_y(J - 2, 2, 2) / fmpq(math.comb(J, 2))
    f40 = jacobi_y(J - 2, 4, 0) / fmpq(math.comb(J + 2, 4))
    pref4 = fmpq((J - 1) * J * (J + 1) * (J + 2), 96)
    kb = fmpq(1, 4) * Y * Y * (fmpq_poly([8, -7]) - L * QY)
    tb = pref4 * Y * Y * fmpq_poly([2, -1]) * f40
    return {
        "g1": (f0 - Y, 1, 0),
        "f": (L * Y ** 3 * QY + fmpq(1, 2) * UY * (fmpq_poly([2, -1]) * f0 - Y * Y * fmpq_poly([4, -3])), 2, 1),
        "01": (L * Y * Y * QY - Y * (ONE - f0), 2, 0),
        "b1": (fmpq(L, 4) * Y * Y, 0, 1),
        "g2": (f04 * UY + Y, 0, 1),
        "02": (Y * fmpq_poly([1, 7 - L]) - Y * f04 * UY, 0, 1),
        "b22_even": (kb - tb, 2, 0),
        "b22_odd": (kb + tb, 2, 0),
        "h": (fmpq(1, 8) * Y * (fmpq_poly([2, -1]) * UY * f22 - 2 * Y * Y), 1, 1),
    }


def univ_kernels(J: int) -> dict[str, tuple[fmpq_poly, int, int]]:
    out = {}
    if J >= 1:
        out["I2"] = (jacobi_y(J - 1, 0, 2), 0, 0)
        out["K2"] = (jacobi_y(J - 1, 0, 2) * QY, 0, 0)
    if J >= 3:
        out["I3"] = (jacobi_y(J - 3, 0, 6), 0, 0)
        out["K3"] = (jacobi_y(J - 3, 0, 6) * QY, 0, 0)
    out["H0"] = (jacobi_y(J, 0, 0), 0, 0)
    if J >= 4:
        out["H4"] = (jacobi_y(J - 4, 0, 8) * QY, 0, 0)
    out["P3"] = (jacobi_y(J, 0, 3), 0, 0)
    return out


def off_kernels(J: int) -> dict[str, tuple[fmpq_poly, int, int, fmpq_poly, arb]]:
    """(N(y), a, b, weight function psi, scalar prefactor incl. powers of x handled by caller)."""
    out: dict[str, Any] = {}
    out["M13_s"] = (jacobi_y(J, 0, 0), 0, 0, PSI5, arb(1) / 2)
    out["u45_hpsi"] = (Y * Y * jacobi_y(J, 3, 0), 1, 0, PSI4, arb(1))
    if J >= 1:
        out["u24_hg"] = (jacobi_y(J - 1, 0, 2), 1, 0, PSI5, arb(1))          # times x
    if J >= 3:
        out["u13_hg"] = (jacobi_y(J - 3, 0, 6), 0, 0, PSI5, arb(1))
        out["H12_flip"] = (Y * fmpq_poly([2, -1]) * jacobi_y(J - 3, 2, 4), 0, 0, PSI5,
                           (arb((J + 2) * (J + 3)) / arb((J - 2) * (J - 1))).sqrt() / 2)
    if J >= 4:
        out["M24_s"] = (Y * QY * jacobi_y(J - 4, 2, 6), 0, 0, PSI5,
                        (arb((J + 3) * (J + 4)) / arb((J - 3) * (J - 2))).sqrt() / 2)   # times x
        out["M34_s"] = (fmpq_poly([2, -1]) * Y * Y * jacobi_y(J - 4, 4, 4), 0, 0, PSI5,
                        (arb((J + 1) * (J + 2) * (J + 3) * (J + 4)) / arb(J * (J - 1) * (J - 2) * (J - 3))).sqrt() / 4)
        out["M45_s"] = (Y * Y * jacobi_y(J - 4, 3, 5), 0, 0, PSI4,
                        (arb((J + 2) * (J + 3) * (J + 4)) / arb((J - 3) * (J - 2) * (J - 1))).sqrt() / 2)
    return out


NATIVE_TABLE = {   # name: (n offset j_off, alpha, beta) of the Jacobi factor, from the kernels above
    "H0": (0, 0, 0), "I2": (1, 0, 2), "K2": (1, 0, 2), "I3": (3, 0, 6), "K3": (3, 0, 6), "H4": (4, 0, 8), "P3": (0, 0, 3),
    "H12_flip": (3, 2, 4), "M13_s": (0, 0, 0), "u13_hg": (3, 0, 6), "M24_s": (4, 2, 6), "u24_hg": (1, 0, 2),
    "M34_s": (4, 4, 4), "M45_s": (4, 3, 5), "u45_hpsi": (0, 3, 0),
}


def integrate(phi: fmpq_poly, N: fmpq_poly, a: int, b: int, x: Q) -> arb:
    """int_0^1 phi(p) N(x p^2) / ((1 - x p^2)^a (1 + x p^2)^b) dp: exact polynomial part plus an
    Arb integral of the remainder (degree < a + b in y)."""
    D = QY ** a * UY ** b
    if a + b:
        Qd, R = divmod(N, D)
    else:
        Qd, R = N, fmpq_poly([0])
    xq = fq(x)
    deg = Qd.degree()
    coeffs = [fmpq(0)] * (2 * max(deg, 0) + 1)
    xp = fmpq(1)
    for k in range(deg + 1):
        coeffs[2 * k] = Qd[k] * xp
        xp *= xq
    F = (phi * fmpq_poly(coeffs)).integral()
    val = a_of(F(fmpq(1)))
    if R.degree() < 0:
        return val
    rc = [acb(a_of(R[k])) for k in range(R.degree() + 1)]
    pc = [acb(a_of(phi[k])) for k in range(phi.degree() + 1)]
    xa = acb(a_of(x))

    def f(t: acb, _analytic: bool) -> acb:
        yv = xa * t * t
        num = acb(0)
        for c in reversed(rc):
            num = num * yv + c
        ph = acb(0)
        for c in reversed(pc):
            ph = ph * t + c
        return ph * num / ((1 - yv) ** a * (1 + yv) ** b)

    rem = acb.integral(f, 0, 1)
    assert rem.imag.contains(0)
    return val + rem.real


# ---------------------------------------------------------------------------
# Direct evaluation at a point
# ---------------------------------------------------------------------------
def point_values(J: int, x: Q, specs: tuple[str, ...]) -> dict[str, Any]:
    ctx.prec = PREC_BITS
    vals: dict[str, Any] = {"univ": {}, "off": {}, "gg": {}}
    for name, (N, a, b) in univ_kernels(J).items():
        vals["univ"][name] = integrate(PHI_UNIV, N, a, b, x)
    xa = a_of(x)
    for name, (N, a, b, psi, pref) in off_kernels(J).items():
        v = integrate(psi, N, a, b, x) * pref
        if name in ("u24_hg", "M24_s"):
            v = v * xa
        vals["off"][name] = v
    if J >= 2:
        ker = gg_kernels(J)
        for spec in specs:
            ph = gg_phis(spec)
            I = {k: (integrate(ph[c], *ker[k], x) if ph[c].degree() >= 0 else arb(0))
                 for k, c in (("g1", "g"), ("f", "f"), ("01", "0"), ("b1", "b"), ("g2", "g"), ("02", "0"),
                              ("b22_even", "b"), ("b22_odd", "b"), ("h", "h"))}
            ph_pref = arb((J - 1) * J * (J + 1) * (J + 2)).sqrt()
            vals["gg"][spec] = {
                "m11": I["g1"] + I["f"] + I["01"] + I["b1"],
                "V_minus": I["g1"] - I["f"] + I["01"] + I["b1"],
                "m22": I["g2"] + I["02"] + I["b22_even"],
                "odd_scalar": I["g2"] + I["02"] + I["b22_odd"],
                "m12": ph_pref * I["h"],
            }
    return vals


def ldl_pivots(M: list[list[arb]]) -> list[arb]:
    n = len(M)
    A = [row[:] for row in M]
    piv = []
    for k in range(n):
        d = A[k][k]
        piv.append(d)
        if not d > 0:
            return piv
        for i in range(k + 1, n):
            f = A[i][k] / d
            for j in range(k + 1, n):
                A[i][j] = A[i][j] - f * A[k][j]
    return piv


def witness_at_point(J: int, x: Q, vals: dict[str, Any], wit: dict[str, Any]) -> dict[str, Any]:
    w = {k: a_of(Q(v)) for k, v in wit["weights"].items()}
    g = lambda k: w.get(k, arb(0))  # noqa: E731
    dim = int(wit["dim"])
    u, o = vals["univ"], vals["off"]
    out: dict[str, Any] = {"checks": {}, "min_pivot": None}
    pivs: list[arb] = []
    xa = a_of(x)
    if "I2" in u:
        d1 = (arb(1) / 4 + 3 * xa / 4) * u["I2"] + arb(3) / 4 * u["K2"]
        h11 = g("w_hg") * d1 - g("d_24") * abs(o.get("u24_hg", arb(0)))
        if "I3" in u:
            d3 = u["K3"] / 4 + 3 * (1 - xa) / 4 * u["I3"]
            h22 = g("w_hg") * d3 - g("d_13") * abs(o["u13_hg"])
            h12 = g("d_flip") * abs(o["H12_flip"])
            p = ldl_pivots([[h11, h12], [h12, h22]])
        else:
            p = [h11]
        pivs += p
        out["checks"]["hgamma_pd"] = all(v > 0 for v in p)
    if dim == 5:
        fh = g("w_hpsi") * u["P3"] - g("d_45") * abs(o["u45_hpsi"])
        pivs.append(fh)
        out["checks"]["hpsi_positive"] = bool(fh > 0)
    gg = vals["gg"].get(wit["gg_spec"])
    if gg is not None:
        if J % 2 == 0:
            m11, m22, m12 = gg["m11"], gg["m22"], gg["m12"]
            out["checks"]["V_minus_positive"] = bool(gg["V_minus"] > 0)
            ents = [m11, m22]
            links = {(0, 1): m12}
            if dim >= 4:
                ents += [g("w_hh") * u["H0"], g("w_hh") * u["H4"]]
                links.update({(0, 2): g("d_13") * o["M13_s"], (1, 3): g("d_24") * o["M24_s"],
                              (2, 3): g("d_34") * o["M34_s"]})
            if dim == 5:
                ents.append(g("w_psipsi") * u["I2"])
                links[(3, 4)] = g("d_45") * o["M45_s"]
            worst: arb | None = None
            ok_all = True
            for signs in product((1, -1), repeat=len(links)):
                M = [[ents[i] if i == j else arb(0) for j in range(dim if dim > 2 else 2)] for i in range(dim if dim > 2 else 2)]
                for s, ((i, j), v) in zip(signs, links.items()):
                    M[i][j] = M[j][i] = s * v
                p = ldl_pivots(M)
                ok_all &= len(p) == len(M) and all(v > 0 for v in p)
                mp_ = min(p, key=lambda t: float(t.mid()))
                worst = mp_ if worst is None or float(mp_.mid()) < float(worst.mid()) else worst
            out["checks"]["plus_block_pd_all_signs"] = bool(ok_all)
            if worst is not None:
                pivs.append(worst)
        else:
            out["checks"]["odd_scalar_positive"] = bool(gg["odd_scalar"] > 0)
    out["ok"] = all(out["checks"].values())
    mp = min(pivs, key=lambda t: float(t.mid())) if pivs else None
    out["min_pivot"] = None if mp is None else mp.str(6, radius=False)
    return out


def containing_cells(cells: list[dict[str, Any]], J: int, x: Q) -> list[dict[str, Any]]:
    N2 = (2 * J + 1) ** 2
    out = []
    for c in cells:
        if c["zone"] == "R_low":
            if c["J"] == J and Q(c["x_lo"]) <= x <= Q(c["x_hi"]):
                out.append(c)
            continue
        if J <= C.L_CUT or not (Q(c["x_lo"]) <= x <= Q(c["x_hi"])):
            continue
        if N2 * x < Q(c["B_lo"]) ** 2:
            continue
        if c["B_hi"] is not None and N2 * x > Q(c["B_hi"]) ** 2:
            continue
        out.append(c)
    return out


def cell_consistency(cell: dict[str, Any], J: int, x: Q, vals: dict[str, Any], spec: str) -> list[str]:
    """Every ingredient bound of the cell must hold at the point (B^scale_pow scaling)."""
    s = (a_of((2 * J + 1) ** 2 * x).sqrt()) ** int(cell["scale_pow"])
    gg = vals["gg"].get(spec, {})
    direct: dict[str, arb] = dict(vals["univ"])
    direct.update(vals["off"])
    if J % 2 == 0 and gg:
        direct["m11"], direct["m22"] = gg["m11"], gg["m22"]
        direct["rho"] = abs(gg["m12"]) / (gg["m11"] * gg["m22"]).sqrt() if gg["m11"] > 0 and gg["m22"] > 0 else arb(2)
    bad = []
    for name, bound in cell["ing"].items():
        if name not in direct:
            continue
        if name in ("m11", "m22", "rho", "M13_s", "M24_s", "M34_s", "M45_s") and J % 2 == 1:
            continue
        v = direct[name]
        bq = a_of(Q(bound))
        if name in LB_NAMES:
            ok = bool((s * v - bq) >= 0)
        elif name == "rho":
            ok = bool(v <= bq)
        else:
            ok = bool((s * abs(v) - bq) <= 0)
        if not ok:
            bad.append(f"{cell['zone']}:{name}")
    return bad


def simplest_between(lo: Q, hi: Q) -> Q:
    """The rational with the smallest denominator in the open interval (lo, hi), 0 <= lo < hi.
    Off-seam sample points use it so that x^k stays small in exact arithmetic."""
    assert 0 <= lo < hi
    n = lo.numerator // lo.denominator
    if n + 1 < hi:
        return Q(n + 1)
    if lo == n:
        return n + Q(1, (1 / (hi - n)).numerator // (1 / (hi - n)).denominator + 1)
    return n + 1 / simplest_between(1 / (hi - n), 1 / (lo - n))


def seam_points(b_tails: dict[str, Q]) -> list[tuple[str, int, Q]]:
    mpmath.mp.dps = 50

    def up(v: Any) -> Q:          # a rational >= v (v > 0), 40 significant digits
        return Q(mpmath.nstr(v * (1 + mpmath.mpf(10) ** -35), 40, min_fixed=-60, max_fixed=60))

    pts: list[tuple[str, int, Q]] = []
    for J in (199, 200):
        N = 2 * J + 1
        bins = C._rlow_bins_for_J(J)
        for lab, x in (("x=1e-4", Q(1, 10 ** 4)), ("B=20", Q(400, N * N)), ("x=1/100", Q(1, 100)),
                       ("x=1/10", X0), ("x=1/2", Q(1, 2)), ("x=9/10", Q(9, 10)),
                       ("R_low bin edge 1", bins[0][2]), ("R_low bin edge 2", bins[1][2])):
            pts.append((f"R_low J={J} {lab}", J, x))
    d1, d2 = Q(1, 10 ** 6), Q(2, 10 ** 6)
    for J in (201, 202, 207, 260, 261, 400, 401, 1000, 1001):
        N = 2 * J + 1
        seams = [("B", Q(20))] + [(f"b_tail[{k}]", v) for k, v in sorted(b_tails.items())]
        for lab, B0 in seams:
            if B0 * B0 > X0 * N * N:
                continue
            b_ang = N * mpmath.sin(mpmath.mpf(B0.numerator) / B0.denominator / N)      # B whose angular b equals B0
            x_gap = simplest_between(up(b_ang * b_ang) / (N * N), B0 * B0 / (N * N))    # B < B0 < angular b
            for sub, x in (("below", simplest_between((B0 * (1 - d2)) ** 2 / (N * N), (B0 * (1 - d1)) ** 2 / (N * N))),
                           ("angular gap", x_gap), ("exact", B0 * B0 / (N * N)),
                           ("above", simplest_between((B0 * (1 + d1)) ** 2 / (N * N), (B0 * (1 + d2)) ** 2 / (N * N)))):
                if x <= X0:
                    pts.append((f"J={J} {lab}={float(B0):g} {sub}", J, x))
        for sub, x in (("x=1/10 below", simplest_between(X0 - Q(2, 10 ** 9), X0 - Q(1, 10 ** 9))), ("x=1/10", X0),
                       ("x=1/10 above", simplest_between(X0 + Q(1, 10 ** 9), X0 + Q(2, 10 ** 9)))):
            pts.append((f"J={J} {sub}", J, x))
    return pts


# ---------------------------------------------------------------------------
# Ledger, kappa and cover checks
# ---------------------------------------------------------------------------
def kappa_checks(ledger: dict[str, Any]) -> dict[str, Any]:
    mpmath.mp.dps = 60
    kap = lambda q: mpmath.asin(mpmath.sqrt(mpmath.mpf(q.numerator) / q.denominator)) / mpmath.sqrt(mpmath.mpf(q.numerator) / q.denominator)  # noqa: E731
    k0, k20 = kap(X0), kap(X20)
    ub0, ub20 = Q(ledger["kappa0_ub"]), Q(ledger["kappa20_ub"])
    tol = mpmath.mpf(10) ** -40
    taylor_ok = True
    for n in range(40):
        c = Q(math.factorial(2 * n), 4 ** n * math.factorial(n) ** 2 * (2 * n + 1))
        taylor_ok &= c > 0
    sp_ok = True
    try:
        import sympy as sp
        t = sp.Symbol("t")
        ser = sp.series(sp.asin(t) / t, t, 0, 24).removeO()          # kappa(x) = asin(t)/t at t = sqrt(x)
        for n in range(12):
            sp_ok &= sp.Rational(math.factorial(2 * n), 4 ** n * math.factorial(n) ** 2 * (2 * n + 1)) == ser.coeff(t, 2 * n)
    except Exception:  # pragma: no cover
        sp_ok = False
    checks = {
        "taylor_coefficients_positive_hence_increasing": taylor_ok and sp_ok,
        "kappa0_ub_encloses": bool(mpmath.mpf(ub0.numerator) / ub0.denominator >= k0
                                   and mpmath.mpf(ub0.numerator) / ub0.denominator <= k0 * (1 + tol)),
        "kappa20_ub_encloses": bool(mpmath.mpf(ub20.numerator) / ub20.denominator >= k20
                                    and mpmath.mpf(ub20.numerator) / ub20.denominator <= k20 * (1 + tol)),
        "kappa0_lt_1p0175": ub0 < Q(10175, 10000),
        "kappa20_lt_1p0005": ub20 < Q(10005, 10000),
        "ledger_kappa_checks": all(ledger["checks"][k] for k in ("kappa0_enclosure_lt_1p0175", "kappa20_enclosure_lt_1p0005")),
    }
    return {"checks": checks, "kappa0_mpmath": mpmath.nstr(k0, 25), "kappa20_mpmath": mpmath.nstr(k20, 25), "ok": all(checks.values())}


def native_checks(ledger: dict[str, Any], b_tails: dict[str, Q]) -> dict[str, Any]:
    shift = {k: 2 * (-j) + a + b + 1 - 1 for k, (j, a, b) in NATIVE_TABLE.items()}   # native factor = 2J + 1 + shift
    expect_nonzero = {"P3": 3, "u45_hpsi": 3}
    checks = {
        "native_factor_equals_2J_plus_1_except_P3_u45": all(shift[k] == expect_nonzero.get(k, 0) for k in shift),
        "hpsi_native_on_T3_C1_le_21": Q(20) + 3 * Q(20, 403) < 21,        # 3 sqrt(X20) = 60/403 exactly
        "angular_T3_C1_below_every_b_tail": all(Q(20) * Q(ledger["kappa20_ub"]) < bt for bt in b_tails.values()),
        "ledger_checks_all_true": all(v is True for v in ledger["checks"].values()),
    }
    return {"checks": checks, "shifts": shift, "ok": all(checks.values())}


def cover_proof(cells_doc: dict[str, Any]) -> dict[str, Any]:
    rows = {}
    ok_all = True
    for wid, wd in cells_doc["witnesses"].items():
        cells = wd["cells"]
        why = []
        for J in range(C.L_CUT + 1):
            cs = sorted((c for c in cells if c["zone"] == "R_low" and c["J"] == J), key=lambda c: Q(c["x_lo"]))
            if not cs or Q(cs[0]["x_lo"]) != 0 or Q(cs[-1]["x_hi"]) != 1:
                why.append(f"J={J}: ends")
                continue
            if any(Q(cs[i]["x_hi"]) != Q(cs[i + 1]["x_lo"]) for i in range(len(cs) - 1)):
                why.append(f"J={J}: gap or overlap")
            if any(int(c["scale_pow"]) != 0 for c in cs):
                why.append(f"J={J}: scale")
        tails = {c["zone"]: c for c in cells if c["zone"] != "R_low"}
        if set(tails) != {"T3_C1", "T3_C2", "T3_C3", "T2"}:
            why.append("tail zones")
        else:
            c1, c2, c3, t2 = tails["T3_C1"], tails["T3_C2"], tails["T3_C3"], tails["T2"]
            N0 = 2 * (C.L_CUT + 1) + 1          # 403, the smallest 2J+1 in the tail
            # (a) x >= 1/10: B = (2J+1) sqrt(x) >= 403 sqrt(1/10) >= B_lo(T2)
            if not (Q(t2["x_lo"]) <= X0 and Q(t2["x_hi"]) == 1 and Q(t2["B_lo"]) ** 2 <= X0 * N0 * N0 and t2["B_hi"] is None):
                why.append("T2 range")
            # (b) x <= 1/10 and B <= 20: x = B^2/(2J+1)^2 <= 400/403^2 = x_hi(T3_C1)
            if not (Q(c1["x_lo"]) == 0 and Q(c1["x_hi"]) >= Q(400, N0 * N0) and Q(c1["B_lo"]) == 0 and Q(c1["B_hi"]) >= 20):
                why.append("T3_C1 range")
            # (c) closed B-chain 20 | b_tail for x <= 1/10
            if not (Q(c2["x_lo"]) == 0 and Q(c2["x_hi"]) >= X0 and Q(c2["B_lo"]) <= 20 and c2["B_hi"] is not None
                    and Q(c3["B_lo"]) <= Q(c2["B_hi"]) and Q(c3["x_lo"]) == 0 and Q(c3["x_hi"]) >= X0 and c3["B_hi"] is None):
                why.append("T3_C2/C3 chain")
            if [int(c1["scale_pow"]), int(c2["scale_pow"]), int(c3["scale_pow"]), int(t2["scale_pow"])] != [0, 3, 3, 3]:
                why.append("tail scaling")
        rows[wid] = {"r_low_cells": sum(c["zone"] == "R_low" for c in cells), "problems": why[:10], "ok": not why}
        ok_all &= not why
    return {"witnesses": rows, "ok": ok_all,
            "statement": "For every J <= 200 the R_low x-bins tile [0,1] exactly; for J >= 201 every (J, x) with x in (0,1] "
                         "lies in T2 (x >= 1/10) or, for x <= 1/10, in T3_C1 (B <= 20), T3_C2 (20 <= B <= b_tail) or T3_C3 "
                         "(B >= b_tail), with closed ranges checked in exact arithmetic."}


def replay_cells(cells_doc: dict[str, Any], engine: dict[str, Any]) -> dict[str, Any]:
    ctx.dps = 60
    out = {}
    ok_all = True
    for wid, wd in cells_doc["witnesses"].items():
        weights = {k: Q(v) for k, v in wd["weights"].items()}
        fails = [i for i, c in enumerate(wd["cells"]) if not CM.compose_cell(c, weights, int(wd["dim"]))["ok"]]
        ew = engine["witnesses"][wid]
        ok = (not fails and ew["all_spin_blocks_certified"] is True and int(ew["n_failed_cells"]) == 0
              and weights == {k: Q(v) for k, v in ew["weights_resolved"].items()})
        out[wid] = {"cells": len(wd["cells"]), "replay_failures": len(fails), "engine_certified": ew["all_spin_blocks_certified"], "ok": ok}
        ok_all &= ok
    return {"witnesses": out, "ok": ok_all}


def main() -> int:
    t0 = time.time()
    engine = V.load_strict_json(RESULTS / "w2r_engine.json")
    cells_doc = V.load_strict_json(RESULTS / "w2r_cells.json")
    ledger = engine["seam_ledger"]
    b_tails = {k: Q(str(mpmath.mpf(v))).limit_denominator(10 ** 6) for k, v in ledger["b_tail"].items()}
    assert b_tails == {"coupled_pure_g2": 130, "coupled_rn_wgc": 165}
    kap = kappa_checks(ledger)
    nat = native_checks(ledger, b_tails)
    cov = cover_proof(cells_doc)
    rep = replay_cells(cells_doc, engine)
    print(f"kappa {kap['ok']}  native {nat['ok']}  cover {cov['ok']}  replay {rep['ok']}  ({time.time() - t0:.1f}s)", flush=True)

    specs = tuple(sorted({wd["gg_spec"] for wd in cells_doc["witnesses"].values()}))
    rows = []
    ok_points = True
    for label, J, x in seam_points(b_tails):
        tp = time.time()
        vals = point_values(J, x, specs)
        row: dict[str, Any] = {"label": label, "J": J, "x": f"{x.numerator}/{x.denominator}",
                               "B": float(mpmath.mpf(2 * J + 1) * mpmath.sqrt(mpmath.mpf(x.numerator) / x.denominator)),
                               "b_angular": float((2 * J + 1) * mpmath.asin(mpmath.sqrt(mpmath.mpf(x.numerator) / x.denominator))),
                               "witnesses": {}}
        for wid, wd in cells_doc["witnesses"].items():
            r = witness_at_point(J, x, vals, wd)
            cs = containing_cells(wd["cells"], J, x)
            bad = [b for c in cs for b in cell_consistency(c, J, x, vals, wd["gg_spec"])]
            r["cells"] = sorted({c["zone"] + ("" if c["zone"] != "R_low" else f"[{c['k_b']}]") for c in cs})
            r["cell_bound_violations"] = bad
            r["ok"] = bool(r["ok"] and cs and not bad)
            ok_points &= r["ok"]
            row["witnesses"][wid] = r
        row["seconds"] = round(time.time() - tp, 2)
        rows.append(row)
        print(f"  {label}: {all(v['ok'] for v in row['witnesses'].values())} ({row['seconds']}s)", flush=True)
        if not all(v["ok"] for v in row["witnesses"].values()):
            print("FAIL", label, json.dumps(row["witnesses"])[:600], flush=True)
    print(f"seam points: {len(rows)}  all ok {ok_points}  ({time.time() - t0:.1f}s)", flush=True)
    checks = {
        "M2.kappa_enclosure": kap["ok"],
        "M2.native_coordinates_converted": nat["ok"],
        "M2.cell_cover_proof": cov["ok"],
        "M2.cell_sylvester_all_witnesses": rep["ok"],
        "M2.direct_seam_points_positive": ok_points and len(rows) > 0,
    }
    doc = {"checks": checks, "kappa": kap, "native": nat, "cover": cov, "replay": rep,
           "seam_points": rows, "n_seam_points": len(rows), "precision_bits": PREC_BITS,
           "runtime_seconds": round(time.time() - t0, 1)}
    (RESULTS / "m2_seams.json").write_text(V.dump_strict_json(doc), encoding="utf-8")
    for k, v in checks.items():
        print(f"{k}: {v}")
    return 0 if all(checks.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
