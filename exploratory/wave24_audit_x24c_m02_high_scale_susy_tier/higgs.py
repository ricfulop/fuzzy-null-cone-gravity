"""All-heavy (degenerate, X_t = 0) Higgs-mass matching spot-check for the M02 band.

Matching: Bagnaschi-Giudice-Slavich-Strumia 1407.4081 Eqs. (8), (9), (10), (11), (13), (36), whose
quartic lambda_B obeys M_h^2 = 2 lambda_B v^2 with v = 174 GeV; this module's lambda (V = lambda |H|^4,
v = 246 GeV) is lambda_B / 2.  For a degenerate spectrum with X_t = 0 all logarithms, Delta lambda_chi2
and the two-loop HSS term vanish; the surviving pieces are the tree term, Delta lambda_reg (Eq. 9), the
non-log heavy-Higgs term -(3/16)(3/5 g1^2 + g2^2)^2 sin^2 4 beta (Eq. 10) and Delta lambda_chi1 at
r1 = r2 = 1 (Eq. 11, loop functions of Eq. 71 evaluated by symmetric limits).
SM couplings at M_S: Buttazzo et al. NNLO values at M_t run with this audit's own 2/3-loop RGEs.
"""
from __future__ import annotations

import math

import common as C
import rge

K = 1 / (16 * math.pi ** 2)


def F5(x):
    return 3 * x * (1 - x ** 4 + 2 * x ** 2 * math.log(x ** 2)) / (1 - x ** 2) ** 3


def F7(x):
    return (-3 * (x ** 4 - 6 * x ** 2 + 1) / (2 * (x ** 2 - 1) ** 2)
            + 3 * x ** 4 * (x ** 2 - 3) / (x ** 2 - 1) ** 3 * math.log(x ** 2))


def f1(r):
    return 6 * (r * r + 3) * r * r / (7 * (r * r - 1) ** 2) + 6 * (r * r - 5) * r ** 4 * math.log(r * r) / (7 * (r * r - 1) ** 3)


def f2(r):
    return 2 * (r * r + 11) * r * r / (9 * (r * r - 1) ** 2) + 2 * (5 * r * r - 17) * r ** 4 * math.log(r * r) / (9 * (r * r - 1) ** 3)


def f3(r):
    return 2 * (r ** 4 + 9 * r * r + 2) / (3 * (r * r - 1) ** 2) + 2 * (r ** 4 - 7 * r * r - 6) * r * r * math.log(r * r) / (3 * (r * r - 1) ** 3)


def f4(r):
    return 2 * (5 * r ** 4 + 25 * r * r + 6) / (7 * (r * r - 1) ** 2) + 2 * (r ** 4 - 19 * r * r - 18) * r * r * math.log(r * r) / (7 * (r * r - 1) ** 3)


def _two(r1, r2, a, p1, p2):
    """Common structure of Eq. (71f-i): a(r1,r2)/((r1^2-1)(r2^2-1)) + log terms."""
    return (a / ((r1 * r1 - 1) * (r2 * r2 - 1))
            + p1(r1) * math.log(r1 * r1) / ((r1 * r1 - 1) ** 2 * (r1 - r2))
            - p1(r2) * math.log(r2 * r2) / ((r1 - r2) * (r2 * r2 - 1) ** 2))


def f5(r1, r2):
    return 0.75 * _two(r1, r2, 1 + (r1 + r2) ** 2 - r1 * r1 * r2 * r2, lambda r: r ** 3 * (r * r + 1), None)


def f6(r1, r2):
    return (6 / 7) * _two(r1, r2, r1 * r1 + r2 * r2 + r1 * r2 - r1 * r1 * r2 * r2, lambda r: r ** 5, None)


def f7(r1, r2):
    return 6 * _two(r1, r2, 1 + r1 * r2, lambda r: r ** 3, None)


def f8(r1, r2):
    return 1.5 * _two(r1, r2, r1 + r2, lambda r: r ** 4, None)


def at_one(fun, nargs, h=2e-3):
    """Limit at r = 1 by Richardson-extrapolated symmetric sampling (removable singularity)."""
    def ev(s):
        if nargs == 1:
            return 0.5 * (fun(1 + s) + fun(1 - s))
        return 0.5 * (fun(1 + s, 1 + 2 * s) + fun(1 - s, 1 - 2 * s))
    return (4 * ev(h / 2) - ev(h)) / 3


LOOP1 = None


def loop_values():
    global LOOP1
    if LOOP1 is None:
        LOOP1 = {"f1": at_one(f1, 1), "f2": at_one(f2, 1), "f3": at_one(f3, 1), "f4": at_one(f4, 1),
                 "f5": at_one(f5, 2), "f6": at_one(f6, 2), "f7": at_one(f7, 2), "f8": at_one(f8, 2),
                 "f": at_one(F5, 1), "g": at_one(F7, 1)}
    return LOOP1


def lam_match(g1sq, g2sq, tan_beta):
    """lambda (this module's normalisation) at M_S for a degenerate spectrum with X_t = 0."""
    b = math.atan(tan_beta)
    c2 = math.cos(2 * b) ** 2
    s4 = math.sin(4 * b) ** 2
    tree = 0.25 * (g2sq + 0.6 * g1sq) * c2
    reg = K * (-(9 / 100) * g1sq ** 2 - (3 / 10) * g1sq * g2sq - (3 / 4 - c2 / 6) * g2sq ** 2)
    phi = K * (-(3 / 16) * (0.6 * g1sq + g2sq) ** 2 * s4)
    L = loop_values()
    sb, cb = math.sin(b), math.cos(b)
    g2u, g2d = math.sqrt(g2sq) * sb, math.sqrt(g2sq) * cb
    g1u, g1d = math.sqrt(0.6 * g1sq) * sb, math.sqrt(0.6 * g1sq) * cb
    lamB = tree                       # tree value used inside the one-loop chi term (Eq. 8 HSS prescription)
    chi = K * (-(7 / 12) * L["f1"] * (g1d ** 4 + g1u ** 4) - (9 / 4) * L["f2"] * (g2d ** 4 + g2u ** 4)
               - 1.5 * L["f3"] * g1d ** 2 * g1u ** 2 - 3.5 * L["f4"] * g2d ** 2 * g2u ** 2
               - (8 / 3) * L["f5"] * g1d * g1u * g2d * g2u
               - (7 / 6) * L["f6"] * (g1d ** 2 * g2d ** 2 + g1u ** 2 * g2u ** 2)
               - (1 / 6) * L["f7"] * (g1d ** 2 * g2u ** 2 + g1u ** 2 * g2d ** 2)
               - (4 / 3) * L["f8"] * (g1d * g2u + g1u * g2d) * (g1d * g2d + g1u * g2u)
               + (2 / 3) * L["f"] * g1d * g1u * (lamB - 2 * (g1d ** 2 + g1u ** 2))
               + 2 * L["f"] * g2d * g2u * (lamB - 2 * (g2d ** 2 + g2u ** 2))
               + (1 / 3) * L["g"] * lamB * (g1d ** 2 + g1u ** 2) + L["g"] * lamB * (g2d ** 2 + g2u ** 2))
    return 0.5 * (tree + reg + phi + chi)


def sm_couplings(ms, loops=3, mt=C.MT, alpha_s=C.ALPHA_S):
    return rge.sm_at(ms, "B", loops, mt=mt, alpha_s=alpha_s)


def gap(lnms, tan_beta, loops, mt, alpha_s):
    y = sm_couplings(math.exp(lnms), loops, mt, alpha_s)
    return y[4] - lam_match(y[0], y[1], tan_beta)


def ms_at_tb(tan_beta=1.0, loops=3, mt=C.MT, alpha_s=C.ALPHA_S):
    lo, hi = math.log(1e8), math.log(1e14)
    glo = gap(lo, tan_beta, loops, mt, alpha_s)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        gm = gap(mid, tan_beta, loops, mt, alpha_s)
        if (gm > 0) == (glo > 0):
            lo, glo = mid, gm
        else:
            hi = mid
    return math.exp(0.5 * (lo + hi))


def tb_at_ms(ms, loops=3, mt=C.MT, alpha_s=C.ALPHA_S):
    """Smallest tan beta >= 1 with lambda_SM(M_S) = lambda_match; None if lambda_SM is below the minimum."""
    y = sm_couplings(ms, loops, mt, alpha_s)
    f = lambda tb: y[4] - lam_match(y[0], y[1], tb)
    if f(1.0) < 0:
        return None
    lo, hi = 1.0, 60.0
    if f(hi) > 0:
        return math.inf
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def probe():
    out = {"loop_functions_at_1": loop_values(), "rows": []}
    for loops in (2, 3):
        for dmt, das in ((0, 0), (-1, 0), (1, 0), (0, -1), (0, 1)):
            mt = C.MT + dmt * C.MT_SIGMA
            a_s = C.ALPHA_S + das * C.ALPHA_S_SIGMA
            row = {"loops": loops, "top_shift_sigma": dmt, "alpha_s_shift_sigma": das,
                   "MS_max_at_tb1_GeV": ms_at_tb(1.0, loops, mt, a_s),
                   "tan_beta_at": {f"{ms:.0e}": tb_at_ms(ms, loops, mt, a_s)
                                   for ms in (1e10, 3e10, 1e11, 1e12)}}
            out["rows"].append(row)
    c = [r for r in out["rows"] if r["loops"] == 3 and r["top_shift_sigma"] == 0 and r["alpha_s_shift_sigma"] == 0][0]
    up = [r for r in out["rows"] if r["loops"] == 3 and r["top_shift_sigma"] == 1 and r["alpha_s_shift_sigma"] == 0][0]
    dn = [r for r in out["rows"] if r["loops"] == 3 and r["top_shift_sigma"] == -1 and r["alpha_s_shift_sigma"] == 0][0]
    out["dlog10MS_dmt_per_GeV"] = (math.log10(up["MS_max_at_tb1_GeV"]) - math.log10(dn["MS_max_at_tb1_GeV"])) / (2 * C.MT_SIGMA)
    out["central_3loop"] = c
    # inf is not JSON; map to a string marker
    for r in out["rows"]:
        r["tan_beta_at"] = {k: (("above_60" if v == math.inf else v)) for k, v in r["tan_beta_at"].items()}
    return out


if __name__ == "__main__":
    import json
    print(json.dumps(C.rnd(probe(), 5), indent=1))
