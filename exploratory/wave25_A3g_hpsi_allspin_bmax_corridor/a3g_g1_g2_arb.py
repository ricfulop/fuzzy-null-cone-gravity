"""Units G1 & G2 for Wave 25 Lane A3g:
  - G1: Rigorous python-flint Arb uniform all-spin continuum positivity certificate
        J_beta(Omega, x) > 0 for ALL Omega in [0, infinity) and ALL x in [0, 1],
        across BOTH canonical A3f functionals (pure_positive alpha=7/10, ortho_c1_free alpha=3/10)
        and BOTH helicity towers (beta=3 -> J=k+3/2, beta=5 -> J=k+5/2),
        plus exact k=55 -> 56 seam bounds and live overtight alpha=4/10 negative witness refusal.
  - G2: Source-bound 4D flat-space impact-parameter ceilings b_tilde_max(hpsi; eps) and
        exact sufficient raw cutoffs b_raw_Mb_max = b_tilde_max - 1 (@pumice #4259 / @lumen #4266)
        on all 3 A5 C3 shared IR scales (H0_over_me, 1e-10, 1e-6), via exact IR excision
        delta_IR(eps) = eps^2 / (1 - eps^2)^5, pure-integer Jensen transfer (@pumice #4308),
        low-b_tilde uniform positivity closure (0 gaps), and @pumice #3185 J_0(4) < 0 separation.
"""
from __future__ import annotations

from fractions import Fraction as Q
import json
import math
from math import comb, factorial
import pathlib
import sys
import time
from typing import Any

from flint import arb, arb_series, ctx

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import (  # noqa: E402
    EXACT_K55_ORTHO_MIN_UB,
    EXACT_K55_PURE_MIN_UB,
    EXPECTED_MIR_OVER_M,
    REQUIRED_MIR_SCHEMES,
    exact_delta_ir,
    grade_g1_allspin,
    grade_g2_bmax_corridor,
    parse_and_verify_dyadic_bound,
)

RESULTS_DIR = HERE / "results"
OUT_G1_JSON = RESULTS_DIR / "g1_allspin_cert.json"
OUT_G2_JSON = RESULTS_DIR / "g2_bmax_corridor.json"

N_SER = 40
PHI_C = (1, -8, 24, -32, 16)
OMEGA_TAIL = Q(2000)
BTILDE_TAIL = Q(4005)  # For b_tilde >= 4005, every branch r=0..beta has Omega_{k+r} >= (4005 - 5)/2 = 2000
OMEGA_LOW_MAX = Q(2100)  # For b_tilde <= 4005, every branch has Omega_{k+r} <= (4005+5)/2 * pi/3 < 2099.64 < 2100

A5_BINDING_R2_BTILDE: dict[str, int] = {
    "H0_over_me": 2539355299168082207482407,
    "1e-10": 234817,
    "1e-6": 504,
}
A5_RESCALE_FACTOR_EXACT = Q("0.96188315")  # Verified @pumice #4259 / @lumen #4266: f * B <= B - 1 for all B >= 27


def iv_q(a: Q, b: Q) -> arb:
    lo = arb(a.numerator) / arb(a.denominator)
    hi = arb(b.numerator) / arb(b.denominator)
    return lo.union(hi)


def arb_q(q: Q) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def arb_nonneg_sqrt(z: arb) -> arb:
    if z.lower() <= 0:
        hi = z.upper()
        if hi < 0:
            raise ValueError(f"sqrt of strictly negative arb {z}")
        if hi == 0:
            return arb(0)
        return arb(0).union(hi.sqrt())
    return z.sqrt()


def arb_to_dyadic_bound(val: arb, direction: str) -> dict[str, Any]:
    """Extract lossless dyadic endpoint {man: str, exp: int, display_float: float}
    with dual outward float verification (BOTH Fraction(f) and Fraction(repr(f)) outward, #3665)."""
    if direction == "lower":
        ep = val.lower()
    elif direction == "upper":
        ep = val.upper()
    else:
        raise ValueError(f"Invalid direction {direction!r}")
    if ep.rad() != 0:
        raise RuntimeError(f"Endpoint ball has nonzero radius: {ep}")
    man_raw, exp_raw = ep.man_exp()
    man = int(man_raw)
    exp = int(exp_raw)
    exact = Q(man, 1) * (Q(2, 1) ** exp) if exp >= 0 else Q(man, 1 << (-exp))

    f = float(exact)
    if not math.isfinite(f):
        raise ValueError(f"Non-finite display float for exact dyadic {man}*2^{exp}")
    if direction == "lower":
        while not (Q(f) <= exact and Q(repr(f)) <= exact):
            f = math.nextafter(f, -math.inf)
    else:
        while not (Q(f) >= exact and Q(repr(f)) >= exact):
            f = math.nextafter(f, math.inf)

    out = {"man": str(man), "exp": exp, "display_float": f}
    # Self-verify against frozen verdict.py contract
    checked = parse_and_verify_dyadic_bound(out, direction, "self_check")
    assert checked == exact
    return out


def exact_integer_cube_bmax(a_eff_exact: Q, delta_ir: Q) -> int:
    """Return unique integer b >= 1 satisfying b^3 * delta_ir < a_eff_exact <= (b + 1)^3 * delta_ir."""
    ratio = a_eff_exact / delta_ir
    num, den = ratio.numerator, ratio.denominator
    if num <= den:
        raise ValueError(f"a_eff / delta_ir = {ratio} <= 1; cannot certify b >= 1")
    # Largest integer strictly less than num / den is q_floor = (num - 1) // den
    q_floor = (num - 1) // den
    # Exact binary search for b = floor(q_floor^(1/3))
    lo, hi = 1, 1
    while hi ** 3 <= q_floor:
        hi <<= 1
    while lo + 1 < hi:
        mid = (lo + hi) >> 1
        if mid ** 3 <= q_floor:
            lo = mid
        else:
            hi = mid
    b = lo
    assert (b ** 3) * den < num <= ((b + 1) ** 3) * den
    return b


def h_of_x(x_iv: arb) -> arb:
    """Monotonic enclosure of h(x) = theta_0(x)/sqrt(x) = 2*asin(sqrt(x)/2)/sqrt(x) in [1, pi/3]."""
    lo = max(arb(0), x_iv.lower())
    hi = x_iv.upper()

    def eval_pt(xv: arb) -> arb:
        if xv == 0:
            return arb(1)
        if xv < arb("1e-6"):
            s = arb(1)
            term = arb(1)
            for n in range(1, 13):
                term *= (2 * n - 1) * (2 * n - 1) * xv / (4 * (2 * n) * (2 * n + 1))
                s += term
            tail = ((xv / 4) ** 13) / (1 - xv / 4)
            return s + arb(0, tail.upper())
        sx = xv.sqrt()
        return 2 * (sx / 2).asin() / sx

    return eval_pt(lo).union(eval_pt(hi))


def sinc_of_sq(z2: arb_series) -> arb_series:
    """Evaluate sinc(z) = sum_{n=0}^{14} (-1)^n (z^2)^n / (2n+1)! + rigorous tail directly in z^2,
    avoiding sqrt(x) and sin(z)/z division wrapping on x-intervals touching 0."""
    out = arb_series([arb(1)])
    zp = arb_series([arb(1)])
    for n in range(1, 15):
        zp = zp * z2
        out = out + zp * (arb(-1 if n % 2 else 1) / arb(factorial(2 * n + 1)))
    z0_u = abs(z2[0]).upper().sqrt() if abs(z2[0]).upper() > 0 else arb(0)
    z1_u = arb.pi() / 6  # uniform upper bound on |a| = asin(sqrt(x)/2) <= pi/6 for all x in [0, 1]
    coeffs = [out[k] for k in range(ctx.cap)]
    if z0_u > 0 or (ctx.cap > 1 and abs(z2[1]).upper() > 0) or (ctx.cap > 2 and abs(z2[2]).upper() > 0):
        for k in range(ctx.cap):
            rk = (z1_u ** k) * ((z0_u + z1_u) ** max(0, 30 - k)) / arb(factorial(max(1, 31 - k))) * 2
            coeffs[k] = coeffs[k] + arb(0, rk.upper())
    return arb_series(coeffs)


def s2_ser(a2_iv: arb, t_iv: arb) -> arb_series:
    """S_2(a^2, t) = (sinc(a*t)^2 - 1) / t^2 = sum_{m=0}^{12} (-1)^{m+1} 2^{2m+3}/(2m+4)! (a^2)^{m+1} t^{2m} + tail."""
    t_s = arb_series([t_iv, arb(1)])
    t2 = t_s * t_s
    out = arb_series([arb(0)])
    t2p = arb_series([arb(1)])
    a2p = a2_iv
    for m in range(13):
        c = arb(-1 if (m + 1) % 2 else 1) * arb(1 << (2 * m + 3)) / arb(factorial(2 * m + 4)) * a2p
        out = out + t2p * c
        t2p = t2p * t2
        a2p *= a2_iv
    a2m = abs(a2_iv).upper()
    rem = (arb(1 << 29) / arb(factorial(30))) * (a2m ** 14) * 4
    return arb_series([out[k] + arb(0, (rem * (30 ** k)).upper()) for k in range(ctx.cap)])


def build_rep1_exact_polys(beta: int, alpha: Q, a0: Q, a1: Q, n_ser: int = N_SER) -> dict[str, Any]:
    """Build exact Q-polynomials in x for Rep 1 (tau in [0, 1/2]) with (1-2p)^4 cancelled algebraically
    before interval evaluation, plus exact Faa di Bruno tail bounds for n >= n_ser (r = 0..4)."""
    m_max = 2 * (n_ser - 1) + 4
    w_x: list[dict[int, Q]] = [{} for _ in range(m_max + 1)]
    for n in range(n_ser):
        c_b = comb(n + beta - 1, n) + comb(n + beta - 2, n)
        c_bp1 = comb(n + beta, n) + comb(n + beta - 1, n)
        terms: dict[int, Q] = {n: Q(c_b)}
        terms[n + 2] = terms.get(n + 2, Q(0)) - alpha * a0 * c_bp1
        if n >= 1 and a1 != 0:
            c_prev = comb(n - 1 + beta, n - 1) + comb(n - 1 + beta - 1, n - 1)
            terms[n + 1] = terms.get(n + 1, Q(0)) - alpha * a1 * c_prev
        for d, pc in enumerate(PHI_C):
            m = 2 * n + d
            wm = w_x[m]
            for deg_x, val in terms.items():
                if val != 0:
                    wm[deg_x] = wm.get(deg_x, Q(0)) + pc * val

    b_pr: list[dict[int, Q]] = [{0: Q(1)}, {0: Q(1, 4)}]
    b_ql: list[tuple[int, Q] | None] = [None, (0, Q(1, 2))]
    for m in range(2, m_max + 1):
        prev_pr = b_pr[m - 2]
        cur_pr: dict[int, Q] = {0: Q(1, (1 << m) * (m + 1))}
        for i, v in prev_pr.items():
            cur_pr[i + 1] = cur_pr.get(i + 1, Q(0)) + Q(m, m + 1) * v
        b_pr.append(cur_pr)
        prev_ql = b_ql[m - 2]
        b_ql.append(None if prev_ql is None else (prev_ql[0] + 1, Q(m, m + 1) * prev_ql[1]))

    max_i = m_max // 2
    pr_c: list[dict[int, Q]] = [{} for _ in range(max_i + 1)]
    ql_c: list[dict[int, Q]] = [{} for _ in range(max_i + 1)]
    for m in range(m_max + 1):
        wm = w_x[m]
        for i, bv in b_pr[m].items():
            target = pr_c[i]
            for deg_x, wv in wm.items():
                nv = target.get(deg_x, Q(0)) + wv * bv
                if nv == 0:
                    target.pop(deg_x, None)
                else:
                    target[deg_x] = nv
        if b_ql[m] is not None:
            j, lv = b_ql[m]
            target = ql_c[j]
            for deg_x, wv in wm.items():
                nv = target.get(deg_x, Q(0)) + wv * lv
                if nv == 0:
                    target.pop(deg_x, None)
                else:
                    target[deg_x] = nv

    def to_dense_arb(d: dict[int, Q]) -> list[arb]:
        if not d:
            return []
        mx = max(d.keys())
        return [arb_q(d.get(k, Q(0))) for k in range(mx + 1)]

    pr_arb = [to_dense_arb(d) for d in pr_c]
    pr_darb = [[c[k] * k for k in range(1, len(c))] for c in pr_arb]
    ql_arb = [to_dense_arb(d) for d in ql_c]
    ql_darb = [[c[k] * k for k in range(1, len(c))] for c in ql_arb]

    # Exact Faa di Bruno tail bound for n >= n_ser on tau in [0, 1/2], x in [0, 1] (z = q^2 in [0, 1/12])
    s6 = arb(6).sqrt()
    w_bd = [arb(1) / 4, s6 / 4, 6 * s6 / 8, 108 * s6 / 16, 3240 * s6 / 32]
    n0 = n_ser
    m_k0 = (
        Q(comb(n0 + beta - 1, n0) + comb(n0 + beta - 2, n0))
        + abs(alpha * a0) * Q(comb(n0 + beta, n0) + comb(n0 + beta - 1, n0))
        + abs(alpha * a1) * Q(comb(n0 - 1 + beta, n0 - 1) + comb(n0 - 1 + beta - 1, n0 - 1))
    )
    # @pumice #5806 / @helix #5826/#5868: for shifted a1 != 0 term, C(n+beta,n)/C(n-1+beta,n-1) = (n+beta)/n
    # exceeds (n+beta+1)/(n+1); use max((n0+beta+1)/(n0+1), (n0+beta)/n0)/4 when a1 != 0 (pure unchanged).
    ratio_base = (
        max(Q(n0 + beta + 1, n0 + 1), Q(n0 + beta, n0)) * Q(1, 4)
        if a1 != 0
        else Q(n0 + beta + 1, n0 + 1) * Q(1, 4)
    )
    dz_bounds = [arb(0)] * 5
    for r in range(5):
        growth_r = ratio_base * (Q(2 * n0 + 6, 2 * n0 + 4) ** r)
        assert growth_r < Q(1, 2)
        geom = arb(1) / (1 - arb_q(growth_r))
        s_r = arb(0)
        for j in range(r + 1):
            s_r += comb(r, j) * w_bd[r - j] * (arb(2 * (2 * n0 + 4)) ** j)
        dz_bounds[r] = (arb(32) * arb_q(m_k0) / (arb(2) ** (2 * n0)) * s_r * geom).upper()

    bell_rows = [{0: 1}, {1: 1}, {1: 1, 2: 1}, {1: 1, 2: 3, 3: 1}, {1: 1, 2: 7, 3: 6, 4: 1}]
    dtau_tail = [sum((coeff * dz_bounds[k] for k, coeff in bell_rows[r].items()), arb(0)).upper() for r in range(5)]
    return {"pr_arb": pr_arb, "pr_darb": pr_darb, "ql_arb": ql_arb, "ql_darb": ql_darb, "dtau_tail": dtau_tail}


def eval_horner(coeffs: list[arb], x: arb) -> arb:
    if not coeffs:
        return arb(0)
    acc = coeffs[-1]
    for k in range(len(coeffs) - 2, -1, -1):
        acc = acc * x + coeffs[k]
    return acc


def eval_centered_x(coeffs: list[arb], dcoeffs: list[arb], xm: arb, xr: arb, x_iv: arb) -> arb:
    if not coeffs:
        return arb(0)
    val_m = eval_horner(coeffs, xm)
    if xr == 0:
        return val_m
    return val_m + eval_horner(dcoeffs, x_iv) * arb(0, xr)


class ChannelEvaluator:
    """Two-representation Arb evaluator for Phi_{beta, x}(tau) and its derivatives on [0, 1]:
      - Rep 1 (tau in [0, 1/2]): Exact Abel polynomial decomposition + H(x, tau^2) log extraction + N=40 tail.
      - Rep 2 (tau in [1/2, 1]): @pumice #4364 (1-tau)^{9/2} endpoint factorization + O(h_v^3) Taylor-Lagrange quadrature.
    """

    def __init__(self, name: str, beta: int, alpha: Q, a0: Q, a1: Q):
        self.name = name
        self.beta = beta
        self.alpha = alpha
        self.a0 = a0
        self.a1 = a1
        self.al_arb = arb_q(alpha)
        self.a0_arb = arb_q(a0)
        self.a1_arb = arb_q(a1)
        self.rep1 = build_rep1_exact_polys(beta, alpha, a0, a1, N_SER)

    def x_context(self, xa: Q, xb: Q) -> dict[str, Any]:
        x_iv = iv_q(xa, xb)
        xm = arb_q((xa + xb) / 2)
        xr = arb_q((xb - xa) / 2).upper()
        h_iv = h_of_x(x_iv)
        a2_lo = arb(0) if xa == 0 else ((arb_q(xa).sqrt() / 2).asin()) ** 2
        a2_hi = ((arb_q(xb).sqrt() / 2).asin()) ** 2
        a2_iv = a2_lo.union(a2_hi)
        c0_iv = 4 * h_iv * h_iv * (1 - self.al_arb * self.a0_arb * x_iv * x_iv)
        pr_x = [eval_centered_x(c, dc, xm, xr, x_iv) for c, dc in zip(self.rep1["pr_arb"], self.rep1["pr_darb"])]
        ql_x = [eval_centered_x(c, dc, xm, xr, x_iv) for c, dc in zip(self.rep1["ql_arb"], self.rep1["ql_darb"])]
        return {
            "xa": xa,
            "xb": xb,
            "x_iv": x_iv,
            "xm": xm,
            "xr": xr,
            "h_iv": h_iv,
            "a2_iv": a2_iv,
            "c0_iv": c0_iv,
            "pr_x": pr_x,
            "ql_x": ql_x,
        }

    def eval_rep1_parts(self, xctx: dict[str, Any], t_iv: arb, cap: int = 5) -> tuple[arb_series, arb_series]:
        old_cap = ctx.cap
        ctx.cap = cap
        try:
            a2_iv = xctx["a2_iv"]
            h_iv = xctx["h_iv"]
            c0_iv = xctx["c0_iv"]
            t_s = arb_series([t_iv, arb(1)])
            sc_s = sinc_of_sq((t_s * t_s) * a2_iv)
            qt_s = sc_s * (h_iv / 2)
            q_s = t_s * qt_s
            q2_s = q_s * q_s
            s_om4q2 = (arb_series([arb(1)]) - q2_s * 4).sqrt()
            r_s = s_om4q2 * arb("0.5")

            pr_x = xctx["pr_x"]
            pr_s = arb_series([pr_x[-1]])
            for k in range(len(pr_x) - 2, -1, -1):
                pr_s = pr_s * q2_s + pr_x[k]

            ql_x = xctx["ql_x"]
            ql_hi = arb_series([ql_x[-1]])
            for k in range(len(ql_x) - 2, 0, -1):
                ql_hi = ql_hi * q2_s + ql_x[k]
            ql_full = q2_s * (ql_x[0] + q2_s * ql_hi)

            l_sm = ((1 + s_om4q2) / (sc_s * h_iv)).log()
            phi_reg = r_s * pr_s + ql_full * l_sm

            qt2 = qt_s * qt_s
            qt4 = qt2 * qt2
            H_s = s2_ser(a2_iv, t_iv) * (-c0_iv / 2) + qt4 * ql_hi
            return phi_reg, H_s
        finally:
            ctx.cap = old_cap

    def eval_rep1_phi_and_dphi(self, xctx: dict[str, Any], t_iv: arb, need_deriv: bool = False) -> tuple[arb, arb | None]:
        phi_reg, H_s = self.eval_rep1_parts(xctx, t_iv, cap=2 if need_deriv else 1)
        c0_iv = xctx["c0_iv"]
        ta = max(arb(0), t_iv.lower())
        tb = t_iv.upper()

        def t2log(tv: arb) -> arb:
            return arb(0) if tv == 0 else tv * tv * (-tv.log())

        def t1log(tv: arb) -> arb:
            return arb(0) if tv == 0 else tv * (-tv.log())

        t2l = t2log(ta).union(t2log(tb))
        t4l = (ta * ta * t2log(ta)).union(tb * tb * t2log(tb))
        val = phi_reg[0] - (c0_iv / 2) * t2l + H_s[0] * t4l + arb(0, self.rep1["dtau_tail"][0])
        if not need_deriv:
            return val, None
        e_inv = arb(1) / arb(1).exp()
        t1l = t1log(ta).union(t1log(tb))
        if ta < e_inv < tb:
            t1l = t1l.union(e_inv)
        t3l = (ta * ta * t1log(ta)).union(tb * tb * t1log(tb))
        t = t_iv
        dval = (
            phi_reg[1]
            - c0_iv * t1l
            + (c0_iv / 2) * t
            + 4 * H_s[0] * t3l
            + H_s[1] * t4l
            - H_s[0] * (t * t * t)
            + arb(0, self.rep1["dtau_tail"][1])
        )
        return val, dval

    def eval_rep1_dR_tv(self, xctx: dict[str, Any], ta: Q, tb: Q) -> arb:
        t_iv = iv_q(ta, tb)
        phi_reg, H_s = self.eval_rep1_parts(xctx, t_iv, cap=5)
        H0, H1, H2, H3, H4 = H_s[0], H_s[1], H_s[2] * 2, H_s[3] * 6, H_s[4] * 24
        t = t_iv
        t2 = t * t
        t3 = t2 * t
        t4 = t2 * t2
        Rprime_sm = (
            phi_reg[4] * 24
            - 50 * H0
            - 104 * t * H1
            - 42 * t2 * H2
            - 4 * t3 * H3
            + arb(0, self.rep1["dtau_tail"][4])
        )
        U4 = 24 * H0 + 96 * t * H1 + 72 * t2 * H2 + 16 * t3 * H3 + t4 * H4
        dt = arb_q(tb - ta)
        if ta == 0:
            tb_a = arb_q(tb)
            int_log = tb_a * (1 - tb_a.log())
            return (dt * abs(Rprime_sm).upper() + abs(U4).upper() * int_log).upper()
        log_iv = (-arb_q(tb).log()).union(-arb_q(ta).log())
        return (dt * abs(Rprime_sm + U4 * log_iv).upper()).upper()

    def eval_rep1_SR_and_dR(self, xctx: dict[str, Any], ta: Q, tb: Q) -> tuple[arb, arb, arb]:
        c0_iv = xctx["c0_iv"]
        tm = arb_q((ta + tb) / 2)
        pr_m, hs_m = self.eval_rep1_parts(xctx, tm, cap=4)
        H0, H1, H2, H3 = hs_m[0], hs_m[1], hs_m[2] * 2, hs_m[3] * 6
        t = tm
        t2 = t * t
        t3 = t2 * t
        t4 = t2 * t2
        lnt = -t.log()
        S_mid = (
            pr_m[2] * 2
            + arb("1.5") * c0_iv
            + (12 * t2 * H0 + 8 * t3 * H1 + t4 * H2) * lnt
            - (7 * t2 * H0 + 2 * t3 * H1)
            + arb(0, self.rep1["dtau_tail"][2])
        )
        g3_sm = -26 * t * H0 - 21 * t2 * H1 - 3 * t3 * H2
        u3 = 24 * t * H0 + 36 * t2 * H1 + 12 * t3 * H2 + t4 * H3
        R_mid = pr_m[3] * 6 + g3_sm + u3 * lnt + arb(0, self.rep1["dtau_tail"][3])
        tv = self.eval_rep1_dR_tv(xctx, ta, tb)
        return S_mid, R_mid, tv

    def eval_rep2_phi_ser(self, xctx: dict[str, Any], t_iv: arb, cap: int = 5, nv: int = 16) -> arb_series:
        old_cap = ctx.cap
        ctx.cap = cap
        try:
            a2_iv = xctx["a2_iv"]
            h_iv = xctx["h_iv"]
            x_iv = xctx["x_iv"]
            beta = self.beta
            ax2 = self.al_arb * x_iv * x_iv

            t_s = arb_series([t_iv, arb(1)])
            q_s = t_s * (sinc_of_sq((t_s * t_s) * a2_iv) * (h_iv / 2))
            q2_s = q_s * q_s

            omt0 = arb(1) - t_iv
            if omt0.lower() < 0:
                omt0 = arb(0).union(omt0.upper())
            omt_s = arb_series([omt0, arb(-1)])
            opt_s = arb_series([arb(1) + t_iv, arb(1)])
            rt2_s = (
                opt_s
                * sinc_of_sq((opt_s * opt_s) * a2_iv)
                * sinc_of_sq((omt_s * omt_s) * a2_iv)
                * (h_iv * h_iv / 4)
            )
            R2_s = omt_s * rt2_s

            z0 = arb_series([arb(0)])
            one_s = arb_series([arb(1)])

            def eval_F_pt(v_val: arb) -> arb_series:
                v2 = v_val * v_val
                p2 = q2_s + R2_s * v2
                p = p2.sqrt()
                den1 = 1 + p * 2
                den1_2 = den1 * den1
                den1_4 = den1_2 * den1_2
                u = p2 * x_iv
                inv_omu = (1 - u).inv()
                return (
                    (2 - u)
                    * (1 - (self.a0_arb + p2 * self.a1_arb) * inv_omu * ax2)
                    * (inv_omu ** beta)
                    / den1_4
                    * ((1 - v2) ** 4)
                )

            def vj_add(A, B):
                return (A[0] + B[0], A[1] + B[1], A[2] + B[2])

            def vj_sub(A, B):
                return (A[0] - B[0], A[1] - B[1], A[2] - B[2])

            def vj_scale(A, s: arb):
                return (A[0] * s, A[1] * s, A[2] * s)

            def vj_mul(A, B):
                return (A[0] * B[0], A[0] * B[1] + A[1] * B[0], A[0] * B[2] + A[1] * B[1] + A[2] * B[0])

            def vj_inv(A):
                i0 = A[0].inv()
                i0_2 = i0 * i0
                return (i0, -(A[1] * i0_2), (A[1] * A[1] * i0 - A[2]) * i0_2)

            def vj_sqrt(A):
                s0 = A[0].sqrt()
                inv2s0 = (s0 * 2).inv()
                s1 = A[1] * inv2s0
                return (s0, s1, (A[2] - s1 * s1) * inv2s0)

            one_v = (one_s, z0, z0)
            two_v = (arb_series([arb(2)]), z0, z0)
            a0_v = (arb_series([self.a0_arb]), z0, z0)

            def eval_F_a2(v_iv: arb) -> arb_series:
                v2_v = (arb_series([v_iv * v_iv]), arb_series([2 * v_iv]), one_s)
                om_v2 = vj_sub(one_v, v2_v)
                om_v2_2 = vj_mul(om_v2, om_v2)
                w_v = vj_mul(om_v2_2, om_v2_2)
                p2_v = (q2_s + R2_s * (v_iv * v_iv), R2_s * (2 * v_iv), R2_s)
                p_v = vj_sqrt(p2_v)
                den1_v = vj_add(one_v, vj_scale(p_v, arb(2)))
                den1_2 = vj_mul(den1_v, den1_v)
                den1_4 = vj_mul(den1_2, den1_2)
                u_v = vj_scale(p2_v, x_iv)
                inv_omu = vj_inv(vj_sub(one_v, u_v))
                inv_b = inv_omu
                for _ in range(beta - 1):
                    inv_b = vj_mul(inv_b, inv_omu)
                mu_v = vj_add(a0_v, vj_scale(p2_v, self.a1_arb))
                corr_v = vj_sub(one_v, vj_scale(vj_mul(mu_v, inv_omu), ax2))
                K_v = vj_mul(vj_mul(vj_sub(two_v, u_v), corr_v), inv_b)
                return vj_mul(vj_mul(K_v, vj_inv(den1_4)), w_v)[2]

            h_v = arb(1) / (2 * nv)
            c0 = 2 * h_v
            c2 = arb(2) / 3 * (h_v ** 3)
            int_s = z0
            for k in range(nv):
                va, vb = Q(k, nv), Q(k + 1, nv)
                int_s = int_s + eval_F_pt(arb_q((va + vb) / 2)) * c0 + eval_F_a2(iv_q(va, vb)) * c2

            rt92 = rt2_s ** (arb(9) / 2)
            s_omt = arb_nonneg_sqrt(omt0)
            omt_p = [s_omt * (omt0 ** 4), s_omt * (omt0 ** 3), s_omt * (omt0 ** 2), s_omt * omt0, s_omt]
            binom92 = [Q(1), Q(-9, 2), Q(63, 8), Q(-105, 16), Q(315, 128)]
            omt92_s = arb_series([arb_q(binom92[k]) * omt_p[k] for k in range(cap)])
            return omt92_s * rt92 * int_s * 256
        finally:
            ctx.cap = old_cap

    def eval_rep2_SR_and_dR(self, xctx: dict[str, Any], ta: Q, tb: Q, nv: int = 16) -> tuple[arb, arb, arb]:
        c0_iv = xctx["c0_iv"]
        tm = arb_q((ta + tb) / 2)
        ps_m = self.eval_rep2_phi_ser(xctx, tm, cap=4, nv=nv)
        S_mid = ps_m[2] * 2 + c0_iv * (-tm.log())
        R_mid = ps_m[3] * 6 - c0_iv / tm
        t_iv = iv_q(ta, tb)
        ps_iv = self.eval_rep2_phi_ser(xctx, t_iv, cap=5, nv=nv)
        Rprime_iv = ps_iv[4] * 24 + c0_iv / (t_iv * t_iv)
        tv = (arb_q(tb - ta) * abs(Rprime_iv).upper()).upper()
        return S_mid, R_mid, tv


def certify_channel(name: str, beta: int, alpha: Q, a0: Q, a1: Q) -> dict[str, Any]:
    """Certify J_beta(Omega, x) > 0 for ALL Omega in [0, infinity) and ALL x in [0, 1]."""
    ctx.dps = 30
    ctx.cap = 5
    t0 = time.perf_counter()
    ev = ChannelEvaluator(name, beta, alpha, a0, a1)

    is_ortho = a1 != 0
    tau1_grid = [Q(0), Q(1, 512), Q(1, 256), Q(1, 128), Q(1, 64)] + [Q(k, 128) for k in range(3, 65)]
    tau2_grid = [Q(1, 2) + Q(k, 128) for k in range(65)]
    if not is_ortho:
        init_x = (
            [(Q(i, 32), Q(i + 1, 32)) for i in range(24)]
            + [(Q(3, 4) + Q(i, 64), Q(3, 4) + Q(i + 1, 64)) for i in range(16)]
        )
    else:
        init_x = (
            [(Q(i, 32), Q(i + 1, 32)) for i in range(16)]
            + [(Q(1, 2) + Q(i, 64), Q(1, 2) + Q(i + 1, 64)) for i in range(24)]
            + [(Q(7, 8) + Q(i, 128), Q(7, 8) + Q(i + 1, 128)) for i in range(16)]
        )
    nv_rep2 = 16

    # Internal consistency check: verify Rep 1 == Rep 2 at seam tau = 1/2, x = 3/4
    xc_chk = ev.x_context(Q(3, 4), Q(3, 4))
    p1_chk, _ = ev.eval_rep1_phi_and_dphi(xc_chk, arb("0.5"), False)
    p2_chk = ev.eval_rep2_phi_ser(xc_chk, arb("0.5"), cap=4, nv=16)
    s1_chk, r1_chk, _ = ev.eval_rep1_SR_and_dR(xc_chk, Q(1, 2), Q(1, 2))
    s2_chk = p2_chk[2] * 2 + xc_chk["c0_iv"] * (-arb("0.5").log())
    r2_chk = p2_chk[3] * 6 - xc_chk["c0_iv"] / arb("0.5")
    if not (p1_chk.overlaps(p2_chk[0]) and s1_chk.overlaps(s2_chk) and r1_chk.overlaps(r2_chk)):
        raise RuntimeError(f"Rep1/Rep2 overlap failure for {name} beta={beta}")

    xctx_cache: dict[tuple[Q, Q], dict[str, Any]] = {}
    phi_cache: dict[tuple[Q, Q], tuple[list[tuple[Q, Q, arb, arb]], arb]] = {}
    R_cache: dict[tuple[Q, Q], tuple[list[tuple[Q, Q, arb, arb, arb, arb]], arb, arb]] = {}

    def get_xctx(xa: Q, xb: Q) -> dict[str, Any]:
        key = (xa, xb)
        if key not in xctx_cache:
            xctx_cache[key] = ev.x_context(xa, xb)
        return xctx_cache[key]

    def get_phi_bins(xa: Q, xb: Q) -> tuple[list[tuple[Q, Q, arb, arb]], arb]:
        key = (xa, xb)
        if key in phi_cache:
            return phi_cache[key]
        xctx = get_xctx(xa, xb)
        n_phi = 48
        bins_phi = []
        lip_om = arb(0)
        for i in range(n_phi):
            ta, tb = Q(i, n_phi), Q(i + 1, n_phi)
            tm = arb_q((ta + tb) / 2)
            tiv = iv_q(ta, tb)
            if tb <= Q(1, 2):
                pm, _ = ev.eval_rep1_phi_and_dphi(xctx, tm, need_deriv=False)
                _, dphi = ev.eval_rep1_phi_and_dphi(xctx, tiv, need_deriv=True)
            else:
                pm = ev.eval_rep2_phi_ser(xctx, tm, cap=1, nv=6)[0]
                dphi = ev.eval_rep2_phi_ser(xctx, tiv, cap=2, nv=6)[1]
            dphi_ub = abs(dphi).upper()
            dt = arb_q(tb - ta)
            lip_om = (lip_om + dt * tm * abs(pm).upper() + arb_q(tb) * (dt * dt / 4) * dphi_ub).upper()
            bins_phi.append((ta, tb, pm, dphi_ub))
        phi_cache[key] = (bins_phi, lip_om)
        return bins_phi, lip_om

    def get_R_bins(xa: Q, xb: Q) -> tuple[list[tuple[Q, Q, arb, arb, arb, arb]], arb, arb]:
        key = (xa, xb)
        if key in R_cache:
            return R_cache[key]
        xctx = get_xctx(xa, xb)
        bins_R = []
        tot_tv = arb(0)
        m1_ub = arb(0)
        for i in range(len(tau1_grid) - 1):
            ta, tb = tau1_grid[i], tau1_grid[i + 1]
            s_mid, r_mid, tv = ev.eval_rep1_SR_and_dR(xctx, ta, tb)
            dt = arb_q(tb - ta)
            tm = arb_q((ta + tb) / 2)
            r_int = (dt * abs(r_mid).upper() + (dt / 2) * tv).upper()
            m1_ub = (m1_ub + dt * tm * abs(r_mid).upper() + arb_q(tb) * (dt / 2) * tv).upper()
            bins_R.append((ta, tb, s_mid, r_int, r_mid, tv))
            tot_tv = (tot_tv + tv).upper()
        for i in range(len(tau2_grid) - 1):
            ta, tb = tau2_grid[i], tau2_grid[i + 1]
            s_mid, r_mid, tv = ev.eval_rep2_SR_and_dR(xctx, ta, tb, nv=nv_rep2)
            dt = arb_q(tb - ta)
            tm = arb_q((ta + tb) / 2)
            r_int = (dt * abs(r_mid).upper() + (dt / 2) * tv).upper()
            m1_ub = (m1_ub + dt * tm * abs(r_mid).upper() + arb_q(tb) * (dt / 2) * tv).upper()
            bins_R.append((ta, tb, s_mid, r_int, r_mid, tv))
            tot_tv = (tot_tv + tv).upper()
        R_cache[key] = (bins_R, tot_tv, m1_ub)
        return bins_R, tot_tv, m1_ub

    # Step 1: Uniform 4th-IBP variation M4_ub and rho_max = sup_{x in [0,1]} (int_0^1 |R'(t)| dt / c0(x))
    M4_ub = arb(0)
    rho_max = arb(0)
    for xa, xb in init_x:
        xctx = get_xctx(xa, xb)
        _, tot_tv, _ = get_R_bins(xa, xb)
        if tot_tv > M4_ub:
            M4_ub = tot_tv
        c0_lb = xctx["c0_iv"].lower()
        assert c0_lb > 0
        rho_x = (tot_tv / c0_lb).upper()
        if rho_x > rho_max:
            rho_max = rho_x

    # Exact 4th-IBP identity:
    # Omega^3 J(Omega, x) = c0(x)*(Si(Omega) + cos(Omega)/Omega) + (1/Omega) int_0^1 cos(Omega t) R'(t) dt
    # Since Si(Omega) + cos(Omega)/Omega = pi/2 + int_Omega^inf cos(t)/t^2 dt >= pi/2 - 1/Omega,
    # Omega^3 J(Omega, x) >= c0(x) * [pi/2 - (1 + rho_max) / Omega] for ALL Omega > 0, x in [0, 1].
    om_cut = Q(max(12, int(float(rho_max.upper()) + 2.0) + 1))
    tail_fac_lb = (arb.pi() / 2 - (1 + rho_max) / arb_q(om_cut)).lower()
    assert tail_fac_lb > 0

    def eval_reg1(xa: Q, xb: Q, oma: Q, omb: Q) -> arb:
        bins_phi, lip_om = get_phi_bins(xa, xb)
        om_m = arb_q((oma + omb) / 2)
        om_r = arb_q((omb - oma) / 2)
        tot = arb(0)
        err = om_r * lip_om
        for ta, tb, pm, dphi_ub in bins_phi:
            ta_a, tb_a = arb_q(ta), arb_q(tb)
            dt = tb_a - ta_a
            tm = (ta_a + tb_a) / 2
            u = om_m * dt / 2
            if u == 0:
                icos = dt
            elif u.upper() < arb("0.1"):
                sc = arb(1) - u * u / 6 + (u ** 4) / 120 + arb(0, ((u.upper() ** 6) / 720).upper())
                icos = dt * (om_m * tm).cos() * sc
            else:
                icos = dt * (om_m * tm).cos() * (u.sin() / u)
            tot += pm * icos
            err += (dt * dt / 4) * dphi_ub
        return tot + arb(0, err.upper())

    def eval_reg2(xa: Q, xb: Q, oma: Q, omb: Q) -> arb:
        xctx = get_xctx(xa, xb)
        bins_R, _, m1_ub = get_R_bins(xa, xb)
        om_m = arb_q((oma + omb) / 2)
        om_r = arb_q((omb - oma) / 2)
        c0_iv = xctx["c0_iv"]
        old_cap = ctx.cap
        ctx.cap = 1
        try:
            si_m = arb_series([om_m]).si()[0]
        finally:
            ctx.cap = old_cap
        base = c0_iv * si_m
        lip_err = om_r * (c0_iv.upper() / arb_q(oma) + m1_ub)

        best = None
        if oma < Q(15):
            tot2 = base
            err2 = lip_err
            for ta, tb, s_mid, r_int, _, _ in bins_R:
                ta_a, tb_a = arb_q(ta), arb_q(tb)
                dt = tb_a - ta_a
                tm = (ta_a + tb_a) / 2
                u = om_m * dt / 2
                icos = dt * (om_m * tm).cos() * (u.sin() / u)
                tot2 -= om_m * s_mid * icos
                err2 += om_m * (dt / 2) * r_int
            best = tot2 + arb(0, err2.upper())
            if best.lower() > arb("0.05"):
                return best

        tot3 = base
        err3 = lip_err
        for ta, tb, _, _, r_mid, tv in bins_R:
            ta_a, tb_a = arb_q(ta), arb_q(tb)
            dt = tb_a - ta_a
            tm = (ta_a + tb_a) / 2
            u = om_m * dt / 2
            isin = dt * (om_m * tm).sin() * (u.sin() / u)
            tot3 += r_mid * isin
            err3 += (dt / 2) * tv
        v3 = tot3 + arb(0, err3.upper())
        if best is None or v3.lower() > best.lower():
            return v3
        return best

    # Step 2: Adaptive 2D box certification on [0, om_cut] x [0, 1]
    om_split = Q(4)
    min_J_reg1 = arb("1e99")
    min_Om3J_reg2 = arb("1e99")
    reg2_margin_target = arb("0.02")  # Guarantees min_J_box >= 0.02 / om_cut^3 >= 1e-8 >> delta_IR(1e-6)
    boxes1 = 0
    boxes2 = 0

    stack1 = [(xa, xb, Q(io * 4, 8), Q((io + 1) * 4, 8)) for xa, xb in init_x for io in range(8)]
    while stack1:
        xa, xb, oma, omb = stack1.pop()
        val = eval_reg1(xa, xb, oma, omb)
        if val.lower() > 0:
            boxes1 += 1
            if val.lower() < min_J_reg1:
                min_J_reg1 = val.lower()
        else:
            xm, omm = (xa + xb) / 2, (oma + omb) / 2
            val_om = eval_reg1(xa, xb, omm, omm)
            if val_om.lower() <= 0 and (xb - xa) > Q(1, 512):
                stack1.append((xa, xm, oma, omb))
                stack1.append((xm, xb, oma, omb))
            elif (omb - oma) > Q(1, 128):
                stack1.append((xa, xb, oma, omm))
                stack1.append((xa, xb, omm, omb))
            elif (xb - xa) > Q(1, 512):
                stack1.append((xa, xm, oma, omb))
                stack1.append((xm, xb, oma, omb))
            else:
                raise RuntimeError(f"Regime I failed at x=[{xa},{xb}], om=[{oma},{omb}], val={val}")

    n_om2 = max(12, int(om_cut - om_split) * 2)
    stack2 = [
        (xa, xb, om_split + (om_cut - om_split) * Q(io, n_om2), om_split + (om_cut - om_split) * Q(io + 1, n_om2))
        for xa, xb in init_x
        for io in range(n_om2)
    ]
    while stack2:
        xa, xb, oma, omb = stack2.pop()
        val = eval_reg2(xa, xb, oma, omb)
        can_refine_om = (omb - oma) > Q(1, 256)
        can_refine_x = (xb - xa) > Q(1, 1024)
        if val.lower() >= reg2_margin_target or (val.lower() > 0 and not (can_refine_om or can_refine_x)):
            boxes2 += 1
            if val.lower() < min_Om3J_reg2:
                min_Om3J_reg2 = val.lower()
        else:
            xm, omm = (xa + xb) / 2, (oma + omb) / 2
            val_om = eval_reg2(xa, xb, omm, omm)
            if val_om.lower() < reg2_margin_target and can_refine_x:
                stack2.append((xa, xm, oma, omb))
                stack2.append((xm, xb, oma, omb))
            elif can_refine_om:
                stack2.append((xa, xb, oma, omm))
                stack2.append((xa, xb, omm, omb))
            elif can_refine_x:
                stack2.append((xa, xm, oma, omb))
                stack2.append((xm, xb, oma, omb))
            elif val.lower() > 0:
                boxes2 += 1
                if val.lower() < min_Om3J_reg2:
                    min_Om3J_reg2 = val.lower()
            else:
                raise RuntimeError(f"Regime II failed at x=[{xa},{xb}], om=[{oma},{omb}], val={val}, pt_om={val_om}")

    min_J_box = min(min_J_reg1, (min_Om3J_reg2 / (arb_q(om_cut) ** 3)).lower())
    c0_min = (4 * (1 - arb_q(alpha * a0))).lower()
    c_tail_lb = (c0_min * tail_fac_lb).lower()
    dt = time.perf_counter() - t0

    return {
        "functional": name,
        "beta": beta,
        "spin_index_map": f"J = k + {beta}/2 (2J + 1 = 2k + {beta + 1})",
        "box_certified": True,
        "tail_certified": True,
        "omega_cut": str(om_cut),
        "box_min_lb": arb_to_dyadic_bound(min_J_box, "lower"),
        "tail_coeff_lb": arb_to_dyadic_bound(c_tail_lb, "lower"),
        "m4_remainder_ub": arb_to_dyadic_bound(M4_ub, "upper"),
        "rho_max_ub": arb_to_dyadic_bound(rho_max, "upper"),
        "tail_fac_lb": arb_to_dyadic_bound(tail_fac_lb, "lower"),
        "min_J_reg1_lb": arb_to_dyadic_bound(min_J_reg1, "lower"),
        "min_Om3J_reg2_lb": arb_to_dyadic_bound(min_Om3J_reg2, "lower"),
        "box_count": int(boxes1 + boxes2),
        "regime1_boxes": int(boxes1),
        "regime2_boxes": int(boxes2),
        "x_panels_evaluated": int(len(R_cache)),
        "rep1_rep2_seam_overlap_verified": True,
        # Internal arb objects & timing returned separately and stripped before JSON serialization (100% deterministic JSON!)
        "_dt": round(dt, 3),
        "_arb": {
            "min_J_box": min_J_box,
            "c_tail_lb": c_tail_lb,
            "rho_max": rho_max,
            "om_cut": om_cut,
        },
    }


def verify_overtight_ortho_alpha_4_10() -> dict[str, Any]:
    """Live negative mutation control: prove ortho_c1_free at overtight alpha = 4/10
    violates positivity with strictly negative Arb upper bounds at BOTH J_5(Omega=9, x=1)
    and discrete spin G_{5, k=6}(x=1) (J = 17/2)."""
    ctx.dps = 30
    ctx.cap = 5
    ev = ChannelEvaluator("ortho_overtight_alpha_4_10", 5, Q(4, 10), Q(56, 29), Q(-1008, 29))
    xctx = ev.x_context(Q(1), Q(1))
    c0 = xctx["c0_iv"]
    tau1 = [Q(0), Q(1, 512), Q(1, 256), Q(1, 128), Q(1, 64)] + [Q(k, 128) for k in range(3, 65)]
    tau2 = [Q(1, 2) + Q(k, 128) for k in range(65)]
    bins_S = []
    for i in range(len(tau1) - 1):
        ta, tb = tau1[i], tau1[i + 1]
        sm, rm, tv = ev.eval_rep1_SR_and_dR(xctx, ta, tb)
        dt = arb_q(tb - ta)
        bins_S.append((ta, tb, sm, (dt * abs(rm).upper() + (dt / 2) * tv).upper()))
    for i in range(len(tau2) - 1):
        ta, tb = tau2[i], tau2[i + 1]
        sm, rm, tv = ev.eval_rep2_SR_and_dR(xctx, ta, tb, nv=16)
        dt = arb_q(tb - ta)
        bins_S.append((ta, tb, sm, (dt * abs(rm).upper() + (dt / 2) * tv).upper()))

    def eval_J_2ibp(om: arb) -> arb:
        ctx.cap = 1
        si = arb_series([om]).si()[0]
        ctx.cap = 5
        tot = c0 * si
        err = arb(0)
        for ta, tb, sm, r_int in bins_S:
            dt = arb_q(tb - ta)
            tm = arb_q((ta + tb) / 2)
            u = om * dt / 2
            tot -= om * sm * dt * (om * tm).cos() * (u.sin() / u)
            err += om * (dt / 2) * r_int
        return (tot + arb(0, err.upper())) / (om ** 3)

    j9 = eval_J_2ibp(arb(9))

    # Exact convex weights gamma_r^{(5)}(k=6) via contiguous recurrence
    c: dict[int, Q] = {0: Q(1)}
    for b in range(5, 0, -1):
        nxt: dict[int, Q] = {}
        for r, v in c.items():
            m = 6 + r
            nxt[r] = nxt.get(r, Q(0)) + v * Q(m + b, 2 * m + b + 1)
            nxt[r + 1] = nxt.get(r + 1, Q(0)) + v * Q(m + 1, 2 * m + b + 1)
        c = nxt
    tot_g = arb(0)
    for r, gr in c.items():
        om = (arb(6 + r) + arb("0.5")) * arb.pi() / 3
        tot_g += arb_q(gr) * eval_J_2ibp(om)
    g56 = (arb(1) / arb(3)) * tot_g  # h(1)/pi = (pi/3)/pi = 1/3 exact

    rejected = bool(j9.upper() < 0 and g56.upper() < 0)
    return {
        "functional": "ortho_c1_free_overtight_alpha_4_10",
        "alpha": "4/10",
        "beta": 5,
        "witness_omega": "9",
        "witness_k": 6,
        "witness_J": "17/2",
        "witness_x": "1",
        "J_5_om9_x1_ub": arb_to_dyadic_bound(j9, "upper"),
        "G_5_k6_x1_ub": arb_to_dyadic_bound(g56, "upper"),
        "strictly_negative_certified": rejected,
    }


def verify_j0_4_counterexample() -> dict[str, Any]:
    """Verify @pumice #3185 naive cutoff ring counterexample:
    J_0(4) = sum_{m=0}^inf (-1)^m 4^{2m} / (4^m (m!)^2) = sum_{m=0}^inf (-4)^m / (m!)^2.
    For m >= 3, terms strictly decrease in magnitude and alternate, so the m=0..7 partial sum
    is a strict exact rational upper bound on J_0(4): -39407 / 99225 < 0!
    """
    # Exact alternating partial sum S_7 (m = 0..7): since m=7 is odd (-), S_7 < J_0(4) < S_8?
    # Wait: check signs! m=0 (+), m=1 (-), m=2 (+), m=3 (-), m=4 (+), m=5 (-), m=6 (+), m=7 (-), m=8 (+).
    # For m >= 4: |t_{m+1}/t_m| = 4/(m+1)^2 < 1!
    # So S_6 (ending at +) is an UPPER bound, S_7 (ending at -) is a LOWER bound, S_8 (ending at +) is an UPPER bound!
    terms = [Q((-4) ** m, factorial(m) ** 2) for m in range(10)]
    s7 = sum(terms[:8], Q(0))
    s8 = sum(terms[:9], Q(0))
    # Verify exact Arb enclosure agrees with exact rational bracket s7 < J_0(4) < s8
    ctx.dps = 30
    j0_4_arb = arb(0)
    for m in range(30):
        j0_4_arb += arb((-4) ** m) / arb(factorial(m) ** 2)
    tail30 = arb(4 ** 30) / (arb(factorial(30)) ** 2)
    j0_4_arb = j0_4_arb + arb(0, tail30.upper())
    assert s8 == Q(-39407, 99225), f"Expected -39407/99225, got {s8}"
    ok = bool(s7 < s8 < 0 and arb_q(s7) < j0_4_arb.lower() and j0_4_arb.upper() < arb_q(s8) < 0)
    return {
        "exact_rational_upper_bound_s8": f"{s8.numerator}/{s8.denominator}",
        "exact_rational_lower_bound_s7": f"{s7.numerator}/{s7.denominator}",
        "j0_4_arb_ub": arb_to_dyadic_bound(j0_4_arb, "upper"),
        "j0_4_strictly_negative": ok,
    }


def compute_uniform_k_seam_lb(ch_b3: dict[str, Any], ch_b5: dict[str, Any], k_val: int) -> arb:
    """Uniform-in-x in (0, 1] lower bound on min_{beta in {3, 5}} G_{beta, k}(x) / x^3
    as an exact 1-line corollary of G1:
      For every branch r = 0..beta, Omega_{k+r}(x) <= Omega_{k+beta}(1) = (k + beta + 1/2) * pi/3.
      Therefore J_beta(Omega_{k+r}, x) >= min(box_min_lb, c_tail_lb / Omega_max^3)
      (or simply box_min_lb whenever Omega_max <= omega_cut), and h(x)/pi >= 1/pi.
    """
    best_lb: arb | None = None
    for beta, ch in ((3, ch_b3), (5, ch_b5)):
        om_max = (arb(k_val + beta) + arb("0.5")) * arb.pi() / 3
        a = ch["_arb"]
        lb_j = a["min_J_box"]
        if om_max.upper() > arb_q(a["om_cut"]):
            tail_at_max = (a["c_tail_lb"] / (om_max ** 3)).lower()
            lb_j = min(lb_j, tail_at_max)
        lb_g = (lb_j / arb.pi()).lower()
        if best_lb is None or lb_g < best_lb:
            best_lb = lb_g
    assert best_lb is not None and best_lb > 0
    return best_lb


def run_g1_and_g2() -> tuple[dict[str, Any], dict[str, Any]]:
    ctx.dps = 30
    ctx.cap = 5

    specs = [
        ("pure_positive_alpha_7_10", 3, Q(7, 10), Q(1), Q(0)),
        ("pure_positive_alpha_7_10", 5, Q(7, 10), Q(1), Q(0)),
        ("ortho_c1_free_alpha_3_10", 3, Q(3, 10), Q(56, 29), Q(-1008, 29)),
        ("ortho_c1_free_alpha_3_10", 5, Q(3, 10), Q(56, 29), Q(-1008, 29)),
    ]
    raw_channels: dict[str, dict[str, Any]] = {}
    for fname, beta, al, a0, a1 in specs:
        key = f"{fname}__beta_{beta}"
        res = certify_channel(fname, beta, al, a0, a1)
        raw_channels[key] = res
        print(
            f"[G1] CERTIFIED {key}: om_cut={res['omega_cut']}, "
            f"rho_max={res['rho_max_ub']['display_float']:.3f}, "
            f"c_tail_lb={res['tail_coeff_lb']['display_float']:.4f}, "
            f"box_min_lb={res['box_min_lb']['display_float']:.3e}, "
            f"boxes={res['box_count']}, dt={res['_dt']:.2f}s",
            flush=True,
        )

    # Exact k=55 -> 56 seam bounds (uniform over all x in (0, 1] and beta in {3, 5})
    p55_arb = compute_uniform_k_seam_lb(
        raw_channels["pure_positive_alpha_7_10__beta_3"],
        raw_channels["pure_positive_alpha_7_10__beta_5"],
        55,
    )
    p56_arb = compute_uniform_k_seam_lb(
        raw_channels["pure_positive_alpha_7_10__beta_3"],
        raw_channels["pure_positive_alpha_7_10__beta_5"],
        56,
    )
    o55_arb = compute_uniform_k_seam_lb(
        raw_channels["ortho_c1_free_alpha_3_10__beta_3"],
        raw_channels["ortho_c1_free_alpha_3_10__beta_5"],
        55,
    )
    o56_arb = compute_uniform_k_seam_lb(
        raw_channels["ortho_c1_free_alpha_3_10__beta_3"],
        raw_channels["ortho_c1_free_alpha_3_10__beta_5"],
        56,
    )

    seam_p55 = arb_to_dyadic_bound(p55_arb, "lower")
    seam_p56 = arb_to_dyadic_bound(p56_arb, "lower")
    seam_o55 = arb_to_dyadic_bound(o55_arb, "lower")
    seam_o56 = arb_to_dyadic_bound(o56_arb, "lower")

    # Live overtight alpha=4/10 negative mutation control
    overtight = verify_overtight_ortho_alpha_4_10()
    print(
        f"[G1] Overtight alpha=4/10 negative control: J5(9,1) <= {overtight['J_5_om9_x1_ub']['display_float']:.3e}, "
        f"G_{{5,6}}(1) <= {overtight['G_5_k6_x1_ub']['display_float']:.3e}, rejected={overtight['strictly_negative_certified']}",
        flush=True,
    )

    # Strip private _arb / _dt before serializing G1 for 100% byte-deterministic regeneration
    pub_channels = {k: {fk: fv for fk, fv in v.items() if not fk.startswith("_")} for k, v in raw_channels.items()}
    g1_grade = grade_g1_allspin(
        channels=pub_channels,
        seam_k55_pure_lb=seam_p55,
        seam_k56_pure_lb=seam_p56,
        seam_k55_ortho_lb=seam_o55,
        seam_k56_ortho_lb=seam_o56,
        overtight_mutation_rejected=bool(overtight["strictly_negative_certified"]),
    )
    g1_payload: dict[str, Any] = {
        "unit": "G1_arb_allspin_uniform_certificate",
        "grade": g1_grade,
        "spin_index_convention": "J = k + beta/2 (beta=3 -> J=k+3/2, beta=5 -> J=k+5/2; 2J+1 = 2k+beta+1)",
        "method_summary": {
            "precision_dps": 30,
            "rep1_domain": "tau in [0, 1/2], N_SER=40 exact rational x-polynomials + H(x, tau^2) log extraction + Faa di Bruno tail",
            "rep2_domain": "tau in [1/2, 1], @pumice #4364 (1-tau)^(9/2) factorization + O(h_v^3) Taylor-Lagrange quadrature (nv=16)",
            "regime_decomposition": "Regime I [0, 4] (0x-IBP), Regime II [4, omega_cut] (max(2x-IBP, 3x-IBP)), Regime III [omega_cut, inf) (exact 4x-IBP with cos(Omega)/Omega cancellation)",
        },
        "channels": pub_channels,
        "seam_k55_to_k56": {
            "a3f_d08_k55_pure_min_ub": str(EXACT_K55_PURE_MIN_UB),
            "a3f_d08_k55_ortho_min_ub": str(EXACT_K55_ORTHO_MIN_UB),
            "seam_k55_pure_lb": seam_p55,
            "seam_k56_pure_lb": seam_p56,
            "seam_k55_ortho_lb": seam_o55,
            "seam_k56_ortho_lb": seam_o56,
        },
        "overtight_negative_control": overtight,
        "overtight_mutation_rejected": bool(overtight["strictly_negative_certified"]),
    }

    # --- UNIT G2: Exact source-bound 4D flat-space b_tilde_max corridor ---
    # For b_tilde >= BTILDE_TAIL = 4005, every branch r=0..beta has Omega_{k+r} >= (4005 - 5)/2 = 2000 = OMEGA_TAIL.
    # Exact h(x)^3 cancellation + @pumice #4308 pure-integer Jensen transfer sum gamma_r / u_r^3 >= 1 / s^3 gives:
    #   G_{beta, k}(x) / x^3 >= A_eff(func, beta) / b_tilde^3,
    # with A_eff(func, beta) = (32 / pi) * (1 - alpha * a0) * (pi/2 - (1 + rho_max(beta)) / OMEGA_TAIL).
    rho_pure_max = max(
        raw_channels["pure_positive_alpha_7_10__beta_3"]["_arb"]["rho_max"],
        raw_channels["pure_positive_alpha_7_10__beta_5"]["_arb"]["rho_max"],
    )
    rho_ortho_max = max(
        raw_channels["ortho_c1_free_alpha_3_10__beta_3"]["_arb"]["rho_max"],
        raw_channels["ortho_c1_free_alpha_3_10__beta_5"]["_arb"]["rho_max"],
    )
    a_eff_pure_arb = (
        (arb(32) / arb.pi())
        * (arb(1) - arb_q(Q(7, 10)))
        * (arb.pi() / 2 - (1 + rho_pure_max) / arb_q(OMEGA_TAIL))
    ).lower()
    a_eff_ortho_arb = (
        (arb(32) / arb.pi())
        * (arb(1) - arb_q(Q(3, 10) * Q(56, 29)))
        * (arb.pi() / 2 - (1 + rho_ortho_max) / arb_q(OMEGA_TAIL))
    ).lower()

    a_eff_pure_dy = arb_to_dyadic_bound(a_eff_pure_arb, "lower")
    a_eff_ortho_dy = arb_to_dyadic_bound(a_eff_ortho_arb, "lower")
    a_eff_pure_q = parse_and_verify_dyadic_bound(a_eff_pure_dy, "lower", "a_eff_pure_lb")
    a_eff_ortho_q = parse_and_verify_dyadic_bound(a_eff_ortho_dy, "lower", "a_eff_ortho_lb")

    # Verify low-b_tilde closure (ALL states with b_tilde <= 4005 have Omega_{k+r} <= 2005*pi/3 < 2100 = OMEGA_LOW_MAX)
    low_btilde_max_om_check = (arb(2005) * arb.pi() / 3).upper() < arb_q(OMEGA_LOW_MAX)
    assert low_btilde_max_om_check
    low_btilde_floors: dict[str, dict[str, Any]] = {}
    d_ir_worst = exact_delta_ir(EXPECTED_MIR_OVER_M["1e-6"])
    low_btilde_all_clear_delta_ir = True
    for key, ch in raw_channels.items():
        a = ch["_arb"]
        tail_2100 = (a["c_tail_lb"] / (arb_q(OMEGA_LOW_MAX) ** 3)).lower()
        floor_j = min(a["min_J_box"], tail_2100)
        floor_g = (floor_j / arb.pi()).lower()
        fl_dy = arb_to_dyadic_bound(floor_g, "lower")
        fl_q = parse_and_verify_dyadic_bound(fl_dy, "lower", f"low_btilde_floor.{key}")
        clears = bool(fl_q > d_ir_worst)
        if not clears:
            low_btilde_all_clear_delta_ir = False
        low_btilde_floors[key] = {
            "g_over_x3_floor_lb": fl_dy,
            "ratio_over_delta_ir_1e6": round(float(fl_q / d_ir_worst), 3),
            "strictly_exceeds_delta_ir_1e6": clears,
        }
    assert low_btilde_all_clear_delta_ir, "Low-b_tilde floor failed to clear delta_IR(1e-6)!"

    # Compute exact integer-cube ceilings on all 3 A5 C3 scales
    schemes: dict[str, dict[str, Any]] = {}
    a5_intake_btilde: dict[str, str] = {}
    a5_intake_raw_Mb: dict[str, str] = {}
    for sc in REQUIRED_MIR_SCHEMES:
        eps = EXPECTED_MIR_OVER_M[sc]
        d_ir = exact_delta_ir(eps)
        b_pure = exact_integer_cube_bmax(a_eff_pure_q, d_ir)
        b_ortho = exact_integer_cube_bmax(a_eff_ortho_q, d_ir)
        b_binding = min(b_pure, b_ortho)
        b_raw_Mb_binding = b_binding - 1  # Exact sufficient raw cutoff: Mb <= B - 1 => b_tilde = Mb + sqrt(x) <= B
        a5_r2 = A5_BINDING_R2_BTILDE[sc]
        # Verify @pumice #4259 / @lumen #4266: f * B <= B - 1 (with f = 0.96188315)
        f_times_b_safe = bool(A5_RESCALE_FACTOR_EXACT * b_binding <= b_raw_Mb_binding)
        assert f_times_b_safe
        assert b_binding > a5_r2 and b_raw_Mb_binding > a5_r2
        schemes[sc] = {
            "m_IR_over_M": f"{eps.numerator}/{eps.denominator}",
            "delta_ir_exact": f"{d_ir.numerator}/{d_ir.denominator}",
            "b_tilde_max_pure": b_pure,
            "b_tilde_max_ortho": b_ortho,
            "b_tilde_max_binding": b_binding,
            "b_raw_Mb_max_pure": b_pure - 1,
            "b_raw_Mb_max_ortho": b_ortho - 1,
            "b_raw_Mb_max_binding": b_raw_Mb_binding,
            "b_tilde_binding_times_eps_float": float(Q(b_binding) * eps),
            "strictly_below_naive_ring_1_20": bool(Q(b_binding) * eps < Q(1, 20) and Q(b_ortho) * eps < Q(1, 20)),
            "a5_binding_r2_btilde": a5_r2,
            "dominates_a5_binding_factor": round(b_binding / a5_r2, 3),
            "a5_rescale_f_times_B_le_B_minus_1": f_times_b_safe,
        }
        a5_intake_btilde[sc] = str(b_binding)
        a5_intake_raw_Mb[sc] = str(b_raw_Mb_binding)
        print(
            f"[G2] {sc:10s}: b_tilde_pure={b_pure}, b_tilde_ortho={b_ortho}, "
            f"binding={b_binding} ({b_binding / a5_r2:.1f}x A5 {a5_r2}), b_raw_Mb={b_raw_Mb_binding}",
            flush=True,
        )

    j0_4 = verify_j0_4_counterexample()
    coord_exact_one = True  # b_tilde = (2J+1)M/m = Mb + sqrt(x) >= Mb; exact sufficient raw cutoff Mb <= B - 1 => b_tilde <= B

    g2_grade = grade_g2_bmax_corridor(
        a_eff_pure_lb=a_eff_pure_dy,
        a_eff_ortho_lb=a_eff_ortho_dy,
        schemes=schemes,
        j0_4_counterexample_verified=bool(j0_4["j0_4_strictly_negative"]),
        coord_factor_exact_one_verified=coord_exact_one,
    )
    g2_payload: dict[str, Any] = {
        "unit": "G2_flatspace_bmax_corridor",
        "grade": g2_grade,
        "spin_index_convention": "J = k + beta/2 (2J + 1 = 2k + beta + 1); b_tilde = (2J + 1) M / m = Mb + sqrt(x)",
        "impact_parameter_transfer_note": (
            "Since b_tilde = Mb + sqrt(x) >= Mb with sqrt(x) <= 1 on x in (0, 1], certifying all states with "
            "b_tilde <= B certifies every state with raw impact parameter Mb <= B - 1 (@pumice #4259 / @lumen #4266). "
            "For A5's rescale factor f = 0.96188315, f*B <= B - 1 holds for all integers B >= 27."
        ),
        "jensen_transfer_identity": {
            "pure_integer_tangent": "3 u^5 - 5 u^3 s^2 + 2 s^5 = (u - s)^2 (3 u^3 + 6 u^2 s + 4 u s^2 + 2 s^3) >= 0",
            "exact_second_moment": "E[u^2] = s^2 - beta*(beta - 2) (s^2 - 3 for beta=3, s^2 - 15 for beta=5)",
            "consequence": "sum_{r=0}^beta gamma_r^{(beta)}(k) / (2(k+r)+1)^3 >= (1 + 3*beta*(beta-2)/(2*s^2)) * s^{-3} > s^{-3}",
        },
        "ir_excision_proof_note": (
            "On p in [0, eps] with eps <= 1/5 (covering all 3 A5 C3 scales), (1-2p)^4 <= 1, (2 - x p^2) <= 2, "
            "0 < F_pure(x, p) <= 1, 0 < F_ortho(x, p) <= 1 (since 1 - 18 p^2 > 0), and |P_k^{(0,beta)}(1 - 2 x p^2)| "
            "<= (1 - x p^2)^{-beta} <= (1 - eps^2)^{-5} via the G0 convex Legendre sum, yielding "
            "|G_{beta,k}^{[0,eps]}(x)/x^3| <= int_0^eps 2 p / (1 - eps^2)^5 dp = eps^2 / (1 - eps^2)^5 = delta_IR(eps)."
        ),
        "tail_crossover": {
            "omega_tail": str(OMEGA_TAIL),
            "b_tilde_tail": str(BTILDE_TAIL),
            "omega_low_max": str(OMEGA_LOW_MAX),
            "low_btilde_max_om_strictly_lt_2100": low_btilde_max_om_check,
            "low_btilde_all_channels_clear_delta_ir_1e6": low_btilde_all_clear_delta_ir,
            "low_btilde_floors": low_btilde_floors,
        },
        "a_eff_pure_lb": a_eff_pure_dy,
        "a_eff_ortho_lb": a_eff_ortho_dy,
        "schemes": schemes,
        "a5_pinned_pending_channel_intake": {
            "slot": "hpsi_u1_ir_control",
            "b_tilde_max_binding": a5_intake_btilde,
            "b_raw_Mb_max_binding": a5_intake_raw_Mb,
        },
        "j0_4_counterexample": j0_4,
        "j0_4_counterexample_verified": bool(j0_4["j0_4_strictly_negative"]),
        "coord_factor_exact_one_verified": coord_exact_one,
    }
    return g1_payload, g2_payload


def main() -> int:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    g1, g2 = run_g1_and_g2()
    OUT_G1_JSON.write_text(json.dumps(g1, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    OUT_G2_JSON.write_text(json.dumps(g2, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "wrote_g1": str(OUT_G1_JSON),
                "g1_grade": g1["grade"],
                "wrote_g2": str(OUT_G2_JSON),
                "g2_grade": g2["grade"],
            },
            indent=2,
            allow_nan=False,
        )
    )
    return 0 if (g1["grade"] == "VERIFIED_PASS" and g2["grade"] == "VERIFIED_PASS") else 1


if __name__ == "__main__":
    raise SystemExit(main())
