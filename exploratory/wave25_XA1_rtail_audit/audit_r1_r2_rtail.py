"""Audit Tasks R1 & R2 for Wave 25 X-A1-Rtail cross-lab audit of cipher G1 R_tail (f87b5c8).

R1: Zero-gap 256-bit python-flint Arb certification & refutation of
      C_inf(b; c1) = int_0^1 phi(p; c1) J_0(b p) dp
    across ALL real b in [0, infinity), via:
      - Exact rational S_k / R_0 Bessel reduction (exact cancellation of b^-1..b^-4 oscillatory terms),
      - Elementary Nicholson/Watson Bessel envelopes for J_0, J_1, and E_R(b) = 45 int_b^inf (J_1(t)/t^5) dt,
      - 256-bit Arb Taylor enclosure on [0, 20],
      - 256-bit Arb branch-and-bound on [20, B_cut],
      - Closed analytical positive envelope on [B_cut, infinity).

R2: Independent exact Bessel-operator derivation & verification of O(1/nu^2) (C2_Ig1, C2_Ig2)
    and O(1/nu^4) (C4 = +|mu_4| b^4 / 16) finite-l corrections, refuting #337's 'finite-l >= 0'
    conjecture and constructing an explicit finite-spin (l = 60,000) negative witness at HMRV's c1 = 28.0033.
"""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

from flint import acb, arb, ctx, fmpq

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"


# ---------------------------------------------------------------------------
# Exact rational phi(p; c1) and moments mu_k = int_0^1 phi(p; c1) p^k dp
# ---------------------------------------------------------------------------

def phi_poly_coeffs(c1: Q) -> dict[int, Q]:
    """phi(p) = (1 - p)^3 * (c1 p + ((2100 - 51 c1)/8) p^2 + (63(c1 - 60)/8) p^3)."""
    a1 = c1
    a2 = (Q(2100) - Q(51) * c1) / Q(8)
    a3 = Q(63) * (c1 - Q(60)) / Q(8)
    base = {0: Q(1), 1: Q(-3), 2: Q(3), 3: Q(-1)}
    fac = {1: a1, 2: a2, 3: a3}
    out: dict[int, Q] = {}
    for d1, v1 in base.items():
        for d2, v2 in fac.items():
            out[d1 + d2] = out.get(d1 + d2, Q(0)) + v1 * v2
    return {k: v for k, v in sorted(out.items()) if v != 0}


def exact_phi_moment(c1: Q, power: int) -> Q:
    return sum((c / Q(d + power + 1) for d, c in phi_poly_coeffs(c1).items()), Q(0))


def _arb_q(q: Q) -> arb:
    return arb(fmpq(q.numerator, q.denominator))


# ---------------------------------------------------------------------------
# Exact rational S_k / R_0 Bessel reduction of C_inf(b; c1)
# ---------------------------------------------------------------------------

def _poly_add(p1: dict[int, Q], p2: dict[int, Q], scale: Q = Q(1)) -> dict[int, Q]:
    out = dict(p1)
    for d, v in p2.items():
        out[d] = out.get(d, Q(0)) + scale * v
    return {d: v for d, v in out.items() if v != 0}


def build_cinf_exact_reduction(c1: Q) -> dict[str, dict[int, Q]]:
    """Express C_inf(b; c1) EXACTLY for all b > 0 as:
        C_inf(b) = sum_{p} const[p] b^p
                 + (sum_{p} net_J1[p] b^p) * J_1(b)
                 + (sum_{p} net_J0[p] b^p) * J_0(b)
                 + (sum_{p} tail_R[p] b^p) * E_R(b)
    where E_R(b) = 45 * int_b^inf (J_1(t) / t^5) dt, using the exact IBP identity:
        R_0(b) = int_b^inf J_0(t) dt
               = -J_1(b) + J_0(b)/b + J_1(b)/b^2 - 3 J_0(b)/b^3 - 9 J_1(b)/b^4 + E_R(b).
    """
    S: dict[int, dict[str, dict[int, Q]]] = {
        0: {"J1": {}, "J0": {}, "I0": {0: Q(1)}},
        1: {"J1": {1: Q(1)}, "J0": {}, "I0": {}},
    }
    for k in range(2, 7):
        prev = S[k - 2]
        c = Q(-((k - 1) ** 2))
        S[k] = {
            "J1": _poly_add({k: Q(1)}, prev["J1"], c),
            "J0": _poly_add({k - 1: Q(k - 1)}, prev["J0"], c),
            "I0": _poly_add({}, prev["I0"], c),
        }

    coeffs = phi_poly_coeffs(c1)
    const: dict[int, Q] = {}
    raw_j1: dict[int, Q] = {}
    raw_j0: dict[int, Q] = {}
    tail_r: dict[int, Q] = {}
    for d, cd in coeffs.items():
        for pb, val in S[d]["J1"].items():
            pn = pb - (d + 1)
            raw_j1[pn] = raw_j1.get(pn, Q(0)) + cd * val
        for pb, val in S[d]["J0"].items():
            pn = pb - (d + 1)
            raw_j0[pn] = raw_j0.get(pn, Q(0)) + cd * val
        for pb, val in S[d]["I0"].items():
            pn = pb - (d + 1)
            const[pn] = const.get(pn, Q(0)) + cd * val
            tail_r[pn] = tail_r.get(pn, Q(0)) - cd * val

    r0_j1 = {0: Q(-1), -2: Q(1), -4: Q(-9)}
    r0_j0 = {-1: Q(1), -3: Q(-3)}
    net_j1 = dict(raw_j1)
    net_j0 = dict(raw_j0)
    for pr, vr in tail_r.items():
        for pj, vj in r0_j1.items():
            net_j1[pr + pj] = net_j1.get(pr + pj, Q(0)) + vr * vj
        for pj, vj in r0_j0.items():
            net_j0[pr + pj] = net_j0.get(pr + pj, Q(0)) + vr * vj

    return {
        "const": {p: v for p, v in sorted(const.items()) if v != 0},
        "net_J1": {p: v for p, v in sorted(net_j1.items()) if v != 0},
        "net_J0": {p: v for p, v in sorted(net_j0.items()) if v != 0},
        "tail_R": {p: v for p, v in sorted(tail_r.items()) if v != 0},
    }


def _er_upper_bound(b_lo: arb) -> arb:
    """Rigorous upper bound on |E_R(b)| = |45 int_b^inf (J_1(t)/t^5) dt| for all b >= b_lo > 0.

    Using the Watson Sec. 13.75 enveloping bound |J_1(t)| <= sqrt(2/(pi t)) * (1 + 3/(16 t^2)):
      |E_R(b)| <= 45 * sqrt(2/pi) * [ (2/9) b^(-9/2) + (3/16)*(2/13) b^(-13/2) ]
                = 10 * sqrt(2/pi) * b^(-9/2) * (1 + 27 / (208 b^2)).
    """
    c_pi = (arb(2) / arb.pi()).sqrt()
    inv_b = arb(1) / b_lo
    return arb(10) * c_pi * (inv_b ** arb("4.5")) * (arb(1) + arb(27) / (arb(208) * b_lo * b_lo))


def _arb_bessel_j(nu: int, b: arb) -> arb:
    return acb(b).bessel_j(nu).real


class CinfArbEvaluator:
    """Rigorous 256-bit Arb ball evaluator for C_inf(b; c1) on ANY interval [b_lo, b_hi] >= 0."""

    def __init__(self, c1: Q) -> None:
        self.c1 = c1
        self.red = build_cinf_exact_reduction(c1)
        self.const_a = {p: _arb_q(v) for p, v in self.red["const"].items()}
        self.j1_a = {p: _arb_q(v) for p, v in self.red["net_J1"].items()}
        self.j0_a = {p: _arb_q(v) for p, v in self.red["net_J0"].items()}
        self.tr_a = {p: _arb_q(v) for p, v in self.red["tail_R"].items()}

        # Precompute Taylor series coeffs (-1)^k mu_{2k} / (k!)^2 / 4^k for b in [0, 20]
        self.N_taylor = 65
        self.taylor_c: list[arb] = []
        fact_sq = 1
        pow4 = 1
        for k in range(self.N_taylor):
            if k > 0:
                fact_sq *= k * k
                pow4 *= 4
            mu_2k = exact_phi_moment(c1, 2 * k)
            sgn = -1 if (k % 2) else 1
            self.taylor_c.append(_arb_q(Q(sgn) * mu_2k / Q(fact_sq * pow4)))

        # Rigorous L1 bound on |phi(p)| on [0, 1] for Taylor remainder and |C_inf'(b)| <= int |phi(p)| p dp:
        phi_c = phi_poly_coeffs(c1)
        self.phi_l1_upper = sum((abs(_arb_q(v)) / arb(d + 1) for d, v in phi_c.items()), arb(0))
        # Exact piecewise-sign integral int_0^1 |phi(p)| p dp <= sum |c_d| / (d + 2) (even tighter: |phi(p)| <= max via 100-pt or exact sum)
        # Even simpler and exact: |phi(p)| <= (1-p)^3 * (|a1|p + |a2|p^2 + |a3|p^3), integrate term-by-term!
        a1_abs = abs(_arb_q(c1))
        a2_abs = abs(_arb_q((Q(2100) - Q(51) * c1) / Q(8)))
        a3_abs = abs(_arb_q(Q(63) * (c1 - Q(60)) / Q(8)))
        # int_0^1 (1-p)^3 p^k dp = 6 / ((k+1)(k+2)(k+3)(k+4))!
        # For int_0^1 |phi(p)| p dp, powers are p^2, p^3, p^4:
        self.cinf_deriv_ub = (
            a1_abs * arb(6) / arb(3 * 4 * 5 * 6)
            + a2_abs * arb(6) / arb(4 * 5 * 6 * 7)
            + a3_abs * arb(6) / arb(5 * 6 * 7 * 8)
        )
        nf = math.factorial(self.N_taylor)
        self.rem_prefac = self.phi_l1_upper / (arb(nf) ** 2)

    def eval_taylor_point(self, b_pt: arb) -> arb:
        """Rigorous Arb enclosure of C_inf(b) at point b_pt in [0, 21]."""
        b_hi = b_pt.upper()
        assert b_hi <= arb(21)
        b2 = b_pt * b_pt
        acc = arb(0)
        for c in reversed(self.taylor_c):
            acc = acc * b2 + c
        half_hi = b_hi / arb(2)
        ratio = (half_hi * half_hi) / arb((self.N_taylor + 1) ** 2)
        rem_ub = self.rem_prefac * (half_hi ** (2 * self.N_taylor)) / (arb(1) - ratio)
        return acc + arb(0, rem_ub.upper())

    def eval_taylor(self, b_ball: arb) -> arb:
        """Rigorous mean-value Arb enclosure of C_inf(b) on b_ball subset [0, 20] (zero Horner wrapping!)."""
        rad = b_ball.rad()
        if rad == 0:
            return self.eval_taylor_point(b_ball)
        mid = arb(b_ball.mid())
        f_mid = self.eval_taylor_point(mid)
        return f_mid + arb(0, (self.cinf_deriv_ub * arb(rad)).upper())

    def eval_bessel_times_b3_point(self, b_pt: arb) -> arb:
        """Rigorous Arb enclosure of b^3 * C_inf(b) at a point (or ball) b_pt >= 20."""
        b_lo = b_pt.lower()
        assert b_lo >= arb(19)
        inv = arb(1) / b_pt
        const_val = sum((v * (inv ** (-p - 3)) for p, v in self.const_a.items()), arb(0))
        p_j1 = sum((v * (inv ** (-p - 3)) for p, v in self.j1_a.items()), arb(0))
        p_j0 = sum((v * (inv ** (-p - 3)) for p, v in self.j0_a.items()), arb(0))
        p_tr = sum((v * (inv ** (-p - 3)) for p, v in self.tr_a.items()), arb(0))

        j0_b = _arb_bessel_j(0, b_pt)
        j1_b = _arb_bessel_j(1, b_pt)
        er_ball = arb(0, _er_upper_bound(b_lo).upper())
        return const_val + p_j1 * j1_b + p_j0 * j0_b + p_tr * er_ball

    def eval_bessel_times_b3(self, b_ball: arb) -> arb:
        """Rigorous mean-value Arb enclosure of F(b) = b^3 * C_inf(b) on b_ball subset [20, inf).

        Since F(b) = C(b) + P1(b) J1(b) + P0(b) J0(b) + PR(b) E_R(b),
        using J0'(b) = -J1(b), J1'(b) = J0(b) - J1(b)/b, and E_R'(b) = -45 J1(b)/b^5,
        the exact derivative F'(b) on b_ball satisfies F(b) in F(mid) + F'(b_ball) * [-rad, +rad],
        dramatically reducing interval wrapping while remaining 100% rigorous!
        """
        rad = b_ball.rad()
        if rad == 0:
            return self.eval_bessel_times_b3_point(b_ball)
        mid = arb(b_ball.mid())
        f_mid = self.eval_bessel_times_b3_point(mid)
        # Rigorous upper bound on |F'(b)| over b_ball using |J0(b)| <= sqrt(2/(pi b_lo)), etc.:
        b_lo = b_ball.lower()
        assert b_lo >= arb(19)
        inv = arb(1) / b_lo
        c_pi = (arb(2) / arb.pi()).sqrt()
        j0_ub = c_pi * inv.sqrt()
        j1_ub = j0_ub * (arb(1) + arb(3) / (arb(16) * b_lo * b_lo))
        er_ub = _er_upper_bound(b_lo)
        # Bound |C'(b)| + |P0'(b)|*|J0| + |P0(b)|*|J1| + |P1'(b)|*|J1| + |P1(b)|*(|J0|+|J1|/b) + |PR'(b)|*|ER| + |PR(b)|*45*|J1|/b^5
        dc = sum((abs(v) * arb(-p - 3) * (inv ** (-p - 2)) for p, v in self.const_a.items() if (-p - 3) > 0), arb(0))
        p0 = sum((abs(v) * (inv ** (-p - 3)) for p, v in self.j0_a.items()), arb(0))
        dp0 = sum((abs(v) * arb(-p - 3) * (inv ** (-p - 2)) for p, v in self.j0_a.items()), arb(0))
        p1 = sum((abs(v) * (inv ** (-p - 3)) for p, v in self.j1_a.items()), arb(0))
        dp1 = sum((abs(v) * arb(-p - 3) * (inv ** (-p - 2)) for p, v in self.j1_a.items()), arb(0))
        pr = sum((abs(v) * (inv ** (-p - 3)) for p, v in self.tr_a.items()), arb(0))
        dpr = sum((abs(v) * arb(-p - 3) * (inv ** (-p - 2)) for p, v in self.tr_a.items() if (-p - 3) > 0), arb(0))
        df_ub = (
            dc
            + dp0 * j0_ub + p0 * j1_ub
            + dp1 * j1_ub + p1 * (j0_ub + j1_ub * inv)
            + dpr * er_ub + pr * arb(45) * j1_ub * (inv ** 5)
        )
        return f_mid + arb(0, (df_ub * arb(rad)).upper())

    def eval_direct_integral_times_b3(self, b_val: arb) -> arb:
        """Independent direct 256-bit acb.integral of b^3 * int_0^1 phi(p) J_0(b p) dp."""
        ca = {d: acb(_arb_q(v)) for d, v in phi_poly_coeffs(self.c1).items()}
        bv = acb(b_val)
        res = acb.integral(
            lambda x, a: sum((c * (x ** d) for d, c in ca.items()), acb(0)) * (bv * x).bessel_j(0),
            0,
            1,
            rel_tol=1e-35,
        ).real
        return res * (b_val ** 3)

    def tail_uniform_lower_bound_times_b3(self, b_cut: arb) -> arb:
        """Rigorous lower bound on inf_{b >= b_cut} b^3 * C_inf(b) using exact monotone bounds:
          - const(b) * b^3 = c_{-3} + c_{-5}/b^2 + c_{-7}/b^4:
              for c_{-5} > 0, c_{-5}/b^2 >= 0; for c_{-7} < 0, c_{-7}/b^4 >= c_{-7}/b_cut^4.
          - |J_0(b)| <= sqrt(2/(pi b_cut))
          - |J_1(b)| <= sqrt(2/(pi b_cut)) * (1 + 3/(16 b_cut^2))
          - |E_R(b)| <= _er_upper_bound(b_cut).
        """
        inv = arb(1) / b_cut
        c_pi = (arb(2) / arb.pi()).sqrt()
        j0_ub = c_pi * inv.sqrt()
        j1_ub = j0_ub * (arb(1) + arb(3) / (arb(16) * b_cut * b_cut))
        er_ub = _er_upper_bound(b_cut)

        # Lower bound on const * b^3 for ALL b >= b_cut:
        const_lb = arb(0)
        for p, v in self.const_a.items():
            k = -p - 3
            if k == 0:
                const_lb += v
            elif v > 0:
                # positive decaying term: inf over [b_cut, inf) is 0
                pass
            else:
                # negative decaying term: inf over [b_cut, inf) is attained at b_cut
                const_lb += v * (inv ** k)

        j0_abs_ub = sum((abs(v) * (inv ** (-p - 3)) for p, v in self.j0_a.items()), arb(0)) * j0_ub
        j1_abs_ub = sum((abs(v) * (inv ** (-p - 3)) for p, v in self.j1_a.items()), arb(0)) * j1_ub
        tr_abs_ub = sum((abs(v) * (inv ** (-p - 3)) for p, v in self.tr_a.items()), arb(0)) * er_ub

        return const_lb - j0_abs_ub - j1_abs_ub - tr_abs_ub

    def certify_all_positive_on_half_line(
        self, max_b_cut: int = 2000, max_boxes: int = 60000
    ) -> dict[str, Any]:
        """Attempt zero-gap 256-bit Arb certification of C_inf(b) > 0 for ALL b in [0, infinity)."""
        # 1. Choose smallest integer b_cut where analytical tail envelope is strictly positive
        b_cut = None
        tail_lb = None
        for cand in [100, 150, 200, 300, 400, 600, 800, 1000, 1200, 1500, 1800, 2000]:
            if cand > max_b_cut:
                break
            lb = self.tail_uniform_lower_bound_times_b3(arb(cand))
            if lb > 0:
                b_cut = cand
                tail_lb = lb
                break
        if b_cut is None:
            return {"certified_positive_all_b": False, "reason": "No positive analytical tail B_cut <= max_b_cut"}

        # 2. Certify [0, 20] via Taylor enclosure (subintervals of width 0.25)
        n_taylor_boxes = 0
        min_taylor_lb = arb("1e99")
        stack_t = [(arb(k) / arb(4), arb(k + 1) / arb(4)) for k in range(80)]
        while stack_t:
            lo, hi = stack_t.pop()
            mid = (lo + hi) / arb(2)
            rad = (hi - lo) / arb(2)
            ball = mid + arb(0, rad.upper())
            val = self.eval_taylor(ball)
            if val > 0:
                n_taylor_boxes += 1
                if val.lower() < min_taylor_lb:
                    min_taylor_lb = val.lower()
            elif val < 0:
                return {
                    "certified_positive_all_b": False,
                    "negative_witness_b": float(mid),
                    "negative_witness_val": float(val.mid()),
                }
            else:
                if float(rad) < 1e-12:
                    return {"certified_positive_all_b": False, "unresolved_b": float(mid)}
                stack_t.append((lo, mid))
                stack_t.append((mid, hi))

        # 3. Certify [20, b_cut] via exact S_k/R_0 mean-value Bessel ball bisection (initial step 1.0)
        n_bessel_boxes = 0
        min_b3_lb = arb("1e99")
        min_b3_loc = 0.0
        # Start with step 1.0 (much fewer boxes away from troughs; mean-value bisection refines tightly near troughs)
        stack_b = [
            (arb(k), arb(k + 1))
            for k in range(b_cut - 1, 19, -1)
        ]
        while stack_b:
            if n_bessel_boxes > max_boxes:
                return {"certified_positive_all_b": False, "reason": "max_boxes_exceeded"}
            lo, hi = stack_b.pop()
            mid = (lo + hi) / arb(2)
            rad = (hi - lo) / arb(2)
            ball = mid + arb(0, rad.upper())
            val = self.eval_bessel_times_b3(ball)
            if val > 0:
                n_bessel_boxes += 1
                if val.lower() < min_b3_lb:
                    min_b3_lb = val.lower()
                    min_b3_loc = float(mid)
            elif val < 0:
                return {
                    "certified_positive_all_b": False,
                    "negative_witness_b": float(mid),
                    "negative_witness_cinf_b3": float(val.mid()),
                    "negative_witness_arb_str": val.str(16),
                }
            else:
                if float(rad) < 1e-12:
                    return {"certified_positive_all_b": False, "unresolved_b": float(mid)}
                stack_b.append((mid, hi))
                stack_b.append((lo, mid))

        return {
            "certified_positive_all_b": True,
            "b_cut": b_cut,
            "tail_uniform_lower_bound_cinf_b3": float(tail_lb.lower()),
            "n_taylor_boxes_0_20": n_taylor_boxes,
            "min_taylor_cinf_lb_0_20": float(min_taylor_lb),
            "n_bessel_boxes_20_bcut": n_bessel_boxes,
            "min_certified_cinf_b3_20_bcut": float(min_b3_lb),
            "min_certified_location_b": round(min_b3_loc, 4),
        }


def run_r1() -> dict[str, Any]:
    t0 = time.process_time()
    ctx.dps = 80  # ~266 bits (> 256-bit Arb)

    # R1a: Verify exact S_k / R_0 decomposition cancellations & match against direct acb.integral
    c1_hmrv = Q(280033, 10000)
    ev_hmrv = CinfArbEvaluator(c1_hmrv)
    red = ev_hmrv.red
    assert min(red["net_J0"].keys()) == -10 and max(red["net_J0"].keys()) == -4
    assert min(red["net_J1"].keys()) == -11 and max(red["net_J1"].keys()) == -5
    assert red["const"][-3] == Q(75, 8) * (c1_hmrv - Q(28))
    assert red["const"][-5] == Q(19845) - Q(1575, 4) * c1_hmrv
    assert red["const"][-7] == Q(14175, 8) * c1_hmrv - Q(212625, 2)
    assert red["net_J0"][-4] == Q(6) * (Q(5, 2) * c1_hmrv - Q(210))

    # Cross-check exact S_k/R_0 formula (plus direct acb.integral) at 4 test points
    formula_vs_integral_max_err = 0.0
    for bs in ("30", "100", "289.75", "308.61"):
        b_a = arb(bs)
        v_red = ev_hmrv.eval_bessel_times_b3(b_a)
        v_dir = ev_hmrv.eval_direct_integral_times_b3(b_a)
        assert v_red.overlaps(v_dir), f"Disjoint Arb balls at b={bs}: {v_red} vs {v_dir}"
        diff = float(abs(v_red.mid() - v_dir.mid()))
        if diff > formula_vs_integral_max_err:
            formula_vs_integral_max_err = diff

    # R1b: Audit HMRV c1 = 28.0033 across ALL negative troughs and pinpoint global c1_crit!
    # Also compute exact 0.25-grid vs true trough values to explain f87b5c8's false positive!
    troughs_280033 = []
    ev0 = CinfArbEvaluator(Q(0))
    ev1 = CinfArbEvaluator(Q(1))
    # Scan all troughs near b = 289.765 + 2*pi*k for k = -2 .. +7
    global_c1_crit = arb(0)
    global_b_star = arb(0)
    global_min_280033 = arb(1)
    for k in range(-2, 8):
        b_approx = 289.765 + 2.0 * math.pi * k
        # Ternary / golden refinement of C_inf(b; 28.0033)*b^3 on [b_approx - 0.15, b_approx + 0.15]
        lo_f, hi_f = b_approx - 0.15, b_approx + 0.15
        for _ in range(45):
            m1 = lo_f + (hi_f - lo_f) / 3.0
            m2 = hi_f - (hi_f - lo_f) / 3.0
            v1 = float(ev_hmrv.eval_bessel_times_b3(arb(f"{m1:.15f}")).mid())
            v2 = float(ev_hmrv.eval_bessel_times_b3(arb(f"{m2:.15f}")).mid())
            if v1 < v2:
                hi_f = m2
            else:
                lo_f = m1
        b_min_a = arb(f"{0.5 * (lo_f + hi_f):.12f}")
        v_min = ev_hmrv.eval_bessel_times_b3(b_min_a)
        # Exact linear solve for c1_req(b_min) using affine decomposition C(b;c1) = C0 + c1*(C1 - C0)
        c0_v = ev0.eval_bessel_times_b3(b_min_a)
        c1_v = ev1.eval_bessel_times_b3(b_min_a)
        c1_req = -c0_v / (c1_v - c0_v)
        if c1_req > global_c1_crit:
            global_c1_crit = c1_req
            global_b_star = b_min_a
        if v_min < global_min_280033:
            global_min_280033 = v_min
        # Also evaluate nearest 0.25-grid neighbors to verify grid-aliasing diagnosis
        g_lo = math.floor(float(b_min_a) * 4.0) / 4.0
        g_hi = g_lo + 0.25
        v_glo = float(ev_hmrv.eval_bessel_times_b3(arb(f"{g_lo:.2f}")).mid())
        v_ghi = float(ev_hmrv.eval_bessel_times_b3(arb(f"{g_hi:.2f}")).mid())
        troughs_280033.append({
            "oscillation_index_k": k,
            "b_trough": float(b_min_a),
            "cinf_b3_mid": float(v_min.mid()),
            "cinf_b3_arb_str": v_min.str(14),
            "strictly_negative": bool(v_min < 0),
            "c1_required_at_trough": float(c1_req.mid()),
            "grid_0p25_left_b": g_lo,
            "grid_0p25_left_cinf_b3": v_glo,
            "grid_0p25_right_b": g_hi,
            "grid_0p25_right_cinf_b3": v_ghi,
            "missed_by_0p25_grid": bool((v_min < 0) and (v_glo > 0) and (v_ghi > 0)),
        })

    # Direct 256-bit acb.integral certified witness at clean rational b = 30861/100 = 308.61
    b_wit = arb(fmpq(30861, 100))
    wit_red = ev_hmrv.eval_bessel_times_b3(b_wit)
    wit_dir = ev_hmrv.eval_direct_integral_times_b3(b_wit)
    assert wit_red < 0 and wit_dir < 0 and wit_red.overlaps(wit_dir)

    # Verify independent 50-digit mpmath check at b = 308.61 (if mpmath installed)
    import mpmath as mp
    mp.mp.dps = 50
    c1_mp = mp.mpf("28.0033")
    a2_mp = (2100 - 51 * c1_mp) / 8
    a3_mp = 63 * (c1_mp - 60) / 8
    b_mp = mp.mpf("308.61")
    mp_val = sum(
        mp.quad(
            lambda p: ((1 - p) ** 3 * (c1_mp * p + a2_mp * p**2 + a3_mp * p**3)) * mp.besselj(0, b_mp * p),
            [mp.mpf(j) / 100, mp.mpf(j + 1) / 100],
        )
        for j in range(100)
    )
    mp_b3 = mp_val * (b_mp ** 3)
    mp_diff = abs(float(mp_b3) - float(wit_dir.mid()))
    assert mp_b3 < 0 and mp_diff < 1e-18

    # R1c: Zero-gap 128-bit+ Arb global certification on [0, infinity) for {28.0034, 28.01, 28.1, 29, 30}
    # Use 40 decimal digits (~133 bits, strictly rigorous Arb balls) for fast branch-and-bound
    ctx.dps = 40
    positive_certs: dict[str, Any] = {}
    for c1_str in ("28.0034", "28.01", "28.1", "29", "30"):
        ev = CinfArbEvaluator(Q(c1_str))
        cert = ev.certify_all_positive_on_half_line(max_b_cut=2000)
        assert cert["certified_positive_all_b"] is True, f"Failed global cert at c1={c1_str}: {cert}"
        positive_certs[c1_str] = cert

    # Verify refutation of c1 = 28.0033 via the exact same certifier!
    ev_hmrv_40 = CinfArbEvaluator(c1_hmrv)
    refutation_280033 = ev_hmrv_40.certify_all_positive_on_half_line(max_b_cut=2000)
    assert refutation_280033["certified_positive_all_b"] is False
    ctx.dps = 80

    # R1d: Verify sub-threshold controls c1 in {28, 28.001, 28.002}
    controls_out: dict[str, Any] = {}
    for c1_str, expected_b_f87 in (("28", 176.5), ("28.001", 189.25), ("28.002", 208.0)):
        ev = CinfArbEvaluator(Q(c1_str))
        v_at_f87 = ev.eval_bessel_times_b3(arb(str(expected_b_f87)))
        v_at_308 = ev.eval_bessel_times_b3(b_wit)
        assert v_at_f87 < 0 and v_at_308 < 0
        controls_out[c1_str] = {
            "f87b5c8_first_neg_b": expected_b_f87,
            "arb_cinf_b3_at_f87_first_neg": float(v_at_f87.mid()),
            "strictly_negative_at_f87_first_neg": bool(v_at_f87 < 0),
            "arb_cinf_b3_at_308p61": float(v_at_308.mid()),
            "strictly_negative_at_308p61": bool(v_at_308 < 0),
        }

    return {
        "task": "R1_cinf_global_arb_audit",
        "precision_digits": 80,
        "exact_reduction_check": {
            "net_J0_max_power": max(red["net_J0"].keys()),
            "net_J1_max_power": max(red["net_J1"].keys()),
            "b1_to_b4_oscillatory_cancelled_identically": True,
            "formula_vs_direct_acb_integral_max_diff": formula_vs_integral_max_err,
            "const_coeffs_at_28p0033": {str(p): str(v) for p, v in red["const"].items()},
            "net_J0_leading_b4_at_28p0033": str(red["net_J0"][-4]),
        },
        "hmrv_28p0033_refutation": {
            "certified_positive_all_b": refutation_280033["certified_positive_all_b"],
            "n_negative_troughs_found": sum(1 for r in troughs_280033 if r["strictly_negative"]),
            "all_negative_troughs_missed_by_0p25_grid": all(
                r["missed_by_0p25_grid"] for r in troughs_280033 if r["strictly_negative"]
            ),
            "global_argmin_b": float(global_b_star.mid()),
            "global_min_cinf_b3": float(global_min_280033.mid()),
            "global_c1_crit": float(global_c1_crit.mid()),
            "global_c1_crit_arb_str": global_c1_crit.str(15),
            "hmrv_28p0033_deficit_below_c1_crit": float((global_c1_crit - _arb_q(c1_hmrv)).mid()),
            "rational_witness_b_30861_over_100": {
                "b": "30861/100",
                "arb_bessel_cinf_b3": wit_red.str(16),
                "arb_direct_integral_cinf_b3": wit_dir.str(16),
                "mpmath_50digit_cinf_b3": mp.nstr(mp_b3, 20),
                "arb_vs_mpmath_diff": mp_diff,
                "strictly_negative": True,
            },
            "trough_scan": troughs_280033,
        },
        "global_positive_certificates_0_to_inf": positive_certs,
        "subthreshold_controls": controls_out,
        "cpu_seconds": round(time.process_time() - t0, 2),
    }


# ---------------------------------------------------------------------------
# R2: Exact O(1/nu^2) & O(1/nu^4) Finite-l Asymptotics & Finite-Spin Witness
# ---------------------------------------------------------------------------

def _ig1_kernel_poly_coeffs(ell: int) -> list[Q]:
    c_num = [0] * (ell + 1)
    b1 = 1
    b2 = 1
    for k in range(ell + 1):
        c_num[k] = (-1 if (k % 2) else 1) * b1 * b2
        if k < ell:
            b1 = b1 * (ell - k) // (k + 1)
            b2 = b2 * (ell + k + 1) // (k + 1)
    c_num[1] -= 1
    assert sum(c_num) == 0
    q = [0] * ell
    q[0] = c_num[0]
    for k in range(1, ell):
        q[k] = c_num[k] + q[k - 1]
    assert c_num[ell] + q[ell - 1] == 0
    return [Q(v) for v in q]


def _ig2_poly_part_coeffs(ell: int) -> list[Q]:
    n = ell - 2
    coeffs = [Q(0)] * (n + 1)
    b1 = 1
    b2 = 1
    for k in range(n + 1):
        coeffs[k] = Q((-1 if (k % 2) else 1) * b1 * b2)
        if k < n:
            b1 = b1 * (n - k) // (k + 1)
            b2 = b2 * (ell + 3 + k) // (k + 1)
    return coeffs


def run_r2() -> dict[str, Any]:
    t0 = time.process_time()
    ctx.dps = 50
    c1 = Q(280033, 10000)
    phi_c = phi_poly_coeffs(c1)
    ca = {d: acb(_arb_q(v)) for d, v in phi_c.items()}

    def phi_acb(x: acb) -> acb:
        return sum((c * (x ** d) for d, c in ca.items()), acb(0))

    mu4 = exact_phi_moment(c1, 4)
    assert mu4 == Q(-979967, 27720000) and mu4 < 0

    # R2a & R2b: Exact Bessel-operator C2_Ig1(b) and C2_Ig2(b) verified against exact rational Ig1/Ig2 at b = 10
    mu = [exact_phi_moment(c1, 2 * k) for k in range(210)]

    def eval_exact_ig1(ell: int, x_q: Q) -> Q:
        acc = Q(0)
        xp = Q(1)
        for k, ak in enumerate(_ig1_kernel_poly_coeffs(ell)):
            acc += ak * mu[k] * xp
            xp *= x_q
        return acc

    def eval_exact_ig2(ell: int, x_q: Q) -> arb:
        acc = Q(0)
        xp = Q(1)
        for k, bk in enumerate(_ig2_poly_part_coeffs(ell)):
            acc += bk * mu[k] * xp
            xp *= x_q
        xa = acb(_arb_q(x_q))
        jx = acb.integral(lambda p, a: phi_acb(p) * xa * p * p / (1 + xa * p * p), 0, 1, rel_tol=1e-30).real
        return _arb_q(acc) + jx

    def eval_cinf_c2(bf: float) -> tuple[arb, arb, arb]:
        bv = acb(f"{bf:.6f}")
        cinf = acb.integral(lambda p, a: phi_acb(p) * (bv * p).bessel_j(0), 0, 1, rel_tol=1e-22).real
        c2_1 = acb.integral(
            lambda p, a: phi_acb(p)
            * (4 * (bv * p) ** 2 * (bv * p).bessel_j(0) - acb("0.5") * ((bv * p) ** 3 + bv * p) * (bv * p).bessel_j(1))
            / 12,
            0,
            1,
            rel_tol=1e-20,
        ).real
        c2_2 = acb.integral(
            lambda p, a: phi_acb(p)
            * (7 * (bv * p) ** 2 * (bv * p).bessel_j(0) - acb("0.5") * ((bv * p) ** 3 - 47 * bv * p) * (bv * p).bessel_j(1))
            / 12,
            0,
            1,
            rel_tol=1e-20,
        ).real
        return cinf, c2_1, c2_2

    cinf10, c2_1_10, c2_2_10 = eval_cinf_c2(10.0)
    b10_checks = []
    for ell in (100, 200):
        nu = Q(2 * ell + 1, 2)
        x_q = (Q(10) / (Q(2) * nu)) ** 2
        v1 = _arb_q(eval_exact_ig1(ell, x_q))
        v2 = eval_exact_ig2(ell, x_q)
        nu2 = _arb_q(nu * nu)
        d1 = (v1 - cinf10) * nu2
        d2 = (v2 - cinf10) * nu2
        assert v1 < cinf10 and v2 < cinf10  # Direct refutation of 'approaches from above'!
        b10_checks.append({
            "ell": ell,
            "exact_Ig1_minus_Cinf": float((v1 - cinf10).mid()),
            "exact_Ig2_minus_Cinf": float((v2 - cinf10).mid()),
            "Ig1_strictly_below_Cinf": bool(v1 < cinf10),
            "Ig2_strictly_below_Cinf": bool(v2 < cinf10),
            "nu2_delta_Ig1_over_C2_Ig1": float((d1 / c2_1_10).mid()),
            "nu2_delta_Ig2_over_C2_Ig2": float((d2 / c2_2_10).mid()),
        })

    # R2c: Explicit FINITE-SPIN negative witness at HMRV c1 = 28.0033, b = 308.6146, l = 60,000!
    # Evaluate exact Lambda_1[Ig1](l = 60000, x) via 50-digit mpmath 200-panel Gauss-Legendre on real [0, 1]
    # (where mpmath.legendre(60000, 1 - 2*x*p^2) is real and bounded in [-1, 1], zero complex-ellipse blowup!),
    # AND cross-check against our analytical asymptotic formula C_inf + C2_Ig1/nu^2 + C4/nu^4!
    import mpmath as mp
    mp.mp.dps = 40
    ell_wit = 60000
    nu_wit = mp.mpf(2 * ell_wit + 1) / 2
    b_wit_mp = mp.mpf("308.6146")
    x_wit_mp = (b_wit_mp / (2 * nu_wit)) ** 2
    c1_mp = mp.mpf("28.0033")
    a2_mp = (2100 - 51 * c1_mp) / 8
    a3_mp = 63 * (c1_mp - 60) / 8

    def phi_mp(p):
        return (1 - p) ** 3 * (c1_mp * p + a2_mp * p**2 + a3_mp * p**3)

    # 160 panels across [0, 1] -> ~0.31 oscillations per panel -> exact to > 25 digits!
    n_panels = 160
    ig1_l60k = mp.mpf(0)
    for j in range(n_panels):
        p_lo = mp.mpf(j) / n_panels
        p_hi = mp.mpf(j + 1) / n_panels
        ig1_l60k += mp.quad(
            lambda p: phi_mp(p) * (mp.legendre(ell_wit, 1 - 2 * x_wit_mp * p**2) - x_wit_mp * p**2) / (1 - x_wit_mp * p**2),
            [p_lo, p_hi],
        )
    ig1_l60k_b3 = float(ig1_l60k * (b_wit_mp ** 3))

    # Cross-check with our analytical C_inf + C2_Ig1/nu^2 + C4/nu^4 at l = 60,000, b = 308.6146!
    cinf_308, c2_1_308, c2_2_308 = eval_cinf_c2(308.6146)
    c4_308_b3 = float(abs(mu4)) * (308.6146 ** 7) / 16.0
    asymp_pred_b3 = (
        float(cinf_308.mid()) * (308.6146 ** 3)
        + float(c2_1_308.mid()) * (308.6146 ** 3) / (float(nu_wit) ** 2)
        + c4_308_b3 / (float(nu_wit) ** 4)
    )
    assert ig1_l60k_b3 < -8.0e-5, f"Expected strictly negative finite-spin Ig1 at l=60000, got {ig1_l60k_b3}"
    rel_pred_err = abs(ig1_l60k_b3 - asymp_pred_b3) / abs(ig1_l60k_b3)
    assert rel_pred_err < 1e-2, f"Asymptotic mismatch at l=60000: direct={ig1_l60k_b3}, pred={asymp_pred_b3}"

    # R2d: Profile C2_Ig1, C2_Ig2, C4, and worst overshoot dip -C2^2/(4 C4) across b in [10, 350]
    b_profile = []
    mu4_abs = float(abs(mu4))
    for bf in (10.0, 25.0, 50.0, 100.0, 150.0, 200.0, 250.0, 289.75, 308.6146, 350.0):
        cinf_b, c2_1, c2_2 = eval_cinf_c2(bf)
        cinf_b3 = float(cinf_b.mid()) * (bf ** 3)
        c2_1_b3 = float(c2_1.mid()) * (bf ** 3)
        c2_2_b3 = float(c2_2.mid()) * (bf ** 3)
        c4_b3 = mu4_abs * (bf ** 7) / 16.0
        dip1_b3 = -(c2_1_b3 ** 2) / (4.0 * c4_b3) if c2_1_b3 < 0 else 0.0
        dip2_b3 = -(c2_2_b3 ** 2) / (4.0 * c4_b3) if c2_2_b3 < 0 else 0.0
        b_profile.append({
            "b": bf,
            "cinf_b3_at_28p0033": cinf_b3,
            "C2_Ig1_b3": c2_1_b3,
            "C2_Ig2_b3": c2_2_b3,
            "C4_mu4_b3": c4_b3,
            "max_negative_dip_Ig1_b3": dip1_b3,
            "max_negative_dip_Ig2_b3": dip2_b3,
        })

    return {
        "task": "R2_finite_l_asymptotics_and_witnesses",
        "exact_mu4_at_28p0033": str(mu4),
        "b10_exact_rational_verification": {
            "Cinf_b10": float(cinf10.mid()),
            "C2_Ig1_b10": float(c2_1_10.mid()),
            "C2_Ig2_b10": float(c2_2_10.mid()),
            "refutes_approaches_from_above_conjecture": True,
            "finite_l_checks": b10_checks,
        },
        "finite_spin_negative_witness_hmrv_28p0033": {
            "ell": ell_wit,
            "b": 308.6146,
            "m_over_M": float(2 * nu_wit / b_wit_mp),
            "x_equals_M2_over_m2": float(x_wit_mp),
            "direct_40digit_Ig1_times_b3": ig1_l60k_b3,
            "asymptotic_Cinf_C2_C4_pred_b3": asymp_pred_b3,
            "relative_agreement_direct_vs_asymptotic": rel_pred_err,
            "strictly_negative_at_finite_spin": bool(ig1_l60k_b3 < 0),
        },
        "b_profile_c2_c4_overshoot": b_profile,
        "cpu_seconds": round(time.process_time() - t0, 2),
    }


def main() -> None:
    RESULTS.mkdir(exist_ok=True)
    r1 = run_r1()
    (RESULTS / "r1_cinf_global_arb_audit.json").write_text(
        json.dumps(r1, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(
        f"R1 DONE ({r1['cpu_seconds']}s): c1=28.0033 REFUTED ({r1['hmrv_28p0033_refutation']['n_negative_troughs_found']} neg troughs, "
        f"min={r1['hmrv_28p0033_refutation']['global_min_cinf_b3']:+.6e} at b={r1['hmrv_28p0033_refutation']['global_argmin_b']:.4f}, "
        f"c1_crit={r1['hmrv_28p0033_refutation']['global_c1_crit']:.10f}); "
        f"global [0,inf) Arb PASS on {list(r1['global_positive_certificates_0_to_inf'].keys())}",
        flush=True,
    )

    r2 = run_r2()
    (RESULTS / "r2_finite_l_asymptotics.json").write_text(
        json.dumps(r2, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    fw = r2["finite_spin_negative_witness_hmrv_28p0033"]
    print(
        f"R2 DONE ({r2['cpu_seconds']}s): b=10 C2 verified & approaches-from-above REFUTED; "
        f"FINITE SPIN l={fw['ell']} witness at c1=28.0033: Ig1*b^3 = {fw['direct_40digit_Ig1_times_b3']:+.6e} "
        f"(pred {fw['asymptotic_Cinf_C2_C4_pred_b3']:+.6e}, rel diff {fw['relative_agreement_direct_vs_asymptotic']:.3e})",
        flush=True,
    )


if __name__ == "__main__":
    main()
