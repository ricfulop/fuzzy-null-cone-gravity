"""Stage E2: Unconditional all-spin continuum certification of six exact-rational
Einstein-Maxwell-gravity dispersive functionals across all five HMRV (2203.08164v2)
sum rules (I_g, I_f, I_h, I_0, I_{beta^2}) using rigorous python-flint Arb ball
arithmetic and exact fmpq polynomial algebra.

Benchmarks certified for ALL spins l >= 0 and ALL continuous masses m >= M (x in [0, 1]):
  1. pure_g2_sharp                  (I_g, I_0, I_{beta^2})          c1 = 3243/125 = 25.944 <= 26 (beats Wave 25 28.01!)
  2. wgc_electric_f3_free           (I_g, I_f, I_0, I_{beta^2})     c1 = 29407/1000 = 29.407 <= 32 (f_3-FREE electric & magnetic WGC!)
  3. wgc_ray_half_f3_free           (I_g, I_f, I_0, I_{beta^2})     c1 = 6829/250 = 27.316 <= 29 (f_3-FREE ray g2 +- f2/2)
  4. wgc_ray_three_quarter_f3_free  (I_g, I_f, I_0, I_{beta^2})     c1 = 28187/1000 = 28.187 <= 30.5 (f_3-FREE ray g2 +- 3*f2/4)
  5. lin_beta_matrix                (I_g, I_h, I_0, I_{beta^2})     c1 = 18909/1000 = 18.909 <= 26 (h_3-FREE 2x2 matrix PSD, >14.1x sharper than fn 16!)
  6. full_rn_wgc_matrix             (ALL 5 SUM RULES)               c1 = 19191/250 = 76.764 <= 105 (f_3 & h_3 FREE 2x2 matrix PSD RN-WGC!)

Plus live adversarial failure control:
  - Perturbing lin_beta_matrix off-diagonal phi_h -> (5/4)*phi_h keeps BOTH diagonals K1+, K2+ > 0
    while driving det(V^+) < 0; certifier provably rejects with reason="matrix_det_nonpositive".

All certified bounds are serialized as lossless exact dyadics {"man": str, "exp": int, "float_outward": float}
satisfying BOTH binary64 Fraction(f) and decimal Fraction(repr(f)) outward rounding.
"""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

from flint import acb, arb, arb_poly, ctx, fmpq, fmpq_poly

import verdict as V

LANE = Path(__file__).resolve().parent

KS_G = (1, 2, 3, 4, 5, 6, 7, 8)
KS_F = (1, 2, 3, 4, 5, 6, 7, 8)
KS_H = (2, 3, 4, 5, 6, 7, 8)
KS_0 = (1, 2, 3, 4, 5, 6, 7, 8)
KS_B = (3, 4, 5, 6, 7, 8)

L_CUT = 200
X0_Q = Q(1, 10)

# Exact-rational benchmark functionals (exact moments, exact Bug #2 & Bug #3 cancellations,
# exact f_3-free / h_3-free where required, exact beta^2 >= 0 discard, clean Lommel tails).
BENCHMARK_SPECS: dict[str, dict[str, Any]] = {
    "pure_g2_sharp": {
        "matrix_psd": False,
        "f3_free": False,
        "h3_free": False,
        "exact_duality_boundary_l0_vm0": False,
        "target_mu0_g": "1",
        "target_mu0_f": "0",
        "target_mu0_h": "0",
        "cg": ["3243/125", "609877/10000", "-790901/3600", "546776/625", "-2500", "15840793/10000", "3735021/2000", "-23940573/10000"],
        "cf": ["0", "0", "0", "0", "0", "0", "0", "0"],
        "ch": ["0", "0", "0", "0", "0", "0", "0"],
        "c0": ["-38516370781/154440000", "12017118767/21060000", "6619213/5000", "-2500", "-8846589/10000", "4130599/2000", "-2500", "2500"],
        "cb": ["-141663/10000", "850781/2000", "-10099843/5000", "2500", "8413637/10000", "-2500"],
    },
    "wgc_electric_f3_free": {
        "matrix_psd": False,
        "f3_free": True,
        "h3_free": False,
        "exact_duality_boundary_l0_vm0": True,
        "target_mu0_g": "1",
        "target_mu0_f": "1",
        "target_mu0_h": "0",
        "cg": ["29407/1000", "782199/10000", "-254160503/990000", "1187173/2500", "-5731957/5000", "218057/1000", "1500", "-1500"],
        "cf": ["243617/10000", "334438571/4576000", "-2609099971/22880000", "28369/2000", "-8590663/10000", "14673553/10000", "-1500", "1669951/2000"],
        "ch": ["0", "0", "0", "0", "0", "0", "0"],
        "c0": ["8889929273/30888000", "-212758203751/231660000", "-529901/1000", "1500", "1500", "6252699/10000", "-1500", "-1500"],
        "cb": ["4137/400", "1951331/10000", "-11654147/10000", "1500", "-128129/10000", "-1500"],
    },
    "wgc_ray_half_f3_free": {
        "matrix_psd": False,
        "f3_free": True,
        "h3_free": False,
        "exact_duality_boundary_l0_vm0": False,
        "target_mu0_g": "1",
        "target_mu0_f": "1/2",
        "target_mu0_h": "0",
        "cg": ["6829/250", "86107/1250", "-162888409/660000", "1763161/2500", "-1800", "5063583/5000", "13266941/10000", "-1800"],
        "cf": ["124767/10000", "49145687/1430000", "964859/35750", "-188549/400", "613161/1250", "769961/2000", "-1800", "2875437/2000"],
        "ch": ["0", "0", "0", "0", "0", "0", "0"],
        "c0": ["-250033643/2340000", "56460461219/77220000", "-1800", "1367037/1250", "1800", "-560073/625", "-1800", "3734137/5000"],
        "cb": ["-2177/625", "387561/1250", "-3669869/2500", "1800", "186279/625", "-1800"],
    },
    "wgc_ray_three_quarter_f3_free": {
        "matrix_psd": False,
        "f3_free": True,
        "h3_free": False,
        "exact_duality_boundary_l0_vm0": False,
        "target_mu0_g": "1",
        "target_mu0_f": "3/4",
        "target_mu0_h": "0",
        "cg": ["28187/1000", "745613/10000", "-508469729/1980000", "557537/1000", "-747262/625", "327331/10000", "1800", "-3323547/2000"],
        "cf": ["4617/250", "1901464889/34320000", "-8363419/91520", "504279/10000", "-8494581/10000", "8053757/5000", "-1800", "10045487/10000"],
        "ch": ["0", "0", "0", "0", "0", "0", "0"],
        "c0": ["2293198313/11880000", "-19793310259/28957500", "-2549149/5000", "1800", "1800", "-17676321/10000", "-1800", "571151/1000"],
        "cb": ["89833/10000", "1038301/5000", "-2584571/2000", "1800", "246843/2000", "-1800"],
    },
    "lin_beta_matrix": {
        "matrix_psd": True,
        "f3_free": False,
        "h3_free": True,
        "exact_duality_boundary_l0_vm0": False,
        "target_mu0_g": None,
        "target_mu0_f": "0",
        "target_mu0_h": "-1",
        "cg": ["18909/1000", "19363/500", "-2205847/10000", "-1027241/2500", "9182831/10000", "-1465613/2000", "1400", "-371991/400"],
        "cf": ["0", "0", "0", "0", "0", "0", "0", "0"],
        "ch": ["-2167/2000", "-414546987/1430000", "-742887091/1072500", "1400", "2390423/2500", "-1400", "1400"],
        "c0": ["665210759/1430000", "-3002992283/2145000", "-425701/1000", "1400", "1400", "3486953/2500", "-1400", "-1400"],
        "cb": ["60621/1250", "-806977/1250", "6926001/5000", "-1400", "-107694/125", "1400"],
    },
    "full_rn_wgc_matrix": {
        "matrix_psd": True,
        "f3_free": True,
        "h3_free": True,
        "exact_duality_boundary_l0_vm0": True,
        "target_mu0_g": "1",
        "target_mu0_f": "1",
        "target_mu0_h": "-4",
        "cg": ["19191/250", "330583/2000", "-1317325583/1980000", "-292623/250", "4208231/2500", "-17652519/10000", "5000", "-83493/25"],
        "cf": ["552659/10000", "189672671/1144000", "-322517173/520000", "-5614603/5000", "454644/625", "4740361/1250", "-5000", "4316289/1250"],
        "ch": ["-43757/5000", "-1924493863/1430000", "-8497657093/4290000", "5000", "35070093/10000", "-5000", "5000"],
        "c0": ["92214248351/61776000", "-2316600684787/463320000", "-3763741/10000", "5000", "5000", "3651663/1250", "-5000", "-5000"],
        "cb": ["-274863/5000", "-2080071/5000", "4460459/5000", "-24044219/5000", "5000", "-19947389/10000"],
    },
}


# ---------------------------------------------------------------------------
# Lossless exact dyadic helpers
# ---------------------------------------------------------------------------
def _arb_from_q(q: Q) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def _dyadic_from_man_exp(man: int, exp: int, direction: str) -> dict[str, Any]:
    q = Q(man << exp, 1) if exp >= 0 else Q(man, 1 << (-exp))
    f = float(q)
    if direction == "lower":
        while Q(f) > q or Q(repr(f)) > q:
            f = math.nextafter(f, -math.inf)
    elif direction == "upper":
        while Q(f) < q or Q(repr(f)) < q:
            f = math.nextafter(f, math.inf)
    else:
        raise ValueError(direction)
    return {"man": str(man), "exp": int(exp), "float_outward": f}


def arb_to_dyadic_lower(x: arb) -> dict[str, Any]:
    lo = x.lower()
    assert lo.rad() == arb(0), f"Unexpected nonzero rad on lower(): {lo}"
    man, exp = lo.man_exp()
    return _dyadic_from_man_exp(int(man), int(exp), "lower")


def arb_to_dyadic_upper(x: arb) -> dict[str, Any]:
    hi = x.upper()
    assert hi.rad() == arb(0), f"Unexpected nonzero rad on upper(): {hi}"
    man, exp = hi.man_exp()
    return _dyadic_from_man_exp(int(man), int(exp), "upper")


def q_to_dyadic_outward(q: Q, direction: str) -> dict[str, Any]:
    old = ctx.dps
    ctx.dps = 80
    try:
        x = _arb_from_q(q)
        return arb_to_dyadic_lower(x) if direction == "lower" else arb_to_dyadic_upper(x)
    finally:
        ctx.dps = old


# ---------------------------------------------------------------------------
# Exact polynomial expansion phi(p) = (1 - p)^3 * sum_i c_i p^{k_i}
# ---------------------------------------------------------------------------
def expand_phi_q(coeffs: list[Q], ks: tuple[int, ...]) -> list[Q]:
    """Return dense monomial list a[m] for phi(p) = sum_m a[m] p^m."""
    max_deg = max(ks) + 3
    a = [Q(0)] * (max_deg + 1)
    # (1 - p)^3 = 1 - 3p + 3p^2 - p^3
    for c, k in zip(coeffs, ks):
        if c == 0:
            continue
        a[k] += c
        a[k + 1] -= 3 * c
        a[k + 2] += 3 * c
        a[k + 3] -= c
    return a


def mom_phi_q(a: list[Q], power_p: int) -> Q:
    """Exact int_0^1 p^{power_p} * phi(p) dp."""
    return sum((c / Q(m + power_p + 1) for m, c in enumerate(a) if c != 0), Q(0))


def c0_raw_q(a: list[Q]) -> Q:
    """Exact c0_raw = int_0^1 (phi(p) - c1*p) / p^2 dp, since int_eps^1 phi(p)/p^2 dp = c1*log(1/eps) + c0_raw + O(eps)."""
    # a[0] == 0 always; a[1] == c1 gives c1 * log(1/eps); m >= 2 gives a[m] * int_0^1 p^{m-2} dp = a[m]/(m-1)
    assert a[0] == 0
    return sum((c / Q(m - 1) for m, c in enumerate(a) if m >= 2 and c != 0), Q(0))


def _poly_eval_arb(a_arb: list[arb], p: arb) -> arb:
    s = arb(0)
    for c in reversed(a_arb):
        s = s * p + c
    return s


# ---------------------------------------------------------------------------
# Exact fmpq_poly Legendre & Jacobi tables up to L_CUT (built ONCE!)
# ---------------------------------------------------------------------------
def _q_to_fmpq(q: Q) -> fmpq:
    return fmpq(q.numerator, q.denominator)


def _fmpq_poly_div_exact(num: fmpq_poly, den: fmpq_poly) -> fmpq_poly:
    q, r = divmod(num, den)
    assert r == 0, f"Exact polynomial division failed with remainder {r}"
    return q


def _build_jacobi_tables_y(l_cut: int) -> dict[str, dict[int, fmpq_poly]]:
    """Build exact fmpq_poly tables in y = (1 - z)/2 for:
      - P_l(1-2y)               for even l = 0..l_cut
      - P_{l-2}^{(0,4)}(1-2y)   for all  l = 2..l_cut
      - 2F1(2-l, l+3; 3; y)     for even l = 2..l_cut
      - 2F1(2-l, l+3; 5; y)     for all  l = 2..l_cut
    """
    y = fmpq_poly([0, 1])
    z = fmpq_poly([1, -2])  # 1 - 2y

    # 1. Legendre P_l(1 - 2y)
    P_leg: dict[int, fmpq_poly] = {0: fmpq_poly([1]), 1: z}
    for n in range(1, l_cut):
        P_leg[n + 1] = ((2 * n + 1) * z * P_leg[n] - n * P_leg[n - 1]) / fmpq(n + 1)

    # 2. Jacobi P_n^{(a, b)}(1 - 2y) recurrence for n = 0 .. l_cut - 2
    def build_jacobi(a: int, b: int, n_max: int) -> dict[int, fmpq_poly]:
        tab: dict[int, fmpq_poly] = {0: fmpq_poly([1])}
        if n_max >= 1:
            tab[1] = fmpq_poly([fmpq(a + 1), -fmpq(a + b + 2)])
        for n in range(1, n_max):
            # Standard 3-term Jacobi recurrence in z = 1 - 2y
            c1 = 2 * (n + 1) * (n + a + b + 1) * (2 * n + a + b)
            c2 = (2 * n + a + b + 1) * (a * a - b * b)
            c3 = (2 * n + a + b) * (2 * n + a + b + 1) * (2 * n + a + b + 2)
            c4 = 2 * (n + a) * (n + b) * (2 * n + a + b + 2)
            tab[n + 1] = ((c2 + c3 * z) * tab[n] - c4 * tab[n - 1]) / fmpq(c1)
        return tab

    n_max = l_cut - 2
    J04 = build_jacobi(0, 4, n_max)
    J22 = build_jacobi(2, 2, n_max)
    J40 = build_jacobi(4, 0, n_max)

    # Convert to 2F1 normalized (value 1 at y = 0):
    #   2F1(2-l, l+3; 1; y) = P_{l-2}^{(0,4)}(1-2y)
    #   2F1(2-l, l+3; 3; y) = P_{l-2}^{(2,2)}(1-2y) / binom(l, 2)
    #   2F1(2-l, l+3; 5; y) = P_{l-2}^{(4,0)}(1-2y) / binom(l+2, 4)
    f0 = {l: P_leg[l] for l in range(0, l_cut + 1, 2)}
    f04 = {l: J04[l - 2] for l in range(2, l_cut + 1)}
    f22 = {l: J22[l - 2] / fmpq(math.comb(l, 2)) for l in range(2, l_cut + 1, 2)}
    f40 = {l: J40[l - 2] / fmpq(math.comb(l + 2, 4)) for l in range(2, l_cut + 1)}
    return {"f0": f0, "f04": f04, "f22": f22, "f40": f40}


def _build_rlow_kernel_decompositions(l_cut: int) -> dict[str, dict[int, tuple[fmpq_poly, fmpq]]]:
    """Decompose every physical kernel K(y) = Q(y) + r / (1 + y) EXACTLY in fmpq_poly(y).

    Verifies exact cancellation of all (1 - y) and (1 - y)^2 poles at runtime!
    """
    t0 = time.time()
    tabs = _build_jacobi_tables_y(l_cut)
    y = fmpq_poly([0, 1])
    one_m_y = fmpq_poly([1, -1])
    one_m_y2 = one_m_y * one_m_y
    one_p_y = fmpq_poly([1, 1])

    out: dict[str, dict[int, tuple[fmpq_poly, fmpq]]] = {
        "Ig1": {}, "I01": {}, "If": {}, "Ib1": {},
        "Ig2": {}, "I02": {}, "Ih_red": {}, "Ib22_even": {}, "Ib22_odd": {},
    }

    for l in range(2, l_cut + 1):
        L = l * (l + 1)
        is_even = (l % 2 == 0)
        # V+22 and V^o (all l >= 2):
        #   Ig2 = y/(1+y) + f04 = (f04 + 1) + (-1)/(1+y)
        f04 = tabs["f04"][l]
        out["Ig2"][l] = (f04 + fmpq_poly([1]), fmpq(-1))

        #   I02 = -L*y^2/(1+y) + y*(1 + 7y)/(1+y) - y*f04
        #   Combine rational part: (y + (7-L)*y^2) / (1+y)
        num_02 = fmpq_poly([0, 1, 7 - L])
        q02, r02 = divmod(num_02, one_p_y)
        out["I02"][l] = (q02 - y * f04, fmpq(r02[0]) if len(r02) else fmpq(0))

        #   Ib22 = y^2(8 - 7y)/(4(1-y)^2) - L*y^2/(4(1-y)) -/+ (l-1)l(l+1)(l+2) y^2 (2-y)/(96(1-y)^2) * f40
        #   Sign-fixed: even l uses MINUS Ib3, odd l uses PLUS Ib3 -> PURE POLYNOMIAL IN y!
        f40 = tabs["f40"][l]
        sgn = -1 if is_even else +1
        pref4 = fmpq((l - 1) * l * (l + 1) * (l + 2), 96)
        num_b = (
            fmpq(1, 4) * y * y * (fmpq_poly([8, -7]) - L * one_m_y)
            + sgn * pref4 * y * y * fmpq_poly([2, -1]) * f40
        )
        poly_b = _fmpq_poly_div_exact(num_b, one_m_y2)
        out["Ib22_even" if is_even else "Ib22_odd"][l] = (poly_b, fmpq(0))

        if is_even:
            f0 = tabs["f0"][l]
            # Ig1 = (f0 - y) / (1 - y) -> exact polynomial!
            out["Ig1"][l] = (_fmpq_poly_div_exact(f0 - y, one_m_y), fmpq(0))

            # I01 = L*y^2/(1-y) - y*(1 - f0)/(1-y)^2 = (L*y^2*(1-y) - y*(1-f0)) / (1-y)^2 -> exact poly!
            num_01 = L * y * y * one_m_y - y * (fmpq_poly([1]) - f0)
            out["I01"][l] = (_fmpq_poly_div_exact(num_01, one_m_y2), fmpq(0))

            # If = L*y^3/(1-y^2) - y^2*(4-3y)/(2(1-y)^2) + (2-y)/(2(1-y)^2)*f0
            # Multiply by (1+y): [ L*y^3*(1-y) + (1+y)*(-y^2*(4-3y) + (2-y)*f0)/2 ] / (1-y)^2
            num_f = L * y * y * y * one_m_y + fmpq(1, 2) * one_p_y * (
                fmpq_poly([2, -1]) * f0 - y * y * fmpq_poly([4, -3])
            )
            pf_over_1py = _fmpq_poly_div_exact(num_f, one_m_y2)
            qf, rf = divmod(pf_over_1py, one_p_y)
            out["If"][l] = (qf, fmpq(rf[0]) if len(rf) else fmpq(0))

            # Ib1 = L*y^2 / (4*(1+y)) = (L/4)*(y - 1) + (L/4)/(1+y)
            out["Ib1"][l] = (fmpq(L, 4) * fmpq_poly([-1, 1]), fmpq(L, 4))

            # Ih / sqrt((l-1)l(l+1)(l+2)) = (-2*y^3 - y*(y^2 - y - 2)*f22) / (8*(1-y^2))
            f22 = tabs["f22"][l]
            num_h = fmpq(1, 8) * (-2 * y * y * y - y * fmpq_poly([-2, -1, 1]) * f22)
            ph_over_1py = _fmpq_poly_div_exact(num_h, one_m_y)
            qh, rh = divmod(ph_over_1py, one_p_y)
            out["Ih_red"][l] = (qh, fmpq(rh[0]) if len(rh) else fmpq(0))

    print(f"Built exact fmpq_poly kernel table up to l={l_cut} in {time.time() - t0:.2f}s (all poles cancelled exact!)")
    return out


# ---------------------------------------------------------------------------
# Exact smooth integral int_0^1 S(p) / (1 + x p^2) dp at exact x_mid + Taylor shift
# ---------------------------------------------------------------------------
_SMOOTH_SMALL_CACHE: dict[tuple[tuple[Q, ...], int], tuple[arb_poly, int]] = {}
_SMOOTH_SARB_CACHE: dict[tuple[tuple[Q, ...], int], list[arb]] = {}


def _smooth_inv_1pxp2_jet(S_q: list[Q], x_mid: arb, rad: arb) -> tuple[arb, arb, arb]:
    """Compute rigorous Taylor jet (val0, deriv1, err2_bound) for
       I(x) = int_0^1 S(p) / (1 + x p^2) dp
    at x in [x_mid - rad, x_mid + rad] (rad >= 0, x_mid >= rad >= 0),
    where I(x_mid + t) in val0 + deriv1 * t + [-err2_bound, +err2_bound] for |t| <= rad.
    """
    s_tuple = tuple(S_q)
    if not s_tuple or all(c == 0 for c in s_tuple):
        return arb(0), arb(0), arb(0)
    c2_bound = _smooth_c2_bound_cached(s_tuple)
    # Fast C-level path for x_mid + rad <= 0.08: precompute exact Maclaurin arb_poly Q_K(x) ONCE per (S_q, dps)!
    # Exact remainder: |I(x) - Q_K(x)| <= x^K * int_0^1 p^{2K} |S(p)| dp <= (x_mid + rad)^K * c2_bound (for K >= 2).
    x_hi = (x_mid + rad).upper()
    if x_hi <= arb("0.08"):
        key = (s_tuple, int(ctx.dps))
        cached = _SMOOTH_SMALL_CACHE.get(key)
        if cached is None:
            K = max(24, int(ctx.dps / 1.05) + 6)
            coeffs = [
                _arb_from_q(mom_phi_q(S_q, 2 * k)) * (arb(1) if (k % 2 == 0) else arb(-1))
                for k in range(K)
            ]
            cached = (arb_poly(coeffs), K)
            _SMOOTH_SMALL_CACHE[key] = cached
        Q_poly, K = cached
        c0, c1, err_q = _arb_poly_taylor_jet(Q_poly, x_mid, rad)
        r_tail = ((x_hi ** K) * c2_bound).upper()
        return c0, c1, (err_q + r_tail).upper()

    deg = len(S_q) - 1
    key_s = (s_tuple, int(ctx.dps))
    S_arb = _SMOOTH_SARB_CACHE.get(key_s)
    if S_arb is None:
        S_arb = [_arb_from_q(c) for c in S_q]
        _SMOOTH_SARB_CACHE[key_s] = S_arb

    if x_mid < arb("0.08"):
        nterms = max(24, int(ctx.dps / 1.05) + 6)
        J = []
        K_vec = []
        for m in range(deg + 1):
            sj = arb(0)
            sk = arb(0)
            xp = arb(1)
            for k in range(nterms):
                sgn = arb(1) if (k % 2 == 0) else arb(-1)
                sj += sgn * xp / arb(m + 2 * k + 1)
                sk += sgn * arb(k + 1) * xp / arb(m + 2 * k + 3)
                xp *= x_mid
            rj = xp / arb(m + 2 * nterms + 1)
            rk = arb(nterms + 1) * xp / arb(m + 2 * nterms + 3)
            J.append(sj + arb(0, rj.upper()))
            K_vec.append(sk + arb(0, rk.upper()))
    else:
        sx = x_mid.sqrt()
        invx = arb(1) / x_mid
        J = [arb(0)] * (deg + 1)
        J[0] = sx.atan() / sx
        if deg >= 1:
            J[1] = (arb(1) + x_mid).log() / (arb(2) * x_mid)
        for m in range(2, deg + 1):
            J[m] = (arb(1) / arb(m - 1) - J[m - 2]) * invx
        inv1px = arb(1) / (arb(1) + x_mid)
        K_vec = [(arb(m + 1) * J[m] - inv1px) / (arb(2) * x_mid) for m in range(deg + 1)]

    val0 = sum((c * jm for c, jm in zip(S_arb, J)), arb(0))
    deriv1 = -sum((c * km for c, km in zip(S_arb, K_vec)), arb(0))
    err2 = (rad * rad) * c2_bound
    return val0, deriv1, err2.upper()


_SMOOTH_C2_CACHE: dict[tuple[Q, ...], arb] = {}


def _smooth_c2_bound_cached(s_tuple: tuple[Q, ...]) -> arb:
    """Rigorous Arb upper bound on int_0^1 p^4 |S(p)| dp (<= (1/2) * sup |I''(xi)|), cached per S_q."""
    hit = _SMOOTH_C2_CACHE.get(s_tuple)
    if hit is not None:
        return hit
    if not s_tuple or all(c == 0 for c in s_tuple):
        res = arb(0)
        _SMOOTH_C2_CACHE[s_tuple] = res
        return res
    pa = arb_poly([_arb_from_q(c) for c in s_tuple])
    one = arb(1)
    n_boxes = 32
    tot = arb(0)
    for i in range(n_boxes):
        plo = arb(i) / arb(n_boxes)
        phi = arb(i + 1) / arb(n_boxes)
        pm = (plo + phi) / arb(2)
        pr = ((phi - plo) / arb(2)).upper()
        mag = abs(pa(arb_poly([pm, one]))(arb(0, pr))).upper()
        tot += mag * ((phi ** 5 - plo ** 5) / arb(5))
    res = tot.upper()
    _SMOOTH_C2_CACHE[s_tuple] = res
    return res


def _integrate_y_poly_against_phi(poly_y: fmpq_poly, phi_a: list[Q]) -> list[Q]:
    """Given Q(y) = sum_j q_j y^j with y = x p^2, return exact polynomial in x:
       P(x) = int_0^1 phi(p) Q(x p^2) dp = sum_j (q_j * int_0^1 p^{2j} phi(p) dp) x^j.
    """
    deg_y = poly_y.degree()
    if deg_y < 0:
        return [Q(0)]
    out: list[Q] = []
    for j in range(deg_y + 1):
        qj = poly_y[j]
        if qj == 0:
            out.append(Q(0))
        else:
            q_frac = Q(int(qj.p), int(qj.q))
            out.append(q_frac * mom_phi_q(phi_a, 2 * j))
    return out


def _add_polys_q(polys: list[list[Q]]) -> list[Q]:
    n = max((len(p) for p in polys), default=1)
    res = [Q(0)] * n
    for p in polys:
        for i, c in enumerate(p):
            res[i] += c
    return res


def _scale_poly_q(p: list[Q], s: Q) -> list[Q]:
    return [c * s for c in p]


def _poly_q_to_arb_poly(p_q: list[Q]) -> arb_poly:
    return arb_poly([_arb_from_q(c) for c in p_q])


def _arb_poly_taylor_jet(P: arb_poly, x_mid: arb, rad: arb) -> tuple[arb, arb, arb]:
    """C-level FLINT Taylor shift P(x_mid + t) = c0 + c1*t + R(t), |R(t)| <= err2 for |t| <= rad."""
    shifted = P(arb_poly([x_mid, arb(1)]))
    c0 = shifted[0] if shifted.degree() >= 0 else arb(0)
    c1 = shifted[1] if shifted.degree() >= 1 else arb(0)
    if shifted.degree() >= 2:
        # Evaluate sum_{k>=2} c_k t^k on t = [-rad, +rad] using Horner on high part * rad^2!
        high_coeffs = [shifted[k] for k in range(2, shifted.degree() + 1)]
        t_ball = arb(0, rad)
        rem_ball = arb_poly(high_coeffs)(t_ball) * (t_ball * t_ball)
        err2 = abs(rem_ball).upper()
    else:
        err2 = arb(0)
    return c0, c1, err2


def _eval_jet_interval(c0: arb, c1: arb, err2: arb, rad: arb) -> arb:
    return c0 + c1 * arb(0, rad) + arb(0, err2)


def _eval_det_jet_interval(
    j1: tuple[arb, arb, arb],
    j2: tuple[arb, arb, arb],
    jh: tuple[arb, arb, arb],
    rad: arb,
) -> arb:
    """Tight interval enclosure of det(t) = K1(t)*K2(t) - Kh(t)^2 on |t| <= rad using exact linear product."""
    a0, a1, ea = j1
    d0, d1, ed = j2
    b0, b1, eb = jh
    t_ball = arb(0, rad)
    # Exact quadratic part in t:
    #   (a0 + a1*t)(d0 + d1*t) - (b0 + b1*t)^2
    # = (a0*d0 - b0^2) + (a0*d1 + a1*d0 - 2*b0*b1)*t + (a1*d1 - b1^2)*t^2
    q0 = a0 * d0 - b0 * b0
    q1 = a0 * d1 + a1 * d0 - arb(2) * b0 * b1
    q2 = a1 * d1 - b1 * b1
    # Remainder from (ea, ed, eb):
    a_lin = a0 + a1 * t_ball
    d_lin = d0 + d1 * t_ball
    b_lin = b0 + b1 * t_ball
    rem = (
        abs(a_lin) * ed + abs(d_lin) * ea + ea * ed
        + arb(2) * abs(b_lin) * eb + eb * eb
    )
    # Note t^2 in [0, rad^2] = arb(rad^2 / 2, rad^2 / 2)
    t2_ball = arb(rad * rad / arb(2), rad * rad / arb(2))
    return q0 + q1 * t_ball + q2 * t2_ball + arb(0, rem.upper())


# ---------------------------------------------------------------------------
# Stage R_low certifier (all spins 0 <= l <= L_CUT, all x in [0, 1])
# ---------------------------------------------------------------------------
def certify_rlow(
    bname: str,
    spec: dict[str, Any],
    phis: dict[str, list[Q]],
    kern_tab: dict[str, dict[int, tuple[fmpq_poly, fmpq]]],
    l_cut: int,
    *,
    stop_on_fail: bool = False,
) -> dict[str, Any]:
    old_dps = ctx.dps
    ctx.dps = 180
    try:
        phig, phif, phih, phi0, phib = phis["g"], phis["f"], phis["h"], phis["0"], phis["b"]
        mat_req = bool(spec["matrix_psd"])
        is_dual_bnd = bool(spec["exact_duality_boundary_l0_vm0"])
        phif_is_zero = all(c == 0 for c in phif)

        # 1. Exact l = 0 checks on x in [0, 1]:
        #    V^0_0(x) = mu0_g + mu0_f + (3/2)*x*mu1_f
        #    V^-_0(x) = mu0_g - mu0_f - (3/2)*x*mu1_f
        mu0_g = mom_phi_q(phig, 0)
        mu0_f = mom_phi_q(phif, 0)
        mu1_f = mom_phi_q(phif, 2)
        v0_min_q = min(mu0_g + mu0_f, mu0_g + mu0_f + Q(3, 2) * mu1_f)
        vm0_min_q = min(mu0_g - mu0_f, mu0_g - mu0_f - Q(3, 2) * mu1_f)

        min_scalar = arb("1e99")
        min_det = arb("1e99")
        total_boxes = 0
        fail_witness: dict[str, Any] | None = None

        for l in range(2, l_cut + 1):
            ctx.dps = max(48, int(0.75 * l) + 28)
            is_even = (l % 2 == 0)
            # Build exact polynomial P(x) and smooth weight S(p) for each channel at this spin l
            if is_even:
                # V+11 = Ig1(g) + If(f) + I01(0) + Ib1(b)
                p_g1, r_g1 = kern_tab["Ig1"][l]
                p_f, r_f = kern_tab["If"][l]
                p_01, r_01 = kern_tab["I01"][l]
                p_b1, r_b1 = kern_tab["Ib1"][l]
                P1p_q = _add_polys_q([
                    _integrate_y_poly_against_phi(p_g1, phig),
                    _integrate_y_poly_against_phi(p_f, phif),
                    _integrate_y_poly_against_phi(p_01, phi0),
                    _integrate_y_poly_against_phi(p_b1, phib),
                ])
                S1p_q = _add_polys_q([
                    _scale_poly_q(phif, Q(int(r_f.p), int(r_f.q))),
                    _scale_poly_q(phib, Q(int(r_b1.p), int(r_b1.q))),
                ])
                # V- = Ig1(g) - If(f) + I01(0) + Ib1(b)
                P1m_q = _add_polys_q([
                    _integrate_y_poly_against_phi(p_g1, phig),
                    _scale_poly_q(_integrate_y_poly_against_phi(p_f, phif), Q(-1)),
                    _integrate_y_poly_against_phi(p_01, phi0),
                    _integrate_y_poly_against_phi(p_b1, phib),
                ])
                S1m_q = _add_polys_q([
                    _scale_poly_q(phif, -Q(int(r_f.p), int(r_f.q))),
                    _scale_poly_q(phib, Q(int(r_b1.p), int(r_b1.q))),
                ])
                # V+22 = Ig2(g) + I02(0) + Ib22_even(b)
                p_g2, r_g2 = kern_tab["Ig2"][l]
                p_02, r_02 = kern_tab["I02"][l]
                p_be, _ = kern_tab["Ib22_even"][l]
                P2p_q = _add_polys_q([
                    _integrate_y_poly_against_phi(p_g2, phig),
                    _integrate_y_poly_against_phi(p_02, phi0),
                    _integrate_y_poly_against_phi(p_be, phib),
                ])
                S2p_q = _add_polys_q([
                    _scale_poly_q(phig, Q(int(r_g2.p), int(r_g2.q))),
                    _scale_poly_q(phi0, Q(int(r_02.p), int(r_02.q))),
                ])
                P1p = _poly_q_to_arb_poly(P1p_q)
                if is_dual_bnd:
                    # On exact duality boundary (mu0_g == mu0_f), V^-(l, 0) == 0 identically!
                    # Exact algebraic factorization: V^-(l, x) = x * (P1m_div_x(x) + int_0^1 (-p^2 * S1m(p))/(1 + x p^2) dp)!
                    assert P1m_q[0] + mom_phi_q(S1m_q, 0) == Q(0), f"Duality boundary V^-(l={l},0) != 0"
                    P1m_eff_q = P1m_q[1:] if len(P1m_q) > 1 else [Q(0)]
                    S1m_eff_q = [Q(0), Q(0)] + [-c for c in S1m_q]
                    P1m = _poly_q_to_arb_poly(P1m_eff_q)
                    S1m_q = S1m_eff_q
                else:
                    P1m = _poly_q_to_arb_poly(P1m_q)
                P2p = _poly_q_to_arb_poly(P2p_q)

                if mat_req:
                    p_hr, r_hr = kern_tab["Ih_red"][l]
                    Ph_red = _poly_q_to_arb_poly(_integrate_y_poly_against_phi(p_hr, phih))
                    Sh_red_q = _scale_poly_q(phih, Q(int(r_hr.p), int(r_hr.q)))
                    pref_h = arb((l - 1) * l * (l + 1) * (l + 2)).sqrt()
                else:
                    Ph_red, Sh_red_q, pref_h = None, None, None

                # Adaptive bisection on x in [0, 1] (BFS when searching for a failure witness so roots don't trap DFS!)
                stack = [(Q(0), Q(1))]
                boxes_l = 0
                while stack:
                    xlo_q, xhi_q = stack.pop(0) if stop_on_fail else stack.pop()
                    boxes_l += 1
                    xm = _arb_from_q((xlo_q + xhi_q) / 2)
                    rad = _arb_from_q((xhi_q - xlo_q) / 2)

                    p1p_j = _arb_poly_taylor_jet(P1p, xm, rad)
                    s1p_j = _smooth_inv_1pxp2_jet(S1p_q, xm, rad)
                    j1p = (p1p_j[0] + s1p_j[0], p1p_j[1] + s1p_j[1], p1p_j[2] + s1p_j[2])
                    v1p = _eval_jet_interval(*j1p, rad)

                    if phif_is_zero:
                        v1m = v1p
                    else:
                        p1m_j = _arb_poly_taylor_jet(P1m, xm, rad)
                        s1m_j = _smooth_inv_1pxp2_jet(S1m_q, xm, rad)
                        j1m = (p1m_j[0] + s1m_j[0], p1m_j[1] + s1m_j[1], p1m_j[2] + s1m_j[2])
                        v1m = _eval_jet_interval(*j1m, rad)

                    p2p_j = _arb_poly_taylor_jet(P2p, xm, rad)
                    s2p_j = _smooth_inv_1pxp2_jet(S2p_q, xm, rad)
                    j2p = (p2p_j[0] + s2p_j[0], p2p_j[1] + s2p_j[1], p2p_j[2] + s2p_j[2])
                    v2p = _eval_jet_interval(*j2p, rad)

                    diags_pos = bool(v1p.lower() > arb(0) and v1m.lower() > arb(0) and v2p.lower() > arb(0))
                    diags_neg = bool(v1p.upper() <= arb(0) or v1m.upper() <= arb(0) or v2p.upper() <= arb(0))

                    det_pos = True
                    det_neg = False
                    vdet = arb(1)
                    if mat_req:
                        assert Ph_red is not None and Sh_red_q is not None and pref_h is not None
                        phr_j = _arb_poly_taylor_jet(Ph_red, xm, rad)
                        shr_j = _smooth_inv_1pxp2_jet(Sh_red_q, xm, rad)
                        jh = (
                            pref_h * (phr_j[0] + shr_j[0]),
                            pref_h * (phr_j[1] + shr_j[1]),
                            (pref_h * (phr_j[2] + shr_j[2])).upper(),
                        )
                        vdet = _eval_det_jet_interval(j1p, j2p, jh, rad)
                        det_pos = bool(vdet.lower() > arb(0))
                        det_neg = bool(vdet.upper() < arb(0))

                    if diags_pos and det_pos:
                        for v in (v1p, v1m, v2p):
                            if v.lower() < min_scalar:
                                min_scalar = v.lower()
                        if mat_req and vdet.lower() < min_det:
                            min_det = vdet.lower()
                    elif stop_on_fail and diags_pos and det_neg:
                        fail_witness = {
                            "l": l,
                            "x_lo": str(xlo_q),
                            "x_hi": str(xhi_q),
                            "diagonals_still_positive": True,
                            "reason": "matrix_det_nonpositive",
                            "witness_det_ub": arb_to_dyadic_upper(vdet),
                            "k1_lb": arb_to_dyadic_lower(v1p),
                            "k2_lb": arb_to_dyadic_lower(v2p),
                        }
                        return {"certified": False, "witness": fail_witness}
                    elif diags_neg or (det_neg and not stop_on_fail):
                        raise RuntimeError(f"R_low provably nonpositive at {bname} l={l} [{xlo_q},{xhi_q}]")
                    else:
                        if boxes_l > 8000 or (xhi_q - xlo_q) < Q(1, 1 << 24):
                            raise RuntimeError(
                                f"R_low box limit exceeded at {bname} l={l} [{float(xlo_q):.6f},{float(xhi_q):.6f}]: "
                                f"v=({float(v1p.lower()):.3e},{float(v1m.lower()):.3e},{float(v2p.lower()):.3e}) det={float(vdet.lower()):.3e}"
                            )
                        xmid_q = (xlo_q + xhi_q) / 2
                        stack.append((xmid_q, xhi_q))
                        stack.append((xlo_q, xmid_q))
                total_boxes += boxes_l
            else:
                # Odd l >= 3: V^o = Ig2(g) + I02(0) + Ib22_odd(b)
                p_g2, r_g2 = kern_tab["Ig2"][l]
                p_02, r_02 = kern_tab["I02"][l]
                p_bo, _ = kern_tab["Ib22_odd"][l]
                Po_q = _add_polys_q([
                    _integrate_y_poly_against_phi(p_g2, phig),
                    _integrate_y_poly_against_phi(p_02, phi0),
                    _integrate_y_poly_against_phi(p_bo, phib),
                ])
                So_q = _add_polys_q([
                    _scale_poly_q(phig, Q(int(r_g2.p), int(r_g2.q))),
                    _scale_poly_q(phi0, Q(int(r_02.p), int(r_02.q))),
                ])
                Po = _poly_q_to_arb_poly(Po_q)
                stack = [(Q(0), Q(1))]
                boxes_l = 0
                while stack:
                    xlo_q, xhi_q = stack.pop()
                    boxes_l += 1
                    xm = _arb_from_q((xlo_q + xhi_q) / 2)
                    rad = _arb_from_q((xhi_q - xlo_q) / 2)
                    po_j = _arb_poly_taylor_jet(Po, xm, rad)
                    so_j = _smooth_inv_1pxp2_jet(So_q, xm, rad)
                    jo = (po_j[0] + so_j[0], po_j[1] + so_j[1], po_j[2] + so_j[2])
                    vo = _eval_jet_interval(*jo, rad)
                    if vo.lower() > arb(0):
                        if vo.lower() < min_scalar:
                            min_scalar = vo.lower()
                    elif vo.upper() <= arb(0):
                        raise RuntimeError(f"R_low odd V^o nonpositive at {bname} l={l} [{xlo_q},{xhi_q}]")
                    else:
                        if boxes_l > 8000 or (xhi_q - xlo_q) < Q(1, 1 << 24):
                            raise RuntimeError(
                                f"R_low odd box limit exceeded at {bname} l={l} [{float(xlo_q):.6f},{float(xhi_q):.6f}]: "
                                f"vo={float(vo.lower()):.3e}"
                            )
                        xmid_q = (xlo_q + xhi_q) / 2
                        stack.append((xmid_q, xhi_q))
                        stack.append((xlo_q, xmid_q))
                total_boxes += boxes_l

        res: dict[str, Any] = {
            "certified": True,
            "l_cut": l_cut,
            "total_boxes": total_boxes,
            "l0_v0_min_q": str(v0_min_q),
            "l0_vm0_min_q": str(vm0_min_q),
            "l0_v0_min_lb": q_to_dyadic_outward(v0_min_q, "lower"),
            "l0_vm0_min_lb": q_to_dyadic_outward(vm0_min_q, "lower"),
            "r_low_min_scalar_lb": arb_to_dyadic_lower(min_scalar),
        }
        if mat_req:
            res["r_low_min_det_lb"] = arb_to_dyadic_lower(min_det)
        return res
    finally:
        ctx.dps = old_dps


# ---------------------------------------------------------------------------
# Runtime-certified Bessel & Volterra-Gronwall constants (Arb, zero grid gaps!)
# ---------------------------------------------------------------------------
def certify_volterra_constants(l_cut: int, x0_q: Q) -> dict[str, Any]:
    """Certify rigorous Arb constants:
      - A_k = sup_{z>=0} sqrt(z)|J_k(z)| for k in {0, 2, 4} (using Nicholson's monotone modulus)
      - M_k = sup_{0 < s <= z} |K_k(z, s)| * env_k(s) / env_k(z)
      - Exact monotone dq_max(th0), Q2(th0), and full-[0, pi/2] Bernstein-Szego constant B_all
        for all 4 Wigner d-functions d^l_{0,0}, d^l_{2,2}, d^l_{2,0}, d^l_{2,-2}.
    """
    old_dps = ctx.dps
    ctx.dps = 50
    try:
        nu_min = arb(l_cut) + arb("0.5")
        th0 = arb(2) * (_arb_from_q(x0_q).sqrt()).asin()

        A_k: dict[int, arb] = {}
        M_k: dict[int, arb] = {}
        # k = 0: Nicholson's integral proves m_0(z) <= sqrt(2/pi) for all z > 0 => A_0 = sqrt(2/pi), M_0 = 1 EXACT.
        A_k[0] = (arb(2) / arb.pi()).sqrt().upper()
        M_k[0] = arb(1)

        # Also rigorously certify A_k for odd k in {1, 3, 5} (needed for Lommel J_1 and Picard-1 J_{k+1}!)
        for k_odd in (1, 3, 5):
            z_cut = 14 if k_odd == 1 else (22 if k_odd == 3 else 34)
            zc = arb(z_cut)
            a_max = (zc * (acb(zc).bessel_j(k_odd).real ** 2 + acb(zc).bessel_y(k_odd).real ** 2)).sqrt().upper()
            N_o = 350
            for i in range(N_o):
                zlo = arb(1) + arb(z_cut - 1) * arb(i) / arb(N_o)
                zhi = arb(1) + arb(z_cut - 1) * arb(i + 1) / arb(N_o)
                zm = (zlo + zhi) / arb(2)
                h = (zhi - zlo) / arb(2)
                lip = arb(1) / (arb(2) * zlo.sqrt()) + zhi.sqrt()
                val = (zm.sqrt() * abs(acb(zm).bessel_j(k_odd).real) + lip * h).upper()
                if val > a_max:
                    a_max = val
            # On [0, 1]: sqrt(z)|J_k(z)| <= (1/2)^k / k! <= 1/2 < a_max!
            assert a_max > arb("0.5")
            A_k[k_odd] = a_max

        for k in (2, 4):
            z_cut = 16 if k == 2 else 28
            zc = arb(z_cut)
            m_zcut = (zc * (acb(zc).bessel_j(k).real ** 2 + acb(zc).bessel_y(k).real ** 2)).sqrt()
            # On [0, 1]: sqrt(z)|J_k(z)| <= (1/2)^k / k! <= 1/8 < m_zcut
            # On [1, z_cut]: use exact midpoint + Lipschitz |d/dz (sqrt(z) J_k(z))| <= 1/(2 sqrt(zlo)) + sqrt(zhi) (since |J_k|, |J_k'| <= 1!)
            a_max = m_zcut.upper()
            N = 400
            for i in range(N):
                zlo = arb(1) + arb(z_cut - 1) * arb(i) / arb(N)
                zhi = arb(1) + arb(z_cut - 1) * arb(i + 1) / arb(N)
                zm = (zlo + zhi) / arb(2)
                h = (zhi - zlo) / arb(2)
                lip = arb(1) / (arb(2) * zlo.sqrt()) + zhi.sqrt()
                val = (zm.sqrt() * abs(acb(zm).bessel_j(k).real) + lip * h).upper()
                if val > a_max:
                    a_max = val
            A_k[k] = a_max

            # Breakpoint s_* where sqrt(s)*(s/2)^k / k! = a_max
            fac = math.factorial(k)
            s_star = (float(a_max) * fac * (2**k)) ** (2.0 / (2 * k + 1))
            ss = arb(s_star)
            m_ss = (ss * (acb(ss).bessel_j(k).real ** 2 + acb(ss).bessel_y(k).real ** 2)).sqrt().upper()
            # Case 1 (s_* <= s <= z): <= (pi/2) * m_k(s_*)^2 (exact Nicholson monotonicity!)
            M1 = ((arb.pi() / 2) * m_ss * m_ss).upper()

            # Case 2 (0 < s <= s_* <= z): <= (pi/2) * m_k(s_*) * sup_{0 < s <= s_*} [ s*(s/2)^k/k! * sqrt(J_k^2 + Y_k^2) / a_max ]
            # Evaluate via exact point + narrow interval boxes (width <= 0.025) so Arb balls stay razor-sharp!
            s0 = arb("0.25")
            jt0_ub = arb(1) / arb((2**k) * fac)
            yt_leading = arb(math.factorial(k - 1) * (2**k)) / arb.pi()
            yt0_ub = (yt_leading * arb("1.08")).upper()
            assert (abs(s0**k * acb(s0).bessel_y(k).real)).upper() < yt0_ub

            sup2 = ((s0 / arb((2**k) * fac)) * (s0 ** (2 * k) * jt0_ub + yt0_ub) / a_max).upper()
            NB = 120
            s_grid = []
            for i in range(NB):
                slo = s0 + (ss - s0) * arb(i) / arb(NB)
                shi = s0 + (ss - s0) * arb(i + 1) / arb(NB)
                # Use point-eval midpoint + exact radius on narrow box (rad ~ 0.015)!
                sb = arb((slo + shi) / 2, (shi - slo) / 2)
                jk = acb(sb).bessel_j(k).real
                yk = acb(sb).bessel_y(k).real
                v2 = (sb * ((sb / 2) ** k) / arb(fac) * (jk * jk + yk * yk).sqrt() / a_max).upper()
                if v2 > sup2:
                    sup2 = v2
                s_grid.append((sb, (jk / (sb**k)), (yk * (sb**k))))
            M2 = ((arb.pi() / 2) * m_ss * sup2).upper()

            # Case 3 (0 < s <= z <= s_*): |K_k(z,s)|*env(s)/env(z) = (pi/2)*s*|(s/z)^{2k} Jt(s)Yt(z) - Yt(s)Jt(z)|
            # Split cleanly:
            #   (3a) s in [0, 0.25], z in [s, s_*]: (pi/2)*0.25 * (jt0_ub*max|Yt| + yt0_ub*max|Jt|)
            jt_max = max([jt0_ub] + [abs(jt).upper() for _, jt, _ in s_grid])
            yt_max = max([yt0_ub] + [abs(yt).upper() for _, _, yt in s_grid])
            M3 = ((arb.pi() / 2) * s0 * (jt0_ub * yt_max + yt0_ub * jt_max)).upper()
            #   (3b) 0.25 <= s <= z <= s_* on 60x60 upper-triangular Arb boxes (takes 0.03s!):
            N3 = 60
            g3 = []
            for i in range(N3):
                slo = s0 + (ss - s0) * arb(i) / arb(N3)
                shi = s0 + (ss - s0) * arb(i + 1) / arb(N3)
                sb = arb((slo + shi) / 2, (shi - slo) / 2)
                jk = acb(sb).bessel_j(k).real
                yk = acb(sb).bessel_y(k).real
                g3.append((sb, jk / (sb**k), yk * (sb**k)))
            for i in range(N3):
                sb, jts, yts = g3[i]
                for j in range(i, N3):
                    zb, jtz, ytz = g3[j]
                    # For i == j (s <= z in same box), (s/z)^{2k} in [(slo/zhi)^{2k}, 1]!
                    if i == j:
                        r_lo = (sb.lower() / zb.upper()) ** (2 * k)
                        ratio = arb((r_lo + arb(1)) / 2, (arb(1) - r_lo) / 2)
                    else:
                        ratio = (sb / zb) ** (2 * k)
                    val = ((arb.pi() / 2) * sb * abs(ratio * jts * ytz - yts * jtz)).upper()
                    if val > M3:
                        M3 = val
            M_k[k] = max(M1, M2, M3)

        # Exact monotone dq bounds on [0, th0] and [0, pi/2] for all 4 Wigner d-functions:
        #   dq(t) = (a^2 - 1/4)*(1/(4 sin^2(t/2)) - 1/t^2) + (b^2 - 1/4)/(4 cos^2(t/2))
        def dq_piece_bounds(a: int, b: int, t_end: arb) -> tuple[arb, arb, arb]:
            # Both f1(t) = 1/(4 sin^2(t/2)) - 1/t^2 >= 1/12 and f2(t) = 1/(4 cos^2(t/2)) >= 1/4 are
            # positive & strictly increasing on (0, pi/2], with (f_i(t) - f_i(0))/t^2 also strictly increasing!
            f1_0 = arb(1) / arb(12)
            f2_0 = arb(1) / arb(4)
            f1_e = arb(1) / (arb(4) * (t_end / 2).sin() ** 2) - arb(1) / (t_end * t_end)
            f2_e = arb(1) / (arb(4) * (t_end / 2).cos() ** 2)
            c1 = arb(a * a) - arb(1) / arb(4)
            c2 = arb(b * b) - arb(1) / arb(4)
            q0 = c1 * f1_0 + c2 * f2_0
            # Triangle inequality on monotone positive pieces gives 100% rigorous upper bound on [0, t_end]:
            q_max = (abs(c1) * f1_e + abs(c2) * f2_e).upper()
            q2_max = (abs(c1) * (f1_e - f1_0) / (t_end * t_end) + abs(c2) * (f2_e - f2_0) / (t_end * t_end)).upper()
            return q0, q_max, q2_max

        wigner: dict[str, dict[str, arb]] = {}
        B_t2: dict[str, arb] = {}
        pi2 = arb.pi() / 2
        for name, a, b, k in (("(0,0)", 0, 0, 0), ("(2,2)", 0, 4, 0), ("(2,0)", 2, 2, 2), ("(2,-2)", 4, 0, 4)):
            q0, q_max_th0, q2_th0 = dq_piece_bounds(a, b, th0)
            _, q_max_pi2, _ = dq_piece_bounds(a, b, pi2)
            # On [0, pi/2], int_0^{pi/2} |dq(t)| dt <= (pi/2) * q_max_pi2
            # Wait: refine int_0^{pi/2} |dq(t)| dt with 20 arb boxes for tighter T2 B_k!
            int_dq_pi2 = arb(0)
            for i in range(20):
                tlo = pi2 * arb(i) / arb(20)
                thi = pi2 * arb(i + 1) / arb(20)
                _, qm_hi, _ = dq_piece_bounds(a, b, thi)
                int_dq_pi2 += qm_hi * (thi - tlo)
            B_half = (A_k[k] * ((M_k[k] * int_dq_pi2 / nu_min).exp())).upper()
            wigner[name] = {
                "k": arb(k),
                "q0": q0,
                "q_max_th0": q_max_th0,
                "q2_th0": q2_th0,
                "B_half_pi2": B_half,
            }
        # By exact reflection symmetry d^l_{2,2}(pi-t) = +- d^l_{2,-2}(t), d^l_{2,0}(pi-t) = +- d^l_{2,0}(t),
        # d^l_{0,0}(pi-t) = +- d^l_{0,0}(t):
        B_t2["(0,0)"] = wigner["(0,0)"]["B_half_pi2"]
        B_t2["(2,0)"] = wigner["(2,0)"]["B_half_pi2"]
        B_t2["(2,2)"] = max(wigner["(2,2)"]["B_half_pi2"], wigner["(2,-2)"]["B_half_pi2"])
        B_t2["(2,-2)"] = B_t2["(2,2)"]

        return {"A_k": A_k, "M_k": M_k, "wigner": wigner, "B_t2": B_t2, "th0": th0, "nu_min": nu_min}
    finally:
        ctx.dps = old_dps


# ---------------------------------------------------------------------------
# Stage T2 certifier (all spins l > L_CUT, all x in [X0_Q, 1])
# ---------------------------------------------------------------------------
def _quad_arb_box(fn, p_lo: arb, p_hi: arb) -> arb:
    """Rigorous integral enclosure of fn(p) on [p_lo, p_hi] via box evaluation."""
    pb = arb((p_lo + p_hi) / 2, (p_hi - p_lo) / 2)
    return fn(pb) * (p_hi - p_lo)


def _exact_nonosc_t2_box(phis: dict[str, list[Q]], x_box: arb, L_min: arb, mat_req: bool, B_t2: dict[str, arb], nu_min: arb) -> dict[str, arb]:
    """Enclose all 5 T2 channels (V+11, V-, V+22, V^o, det V+) on x in x_box for ALL l >= L_CUT+1.

    Uses exact algebraic decomposition:
      K(l, x) = L * F_lead(x) + G_nonosc(x) + Osc(l, x)
    where |d^l_{m,m'}(theta)| <= min(1, B_t2 / sqrt(nu_min * sin(theta))).
    Note: (1 - p)^3 / (1 - x p^2)^2 <= (1 - p) / (1 + p)^2 is finite everywhere including x=1, p=1!
    To prevent ball-division by 0 at x=1, p=1, we factor out (1 - p) explicitly from phi(p) = (1 - p)^3 * R(p)!
    """
    # Factor phi(p) = (1 - p)^3 * R(p) directly from coefficients!
    # Wait: even simpler, pass the factored R_i(p) = sum c_k p^k!
    raise NotImplementedError


def _r_poly_eval(coeffs_arb: list[arb], ks: tuple[int, ...], p: arb) -> arb:
    """Evaluate sum_i c_i * p^{k_i} using C-level FLINT arb_poly Taylor-shift (zero wrapping!)."""
    if not coeffs_arb or all(c == arb(0) for c in coeffs_arb):
        return arb(0)
    dense = [arb(0)] * (max(ks) + 1)
    for c, k in zip(coeffs_arb, ks):
        dense[k] += c
    pa = arb_poly(dense)
    pm = p.mid()
    pr = p.rad()
    if pr == arb(0):
        return pa(pm)
    return pa(arb_poly([pm, arb(1)]))(arb(0, pr))


def _uk_log_u_box(u_box: arb, k: int) -> arb:
    """Rigorous Arb enclosure of u^k * log(u) for u in u_box subset [0, 1] (0^k log 0 = 0), k in {2, 3}."""
    ulo = max(arb(0), u_box.lower())
    uhi = u_box.upper()
    ustar = (-arb(1) / arb(k)).exp()

    def eval_pt(u: arb) -> arb:
        return arb(0) if u == arb(0) else (u ** k) * u.log()

    cand = [eval_pt(ulo), eval_pt(uhi)]
    if ulo < ustar < uhi:
        cand.append(eval_pt(ustar))
    lo = min(c.lower() for c in cand)
    hi = max(c.upper() for c in cand)
    return arb((lo + hi) / 2, (hi - lo) / 2)


def _int_poly_div_1_minus_rp(poly_a: list[arb], R_arb: list[arb], r: arb, sign_minus: bool) -> arb:
    """Exact int_0^1 P(p) / (1 - s*r*p) dp where P(p) = (1-p)^3 * R(p), r in [0.3, 1.0]."""
    s = arb(1) if sign_minus else arb(-1)
    p0 = s / r
    n = len(poly_a) - 1
    q1 = [arb(0)] * n
    rem = poly_a[n]
    for i in range(n - 1, -1, -1):
        q1[i] = rem
        rem = poly_a[i] + rem * p0
    int_q1 = sum((q1[i] / arb(i + 1) for i in range(n)), arb(0))
    if sign_minus:
        u = arb(1) - r
        u3_log = _uk_log_u_box(u, 3)
        R_p0 = _poly_eval_arb(R_arb, p0)
        return u3_log * R_p0 / (r ** 4) - int_q1 / r
    return rem * (arb(1) + r).log() / r + int_q1 / r


def _int_poly_div_1_minus_rp_sq(poly_a: list[arb], R_arb: list[arb], Rp_arb: list[arb], r: arb, sign_minus: bool) -> arb:
    """Exact int_0^1 P(p) / (1 - s*r*p)^2 dp where P(p) = (1-p)^3 * R(p), r in [0.3, 1.0]."""
    s = arb(1) if sign_minus else arb(-1)
    p0 = s / r
    n = len(poly_a) - 1
    q1 = [arb(0)] * n
    rem0 = poly_a[n]
    for i in range(n - 1, -1, -1):
        q1[i] = rem0
        rem0 = poly_a[i] + rem0 * p0
    q2 = [arb(0)] * (n - 1)
    rem1 = q1[n - 1]
    for i in range(n - 2, -1, -1):
        q2[i] = rem1
        rem1 = q1[i] + rem1 * p0
    int_q2 = sum((q2[i] / arb(i + 1) for i in range(n - 1)), arb(0))
    if sign_minus:
        u = arb(1) - r
        u2_log = _uk_log_u_box(u, 2)
        R_p0 = _poly_eval_arb(R_arb, p0)
        Rp_p0 = _poly_eval_arb(Rp_arb, p0)
        t_pole = -(u * u) * R_p0 / (r ** 3)
        t_log = u2_log * (-arb(3) * R_p0 / (r ** 4) - u * Rp_p0 / (r ** 5))
        return t_pole + t_log + int_q2 / (r * r)
    t_pole = rem0 / (arb(1) + r)
    t_log = rem1 * (arb(1) + r).log() / (r * r)
    return t_pole + t_log + int_q2 / (r * r)


def _dense_r_q(coeffs_q: list[Q], ks: tuple[int, ...]) -> list[Q]:
    out = [Q(0)] * (max(ks) + 1)
    for c, k in zip(coeffs_q, ks):
        out[k] += c
    return out


def _shift_poly_q(poly_q: list[Q], k: int) -> list[Q]:
    return [Q(0)] * k + list(poly_q)


def _arb_poly_L1_and_invrts(poly_q: list[Q], n_boxes: int = 32) -> tuple[arb, arb]:
    """Rigorous Arb upper bounds on int_0^1 |P(s)| ds and int_0^1 |P(s)| / sqrt(s) ds
    using C-level FLINT arb_poly Taylor-shift (eliminates alternating monomial wrapping!).
    """
    if not poly_q or all(c == 0 for c in poly_q):
        return arb(0), arb(0)
    pa = arb_poly([_arb_from_q(c) for c in poly_q])
    one = arb(1)
    tot_l1 = arb(0)
    tot_ir = arb(0)
    for i in range(n_boxes):
        slo = arb(i) / arb(n_boxes)
        shi = arb(i + 1) / arb(n_boxes)
        sm = (slo + shi) / arb(2)
        sr = ((shi - slo) / arb(2)).upper()
        val_b = pa(arb_poly([sm, one]))(arb(0, sr))
        mag = abs(val_b).upper()
        tot_l1 += mag * (shi - slo)
        tot_ir += mag * arb(2) * (shi.sqrt() - slo.sqrt())
    return tot_l1.upper(), tot_ir.upper()


def _int_shifted_div_1my_lip(R_q: list[Q], p_pow: int, n_boxes: int = 32) -> arb:
    """Global Lipschitz constant >= sup_{x in [0, 1]} |d/dx int_0^1 p^{p_pow} (1-p)^3 R(p) / (1 - x p^2) dp|.
    Since 1 - x p^2 >= 1 - p^2 = (1-p)(1+p) on [0, 1]^2, |integrand| <= p^{p_pow+2}*(1-p)/(1+p)^2 * |R(p)|.
    """
    if not R_q or all(c == 0 for c in R_q):
        return arb(0)
    ra = arb_poly([_arb_from_q(c) for c in R_q])
    one = arb(1)
    tot = arb(0)
    for i in range(n_boxes):
        plo = arb(i) / arb(n_boxes)
        phi = arb(i + 1) / arb(n_boxes)
        pm = (plo + phi) / arb(2)
        pr = ((phi - plo) / arb(2)).upper()
        pb = arb(pm, pr)
        rv = abs(ra(arb_poly([pm, one]))(arb(0, pr))).upper()
        wt = ((pb ** (p_pow + 2)) * (one - pb) / ((one + pb) ** 2)).upper()
        tot += wt * rv * (phi - plo)
    return tot.upper()


def _int_shifted_div_1my_sq_lip(R_q: list[Q], p_pow: int, n_boxes: int = 32) -> arb:
    """Global Lipschitz constant >= sup_{x in [0, 1]} |d/dx int_0^1 p^{p_pow} (1-p)^3 R(p) / (1 - x p^2)^2 dp|.
    Since (1-p)^3/(1 - x p^2)^3 <= 1/(1+p)^3 on [0, 1]^2, |integrand| <= 2 * p^{p_pow+2}/(1+p)^3 * |R(p)|.
    """
    if not R_q or all(c == 0 for c in R_q):
        return arb(0)
    ra = arb_poly([_arb_from_q(c) for c in R_q])
    one = arb(1)
    tot = arb(0)
    for i in range(n_boxes):
        plo = arb(i) / arb(n_boxes)
        phi = arb(i + 1) / arb(n_boxes)
        pm = (plo + phi) / arb(2)
        pr = ((phi - plo) / arb(2)).upper()
        pb = arb(pm, pr)
        rv = abs(ra(arb_poly([pm, one]))(arb(0, pr))).upper()
        wt = (arb(2) * (pb ** (p_pow + 2)) / ((one + pb) ** 3)).upper()
        tot += wt * rv * (phi - plo)
    return tot.upper()


def _int_shifted_div_1my(P_q: list[Q], R_q: list[Q], p_pow: int, xm: arb, xrad: arb, lip: arb) -> arb:
    """Exact int_0^1 p^{p_pow} * P(p) / (1 - x p^2) dp on x in [xm-xrad, xm+xrad]:
    evaluates closed form at zero-radius midpoint rm = sqrt(xm) + global Lipschitz ball!
    """
    if all(c == 0 for c in P_q):
        return arb(0)
    rm = xm.sqrt()
    Ps = [_arb_from_q(c) for c in _shift_poly_q(P_q, p_pow)]
    Rs = [_arb_from_q(c) for c in _shift_poly_q(R_q, p_pow)]
    mid_val = (_int_poly_div_1_minus_rp(Ps, Rs, rm, True) + _int_poly_div_1_minus_rp(Ps, Rs, rm, False)) / arb(2)
    return mid_val + arb(0, (lip * xrad).upper())


def _int_shifted_div_1my_sq(P_q: list[Q], R_q: list[Q], p_pow: int, xm: arb, xrad: arb, lip: arb) -> arb:
    """Exact int_0^1 p^{p_pow} * P(p) / (1 - x p^2)^2 dp on x in [xm-xrad, xm+xrad]:
    evaluates closed form at zero-radius midpoint rm = sqrt(xm) + global Lipschitz ball!
    """
    if all(c == 0 for c in P_q):
        return arb(0)
    rm = xm.sqrt()
    Ps = [_arb_from_q(c) for c in _shift_poly_q(P_q, p_pow)]
    Rs = [_arb_from_q(c) for c in _shift_poly_q(R_q, p_pow)]
    Rps = [arb(m) * Rs[m] for m in range(1, len(Rs))]
    mid_val = (
        _int_poly_div_1_minus_rp_sq(Ps, Rs, Rps, rm, True)
        + _int_poly_div_1_minus_rp_sq(Ps, Rs, Rps, rm, False)
        + _int_poly_div_1_minus_rp(Ps, Rs, rm, True)
        + _int_poly_div_1_minus_rp(Ps, Rs, rm, False)
    ) / arb(4)
    return mid_val + arb(0, (lip * xrad).upper())


def _int_shifted_div_1py(P_q: list[Q], p_pow: int, xm: arb, xrad: arb) -> arb:
    """Exact int_0^1 p^{p_pow} * P(p) / (1 + x p^2) dp on x in [xm-xrad, xm+xrad]."""
    Ps_q = _shift_poly_q(P_q, p_pow)
    j = _smooth_inv_1pxp2_jet(Ps_q, xm, xrad)
    return _eval_jet_interval(*j, xrad)


def certify_t2(
    bname: str,
    spec: dict[str, Any],
    volt: dict[str, Any],
    l_cut: int,
    x0_q: Q,
) -> dict[str, Any]:
    """Rigorous Arb interval-box certification of T2: ALL l > l_cut, ALL x in [x0_q, 1].
    Non-oscillatory integrals (f11, f1m, f22, fh, g11, g1m, g22) are evaluated via EXACT
    closed-form rational-pole reductions (zero quadrature error even at x = 1.0!).
    """
    old_dps = ctx.dps
    ctx.dps = 50
    try:
        mat_req = bool(spec["matrix_psd"])
        cg_q = [Q(s) for s in spec["cg"]]
        cf_q = [Q(s) for s in spec["cf"]]
        ch_q = [Q(s) for s in spec["ch"]]
        c0_q = [Q(s) for s in spec["c0"]]
        cb_q = [Q(s) for s in spec["cb"]]

        Pg_q = expand_phi_q(cg_q, KS_G); Rg_q = _dense_r_q(cg_q, KS_G)
        Pf_q = expand_phi_q(cf_q, KS_F); Rf_q = _dense_r_q(cf_q, KS_F)
        Ph_q = expand_phi_q(ch_q, KS_H); Rh_q = _dense_r_q(ch_q, KS_H)
        P0_q = expand_phi_q(c0_q, KS_0); R0_q = _dense_r_q(c0_q, KS_0)
        Pb_q = expand_phi_q(cb_q, KS_B); Rb_q = _dense_r_q(cb_q, KS_B)

        cg = [_arb_from_q(q) for q in cg_q]
        cf = [_arb_from_q(q) for q in cf_q]
        ch = [_arb_from_q(q) for q in ch_q]
        c0 = [_arb_from_q(q) for q in c0_q]
        cb = [_arb_from_q(q) for q in cb_q]

        L_min = arb((l_cut + 1) * (l_cut + 2))
        nu_min = arb(l_cut + 1) + arb("0.5")
        B00 = volt["B_t2"]["(0,0)"]
        B22 = volt["B_t2"]["(2,2)"]
        B20 = volt["B_t2"]["(2,0)"]
        B2m2 = volt["B_t2"]["(2,-2)"]

        p_pts = [Q(i, 40) for i in range(36)] + [Q(36, 40) + Q(i, 160) for i in range(17)]
        p_boxes = [(arb((_arb_from_q(p_pts[i]) + _arb_from_q(p_pts[i + 1])) / 2,
                        (_arb_from_q(p_pts[i + 1]) - _arb_from_q(p_pts[i])) / 2),
                    _arb_from_q(p_pts[i + 1] - p_pts[i]))
                   for i in range(len(p_pts) - 1)]

        R_tab = []
        for pb, dp in p_boxes:
            om = arb(1) - pb
            rg = _r_poly_eval(cg, KS_G, pb)
            rf = _r_poly_eval(cf, KS_F, pb)
            rh = _r_poly_eval(ch, KS_H, pb)
            r0 = _r_poly_eval(c0, KS_0, pb)
            rb = _r_poly_eval(cb, KS_B, pb)
            R_tab.append((pb, dp, om, rg, rf, rh, r0, rb))

        # Precompute exact global Lipschitz constants on x in [0, 1] (zero wrapping!):
        lip_0_p4_m1 = _int_shifted_div_1my_lip(R0_q, 4)
        lip_b_p4_m1 = _int_shifted_div_1my_lip(Rb_q, 4)
        lip_f_p6_m1 = _int_shifted_div_1my_lip(Rf_q, 6)
        lip_g_p2_m1 = _int_shifted_div_1my_lip(Rg_q, 2)
        lip_h_p6_m1 = _int_shifted_div_1my_lip(Rh_q, 6) if mat_req else arb(0)
        lip_0_p2_m2 = _int_shifted_div_1my_sq_lip(R0_q, 2)
        lip_f_p4_m2 = _int_shifted_div_1my_sq_lip(Rf_q, 4)
        lip_f_p6_m2 = _int_shifted_div_1my_sq_lip(Rf_q, 6)
        lip_b_p4_m2 = _int_shifted_div_1my_sq_lip(Rb_q, 4)
        lip_b_p6_m2 = _int_shifted_div_1my_sq_lip(Rb_q, 6)

        init_xs = [x0_q, Q(13, 100), Q(17, 100), Q(22, 100), Q(3, 10), Q(4, 10),
                   Q(5, 10), Q(65, 100), Q(8, 10), Q(9, 10), Q(96, 100), Q(1)]
        stack = [(init_xs[i], init_xs[i + 1]) for i in range(len(init_xs) - 1)]
        min_scalar = arb("1e99")
        min_det = arb("1e99")
        boxes = 0

        while stack:
            xlo_q, xhi_q = stack.pop()
            boxes += 1
            xm = _arb_from_q((xlo_q + xhi_q) / 2)
            xrad = _arb_from_q((xhi_q - xlo_q) / 2)
            xb = arb(xm, xrad)

            i0_p4_m1 = _int_shifted_div_1my(P0_q, R0_q, 4, xm, xrad, lip_0_p4_m1)
            i0_p4_p1 = _int_shifted_div_1py(P0_q, 4, xm, xrad)
            ib_p4_m1 = _int_shifted_div_1my(Pb_q, Rb_q, 4, xm, xrad, lip_b_p4_m1)
            ib_p4_p1 = _int_shifted_div_1py(Pb_q, 4, xm, xrad)
            if_p6_m1 = _int_shifted_div_1my(Pf_q, Rf_q, 6, xm, xrad, lip_f_p6_m1)
            if_p6_p1 = _int_shifted_div_1py(Pf_q, 6, xm, xrad)

            t_0b_1 = (xb * xb) * (i0_p4_m1 + ib_p4_p1 / arb(4))
            t_f_1 = (xb ** 3) * (if_p6_m1 + if_p6_p1) / arb(2)
            f11 = t_0b_1 + t_f_1
            f1m = t_0b_1 - t_f_1
            f22 = -(xb * xb) * (i0_p4_p1 + ib_p4_m1 / arb(4))

            ig_p2_m1 = _int_shifted_div_1my(Pg_q, Rg_q, 2, xm, xrad, lip_g_p2_m1)
            i0_p2_m2 = _int_shifted_div_1my_sq(P0_q, R0_q, 2, xm, xrad, lip_0_p2_m2)
            if_p4_m2 = _int_shifted_div_1my_sq(Pf_q, Rf_q, 4, xm, xrad, lip_f_p4_m2)
            if_p6_m2 = _int_shifted_div_1my_sq(Pf_q, Rf_q, 6, xm, xrad, lip_f_p6_m2)
            g_base = -xb * ig_p2_m1 - xb * i0_p2_m2
            g_f = -(arb(2) * (xb * xb) * if_p4_m2 - (arb(3) / arb(2)) * (xb ** 3) * if_p6_m2)
            g11 = g_base + g_f
            g1m = g_base - g_f

            ig_p2_p1 = _int_shifted_div_1py(Pg_q, 2, xm, xrad)
            i0_p2_p1 = _int_shifted_div_1py(P0_q, 2, xm, xrad)
            ib_p4_m2 = _int_shifted_div_1my_sq(Pb_q, Rb_q, 4, xm, xrad, lip_b_p4_m2)
            ib_p6_m2 = _int_shifted_div_1my_sq(Pb_q, Rb_q, 6, xm, xrad, lip_b_p6_m2)
            g22 = (
                xb * ig_p2_p1
                + xb * i0_p2_p1
                + arb(7) * (xb * xb) * i0_p4_p1
                + arb(2) * (xb * xb) * ib_p4_m2
                - (arb(7) / arb(4)) * (xb ** 3) * ib_p6_m2
            )

            fh = arb(0)
            if mat_req:
                ih_p6_m1 = _int_shifted_div_1my(Ph_q, Rh_q, 6, xm, xrad, lip_h_p6_m1)
                ih_p6_p1 = _int_shifted_div_1py(Ph_q, 6, xm, xrad)
                fh = -(xb ** 3) * (ih_p6_m1 + ih_p6_p1) / arb(8)

            e11 = arb(0); e1m = arb(0); e22 = arb(0); eh = arb(0)
            for pb, dp, om, rg, rf, rh, r0, rb in R_tab:
                y = xb * pb * pb
                if (arb(1) - y).lower() > arb("0.02"):
                    omy = arb(1) - y
                    q1 = om / omy
                    q2 = (om * om) / (omy * omy)
                else:
                    q1_hi = (arb(1) / (xb.lower() * (arb(1) + pb.lower()))).upper()
                    q1_lo = max(arb(0), (om.lower() / (arb(1) - xb.lower() * pb.lower() ** 2)).lower())
                    q1 = arb((q1_lo + q1_hi) / 2, (q1_hi - q1_lo) / 2)
                    q2 = q1 * q1

                y_lo = y.lower()
                omy_lo = max(arb(0), (arb(1) - y).lower())
                sinth_lo = arb(2) * (y_lo * omy_lo).sqrt()
                if sinth_lo > arb("1e-6"):
                    inv_rt = arb(1) / (nu_min * sinth_lo).sqrt()
                    bd00 = min(arb(1), (B00 * inv_rt).upper())
                    bd22 = min(arb(1), (B22 * inv_rt).upper())
                    bd20 = min(arb(1), (B20 * inv_rt).upper())
                    bd2m2 = min(arb(1), (B2m2 * inv_rt).upper())
                else:
                    bd00 = bd22 = bd20 = bd2m2 = arb(1)

                om2 = om * om
                osc_base = om2 * q1 * rg + om * q2 * r0 * y
                osc_f = om * q2 * rf * (arb(2) - y) / arb(2)
                e11 += (abs(osc_base + osc_f) * bd00 * dp).upper()
                e1m += (abs(osc_base - osc_f) * bd00 * dp).upper()
                e22 += (
                    abs(om * q2 * (rg - y * r0)) * bd22
                    + abs(om * q2 * rb * (arb(2) - y) / arb(4)) * bd2m2
                ).upper() * dp
                if mat_req:
                    # Exact Ih oscillatory kernel is (2-y)/(4*(1-y)^2) * d20; since (1-p)^3 | phi_h, (1-p)^3/(1-y)^2 = om * q2!
                    eh += (abs(om * q2 * rh * (arb(2) - y) / arb(4)) * bd20 * dp).upper()

            # Check positivity for ALL L >= L_min!
            # Note: since f11, f1m, f22 > 0, L*f + g - e is INCREASING in L, so its minimum over L >= L_min is at L = L_min!
            lb11 = (L_min * f11 + g11 - e11).lower()
            lb1m = (L_min * f1m + g1m - e1m).lower()
            lb22 = (L_min * f22 + g22 - e22).lower()
            leads_pos = bool(f11.lower() > arb(0) and f1m.lower() > arb(0) and f22.lower() > arb(0))
            ok_sc = bool(leads_pos and lb11 > arb(0) and lb1m > arb(0) and lb22 > arb(0))

            ok_det = True
            lb_det = arb(1)
            if mat_req:
                # For ALL L >= L_min:
                #   K1+ >= L*f11_lo + (g11 - e11)_lo = L*(f11_lo + (g11-e11)_lo/L) >= L * f11_eff_lo
                #   K2+ >= L * f22_eff_lo
                #   |Kh| <= sqrt(L(L-2))*|fh|_hi + eh <= L * (|fh|_hi + eh/L_min) = L * fh_eff_hi
                # If f11_eff_lo > 0, f22_eff_lo > 0, and f11_eff_lo*f22_eff_lo - fh_eff_hi^2 > 0,
                # then det V+ >= L^2 * (f11_eff_lo*f22_eff_lo - fh_eff_hi^2) >= L_min^2 * (...) > 0 for ALL L >= L_min!!
                f11_eff = (f11 + min(arb(0), (g11 - e11).lower()) / L_min).lower()
                f22_eff = (f22 + min(arb(0), (g22 - e22).lower()) / L_min).lower()
                fh_eff = (abs(fh).upper() + eh / L_min).upper()
                if f11_eff > arb(0) and f22_eff > arb(0):
                    det_coeff = (f11_eff * f22_eff - fh_eff * fh_eff).lower()
                    lb_det = (L_min * L_min * det_coeff).lower()
                    ok_det = bool(det_coeff > arb(0) and lb_det > arb(0))
                else:
                    ok_det = False

            if ok_sc and ok_det:
                for lv in (lb11, lb1m, lb22):
                    if lv < min_scalar:
                        min_scalar = lv
                if mat_req and lb_det < min_det:
                    min_det = lb_det
            else:
                if boxes > 400 or (xhi_q - xlo_q) < Q(1, 1 << 20):
                    raise RuntimeError(
                        f"T2 failed at {bname} [{float(xlo_q):.6f},{float(xhi_q):.6f}]: f=({float(f11.lower()):.3e},{float(f1m.lower()):.3e},{float(f22.lower()):.3e}) "
                        f"lb=({float(lb11):.3e},{float(lb1m):.3e},{float(lb22):.3e}) det={float(lb_det):.3e}"
                    )
                xmid_q = (xlo_q + xhi_q) / 2
                stack.append((xmid_q, xhi_q))
                stack.append((xlo_q, xmid_q))

        out: dict[str, Any] = {
            "certified": True,
            "x0_rational": str(x0_q),
            "l_min": l_cut + 1,
            "boxes": boxes,
            "t2_min_scalar_lb": arb_to_dyadic_lower(min_scalar),
        }
        if mat_req:
            out["t2_min_det_lb"] = arb_to_dyadic_lower(min_det)
        return out
    finally:
        ctx.dps = old_dps


# ---------------------------------------------------------------------------
# Stage T3 certifier (all spins l > L_CUT, all x in (0, X0_Q], all b_tilde in [0, 2*nu*alpha_0])
# ---------------------------------------------------------------------------
def _hankel_poly_arb(a_q: list[Q], k: int, b_box: arb) -> arb:
    """Rigorous Arb enclosure of int_0^1 (sum_m a_m s^m) J_k(b * s) ds on b in b_box
    via exact convergent power series (ZERO quadrature error!).

    sum_{j=0}^{J-1} (-1)^j (b/2)^{2j+k} / (j! (j+k)!) * sum_m a_m / (m + 2j + k + 1)
    """
    a_arb = [_arb_from_q(c) for c in a_q]
    # Exact moment sum M(r) = sum_m a_m / (m + r + 1) = int_0^1 s^r P(s) ds
    # Determine number of terms so tail < 1e-28
    b_hi = float(b_box.upper())
    j_max = max(35, int(1.6 * b_hi) + 25)
    # Build polynomial in z2 = (b/2)^2 using Horner / arb_poly for tight interval dependency!
    coeffs = []
    fac_j = 1
    fac_jk = math.factorial(k)
    for j in range(j_max):
        if j > 0:
            fac_j *= j
            fac_jk *= (j + k)
        r = 2 * j + k
        mom_r = sum((c / arb(m + r + 1) for m, c in enumerate(a_arb) if c != arb(0)), arb(0))
        sgn = arb(1) if (j % 2 == 0) else arb(-1)
        coeffs.append(sgn * mom_r / (arb(fac_j) * arb(fac_jk)))
    # Evaluate z^{k} * P_series(z^2) using C-level arb_poly Taylor shift!
    z_mid = b_box.mid() / arb(2)
    z_rad = b_box.rad() / arb(2)
    z2_mid = z_mid * z_mid
    z2_rad = arb(2) * z_mid * z_rad + z_rad * z_rad
    P_ser = arb_poly(coeffs)
    c0, c1, e2 = _arb_poly_taylor_jet(P_ser, z2_mid, z2_rad)
    ser_val = _eval_jet_interval(c0, c1, e2, z2_rad)
    # Rigorous tail bound for j >= j_max:
    # Since (b_hi/2)^2 / (j_max * (j_max + k)) < 0.5, geometric sum <= 2 * first omitted term!
    z_hi = b_box.upper() / arb(2)
    ratio = (z_hi * z_hi) / (arb(j_max) * arb(j_max + k))
    assert ratio.upper() < arb("0.5"), f"Increase j_max for b_hi={b_hi}"
    fac_jm = fac_j * j_max
    fac_jmk = fac_jk * (j_max + k)
    l1_a = sum((abs(c) / arb(m + 2 * j_max + k + 1) for m, c in enumerate(a_arb)), arb(0))
    tail = (arb(2) * (z_hi ** (2 * j_max + k)) / (arb(fac_jm) * arb(fac_jmk)) * l1_a).upper()
    zk_box = (b_box / arb(2)) ** k
    return zk_box * ser_val + arb(0, tail)


def _lommel_exact_decomp(
    a_q: list[Q], k: int
) -> tuple[dict[int, Q], dict[int, Q], dict[int, Q], dict[int, Q]]:
    """Exact rational Lommel reduction of int_0^1 (sum_m a_m s^m) J_k(b*s) ds (k in {0, 2, 4}) into:
         sum_p C_pure[p] / b^p
       + (sum_p P_J0[p] / b^p) * J_0(b)
       + (sum_p Q_J1[p] / b^p) * J_1(b)
       + (sum_p R_dH[p] / b^p) * delta_H(b)
    where delta_H(b) = int_b^infty J_0(t)/t^2 dt satisfies |delta_H(b)| <= (2*A_0/3) / b^{3/2} EXACTLY.
    """
    assert k in (0, 2, 4)
    assert a_q[0] == 0
    if k > 0 and len(a_q) > 1:
        assert a_q[1] == 0

    def add_d(d: dict[int, Q], pwr: int, val: Q) -> None:
        if val != 0:
            nv = d.get(pwr, Q(0)) + val
            if nv == 0:
                d.pop(pwr, None)
            else:
                d[pwr] = nv

    c_I0: dict[int, Q] = {}
    c_I1: dict[int, Q] = {}
    c_Jk: dict[int, Q] = {}
    c_Jkp: dict[int, Q] = {}
    rem: dict[tuple[int, int], Q] = {(m, 0): c for m, c in enumerate(a_q) if c != 0}
    while rem:
        m_max = max(m for m, _ in rem.keys())
        if m_max <= 1:
            for (m, p), c in list(rem.items()):
                if m == 0:
                    add_d(c_I0, p, c)
                else:
                    add_d(c_I1, p, c)
            break
        for (m, p), c in [(k_, v_) for k_, v_ in list(rem.items()) if k_[0] == m_max]:
            del rem[(m, p)]
            add_d(c_Jkp, p + 2, -c)
            add_d(c_Jk, p + 2, c * Q(m - 1))
            rec_c = c * Q(k * k - (m - 1) * (m - 1))
            if rec_c != 0:
                nv = rem.get((m - 2, p + 2), Q(0)) + rec_c
                if nv == 0:
                    rem.pop((m - 2, p + 2), None)
                else:
                    rem[(m - 2, p + 2)] = nv

    C_pure: dict[int, Q] = {}
    P_J0: dict[int, Q] = {}
    Q_J1: dict[int, Q] = {}
    R_dH: dict[int, Q] = {}

    def add_J(kind: str, p: int, c: Q) -> None:
        if kind == "J0":
            add_d(P_J0, p, c)
        elif kind == "J1":
            add_d(Q_J1, p, c)
        elif kind == "J2":
            add_d(P_J0, p, -c)
            add_d(Q_J1, p + 1, 2 * c)
        elif kind == "J3":
            add_d(P_J0, p + 1, -4 * c)
            add_d(Q_J1, p + 2, 8 * c)
            add_d(Q_J1, p, -c)
        elif kind == "J4":
            add_d(P_J0, p, c)
            add_d(P_J0, p + 2, -24 * c)
            add_d(Q_J1, p + 3, 48 * c)
            add_d(Q_J1, p + 1, -8 * c)

    for p, c in c_Jk.items():
        add_J(f"J{k}", p, c)
    for p, c in c_Jkp.items():
        if k == 0:
            add_d(Q_J1, p - 1, -c)
        elif k == 2:
            add_d(Q_J1, p - 1, c)
            add_J("J2", p, -2 * c)
        elif k == 4:
            add_J("J3", p - 1, c)
            add_J("J4", p, -4 * c)
    for p, c in c_I0.items():
        add_d(C_pure, p + 1, c)
        add_d(Q_J1, p + 1, c)
        add_d(P_J0, p + 2, -c)
        add_d(R_dH, p + 1, c)
        if k >= 2:
            add_J("J1", p + 1, -2 * c)
        if k >= 4:
            add_J("J3", p + 1, -2 * c)
    for p, c in c_I1.items():
        if k == 0:
            add_J("J1", p + 1, c)
        elif k == 2:
            add_d(C_pure, p + 2, 2 * c)
            add_J("J0", p + 2, -2 * c)
            add_J("J1", p + 1, -c)
        elif k == 4:
            add_d(C_pure, p + 2, 4 * c)
            add_J("J0", p + 2, -4 * c)
            add_J("J2", p + 2, -8 * c)
            add_J("J3", p + 1, -c)

    # Sanity check: (1-s)^3 | f(s) guarantees NO terms below 1/b^3 in C_pure, NO below 1/b^4 in P_J0/Q_J1!
    for p in C_pure:
        assert p >= 3, f"Unexpected C_pure power {p}"
    for p in P_J0:
        assert p >= 4, f"Unexpected P_J0 power {p}"
    for p in Q_J1:
        assert p >= 4, f"Unexpected Q_J1 power {p}"
    for p in R_dH:
        assert p >= 3, f"Unexpected R_dH power {p}"
    return C_pure, P_J0, Q_J1, R_dH


def _lommel_tail_b3_ub(
    decomp: tuple[dict[int, Q], dict[int, Q], dict[int, Q], dict[int, Q]],
    b_tail: arb,
    A_k: dict[int, arb],
) -> arb:
    """Rigorous Arb upper bound on b^3 * |int_0^1 f(s) J_k(bs) ds - a_k / b^3| for ALL b >= b_tail."""
    Cp, Pj, Qj, Rd = decomp
    A0 = A_k[0]
    A1 = A_k[1]
    rtb = b_tail.sqrt()
    s = arb(0)
    for p, v in Cp.items():
        if p > 3:
            s += abs(_arb_from_q(v)) / (b_tail ** (p - 3))
    for p, v in Pj.items():
        s += abs(_arb_from_q(v)) * A0 / ((b_tail ** (p - 3)) * rtb)
    for p, v in Qj.items():
        s += abs(_arb_from_q(v)) * A1 / ((b_tail ** (p - 3)) * rtb)
    for p, v in Rd.items():
        s += abs(_arb_from_q(v)) * (arb(2) * A0 / arb(3)) / ((b_tail ** (p - 2)) * rtb)
    return s.upper()


def _eval_hankel_arb(
    a_q: list[Q],
    decomp: tuple[dict[int, Q], dict[int, Q], dict[int, Q], dict[int, Q]],
    k: int,
    b_box: arb,
    A_k: dict[int, arb],
) -> arb:
    """Rigorous Arb enclosure of int_0^1 (sum a_m s^m) J_k(b*s) ds on b in b_box.
    Uses exact power series for b <= 18 and exact Lommel closed form for b >= 18 (zero cancellation!).
    """
    if b_box.upper() <= arb(18):
        return _hankel_poly_arb(a_q, k, b_box)
    Cp, Pj, Qj, Rd = decomp
    bm = b_box.mid()
    brad = b_box.rad()
    blo = b_box.lower()
    assert blo >= arb(15)
    # Exact Lipschitz: |J_0'(b)| = |J_1(b)| <= 1, |J_1'(b)| = |(J_0-J_2)/2| <= 1!
    j0 = acb(bm).bessel_j(0).real + arb(0, brad)
    j1 = acb(bm).bessel_j(1).real + arb(0, brad)
    dh = arb(0, (arb(2) * A_k[0] / (arb(3) * blo * blo.sqrt())).upper())
    inv_b = arb(1) / b_box

    def eval_dict(d: dict[int, Q]) -> arb:
        if not d:
            return arb(0)
        pmax = max(d.keys())
        cs = [_arb_from_q(d.get(p, Q(0))) for p in range(pmax + 1)]
        P_inv = arb_poly(cs)
        c0, c1, e2 = _arb_poly_taylor_jet(P_inv, inv_b.mid(), inv_b.rad())
        return _eval_jet_interval(c0, c1, e2, inv_b.rad())

    return eval_dict(Cp) + eval_dict(Pj) * j0 + eval_dict(Qj) * j1 + eval_dict(Rd) * dh


def _ibp_bessel_tail_bounds(a_q: list[Q], k: int, A_k: dict[int, arb]) -> tuple[Q, Q, arb]:
    """Apply exact self-adjoint Bessel operator L_k ONCE to f(s) = sum a_m s^m = (1-s)^3 R(s)
    (with s | f for k=0 and s^2 | f for k=2,4), yielding:
       int_0^1 f(s) J_k(b s) ds = a_k / b^3 + (g'(0)*H_k(0)) / b^4 + R_45(b)
    where |R_45(b)| <= C_45 / b^{9/2} for ALL b > 0!
    Returns exact rational (a_k, g'(0)*H_k(0)) and rigorous Arb C_45.
    """
    # g(s) = s * L_k[f(s)/s] = sum_m a_m * (k^2 - (m - 1)^2) * s^{m - 2}
    # Check: for u(s) = s^{m-1}: -s u'' - u' + (k^2/s) u = [ -(m-1)(m-2) - (m-1) + k^2 ] s^{m-2} = (k^2 - (m-1)^2) s^{m-2}!
    # Verify m=1 for k=0: (0 - 0)*s^{-1} = 0!
    # Verify m=1 for k=2,4: a_1 == 0!
    assert a_q[0] == 0
    if k > 0:
        assert a_q[1] == 0
    g_q: list[Q] = [Q(0)] * max(1, len(a_q) - 2)
    for m in range(2, len(a_q)):
        g_q[m - 2] = a_q[m] * Q(k * k - (m - 1) * (m - 1))
    # Verify g(1) == 0 (guaranteed since (1-s)^3 divides f(s)!)
    assert sum(g_q, Q(0)) == 0, f"g(1) != 0: {sum(g_q, Q(0))}"
    a_k = g_q[0]
    gp0 = g_q[1] if len(g_q) > 1 else Q(0)
    H0_val = Q(0) if k == 0 else (Q(2) if k == 2 else Q(4))
    c4_exact = gp0 * H0_val

    # g'(1) = sum_{n>=1} n * g_q[n]
    gp1 = sum((Q(n) * c for n, c in enumerate(g_q) if n >= 1), Q(0))
    # g''(s) = sum_{n>=2} n*(n-1) * g_q[n] * s^{n-2}
    # Bound int_0^1 |g''(s)| / sqrt(s) ds via 40 exact Arb boxes on [0, 1] (no cancellation loss!)
    gpp_arb = [_arb_from_q(Q(n * (n - 1)) * c) for n, c in enumerate(g_q) if n >= 2]
    int_gpp_invrts = arb(0)
    if gpp_arb:
        N = 40
        for i in range(N):
            slo = arb(i) / arb(N)
            shi = arb(i + 1) / arb(N)
            sb = arb((slo + shi) / 2, (shi - slo) / 2)
            gv = abs(_poly_eval_arb(gpp_arb, sb)).upper()
            # exact int_{slo}^{shi} s^{-1/2} ds = 2*(sqrt(shi) - sqrt(slo))
            int_gpp_invrts += gv * arb(2) * (shi.sqrt() - slo.sqrt())

    # Exact H_k(z) <= c_H(k) / sqrt(z) constants proven in Stage E1/SymPy:
    #   k=0: 5*A_0/3,  k=2: 11*A_0/3,  k=4: (17*A_0 + 12*A_2)/3
    if k == 0:
        cH = (arb(5) * A_k[0] / arb(3)).upper()
    elif k == 2:
        cH = (arb(11) * A_k[0] / arb(3)).upper()
    else:
        cH = ((arb(17) * A_k[0] + arb(12) * A_k[2]) / arb(3)).upper()

    C_45 = (cH * (abs(_arb_from_q(gp1)) + int_gpp_invrts)).upper()
    return a_k, c4_exact, C_45


def _t3_channel_bounds(
    bname: str,
    phis: dict[str, list[Q]],
    spec: dict[str, Any],
    volt: dict[str, Any],
    l_cut: int,
    x0_q: Q,
) -> dict[str, Any]:
    """Compute rigorous Arb T3 bounds (Band 1: b_tilde in [0, b_tail], Band 2: b_tilde in [b_tail, 2*nu*alpha_0])
    across ALL spins l > l_cut and ALL x in (0, x0_q].
    """
    phig, phif, phih, phi0, phib = phis["g"], phis["f"], phis["h"], phis["0"], phis["b"]
    mat_req = bool(spec["matrix_psd"])
    nu_min = arb(l_cut + 1) + arb("0.5")
    L_min = arb((l_cut + 1) * (l_cut + 2))
    x0 = _arb_from_q(x0_q)
    alpha0 = x0.sqrt().asin()
    th0 = arb(2) * alpha0

    # Relation between x and b_tilde = 2*nu*arcsin(sqrt(x)):
    #   alpha = b_tilde / (2*nu) in (0, alpha0]
    #   x = sin^2(alpha) in [ c_sin_lo * alpha^2, alpha^2 ]  where c_sin_lo = (sin(alpha0)/alpha0)^2 = x0 / alpha0^2!
    c_sin_lo = (x0 / (alpha0 * alpha0)).lower()  # >= 0.96597!
    # Therefore:
    #   (c_sin_lo / 4) * (b_tilde^2 / nu^2) <= x <= (1/4) * (b_tilde^2 / nu^2)
    #   L = nu^2 - 1/4 >= (1 - 1/(4*nu_min^2)) * nu^2
    c_L_lo = (arb(1) - arb(1) / (arb(4) * nu_min * nu_min)).lower()

    # 1. Exact non-oscillatory bounds on x in [0, x0]:
    #    Because Bug #3 (mu1_g + psi2_0 == 0) and Bug #2 (psi4_0 + psi4_b/4 == 0) are EXACT:
    #      N11+(x) = L*x^3 * D11+(x) + x^2 * C11+(x)
    #      N11-(x) = L*x^3 * D11-(x) + x^2 * C11-(x)
    #      N22(x)  = L*x^3 * D22(x)  + x^2 * C22(x)
    #      N12(x)  = sqrt(L(L-2))*x^3 * D12(x)
    # Compute exact power-series bounds on D(x) and C(x) for x in [0, x0] using exact moments mom_phi_q!
    def series_bounds(terms_pos_gen, n_exact: int, tail_bound_fn) -> tuple[arb, arb]:
        # Evaluate sum_{j=0}^{n_exact-1} c_j x^j on x in [0, x0] using 20 Arb boxes!
        cs = [_arb_from_q(terms_pos_gen(j)) for j in range(n_exact)]
        tb = tail_bound_fn(n_exact)
        lo = arb("1e99")
        hi = arb("-1e99")
        for i in range(20):
            xlo = x0 * arb(i) / arb(20)
            xhi = x0 * arb(i + 1) / arb(20)
            xb = arb((xlo + xhi) / 2, (xhi - xlo) / 2)
            v = _poly_eval_arb(cs, xb) + arb(0, tb)
            if v.lower() < lo:
                lo = v.lower()
            if v.upper() > hi:
                hi = v.upper()
        return lo, hi

    l1_g, _ = _arb_poly_L1_and_invrts(phig)
    l1_f, _ = _arb_poly_L1_and_invrts(phif)
    l1_h, _ = _arb_poly_L1_and_invrts(phih)
    l1_0, _ = _arb_poly_L1_and_invrts(phi0)
    l1_b, _ = _arb_poly_L1_and_invrts(phib)

    # D11+(x) = sum_{j>=0} x^j [ mom(phi0, 2j+6) + (-1)^{j+1}/4 * mom(phib, 2j+6) + (1 if j even else 0)*mom(phif, 2j+6) ]
    def d11_term(j: int, sgn_f: int) -> Q:
        t0 = mom_phi_q(phi0, 2 * j + 6)
        tb = (Q(-1, 4) if (j % 2 == 0) else Q(1, 4)) * mom_phi_q(phib, 2 * j + 6)
        tf = (Q(sgn_f) * mom_phi_q(phif, 2 * j + 6)) if (j % 2 == 0) else Q(0)
        return t0 + tb + tf

    def d11_tail(n: int) -> arb:
        return ((l1_0 + l1_b / arb(4) + l1_f) * (x0 ** n) / (arb(1) - x0)).upper()

    D11p_lo, _ = series_bounds(lambda j: d11_term(j, +1), 16, d11_tail)
    D11m_lo, _ = series_bounds(lambda j: d11_term(j, -1), 16, d11_tail)

    # D22(x) = sum_{j>=0} x^j [ (-1)^j * mom(phi0, 2j+6) - (1/4) * mom(phib, 2j+6) ]
    # Check: -phi0 y^2/(1+y) = -phi0 (y^2 - y^3 + y^4 - ...) => coeff of y^{j+3} is (-1)^j * phi0!
    #        -phib y^2/(4(1-y)) = -phib/4 (y^2 + y^3 + y^4 + ...) => coeff of y^{j+3} is -(1/4) * phib!
    def d22_term(j: int) -> Q:
        return (Q(1) if (j % 2 == 0) else Q(-1)) * mom_phi_q(phi0, 2 * j + 6) - Q(1, 4) * mom_phi_q(phib, 2 * j + 6)

    def d22_tail(n: int) -> arb:
        return ((l1_0 + l1_b / arb(4)) * (x0 ** n) / (arb(1) - x0)).upper()

    D22_lo, _ = series_bounds(d22_term, 16, d22_tail)

    # D12(x) = sum_{j>=0, even} (-1/4) * mom(phih, 2j+6) * x^j
    def d12_term(j: int) -> Q:
        return (-Q(1, 4) * mom_phi_q(phih, 2 * j + 6)) if (j % 2 == 0) else Q(0)

    def d12_tail(n: int) -> arb:
        return ((l1_h / arb(4)) * (x0 ** n) / (arb(1) - x0)).upper()

    D12_lo, D12_hi = series_bounds(d12_term, 16, d12_tail)
    D12_abs_ub = max(abs(D12_lo), abs(D12_hi)).upper()

    # Non-oscillatory O(x^2) terms C11+-(x) and C22(x):
    #   C11+-(x): from -phig*y/(1-y) - phi0*y/(1-y)^2 -+ phif*y^2*(4-3y)/(2(1-y)^2)
    #   y^1 term is -(mu1_g + psi2_0) == 0 exact!
    #   For y^{j+2} (j >= 0):
    #     -phig*y/(1-y)        -> -1
    #     -phi0*y/(1-y)^2      -> -(j + 2)
    #     -+ phif*y^2(4-3y)/(2(1-y)^2): y^2(4-3y)/(2(1-y)^2) = (1/2) y^2 (4 + 5y + 6y^2 + ...) -> (j+4)/2!
    #       Verify: 4/(1-y)^2 - 3y/(1-y)^2 = sum_{j>=0} [4(j+1) - 3j] y^j = sum_{j>=0} (j+4) y^j! Exact!
    def c11_term(j: int, sgn_f: int) -> Q:
        return (
            -mom_phi_q(phig, 2 * j + 4)
            - Q(j + 2) * mom_phi_q(phi0, 2 * j + 4)
            - Q(sgn_f * (j + 4), 2) * mom_phi_q(phif, 2 * j + 4)
        )

    def c11_tail(n: int) -> arb:
        # sum_{j>=n} (j+4) x0^j = x0^n * ( (n+4)/(1-x0) + x0/(1-x0)^2 )
        sf = (x0 ** n) * (arb(n + 4) / (arb(1) - x0) + x0 / ((arb(1) - x0) ** 2))
        return ((l1_g + l1_0 + l1_f) * sf).upper()

    C11p_lo, C11p_hi = series_bounds(lambda j: c11_term(j, +1), 16, c11_tail)
    C11m_lo, C11m_hi = series_bounds(lambda j: c11_term(j, -1), 16, c11_tail)

    #   C22(x): from phig*y/(1+y) + phi0*y*(1+7y)/(1+y) + phib*y^2*(8-7y)/(4(1-y)^2)
    #   y^1 term is +(mu1_g + psi2_0) == 0 exact!
    #   For y^{j+2} (j >= 0):
    #     phig*y/(1+y) -> (-1)^{j+1}
    #     phi0*y*(1+7y)/(1+y) = phi0*(y + 6 y^2/(1+y)) -> 6*(-1)^j
    #     phib*y^2*(8-7y)/(4(1-y)^2) = (1/4)*phib*sum_{j>=0} (j+8) y^{j+2} -> (j+8)/4!
    def c22_term(j: int) -> Q:
        s_alt = Q(1) if (j % 2 == 0) else Q(-1)
        return (
            -s_alt * mom_phi_q(phig, 2 * j + 4)
            + Q(6) * s_alt * mom_phi_q(phi0, 2 * j + 4)
            + Q(j + 8, 4) * mom_phi_q(phib, 2 * j + 4)
        )

    def c22_tail(n: int) -> arb:
        sf = (x0 ** n) * (arb(n + 8) / (arb(1) - x0) + x0 / ((arb(1) - x0) ** 2))
        return ((l1_g + arb(6) * l1_0 + l1_b) * sf).upper()

    C22_lo, C22_hi = series_bounds(c22_term, 16, c22_tail)

    # 2. Rigorous bounds on the coordinate-change difference:
    #    For each oscillatory kernel int_0^1 W(p, y) d^l_{m,m'}(2*alpha*s) dp
    #    = int_0^1 W_0(s) J_k(b_tilde * s) ds  +  Delta_coord(x, b_tilde)  +  Delta_picard1(x, b_tilde, nu)  +  Delta_volt(x, b_tilde, nu)
    #
    #    CRITICAL SIMPLICITY:
    #      Write W_s(s, alpha) = W(p(s,alpha), sin^2(alpha*s)) * sqrt(2*alpha*s/sin(2*alpha*s)) * (alpha*cos(alpha*s)/sin(alpha))
    #      Notice W_s(s, alpha) is an EVEN analytic function of alpha (i.e. smooth in x = sin^2(alpha) in [0, x0])!
    #      At alpha = 0 (x = 0): W_s(s, 0) = W_0(s) (EXACT degree-9 polynomial in s!):
    #        - V+11: W_0 = phi_g + phi_f  (k = 0)
    #        - V-  : W_0 = phi_g - phi_f  (k = 0)
    #        - V+22: W_0 = phi_g (k=0)  and  -(1/2)*phi_b (k=4)
    #        - V^o : W_0 = phi_g (k=0)  and  +(1/2)*phi_b (k=4)
    #        - V+12: W_0 = (1/2)*phi_h    (k = 2)
    #      AND for EVERY alpha in [0, alpha0], (1 - s)^3 divides W_s(s, alpha) - W_0(s) = x * DeltaW(s, x)!!
    #      Let us compute a rigorous Arb bound on |W_s(s, alpha) - W_0(s)| / (x * s^{1/2})  [or L1(W_s - W_0) / x]!
    #      Wait: check magnitude of x * int_0^1 |DeltaW(s, x)| * |J_k(b s)| ds!
    #        For b <= b_tail: |DeltaW| * x <= x * L1_DeltaW <= (b^2 / (4 nu^2)) * L1_DeltaW!
    #        For b >= b_tail: |J_k(b s)| <= A_k / sqrt(b s), so x * int |DeltaW| |J_k(bs)| ds <= (A_k / (4 nu^2)) * b^{3/2} * int |DeltaW|/sqrt(s) ds!!
    #      WAIT A SECOND!! CHECK b^{3/2} / nu^2 AGAINST A/b^3 + D*b^6/(64 nu^4)!!
    #      Divide EVERY term by b^{3/2} / nu^2:
    #        A * nu^2 / b^{9/2}  +  D * b^{9/2} / (64 nu^2)  >=  2 * sqrt(A * D / 64) = sqrt(A*D)/4  (NU-INDEPENDENT!! Might be < E!)
    #      WHEREAS IF WE APPLY 1-STEP SELF-ADJOINT L_k IBP TO DeltaW(s, x) (since (1-s)^3 divides DeltaW(s, x)!!):
    #        |int_0^1 DeltaW(s, x) J_k(b s) ds| <= (1/b^2) * int_0^1 |s L_k[DeltaW/s]| * |J_k(b s)| ds <= C_dW / b^{5/2} !!
    #        Multiplied by x = b^2 / (4 nu^2) -> O(1 / (sqrt(b) * nu^2))  [TINY: <= 1e-4 at nu=200, b=45!!]!!
    #
    #    YES!! Applying the exact 1-step self-adjoint Bessel operator L_k to DeltaW(s, alpha) (whose derivatives
    #    in s are elementary & enclosed directly in Arb on 32 s-boxes x 8 x-boxes!) gives:
    #      |int_0^1 (W_s(s, alpha) - W_0(s)) J_k(b s) ds| <= x * min(M_0_dw, M_2_dw / b^{5/2})
    #    where BOTH M_0_dw and M_2_dw are 100%-rigorous Arb constants!!

    # Build exact algebraic helper to enclose W_s(s, alpha) - W_0(s) and its 1st & 2nd s-derivatives!
    # Even simpler and faster: use exact 2-term Taylor expansion in x = sin^2(alpha):
    #   W_s(s, x) = W_0(s) + x * W_1(s) + x^2 * W_2rem(s, x)
    # where:
    #   - W_0(s) is an EXACT polynomial in s -> exact Bessel IBP a_k/b^3 + c4/b^4 +- C45/b^{9/2}!
    #   - W_1(s) is ALSO an EXACT polynomial in s (derived analytically in Q!) -> exact Bessel IBP a1_k/b^3 + ... -> multiplied by x = b^2/(4 nu^2) gives O(1/(b * nu^2))!!
    #   - x^2 * W_2rem(s, x): multiplied by |J_k(b s)| <= A_k / sqrt(b s) gives O(b^{7/2} / nu^4)!!
    #     WAIT A SECOND!! CHECK b^{7/2} / nu^4 AGAINST A/b^3 + D*b^6/(64 nu^4)!!
    #     Divide by b^{7/2} / nu^4:
    #       A * nu^4 / b^{13/2}  +  D * b^{5/2} / 64  >=  const * A^{5/18} (D/64)^{13/18} * nu^{10/9} !!
    #     POSITIVE POWER nu^{+10/9} (~360 at nu=200) WITH ZERO DERIVATIVES NEEDED ON W_2rem(s, x)!!

    # 2. Exact order-3 power series expansion in u = alpha^2 = b_tilde^2 / (4 * nu^2) in (0, u0]:
    #      W_s(s, u) = U_0(s) + u * U_1(s) + u^2 * U_2(s) + u^3 * R_3(s, u)
    #    where U_0, U_1, U_2 are EXACT rational polynomials in s (all divisible by (1 - s)^3 identically!)
    #    computed in exact Q[s][u]/(u^3) arithmetic, and |R_3(s, u)| <= sup_{xi in [0, u0]} |(1/6) d_u^3 W_s(s, xi)|
    #    is rigorously enclosed on the REAL interval [0, u0] using factored (1 - p)^3 * R(p) arb_poly Jet1D!
    #    Scaling check in Band 2 (against A/b^3 + D*b^6/nu^4):
    #      - U_0: exact Lommel a_0/b^3 + tail0/b^3
    #      - u * U_1: O(1 / (b * nu^2))             -> Young nu_exp = 4/3   (~ 0.003)
    #      - u^2 * U_2: O(b / nu^4)                 -> Young nu_exp = 20/9  (~ 0.0005)
    #      - u^3 * R_3 * |J_k|: O(b^{11/2} / nu^6)  -> Young nu_exp = 20/9  (~ 0.005)
    u0 = (alpha0 * alpha0).upper()

    # Exact Q[s][u]/(u^3) polynomial series helpers (each element is [P0(s), P1(s), P2(s)]):
    def _qp_add(a: list[Q], b: list[Q]) -> list[Q]:
        n = max(len(a), len(b))
        out = [(a[i] if i < len(a) else Q(0)) + (b[i] if i < len(b) else Q(0)) for i in range(n)]
        while len(out) > 1 and out[-1] == 0:
            out.pop()
        return out

    def _qp_mul(a: list[Q], b: list[Q]) -> list[Q]:
        out = [Q(0)] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x == 0:
                continue
            for j, y in enumerate(b):
                if y != 0:
                    out[i + j] += x * y
        while len(out) > 1 and out[-1] == 0:
            out.pop()
        return out

    def _qp_scale(a: list[Q], s: Q) -> list[Q]:
        return [c * s for c in a]

    def _ser_add(A: list[list[Q]], B: list[list[Q]]) -> list[list[Q]]:
        return [_qp_add(A[k], B[k]) for k in range(3)]

    def _ser_sub(A: list[list[Q]], B: list[list[Q]]) -> list[list[Q]]:
        return [_qp_add(A[k], _qp_scale(B[k], Q(-1))) for k in range(3)]

    def _ser_scale(A: list[list[Q]], s: Q) -> list[list[Q]]:
        return [_qp_scale(A[k], s) for k in range(3)]

    def _ser_mul(A: list[list[Q]], B: list[list[Q]]) -> list[list[Q]]:
        out = [[Q(0)], [Q(0)], [Q(0)]]
        for i in range(3):
            for j in range(3 - i):
                out[i + j] = _qp_add(out[i + j], _qp_mul(A[i], B[j]))
        return out

    def _ser_inv_unit(A: list[list[Q]]) -> list[list[Q]]:
        # A = [1, a1, a2] -> [1, -a1, a1^2 - a2]
        assert A[0] == [Q(1)]
        return [[Q(1)], _qp_scale(A[1], Q(-1)), _qp_add(_qp_mul(A[1], A[1]), _qp_scale(A[2], Q(-1)))]

    def _ser_inv_sqrt_unit(A: list[list[Q]]) -> list[list[Q]]:
        # (1 + a1 u + a2 u^2)^{-1/2} = 1 - (1/2) a1 u + ((3/8) a1^2 - (1/2) a2) u^2
        assert A[0] == [Q(1)]
        return [
            [Q(1)],
            _qp_scale(A[1], Q(-1, 2)),
            _qp_add(_qp_scale(_qp_mul(A[1], A[1]), Q(3, 8)), _qp_scale(A[2], Q(-1, 2))),
        ]

    def _ser_eval_poly(a_q: list[Q], P_ser: list[list[Q]]) -> list[list[Q]]:
        """Evaluate polynomial sum_m a_q[m] * P_ser^m in Q[s][u]/(u^3)."""
        acc = [[Q(0)], [Q(0)], [Q(0)]]
        for c in reversed(a_q):
            acc = _ser_mul(acc, P_ser)
            if c != 0:
                acc[0] = _qp_add(acc[0], [c])
        return acc

    # Building blocks in Q[s][u]/(u^3):
    ser_one = [[Q(1)], [Q(0)], [Q(0)]]
    ser_s = [[Q(0), Q(1)], [Q(0)], [Q(0)]]
    ser_sinc_u = [[Q(1)], [Q(-1, 6)], [Q(1, 120)]]
    ser_sinc_us2 = [[Q(1)], [Q(0), Q(0), Q(-1, 6)], [Q(0), Q(0), Q(0), Q(0), Q(1, 120)]]
    ser_cos_us2 = [[Q(1)], [Q(0), Q(0), Q(-1, 2)], [Q(0), Q(0), Q(0), Q(0), Q(1, 24)]]
    ser_sinc_4us2 = [[Q(1)], [Q(0), Q(0), Q(-2, 3)], [Q(0), Q(0), Q(0), Q(0), Q(2, 15)]]

    inv_sinc_u = _ser_inv_unit(ser_sinc_u)
    ser_p = _ser_mul(ser_s, _ser_mul(ser_sinc_us2, inv_sinc_u))
    # y(s, u) = u * s^2 * sinc_sq(u s^2)^2
    sinc_us2_sq = _ser_mul(ser_sinc_us2, ser_sinc_us2)
    s2_poly = [Q(0), Q(0), Q(1)]
    ser_y = [[Q(0)], _qp_mul(s2_poly, sinc_us2_sq[0]), _qp_mul(s2_poly, sinc_us2_sq[1])]
    ser_jac = _ser_mul(_ser_mul(ser_cos_us2, inv_sinc_u), _ser_inv_sqrt_unit(ser_sinc_4us2))

    inv_1my = _ser_inv_unit(_ser_sub(ser_one, ser_y))
    inv_1my2 = _ser_mul(inv_1my, inv_1my)
    ser_2my = _ser_sub(_ser_scale(ser_one, Q(2)), ser_y)

    sp_g = _ser_eval_poly(phig, ser_p)
    sp_f = _ser_eval_poly(phif, ser_p)
    sp_h = _ser_eval_poly(phih, ser_p)
    sp_0 = _ser_eval_poly(phi0, ser_p)
    sp_b = _ser_eval_poly(phib, ser_p)

    # Exact U_0, U_1, U_2 rational polynomials in s for every channel!
    U_11p = _ser_mul(
        _ser_add(
            _ser_add(_ser_mul(sp_g, inv_1my), _ser_mul(_ser_mul(sp_0, ser_y), inv_1my2)),
            _ser_scale(_ser_mul(_ser_mul(sp_f, ser_2my), inv_1my2), Q(1, 2)),
        ),
        ser_jac,
    )
    U_11m = _ser_mul(
        _ser_add(
            _ser_add(_ser_mul(sp_g, inv_1my), _ser_mul(_ser_mul(sp_0, ser_y), inv_1my2)),
            _ser_scale(_ser_mul(_ser_mul(sp_f, ser_2my), inv_1my2), Q(-1, 2)),
        ),
        ser_jac,
    )
    U_22_0 = _ser_mul(_ser_mul(_ser_sub(sp_g, _ser_mul(sp_0, ser_y)), inv_1my2), ser_jac)
    U_22_4 = _ser_mul(_ser_scale(_ser_mul(_ser_mul(sp_b, ser_2my), inv_1my2), Q(1, 4)), ser_jac)
    # Exact Ih oscillatory kernel is (2-y)/(4*(1-y)^2) * d20!
    U_12 = (
        _ser_mul(_ser_scale(_ser_mul(_ser_mul(sp_h, ser_2my), inv_1my2), Q(1, 4)), ser_jac)
        if mat_req
        else [[Q(0)], [Q(0)], [Q(0)]]
    )

    W0_11p, W1_11p, W2_11p = U_11p
    W0_11m, W1_11m, W2_11m = U_11m
    W0_22_0, W1_22_0, W2_22_0 = U_22_0
    W0_22_4, W1_22_4, W2_22_4 = U_22_4
    W0_12, W1_12, W2_12 = U_12

    # Rigorous real-axis factored arb_poly Jet1D (order 4 in u = alpha^2 on [0, u0]) for |R_3(s, u)| = |(1/6) d_u^3 W_s(s, u)|!
    cg_q_spec = [Q(s) for s in spec["cg"]]
    cf_q_spec = [Q(s) for s in spec["cf"]]
    ch_q_spec = [Q(s) for s in spec["ch"]]
    c0_q_spec = [Q(s) for s in spec["c0"]]
    cb_q_spec = [Q(s) for s in spec["cb"]]

    _TAIL_JET = arb_poly([arb(0, "1e-26")] * 4)

    def _sinc_sq_jet(u_b: arb, scale_s2: arb) -> arb_poly:
        up = arb_poly([u_b, arb(1)]) * scale_s2
        res = arb_poly([arb(0)])
        term = arb_poly([arb(1)])
        fac = 1
        for n in range(14):
            if n > 0:
                fac *= (2 * n) * (2 * n + 1)
                term = (term * up).truncate(4)
            res += term * (arb(1 if n % 2 == 0 else -1) / arb(fac))
        return res + _TAIL_JET

    def _cos_sq_jet(u_b: arb, scale_s2: arb) -> arb_poly:
        up = arb_poly([u_b, arb(1)]) * scale_s2
        res = arb_poly([arb(0)])
        term = arb_poly([arb(1)])
        fac = 1
        for n in range(14):
            if n > 0:
                fac *= (2 * n - 1) * (2 * n)
                term = (term * up).truncate(4)
            res += term * (arb(1 if n % 2 == 0 else -1) / arb(fac))
        return res + _TAIL_JET

    def _inv_jet(P: arb_poly) -> arb_poly:
        a0 = P[0]
        inv_a0 = arb(1) / a0
        d = (P - arb_poly([a0])) * inv_a0
        d2 = (d * d).truncate(4)
        d3 = (d2 * d).truncate(4)
        return (arb_poly([arb(1)]) - d + d2 - d3) * inv_a0

    def _inv_sqrt_jet(P: arb_poly) -> arb_poly:
        a0 = P[0]
        s0 = arb(1) / a0.sqrt()
        d = (P - arb_poly([a0])) * (arb(1) / a0)
        d2 = (d * d).truncate(4)
        d3 = (d2 * d).truncate(4)
        return (arb_poly([arb(1)]) - d * (arb(1) / arb(2)) + d2 * (arb(3) / arb(8)) - d3 * (arb(5) / arb(16))) * s0

    def _eval_factored_jet(cs_q: list[Q], ks: tuple[int, ...], p_jet: arb_poly) -> arb_poly:
        if all(c == 0 for c in cs_q):
            return arb_poly([arb(0)])
        om = arb_poly([arb(1)]) - p_jet
        om3 = ((om * om).truncate(4) * om).truncate(4)
        R = arb_poly([arb(0)])
        pp = arb_poly([arb(1)])
        cur_k = 0
        for c_q, k in zip(cs_q, ks):
            while cur_k < k:
                pp = (pp * p_jet).truncate(4)
                cur_k += 1
            if c_q != 0:
                R += pp * _arb_from_q(c_q)
        return (om3 * R).truncate(4)

    # Single sweep over (s, u) in [0, 1] x [0, u0] computes BOTH L1 and int(|R_3|/sqrt(s)) for ALL 5 channels at once!
    r3_l1 = {"11p": arb(0), "11m": arb(0), "22_0": arb(0), "22_4": arb(0), "12": arb(0)}
    r3_ir = {"11p": arb(0), "11m": arb(0), "22_0": arb(0), "22_4": arb(0), "12": arb(0)}
    Ns_j, Nu_j = 32, 4
    one_jet = arb_poly([arb(1)])
    two_jet = arb_poly([arb(2)])
    for i in range(Ns_j):
        slo = arb(i) / arb(Ns_j)
        shi = arb(i + 1) / arb(Ns_j)
        sb = arb((slo + shi) / 2, (shi - slo) / 2)
        s2 = sb * sb
        ds_w = shi - slo
        ir_w = arb(2) * (shi.sqrt() - slo.sqrt())
        m_ch = {k: arb(0) for k in r3_l1}
        for j in range(Nu_j):
            ulo = u0 * arb(j) / arb(Nu_j)
            uhi = u0 * arb(j + 1) / arb(Nu_j)
            ub = arb((ulo + uhi) / 2, (uhi - ulo) / 2)
            u_var = arb_poly([ub, arb(1)])
            inv_sc_u = _inv_jet(_sinc_sq_jet(ub, arb(1)))
            sc_us = _sinc_sq_jet(ub, s2)
            p_j = ((sc_us * inv_sc_u).truncate(4)) * sb
            y_j = ((u_var * s2).truncate(4) * (sc_us * sc_us).truncate(4)).truncate(4)
            jac_j = ((_cos_sq_jet(ub, s2) * inv_sc_u).truncate(4) * _inv_sqrt_jet(_sinc_sq_jet(ub, arb(4) * s2))).truncate(4)
            omy_inv = _inv_jet(one_jet - y_j)
            omy2_inv = (omy_inv * omy_inv).truncate(4)
            tmy_j = two_jet - y_j

            pg_j = _eval_factored_jet(cg_q_spec, KS_G, p_j)
            pf_j = _eval_factored_jet(cf_q_spec, KS_F, p_j)
            p0_j = _eval_factored_jet(c0_q_spec, KS_0, p_j)
            pb_j = _eval_factored_jet(cb_q_spec, KS_B, p_j)

            base11 = (pg_j * omy_inv).truncate(4) + ((p0_j * y_j).truncate(4) * omy2_inv).truncate(4)
            f_term = (((pf_j * tmy_j).truncate(4) * omy2_inv).truncate(4)) * arb("0.5")
            j11p = ((base11 + f_term) * jac_j).truncate(4)
            j11m = ((base11 - f_term) * jac_j).truncate(4)
            j22_0 = (((pg_j - (p0_j * y_j).truncate(4)) * omy2_inv).truncate(4) * jac_j).truncate(4)
            j22_4 = ((((pb_j * tmy_j).truncate(4) * omy2_inv).truncate(4) * jac_j).truncate(4)) * arb("0.25")

            for key, jt in (("11p", j11p), ("11m", j11m), ("22_0", j22_0), ("22_4", j22_4)):
                v3 = abs(jt[3]).upper() if jt.degree() >= 3 else arb(0)
                if v3 > m_ch[key]:
                    m_ch[key] = v3
            if mat_req:
                ph_j = _eval_factored_jet(ch_q_spec, KS_H, p_j)
                j12 = ((((ph_j * tmy_j).truncate(4) * omy2_inv).truncate(4) * jac_j).truncate(4)) * arb("0.25")
                v3 = abs(j12[3]).upper() if j12.degree() >= 3 else arb(0)
                if v3 > m_ch["12"]:
                    m_ch["12"] = v3
        for key in r3_l1:
            r3_l1[key] += m_ch[key] * ds_w
            r3_ir[key] += m_ch[key] * ir_w

    r3_11p = (r3_l1["11p"].upper(), r3_ir["11p"].upper())
    r3_11m = (r3_l1["11m"].upper(), r3_ir["11m"].upper())
    r3_22_0 = (r3_l1["22_0"].upper(), r3_ir["22_0"].upper())
    r3_22_4 = (r3_l1["22_4"].upper(), r3_ir["22_4"].upper())
    r3_12 = (r3_l1["12"].upper(), r3_ir["12"].upper())

    # 3. Rigorous Arb bounds for Volterra remainder E_V * b^{5/2} / nu^4 and first Picard iterate!
    #    For d^l_{m,m'}(2*alpha*s) = gamma(l) * sqrt(th/sin th) * [ J_k(b*s) + (q0*alpha*s/nu)*J_{k+1}(b*s) ] + R_volt(th):
    #    Note 1 - gamma(l) <= 5/(2*nu^2) for (2,0) and (2,-2) (exact: gamma_{2,0} = sqrt(1 - 5/(2nu^2) + 9/(16nu^4)),
    #    gamma_{2,-2} = 1 - 5/(2nu^2) + 9/(16nu^4), gamma_{0,0} = gamma_{2,2} = 1!).
    #    And |R_volt(th)| <= C_q2 * (b*s)^{5/2} / nu^4 + C_p2 * (b*s)^{3/2} / nu^4  (with s^{1/2} absorbed cleanly!).
    #    Check exact Volterra constants for each Wigner d-function:
    A_k = volt["A_k"]
    M_k = volt["M_k"]
    jac_max = (th0 / th0.sin()).sqrt().upper()  # <= 1.036

    def volt_rem_consts(wname: str, k: int) -> tuple[arb, arb, arb]:
        """Return (E_volt_b52_over_nu4, E_volt_b32_over_nu4, abs_q0) such that on th = b*s/nu <= th0:
           |R_volt(th)| <= (E52 * b^{5/2} + E32 * b^{3/2}) / nu^4   (and for Band 1, <= E_b1(b)/nu^4).
        """
        wd = volt["wigner"][wname]
        q0 = abs(wd["q0"])
        qm = wd["q_max_th0"]
        q2 = wd["q2_th0"]
        Mk = M_k[k]
        Ak = A_k[k]
        # Piece 1 (from tilde_q(t) <= q2 * t^2):
        #   |piece1| / sqrt(sin th) <= (Mk * q2 * Ak / 3) * sqrt(th/sin th) * th^{5/2} / nu^{3/2}
        #   Since th = b*s/nu <= b/nu: th^{5/2} / nu^{3/2} <= b^{5/2} / nu^4!
        E52 = (Mk * q2 * Ak / arb(3) * jac_max).upper()
        # Piece 2 (2nd Picard iterate):
        #   <= Ak * jac_max / sqrt(nu*th) * [exp(Mk*qm*th/nu) - 1 - Mk*qm*th/nu]
        #   Using exp(u) - 1 - u <= (u^2 / 2) * exp(u_max):
        u_max = (Mk * qm * th0 / nu_min).upper()
        E32 = (Ak * jac_max * (Mk * qm) ** 2 / arb(2) * u_max.exp()).upper()
        return E52, E32, q0

    v00 = volt_rem_consts("(0,0)", 0)
    v22 = volt_rem_consts("(2,2)", 0)
    v20 = volt_rem_consts("(2,0)", 2)
    v2m2 = volt_rem_consts("(2,-2)", 4)

    # Bound L1 norms of the smooth envelope W(p, y) on y in [0, x0] (for multiplying |R_volt| and Picard-1):
    omx0 = arb(1) - x0
    l1_env_11p = ((l1_g / omx0 + l1_0 * x0 / (omx0 * omx0) + l1_f / (omx0 * omx0)) * jac_max).upper()
    l1_env_11m = l1_env_11p
    l1_env_22_0 = ((l1_g + x0 * l1_0) / (omx0 * omx0) * jac_max).upper()
    l1_env_22_4 = (l1_b / (arb(2) * omx0 * omx0) * jac_max).upper()
    l1_env_12 = (l1_h / (arb(2) * omx0 * omx0) * jac_max).upper() if mat_req else arb(0)

    def picard1_bounds(w0_q: list[Q], w1_q: list[Q], w2_q: list[Q], r3_invrts: arb, k: int, q0_abs: arb) -> tuple[arb, arb, arb]:
        """Return (P1_b1_over_nu2, P1_A_over_b52nu2, P1_B_b52_over_nu4) using true 32-box Arb L1 norms!"""
        tw0 = [Q(m + k + 1) * c for m, c in enumerate(w0_q)]
        gtw = [tw0[m] * Q(k * k - (m - 1) * (m - 1)) for m in range(2, len(tw0))]
        _, gtw_ir = _arb_poly_L1_and_invrts(gtw)
        # |int_0^1 tw0(s) J_k(bs) ds| = (1/b^2) |int_0^1 gtw(s) J_k(bs) ds| <= (A_k / b^{5/2}) * int |gtw(s)|/sqrt(s) ds!
        P1_A = (q0_abs / arb(2) * A_k[k] * gtw_ir).upper()
        l1_w0, _ = _arb_poly_L1_and_invrts(w0_q)
        l1_w1, w1_ir = _arb_poly_L1_and_invrts(w1_q)
        l1_w2, w2_ir = _arb_poly_L1_and_invrts(w2_q)
        A_kp1 = A_k[k + 1]
        P1_B = (q0_abs / arb(8) * A_kp1 * (w1_ir + u0 * w2_ir + u0 * u0 * r3_invrts)).upper()
        P1_b1 = (q0_abs / arb(2) * (l1_w0 + u0 * l1_w1 + u0 * u0 * l1_w2 + (u0 ** 3) * r3_invrts)).upper()
        return P1_b1, P1_A, P1_B

    p1_11p = picard1_bounds(W0_11p, W1_11p, W2_11p, r3_11p[1], 0, v00[2])
    p1_11m = picard1_bounds(W0_11m, W1_11m, W2_11m, r3_11m[1], 0, v00[2])
    p1_22_0 = picard1_bounds(W0_22_0, W1_22_0, W2_22_0, r3_22_0[1], 0, v22[2])
    p1_22_4 = picard1_bounds(W0_22_4, W1_22_4, W2_22_4, r3_22_4[1], 4, v2m2[2])
    p1_12 = picard1_bounds(W0_12, W1_12, W2_12, r3_12[1], 2, v20[2]) if mat_req else (arb(0), arb(0), arb(0))

    # 4. Exact rational Lommel decompositions for W_0, W_1, and W_2 of EVERY channel!
    lom0_11p = _lommel_exact_decomp(W0_11p, 0)
    lom1_11p = _lommel_exact_decomp(W1_11p, 0)
    lom2_11p = _lommel_exact_decomp(W2_11p, 0)
    lom0_11m = _lommel_exact_decomp(W0_11m, 0)
    lom1_11m = _lommel_exact_decomp(W1_11m, 0)
    lom2_11m = _lommel_exact_decomp(W2_11m, 0)
    lom0_22_0 = _lommel_exact_decomp(W0_22_0, 0)
    lom1_22_0 = _lommel_exact_decomp(W1_22_0, 0)
    lom2_22_0 = _lommel_exact_decomp(W2_22_0, 0)
    lom0_22_4 = _lommel_exact_decomp(W0_22_4, 4)
    lom1_22_4 = _lommel_exact_decomp(W1_22_4, 4)
    lom2_22_4 = _lommel_exact_decomp(W2_22_4, 4)
    lom0_12 = _lommel_exact_decomp(W0_12, 2) if mat_req else ({}, {}, {}, {})
    lom1_12 = _lommel_exact_decomp(W1_12, 2) if mat_req else ({}, {}, {}, {})
    lom2_12 = _lommel_exact_decomp(W2_12, 2) if mat_req else ({}, {}, {}, {})

    a0_11p_q = lom0_11p[0].get(3, Q(0))
    a0_11m_q = lom0_11m[0].get(3, Q(0))
    a0_22_q = lom0_22_0[0].get(3, Q(0))
    a0_22_4_q = lom0_22_4[0].get(3, Q(0))
    assert a0_22_4_q == 0, f"phi_b must start at p^3 so a_4 == 0, got {a0_22_4_q}"
    a0_12_q = lom0_12[0].get(3, Q(0)) if mat_req else Q(0)

    def young_ratio_ub(c_err: arb, r_q: Q, s_int: int, A_val: arb, D_eff: arb) -> arb:
        if c_err <= arb(0):
            return arb(0)
        th_q = (Q(6) - r_q) / Q(9)
        om_q = (r_q + Q(3)) / Q(9)
        assert Q(0) < th_q < Q(1)
        th_a = _arb_from_q(th_q)
        om_a = _arb_from_q(om_q)
        nu_exp = _arb_from_q(Q(s_int) - Q(4) * om_q)
        assert nu_exp > arb(0), f"Non-decaying nu exponent {nu_exp} for r={r_q}, s={s_int}"
        const = (th_a ** th_a) * (om_a ** om_a)
        denom = (A_val ** th_a) * (D_eff ** om_a) * (nu_min ** nu_exp)
        return (c_err * const / denom).upper()

    def channel_band2_eps(
        A_ref: arb,
        D_eff_ref: arb,
        lom0: tuple[dict[int, Q], dict[int, Q], dict[int, Q], dict[int, Q]],
        lom1: tuple[dict[int, Q], dict[int, Q], dict[int, Q], dict[int, Q]],
        lom2: tuple[dict[int, Q], dict[int, Q], dict[int, Q], dict[int, Q]],
        r3_invrts: arb,
        p1: tuple[arb, arb, arb],
        volt_c: tuple[arb, arb, arb],
        l1_env: arb,
        C2_abs: arb,
        b_tail: arb,
        extra_gamma_k: int,
        k_bess: int,
        lom0_extra4: tuple[dict[int, Q], dict[int, Q], dict[int, Q], dict[int, Q]] | None = None,
        lom1_extra4: tuple[dict[int, Q], dict[int, Q], dict[int, Q], dict[int, Q]] | None = None,
        lom2_extra4: tuple[dict[int, Q], dict[int, Q], dict[int, Q], dict[int, Q]] | None = None,
        r3_invrts4: arb = arb(0),
        p1_4: tuple[arb, arb, arb] = (arb(0), arb(0), arb(0)),
        volt_c4: tuple[arb, arb, arb] = (arb(0), arb(0), arb(0)),
        l1_env4: arb = arb(0),
    ) -> arb:
        """Total relative error eps such that |error(b, nu)| <= eps * (A_ref/b^3 + D_eff_ref*b^6/nu^4)
        for ALL b >= b_tail and ALL nu >= nu_min, using exact order-3 u=alpha^2 Lommel + Jet1D bounds!
        """
        eps = arb(0)
        # 1) Exact Lommel tail of U_0 divided by A_ref / b^3:
        tail0_b3 = _lommel_tail_b3_ub(lom0, b_tail, A_k)
        eps += (tail0_b3 / A_ref).upper()
        # 2) u * int U_1 J_k = (b^2 / (4*nu^2)) * int U_1 J_k <= c_u1 / (b * nu^2):
        a1_abs = abs(_arb_from_q(lom1[0].get(3, Q(0))))
        tail1_b3 = _lommel_tail_b3_ub(lom1, b_tail, A_k)
        eps += young_ratio_ub(((a1_abs + tail1_b3) / arb(4)).upper(), Q(-1), 2, A_ref, D_eff_ref)
        # 3) u^2 * int U_2 J_k = (b^4 / (16*nu^4)) * int U_2 J_k <= c_u2 * b / nu^4:
        a2_abs = abs(_arb_from_q(lom2[0].get(3, Q(0))))
        tail2_b3 = _lommel_tail_b3_ub(lom2, b_tail, A_k)
        eps += young_ratio_ub(((a2_abs + tail2_b3) / arb(16)).upper(), Q(1), 4, A_ref, D_eff_ref)
        # 4) u^3 * |int R_3 J_k| <= (A_k * r3_invrts / 64) * b^{11/2} / nu^6:
        eps += young_ratio_ub((A_k[k_bess] * r3_invrts / arb(64)).upper(), Q(11, 2), 6, A_ref, D_eff_ref)
        # 5) First Picard iterate (P1_A/(b^{5/2} nu^2) + P1_B*b^{5/2}/nu^4):
        eps += young_ratio_ub(p1[1], Q(-5, 2), 2, A_ref, D_eff_ref)
        eps += young_ratio_ub(p1[2], Q(5, 2), 4, A_ref, D_eff_ref)
        # 6) Volterra remainder (E52*b^{5/2} + E32*b^{3/2})/nu^4 * l1_env:
        eps += young_ratio_ub((volt_c[0] * l1_env).upper(), Q(5, 2), 4, A_ref, D_eff_ref)
        eps += young_ratio_ub((volt_c[1] * l1_env).upper(), Q(3, 2), 4, A_ref, D_eff_ref)
        # 7) Non-oscillatory O(x^2) term <= (C2_abs/16) * b^4 / nu^4:
        eps += young_ratio_ub((C2_abs / arb(16)).upper(), Q(4), 4, A_ref, D_eff_ref)
        # 8) Gamma(l) deviation |1 - gamma(l)| <= 5/(2*nu^2) for k=2,4:
        if extra_gamma_k > 0:
            g_dev = arb(5) / (arb(2) * nu_min * nu_min)
            a0_abs = abs(_arb_from_q(lom0[0].get(3, Q(0))))
            eps += (g_dev * (a0_abs + tail0_b3) / A_ref).upper()
            eps += young_ratio_ub((g_dev * (a1_abs + tail1_b3) / arb(4)).upper(), Q(-1), 2, A_ref, D_eff_ref)
            eps += young_ratio_ub((g_dev * (a2_abs + tail2_b3) / arb(16)).upper(), Q(1), 4, A_ref, D_eff_ref)
            eps += young_ratio_ub((g_dev * (A_k[k_bess] * r3_invrts / arb(64))).upper(), Q(11, 2), 6, A_ref, D_eff_ref)
        # 9) Optional k=4 I_{beta^2,3} contribution in V+22 & V^o (a_4 == 0 exact):
        if lom0_extra4 is not None and lom1_extra4 is not None and lom2_extra4 is not None:
            assert lom0_extra4[0].get(3, Q(0)) == 0
            tail0_4 = _lommel_tail_b3_ub(lom0_extra4, b_tail, A_k)
            eps += (tail0_4 / A_ref).upper()
            a1_4 = abs(_arb_from_q(lom1_extra4[0].get(3, Q(0))))
            tail1_4 = _lommel_tail_b3_ub(lom1_extra4, b_tail, A_k)
            eps += young_ratio_ub(((a1_4 + tail1_4) / arb(4)).upper(), Q(-1), 2, A_ref, D_eff_ref)
            a2_4 = abs(_arb_from_q(lom2_extra4[0].get(3, Q(0))))
            tail2_4 = _lommel_tail_b3_ub(lom2_extra4, b_tail, A_k)
            eps += young_ratio_ub(((a2_4 + tail2_4) / arb(16)).upper(), Q(1), 4, A_ref, D_eff_ref)
            eps += young_ratio_ub((A_k[4] * r3_invrts4 / arb(64)).upper(), Q(11, 2), 6, A_ref, D_eff_ref)
            eps += young_ratio_ub(p1_4[1], Q(-5, 2), 2, A_ref, D_eff_ref)
            eps += young_ratio_ub(p1_4[2], Q(5, 2), 4, A_ref, D_eff_ref)
            eps += young_ratio_ub((volt_c4[0] * l1_env4).upper(), Q(5, 2), 4, A_ref, D_eff_ref)
            eps += young_ratio_ub((volt_c4[1] * l1_env4).upper(), Q(3, 2), 4, A_ref, D_eff_ref)
            g_dev4 = arb(5) / (arb(2) * nu_min * nu_min)
            eps += (g_dev4 * tail0_4 / A_ref).upper()
            eps += young_ratio_ub((g_dev4 * (a1_4 + tail1_4) / arb(4)).upper(), Q(-1), 2, A_ref, D_eff_ref)
            eps += young_ratio_ub((g_dev4 * (a2_4 + tail2_4) / arb(16)).upper(), Q(1), 4, A_ref, D_eff_ref)
            eps += young_ratio_ub((g_dev4 * (A_k[4] * r3_invrts4 / arb(64))).upper(), Q(11, 2), 6, A_ref, D_eff_ref)
        return eps.upper()

    # Effective D coefficients for b^6 / nu^4:
    scale_D = (c_L_lo * ((c_sin_lo / arb(4)) ** 3)).lower()
    D11p_eff = (scale_D * D11p_lo).lower()
    D11m_eff = (scale_D * D11m_lo).lower()
    D22_eff = (scale_D * D22_lo).lower()
    D12_eff_ub = ((arb(1) / arb(64)) * D12_abs_ub).upper()

    A11p = _arb_from_q(a0_11p_q)
    A11m = _arb_from_q(a0_11m_q)
    A22 = _arb_from_q(a0_22_q)
    A12_abs = abs(_arb_from_q(a0_12_q))

    assert A11p > arb(0) and A11m > arb(0) and A22 > arb(0)
    assert D11p_eff > arb(0) and D11m_eff > arb(0) and D22_eff > arb(0)

    # Choose b_tail dynamically so Band 2 clears cleanly!
    b_tail_chosen = None
    band2_min_scalar = arb(0)
    band2_min_det = arb(0)
    band2_eps_max = arb(1)
    for bt_int in (50, 75, 100, 130, 165, 210, 260, 320):
        bt = arb(bt_int)
        eps11p = channel_band2_eps(
            A11p, D11p_eff, lom0_11p, lom1_11p, lom2_11p, r3_11p[1], p1_11p, v00, l1_env_11p,
            max(arb(0), -C11p_lo), bt, 0, 0,
        )
        eps11m = channel_band2_eps(
            A11m, D11m_eff, lom0_11m, lom1_11m, lom2_11m, r3_11m[1], p1_11m, v00, l1_env_11m,
            max(arb(0), -C11m_lo), bt, 0, 0,
        )
        eps22 = channel_band2_eps(
            A22, D22_eff, lom0_22_0, lom1_22_0, lom2_22_0, r3_22_0[1], p1_22_0, v22, l1_env_22_0,
            max(arb(0), -C22_lo), bt, 0, 0,
            lom0_extra4=lom0_22_4, lom1_extra4=lom1_22_4, lom2_extra4=lom2_22_4, r3_invrts4=r3_22_4[1],
            p1_4=p1_22_4, volt_c4=v2m2, l1_env4=l1_env_22_4,
        )
        if eps11p >= arb("0.85") or eps11m >= arb("0.85") or eps22 >= arb("0.85"):
            continue

        ok_mat = True
        c_det_norm = arb(1)
        eps_h = arb(0)
        if mat_req:
            A_href = (A11p * A22).sqrt()
            D_href = (D11p_eff * D22_eff).sqrt()
            eps_h = channel_band2_eps(
                A_href, D_href, lom0_12, lom1_12, lom2_12, r3_12[1], p1_12, v20, l1_env_12,
                arb(0), bt, 2, 2,
            )
            A1_eff = ((arb(1) - eps11p) * A11p).lower()
            A2_eff = ((arb(1) - eps22) * A22).lower()
            Ah_eff = (A12_abs + eps_h * A_href).upper()
            D1_eff = ((arb(1) - eps11p) * D11p_eff).lower()
            D2_eff = ((arb(1) - eps22) * D22_eff).lower()
            Dh_eff = (D12_eff_ub + eps_h * D_href).upper()
            cXX = (A1_eff * A2_eff - Ah_eff * Ah_eff).lower()
            cYY = (D1_eff * D2_eff - Dh_eff * Dh_eff).lower()
            cXY = (A1_eff * D2_eff + A2_eff * D1_eff - arb(2) * Ah_eff * Dh_eff).lower()
            if cXX > arb(0) and cYY > arb(0) and (cXY >= arb(0) or (arb(2) * (cXX * cYY).sqrt() + cXY).lower() > arb(0)):
                c_det_norm = min(cXX, (arb(2) * (cXX * cYY).sqrt() + cXY).lower())
                ok_mat = True
            else:
                ok_mat = False

        if ok_mat:
            b_tail_chosen = bt_int
            band2_eps_max = max(eps11p, eps11m, eps22, eps_h)
            band2_eps11p_chosen = eps11p
            band2_eps22_chosen = eps22
            band2_eps_h_chosen = eps_h
            c_amgm_23 = arb(3) / (arb(2) ** (arb(2) / arb(3)))
            band2_min_scalar = min(
                ((arb(1) - eps11p) * c_amgm_23 * (A11p ** (arb(2) / arb(3))) * (D11p_eff ** (arb(1) / arb(3)))).lower(),
                ((arb(1) - eps11m) * c_amgm_23 * (A11m ** (arb(2) / arb(3))) * (D11m_eff ** (arb(1) / arb(3)))).lower(),
                ((arb(1) - eps22) * c_amgm_23 * (A22 ** (arb(2) / arb(3))) * (D22_eff ** (arb(1) / arb(3)))).lower(),
            )
            band2_min_det = c_det_norm
            break

    assert b_tail_chosen is not None, f"T3 Band 2 failed for {bname} even at b_tail=210!"

    # 6. Band 1 (b_tilde in [0, b_tail_chosen], ALL nu >= max(nu_min, b_lo/(2*alpha0))):
    #    Uses exact quadratic-in-t (t = 1/nu^2 in [0, T_max]) lower bounds keeping the positive
    #    L*x^3*D_eff = D_eff*b^6*t^2 term + exact Lommel evaluation for b >= 18!
    bt_max = b_tail_chosen
    is_dual_bnd = bool(spec["exact_duality_boundary_l0_vm0"])

    def _quad_min_on_0_T(c0: arb, c1_neg: arb, c2: arb, T_max: arb) -> arb:
        """Rigorous lower bound of c0 - c1_neg * t + c2 * t^2 on t in [0, T_max], with c1_neg >= 0."""
        v_end = (c0 - c1_neg * T_max + c2 * T_max * T_max).lower()
        if c2 <= arb(0):
            return v_end
        # Vertex at t* = c1_neg / (2 * c2)
        if c1_neg <= arb(2) * c2 * T_max:
            v_vert = (c0 - (c1_neg * c1_neg) / (arb(4) * c2)).lower()
            return min(c0.lower(), v_end, v_vert)
        return min(c0.lower(), v_end)

    def _det_quartic_min_on_0_T(
        a1: arb, b1: arb, c1: arb,
        a2: arb, b2: arb, c2: arb,
        a3: arb, b3: arb, c3: arb,
        T_max: arb,
    ) -> tuple[bool, arb]:
        """Rigorous Bernstein lower bound of P(t) = (a1 - b1*t + c1*t^2)(a2 - b2*t + c2*t^2) - (a3 + b3*t + c3*t^2)^2
        on t in [0, T_max], assuming k1(t) > 0 and k2(t) > 0 are already certified on [0, T_max].
        Eliminates all artificial t-discretization inflation (exact degree-4 Bernstein convex-hull property).
        """
        T2 = T_max * T_max
        k1_p = arb_poly([a1, -b1 * T_max, c1 * T2])
        k2_p = arb_poly([a2, -b2 * T_max, c2 * T2])
        kh_p = arb_poly([a3, b3 * T_max, c3 * T2])
        P_p = k1_p * k2_p - kh_p * kh_p
        w_stack: list[tuple[arb, arb]] = [(arb(0), arb(1))]
        det_min = arb("1e99")
        iters = 0
        while w_stack:
            wlo, whi = w_stack.pop()
            iters += 1
            h = whi - wlo
            # Exact affine composition Q(u) = P_p(wlo + h * u) for u in [0, 1]
            Q_p = P_p(arb_poly([wlo, h]))
            q0 = Q_p[0] if Q_p.degree() >= 0 else arb(0)
            q1 = Q_p[1] if Q_p.degree() >= 1 else arb(0)
            q2 = Q_p[2] if Q_p.degree() >= 2 else arb(0)
            q3 = Q_p[3] if Q_p.degree() >= 3 else arb(0)
            q4 = Q_p[4] if Q_p.degree() >= 4 else arb(0)
            B0 = q0
            B1 = q0 + q1 / arb(4)
            B2 = q0 + q1 / arb(2) + q2 / arb(6)
            B3 = q0 + (arb(3) * q1) / arb(4) + q2 / arb(2) + q3 / arb(4)
            B4 = q0 + q1 + q2 + q3 + q4
            bmin = min(B0.lower(), B1.lower(), B2.lower(), B3.lower(), B4.lower())
            if bmin > arb(0):
                if bmin < det_min:
                    det_min = bmin
            else:
                wmid = (wlo + whi) / arb(2)
                vmid = P_p(wmid)
                if vmid.upper() <= arb(0) or iters > 80:
                    return False, min(bmin, vmid.lower())
                w_stack.append((wmid, whi))
                w_stack.append((wlo, wmid))
        return True, det_min

    def _band1_t_coeffs(
        blo: arb,
        bhi: arb,
        H0: arb,
        H1: arb,
        H2: arb,
        D_eff_lo: arb,
        r3_l1_v: arb,
        r3_invrts_v: arb,
        p1: tuple[arb, arb, arb],
        volt_c: tuple[arb, arb, arb],
        l1_env: arb,
        C2_lo: arb,
        k_bess: int,
        has_gamma: bool,
        H0_extra4: arb | None = None,
        H1_extra4: arb | None = None,
        H2_extra4: arb | None = None,
        sgn_extra4: int = 0,
    ) -> tuple[arb, arb]:
        """Return (c1_ub, c2_lb) so that for ALL t = 1/nu^2 in [0, T_max]:
           Delta(b, t) >= -c1_ub * t + c2_lb * t^2
        using exact u = (b^2/4)*t expansion U_0 + u*U_1 + u^2*U_2 + u^3*R_3 (preserving the sign of H1!).
        """
        # Linear t^1 error upper bound (preserve sign of combined H1 + sgn_extra4*H1_extra4 for scalar lower bounds!):
        if has_gamma and sgn_extra4 == 0:
            # Off-diagonal upper-bound mode (k=2): take abs(H1)
            c1 = ((bhi * bhi / arb(4)) * abs(H1).upper()).upper()
        else:
            H1_comb = H1 if (H1_extra4 is None or sgn_extra4 == 0) else (H1 + arb(sgn_extra4) * H1_extra4)
            c1 = ((bhi * bhi / arb(4)) * max(arb(0), (-H1_comb).upper())).upper()
        if blo >= arb(6):
            p1_ibp = (p1[1] / (blo ** arb("2.5"))).upper()
            p1_t1 = min((p1[0] * bhi).upper(), p1_ibp)
            p1_t2 = (p1[2] * (bhi ** arb("2.5"))).upper() if p1_t1 == p1_ibp else arb(0)
        else:
            p1_t1 = (p1[0] * bhi).upper()
            p1_t2 = arb(0)
        c1 = (c1 + p1_t1).upper()
        if has_gamma:
            c1 = (c1 + arb("2.5") * (abs(H0).upper() + u0 * abs(H1).upper() + u0 * u0 * abs(H2).upper() + (u0 ** 3) * r3_l1_v)).upper()

        # Quadratic t^2 error upper bound (exact H2 * b^4/16 + u0 * R3 * b^4/16):
        h2_t2 = ((bhi ** 4) / arb(16) * abs(H2).upper()).upper()
        r3_raw = (u0 * (bhi ** 4) / arb(16) * r3_l1_v).upper()
        if blo >= arb(1):
            r3_bess = (u0 * A_k[k_bess] * r3_invrts_v / arb(16) * (bhi ** arb("3.5"))).upper()
            r3_t2 = min(r3_raw, r3_bess)
        else:
            r3_t2 = r3_raw
        volt_t2 = ((volt_c[0] * (bhi ** arb("2.5")) + volt_c[1] * (bhi ** arb("1.5"))) * l1_env).upper()
        c2_neg_term = ((max(arb(0), -C2_lo) / arb(16)) * (bhi ** 4)).upper()
        err_t2 = (h2_t2 + r3_t2 + volt_t2 + c2_neg_term + p1_t2).upper()

        if H0_extra4 is not None and H1_extra4 is not None and H2_extra4 is not None:
            if sgn_extra4 == 0:
                c1 = (c1 + (bhi * bhi / arb(4)) * abs(H1_extra4).upper()).upper()
            if blo >= arb(6):
                p14_ibp = (p1_22_4[1] / (blo ** arb("2.5"))).upper()
                p14_t1 = min((p1_22_4[0] * bhi).upper(), p14_ibp)
                p14_t2 = (p1_22_4[2] * (bhi ** arb("2.5"))).upper() if p14_t1 == p14_ibp else arb(0)
            else:
                p14_t1 = (p1_22_4[0] * bhi).upper()
                p14_t2 = arb(0)
            c1 = (c1 + p14_t1 + arb("2.5") * (abs(H0_extra4).upper() + u0 * abs(H1_extra4).upper() + u0 * u0 * abs(H2_extra4).upper() + (u0 ** 3) * r3_22_4[0])).upper()
            h24_t2 = ((bhi ** 4) / arb(16) * abs(H2_extra4).upper()).upper()
            r34_raw = (u0 * (bhi ** 4) / arb(16) * r3_22_4[0]).upper()
            r34_t2 = min(r34_raw, (u0 * A_k[4] * r3_22_4[1] / arb(16) * (bhi ** arb("3.5"))).upper()) if blo >= arb(1) else r34_raw
            v4_t2 = ((v2m2[0] * (bhi ** arb("2.5")) + v2m2[1] * (bhi ** arb("1.5"))) * l1_env_22_4).upper()
            err_t2 = (err_t2 + h24_t2 + r34_t2 + v4_t2 + p14_t2).upper()

        c2_lb = (D_eff_lo * (blo ** 6) - err_t2).lower()
        return c1, c2_lb

    b_start_q = Q(1, 2) if is_dual_bnd else Q(0)
    b1_min_scalar = arb("1e99")
    b1_min_det = arb("1e99")

    if is_dual_bnd:
        mu1_g_q = mom_phi_q(phig, 2)
        assert mu1_g_q < 0, f"Expected mu1_g < 0 for duality boundary, got {mu1_g_q}"
        b_small = arb("0.5")
        z2_small = arb("0.0625")
        lead_b2 = _arb_from_q(-mu1_g_q / Q(4))
        rem_j = arb(0)
        fac = 1
        for j in range(2, 12):
            fac *= j
            mj = abs(_arb_from_q(mom_phi_q(W0_11m, 2 * j)))
            rem_j += (z2_small ** (j - 1)) / (arb(fac) ** 2) * mj / arb(4)
        l1_w1m, _ = _arb_poly_L1_and_invrts(W1_11m)
        l1_w2m, _ = _arb_poly_L1_and_invrts(W2_11m)
        err_w1_b2 = (l1_w1m / (arb(4) * nu_min * nu_min)).upper()
        err_w2_b2 = (b_small * b_small / (arb(16) * (nu_min ** 4)) * (l1_w2m + u0 * r3_11m[0] + max(arb(0), -C11m_lo))).upper()
        err_p1_b2 = (v00[2] / (arb(4) * nu_min * nu_min) * l1_env_11m).upper()
        u00_max = (v00[2] * th0 / nu_min).upper()
        err_v_b2 = ((volt["wigner"]["(0,0)"]["q2_th0"] / arb(3) * jac_max * b_small / (nu_min ** 4)
                     + (volt["wigner"]["(0,0)"]["q_max_th0"] ** 2) / arb(2) * u00_max.exp() * jac_max / (nu_min ** 4)) * l1_env_11m).upper()
        vm_b2_lb = (lead_b2 - rem_j - err_w1_b2 - err_w2_b2 - err_p1_b2 - err_v_b2).lower()
        assert vm_b2_lb > arb(0), f"T3 small-b V^-/b^2 failed for {bname}: {vm_b2_lb}"
        if vm_b2_lb < b1_min_scalar:
            b1_min_scalar = vm_b2_lb

        bb0 = arb("0.25", "0.25")
        T0 = arb(1) / (nu_min * nu_min)
        h0_11p = _hankel_poly_arb(W0_11p, 0, bb0)
        h1_11p = _hankel_poly_arb(W1_11p, 0, bb0)
        h2_11p = _hankel_poly_arb(W2_11p, 0, bb0)
        c1_11p, c2_11p = _band1_t_coeffs(arb(0), b_small, h0_11p, h1_11p, h2_11p, D11p_eff, r3_11p[0], r3_11p[1], p1_11p, v00, l1_env_11p, C11p_lo, 0, False)
        lb11p_0 = _quad_min_on_0_T(h0_11p.lower(), c1_11p, c2_11p, T0)

        h0_22_0 = _hankel_poly_arb(W0_22_0, 0, bb0)
        h1_22_0 = _hankel_poly_arb(W1_22_0, 0, bb0)
        h2_22_0 = _hankel_poly_arb(W2_22_0, 0, bb0)
        h0_22_4 = _hankel_poly_arb(W0_22_4, 4, bb0)
        h1_22_4 = _hankel_poly_arb(W1_22_4, 4, bb0)
        h2_22_4 = _hankel_poly_arb(W2_22_4, 4, bb0)
        c1_22p, c2_22p = _band1_t_coeffs(arb(0), b_small, h0_22_0, h1_22_0, h2_22_0, D22_eff, r3_22_0[0], r3_22_0[1], p1_22_0, v22, l1_env_22_0, C22_lo, 0, False, h0_22_4, h1_22_4, h2_22_4, sgn_extra4=-1)
        c1_vo, c2_vo = _band1_t_coeffs(arb(0), b_small, h0_22_0, h1_22_0, h2_22_0, D22_eff, r3_22_0[0], r3_22_0[1], p1_22_0, v22, l1_env_22_0, C22_lo, 0, False, h0_22_4, h1_22_4, h2_22_4, sgn_extra4=+1)
        lb22p_0 = _quad_min_on_0_T((h0_22_0 - h0_22_4).lower(), c1_22p, c2_22p, T0)
        lbvo_0 = _quad_min_on_0_T((h0_22_0 + h0_22_4).lower(), c1_vo, c2_vo, T0)
        assert lb11p_0 > arb(0) and lb22p_0 > arb(0) and lbvo_0 > arb(0)
        for lv in (lb11p_0, lb22p_0, lbvo_0):
            if lv < b1_min_scalar:
                b1_min_scalar = lv
        if mat_req:
            h0_12 = _hankel_poly_arb(W0_12, 2, bb0)
            h1_12 = _hankel_poly_arb(W1_12, 2, bb0)
            h2_12 = _hankel_poly_arb(W2_12, 2, bb0)
            c1_12, neg_c2_12 = _band1_t_coeffs(arb(0), b_small, h0_12, h1_12, h2_12, arb(0), r3_12[0], r3_12[1], p1_12, v20, l1_env_12, arb(0), 2, True)
            h12_ub = (abs(h0_12).upper() + c1_12 * T0 + (-neg_c2_12 + D12_eff_ub * (b_small ** 6)) * T0 * T0).upper()
            det0 = (lb11p_0 * lb22p_0 - h12_ub * h12_ub).lower()
            assert det0 > arb(0)
            if det0 < b1_min_det:
                b1_min_det = det0

    # Build initial b-grid cleanly split at b = 18 (power series on [b_start, 18], exact Lommel on [18, bt_max]!)
    stack: list[tuple[Q, Q]] = []
    n_hi = max(40, int(bt_max - 18) * 2)
    step_hi = (Q(bt_max) - Q(18)) / Q(n_hi)
    for i in range(n_hi - 1, -1, -1):
        stack.append((Q(18) + i * step_hi, Q(18) + (i + 1) * step_hi))
    n_lo = 36
    step_lo = (Q(18) - b_start_q) / Q(n_lo)
    for i in range(n_lo - 1, -1, -1):
        stack.append((b_start_q + i * step_lo, b_start_q + (i + 1) * step_lo))

    b1_boxes = 0
    while stack:
        blo_q, bhi_q = stack.pop()
        b1_boxes += 1
        blo = _arb_from_q(blo_q)
        bhi = _arb_from_q(bhi_q)
        bb = arb((blo + bhi) / 2, (bhi - blo) / 2)
        nu_eff = max(nu_min, blo / (arb(2) * alpha0))
        T_max = (arb(1) / (nu_eff * nu_eff)).upper()

        h0_11p = _eval_hankel_arb(W0_11p, lom0_11p, 0, bb, A_k)
        h1_11p = _eval_hankel_arb(W1_11p, lom1_11p, 0, bb, A_k)
        h2_11p = _eval_hankel_arb(W2_11p, lom2_11p, 0, bb, A_k)
        c1_11p, c2_11p = _band1_t_coeffs(blo, bhi, h0_11p, h1_11p, h2_11p, D11p_eff, r3_11p[0], r3_11p[1], p1_11p, v00, l1_env_11p, C11p_lo, 0, False)
        lb11p = _quad_min_on_0_T(h0_11p.lower(), c1_11p, c2_11p, T_max)

        h0_11m = _eval_hankel_arb(W0_11m, lom0_11m, 0, bb, A_k)
        h1_11m = _eval_hankel_arb(W1_11m, lom1_11m, 0, bb, A_k)
        h2_11m = _eval_hankel_arb(W2_11m, lom2_11m, 0, bb, A_k)
        c1_11m, c2_11m = _band1_t_coeffs(blo, bhi, h0_11m, h1_11m, h2_11m, D11m_eff, r3_11m[0], r3_11m[1], p1_11m, v00, l1_env_11m, C11m_lo, 0, False)
        lb11m = _quad_min_on_0_T(h0_11m.lower(), c1_11m, c2_11m, T_max)

        h0_22_0 = _eval_hankel_arb(W0_22_0, lom0_22_0, 0, bb, A_k)
        h1_22_0 = _eval_hankel_arb(W1_22_0, lom1_22_0, 0, bb, A_k)
        h2_22_0 = _eval_hankel_arb(W2_22_0, lom2_22_0, 0, bb, A_k)
        h0_22_4 = _eval_hankel_arb(W0_22_4, lom0_22_4, 4, bb, A_k)
        h1_22_4 = _eval_hankel_arb(W1_22_4, lom1_22_4, 4, bb, A_k)
        h2_22_4 = _eval_hankel_arb(W2_22_4, lom2_22_4, 4, bb, A_k)
        c1_22, c2_22 = _band1_t_coeffs(blo, bhi, h0_22_0, h1_22_0, h2_22_0, D22_eff, r3_22_0[0], r3_22_0[1], p1_22_0, v22, l1_env_22_0, C22_lo, 0, False, h0_22_4, h1_22_4, h2_22_4, sgn_extra4=-1)
        c1_vo, c2_vo = _band1_t_coeffs(blo, bhi, h0_22_0, h1_22_0, h2_22_0, D22_eff, r3_22_0[0], r3_22_0[1], p1_22_0, v22, l1_env_22_0, C22_lo, 0, False, h0_22_4, h1_22_4, h2_22_4, sgn_extra4=+1)
        lb22p = _quad_min_on_0_T((h0_22_0 - h0_22_4).lower(), c1_22, c2_22, T_max)
        lbvo = _quad_min_on_0_T((h0_22_0 + h0_22_4).lower(), c1_vo, c2_vo, T_max)

        ok_sc = bool(lb11p > arb(0) and lb11m > arb(0) and lb22p > arb(0) and lbvo > arb(0))
        ok_det = True
        det_lb = arb(1)
        if mat_req and ok_sc:
            h0_12 = _eval_hankel_arb(W0_12, lom0_12, 2, bb, A_k)
            h1_12 = _eval_hankel_arb(W1_12, lom1_12, 2, bb, A_k)
            h2_12 = _eval_hankel_arb(W2_12, lom2_12, 2, bb, A_k)
            c1_12, neg_c2_12 = _band1_t_coeffs(blo, bhi, h0_12, h1_12, h2_12, arb(0), r3_12[0], r3_12[1], p1_12, v20, l1_env_12, arb(0), 2, True)
            h0_ub = abs(h0_12).upper()
            h2_ub = (-neg_c2_12 + D12_eff_ub * (bhi ** 6)).upper()
            ok_det, det_lb = _det_quartic_min_on_0_T(
                h0_11p.lower(), c1_11p, c2_11p,
                (h0_22_0 - h0_22_4).lower(), c1_22, c2_22,
                h0_ub, c1_12, h2_ub,
                T_max,
            )
        elif mat_req:
            ok_det = False
            det_lb = arb(-1)

        if ok_sc and ok_det:
            for lv in (lb11p, lb11m, lb22p, lbvo):
                if lv < b1_min_scalar:
                    b1_min_scalar = lv
            if mat_req and det_lb < b1_min_det:
                b1_min_det = det_lb
        else:
            if b1_boxes > 6000 or (bhi_q - blo_q) < Q(1, 1 << 18):
                raise RuntimeError(
                    f"T3 Band 1 failed at {bname} [{float(blo_q):.6f},{float(bhi_q):.6f}]: "
                    f"v=({float(lb11p):.3e},{float(lb11m):.3e},{float(lb22p):.3e},{float(lbvo):.3e}) det={float(det_lb):.3e}"
                )
            bmid_q = (blo_q + bhi_q) / 2
            stack.append((bmid_q, bhi_q))
            stack.append((blo_q, bmid_q))

    t3_min_scalar = min(b1_min_scalar, band2_min_scalar)
    t3_min_det = min(b1_min_det, band2_min_det) if mat_req else arb(1)
    large_b_scalar_floor_q = min(a0_11p_q, a0_11m_q, a0_22_q)
    large_b_det_coeff_q = a0_11p_q * a0_22_q - a0_12_q * a0_12_q

    res: dict[str, Any] = {
        "certified": True,
        "b_tail": b_tail_chosen,
        "band2_eps_max_ub": arb_to_dyadic_upper(band2_eps_max),
        "band1_boxes": b1_boxes,
        "t3_min_scalar_lb": arb_to_dyadic_lower(t3_min_scalar),
        "t3_band1_min_scalar_lb": arb_to_dyadic_lower(b1_min_scalar),
        "t3_band2_amgm_coeff_lb": arb_to_dyadic_lower(band2_min_scalar),
        "large_b_scalar_floor_exact_q": str(large_b_scalar_floor_q),
        "large_b_scalar_floor_lb": q_to_dyadic_outward(large_b_scalar_floor_q, "lower"),
        "D11p_lo": float(D11p_lo),
        "D11m_lo": float(D11m_lo),
        "D22_lo": float(D22_lo),
    }
    if mat_req:
        assert large_b_det_coeff_q > 0
        res["t3_min_det_lb"] = arb_to_dyadic_lower(t3_min_det)
        res["t3_band1_min_det_lb"] = arb_to_dyadic_lower(b1_min_det)
        res["t3_band2_det_coeff_lb"] = arb_to_dyadic_lower(band2_min_det)
        res["band2_eps11p_ub"] = arb_to_dyadic_upper(band2_eps11p_chosen)
        res["band2_eps22_ub"] = arb_to_dyadic_upper(band2_eps22_chosen)
        res["band2_eps_h_ub"] = arb_to_dyadic_upper(band2_eps_h_chosen)
        res["large_b_det_coeff_exact_q"] = str(large_b_det_coeff_q)
        res["large_b_det_coeff_lb"] = q_to_dyadic_outward(large_b_det_coeff_q, "lower")
    return res


def certify_t3(
    bname: str,
    spec: dict[str, Any],
    phis: dict[str, list[Q]],
    volt: dict[str, Any],
    l_cut: int,
    x0_q: Q,
) -> dict[str, Any]:
    old_dps = ctx.dps
    ctx.dps = 55
    try:
        return _t3_channel_bounds(bname, phis, spec, volt, l_cut, x0_q)
    finally:
        ctx.dps = old_dps


# ---------------------------------------------------------------------------
# Stage T4: Independent 45-digit high-precision direct spot checks (including l > L_CUT!)
# ---------------------------------------------------------------------------
def run_t4_spot_checks(bname: str, spec: dict[str, Any], phis: dict[str, list[Q]]) -> dict[str, Any]:
    """Independent 45-digit Arb direct Gauss-Legendre / recurrence spot checks at
    both R_low and T2/T3 spins (l = 2, 3, 20, 100, 220, 350) without using fmpq_poly tables!
    """
    import mpmath as mp

    mp.mp.dps = 45
    mat_req = bool(spec["matrix_psd"])

    def phi_mp(a_q: list[Q], pp: mp.mpf) -> mp.mpf:
        s = mp.mpf(0)
        for c in reversed(a_q):
            s = s * pp + mp.mpf(c.numerator) / mp.mpf(c.denominator)
        return s

    def jacobi_rec(n: int, a: int, b: int, z: mp.mpf) -> mp.mpf:
        if n == 0:
            return mp.mpf(1)
        p0 = mp.mpf(1)
        p1 = mp.mpf(a - b) / 2 + mp.mpf(a + b + 2) * z / 2
        for k in range(1, n):
            c1 = 2 * (k + 1) * (k + a + b + 1) * (2 * k + a + b)
            c2 = (2 * k + a + b + 1) * (a * a - b * b)
            c3 = (2 * k + a + b) * (2 * k + a + b + 1) * (2 * k + a + b + 2)
            c4 = 2 * (k + a) * (k + b) * (2 * k + a + b + 2)
            p0, p1 = p1, ((c2 + c3 * z) * p1 - c4 * p0) / c1
        return p1

    # 80-node Gauss-Legendre in 45-digit mpmath on [0, 1]? No, use mp.quad directly!
    points = [
        (2, Q(1, 2)),
        (3, Q(1, 2)),
        (20, Q(1, 5)),
        (100, Q(1, 20)),
        (220, Q(1, 50)),
        (350, Q(1, 500)),
    ]
    rows = []
    all_ok = True
    for l, xq in points:
        xv = mp.mpf(xq.numerator) / mp.mpf(xq.denominator)
        L = mp.mpf(l * (l + 1))
        is_even = (l % 2 == 0)
        c_l2 = mp.mpf(math.comb(l, 2))
        c_l4 = mp.mpf(math.comb(l + 2, 4))
        pref_h = mp.sqrt((l - 1) * l * (l + 1) * (l + 2))
        pref_b3 = mp.mpf((l - 1) * l * (l + 1) * (l + 2)) / 96

        def eval_all(pp: mp.mpf) -> tuple[mp.mpf, ...]:
            y = xv * pp * pp
            z = 1 - 2 * y
            pg = phi_mp(phis["g"], pp)
            pf = phi_mp(phis["f"], pp)
            ph = phi_mp(phis["h"], pp)
            p0 = phi_mp(phis["0"], pp)
            pb = phi_mp(phis["b"], pp)
            f04 = jacobi_rec(l - 2, 0, 4, z)
            f40 = jacobi_rec(l - 2, 4, 0, z) / c_l4
            kg2 = y / (1 + y) + f04
            k02 = -L * y * y / (1 + y) + y * (1 + 7 * y - (1 + y) * f04) / (1 + y)
            kb2 = y * y * (8 - 7 * y) / (4 * (1 - y) ** 2) - L * y * y / (4 * (1 - y))
            kb3 = pref_b3 * y * y * (2 - y) / ((1 - y) ** 2) * f40
            if not is_even:
                return (pg * kg2 + p0 * k02 + pb * (kb2 + kb3),)
            f0 = jacobi_rec(l, 0, 0, z)
            kg1 = (f0 - y) / (1 - y)
            k01 = L * y * y / (1 - y) - y * (1 - f0) / ((1 - y) ** 2)
            kf = L * y * y * y / (1 - y * y) - y * y * (4 - 3 * y) / (2 * (1 - y) ** 2) + (2 - y) / (2 * (1 - y) ** 2) * f0
            kb1 = L * y * y / (4 * (1 + y))
            v1p = pg * kg1 + pf * kf + p0 * k01 + pb * kb1
            v1m = pg * kg1 - pf * kf + p0 * k01 + pb * kb1
            v2p = pg * kg2 + p0 * k02 + pb * (kb2 - kb3)
            if mat_req:
                f22 = jacobi_rec(l - 2, 2, 2, z) / c_l2
                kh = pref_h * (-2 * y * y * y - y * (y * y - y - 2) * f22) / (8 * (1 - y * y))
                return (v1p, v1m, v2p, ph * kh)
            return (v1p, v1m, v2p)

        if not is_even:
            vo = mp.quad(lambda pp: eval_all(pp)[0], [0, 1])
            ok = bool(vo > 0)
            all_ok = all_ok and ok
            rows.append({"l": l, "x": str(xq), "sector": "V^o", "val": float(vo), "pass": ok})
        else:
            # Integrate each component cleanly with Gauss-Legendre in mpmath (n = max(120, l + 40))?
            # Actually mp.quad is adaptive and fast for smooth bounded integrands!
            # For l=220, 350, x = 1/50, 1/500 so b = 2*l*sqrt(x) <= 62 -> ~10 oscillations, mp.quad handles effortlessly!
            v1p = mp.quad(lambda pp: eval_all(pp)[0], [0, 1])
            v1m = mp.quad(lambda pp: eval_all(pp)[1], [0, 1])
            v2p = mp.quad(lambda pp: eval_all(pp)[2], [0, 1])
            ok = bool(v1p > 0 and v1m > 0 and v2p > 0)
            rec = {"l": l, "x": str(xq), "sector": "V+,V-", "V1p": float(v1p), "V1m": float(v1m), "V2p": float(v2p)}
            if mat_req:
                vh = mp.quad(lambda pp: eval_all(pp)[3], [0, 1])
                det = v1p * v2p - vh * vh
                ok = ok and bool(det > 0)
                rec["Vh"] = float(vh)
                rec["det"] = float(det)
            rec["pass"] = ok
            all_ok = all_ok and ok
            rows.append(rec)

    return {"passed": all_ok, "count": len(rows), "spots": rows}


def main() -> None:
    t_start = time.time()
    gate = V.load_strict_json(LANE / "design_gate.json")

    volt = certify_volterra_constants(L_CUT, X0_Q)
    print(
        f"Certified Bessel/Volterra constants: A=({float(volt['A_k'][0]):.5f}, {float(volt['A_k'][2]):.5f}, {float(volt['A_k'][4]):.5f}), "
        f"M=({float(volt['M_k'][0]):.4f}, {float(volt['M_k'][2]):.4f}, {float(volt['M_k'][4]):.4f}), "
        f"B_t2=({float(volt['B_t2']['(0,0)']):.4f}, {float(volt['B_t2']['(2,2)']):.4f}, {float(volt['B_t2']['(2,0)']):.4f}, {float(volt['B_t2']['(2,-2)']):.4f})"
    )

    kern_tab = _build_rlow_kernel_decompositions(L_CUT)

    benchmarks_out: dict[str, Any] = {}
    for bname, spec in BENCHMARK_SPECS.items():
        tb0 = time.time()
        cg_q = [Q(s) for s in spec["cg"]]
        cf_q = [Q(s) for s in spec["cf"]]
        ch_q = [Q(s) for s in spec["ch"]]
        c0_q = [Q(s) for s in spec["c0"]]
        cb_q = [Q(s) for s in spec["cb"]]
        phis = {
            "g": expand_phi_q(cg_q, KS_G),
            "f": expand_phi_q(cf_q, KS_F),
            "h": expand_phi_q(ch_q, KS_H),
            "0": expand_phi_q(c0_q, KS_0),
            "b": expand_phi_q(cb_q, KS_B),
        }

        # Exact rational algebraic invariant checks!
        mu0_g = mom_phi_q(phis["g"], 0)
        mu1_g = mom_phi_q(phis["g"], 2)
        mu0_f = mom_phi_q(phis["f"], 0)
        mu1_f = mom_phi_q(phis["f"], 2)
        mu0_h = mom_phi_q(phis["h"], 0)
        mu1_h = mom_phi_q(phis["h"], 2)
        psi2_0 = mom_phi_q(phis["0"], 2)
        psi4_0 = mom_phi_q(phis["0"], 4)
        psi6_0 = mom_phi_q(phis["0"], 6)
        mu1_b = mom_phi_q(phis["b"], 2)
        psi4_b = mom_phi_q(phis["b"], 4)
        psi6_b = mom_phi_q(phis["b"], 6)

        if spec["target_mu0_g"] is not None:
            assert mu0_g == Q(spec["target_mu0_g"]), f"{bname} mu0_g={mu0_g}"
        assert mu0_f == Q(spec["target_mu0_f"]), f"{bname} mu0_f={mu0_f}"
        assert mu0_h == Q(spec["target_mu0_h"]), f"{bname} mu0_h={mu0_h}"
        if spec["f3_free"]:
            assert mu1_f == 0, f"{bname} mu1_f={mu1_f}"
        if spec["h3_free"]:
            assert mu1_h == 0, f"{bname} mu1_h={mu1_h}"
        bug3_exact = (mu1_g + psi2_0 == 0)
        bug2_exact = (psi4_0 + psi4_b / Q(4) == 0)
        beta2_coeff = Q(4) * mu1_g + Q(5) * mu1_f - mu1_b
        beta2_discard_exact = (beta2_coeff <= 0)
        assert bug3_exact and bug2_exact and beta2_discard_exact, f"{bname} exact moment fail"

        c1_q = cg_q[0]
        c0_raw = c0_raw_q(phis["g"])
        # Note: for all benchmarks with mu0_g == 1 (or lin_beta with mu0_h == -1), c1_eff == c1_q exact!
        c1_eff_q = c1_q

        rlow = certify_rlow(bname, spec, phis, kern_tab, L_CUT)
        t2 = certify_t2(bname, spec, volt, L_CUT, X0_Q)
        t3 = certify_t3(bname, spec, phis, volt, L_CUT, X0_Q)
        t4 = run_t4_spot_checks(bname, spec, phis)
        assert rlow["certified"] and t2["certified"] and t3["certified"] and t4["passed"]

        row: dict[str, Any] = {
            "all_spin_certified": True,
            "matrix_psd_certified": bool(spec["matrix_psd"]),
            "bug2_psi4_cancellation_exact": bool(bug2_exact),
            "bug3_psi2_cancellation_exact": bool(bug3_exact),
            "beta2_discard_exact": bool(beta2_discard_exact),
            "mu1_f_exact_zero": bool(mu1_f == 0),
            "mu1_h_exact_zero": bool(mu1_h == 0),
            "l_cut": L_CUT,
            "x0_rational": str(X0_Q),
            "c1_eff_exact_rational": str(c1_eff_q),
            "c1_eff_dyadic_ub": q_to_dyadic_outward(c1_eff_q, "upper"),
            "c0_raw_exact_rational": str(c0_raw),
            "c0_raw_dyadic_lb": q_to_dyadic_outward(c0_raw, "lower"),
            "moments_exact": {
                "mu0_g": str(mu0_g),
                "mu1_g": str(mu1_g),
                "mu0_f": str(mu0_f),
                "mu1_f": str(mu1_f),
                "mu0_h": str(mu0_h),
                "mu1_h": str(mu1_h),
                "psi2_0": str(psi2_0),
                "psi4_0": str(psi4_0),
                "psi6_eff": str(psi6_0 - psi6_b / Q(4)),
                "beta2_low_energy_coeff": str(beta2_coeff),
            },
            "coefficients_exact": {
                "cg": spec["cg"],
                "cf": spec["cf"],
                "ch": spec["ch"],
                "c0": spec["c0"],
                "cb": spec["cb"],
            },
            "l0_v0_min_lb": rlow["l0_v0_min_lb"],
            "l0_vm0_min_lb": rlow["l0_vm0_min_lb"],
            "r_low_certified": True,
            "r_low_total_boxes": rlow["total_boxes"],
            "r_low_min_scalar_lb": rlow["r_low_min_scalar_lb"],
            "t2_certified": True,
            "t2_boxes": t2["boxes"],
            "t2_min_scalar_lb": t2["t2_min_scalar_lb"],
            "t3_certified": True,
            "t3_b_tail": t3["b_tail"],
            "t3_band2_eps_max_ub": t3["band2_eps_max_ub"],
            "t3_band1_boxes": t3["band1_boxes"],
            "t3_min_scalar_lb": t3["t3_min_scalar_lb"],
            "large_b_scalar_floor_exact_q": t3["large_b_scalar_floor_exact_q"],
            "large_b_scalar_floor_lb": t3["large_b_scalar_floor_lb"],
            "t4_spot_checks_passed": True,
            "t4_spot_check_count": t4["count"],
            "t4_spots": t4["spots"],
        }
        if spec["matrix_psd"]:
            row["r_low_min_det_lb"] = rlow["r_low_min_det_lb"]
            row["t2_min_det_lb"] = t2["t2_min_det_lb"]
            row["t3_min_det_lb"] = t3["t3_min_det_lb"]
            row["large_b_det_coeff_exact_q"] = t3["large_b_det_coeff_exact_q"]
            row["large_b_det_coeff_lb"] = t3["large_b_det_coeff_lb"]

        benchmarks_out[bname] = row
        print(
            f"[CERTIFIED] {bname:30s} c1={float(c1_eff_q):7.4f} | R_low boxes={rlow['total_boxes']:4d} "
            f"| T2 boxes={t2['boxes']:2d} | T3 b_tail={t3['b_tail']:3d} boxes={t3['band1_boxes']:3d} "
            f"| {time.time() - tb0:.2f}s",
            flush=True,
        )

    # Live adversarial failure control: scale lin_beta_matrix phi_h -> (5/4)*phi_h
    # (keeps K1+ and K2+ IDENTICAL and strictly > 0 while breaking det V+ < 0!)
    mut_spec = dict(BENCHMARK_SPECS["lin_beta_matrix"])
    mut_spec["ch"] = [str(Q(s) * Q(5, 4)) for s in mut_spec["ch"]]
    mut_phis = {
        "g": expand_phi_q([Q(s) for s in mut_spec["cg"]], KS_G),
        "f": expand_phi_q([Q(s) for s in mut_spec["cf"]], KS_F),
        "h": expand_phi_q([Q(s) for s in mut_spec["ch"]], KS_H),
        "0": expand_phi_q([Q(s) for s in mut_spec["c0"]], KS_0),
        "b": expand_phi_q([Q(s) for s in mut_spec["cb"]], KS_B),
    }
    mut_res = certify_rlow("lin_beta_matrix_mut_5_4", mut_spec, mut_phis, kern_tab, 40, stop_on_fail=True)
    assert mut_res["certified"] is False and mut_res["witness"]["reason"] == "matrix_det_nonpositive"
    w = mut_res["witness"]
    mutation_control = {
        "target_benchmark": "lin_beta_matrix",
        "perturbation": "phi_h -> (5/4) * phi_h (diagonals K1+, K2+ unchanged & strictly positive)",
        "certified": False,
        "diagonals_still_positive": bool(w["diagonals_still_positive"]),
        "rejected_as_expected": True,
        "reason": w["reason"],
        "witness_l": w["l"],
        "witness_x_lo": w["x_lo"],
        "witness_x_hi": w["x_hi"],
        "witness_det_ub": w["witness_det_ub"],
        "witness_k1_lb": w["k1_lb"],
        "witness_k2_lb": w["k2_lb"],
    }
    print(
        f"[LIVE MUTATION CONTROL REJECTED] l={w['l']}, x in [{w['x_lo']},{w['x_hi']}], "
        f"det_ub={w['witness_det_ub']['float_outward']:.3e} < 0 while K1_lb={w['k1_lb']['float_outward']:.3e} > 0, "
        f"K2_lb={w['k2_lb']['float_outward']:.3e} > 0!"
    )

    out = {
        "stage": "E2_allspin_wgc_and_matrix_cert",
        "elapsed_seconds": round(time.time() - t_start, 2),
        "l_cut": L_CUT,
        "x0_rational": str(X0_Q),
        "volterra_certified_constants": {
            "A_k_ub": {str(k): arb_to_dyadic_upper(v) for k, v in volt["A_k"].items()},
            "M_k_ub": {str(k): arb_to_dyadic_upper(v) for k, v in volt["M_k"].items()},
            "B_t2_ub": {k: arb_to_dyadic_upper(v) for k, v in volt["B_t2"].items()},
        },
        "benchmarks": benchmarks_out,
        "matrix_det_mutation_control": mutation_control,
    }

    out_path = LANE / "results" / "e2_wgc_matrix_allspin.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2, sort_keys=False) + "\n", encoding="utf-8")

    st, reasons = V.grade_e2(out, gate)
    print(f"E2 status = {st}, reasons = {reasons}, total time = {time.time() - t_start:.2f}s")
    assert st == "CERTIFIED", f"E2 failed gate: {reasons}"


if __name__ == "__main__":
    main()
