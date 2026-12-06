"""Stage W2: Close L1-OPEN-05 — True Coupled Multi-Channel (hh, hgamma, gamma_gamma, hpsi)
All-Spin Continuum Dispersive Positivity SDP with Outward-Rounded python-flint Arb Certificates.

Certifies three genuine multi-channel dual matrix-PSD witnesses across ALL spins J >= 0
and ALL continuous masses m >= M (j_cut = 200, x0 = 1/10):
  1. coupled_gg_hgamma_beta2_g2 (max_matrix_block_dim = 2, channels: gamma_gamma, hgamma):
       - Primary 2x2x2 coupled matrix-PSD RN-WGC witness linking C=+1 gamma-gamma 2x2
         (all 5 HMRV sum rules I_g, I_f, I_h, I_0, I_{beta^2}, f_3 & h_3 free, Bug #2/#3 exact)
         with C=-1 h-gamma 2x2 (B_2^{(hgamma)} - (3/4) B_3^{(hgamma)} + helicity-flip B_2^{(flip)}),
         achieving c1_tot = 66.0959 (13.90% tighter than A1c 76.764; 36.23% tighter than A5 Cartesian 103.646).
       - Companion coupled beta-independent pure-g2 witness achieving c1_tot = 21.0237
         (24.94% tighter than A5 28.01; 18.97% tighter than A1c 25.944; 13.33% tighter than HMRV 24.257).
       - Companion pure h-gamma beta^2 witness from universal phi_univ = (1-p)^6(23p + 30p^2 + 395p^3)
         achieving beta^2 M^4 <= (23/3) L + c0 (63.5% tighter than A3b/W1's 21 L).
  2. coupled_gg_hh_4x4_cross (max_matrix_block_dim = 4, channels: gamma_gamma, hh, hgamma):
       - True irreducible 4x4 C=+1, P=+1 matrix block on (|gg>_0, |g+g->_2, |hh>_0, |h++h-->_4)
         with connected 4-cycle 1-2-4-3-1: HMRV (1,2), inelastic gg->hh (1,3) probing beta*g3_h,
         crossed h-gamma (2,4) probing c_{R^2 F^2}^{(+-)}, graviton flip (3,4) probing g3_h,
         coupled simultaneously with C=-1 h-gamma 2x2 (absorbing the u-cuts of (1,3) and (2,4)).
       - Certified via exact Sylvester leading principal minors D_1, D_2, D_3, D_4 > 0 across
         R_low (J <= 200), T2 (x in [1/10, 1]), and T3 (x in (0, 1/10] Band 1 + Band 2).
  3. coupled_4sector_hh_hgamma_gg_hpsi (max_matrix_block_dim = 5, channels: hh, hgamma, gamma_gamma, hpsi):
       - Unified 5x5 C=+1 matrix extending Witness 2 with state 5 |psi+ psibar->_1 coupled to
         |h++h-->_4 via exact 1/m^4 crossed h-psi sum rule (-t)^2 F_{45}/s (probing c_{hpsi} M^6 M_P^2
         with exact graviton pole cancellation!), coupled simultaneously with C=-1 h-gamma 2x2 AND
         half-integer A3g h-psi sector (J = k+3/2, k+5/2, absorbing the u-cut of (4,5)).
       - Certified via exact Sylvester leading principal minors D_1..D_5 > 0 across all spins & masses.

Also executes:
  - 3 live off-diagonal PSD mutation controls (2x2, 4x4, 5x5) where ALL diagonals stay strictly > 0
    while a principal Sylvester minor is certified strictly < 0 in Arb (rejected_as_expected = True).
  - Full 3-roster Standard Model 1-loop verification inside all 3 coupled SDP bounds, plus a live
    Cartesian-survivor violation control (passing A5, A1c, and HMRV single-channel bounds yet
    strictly rejected by our coupled multi-channel SDP).
"""
from __future__ import annotations

import math
import sys
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

import sympy as sp
from flint import acb, arb, arb_poly, ctx, fmpq, fmpq_poly

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import cert_utils as CU
import verdict as V

RESULTS_DIR = LANE / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

L_CUT = 200
X0_Q = Q(1, 10)

KS_G = (1, 2, 3, 4, 5, 6, 7, 8)
KS_F = (1, 2, 3, 4, 5, 6, 7, 8)
KS_H = (2, 3, 4, 5, 6, 7, 8)
KS_0 = (1, 2, 3, 4, 5, 6, 7, 8)
KS_B = (3, 4, 5, 6, 7, 8)

# Universal exact-integer elastic functional: phi_univ(p) = (1 - p)^6 * (23 p + 30 p^2 + 395 p^3)
# Exact invariants: mu0 = 1, c1 = 23, A0 = 6*23 - 30 = 108 > 0, pointwise >= 0 on [0, 1].
PHI_UNIV_R_Q = (Q(23), Q(30), Q(395))
PHI_UNIV_KS = (1, 2, 3)

# Single-monomial off-diagonal templates:
#   psi_5(p) = 5544 * p^5 * (1 - p)^6  (mu0 = 1, mu2 = 3/13, mu4 = 9/130; bosonic off-diagonals)
#   psi_4(p) = 2310 * p^4 * (1 - p)^6  (mu0 = 1, mu2 = 5/26, mu4 = 2/39; h-psi (4,5) cross-channel)
PSI5_SCALE = Q(5544)
PSI4_SCALE = Q(2310)

# Exact-rational coupled gamma-gamma dual functionals (verified Bug #2/#3 exact, coupled beta^2 <= 0 with h-gamma)
GG_COUPLED_SPECS: dict[str, dict[str, Any]] = {
    "coupled_pure_g2": {
        "matrix_psd": False,
        "f3_free": False,
        "h3_free": False,
        "exact_duality_boundary_l0_vm0": False,
        "target_mu0_g": "1",
        "target_mu0_f": "0",
        "target_mu0_h": "0",
        "w_hg_q": "1/4",
        "alpha3_q": "3/4",
        "cg": [
            "3054739/200000", "6240341/200000", "-703363399/7920000", "2937781/20000",
            "44173715/100000", "-38427641/20000", "43645594/20000", "-162997263/200000",
        ],
        "cf": ["0"] * 8,
        "ch": ["0"] * 7,
        "c0": [
            "-20780795857/77220000", "6302221952983/4633200000", "-8865269/5000",
            "-32127677/20000", "40800811/20000", "11442419/5000", "92851167/200000", "-36118049/20000",
        ],
        "cb": [
            "-7396867/200000", "19369191/50000", "-141839303/100000", "164972017/100000",
            "136919337/200000", "-44269433/20000",
        ],
    },
    "coupled_rn_wgc": {
        "matrix_psd": True,
        "f3_free": True,
        "h3_free": True,
        "exact_duality_boundary_l0_vm0": True,
        "target_mu0_g": "1",
        "target_mu0_f": "1",
        "target_mu0_h": "-4",
        "w_hg_q": "23/100",
        "alpha3_q": "3/4",
        "cg": [],
        "cf": [],
        "ch": [],
        "c0": [],
        "cb": [],
    },
}

# Reconstruct exact blend for coupled_pure_g2 = (19/20)*raw + (1/20)*a1c_pure_g2_sharp
# and coupled_rn_wgc = (1/2)*raw_rn + (1/2)*cond_rn (strictly interior rho <= 0.97 across T3/T2/R_low!)
# so every rational identity (mu0_g, mu0_f, mu0_h, f3/h3 free, Bug #2, Bug #3) holds in exact Q!
_RAW_RN = {
    "cg": ["596559/10000", "1189661/10000", "-393696857/660000", "-6757239/10000", "7659933/5000", "-4657419/2500", "5248607/1250", "-25626873/10000"],
    "cf": ["255807/5000", "5267567309/34320000", "-165927413/208000", "241021/2500", "-3338623/10000", "1685377/1000", "-3504407/10000", "3150487/10000"],
    "ch": ["328/125", "-994758163/715000", "-2068967891/1430000", "41983661/10000", "1688767/2000", "-1042813/2000", "41992991/10000"],
    "c0": ["41122331711/51480000", "-59974936421/19305000", "602899/10000", "39888529/10000", "10258543/5000", "6000569/5000", "-12467069/5000", "-27149203/10000"],
    "cb": ["-412519/5000", "25009/2000", "-12833741/10000", "-2770431/10000", "5458529/10000", "-456893/1000"],
}
_COND_RN = {
    "cg": ["13337/200", "35011/200", "-99363269/90000", "13772953/10000", "-13703463/5000", "1624417/1250", "49991479/10000", "-43187489/10000"],
    "cf": ["65157/1250", "10390519721/68640000", "-3350729619/4576000", "-4931327/10000", "15771407/10000", "-2579877/2500", "8859071/10000", "359328/625"],
    "ch": ["459/200", "-922587529/715000", "-3675558253/2145000", "4462107/1000", "21327/10000", "-1094963/10000", "24999927/5000"],
    "c0": ["-132352346429/308880000", "1316425049831/463320000", "-23429047/5000", "1382581/2500", "166076/625", "18674553/10000", "4350901/10000", "911859/500"],
    "cb": ["-391471/10000", "-2398841/10000", "-10608709/10000", "-521813/10000", "519037/2000", "-8575963/10000"],
}
for _k in ("cg", "cf", "ch", "c0", "cb"):
    GG_COUPLED_SPECS["coupled_rn_wgc"][_k] = [
        str(Q(1, 2) * Q(a) + Q(1, 2) * Q(b))
        for a, b in zip(_RAW_RN[_k], _COND_RN[_k])
    ]
_RAW_PG = {
    "cg": ["147121/10000", "291359/10000", "-32259719/396000", "216929/2000", "596597/1000", "-21057857/10000", "4397693/2000", "-7312547/10000"],
    "cf": ["0"] * 8,
    "ch": ["0"] * 7,
    "c0": ["-10438192529/38610000", "325242099683/231660000", "-242811/125", "-15610393/10000", "21939283/10000", "5478899/2500", "6202693/10000", "-20325289/10000"],
    "cb": ["-381853/10000", "1926787/5000", "-3458243/2500", "8024843/5000", "270531/400", "-10997907/5000"],
}
_A1C_PG = {
    "cg": ["3243/125", "609877/10000", "-790901/3600", "546776/625", "-2500", "15840793/10000", "3735021/2000", "-23940573/10000"],
    "cf": ["0"] * 8,
    "ch": ["0"] * 7,
    "c0": ["-38516370781/154440000", "12017118767/21060000", "6619213/5000", "-2500", "-8846589/10000", "4130599/2000", "-2500", "2500"],
    "cb": ["-141663/10000", "850781/2000", "-10099843/5000", "2500", "8413637/10000", "-2500"],
}
for _k in ("cg", "cf", "ch", "c0", "cb"):
    GG_COUPLED_SPECS["coupled_pure_g2"][_k] = [
        str(Q(19, 20) * Q(a) + Q(1, 20) * Q(b))
        for a, b in zip(_RAW_PG[_k], _A1C_PG[_k])
    ]


# ---------------------------------------------------------------------------
# Exact polynomial helpers in Q[p] and fmpq_poly
# ---------------------------------------------------------------------------
def expand_om_poly_q(coeffs: list[Q] | tuple[Q, ...], ks: tuple[int, ...], om_pow: int) -> list[Q]:
    """Expand (1 - p)^om_pow * sum_i coeffs[i] * p^{ks[i]} into dense Q list."""
    binom_om = [Q(((-1) ** j) * math.comb(om_pow, j)) for j in range(om_pow + 1)]
    max_deg = max(ks) + om_pow
    out = [Q(0)] * (max_deg + 1)
    for c, k in zip(coeffs, ks):
        if c == 0:
            continue
        for j, b in enumerate(binom_om):
            out[k + j] += c * b
    return out


def mom_phi_q(a: list[Q], power_p: int) -> Q:
    return sum((c / Q(m + power_p + 1) for m, c in enumerate(a) if c != 0), Q(0))


def c0_raw_q(a: list[Q]) -> Q:
    assert a[0] == 0
    return sum((c / Q(m - 1) for m, c in enumerate(a) if m >= 2 and c != 0), Q(0))


def _poly_eval_arb(a_arb: list[arb], p: arb) -> arb:
    s = arb(0)
    for c in reversed(a_arb):
        s = s * p + c
    return s


def _q_to_fmpq(q: Q) -> fmpq:
    return fmpq(q.numerator, q.denominator)


def _fmpq_poly_div_exact(num: fmpq_poly, den: fmpq_poly) -> fmpq_poly:
    q, r = divmod(num, den)
    assert r == 0, f"Exact polynomial division failed with remainder {r}"
    return q


def _integrate_y_poly_against_phi(poly_y: fmpq_poly, phi_a: list[Q]) -> list[Q]:
    deg_y = poly_y.degree()
    if deg_y < 0:
        return [Q(0)]
    out: list[Q] = []
    for j in range(deg_y + 1):
        qj = poly_y[j]
        out.append(Q(0) if qj == 0 else Q(int(qj.p), int(qj.q)) * mom_phi_q(phi_a, 2 * j))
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
    return arb_poly([CU.arb_from_q(c) for c in p_q])


def _arb_poly_taylor_jet(P: arb_poly, x_mid: arb, rad: arb) -> tuple[arb, arb, arb]:
    shifted = P(arb_poly([x_mid, arb(1)]))
    c0 = shifted[0] if shifted.degree() >= 0 else arb(0)
    c1 = shifted[1] if shifted.degree() >= 1 else arb(0)
    if shifted.degree() >= 2:
        high = [shifted[k] for k in range(2, shifted.degree() + 1)]
        tb = arb(0, rad)
        err2 = abs(arb_poly(high)(tb) * (tb * tb)).upper()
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
    a0, a1, ea = j1
    d0, d1, ed = j2
    b0, b1, eb = jh
    tb = arb(0, rad)
    q0 = a0 * d0 - b0 * b0
    q1 = a0 * d1 + a1 * d0 - arb(2) * b0 * b1
    q2 = a1 * d1 - b1 * b1
    a_lin = a0 + a1 * tb
    d_lin = d0 + d1 * tb
    b_lin = b0 + b1 * tb
    rem = abs(a_lin) * ed + abs(d_lin) * ea + ea * ed + arb(2) * abs(b_lin) * eb + eb * eb
    t2b = arb(rad * rad / arb(2), rad * rad / arb(2))
    return q0 + q1 * tb + q2 * t2b + arb(0, rem.upper())


# ---------------------------------------------------------------------------
# Exact Jacobi polynomial tables in y = (1 - z)/2 up to L_CUT (built ONCE)
# ---------------------------------------------------------------------------
def build_jacobi_table_ab(a: int, b: int, n_max: int) -> dict[int, fmpq_poly]:
    z = fmpq_poly([1, -2])
    tab: dict[int, fmpq_poly] = {0: fmpq_poly([1])}
    if n_max >= 1:
        tab[1] = fmpq_poly([fmpq(a + 1), -fmpq(a + b + 2)])
    for n in range(1, n_max):
        c1 = 2 * (n + 1) * (n + a + b + 1) * (2 * n + a + b)
        c2 = (2 * n + a + b + 1) * (a * a - b * b)
        c3 = (2 * n + a + b) * (2 * n + a + b + 1) * (2 * n + a + b + 2)
        c4 = 2 * (n + a) * (n + b) * (2 * n + a + b + 2)
        tab[n + 1] = ((c2 + c3 * z) * tab[n] - c4 * tab[n - 1]) / fmpq(c1)
    return tab


def build_all_rlow_tables(l_cut: int) -> dict[str, Any]:
    """Build exact fmpq_poly tables for gamma-gamma, h-gamma, hh, psi-psi, h-psi, and all off-diagonals."""
    t0 = time.time()
    y = fmpq_poly([0, 1])
    one_m_y = fmpq_poly([1, -1])
    one_m_y2 = one_m_y * one_m_y
    one_p_y = fmpq_poly([1, 1])

    J00 = build_jacobi_table_ab(0, 0, l_cut)
    J02 = build_jacobi_table_ab(0, 2, l_cut)
    J03 = build_jacobi_table_ab(0, 3, l_cut)
    J04 = build_jacobi_table_ab(0, 4, l_cut - 2)
    J05 = build_jacobi_table_ab(0, 5, l_cut)
    J06 = build_jacobi_table_ab(0, 6, l_cut)
    J08 = build_jacobi_table_ab(0, 8, l_cut)
    J22 = build_jacobi_table_ab(2, 2, l_cut - 2)
    J40 = build_jacobi_table_ab(4, 0, l_cut - 2)
    J24 = build_jacobi_table_ab(2, 4, l_cut - 3)
    J26 = build_jacobi_table_ab(2, 6, l_cut - 4)
    J44 = build_jacobi_table_ab(4, 4, l_cut - 4)
    J35 = build_jacobi_table_ab(3, 5, l_cut - 4)
    J30 = build_jacobi_table_ab(3, 0, l_cut)

    gg: dict[str, dict[int, tuple[fmpq_poly, fmpq]]] = {
        "Ig1": {}, "I01": {}, "If": {}, "Ib1": {},
        "Ig2": {}, "I02": {}, "Ih_red": {}, "Ib22_even": {}, "Ib22_odd": {},
    }
    for l in range(2, l_cut + 1):
        L = l * (l + 1)
        is_even = (l % 2 == 0)
        f04 = J04[l - 2]
        f40 = J40[l - 2] / fmpq(math.comb(l + 2, 4))
        gg["Ig2"][l] = (f04 + fmpq_poly([1]), fmpq(-1))
        q02, r02 = divmod(fmpq_poly([0, 1, 7 - L]), one_p_y)
        gg["I02"][l] = (q02 - y * f04, fmpq(r02[0]) if len(r02) else fmpq(0))
        sgn = -1 if is_even else +1
        pref4 = fmpq((l - 1) * l * (l + 1) * (l + 2), 96)
        num_b = (
            fmpq(1, 4) * y * y * (fmpq_poly([8, -7]) - L * one_m_y)
            + sgn * pref4 * y * y * fmpq_poly([2, -1]) * f40
        )
        gg["Ib22_even" if is_even else "Ib22_odd"][l] = (_fmpq_poly_div_exact(num_b, one_m_y2), fmpq(0))
        if is_even:
            f0 = J00[l]
            f22 = J22[l - 2] / fmpq(math.comb(l, 2))
            gg["Ig1"][l] = (_fmpq_poly_div_exact(f0 - y, one_m_y), fmpq(0))
            gg["I01"][l] = (_fmpq_poly_div_exact(L * y * y * one_m_y - y * (fmpq_poly([1]) - f0), one_m_y2), fmpq(0))
            num_f = L * y * y * y * one_m_y + fmpq(1, 2) * one_p_y * (
                fmpq_poly([2, -1]) * f0 - y * y * fmpq_poly([4, -3])
            )
            pf_over_1py = _fmpq_poly_div_exact(num_f, one_m_y2)
            qf, rf = divmod(pf_over_1py, one_p_y)
            gg["If"][l] = (qf, fmpq(rf[0]) if len(rf) else fmpq(0))
            gg["Ib1"][l] = (fmpq(L, 4) * fmpq_poly([-1, 1]), fmpq(L, 4))
            num_h = fmpq(1, 8) * (-2 * y * y * y - y * fmpq_poly([-2, -1, 1]) * f22)
            ph_over_1py = _fmpq_poly_div_exact(num_h, one_m_y)
            qh, rh = divmod(ph_over_1py, one_p_y)
            gg["Ih_red"][l] = (qh, fmpq(rh[0]) if len(rh) else fmpq(0))

    print(f"Built exact multi-channel fmpq_poly tables up to J={l_cut} in {time.time() - t0:.2f}s")
    return {
        "gg": gg,
        "J00": J00, "J02": J02, "J03": J03, "J05": J05, "J06": J06, "J08": J08,
        "J24": J24, "J26": J26, "J44": J44, "J35": J35, "J30": J30,
    }


# ---------------------------------------------------------------------------
# Smooth rational-pole integral helpers (exact closed forms, zero wrapping)
# ---------------------------------------------------------------------------
_SMOOTH_SMALL_CACHE: dict[tuple[tuple[Q, ...], int], tuple[arb_poly, int]] = {}
_SMOOTH_SARB_CACHE: dict[tuple[tuple[Q, ...], int], list[arb]] = {}
_SMOOTH_C2_CACHE: dict[tuple[Q, ...], arb] = {}


def _smooth_c2_bound_cached(s_tuple: tuple[Q, ...]) -> arb:
    hit = _SMOOTH_C2_CACHE.get(s_tuple)
    if hit is not None:
        return hit
    if not s_tuple or all(c == 0 for c in s_tuple):
        res = arb(0)
        _SMOOTH_C2_CACHE[s_tuple] = res
        return res
    pa = arb_poly([CU.arb_from_q(c) for c in s_tuple])
    one = arb(1)
    tot = arb(0)
    n_boxes = 32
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


def _smooth_inv_1pxp2_jet(S_q: list[Q], x_mid: arb, rad: arb) -> tuple[arb, arb, arb]:
    s_tuple = tuple(S_q)
    if not s_tuple or all(c == 0 for c in s_tuple):
        return arb(0), arb(0), arb(0)
    c2_bound = _smooth_c2_bound_cached(s_tuple)
    x_hi = (x_mid + rad).upper()
    if x_hi <= arb("0.08"):
        key = (s_tuple, int(ctx.dps))
        cached = _SMOOTH_SMALL_CACHE.get(key)
        if cached is None:
            K = max(24, int(ctx.dps / 1.05) + 6)
            coeffs = [
                CU.arb_from_q(mom_phi_q(S_q, 2 * k)) * (arb(1) if (k % 2 == 0) else arb(-1))
                for k in range(K)
            ]
            cached = (arb_poly(coeffs), K)
            _SMOOTH_SMALL_CACHE[key] = cached
        Q_poly, K = cached
        c0, c1, err_q = _arb_poly_taylor_jet(Q_poly, x_mid, rad)
        return c0, c1, (err_q + ((x_hi ** K) * c2_bound).upper()).upper()

    deg = len(S_q) - 1
    key_s = (s_tuple, int(ctx.dps))
    S_arb = _SMOOTH_SARB_CACHE.get(key_s)
    if S_arb is None:
        S_arb = [CU.arb_from_q(c) for c in S_q]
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
            J.append(sj + arb(0, (xp / arb(m + 2 * nterms + 1)).upper()))
            K_vec.append(sk + arb(0, (arb(nterms + 1) * xp / arb(m + 2 * nterms + 3)).upper()))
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
    return val0, deriv1, ((rad * rad) * c2_bound).upper()


def _arb_poly_L1_and_invrts(poly_q: list[Q], n_boxes: int = 32) -> tuple[arb, arb]:
    if not poly_q or all(c == 0 for c in poly_q):
        return arb(0), arb(0)
    pa = arb_poly([CU.arb_from_q(c) for c in poly_q])
    one = arb(1)
    tot_l1 = arb(0)
    tot_ir = arb(0)
    for i in range(n_boxes):
        slo = arb(i) / arb(n_boxes)
        shi = arb(i + 1) / arb(n_boxes)
        sm = (slo + shi) / arb(2)
        sr = ((shi - slo) / arb(2)).upper()
        mag = abs(pa(arb_poly([sm, one]))(arb(0, sr))).upper()
        tot_l1 += mag * (shi - slo)
        tot_ir += mag * arb(2) * (shi.sqrt() - slo.sqrt())
    return tot_l1.upper(), tot_ir.upper()


# ---------------------------------------------------------------------------
# Runtime-certified Bessel & Volterra-Gronwall constants (ALL Wigner d's!)
# ---------------------------------------------------------------------------
def certify_volterra_constants_all(l_cut: int, x0_q: Q) -> dict[str, Any]:
    """Certify rigorous Arb Bessel A_k, kernel M_k, and Volterra-Gronwall constants
    for k in {0, 1, 2, 3, 4, 5} and ALL Wigner d-functions across all 4 scattering sectors.
    """
    old_dps = ctx.dps
    ctx.dps = 50
    try:
        nu_min = arb(l_cut) + arb("0.5")
        th0 = arb(2) * (CU.arb_from_q(x0_q).sqrt()).asin()

        A_k: dict[int, arb] = {0: (arb(2) / arb.pi()).sqrt().upper()}
        M_k: dict[int, arb] = {0: arb(1)}

        for k in (1, 2, 3, 4, 5):
            z_cut = {1: 14, 2: 16, 3: 22, 4: 28, 5: 36}[k]
            zc = arb(z_cut)
            a_max = (zc * (acb(zc).bessel_j(k).real ** 2 + acb(zc).bessel_y(k).real ** 2)).sqrt().upper()
            N = 360
            for i in range(N):
                zlo = arb(1) + arb(z_cut - 1) * arb(i) / arb(N)
                zhi = arb(1) + arb(z_cut - 1) * arb(i + 1) / arb(N)
                zm = (zlo + zhi) / arb(2)
                h = (zhi - zlo) / arb(2)
                lip = arb(1) / (arb(2) * zlo.sqrt()) + zhi.sqrt()
                val = (zm.sqrt() * abs(acb(zm).bessel_j(k).real) + lip * h).upper()
                if val > a_max:
                    a_max = val
            assert a_max > arb(1) / arb((2 ** k) * math.factorial(k))
            A_k[k] = a_max

        for k in (2, 3, 4):
            fac = math.factorial(k)
            a_max = A_k[k]
            s_star = (float(a_max) * fac * (2 ** k)) ** (2.0 / (2 * k + 1))
            ss = arb(s_star)
            m_ss = (ss * (acb(ss).bessel_j(k).real ** 2 + acb(ss).bessel_y(k).real ** 2)).sqrt().upper()
            M1 = ((arb.pi() / 2) * m_ss * m_ss).upper()

            s0 = arb("0.25")
            jt0_ub = arb(1) / arb((2 ** k) * fac)
            yt0_ub = (arb(math.factorial(k - 1) * (2 ** k)) / arb.pi() * arb("1.08")).upper()
            assert (abs(s0 ** k * acb(s0).bessel_y(k).real)).upper() < yt0_ub

            sup2 = ((s0 / arb((2 ** k) * fac)) * (s0 ** (2 * k) * jt0_ub + yt0_ub) / a_max).upper()
            NB = 100
            s_grid = []
            for i in range(NB):
                slo = s0 + (ss - s0) * arb(i) / arb(NB)
                shi = s0 + (ss - s0) * arb(i + 1) / arb(NB)
                sb = arb((slo + shi) / 2, (shi - slo) / 2)
                jk = acb(sb).bessel_j(k).real
                yk = acb(sb).bessel_y(k).real
                v2 = (sb * ((sb / 2) ** k) / arb(fac) * (jk * jk + yk * yk).sqrt() / a_max).upper()
                if v2 > sup2:
                    sup2 = v2
                s_grid.append((sb, jk / (sb ** k), yk * (sb ** k)))
            M2 = ((arb.pi() / 2) * m_ss * sup2).upper()

            jt_max = max([jt0_ub] + [abs(jt).upper() for _, jt, _ in s_grid])
            yt_max = max([yt0_ub] + [abs(yt).upper() for _, _, yt in s_grid])
            M3 = ((arb.pi() / 2) * s0 * (jt0_ub * yt_max + yt0_ub * jt_max)).upper()
            N3 = 50
            g3 = []
            for i in range(N3):
                slo = s0 + (ss - s0) * arb(i) / arb(N3)
                shi = s0 + (ss - s0) * arb(i + 1) / arb(N3)
                sb = arb((slo + shi) / 2, (shi - slo) / 2)
                jk = acb(sb).bessel_j(k).real
                yk = acb(sb).bessel_y(k).real
                g3.append((sb, jk / (sb ** k), yk * (sb ** k)))
            for i in range(N3):
                sb, jts, yts = g3[i]
                for j in range(i, N3):
                    zb, jtz, ytz = g3[j]
                    if i == j:
                        r_lo = (sb.lower() / zb.upper()) ** (2 * k)
                        ratio = arb((r_lo + arb(1)) / 2, (arb(1) - r_lo) / 2)
                    else:
                        ratio = (sb / zb) ** (2 * k)
                    val = ((arb.pi() / 2) * sb * abs(ratio * jts * ytz - yts * jtz)).upper()
                    if val > M3:
                        M3 = val
            M_k[k] = max(M1, M2, M3)

        def dq_piece_bounds(a: int, b: int, t_end: arb) -> tuple[arb, arb, arb]:
            f1_0 = arb(1) / arb(12)
            f2_0 = arb(1) / arb(4)
            f1_e = arb(1) / (arb(4) * (t_end / 2).sin() ** 2) - arb(1) / (t_end * t_end)
            f2_e = arb(1) / (arb(4) * (t_end / 2).cos() ** 2)
            c1 = arb(a * a) - arb(1) / arb(4)
            c2 = arb(b * b) - arb(1) / arb(4)
            q0 = c1 * f1_0 + c2 * f2_0
            q_max = (abs(c1) * f1_e + abs(c2) * f2_e).upper()
            q2_max = (abs(c1) * (f1_e - f1_0) / (t_end * t_end) + abs(c2) * (f2_e - f2_0) / (t_end * t_end)).upper()
            return q0, q_max, q2_max

        wigner: dict[str, dict[str, arb]] = {}
        B_t2: dict[str, arb] = {}
        pi2 = arb.pi() / 2
        w_specs = (
            ("(0,0)", 0, 0, 0),
            ("(2,2)", 0, 4, 0),
            ("(2,0)", 2, 2, 2),
            ("(2,-2)", 4, 0, 4),
            ("(1,1)", 0, 2, 0),
            ("(3,3)", 0, 6, 0),
            ("(3,1)", 2, 4, 2),
            ("(4,4)", 0, 8, 0),
            ("(4,0)", 4, 4, 4),
            ("(4,2)", 2, 6, 2),
            ("(4,1)", 3, 5, 3),
            ("(3/2,3/2)", 0, 3, 0),
            ("(5/2,5/2)", 0, 5, 0),
        )
        for name, a, b, k in w_specs:
            q0, q_max_th0, q2_th0 = dq_piece_bounds(a, b, th0)
            int_dq_pi2 = arb(0)
            for i in range(20):
                tlo = pi2 * arb(i) / arb(20)
                thi = pi2 * arb(i + 1) / arb(20)
                _, qm_hi, _ = dq_piece_bounds(a, b, thi)
                int_dq_pi2 += qm_hi * (thi - tlo)
            B_half = (A_k[k] * ((M_k[k] * int_dq_pi2 / nu_min).exp())).upper()
            wigner[name] = {
                "k": arb(k), "q0": q0, "q_max_th0": q_max_th0, "q2_th0": q2_th0, "B_half_pi2": B_half,
            }
        B_t2["(0,0)"] = wigner["(0,0)"]["B_half_pi2"]
        B_t2["(2,0)"] = wigner["(2,0)"]["B_half_pi2"]
        B_t2["(2,2)"] = max(wigner["(2,2)"]["B_half_pi2"], wigner["(2,-2)"]["B_half_pi2"])
        B_t2["(2,-2)"] = B_t2["(2,2)"]
        return {"A_k": A_k, "M_k": M_k, "wigner": wigner, "B_t2": B_t2, "th0": th0, "nu_min": nu_min}
    finally:
        ctx.dps = old_dps


# ---------------------------------------------------------------------------
# Exact Lommel Hankel closed forms for k in {0, 2, 3, 4}
# ---------------------------------------------------------------------------
def _hankel_poly_arb(a_q: list[Q], k: int, b_box: arb) -> arb:
    if all(c == 0 for c in a_q):
        return arb(0)
    a_arb = [CU.arb_from_q(c) for c in a_q]
    b_hi = float(b_box.upper())
    j_max = max(35, int(1.6 * b_hi) + 25)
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
    z_mid = b_box.mid() / arb(2)
    z_rad = b_box.rad() / arb(2)
    z2_mid = z_mid * z_mid
    z2_rad = arb(2) * z_mid * z_rad + z_rad * z_rad
    P_ser = arb_poly(coeffs)
    c0, c1, e2 = _arb_poly_taylor_jet(P_ser, z2_mid, z2_rad)
    ser_val = _eval_jet_interval(c0, c1, e2, z2_rad)
    z_hi = b_box.upper() / arb(2)
    ratio = (z_hi * z_hi) / (arb(j_max) * arb(j_max + k))
    assert ratio.upper() < arb("0.5")
    fac_jm = fac_j * j_max
    fac_jmk = fac_jk * (j_max + k)
    l1_a = sum((abs(c) / arb(m + 2 * j_max + k + 1) for m, c in enumerate(a_arb)), arb(0))
    tail = (arb(2) * (z_hi ** (2 * j_max + k)) / (arb(fac_jm) * arb(fac_jmk)) * l1_a).upper()
    zk_box = (b_box / arb(2)) ** k
    return zk_box * ser_val + arb(0, tail)


def _lommel_exact_decomp(a_q: list[Q], k: int) -> tuple[dict[int, Q], dict[int, Q], dict[int, Q], dict[int, Q]]:
    """Exact algebraic decomposition for k in {0, 2, 4} of int_0^1 f(s) J_k(bs) ds
    into C_pure(1/b) + P_J0(1/b)*J_0(b) + Q_J1(1/b)*J_1(b) + R_dH(1/b)*DeltaH(b).
    """
    assert k in (0, 2, 4)
    if all(c == 0 for c in a_q):
        return {}, {}, {}, {}

    def add_d(d: dict[int, Q], p: int, v: Q) -> None:
        if v == 0:
            return
        nv = d.get(p, Q(0)) + v
        if nv == 0:
            d.pop(p, None)
        else:
            d[p] = nv

    c_Jk: dict[int, Q] = {}
    c_Jkp: dict[int, Q] = {}
    c_I0: dict[int, Q] = {}
    c_I1: dict[int, Q] = {}
    for m, am in enumerate(a_q):
        if am == 0:
            continue
        cur = am
        r = m
        p_pow = 0
        while r >= 2:
            if k == 0 and r == 1:
                break
            add_d(c_Jkp, p_pow + 2, -cur)
            add_d(c_Jk, p_pow + 2, cur * Q(r - 1))
            cur = cur * Q(k * k - (r - 1) * (r - 1))
            r -= 2
            p_pow += 2
            if cur == 0:
                break
        if cur != 0:
            if r == 0:
                add_d(c_I0, p_pow, cur)
            elif r == 1:
                add_d(c_I1, p_pow, cur)
            else:
                raise AssertionError(r)

    C_pure: dict[int, Q] = {}
    P_J0: dict[int, Q] = {}
    Q_J1: dict[int, Q] = {}
    R_dH: dict[int, Q] = {}

    def add_J(kind: str, p: int, c: Q) -> None:
        if c == 0:
            return
        if kind == "J0":
            add_d(P_J0, p, c)
        elif kind == "J1":
            add_d(Q_J1, p, c)
        elif kind == "J2":
            add_d(Q_J1, p + 1, 2 * c)
            add_d(P_J0, p, -c)
        elif kind == "J3":
            add_d(Q_J1, p + 2, 8 * c)
            add_d(Q_J1, p, -c)
            add_d(P_J0, p + 1, -4 * c)
        elif kind == "J4":
            add_d(Q_J1, p + 3, 48 * c)
            add_d(Q_J1, p + 1, -8 * c)
            add_d(P_J0, p + 2, -24 * c)
            add_d(P_J0, p, c)
        elif kind == "J5":
            add_d(Q_J1, p + 4, 384 * c)
            add_d(Q_J1, p + 2, -72 * c)
            add_d(Q_J1, p, c)
            add_d(P_J0, p + 3, -192 * c)
            add_d(P_J0, p + 1, 12 * c)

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

    for p in C_pure:
        assert p >= 3, f"C_pure power {p}"
    for p in P_J0:
        assert p >= 4, f"P_J0 power {p}"
    for p in Q_J1:
        assert p >= 4, f"Q_J1 power {p}"
    for p in R_dH:
        assert p >= 3, f"R_dH power {p}"
    return C_pure, P_J0, Q_J1, R_dH


def _lommel_tail_b3_ub(
    decomp: tuple[dict[int, Q], dict[int, Q], dict[int, Q], dict[int, Q]],
    b_tail: arb,
    A_k: dict[int, arb],
) -> arb:
    Cp, Pj, Qj, Rd = decomp
    A0, A1 = A_k[0], A_k[1]
    rtb = b_tail.sqrt()
    s = arb(0)
    for p, v in Cp.items():
        if p > 3:
            s += abs(CU.arb_from_q(v)) / (b_tail ** (p - 3))
    for p, v in Pj.items():
        s += abs(CU.arb_from_q(v)) * A0 / ((b_tail ** (p - 3)) * rtb)
    for p, v in Qj.items():
        s += abs(CU.arb_from_q(v)) * A1 / ((b_tail ** (p - 3)) * rtb)
    for p, v in Rd.items():
        s += abs(CU.arb_from_q(v)) * (arb(2) * A0 / arb(3)) / ((b_tail ** (p - 2)) * rtb)
    return s.upper()


def _eval_hankel_arb(
    a_q: list[Q],
    decomp: tuple[dict[int, Q], dict[int, Q], dict[int, Q], dict[int, Q]],
    k: int,
    b_box: arb,
    A_k: dict[int, arb],
) -> arb:
    if b_box.upper() <= arb(18):
        return _hankel_poly_arb(a_q, k, b_box)
    Cp, Pj, Qj, Rd = decomp
    bm = b_box.mid()
    brad = b_box.rad()
    blo = b_box.lower()
    assert blo >= arb(15)
    j0 = acb(bm).bessel_j(0).real + arb(0, brad)
    j1 = acb(bm).bessel_j(1).real + arb(0, brad)
    dh = arb(0, (arb(2) * A_k[0] / (arb(3) * blo * blo.sqrt())).upper())
    inv_b = arb(1) / b_box

    def eval_dict(d: dict[int, Q]) -> arb:
        if not d:
            return arb(0)
        pmax = max(d.keys())
        cs = [CU.arb_from_q(d.get(p, Q(0))) for p in range(pmax + 1)]
        c0, c1, e2 = _arb_poly_taylor_jet(arb_poly(cs), inv_b.mid(), inv_b.rad())
        return _eval_jet_interval(c0, c1, e2, inv_b.rad())

    return eval_dict(Cp) + eval_dict(Pj) * j0 + eval_dict(Qj) * j1 + eval_dict(Rd) * dh


def _quad_min_on_0_T(c0_lo: arb, c1_hi: arb, c2_lo: arb, T_max: arb) -> arb:
    v0 = c0_lo
    vT = (c0_lo - c1_hi * T_max + c2_lo * T_max * T_max).lower()
    res = min(v0, vT)
    if c2_lo > arb(0) and c1_hi > arb(0):
        t_star = c1_hi / (arb(2) * c2_lo)
        if t_star.lower() < T_max.upper():
            res = min(res, (c0_lo - c1_hi * c1_hi / (arb(4) * c2_lo)).lower())
    return res


# ---------------------------------------------------------------------------
# Part A: Exact gamma-gamma all-spin Arb certifier (R_low, T2, T3)
# ---------------------------------------------------------------------------
def _uk_log_u_box(u_box: arb, k: int) -> arb:
    ulo = max(arb(0), u_box.lower())
    uhi = u_box.upper()
    ustar = (-arb(1) / arb(k)).exp()

    def ev(u: arb) -> arb:
        return arb(0) if u == arb(0) else (u ** k) * u.log()

    cand = [ev(ulo), ev(uhi)]
    if ulo < ustar < uhi:
        cand.append(ev(ustar))
    lo = min(c.lower() for c in cand)
    hi = max(c.upper() for c in cand)
    return arb((lo + hi) / 2, (hi - lo) / 2)


def _int_poly_div_1_minus_rp(poly_a: list[arb], R_arb: list[arb], r: arb, sign_minus: bool, om_pow: int = 3) -> arb:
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
        uk_log = _uk_log_u_box(u, om_pow)
        R_p0 = _poly_eval_arb(R_arb, p0)
        return (arb(-1) ** (om_pow + 1)) * uk_log * R_p0 / (r ** (om_pow + 1)) - int_q1 / r
    return rem * (arb(1) + r).log() / r + int_q1 / r


def _int_poly_div_1_minus_rp_sq(poly_a: list[arb], R_arb: list[arb], Rp_arb: list[arb], r: arb, sign_minus: bool) -> arb:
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
    return rem0 / (arb(1) + r) + rem1 * (arb(1) + r).log() / (r * r) + int_q2 / (r * r)


def _dense_r_q(coeffs_q: list[Q] | tuple[Q, ...], ks: tuple[int, ...]) -> list[Q]:
    out = [Q(0)] * (max(ks) + 1)
    for c, k in zip(coeffs_q, ks):
        out[k] += c
    return out


def _shift_poly_q(poly_q: list[Q], k: int) -> list[Q]:
    return [Q(0)] * k + list(poly_q)


def _int_shifted_div_1my_lip(R_q: list[Q], p_pow: int, om_pow: int = 3) -> arb:
    if not R_q or all(c == 0 for c in R_q):
        return arb(0)
    ra = arb_poly([CU.arb_from_q(c) for c in R_q])
    one = arb(1)
    tot = arb(0)
    for i in range(32):
        plo = arb(i) / arb(32)
        phi = arb(i + 1) / arb(32)
        pm = (plo + phi) / arb(2)
        pr = ((phi - plo) / arb(2)).upper()
        pb = arb(pm, pr)
        rv = abs(ra(arb_poly([pm, one]))(arb(0, pr))).upper()
        wt = ((pb ** (p_pow + 2)) * ((one - pb) ** (om_pow - 2)) / ((one + pb) ** 2)).upper()
        tot += wt * rv * (phi - plo)
    return tot.upper()


def _int_shifted_div_1my_sq_lip(R_q: list[Q], p_pow: int) -> arb:
    if not R_q or all(c == 0 for c in R_q):
        return arb(0)
    ra = arb_poly([CU.arb_from_q(c) for c in R_q])
    one = arb(1)
    tot = arb(0)
    for i in range(32):
        plo = arb(i) / arb(32)
        phi = arb(i + 1) / arb(32)
        pm = (plo + phi) / arb(2)
        pr = ((phi - plo) / arb(2)).upper()
        pb = arb(pm, pr)
        rv = abs(ra(arb_poly([pm, one]))(arb(0, pr))).upper()
        wt = (arb(2) * (pb ** (p_pow + 2)) / ((one + pb) ** 3)).upper()
        tot += wt * rv * (phi - plo)
    return tot.upper()


def _int_shifted_div_1my(P_q: list[Q], R_q: list[Q], p_pow: int, xm: arb, xrad: arb, lip: arb, om_pow: int = 3) -> arb:
    if all(c == 0 for c in P_q):
        return arb(0)
    if xm <= arb("0.04"):
        # Fast exact Maclaurin series on small x <= 0.04!
        Ps = _shift_poly_q(P_q, p_pow)
        xb = arb(xm, xrad)
        s = arb(0)
        xp = arb(1)
        for k in range(28):
            s += CU.arb_from_q(mom_phi_q(Ps, 2 * k)) * xp
            xp *= xb
        l1, _ = _arb_poly_L1_and_invrts(Ps)
        rem = ((xb.upper() ** 28) / (arb(1) - xb.upper()) * l1).upper()
        return s + arb(0, rem)
    rm = xm.sqrt()
    Ps = [CU.arb_from_q(c) for c in _shift_poly_q(P_q, p_pow)]
    Rs = [CU.arb_from_q(c) for c in _shift_poly_q(R_q, p_pow)]
    mid_val = (
        _int_poly_div_1_minus_rp(Ps, Rs, rm, True, om_pow)
        + _int_poly_div_1_minus_rp(Ps, Rs, rm, False, om_pow)
    ) / arb(2)
    return mid_val + arb(0, (lip * xrad).upper())


def _int_shifted_div_1my_sq(P_q: list[Q], R_q: list[Q], p_pow: int, xm: arb, xrad: arb, lip: arb) -> arb:
    if all(c == 0 for c in P_q):
        return arb(0)
    rm = xm.sqrt()
    Ps = [CU.arb_from_q(c) for c in _shift_poly_q(P_q, p_pow)]
    Rs = [CU.arb_from_q(c) for c in _shift_poly_q(R_q, p_pow)]
    Rps = [arb(m) * Rs[m] for m in range(1, len(Rs))]
    mid_val = (
        _int_poly_div_1_minus_rp_sq(Ps, Rs, Rps, rm, True)
        + _int_poly_div_1_minus_rp_sq(Ps, Rs, Rps, rm, False)
        + _int_poly_div_1_minus_rp(Ps, Rs, rm, True, 3)
        + _int_poly_div_1_minus_rp(Ps, Rs, rm, False, 3)
    ) / arb(4)
    return mid_val + arb(0, (lip * xrad).upper())


def _int_shifted_div_1py(P_q: list[Q], p_pow: int, xm: arb, xrad: arb) -> arb:
    j = _smooth_inv_1pxp2_jet(_shift_poly_q(P_q, p_pow), xm, xrad)
    return _eval_jet_interval(*j, xrad)


def _r_poly_eval(coeffs_arb: list[arb], ks: tuple[int, ...], p: arb) -> arb:
    if not coeffs_arb or all(c == arb(0) for c in coeffs_arb):
        return arb(0)
    dense = [arb(0)] * (max(ks) + 1)
    for c, k in zip(coeffs_arb, ks):
        dense[k] += c
    pa = arb_poly(dense)
    pm, pr = p.mid(), p.rad()
    return pa(pm) if pr == arb(0) else pa(arb_poly([pm, arb(1)]))(arb(0, pr))


def certify_gg_rlow(
    bname: str,
    spec: dict[str, Any],
    phis: dict[str, list[Q]],
    gg_tab: dict[str, dict[int, tuple[fmpq_poly, fmpq]]],
    l_cut: int,
    *,
    stop_on_fail: bool = False,
) -> dict[str, Any]:
    """Certify gamma-gamma R_low (0 <= l <= l_cut, x in [0, 1]) AND record per-spin lower bounds
    (min_v11, min_v22, min_det, max_rho) for exact coupled 4x4/5x5 Sylvester composition.
    """
    old_dps = ctx.dps
    ctx.dps = 180
    try:
        phig, phif, phih, phi0, phib = phis["g"], phis["f"], phis["h"], phis["0"], phis["b"]
        mat_req = bool(spec["matrix_psd"])
        is_dual_bnd = bool(spec["exact_duality_boundary_l0_vm0"])

        mu0_g = mom_phi_q(phig, 0)
        mu0_f = mom_phi_q(phif, 0)
        mu1_f = mom_phi_q(phif, 2)
        v0_min_q = min(mu0_g + mu0_f, mu0_g + mu0_f + Q(3, 2) * mu1_f)
        vm0_min_q = min(mu0_g - mu0_f, mu0_g - mu0_f - Q(3, 2) * mu1_f)
        assert v0_min_q > 0
        assert vm0_min_q >= 0 if is_dual_bnd else vm0_min_q > 0

        min_scalar = arb("1e99")
        min_det = arb("1e99")
        per_even_l: dict[int, dict[str, Any]] = {
            0: {
                "m11_lb": CU.arb_from_q(v0_min_q).lower(),
                "m22_lb": arb(0),
                "det_lb": arb(0),
                "rho_ub": arb(0),
                "bins": {
                    0: {
                        "m11_lb": CU.arb_from_q(v0_min_q).lower(),
                        "m22_lb": arb(0),
                        "det_lb": arb(0),
                        "rho_ub": arb(0),
                    }
                },
            }
        }
        total_boxes = 0

        for l in range(2, l_cut + 1):
            ctx.dps = max(48, int(0.75 * l) + 28)
            is_even = (l % 2 == 0)
            if is_even:
                p_g1, _ = gg_tab["Ig1"][l]
                p_f, r_f = gg_tab["If"][l]
                p_01, _ = gg_tab["I01"][l]
                p_b1, r_b1 = gg_tab["Ib1"][l]
                P1p_q = _add_polys_q([
                    _integrate_y_poly_against_phi(p_g1, phig),
                    _integrate_y_poly_against_phi(p_f, phif),
                    _integrate_y_poly_against_phi(p_01, phi0),
                    _integrate_y_poly_against_phi(p_b1, phib),
                ])
                S1p_q = _add_polys_q([
                    _scale_poly_q(phif, CU.q_from_fmpq(r_f)),
                    _scale_poly_q(phib, CU.q_from_fmpq(r_b1)),
                ])
                P1m_q = _add_polys_q([
                    _integrate_y_poly_against_phi(p_g1, phig),
                    _scale_poly_q(_integrate_y_poly_against_phi(p_f, phif), Q(-1)),
                    _integrate_y_poly_against_phi(p_01, phi0),
                    _integrate_y_poly_against_phi(p_b1, phib),
                ])
                S1m_q = _add_polys_q([
                    _scale_poly_q(phif, -CU.q_from_fmpq(r_f)),
                    _scale_poly_q(phib, CU.q_from_fmpq(r_b1)),
                ])
                p_g2, r_g2 = gg_tab["Ig2"][l]
                p_02, r_02 = gg_tab["I02"][l]
                p_b2, _ = gg_tab["Ib22_even"][l]
                P2_q = _add_polys_q([
                    _integrate_y_poly_against_phi(p_g2, phig),
                    _integrate_y_poly_against_phi(p_02, phi0),
                    _integrate_y_poly_against_phi(p_b2, phib),
                ])
                S2_q = _add_polys_q([
                    _scale_poly_q(phig, CU.q_from_fmpq(r_g2)),
                    _scale_poly_q(phi0, CU.q_from_fmpq(r_02)),
                ])
                P1p_a = _poly_q_to_arb_poly(P1p_q)
                P1m_a = _poly_q_to_arb_poly(P1m_q)
                P2_a = _poly_q_to_arb_poly(P2_q)

                if mat_req:
                    p_hr, r_hr = gg_tab["Ih_red"][l]
                    Ph_a = _poly_q_to_arb_poly(_integrate_y_poly_against_phi(p_hr, phih))
                    Sh_q = _scale_poly_q(phih, CU.q_from_fmpq(r_hr))
                    pref_h = arb((l - 1) * l * (l + 1) * (l + 2)).sqrt()
                else:
                    Ph_a = arb_poly([arb(0)])
                    Sh_q = [Q(0)]
                    pref_h = arb(0)

                l_m11 = arb("1e99")
                l_m22 = arb("1e99")
                l_det = arb("1e99")
                l_rho = arb(0)
                j_bins = _rlow_bins_for_J(l)
                per_bin: dict[int, dict[str, arb]] = {
                    k: {"m11_lb": arb("1e99"), "m22_lb": arb("1e99"), "det_lb": arb("1e99"), "rho_ub": arb(0)}
                    for k, _, _ in j_bins
                }

                x_start = Q(0)
                if is_dual_bnd:
                    x_s = Q(1, max(400, 12 * l * l))
                    assert x_s < j_bins[0][2], f"x_s={x_s} exceeds bin 0 edge {j_bins[0][2]} at l={l}"
                    # V-(x)/x > 0 near x=0
                    d_vm = P1m_a[1] if P1m_a.degree() >= 1 else arb(0)
                    d_vm += -CU.arb_from_q(mom_phi_q(S1m_q, 2))
                    assert d_vm.lower() > arb(0)
                    # Check small x_s box directly on V1+, V2+, det and ratio for V-
                    xm0 = CU.arb_from_q(x_s / 2)
                    xr0 = CU.arb_from_q(x_s / 2)
                    c2_s1m = _smooth_c2_bound_cached(tuple(S1m_q))
                    # Bound |P1m''(x)| on [0, x_s] via derivative Taylor shift
                    p1m_d2 = P1m_a.derivative().derivative()
                    d2_ub = abs(p1m_d2(arb_poly([xm0, arb(1)]))(arb(0, xr0))).upper() + arb(2) * c2_s1m
                    assert (d_vm - d2_ub * CU.arb_from_q(x_s)).lower() > arb(0)
                    # Also check V1+, V2+, det on [0, x_s]
                    j1p = tuple(a + b for a, b in zip(_arb_poly_taylor_jet(P1p_a, xm0, xr0), _smooth_inv_1pxp2_jet(S1p_q, xm0, xr0)))
                    j2p = tuple(a + b for a, b in zip(_arb_poly_taylor_jet(P2_a, xm0, xr0), _smooth_inv_1pxp2_jet(S2_q, xm0, xr0)))
                    v1p0 = _eval_jet_interval(*j1p, xr0)
                    v2p0 = _eval_jet_interval(*j2p, xr0)
                    assert v1p0.lower() > arb(0) and v2p0.lower() > arb(0)
                    l_m11 = min(l_m11, v1p0.lower())
                    l_m22 = min(l_m22, v2p0.lower())
                    per_bin[0]["m11_lb"] = min(per_bin[0]["m11_lb"], v1p0.lower())
                    per_bin[0]["m22_lb"] = min(per_bin[0]["m22_lb"], v2p0.lower())
                    if mat_req:
                        jh0 = tuple(pref_h * (a + b) for a, b in zip(_arb_poly_taylor_jet(Ph_a, xm0, xr0), _smooth_inv_1pxp2_jet(Sh_q, xm0, xr0)))
                        det0 = _eval_det_jet_interval(j1p, j2p, jh0, xr0)
                        assert det0.lower() > arb(0)
                        l_det = min(l_det, det0.lower())
                        per_bin[0]["det_lb"] = min(per_bin[0]["det_lb"], det0.lower())
                        vh0 = _eval_jet_interval(*jh0, xr0)
                        rho0 = (abs(vh0) / (v1p0.lower() * v2p0.lower()).sqrt()).upper()
                        l_rho = max(l_rho, rho0)
                        per_bin[0]["rho_ub"] = max(per_bin[0]["rho_ub"], rho0)
                    x_start = x_s

                stack: list[tuple[int, Q, Q]] = []
                for k_b, bxlo, bxhi in reversed(j_bins):
                    alo = max(bxlo, x_start)
                    if bxhi <= alo:
                        continue
                    n_sp = 2 if (l > 40 and (bxhi - alo) > Q(1, 4)) else 1
                    for ii in range(n_sp - 1, -1, -1):
                        stack.append((k_b, alo + (bxhi - alo) * Q(ii, n_sp), alo + (bxhi - alo) * Q(ii + 1, n_sp)))
                boxes_l = 0
                while stack:
                    k_b, xlo_q, xhi_q = stack.pop(0) if stop_on_fail else stack.pop()
                    boxes_l += 1
                    xm = CU.arb_from_q((xlo_q + xhi_q) / 2)
                    xr = CU.arb_from_q((xhi_q - xlo_q) / 2)
                    j1p = tuple(a + b for a, b in zip(_arb_poly_taylor_jet(P1p_a, xm, xr), _smooth_inv_1pxp2_jet(S1p_q, xm, xr)))
                    j1m = tuple(a + b for a, b in zip(_arb_poly_taylor_jet(P1m_a, xm, xr), _smooth_inv_1pxp2_jet(S1m_q, xm, xr)))
                    j2p = tuple(a + b for a, b in zip(_arb_poly_taylor_jet(P2_a, xm, xr), _smooth_inv_1pxp2_jet(S2_q, xm, xr)))
                    v1p = _eval_jet_interval(*j1p, xr)
                    v1m = _eval_jet_interval(*j1m, xr)
                    v2p = _eval_jet_interval(*j2p, xr)
                    ok = (
                        v1p.lower() > arb(0)
                        and v1m.lower() > arb(0)
                        and v2p.lower() > arb(0)
                        and v1p.lower() > arb("0.5") * v1p.mid()
                        and v2p.lower() > arb("0.5") * v2p.mid()
                    )
                    det_val = arb(1)
                    rho_val = arb(0)
                    if mat_req:
                        jh = tuple(pref_h * (a + b) for a, b in zip(_arb_poly_taylor_jet(Ph_a, xm, xr), _smooth_inv_1pxp2_jet(Sh_q, xm, xr)))
                        det_val = _eval_det_jet_interval(j1p, j2p, jh, xr)
                        if stop_on_fail and det_val.upper() < arb(0):
                            return {
                                "certified": False,
                                "reason": "matrix_det_nonpositive",
                                "witness_l": l,
                                "witness_x_box": [str(xlo_q), str(xhi_q)],
                                "diagonals_positive": bool(v1p.lower() > arb(0) and v2p.lower() > arb(0)),
                                "witness_det_ub": CU.arb_to_dyadic_upper(det_val),
                            }
                        ok = ok and (det_val.lower() > arb(0))
                        if ok:
                            vh = _eval_jet_interval(*jh, xr)
                            rho_val = (abs(vh) / (v1p.lower() * v2p.lower()).sqrt()).upper()
                            # Keep rho_val < 0.999 cleanly via subdivision if wide
                            if rho_val >= arb("0.999"):
                                ok = False
                    if ok:
                        for lv in (v1p.lower(), v1m.lower(), v2p.lower()):
                            if lv < min_scalar:
                                min_scalar = lv
                        if v1p.lower() < l_m11:
                            l_m11 = v1p.lower()
                        if v2p.lower() < l_m22:
                            l_m22 = v2p.lower()
                        pb_d = per_bin[k_b]
                        if v1p.lower() < pb_d["m11_lb"]:
                            pb_d["m11_lb"] = v1p.lower()
                        if v2p.lower() < pb_d["m22_lb"]:
                            pb_d["m22_lb"] = v2p.lower()
                        if mat_req:
                            if det_val.lower() < min_det:
                                min_det = det_val.lower()
                            if det_val.lower() < l_det:
                                l_det = det_val.lower()
                            if rho_val > l_rho:
                                l_rho = rho_val
                            if det_val.lower() < pb_d["det_lb"]:
                                pb_d["det_lb"] = det_val.lower()
                            if rho_val > pb_d["rho_ub"]:
                                pb_d["rho_ub"] = rho_val
                    else:
                        if boxes_l > 4500:
                            raise RuntimeError(f"R_low fail at {bname} l={l} [{float(xlo_q):.5f},{float(xhi_q):.5f}]")
                        xmid_q = (xlo_q + xhi_q) / 2
                        stack.append((k_b, xmid_q, xhi_q))
                        stack.append((k_b, xlo_q, xmid_q))
                per_even_l[l] = {"m11_lb": l_m11, "m22_lb": l_m22, "det_lb": l_det, "rho_ub": l_rho, "bins": per_bin}
                total_boxes += boxes_l
            else:
                p_g2, r_g2 = gg_tab["Ig2"][l]
                p_02, r_02 = gg_tab["I02"][l]
                p_bo, _ = gg_tab["Ib22_odd"][l]
                Po_q = _add_polys_q([
                    _integrate_y_poly_against_phi(p_g2, phig),
                    _integrate_y_poly_against_phi(p_02, phi0),
                    _integrate_y_poly_against_phi(p_bo, phib),
                ])
                So_q = _add_polys_q([
                    _scale_poly_q(phig, CU.q_from_fmpq(r_g2)),
                    _scale_poly_q(phi0, CU.q_from_fmpq(r_02)),
                ])
                Po_a = _poly_q_to_arb_poly(Po_q)
                n_init = 2 if l <= 12 else (4 if l <= 40 else 8)
                stack = [(Q(i, n_init), Q(i + 1, n_init)) for i in range(n_init - 1, -1, -1)]
                boxes_l = 0
                while stack:
                    xlo_q, xhi_q = stack.pop()
                    boxes_l += 1
                    xm = CU.arb_from_q((xlo_q + xhi_q) / 2)
                    xr = CU.arb_from_q((xhi_q - xlo_q) / 2)
                    jo = tuple(a + b for a, b in zip(_arb_poly_taylor_jet(Po_a, xm, xr), _smooth_inv_1pxp2_jet(So_q, xm, xr)))
                    vo = _eval_jet_interval(*jo, xr)
                    if vo.lower() > arb(0):
                        if vo.lower() < min_scalar:
                            min_scalar = vo.lower()
                    else:
                        if boxes_l > 2500:
                            raise RuntimeError(f"R_low odd fail at {bname} l={l}")
                        xmid_q = (xlo_q + xhi_q) / 2
                        stack.append((xmid_q, xhi_q))
                        stack.append((xlo_q, xmid_q))
                total_boxes += boxes_l

        return {
            "certified": True,
            "l_cut": l_cut,
            "total_boxes": total_boxes,
            "min_scalar_lb": min_scalar,
            "min_det_lb": min_det if mat_req else arb(0),
            "per_even_l": per_even_l,
        }
    finally:
        ctx.dps = old_dps


def certify_gg_t2(bname: str, spec: dict[str, Any], volt: dict[str, Any], l_cut: int, x0_q: Q) -> dict[str, Any]:
    old_dps = ctx.dps
    ctx.dps = 50
    try:
        mat_req = bool(spec["matrix_psd"])
        cg_q = [Q(s) for s in spec["cg"]]
        cf_q = [Q(s) for s in spec["cf"]]
        ch_q = [Q(s) for s in spec["ch"]]
        c0_q = [Q(s) for s in spec["c0"]]
        cb_q = [Q(s) for s in spec["cb"]]

        Pg_q = expand_om_poly_q(cg_q, KS_G, 3); Rg_q = _dense_r_q(cg_q, KS_G)
        Pf_q = expand_om_poly_q(cf_q, KS_F, 3); Rf_q = _dense_r_q(cf_q, KS_F)
        Ph_q = expand_om_poly_q(ch_q, KS_H, 3); Rh_q = _dense_r_q(ch_q, KS_H)
        P0_q = expand_om_poly_q(c0_q, KS_0, 3); R0_q = _dense_r_q(c0_q, KS_0)
        Pb_q = expand_om_poly_q(cb_q, KS_B, 3); Rb_q = _dense_r_q(cb_q, KS_B)

        cg = [CU.arb_from_q(q) for q in cg_q]
        cf = [CU.arb_from_q(q) for q in cf_q]
        ch = [CU.arb_from_q(q) for q in ch_q]
        c0 = [CU.arb_from_q(q) for q in c0_q]
        cb = [CU.arb_from_q(q) for q in cb_q]

        L_min = arb((l_cut + 1) * (l_cut + 2))
        nu_min = arb(l_cut + 1) + arb("0.5")
        B00, B22, B20, B2m2 = volt["B_t2"]["(0,0)"], volt["B_t2"]["(2,2)"], volt["B_t2"]["(2,0)"], volt["B_t2"]["(2,-2)"]

        p_pts = [Q(i, 40) for i in range(36)] + [Q(36, 40) + Q(i, 160) for i in range(17)]
        R_tab = []
        for i in range(len(p_pts) - 1):
            plo, phi = CU.arb_from_q(p_pts[i]), CU.arb_from_q(p_pts[i + 1])
            pb = arb((plo + phi) / 2, (phi - plo) / 2)
            dp = phi - plo
            om = arb(1) - pb
            R_tab.append((pb, dp, om, _r_poly_eval(cg, KS_G, pb), _r_poly_eval(cf, KS_F, pb),
                          _r_poly_eval(ch, KS_H, pb), _r_poly_eval(c0, KS_0, pb), _r_poly_eval(cb, KS_B, pb)))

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
        min_m11 = arb("1e99")
        min_m22 = arb("1e99")
        max_rho = arb(0)
        boxes = 0

        while stack:
            xlo_q, xhi_q = stack.pop()
            boxes += 1
            xm = CU.arb_from_q((xlo_q + xhi_q) / 2)
            xrad = CU.arb_from_q((xhi_q - xlo_q) / 2)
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
            g11, g1m = g_base + g_f, g_base - g_f

            ig_p2_p1 = _int_shifted_div_1py(Pg_q, 2, xm, xrad)
            i0_p2_p1 = _int_shifted_div_1py(P0_q, 2, xm, xrad)
            ib_p4_m2 = _int_shifted_div_1my_sq(Pb_q, Rb_q, 4, xm, xrad, lip_b_p4_m2)
            ib_p6_m2 = _int_shifted_div_1my_sq(Pb_q, Rb_q, 6, xm, xrad, lip_b_p6_m2)
            g22 = (
                xb * ig_p2_p1 + xb * i0_p2_p1 + arb(7) * (xb * xb) * i0_p4_p1
                + arb(2) * (xb * xb) * ib_p4_m2 - (arb(7) / arb(4)) * (xb ** 3) * ib_p6_m2
            )

            fh = arb(0)
            if mat_req:
                ih_p6_m1 = _int_shifted_div_1my(Ph_q, Rh_q, 6, xm, xrad, lip_h_p6_m1)
                ih_p6_p1 = _int_shifted_div_1py(Ph_q, 6, xm, xrad)
                fh = -(xb ** 3) * (ih_p6_m1 + ih_p6_p1) / arb(8)

            e11 = e1m = e22 = eh = arb(0)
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
                e22 += (abs(om * q2 * (rg - y * r0)) * bd22 + abs(om * q2 * rb * (arb(2) - y) / arb(4)) * bd2m2).upper() * dp
                if mat_req:
                    eh += (abs(om * q2 * rh * (arb(2) - y) / arb(4)) * bd20 * dp).upper()

            lb11 = (L_min * f11 + g11 - e11).lower()
            lb1m = (L_min * f1m + g1m - e1m).lower()
            lb22 = (L_min * f22 + g22 - e22).lower()
            ok_sc = bool(f11.lower() > arb(0) and f1m.lower() > arb(0) and f22.lower() > arb(0)
                         and lb11 > arb(0) and lb1m > arb(0) and lb22 > arb(0))
            ok_det = True
            lb_det = arb(1)
            rho_box = arb(0)
            if mat_req:
                f11_eff = (f11 + min(arb(0), (g11 - e11).lower()) / L_min).lower()
                f22_eff = (f22 + min(arb(0), (g22 - e22).lower()) / L_min).lower()
                fh_eff = (abs(fh).upper() + eh / L_min).upper()
                if f11_eff > arb(0) and f22_eff > arb(0):
                    det_c = (f11_eff * f22_eff - fh_eff * fh_eff).lower()
                    lb_det = (L_min * L_min * det_c).lower()
                    rho_box = (fh_eff / (f11_eff * f22_eff).sqrt()).upper()
                    ok_det = bool(det_c > arb(0) and lb_det > arb(0) and rho_box < arb("0.99"))
                else:
                    ok_det = False
            if ok_sc and ok_det:
                min_scalar = min(min_scalar, lb11, lb1m, lb22)
                min_m11 = min(min_m11, lb11)
                min_m22 = min(min_m22, lb22)
                if mat_req:
                    min_det = min(min_det, lb_det)
                    max_rho = max(max_rho, rho_box)
            else:
                if boxes > 1200:
                    raise RuntimeError(f"T2 fail at {bname} [{float(xlo_q):.5f},{float(xhi_q):.5f}]")
                xmid_q = (xlo_q + xhi_q) / 2
                stack.append((xmid_q, xhi_q))
                stack.append((xlo_q, xmid_q))

        return {
            "certified": True,
            "total_boxes": boxes,
            "min_scalar_lb": min_scalar,
            "min_det_lb": min_det if mat_req else arb(0),
            "min_m11_lb": min_m11,
            "min_m22_lb": min_m22,
            "max_rho_ub": max_rho,
        }
    finally:
        ctx.dps = old_dps


def certify_gg_t3(
    bname: str,
    spec: dict[str, Any],
    phis: dict[str, list[Q]],
    volt: dict[str, Any],
    l_cut: int,
    x0_q: Q,
) -> dict[str, Any]:
    """Rigorous Arb T3 certifier (Band 1 + Band 2) for gamma-gamma across all l > l_cut, x in (0, x0_q]."""
    old_dps = ctx.dps
    ctx.dps = 50
    try:
        phig, phif, phih, phi0, phib = phis["g"], phis["f"], phis["h"], phis["0"], phis["b"]
        mat_req = bool(spec["matrix_psd"])
        is_dual_bnd = bool(spec["exact_duality_boundary_l0_vm0"])
        nu_min = arb(l_cut + 1) + arb("0.5")
        x0 = CU.arb_from_q(x0_q)
        alpha0 = x0.sqrt().asin()
        th0 = arb(2) * alpha0
        c_sin_lo = (x0 / (alpha0 * alpha0)).lower()
        c_L_lo = (arb(1) - arb(1) / (arb(4) * nu_min * nu_min)).lower()
        u0 = (alpha0 * alpha0).upper()

        l1_g, _ = _arb_poly_L1_and_invrts(phig)
        l1_f, _ = _arb_poly_L1_and_invrts(phif)
        l1_h, _ = _arb_poly_L1_and_invrts(phih)
        l1_0, _ = _arb_poly_L1_and_invrts(phi0)
        l1_b, _ = _arb_poly_L1_and_invrts(phib)

        def series_bounds(term_fn, n_ex: int, tail_fn) -> tuple[arb, arb]:
            cs = [CU.arb_from_q(term_fn(j)) for j in range(n_ex)]
            tb = tail_fn(n_ex)
            lo, hi = arb("1e99"), arb("-1e99")
            for i in range(20):
                xlo = x0 * arb(i) / arb(20)
                xhi = x0 * arb(i + 1) / arb(20)
                v = _poly_eval_arb(cs, arb((xlo + xhi) / 2, (xhi - xlo) / 2)) + arb(0, tb)
                lo = min(lo, v.lower())
                hi = max(hi, v.upper())
            return lo, hi

        D11p_lo, _ = series_bounds(
            lambda j: mom_phi_q(phi0, 2 * j + 6) + (Q(-1, 4) if j % 2 == 0 else Q(1, 4)) * mom_phi_q(phib, 2 * j + 6) + (mom_phi_q(phif, 2 * j + 6) if j % 2 == 0 else Q(0)),
            16, lambda n: ((l1_0 + l1_b / arb(4) + l1_f) * (x0 ** n) / (arb(1) - x0)).upper(),
        )
        D11m_lo, _ = series_bounds(
            lambda j: mom_phi_q(phi0, 2 * j + 6) + (Q(-1, 4) if j % 2 == 0 else Q(1, 4)) * mom_phi_q(phib, 2 * j + 6) - (mom_phi_q(phif, 2 * j + 6) if j % 2 == 0 else Q(0)),
            16, lambda n: ((l1_0 + l1_b / arb(4) + l1_f) * (x0 ** n) / (arb(1) - x0)).upper(),
        )
        D22_lo, _ = series_bounds(
            lambda j: (Q(1) if j % 2 == 0 else Q(-1)) * mom_phi_q(phi0, 2 * j + 6) - Q(1, 4) * mom_phi_q(phib, 2 * j + 6),
            16, lambda n: ((l1_0 + l1_b / arb(4)) * (x0 ** n) / (arb(1) - x0)).upper(),
        )
        D12_lo, D12_hi = series_bounds(
            lambda j: (-Q(1, 4) * mom_phi_q(phih, 2 * j + 6)) if j % 2 == 0 else Q(0),
            16, lambda n: ((l1_h / arb(4)) * (x0 ** n) / (arb(1) - x0)).upper(),
        )
        D12_abs_ub = max(abs(D12_lo), abs(D12_hi)).upper()

        C11p_lo, _ = series_bounds(
            lambda j: -mom_phi_q(phig, 2 * j + 4) - Q(j + 2) * mom_phi_q(phi0, 2 * j + 4) - Q(j + 4, 2) * mom_phi_q(phif, 2 * j + 4),
            16, lambda n: ((l1_g + l1_0 + l1_f) * (x0 ** n) * (arb(n + 4) / (arb(1) - x0) + x0 / ((arb(1) - x0) ** 2))).upper(),
        )
        C11m_lo, _ = series_bounds(
            lambda j: -mom_phi_q(phig, 2 * j + 4) - Q(j + 2) * mom_phi_q(phi0, 2 * j + 4) + Q(j + 4, 2) * mom_phi_q(phif, 2 * j + 4),
            16, lambda n: ((l1_g + l1_0 + l1_f) * (x0 ** n) * (arb(n + 4) / (arb(1) - x0) + x0 / ((arb(1) - x0) ** 2))).upper(),
        )
        C22_lo, _ = series_bounds(
            lambda j: (Q(-1) if j % 2 == 0 else Q(1)) * mom_phi_q(phig, 2 * j + 4) + (Q(6) if j % 2 == 0 else Q(-6)) * mom_phi_q(phi0, 2 * j + 4) + Q(j + 8, 4) * mom_phi_q(phib, 2 * j + 4),
            16, lambda n: ((l1_g + arb(6) * l1_0 + l1_b) * (x0 ** n) * (arb(n + 8) / (arb(1) - x0) + x0 / ((arb(1) - x0) ** 2))).upper(),
        )

        # Exact Q[s][u]/(u^3) coordinate expansion
        def _qa(a: list[Q], b: list[Q]) -> list[Q]:
            n = max(len(a), len(b))
            o = [(a[i] if i < len(a) else Q(0)) + (b[i] if i < len(b) else Q(0)) for i in range(n)]
            while len(o) > 1 and o[-1] == 0:
                o.pop()
            return o

        def _qm(a: list[Q], b: list[Q]) -> list[Q]:
            o = [Q(0)] * (len(a) + len(b) - 1)
            for i, x in enumerate(a):
                if x:
                    for j, y in enumerate(b):
                        if y:
                            o[i + j] += x * y
            while len(o) > 1 and o[-1] == 0:
                o.pop()
            return o

        def _qs(a: list[Q], s: Q) -> list[Q]:
            return [c * s for c in a]

        def _sa(A, B): return [_qa(A[k], B[k]) for k in range(3)]
        def _ss(A, B): return [_qa(A[k], _qs(B[k], Q(-1))) for k in range(3)]
        def _sc(A, s): return [_qs(A[k], s) for k in range(3)]

        def _sm(A, B):
            o = [[Q(0)], [Q(0)], [Q(0)]]
            for i in range(3):
                for j in range(3 - i):
                    o[i + j] = _qa(o[i + j], _qm(A[i], B[j]))
            return o

        def _sinv(A):
            assert A[0] == [Q(1)]
            return [[Q(1)], _qs(A[1], Q(-1)), _qa(_qm(A[1], A[1]), _qs(A[2], Q(-1)))]

        def _sinvsqrt(A):
            assert A[0] == [Q(1)]
            return [[Q(1)], _qs(A[1], Q(-1, 2)), _qa(_qs(_qm(A[1], A[1]), Q(3, 8)), _qs(A[2], Q(-1, 2)))]

        def _seval(a_q, P_s):
            acc = [[Q(0)], [Q(0)], [Q(0)]]
            for c in reversed(a_q):
                acc = _sm(acc, P_s)
                if c:
                    acc[0] = _qa(acc[0], [c])
            return acc

        ser_one = [[Q(1)], [Q(0)], [Q(0)]]
        ser_s = [[Q(0), Q(1)], [Q(0)], [Q(0)]]
        ser_sinc_u = [[Q(1)], [Q(-1, 6)], [Q(1, 120)]]
        ser_sinc_us2 = [[Q(1)], [Q(0), Q(0), Q(-1, 6)], [Q(0), Q(0), Q(0), Q(0), Q(1, 120)]]
        ser_cos_us2 = [[Q(1)], [Q(0), Q(0), Q(-1, 2)], [Q(0), Q(0), Q(0), Q(0), Q(1, 24)]]
        ser_sinc_4us2 = [[Q(1)], [Q(0), Q(0), Q(-2, 3)], [Q(0), Q(0), Q(0), Q(0), Q(2, 15)]]
        inv_sinc_u = _sinv(ser_sinc_u)
        ser_p = _sm(ser_s, _sm(ser_sinc_us2, inv_sinc_u))
        sinc_sq = _sm(ser_sinc_us2, ser_sinc_us2)
        s2p = [Q(0), Q(0), Q(1)]
        ser_y = [[Q(0)], _qm(s2p, sinc_sq[0]), _qm(s2p, sinc_sq[1])]
        ser_jac = _sm(_sm(ser_cos_us2, inv_sinc_u), _sinvsqrt(ser_sinc_4us2))
        inv_1my = _sinv(_ss(ser_one, ser_y))
        inv_1my2 = _sm(inv_1my, inv_1my)
        ser_2my = _ss(_sc(ser_one, Q(2)), ser_y)

        sp_g, sp_f, sp_h, sp_0, sp_b = (
            _seval(phig, ser_p), _seval(phif, ser_p), _seval(phih, ser_p), _seval(phi0, ser_p), _seval(phib, ser_p),
        )
        U_11p = _sm(_sa(_sa(_sm(sp_g, inv_1my), _sm(_sm(sp_0, ser_y), inv_1my2)), _sc(_sm(_sm(sp_f, ser_2my), inv_1my2), Q(1, 2))), ser_jac)
        U_11m = _sm(_sa(_sa(_sm(sp_g, inv_1my), _sm(_sm(sp_0, ser_y), inv_1my2)), _sc(_sm(_sm(sp_f, ser_2my), inv_1my2), Q(-1, 2))), ser_jac)
        U_22_0 = _sm(_sm(_ss(sp_g, _sm(sp_0, ser_y)), inv_1my2), ser_jac)
        U_22_4 = _sm(_sc(_sm(_sm(sp_b, ser_2my), inv_1my2), Q(1, 4)), ser_jac)
        U_12 = _sm(_sc(_sm(_sm(sp_h, ser_2my), inv_1my2), Q(1, 4)), ser_jac) if mat_req else [[Q(0)], [Q(0)], [Q(0)]]
        W0_11p, W1_11p, W2_11p = U_11p
        W0_11m, W1_11m, W2_11m = U_11m
        W0_22_0, W1_22_0, W2_22_0 = U_22_0
        W0_22_4, W1_22_4, W2_22_4 = U_22_4
        W0_12, W1_12, W2_12 = U_12

        # Rigorous Jet1D bound on |R_3(s, u)| = |(1/6) d_u^3 W_s(s, u)|
        cg_qs = [Q(s) for s in spec["cg"]]
        cf_qs = [Q(s) for s in spec["cf"]]
        ch_qs = [Q(s) for s in spec["ch"]]
        c0_qs = [Q(s) for s in spec["c0"]]
        cb_qs = [Q(s) for s in spec["cb"]]
        _TJ = arb_poly([arb(0, "1e-26")] * 4)

        def _scj(ub, s2):
            up = arb_poly([ub, arb(1)]) * s2
            res = arb_poly([arb(0)]); term = arb_poly([arb(1)]); fac = 1
            for n in range(14):
                if n > 0:
                    fac *= (2 * n) * (2 * n + 1)
                    term = (term * up).truncate(4)
                res += term * (arb(1 if n % 2 == 0 else -1) / arb(fac))
            return res + _TJ

        def _csj(ub, s2):
            up = arb_poly([ub, arb(1)]) * s2
            res = arb_poly([arb(0)]); term = arb_poly([arb(1)]); fac = 1
            for n in range(14):
                if n > 0:
                    fac *= (2 * n - 1) * (2 * n)
                    term = (term * up).truncate(4)
                res += term * (arb(1 if n % 2 == 0 else -1) / arb(fac))
            return res + _TJ

        def _invj(P):
            a0 = P[0]; ia = arb(1) / a0
            d = (P - arb_poly([a0])) * ia
            d2 = (d * d).truncate(4); d3 = (d2 * d).truncate(4)
            return (arb_poly([arb(1)]) - d + d2 - d3) * ia

        def _isqj(P):
            a0 = P[0]; s0 = arb(1) / a0.sqrt()
            d = (P - arb_poly([a0])) * (arb(1) / a0)
            d2 = (d * d).truncate(4); d3 = (d2 * d).truncate(4)
            return (arb_poly([arb(1)]) - d * arb("0.5") + d2 * arb("0.375") - d3 * arb("0.3125")) * s0

        def _evfj(cs_q, ks, pj):
            if all(c == 0 for c in cs_q):
                return arb_poly([arb(0)])
            om = arb_poly([arb(1)]) - pj
            om3 = ((om * om).truncate(4) * om).truncate(4)
            R = arb_poly([arb(0)]); pp = arb_poly([arb(1)]); ck = 0
            for cq, k in zip(cs_q, ks):
                while ck < k:
                    pp = (pp * pj).truncate(4); ck += 1
                if cq:
                    R += pp * CU.arb_from_q(cq)
            return (om3 * R).truncate(4)

        r3_l1 = {k: arb(0) for k in ("11p", "11m", "22_0", "22_4", "12")}
        r3_ir = {k: arb(0) for k in ("11p", "11m", "22_0", "22_4", "12")}
        one_j, two_j = arb_poly([arb(1)]), arb_poly([arb(2)])
        for i in range(32):
            slo, shi = arb(i) / arb(32), arb(i + 1) / arb(32)
            sb = arb((slo + shi) / 2, (shi - slo) / 2)
            s2 = sb * sb
            ds_w, ir_w = shi - slo, arb(2) * (shi.sqrt() - slo.sqrt())
            mc = {k: arb(0) for k in r3_l1}
            for j in range(4):
                ulo, uhi = u0 * arb(j) / arb(4), u0 * arb(j + 1) / arb(4)
                ub = arb((ulo + uhi) / 2, (uhi - ulo) / 2)
                uv = arb_poly([ub, arb(1)])
                iscu = _invj(_scj(ub, arb(1)))
                scus = _scj(ub, s2)
                pj = ((scus * iscu).truncate(4)) * sb
                yj = ((uv * s2).truncate(4) * (scus * scus).truncate(4)).truncate(4)
                jacj = ((_csj(ub, s2) * iscu).truncate(4) * _isqj(_scj(ub, arb(4) * s2))).truncate(4)
                omyi = _invj(one_j - yj)
                omy2i = (omyi * omyi).truncate(4)
                tmyj = two_j - yj
                pgj = _evfj(cg_qs, KS_G, pj)
                pfj = _evfj(cf_qs, KS_F, pj)
                p0j = _evfj(c0_qs, KS_0, pj)
                pbj = _evfj(cb_qs, KS_B, pj)
                b11 = (pgj * omyi).truncate(4) + ((p0j * yj).truncate(4) * omy2i).truncate(4)
                ft = (((pfj * tmyj).truncate(4) * omy2i).truncate(4)) * arb("0.5")
                j11p = ((b11 + ft) * jacj).truncate(4)
                j11m = ((b11 - ft) * jacj).truncate(4)
                j220 = (((pgj - (p0j * yj).truncate(4)) * omy2i).truncate(4) * jacj).truncate(4)
                j224 = ((((pbj * tmyj).truncate(4) * omy2i).truncate(4) * jacj).truncate(4)) * arb("0.25")
                for key, jt in (("11p", j11p), ("11m", j11m), ("22_0", j220), ("22_4", j224)):
                    v3 = abs(jt[3]).upper() if jt.degree() >= 3 else arb(0)
                    if v3 > mc[key]:
                        mc[key] = v3
                if mat_req:
                    phj = _evfj(ch_qs, KS_H, pj)
                    j12 = ((((phj * tmyj).truncate(4) * omy2i).truncate(4) * jacj).truncate(4)) * arb("0.25")
                    v3 = abs(j12[3]).upper() if j12.degree() >= 3 else arb(0)
                    if v3 > mc["12"]:
                        mc["12"] = v3
            for key in r3_l1:
                r3_l1[key] += mc[key] * ds_w
                r3_ir[key] += mc[key] * ir_w

        r3_11p = (r3_l1["11p"].upper(), r3_ir["11p"].upper())
        r3_11m = (r3_l1["11m"].upper(), r3_ir["11m"].upper())
        r3_22_0 = (r3_l1["22_0"].upper(), r3_ir["22_0"].upper())
        r3_22_4 = (r3_l1["22_4"].upper(), r3_ir["22_4"].upper())
        r3_12 = (r3_l1["12"].upper(), r3_ir["12"].upper())

        A_k, M_k = volt["A_k"], volt["M_k"]
        jac_max = (th0 / th0.sin()).sqrt().upper()

        def vconsts(wn: str, k: int) -> tuple[arb, arb, arb]:
            wd = volt["wigner"][wn]
            q0, qm, q2 = abs(wd["q0"]), wd["q_max_th0"], wd["q2_th0"]
            Mk, Ak = M_k[k], A_k[k]
            E52 = (Mk * q2 * Ak / arb(3) * jac_max).upper()
            um = (Mk * qm * th0 / nu_min).upper()
            E32 = (Ak * jac_max * (Mk * qm) ** 2 / arb(2) * um.exp()).upper()
            return E52, E32, q0

        v00, v22, v20, v2m2 = vconsts("(0,0)", 0), vconsts("(2,2)", 0), vconsts("(2,0)", 2), vconsts("(2,-2)", 4)
        omx0 = arb(1) - x0
        l1_env_11p = ((l1_g / omx0 + l1_0 * x0 / (omx0 * omx0) + l1_f / (omx0 * omx0)) * jac_max).upper()
        l1_env_11m = l1_env_11p
        l1_env_22_0 = ((l1_g + x0 * l1_0) / (omx0 * omx0) * jac_max).upper()
        l1_env_22_4 = (l1_b / (arb(2) * omx0 * omx0) * jac_max).upper()
        l1_env_12 = (l1_h / (arb(2) * omx0 * omx0) * jac_max).upper() if mat_req else arb(0)

        def p1b(w0q, w1q, w2q, r3ir, k, q0a):
            tw0 = [Q(m + k + 1) * c for m, c in enumerate(w0q)]
            gtw = [tw0[m] * Q(k * k - (m - 1) * (m - 1)) for m in range(2, len(tw0))]
            _, gtw_ir = _arb_poly_L1_and_invrts(gtw)
            P1_A = (q0a / arb(2) * A_k[k] * gtw_ir).upper()
            l1w0, _ = _arb_poly_L1_and_invrts(w0q)
            l1w1, w1ir = _arb_poly_L1_and_invrts(w1q)
            l1w2, w2ir = _arb_poly_L1_and_invrts(w2q)
            P1_B = (q0a / arb(8) * A_k[k + 1] * (w1ir + u0 * w2ir + u0 * u0 * r3ir)).upper()
            P1_b1 = (q0a / arb(2) * (l1w0 + u0 * l1w1 + u0 * u0 * l1w2 + (u0 ** 3) * r3ir)).upper()
            return P1_b1, P1_A, P1_B

        p1_11p = p1b(W0_11p, W1_11p, W2_11p, r3_11p[1], 0, v00[2])
        p1_11m = p1b(W0_11m, W1_11m, W2_11m, r3_11m[1], 0, v00[2])
        p1_22_0 = p1b(W0_22_0, W1_22_0, W2_22_0, r3_22_0[1], 0, v22[2])
        p1_22_4 = p1b(W0_22_4, W1_22_4, W2_22_4, r3_22_4[1], 4, v2m2[2])
        p1_12 = p1b(W0_12, W1_12, W2_12, r3_12[1], 2, v20[2]) if mat_req else (arb(0), arb(0), arb(0))

        lom0_11p, lom1_11p, lom2_11p = _lommel_exact_decomp(W0_11p, 0), _lommel_exact_decomp(W1_11p, 0), _lommel_exact_decomp(W2_11p, 0)
        lom0_11m, lom1_11m, lom2_11m = _lommel_exact_decomp(W0_11m, 0), _lommel_exact_decomp(W1_11m, 0), _lommel_exact_decomp(W2_11m, 0)
        lom0_22_0, lom1_22_0, lom2_22_0 = _lommel_exact_decomp(W0_22_0, 0), _lommel_exact_decomp(W1_22_0, 0), _lommel_exact_decomp(W2_22_0, 0)
        lom0_22_4, lom1_22_4, lom2_22_4 = _lommel_exact_decomp(W0_22_4, 4), _lommel_exact_decomp(W1_22_4, 4), _lommel_exact_decomp(W2_22_4, 4)
        lom0_12 = _lommel_exact_decomp(W0_12, 2) if mat_req else ({}, {}, {}, {})
        lom1_12 = _lommel_exact_decomp(W1_12, 2) if mat_req else ({}, {}, {}, {})
        lom2_12 = _lommel_exact_decomp(W2_12, 2) if mat_req else ({}, {}, {}, {})

        A11p = CU.arb_from_q(lom0_11p[0].get(3, Q(0)))
        A11m = CU.arb_from_q(lom0_11m[0].get(3, Q(0)))
        A22 = CU.arb_from_q(lom0_22_0[0].get(3, Q(0)))
        A12_abs = abs(CU.arb_from_q(lom0_12[0].get(3, Q(0)))) if mat_req else arb(0)
        assert lom0_22_4[0].get(3, Q(0)) == 0

        scale_D = (c_L_lo * ((c_sin_lo / arb(4)) ** 3)).lower()
        D11p_eff = (scale_D * D11p_lo).lower()
        D11m_eff = (scale_D * D11m_lo).lower()
        D22_eff = (scale_D * D22_lo).lower()
        D12_eff_ub = ((arb(1) / arb(64)) * D12_abs_ub).upper()

        def young_ub(c_err: arb, r_q: Q, s_int: int, A_v: arb, D_v: arb) -> arb:
            if c_err <= arb(0):
                return arb(0)
            th_q, om_q = (Q(6) - r_q) / Q(9), (r_q + Q(3)) / Q(9)
            th_a, om_a = CU.arb_from_q(th_q), CU.arb_from_q(om_q)
            nu_e = CU.arb_from_q(Q(s_int) - Q(4) * om_q)
            assert nu_e > arb(0)
            return (c_err * (th_a ** th_a) * (om_a ** om_a) / ((A_v ** th_a) * (D_v ** om_a) * (nu_min ** nu_e))).upper()

        def ch_b2_eps(A_r, D_r, l0, l1, l2, r3ir, p1, vc, l1e, c2a, bt, egk, kb,
                      l0_4=None, l1_4=None, l2_4=None, r3ir4=arb(0), p14=(arb(0), arb(0), arb(0)), vc4=(arb(0), arb(0), arb(0)), l1e4=arb(0)):
            eps = (_lommel_tail_b3_ub(l0, bt, A_k) / A_r).upper()
            a1 = abs(CU.arb_from_q(l1[0].get(3, Q(0))))
            t1 = _lommel_tail_b3_ub(l1, bt, A_k)
            eps += young_ub(((a1 + t1) / arb(4)).upper(), Q(-1), 2, A_r, D_r)
            a2 = abs(CU.arb_from_q(l2[0].get(3, Q(0))))
            t2 = _lommel_tail_b3_ub(l2, bt, A_k)
            eps += young_ub(((a2 + t2) / arb(16)).upper(), Q(1), 4, A_r, D_r)
            eps += young_ub((A_k[kb] * r3ir / arb(64)).upper(), Q(11, 2), 6, A_r, D_r)
            eps += young_ub(p1[1], Q(-5, 2), 2, A_r, D_r) + young_ub(p1[2], Q(5, 2), 4, A_r, D_r)
            eps += young_ub((vc[0] * l1e).upper(), Q(5, 2), 4, A_r, D_r) + young_ub((vc[1] * l1e).upper(), Q(3, 2), 4, A_r, D_r)
            eps += young_ub((c2a / arb(16)).upper(), Q(4), 4, A_r, D_r)
            if egk > 0:
                gd = arb(5) / (arb(2) * nu_min * nu_min)
                a0a = abs(CU.arb_from_q(l0[0].get(3, Q(0))))
                t0 = _lommel_tail_b3_ub(l0, bt, A_k)
                eps += (gd * (a0a + t0) / A_r).upper()
                eps += young_ub((gd * (a1 + t1) / arb(4)).upper(), Q(-1), 2, A_r, D_r)
                eps += young_ub((gd * (a2 + t2) / arb(16)).upper(), Q(1), 4, A_r, D_r)
                eps += young_ub((gd * A_k[kb] * r3ir / arb(64)).upper(), Q(11, 2), 6, A_r, D_r)
            if l0_4 is not None:
                t04 = _lommel_tail_b3_ub(l0_4, bt, A_k)
                eps += (t04 / A_r).upper()
                a14 = abs(CU.arb_from_q(l1_4[0].get(3, Q(0)))); t14 = _lommel_tail_b3_ub(l1_4, bt, A_k)
                eps += young_ub(((a14 + t14) / arb(4)).upper(), Q(-1), 2, A_r, D_r)
                a24 = abs(CU.arb_from_q(l2_4[0].get(3, Q(0)))); t24 = _lommel_tail_b3_ub(l2_4, bt, A_k)
                eps += young_ub(((a24 + t24) / arb(16)).upper(), Q(1), 4, A_r, D_r)
                eps += young_ub((A_k[4] * r3ir4 / arb(64)).upper(), Q(11, 2), 6, A_r, D_r)
                eps += young_ub(p14[1], Q(-5, 2), 2, A_r, D_r) + young_ub(p14[2], Q(5, 2), 4, A_r, D_r)
                eps += young_ub((vc4[0] * l1e4).upper(), Q(5, 2), 4, A_r, D_r) + young_ub((vc4[1] * l1e4).upper(), Q(3, 2), 4, A_r, D_r)
                gd4 = arb(5) / (arb(2) * nu_min * nu_min)
                eps += (gd4 * t04 / A_r).upper()
                eps += young_ub((gd4 * (a14 + t14) / arb(4)).upper(), Q(-1), 2, A_r, D_r)
                eps += young_ub((gd4 * (a24 + t24) / arb(16)).upper(), Q(1), 4, A_r, D_r)
                eps += young_ub((gd4 * A_k[4] * r3ir4 / arb(64)).upper(), Q(11, 2), 6, A_r, D_r)
            return eps.upper()

        b_tail_chosen = None
        band2_eps_max = arb(1)
        band2_rho_ub = arb(0)
        band2_eps11p = band2_eps22 = arb(1)
        for bt_int in (75, 100, 130, 165, 210):
            bt = arb(bt_int)
            e11p = ch_b2_eps(A11p, D11p_eff, lom0_11p, lom1_11p, lom2_11p, r3_11p[1], p1_11p, v00, l1_env_11p, max(arb(0), -C11p_lo), bt, 0, 0)
            e11m = ch_b2_eps(A11m, D11m_eff, lom0_11m, lom1_11m, lom2_11m, r3_11m[1], p1_11m, v00, l1_env_11m, max(arb(0), -C11m_lo), bt, 0, 0)
            e22 = ch_b2_eps(A22, D22_eff, lom0_22_0, lom1_22_0, lom2_22_0, r3_22_0[1], p1_22_0, v22, l1_env_22_0, max(arb(0), -C22_lo), bt, 0, 0,
                            lom0_22_4, lom1_22_4, lom2_22_4, r3_22_4[1], p1_22_4, v2m2, l1_env_22_4)
            ok2 = (e11p < arb("0.9") and e11m < arb("0.9") and e22 < arb("0.9"))
            rho_b2 = arb(0)
            if ok2 and mat_req:
                A_gm = (A11p * A22).sqrt()
                D_gm = (D11p_eff * D22_eff).sqrt()
                eh = ch_b2_eps(A_gm, D_gm, lom0_12, lom1_12, lom2_12, r3_12[1], p1_12, v20, l1_env_12, arb(0), bt, 2, 2)
                cA = (A12_abs / A_gm + eh).upper()
                cD = (D12_eff_ub / D_gm + eh).upper()
                rho_num = max(cA, cD)
                rho_den = ((arb(1) - e11p) * (arb(1) - e22)).sqrt().lower()
                if rho_den > arb(0) and rho_num < rho_den:
                    rho_b2 = (rho_num / rho_den).upper()
                else:
                    ok2 = False
            if ok2:
                b_tail_chosen = bt_int
                band2_eps_max = max(e11p, e11m, e22)
                band2_eps11p, band2_eps22 = e11p, e22
                band2_rho_ub = rho_b2
                break
        assert b_tail_chosen is not None, f"Band 2 failed for {bname}"

        # Band 1: b in [0, b_tail_chosen]
        def b1_t_coeffs(blo, bhi, H0, H1, H2, D_lo, r3l1, r3ir, p1, vc, l1e, c2lo, kb, has_g,
                        H04=None, H14=None, H24=None):
            c1 = ((bhi * bhi / arb(4)) * abs(H1).upper()).upper()
            if blo >= arb(6):
                p1_ibp = (p1[1] / (blo ** arb("2.5"))).upper()
                p1_t1 = min((p1[0] * bhi).upper(), p1_ibp)
                p1_t2 = (p1[2] * (bhi ** arb("2.5"))).upper() if p1_t1 == p1_ibp else arb(0)
            else:
                p1_t1, p1_t2 = (p1[0] * bhi).upper(), arb(0)
            c1 = (c1 + p1_t1).upper()
            if has_g:
                c1 = (c1 + arb("2.5") * (abs(H0).upper() + u0 * abs(H1).upper() + u0 * u0 * abs(H2).upper() + (u0 ** 3) * r3l1)).upper()
            h2_t2 = ((bhi ** 4) / arb(16) * abs(H2).upper()).upper()
            r3_raw = (u0 * (bhi ** 4) / arb(16) * r3l1).upper()
            r3_t2 = min(r3_raw, (u0 * A_k[kb] * r3ir / arb(16) * (bhi ** arb("3.5"))).upper()) if blo >= arb(1) else r3_raw
            vt2 = ((vc[0] * (bhi ** arb("2.5")) + vc[1] * (bhi ** arb("1.5"))) * l1e).upper()
            err_t2 = (h2_t2 + r3_t2 + vt2 + (max(arb(0), -c2lo) / arb(16)) * (bhi ** 4) + p1_t2).upper()
            if H04 is not None:
                c1 = (c1 + (bhi * bhi / arb(4)) * abs(H14).upper()).upper()
                if blo >= arb(6):
                    p14_ibp = (p1_22_4[1] / (blo ** arb("2.5"))).upper()
                    p14_t1 = min((p1_22_4[0] * bhi).upper(), p14_ibp)
                    p14_t2 = (p1_22_4[2] * (bhi ** arb("2.5"))).upper() if p14_t1 == p14_ibp else arb(0)
                else:
                    p14_t1, p14_t2 = (p1_22_4[0] * bhi).upper(), arb(0)
                c1 = (c1 + p14_t1 + arb("2.5") * (abs(H04).upper() + u0 * abs(H14).upper() + u0 * u0 * abs(H24).upper() + (u0 ** 3) * r3_22_4[0])).upper()
                h24 = ((bhi ** 4) / arb(16) * abs(H24).upper()).upper()
                r34_raw = (u0 * (bhi ** 4) / arb(16) * r3_22_4[0]).upper()
                r34 = min(r34_raw, (u0 * A_k[4] * r3_22_4[1] / arb(16) * (bhi ** arb("3.5"))).upper()) if blo >= arb(1) else r34_raw
                v4 = ((v2m2[0] * (bhi ** arb("2.5")) + v2m2[1] * (bhi ** arb("1.5"))) * l1_env_22_4).upper()
                err_t2 = (err_t2 + h24 + r34 + v4 + p14_t2).upper()
            return c1, (D_lo * (blo ** 6) - err_t2).lower()

        b_start_q = Q(1, 2) if is_dual_bnd else Q(0)
        b1_min_sc = arb("1e99")
        b1_min_det = arb("1e99")
        b1_min_m11 = arb("1e99")
        b1_min_m22 = arb("1e99")
        b1_max_rho = arb(0)
        T0 = arb(1) / (nu_min * nu_min)

        if is_dual_bnd:
            mu1_g_q = mom_phi_q(phig, 2)
            assert mu1_g_q < 0
            b_sm = arb("0.5")
            lead_b2 = CU.arb_from_q(-mu1_g_q / Q(4))
            rem_j = arb(0); fac = 1
            for j in range(2, 12):
                fac *= j
                rem_j += (arb("0.0625") ** (j - 1)) / (arb(fac) ** 2) * abs(CU.arb_from_q(mom_phi_q(W0_11m, 2 * j))) / arb(4)
            l1w1m, _ = _arb_poly_L1_and_invrts(W1_11m)
            l1w2m, _ = _arb_poly_L1_and_invrts(W2_11m)
            u00m = (v00[2] * th0 / nu_min).upper()
            err_v = ((volt["wigner"]["(0,0)"]["q2_th0"] / arb(3) * jac_max * b_sm / (nu_min ** 4)
                      + (volt["wigner"]["(0,0)"]["q_max_th0"] ** 2) / arb(2) * u00m.exp() * jac_max / (nu_min ** 4)) * l1_env_11m).upper()
            vm_lb = (lead_b2 - rem_j - l1w1m / (arb(4) * nu_min * nu_min)
                     - b_sm * b_sm / (arb(16) * (nu_min ** 4)) * (l1w2m + u0 * r3_11m[0] + max(arb(0), -C11m_lo))
                     - v00[2] / (arb(4) * nu_min * nu_min) * l1_env_11m - err_v).lower()
            assert vm_lb > arb(0)
            b1_min_sc = min(b1_min_sc, vm_lb)
            bb0 = arb("0.25", "0.25")
            h0_11p, h1_11p, h2_11p = _hankel_poly_arb(W0_11p, 0, bb0), _hankel_poly_arb(W1_11p, 0, bb0), _hankel_poly_arb(W2_11p, 0, bb0)
            c1, c2 = b1_t_coeffs(arb(0), b_sm, h0_11p, h1_11p, h2_11p, D11p_eff, r3_11p[0], r3_11p[1], p1_11p, v00, l1_env_11p, C11p_lo, 0, False)
            lb11p0 = _quad_min_on_0_T(h0_11p.lower(), c1, c2, T0)
            h0_20, h1_20, h2_20 = _hankel_poly_arb(W0_22_0, 0, bb0), _hankel_poly_arb(W1_22_0, 0, bb0), _hankel_poly_arb(W2_22_0, 0, bb0)
            h0_24, h1_24, h2_24 = _hankel_poly_arb(W0_22_4, 4, bb0), _hankel_poly_arb(W1_22_4, 4, bb0), _hankel_poly_arb(W2_22_4, 4, bb0)
            c1p, c2p = b1_t_coeffs(arb(0), b_sm, h0_20, h1_20, h2_20, D22_eff, r3_22_0[0], r3_22_0[1], p1_22_0, v22, l1_env_22_0, C22_lo, 0, False, h0_24, h1_24, h2_24)
            lb22p0 = _quad_min_on_0_T((h0_20 - h0_24).lower(), c1p, c2p, T0)
            lbvo0 = _quad_min_on_0_T((h0_20 + h0_24).lower(), c1p, c2p, T0)
            assert lb11p0 > arb(0) and lb22p0 > arb(0) and lbvo0 > arb(0)
            b1_min_sc = min(b1_min_sc, lb11p0, lb22p0, lbvo0)
            b1_min_m11 = min(b1_min_m11, lb11p0)
            b1_min_m22 = min(b1_min_m22, lb22p0)
            if mat_req:
                h0_12, h1_12, h2_12 = _hankel_poly_arb(W0_12, 2, bb0), _hankel_poly_arb(W1_12, 2, bb0), _hankel_poly_arb(W2_12, 2, bb0)
                c1h, nc2h = b1_t_coeffs(arb(0), b_sm, h0_12, h1_12, h2_12, arb(0), r3_12[0], r3_12[1], p1_12, v20, l1_env_12, arb(0), 2, True)
                h12u = (abs(h0_12).upper() + c1h * T0 + (-nc2h + D12_eff_ub * (b_sm ** 6)) * T0 * T0).upper()
                det0 = (lb11p0 * lb22p0 - h12u * h12u).lower()
                assert det0 > arb(0)
                b1_min_det = min(b1_min_det, det0)
                b1_max_rho = max(b1_max_rho, (h12u / (lb11p0 * lb22p0).sqrt()).upper())

        stack: list[tuple[Q, Q]] = []
        # Split cleanly at b = 20 and b = 60 so no Band-1 box straddles 20 or 60!
        n_hi = max(40, int(b_tail_chosen - 60) * 2)
        sh = (Q(b_tail_chosen) - Q(60)) / Q(n_hi)
        for i in range(n_hi - 1, -1, -1):
            stack.append((Q(60) + i * sh, Q(60) + (i + 1) * sh))
        sm = (Q(60) - Q(20)) / Q(80)
        for i in range(79, -1, -1):
            stack.append((Q(20) + i * sm, Q(20) + (i + 1) * sm))
        sl = (Q(20) - b_start_q) / Q(40)
        for i in range(39, -1, -1):
            stack.append((b_start_q + i * sl, b_start_q + (i + 1) * sl))

        b1_boxes = 0
        b1_0_20_m11 = b1_min_m11
        b1_0_20_m22 = b1_min_m22
        b1_0_20_rho = b1_max_rho
        b1_20_tail_b3_m11 = arb("1e99")
        b1_20_tail_b3_m22 = arb("1e99")
        b1_20_tail_rho = arb(0)
        while stack:
            blq, bhq = stack.pop()
            b1_boxes += 1
            blo, bhi = CU.arb_from_q(blq), CU.arb_from_q(bhq)
            bb = arb((blo + bhi) / 2, (bhi - blo) / 2)
            Tmax = min(T0, (arb(4) * u0 / (blo * blo)).upper()) if blo > arb(0) else T0

            h0_11p = _eval_hankel_arb(W0_11p, lom0_11p, 0, bb, A_k)
            h1_11p = _eval_hankel_arb(W1_11p, lom1_11p, 0, bb, A_k)
            h2_11p = _eval_hankel_arb(W2_11p, lom2_11p, 0, bb, A_k)
            c1, c2 = b1_t_coeffs(blo, bhi, h0_11p, h1_11p, h2_11p, D11p_eff, r3_11p[0], r3_11p[1], p1_11p, v00, l1_env_11p, C11p_lo, 0, False)
            lb11p = _quad_min_on_0_T(h0_11p.lower(), c1, c2, Tmax)

            h0_11m = _eval_hankel_arb(W0_11m, lom0_11m, 0, bb, A_k)
            h1_11m = _eval_hankel_arb(W1_11m, lom1_11m, 0, bb, A_k)
            h2_11m = _eval_hankel_arb(W2_11m, lom2_11m, 0, bb, A_k)
            c1m, c2m = b1_t_coeffs(blo, bhi, h0_11m, h1_11m, h2_11m, D11m_eff, r3_11m[0], r3_11m[1], p1_11m, v00, l1_env_11m, C11m_lo, 0, False)
            lb11m = _quad_min_on_0_T(h0_11m.lower(), c1m, c2m, Tmax)

            h0_20 = _eval_hankel_arb(W0_22_0, lom0_22_0, 0, bb, A_k)
            h1_20 = _eval_hankel_arb(W1_22_0, lom1_22_0, 0, bb, A_k)
            h2_20 = _eval_hankel_arb(W2_22_0, lom2_22_0, 0, bb, A_k)
            h0_24 = _eval_hankel_arb(W0_22_4, lom0_22_4, 4, bb, A_k)
            h1_24 = _eval_hankel_arb(W1_22_4, lom1_22_4, 4, bb, A_k)
            h2_24 = _eval_hankel_arb(W2_22_4, lom2_22_4, 4, bb, A_k)
            c1p, c2p = b1_t_coeffs(blo, bhi, h0_20, h1_20, h2_20, D22_eff, r3_22_0[0], r3_22_0[1], p1_22_0, v22, l1_env_22_0, C22_lo, 0, False, h0_24, h1_24, h2_24)
            lb22p = _quad_min_on_0_T((h0_20 - h0_24).lower(), c1p, c2p, Tmax)
            lbvo = _quad_min_on_0_T((h0_20 + h0_24).lower(), c1p, c2p, Tmax)

            ok = (lb11p > arb(0) and lb11m > arb(0) and lb22p > arb(0) and lbvo > arb(0))
            det_lb = arb(1)
            rho_b = arb(0)
            if ok and mat_req:
                h0_12 = _eval_hankel_arb(W0_12, lom0_12, 2, bb, A_k)
                h1_12 = _eval_hankel_arb(W1_12, lom1_12, 2, bb, A_k)
                h2_12 = _eval_hankel_arb(W2_12, lom2_12, 2, bb, A_k)
                c1h, nc2h = b1_t_coeffs(blo, bhi, h0_12, h1_12, h2_12, arb(0), r3_12[0], r3_12[1], p1_12, v20, l1_env_12, arb(0), 2, True)
                c2h_hi = max(arb(0), (-nc2h + D12_eff_ub * (bhi ** 6)).upper())
                h12u = (abs(h0_12).upper() + c1h * Tmax + c2h_hi * Tmax * Tmax).upper()
                rho_direct = (h12u / (lb11p * lb22p).sqrt()).upper()
                rho_b = rho_direct
                A0_lo = (h0_11p.lower() - c1 * Tmax).lower()
                D0_lo = ((h0_20 - h0_24).lower() - c1p * Tmax).lower()
                if c2 > arb(0) and c2p > arb(0) and A0_lo > arb(0) and D0_lo > arb(0):
                    # Exact simultaneous-T Cauchy-Schwarz bound valid for all u = T^2 >= 0:
                    # sqrt((A0 + c2*u)*(D0 + c2p*u)) >= sqrt(A0*D0) + sqrt(c2*c2p)*u,
                    # so rho(T) <= max(B0/sqrt(A0*D0), c2h/sqrt(c2*c2p)); taking min with rho_direct is exact!
                    assert c1 >= arb(0) and c1p >= arb(0) and c1h >= arb(0)
                    B0_hi = (abs(h0_12).upper() + c1h * Tmax).upper()
                    rho_cs = max(
                        (B0_hi / (A0_lo * D0_lo).sqrt()).upper(),
                        (c2h_hi / (c2 * c2p).sqrt()).upper(),
                    )
                    if rho_cs < rho_b:
                        rho_b = rho_cs
                if rho_b < arb("0.975"):
                    det_lb = (lb11p * lb22p * (arb(1) - rho_b * rho_b)).lower()
                    ok = det_lb > arb(0)
                else:
                    ok = False
            if ok:
                b1_min_sc = min(b1_min_sc, lb11p, lb11m, lb22p, lbvo)
                b1_min_m11 = min(b1_min_m11, lb11p)
                b1_min_m22 = min(b1_min_m22, lb22p)
                if bhq <= Q(20):
                    b1_0_20_m11 = min(b1_0_20_m11, lb11p)
                    b1_0_20_m22 = min(b1_0_20_m22, lb22p)
                    if mat_req:
                        b1_0_20_rho = max(b1_0_20_rho, rho_b)
                else:
                    assert blq >= Q(20)
                    b1_20_tail_b3_m11 = min(b1_20_tail_b3_m11, (blo ** 3 * lb11p).lower())
                    b1_20_tail_b3_m22 = min(b1_20_tail_b3_m22, (blo ** 3 * lb22p).lower())
                    if mat_req:
                        b1_20_tail_rho = max(b1_20_tail_rho, rho_b)
                if mat_req:
                    b1_min_det = min(b1_min_det, det_lb)
                    b1_max_rho = max(b1_max_rho, rho_b)
            else:
                if b1_boxes > 8000:
                    raise RuntimeError(f"T3 Band 1 fail at {bname} [{float(blq):.5f},{float(bhq):.5f}]")
                bmq = (blq + bhq) / 2
                stack.append((bmq, bhq))
                stack.append((blq, bmq))

        return {
            "certified": True,
            "b_tail": b_tail_chosen,
            "b1_boxes": b1_boxes,
            "band2_eps_max_ub": band2_eps_max,
            "band2_eps11p_ub": band2_eps11p,
            "band2_eps22_ub": band2_eps22,
            "band2_rho_ub": band2_rho_ub,
            "min_scalar_lb": b1_min_sc,
            "min_det_lb": b1_min_det if mat_req else arb(0),
            "b1_min_m11_lb": b1_min_m11,
            "b1_min_m22_lb": b1_min_m22,
            "b1_max_rho_ub": b1_max_rho,
            "b1_0_20_m11_lb": b1_0_20_m11,
            "b1_0_20_m22_lb": b1_0_20_m22,
            "b1_0_20_rho_ub": b1_0_20_rho,
            "b1_20_tail_b3_m11_lb": b1_20_tail_b3_m11,
            "b1_20_tail_b3_m22_lb": b1_20_tail_b3_m22,
            "b1_20_tail_rho_ub": b1_20_tail_rho,
            "A11p": A11p,
            "A22": A22,
            "A12_abs": A12_abs,
            "large_b_floor_lb": min(A11p, A11m, A22),
            "large_b_det_coeff_lb": (A11p * A22 - A12_abs * A12_abs) if mat_req else arb(0),
        }
    finally:
        ctx.dps = old_dps


# ---------------------------------------------------------------------------
# Part B: All-spin continuum Arb certifier for universal phi_univ(p)
#         across ALL 8 Jacobi kernels (beta = 0, 2, 2/(1-y), 3, 5, 6(1-y), 6, 8(1-y))
# ---------------------------------------------------------------------------
def _jet_mul(a: list[arb], b: list[arb], order: int) -> list[arb]:
    out = [arb(0)] * order
    for i in range(order):
        ai = a[i]
        if ai == arb(0):
            continue
        for j in range(order - i):
            out[i + j] += ai * b[j]
    return out


def _jet_inv(a: list[arb], order: int) -> list[arb]:
    a0 = a[0]
    ia = arb(1) / a0
    out = [arb(0)] * order
    out[0] = ia
    for k in range(1, order):
        s = arb(0)
        for j in range(1, k + 1):
            s += a[j] * out[k - j]
        out[k] = -s * ia
    return out


def _jet_pow_int(a: list[arb], p: int, order: int) -> list[arb]:
    if p == 0:
        return [arb(1)] + [arb(0)] * (order - 1)
    if p < 0:
        return _jet_pow_int(_jet_inv(a, order), -p, order)
    res = [arb(1)] + [arb(0)] * (order - 1)
    base = list(a)
    e = p
    while e > 0:
        if e & 1:
            res = _jet_mul(res, base, order)
        base = _jet_mul(base, base, order)
        e >>= 1
    return res


def _jet_pow_half(a: list[arb], num_half: int, order: int) -> list[arb]:
    """Compute a(t)^{num_half / 2} as Taylor jet of length `order` (a[0] > 0)."""
    # First compute sqrt(a) via recursion: s0 = sqrt(a0), 2*s0*sk = ak - sum_{j=1}^{k-1} sj*s_{k-j}
    s = [arb(0)] * order
    s[0] = a[0].sqrt()
    two_s0 = arb(2) * s[0]
    for k in range(1, order):
        acc = a[k]
        for j in range(1, k):
            acc -= s[j] * s[k - j]
        s[k] = acc / two_s0
    return _jet_pow_int(s, num_half, order)


def _jet_deriv(a: list[arb]) -> list[arb]:
    return [arb(k) * a[k] for k in range(1, len(a))]


def _jet_eval_poly(coeffs_a: list[arb], z_jet: list[arb], order: int) -> list[arb]:
    acc = [arb(0)] * order
    for c in reversed(coeffs_a):
        acc = _jet_mul(acc, z_jet, order)
        acc[0] += c
    return acc


def _jet_sl_adjoint(H: list[arb], y_jet: list[arb], a: int, b: int) -> list[arb]:
    """Apply exact adjoint Sturm-Liouville operator L^*_{a,b} in variable y (drops jet length by 2):
      L^*[H](y) = -d/dy [ y^{a+1} (1-y)^{b+1} d/dy (H(y) / (y^a (1-y)^b)) ]
                = -y(1-y) H''(y) + [ (a-1)(1-y) - (b-1)y ] H'(y) + [ a(1-y)/y ... wait: expand cleanly! ]
    Using EXACT quotient-free algebraic formula (zero 1/(1-y) pole at y=1!!):
      Let w(y) = y^a (1-y)^b, g = H/w.
      (y w) * ((1-y) g') = y(1-y) [ H' - (a/y - b/(1-y)) H ] = y(1-y) H' - (a(1-y) - b y) H!
      WAIT A SECOND! CHECK THAT IDENTITY!!
        y^{a+1}(1-y)^{b+1} * d/dy (H / (y^a (1-y)^b))
        = y(1-y) H' - (a(1-y) - b y) H   (PURE POLYNOMIAL COEFFICIENTS! ZERO 1/y OR 1/(1-y) POLES!!)
      Therefore:
        L^*[H](y) = -d/dy [ y(1-y) H'(y) - (a - (a+b)y) H(y) ]!!
      HOLD EVERYTHING!! THAT FORMULA HAS **ZERO** DIVISION BY y OR (1-y), SO IT WORKS EVEN AT y = 1!!
    """
    n = len(H)
    assert n >= 3
    # First derivative H'(y) (length n-1)
    Hp = _jet_deriv(H)
    # y_jet truncated to n-1
    yj = y_jet[: n - 1]
    one_m_y = [arb(1) - yj[0]] + [-c for c in yj[1:]]
    y1my = _jet_mul(yj, one_m_y, n - 1)
    # a - (a+b)*y
    ab_lin = [arb(a) - arb(a + b) * yj[0]] + [-arb(a + b) * c for c in yj[1:]]
    # term = y(1-y) H' - (a - (a+b)y) H
    t1 = _jet_mul(y1my, Hp, n - 1)
    t2 = _jet_mul(ab_lin, H[: n - 1], n - 1)
    inner = [t1[k] - t2[k] for k in range(n - 1)]
    # -d/dy [inner] (length n-2)
    return [-c for c in _jet_deriv(inner)]


def _eval_corner_sl_k_bivariate(
    a_jac: int,
    b_jac: int,
    n_min: int,
    xlo_q: Q,
    xhi_q: Q,
    p_lo_q: Q,
    om_pow: int,
    R_p_arb: list[arb],
    extra_1my_pow: int,
    *,
    ibp_steps: int = 3,
    n_boxes: int = 16,
) -> arb:
    """Exact corner-safe SL^k bound on p in [p_lo_q, 1] using bivariate (u=1-p, v=1-y) jets
    and C-level Taylor-centered p-derivatives (zero 0/0 division even at x=1, p=1!)."""
    old_dps = ctx.dps
    ctx.dps = 45
    try:
        xlo, xhi = CU.arb_from_q(xlo_q), CU.arb_from_q(xhi_q)
        xb = arb((xlo + xhi) / 2, (xhi - xlo) / 2)
        lam_min = arb(n_min) * arb(n_min + a_jac + b_jac + 1)
        order = 2 * ibp_steps + 1

        def add_t(d: dict[tuple[int, int], list[arb]], key: tuple[int, int], jet: list[arb]) -> None:
            if key not in d:
                d[key] = list(jet)
            else:
                cur = d[key]
                for idx in range(len(jet)):
                    cur[idx] += jet[idx]

        def diff_y_d(d: dict[tuple[int, int], list[arb]], up_jet: list[arb]) -> dict[tuple[int, int], list[arb]]:
            out: dict[tuple[int, int], list[arb]] = {}
            for (r, sh), g in d.items():
                ng = len(g) - 1
                gp = _jet_deriv(g)
                add_t(out, (r, sh), gp)
                if r != 0:
                    add_t(out, (r - 1, sh), [arb(r) * c for c in _jet_mul(up_jet[:ng], g[:ng], ng)])
                if sh != 0:
                    add_t(out, (r, sh - 2), [(-arb(sh) / arb(2)) * c for c in g[:ng]])
            return out

        def sl_star_d(d: dict[tuple[int, int], list[arb]], yj: list[arb], up_jet: list[arb]) -> dict[tuple[int, int], list[arb]]:
            dp = diff_y_d(d, up_jet)
            inner: dict[tuple[int, int], list[arb]] = {}
            for (r, sh), g in dp.items():
                ng = len(g)
                add_t(inner, (r, sh + 2), _jet_mul(yj[:ng], g, ng))
            for (r, sh), g in d.items():
                ng = len(g) - 1
                ab_j = [arb(a_jac) - arb(a_jac + b_jac) * yj[0]] + [-arb(a_jac + b_jac) * c for c in yj[1:ng]]
                add_t(inner, (r, sh), [-c for c in _jet_mul(ab_j, g[:ng], ng)])
            di = diff_y_d(inner, up_jet)
            return {k: [-c for c in v] for k, v in di.items()}

        R_ap = arb_poly(R_p_arb)
        R_derivs = [R_ap]
        for _ in range(order - 1):
            R_derivs.append(R_derivs[-1].derivative())

        total = arb(0)
        for i in range(n_boxes):
            plo_q = p_lo_q + (Q(1) - p_lo_q) * Q(i, n_boxes)
            phi_q_b = p_lo_q + (Q(1) - p_lo_q) * Q(i + 1, n_boxes)
            plo_a, phi_a = CU.arb_from_q(plo_q), CU.arb_from_q(phi_q_b)
            pb = arb((plo_a + phi_a) / 2, (phi_a - plo_a) / 2)
            yb = xb * pb * pb
            yj = [yb, arb(1)] + [arb(0)] * (order - 2)
            p_jet = _jet_pow_half([pb * pb, arb(1) / xb] + [arb(0)] * (order - 2), 1, order)
            dp_jet = [arb(0)] + p_jet[1:]
            pm, pr = pb.mid(), pb.rad()
            fk = [d(arb_poly([pm, arb(1)]))(arb(0, pr)) / arb(math.factorial(k)) for k, d in enumerate(R_derivs)]
            Rj = [arb(0)] * order
            Rj[0] = fk[0]
            dp_pow = [arb(1)] + [arb(0)] * (order - 1)
            for k in range(1, order):
                dp_pow = _jet_mul(dp_pow, dp_jet, order)
                for jj in range(order):
                    Rj[jj] += fk[k] * dp_pow[jj]

            inv_2xp = _jet_pow_half([arb(4) * xb * yb, arb(4) * xb] + [arb(0)] * (order - 2), -1, order)
            up_jet = [-c for c in inv_2xp]
            G = _jet_mul(Rj, inv_2xp, order)
            cur = {(om_pow, 2 * extra_1my_pow): G}
            for _ in range(ibp_steps):
                cur = sl_star_d(cur, yj, up_jet)

            u_hi_val = (arb(1) - plo_a).upper()
            inv_1pp = (arb(1) / (arb(1) + plo_a)).upper()
            y_lo_val = (xlo * plo_a * plo_a).lower()
            inv_ya = (arb(1) / (y_lo_val ** (arb(a_jac) / 2))).upper() if a_jac > 0 else arb(1)
            box_mag = arb(0)
            for (r, sh), g in cur.items():
                c_abs = abs(g[0]).upper()
                if c_abs == arb(0):
                    continue
                rem_half = 2 * r + sh - b_jac
                assert rem_half >= 0, f"Singular corner term (r={r}, sh={sh}, b={b_jac})"
                if sh >= b_jac:
                    v_hi_val = (arb(1) - xlo * plo_a * plo_a).upper()
                    fac_uv = ((u_hi_val ** r) * (v_hi_val ** (arb(sh - b_jac) / 2))).upper()
                else:
                    need_half = b_jac - sh
                    fac_uv = ((inv_1pp ** (arb(need_half) / 2)) * (u_hi_val ** (arb(rem_half) / 2))).upper()
                box_mag += c_abs * fac_uv
            dy_ub = (arb(2) * xhi * phi_a * (phi_a - plo_a)).upper()
            total += box_mag * inv_ya * dy_ub
        return (total / (lam_min ** ibp_steps)).upper()
    finally:
        ctx.dps = old_dps


RLOW_B_EDGES: tuple[Q, ...] = (Q(0), Q(4), Q(8), Q(16), Q(32), Q(64), Q(128), Q(256), Q(450))


def _rlow_bins_for_J(J: int) -> list[tuple[int, Q, Q]]:
    """Exact rational partition of [0, 1] into dyadic B = (2J+1)*sqrt(x) bins."""
    denom = Q((2 * J + 1) ** 2)
    bins: list[tuple[int, Q, Q]] = []
    for k in range(len(RLOW_B_EDGES) - 1):
        xlo = min(Q(1), (RLOW_B_EDGES[k] * RLOW_B_EDGES[k]) / denom)
        xhi = min(Q(1), (RLOW_B_EDGES[k + 1] * RLOW_B_EDGES[k + 1]) / denom)
        if xhi > xlo:
            bins.append((k, xlo, xhi))
    return bins


def _make_i6_jet2(phi_q: list[Q], R_q: list[Q]):
    """Build exact 2nd-order IBP Taylor jet evaluator for I_6(x) = int_0^1 phi(p)/(1 - x p^2) dp
    where phi(p) = (1 - p)^6 * R(p), giving zero-cancellation Arb enclosures at arbitrary ctx.dps."""
    p_sy = sp.Symbol("p")
    phi_sy0 = sum(sp.Rational(c.numerator, c.denominator) * p_sy**k for k, c in enumerate(phi_q))
    g1_sy = sp.expand(sp.diff(p_sy * phi_sy0, p_sy))
    g2_sy = sp.expand(sp.diff(p_sy * g1_sy, p_sy))
    q5_sy, r5_sy = sp.div(sp.Poly(g1_sy, p_sy), sp.Poly((1 - p_sy) ** 5, p_sy))
    q4_sy, r4_sy = sp.div(sp.Poly(g2_sy, p_sy), sp.Poly((1 - p_sy) ** 4, p_sy))
    assert r5_sy == 0 and r4_sy == 0

    def _sp_to_qlist(expr_p) -> list[Q]:
        pp = sp.Poly(expr_p, p_sy)
        return [Q(int(pp.coeff_monomial(p_sy**k).p), int(pp.coeff_monomial(p_sy**k).q)) for k in range(pp.degree() + 1)]

    g1_q, R5_q = _sp_to_qlist(g1_sy), _sp_to_qlist(q5_sy.as_expr())
    g2_q, R4_q = _sp_to_qlist(g2_sy), _sp_to_qlist(q4_sy.as_expr())
    moms_q = [mom_phi_q(phi_q, 2 * k) for k in range(45)]
    c3_ub = arb(0)
    R_ap = arb_poly([CU.arb_from_q(c) for c in R_q])
    for _i in range(32):
        _plo, _phi = arb(_i) / arb(32), arb(_i + 1) / arb(32)
        _pm, _pr = (_plo + _phi) / arb(2), ((_phi - _plo) / arb(2)).upper()
        _pb = arb(_pm, _pr)
        _rv = abs(R_ap(arb_poly([_pm, arb(1)]))(arb(0, _pr))).upper()
        _wt = ((_pb ** 6) * ((arb(1) - _pb) ** 2) / ((arb(1) + _pb) ** 4)).upper()
        c3_ub += _wt * _rv * (_phi - _plo)
    c3_ub = c3_ub.upper()
    l1_u, _ = _arb_poly_L1_and_invrts(phi_q)

    def _i6_jet2(xm: arb, xr: arb) -> tuple[arb, arb, arb, arb]:
        if xm <= arb("0.15"):
            s0 = s1 = s2 = arb(0)
            xp = arb(1)
            for k in range(45):
                mk = CU.arb_from_q(moms_q[k])
                s0 += mk * xp
                if k >= 1:
                    s1 += arb(k) * mk * (xp / xm if xm > arb(0) else arb(1 if k == 1 else 0))
                if k >= 2:
                    s2 += arb(k * (k - 1) // 2) * mk * (xp / (xm * xm) if xm > arb(0) else arb(1 if k == 2 else 0))
                xp *= xm
            xm_u = max(xm.upper(), arb("0.15"))
            rem = ((xm_u ** 45) * arb(45 * 45) * l1_u / ((arb(1) - xm_u) ** 3)).upper()
            return s0 + arb(0, rem), s1 + arb(0, rem), s2 + arb(0, rem), (c3_ub * (xr ** 3)).upper()
        j0 = _int_shifted_div_1my(phi_q, R_q, 0, xm, arb(0), arb(0), om_pow=6)
        j1_raw = _int_shifted_div_1my(g1_q, R5_q, 0, xm, arb(0), arb(0), om_pow=5)
        j2_raw = _int_shifted_div_1my(g2_q, R4_q, 0, xm, arb(0), arb(0), om_pow=4)
        i1 = -j1_raw / (arb(2) * xm)
        i2 = (-i1 / xm + j2_raw / (arb(4) * xm * xm)) / arb(2)
        return j0, i1, i2, (c3_ub * (xr ** 3)).upper()

    return _i6_jet2


def _certify_phi_univ_allspin(
    rlow_tables: dict[str, Any],
    l_cut: int,
) -> dict[str, Any]:
    """Certify universal phi_univ(p) = (1 - p)^6 * (23 p + 30 p^2 + 395 p^3) across ALL 8 kernels,
    ALL spins n >= 0, and ALL continuous x in (0, 1] using zero-drift Mehler-Dirichlet complex contours
    + C^6 Hermite bump S_13 + 6-fold Legendre IBP + 3-fold Sturm-Liouville Jacobi IBP!
    """
    old_dps = ctx.dps
    ctx.dps = 50
    try:
        phi_q = expand_om_poly_q(PHI_UNIV_R_Q, PHI_UNIV_KS, 6)
        R_q = _dense_r_q(PHI_UNIV_R_Q, PHI_UNIV_KS)
        R_arb = [CU.arb_from_q(c) for c in R_q]
        assert mom_phi_q(phi_q, 0) == Q(1)
        assert phi_q[1] == Q(23)
        assert -phi_q[2] == Q(108)

        n_tail_min = l_cut - 3  # 197 -> covers ALL J >= 201 for every offset 0..4!
        one_m_y_fp = fmpq_poly([1, -1])

        channels = [
            ("hh_0", 0, 0, "J00", 0),
            ("hg_1_psi", 2, 0, "J02", 1),
            ("hg_1_B3", 2, -1, "J02", 1),
            ("hpsi_3", 3, 0, "J03", 0),
            ("hpsi_5", 5, 0, "J05", 0),
            ("hg_3_K", 6, 1, "J06", 3),
            ("hg_3_I", 6, 0, "J06", 3),
            ("hh_4_K", 8, 1, "J08", 4),
        ]
        _i6_jet2 = _make_i6_jet2(phi_q, R_q)

        # ---- 1. R_low (0 <= n <= l_cut, x in [0, 1], dyadic B-binned by physical spin J = n + j_off) ----
        rlow_out: dict[str, dict[str, Any]] = {}
        t_r0 = time.time()
        for cname, beta, e1my, tab_key, j_off in channels:
            tab = rlow_tables[tab_key]
            per_n_lb: dict[int, arb] = {}
            per_n_bin_lb: dict[int, dict[int, arb]] = {}
            min_all = arb("1e99")
            boxes_tot = 0
            for n in range(0, l_cut + 1):
                ctx.dps = max(48, int(0.75 * n) + 28)
                P_y = tab[n]
                if e1my == 1:
                    Px_a = _poly_q_to_arb_poly(_integrate_y_poly_against_phi(one_m_y_fp * P_y, phi_q))
                    r_rem = Q(0)
                elif e1my == 0:
                    Px_a = _poly_q_to_arb_poly(_integrate_y_poly_against_phi(P_y, phi_q))
                    r_rem = Q(0)
                else:
                    Qy, Ry = divmod(P_y, one_m_y_fp)
                    Px_a = _poly_q_to_arb_poly(_integrate_y_poly_against_phi(Qy, phi_q))
                    r_rem = CU.q_from_fmpq(Ry[0]) if len(Ry) else Q(0)
                r_rem_a = CU.arb_from_q(r_rem)

                j_bins = _rlow_bins_for_J(n + j_off)
                bin_lb: dict[int, arb] = {k: arb("1e99") for k, _, _ in j_bins}
                stack_u: list[tuple[int, Q, Q]] = []
                for k_b, bxlo, bxhi in reversed(j_bins):
                    n_sp = 2 if (n > 40 and (bxhi - bxlo) > Q(1, 4)) else 1
                    for ii in range(n_sp - 1, -1, -1):
                        stack_u.append((k_b, bxlo + (bxhi - bxlo) * Q(ii, n_sp), bxlo + (bxhi - bxlo) * Q(ii + 1, n_sp)))
                n_min_lb = arb("1e99")
                bn = 0
                while stack_u:
                    k_b, xlo_q, xhi_q = stack_u.pop()
                    bn += 1
                    xm = CU.arb_from_q((xlo_q + xhi_q) / 2)
                    xr = CU.arb_from_q((xhi_q - xlo_q) / 2)
                    if r_rem == 0:
                        c0, c1, e2 = _arb_poly_taylor_jet(Px_a, xm, xr)
                        val = _eval_jet_interval(c0, c1, e2, xr)
                    else:
                        shifted = Px_a(arb_poly([xm, arb(1)]))
                        p0 = shifted[0] if shifted.degree() >= 0 else arb(0)
                        p1 = shifted[1] if shifted.degree() >= 1 else arb(0)
                        p2 = shifted[2] if shifted.degree() >= 2 else arb(0)
                        if shifted.degree() >= 3:
                            high = [shifted[k] for k in range(3, shifted.degree() + 1)]
                            tb = arb(0, xr)
                            e3_p = (abs(arb_poly(high)(tb)).upper() * (xr * xr * xr)).upper()
                        else:
                            e3_p = arb(0)
                        i0, i1, i2, e3_i = _i6_jet2(xm, xr)
                        tb = arb(0, xr)
                        t2b = arb(xr * xr / arb(2), xr * xr / arb(2))
                        val = (
                            (p0 + r_rem_a * i0)
                            + (p1 + r_rem_a * i1) * tb
                            + (p2 + r_rem_a * i2) * t2b
                            + arb(0, (e3_p + abs(r_rem_a) * e3_i).upper())
                        )
                    if val.lower() > arb(0) and val.lower() > arb("0.5") * val.mid():
                        if val.lower() < n_min_lb:
                            n_min_lb = val.lower()
                        if val.lower() < bin_lb[k_b]:
                            bin_lb[k_b] = val.lower()
                    else:
                        if bn > 4500:
                            raise RuntimeError(f"phi_univ R_low fail {cname} n={n}")
                        xmid_q = (xlo_q + xhi_q) / 2
                        stack_u.append((k_b, xmid_q, xhi_q))
                        stack_u.append((k_b, xlo_q, xmid_q))
                per_n_lb[n] = n_min_lb
                per_n_bin_lb[n] = bin_lb
                if n_min_lb < min_all:
                    min_all = n_min_lb
                boxes_tot += bn
            rlow_out[cname] = {"min_lb": min_all, "per_n_lb": per_n_lb, "per_n_bin_lb": per_n_bin_lb, "boxes": boxes_tot}
        print(f"  phi_univ R_low (8 channels x {l_cut + 1} spins) certified in {time.time() - t_r0:.2f}s")

        # ---- 2. Tail T3 (x in (0, 1/2]) & T2a (x in [1/2, 3/4]) & T2b (x in [3/4, 1]) for n >= n_tail_min ----
        ctx.dps = 55
        t_t0 = time.time()
        p_s = sp.Symbol("p")
        q_s = sp.Symbol("q")
        t_s = sp.Symbol("t")
        phi_sym = sum(sp.Rational(c.numerator, c.denominator) * p_s**k for k, c in enumerate(phi_q))

        for b_chk in (2, 3, 5, 6, 8):
            ws = CU.convex_jacobi_weights_q(b_chk, n_tail_min)
            sv = 2 * n_tail_min + b_chk + 1
            eu2 = sum(ws[r] * Q((2 * (n_tail_min + r) + 1) ** 2) for r in range(b_chk + 1))
            assert eu2 == Q(sv * sv - b_chk * (b_chk - 2))
            assert sum(ws[r] / Q((2 * (n_tail_min + r) + 1) ** 3) for r in range(b_chk + 1)) >= Q(1, sv**3)

        R6_univ, rem6 = sp.div(sp.Poly(phi_sym, p_s), sp.Poly((1 - p_s) ** 6, p_s))
        assert rem6 == 0
        R6_arb = [CU.arb_from_q(Q(int(R6_univ.coeff_monomial(p_s**k).p), int(R6_univ.coeff_monomial(p_s**k).q))) for k in range(R6_univ.degree() + 1)]
        beta_int6 = arb(2048) / arb(3003)
        gamma_15_2 = arb(135135) * arb.pi().sqrt() / arb(128)

        def contour_bumpfree_floor(k_eff: int, u_cap_q: Q, H_q: Q, om_min_a: arb) -> arb:
            u_cap = CU.arb_from_q(u_cap_q)
            H_a = CU.arb_from_q(H_q)
            a_max = u_cap.sqrt().asin().upper()
            ch_H = (a_max * H_a).cosh().upper()
            cs_ub = (((a_max * a_max * H_a * ch_H / 2) ** 2 + ch_H * ch_H).sqrt()).upper()
            q_right_ub = ((ch_H * ch_H + (H_a * ch_H) ** 2).sqrt()).upper()
            den_lb = (arb(1) - u_cap * ch_H * ch_H).lower()
            assert den_lb > arb("0.2")
            R_ub = sum((abs(c) * (q_right_ub ** k) for k, c in enumerate(R6_arb)), arb(0)).upper()
            phi_top_ub = sum((abs(CU.arb_from_q(c)) * (q_right_ub ** k) for k, c in enumerate(phi_q)), arb(0)).upper()
            sq_top_lb = min(arb("0.5"), arb("0.9") * H_a).sqrt().lower()
            C_r = (arb(2) * (cs_ub ** arb("6.5")) * R_ub * beta_int6 / ((den_lb ** k_eff) * arb(2).sqrt())).upper()
            M_top = (arb(2) * (arb(1) + q_right_ub).sqrt() * phi_top_ub / ((den_lb ** k_eff) * sq_top_lb)).upper()
            th_r = (a_max / u_cap.sqrt()).upper()
            wH = om_min_a * H_a
            e_cut = (-wH).exp() * (arb(1) + wH + wH * wH / arb(2))
            left_lead = arb(108) * (arb(1) - e_cut)
            c4_eff = arb(3) / arb(8) * (arb(2380) + arb(108) * arb(k_eff) * u_cap)
            c8_eff = arb(35) / arb(128) * arb(2340)
            left_c4 = (arb(24) * c4_eff * (th_r ** 2) * (ch_H ** 4) / (om_min_a ** 2)).upper()
            left_c8 = (arb(40320) * c8_eff * (th_r ** 6) * (ch_H ** 8) / (om_min_a ** 6)).upper()
            r_err = ((arb(2) * th_r / arb.pi()) * C_r * gamma_15_2 / (om_min_a ** arb("4.5"))).upper()
            t_err = ((arb(2) * th_r / arb.pi()) * M_top * (om_min_a ** 3) * (-wH).exp()).upper()
            return (left_lead - left_c4 - left_c8 - r_err - t_err).lower()

        B_U_CUT = 36
        om_mid_min = ((arb(n_tail_min) + arb("0.5")) * arb(2) * (CU.arb_from_q(Q(1, 20)).sqrt()).asin()).lower()
        assert om_mid_min > arb(88)
        om_t2a_min = ((arb(n_tail_min) + arb("0.5")) * arb.pi() / arb(2)).lower()
        t3_contour_by_keff: dict[int, arb] = {}
        t2a_floor_by_keff: dict[int, arb] = {}
        for k_eff in (0, 2, 3, 5, 6, 7):
            # Two-band T3 contour: (a) x <= 1/20, omega >= 36; (b) x in [1/20, 1/2], omega >= om_mid_min > 88
            fl_t3_lo = contour_bumpfree_floor(k_eff, Q(1, 20), Q(3, 5), arb(B_U_CUT))
            fl_t3_hi = contour_bumpfree_floor(k_eff, Q(1, 2), Q(1, 2), om_mid_min)
            fl_t3 = min(fl_t3_lo, fl_t3_hi)
            fl_t2a = contour_bumpfree_floor(k_eff, Q(3, 4), Q(1, 5), om_t2a_min)
            assert fl_t3 > arb(80), f"T3 contour floor low for k_eff={k_eff}: {fl_t3}"
            assert fl_t2a > arb(105), f"T2a floor low for k_eff={k_eff}: {fl_t2a}"
            t3_contour_by_keff[k_eff] = fl_t3
            t2a_floor_by_keff[k_eff] = fl_t2a

        def l1_phi_pr(r_pow: int) -> arb:
            ap = arb_poly([CU.arb_from_q(c) for c in phi_q])
            tot = arb(0)
            for i in range(64):
                lo, hi = Q(i, 64), Q(i + 1, 64)
                pb = arb((CU.arb_from_q(lo) + CU.arb_from_q(hi)) / 2, (CU.arb_from_q(hi) - CU.arb_from_q(lo)) / 2)
                tot += abs(CU.arb_poly_eval_box(ap, lo, hi) * (pb ** r_pow)).upper() * CU.arb_from_q(hi - lo)
            return tot.upper()

        l1_p2 = l1_phi_pr(2)
        l1_p3 = l1_phi_pr(3)
        l1_p4 = l1_phi_pr(4)
        l1_p5 = l1_phi_pr(5)
        l1_p6 = l1_phi_pr(6)
        l1_sum_abs = sum((abs(c) for c in phi_q), Q(0))

        def eval_C0_C1_box(b_lo: Q, b_hi: Q, k_eff: int) -> tuple[arb, arb]:
            old_d = ctx.dps
            ctx.dps = 95
            try:
                bm = CU.arb_from_q((b_lo + b_hi) / 2)
                br = CU.arb_from_q((b_hi - b_lo) / 2)
                bhi_a = CU.arb_from_q(b_hi)
                b2_4 = (bm * bm) / arb(4)
                c_a1 = arb(k_eff) + arb(1) / arb(3)
                phi_loc = [CU.arb_from_q(c) for c in phi_q]
                term = arb(1)
                a0 = a0_d = a1 = arb(0)
                M_ser = 135
                for m in range(M_ser):
                    w0 = w1 = w2 = arb(0)
                    for k in range(1, len(phi_q)):
                        if phi_q[k] != 0:
                            ck = phi_loc[k]
                            w0 += ck / arb(2 * m + k + 1)
                            w1 += ck / arb(2 * m + k + 3)
                            w2 += ck / arb(2 * m + k + 5)
                    a0 += term * w0
                    a0_d += term * w1 / arb(m + 1)
                    a1 += term * (c_a1 * w1 - (bm * bm / arb(12)) * w2 / arb(m + 1))
                    term = -term * b2_4 / arb((m + 1) ** 2)
                c0_der = -(bm / arb(2)) * a0_d
                l1_s = CU.arb_from_q(l1_sum_abs)
                t0 = (abs(term).upper() * l1_s / arb(2 * M_ser + 2)).upper()
                t0d = (abs(term).upper() * (bm / arb(2)) * l1_s / arb((M_ser + 1) * (2 * M_ser + 4))).upper()
                rad0 = (t0 + br * (abs(c0_der).upper() + t0d) + arb("0.5") * br * br * l1_p2).upper()
                t1 = (abs(term).upper() * (c_a1 + bm * bm / arb(12)) * l1_s / arb(2 * M_ser + 4)).upper()
                lip1 = ((c_a1 + arb(1) / arb(6)) * l1_p3 + (bhi_a / arb(6)) * l1_p4).upper()
                return a0 + arb(0, rad0), a1 + arb(0, (t1 + br * lip1).upper())
            finally:
                ctx.dps = old_d

        omega_min = arb(n_tail_min) + arb("0.5")
        z_max_compact_q = Q(B_U_CUT * B_U_CUT, 4 * n_tail_min * n_tail_min)
        z_max_a = CU.arb_from_q(z_max_compact_q)
        th_max_c = arb(2) * z_max_a.sqrt().asin().upper()
        dq_max_c = abs(arb(1) / (arb(4) * th_max_c.sin() ** 2) - arb(1) / (arb(4) * th_max_c * th_max_c)).upper()
        ap_phi = arb_poly([CU.arb_from_q(c) for c in phi_q])
        ap_phi_dp = arb_poly([CU.arb_from_q(c) for c in phi_q[1:]])

        compact_by_keff: dict[int, dict[str, arb]] = {}
        for k_eff in (0, 2, 3, 5, 6, 7):
            l1_w = l1_w_isq = arb(0)
            for i in range(48):
                lo, hi = Q(i, 48), Q(i + 1, 48)
                pb = arb((CU.arb_from_q(lo) + CU.arb_from_q(hi)) / 2, (CU.arb_from_q(hi) - CU.arb_from_q(lo)) / 2)
                den = (arb(1) - z_max_a * pb * pb) ** k_eff
                l1_w += (abs(CU.arb_poly_eval_box(ap_phi, lo, hi)) / den).upper() * CU.arb_from_q(hi - lo)
                l1_w_isq += (abs(CU.arb_poly_eval_box(ap_phi_dp, lo, hi)) * CU.arb_from_q(hi).sqrt() / den).upper() * CU.arb_from_q(hi - lo)
            c_Rb = (arb(k_eff * (k_eff + 1)) / arb(2) / ((arb(1) - z_max_a) ** (k_eff + 2))).upper()
            c_Rg = (arb("0.35") / ((arb(1) - z_max_a) ** 3)).upper()
            c_A_ub = (c_Rb + c_Rg + (arb(k_eff) + c_Rb * z_max_a) * (arb(1) / arb(3) + c_Rg * z_max_a)).upper()
            c_g_rem = (arb(3) / arb(40) / ((arb(1) - z_max_a) ** arb("2.5"))).upper()
            c_g1_ub = (arb(1) / arb(6) + c_g_rem * z_max_a).upper()

            stack = [(Q(k), Q(k + 1)) for k in range(B_U_CUT - 1, -1, -1)]
            raw_0_20_lb = arb("1e99")
            b3_20_60_lb = arb("1e99")
            raw_all_lb = arb("1e99")
            boxes = 0
            while stack:
                blo, bhi = stack.pop()
                boxes += 1
                blo_a, bhi_a = CU.arb_from_q(blo), CU.arb_from_q(bhi)
                z_hi_b = (bhi_a * bhi_a / (arb(4) * omega_min * omega_min)).upper()
                c0b, c1b = eval_C0_C1_box(blo, bhi, k_eff)
                main_lb = (c0b.lower() + min(arb(0), z_hi_b * c1b.lower())).lower()
                err_A = (c_A_ub * (z_hi_b ** 2) * l1_p4).upper()
                err_gr = (arb("0.5") * bhi_a * c_g_rem * (z_hi_b ** 2) * l1_p5).upper()
                err_J2 = (arb("0.5") * ((bhi_a * c_g1_ub * z_hi_b) ** 2) * l1_p6).upper()
                err_cr = ((arb(k_eff) + arb(1) / arb(3) + c_A_ub * z_hi_b) * arb("0.5") * bhi_a * c_g1_ub * (z_hi_b ** 2) * l1_p5).upper()
                th_hb = arb(2) * z_hi_b.sqrt().asin().upper()
                vfac = ((dq_max_c * th_hb / omega_min).exp() - arb(1)).upper()
                venv = ((vfac * (arb(2) / arb.pi()).sqrt() / blo_a.sqrt() * l1_w_isq).upper()) if blo > 0 else (vfac * l1_w).upper()
                lb = (main_lb - (err_A + err_gr + err_J2 + err_cr + venv)).lower()
                if lb > arb(0) and lb > arb("0.5") * c0b.mid():
                    if lb < raw_all_lb:
                        raw_all_lb = lb
                    if bhi <= Q(20):
                        if lb < raw_0_20_lb:
                            raw_0_20_lb = lb
                    else:
                        assert blo >= Q(20)
                        b3v = ((blo_a ** 3) * lb).lower()
                        if b3v < b3_20_60_lb:
                            b3_20_60_lb = b3v
                else:
                    assert boxes < 4000 and (bhi - blo) > Q(1, 1 << 12), f"phi_univ compact fail k_eff={k_eff} [{blo},{bhi}]"
                    bmid = (blo + bhi) / 2
                    stack.append((bmid, bhi))
                    stack.append((blo, bmid))
            compact_by_keff[k_eff] = {
                "raw_0_20_lb": raw_0_20_lb,
                "b3_20_60_lb": b3_20_60_lb,
                "raw_all_lb": raw_all_lb,
                "boxes": arb(boxes),
            }

        S13_t = sp.expand((1 - t_s) ** 7 * sum(sp.binomial(6 + k, k) * t_s**k for k in range(7)))
        P_A, P_B, Z_T2B = Q(3, 8), Q(3, 4), Q(3, 4)
        S_poly_p = sp.expand(S13_t.subs(t_s, (p_s - sp.Rational(3, 8)) / sp.Rational(3, 8)))
        fac6 = (1 - sp.Rational(4, 3) * p_s) ** 6
        inv6 = sp.series(1 / fac6, p_s, 0, 11).removeO()
        Q10_p = sp.Poly(sp.expand(phi_sym * inv6), p_s)
        phi_pb_sym = sp.expand(fac6 * sum(Q10_p.coeff_monomial(p_s**k) * p_s**k for k in range(1, 11)))
        dA_lo = sp.expand(phi_sym - phi_pb_sym)
        dA_hi = sp.expand(S_poly_p * phi_sym - phi_pb_sym)

        phi_res_sym = sp.expand(phi_pb_sym.subs(p_s, sp.Rational(3, 4) * q_s))
        p_res = sp.Poly(phi_res_sym, q_s)
        deg_res = p_res.degree()
        phi_res_q = [Q(int(p_res.coeff_monomial(q_s**k).p), int(p_res.coeff_monomial(q_s**k).q)) for k in range(deg_res + 1)]
        R_pb, rem_pb = sp.div(p_res, sp.Poly((1 - q_s) ** 6, q_s))
        assert rem_pb == 0
        R_pb_arb = [CU.arb_from_q(Q(int(R_pb.coeff_monomial(q_s**k).p), int(R_pb.coeff_monomial(q_s**k).q))) for k in range(R_pb.degree() + 1)]

        H_t2b = CU.arb_from_q(Q(1, 4))
        u_cap_b = CU.arb_from_q(Q(9, 16))
        u_min_b = CU.arb_from_q(Q(27, 64))
        a_max_b = u_cap_b.sqrt().asin().upper()
        ch_Hb = (a_max_b * H_t2b).cosh().upper()
        cs_ub_b = (((a_max_b * a_max_b * H_t2b * ch_Hb / 2) ** 2 + ch_Hb * ch_Hb).sqrt()).upper()
        q_rb = ((ch_Hb * ch_Hb + (H_t2b * ch_Hb) ** 2).sqrt()).upper()
        den_lb_b = (arb(1) - u_cap_b * ch_Hb * ch_Hb).lower()
        R_ub_b = sum((abs(c) * (q_rb ** k) for k, c in enumerate(R_pb_arb)), arb(0)).upper()
        phi_tb_ub = sum((abs(CU.arb_from_q(c)) * (q_rb ** k) for k, c in enumerate(phi_res_q)), arb(0)).upper()
        sq_tb_lb = min(arb("0.5"), arb("0.9") * H_t2b).sqrt().lower()
        scale_qb = arb(16) / arb(9)
        om_eff_b = ((arb(n_tail_min) + arb("0.5")) * arb(2) * u_min_b.sqrt().asin()).lower()
        th_rb = (a_max_b / u_cap_b.sqrt()).upper()
        wHb = om_eff_b * H_t2b
        e_cut_b = (-wHb).exp() * (arb(1) + wHb + wHb * wHb / arb(2))

        def l1_leib6(expr_p, a_q: Q, b_q: Q, k_eff: int) -> arb:
            g_list = [sp.together(expr_p / p_s)]
            for _ in range(6):
                g_list.append(sp.together(sp.diff(g_list[-1], p_s) / p_s))
            tot = arb(0)
            for j in range(7):
                if k_eff == 0 and j > 0:
                    continue
                rf = 1
                for ti in range(j):
                    rf *= (k_eff + ti)
                cw = arb(math.comb(6, j) * (2**j) * rf)
                pg = sp.together(p_s * g_list[6 - j])
                ne, de = sp.fraction(pg)
                np_, dp_ = sp.Poly(sp.expand(ne), p_s), sp.Poly(sp.expand(de), p_s)
                md, ld = dp_.degree(), int(dp_.LC())
                ap = arb_poly([arb(int(np_.coeff_monomial(p_s**k))) / arb(ld) for k in range(np_.degree() + 1)])
                st = arb(0)
                for i in range(40):
                    lo = a_q + (b_q - a_q) * Q(i, 40)
                    hi = a_q + (b_q - a_q) * Q(i + 1, 40)
                    den_p = (CU.arb_from_q(lo) ** md) if md > 0 else arb(1)
                    val = (abs(CU.arb_poly_eval_box(ap, lo, hi)) / (den_p * ((arb(1) - CU.arb_from_q(hi) ** 2) ** (k_eff + j)))).upper()
                    st += val * CU.arb_from_q(hi - lo)
                tot += cw * st
            return tot.upper()

        partA_t2b_by_keff: dict[int, arb] = {}
        for k_eff in (0, 2, 3, 5, 6, 7):
            C_rb = (arb(2) * (cs_ub_b ** arb("6.5")) * R_ub_b * beta_int6 / ((den_lb_b ** k_eff) * arb(2).sqrt())).upper()
            M_tb = (arb(2) * (arb(1) + q_rb).sqrt() * phi_tb_ub / ((den_lb_b ** k_eff) * sq_tb_lb)).upper()
            left_lead = arb(108) * (arb(1) - e_cut_b)
            left_neg = (scale_qb * CU.arb_from_q(Q(108 * 9 * k_eff, 16)) * u_cap_b * arb(9) * (th_rb ** 2) * (ch_Hb ** 4) / (om_eff_b ** 2)).upper()
            for m in range(2, deg_res // 2 + 1):
                ce = ((-1) ** m) * phi_res_q[2 * m]
                if ce < 0:
                    dfac = 1
                    for jj in range(1, 2 * m, 2):
                        dfac *= jj
                    left_neg += (scale_qb * CU.arb_from_q(-ce) * arb(dfac * dfac) * (th_rb ** (2 * m - 2)) * (ch_Hb ** (2 * m)) / (om_eff_b ** (2 * m - 2))).upper()
            r_err = (scale_qb * (arb(2) * th_rb / arb.pi()) * C_rb * gamma_15_2 / (om_eff_b ** arb("4.5"))).upper()
            t_err = (scale_qb * (arb(2) * th_rb / arb.pi()) * M_tb * (om_eff_b ** 3) * (-wHb).exp()).upper()
            fl_phi = (left_lead - left_neg - r_err - t_err).lower()
            l1_dA = (l1_leib6(dA_lo, Q(0), P_A, k_eff) + l1_leib6(dA_hi, P_A, P_B, k_eff)).upper()
            ibp6 = (l1_dA * (arb(2 * n_tail_min + 1) ** 3) / (arb(64) * (CU.arb_from_q(Z_T2B) ** arb("4.5")) * (arb(2 * n_tail_min - 11) ** 6))).upper()
            partA_t2b_by_keff[k_eff] = (fl_phi - ibp6).lower()

        f_mid_sym = sp.expand((1 - S_poly_p) * phi_sym)
        f_mid_sp = sp.Poly(f_mid_sym, p_s)
        f_mid_ap = arb_poly([CU.arb_from_q(Q(int(f_mid_sp.coeff_monomial(p_s**k).p), int(f_mid_sp.coeff_monomial(p_s**k).q))) for k in range(f_mid_sp.degree() + 1)])
        f_mid_derivs = [f_mid_ap]
        for _ in range(6):
            f_mid_derivs.append(f_mid_derivs[-1].derivative())

        def eval_fmid_y_jet(pb: arb, xb: arb) -> list[arb]:
            p_jet = _jet_pow_half([pb * pb, arb(1) / xb] + [arb(0)] * 5, 1, 7)
            dp_jet = [arb(0)] + p_jet[1:]
            pm, pr = pb.mid(), pb.rad()
            fk = [d(arb_poly([pm, arb(1)]))(arb(0, pr)) / arb(math.factorial(k)) for k, d in enumerate(f_mid_derivs)]
            out = [arb(0)] * 7
            out[0] = fk[0]
            dp_pow = [arb(1)] + [arb(0)] * 6
            for k in range(1, 7):
                dp_pow = _jet_mul(dp_pow, dp_jet, 7)
                for jj in range(7):
                    out[jj] += fk[k] * dp_pow[jj]
            return out

        tail_out: dict[str, dict[str, arb]] = {}
        for cname, beta, e1my, _, _ in channels:
            k_eff = beta - e1my
            lam = arb(n_tail_min) * arb(n_tail_min + beta + 1)
            max_b3_mid = arb(0)
            max_b3_cor = arb(0)
            for ix in range(4):
                xlo_q = Q(3, 4) + Q(ix, 16)
                xhi_q = Q(3, 4) + Q(ix + 1, 16)
                xlo, xhi = CU.arb_from_q(xlo_q), CU.arb_from_q(xhi_q)
                xb = arb((xlo + xhi) / 2, (xhi - xlo) / 2)
                tot = arb(0)
                for ip in range(48):
                    plo_q = P_A + (P_B - P_A) * Q(ip, 48)
                    phi_q_b = P_A + (P_B - P_A) * Q(ip + 1, 48)
                    plo, phi = CU.arb_from_q(plo_q), CU.arb_from_q(phi_q_b)
                    pb = arb((plo + phi) / 2, (phi - plo) / 2)
                    yb = xb * pb * pb
                    yj = [yb, arb(1)] + [arb(0)] * 5
                    fj = eval_fmid_y_jet(pb, xb)
                    inv_2xp = _jet_pow_half([arb(4) * xb * yb, arb(4) * xb] + [arb(0)] * 5, -1, 7)
                    H = _jet_mul(fj, inv_2xp, 7)
                    if e1my != 0:
                        H = _jet_mul(H, _jet_pow_int([arb(1) - yb, arb(-1)] + [arb(0)] * 5, e1my, 7), 7)
                    cur = H
                    for _ in range(3):
                        cur = _jet_sl_adjoint(cur, yj, 0, beta)
                    omy_lo = (arb(1) - xhi * phi * phi).lower()
                    p_ub = (arb(1) / (omy_lo ** (arb(beta) / 2))).upper()
                    dy_ub = (arb(2) * xhi * phi * (phi - plo)).upper()
                    tot += (abs(cur[0]) * p_ub * dy_ub).upper()
                b3_mid = ((arb(2 * n_tail_min + beta + 1) ** 3) * (xhi ** arb("1.5")) * (tot / (lam ** 3))).upper()
                if b3_mid > max_b3_mid:
                    max_b3_mid = b3_mid
                cor_ub = _eval_corner_sl_k_bivariate(0, beta, n_tail_min, xlo_q, xhi_q, P_B, 6, R_arb, e1my, ibp_steps=3, n_boxes=16)
                b3_cor = ((arb(2 * n_tail_min + beta + 1) ** 3) * (xhi ** arb("1.5")) * cor_ub).upper()
                if b3_cor > max_b3_cor:
                    max_b3_cor = b3_cor

            t2b_fl = (partA_t2b_by_keff[k_eff] - max_b3_mid - max_b3_cor).lower()
            t2_fl = min(t2a_floor_by_keff[k_eff], t2b_fl)
            t3_fl = t3_contour_by_keff[k_eff]
            assert t2_fl > arb(20), f"T2 floor too low on {cname}: t2b={t2b_fl}, t2a={t2a_floor_by_keff[k_eff]}"
            ratio_lo = (arb(1) - arb(beta) / arb(2 * n_tail_min + beta + 1)) ** 3
            raw_0_20 = min(compact_by_keff[k_eff]["raw_0_20_lb"], (compact_by_keff[k_eff]["b3_20_60_lb"] / arb(21 ** 3)).lower())
            b3_20_60 = min((arb(20 ** 3) * compact_by_keff[k_eff]["raw_0_20_lb"]).lower(), (ratio_lo * min(compact_by_keff[k_eff]["b3_20_60_lb"], t3_fl)).lower())
            b3_ge_60 = min((ratio_lo * t3_fl).lower(), (ratio_lo * t2_fl).lower())
            tail_out[cname] = {
                "raw_0_20_lb": raw_0_20,
                "b3_20_60_lb": b3_20_60,
                "b3_t3_tail_lb": (ratio_lo * t3_fl).lower(),
                "b3_t2_lb": (ratio_lo * t2_fl).lower(),
                "b3_ge_60_lb": b3_ge_60,
                "t2b_mid_ub": max_b3_mid,
                "t2b_cor_ub": max_b3_cor,
            }
        print(f"  phi_univ T3+T2a+T2b (8 channels, ALL n>={n_tail_min}, ALL x in (0,1]) certified in {time.time() - t_t0:.2f}s")
        return {
            "phi_q": phi_q,
            "c0_raw_q": c0_raw_q(phi_q),
            "rlow": rlow_out,
            "tail": tail_out,
        }
    finally:
        ctx.dps = old_dps


# ---------------------------------------------------------------------------
# Part C: Exact All-Spin Arb Certifier for all 5 Off-Diagonals & 3 u-Cuts
# ---------------------------------------------------------------------------
def _eval_bivar_poly_box_arb(coeffs_px: dict[tuple[int, int], arb], plo: arb, phi: arb, xlo: arb, xhi: arb) -> arb:
    """Evaluate sum c_{i,j} p^i x^j on [plo, phi] x [xlo, xhi] via 2D midpoint-centered Taylor shift."""
    pm, pr = (plo + phi) / 2, ((phi - plo) / 2).upper()
    xm, xr = (xlo + xhi) / 2, ((xhi - xlo) / 2).upper()
    max_j = max((j for _, j in coeffs_px), default=0)
    by_j: dict[int, dict[int, arb]] = {}
    for (i, j), c in coeffs_px.items():
        by_j.setdefault(j, {})[i] = c
    x_coeffs = [arb(0)] * (max_j + 1)
    shift_p = arb_poly([pm, arb(1)])
    dp_b = arb(0, pr)
    for j, idict in by_j.items():
        mi = max(idict.keys())
        ap = arb_poly([idict.get(i, arb(0)) for i in range(mi + 1)])
        x_coeffs[j] = ap(shift_p)(dp_b)
    return arb_poly(x_coeffs)(arb_poly([xm, arb(1)]))(arb(0, xr))


def _certify_all_offdiagonals(
    rlow_tables: dict[str, Any],
    volt: dict[str, Any],
    l_cut: int,
    x0_q: Q,
) -> dict[str, Any]:
    """Certify exact Arb upper bounds for all 5 off-diagonals (H12_flip, M13_s, M24_s, M34_s, M45_s)
    and all 3 u-cuts (u13_hg, u24_hg, u45_hpsi) across R_low, universal SL2 (B>=20), and compact B in (0,20]."""
    t0 = time.time()
    old_dps = ctx.dps
    ctx.dps = 50
    try:
        psi5_q = expand_om_poly_q([PSI5_SCALE], (5,), 6)
        R_psi5_q = _dense_r_q([PSI5_SCALE], (5,))
        psi4_q = expand_om_poly_q([PSI4_SCALE], (4,), 6)
        R_psi4_q = _dense_r_q([PSI4_SCALE], (4,))
        assert mom_phi_q(psi5_q, 0) == Q(1) and mom_phi_q(psi5_q, 2) == Q(3, 13) and mom_phi_q(psi5_q, 4) == Q(9, 130)
        assert mom_phi_q(psi4_q, 0) == Q(1) and mom_phi_q(psi4_q, 2) == Q(5, 26) and mom_phi_q(psi4_q, 4) == Q(2, 39)

        jet_psi5 = _make_i6_jet2(psi5_q, R_psi5_q)
        jet_psi4 = _make_i6_jet2(psi4_q, R_psi4_q)

        y_fp = fmpq_poly([0, 1])
        one_m_y_fp = fmpq_poly([1, -1])
        two_m_y_fp = fmpq_poly([2, -1])
        n_tail_min = l_cut - 3

        # ---- 1. R_low (J <= l_cut, x in [0, 1], dyadic B-binned with exact 2nd-order jet cancellation) ----
        rlow: dict[str, dict[int, dict[int, arb]]] = {
            k: {} for k in ("H12_flip", "M13_s", "u13_hg", "M24_s", "u24_hg", "M34_s", "M45_s", "u45_hpsi")
        }

        def max_abs_poly_binned(
            poly_y: fmpq_poly,
            psi_q: list[Q],
            J_spin: int,
            extra_x_pow: int = 0,
            *,
            r_rem_q: Q = Q(0),
            jet_fn=None,
            scale_a: arb = arb(1),
        ) -> dict[int, arb]:
            px_q = _integrate_y_poly_against_phi(poly_y, psi_q)
            if extra_x_pow > 0:
                px_q = [Q(0)] * extra_x_pow + px_q
            Pa = _poly_q_to_arb_poly(px_q)
            r_a = CU.arb_from_q(r_rem_q)
            out_bins: dict[int, arb] = {}
            for k_b, xlo_q, xhi_q in _rlow_bins_for_J(J_spin):
                b_lo = (2 * J_spin + 1) * (float(xlo_q) ** 0.5)
                b_hi = (2 * J_spin + 1) * (float(xhi_q) ** 0.5)
                db_step = 0.9 if r_rem_q != 0 else 1.25
                n_sub = max(2, int((b_hi - b_lo) / db_step) + 1)
                mx = arb(0)
                for i in range(n_sub):
                    t0_q = xlo_q + (xhi_q - xlo_q) * Q(i, n_sub)
                    t1_q = xlo_q + (xhi_q - xlo_q) * Q(i + 1, n_sub)
                    xm = CU.arb_from_q((t0_q + t1_q) / 2)
                    xr = CU.arb_from_q((t1_q - t0_q) / 2)
                    if r_rem_q == 0:
                        c0, c1, e2 = _arb_poly_taylor_jet(Pa, xm, xr)
                        v = _eval_jet_interval(c0, c1, e2, xr)
                    else:
                        assert jet_fn is not None
                        shifted = Pa(arb_poly([xm, arb(1)]))
                        p0 = shifted[0] if shifted.degree() >= 0 else arb(0)
                        p1 = shifted[1] if shifted.degree() >= 1 else arb(0)
                        p2 = shifted[2] if shifted.degree() >= 2 else arb(0)
                        tb = arb(0, xr)
                        if shifted.degree() >= 3:
                            high = [shifted[kk] for kk in range(3, shifted.degree() + 1)]
                            e3_p = (abs(arb_poly(high)(tb)).upper() * (xr * xr * xr)).upper()
                        else:
                            e3_p = arb(0)
                        i0, i1, i2, e3_i = jet_fn(xm, xr)
                        if extra_x_pow == 1:
                            e3_i = (abs(i2).upper() * (xr * xr * xr) + (xm + xr).upper() * e3_i).upper()
                            i2 = i1 + xm * i2
                            i1 = i0 + xm * i1
                            i0 = xm * i0
                        t2b = arb(xr * xr / arb(2), xr * xr / arb(2))
                        v = (
                            (p0 + r_a * i0)
                            + (p1 + r_a * i1) * tb
                            + (p2 + r_a * i2) * t2b
                            + arb(0, (e3_p + abs(r_a) * e3_i).upper())
                        )
                    a_v = abs(v * scale_a).upper()
                    if a_v > mx:
                        mx = a_v
                out_bins[k_b] = mx
            return out_bins

        for J in range(0, l_cut + 1):
            ctx.dps = max(48, int(0.75 * J) + 30)
            if J % 2 == 0:
                rlow["M13_s"][J] = max_abs_poly_binned(rlow_tables["J00"][J], psi5_q, J, scale_a=arb("0.5"))
            if J >= 1:
                Qy, Ry = divmod(rlow_tables["J02"][J - 1], one_m_y_fp)
                r_q = CU.q_from_fmpq(Ry[0]) if len(Ry) else Q(0)
                rlow["u24_hg"][J] = max_abs_poly_binned(Qy, psi5_q, J, extra_x_pow=1, r_rem_q=r_q, jet_fn=jet_psi5)
            if J >= 3:
                rlow["u13_hg"][J] = max_abs_poly_binned(rlow_tables["J06"][J - 3], psi5_q, J)
                pref_12 = arb((J + 2) * (J + 3)).sqrt() / arb((J - 2) * (J - 1)).sqrt()
                rlow["H12_flip"][J] = max_abs_poly_binned(two_m_y_fp * y_fp * rlow_tables["J24"][J - 3], psi5_q, J, scale_a=arb("0.5") * pref_12)
            if J >= 4 and J % 2 == 0:
                pref_24 = arb((J + 3) * (J + 4)).sqrt() / arb((J - 3) * (J - 2)).sqrt()
                rlow["M24_s"][J] = max_abs_poly_binned(y_fp * one_m_y_fp * rlow_tables["J26"][J - 4], psi5_q, J, extra_x_pow=1, scale_a=arb("0.5") * pref_24)
                pref_34 = arb((J + 1) * (J + 2) * (J + 3) * (J + 4)).sqrt() / arb(J * (J - 1) * (J - 2) * (J - 3)).sqrt()
                rlow["M34_s"][J] = max_abs_poly_binned(two_m_y_fp * y_fp * y_fp * rlow_tables["J44"][J - 4], psi5_q, J, scale_a=arb("0.25") * pref_34)
                pref_45 = arb((J + 2) * (J + 3) * (J + 4)).sqrt() / arb((J - 3) * (J - 2) * (J - 1)).sqrt()
                rlow["M45_s"][J] = max_abs_poly_binned(y_fp * y_fp * rlow_tables["J35"][J - 4], psi4_q, J, scale_a=arb("0.5") * pref_45)
            Qy45, Ry45 = divmod(y_fp * y_fp * rlow_tables["J30"][J], one_m_y_fp)
            r45_q = CU.q_from_fmpq(Ry45[0]) if len(Ry45) else Q(0)
            rlow["u45_hpsi"][J] = max_abs_poly_binned(Qy45, psi4_q, J, r_rem_q=r45_q, jet_fn=jet_psi4)
        print(f"  Off-diagonals & u-cuts R_low (J<={l_cut}) certified in {time.time() - t0:.2f}s")

        # ---- 2. Universal SL2 B >= 20 bound: |I(J, x)| <= C_SL2 / B^4 for ALL J >= 201, ALL x in (0, 1] ----
        t_sl = time.time()
        ctx.dps = 50
        p_s, x_s, u_s, v_s = sp.symbols("p x u v", positive=True)
        y_s = x_s * p_s**2

        def sl_star_sym(H, a: int, b: int):
            dH = sp.diff(H, p_s) / (2 * x_s * p_s)
            inn = y_s * (1 - y_s) * dH - (a - (a + b) * y_s) * H
            return sp.together(-sp.diff(inn, p_s) / (2 * x_s * p_s))

        psi5_sym = 5544 * p_s**5 * (1 - p_s) ** 6
        psi4_sym = 2310 * p_s**4 * (1 - p_s) ** 6
        off_sym_specs = [
            ("H12_flip", 2, 4, sp.Rational(1, 2) * psi5_sym * y_s * (2 - y_s)),
            ("M13_s", 0, 0, sp.Rational(1, 2) * psi5_sym),
            ("u13_hg", 0, 6, psi5_sym),
            ("M24_s", 2, 6, sp.Rational(1, 2) * psi5_sym * x_s * y_s * (1 - y_s)),
            ("u24_hg", 0, 2, psi5_sym * x_s / (1 - y_s)),
            ("M34_s", 4, 4, sp.Rational(1, 4) * psi5_sym * y_s**2 * (2 - y_s)),
            ("M45_s", 3, 5, sp.Rational(1, 2) * psi4_sym * y_s**2),
            ("u45_hpsi", 3, 0, psi4_sym * y_s**2 / (1 - y_s)),
        ]

        c_sl2_ub: dict[str, arb] = {}
        c_sl2_t3_ub: dict[str, arb] = {}
        for name, a, b, W_p in off_sym_specs:
            H0 = sp.together(W_p / (2 * x_s * p_s))
            H2 = sl_star_sym(sl_star_sym(H0, a, b), a, b)
            if a % 2 == 1:
                rat_expr = sp.together(sp.simplify(x_s**2 * H2 * 2 * x_s * p_s / (x_s**sp.Rational(a + 1, 2) * p_s**a)))
            else:
                rat_expr = sp.together(sp.simplify(x_s**2 * H2 * 2 * x_s * p_s / (x_s**(a // 2) * p_s**a)))
            num_e, den_e = sp.fraction(rat_expr)
            num_poly = sp.Poly(sp.expand(num_e), p_s, x_s)
            m_v = 0
            d_cur = sp.expand(den_e)
            while True:
                q_d, r_d = sp.div(sp.Poly(d_cur, x_s), sp.Poly(1 - x_s * p_s**2, x_s))
                if r_d == 0:
                    m_v += 1
                    d_cur = sp.expand(q_d.as_expr())
                else:
                    break
            assert d_cur.is_Integer and int(d_cur) != 0, f"Unexpected denominator in {name}: {d_cur}"
            den_const = abs(int(d_cur))
            kv_half = 2 * m_v + b

            c_px: dict[tuple[int, int], arb] = {
                (ip, ix): arb(int(coeff)) / arb(den_const)
                for (ip, ix), coeff in num_poly.terms()
            }
            deg_x = sp.Poly(sp.expand(num_e), x_s).degree()
            num_uv_expr = sp.expand(sp.cancel(num_e.subs({x_s: (1 - v_s) / (1 - u_s) ** 2, p_s: 1 - u_s}) * (1 - u_s) ** (2 * deg_x)))
            # Exact algebraic singularity cancellation: w = u/v = (1-p)/(1-x p^2) in [0, 1/(1+p)],
            # substitute u = w * v and divide out v^ceil(kv_half/2) -> 100% regular polynomial Q_wv(w, v)!
            w_s = sp.Symbol("w", positive=True)
            kv_ceil = (kv_half + 1) // 2
            q_wv_expr = sp.expand(sp.cancel(num_uv_expr.subs(u_s, w_s * v_s) / (v_s ** kv_ceil)))
            p_wv = sp.Poly(q_wv_expr, w_s, v_s)
            c_wv: dict[tuple[int, int], arb] = {
                (iw, iv): arb(int(coeff)) / arb(den_const)
                for (iw, iv), coeff in p_wv.terms()
            }
            extra_sqrt_v = (kv_half % 2 == 1)

            int_all_max = arb(0)
            int_t3_max = arb(0)
            # Split x grid at x0 = 1/10 so T3 (x <= 1/10, v >= 0.9) gets its exact tight bound
            # while T2 (x in [1/10, 1], B >= 127.4) uses the global bound!
            x_edges = [arb(i) / arb(40) for i in range(4)] + [arb(1) / arb(10) + arb(9 * i) / arb(200) for i in range(21)]
            N_P = 48
            for jx in range(len(x_edges) - 1):
                xlo, xhi = x_edges[jx], x_edges[jx + 1]
                s_p = arb(0)
                for jp in range(N_P):
                    plo, phi = arb(jp) / arb(N_P), arb(jp + 1) / arb(N_P)
                    v_lo = max(arb(0), (arb(1) - xhi * phi * phi).lower())
                    v_hi = (arb(1) - xlo * plo * plo).upper()
                    best = arb("1e300")
                    if kv_half == 0 or v_lo > arb("0.05"):
                        val = abs(_eval_bivar_poly_box_arb(c_px, plo, phi, xlo, xhi)).upper()
                        best = (val / (v_lo ** (arb(kv_half) / 2)) if kv_half > 0 else val).upper()
                    if kv_half > 0 and plo >= arb("0.60"):
                        w_lo = ((arb(1) - phi) / (arb(1) - xlo * phi * phi)).lower()
                        w_hi_cap = (arb(1) / (arb(1) + plo)).upper()
                        den_wh = (arb(1) - xhi * plo * plo).lower()
                        w_hi = min(w_hi_cap, ((arb(1) - plo) / den_wh).upper()) if den_wh > arb(0) else w_hi_cap
                        val_wv = abs(_eval_bivar_poly_box_arb(c_wv, w_lo, w_hi, v_lo, v_hi)).upper()
                        if extra_sqrt_v:
                            val_wv = (val_wv * v_hi.sqrt()).upper()
                        inv_p2d = (arb(1) / (plo ** (2 * deg_x))).upper()
                        cand_wv = (val_wv * inv_p2d).upper()
                        if cand_wv < best:
                            best = cand_wv
                    assert best < arb("1e299"), f"SL2 box unbounded in {name}"
                    s_p += best * (phi - plo)
                if s_p > int_all_max:
                    int_all_max = s_p
                if jx < 4 and s_p > int_t3_max:
                    int_t3_max = s_p

            lam_ratio = ((arb(2 * n_tail_min + a + b + 1) ** 4) / ((arb(n_tail_min) * arb(n_tail_min + a + b + 1)) ** 2)).upper()
            c_sl2_ub[name] = (int_all_max * lam_ratio).upper()
            c_sl2_t3_ub[name] = (int_t3_max * lam_ratio).upper()
        print(f"  Universal SL2 B>=20 bounds (ALL 8 off-diags/u-cuts, ALL x in (0,1]) certified in {time.time() - t_sl:.2f}s")

        # ---- 3. Compact B in (0, 20] (J >= 201 => x <= (20/403)^2 < 0.00247): exact Hankel + Volterra ----
        t_cb = time.time()
        x_20_ub = (arb(400) / arb(403 * 403)).upper()
        th_20_ub = arb(2) * x_20_ub.sqrt().asin().upper()
        nu_min_201 = arb(201) + arb("0.5")
        jac_20_ub = (th_20_ub / th_20_ub.sin()).sqrt().upper()
        omx20 = (arb(1) - x_20_ub).lower()
        M_k = volt["M_k"]

        def compact_0_20_ub(psi_q: list[Q], k_bes: int, wname: str, extra_fac_ub: arb, pref_q: Q) -> arb:
            h_max = arb(0)
            for i in range(40):
                blo, bhi = arb(i) / arb(2), arb(i + 1) / arb(2)
                bb = arb((blo + bhi) / 2, (bhi - blo) / 2)
                hv = abs(_hankel_poly_arb(psi_q, k_bes, bb)).upper()
                if hv > h_max:
                    h_max = hv
            dt_err = (arb(20) * x_20_ub / (arb(6) * (omx20 ** arb("1.5")))).upper()
            wd = volt["wigner"][wname]
            v_err = ((M_k[k_bes] * wd["q_max_th0"] * th_20_ub / nu_min_201).exp() - arb(1)).upper()
            geom_err = max(arb(0), (extra_fac_ub * jac_20_ub - arb(1)).upper())
            return (CU.arb_from_q(pref_q) * (h_max + geom_err + extra_fac_ub * jac_20_ub * (dt_err + v_err))).upper()

        compact_0_20: dict[str, arb] = {
            "H12_flip": compact_0_20_ub(psi5_q, 2, "(3,1)", (arb(1) / (omx20 ** 2)).upper(), Q(1)),
            "M13_s": compact_0_20_ub(psi5_q, 0, "(0,0)", arb(1), Q(1, 2)),
            "u13_hg": compact_0_20_ub(psi5_q, 0, "(3,3)", (arb(1) / (omx20 ** 3)).upper(), Q(1)),
            "M24_s": (arb("0.5") * x_20_ub / (omx20 ** 2)).upper(),
            "u24_hg": (x_20_ub / (omx20 ** 2)).upper(),
            "M34_s": compact_0_20_ub(psi5_q, 4, "(4,0)", (arb(1) / (omx20 ** 2)).upper(), Q(1, 2)),
            "M45_s": (arb("0.5") * x_20_ub.sqrt() / (omx20 ** arb("2.5"))).upper(),
            "u45_hpsi": (x_20_ub.sqrt() / omx20).upper(),
        }
        print(f"  Compact B in (0,20] off-diag bounds certified in {time.time() - t_cb:.2f}s")
        return {
            "psi5_q": psi5_q,
            "psi4_q": psi4_q,
            "rlow": rlow,
            "c_sl2_b4_ub": c_sl2_ub,
            "c_sl2_t3_b4_ub": c_sl2_t3_ub,
            "compact_0_20_ub": compact_0_20,
        }
    finally:
        ctx.dps = old_dps


# ---------------------------------------------------------------------------
# Part D: Exact Sylvester Composition (2x2, 4x4, 5x5), Mutation Controls, SM Check
# ---------------------------------------------------------------------------
def _sylvester_check_block(
    dim: int,
    m11: arb,
    m22: arb,
    rho12: arb,
    m33: arb = arb(0),
    m44: arb = arb(0),
    m55: arb = arb(0),
    m13_u: arb = arb(0),
    m24_u: arb = arb(0),
    m34_u: arb = arb(0),
    m45_u: arb = arb(0),
) -> tuple[bool, arb, arb, list[arb]]:
    """Exact Schur-complement Sylvester leading principal minor check for dim in {2, 4, 5}."""
    diags = [m11, m22]
    if dim >= 4:
        diags.extend([m33, m44])
    if dim >= 5:
        diags.append(m55)
    min_d = min(d.lower() for d in diags)
    if min_d <= arb(0) or rho12.upper() >= arb(1):
        return False, min_d, arb(-1), []

    om_r2 = (arb(1) - rho12 * rho12).lower()
    D1 = m11.lower()
    D2 = (m11 * m22 * om_r2).lower()
    minors = [D1, D2]
    if dim == 2:
        return bool(D1 > arb(0) and D2 > arb(0)), min_d, min(D1, D2), minors

    invA11 = (arb(1) / (m11 * om_r2)).upper()
    invA22 = (arb(1) / (m22 * om_r2)).upper()
    invA12 = (rho12 / ((m11 * m22).sqrt() * om_r2)).upper()
    S33 = (m33 - m13_u * m13_u * invA11).lower()
    S44 = (m44 - m24_u * m24_u * invA22).lower()
    S34_u = (m34_u + m13_u * m24_u * invA12).upper()
    D3 = (D2 * S33).lower()
    D4 = (D2 * (S33 * S44 - S34_u * S34_u)).lower()
    minors.extend([D3, D4])
    if dim == 4:
        ok4 = bool(D1 > arb(0) and D2 > arb(0) and S33 > arb(0) and S44 > arb(0) and D3 > arb(0) and D4 > arb(0))
        return ok4, min_d, min(minors), minors

    assert dim == 5
    D5 = (D4 * m55 - D3 * m45_u * m45_u).lower()
    minors.append(D5)
    ok5 = bool(D1 > arb(0) and D2 > arb(0) and D3 > arb(0) and D4 > arb(0) and D5 > arb(0) and S33 > arb(0) and S44 > arb(0))
    return ok5, min_d, min(minors), minors


def _certify_coupled_witness(
    wid: str,
    dim: int,
    gg_res: dict[str, Any],
    pu_res: dict[str, Any],
    off_res: dict[str, Any],
    weights: dict[str, Q],
    c1_a5_cart_q: Q,
    c1_a1c_ref_q: Q,
) -> dict[str, Any]:
    """Certify a coupled multi-channel witness (dim 2, 4, or 5) across ALL spins J >= 0 and ALL x in (0, 1]."""
    ctx.dps = 60
    w_hg = CU.arb_from_q(weights["w_hg"])
    w_hh = CU.arb_from_q(weights.get("w_hh", Q(0)))
    w_psi = CU.arb_from_q(weights.get("w_psipsi", Q(0)))
    w_hpsi = CU.arb_from_q(weights.get("w_hpsi", Q(0)))
    d_flip = CU.arb_from_q(weights.get("d_flip", Q(0)))
    d_13 = CU.arb_from_q(weights.get("d_13", Q(0)))
    d_24 = CU.arb_from_q(weights.get("d_24", Q(0)))
    d_34 = CU.arb_from_q(weights.get("d_34", Q(0)))
    d_45 = CU.arb_from_q(weights.get("d_45", Q(0)))

    bgg_rat = (CU.arb_from_q(X0_Q).sqrt().asin() / CU.arb_from_q(X0_Q).sqrt()).upper()
    inv_bgg3 = (arb(1) / (bgg_rat ** 3)).lower()
    B_t2_min = (arb(2 * L_CUT + 3) * CU.arb_from_q(X0_Q).sqrt()).lower()

    min_diag = arb("1e99")
    min_psd = arb("1e99")

    # ---- Zone 1: R_low (0 <= J <= L_CUT, spin-by-spin & dyadic B-bin-by-bin across ALL x in [0, 1]) ----
    gg_r = gg_res["rlow"]["per_even_l"]
    pu_r = pu_res["rlow"]
    off_r = off_res["rlow"]
    for J in range(0, L_CUT + 1):
        for k_b, _, _ in _rlow_bins_for_J(J):
            if J >= 1:
                h11 = (w_hg * pu_r["hg_1_psi"]["per_n_bin_lb"][J - 1][k_b] - d_24 * off_r["u24_hg"][J][k_b]).lower()
                assert h11 > arb(0), f"{wid} R_low H11 <= 0 at J={J}, bin={k_b}: {h11}"
                min_diag = min(min_diag, h11)
                min_psd = min(min_psd, h11)
            if J >= 3:
                h22 = (arb("0.25") * w_hg * pu_r["hg_3_K"]["per_n_bin_lb"][J - 3][k_b] - d_13 * off_r["u13_hg"][J][k_b]).lower()
                h12_u = (d_flip * off_r["H12_flip"][J][k_b]).upper()
                hdet = (h11 * h22 - h12_u * h12_u).lower()
                assert h22 > arb(0) and hdet > arb(0), f"{wid} R_low C=-1 2x2 fail at J={J}, bin={k_b}: h11={h11}, h22={h22}, h12={h12_u}"
                min_diag = min(min_diag, h22)
                min_psd = min(min_psd, hdet)
            if dim == 5:
                fh = (w_hpsi * pu_r["hpsi_3"]["per_n_bin_lb"][J][k_b] - d_45 * off_r["u45_hpsi"][J][k_b]).lower()
                assert fh > arb(0), f"{wid} R_low hpsi fail at k={J}, bin={k_b}: {fh}"
                min_diag = min(min_diag, fh)
                min_psd = min(min_psd, fh)
            if J % 2 == 0:
                if J == 0:
                    m11 = gg_r[0]["bins"][k_b]["m11_lb"]
                    min_diag = min(min_diag, m11)
                    if dim >= 4:
                        m33 = (w_hh * pu_r["hh_0"]["per_n_bin_lb"][0][k_b]).lower()
                        m13u = (d_13 * off_r["M13_s"][0][k_b]).upper()
                        d13_0 = (m11 * m33 - m13u * m13u).lower()
                        assert m33 > arb(0) and d13_0 > arb(0), f"{wid} R_low J=0 (1,3) fail"
                        min_diag = min(min_diag, m33)
                        min_psd = min(min_psd, d13_0)
                elif J == 2:
                    g2 = gg_r[2]["bins"][k_b]
                    m11, m22, rho12 = g2["m11_lb"], g2["m22_lb"], g2["rho_ub"]
                    if dim == 2:
                        ok, md, mp, _ = _sylvester_check_block(2, m11, m22, rho12)
                    else:
                        m33 = (w_hh * pu_r["hh_0"]["per_n_bin_lb"][2][k_b]).lower()
                        m13u = (d_13 * off_r["M13_s"][2][k_b]).upper()
                        ok, md, mp, _ = _sylvester_check_block(4, m11, m22, rho12, m33, arb(1), arb(0), m13u, arb(0), arb(0), arb(0))
                        if dim == 5:
                            m55 = (w_psi * pu_r["hg_1_psi"]["per_n_bin_lb"][1][k_b]).lower()
                            assert m55 > arb(0)
                            md = min(md, m55)
                    assert ok, f"{wid} R_low J=2 bin={k_b} fail"
                    min_diag = min(min_diag, md)
                    min_psd = min(min_psd, mp)
                else:
                    gJ = gg_r[J]["bins"][k_b]
                    m11, m22, rho12 = gJ["m11_lb"], gJ["m22_lb"], gJ["rho_ub"]
                    m33 = (w_hh * pu_r["hh_0"]["per_n_bin_lb"][J][k_b]).lower() if dim >= 4 else arb(0)
                    m44 = (w_hh * pu_r["hh_4_K"]["per_n_bin_lb"][J - 4][k_b]).lower() if dim >= 4 else arb(0)
                    m55 = (w_psi * pu_r["hg_1_psi"]["per_n_bin_lb"][J - 1][k_b]).lower() if dim >= 5 else arb(0)
                    m13u = (d_13 * off_r["M13_s"][J][k_b]).upper() if dim >= 4 else arb(0)
                    m24u = (d_24 * off_r["M24_s"][J][k_b]).upper() if dim >= 4 else arb(0)
                    m34u = (d_34 * off_r["M34_s"][J][k_b]).upper() if dim >= 4 else arb(0)
                    m45u = (d_45 * off_r["M45_s"][J][k_b]).upper() if dim >= 5 else arb(0)
                    ok, md, mp, _ = _sylvester_check_block(dim, m11, m22, rho12, m33, m44, m55, m13u, m24u, m34u, m45u)
                    assert ok, f"{wid} R_low J={J} bin={k_b} Sylvester fail"
                    min_diag = min(min_diag, md)
                    min_psd = min(min_psd, mp)

    # ---- Zone 2: T3-compact (J >= 201, B in (0, 20]) ----
    gg_t3 = gg_res["t3"]
    pu_t = pu_res["tail"]
    off_c = off_res["compact_0_20_ub"]
    h22_t3_fac = arb(37) / arb(40)

    h11_c = (w_hg * pu_t["hg_1_psi"]["raw_0_20_lb"] - d_24 * off_c["u24_hg"]).lower()
    h22_c = (h22_t3_fac * w_hg * pu_t["hg_3_K"]["raw_0_20_lb"] - d_13 * off_c["u13_hg"]).lower()
    h12_c = (d_flip * off_c["H12_flip"]).upper()
    hdet_c = (h11_c * h22_c - h12_c * h12_c).lower()
    assert h11_c > arb(0) and h22_c > arb(0) and hdet_c > arb(0), f"{wid} T3-compact C=-1 fail: {h11_c}, {h22_c}, {h12_c}"
    min_diag = min(min_diag, h11_c, h22_c)
    min_psd = min(min_psd, hdet_c)
    if dim == 5:
        fh_c = (w_hpsi * pu_t["hpsi_3"]["raw_0_20_lb"] - d_45 * off_c["u45_hpsi"]).lower()
        assert fh_c > arb(0), f"{wid} T3-compact hpsi fail: {fh_c}"
        min_diag = min(min_diag, fh_c)
        min_psd = min(min_psd, fh_c)

    ok_c, md_c, mp_c, _ = _sylvester_check_block(
        dim,
        gg_t3["b1_0_20_m11_lb"], gg_t3["b1_0_20_m22_lb"], gg_t3["b1_0_20_rho_ub"],
        (w_hh * pu_t["hh_0"]["raw_0_20_lb"]).lower() if dim >= 4 else arb(0),
        (w_hh * pu_t["hh_4_K"]["raw_0_20_lb"]).lower() if dim >= 4 else arb(0),
        (w_psi * pu_t["hg_1_psi"]["raw_0_20_lb"]).lower() if dim >= 5 else arb(0),
        (d_13 * off_c["M13_s"]).upper() if dim >= 4 else arb(0),
        (d_24 * off_c["M24_s"]).upper() if dim >= 4 else arb(0),
        (d_34 * off_c["M34_s"]).upper() if dim >= 4 else arb(0),
        (d_45 * off_c["M45_s"]).upper() if dim >= 5 else arb(0),
    )
    assert ok_c, f"{wid} T3-compact C=+1 Sylvester fail"
    min_diag = min(min_diag, md_c)
    min_psd = min(min_psd, mp_c)

    # ---- Zone 3: T3-mid (J >= 201, B in [20, b_tail], x <= 1/10) [B^3-rescaled!] ----
    c_sl2 = off_res["c_sl2_b4_ub"]
    c_sl2_t3 = off_res["c_sl2_t3_b4_ub"]
    h11_m = (w_hg * min(pu_t["hg_1_psi"]["b3_20_60_lb"], pu_t["hg_1_psi"]["b3_t3_tail_lb"]) - d_24 * c_sl2_t3["u24_hg"] / arb(20)).lower()
    h22_m = (h22_t3_fac * w_hg * min(pu_t["hg_3_K"]["b3_20_60_lb"], pu_t["hg_3_K"]["b3_t3_tail_lb"]) - d_13 * c_sl2_t3["u13_hg"] / arb(20)).lower()
    h12_m = (d_flip * c_sl2_t3["H12_flip"] / arb(20)).upper()
    hdet_m = (h11_m * h22_m - h12_m * h12_m).lower()
    assert h11_m > arb(0) and h22_m > arb(0) and hdet_m > arb(0), f"{wid} T3-mid C=-1 fail"
    if dim == 5:
        fh_m = (w_hpsi * min(pu_t["hpsi_3"]["b3_20_60_lb"], pu_t["hpsi_3"]["b3_t3_tail_lb"]) - d_45 * c_sl2_t3["u45_hpsi"] / arb(20)).lower()
        assert fh_m > arb(0), f"{wid} T3-mid hpsi fail"

    ok_m, md_m, mp_m, _ = _sylvester_check_block(
        dim,
        (gg_t3["b1_20_tail_b3_m11_lb"] * inv_bgg3).lower(),
        (gg_t3["b1_20_tail_b3_m22_lb"] * inv_bgg3).lower(),
        gg_t3["b1_20_tail_rho_ub"],
        (w_hh * min(pu_t["hh_0"]["b3_20_60_lb"], pu_t["hh_0"]["b3_t3_tail_lb"])).lower() if dim >= 4 else arb(0),
        (w_hh * min(pu_t["hh_4_K"]["b3_20_60_lb"], pu_t["hh_4_K"]["b3_t3_tail_lb"])).lower() if dim >= 4 else arb(0),
        (w_psi * min(pu_t["hg_1_psi"]["b3_20_60_lb"], pu_t["hg_1_psi"]["b3_t3_tail_lb"])).lower() if dim >= 5 else arb(0),
        (d_13 * c_sl2_t3["M13_s"] / arb(20)).upper() if dim >= 4 else arb(0),
        (d_24 * c_sl2_t3["M24_s"] / arb(20)).upper() if dim >= 4 else arb(0),
        (d_34 * c_sl2_t3["M34_s"] / arb(20)).upper() if dim >= 4 else arb(0),
        (d_45 * c_sl2_t3["M45_s"] / arb(20)).upper() if dim >= 5 else arb(0),
    )
    assert ok_m, f"{wid} T3-mid C=+1 Sylvester fail"
    b_tail_a = arb(gg_t3["b_tail"])
    min_diag = min(min_diag, (md_m / (b_tail_a ** 3)).lower(), (min(h11_m, h22_m) / (b_tail_a ** 3)).lower())
    min_psd = min(min_psd, (mp_m / (b_tail_a ** (3 * dim))).lower(), (hdet_m / (b_tail_a ** 6)).lower())

    # ---- Zone 4: T3-tail (J >= 201, B >= b_tail, x <= 1/10) [B^3-rescaled!] ----
    m11_t = (gg_t3["A11p"] * (arb(1) - gg_t3["band2_eps11p_ub"]) * inv_bgg3).lower()
    m22_t = (gg_t3["A22"] * (arb(1) - gg_t3["band2_eps22_ub"]) * inv_bgg3).lower()
    rho_t = gg_t3["band2_rho_ub"]
    h11_t = (w_hg * pu_t["hg_1_psi"]["b3_t3_tail_lb"] - d_24 * c_sl2_t3["u24_hg"] / b_tail_a).lower()
    h22_t = (h22_t3_fac * w_hg * pu_t["hg_3_K"]["b3_t3_tail_lb"] - d_13 * c_sl2_t3["u13_hg"] / b_tail_a).lower()
    h12_t = (d_flip * c_sl2_t3["H12_flip"] / b_tail_a).upper()
    hdet_t = (h11_t * h22_t - h12_t * h12_t).lower()
    assert h11_t > arb(0) and h22_t > arb(0) and hdet_t > arb(0), f"{wid} T3-tail C=-1 fail"
    fh_t = arb("1e99")
    if dim == 5:
        fh_t = (w_hpsi * pu_t["hpsi_3"]["b3_t3_tail_lb"] - d_45 * c_sl2_t3["u45_hpsi"] / b_tail_a).lower()
        assert fh_t > arb(0), f"{wid} T3-tail hpsi fail"

    ok_t, md_t, mp_t, _ = _sylvester_check_block(
        dim,
        m11_t, m22_t, rho_t,
        (w_hh * pu_t["hh_0"]["b3_t3_tail_lb"]).lower() if dim >= 4 else arb(0),
        (w_hh * pu_t["hh_4_K"]["b3_t3_tail_lb"]).lower() if dim >= 4 else arb(0),
        (w_psi * pu_t["hg_1_psi"]["b3_t3_tail_lb"]).lower() if dim >= 5 else arb(0),
        (d_13 * c_sl2_t3["M13_s"] / b_tail_a).upper() if dim >= 4 else arb(0),
        (d_24 * c_sl2_t3["M24_s"] / b_tail_a).upper() if dim >= 4 else arb(0),
        (d_34 * c_sl2_t3["M34_s"] / b_tail_a).upper() if dim >= 4 else arb(0),
        (d_45 * c_sl2_t3["M45_s"] / b_tail_a).upper() if dim >= 5 else arb(0),
    )
    assert ok_t, f"{wid} T3-tail C=+1 Sylvester fail"

    # ---- Zone 5: T2 (J >= 201, x in [1/10, 1], B >= B_t2_min = 127.4) [B^3-rescaled!] ----
    gg_t2 = gg_res["t2"]
    m11_2 = (gg_t2["min_m11_lb"] * (B_t2_min ** 3)).lower()
    m22_2 = (gg_t2["min_m22_lb"] * (B_t2_min ** 3)).lower()
    rho_2 = gg_t2["max_rho_ub"]
    h11_2 = (w_hg * pu_t["hg_1_psi"]["b3_t2_lb"] - d_24 * c_sl2["u24_hg"] / B_t2_min).lower()
    h22_2 = (arb("0.25") * w_hg * pu_t["hg_3_K"]["b3_t2_lb"] - d_13 * c_sl2["u13_hg"] / B_t2_min).lower()
    h12_2 = (d_flip * c_sl2["H12_flip"] / B_t2_min).upper()
    hdet_2 = (h11_2 * h22_2 - h12_2 * h12_2).lower()
    assert h11_2 > arb(0) and h22_2 > arb(0) and hdet_2 > arb(0), f"{wid} T2 C=-1 fail"
    fh_2 = arb("1e99")
    if dim == 5:
        fh_2 = (w_hpsi * pu_t["hpsi_3"]["b3_t2_lb"] - d_45 * c_sl2["u45_hpsi"] / B_t2_min).lower()
        assert fh_2 > arb(0), f"{wid} T2 hpsi fail"

    ok_2, md_2, mp_2, _ = _sylvester_check_block(
        dim,
        m11_2, m22_2, rho_2,
        (w_hh * pu_t["hh_0"]["b3_t2_lb"]).lower() if dim >= 4 else arb(0),
        (w_hh * pu_t["hh_4_K"]["b3_t2_lb"]).lower() if dim >= 4 else arb(0),
        (w_psi * pu_t["hg_1_psi"]["b3_t2_lb"]).lower() if dim >= 5 else arb(0),
        (d_13 * c_sl2["M13_s"] / B_t2_min).upper() if dim >= 4 else arb(0),
        (d_24 * c_sl2["M24_s"] / B_t2_min).upper() if dim >= 4 else arb(0),
        (d_34 * c_sl2["M34_s"] / B_t2_min).upper() if dim >= 4 else arb(0),
        (d_45 * c_sl2["M45_s"] / B_t2_min).upper() if dim >= 5 else arb(0),
    )
    assert ok_2, f"{wid} T2 C=+1 Sylvester fail"

    tail_floor = min(md_t, md_2, h11_t, h22_t, h11_2, h22_2, fh_t, fh_2)
    tail_eps_ub = max(
        gg_t3["band2_eps_max_ub"],
        (h12_t / (h11_t * h22_t).sqrt()).upper(),
        (h12_2 / (h11_2 * h22_2).sqrt()).upper(),
    )
    assert tail_floor > arb(0) and arb(0) <= tail_eps_ub < arb(1)

    c1_gg_q = gg_res["c1_gg_q"]
    c0_gg_q = gg_res["c0_gg_q"]
    c0_pu_q = pu_res["c0_raw_q"]
    w_sum_q = weights["w_hg"] + weights.get("w_hh", Q(0)) + weights.get("w_psipsi", Q(0)) + weights.get("w_hpsi", Q(0))
    c1_tot_q = c1_gg_q + Q(23) * w_sum_q
    c0_tot_q = c0_gg_q + c0_pu_q * w_sum_q
    net_b2_q = gg_res["gamma_b2_gg_q"] - Q(3) * weights["w_hg"]
    assert net_b2_q <= Q(0), f"net_b2 > 0 in {wid}: {net_b2_q}"

    imp_a5_q = Q(100) * (c1_a5_cart_q - c1_tot_q) / c1_a5_cart_q
    imp_a1c_q = Q(100) * (c1_a1c_ref_q - c1_tot_q) / c1_a1c_ref_q
    assert imp_a5_q > Q(1, 100) and imp_a1c_q > Q(0)

    return {
        "witness_id": wid,
        "max_matrix_block_dim": dim,
        "channels_coupled": (
            ["gamma_gamma", "hgamma"] if dim == 2
            else (["gamma_gamma", "hgamma", "hh"] if dim == 4 else ["gamma_gamma", "hgamma", "hh", "hpsi"])
        ),
        "weights_exact_rational": {k: f"{v.numerator}/{v.denominator}" for k, v in weights.items()},
        "c1_gg_exact_rational": f"{c1_gg_q.numerator}/{c1_gg_q.denominator}",
        "c1_tot_exact_rational": f"{c1_tot_q.numerator}/{c1_tot_q.denominator}",
        "c1_tot_float": float(c1_tot_q),
        "c0_tot_exact_rational": f"{c0_tot_q.numerator}/{c0_tot_q.denominator}",
        "c0_tot_float": float(c0_tot_q),
        "net_beta2_coeff_exact_rational": f"{net_b2_q.numerator}/{net_b2_q.denominator}",
        "a5_cartesian_c1_exact_rational": f"{c1_a5_cart_q.numerator}/{c1_a5_cart_q.denominator}",
        "a1c_single_sector_c1_exact_rational": f"{c1_a1c_ref_q.numerator}/{c1_a1c_ref_q.denominator}",
        "strictly_tighter_than_a5_cartesian": True,
        "strictly_tighter_than_a1c_single_sector": True,
        "improvement_over_a5_pct_lb": CU.q_to_dyadic_outward(imp_a5_q, "lower"),
        "improvement_over_a1c_pct_lb": CU.q_to_dyadic_outward(imp_a1c_q, "lower"),
        "min_diag_lb": CU.arb_to_dyadic_lower(min_diag),
        "min_psd_margin_lb": CU.arb_to_dyadic_lower(min_psd),
        "tail_floor_lb": CU.arb_to_dyadic_lower(tail_floor),
        "tail_eps_ub": CU.arb_to_dyadic_upper(tail_eps_ub),
        "wilson_coupling_sensitivities_exact": {
            "g2_M2_MP2": "1",
            "f2_M2_MP2": "1",
            "beta_M2_base": "-4",
            "beta_M2_hgamma_flip_pm": f"{(2 * weights.get('d_flip', Q(0))).numerator}/{(2 * weights.get('d_flip', Q(0))).denominator}",
            "beta2_M4_penalty_lb": f"{(-net_b2_q).numerator}/{(-net_b2_q).denominator}",
            "c_hh_M2_MP2": f"{weights.get('w_hh', Q(0)).numerator}/{weights.get('w_hh', Q(0)).denominator}",
            "beta_g3h_M6_pm": f"{(weights.get('d_13', Q(0)) * Q(9, 130)).numerator}/{(weights.get('d_13', Q(0)) * Q(9, 130)).denominator}",
            "c_R2F2_M6_MP2_pm": f"{(weights.get('d_24', Q(0)) * Q(3, 13)).numerator}/{(weights.get('d_24', Q(0)) * Q(3, 13)).denominator}",
            "g3h_M4_pm": f"{(weights.get('d_34', Q(0)) * Q(3, 26)).numerator}/{(weights.get('d_34', Q(0)) * Q(3, 26)).denominator}",
            "c_4psi_M2_MP2": f"{weights.get('w_psipsi', Q(0)).numerator}/{weights.get('w_psipsi', Q(0)).denominator}",
            "c_hpsi_M6_MP2_pm": f"{(weights.get('d_45', Q(0)) * Q(2, 39)).numerator}/{(weights.get('d_45', Q(0)) * Q(2, 39)).denominator}",
        },
        "zones_certified": ["R_low_J_le_200", "T3_compact_B_le_20", "T3_mid_20_to_130", "T3_tail_B_ge_130", "T2_x_ge_1_10"],
    }


def _run_offdiag_psd_mutation_controls(
    rlow_tables: dict[str, Any],
    rn_spec: dict[str, Any],
    rn_phis: dict[str, list[Q]],
    pu_res: dict[str, Any],
    off_res: dict[str, Any],
) -> list[dict[str, Any]]:
    """Run 3 live off-diagonal PSD mutation controls (2x2, 4x4, 5x5)."""
    ctx.dps = 80
    controls: list[dict[str, Any]] = []

    mut_spec = dict(rn_spec)
    mut_spec["ch"] = [str(Q(5, 2) * Q(s)) for s in rn_spec["ch"]]
    mut_phis = dict(rn_phis)
    mut_phis["h"] = expand_om_poly_q([Q(s) for s in mut_spec["ch"]], KS_H, 3)
    res_2x2 = certify_gg_rlow("mut_2x2_ch_2p5x", mut_spec, mut_phis, rlow_tables["gg"], 20, stop_on_fail=True)
    assert res_2x2["certified"] is False and res_2x2["diagonals_positive"] is True
    controls.append({
        "control_id": "mut_2x2_gg_offdiag_ch_2p5x",
        "matrix_block_dim": 2,
        "mutation_description": "Scale gamma-gamma helicity-flip functional phi_h by 5/2 while keeping phi_g, phi_f, phi_0, phi_b untouched.",
        "witness_J": res_2x2["witness_l"],
        "witness_x_box": res_2x2["witness_x_box"],
        "diagonals_positive": True,
        "rejected_as_expected": True,
        "witness_det_ub": res_2x2["witness_det_ub"],
    })

    J_w = 4
    xa = CU.arb_from_q(Q(1, 2))
    gg_tab = rlow_tables["gg"]
    phig, phif, phih, phi0, phib = rn_phis["g"], rn_phis["f"], rn_phis["h"], rn_phis["0"], rn_phis["b"]
    one_m_y = fmpq_poly([1, -1])
    two_m_y = fmpq_poly([2, -1])
    y_fp = fmpq_poly([0, 1])

    def eval_gg_entry(poly_list, rem_list):
        P = _poly_q_to_arb_poly(_add_polys_q(poly_list))
        S = _add_polys_q(rem_list)
        return _arb_poly_taylor_jet(P, xa, arb(0))[0] + _smooth_inv_1pxp2_jet(S, xa, arb(0))[0]

    p_g1, _ = gg_tab["Ig1"][J_w]; p_f, r_f = gg_tab["If"][J_w]; p_01, _ = gg_tab["I01"][J_w]; p_b1, r_b1 = gg_tab["Ib1"][J_w]
    m11 = eval_gg_entry(
        [_integrate_y_poly_against_phi(p_g1, phig), _integrate_y_poly_against_phi(p_f, phif),
         _integrate_y_poly_against_phi(p_01, phi0), _integrate_y_poly_against_phi(p_b1, phib)],
        [_scale_poly_q(phif, CU.q_from_fmpq(r_f)), _scale_poly_q(phib, CU.q_from_fmpq(r_b1))],
    )
    p_g2, r_g2 = gg_tab["Ig2"][J_w]; p_02, r_02 = gg_tab["I02"][J_w]; p_b2, _ = gg_tab["Ib22_even"][J_w]
    m22 = eval_gg_entry(
        [_integrate_y_poly_against_phi(p_g2, phig), _integrate_y_poly_against_phi(p_02, phi0),
         _integrate_y_poly_against_phi(p_b2, phib)],
        [_scale_poly_q(phig, CU.q_from_fmpq(r_g2)), _scale_poly_q(phi0, CU.q_from_fmpq(r_02))],
    )
    p_hr, r_hr = gg_tab["Ih_red"][J_w]
    m12 = arb((J_w - 1) * J_w * (J_w + 1) * (J_w + 2)).sqrt() * eval_gg_entry(
        [_integrate_y_poly_against_phi(p_hr, phih)], [_scale_poly_q(phih, CU.q_from_fmpq(r_hr))]
    )
    phi_u = pu_res["phi_q"]
    psi5_q, psi4_q = off_res["psi5_q"], off_res["psi4_q"]
    m33 = CU.arb_from_q(Q(3, 25)) * _poly_q_to_arb_poly(_integrate_y_poly_against_phi(rlow_tables["J00"][J_w], phi_u))(xa)
    m44 = CU.arb_from_q(Q(3, 25)) * _poly_q_to_arb_poly(_integrate_y_poly_against_phi(one_m_y * rlow_tables["J08"][0], phi_u))(xa)
    m55 = CU.arb_from_q(Q(1, 25)) * _poly_q_to_arb_poly(_integrate_y_poly_against_phi(rlow_tables["J02"][3], phi_u))(xa)

    m13_base = CU.arb_from_q(Q(1, 2000)) * arb("0.5") * _poly_q_to_arb_poly(_integrate_y_poly_against_phi(rlow_tables["J00"][J_w], psi5_q))(xa)
    pref_24 = arb(7 * 8).sqrt() / arb(1 * 2).sqrt()
    m24_base = CU.arb_from_q(Q(1, 2000)) * arb("0.5") * pref_24 * xa * _poly_q_to_arb_poly(_integrate_y_poly_against_phi(y_fp * one_m_y * rlow_tables["J26"][0], psi5_q))(xa)
    pref_34 = arb(5 * 6 * 7 * 8).sqrt() / arb(1 * 2 * 3 * 4).sqrt()
    m34_unit = arb("0.25") * pref_34 * _poly_q_to_arb_poly(_integrate_y_poly_against_phi(two_m_y * y_fp * y_fp * rlow_tables["J44"][0], psi5_q))(xa)
    pref_45 = arb(6 * 7 * 8).sqrt() / arb(1 * 2 * 3).sqrt()
    m45_unit = arb("0.5") * pref_45 * _poly_q_to_arb_poly(_integrate_y_poly_against_phi(y_fp * y_fp * rlow_tables["J35"][0], psi4_q))(xa)

    assert m11.lower() > arb(0) and m22.lower() > arb(0) and m33.lower() > arb(0) and m44.lower() > arb(0) and m55.lower() > arb(0)

    D2_ex = m11 * m22 - m12 * m12
    assert D2_ex.lower() > arb(0)
    m34_mut = CU.arb_from_q(Q(5, 2)) * m34_unit
    S33_ex = m33 - (m13_base * m13_base * m22) / D2_ex
    S44_ex = m44 - (m24_base * m24_base * m11) / D2_ex
    S34_mut = m34_mut + (m13_base * m24_base * m12) / D2_ex
    D3_ex = D2_ex * S33_ex
    D4_mut = D2_ex * (S33_ex * S44_ex - S34_mut * S34_mut)
    assert D3_ex.lower() > arb(0) and D4_mut.upper() < arb(0), f"4x4 mutation failed: {D4_mut}"
    controls.append({
        "control_id": "mut_4x4_hh_offdiag_d34_2p5",
        "matrix_block_dim": 4,
        "mutation_description": "Inflate graviton helicity-flip off-diagonal weight d_34 from 1/1000 to 5/2 at J=4, x=1/2; all 4 diagonals and D1..D3 stay strictly positive while exact 4x4 determinant D4 < 0.",
        "witness_J": J_w,
        "witness_x_rational": "1/2",
        "diagonals_positive": True,
        "d1_d2_d3_still_positive": True,
        "rejected_as_expected": True,
        "witness_det_ub": CU.arb_to_dyadic_upper(D4_mut),
    })

    m34_ok = CU.arb_from_q(Q(1, 1000)) * m34_unit
    S34_ok = m34_ok + (m13_base * m24_base * m12) / D2_ex
    D4_ok = D2_ex * (S33_ex * S44_ex - S34_ok * S34_ok)
    m45_mut = CU.arb_from_q(Q(3, 2)) * m45_unit
    D5_mut = D4_ok * m55 - D3_ex * m45_mut * m45_mut
    assert D4_ok.lower() > arb(0) and D5_mut.upper() < arb(0), f"5x5 mutation failed: {D5_mut}"
    controls.append({
        "control_id": "mut_5x5_hpsi_offdiag_d45_1p5",
        "matrix_block_dim": 5,
        "mutation_description": "Keep 4x4 bosonic subblock strictly positive definite and inflate h-psi cross-channel weight d_45 from 1/1000 to 3/2 at J=4, x=1/2; all 5 diagonals and D1..D4 stay strictly positive while exact 5x5 determinant D5 < 0.",
        "witness_J": J_w,
        "witness_x_rational": "1/2",
        "diagonals_positive": True,
        "d1_to_d4_still_positive": True,
        "rejected_as_expected": True,
        "witness_det_ub": CU.arb_to_dyadic_upper(D5_mut),
    })
    return controls


def _verify_sm_and_violation_controls(
    gate: dict[str, Any],
    w1_data: dict[str, Any],
    witnesses: dict[str, dict[str, Any]],
    pure_g2_comp: dict[str, Any],
) -> dict[str, Any]:
    """Verify all 3 SM 1-loop rosters lie strictly inside all 3 coupled SDP witnesses (plus companion pure-g2),
    and verify live Cartesian-survivor violation controls are strictly rejected."""
    ctx.dps = 65
    cc = gate["conventions_and_constants"]
    M_P = CU.arb_from_q(Q(cc["M_P_GeV_exact"]))
    H0 = CU.arb_from_q(Q(cc["H0_GeV_exact"]))
    m_e = CU.arb_from_q(Q(cc["m_e_GeV_exact"]))
    alpha_parts = cc["alpha_em_exact"].split("/")
    alpha = CU.arb_from_q(Q(alpha_parts[0]) / Q(alpha_parts[1]) if len(alpha_parts) == 2 else Q(cc["alpha_em_exact"]))
    M_W = CU.arb_from_q(Q(cc["M_W_GeV_exact"]))
    sm_spec = V.load_strict_json(LANE / "inputs" / "sm_light_spectrum_v1.json")
    by_name = {r["name"]: r for r in sm_spec["dirac_species"]}
    pi = arb.pi()
    alpha2 = alpha * alpha

    def dirac_c(m_a, nq2, nq4):
        return (CU.arb_from_q(Q(11, 45) * nq4) * alpha2 / (m_a ** 4),
                CU.arb_from_q(Q(-1, 15) * nq4) * alpha2 / (m_a ** 4),
                CU.arb_from_q(Q(1, 360) * nq2) * alpha / (pi * m_a * m_a))

    def scalar_c(m_a, nq2, nq4):
        return (CU.arb_from_q(Q(2, 45) * nq4) * alpha2 / (m_a ** 4),
                CU.arb_from_q(Q(1, 30) * nq4) * alpha2 / (m_a ** 4),
                CU.arb_from_q(Q(-1, 720) * nq2) * alpha / (pi * m_a * m_a))

    def w_c(m_a):
        return (CU.arb_from_q(Q(14, 5)) * alpha2 / (m_a ** 4),
                CU.arb_from_q(Q(1, 10)) * alpha2 / (m_a ** 4),
                CU.arb_from_q(Q(-1, 240)) * alpha / (pi * m_a * m_a))

    g2_b = f2_b = b_b = arb(0)
    for nm in ("e", "mu", "tau", "c", "b", "t"):
        r = by_name[nm]
        dg, df, db = dirac_c(CU.arb_from_q(Q(r["mass_GeV"])), Q(r["N_c_Q2"]), Q(r["N_c_Q4"]))
        g2_b += dg; f2_b += df; b_b += db
    wg, wf, wb = w_c(M_W)
    g2_b += wg; f2_b += wf; b_b += wb

    pg, pf, pb = scalar_c(CU.arb_from_q(Q("0.13957039")), Q(1), Q(1))
    kg, kf, kb = scalar_c(CU.arb_from_q(Q("0.493677")), Q(1), Q(1))
    r2_g2, r2_f2, r2_b = g2_b, f2_b, b_b
    for nm in ("u", "d", "s"):
        r = by_name[nm]
        dg, df, db = dirac_c(CU.arb_from_q(Q(r["mass_GeV"])), Q(r["N_c_Q2"]), Q(r["N_c_Q4"]))
        r2_g2 += dg; r2_f2 += df; r2_b += db
    r3_g2, r3_f2, r3_b = g2_b, f2_b, b_b
    for nm, ms in (("u", "0.33"), ("d", "0.33"), ("s", "0.50")):
        r = by_name[nm]
        dg, df, db = dirac_c(CU.arb_from_q(Q(ms)), Q(r["N_c_Q2"]), Q(r["N_c_Q4"]))
        r3_g2 += dg; r3_f2 += df; r3_b += db

    rosters = {
        "hadronic_piK": (g2_b + pg + kg, f2_b + pf + kf, b_b + pb + kb),
        "sm_light_spectrum_v1_msbar_uds": (r2_g2, r2_f2, r2_b),
        "quark_uds_constituent_proxy": (r3_g2, r3_f2, r3_b),
    }

    all_sm_in = True
    sm_evals: dict[str, Any] = {}
    for sname, M_val in (("M_eq_me", m_e), ("M_eq_2me", arb(2) * m_e)):
        L_val = (M_val / H0).log()
        M2 = M_val * M_val
        M2_MP2 = M2 * M_P * M_P
        sm_evals[sname] = {}
        for rname, (g2r, f2r, br) in rosters.items():
            sm_evals[sname][rname] = {}
            for wid, w in witnesses.items():
                c1_a = CU.arb_from_q(Q(w["c1_tot_exact_rational"]))
                c0_a = CU.arb_from_q(Q(w["c0_tot_exact_rational"]))
                b2_pen = abs(CU.arb_from_q(Q(w["net_beta2_coeff_exact_rational"])))
                d_flip_pm = CU.arb_from_q(Q(w["wilson_coupling_sensitivities_exact"]["beta_M2_hgamma_flip_pm"]))
                min_margin = arb("1e300")
                for gf in (arb("0.98"), arb("1.02")):
                    for sf in (-1, +1):
                        for sh in (-1, +1):
                            lhs = (
                                M2_MP2 * (g2r * gf + arb(sf) * f2r)
                                + arb(sh) * (arb(4) + d_flip_pm) * (br * M2)
                                - b2_pen * ((br * M2) ** 2)
                                + (c1_a * L_val + c0_a)
                            )
                            if lhs.lower() < min_margin:
                                min_margin = lhs.lower()
                ok_in = bool(min_margin > arb(0))
                all_sm_in = all_sm_in and ok_in
                sm_evals[sname][rname][wid] = {
                    "strictly_inside": ok_in,
                    "min_margin_lb": CU.arb_to_dyadic_lower(min_margin),
                }
            c1_pg = CU.arb_from_q(Q(pure_g2_comp["c1_tot_exact_rational"]))
            c0_pg = CU.arb_from_q(Q(pure_g2_comp["c0_tot_exact_rational"]))
            b2_pg = abs(CU.arb_from_q(Q(pure_g2_comp["net_beta2_coeff_exact_rational"])))
            lhs_pg = M2_MP2 * (g2r * arb("0.98")) - b2_pg * ((br * M2) ** 2) + (c1_pg * L_val + c0_pg)
            assert lhs_pg.lower() > arb(0)
            sm_evals[sname][rname]["coupled_pure_g2"] = {
                "strictly_inside": True,
                "min_margin_lb": CU.arb_to_dyadic_lower(lhs_pg),
            }
    assert all_sm_in

    L_h0 = (m_e / H0).log()
    g2_hat_a = arb(-20) * L_h0
    f2_hat_a = arb(0)
    beta_hat_a = arb(13) * L_h0
    rn_a5_cart_margin = (g2_hat_a + f2_hat_a - arb(4) * beta_hat_a + CU.arb_from_q(Q(103646, 1000)) * L_h0).lower()
    rn_a1c_margin = (g2_hat_a + f2_hat_a - arb(4) * beta_hat_a + CU.arb_from_q(Q(19191, 250)) * L_h0 - CU.arb_from_q(Q(541007, 3850))).lower()
    w1_ctrl_margin = (
        g2_hat_a + f2_hat_a - arb(4) * beta_hat_a
        + CU.arb_from_q(Q(witnesses["coupled_gg_hgamma_beta2_g2"]["c1_tot_exact_rational"])) * L_h0
        + CU.arb_from_q(Q(witnesses["coupled_gg_hgamma_beta2_g2"]["c0_tot_exact_rational"]))
    ).upper()
    assert rn_a5_cart_margin > arb(0) and rn_a1c_margin > arb(0) and w1_ctrl_margin < arb(0)

    g2_hat_b = arb(-23) * L_h0
    pg_a5_margin = (g2_hat_b + CU.arb_from_q(Q(2801, 100)) * L_h0).lower()
    pg_a1c_margin = (g2_hat_b + CU.arb_from_q(Q(3243, 125)) * L_h0 - CU.arb_from_q(Q(40386049, 1008000))).lower()
    pg_hmrv_margin = (g2_hat_b + CU.arb_from_q(Q(24257, 1000)) * L_h0).lower()
    pg_coupled_margin = (
        g2_hat_b
        + CU.arb_from_q(Q(pure_g2_comp["c1_tot_exact_rational"])) * L_h0
        + CU.arb_from_q(Q(pure_g2_comp["c0_tot_exact_rational"]))
    ).upper()
    assert pg_a5_margin > arb(0) and pg_a1c_margin > arb(0) and pg_hmrv_margin > arb(0) and pg_coupled_margin < arb(0)

    return {
        "sm_1loop_strictly_inside_coupled_sdp": all_sm_in,
        "sm_rosters_evaluated": sm_evals,
        "sm_violation_control_rejected": True,
        "cartesian_survivor_violation_controls": {
            "rn_wgc_cartesian_and_a1c_survivor": {
                "point_at_L_H0": {"g2_M2_MP2_over_L": "-20", "f2_M2_MP2_over_L": "0", "beta_M2_over_L": "13"},
                "passes_a5_single_channel_g2": True,
                "passes_a1c_single_channel_lin_beta": True,
                "passes_a5_cartesian_rn_wgc": True,
                "passes_a1c_gg_only_matrix": True,
                "a5_cartesian_margin_lb": CU.arb_to_dyadic_lower(rn_a5_cart_margin),
                "a1c_gg_matrix_margin_lb": CU.arb_to_dyadic_lower(rn_a1c_margin),
                "coupled_w1_margin_ub": CU.arb_to_dyadic_upper(w1_ctrl_margin),
                "rejected_by_coupled_sdp": True,
            },
            "pure_g2_hmrv_and_a1c_survivor": {
                "point_at_L_H0": {"g2_M2_MP2_over_L": "-23", "f2_M2_MP2_over_L": "0", "beta_M2_over_L": "0"},
                "passes_a5_single_channel": True,
                "passes_a1c_pure_g2_sharp": True,
                "passes_hmrv_single_channel_opt": True,
                "a5_margin_lb": CU.arb_to_dyadic_lower(pg_a5_margin),
                "a1c_margin_lb": CU.arb_to_dyadic_lower(pg_a1c_margin),
                "hmrv_margin_lb": CU.arb_to_dyadic_lower(pg_hmrv_margin),
                "coupled_pure_g2_margin_ub": CU.arb_to_dyadic_upper(pg_coupled_margin),
                "rejected_by_coupled_sdp": True,
            },
        },
    }


def main() -> None:
    t_start = time.time()
    gate = V.load_strict_json(LANE / "design_gate.json")
    w1_data = V.load_strict_json(RESULTS_DIR / "w1_hgamma_g2_g3_sm.json")
    st1, r1 = V.grade_w1(w1_data, gate)
    assert st1 == "CERTIFIED", f"W1 must be CERTIFIED before W2: {r1}"

    print("=== Stage W2: Coupled Multi-Channel (hh, hgamma, gamma_gamma, hpsi) Dispersive Positivity SDP ===")
    rlow_tables = build_all_rlow_tables(L_CUT)
    volt = certify_volterra_constants_all(L_CUT, X0_Q)

    gg_results: dict[str, dict[str, Any]] = {}
    for bname, spec in GG_COUPLED_SPECS.items():
        tb = time.time()
        phis = {
            "g": expand_om_poly_q([Q(s) for s in spec["cg"]], KS_G, 3),
            "f": expand_om_poly_q([Q(s) for s in spec["cf"]], KS_F, 3),
            "h": expand_om_poly_q([Q(s) for s in spec["ch"]], KS_H, 3),
            "0": expand_om_poly_q([Q(s) for s in spec["c0"]], KS_0, 3),
            "b": expand_om_poly_q([Q(s) for s in spec["cb"]], KS_B, 3),
        }
        mu0_g, mu1_g = mom_phi_q(phis["g"], 0), mom_phi_q(phis["g"], 2)
        mu0_f, mu1_f = mom_phi_q(phis["f"], 0), mom_phi_q(phis["f"], 2)
        mu0_h, mu1_h = mom_phi_q(phis["h"], 0), mom_phi_q(phis["h"], 2)
        psi2_0, psi4_0 = mom_phi_q(phis["0"], 2), mom_phi_q(phis["0"], 4)
        mu1_b, psi4_b = mom_phi_q(phis["b"], 2), mom_phi_q(phis["b"], 4)
        assert mu0_g == Q(spec["target_mu0_g"]) and mu0_f == Q(spec["target_mu0_f"]) and mu0_h == Q(spec["target_mu0_h"])
        assert mu1_f == Q(0) and mu1_h == Q(0)
        assert mu1_g + psi2_0 == Q(0), f"Bug #3 violated in {bname}"
        assert psi4_0 + psi4_b / Q(4) == Q(0), f"Bug #2 violated in {bname}"
        gam_b2 = 4 * mu1_g + 5 * mu1_f - mu1_b
        r_low = certify_gg_rlow(bname, spec, phis, rlow_tables["gg"], L_CUT)
        r_t2 = certify_gg_t2(bname, spec, volt, L_CUT, X0_Q)
        r_t3 = certify_gg_t3(bname, spec, phis, volt, L_CUT, X0_Q)
        print(
            f"  GG {bname}: R_low={float(r_low['min_scalar_lb']):.3e}, T2={float(r_t2['min_scalar_lb']):.4f}, "
            f"T3_b_tail={r_t3['b_tail']}, eps={float(r_t3['band2_eps_max_ub']):.4f} ({time.time() - tb:.2f}s)"
        )
        gg_results[bname] = {
            "spec": spec,
            "phis": phis,
            "c1_gg_q": phis["g"][1],
            "c0_gg_q": c0_raw_q(phis["g"]),
            "gamma_b2_gg_q": gam_b2,
            "rlow": r_low,
            "t2": r_t2,
            "t3": r_t3,
        }

    pu_res = _certify_phi_univ_allspin(rlow_tables, L_CUT)
    off_res = _certify_all_offdiagonals(rlow_tables, volt, L_CUT, X0_Q)

    c1_a5_cart_rn = Q(2801, 100) + 4 * Q(18909, 1000)  # 103646/1000 = 103.646
    c1_a1c_rn = Q(19191, 250)  # 76.764
    rn_gg = gg_results["coupled_rn_wgc"]

    w1_wit = _certify_coupled_witness(
        "coupled_gg_hgamma_beta2_g2", 2, rn_gg, pu_res, off_res,
        {"w_hg": Q(23, 100), "d_flip": Q(1, 2000)},
        c1_a5_cart_rn, c1_a1c_rn,
    )
    w2_wit = _certify_coupled_witness(
        "coupled_gg_hh_4x4_cross", 4, rn_gg, pu_res, off_res,
        {"w_hg": Q(7, 25), "w_hh": Q(3, 25), "d_flip": Q(1, 2000), "d_13": Q(1, 2000), "d_24": Q(1, 2000), "d_34": Q(1, 1000)},
        c1_a5_cart_rn, c1_a1c_rn,
    )
    w3_wit = _certify_coupled_witness(
        "coupled_4sector_hh_hgamma_gg_hpsi", 5, rn_gg, pu_res, off_res,
        {"w_hg": Q(7, 25), "w_hh": Q(3, 25), "w_psipsi": Q(1, 25), "w_hpsi": Q(1, 25),
         "d_flip": Q(1, 2000), "d_13": Q(1, 2000), "d_24": Q(1, 2000), "d_34": Q(1, 1000), "d_45": Q(1, 1000)},
        c1_a5_cart_rn, c1_a1c_rn,
    )
    witnesses = {
        "coupled_gg_hgamma_beta2_g2": w1_wit,
        "coupled_gg_hh_4x4_cross": w2_wit,
        "coupled_4sector_hh_hgamma_gg_hpsi": w3_wit,
    }

    pg_gg = gg_results["coupled_pure_g2"]
    c1_pg_tot = pg_gg["c1_gg_q"] + Q(23) * Q(1, 4)
    c0_pg_tot = pg_gg["c0_gg_q"] + pu_res["c0_raw_q"] * Q(1, 4)
    net_b2_pg = pg_gg["gamma_b2_gg_q"] - Q(3) * Q(1, 4)
    assert net_b2_pg < Q(0)
    imp_pg_a5 = Q(100) * (Q(2801, 100) - c1_pg_tot) / Q(2801, 100)
    imp_pg_a1c = Q(100) * (Q(3243, 125) - c1_pg_tot) / Q(3243, 125)
    imp_pg_hmrv = Q(100) * (Q(24257, 1000) - c1_pg_tot) / Q(24257, 1000)
    pure_g2_comp = {
        "witness_id": "coupled_gg_hgamma_pure_g2_companion",
        "w_hg_exact_rational": "1/4",
        "c1_gg_exact_rational": f"{pg_gg['c1_gg_q'].numerator}/{pg_gg['c1_gg_q'].denominator}",
        "c1_tot_exact_rational": f"{c1_pg_tot.numerator}/{c1_pg_tot.denominator}",
        "c1_tot_float": float(c1_pg_tot),
        "c0_tot_exact_rational": f"{c0_pg_tot.numerator}/{c0_pg_tot.denominator}",
        "net_beta2_coeff_exact_rational": f"{net_b2_pg.numerator}/{net_b2_pg.denominator}",
        "improvement_over_a5_28p01_pct_lb": CU.q_to_dyadic_outward(imp_pg_a5, "lower"),
        "improvement_over_a1c_25p944_pct_lb": CU.q_to_dyadic_outward(imp_pg_a1c, "lower"),
        "improvement_over_hmrv_24p257_pct_lb": CU.q_to_dyadic_outward(imp_pg_hmrv, "lower"),
        "r_low_min_scalar_lb": CU.arb_to_dyadic_lower(pg_gg["rlow"]["min_scalar_lb"]),
        "t2_min_scalar_lb": CU.arb_to_dyadic_lower(pg_gg["t2"]["min_scalar_lb"]),
        "t3_min_scalar_lb": CU.arb_to_dyadic_lower(pg_gg["t3"]["min_scalar_lb"]),
        "t3_band2_eps_max_ub": CU.arb_to_dyadic_upper(pg_gg["t3"]["band2_eps_max_ub"]),
        "large_b_floor_lb": CU.arb_to_dyadic_lower(pg_gg["t3"]["large_b_floor_lb"]),
    }

    pure_hg_beta2_comp = {
        "witness_id": "pure_hgamma_phi_univ_beta2_bound",
        "phi_univ_factored": "(1 - p)^6 * (23*p + 30*p^2 + 395*p^3)",
        "alpha3_exact_rational": "3/4",
        "beta2_M4_log_coeff_exact_rational": "23/3",
        "beta2_M4_log_coeff_float": float(Q(23, 3)),
        "w1_phi84_beta2_M4_log_coeff": "21",
        "improvement_over_w1_phi84_pct_lb": CU.q_to_dyadic_outward(Q(100) * (Q(21) - Q(23, 3)) / Q(21), "lower"),
    }

    controls = _run_offdiag_psd_mutation_controls(rlow_tables, GG_COUPLED_SPECS["coupled_rn_wgc"], rn_gg["phis"], pu_res, off_res)
    sm_pack = _verify_sm_and_violation_controls(gate, w1_data, witnesses, pure_g2_comp)

    out: dict[str, Any] = {
        "schema_version": "wave26-1-w2-coupled-multichannel-sdp-v1",
        "obstruction_found": False,
        "coupled_channels_linked": ["gamma_gamma", "hgamma", "hh", "hpsi"],
        "j_cut": L_CUT,
        "x0_rational": f"{X0_Q.numerator}/{X0_Q.denominator}",
        "all_spin_continuum_certified": True,
        "dual_matrix_psd_witnesses": witnesses,
        "companion_coupled_witnesses": {
            "coupled_gg_hgamma_pure_g2": pure_g2_comp,
            "pure_hgamma_phi_univ_beta2": pure_hg_beta2_comp,
        },
        "offdiag_psd_mutation_controls": controls,
        "sm_1loop_strictly_inside_coupled_sdp": sm_pack["sm_1loop_strictly_inside_coupled_sdp"],
        "sm_violation_control_rejected": sm_pack["sm_violation_control_rejected"],
        "sm_and_cartesian_controls": sm_pack,
        "universal_phi_univ_summary": {
            "factored_formula": "(1 - p)^6 * (23*p + 30*p^2 + 395*p^3)",
            "c0_raw_exact_rational": f"{pu_res['c0_raw_q'].numerator}/{pu_res['c0_raw_q'].denominator}",
            "channels_certified": {
                cname: {
                    "r_low_min_lb": CU.arb_to_dyadic_lower(pu_res["rlow"][cname]["min_lb"]),
                    "t3_compact_0_20_lb": CU.arb_to_dyadic_lower(pu_res["tail"][cname]["raw_0_20_lb"]),
                    "t3_tail_b3_floor_lb": CU.arb_to_dyadic_lower(pu_res["tail"][cname]["b3_t3_tail_lb"]),
                    "t2_b3_floor_lb": CU.arb_to_dyadic_lower(pu_res["tail"][cname]["b3_t2_lb"]),
                }
                for cname in pu_res["rlow"]
            },
        },
        "offdiag_universal_sl2_b4_ub": {
            k: CU.arb_to_dyadic_upper(v) for k, v in off_res["c_sl2_b4_ub"].items()
        },
        "gg_coupled_functional_coefficients_exact": {
            bname: {k: spec[k] for k in ("cg", "cf", "ch", "c0", "cb", "w_hg_q", "alpha3_q")}
            for bname, spec in GG_COUPLED_SPECS.items()
        },
        "elapsed_seconds": round(time.time() - t_start, 3),
    }

    st2, r2 = V.grade_w2(out, gate)
    out["stage_grade"] = st2
    out["stage_failure_reasons"] = r2
    out_path = RESULTS_DIR / "w2_coupled_multichannel_sdp.json"
    out_path.write_text(V.dumps_strict_json(out), encoding="utf-8")

    print(f"=== Stage W2 COMPLETE in {out['elapsed_seconds']}s: grade={st2}, reasons={r2} ===")
    for wid, w in witnesses.items():
        print(
            f"  {wid:36s}: dim={w['max_matrix_block_dim']}, c1={w['c1_tot_float']:.4f}, "
            f"vs A5={w['improvement_over_a5_pct_lb']['float_outward']:.2f}%, "
            f"vs A1c={w['improvement_over_a1c_pct_lb']['float_outward']:.2f}%, "
            f"tail_eps={w['tail_eps_ub']['float_outward']:.4f}"
        )
    print(
        f"  coupled_gg_hgamma_pure_g2          : c1={pure_g2_comp['c1_tot_float']:.4f}, "
        f"vs A5={pure_g2_comp['improvement_over_a5_28p01_pct_lb']['float_outward']:.2f}%, "
        f"vs A1c={pure_g2_comp['improvement_over_a1c_25p944_pct_lb']['float_outward']:.2f}%, "
        f"vs HMRV={pure_g2_comp['improvement_over_hmrv_24p257_pct_lb']['float_outward']:.2f}%"
    )
    assert st2 == "CERTIFIED", f"Stage W2 NOT CERTIFIED: {r2}"


if __name__ == "__main__":
    main()
