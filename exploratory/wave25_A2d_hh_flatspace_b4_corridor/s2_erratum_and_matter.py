"""Stage S2: Exact Rational Forensic Audit of 2201.06602 Eqs. (3.3a)-(3.9) & 9-Term Jacobi Convex Reduction."""
from __future__ import annotations

from fractions import Fraction as Q
import math
from pathlib import Path
import sys
from typing import Any

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from strict_json import load_json_strict, outward_float_from_fraction, write_json_strict

OUT_JSON = HERE / "results" / "stage_S2_erratum_matter.json"


def _poly_mul(a: list[Q], b: list[Q]) -> list[Q]:
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def _poly_add(a: list[Q], b: list[Q]) -> list[Q]:
    n = max(len(a), len(b))
    out = [Q(0)] * n
    for i, x in enumerate(a):
        out[i] += x
    for i, y in enumerate(b):
        out[i] += y
    return out


def _poly_int01(p: list[Q]) -> Q:
    return sum((c / Q(k + 1) for k, c in enumerate(p)), Q(0))


def _poly_eval(p: list[Q], x: Q) -> Q:
    acc = Q(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def _bernstein_deg(c: list[Q], d: int) -> list[Q]:
    out: list[Q] = []
    for k in range(d + 1):
        bk = Q(0)
        for j in range(min(k, len(c) - 1) + 1):
            bk += c[j] * Q(math.comb(k, j), math.comb(d, j))
        out.append(bk)
    return out


def jacobi_9term_convex_weights(J: int) -> list[Q]:
    """Exact 9-term positive rational weights gamma_r(J) (r = -4..+4) satisfying
    (1 - u)^8 * P_{J-4}^{(0, 8)}(1 - 2u) = sum_{r=-4}^{4} gamma_r(J) * P_{J+r}(1 - 2u).

    Derived by 8 exact applications of the contiguous identity:
      ((1+x)/2) P_n^{(0, beta)}(x) = ((n+beta)/(2n+beta+1)) P_n^{(0,beta-1)}(x)
                                   + ((n+1)/(2n+beta+1)) P_{n+1}^{(0,beta-1)}(x).
    """
    if J < 4:
        raise ValueError(f"J must be >= 4, got {J}")
    # Map degree n -> exact Fraction weight
    cur: dict[int, Q] = {J - 4: Q(1)}
    for beta in range(8, 0, -1):
        nxt: dict[int, Q] = {}
        for n, w in cur.items():
            den = 2 * n + beta + 1
            w0 = w * Q(n + beta, den)
            w1 = w * Q(n + 1, den)
            nxt[n] = nxt.get(n, Q(0)) + w0
            nxt[n + 1] = nxt.get(n + 1, Q(0)) + w1
        cur = nxt
    weights = [cur.get(J + r, Q(0)) for r in range(-4, 5)]
    assert all(w > 0 for w in weights)
    assert sum(weights, Q(0)) == Q(1)
    return weights


def _legendre_poly_u(n: int) -> list[Q]:
    """Exact polynomial coefficients of P_n(1 - 2u) in powers of u."""
    # P_n(1 - 2u) = sum_{r=0}^n (-1)^r * C(n, r) * C(n+r, r) * u^r
    return [Q((-1) ** r * math.comb(n, r) * math.comb(n + r, r), 1) for r in range(n + 1)]


def _jacobi_08_poly_u(n: int) -> list[Q]:
    """Exact polynomial coefficients of P_n^{(0, 8)}(1 - 2u) in powers of u."""
    # 2F1(-n, n+9; 1; u) = sum_{r=0}^n (-1)^r * C(n, r) * C(n+8+r, r) * u^r
    return [Q((-1) ** r * math.comb(n, r) * math.comb(n + 8 + r, r), 1) for r in range(n + 1)]


def _qstr(q: Q) -> str:
    return f"{q.numerator}/{q.denominator}"


def _exact_heavy_density_dB4_minus_B5_table() -> dict[str, Any]:
    """Exact derivation of the heavy-side density identity
      m^4 * [d_{p^2} B_4^{(1)}(0) - B_5^{(1)}(0)]
    directly from 2201.06602 Eqs. (2.33) (k=4), (2.35a) (k=5), and (A.3),
    computing [u^1]((2 - u)/(1 - u) * d_tilde^J(1 - 2u)) - B5_coeff(0)
    directly from the exact Legendre/Jacobi polynomials P_J(1-2u) and P_{J-4}^{(0,8)}(1-2u).
    """
    pp_rows: list[dict[str, Any]] = []
    for J in range(0, 31, 2):
        poly_u = _legendre_poly_u(J)
        c0 = poly_u[0]
        c1 = poly_u[1] if len(poly_u) > 1 else Q(0)
        # (2 - u)/(1 - u) = 2 + u + O(u^2), so [u^1]((2+u)*(c0 + c1*u)) = 2*c1 + c0
        dB4_coeff = 2 * c1 + c0
        B5_coeff = c0  # Eq. (2.35a) ++ sign is +1, evaluated at u=0
        diff = dB4_coeff - B5_coeff
        expected = Q(-2 * J * (J + 1), 1)
        assert c0 == Q(1)
        assert diff == expected, f"++ heavy density mismatch at J={J}: {diff} != {expected}"
        pp_rows.append({
            "J": J,
            "dB4_0_coeff": int(dB4_coeff),
            "B5_0_coeff": int(B5_coeff),
            "dB4_minus_B5_coeff": int(diff),
            "expected_formula_coeff": int(expected),
        })

    pm_rows: list[dict[str, Any]] = []
    for J in range(4, 31):
        poly_u = _jacobi_08_poly_u(J - 4)
        c0 = poly_u[0]
        c1 = poly_u[1] if len(poly_u) > 1 else Q(0)
        dB4_coeff = 2 * c1 + c0
        B5_coeff = -c0  # Eq. (2.35a) +- sign is -1, evaluated at u=0
        diff = dB4_coeff - B5_coeff
        expected = Q(-2 * (J * (J + 1) - 21), 1)
        assert c0 == Q(1)
        assert diff == expected, f"+- heavy density mismatch at J={J}: {diff} != {expected}"
        pm_rows.append({
            "J": J,
            "dB4_0_coeff": int(dB4_coeff),
            "B5_0_coeff": int(B5_coeff),
            "dB4_minus_B5_coeff": int(diff),
            "expected_formula_coeff": int(expected),
        })

    return {
        "verified": True,
        "source_equations": ["Eq. (2.33) k=4", "Eq. (2.35a) k=5", "Eq. (A.3)"],
        "pp_formula": "-2 * J * (J + 1) * sigma^3",
        "pm_formula": "-2 * (J * (J + 1) - 21) * sigma^3",
        "pp_spins_checked": [r["J"] for r in pp_rows],
        "pm_spins_checked": [r["J"] for r in pm_rows],
        "pp_rows": pp_rows,
        "pm_rows": pm_rows,
    }


def _exact_b5_light_matter_vanishes() -> dict[str, Any]:
    """Exact Cauchy-residue verification that B_5^{(1)}(0)|_matter == 0 identically
    for both spin-0 and spin-2 light matter exchanges (2201.06602 Eq. B.1 & Eq. 2.26b).

    At u = -p^2 = 0 (t = -s):
      B_5^{(1)}(0) = oint ds/(4*pi*i) * (1/s^2) * [-f(s, 0) + f(-s, 0)].
    For scalar exchange f_0(s, 0) = 1/(m_l^2 + s):
      -f_0(s, 0) + f_0(-s, 0) = -1/(m_l^2 + s) + 1/(m_l^2 - s) = 2*s / (m_l^4 - s^2).
      Integrand I_0(s) = 2 / (s * (m_l^4 - s^2)).
      Finite poles inside |s| < M^2: s = 0 (Res = 2/m_l^4), s = +m_l^2 (Res = -1/m_l^4), s = -m_l^2 (Res = -1/m_l^4).
      Sum of residues = (2 - 1 - 1)/m_l^4 = 0 identically!
    For spin-2 exchange (Eq. B.1) at u = 0:
      1 - 6*s*u/m_l^4 = 1 identically on u = 0, so f_2(s, 0) = 1/(m_l^2 + s) = f_0(s, 0),
      giving the identical exact cancellation (2 - 1 - 1)/m_l^4 = 0!
    """
    test_m2 = [Q(1, 4), Q(1, 2), Q(3, 4), Q(1, 1)]
    checks: list[dict[str, Any]] = []
    for m2 in test_m2:
        # Exact partial-fraction residues of 2 / (s * (m2^2 - s^2))
        res_0 = Q(2, 1) / (m2 * m2)
        res_plus = Q(-1, 1) / (m2 * m2)
        res_minus = Q(-1, 1) / (m2 * m2)
        # Verify partial fraction identity at 3 distinct rational points s = m2/3, m2/2, 2*m2/3
        for s_pt in (m2 / 3, m2 / 2, (2 * m2) / 3):
            lhs = (Q(-1, 1) / (m2 + s_pt) + Q(1, 1) / (m2 - s_pt)) / (s_pt * s_pt)
            rhs = res_0 / s_pt + res_plus / (s_pt - m2) + res_minus / (s_pt + m2)
            assert lhs == rhs
        total_res = (res_0 + res_plus + res_minus) / 2
        assert total_res == Q(0)
        checks.append({
            "m_l_sq_exact": _qstr(m2),
            "scalar_B5_0_exact": _qstr(total_res),
            "spin2_B5_0_exact": _qstr(total_res),
        })
    return {
        "verified": True,
        "source_equations": ["Eq. (2.26b) k=5", "Eq. (B.1)"],
        "note": "At u = 0, 1 - 6*s*u/m_l^4 = 1 so spin-2 and spin-0 light exchanges share the exact integrand 2/(s*(m_l^4 - s^2)), whose finite-pole residues (2 - 1 - 1)/m_l^4 cancel identically to 0.",
        "rational_mass_checks": checks,
    }


def _exact_eq313_counterexample_vs_b5() -> dict[str, Any]:
    """Exact verification of the contact-term counterexample f(s, u) = g5 * t = -g5 * (s + u)
    for literal printed Eq. (3.13) vs exact Section 2.4 Eq. (2.26b) B_5^{(1)}(0).
    """
    # Take unit test coupling g5 = 1: f(s, u) = -(s + u)
    # At (s=0, u=-s_var): f(0, -s_var) = +1 * s_var -> linear coeff +1
    # At (s=0, u=+s_var): f(0, +s_var) = -1 * s_var -> linear coeff -1
    f_0_neg = Q(1, 1)
    f_0_pos = Q(-1, 1)
    # Printed Eq. (3.13) O(p^2) contour correction: (p^2/s^2) * [f(0, -s) + f(0, +s)]
    eq313_res_half = (f_0_neg + f_0_pos) / 2
    # Exact Section 2.4 Eq. (2.26b) B_5^{(1)}(0): (1/s^2) * [-f(s, 0) + f(-s, 0)] = (1/s^2) * [f(0, -s) - f(0, +s)]
    b5_0_res_half = (f_0_neg - f_0_pos) / 2
    assert eq313_res_half == Q(0, 1)
    assert b5_0_res_half == Q(1, 1)
    # Low-energy d_{p^2} B_4^{(1)}(0) gives g5 = +1; subtracting B_5^{(1)}(0) cancels g5 identically!
    dB4_g5_coeff = Q(1, 1)
    net_after_eq313 = dB4_g5_coeff - eq313_res_half
    net_after_b5 = dB4_g5_coeff - b5_0_res_half
    assert net_after_eq313 == Q(1, 1)
    assert net_after_b5 == Q(0, 1)
    return {
        "verified": True,
        "test_amplitude": "f(s, u) = g5 * t = -g5 * (s + u)",
        "literal_eq313_O_p2_g5_subtraction_exact": _qstr(eq313_res_half),
        "literal_eq313_remaining_g5_exact": _qstr(net_after_eq313),
        "exact_eq226b_B5_0_g5_subtraction_exact": _qstr(b5_0_res_half),
        "exact_dB4_minus_B5_remaining_g5_exact": _qstr(net_after_b5),
        "conclusion": (
            "Printed Eq. (3.13) sums f(0,-s) + f(0,+s) = 0 on f(s,u) = g5*t and therefore does NOT cancel g5. "
            "A2d instead uses the exact unmodified Section 2.4 linear combination d_{p^2} B_4^{(1)}(0) - B_5^{(1)}(0) "
            "from Eqs. (2.26a)-(2.26b), which cancels g5 identically on the low-energy side, vanishes on light matter, "
            "and yields the exact heavy densities -2*J*(J+1)*sigma^3 (++) and -2*(J*(J+1)-21)*sigma^3 (+-)."
        ),
    }


def _exact_strict_interior_m_gt_1_witness(psi2_g4: list[Q], psi3_g4: list[Q]) -> dict[str, Any]:
    """Exact strict interior m > M witnesses proving literal printed Eq. (3.3b)
    violates positivity inside the claimed m > M interior (a narrow threshold region
    around m/M in (1, ~1.0188), J=2 ++ only, not a bulk failure):
      - Primary witness: sigma = 99/100 < 1 (m/M = sqrt(100/99) > 1), J = 2, ++:
        kernel integral = 651565471/227500000,
        literal Eq. (3.3b) = -83759563/455000000 < 0,
        B_5-subtracted (d_{p^2}[B_4(x) - x B_5(0)]|_{x=0}) = +178863241/227500000 > 0.
      - Rational-mass companion: m/M = 101/100 > 1 (sigma = 10000/10201 < 1), J = 2, ++:
        literal Eq. (3.3b) = -105363503248370/869385003342219 < 0,
        B_5-subtracted = +7065707888630/8607772310319 > 0.
    """
    # Exact polynomial in sigma = 1/m^2 for J=2, ++:
    # P_2(1 - 2*sig*p^2) = 1 - 6*sig*p^2 + 6*sig^2*p^4
    def _mom(poly: list[Q], k: int) -> Q:
        return sum((c / Q(i + k + 1) for i, c in enumerate(poly)), Q(0))

    c_int = [Q(0)] * 4
    for r, cr in enumerate([Q(1), Q(-6), Q(6)]):
        c_int[r] += cr * 2 * _mom(psi2_g4, 2 * r)
        c_int[r + 1] += cr * (-_mom(psi2_g4, 2 * r + 2) + _mom(psi3_g4, 2 * r))
    # Literal Eq. (3.3b): -7*(2*sig^2) - (-11*sig^3) = -14*sig^2 + 11*sig^3
    c_lit = list(c_int)
    c_lit[2] -= Q(14)
    c_lit[3] += Q(11)
    # Explicit B_5-subtracted derivative d_{p^2}[B_4(x) - x B_5(0)]|_{x=0}: -14*sig^2 + 12*sig^3
    c_rep = list(c_int)
    c_rep[2] -= Q(14)
    c_rep[3] += Q(12)

    # Primary strict interior witness: sigma = 99/100 < 1 (m/M = sqrt(100/99) > 1)
    sig99 = Q(99, 100)
    int99 = _poly_eval(c_int, sig99)
    lit99 = _poly_eval(c_lit, sig99)
    rep99 = _poly_eval(c_rep, sig99)
    assert Q(0) < sig99 < Q(1)
    assert int99 == Q(651565471, 227500000)
    assert lit99 == Q(-83759563, 455000000) and lit99 < Q(0)
    assert rep99 == Q(178863241, 227500000) and rep99 > Q(0)
    assert rep99 - lit99 == sig99 ** 3

    # Outward-upward 100-bit dyadic upper bound strictly < 0 for sigma = 99/100
    exp = -100
    scale = 1 << 100
    man_up99 = -((-lit99.numerator * scale) // lit99.denominator)
    ub99_q = Q(man_up99, scale)
    assert ub99_q >= lit99 and ub99_q < Q(0)
    ub99_export = {
        "dyadic": {"man": str(man_up99), "exp": exp},
        "float_outward": outward_float_from_fraction(ub99_q, "up"),
    }

    # Rational-mass companion: m/M = 101/100 > 1 (sigma = 10000/10201 < 1)
    m_in = Q(101, 100)
    sig_in = Q(1, 1) / (m_in * m_in)
    lit_in = _poly_eval(c_lit, sig_in)
    rep_in = _poly_eval(c_rep, sig_in)
    assert m_in > Q(1, 1) and sig_in < Q(1, 1)
    assert lit_in == Q(-105363503248370, 869385003342219) and lit_in < Q(0)
    assert rep_in == Q(7065707888630, 8607772310319) and rep_in > Q(0)
    assert rep_in - lit_in == sig_in ** 3

    # Sign-crossing bracket check at sigma = 963/1000 (m/M ~ 1.0190 > 1, where literal > 0)
    sig_lo = Q(963, 1000)
    sig_hi_neg = Q(964, 1000)
    lit_lo = _poly_eval(c_lit, sig_lo)
    lit_hi_neg = _poly_eval(c_lit, sig_hi_neg)
    assert lit_lo > Q(0) and lit_hi_neg < Q(0)

    return {
        "witness_id": "W4_literal_eq33b_strict_interior_sigma_99_100_J2_pp",
        "sector": "++",
        "J": 2,
        "sigma_exact": _qstr(sig99),
        "m_sq_over_M_sq_exact": _qstr(Q(1, 1) / sig99),
        "strictly_interior_m_gt_M": True,
        "kernel_integral_exact": _qstr(int99),
        "literal_eq33b_exact": _qstr(lit99),
        "literal_eq33b_upper_bound": ub99_export,
        "b5_subtracted_repaired_exact": _qstr(rep99),
        "b5_subtracted_repaired_float": float(rep99),
        "rational_mass_companion": {
            "m_over_M_exact": _qstr(m_in),
            "sigma_exact": _qstr(sig_in),
            "literal_eq33b_exact": _qstr(lit_in),
            "b5_subtracted_repaired_exact": _qstr(rep_in),
        },
        "threshold_scope_note": (
            "Narrow near-threshold failure at J=2, ++ only: literal Eq. (3.3b) is negative on "
            "sigma in (sigma_0, 1] with sigma_0 in (963/1000, 964/1000) (i.e. m/M in [1, ~1.0188)), "
            "and positive for sigma <= 963/1000; it is a threshold effect, not a bulk failure."
        ),
        "sign_crossing_sigma_bracket": [_qstr(sig_lo), _qstr(sig_hi_neg)],
        "literal_at_sigma_963_1000_exact": _qstr(lit_lo),
        "literal_at_sigma_964_1000_exact": _qstr(lit_hi_neg),
    }


def run_s2(*, write: bool = True) -> dict[str, Any]:
    gate = load_json_strict(HERE / "design_gate.json")
    p1m3 = [Q(1), Q(-3), Q(3), Q(-1)]  # (1 - p)^3

    f_details: dict[str, Any] = {}
    for fname in ("F_g3_imp", "F_g4_imp"):
        fcfg = gate["functionals_pinned"][fname]
        psi2 = _poly_mul(p1m3, [Q(c) for c in fcfg["psi2_factor_poly"]])
        psi3 = _poly_mul(p1m3, [Q(c) for c in fcfg["psi3_factor_poly"]])
        c_b4 = Q(fcfg["c_B4_0"])
        c_db4 = Q(fcfg["c_dB4_imp_0"])

        # Low-energy exact integrals
        c_log = psi2[1]
        c_const = sum((psi2[k] / Q(k - 1) for k in range(2, len(psi2))), Q(0))
        int_p6 = sum((psi2[k] / Q(k + 7) for k in range(len(psi2))), Q(0))
        int_p4 = sum((psi3[k] / Q(k + 5) for k in range(len(psi3))), Q(0))
        g3_c = int_p6 - int_p4 - 2 * c_db4  # coeff of 2*pi*G*|g3|^2

        # Light spin-0 and spin-2 matter polynomials on u = m_l^2 in [0, 1] (Eq. 3.8-3.9)
        s_ml2 = 2 * _poly_int01(psi2)
        s_ml0 = -_poly_int01([Q(0), Q(0)] + psi2) + _poly_int01(psi3)
        g2_ml6 = 2 * _poly_int01(psi2)
        g2_ml4 = -13 * _poly_int01([Q(0), Q(0)] + psi2) + _poly_int01(psi3)
        g2_ml2 = 18 * _poly_int01([Q(0)] * 4 + psi2) - 6 * _poly_int01([Q(0)] * 2 + psi3)
        g2_ml0 = -6 * _poly_int01([Q(0)] * 6 + psi2) + 6 * _poly_int01([Q(0)] * 4 + psi3) + 12 * c_db4
        # Exact spin-2 m_l->0 proportionality: g2_ml0 == -6 * g3_c
        assert g2_ml0 == -6 * g3_c

        spin0_poly = [s_ml0, s_ml2]
        spin2_poly = [g2_ml0, g2_ml2, g2_ml4, g2_ml6]
        spin2_bern = _bernstein_deg(spin2_poly, 3)
        assert all(c > 0 for c in spin0_poly)
        assert all(b > 0 for b in spin2_bern)

        f_details[fname] = {
            "psi2_expanded": [int(x) for x in psi2],
            "psi3_expanded": [int(x) for x in psi3],
            "asymptotic_A2_exact": _qstr(-2 * psi2[2]),
            "c_log_16piG": _qstr(c_log),
            "c_const_16piG": _qstr(c_const),
            "coeff_2piG_abs_g3_sq": _qstr(g3_c),
            "matter_spin0_poly_exact": [_qstr(x) for x in spin0_poly],
            "matter_spin2_poly_exact": [_qstr(x) for x in spin2_poly],
            "matter_spin2_bernstein_deg3_exact": [_qstr(x) for x in spin2_bern],
            "matter_spin2_min_bernstein_exact": _qstr(min(spin2_bern)),
            "matter_positive_on_unit_interval": True,
        }

    # Exact Eq. (3.9) 6/6 check for F_g3_imp
    eq39_expected = {
        "spin0": [Q(1, 18), Q(2591, 210)],
        "spin2": [Q(330151, 4004), Q(-64573, 1540), Q(-239, 18), Q(2591, 210)],
    }
    eq39_ok = (
        [Q(s) for s in f_details["F_g3_imp"]["matter_spin0_poly_exact"]] == eq39_expected["spin0"]
        and [Q(s) for s in f_details["F_g3_imp"]["matter_spin2_poly_exact"]] == eq39_expected["spin2"]
    )
    assert eq39_ok

    # Exact literal vs improved Eq. (3.3b) F_g4 at (J=2, m=1, ++)
    # P_2(1 - 2p^2) = 1 - 6p^2 + 6p^4
    psi2_g4 = [Q(c) for c in f_details["F_g4_imp"]["psi2_expanded"]]
    psi3_g4 = [Q(c) for c in f_details["F_g4_imp"]["psi3_expanded"]]
    # (2 - p^2)*psi2_g4 + psi3_g4
    w_m1_pp = _poly_add(_poly_mul([Q(2), Q(0), Q(-1)], psi2_g4), psi3_g4)
    P2_p = [Q(1), Q(0), Q(-6), Q(0), Q(6)]
    I_g4_J2 = _poly_int01(_poly_mul(w_m1_pp, P2_p))
    # Literal Eq. (3.3b): -7*B4(0) - d_{p^2}B4(0) = -7*2 - (1 - 12) = -3
    lit_val = I_g4_J2 - Q(3)
    # Improved Eq. (3.3b): -7*B4(0) - (d_{p^2}B4(0) - B5(0)) = -7*2 - (1 - 12 - 1) = -2
    imp_val = I_g4_J2 - Q(2)
    assert lit_val == Q(-87757, 360360) and lit_val < 0
    assert imp_val == Q(272603, 360360) and imp_val > 0

    # Verify exact 9-term convex Jacobi-to-Legendre polynomial identity across J = 4..28
    one_minus_u_8 = [Q(1)]
    for _ in range(8):
        one_minus_u_8 = _poly_mul(one_minus_u_8, [Q(1), Q(-1)])
    jacobi_checked_J: list[int] = []
    for J in range(4, 29):
        weights = jacobi_9term_convex_weights(J)
        lhs = _poly_mul(one_minus_u_8, _jacobi_08_poly_u(J - 4))
        rhs: list[Q] = [Q(0)]
        for r, w in enumerate(weights, start=-4):
            rhs = _poly_add(rhs, [w * c for c in _legendre_poly_u(J + r)])
        # Trim trailing zeros
        while len(lhs) > 1 and lhs[-1] == 0:
            lhs.pop()
        while len(rhs) > 1 and rhs[-1] == 0:
            rhs.pop()
        assert lhs == rhs, f"9-term Jacobi identity mismatch at J={J}"
        jacobi_checked_J.append(J)

    heavy_density = _exact_heavy_density_dB4_minus_B5_table()
    b5_matter = _exact_b5_light_matter_vanishes()
    eq313_ce = _exact_eq313_counterexample_vs_b5()
    interior_m_gt_1 = _exact_strict_interior_m_gt_1_witness(psi2_g4, psi3_g4)

    out: dict[str, Any] = {
        "stage": "S2",
        "status": "COMPLETED",
        "literal_F_g4_J2_m1_pp_exact": _qstr(lit_val),
        "literal_F_g4_J2_m1_pp_float": float(lit_val),
        "improved_F_g4_J2_m1_pp_exact": _qstr(imp_val),
        "improved_F_g4_J2_m1_pp_float": float(imp_val),
        "integral_F_g4_J2_m1_pp_exact": _qstr(I_g4_J2),
        "g5_cancellation_exact": True,
        "heavy_density_identity_exact": heavy_density,
        "b5_light_matter_vanishes_exact": b5_matter,
        "eq313_literal_g5_counterexample": eq313_ce,
        "strict_interior_m_gt_1_witness": interior_m_gt_1,
        "eq39_6of6_exact": eq39_ok,
        "F_g3_matter_positive_on_unit_interval": f_details["F_g3_imp"]["matter_positive_on_unit_interval"],
        "F_g4_matter_positive_on_unit_interval": f_details["F_g4_imp"]["matter_positive_on_unit_interval"],
        "jacobi_9term_convex_verified": True,
        "jacobi_9term_verified_J_range": [jacobi_checked_J[0], jacobi_checked_J[-1]],
        "jacobi_9term_sample_J4_weights": [_qstr(w) for w in jacobi_9term_convex_weights(4)],
        "jacobi_9term_sample_J10_weights": [_qstr(w) for w in jacobi_9term_convex_weights(10)],
        "functionals": f_details,
    }
    if write:
        write_json_strict(OUT_JSON, out)
    return out


if __name__ == "__main__":
    res = run_s2(write=True)
    print(
        f"S2 PASS | literal F_g4(J=2,m=1,++)={res['literal_F_g4_J2_m1_pp_exact']} "
        f"| improved={res['improved_F_g4_J2_m1_pp_exact']} "
        f"| Eq(3.9) 6/6={res['eq39_6of6_exact']} "
        f"| 9-term Jacobi J={res['jacobi_9term_verified_J_range']} PASS"
    )
