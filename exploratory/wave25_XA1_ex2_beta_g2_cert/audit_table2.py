"""Stage E1: Rigorous forensic audit of all 5 published functionals in HMRV 2203.08164v2 Table 2 (p. 34, Eq. 3.51).

Certifies all 6 independent failure classes with exact Fraction arithmetic, 50-digit Arb enclosures,
and 40-digit direct finite-l quadrature negative witnesses:
  1. Bug #1 (5/5): Eq. (3.51) literal '+ I_0' sign flip goes massively negative at finite l (requires '-I_0').
  2. Bug #2 (5/5): Published Table 2 entries violate exact psi_p4 = 0 by 11.6x–841.4x the verbatim
     print-rounding bound (not attributable to 4-decimal printing), causing -l^2 divergence on Ig2 at small x.
  3. Bug #3 (5/5): Even after fixing '-I_0' and exact psi_p4 = 0, ALL 5/5 violate exact psi_p2 = mu_1,
     triggering an asymptotic 4*A*D < B^2 negativity valley at large b, l ~ b^2 (explicit 40-digit negative
     witness at theta = pi, l = 3500, x = 2.04e-4: K1 = -7.4945e-7 < 0).
  4. Bug #4 (3/5: pi/2, 5pi/8, 3pi/4): Even after fixing '-I_0' and exact psi_p4 = 0, -P_2(1) < 0 drives
     Ig2(x = 1) to -infinity as -l^2 (explicit l = 200, x = 1 negative witnesses).
  5. Bug #5 (2/5: pi/2, 5pi/8): Already strictly negative at l = 2, x = 1 on Ig2 where I_0(l = 2) == 0 identically!
  6. Bug #6 (1/5: 7pi/8): Strictly negative impact-parameter limit C_inf(123.30) <= -1.544e-11 < 0 (Arb-certified).
Also records exact Eq. (3.54)-(3.55) check and the printed dimensional typo d_3 p^3 / M^2 in Eq. (3.51).
"""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

import mpmath as mp
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

ctx.dps = 50
mp.mp.dps = 40


def _arb_q(q: Q) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def _mp_q(q: Q) -> mp.mpf:
    return mp.mpf(q.numerator) / mp.mpf(q.denominator)


def _mom_q(k: int, power: int) -> Q:
    """Exact int_0^1 (1 - p)^3 p^{k + power} dp = 6 / ((m+1)(m+2)(m+3)(m+4))."""
    m = k + power
    return Q(6, (m + 1) * (m + 2) * (m + 3) * (m + 4))


def _expand_phi_deg3(a1: Q, a2: Q, a3: Q) -> list[Q]:
    """Expand (1 - p)^3 * (a1 p + a2 p^2 + a3 p^3) into monomial coeffs [c_0..c_6]."""
    out = [Q(0)] * 7
    for i, bi in enumerate((Q(1), Q(-3), Q(3), Q(-1))):
        for j, aj in enumerate((Q(0), a1, a2, a3)):
            out[i + j] += bi * aj
    return out


def _exact_I_k_reduction(poly_q: list[Q]) -> tuple[dict[int, Q], dict[int, Q], dict[int, Q]]:
    """Exact recurrence reduction of int_0^1 P(t) J_0(b t) dt into J_0(b), J_1(b), and I_0(b)."""
    deg = len(poly_q) - 1
    # I_k(b) = int_0^1 t^k J_0(b t) dt:
    # I_1 = J_1/b; I_2 = J_1/b + J_0/b^2 - I_0/b^2;
    # I_k = J_1/b + (k-1) J_0/b^2 - (k-1)^2 I_{k-2}/b^2 for k >= 2
    J0: dict[int, dict[int, Q]] = {0: {}, 1: {}}
    J1: dict[int, dict[int, Q]] = {0: {}, 1: {1: Q(1)}}
    I0: dict[int, dict[int, Q]] = {0: {0: Q(1)}, 1: {}}
    for k in range(2, deg + 1):
        j0_k: dict[int, Q] = {2: Q(k - 1)}
        j1_k: dict[int, Q] = {1: Q(1)}
        i0_k: dict[int, Q] = {}
        fac = -Q((k - 1) ** 2)
        for m, v in J0[k - 2].items():
            j0_k[m + 2] = j0_k.get(m + 2, Q(0)) + fac * v
        for m, v in J1[k - 2].items():
            j1_k[m + 2] = j1_k.get(m + 2, Q(0)) + fac * v
        for m, v in I0[k - 2].items():
            i0_k[m + 2] = i0_k.get(m + 2, Q(0)) + fac * v
        J0[k] = {m: v for m, v in j0_k.items() if v != 0}
        J1[k] = {m: v for m, v in j1_k.items() if v != 0}
        I0[k] = {m: v for m, v in i0_k.items() if v != 0}

    cJ0: dict[int, Q] = {}
    cJ1: dict[int, Q] = {}
    cI0: dict[int, Q] = {}
    for k, ck in enumerate(poly_q):
        if ck == 0:
            continue
        for m, v in J0[k].items():
            cJ0[m] = cJ0.get(m, Q(0)) + ck * v
        for m, v in J1[k].items():
            cJ1[m] = cJ1.get(m, Q(0)) + ck * v
        for m, v in I0[k].items():
            cI0[m] = cI0.get(m, Q(0)) + ck * v
    return (
        {m: v for m, v in cJ0.items() if v != 0},
        {m: v for m, v in cJ1.items() if v != 0},
        {m: v for m, v in cI0.items() if v != 0},
    )


def _arb_I0(b: arb) -> arb:
    """Rigorous Arb enclosure of I_0(b) = (1/b) int_0^b J_0(u) du via exact DLMF 11.5.2 Struve K0/K1 expansion."""
    N = 14
    s0 = arb(0)
    s1 = arb(0)
    df2 = arb(1)
    inv_b = arb(1) / b
    inv_b2 = inv_b * inv_b
    p_odd = inv_b
    for k in range(N):
        sign = arb(1) if k % 2 == 0 else arb(-1)
        s0 += sign * df2 * p_odd
        s1 += sign * df2 * arb(2 * k + 1) * p_odd * inv_b
        df2 *= arb((2 * k + 1) ** 2)
        p_odd *= inv_b2
    s0 = s0 + arb(0, (df2 * p_odd).upper())
    s1 = s1 + arb(0, (df2 * arb(2 * N + 1) * p_odd * inv_b).upper())
    return inv_b + b.bessel_j(1) * s0 - b.bessel_j(0) * s1


def _eval_cinf_arb(poly_q: list[Q], b: arb) -> arb:
    cJ0, cJ1, cI0 = _exact_I_k_reduction(poly_q)
    J0, J1 = b.bessel_j(0), b.bessel_j(1)
    I0 = _arb_I0(b)
    tot = arb(0)
    for m, v in cJ0.items():
        tot += _arb_q(v) * J0 / (b ** m)
    for m, v in cJ1.items():
        tot += _arb_q(v) * J1 / (b ** m)
    for m, v in cI0.items():
        tot += _arb_q(v) * I0 / (b ** m)
    return tot


def _eval_poly_mp(poly_q: list[Q], p: mp.mpf) -> mp.mpf:
    s = mp.mpf(0)
    pk = mp.mpf(1)
    for c in poly_q:
        s += _mp_q(c) * pk
        pk *= p
    return s


def _quad_K(phig_q: list[Q], phi0_q: list[Q], l_val: int, x_val: mp.mpf, sgn_i0: int) -> tuple[mp.mpf, mp.mpf]:
    """Direct 40-digit mpmath quadrature of m^4 Lambda[Ig1 + sgn*I01] and m^4 Lambda[Ig2 + sgn*I02]."""
    def f1(p: mp.mpf) -> mp.mpf:
        y = x_val * p * p
        Pl = mp.legendre(l_val, 1 - 2 * y)
        ig1 = (Pl - y) / (1 - y)
        i01 = (l_val * (l_val + 1) * y * y) / (1 - y) - y * (1 - Pl) / ((1 - y) ** 2)
        return _eval_poly_mp(phig_q, p) * ig1 + sgn_i0 * _eval_poly_mp(phi0_q, p) * i01

    def f2(p: mp.mpf) -> mp.mpf:
        y = x_val * p * p
        Jl = mp.jacobi(l_val - 2, 0, 4, 1 - 2 * y)
        ig2 = Jl + y / (1 + y)
        i02 = -(l_val * (l_val + 1) * y * y) / (1 + y) + y * (1 + 7 * y - (1 + y) * Jl) / (1 + y)
        return _eval_poly_mp(phig_q, p) * ig2 + sgn_i0 * _eval_poly_mp(phi0_q, p) * i02

    v1 = mp.quad(f1, [0, 1]) if l_val % 2 == 0 else mp.nan
    v2 = mp.quad(f2, [0, 1])
    return v1, v2


def _arb_int_poly_over_1_plus_p2(poly_q: list[Q]) -> arb:
    """Exact Arb enclosure of int_0^1 P(p) / (1 + p^2) dp via exact algebraic reduction to arctan(1)=pi/4 & ln(2)/2!"""
    # For each monomial p^k: int_0^1 p^k / (1 + p^2) dp:
    # k=0: pi/4; k=1: ln(2)/2; k>=2: I_k = 1/(k-1) - I_{k-2}!
    deg = len(poly_q) - 1
    I = [arb(0)] * (deg + 1)
    I[0] = arb.pi() / arb(4)
    if deg >= 1:
        I[1] = arb(2).log() / arb(2)
    for k in range(2, deg + 1):
        I[k] = arb(1) / arb(k - 1) - I[k - 2]
    tot = arb(0)
    for k, ck in enumerate(poly_q):
        if ck != 0:
            tot += _arb_q(ck) * I[k]
    return tot


def main() -> None:
    t0 = time.perf_counter()
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    table2 = gate["hmrv_table2_verbatim"]
    theta_map = {
        "pi/2": mp.pi / 2,
        "5pi/8": 5 * mp.pi / 8,
        "3pi/4": 3 * mp.pi / 4,
        "7pi/8": 7 * mp.pi / 8,
        "pi": mp.pi,
    }

    rows_out: dict[str, Any] = {}
    sign_flip_neg_count = 0
    psi4_nonzero_count = 0
    psi2_ne_mu1_count = 0
    minus_P2_x1_neg_rays: list[str] = []
    l2_x1_ig2_neg_rays: list[str] = []

    for name in gate["preregistered_rays"]:
        raw = table2[name]
        c1, c2, c3 = Q(raw["c1"]), Q(raw["c2"]), Q(raw["c3"])
        d1, d2, d3 = Q(raw["d1"]), Q(raw["d2"]), Q(raw["d3"])
        th = theta_map[name]

        # Exact Eq. (3.54) & (3.55) checks
        c3_eq354 = -3 * (
            3 * _mp_q(c1) * (4 * mp.sin(th) + 7 * mp.cos(th))
            + _mp_q(c2) * (6 * mp.sin(th) + 7 * mp.cos(th))
            + 420
        ) / (10 * mp.sin(th) + 9 * mp.cos(th))
        c0_eq355 = -(
            _mp_q(c1) * (1179 * mp.cos(th) + 1208 * mp.sin(th))
            - 24 * _mp_q(c2) * (3 * mp.cos(th) + 4 * mp.sin(th))
            + 3780
        ) / (60 * (9 * mp.cos(th) + 10 * mp.sin(th)))

        mu0 = c1 * _mom_q(1, 0) + c2 * _mom_q(2, 0) + c3 * _mom_q(3, 0)
        mu1 = c1 * _mom_q(1, 2) + c2 * _mom_q(2, 2) + c3 * _mom_q(3, 2)
        psi2_pub = d1 * _mom_q(1, 2) + d2 * _mom_q(2, 2) + d3 * _mom_q(3, 2)
        psi4_pub = d1 * _mom_q(1, 4) + d2 * _mom_q(2, 4) + d3 * _mom_q(3, 4)
        psi6_pub = d1 * _mom_q(1, 6) + d2 * _mom_q(2, 6) + d3 * _mom_q(3, 6)

        # Exact d3_ex that restores psi_p4 = 0:
        d3_ex = -(d1 * _mom_q(1, 4) + d2 * _mom_q(2, 4)) / _mom_q(3, 4)
        psi2_ex = d1 * _mom_q(1, 2) + d2 * _mom_q(2, 2) + d3_ex * _mom_q(3, 2)
        psi6_ex = d1 * _mom_q(1, 6) + d2 * _mom_q(2, 6) + d3_ex * _mom_q(3, 6)

        phig_q = _expand_phi_deg3(c1, c2, c3)
        phi0_pub_q = _expand_phi_deg3(d1, d2, d3)
        phi0_ex_q = _expand_phi_deg3(d1, d2, d3_ex)

        # Bug #1: literal printed '+ I_0' at l = 100, x = 0.5
        k1_plus, k2_plus = _quad_K(phig_q, phi0_pub_q, 100, mp.mpf("0.5"), +1)
        k1_minus, k2_minus = _quad_K(phig_q, phi0_pub_q, 100, mp.mpf("0.5"), -1)
        bug1_refuted = bool(k1_plus < 0 and k2_plus < 0)
        if bug1_refuted:
            sign_flip_neg_count += 1

        # Bug #2: psi4_pub != 0, quantitatively compared against exact verbatim print-rounding bound (F07):
        def _half_ulp_q(dec_str: str) -> Q:
            n_dec = len(dec_str.split(".", 1)[1]) if "." in dec_str else 0
            return Q(1, 2 * (10 ** n_dec))

        psi4_print_rb = (
            _half_ulp_q(raw["d1"]) * _mom_q(1, 4)
            + _half_ulp_q(raw["d2"]) * _mom_q(2, 4)
            + _half_ulp_q(raw["d3"]) * _mom_q(3, 4)
        )
        bug2_nonzero = bool(psi4_pub != 0)
        if bug2_nonzero:
            psi4_nonzero_count += 1

        # Bug #3: psi2_ex != mu1 (even after exact psi4 = 0!)
        delta_psi2_mu1 = psi2_ex - mu1
        bug3_mismatch = bool(delta_psi2_mu1 != 0)
        if bug3_mismatch:
            psi2_ne_mu1_count += 1
        c0_lead = Q(3) * c1 - c2
        b_neg_asymptotic = float(abs(c0_lead * psi6_ex) / (delta_psi2_mu1 * delta_psi2_mu1))

        # Bug #4: exact Arb -P_2(1) = +int_0^1 phi0_ex(p) p^4 / (1 + p^2) dp
        p4_phi0_ex = [Q(0)] * 4 + phi0_ex_q
        minus_P2_1_arb = _arb_int_poly_over_1_plus_p2(p4_phi0_ex)
        bug4_neg = bool(minus_P2_1_arb.upper() < arb(0))
        if bug4_neg:
            minus_P2_x1_neg_rays.append(name)

        # Bug #5: exact Arb l = 2, x = 1 Ig2 = int_0^1 phi_g(p) * (1 + p^2/(1 + p^2)) dp (I_0(2) == 0 identically!)
        p2_phig = [Q(0)] * 2 + phig_q
        l2_x1_ig2_arb = _arb_q(mu0) + _arb_int_poly_over_1_plus_p2(p2_phig)
        bug5_neg = bool(l2_x1_ig2_arb.upper() < arb(0))
        if bug5_neg:
            l2_x1_ig2_neg_rays.append(name)

        # Direct finite-l witnesses for Bugs #3 & #4 where applicable
        extra_witness: dict[str, Any] = {}
        if bug4_neg:
            _, k2_200_x1 = _quad_K(phig_q, phi0_ex_q, 200, mp.mpf(1), -1)
            extra_witness["l200_x1_ig2_after_sign_psi4_fix"] = float(k2_200_x1)
        if name in ("7pi/8", "pi"):
            # Explicit 40-digit direct quadrature witness of Bug #3 (4AD < B^2 valley at b=100, l=3500)!
            l_wit = 3500
            x_wit = mp.mpf(100) ** 2 / (4 * (mp.mpf(l_wit) + mp.mpf("0.5")) ** 2)
            k1_wit, k2_wit = _quad_K(phig_q, phi0_ex_q, l_wit, x_wit, -1)
            extra_witness["bug3_direct_witness"] = {
                "l": l_wit,
                "b": 100.0,
                "x": float(x_wit),
                "K1_after_sign_and_psi4_fix": float(k1_wit),
                "K2_after_sign_and_psi4_fix": float(k2_wit),
                "strictly_negative_K1": bool(k1_wit < 0),
            }
        if name == "7pi/8":
            # Bug #6: Arb-certified strictly negative C_inf(b) witness at b = 123.30!
            b_wit = arb(1233) / arb(10)
            cinf_wit = _eval_cinf_arb(phig_q, b_wit)
            extra_witness["bug6_cinf_witness"] = {
                "b": "1233/10",
                "cinf_mid": float(cinf_wit.mid()),
                "cinf_upper": float(cinf_wit.upper()),
                "certified_strictly_negative": bool(cinf_wit.upper() < arb(0)),
            }

        rows_out[name] = {
            "c3_eq354_residual": float(_mp_q(c3) - c3_eq354),
            "c0_eq355": float(c0_eq355),
            "mu0_exact": str(mu0),
            "mu1_exact": str(mu1),
            "lead_3c1_minus_c2": str(c0_lead),
            "bug1_literal_plus_I0_l100_x0p5": {
                "K1_plus": float(k1_plus),
                "K2_plus": float(k2_plus),
                "K1_minus": float(k1_minus),
                "K2_minus": float(k2_minus),
                "refuted_both_channels": bug1_refuted,
            },
            "bug2_psi4_rounding": {
                "psi4_published_exact": str(psi4_pub),
                "psi4_published_float": float(psi4_pub),
                "psi4_print_rounding_bound_exact": str(psi4_print_rb),
                "psi4_print_rounding_bound_float": float(psi4_print_rb),
                "psi4_over_print_rounding_bound": float(abs(psi4_pub) / psi4_print_rb),
                "exceeds_print_rounding_bound": bool(abs(psi4_pub) > psi4_print_rb),
                "d3_published": str(d3),
                "d3_exact_for_psi4_zero": float(d3_ex),
                "nonzero": bug2_nonzero,
            },
            "bug3_psi2_ne_mu1": {
                "psi2_after_psi4_fix_float": float(psi2_ex),
                "mu1_float": float(mu1),
                "psi2_minus_mu1_exact": str(delta_psi2_mu1),
                "psi2_minus_mu1_float": float(delta_psi2_mu1),
                "psi6_after_psi4_fix_float": float(psi6_ex),
                "asymptotic_b_neg_threshold": b_neg_asymptotic,
                "violated": bug3_mismatch,
            },
            "bug4_minus_P2_at_x1": {
                "minus_P2_1_mid": float(minus_P2_1_arb.mid()),
                "minus_P2_1_upper": float(minus_P2_1_arb.upper()),
                "certified_strictly_negative": bug4_neg,
            },
            "bug5_l2_x1_ig2_I0_vanishes": {
                "K2_l2_x1_mid": float(l2_x1_ig2_arb.mid()),
                "K2_l2_x1_upper": float(l2_x1_ig2_arb.upper()),
                "certified_strictly_negative": bug5_neg,
            },
            "extra_witnesses": extra_witness,
        }

    summary = {
        "all_5_sign_flip_refuted": sign_flip_neg_count == 5,
        "all_5_psi4_rounding_nonzero": psi4_nonzero_count == 5,
        "all_5_psi2_ne_mu1": psi2_ne_mu1_count == 5,
        "pi_direct_finite_l_neg_witness_after_sign_psi4_fix": bool(
            rows_out["pi"]["extra_witnesses"]["bug3_direct_witness"]["strictly_negative_K1"]
        ),
        "three_rays_neg_minusP2_at_x1": sorted(minus_P2_x1_neg_rays) == sorted(["pi/2", "5pi/8", "3pi/4"]),
        "two_rays_l2_x1_ig2_negative": sorted(l2_x1_ig2_neg_rays) == sorted(["pi/2", "5pi/8"]),
        "ray_7pi8_cinf_negative_witness": bool(
            rows_out["7pi/8"]["extra_witnesses"]["bug6_cinf_witness"]["certified_strictly_negative"]
        ),
        "eq351_dimensional_typo_noted": "Eq. (3.51) prints d_3 p^3 / M^2 instead of d_3 p^3 / M^3 (p. 32).",
    }

    out = {
        "stage": "E1_table2_forensic_audit",
        "source": "arXiv:2203.08164v2 Section 3.2.2 Eq. (3.51) & Table 2 (p. 34)",
        "summary": summary,
        "rays": rows_out,
        "elapsed_sec": round(time.perf_counter() - t0, 2),
    }
    out_path = RESULTS / "e1_table2_audit.json"
    out_path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("E1 SUMMARY:", json.dumps(summary, indent=2))
    print(f"WROTE {out_path} in {out['elapsed_sec']}s")


if __name__ == "__main__":
    main()
