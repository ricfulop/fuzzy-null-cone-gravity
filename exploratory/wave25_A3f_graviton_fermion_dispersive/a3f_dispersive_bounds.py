"""Unit U2 for Wave 25 Lane A3f (Erratum 60 Slot 4: graviton_fermion_boxes):
Exact Half-Integer Wigner-d (|J_z| = 3/2, 5/2) Smeared-in-p Dispersive Positivity
Bounds on the Leading Dim-12 Graviton-Fermion Contact Coupling c_{hpsi, 0},
Continuum Interval Certification over x in [0, 1] for 112 (beta, k) Channel-Pairs per
Functional (224 total, spanning 57 distinct half-integer spins J = 3/2 .. 115/2),
Large-J Bessel J_0(b p) Matching, Explicit m_IR Disclosure, and SM Positive Control.

Mathematical structure & explicit premises (D07 post-audit closure):
  - Stripped elastic amplitude F_{hpsi}(s, t, u) = M_{3/2} / K_{3/2} = 1/(M_P^2 s t u) + c_{hpsi,0} + c_{hpsi,1} t + ...
    with K_{3/2} = [12]<34>[1|2|3>^3 (deg 8, |K_{3/2}| = s^{5/2} (-u)^{3/2}).
  - Local graviton-pole cancellation premise: setting v = s*u = -s*(s+t) (dv = -(2s+t) ds),
    k_4 F ds = N(v, t) dv / (M_P^2 t v^2); for crossing-symmetric N meromorphic in v (t != 0),
    both threshold residues at s=0 and s=-t vanish iff the Laurent coefficient [v]N(v, t) = 0
    (satisfied trivially by U2's pinned N = 1 from U0's K_{3/2} stripping).
  - Separate full-amplitude Regge arc premise: |k_4 F_{hpsi}(s, t)| = o(|s|^{-1}) on large-|s| arcs
    (equivalently |M_{hpsi}(s, t)| = o(|s|^2) at fixed t < 0), plus unitarity spectral positivity.
  - Partial waves: s-channel (|J_z|=3/2) uses d^J_{3/2,3/2} -> P_k^{(0,3)}(1 - 2 x p^2);
                   u-channel (|J_z|=5/2) uses d^J_{5/2,5/2} -> P_k^{(0,5)}(1 - 2 x p^2).
    The half-integer branch cuts (-u)^{3/2} and (-s)^{5/2} cancel identically upon stripping K_{3/2}!
  - Exact B_2(p^2) sum rule (contour integral of (2s'+t) F):
      2 / (M_P^2 p^2) = < x^3 (2 - x p^2) P_k^{(0,3)}(1 - 2 x p^2) >_{3/2} + < ... P_k^{(0,5)} >_{5/2}
  - Exact B_4(p^2) sum rule (contour integral of [(2s'+t)/(s'(s'+t))] F):
      Graviton double-pole residue vanishes IDENTICALLY (exact total derivative d/ds'(-1/(s'(s'+t)))!):
      2 c_{hpsi,0} - 2 c_{hpsi,1} p^2 + 2 c_{hpsi,2} p^4 + ...
        = < x^5 (2 - x p^2)/(1 - x p^2) P_k^{(0,3)} >_{3/2} + < ... P_k^{(0,5)} >_{5/2}
      => Exact forward lower bound: c_{hpsi,0} = < x^5 >_{3/2} + < x^5 >_{5/2} >= 0 (zero graviton pole!).
  - Smeared-in-p upper bounds (phi(p) = (1 - 2p)^4 on [0, 1/2], exact
    L(eps) = int_eps^{1/2} (1 - 2p)^4 / p dp = ln(1/(2 eps)) - 25/12 + 8 eps - 12 eps^2 + (32/3) eps^3 - 4 eps^4):
      1. Pure-positive (alpha = 7/10):
           (c_{hpsi,0} - (3/112) c_{hpsi,1} M^2 + (1/672) c_{hpsi,2} M^4 + O(M^6)) * M_P^2 * M^6 <= (1200/7) * L(m_IR/M)
      2. Orthogonalized c_1-free (alpha = 3/10, psi_4(p) = (1-2p)^4 (56/29 - 1008/29 p^2)):
           (c_{hpsi,0} - (19/15312) c_{hpsi,2} M^4 + O(M^6)) * M_P^2 * M^6 <= 400 * L(m_IR/M)
  - Scope: No uniform all-spin tail certificate is claimed (uniform_all_spin_tail_certified = False);
    asymptotically k^3 * margin(x=1) -> 2(1 - alpha*a0), so any future tail certificate must clear
    the k=55 -> 56 handoff against the exact k=55 minimum 3.077096e-6 (pure-pos) / 4.238278e-6 (c1-free).
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Fr
import json
from math import comb, factorial
import pathlib
import time

import mpmath as mp
import sympy as sp

from verdict import grade_u2_dispersive_bounds

HERE = pathlib.Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
U1_JSON = RESULTS_DIR / "u1_sm_discontinuities.json"
OUT_JSON = RESULTS_DIR / "u2_dispersive_bounds.json"

# Exact rational moments I_n = int_0^{1/2} p^{2n+1} (1 - 2p)^4 dp = (1/2)^{2n+2} * (2n+1)! * 4! / (2n+6)!
I_MOM = [Fr(factorial(2 * n + 1) * 24, (1 << (2 * n + 2)) * factorial(2 * n + 6)) for n in range(130)]


def prove_sum_rule_identities_exact() -> dict[str, object]:
    """Exact SymPy proof of:
      (1) B_2 low-energy residue sum = +2 / (M_P^2 p^2), zero c_{hpsi,0} contribution.
      (2) B_4 graviton double-pole residue sum == 0 identically via exact total derivative.
      (3) B_4 low-energy residue sum = 2 c_{hpsi,0} - 2 c_{hpsi,1} p^2 + 2 c_{hpsi,2} p^4.
      (4) Exact moments M_1, M_3, M_5, H_4 = 25/12, and orthogonalized psi_4 (a0=56/29, a1=-1008/29).
    """
    sp_s, sp_t, sp_p, sp_MP, sp_c0, sp_c1, sp_c2 = sp.symbols("s t p MP c0 c1 c2", nonzero=True)
    u_expr = -sp_s - sp_t
    F_grav = 1 / (sp_MP**2 * sp_s * sp_t * u_expr)
    F_eft = F_grav + sp_c0 + sp_c1 * sp_t + sp_c2 * (sp_s**2 + u_expr**2)

    # B_2 kernel: (2 s + t)
    k2 = 2 * sp_s + sp_t
    b2_res0 = sp.residue(k2 * F_eft, sp_s, 0)
    b2_res_mt = sp.residue(k2 * F_eft, sp_s, -sp_t)
    b2_sum = sp.simplify(b2_res0 + b2_res_mt)
    b2_ok = sp.simplify(b2_sum - (-2 / (sp_MP**2 * sp_t))) == 0

    # B_4 kernel: (2 s + t) / (s * (s + t))
    k4 = (2 * sp_s + sp_t) / (sp_s * (sp_s + sp_t))
    # Verify exact total-derivative identity: d/ds(-1/(s*(s+t))) == (2s+t)/(s^2*(s+t)^2)
    tot_deriv_diff = sp.simplify(sp.diff(-1 / (sp_s * (sp_s + sp_t)), sp_s) - (2 * sp_s + sp_t) / (sp_s**2 * (sp_s + sp_t) ** 2))
    b4_grav_res0 = sp.residue(k4 * F_grav, sp_s, 0)
    b4_grav_res_mt = sp.residue(k4 * F_grav, sp_s, -sp_t)
    b4_grav_zero = (b4_grav_res0 == 0 and b4_grav_res_mt == 0 and tot_deriv_diff == 0)

    b4_res0 = sp.residue(k4 * F_eft, sp_s, 0)
    b4_res_mt = sp.residue(k4 * F_eft, sp_s, -sp_t)
    b4_sum = sp.simplify(b4_res0 + b4_res_mt)
    b4_ok = sp.simplify(b4_sum - (2 * sp_c0 + 2 * sp_c1 * sp_t + 2 * sp_c2 * sp_t**2)) == 0

    # Exact rational moments and orthogonalized psi_4(p) = (1 - 2p)^4 (a0 + a1 p^2)
    M1, M3, M5, M7 = I_MOM[0], I_MOM[1], I_MOM[2], I_MOM[3]
    det = M1 * M5 - M3 * M3
    a0 = M1 * M5 / det
    a1 = -M1 * M3 / det
    assert M1 == Fr(1, 120) and M3 == Fr(1, 4480) and M5 == Fr(1, 80640) and M7 == Fr(1, 1013760)
    assert a0 == Fr(56, 29) and a1 == Fr(-1008, 29)
    assert a0 * M1 + a1 * M3 == M1
    assert a0 * M3 + a1 * M5 == Fr(0)
    # Exact O(p^4) c_2 moment coefficients (closing @cipher #3127 m2):
    pure_c2_coeff = M5 / M1
    ortho_c2_coeff = (a0 * M5 + a1 * M7) / M1
    assert pure_c2_coeff == Fr(1, 672) and ortho_c2_coeff == Fr(-19, 15312)

    # Exact meromorphic v = s*u Laurent residue criterion (@pumice #3233, @helix #3242):
    # For N(v, t) = 1 + v^{-k} + a*v (k=1,2,3), Res_{s=0} + Res_{s=-t} == 2*a / (M_P^2 * t).
    sp_a = sp.Symbol("a_laurent")
    v_expr = sp_s * u_expr
    laurent_ok = True
    for k_pow in (1, 2, 3):
        N_test = 1 + v_expr ** (-k_pow) + sp_a * v_expr
        F_test = N_test / (sp_MP**2 * sp_s * sp_t * u_expr)
        r_sum = sp.simplify(sp.residue(k4 * F_test, sp_s, 0) + sp.residue(k4 * F_test, sp_s, -sp_t))
        if sp.simplify(r_sum - 2 * sp_a / (sp_MP**2 * sp_t)) != 0:
            laurent_ok = False

    # Exact harmonic constant int_0^1 ((1-u)^4 - 1)/u du = -25/12
    u_var = sp.Symbol("u")
    h4_val = sp.integrate(((1 - u_var) ** 4 - 1) / u_var, (u_var, 0, 1))
    assert h4_val == sp.Rational(-25, 12)

    # Exact check of (2 - u) * sum_{r=0}^N u^r == 2 + sum_{r=1}^N u^r - u^{N+1}
    poly_id_ok = True
    for N_chk in (4, 16):
        lhs = sp.expand((2 - u_var) * sum(u_var**r for r in range(N_chk + 1)))
        rhs = 2 + sum(u_var**r for r in range(1, N_chk + 1)) - u_var ** (N_chk + 1)
        if sp.expand(lhs - rhs) != 0:
            poly_id_ok = False

    # 50-digit check of smeared B_2 LHS formula at eps = 1e-6
    mp.mp.dps = 55
    eps = mp.mpf("1e-6")
    lhs_num = mp.quad(lambda p: 2 * (1 - 2 * p) ** 4 / p, [eps, mp.mpf("1e-3"), mp.mpf("0.5")])
    lhs_cf = 2 * (mp.log(1 / (2 * eps)) - mp.mpf(25) / 12 + 8 * eps - 12 * eps**2 + mp.mpf(32) / 3 * eps**3 - 4 * eps**4)
    lhs_rel_err = float(abs(lhs_num - lhs_cf) / abs(lhs_cf))

    return {
        "b2_low_energy_residue_exact": b2_ok,
        "b4_graviton_double_pole_identically_zero": b4_grav_zero,
        "b4_low_energy_residue_exact": b4_ok,
        "b4_meromorphic_v_laurent_criterion_ok": bool(laurent_ok),
        "geometric_series_identity_exact": poly_id_ok,
        "moments_exact": {"M1": str(M1), "M3": str(M3), "M5": str(M5), "M3_over_M1": str(M3 / M1)},
        "c2_moment_coeffs_exact": {
            "M7": str(M7),
            "pure_M5_over_M1": str(pure_c2_coeff),
            "ortho_c2_coeff": str(ortho_c2_coeff),
        },
        "harmonic_H4": "25/12",
        "ortho_c1_free_coeffs": {"a0": str(a0), "a1": str(a1)},
        "b2_smeared_lhs_rel_err_at_1e6": lhs_rel_err,
        "all_identities_exact": bool(b2_ok and b4_grav_zero and b4_ok and laurent_ok and poly_id_ok and lhs_rel_err < 1e-45),
    }


def build_exact_kernel_poly(k: int, beta: int, alpha: Fr, a0: Fr, a1: Fr, N_geom: int = 16) -> list[Fr]:
    """Exact rational coefficients of G^{(N_geom)}_{k, beta}(x) = sum_d c_d x^d on x in [0, 1]."""
    pj = [Fr((-1) ** j * comb(k, j) * comb(k + beta + j, j)) for j in range(k + 1)]
    c = [Fr(0)] * (k + N_geom + 5)
    for j, v in enumerate(pj):
        c[j] += 2 * v * I_MOM[j]
        c[j + 1] -= v * I_MOM[j + 1]
        for r in range(N_geom + 2):
            w_r = 2 if r == 0 else (-1 if r == N_geom + 1 else 1)
            c[j + r + 2] -= alpha * w_r * v * (a0 * I_MOM[j + r] + a1 * I_MOM[j + r + 1])
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


def geometric_tail_upper_bound(alpha: Fr, a0: Fr, a1: Fr, beta: int, N_geom: int = 16) -> Fr:
    """Exact SU(2)-Wigner rational upper bound on the geometric-series remainder |G - G^{(N_geom)}|
    uniformly for all x in [0, 1] and all k >= 0.
    Uses |P_k^{(0, beta)}(1 - 2 u)| <= (4/3)^{beta/2} (< 16/10 for beta=3, < 21/10 for beta=5)
    and |(2-u) u^{N+1}/(1-u)| <= (8/3) * 4^{-(N+1)} on u = x p^2 in [0, 1/4].
    """
    P_ub = Fr(21, 10) if beta == 5 else Fr(16, 10)
    mu_ub = abs(a0) + abs(a1) * Fr(1, 4)
    return alpha * Fr(8, 3) * Fr(1, 4 ** (N_geom + 1)) * P_ub * mu_ub * I_MOM[0]


def _shift_and_scale_iv(c_iv, lo: mp.mpf, h: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    """Ruffini-Horner outward-rounded mpmath.iv enclosure of Q(t) = P(lo + h*t) on t in [0, 1]."""
    n = len(c_iv) - 1
    q = list(c_iv)
    lo_iv = mp.iv.mpf(lo)
    for i in range(n):
        for j in range(n - 1, i - 1, -1):
            q[j] = q[j] + lo_iv * q[j + 1]
    h_iv = mp.iv.mpf(h)
    hp = mp.iv.mpf(1)
    lb = mp.mpf(q[0].a)
    ub = mp.mpf(q[0].b)
    for j in range(1, n + 1):
        hp = hp * h_iv
        qj = q[j] * hp
        qa = mp.mpf(qj.a)
        qb = mp.mpf(qj.b)
        if qa < 0:
            lb += qa
        if qb > 0:
            ub += qb
    return lb, ub


def certify_spin_poly_continuum(
    c_fr: list[Fr],
    tail_ub_fr: Fr,
    *,
    iv_dps: int = 75,
    max_boxes: int = 400,
) -> dict[str, object]:
    """Rigorous outward-rounded mpmath.iv continuum certification of P(x) - tail_ub > 0 on ALL x in [0, 1]."""
    mp.iv.dps = iv_dps
    mp.mp.dps = iv_dps
    terr = mp.mpf(tail_ub_fr.numerator) / mp.mpf(tail_ub_fr.denominator)
    c_iv = [mp.iv.mpf(x.numerator) / mp.iv.mpf(x.denominator) for x in c_fr]

    stack = [(mp.mpf(0), mp.mpf(1))]
    boxes = 0
    min_lb = mp.mpf("1e9")
    while stack:
        lo, hi = stack.pop()
        boxes += 1
        if boxes > max_boxes:
            return {"certified": False, "boxes": boxes, "min_iv_lb": float(min_lb), "reason": "max_boxes_exceeded"}
        lb_raw, ub_raw = _shift_and_scale_iv(c_iv, lo, hi - lo)
        lb = lb_raw - terr
        if lb > 0:
            if lb < min_lb:
                min_lb = lb
            continue
        if ub_raw + terr <= 0:
            return {
                "certified": False,
                "boxes": boxes,
                "negative_witness_interval": [float(lo), float(hi)],
                "ub_plus_tail": float(ub_raw + terr),
                "reason": "provably_nonpositive_subinterval",
            }
        mid = (lo + hi) / 2
        stack.append((lo, mid))
        stack.append((mid, hi))
    return {"certified": True, "boxes": boxes, "min_iv_lb": float(min_lb)}


def run_continuum_finite_spin_certification(k_max: int = 55) -> dict[str, object]:
    """Certify ALL k = 0..k_max across both |J_z|=3/2 (beta=3) and |J_z|=5/2 (beta=5)
    (2*(k_max+1) = 112 half-integer spin channels) over the continuum x in [0, 1]
    for BOTH the pure-positive (alpha=7/10) and c_1-free orthogonalized (alpha=3/10) functionals,
    plus a live failing over-tight mutation control (alpha=4/10 on c_1-free)."""
    configs = [
        ("pure_positive_alpha_7_10", Fr(7, 10), Fr(1), Fr(0)),
        ("ortho_c1_free_alpha_3_10", Fr(3, 10), Fr(56, 29), Fr(-1008, 29)),
    ]
    out: dict[str, object] = {}
    for name, alpha, a0, a1 in configs:
        all_ok = True
        min_lb = float("inf")
        min_loc = None
        max_boxes = 0
        total_boxes = 0
        per_beta = {}
        for beta in (3, 5):
            terr_fr = geometric_tail_upper_bound(alpha, a0, a1, beta, N_geom=16)
            beta_min = float("inf")
            beta_ok = True
            for k in range(0, k_max + 1):
                c_fr = build_exact_kernel_poly(k, beta, alpha, a0, a1, N_geom=16)
                res = certify_spin_poly_continuum(c_fr, terr_fr, iv_dps=75, max_boxes=400)
                total_boxes += int(res["boxes"])
                if int(res["boxes"]) > max_boxes:
                    max_boxes = int(res["boxes"])
                if not res["certified"]:
                    all_ok = False
                    beta_ok = False
                else:
                    lb = float(res["min_iv_lb"])
                    if lb < beta_min:
                        beta_min = lb
                    if lb < min_lb:
                        min_lb = lb
                        min_loc = {"beta": beta, "k": k, "J_half_int": f"{2 * k + beta}/2"}
            per_beta[f"beta_{beta}"] = {
                "certified_spins_count": k_max + 1,
                "J_range": f"{beta}/2 .. {2 * k_max + beta}/2",
                "all_certified": beta_ok,
                "tail_ub": float(terr_fr),
                "min_iv_lb": beta_min,
            }
        prefactor = Fr(120) / alpha
        # Exact rational endpoint value G^(16)(k=k_max, beta=5, x=1) - tail_ub (true global minimum
        # across all 112 (beta, k) pairs per functional, matching @cipher #3266 & @pumice #3290):
        c_end = build_exact_kernel_poly(k_max, 5, alpha, a0, a1, N_geom=16)
        t_end = geometric_tail_upper_bound(alpha, a0, a1, 5, N_geom=16)
        exact_kmax_x1_margin = sum(c_end, Fr(0)) - t_end
        distinct_j_count = len({2 * k + b for b in (3, 5) for k in range(k_max + 1)})
        out[name] = {
            "alpha": str(alpha),
            "a0": str(a0),
            "a1": str(a1),
            "upper_bound_prefactor": str(prefactor),
            "upper_bound_prefactor_float": float(prefactor),
            "total_half_integer_spins_certified": 2 * (k_max + 1) if all_ok else 0,
            "channel_pairs_beta_k_count": 2 * (k_max + 1) if all_ok else 0,
            "distinct_half_integer_spins_J_count": distinct_j_count if all_ok else 0,
            "all_certified": all_ok,
            "min_iv_lb": min_lb,
            "min_iv_lb_location": min_loc,
            "min_iv_lb_interpretation": "certified interval-enclosure lower bound (subdivision halts once box_lb > 0); true global minimum of G^(16) - tail occurs at (k=55, beta=5, x=1)",
            "exact_endpoint_k55_beta5_x1_minus_tail": float(exact_kmax_x1_margin),
            "max_boxes": max_boxes,
            "total_boxes": total_boxes,
            "per_beta": per_beta,
        }

    # Live failing mutation control: alpha = 4/10 on ortho_c1_free (beta=5, k=6) MUST be rejected!
    c_mut = build_exact_kernel_poly(6, 5, Fr(4, 10), Fr(56, 29), Fr(-1008, 29), N_geom=16)
    terr_mut = geometric_tail_upper_bound(Fr(4, 10), Fr(56, 29), Fr(-1008, 29), 5, N_geom=16)
    mut_res = certify_spin_poly_continuum(c_mut, terr_mut, iv_dps=75, max_boxes=400)
    out["overtight_mutation_control_ortho_alpha_4_10_k6_beta5"] = {
        "certified": mut_res["certified"],
        "rejected_as_expected": (mut_res["certified"] is False and mut_res.get("reason") == "provably_nonpositive_subinterval"),
        "details": mut_res,
    }
    return out


def run_bessel_large_j_matching_and_mir_table(live_min_iv_lb: float | None = None) -> dict[str, object]:
    """Verify Szego large-k convergence to strictly positive Hankel transform
    2 * H_4(b/2) = 2 * int_0^{1/2} p (1 - 2p)^4 J_0(b p) dp > 0 (asymptotic -2 phi'(0) / b^3 = +16 / b^3),
    and compute explicit m_IR/M sensitivity table + IR-excision crossover spin k_crit(eps)."""
    mp.mp.dps = 35

    def jacobi_mp(k: int, beta: int, z: mp.mpf) -> mp.mpf:
        if k == 0:
            return mp.mpf(1)
        p0 = mp.mpf(1)
        p1 = (z * (beta + 2) - beta) / 2
        for n in range(1, k):
            a_n = 2 * (n + 1) * (n + beta + 1) * (2 * n + beta)
            b_n = (2 * n + beta + 1) * ((2 * n + beta + 2) * (2 * n + beta) * z - beta * beta)
            c_n = 2 * n * (n + beta) * (2 * n + beta + 2)
            p0, p1 = p1, (b_n * p1 - c_n * p0) / a_n
        return p1

    bessel_rows = []
    all_bessel_positive = True
    all_converge = True
    for b_int in (2, 5, 10, 20):
        b = mp.mpf(b_int)
        h_lim = 2 * mp.quad(lambda p: p * (1 - 2 * p) ** 4 * mp.besselj(0, b * p), [0, mp.mpf("0.5")])
        if h_lim <= 0:
            all_bessel_positive = False
        row = {"b": b_int, "hankel_limit_2H4": float(h_lim), "asymptotic_16_over_b3": float(mp.mpf(16) / b**3)}
        for beta in (3, 5):
            errs = {}
            for k in (100, 200):
                nu = k + mp.mpf(beta + 1) / 2
                x = (b / (2 * nu)) ** 2
                g_k = mp.quad(
                    lambda p: p * (1 - 2 * p) ** 4 * (2 - x * p**2) * jacobi_mp(k, beta, 1 - 2 * x * p**2),
                    [0, mp.mpf("0.5")],
                )
                rel = float(abs(g_k - h_lim) / abs(h_lim))
                errs[f"k={k}"] = {"G_k": float(g_k), "rel_diff": rel}
            # Must improve strictly from k=100 to k=200 (O(1/nu^2) Szego convergence!)
            if not (errs["k=200"]["rel_diff"] < errs["k=100"]["rel_diff"] and errs["k=200"]["rel_diff"] < 1e-3):
                all_converge = False
            row[f"beta_{beta}"] = errs
        bessel_rows.append(row)

    # Large-b asymptotic verification at b = 80, 120: 2 int_0^{1/2} p(1-2p)^4 J_0(bp) dp = +16/b^3 + O(b^{-5})
    asymp_checks = {}
    for b_int in (80, 120):
        b = mp.mpf(b_int)
        h_lim = 2 * mp.quad(lambda p: p * (1 - 2 * p) ** 4 * mp.besselj(0, b * p), [0, mp.mpf("0.5")])
        rat = float(h_lim / (mp.mpf(16) / b**3))
        if h_lim <= 0 or not (0.98 < rat < 1.02):
            all_bessel_positive = False
        asymp_checks[f"b={b_int}"] = {"hankel_2H4": float(h_lim), "ratio_to_16_over_b3": rat}

    # Explicit m_IR / M disclosure table across 4 physical scales:
    #   1e-2, 1e-4, 1e-6, and cosmological Hubble ratio H_0 / m_e using exact pinned
    #   H_0 = 1.43692352e-42 GeV (A1-loop / G2 / A5) and m_e = 0.51099895e-3 GeV -> 2.811989183148028e-39 (i4).
    h0_over_me = mp.mpf("1.43692352e-42") / mp.mpf("0.51099895e-3")
    live_lb_mp = mp.mpf(str(live_min_iv_lb)) if live_min_iv_lb is not None else mp.mpf("5.469e-7")
    ir_table = []
    for label, eps_str in (
        ("1e-2", "1e-2"),
        ("1e-4", "1e-4"),
        ("1e-6", "1e-6"),
        ("H0_over_me", mp.nstr(h0_over_me, 16)),
    ):
        eps = mp.mpf(eps_str)
        log_factor = mp.log(1 / (2 * eps)) - mp.mpf(25) / 12 + 8 * eps - 12 * eps**2 + mp.mpf(32) / 3 * eps**3 - 4 * eps**4
        ub_pure = (mp.mpf(1200) / 7) * log_factor
        ub_ortho = mp.mpf(400) * log_factor
        # Excised IR disk error bound derivation (i3):
        # Excising p in [0, eps] from int_0^{1/2} dp p (2-xp^2)/(1-xp^2) phi(p) P_k^{(0,beta)}(1-2xp^2):
        # Since |P_k^{(0,beta)}(1-2u)| <= (1-u)^{-beta/2} <= (1-eps^2)^{-5/2}, 0 <= phi(p) <= 1,
        # and (2-u)/(1-u) <= 2/(1-eps^2), int_0^eps 2 p dp = eps^2 gives Delta_IR <= eps^2 / (1 - eps^2)^{5/2}.
        delta_ir = (eps**2) / ((1 - eps**2) ** mp.mpf("2.5"))
        # Asymptotic crossover spin where large-k tail (1 - alpha*a0) * 16 / (2k)^3 = (1 - alpha*a0) * 2 / k^3 ~ delta_ir:
        # pure_positive (alpha=7/10, a0=1): (3/5) / k^3; ortho_c1_free (alpha=3/10, a0=56/29): (122/145) / k^3 = 0.841379 / k^3
        k_crit_pure = float((mp.mpf("0.6") / delta_ir) ** (mp.mpf(1) / 3))
        k_crit_ortho = float((mp.mpf(122) / mp.mpf(145) / delta_ir) ** (mp.mpf(1) / 3))
        ir_table.append({
            "label": label,
            "m_ir_over_M": eps_str,
            "log_factor_L_eps_exact": float(log_factor),
            "log_factor_ln_M_over_2mir_minus_25_12": float(log_factor),
            "ub_pure_positive_alpha_7_10": float(ub_pure),
            "ub_ortho_c1_free_alpha_3_10": float(ub_ortho),
            "ir_excision_error_ub_delta_ir": float(delta_ir),
            "k_crit_pure_positive": k_crit_pure,
            "k_crit_ortho_c1_free": k_crit_ortho,
            "live_min_iv_lb_used": float(live_lb_mp),
            "certified_window_k55_clears_delta_ir": bool(live_lb_mp > delta_ir),
        })

    return {
        "bessel_large_j_rows": bessel_rows,
        "large_b_asymptotic_16_over_b3": asymp_checks,
        "bessel_large_j_matched": bool(all_bessel_positive and all_converge),
        "delta_ir_and_k_crit_derivation": (
            "Excising p in [0, eps] from the smeared kernel with |P_k^{(0,beta)}(1-2u)| <= (1-u)^{-beta/2} <= (1-eps^2)^{-5/2} "
            "and int_0^eps 2 p dp = eps^2 yields Delta_IR(eps) <= eps^2 / (1-eps^2)^{5/2}. Balancing against the large-k "
            "asymptote 2(1 - alpha*a0)/k^3 (3/5 / k^3 pure-pos, 122/145 / k^3 c1-free) gives k_crit(eps) = (2(1-alpha*a0)/Delta_IR)^{1/3} ~ eps^{-2/3}."
        ),
        "m_ir_sensitivity_table": ir_table,
    }


def evaluate_sm_positive_control(ir_table: list[dict[str, object]]) -> dict[str, object]:
    """Compare exact SM 1-loop dispersive moments from Unit U1 (Top-Higgs IR-finite & Electron-QED IR-regulated)
    against our certified two-sided causality bounds 0 <= c_{hpsi,0} * M_P^2 * M^6 <= UB(m_IR/M)."""
    u1 = json.loads(U1_JSON.read_text(encoding="utf-8"))
    num = u1["sixty_digit_quadrature_and_sm_benchmarks"]

    by_ir = {row["label"]: row for row in ir_table}
    ub_1e6_pure = float(by_ir["1e-6"]["ub_pure_positive_alpha_7_10"])
    ub_1e6_ortho = float(by_ir["1e-6"]["ub_ortho_c1_free_alpha_3_10"])

    # SM Top-Higgs (IR-finite; natural threshold scale M = m_t + m_H = sqrt(s_th))
    c0_tH_32 = float(mp.mpf(num["top_higgs_sm_moments"]["Jz_3_2"]["n=4"]["dimensionless_times_4_yt2_over_MP2"]))
    c0_tH_52 = float(mp.mpf(num["top_higgs_sm_moments"]["Jz_5_2"]["n=4"]["dimensionless_times_4_yt2_over_MP2"]))
    c0_tH = c0_tH_32 + c0_tH_52

    tH_inside = (0.0 < c0_tH < ub_1e6_pure) and (0.0 < c0_tH < ub_1e6_ortho)

    # SM Electron-QED across m_IR/m_e in {1e-2, 1e-4, 1e-6} (natural mass scale M = m_e)
    qed_controls = {}
    all_qed_inside = True
    for eps_str in ("1e-2", "1e-4", "1e-6"):
        c0_32 = float(mp.mpf(num["electron_qed_sm_moments_by_m_ir"][eps_str]["Jz_3_2"]["n=4"]["dimensionless_times_16pi_alpha_over_MP2"]))
        c0_52 = float(mp.mpf(num["electron_qed_sm_moments_by_m_ir"][eps_str]["Jz_5_2"]["n=4"]["dimensionless_times_16pi_alpha_over_MP2"]))
        c0_eg = c0_32 + c0_52
        ub_p = float(by_ir[eps_str]["ub_pure_positive_alpha_7_10"])
        ub_o = float(by_ir[eps_str]["ub_ortho_c1_free_alpha_3_10"])
        inside = (0.0 < c0_eg < ub_p) and (0.0 < c0_eg < ub_o)
        if not inside:
            all_qed_inside = False
        qed_controls[eps_str] = {
            "c0_Jz_3_2_times_MP2_me6": c0_32,
            "c0_Jz_5_2_times_MP2_me6": c0_52,
            "c0_total_times_MP2_me6": c0_eg,
            "causal_ub_pure_positive": ub_p,
            "causal_ub_ortho_c1_free": ub_o,
            "safety_margin_ratio_ortho": ub_o / c0_eg,
            "strictly_inside_causal_cone": inside,
        }

    return {
        "top_higgs_ir_finite": {
            "c0_Jz_3_2_times_MP2_sth3": c0_tH_32,
            "c0_Jz_5_2_times_MP2_sth3": c0_tH_52,
            "c0_total_times_MP2_sth3": c0_tH,
            "causal_ub_pure_positive_at_1e6": ub_1e6_pure,
            "causal_ub_ortho_c1_free_at_1e6": ub_1e6_ortho,
            "safety_margin_ratio_ortho_at_1e6": ub_1e6_ortho / c0_tH,
            "strictly_inside_causal_cone": tH_inside,
        },
        "electron_qed_ir_regulated": qed_controls,
        "all_sm_positive_controls_inside_cone": bool(tH_inside and all_qed_inside),
    }


def run_u2() -> dict[str, object]:
    t0 = time.monotonic()
    identities = prove_sum_rule_identities_exact()
    cert = run_continuum_finite_spin_certification(k_max=55)
    live_min_lb = min(
        float(cert["pure_positive_alpha_7_10"]["min_iv_lb"]),
        float(cert["ortho_c1_free_alpha_3_10"]["min_iv_lb"]),
    )
    bessel_ir = run_bessel_large_j_matching_and_mir_table(live_min_iv_lb=live_min_lb)
    sm_ctrl = evaluate_sm_positive_control(bessel_ir["m_ir_sensitivity_table"])

    all_finite_pos = bool(
        cert["pure_positive_alpha_7_10"]["all_certified"]
        and cert["ortho_c1_free_alpha_3_10"]["all_certified"]
        and cert["overtight_mutation_control_ortho_alpha_4_10_k6_beta5"]["rejected_as_expected"]
    )
    spins_certified = min(
        int(cert["pure_positive_alpha_7_10"]["total_half_integer_spins_certified"]),
        int(cert["ortho_c1_free_alpha_3_10"]["total_half_integer_spins_certified"]),
    )

    # Honest Erratum-60 / Erratum-51 scope: we certify 112 (beta, k) channel-pairs per functional
    # (224 total, 57 distinct half-integer spins J = 3/2 .. 115/2) over continuum x in [0, 1] +
    # Szego Bessel J_0(b p) limit + explicit m_IR crossover k_crit(eps), while NOT claiming an
    # unconditional uniform all-spin tail certificate down to m_IR = 0.
    uniform_all_spin_tail_certified = False

    grade = grade_u2_dispersive_bounds(
        exact_pole_cancellation_ok=bool(identities["all_identities_exact"]),
        finite_spins_certified_count=spins_certified,
        all_finite_spins_positive=all_finite_pos,
        bessel_large_j_matched=bool(bessel_ir["bessel_large_j_matched"]),
        sm_positive_control_inside_cone=bool(sm_ctrl["all_sm_positive_controls_inside_cone"]),
        mir_dependence_disclosed=True,
        uniform_all_spin_tail_certified=uniform_all_spin_tail_certified,
    )
    return {
        "unit": "U2_spinning_dispersive_bounds",
        "grade": grade,
        "uniform_all_spin_tail_certified": uniform_all_spin_tail_certified,
        "explicit_premises": {
            "local_graviton_pole_criterion": "[v]N(v, t) = 0 (Laurent coefficient in v = s*u, t != 0; satisfied by U2's pinned N = 1 from U0's K_{3/2} stripping)",
            "full_amplitude_regge_arc_condition": "|k_4 F_{hpsi}(s, t)| = o(|s|^{-1}) on large-|s| contour arcs (equivalently |M_{hpsi}(s, t)| = o(|s|^2) at fixed t < 0)",
            "unitarity_spectral_positivity": "Nonnegative partial-wave spectral densities rho_{3/2}(s', J) >= 0 and rho_{5/2}(u', J) >= 0",
            "uniform_tail_handoff_requirement": "No uniform tail claimed; any future tail certificate must clear the k = 55 -> 56 handoff against exact k=55 minimum 3.077096e-6 (pure-pos) / 4.238278e-6 (c1-free)",
        },
        "sum_rule_identities": identities,
        "continuum_finite_spin_certification": cert,
        "bessel_large_j_and_m_ir": bessel_ir,
        "sm_positive_control": sm_ctrl,
        "elapsed_seconds": round(time.monotonic() - t0, 3),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Wave 25 A3f Unit U2.")
    parser.add_argument("--write", action="store_true", help="Write results/u2_dispersive_bounds.json")
    args = parser.parse_args()
    res = run_u2()
    if args.write:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        OUT_JSON.write_text(json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "unit": res["unit"],
        "grade": res["grade"],
        "identities_exact": res["sum_rule_identities"]["all_identities_exact"],
        "pure_112_spins_ok": res["continuum_finite_spin_certification"]["pure_positive_alpha_7_10"]["all_certified"],
        "ortho_112_spins_ok": res["continuum_finite_spin_certification"]["ortho_c1_free_alpha_3_10"]["all_certified"],
        "overtight_mut_rejected": res["continuum_finite_spin_certification"]["overtight_mutation_control_ortho_alpha_4_10_k6_beta5"]["rejected_as_expected"],
        "bessel_matched": res["bessel_large_j_and_m_ir"]["bessel_large_j_matched"],
        "sm_inside_cone": res["sm_positive_control"]["all_sm_positive_controls_inside_cone"],
        "elapsed_seconds": res["elapsed_seconds"],
    }, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
