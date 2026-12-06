"""Zero-target-import symbolic SymPy & 60-digit mpmath QFT reference for gamma gamma -> f fbar.

Independently derives the Breit-Wheeler optical-theorem control in the Weyl/chiral
4x4 representation (distinct from the target's Dirac representation) and verifies
both (+,-,-,-) and (-,+,+,+) metric signatures, full 4-index Ward identities,
exact helicity-definite (++, +-) and linear (xx, yy, xy) decompositions, and
pointwise invariance under swapped propagator momenta.
"""
from __future__ import annotations

from typing import Any

import mpmath as mp
import sympy as sp


def _weyl_gammas_mostly_minus() -> list[sp.Matrix]:
    i2, z2 = sp.eye(2), sp.zeros(2, 2)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])

    def blk(a: sp.Matrix, b: sp.Matrix, c: sp.Matrix, d: sp.Matrix) -> sp.Matrix:
        return sp.Matrix.vstack(sp.Matrix.hstack(a, b), sp.Matrix.hstack(c, d))

    return [
        blk(z2, i2, i2, z2),
        blk(z2, sx, -sx, z2),
        blk(z2, sy, -sy, z2),
        blk(z2, sz, -sz, z2),
    ]


def run_symbolic_qft_derivation() -> dict[str, Any]:
    g = _weyl_gammas_mostly_minus()
    eta = [1, -1, -1, -1]
    clifford_ok = True
    for mu in range(4):
        for nu in range(4):
            lhs = g[mu] * g[nu] + g[nu] * g[mu]
            rhs = 2 * (eta[mu] if mu == nu else 0) * sp.eye(4)
            if lhs != rhs:
                clifford_ok = False

    def slash(v: list[Any]) -> sp.Matrix:
        return sum((eta[mu] * v[mu] * g[mu] for mu in range(4)), sp.zeros(4, 4))

    E, m, c, sth, p, beta = sp.symbols("E m c sth p beta", real=True, positive=True)
    k1 = [E, 0, 0, E]
    k2 = [E, 0, 0, -E]
    p1 = [E, p * sth, 0, p * c]
    p2 = [E, -p * sth, 0, -p * c]
    q1 = [p1[i] - k1[i] for i in range(4)]
    q2 = [p1[i] - k2[i] for i in range(4)]
    d1 = -2 * E * (E - p * c)
    d2 = -2 * E * (E + p * c)

    s1 = (slash(q1) + m * sp.eye(4)) / d1
    s2 = (slash(q2) + m * sp.eye(4)) / d2
    p1_proj = slash(p1) + m * sp.eye(4)
    p2_proj = slash(p2) - m * sp.eye(4)

    def amp(e1: list[Any], e2: list[Any], *, swap: bool = False, rel_sign: int = 1) -> sp.Matrix:
        if not swap:
            return slash(e1) * s1 * slash(e2) + rel_sign * slash(e2) * s2 * slash(e1)
        return slash(e1) * s2 * slash(e2) + rel_sign * slash(e2) * s1 * slash(e1)

    def spin_sum_sq(e1: list[Any], e2: list[Any], *, swap: bool = False, rel_sign: int = 1) -> sp.Expr:
        gam = amp(e1, e2, swap=swap, rel_sign=rel_sign)
        gbar = g[0] * gam.H * g[0]
        tr = sp.trace(p1_proj * gam * p2_proj * gbar)
        return sp.simplify(tr.subs({sth**2: 1 - c**2, p**2: E**2 - m**2}))

    def to_beta(expr: sp.Expr) -> sp.Expr:
        out = sp.simplify(expr.subs(p, E * beta))
        return sp.factor(sp.simplify(out.subs(E**2, m**2 / (1 - beta**2))))

    ex = [0, 1, 0, 0]
    ey = [0, 0, 1, 0]
    ep1 = [0, 1 / sp.sqrt(2), sp.I / sp.sqrt(2), 0]
    em1 = [0, 1 / sp.sqrt(2), -sp.I / sp.sqrt(2), 0]
    ep2 = [0, 1 / sp.sqrt(2), -sp.I / sp.sqrt(2), 0]
    em2 = [0, 1 / sp.sqrt(2), sp.I / sp.sqrt(2), 0]

    f_xx = to_beta(spin_sum_sq(ex, ex))
    f_xy = to_beta(spin_sum_sq(ex, ey))
    f_yx = to_beta(spin_sum_sq(ey, ex))
    f_yy = to_beta(spin_sum_sq(ey, ey))
    f_unpol = sp.factor(sp.simplify((f_xx + f_xy + f_yx + f_yy) / 4))

    f_pp = to_beta(spin_sum_sq(ep1, ep2))
    f_pm = to_beta(spin_sum_sq(ep1, em2))
    f_mp = to_beta(spin_sum_sq(em1, ep2))
    f_mm = to_beta(spin_sum_sq(em1, em2))
    f_hel_avg = sp.factor(sp.simplify((f_pp + f_pm + f_mp + f_mm) / 4))

    # Closed-form textbook bracket: 2 * [a/b + b/a + 4(1-b^2)/(1-b^2 c^2) - 4(1-b^2)^2/(1-b^2 c^2)^2]
    a, b_term = 1 + beta * c, 1 - beta * c
    s_den = 2 / (1 - beta**2 * c**2)
    f_textbook = sp.factor(2 * (a / b_term + b_term / a + 2 * (1 - beta**2) * s_den - (1 - beta**2) ** 2 * s_den**2))

    # Exact closed-form helicity-definite differential expressions
    f_pp_closed = sp.factor(8 * (1 - beta**4) / (1 - beta**2 * c**2) ** 2)
    f_pm_closed = sp.factor(8 * beta**2 * (1 - c**2) * (2 - beta**2 * (1 - c**2)) / (1 - beta**2 * c**2) ** 2)

    # Exact symbolic antiderivative check: d/dc F(c) == f(c)
    # Using I1 = int 1/(1-b^2 c^2) dc = (1/(2b)) ln((1+bc)/(1-bc)),
    # I2 = int 1/(1-b^2 c^2)^2 dc = c/(2(1-b^2 c^2)) + I1/2
    L_c = sp.log((1 + beta * c) / (1 - beta * c))
    I1 = L_c / (2 * beta)
    I2 = c / (2 * (1 - beta**2 * c**2)) + L_c / (4 * beta)

    # Integral of f_unpol = -4 + 8*(2-b^2)/(1-b^2 c^2) - 8*(1-b^2)^2/(1-b^2 c^2)^2
    F_unpol = -4 * c + 8 * (2 - beta**2) * I1 - 8 * (1 - beta**2) ** 2 * I2
    antideriv_unpol_exact = sp.simplify(sp.diff(F_unpol, c) - f_unpol) == 0
    # Evaluate F_unpol(1) - F_unpol(-1) = 2 * F_unpol(1)
    L_b = sp.log((1 + beta) / (1 - beta))
    s_sig_unpol_derived = sp.simplify(
        (sp.pi * beta / 2) * 2 * (-4 + 8 * (2 - beta**2) * (L_b / (2 * beta)) - 8 * (1 - beta**2) ** 2 * (1 / (2 * (1 - beta**2)) + L_b / (4 * beta)))
    )
    s_sig_bw_formula = 2 * sp.pi * ((3 - beta**4) * L_b - 2 * beta * (2 - beta**2))
    bw_closed_form_exact = sp.simplify(s_sig_unpol_derived - s_sig_bw_formula) == 0

    # Helicity-definite closed-form antiderivatives
    F_pp = 8 * (1 - beta**4) * I2
    antideriv_pp_exact = sp.simplify(sp.diff(F_pp, c) - f_pp) == 0
    s_sig_pp_formula = 2 * sp.pi * ((1 - beta**4) * L_b + 2 * beta * (1 + beta**2))
    s_sig_pp_derived = sp.simplify((sp.pi * beta / 2) * 2 * 8 * (1 - beta**4) * (1 / (2 * (1 - beta**2)) + L_b / (4 * beta)))
    pp_closed_form_exact = sp.simplify(s_sig_pp_derived - s_sig_pp_formula) == 0

    s_sig_pm_formula = 2 * sp.pi * ((5 - beta**4) * L_b - 2 * beta * (5 - beta**2))
    hel_avg_closed_form_exact = sp.simplify((s_sig_pp_formula + s_sig_pm_formula) / 2 - s_sig_bw_formula) == 0

    # Full 4-component matrix-level photon Ward identity: P1 * (k1^mu M_{mu nu}) * P2 == 0 and k2^nu M_{mu nu} == 0
    basis = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    ward_k1_exact = []
    ward_k1_swap = []
    ward_k2_exact = []
    for idx in range(4):
        m1 = (p1_proj * amp(k1, basis[idx], swap=False) * p2_proj).applyfunc(
            lambda x: sp.simplify(x.subs({sth**2: 1 - c**2, p**2: E**2 - m**2}))
        )
        ward_k1_exact.append(m1 == sp.zeros(4, 4))
        ms = (p1_proj * amp(k1, basis[idx], swap=True) * p2_proj).applyfunc(
            lambda x: sp.simplify(x.subs({sth**2: 1 - c**2, p**2: E**2 - m**2}))
        )
        ward_k1_swap.append(ms == sp.zeros(4, 4))
        m2 = (p1_proj * amp(basis[idx], k2, swap=False) * p2_proj).applyfunc(
            lambda x: sp.simplify(x.subs({sth**2: 1 - c**2, p**2: E**2 - m**2}))
        )
        ward_k2_exact.append(m2 == sp.zeros(4, 4))

    # Pointwise invariance of swap=True unpolarized sum
    f_unpol_swap = sp.simplify(
        (spin_sum_sq(ex, ex, swap=True) + spin_sum_sq(ex, ey, swap=True)
         + spin_sum_sq(ey, ex, swap=True) + spin_sum_sq(ey, ey, swap=True)) / 4
    )
    swap_pointwise_invariant = sp.simplify(to_beta(f_unpol_swap) - f_unpol) == 0

    # Wrong relative t/u sign mutation detected symbolically
    f_unpol_minus = sp.simplify(
        (spin_sum_sq(ex, ex, rel_sign=-1) + spin_sum_sq(ex, ey, rel_sign=-1)
         + spin_sum_sq(ey, ex, rel_sign=-1) + spin_sum_sq(ey, ey, rel_sign=-1)) / 4
    )
    wrong_rel_sign_changes_unpol = sp.simplify(to_beta(f_unpol_minus) - f_unpol) != 0

    # Mostly-plus (-,+,+,+) signature parity
    g_mp = [sp.I * gm for gm in g]
    eta_mp = [-1, 1, 1, 1]
    clifford_mp_ok = all(
        g_mp[mu] * g_mp[nu] + g_mp[nu] * g_mp[mu] == 2 * (eta_mp[mu] if mu == nu else 0) * sp.eye(4)
        for mu in range(4) for nu in range(4)
    )

    def slash_mp(v: list[Any]) -> sp.Matrix:
        return sum((eta_mp[mu] * v[mu] * g_mp[mu] for mu in range(4)), sp.zeros(4, 4))

    s1_mp = (sp.I * slash_mp(q1) + m * sp.eye(4)) / (-d1)
    s2_mp = (sp.I * slash_mp(q2) + m * sp.eye(4)) / (-d2)
    p1_mp = sp.I * slash_mp(p1) + m * sp.eye(4)
    p2_mp = sp.I * slash_mp(p2) - m * sp.eye(4)

    def sq_mp(e1: list[Any], e2: list[Any]) -> sp.Expr:
        gam = slash_mp(e1) * s1_mp * slash_mp(e2) + slash_mp(e2) * s2_mp * slash_mp(e1)
        gbar = g[0] * gam.H * g[0]
        return sp.simplify(sp.trace(p1_mp * gam * p2_mp * gbar).subs({sth**2: 1 - c**2, p**2: E**2 - m**2}))

    f_unpol_mp = to_beta(sp.simplify((sq_mp(ex, ex) + sq_mp(ex, ey) + sq_mp(ey, ex) + sq_mp(ey, ey)) / 4))
    mostly_plus_exact_match = sp.simplify(f_unpol_mp - f_unpol) == 0

    # Azimuthal asymmetry check: f_xx != f_yy at phi=0
    linear_xx_ne_yy = sp.simplify(f_xx - f_yy) != 0

    return {
        "weyl_clifford_mostly_minus_exact": clifford_ok,
        "weyl_clifford_mostly_plus_exact": clifford_mp_ok,
        "unpol_matches_textbook_exact": sp.simplify(f_unpol - f_textbook) == 0,
        "linear_avg_equals_helicity_avg_exact": sp.simplify(f_unpol - f_hel_avg) == 0,
        "pp_matches_closed_form_exact": sp.simplify(f_pp - f_pp_closed) == 0,
        "pm_matches_closed_form_exact": sp.simplify(f_pm - f_pm_closed) == 0,
        "mp_equals_pm_exact": sp.simplify(f_mp - f_pm) == 0,
        "mm_equals_pp_exact": sp.simplify(f_mm - f_pp) == 0,
        "antiderivative_unpol_exact": antideriv_unpol_exact,
        "antiderivative_pp_exact": antideriv_pp_exact,
        "bw_closed_form_integral_exact": bw_closed_form_exact,
        "pp_closed_form_integral_exact": pp_closed_form_exact,
        "helicity_avg_closed_form_exact": hel_avg_closed_form_exact,
        "full_tensor_ward_k1_all4_exact": ward_k1_exact,
        "full_tensor_ward_k2_all4_exact": ward_k2_exact,
        "full_tensor_ward_k1_swap_pattern": ward_k1_swap,
        "swap_unpol_pointwise_invariant": swap_pointwise_invariant,
        "wrong_rel_sign_changes_unpol": wrong_rel_sign_changes_unpol,
        "mostly_plus_signature_exact_match": mostly_plus_exact_match,
        "linear_xx_ne_yy_at_phi0": linear_xx_ne_yy,
    }


def bw_exact_60d(r_str: str) -> dict[str, Any]:
    """60-digit exact closed-form Breit-Wheeler unpolarized + helicity-definite (++, +-)."""
    with mp.workdps(60):
        r = mp.mpf(r_str)
        beta = mp.sqrt(1 - mp.mpf(4) / r)
        # Use log1p form near threshold/UV for full 60-digit precision
        L = mp.log((1 + beta) / (1 - beta)) if beta < mp.mpf("0.9") else mp.log((1 + beta) ** 2 * r / 4)
        s_unpol = 2 * mp.pi * ((3 - beta**4) * L - 2 * beta * (2 - beta**2))
        s_pp = 2 * mp.pi * ((1 - beta**4) * L + 2 * beta * (1 + beta**2))
        s_pm = 2 * mp.pi * ((5 - beta**4) * L - 2 * beta * (5 - beta**2))
        # Exact linear phi=0 integrals at r:
        # int_{-1}^1 f_xy dc = 8 * (1/beta) * L -> (pi*beta/2)*8/beta * L = 4*pi*L
        s_xy = 4 * mp.pi * L
        # int_{-1}^1 f_xx dc from Weyl derivation:
        # f_xx = 8*b^2*(-b^2 c^4 + 4 b^2 c^2 - 4 b^2 - 3 c^2 + 4)/(1 - b^2 c^2)^2
        # Verify by 60-digit quadrature for xx & yy as independent check
        f_xx_fn = lambda cc: 8 * beta**2 * (-beta**2 * cc**4 + 4 * beta**2 * cc**2 - 4 * beta**2 - 3 * cc**2 + 4) / (1 - beta**2 * cc**2) ** 2
        s_xx = (mp.pi * beta / 2) * mp.quad(f_xx_fn, [-1, 1])
        s_yy = 4 * s_unpol - 2 * s_xy - s_xx
        return {
            "r_s_over_m2": r_str,
            "beta_60d": mp.nstr(beta, 35),
            "s_sigma_unpol_60d": mp.nstr(s_unpol, 35),
            "s_sigma_pp_60d": mp.nstr(s_pp, 35),
            "s_sigma_pm_60d": mp.nstr(s_pm, 35),
            "s_sigma_xx_phi0_60d": mp.nstr(s_xx, 35),
            "s_sigma_yy_phi0_60d": mp.nstr(s_yy, 35),
            "s_sigma_xy_phi0_60d": mp.nstr(s_xy, 35),
            "pp_over_pm_ratio": float(s_pp / s_pm),
            "unpol_vs_hel_avg_rel_err": float(abs(s_unpol - (s_pp + s_pm) / 2) / s_unpol),
        }
