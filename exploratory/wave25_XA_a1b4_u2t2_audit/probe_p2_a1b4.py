"""Probe P2: Independent exact SymPy dual-signature audit of @photon A1b-4 (7cf6eea)."""
from __future__ import annotations

import pathlib
import subprocess
import sys
from typing import Any

import numpy as np
import sympy as sp

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parent.parent

if str(AUDIT_DIR) not in sys.path:
    sys.path.insert(0, str(AUDIT_DIR))

import verdict as V  # noqa: E402


def _check_quadratic_eh_kinetic() -> dict[str, Any]:
    """Derive quadratic Einstein-Hilbert kinetic term for g = eta + (2/MP) h in both signatures."""
    MP = sp.Symbol("MP", positive=True)
    t_c, x_c, y_c, z_c, eps = sp.symbols("t_c x_c y_c z_c eps", real=True)
    phi = sp.Function("phi")(t_c, z_c)
    coords = [t_c, x_c, y_c, z_c]
    out: dict[str, Any] = {}

    for sig_name, diag in (("mostly_plus", [-1, 1, 1, 1]), ("mostly_minus", [1, -1, -1, -1])):
        g = sp.diag(*diag)
        h12 = eps * (2 / MP) * phi / sp.sqrt(2)
        g[1, 2] = h12
        g[2, 1] = h12
        ginv = g.inv()
        sqrt_mg = sp.series(sp.sqrt(-g.det()), eps, 0, 3).removeO()

        gam = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
        for r in range(4):
            for m in range(4):
                for n in range(4):
                    val = sp.Integer(0)
                    for l in range(4):
                        if ginv[r, l] != 0:
                            val += sp.Rational(1, 2) * ginv[r, l] * (
                                sp.diff(g[l, n], coords[m])
                                + sp.diff(g[l, m], coords[n])
                                - sp.diff(g[m, n], coords[l])
                            )
                    gam[r][m][n] = sp.series(val, eps, 0, 3).removeO()

        ric = [[sp.Integer(0) for _ in range(4)] for _ in range(4)]
        for s_i in range(4):
            for n_i in range(4):
                val = sp.Integer(0)
                for r in range(4):
                    val += sp.diff(gam[r][n_i][s_i], coords[r]) - sp.diff(gam[r][r][s_i], coords[n_i])
                    for l in range(4):
                        val += gam[r][r][l] * gam[l][n_i][s_i] - gam[r][n_i][l] * gam[l][r][s_i]
                ric[s_i][n_i] = sp.series(val, eps, 0, 3).removeO()

        r_scal = sum(ginv[i, j] * ric[i][j] for i in range(4) for j in range(4) if ginv[i, j] != 0)
        l_eh = sp.series((MP**2 / 2) * sqrt_mg * r_scal, eps, 0, 3).removeO()
        l_eh_2 = sp.expand(l_eh.coeff(eps, 2)).subs({
            phi * sp.diff(phi, t_c, 2): -sp.diff(phi, t_c) ** 2,
            phi * sp.diff(phi, z_c, 2): -sp.diff(phi, z_c) ** 2,
        })
        l_eh_2 = sp.expand(l_eh_2)
        c_dt2 = sp.simplify(l_eh_2.coeff(sp.diff(phi, t_c) ** 2))
        c_dz2 = sp.simplify(l_eh_2.coeff(sp.diff(phi, z_c) ** 2))
        r0102 = sp.series(
            g[0, 0] * (sp.diff(gam[0][2][1], coords[0]) - sp.diff(gam[0][0][1], coords[2])),
            eps, 0, 2,
        ).removeO().coeff(eps, 1)
        out[sig_name] = {
            "metric_diag": diag,
            "kinetic_dt_phi_sq_coeff": str(c_dt2),
            "kinetic_dz_phi_sq_coeff": str(c_dz2),
            "canonical_positive_kinetic_with_plus_R_Wald": bool(c_dt2 == sp.Rational(1, 2) and c_dz2 == -sp.Rational(1, 2)),
            "linearized_R0102_Wald": str(sp.simplify(r0102)),
        }
    return out


def _hmrv_contour_and_sum_rules() -> dict[str, Any]:
    """Exact symbolic re-derivation of HMRV Eq. (2.12) -> (2.13) -> (2.15) -> (3.5)."""
    s, sp_, u, MP, beta, g2, g3, f2, f3, h3 = sp.symbols("s sp u MP beta g2 g3 f2 f3 h3")
    tp = -sp_ - u

    def hmrv_L(expr: sp.Expr) -> sp.Expr:
        integrand = expr / ((sp_ - s) * sp_ * (sp_ + u))
        return sp.expand(
            sp.simplify(
                sp.residue(integrand, sp_, s)
                + sp.residue(integrand, sp_, 0)
                + sp.residue(integrand, sp_, -u)
            )
        )

    g_s = sp_**3 / (MP**2 * tp * u) + (beta**2 / MP**2) * (4 * sp_ * tp * u - sp.Rational(2, 3) * sp_**3) + g2 * sp_**2 + g3 * sp_**3
    g_t = tp**3 / (MP**2 * sp_ * u) + (beta**2 / MP**2) * (4 * tp * sp_ * u - sp.Rational(2, 3) * tp**3) + g2 * tp**2 + g3 * tp**3
    g_u = u**3 / (MP**2 * sp_ * tp) + (beta**2 / MP**2) * (4 * u * sp_ * tp - sp.Rational(2, 3) * u**3) + g2 * u**2 + g3 * u**3
    f_e = 10 * (beta**2 / MP**2) * sp_ * tp * u + f2 * (sp_**2 + tp**2 + u**2) + f3 * sp_ * tp * u
    h_e = (beta / MP**2) * (sp_**2 + tp**2 + u**2) + h3 * sp_ * tp * u

    gp_s = hmrv_L(g_s)
    gp_t = hmrv_L(g_t)
    gp_u = hmrv_L(g_u)
    fp = hmrv_L(f_e)
    hp = hmrv_L(h_e)

    # Exact Eq. (2.15) targets
    eq215_targets = {
        "gp_s": -1 / (MP**2 * u) + g2 + g3 * (s - u) - sp.Rational(2, 3) * (beta**2 / MP**2) * (s + 5 * u),
        "gp_t": -1 / (MP**2 * u) + g2 - g3 * (s + 2 * u) + sp.Rational(2, 3) * (beta**2 / MP**2) * (s - 4 * u),
        "gp_u": -4 * (beta**2 / MP**2) * u,
        "fp": 2 * f2 - (f3 + 10 * beta**2 / MP**2) * u,
        "hp": 2 * beta / MP**2 - h3 * u,
    }
    eq215_exact = {
        "gp_s": sp.expand(gp_s - eq215_targets["gp_s"]) == 0,
        "gp_t": sp.expand(gp_t - eq215_targets["gp_t"]) == 0,
        "gp_u": sp.expand(gp_u - eq215_targets["gp_u"]) == 0,
        "fp": sp.expand(fp - eq215_targets["fp"]) == 0,
        "hp": sp.expand(hp - eq215_targets["hp"]) == 0,
    }

    # Exact Eq. (3.5) improved sum rules
    g3_tilde = sp.diff(gp_s, s).subs(s, 0)
    ig_from_2_minus_1 = sp.expand(2 * gp_s.subs(s, 0) - gp_t.subs(s, 0))
    ig_from_g3_sub = sp.expand(gp_s.subs(s, 0) + u * g3_tilde)
    i_f = sp.expand(fp.subs(s, 0) / 2)
    i_h = sp.expand(hp.subs(s, 0) / 2)
    i_b2 = sp.expand(-gp_u.subs(s, 0) / 4)

    # Check Riemann-vs-Weyl invariance of I_g (pure local g3 shift +14/3 beta^2/MP^2)
    g_s_riem = g_s + sp.Rational(14, 3) * (beta**2 / MP**2) * sp_**3
    g_t_riem = g_t + sp.Rational(14, 3) * (beta**2 / MP**2) * tp**3
    gp_s_r = hmrv_L(g_s_riem)
    gp_t_r = hmrv_L(g_t_riem)
    ig_riem = sp.expand(2 * gp_s_r.subs(s, 0) - gp_t_r.subs(s, 0))

    return {
        "eq215_all_exact": all(eq215_exact.values()),
        "eq215_checks": eq215_exact,
        "g3_tilde": str(g3_tilde),
        "I_g_exact": str(ig_from_2_minus_1),
        "I_g_matches_g3_subtraction": bool(sp.expand(ig_from_2_minus_1 - ig_from_g3_sub) == 0),
        "I_g_matches_eq35": bool(sp.expand(ig_from_2_minus_1 - (-1 / (MP**2 * u) + g2 - 4 * beta**2 * u / MP**2)) == 0),
        "I_f_matches_eq35": bool(sp.expand(i_f - (f2 - 5 * beta**2 * u / MP**2 - u * f3 / 2)) == 0),
        "I_h_matches_eq35": bool(sp.expand(i_h - (beta / MP**2 - u * h3 / 2)) == 0),
        "I_beta2_matches_eq35": bool(sp.expand(i_b2 - (beta**2 * u / MP**2)) == 0),
        "I_g_invariant_under_Weyl_to_Riemann_shift": bool(sp.expand(ig_riem - ig_from_2_minus_1) == 0),
    }


def _weyl_tensor_symmetries() -> dict[str, bool]:
    """Verify all 4 trace contractions, first Bianchi identity, and off-shell diff invariance of linearized Weyl."""
    eta = sp.diag(-1, 1, 1, 1)
    etai = eta.inv()
    qv = sp.Matrix([sp.Integer(7), sp.Integer(2), sp.Integer(-3), sp.Integer(5)])
    ql = eta * qv

    def make_weyl(hl: sp.Matrix) -> list:
        R = [[[[-(ql[n] * ql[r] * hl[m, s_] + ql[m] * ql[s_] * hl[n, r]
                  - ql[m] * ql[r] * hl[n, s_] - ql[n] * ql[s_] * hl[m, r])
                for s_ in range(4)] for r in range(4)] for n in range(4)] for m in range(4)]
        Ric = [[sum(etai[m, r] * R[m][n][r][s_] for m in range(4) for r in range(4))
                for s_ in range(4)] for n in range(4)]
        Rs = sum(etai[n, s_] * Ric[n][s_] for n in range(4) for s_ in range(4))
        return [[[[R[m][n][r][s_]
                   - sp.Rational(1, 2) * (eta[m, r] * Ric[n][s_] - eta[m, s_] * Ric[n][r]
                                          - eta[n, r] * Ric[m][s_] + eta[n, s_] * Ric[m][r])
                   + sp.Rational(1, 6) * Rs * (eta[m, r] * eta[n, s_] - eta[m, s_] * eta[n, r])
                   for s_ in range(4)] for r in range(4)] for n in range(4)] for m in range(4)]

    # Generic non-traceless symmetric h_{mn}
    h_gen = sp.Matrix([
        [2, 3, -1, 5],
        [3, -4, 7, 2],
        [-1, 7, 6, -3],
        [5, 2, -3, 1],
    ])
    W = make_weyl(h_gen)
    # All 6 pair contractions (m,n), (r,s), (m,r), (m,s), (n,r), (n,s) must vanish
    tr_mr = all(sum(etai[m, r] * W[m][n][r][s_] for m in range(4) for r in range(4)) == 0
                for n in range(4) for s_ in range(4))
    tr_ms = all(sum(etai[m, s_] * W[m][n][r][s_] for m in range(4) for s_ in range(4)) == 0
                for n in range(4) for r in range(4))
    tr_nr = all(sum(etai[n, r] * W[m][n][r][s_] for n in range(4) for r in range(4)) == 0
                for m in range(4) for s_ in range(4))
    tr_ns = all(sum(etai[n, s_] * W[m][n][r][s_] for n in range(4) for s_ in range(4)) == 0
                for m in range(4) for r in range(4))
    bianchi = all(
        W[m][n][r][s_] + W[m][r][s_][n] + W[m][s_][n][r] == 0
        for m in range(4) for n in range(4) for r in range(4) for s_ in range(4)
    )
    pair_sym = all(
        W[m][n][r][s_] == W[r][s_][m][n]
        for m in range(4) for n in range(4) for r in range(4) for s_ in range(4)
    )

    # Off-shell linearized diffeomorphism h_{mn} = q_m xi_n + q_n xi_m with generic xi (q.xi != 0)
    xi_l = sp.Matrix([sp.Integer(11), sp.Integer(-5), sp.Integer(2), sp.Integer(3)])
    h_diff = ql * xi_l.T + xi_l * ql.T
    W_diff = make_weyl(h_diff)
    diff_inv = all(
        W_diff[m][n][r][s_] == 0
        for m in range(4) for n in range(4) for r in range(4) for s_ in range(4)
    )
    return {
        "trace_mr_zero": tr_mr,
        "trace_ms_zero": tr_ms,
        "trace_nr_zero": tr_nr,
        "trace_ns_zero": tr_ns,
        "first_bianchi_zero": bianchi,
        "pair_exchange_symmetric": pair_sym,
        "offshell_diffeomorphism_zero": diff_inv,
    }


def _exact_amplitudes_at_point(
    E_v: sp.Integer,
    c_v: sp.Rational,
    sn_v: sp.Rational,
    eta_diag: list[int],
    weyl_sign: int,
    use_weyl: bool = True,
) -> dict[str, Any]:
    """Exact rational SymPy amplitudes in clean xz-polarization (no phi=pi sign jump)."""
    eta = sp.diag(*eta_diag)
    etai = eta.inv()
    sig = eta_diag[0]  # -1 for (-,+,+,+), +1 for (+,-,-,-)

    k = [
        sp.Matrix([E_v, 0, 0, E_v]),
        sp.Matrix([E_v, 0, 0, -E_v]),
        sp.Matrix([-E_v, -E_v * sn_v, 0, -E_v * c_v]),
        sp.Matrix([-E_v, E_v * sn_v, 0, E_v * c_v]),
    ]

    def pol_clean(th_c: sp.Expr, th_s: sp.Expr, lam: int) -> sp.Matrix:
        e1 = sp.Matrix([0, th_c, 0, -th_s])
        e2 = sp.Matrix([0, 0, 1, 0])
        return (e1 + sp.I * lam * e2) / sp.sqrt(2)

    def get_e(labels: tuple[int, int, int, int]) -> list[sp.Matrix]:
        l1, l2, l3, l4 = labels[0], labels[1], -labels[2], -labels[3]
        return [
            pol_clean(1, 0, l1),
            pol_clean(-1, 0, l2),
            pol_clean(c_v, sn_v, l3).conjugate(),
            pol_clean(-c_v, -sn_v, l4).conjugate(),
        ]

    def dot(a: sp.Matrix, b: sp.Matrix) -> sp.Expr:
        return (a.T * eta * b)[0]

    sv = sig * dot(k[0] + k[1], k[0] + k[1])
    uv = sig * dot(k[0] + k[2], k[0] + k[2])
    tv = sig * dot(k[0] + k[3], k[0] + k[3])

    def F_low(kv: sp.Matrix, ev: sp.Matrix) -> sp.Matrix:
        kl, el = eta * kv, eta * ev
        return -sp.I * (kl * el.T - el * kl.T)

    def W_low(qv: sp.Matrix, hl: sp.Matrix) -> list:
        ql = eta * qv
        R = [[[[weyl_sign * (-(ql[n] * ql[r] * hl[m, s_] + ql[m] * ql[s_] * hl[n, r]
                               - ql[m] * ql[r] * hl[n, s_] - ql[n] * ql[s_] * hl[m, r]))
                for s_ in range(4)] for r in range(4)] for n in range(4)] for m in range(4)]
        if not use_weyl:
            return R
        Ric = [[sum(etai[m, r] * R[m][n][r][s_] for m in range(4) for r in range(4))
                for s_ in range(4)] for n in range(4)]
        Rs = sum(etai[n, s_] * Ric[n][s_] for n in range(4) for s_ in range(4))
        return [[[[R[m][n][r][s_]
                   - sp.Rational(1, 2) * (eta[m, r] * Ric[n][s_] - eta[m, s_] * Ric[n][r]
                                          - eta[n, r] * Ric[m][s_] + eta[n, s_] * Ric[m][r])
                   + sp.Rational(1, 6) * Rs * (eta[m, r] * eta[n, s_] - eta[m, s_] * eta[n, r])
                   for s_ in range(4)] for r in range(4)] for n in range(4)] for m in range(4)]

    def V_min(ka: sp.Matrix, ea: sp.Matrix, kb: sp.Matrix, eb: sp.Matrix) -> sp.Matrix:
        # Exact O(h) variation of -1/4 sqrt(-g) g^{mr} g^{ns} F_{mn} F_{rs} for g = eta + 2 h
        Fa, Fb = F_low(ka, ea), F_low(kb, eb)
        V = sp.zeros(4, 4)
        for a in range(4):
            for b in range(a, 4):
                hl = sp.zeros(4, 4)
                hl[a, b] = hl[b, a] = 1
                trh = (etai * hl).trace()
                val = sp.Rational(1, 2) * (
                    trh * (etai * Fa * etai * Fb).trace()
                    - 2 * (etai * hl * etai * Fa * etai * Fb).trace()
                    - 2 * (etai * Fa * etai * hl * etai * Fb).trace()
                )
                V[a, b] = V[b, a] = val if a == b else val / 2
        return V

    def V_beta(ka: sp.Matrix, ea: sp.Matrix, kb: sp.Matrix, eb: sp.Matrix) -> sp.Matrix:
        Fa_u = etai * F_low(ka, ea) * etai
        Fb_u = etai * F_low(kb, eb) * etai
        qv = -(ka + kb)
        V = sp.zeros(4, 4)
        for a in range(4):
            for b in range(a, 4):
                hl = sp.zeros(4, 4)
                hl[a, b] = hl[b, a] = 1
                W = W_low(qv, hl)
                val = 2 * sum(
                    W[m][n][r][s_] * Fa_u[m, n] * Fb_u[r, s_]
                    for m in range(4) for n in range(4) for r in range(4) for s_ in range(4)
                )
                V[a, b] = V[b, a] = val if a == b else val / 2
        return V

    def prop_c(VA: sp.Matrix, VB: sp.Matrix) -> sp.Expr:
        return (eta * VA * eta * VB).trace() - sp.Rational(1, 2) * (VA * eta).trace() * (VB * eta).trace()

    def amp(labels: tuple[int, int, int, int], order: int) -> sp.Expr:
        ev = get_e(labels)
        tot = sp.Integer(0)
        for (a, b), (c_, d) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
            q = k[a] + k[b]
            q2p = sig * dot(q, q)
            Am, Ab = V_min(k[a], ev[a], k[b], ev[b]), V_beta(k[a], ev[a], k[b], ev[b])
            Bm, Bb = V_min(k[c_], ev[c_], k[d], ev[d]), V_beta(k[c_], ev[c_], k[d], ev[d])
            num = {
                0: prop_c(Am, Bm),
                1: prop_c(Ab, Bm) + prop_c(Am, Bb),
                2: prop_c(Ab, Bb),
            }[order]
            tot += -num / q2p
        return sp.simplify(tot)

    # Check exact vertex Ward identity q_mu V^{mu nu} = 0 for both vertices
    ev_ward = get_e((1, 1, -1, -1))
    q13 = -(k[0] + k[2])
    ql13 = eta * q13
    ward_min_zero = all(
        sp.simplify((ql13.T * V_min(k[0], ev_ward[0], k[2], ev_ward[2]))[j]) == 0
        for j in range(4)
    )
    ward_beta_zero = all(
        sp.simplify((ql13.T * V_beta(k[0], ev_ward[0], k[2], ev_ward[2]))[j]) == 0
        for j in range(4)
    )

    refs = {
        "g_s_min": ((1, 1, -1, -1), 0, sv**3 / (tv * uv)),
        "g_s_b2": ((1, 1, -1, -1), 2, 4 * sv * tv * uv - sp.Rational(2, 3) * sv**3),
        "g_u_min": ((1, -1, 1, -1), 0, uv**3 / (sv * tv)),
        "g_u_b2": ((1, -1, 1, -1), 2, 4 * uv * sv * tv - sp.Rational(2, 3) * uv**3),
        "h_b1": ((1, 1, 1, -1), 1, sv**2 + tv**2 + uv**2),
        "f_b2": ((1, 1, 1, 1), 2, 10 * sv * tv * uv),
    }
    rows: dict[str, Any] = {}
    for name, (labels, order, ref) in refs.items():
        val = amp(labels, order)
        rows[name] = {
            "exact_value": str(val),
            "hmrv_ref": str(ref),
            "signed_ratio": str(sp.simplify(val / ref)),
        }
    return {
        "s": str(sv),
        "t": str(tv),
        "u": str(uv),
        "ward_min_zero": ward_min_zero,
        "ward_beta_zero": ward_beta_zero,
        "amplitudes": rows,
    }


def _audit_target_7cf6eea_double_sign() -> dict[str, Any]:
    """Execute read-only checks directly on 7cf6eea beta_amplitude_map.py in an isolated namespace."""
    src = subprocess.check_output(
        ["git", "show", "7cf6eea:exploratory/wave25_a_hgamma_dispersive/src/beta_amplitude_map.py"],
        cwd=REPO_ROOT,
        text=True,
    )
    ns: dict[str, Any] = {}
    exec(compile(src, "beta_amplitude_map.py", "exec"), ns)

    # 1. Check azimuthal flip pol(pi, 0, lam) vs pol(pi, pi, lam)
    p2 = ns["pol"](np.pi, 0.0, 1)
    p4_at_th0 = ns["pol"](np.pi, np.pi, 1)
    azimuthal_flip_ratio = complex(np.vdot(p4_at_th0, p2) / np.vdot(p2, p2))

    # 2. Check v_min[0,0] vs exact O(h) variation of -1/4 sqrt(-g) F^2 in (+,-,-,-)
    ETA = np.diag([1.0, -1.0, -1.0, -1.0])
    k1 = ns["mom"](5.0, 0.0, 0.0)
    k3 = -ns["mom"](5.0, 0.0, 0.0)
    e1 = ns["pol"](0.0, 0.0, 1)
    e3 = np.conj(ns["pol"](0.0, 0.0, 1))
    vmin_target = ns["v_min"](k1, e1, k3, e3)
    Fa = ns["fstrength"](k1, e1)
    Fb = ns["fstrength"](k3, e3)
    Fb_l = ETA @ Fb @ ETA
    vmin_exact_lagrangian = (Fa @ ETA @ Fb.T + Fb @ ETA @ Fa.T) - 0.5 * ETA * np.einsum("ab,ab->", Fa, Fb_l)
    vmin_ratio = float(np.real(vmin_target[0, 0] / vmin_exact_lagrangian[0, 0]))

    # 3. Signed ratios at phi=0, E=1.0, theta=1.1 (beta_amplitude_map.py)
    E, th, ph = 1.0, 1.1, 0.0
    s, t, u = ns["mandelstam"](E, th, ph)
    signed_target = {}
    for name, (labels, order, ref) in ns["CHECKS"].items():
        val = ns["amplitude"](E, th, ph, ns["label_to_phys"](labels), order)
        rval = ref(s, t, u)
        signed_target[name] = {
            "signed_ratio_real": float(np.real(val / rval)),
            "signed_ratio_imag": float(np.imag(val / rval)),
            "abs_ratio": float(abs(val) / abs(rval)),
        }

    # 4. Show modulus-only blindness: flipping sign of v_beta passes sweep() with ratio = 1.0!
    orig_vb = ns["v_beta"]
    ns["v_beta"] = lambda *a: -orig_vb(*a)
    flipped_sweep = ns["sweep"](Es=(1.0,), thetas=(1.1,), phis=(0.0,))
    flipped_max_err = max(
        max(abs(r["ratio_min"] - 1.0), abs(r["ratio_max"] - 1.0)) for r in flipped_sweep.values()
    )
    ns["v_beta"] = orig_vb

    return {
        "azimuthal_pol_pi_vs_0_ratio_real": float(azimuthal_flip_ratio.real),
        "azimuthal_pol_pi_vs_0_ratio_imag": float(azimuthal_flip_ratio.imag),
        "vmin_target_00": float(np.real(vmin_target[0, 0])),
        "vmin_exact_lagrangian_00": float(np.real(vmin_exact_lagrangian[0, 0])),
        "vmin_target_over_exact_lagrangian": vmin_ratio,
        "signed_target_ratios_at_phi0": signed_target,
        "modulus_blindness_negated_v_beta_max_abs_err": float(flipped_max_err),
    }


def run_p2() -> dict[str, Any]:
    eh_kin = _check_quadratic_eh_kinetic()
    hmrv_rules = _hmrv_contour_and_sum_rules()
    weyl_sym = _weyl_tensor_symmetries()

    # Exact rational Pythagorean kinematic points:
    # Point A: E=5, cos=3/5, sin=4/5 (s=100, t=-80, u=-20)
    # Point B: E=13, cos=5/13, sin=12/13 (s=676, t=-468, u=-208)
    mp_ptA = _exact_amplitudes_at_point(sp.Integer(5), sp.Rational(3, 5), sp.Rational(4, 5), [-1, 1, 1, 1], +1, True)
    mp_ptB = _exact_amplitudes_at_point(sp.Integer(13), sp.Rational(5, 13), sp.Rational(12, 13), [-1, 1, 1, 1], +1, True)

    # Mostly-minus (+,-,-,-) with exact Lagrangian variation:
    # (a) Weinberg Weyl (weyl_sign=-1, physically identical to HMRV's mostly-plus +beta W_Wald F^2)
    mm_weinberg_ptA = _exact_amplitudes_at_point(sp.Integer(5), sp.Rational(3, 5), sp.Rational(4, 5), [1, -1, -1, -1], -1, True)
    # (b) Wald Weyl (weyl_sign=+1, flipping h_b1 to -1 relative to minimal coupling!)
    mm_wald_ptA = _exact_amplitudes_at_point(sp.Integer(5), sp.Rational(3, 5), sp.Rational(4, 5), [1, -1, -1, -1], +1, True)

    # Exact Riemann-vs-Weyl shifts at both Point A and Point B (in mostly-plus HMRV convention)
    riem_ptA = _exact_amplitudes_at_point(sp.Integer(5), sp.Rational(3, 5), sp.Rational(4, 5), [-1, 1, 1, 1], +1, False)
    riem_ptB = _exact_amplitudes_at_point(sp.Integer(13), sp.Rational(5, 13), sp.Rational(12, 13), [-1, 1, 1, 1], +1, False)

    def _riem_shifts(w_row: dict[str, Any], r_row: dict[str, Any]) -> dict[str, str]:
        sv, tv, uv = sp.sympify(w_row["s"]), sp.sympify(w_row["t"]), sp.sympify(w_row["u"])
        dg_s = sp.sympify(r_row["amplitudes"]["g_s_b2"]["exact_value"]) - sp.sympify(w_row["amplitudes"]["g_s_b2"]["exact_value"])
        dg_u = sp.sympify(r_row["amplitudes"]["g_u_b2"]["exact_value"]) - sp.sympify(w_row["amplitudes"]["g_u_b2"]["exact_value"])
        dh = sp.sympify(r_row["amplitudes"]["h_b1"]["exact_value"]) - sp.sympify(w_row["amplitudes"]["h_b1"]["exact_value"])
        df = sp.sympify(r_row["amplitudes"]["f_b2"]["exact_value"]) - sp.sympify(w_row["amplitudes"]["f_b2"]["exact_value"])
        return {
            "delta_g_s_over_s3": str(sp.simplify(dg_s / sv**3)),
            "delta_g_u_over_u3": str(sp.simplify(dg_u / uv**3)),
            "delta_h": str(sp.simplify(dh)),
            "delta_f_over_stu": str(sp.simplify(df / (sv * tv * uv))),
            "f_riem_over_f_weyl": str(sp.simplify(
                sp.sympify(r_row["amplitudes"]["f_b2"]["exact_value"]) / sp.sympify(w_row["amplitudes"]["f_b2"]["exact_value"])
            )),
        }

    target_diag = _audit_target_7cf6eea_double_sign()

    return {
        "probe": "P2_a1b4_dual_signature_action_to_amplitude_audit",
        "status": "COMPLETED",
        "quadratic_eh_kinetic": eh_kin,
        "hmrv_contour_and_sum_rules": hmrv_rules,
        "weyl_tensor_symmetries": weyl_sym,
        "exact_mostly_plus_hmrv": {
            "point_A_E5_c3_5": mp_ptA,
            "point_B_E13_c5_13": mp_ptB,
            "all_12_signed_ratios_equal_plus_1": all(
                r["signed_ratio"] == "1"
                for pt in (mp_ptA, mp_ptB)
                for r in pt["amplitudes"].values()
            ),
        },
        "exact_mostly_minus_signature_comparison": {
            "weinberg_weyl_point_A": mm_weinberg_ptA,
            "wald_weyl_point_A": mm_wald_ptA,
            "weinberg_matches_hmrv_all_plus_1": all(
                r["signed_ratio"] == "1" for r in mm_weinberg_ptA["amplitudes"].values()
            ),
            "wald_flips_h_b1_to_minus_1": mm_wald_ptA["amplitudes"]["h_b1"]["signed_ratio"] == "-1",
        },
        "riemann_vs_weyl_exact_field_redefinition": {
            "point_A": _riem_shifts(mp_ptA, riem_ptA),
            "point_B": _riem_shifts(mp_ptB, riem_ptB),
        },
        "target_7cf6eea_diagnostics": target_diag,
    }


if __name__ == "__main__":
    print(V.dumps_strict_json(run_p2()))
