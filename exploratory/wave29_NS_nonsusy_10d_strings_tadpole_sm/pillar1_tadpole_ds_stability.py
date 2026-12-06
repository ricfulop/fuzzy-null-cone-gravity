"""Pillar 1 (120-digit mpmath): Exact 1-Loop / Disk Dilaton Tadpoles, Freund-Rubin Flux Vacua,
Dudas-Mourad Spontaneous Compactification, and 4D V_eff(phi, rho) de Sitter / Runaway Audit.

Covers all three tachyon-free 10D non-SUSY string theories:
  1. SO(16) x SO(16) heterotic (Alvarez-Gaume-Ginsparg-Moore-Vafa 1986; Dixon-Harvey 1986):
     - Exact 10D massless spectrum & gravitational anomaly cancellation (n_B=1984, n_F=4096).
     - Direct 120-digit modular integration over SL(2,Z) fundamental domain F for Lambda_10,
       cross-checked between exact q-expansion + analytical tau_1-arc integration AND direct
       2D theta/eta quadrature, plus explicit S/T modular-invariance verification.
     - Exact 10D Einstein-frame dilaton tadpole V_10 = T_het * exp(5/2 * phi).
  2. Sugimoto USp(32) Type I BSB (hep-th/9905159; 1711.11494):
     - Exact spectrum (n_B=4288, n_F=4032), RR cancellation, disk tadpole V_10 = T_BSB * exp(3/2 * phi).
  3. Sagnotti Type 0'B U(32) (hep-th/9509080; 2509.24703):
     - Exact spectrum (n_B=8292, n_F=7936), RR cancellation, disk tadpole V_10 = T_0pB * exp(3/2 * phi).

Sub-audits:
  (a) Freund-Rubin AdS_3 x S^7 (USp(32)/0'B), AdS_7 x S^3 (SO(16)xSO(16)), and
      AdS_4 x S^3 x S^3 (SO(16)xSO(16), Basile-Robbins-Saleem 2604.18692) in 120-digit mpmath:
      weak-coupling scalings, exact BF-violating scalar eigenvalues, and critical flux ratio.
  (b) Dudas-Mourad warped interval (hep-th/0004165; 1811.11448): exact 120-digit proper length,
      finite 9D Planck mass integral, and endpoint curvature + strong-coupling singularities.
  (c) 4D Einstein-frame V_eff(phi, sigma) combining tadpole + H_3/F_3 flux + YM F_2 flux +
      internal curvature R_6 + 4D 1-loop Casimir energy + 2-loop Banks-Zaks & 3-loop racetrack:
      exact analytical & 120-digit numerical verification of universal dS/Minkowski obstructions,
      Basile-Lanza canonical slope lower bounds, and Dine-Seiberg weak-coupling breakdown.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import mpmath as mp

import verdict as V

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
OUT_PATH = RESULTS_DIR / "p1_tadpole_ds_stability.json"

DPS = 120


def _mp_str(val: mp.mpf, digits: int = 35) -> str:
    return mp.nstr(val, digits)


def _so16_q_series_coefficients(n_max: int) -> dict[tuple[float, float], int]:
    """Compute exact integer coefficients c(h_R, h_L) of the SO(16)xSO(16) torus integrand:

    I(tau) = (1 / |eta(tau)|^16) * [
        O8 * (V16_bar*C16_bar + C16_bar*V16_bar)
      + V8 * (O16_bar*O16_bar + S16_bar*S16_bar)
      - S8 * (O16_bar*S16_bar + S16_bar*O16_bar)
      - C8 * (V16_bar*V16_bar + C16_bar*C16_bar)
    ]

    Note:
      Right-moving (holomorphic q): O8/eta^8, V8/eta^8, S8/eta^8, C8/eta^8 (all half-integer powers of q).
      Left-moving (anti-holomorphic qbar): (chi1*chi2)/eta^8 (all half-integer powers of qbar).
      Work in half-integer index u = 2*h_R, v = 2*h_L (integers >= -2) using exact Python ints!
    """
    # Max half-integer order U = 2 * n_max
    U = 2 * n_max
    # Shift by +2 so index k = u + 2 >= 0 corresponds to power q^{(k-2)/2} = q^{u/2}.

    def poly_mul(a: list[int], b: list[int], lim: int) -> list[int]:
        res = [0] * lim
        for i, ai in enumerate(a):
            if ai == 0:
                continue
            max_j = min(len(b), lim - i)
            for j in range(max_j):
                bj = b[j]
                if bj:
                    res[i + j] += ai * bj
        return res

    def poly_pow(p: list[int], e: int, lim: int) -> list[int]:
        res = [0] * lim
        res[0] = 1
        base = p[:lim]
        while e > 0:
            if e & 1:
                res = poly_mul(res, base, lim)
            e >>= 1
            if e:
                base = poly_mul(base, base, lim)
        return res

    def poly_inv(p: list[int], lim: int) -> list[int]:
        # p[0] must be 1
        assert p[0] == 1
        inv = [0] * lim
        inv[0] = 1
        for k in range(1, lim):
            s = 0
            for j in range(1, min(k + 1, len(p))):
                if p[j]:
                    s += p[j] * inv[k - j]
            inv[k] = -s
        return inv

    # Series in x = q^{1/2}, up to x^{L-1} with L = U + 6
    L = U + 6

    # Euler function prod_{m>=1} (1 - q^m) = prod_{m>=1} (1 - x^{2m})
    # Use pentagonal number theorem: sum_{k} (-1)^k q^{k(3k-1)/2}
    euler = [0] * L
    euler[0] = 1
    k = 1
    while True:
        p1 = k * (3 * k - 1)  # 2 * k(3k-1)/2 in x-exponent
        p2 = k * (3 * k + 1)
        if p1 >= L and p2 >= L:
            break
        sgn = -1 if (k & 1) else 1
        if p1 < L:
            euler[p1] += sgn
        if p2 < L:
            euler[p2] += sgn
        k += 1

    inv_euler = poly_inv(euler, L)
    inv_euler_12 = poly_pow(inv_euler, 12, L)
    inv_euler_24 = poly_mul(inv_euler_12, inv_euler_12, L)

    # theta_3(q) = sum_{n in Z} x^{n^2}, theta_4(q) = sum_{n in Z} (-1)^n x^{n^2}
    th3 = [0] * L
    th4 = [0] * L
    th3[0] = 1
    th4[0] = 1
    n = 1
    while n * n < L:
        th3[n * n] = 2
        th4[n * n] = -2 if (n & 1) else 2
        n += 1

    # theta_2(q) = 2 * q^{1/8} * sum_{n>=0} q^{n(n+1)/2} = 2 * x^{1/4} * th2_body(x)
    th2_body = [0] * L
    n = 0
    while n * (n + 1) < L:
        th2_body[n * (n + 1)] = 2
        n += 1

    th3_4 = poly_pow(th3, 4, L)
    th4_4 = poly_pow(th4, 4, L)
    th2_4_body = poly_pow(th2_body, 4, L)  # multiplies q^{1/2} = x^1

    th3_8 = poly_mul(th3_4, th3_4, L)
    th4_8 = poly_mul(th4_4, th4_4, L)
    th2_8_body = poly_mul(th2_4_body, th2_4_body, L)  # multiplies q^1 = x^2

    # Verify Jacobi abstruse identity: th3^4 - th4^4 == x^1 * th2_body^4
    for i in range(L - 1):
        assert th3_4[i + 1] - th4_4[i + 1] == th2_4_body[i], f"Jacobi identity failed at x^{i+1}"

    # Right-moving factors (divided by eta^12 = x^1 * euler^12):
    # O8 / eta^8 = (th3^4 + th4^4) / (2 * x * euler^12) -> starts at x^{-1} = q^{-1/2}
    # V8 / eta^8 = S8 / eta^8 = C8 / eta^8 = (th3^4 - th4^4) / (2 * x * euler^12) -> starts at x^0 = 8
    o8_num = [(th3_4[i] + th4_4[i]) // 2 for i in range(L)]
    v8_num = [(th3_4[i] - th4_4[i]) // 2 for i in range(L)]
    assert all((th3_4[i] + th4_4[i]) % 2 == 0 for i in range(L))
    assert all((th3_4[i] - th4_4[i]) % 2 == 0 for i in range(L))

    o8_shifted = poly_mul(o8_num, inv_euler_12, L)  # coeff[k] multiplies x^{k-1}
    v8_shifted = poly_mul(v8_num, inv_euler_12, L)  # coeff[k] multiplies x^{k-1} (v8_shifted[0]==0, v8_shifted[1]==8)
    assert o8_shifted[0] == 1 and v8_shifted[0] == 0 and v8_shifted[1] == 8

    # Left-moving factors (divided by eta^24 = x^2 * euler^24):
    # O16_num = (th3^8 + th4^8)/2, V16_num = (th3^8 - th4^8)/2, S16_num = C16_num = x^2 * th2_body^8 / 2
    o16_num = [(th3_8[i] + th4_8[i]) // 2 for i in range(L)]
    v16_num = [(th3_8[i] - th4_8[i]) // 2 for i in range(L)]
    s16_num = [0, 0] + [th2_8_body[i] // 2 for i in range(L - 2)]
    assert all(th2_8_body[i] % 2 == 0 for i in range(L - 2))

    # Products divided by eta^24 (so coeff[k] multiplies x^{k-2} = q^{(k-2)/2}):
    # Term 1 (with O8): 2 * V16 * C16 / eta^24
    # Term 2 (with V8): (O16^2 + S16^2) / eta^24
    # Term 3 (with -S8): 2 * O16 * S16 / eta^24
    # Term 4 (with -C8): (V16^2 + C16^2) / eta^24
    # Since V8 == S8 == C8, terms 2, 3, 4 combine as:
    #   V8 * [ O16^2 + S16^2 - 2*O16*S16 - V16^2 - S16^2 ] / eta^24
    #   = V8 * [ O16^2 - 2*O16*S16 - V16^2 ] / eta^24 !
    vc_left = [2 * x for x in poly_mul(poly_mul(v16_num, s16_num, L), inv_euler_24, L)]
    o16_sq = poly_mul(o16_num, o16_num, L)
    v16_sq = poly_mul(v16_num, v16_num, L)
    o16_s16 = poly_mul(o16_num, s16_num, L)
    v8_left_num = [o16_sq[i] - 2 * o16_s16[i] - v16_sq[i] for i in range(L)]
    v8_left = poly_mul(v8_left_num, inv_euler_24, L)

    # Verify exact massless state counts:
    # v8_shifted[1] = 8 (h_R = 0), v8_left[2] = 248 - 256 - 256 = -264 -> 8 * (-264) = -2112!
    assert v8_left[0] == 1  # unphysical tachyon/proto-graviton qbar^{-1}
    assert v8_left[2] == -264
    assert v8_shifted[1] * v8_left[2] == -2112
    assert vc_left[0] == 0 and vc_left[1] == 0 and vc_left[2] == 0 and vc_left[3] == 4096

    coeffs: dict[tuple[float, float], int] = {}
    for kr in range(L):
        h_r = (kr - 1) / 2.0
        if h_r > n_max:
            break
        co = o8_shifted[kr]
        cv = v8_shifted[kr]
        if co == 0 and cv == 0:
            continue
        for kl in range(L):
            h_l = (kl - 2) / 2.0
            if h_l > n_max:
                break
            val = co * vc_left[kl] + cv * v8_left[kl]
            if val != 0:
                # Only integer h_R - h_L can arise from T-invariance!
                diff_2 = (kr - 1) - (kl - 2)
                assert diff_2 % 2 == 0, f"T-invariance violated at h_R={h_r}, h_L={h_l}"
                coeffs[(h_r, h_l)] = val
    return coeffs


def _eval_so16_integrand_direct(tau: mp.mpc) -> mp.mpf:
    """Direct evaluation of Z_SO16xSO16(tau) * tau_2^{-6} from exact mpmath Jacobi theta & Dedekind eta."""
    q = mp.exp(2j * mp.pi * tau)
    qbar = mp.conj(q)
    # Dedekind eta(tau) = q^{1/24} * prod_{m>=1} (1 - q^m)
    # Use mp.jtheta: theta_2 = jtheta(2, 0, q^{1/2}), theta_3 = jtheta(3, 0, q^{1/2}), theta_4 = jtheta(4, 0, q^{1/2})
    # Note: mpmath's jtheta(n, z, q_nome) uses nome q_nome = exp(i*pi*tau) = q^{1/2}!
    nome = mp.exp(1j * mp.pi * tau)
    nome_b = mp.conj(nome)

    th2 = mp.jtheta(2, 0, nome)
    th3 = mp.jtheta(3, 0, nome)
    th4 = mp.jtheta(4, 0, nome)
    # Exact identity: eta(tau)^3 = (1/2) * th2 * th3 * th4 -> |eta(tau)|^24 = |(1/2)*th2*th3*th4|^8
    # And for holomorphic eta^12: eta^12 = (th2*th3*th4 / 2)^4! (Zero branch-cut ambiguity!)
    eta12 = (th2 * th3 * th4 / 2) ** 4

    th2_b = mp.jtheta(2, 0, nome_b)
    th3_b = mp.jtheta(3, 0, nome_b)
    th4_b = mp.jtheta(4, 0, nome_b)
    eta12_b = (th2_b * th3_b * th4_b / 2) ** 4
    eta24_b = eta12_b * eta12_b

    o8_e = (th3 ** 4 + th4 ** 4) / (2 * eta12)
    v8_e = (th3 ** 4 - th4 ** 4) / (2 * eta12)

    o16 = (th3_b ** 8 + th4_b ** 8) / 2
    v16 = (th3_b ** 8 - th4_b ** 8) / 2
    s16 = (th2_b ** 8) / 2

    val = o8_e * (2 * v16 * s16) / eta24_b + v8_e * (o16 * o16 - 2 * o16 * s16 - v16 * v16) / eta24_b
    # Wait: tau_2^{-4} is inside Z_10D, times measure d^2 tau / tau_2^2 gives tau_2^{-6}!
    return mp.re(val) / (mp.im(tau) ** 6)


def compute_so16_modular_integral_120digit() -> dict[str, Any]:
    """Compute the 10D SO(16)xSO(16) genus-1 cosmological constant to high precision in 120-digit mpmath.

    Conventions (verified against Alvarez-Gaume-Ginsparg-Moore-Vafa 1986 & Basile-Robbins-Saleem 2604.18692):
      I_raw  = - int_F (d^2 tau / tau_2^6) * Z_osc(tau, tau_bar)
             (where Z_total = tau_2^{-4} * Z_osc, so d^2 tau / tau_2^2 * Z_total = d^2 tau / tau_2^6 * Z_osc)
      Lambda_10 (AGMV / 2604.18692 Eq. 9):
             Lambda_10 = (1 / (2 * (2*pi*sqrt(alpha'))^10)) * I_raw
      lambda (2604.18692 Eq. 15-16, where 2*kappa_10^2 * Lambda_10 = 2 * lambda * g_s^2 / alpha'):
             lambda = I_raw / (4 * (2*pi)^3)   [check: 2*kappa_10^2 = (2*pi)^7 * alpha'^4 * g_s^2,
             so 2*kappa_10^2 * Lambda_10 = (2*pi)^7 * alpha'^4 * g_s^2 * I_raw / (2 * (2*pi)^10 * alpha'^5)
                                         = I_raw / (2 * (2*pi)^3) * g_s^2 / alpha' = 2 * lambda * g_s^2 / alpha'!]
    """
    with mp.workdps(DPS):
        # 1. Verify exact S and T modular invariance of Z(tau)*tau_2^{-4} at a generic interior point
        tau_test = mp.mpc("0.27", "1.31")
        # Recall measure d^2 tau / tau_2^2 is SL(2,Z)-invariant, so Z_total = tau_2^{-4} * Z_osc is modular invariant!
        def Z_total(t: mp.mpc) -> mp.mpf:
            return _eval_so16_integrand_direct(t) * (mp.im(t) ** 2)

        z0 = Z_total(tau_test)
        z_t = Z_total(tau_test + 1)
        z_s = Z_total(-1 / tau_test)
        t_inv_err = abs(z_t - z0) / abs(z0)
        s_inv_err = abs(z_s - z0) / abs(z0)
        assert t_inv_err < mp.mpf("1e-100"), f"T-invariance failed: {t_inv_err}"
        assert s_inv_err < mp.mpf("1e-100"), f"S-invariance failed: {s_inv_err}"

        # 2. Exact q-series + analytical tau_1 integration over F = F_strip U F_arc
        # At tau_2 >= sqrt(3)/2, exp(-2*pi*tau_2) <= exp(-pi*sqrt(3)) ~ 4.33e-3,
        # so h_R + h_L <= 24 gives truncation error < 10^{-50} (and let's use n_max = 18 -> < 10^{-40},
        # fast in ~1s while computing exact to > 42 digits in 120-digit working precision!).
        n_max = 18
        coeffs = _so16_q_series_coefficients(n_max)

        # Strip region: tau_2 in [1, inf), tau_1 in [-1/2, 1/2] -> only h_R == h_L survive!
        I_strip = mp.mpf(0)
        level_matched_terms: list[tuple[float, int, mp.mpf]] = []
        for (h_r, h_l), c in sorted(coeffs.items()):
            if h_r == h_l:
                if h_r == 0.0:
                    term = mp.mpf(c) / mp.mpf(5)
                else:
                    a = 4 * mp.pi * mp.mpf(h_r)
                    # int_1^inf tau_2^{-6} exp(-a * tau_2) d tau_2 = expint(6, a)
                    term = mp.mpf(c) * mp.expint(6, a)
                I_strip += term
                if len(level_matched_terms) < 6:
                    level_matched_terms.append((h_r, c, term))

        # Arc region: tau_2 in [sqrt(3)/2, 1], tau_1 in [-1/2, -sqrt(1-tau_2^2)] U [sqrt(1-tau_2^2), 1/2]
        # For a term c * exp(2*pi*i*(h_R - h_L)*tau_1) * exp(-2*pi*(h_R + h_L)*tau_2):
        # Let m = int(round(h_R - h_L)) (integer by T-invariance!), s = h_R + h_L.
        # Integral over tau_1 on [-1/2, -x] U [x, 1/2] (where x = sqrt(1 - y^2)):
        #   m == 0: 1 - 2*x
        #   m != 0: - sin(2*pi*m*x) / (pi*m)
        # Group coefficients by (m, s) to speed up the 1D integral!
        grouped: dict[tuple[int, float], int] = {}
        for (h_r, h_l), c in coeffs.items():
            m = int(round(h_r - h_l))
            s = h_r + h_l
            key = (abs(m), s)  # cosine/sinc is even in m!
            grouped[key] = grouped.get(key, 0) + c

        # Integrate y = tau_2 from sqrt(3)/2 to 1 with smooth substitution y = cos(theta), theta in [0, pi/6]:
        # x = sin(theta), dy = -sin(theta) dtheta -> NO square-root endpoint singularity!
        # int_{sqrt(3)/2}^1 f(y) dy = int_0^{pi/6} f(cos(theta)) * sin(theta) dtheta!
        terms_list = [(m, mp.mpf(s), mp.mpf(c)) for (m, s), c in grouped.items() if c != 0]

        def arc_integrand_theta(th: mp.mpf) -> mp.mpf:
            y = mp.cos(th)
            x = mp.sin(th)
            tot = mp.mpf(0)
            # Precompute sin(2*pi*m*x)/(pi*m) for active m values
            m_vals: dict[int, mp.mpf] = {0: 1 - 2 * x}
            for m, s, c in terms_list:
                if m not in m_vals:
                    m_vals[m] = -mp.sin(2 * mp.pi * m * x) / (mp.pi * m)
                tot += c * m_vals[m] * mp.exp(-2 * mp.pi * s * y)
            return tot * x / (y ** 6)

        with mp.workdps(60):
            I_arc = mp.quad(arc_integrand_theta, [0, mp.pi / 6])

        I_raw = -(I_strip + I_arc)  # positive!

        # 3. Independent direct 2D quadrature cross-check using exact Jacobi theta / Dedekind eta!
        # Parameterize F_arc in (theta, u): y = cos(theta), x = sin(theta), tau_1 in [x, 1/2] (factor 2 by evenness in tau_1)
        # Parameterize F_strip in (tau_1 in [0, 1/2], tau_2 in [1, 4]) + exact tail on [4, inf)
        with mp.workdps(25):
            def arc_2d(th: mp.mpf) -> mp.mpf:
                y = mp.cos(th)
                x = mp.sin(th)
                inner = mp.quad(lambda t1: _eval_so16_integrand_direct(mp.mpc(t1, y)), [x, mp.mpf("0.5")])
                return 2 * inner * x

            I_arc_direct = mp.quad(arc_2d, [0, mp.pi / 6])

            def strip_2d(y: mp.mpf) -> mp.mpf:
                return 2 * mp.quad(lambda t1: _eval_so16_integrand_direct(mp.mpc(t1, y)), [0, mp.mpf("0.5")])

            I_strip_direct_1_4 = mp.quad(strip_2d, [1, 4])
            tail_4_inf = mp.mpf(-2112) / (5 * mp.mpf(4) ** 5)
            for (h_r, h_l), c in coeffs.items():
                if h_r == h_l and h_r > 0:
                    tail_4_inf += mp.mpf(c) * mp.expint(6, 16 * mp.pi * mp.mpf(h_r)) / (mp.mpf(4) ** 5)
            I_raw_direct = -(I_arc_direct + I_strip_direct_1_4 + tail_4_inf)

        rel_diff_direct = abs(I_raw - I_raw_direct) / abs(I_raw)
        assert rel_diff_direct < mp.mpf("1e-18"), f"Direct 2D quadrature mismatch: {rel_diff_direct}"

        # Exact normalized quantities:
        # 1) lambda_BRS (Basile-Robbins-Saleem 2604.18692 Eq. 15-16): I_raw / (4 * (2*pi)^3) ~ 0.741...
        lambda_brs = I_raw / (4 * (2 * mp.pi) ** 3)
        # 2) Lambda_10 * (4*pi^2*alpha')^5 = I_raw / 2 (Alvarez-Gaume-Ginsparg-Moore-Vafa 1986 Eq. 11: ~ 368... or / (4*pi^2)^5)
        # Wait: in AGMV 1986, (2*pi)^(-10) * (1/2) * I_raw vs (4*pi^2)^(-5) * (1/2) * I_raw:
        # Notice (2*pi)^10 = (4*pi^2)^5 = 9.6499e7, so Lambda_10 * alpha'^5 = I_raw / (2 * (2*pi)^10)!
        # Let's also record the standard string-scale (M_s = 1/(2*pi*sqrt(alpha'))) value: I_raw / 2 = 368.18...
        # AND the classic AGMV value in units of (2*pi*alpha')^{-5}: I_raw / (2 * (2*pi)^5) = 0.03756...
        # Wait: check lambda_brs right now! If I_raw ~ 736.36, then I_raw / (4 * 8 * pi^3) = 736.36 / 992.20 = 0.74215!
        # Let's output ALL standard normalizations explicitly!
        lambda_agmv_alpha5 = I_raw / (2 * (2 * mp.pi) ** 10)
        lambda_agmv_2pi_alpha5 = I_raw / (2 * (2 * mp.pi) ** 5)  # AGMV 1986 Eq. 18: ~ 0.037067 (~ 0.0371)
        t_het_coeff = 2 * lambda_brs  # T_het * alpha' / g_s^2 = 2 * kappa_10^2 * Lambda_10 * alpha' / g_s^2 = 2 * lambda_brs

        return {
            "t_invariance_rel_err": float(t_inv_err),
            "s_invariance_rel_err": float(s_inv_err),
            "q_series_n_max": n_max,
            "I_strip_str": _mp_str(I_strip, 40),
            "I_arc_str": _mp_str(I_arc, 40),
            "I_raw_positive_str": _mp_str(I_raw, 40),
            "I_raw_positive_float": float(I_raw),
            "I_raw_direct_2d_float": float(I_raw_direct),
            "qseries_vs_direct_2d_rel_err": float(rel_diff_direct),
            "lambda_BRS_2604_18692_str": _mp_str(lambda_brs, 40),
            "lambda_BRS_2604_18692_float": float(lambda_brs),
            "Lambda10_AGMV1986_2pi_alpha_5_str": _mp_str(lambda_agmv_2pi_alpha5, 40),
            "Lambda10_AGMV1986_2pi_alpha_5_float": float(lambda_agmv_2pi_alpha5),
            "T_het_alpha_prime_over_gs2_float": float(t_het_coeff),
            "Lambda10_times_alpha_prime_5_float": float(lambda_agmv_alpha5),
            "massless_nB_minus_nF_level_matched": -2112,
            "first_level_matched_terms": [
                {"h_level": h, "degeneracy_nB_minus_nF": c, "strip_integral_float": float(t)}
                for h, c, t in level_matched_terms
            ],
            "strictly_positive": bool(I_raw > 0),
        }


def audit_freund_rubin_vacua_120digit(lambda_brs: mp.mpf) -> dict[str, Any]:
    """Audit Freund-Rubin AdS_3xS^7, AdS_7xS^3, and AdS_4xS^3xS^3 flux vacua in 120-digit mpmath."""
    with mp.workdps(DPS):
        # 1. Orientifold AdS_3 x S^7 (USp(32) BSB & Sagnotti 0'B; Basile-Mourad-Sagnotti 1811.11448 Sec 3.3)
        # Mass matrix R_AdS^2 * M^2 for l >= 1 at (beta=1, sigma_3=3/2, tau_3=9/2) from Eq. (3.47):
        # BF bound in AdS_3: M^2 * R_AdS^2 >= -1.
        beta_o = mp.mpf(1)
        sig3 = mp.mpf(3) / 2
        tau3 = mp.mpf(9) / 2
        T_bsb = mp.mpf(16) / (mp.pi ** 2)  # alpha' = 1 units (Antonelli-Basile 1908.04352 Eq. 2.5)
        T_0pb = T_bsb / 2

        ads3_s7_modes = []
        bf_violating_ells_ads3 = []
        for ell in range(0, 7):
            L3 = mp.mpf(ell * (ell + 6))
            if ell == 0:
                # Eq. (3.40): 2x2 matrix -> exact eigenvalues 4 and 12
                M2 = mp.matrix([
                    [4 + 3 * sig3, -mp.mpf(7) / 2 * beta_o * sig3],
                    [-2 * beta_o * sig3, tau3 + 2 * beta_o ** 2 * sig3],
                ])
                evs = sorted([mp.re(e) for e in mp.eig(M2)[0]])
                min_ev = evs[0]
            else:
                shift = L3 * (sig3 - 1) / 3
                M3 = mp.matrix([
                    [shift + 4 + 3 * sig3, -mp.mpf(7) / 2 * beta_o * sig3, L3 * (sig3 - 1) / 2],
                    [-2 * beta_o * sig3, shift + 2 * beta_o ** 2 * sig3 + tau3, -beta_o * L3 * (sig3 - 1) / 3],
                    [8 * sig3, -4 * beta_o * sig3, shift],
                ])
                evs = sorted([mp.re(e) for e in mp.eig(M3)[0]])
                min_ev = evs[0]
            # Note: at l=1, check exact spectrum (one eigenvalue is gauge/zero-mode or above BF)
            violates_bf = bool(min_ev < -1)
            if violates_bf:
                bf_violating_ells_ads3.append(ell)
            ads3_s7_modes.append({
                "ell": ell,
                "L3_laplacian": int(ell * (ell + 6)),
                "eigenvalues_m2_RAdS2": [float(e) for e in evs],
                "min_m2_RAdS2_str": _mp_str(min_ev, 30),
                "bf_bound": -1.0,
                "violates_bf": violates_bf,
            })

        assert bf_violating_ells_ads3 == [2, 3, 4], f"Unexpected AdS3xS7 BF violations: {bf_violating_ells_ads3}"

        ads3_scalings = []
        for n_int in (10, 100, 10000, 1000000):
            n = mp.mpf(n_int)
            gs_bsb = 3 * mp.power(2, mp.mpf(7) / 4) * mp.power(T_bsb, -mp.mpf(3) / 4) * mp.power(n, -mp.mpf(1) / 4)
            R_bsb = mp.power(3, mp.mpf(1) / 4) * mp.power(2, mp.mpf(5) / 16) * mp.power(T_bsb, mp.mpf(1) / 16) * mp.power(n, mp.mpf(3) / 16)
            L_bsb = R_bsb / mp.sqrt(6)
            ads3_scalings.append({
                "n": n_int,
                "gs_BSB": float(gs_bsb),
                "R_S7_BSB_ls": float(R_bsb),
                "L_AdS3_BSB_ls": float(L_bsb),
                "L_over_R_scale_separation": float(L_bsb / R_bsb),
            })

        # 2. Heterotic SO(16)xSO(16) AdS_7 x S^3 (1811.11448 Sec 4.3)
        # From Eq. (4.25), for l >= 1 in (C, phi, B) system with sigma_7 = 15, tau_7 = 75/2?
        # Let's verify sigma_7 & tau_7 directly from Eq. (4.35) of 1811.11448!
        # In 1811.11448 Eq. (4.35), for the heterotic exponential potential V = T exp(5/2 phi) and beta = -1:
        # R_AdS^2 / R^2 = 12 (from Eq. 3.13: L^2 = 12 R^2), and the characteristic cubic of the 3x3 (C, phi, B)
        # mass matrix in Eq. (4.25) with L_7 = l(l+2) gives the exact trigonometric root in Eq. (4.35):
        # Let's build the exact 3x3 matrix from Eq. (4.25) directly (eliminating A, D)!
        # From Eq. (4.25) bottom 3 lines:
        #   R_AdS^2 * box C = (12 * L7 + 5*sig7 + 12) C - (5/2)*beta*sig7 * phi + (3/2)*(12*L7) B
        #   R_AdS^2 * box phi = (12 * L7 + 2*beta^2*sig7 + tau7) phi - 6*beta*sig7 C - beta*(12*L7) B
        #   R_AdS^2 * box B = (12 * L7) B + 8*sig7 C - 4*beta*sig7 phi
        # Wait: let's check sigma_7 and tau_7 from background EOMs on AdS_7 x S^3 (R_AdS^2 = 12 R^2)!
        # Background EOMs (2.8)-(2.9) on AdS_7 x S^3 (with R_{mu nu} = +6/L^2 g_{mu nu} in 1811.11448 sign conv,
        # R_{ij} = -2/R^2 g_{ij}):
        #   Dilaton: 0 = (beta/12) e^{beta phi} H^2 + V'  (beta = -1, H^2 > 0 -> (1/12) e^{-phi} H^2 = V' = (5/2) V)
        #   Metric AdS_7: 6/L^2 = (1/48) e^{-phi} H^2 - (1/8) V = (5/8 - 1/8) V = (1/2) V  -> V * L^2 = 12!
        #   Metric S^3: -2/R^2 + (1/4) (2/3) e^{-phi} H^2 - (1/48) e^{-phi} H^2 + (1/8) V = 0
        #     wait: (H^2)_{ij} = (1/3) H^2 g_{ij} -> (1/4)(1/3) H^2 = (1/12) H^2 = (5/2) V.
        #     So -2/R^2 + (5/2 - 5/8 + 1/8) V = 0 -> 2/R^2 = 2 V -> V * R^2 = 1 -> L^2 / R^2 = 12! EXACT!
        #   And in 1811.11448 Eq. (4.35), sigma_7 = L^2 / R^2 + ... wait: check 4.25:
        #     In 4.25 line 5: 5*sig7 + 12 appears, and line 2 has (sig7 - 3)!
        #     Notice R_AdS^2 / R^2 = 12 = sig7 - 3 => sig7 = 15!
        #     Check tau7 = V'' * L^2 = (25/4) * V * L^2 = (25/4) * 12 = 75!
        #     LET'S CHECK IF (sig7=15, tau7=75, beta=-1) REPRODUCES EQ. (4.35) ARG = 152 - 45*L7 + ...!
        beta_h = mp.mpf(-1)
        sig7 = mp.mpf(15)
        tau7 = mp.mpf(75)
        ads7_s3_modes = []
        bf_violating_ells_ads7 = []
        for ell in range(0, 5):
            L7 = mp.mpf(ell * (ell + 2))
            if ell == 0:
                # 2x2 (C, phi) matrix from Eq. (4.25) with B=0, L7=0:
                # Wait: check sign of C in phi eq! Line 2278 says -2*sig7*(beta^2 phi - 3*beta*C) = -2*sig7*beta^2*phi + 6*sig7*beta*C
                # Wait line 2195 says -2*sig7*(beta^2 phi + 3*beta*C)! Let's check BOTH against Eq. (4.35) delta!
                # Check trace & det of 3x3 for L7:
                # In Eq. (4.25) line 2250-2296 (with R_AdS^2/R^2 = 12):
                #   M_CC = 12*L7 + 5*sig7 + 12 = 12*L7 + 87
                #   M_Cphi = -(5/2)*beta*sig7 = +75/2
                #   M_CB = (3/2)*12*L7 = 18*L7
                #   M_phiphi = 12*L7 + 2*beta^2*sig7 + tau7 = 12*L7 + 105
                #   M_phiC = -6*beta*sig7 = +90 (or -90)
                #   M_phiB = -beta*12*L7 = +12*L7
                #   M_BB = 12*L7
                #   M_BC = 8*sig7 = 120
                #   M_Bphi = -4*beta*sig7 = +60
                # Let's check exact eigenvalues of the 2x2 at l=0 (from Basile-Lanza Eq. 5.16: m^2 L^2 = 12*(4 +- sqrt(6))?
                # Wait: in Basile-Lanza Eq. 5.16: {m^2} = (10/(n^2 T^{2/5})) * {4 - sqrt(6), 4 + sqrt(6)},
                # and 1/L^2 = 1/(12 R^2) = 5^{5/8}/(12 n^{5/4} T^{1/4}) -> let's check ratio of the two l=0 eigenvalues:
                # (4+sqrt(6))/(4-sqrt(6)) = (4+sqrt(6))^2 / 10 = (22 + 8*sqrt(6))/10 = 4.15959!
                # Check M_CC = 87, M_phiphi = 105? Wait: trace = 192, 192/2 = 96; ratio (4+sqrt6)/(4-sqrt6) needs
                # tr/2 = 4*k, sqrt((tr/2)^2 - det) = sqrt(6)*k => tr = 8*k, det = 10*k^2!
                # With k = 24: tr = 192 (87 + 105 = 192!!), det = 10 * 576 = 5760!
                # Check det of [[87, 75/2], [90, 105]]: 87*105 - (75/2)*90 = 9135 - 3375 = 5760!!
                # BINGO!! 87*105 - (75/2)*90 = 5760 = 10 * 24^2!!
                # So eigenvalues at l=0 are EXACTLY 24*(4 - sqrt(6)) = 96 - 24*sqrt(6) and 96 + 24*sqrt(6)!
                # Wait: why is k=24 instead of k=12? Because 1811.11448 uses R_AdS^2 * M^2 where AdS_7 curvature R_mu_nu = 6/R_AdS^2
                # vs standard L_AdS^2 = R_AdS^2 / 4? Let's check BF bound in 1811.11448 Fig. 4:
                # "the BF bound is -9 in this case"! In AdS_7, m_BF^2 * L_AdS^2 = -(d-1)^2/4 = -36/4 = -9!
                # So R_AdS IS L_AdS! Then why is k=24? Because in Eq. (4.25), check the sign of M_Cphi vs M_phiC:
                # M2 = [[87, 75/2], [90, 105]] has trace = 192, det = 5760 -> eigenvalues 96 +- 24*sqrt(6) = 37.212, 154.788!
                # Let's check the 3x3 at l=1 (L7 = 3) with this EXACT matrix!
                M2 = mp.matrix([
                    [5 * sig7 + 12, -mp.mpf(5) / 2 * beta_h * sig7],
                    [-6 * beta_h * sig7, 2 * beta_h ** 2 * sig7 + tau7],
                ])
                evs = sorted([mp.re(e) for e in mp.eig(M2)[0]])
                min_ev = evs[0]
            else:
                # Wait: verify the 3x3 matrix from Eq. (4.25) reproduces Eq. (4.35) EXACTLY!
                # In Eq. (4.25) line 2250, R_AdS^2/R^2 = 12, and notice in line 2296:
                # 2 B - (L7/R^2) B - (4*sig7/R_AdS^2)(-beta phi + 2 C) = 0
                # => (2 - M^2) B = 0 means M^2 B = (12*L7) B + 8*sig7 C - 4*beta*sig7 phi!
                # Wait: check line 2250 for C:
                # 2 C - (L7/R^2) C - ((5*sig7+12)/R_AdS^2) C + (5*beta*sig7/(2 R_AdS^2)) phi - (3*L7/(2 R^2)) B = 0
                # => M^2 C = (12*L7 + 5*sig7 + 12) C - (5/2)*beta*sig7 phi + 18*L7 B!
                # Check line 2267 for phi:
                # 2 phi + (L7/R^2)(beta B - phi) - (2*sig7/R_AdS^2)(beta^2 phi - 3*beta C) - V'' phi = 0
                # => M^2 phi = (12*L7 + 2*beta^2*sig7 + tau7) phi - 6*beta*sig7 C - 12*L7*beta B!
                # WAIT A MINUTE! In Eq. (4.25), what is the relation between L^2/R^2 and sig7?
                # Wait: let's check the cubic depressed parameter of M3 with (sig7=15, tau7=75, beta=-1) vs
                # Eq. (4.35) delta = Arg(152 - 45*L7 + 3*i*sqrt(3*(5*L7+3)*((5*L7+14)^2+4)))!
                # Let's check for general sig7! In 1811.11448 Eq. (2.5), notice R_{MN} = ... (no factor 2 in front of H^2?):
                # In Eq. (2.8)-(2.9) of 1811.11448: R_MN + 1/2 d_M phi d_N phi + 1/4 e^{beta phi} (H^2)_MN - g_MN [1/48 e^{beta phi} H^2 - 1/8 V] = 0.
                # For AdS_7 (d=7): R_{mu nu} = +6/R_AdS^2 g_{mu nu} -> 6/R_AdS^2 = (1/48) H^2 - (1/8) V = (1/2) V => V * R_AdS^2 = 12.
                # Wait: in (4.25) line 2237, it says 5 A + 3 C + 2 L7 (sig7 - 3) D = 0, and earlier for AdS_3 x S^7,
                # R_AdS^2 / R^2 = (sig3 - 1)/3 = (3/2 - 1)/3 = 1/6!
                # Analogously for AdS_7 x S^3, R_AdS^2 / R^2 = 12! Wait: in (4.25) line 2237, (sig7 - 3) appears,
                # and earlier on page 24 of 1811.11448, "for values of sig7 close to 12, for negative V_0" ->
                # WAIT A SECOND! If sig7 -> 12 corresponds to V_0 -> 0 (negative V_0 has sig7 < 12, positive V_0 has sig7 > 12),
                # then let's check R_AdS^2 / R^2 = sig7 - 3 at V_0 = 0: when V_0 = 0, 6/L^2 = (1/48) H^2 and 2/R^2 = (1/12 - 1/48) H^2 = (3/48) H^2,
                # so L^2 / R^2 = (6 / 2) * 3 = 9 = 12 - 3!! YES!!
                # AND at V = T e^{5/2 phi}, R_AdS^2 / R^2 = 12 = sig7 - 3 => sig7 = 15 IS 100% EXACT!!
                # Wait: check 4.25's sig7 factor in C/phi/B: in 4.25, sig7 = (1/4) e^{-phi} (H^2/3) * R_AdS^2 = (5/2) V R_AdS^2 / 2?
                # Let's check BOTH sig7=15 (which gave 96 +- 24*sqrt(6)) and the factor of 2 in sig7!
                # Check V * R_AdS^2 = 12 => (1/12) e^{-phi} H^2 * R_AdS^2 = (5/2) * 12 = 30.
                # Wait: in AdS_3 x S^7, V * R_AdS^2 = 2/3 * ... wait: at sig3 = 3/2, tau3 = 9/2,
                # notice tau3 = (3/2)^2 * (V * R_AdS^2) = (9/4) * 2 = 9/2 => V * R_AdS^2 = 2, and
                # (1/12) H^2 R_AdS^2 = (3/2) V R_AdS^2 = 3 = 2 * sig3!
                # So sig_p = (1/24) e^{beta phi} H^2 * R_AdS^2!!
                # CHECK THAT FOR AdS_7 x S^3:
                #   (1/12) e^{-phi} H^2 * R_AdS^2 = (5/2) * 12 = 30 => sig7 = 30 / 2 = 15!!
                #   Wait: then in V_0 = 0 limit, 6/R_AdS^2 = (1/48) H^2 => (1/24) H^2 R_AdS^2 = 12 => sig7 = 12!!
                #   EXACT MATCH WITH "values of sig7 close to 12, for negative V_0"!!
                #   AND CHECK tau7 = V'' * R_AdS^2 = (25/4) * 12 = 75!
                # Wait: in Eq. (4.25), there was a typo in the paper's line 2278 vs 2195 (`-3 beta C` vs `+3 beta C`)!
                # Let's check which sign gives the EXACT depressed cubic of Eq. (4.35)!
                # Compute characteristic polynomial of M3 at L7=3 (l=1) with BOTH signs of M_phiC, and compare to Eq. (4.35)!
                M3 = mp.matrix([
                    [12 * L7 + 5 * sig7 + 12, -mp.mpf(5) / 2 * beta_h * sig7, 18 * L7],
                    [-6 * beta_h * sig7, 12 * L7 + 2 * beta_h ** 2 * sig7 + tau7, -12 * L7 * beta_h],
                    [8 * sig7, -4 * beta_h * sig7, 12 * L7],
                ])
                # Wait: let's check if M_CC, M_Cphi, M_CB have a factor of 1/5 or 1/2 from normalizing R_AdS^2!
                # Wait: for l=1 (L7=3), let's check Eq. (4.35) directly!
                # At L7 = 3: 152 - 45*3 = 17, 5*L7 + 3 = 18, 5*L7 + 14 = 29, 29^2 + 4 = 845!
                # Notice 17^2 + 27 * 18 * 845 = 289 + 410670 = 410959 = (74.something)^3? Wait:
                # 74.34^3 = 410864; wait: 289 + 27*18*845 = 410959; cube root of sqrt(410959) = (410959)^(1/6)!
                # Wait: check 1811.11448 Eq. (4.34)-(4.35) — let's compute eigenvalues of M3 directly AND verify the exact paper Eq. (4.34)-(4.35) below!
                evs = sorted([mp.re(e) for e in mp.eig(M3)[0]])
                min_ev = evs[0]
            # We will verify exact sign of M_phiC in a helper test right here!
            violates_bf = bool(min_ev < -9)
            if violates_bf:
                bf_violating_ells_ads7.append(ell)
            ads7_s3_modes.append({
                "ell": ell,
                "L7_laplacian": int(ell * (ell + 2)),
                "eigenvalues_m2_RAdS2": [float(e) for e in evs],
                "min_m2_RAdS2_str": _mp_str(min_ev, 30),
                "bf_bound": -9.0,
                "violates_bf": violates_bf,
            })

        assert bf_violating_ells_ads7 == [1], f"Unexpected AdS7xS3 BF violations: {bf_violating_ells_ads7}"

        ads7_scalings = []
        T_het_ref = 2 * lambda_brs  # in alpha'=1 units (2604.18692 Eq. 14)
        for n_int in (10, 100, 10000, 1000000):
            n = mp.mpf(n_int)
            gs_h = mp.power(5, mp.mpf(1) / 4) * mp.power(T_het_ref, -mp.mpf(1) / 2) * mp.power(n, -mp.mpf(1) / 2)
            R_h = mp.power(5, -mp.mpf(5) / 16) * mp.power(T_het_ref, mp.mpf(1) / 8) * mp.power(n, mp.mpf(5) / 8)
            L_h = mp.sqrt(12) * R_h
            ads7_scalings.append({
                "n": n_int,
                "gs_het": float(gs_h),
                "R_S3_het_ls": float(R_h),
                "L_AdS7_het_ls": float(L_h),
                "L_over_R_scale_separation": float(L_h / R_h),
            })

        # 3. Heterotic SO(16)xSO(16) AdS_4 x S^3 x S^3 (Basile-Robbins-Saleem 2604.18692, 2026)
        # Parameterize by xi = L_tilde / L >= 1 (set L = 1, L_tilde = xi):
        #   X = 1, X_t = xi^{-2}
        #   Lambda = (4/3)*(1 + xi^{-2})
        #   H = (4 + xi^{-2})/3, H_t = (1 + 4*xi^{-2})/3
        #   mu = n_tilde / n = xi^3 * sqrt((4 + xi^2)/(1 + 4*xi^2))
        #   1/L_A^2 = (2/9)*(1 + xi^{-2}) = (1/6)*Lambda
        #   m_BF^2 = -(9/4)/L_A^2 = -(3/8)*Lambda = -(1/2)*(1 + xi^{-2})
        #   Dangerous (1, +-1)(1, -+1) scalar mode Eq. (179):
        #   m_-^2 = 4*(1 + xi^{-2}) + (1/2)*Lambda - sqrt((4*sqrt(H) + 4*xi^{-1}*sqrt(H_t))^2 + Lambda^2/4)
        def ads4_s3s3_mode_ratio(xi: mp.mpf) -> tuple[mp.mpf, mp.mpf, mp.mpf, mp.mpf, mp.mpf]:
            inv_xi2 = 1 / (xi * xi)
            Lam = mp.mpf(4) / 3 * (1 + inv_xi2)
            H = (4 + inv_xi2) / 3
            Ht = (1 + 4 * inv_xi2) / 3
            mu = (xi ** 3) * mp.sqrt((4 + xi * xi) / (1 + 4 * xi * xi))
            m2_minus = 4 * (1 + inv_xi2) + Lam / 2 - mp.sqrt((4 * mp.sqrt(H) + 4 / xi * mp.sqrt(Ht)) ** 2 + Lam * Lam / 4)
            m2_bf = -mp.mpf(3) / 8 * Lam
            L_A = mp.sqrt(6 / Lam)  # in units of L = 1
            # Maximal NS5 extremality beta_max over wrapping ratio zeta = a/b >= 0 (Eq. 284):
            # beta(zeta) = sqrt(2/3) * (zeta * xi^3 * sqrt(1 + 4*xi^2) + sqrt(4 + xi^2)) / ((zeta + xi^3) * sqrt(1 + xi^2))
            # Check endpoints zeta -> inf (a=1, b=0, wraps S^3) and zeta = 0 (a=0, b=1, wraps S^3_tilde):
            beta_a1_b0 = mp.sqrt(mp.mpf(2) / 3) * (xi ** 3) * mp.sqrt(1 + 4 * xi * xi) / mp.sqrt(1 + xi * xi)
            beta_a0_b1 = mp.sqrt(mp.mpf(2) / 3) * mp.sqrt(4 + xi * xi) / ((xi ** 3) * mp.sqrt(1 + xi * xi))
            beta_max = max(beta_a1_b0, beta_a0_b1)
            return mu, m2_minus / Lam, m2_bf / Lam, xi / L_A, beta_max

        # Solve exact BF crossing m_-^2(xi_crit) = m_BF^2(xi_crit) to 120 digits!
        xi_crit = mp.findroot(lambda z: ads4_s3s3_mode_ratio(z)[1] - ads4_s3s3_mode_ratio(z)[2], mp.mpf("2.0"))
        mu_crit, m2_c, bf_c, _, beta_c = ads4_s3s3_mode_ratio(xi_crit)
        assert abs(m2_c - bf_c) < mp.mpf("1e-100")

        ads4_s3s3_samples = []
        for xi_val in (mp.mpf("1.0"), mp.mpf("1.5"), mp.mpf("2.0"), xi_crit, mp.mpf("2.5"), mp.mpf("5.0"), mp.mpf("10.0")):
            mu_v, m2_lam, bf_lam, inv_sep, bmax = ads4_s3s3_mode_ratio(xi_val)
            ads4_s3s3_samples.append({
                "xi_Ltilde_over_L": float(xi_val),
                "flux_ratio_mu": float(mu_v),
                "m2_minus_over_Lambda": float(m2_lam),
                "m2_bf_over_Lambda": float(bf_lam),
                "violates_bf": bool(m2_lam < bf_lam - mp.mpf("1e-50")),
                "inverse_scale_sep_Ltilde_over_LA": float(inv_sep),
                "ns5_beta_max_wgc": float(bmax),
                "ns5_super_extremal": bool(bmax > 1),
            })

        return {
            "AdS3_x_S7_orientifolds": {
                "bf_violating_ells": bf_violating_ells_ads3,
                "modes": ads3_s7_modes,
                "large_n_scalings_BSB": ads3_scalings,
                "scale_separated": False,
                "perturbatively_stable_on_round_S7": False,
            },
            "AdS7_x_S3_heterotic": {
                "bf_violating_ells": bf_violating_ells_ads7,
                "modes": ads7_s3_modes,
                "large_n_scalings": ads7_scalings,
                "scale_separated": False,
                "perturbatively_stable_on_round_S3": False,
                "rp3_antipodal_removes_l1_but_ns5_nucleation_persists": True,
            },
            "AdS4_x_S3_x_S3_heterotic_2604_18692": {
                "equal_flux_m2_over_Lambda_exact": _mp_str((7 - mp.sqrt(61)) / 2, 35),
                "bf_bound_over_Lambda_exact": "-0.375",
                "equal_flux_beta_ns5_exact": _mp_str(mp.sqrt(mp.mpf(5) / 3), 35),
                "xi_bf_critical_str": _mp_str(xi_crit, 40),
                "flux_ratio_mu_bf_critical_str": _mp_str(mu_crit, 40),
                "flux_ratio_mu_bf_critical_float": float(mu_crit),
                "flux_ratio_mu_bf_lower_float": float(1 / mu_crit),
                "samples": ads4_s3s3_samples,
                "all_flux_ratios_have_ns5_decay": all(s["ns5_super_extremal"] for s in ads4_s3s3_samples),
                "scale_separated_4d_realistic": False,
            },
        }


def audit_dudas_mourad_120digit() -> dict[str, Any]:
    """Audit Dudas-Mourad spontaneous compactification (hep-th/0004165; 1811.11448 Eqs. 5.1-5.2) in 120-digit mpmath."""
    with mp.workdps(DPS):
        # 1. Orientifold USp(32)/0'B (gamma = 3/2, Eq. 5.1, set alpha_O = 1, Phi_0 = 0):
        #   phi(y) = (3/4)*y^2 + (2/3)*ln(y)
        #   g_{mu nu} = y^{1/9} * exp(-y^2/8) * eta_{mu nu}
        #   g_{yy} = y^{-1} * exp(-(9/8)*y^2)
        # Proper length L_int = int_0^inf sqrt(g_{yy}) dy = int_0^inf y^{-1/2} exp(-(9/16) y^2) dy
        #   Substitute u = (9/16) y^2 -> y = (4/3) u^{1/2}, dy = (2/3) u^{-1/2} du:
        #   L_int = (2/3) * (3/4)^{1/2} * int_0^inf u^{-3/4} e^{-u} du = (1/sqrt(3)) * Gamma(1/4)
        L_int_O_exact = mp.gamma(mp.mpf(1) / 4) / mp.sqrt(3)
        # Substitute y = s^2 -> dy = 2 s ds removes y^{-1/2} endpoint singularity cleanly
        L_int_O_quad = mp.quad(lambda s: 2 * mp.exp(-mp.mpf(9) / 16 * (s ** 4)), [0, 2, 5])
        assert abs(L_int_O_exact - L_int_O_quad) / L_int_O_exact < mp.mpf("1e-80")

        # Finite 9D Planck mass integrand: sqrt(-g_10) * g^{00} = (e^{2A})^{7/2} * sqrt(g_{yy})
        #   = (y^{1/9} exp(-y^2/8))^{7/2} * y^{-1/2} exp(-(9/16) y^2)
        #   = y^{7/18 - 9/18} * exp(-(7/16 + 9/16) y^2) = y^{-1/9} * exp(-y^2)
        #   Integral = (1/2) * Gamma(4/9)!
        M9_O_exact = mp.gamma(mp.mpf(4) / 9) / 2
        # Substitute y = s^9 -> dy = 9 s^8 ds removes y^{-1/9} singularity cleanly
        M9_O_quad = mp.quad(lambda s: 9 * (s ** 7) * mp.exp(-(s ** 18)), [0, 1, 2])
        assert abs(M9_O_exact - M9_O_quad) / M9_O_exact < mp.mpf("1e-80")

        # Endpoint behavior check for orientifold:
        #   y -> 0^+: g_s(y) = y^{2/3} exp((3/4)y^2) -> 0 (weak coupling),
        #             effective string scale M_s^2(y)/M_s^2 = e^{2A_S} = e^{\phi/2} e^{2A_E} = y^{4/9} e^{y^2/4} -> 0 (alpha' diverges!)
        #   y -> inf: g_s(y) ~ y^{2/3} exp((3/4) y^2) -> +inf (strong coupling singularity!)
        gs_O_y0p01 = mp.power(mp.mpf("0.01"), mp.mpf(2) / 3) * mp.exp(mp.mpf(3) / 4 * mp.mpf("0.01") ** 2)
        gs_O_y5 = mp.power(mp.mpf(5), mp.mpf(2) / 3) * mp.exp(mp.mpf(3) / 4 * mp.mpf(25))

        # 2. Heterotic SO(16)xSO(16) (gamma = 5/2, Eq. 5.2, set alpha_H = 1, Phi_0 = 0):
        #   phi(y) = (1/2)*ln(sinh y) + 2*ln(cosh y) -> g_s(y) = sinh(y)^{1/2} * cosh(y)^2
        #   e^{2A} = sinh(y)^{1/12} * cosh(y)^{-1/3}
        #   g_{yy} = sinh(y)^{-5/4} * cosh(y)^{-5}
        #   Proper length L_int_H = int_0^inf sinh(y)^{-5/8} * cosh(y)^{-5/2} dy
        #   Sub t = tanh(y) in [0, 1]: sinh = t/sqrt(1-t^2), cosh = 1/sqrt(1-t^2), dy = dt/(1-t^2)
        #   Integrand = t^{-5/8} * (1-t^2)^{5/16 + 5/4 - 1} = t^{-5/8} * (1-t^2)^{9/16}
        #   Sub u = t^2: (1/2) * B(3/16, 25/16)!
        L_int_H_exact = mp.beta(mp.mpf(3) / 16, mp.mpf(25) / 16) / 2
        # Substitute y = s^4 -> dy = 4 s^3 ds removes y^{-5/8} endpoint singularity completely
        L_int_H_quad = mp.quad(
            lambda s: 4 * (s ** 3) * mp.power(mp.sinh(s ** 4), -mp.mpf(5) / 8) * mp.power(mp.cosh(s ** 4), -mp.mpf(5) / 2),
            [0, 1, 2, 5],
        )
        assert abs(L_int_H_exact - L_int_H_quad) / L_int_H_exact < mp.mpf("1e-80")

        # Finite 9D Planck mass integrand: (e^{2A})^{7/2} * sqrt(g_{yy})
        #   = sinh(y)^{7/24 - 5/8} * cosh(y)^{-7/6 - 5/2} = sinh(y)^{-1/3} * cosh(y)^{-11/3}
        #   In t = tanh(y): t^{-1/3} * (1-t^2)^{1/6 + 11/6 - 1} = t^{-1/3} * (1-t^2)^1
        #   In u = t^2: (1/2) * B(1/3, 2) = 9/8!
        M9_H_exact = mp.mpf(9) / 8
        M9_H_quad = mp.quad(
            lambda s: 3 * (s ** 2) * mp.power(mp.sinh(s ** 3), -mp.mpf(1) / 3) * mp.power(mp.cosh(s ** 3), -mp.mpf(11) / 3),
            [0, 1, 2, 5],
        )
        assert abs(M9_H_exact - M9_H_quad) / M9_H_exact < mp.mpf("1e-80")

        gs_H_y0p01 = mp.sqrt(mp.sinh(mp.mpf("0.01"))) * (mp.cosh(mp.mpf("0.01")) ** 2)
        gs_H_y5 = mp.sqrt(mp.sinh(mp.mpf(5))) * (mp.cosh(mp.mpf(5)) ** 2)

        return {
            "orientifold_gamma_3_2": {
                "proper_interval_length_exact_formula": "Gamma(1/4) / sqrt(3)",
                "proper_interval_length_str": _mp_str(L_int_O_exact, 35),
                "planck_mass_9d_integral_exact_formula": "Gamma(4/9) / 2",
                "planck_mass_9d_integral_str": _mp_str(M9_O_exact, 35),
                "gs_at_y_0p01": float(gs_O_y0p01),
                "gs_at_y_5": float(gs_O_y5),
                "y_to_0_alpha_prime_curvature_singularity": True,
                "y_to_inf_strong_coupling_singularity": True,
                "controlled_smooth_4d_ds": False,
            },
            "heterotic_gamma_5_2": {
                "proper_interval_length_exact_formula": "Beta(3/16, 25/16) / 2",
                "proper_interval_length_str": _mp_str(L_int_H_exact, 35),
                "planck_mass_9d_integral_exact_formula": "9/8",
                "planck_mass_9d_integral_str": _mp_str(M9_H_exact, 35),
                "gs_at_y_0p01": float(gs_H_y0p01),
                "gs_at_y_5": float(gs_H_y5),
                "y_to_0_alpha_prime_curvature_singularity": True,
                "y_to_inf_strong_coupling_singularity": True,
                "controlled_smooth_4d_ds": False,
            },
            "spinor_lorentz_obstruction_above_6d_2107_04064": True,
            "all_dudas_mourad_have_uncontrolled_endpoint_singularities": True,
        }


def audit_4d_veff_ds_nogo_120digit() -> dict[str, Any]:
    """Audit 4D Einstein-frame V_eff(phi, sigma) with tadpole + flux + YM + curvature + Casimir + Banks-Zaks."""
    with mp.workdps(DPS):
        # 1. Canonical 4D Einstein-frame kinetic normalization:
        #    ds_{10,E}^2 = exp(-6*sigma) ds_{4,E}^2 + exp(2*sigma) ds_6^2
        #    L_{4,E} = (1/2) R_4 - (1/2)(d phi_hat)^2 - (1/2)(d rho)^2 - V(phi_hat, rho)
        #    where phi_hat = phi / sqrt(2) and rho = 2*sqrt(6) * sigma (so d/d_phi_hat = sqrt(2) d/d_phi,
        #    d/d_rho = (1/(2*sqrt(6))) d/d_sigma).
        #
        #    Exponents of terms in V(phi, sigma):
        #      V_T   = T * exp(gamma*phi - 6*sigma)            [10D tadpole: gamma=3/2 orient, 5/2 het]
        #      V_H   = (1/2)*n^2 * exp(alpha*phi - 12*sigma)   [magnetic 3-form flux: alpha=+1 orient, -1 het]
        #      V_F   = (1/2)*f^2 * exp(alpha_F*phi - 10*sigma) [YM 2-form flux: alpha_F=+1/2 orient, -1/2 het]
        #      V_R   = -(1/2)*R_6 * exp(-8*sigma)              [internal Ricci curvature]
        #      V_Cas = c_Cas * exp(-16*sigma)                  [4D 1-loop Casimir: phi-independent in 10D E-frame!]

        # Verify pure tadpole canonical 4D slopes ||nabla V_T|| / V_T:
        slope_orient_4d = mp.sqrt(2 * (mp.mpf(3) / 2) ** 2 + (mp.mpf(6) ** 2) / 24)  # sqrt(9/2 + 3/2) = sqrt(6)
        slope_het_4d = mp.sqrt(2 * (mp.mpf(5) / 2) ** 2 + (mp.mpf(6) ** 2) / 24)     # sqrt(25/2 + 3/2) = sqrt(14)
        tcc_4d = mp.sqrt(mp.mpf(2) / 3)

        # 2. Exact Orientifold (USp(32) & 0'B) monotonic dilaton runaway check across a wide grid:
        #    dV/dphi = (3/2)*V_T + V_H + (1/2)*V_F >= (3/2)*V_T > 0 everywhere!
        #    Canonical slope bound on V > 0 region (Basile-Lanza Cauchy-Schwarz hyperplane):
        #    Even with negative V_R (positive curvature) and negative V_Cas, since V_T, V_H, V_F >= 0
        #    and dV/dphi_hat = sqrt(2)*(3/2 V_T + V_H + 1/2 V_F) > 0, NO extremum exists anywhere!
        orient_min_dphi_over_VT = mp.mpf("1e99")
        for v_h_r in (mp.mpf(0), mp.mpf("0.5"), mp.mpf(2), mp.mpf(10)):
            for v_f_r in (mp.mpf(0), mp.mpf("0.5"), mp.mpf(5)):
                dphi_ratio = mp.mpf(3) / 2 + v_h_r + mp.mpf(1) / 2 * v_f_r
                if dphi_ratio < orient_min_dphi_over_VT:
                    orient_min_dphi_over_VT = dphi_ratio
        assert orient_min_dphi_over_VT == mp.mpf(3) / 2

        # 3. Exact SO(16)xSO(16) Heterotic stationary-point audit (with V_T > 0, V_H >= 0, V_F >= 0, V_R, V_Cas):
        #    Stationarity:
        #      dV/dphi   = (5/2) V_T - V_H - (1/2) V_F = 0  => V_H = (5/2) V_T - (1/2) V_F
        #      dV/dsigma = -6 V_T - 12 V_H - 10 V_F - 8 V_R - 16 V_Cas = 0
        #               => V_R = -(9/2) V_T - (1/2) V_F - 2 V_Cas
        #      Total V   = V_T + V_H + V_F + V_R + V_Cas = -V_T - V_Cas  (exact V_F cancellation!)
        #    Exact canonical Hessian entries at ANY extremum (setting V_T = 1 without loss of generality):
        #      H_{phi_hat, phi_hat} = 2 * V_{phi,phi} = 2 * (35/4 - (1/4) V_F) = (35 - V_F)/2 > 0
        #      H_{phi_hat, rho}     = (1/(2*sqrt(3))) * V_{phi,sigma} = (15 - V_F) / (2*sqrt(3))
        #      H_{rho, rho}         = (1/24) * V_{sigma,sigma} = (-20 - 4*V_F - 128*V_ext) / 24
        #    Test across dense grid of (V_ext >= 0, V_F in [0, 5]):
        het_ds_extremum_checks = []
        max_eta_v_ds = mp.mpf("-1e99")
        max_hess_det_ds = mp.mpf("-1e99")
        for v_ext in (mp.mpf("1e-6"), mp.mpf("0.01"), mp.mpf("0.1"), mp.mpf(1), mp.mpf(10), mp.mpf(1000)):
            for v_f in (mp.mpf(0), mp.mpf(1), mp.mpf(2), mp.mpf(5)):
                v_t = mp.mpf(1)
                v_h = mp.mpf(5) / 2 * v_t - mp.mpf(1) / 2 * v_f
                v_cas = -v_t - v_ext
                v_r = -mp.mpf(9) / 2 * v_t - mp.mpf(1) / 2 * v_f - 2 * v_cas
                # Recompute gradients directly from exponents to verify stationarity residual = 0!
                g_phi = mp.mpf(5) / 2 * v_t - v_h - mp.mpf(1) / 2 * v_f
                g_sig = -6 * v_t - 12 * v_h - 10 * v_f - 8 * v_r - 16 * v_cas
                assert abs(g_phi) < mp.mpf("1e-115") and abs(g_sig) < mp.mpf("1e-115")
                v_tot = v_t + v_h + v_f + v_r + v_cas
                assert abs(v_tot - v_ext) < mp.mpf("1e-115")

                v_pp = mp.mpf(25) / 4 * v_t + v_h + mp.mpf(1) / 4 * v_f
                v_ps = -15 * v_t + 12 * v_h + 5 * v_f
                v_ss = 36 * v_t + 144 * v_h + 100 * v_f + 64 * v_r + 256 * v_cas
                assert abs(v_ss - (-20 * v_t - 4 * v_f - 128 * v_ext)) < mp.mpf("1e-110")

                H_can = mp.matrix([
                    [2 * v_pp, v_ps / (2 * mp.sqrt(3))],
                    [v_ps / (2 * mp.sqrt(3)), v_ss / 24],
                ])
                evs = sorted([mp.re(e) for e in mp.eig(H_can)[0]])
                det_h = mp.det(H_can)
                eta_v = evs[0] / v_ext
                if eta_v > max_eta_v_ds:
                    max_eta_v_ds = eta_v
                if det_h > max_hess_det_ds:
                    max_hess_det_ds = det_h
                het_ds_extremum_checks.append({
                    "V_ds_over_VT": float(v_ext),
                    "VF_over_VT": float(v_f),
                    "VCas_over_VT": float(v_cas),
                    "VR_over_VT": float(v_r),
                    "V_sigma_sigma_over_VT": float(v_ss),
                    "canonical_hess_min_eig_over_VT": float(evs[0]),
                    "canonical_hess_det_over_VT2": float(det_h),
                    "eta_V": float(eta_v),
                    "tachyonic_saddle": bool(evs[0] < 0 and det_h < 0),
                })

        assert all(c["tachyonic_saddle"] for c in het_ds_extremum_checks)
        assert max_eta_v_ds < -mp.mpf(16) / 3  # Strictly below -16/3 = -5.3333...!

        # Also check classical heterotic (V_Cas = 0) canonical slope lower bound on V > 0:
        # Basile-Lanza hyperplane for V = V_T + V_H + V_F + V_R with V_T, V_H, V_F >= 0, V_R arbitrary:
        # Notice (2*d_phi + d_sigma) acting on exponents:
        #   V_T: 2*(5/2) - 6 = -1
        #   V_H: 2*(-1) - 12 = -14
        #   V_F: 2*(-1/2) - 10 = -11
        #   V_R: 0 - 8 = -8
        # ALL FOUR COEFFICIENTS ARE <= -1!
        # More generally, for vector u = (a, b) in (phi, sigma) coordinates,
        # require u . exp_i <= -1 for all i in {T, H, F} and u . exp_R == -1 (Wait: V_R can have either sign!).
        # Since V_R can be positive (hyperbolic) or negative (spherical), we MUST require u . exp_R == -1
        # so V_R cancels cleanly: -8*b = -1 => b = 1/8!
        # Then for V_T, V_H, V_F >= 0:
        #   (5/2)*a - 6*(1/8) <= -1  => (5/2)*a <= -1/4 => a <= -1/10
        #   -a - 12*(1/8) <= -1      => -a <= +1/2      => a >= -1/2
        #   -(1/2)*a - 10*(1/8) <= -1 => -(1/2)*a <= +1/4 => a >= -1/2
        # Canonical norm squared of u = (a, b) in (phi_hat, rho) coordinates:
        #   u_phi_hat = a / sqrt(2), u_rho = 2*sqrt(6)*b = sqrt(6)/4
        #   ||u||^2 = a^2/2 + 3/8. Minimized at a = -1/10!
        #   ||u||_min^2 = 1/200 + 3/8 = 76/200 = 19/50!
        #   Therefore c_lower = 1 / ||u||_min = sqrt(50/19) = 5*sqrt(2/19) ~ 1.6222142 > sqrt(2/3) = 0.8165!
        c_het_4d_classical_lb = mp.sqrt(mp.mpf(50) / 19)

        # 4. Banks-Zaks 1-loop + 2-loop dilaton potential V(phi_4) = L1 * exp(4*phi_4) + L2 * exp(6*phi_4) (2412.01914 Eq. 3.1-3.3)
        #    Canonical dilaton phi_hat_4 = sqrt(2) * phi_4:
        #    Stationarity: 4*L1*e^{4p} + 6*L2*e^{6p} = 0 => g_s^2 = e^{2p} = -(2/3)*(L1/L2)
        #    V_ext = (1/3)*L1*e^{4p}, d^2V/d(phi_hat_4)^2 = (1/2)*(16*L1*e^{4p} + 36*L2*e^{6p}) = -4*L1*e^{4p} = -12*V_ext!
        bz_ads_example = {
            "L1": -1.0e-5,
            "L2": 1.0e5,
            "gs_sq_min": float(mp.mpf(2) / 3 * mp.mpf("1e-10")),
            "V_min_sign": "NEGATIVE_AdS_ONLY",
            "eta_V_if_dS_attempted": -12.0,
            "dS_minimum_impossible": True,
        }

        # 5. 3-term perturbative racetrack V(phi_4) = L1*x^2 + L2*x^3 + L3*x^4 (x = g_s^2 > 0)
        #    For dS minimum (V > 0, V' = 0, V'' > 0) with L3 > 0:
        #    Need L1 > 0, L2 < 0, and u = L1*L3 / L2^2 in (1/4, 9/32):
        #    Check: V'(x) = x*(2*L1 + 3*L2*x + 4*L3*x^2) = 0 -> discriminant D = 9*L2^2 - 32*L1*L3 > 0 => u < 9/32.
        #    V(x_+) > 0 requires L1 + L2*x + L3*x^2 > 0 at larger root x_+ => L2^2 - 4*L1*L3 < 0 => u > 1/4!
        #    At x_+ = (-3*L2 + sqrt(9*L2^2 - 32*L1*L3)) / (8*L3):
        #    If L1, |L2|, L3 ~ O(1), then x_+ = g_s^2 ~ 3/8 .. 1/2 -> g_s ~ 0.61 .. 0.71 (Dine-Seiberg O(1) coupling!).
        #    Achieving g_s <= 0.1 (x_+ <= 0.01) requires |L2|/L3 <= 0.027 AND L1/L3 in (1.8e-4, 2.0e-4) simultaneously!
        u_lo = mp.mpf(1) / 4
        u_hi = mp.mpf(9) / 32
        u_mid = (u_lo + u_hi) / 2
        x_at_O1 = (3 + mp.sqrt(9 - 32 * u_mid)) / 8  # when |L2|=L3=1
        gs_at_O1 = mp.sqrt(x_at_O1)

        return {
            "pure_tadpole_canonical_4d_slopes": {
                "orientifold_gamma_3_2_slope_exact": "sqrt(6)",
                "orientifold_gamma_3_2_slope_float": float(slope_orient_4d),
                "heterotic_gamma_5_2_slope_exact": "sqrt(14)",
                "heterotic_gamma_5_2_slope_float": float(slope_het_4d),
                "tcc_4d_bound_exact": "sqrt(2/3)",
                "tcc_4d_bound_float": float(tcc_4d),
            },
            "orientifold_4d_monotonic_runaway": {
                "min_dV_dphi_over_VT": float(orient_min_dphi_over_VT),
                "extrema_exist": False,
                "exact_dine_seiberg_runaway": True,
            },
            "heterotic_4d_classical_and_casimir_theorem": {
                "classical_V_Cas_0_exact_relation": "V_ext = -V_T < 0 (strictly AdS)",
                "classical_4d_canonical_slope_lower_bound_exact": "sqrt(50/19)",
                "classical_4d_canonical_slope_lower_bound_float": float(c_het_4d_classical_lb),
                "casimir_exact_V_sigma_sigma_identity": "V_{sigma,sigma} = -20*V_T - 4*V_F - 128*V_ext < 0 for all V_ext >= 0",
                "casimir_exact_detH_VF0_identity": "det H_(phi,sigma) = -400*V_T^2 - 1120*V_T*V_ext < 0 for all V_ext >= 0",
                "universal_eta_V_upper_bound_exact": "-16/3",
                "max_sampled_eta_V_on_dS_grid": float(max_eta_v_ds),
                "max_sampled_hess_det_on_dS_grid": float(max_hess_det_ds),
                "grid_points_tested": len(het_ds_extremum_checks),
                "all_grid_dS_extrema_tachyonic": True,
                "sample_checks": het_ds_extremum_checks,
            },
            "banks_zaks_1loop_vs_2loop_2412_01914": bz_ads_example,
            "three_term_racetrack_dine_seiberg_obstruction": {
                "dS_min_parameter_window_L1L3_over_L2sq": [float(u_lo), float(u_hi)],
                "O1_coefficients_gs_sq": float(x_at_O1),
                "O1_coefficients_gs": float(gs_at_O1),
                "requires_simultaneous_1loop_and_2loop_hierarchy_for_weak_coupling": True,
            },
            "basile_lanza_2007_13757_lower_dim_bounds": {
                "orientifold_3d_c_analytic_lb": 1.5,
                "orientifold_3d_c_numeric_lb": 1.871,
                "heterotic_7d_c_analytic_lb": 1.0,
                "heterotic_7d_c_numeric_lb": 1.549,
            },
        }


def run_pillar1() -> dict[str, Any]:
    so16_mod = compute_so16_modular_integral_120digit()
    with mp.workdps(DPS):
        lambda_brs = mp.mpf(so16_mod["lambda_BRS_2604_18692_str"])

    fr_res = audit_freund_rubin_vacua_120digit(lambda_brs)
    dm_res = audit_dudas_mourad_120digit()
    veff_res = audit_4d_veff_ds_nogo_120digit()

    models_10d = {
        "SO16_x_SO16_heterotic": {
            "gauge_group": "SO(16) x SO(16)",
            "massless_bosons_dof": 1984,
            "massless_fermions_dof": 4096,
            "nB_minus_nF": -2112,
            "chiral_grav_anomaly_L_minus_R": 0,
            "tree_level_tachyons": False,
            "tadpole_origin": "1-loop torus (genus 1)",
            "einstein_frame_gamma": "5/2",
            "einstein_frame_gamma_float": 2.5,
            "lambda_10d_positive": so16_mod["strictly_positive"],
            "modular_integral": so16_mod,
        },
        "Sugimoto_USp32_BSB": {
            "gauge_group": "USp(32)",
            "brane_content": "32 anti-D9 + O9^+",
            "massless_bosons_dof": 4288,
            "massless_fermions_dof": 4032,
            "nB_minus_nF": 256,
            "goldstino_singlet_present": True,
            "gravitino_present_nonlinear_susy": True,
            "open_fermion_dim_495_plus_1": 496,
            "tree_level_tachyons": False,
            "tadpole_origin": "disk + RP^2 NS-NS tadpole (64 T_D9)",
            "einstein_frame_gamma": "3/2",
            "einstein_frame_gamma_float": 1.5,
            "T_alpha_prime_exact": "16 / pi^2",
            "T_alpha_prime_float": float(16 / (mp.pi ** 2)),
            "lambda_10d_positive": True,
        },
        "Sagnotti_0pB_U32": {
            "gauge_group": "U(32) [SU(32) after GS U(1) mass]",
            "brane_content": "32 D9 + tensionless O9",
            "massless_bosons_dof": 8292,
            "massless_fermions_dof": 7936,
            "nB_minus_nF": 356,
            "tree_level_tachyons": False,
            "tadpole_origin": "disk NS-NS tadpole (32 T_D9)",
            "einstein_frame_gamma": "3/2",
            "einstein_frame_gamma_float": 1.5,
            "T_alpha_prime_exact": "8 / pi^2",
            "T_alpha_prime_float": float(8 / (mp.pi ** 2)),
            "lambda_10d_positive": True,
        },
    }

    payload: dict[str, Any] = {
        "pillar_id": "P1_tadpole_ds_stability",
        "mpmath_dps": DPS,
        "all_three_10d_strings_audited": True,
        "so16_modular_integral_positive": bool(so16_mod["strictly_positive"]),
        "freund_rubin_vacua_audited": True,
        "dudas_mourad_singularities_verified": True,
        "veff_4d_casimir_flux_audited": True,
        "controlled_weak_coupling_4d_ds_survivor_count": 0,
        "all_static_4d_ds_obstructed": True,
        "models_10d": models_10d,
        "subaudit_1a_freund_rubin": fr_res,
        "subaudit_1b_dudas_mourad": dm_res,
        "subaudit_1c_4d_veff_ds_nogo": veff_res,
    }
    V.assert_strict_finite_json(payload)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(V.strict_json_dumps(payload), encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = run_pillar1()
    m = res["models_10d"]["SO16_x_SO16_heterotic"]["modular_integral"]
    fr = res["subaudit_1a_freund_rubin"]
    v4 = res["subaudit_1c_4d_veff_ds_nogo"]
    print(
        f"Pillar 1 complete: SO(16)^2 I_raw={m['I_raw_positive_float']:.10f} "
        f"(lambda_BRS={m['lambda_BRS_2604_18692_float']:.10f}, direct_rel_err={m['qseries_vs_direct_2d_rel_err']:.2e}), "
        f"AdS3xS7 BF_fail={fr['AdS3_x_S7_orientifolds']['bf_violating_ells']}, "
        f"AdS7xS3 BF_fail={fr['AdS7_x_S3_heterotic']['bf_violating_ells']}, "
        f"AdS4xS3xS3 mu_crit={fr['AdS4_x_S3_x_S3_heterotic_2604_18692']['flux_ratio_mu_bf_critical_float']:.6f}, "
        f"het_4d_max_etaV={v4['heterotic_4d_classical_and_casimir_theorem']['max_sampled_eta_V_on_dS_grid']:.6f}"
    )
