"""Independent LVS stretch arithmetic for Audit X23G (auditor code; nothing imported from 23G/X23E).

Conventions (checked against 1206.5237 Eqs. (8),(94)-(95) and 2106.11964 Eq. (5.47)):
  V = (1/6) kappa_ijk t^i t^j t^k,  tau_s = (1/2) kappa_sss t_s^2 for a diagonal divisor,
  so V contains - d tau_s^(3/2) with d = sqrt(2/kappa)/3;
  xi = -chi_hat zeta(3) / (2 (2 pi)^3),  K = -2 ln(V + xi / (2 g_s^(3/2))),
  u = g_s tau_s (string-frame four-cycle volume in units of l_s^4 up to 2 pi factors).
Leading LVS stationarity for N identical diagonal holes: N d u^(3/2) = xi / 2.
"""
from fractions import Fraction as F
import math

import mpmath as mp

ZETA3 = mp.zeta(3)


def xi_of(chi_hat):
    return -mp.mpf(chi_hat) * ZETA3 / (2 * (2 * mp.pi) ** 3)


def d_of(kappa):
    return mp.sqrt(mp.mpf(2) / kappa) / 3


def u_leading(chi_hat, kappa, n_holes=1):
    xi = xi_of(chi_hat)
    if xi <= 0:
        return None
    return (xi / (2 * n_holes * d_of(kappa))) ** (mp.mpf(2) / 3)


def chi_threshold(kappa, n_holes=1, u_target=2):
    """|chi_hat| at which u_leading = u_target: 2 N d u^(3/2) = xi."""
    xi = 2 * n_holes * d_of(kappa) * mp.mpf(u_target) ** mp.mpf(1.5)
    return xi * 2 * (2 * mp.pi) ** 3 / ZETA3


def u_cubed_exact(chi_hat, kappa, n_holes, pi_q, zeta_q):
    """u^3 = 9 kappa chi^2 zeta^2 / (32 N^2 (2 pi)^6), evaluated at rational pi, zeta."""
    return F(9 * kappa * chi_hat ** 2) * zeta_q ** 2 / (32 * n_holes ** 2 * (2 * pi_q) ** 6)


# Rational enclosures (proved in Lean as hypotheses-free decide checks on the rationals;
# the enclosure of the transcendental itself is verified in tests by series bounds).
PI_LO, PI_HI = F(314159265, 100000000), F(314159266, 100000000)
ZETA_LO, ZETA_HI = F(120205690, 100000000), F(120205691, 100000000)


def u_cubed_bounds(chi_hat, kappa, n_holes):
    lo = u_cubed_exact(chi_hat, kappa, n_holes, PI_HI, ZETA_LO)
    hi = u_cubed_exact(chi_hat, kappa, n_holes, PI_LO, ZETA_HI)
    return lo, hi


def stretch_grade(chi_hat, kappa, n_holes):
    if chi_hat >= 0:
        return "FAIL"
    lo, hi = u_cubed_bounds(chi_hat, kappa, n_holes)
    if lo >= 8:
        return "PASS"
    if hi < 8:
        return "FAIL"
    return "OPEN"


# ---------------------------------------------------------------------------
# Full N=1 supergravity check (no large-volume expansion of K^{i jbar}).
# One big cycle (tau_b) and one diagonal hole (tau_s); the hole axion sits at its minimum.
# ---------------------------------------------------------------------------

def sugra_potential(tb, ts, p):
    """V_F = e^K (K^{a bbar} D_a W D_bbar Wbar - 3|W|^2) with exact 2x2 Kahler inverse.

    Volume V = alpha tb^(3/2) - d ts^(3/2); K = -2 ln(V + xh/2), xh = xi g_s^(-3/2);
    W = W0 - A exp(-a T_s) (relative sign chosen at the axion minimum; real positive W0, A).
    Overall positive constants from the frozen dilaton and complex structure are dropped.
    """
    alpha, d, xh, a, A, W0 = p["alpha"], p["d"], p["xh"], p["a"], p["A"], p["W0"]
    tb, ts = mp.mpf(tb), mp.mpf(ts)
    # derivatives of Vol w.r.t. (tb, ts); K depends on Re T only through tau
    V = alpha * tb ** 1.5 - d * ts ** 1.5
    Y = V + xh / 2
    Vb, Vs = 1.5 * alpha * tb ** 0.5, -1.5 * d * ts ** 0.5
    Vbb, Vss = 0.75 * alpha * tb ** -0.5, -0.75 * d * ts ** -0.5
    # K = -2 ln Y; with T = tau + i theta, d/dT = (1/2) d/dtau, so K_{T Tbar} = (1/4) d^2K/dtau^2
    Kb, Ks = -2 * Vb / Y, -2 * Vs / Y
    Kbb = -2 * (Vbb / Y - Vb * Vb / Y ** 2)
    Kss = -2 * (Vss / Y - Vs * Vs / Y ** 2)
    Kbs = -2 * (-Vb * Vs / Y ** 2)
    M = mp.matrix([[Kbb / 4, Kbs / 4], [Kbs / 4, Kss / 4]])
    Minv = M ** -1
    e = A * mp.e ** (-a * ts)
    Wv = W0 - e
    # D_T W = d_T W + K_T W, K_T = (1/2) dK/dtau
    DbW = (Kb / 2) * Wv
    DsW = a * e + (Ks / 2) * Wv
    D = [DbW, DsW]
    term = sum(Minv[i, j] * D[i] * D[j] for i in range(2) for j in range(2))
    return mp.e ** (-2 * mp.log(Y)) * (term - 3 * Wv ** 2)


def sugra_minimum(p, tb0, ts0, steps=60):
    """Newton iteration on (ln tb, ts) for grad V_F = 0, high precision."""
    x = [mp.log(tb0), mp.mpf(ts0)]

    def f(lx, ts):
        return sugra_potential(mp.e ** lx, ts, p)

    for _ in range(steps):
        g = [mp.diff(lambda y: f(y, x[1]), x[0]), mp.diff(lambda y: f(x[0], y), x[1])]
        H = mp.matrix(2, 2)
        H[0, 0] = mp.diff(lambda y: f(y, x[1]), x[0], 2)
        H[1, 1] = mp.diff(lambda y: f(x[0], y), x[1], 2)
        H[0, 1] = H[1, 0] = mp.diff(f, (x[0], x[1]), (1, 1))
        step = H ** -1 * mp.matrix(g)
        x = [x[0] - step[0], x[1] - step[1]]
        if max(abs(step[0]), abs(step[1])) < mp.mpf(10) ** (-(mp.mp.dps // 2)):
            break
    tb, ts = mp.e ** x[0], x[1]
    H = mp.matrix(2, 2)
    H[0, 0] = mp.diff(lambda y: f(y, x[1]), x[0], 2)
    H[1, 1] = mp.diff(lambda y: f(x[0], y), x[1], 2)
    H[0, 1] = H[1, 0] = mp.diff(f, (x[0], x[1]), (1, 1))
    eig = mp.eig(H)[0]
    return tb, ts, [mp.re(v) for v in eig], f(x[0], x[1])


def sugra_check(chi_hat, kappa, g_s, a, A=1, W0=10, alpha=None):
    """Compare the exact-SUGRA stationary g_s tau_s with u_lead + g_s/(3a)."""
    mp.mp.dps = 30
    u0 = u_leading(chi_hat, kappa, 1)
    ts0 = u0 / g_s + 1 / (3 * mp.mpf(a))
    # large-volume estimate for the volume: V ~ (3 d sqrt(ts) W0 / (4 a A)) e^{a ts}
    V0 = 3 * d_of(kappa) * mp.sqrt(ts0) * W0 / (4 * a * A) * mp.e ** (a * ts0)
    # the no-scale cancellation leaves terms of relative size 1/V: carry 2 log10(V) + 40 digits
    mp.mp.dps = int(2 * mp.log10(V0)) + 40
    d = d_of(kappa)
    a = mp.mpf(a) if not isinstance(a, mp.mpf) else a
    alpha = alpha if alpha is not None else d  # any positive constant; result independent
    xh = xi_of(chi_hat) / mp.mpf(g_s) ** 1.5
    p = {"alpha": mp.mpf(alpha), "d": d, "xh": xh, "a": mp.mpf(a), "A": mp.mpf(A), "W0": mp.mpf(W0)}
    u0 = u_leading(chi_hat, kappa, 1)
    ts0 = u0 / g_s + 1 / (3 * mp.mpf(a))
    V0 = 3 * d * mp.sqrt(ts0) * W0 / (4 * a * A) * mp.e ** (a * ts0)
    tb0 = ((V0 + d * ts0 ** 1.5) / alpha) ** (mp.mpf(2) / 3)
    tb, ts, eig, val = sugra_minimum(p, tb0, ts0)
    return {
        "u_sugra": g_s * ts, "u_leading": u0, "u_first_order": u0 + mp.mpf(g_s) / (3 * a),
        "volume": alpha * tb ** 1.5 - d * ts ** 1.5, "hessian_eigs_lnTb_tau_s": eig,
        "V_at_min": val,
    }
