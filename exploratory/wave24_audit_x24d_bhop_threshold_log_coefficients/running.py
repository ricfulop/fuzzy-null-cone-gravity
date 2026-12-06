"""Own two-loop SM -> MSSM gauge running with a fixed-step RK4 integrator (no 24D code).

Two routes:
* route "mz" (24D's default convention, needed to reproduce 3.171 and 2.902):
  g1, g2 from alpha_em(MZ)^-1 = 127.93 and s_W^2 = 0.23122 (MS-bar), run with the SM system
  to m_t; alpha_s run with five-flavour two-loop QCD to m_t; y_t and lambda start at m_t
  from the Buttazzo et al. fits (arXiv:1307.3536, Eqs. 60-64).
* route "top": all MS-bar couplings at m_t from the same fits.
At M_S: 1/alpha_i^DR = 1/alpha_i^MS - C_A(i)/(12 pi), C_A = (0, 2, 3); y_t^MSSM =
y_t^SM / sin(beta) * (1 + k(g1^2/120 + 3 g2^2/8 - 4 g3^2/3)).  Then MSSM to M_str =
5.27e17 g_str GeV.  Offsets are (1/alpha1 - 1/alpha2, 1/alpha3 - 1/alpha2) at M_str.
"""
from math import log, pi, sqrt

K = 1.0 / (16.0 * pi * pi)

SM_B = (41 / 10, -19 / 6, -7.0)
SM_BB = ((199 / 50, 27 / 10, 44 / 5), (9 / 10, 35 / 6, 12.0), (11 / 10, 9 / 2, -26.0))
SM_D = (17 / 10, 3 / 2, 2.0)
MSSM_B = (33 / 5, 1.0, -3.0)
MSSM_BB = ((199 / 25, 27 / 5, 88 / 5), (9 / 5, 25.0, 24.0), (11 / 5, 9.0, 14.0))
MSSM_D = (26 / 5, 6.0, 4.0)

MZ = 91.1876
ALPHA_EM_INV_MZ = 127.93
SW2_MZ = 0.23122
MSTR_PER_G = 5.27e17


def gauge_part(g, yt2, b, bb, d):
    sq = [x * x for x in g]
    return [K * g[i] ** 3 * (b[i] + K * (sum(bb[i][j] * sq[j] for j in range(3)) - d[i] * yt2))
            for i in range(3)]


def sm_rhs(y):
    g1, g2, g3, yt, lam = y
    a, b, c = g1 * g1, g2 * g2, g3 * g3
    y2 = yt * yt
    dg = gauge_part((g1, g2, g3), y2, SM_B, SM_BB, SM_D)
    one = 4.5 * y2 - 17 / 20 * a - 9 / 4 * b - 8 * c
    two = (-12 * y2 * y2 + y2 * (393 / 80 * a + 225 / 16 * b + 36 * c - 12 * lam)
           + 1187 / 600 * a * a - 9 / 20 * a * b + 19 / 15 * a * c - 23 / 4 * b * b
           + 9 * b * c - 108 * c * c + 6 * lam * lam)
    dyt = K * yt * (one + K * two)
    dlam = K * (24 * lam * lam - 6 * y2 * y2 + 9 / 8 * b * b + 9 / 20 * a * b + 27 / 200 * a * a
                + lam * (12 * y2 - 9 * b - 9 / 5 * a))
    return dg + [dyt, dlam]


def mssm_rhs(y):
    g1, g2, g3, yt = y
    y2 = yt * yt
    dg = gauge_part((g1, g2, g3), y2, MSSM_B, MSSM_BB, MSSM_D)
    dyt = K * yt * (6 * y2 - 13 / 15 * g1 * g1 - 3 * g2 * g2 - 16 / 3 * g3 * g3)
    return dg + [dyt]


def qcd5_rhs(y):
    g = y[0]
    return [-K * g ** 3 * (23 / 3 + K * 116 / 3 * g * g)]


def rk4(rhs, y0, mu0, mu1, steps):
    t0, t1 = log(mu0), log(mu1)
    h = (t1 - t0) / steps
    y = list(y0)
    for _ in range(steps):
        k1 = rhs(y)
        k2 = rhs([a + 0.5 * h * b for a, b in zip(y, k1)])
        k3 = rhs([a + 0.5 * h * b for a, b in zip(y, k2)])
        k4 = rhs([a + h * b for a, b in zip(y, k3)])
        y = [a + h / 6 * (p + 2 * q + 2 * r + s) for a, p, q, r, s in zip(y, k1, k2, k3, k4)]
    return y


def buttazzo(mt, alpha_s, mh, mw):
    """MS-bar couplings at mu = m_t (arXiv:1307.3536)."""
    dm = mt - 173.34
    ds = (alpha_s - 0.1184) / 0.0007
    dw = (mw - 80.384) / 0.014
    gy = 0.35830 + 0.00011 * dm - 0.00020 * dw
    g2 = 0.64779 + 0.00004 * dm + 0.00011 * dw
    g3 = 1.1666 + 0.00314 * ds - 0.00046 * dm
    yt = 0.93690 + 0.00556 * dm - 0.00042 * ds
    lam = 0.12604 + 0.00206 * (mh - 125.15) - 0.00004 * dm
    return sqrt(5 / 3) * gy, g2, g3, yt, lam


def inverse_alphas(g):
    return [4 * pi / (x * x) for x in g]


def run(ms, g_str, alpha_s, mt, *, mh=125.1, mw=80.3692, tan_beta=1.0, route="mz", steps=600):
    """Return dict with SM 1/alpha at M_S (MS-bar), DR-bar values, MSSM 1/alpha at M_str."""
    g1t, g2t, g3t, yt, lam = buttazzo(mt, alpha_s, mh, mw)
    if route == "mz":
        a_em = 1 / ALPHA_EM_INV_MZ
        a1 = 5 / 3 * a_em / (1 - SW2_MZ)
        a2 = a_em / SW2_MZ
        start = [sqrt(4 * pi * a1), sqrt(4 * pi * a2), sqrt(4 * pi * alpha_s), yt, lam]
        at_mt = rk4(sm_rhs, start, MZ, mt, max(40, steps // 10))
        g3_5f = rk4(qcd5_rhs, [sqrt(4 * pi * alpha_s)], MZ, mt, max(40, steps // 10))[0]
        g1t, g2t, g3t = at_mt[0], at_mt[1], g3_5f
    elif route != "top":
        raise ValueError(route)
    at_ms = rk4(sm_rhs, [g1t, g2t, g3t, yt, lam], mt, ms, steps)
    inv_ms = inverse_alphas(at_ms[:3])
    inv_dr = [x - c / (12 * pi) for x, c in zip(inv_ms, (0, 2, 3))]
    a, b, c = (x * x for x in at_ms[:3])
    yt_mssm = at_ms[3] * sqrt(1 + 1 / tan_beta ** 2) * (1 + K * (a / 120 + 3 * b / 8 - 4 * c / 3))
    start = [sqrt(4 * pi / x) for x in inv_dr] + [yt_mssm]
    mstr = MSTR_PER_G * g_str
    at_str = rk4(mssm_rhs, start, ms, mstr, steps)
    inv_str = inverse_alphas(at_str[:3])
    return {"inv_ms": inv_ms, "inv_dr": inv_dr, "inv_str": inv_str, "mstr": mstr,
            "offsets": [inv_str[0] - inv_str[1], inv_str[2] - inv_str[1]]}


def target(ms, g_str, alpha_s, mt, **kw):
    off = run(ms, g_str, alpha_s, mt, **kw)["offsets"]
    return [2 * pi * x for x in off]


def projection(t):
    """y.t with y = (-1, 2/5)."""
    return -t[0] + 0.4 * t[1]


if __name__ == "__main__":
    for ms in (1e10, 1e11, 1e12):
        print(ms, run(ms, 0.7, 0.118, 172.57)["offsets"])
