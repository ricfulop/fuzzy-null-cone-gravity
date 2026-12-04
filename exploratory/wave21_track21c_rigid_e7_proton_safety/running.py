"""Two-loop gauge running (route B3 and the A_S factors), own implementation.

SM below M_SUSY, MSSM above (single threshold), two-loop gauge with one-loop third-family
Yukawas, MSbar -> DRbar conversion at M_SUSY, tree Yukawa matching with tan(beta).
Integrator: scipy solve_ivp (DOP853, rtol 1e-11). Cross-check: X16B's fixed-step RK4 code
(x16b_running_copy.py, dd4807d) on identical inputs.
Coefficients: Machacek-Vaughn (SM), Martin-Vaughn (MSSM), GUT-normalized g1.
"""
from __future__ import annotations

import math

from scipy.integrate import solve_ivp

MZ = 91.1876
ALPHA_EM_INV = 127.930
SIN2W = 0.23122
ALPHA_S = 0.1180
ALPHA_S_SIGMA = 0.0009
YUK_MZ = (0.990, 0.0165, 0.0100)          # y_t, y_b, y_tau (SM, MZ); same benchmark inputs as X16B

B1 = {"SM": (4.1, -19.0 / 6.0, -7.0), "MSSM": (6.6, 1.0, -3.0)}
B2 = {"SM": ((3.98, 2.7, 8.8), (0.9, 35.0 / 6.0, 12.0), (1.1, 4.5, -26.0)),
      "MSSM": ((7.96, 5.4, 17.6), (1.8, 25.0, 24.0), (2.2, 9.0, 14.0))}
CY = {"SM": ((1.7, 0.5, 1.5), (1.5, 1.5, 0.5), (2.0, 2.0, 0.0)),
      "MSSM": ((5.2, 2.8, 3.6), (6.0, 6.0, 2.0), (4.0, 4.0, 0.0))}


def rhs(model, yuk=True):
    b, B, Cy = B1[model], B2[model], CY[model]
    k16 = 1.0 / (16 * math.pi ** 2)

    def f(t, s):
        ainv = s[:3]
        al = [1.0 / x for x in ainv]
        g2 = [4 * math.pi * x for x in al]
        yt, yb, yl = s[3:] if yuk else (0.0, 0.0, 0.0)
        y2 = (yt * yt, yb * yb, yl * yl)
        d = []
        for i in range(3):
            two = sum(B[i][j] * al[j] for j in range(3)) / (8 * math.pi ** 2)
            ycon = sum(Cy[i][k] * y2[k] for k in range(3)) / (32 * math.pi ** 3)
            d.append(-b[i] / (2 * math.pi) - two + ycon)
        if model == "SM":
            dyt = yt * (4.5 * y2[0] + 1.5 * y2[1] + y2[2] - (0.85 * g2[0] + 2.25 * g2[1] + 8 * g2[2]))
            dyb = yb * (1.5 * y2[0] + 4.5 * y2[1] + y2[2] - (0.25 * g2[0] + 2.25 * g2[1] + 8 * g2[2]))
            dyl = yl * (3 * y2[0] + 3 * y2[1] + 2.5 * y2[2] - (2.25 * g2[0] + 2.25 * g2[1]))
        else:
            dyt = yt * (6 * y2[0] + y2[1] - (13 / 15 * g2[0] + 3 * g2[1] + 16 / 3 * g2[2]))
            dyb = yb * (y2[0] + 6 * y2[1] + y2[2] - (7 / 15 * g2[0] + 3 * g2[1] + 16 / 3 * g2[2]))
            dyl = yl * (3 * y2[1] + 4 * y2[2] - (1.8 * g2[0] + 3 * g2[1]))
        if not yuk:
            dyt = dyb = dyl = 0.0
        return d + [k16 * dyt, k16 * dyb, k16 * dyl]
    return f


def integrate(state, t0, t1, model, yuk=True):
    sol = solve_ivp(rhs(model, yuk), (t0, t1), state, method="DOP853", rtol=1e-11, atol=1e-13)
    assert sol.success
    return list(sol.y[:, -1])


def low_scale_state(alpha_s=ALPHA_S):
    a1 = 0.6 * ALPHA_EM_INV * (1 - SIN2W)
    a2 = ALPHA_EM_INV * SIN2W
    a3 = 1.0 / alpha_s
    return [a1, a2, a3, *YUK_MZ]


def couplings_at(mu_list, msusy, alpha_s=ALPHA_S, tan_beta=10.0, two_loop=True, yuk=True):
    """alpha_i^-1 at M_Z, M_SUSY (SM side, MSbar), M_SUSY (MSSM side, DRbar) and each mu in mu_list (MSSM)."""
    s = low_scale_state(alpha_s)
    tz, ts = math.log(MZ), math.log(msusy)
    s_ms = integrate(s, tz, ts, "SM", yuk)
    s_dr = list(s_ms)
    s_dr[1] -= 2.0 / (12 * math.pi)
    s_dr[2] -= 3.0 / (12 * math.pi)
    sb = math.sin(math.atan(tan_beta))
    cb = math.cos(math.atan(tan_beta))
    s_dr[3] /= sb
    s_dr[4] /= cb
    s_dr[5] /= cb
    out = {"MZ": s[:3], "MSUSY_SM": s_ms[:3], "MSUSY_MSSM": s_dr[:3]}
    cur, tcur = s_dr, ts
    for mu in sorted(mu_list):
        tm = math.log(mu)
        cur = integrate(cur, tcur, tm, "MSSM", yuk)
        tcur = tm
        out[mu] = cur[:3]
    return out


def unification(msusy, alpha_s=ALPHA_S, tan_beta=10.0):
    """alpha_1 = alpha_2 crossing in the MSSM: (M_GUT, alpha_GUT^-1, alpha_3^-1 there)."""
    base = couplings_at([], msusy, alpha_s, tan_beta)
    s = low_scale_state(alpha_s)
    tz, ts = math.log(MZ), math.log(msusy)
    s_ms = integrate(s, tz, ts, "SM")
    s_dr = list(s_ms)
    s_dr[1] -= 2.0 / (12 * math.pi)
    s_dr[2] -= 3.0 / (12 * math.pi)
    tb = math.atan(tan_beta)
    s_dr[3] /= math.sin(tb)
    s_dr[4] /= math.cos(tb)
    s_dr[5] /= math.cos(tb)

    def event(t, y):
        return y[0] - y[1]
    event.terminal = True
    sol = solve_ivp(rhs("MSSM"), (ts, math.log(1e19)), s_dr, method="DOP853", rtol=1e-12, atol=1e-13,
                    events=event)
    assert sol.status == 1, "no alpha1 = alpha2 crossing below 1e19 GeV"
    tg = sol.t_events[0][0]
    yg = sol.y_events[0][0]
    return math.exp(tg), yg[0], yg[2], base


def a_s_factors(msusy, mx, alpha_s=ALPHA_S, tan_beta=10.0):
    """A_S1, A_S2 of 2003.03285 Eq. (17) with mu_GUT = mx (couplings from this running)."""
    c = couplings_at([mx], msusy, alpha_s, tan_beta)
    a_z = [1 / x for x in c["MZ"]]
    a_s_sm = [1 / x for x in c["MSUSY_SM"]]
    a_s_ms = [1 / x for x in c["MSUSY_MSSM"]]
    a_g = [1 / x for x in c[mx]]
    sm_part1 = (a_z[2] / a_s_sm[2]) ** (2 / 7) * (a_z[1] / a_s_sm[1]) ** (27 / 38) * (a_z[0] / a_s_sm[0]) ** (-11 / 82)
    sm_part2 = (a_z[2] / a_s_sm[2]) ** (2 / 7) * (a_z[1] / a_s_sm[1]) ** (27 / 38) * (a_z[0] / a_s_sm[0]) ** (-23 / 82)
    ms_part1 = (a_s_ms[2] / a_g[2]) ** (4 / 9) * (a_s_ms[1] / a_g[1]) ** (-1.5) * (a_s_ms[0] / a_g[0]) ** (-1 / 18)
    ms_part2 = (a_s_ms[2] / a_g[2]) ** (4 / 9) * (a_s_ms[1] / a_g[1]) ** (-1.5) * (a_s_ms[0] / a_g[0]) ** (-23 / 198)
    return ms_part1 * sm_part1, ms_part2 * sm_part2


if __name__ == "__main__":
    for ms in (1e3, 2e3, 1e4, 1e5):
        mg, ag, a3g, _ = unification(ms)
        print("MSUSY %.0e  M_GUT %.4e  alpha_GUT^-1 %.4f  alpha3^-1(M_GUT) %.4f" % (ms, mg, ag, a3g),
              "A_S", a_s_factors(ms, mg))
