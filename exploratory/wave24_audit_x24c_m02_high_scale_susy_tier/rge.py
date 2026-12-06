"""Independent SM (2/3-loop) and MSSM (2-loop) running for the X24C gauge and Higgs probes.

Conventions: g1 is GUT-normalised (g1^2 = 5/3 gY^2); lambda multiplies |H|^4 (m_h^2 = 2 lambda v^2,
v = 246 GeV).  SM beta functions are transcribed from Buttazzo et al. 1307.3536 App. B (Eqs. 96-101,
y_b = y_tau = 0).  MSSM two-loop gauge coefficients are the standard Martin-Vaughn values.
State vector: [g1^2, g2^2, g3^2, yt^2, lambda]; derivatives are taken in t = ln(mu).
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp

import common as C

K1 = 1.0 / (16 * math.pi ** 2)


def sm_beta(t, y, loops=2):
    g1, g2, g3, yt, lam = y           # squared couplings g_i^2, yt^2 and lambda
    k1, k2, k3 = K1, K1 ** 2, K1 ** 3
    # d/d ln mu^2 forms (Buttazzo App. B), multiplied by 2 at the end
    b1 = g1 ** 2 * (k1 * 41 / 10 + k2 * (44 * g3 / 5 + 27 * g2 / 10 + 199 * g1 / 50 - 17 * yt / 10))
    b2 = g2 ** 2 * (k1 * (-19 / 6) + k2 * (12 * g3 + 35 * g2 / 6 + 9 * g1 / 10 - 3 * yt / 2))
    b3 = g3 ** 2 * (k1 * (-7) + k2 * (-26 * g3 + 9 * g2 / 2 + 11 * g1 / 10 - 2 * yt))
    byt = yt * (k1 * (9 * yt / 2 - 8 * g3 - 9 * g2 / 4 - 17 * g1 / 20)
                + k2 * (yt * (-12 * yt - 12 * lam + 36 * g3 + 225 * g2 / 16 + 393 * g1 / 80)
                        + 6 * lam ** 2 - 108 * g3 ** 2 - 23 * g2 ** 2 / 4 + 1187 * g1 ** 2 / 600
                        + 9 * g3 * g2 + 19 * g3 * g1 / 15 - 9 * g2 * g1 / 20))
    blam = (k1 * (lam * (12 * lam + 6 * yt - 9 * g2 / 2 - 9 * g1 / 10) - 3 * yt ** 2
                  + 9 * g2 ** 2 / 16 + 27 * g1 ** 2 / 400 + 9 * g2 * g1 / 40)
            + k2 * (lam ** 2 * (-156 * lam - 72 * yt + 54 * g2 + 54 * g1 / 5)
                    + lam * yt * (-3 * yt / 2 + 40 * g3 + 45 * g2 / 4 + 17 * g1 / 4)
                    + lam * (-73 * g2 ** 2 / 16 + 1887 * g1 ** 2 / 400 + 117 * g2 * g1 / 40)
                    + yt ** 2 * (15 * yt - 16 * g3 - 4 * g1 / 5)
                    + yt * (-9 * g2 ** 2 / 8 - 171 * g1 ** 2 / 200 + 63 * g2 * g1 / 20)
                    + 305 * g2 ** 3 / 32 - 3411 * g1 ** 3 / 4000 - 289 * g2 ** 2 * g1 / 160
                    - 1677 * g2 * g1 ** 2 / 800))
    if loops >= 3:
        b1 += g1 ** 2 * k3 * (yt * (189 * yt / 16 - 29 * g3 / 5 - 471 * g2 / 32 - 2827 * g1 / 800)
                              + lam * (-9 * lam / 5 + 9 * g2 / 10 + 27 * g1 / 50)
                              + 297 * g3 ** 2 / 5 + 789 * g2 ** 2 / 64 - 388613 * g1 ** 2 / 24000
                              - 3 * g3 * g2 / 5 - 137 * g3 * g1 / 75 + 123 * g2 * g1 / 160)
        b2 += g2 ** 2 * k3 * (yt * (147 * yt / 16 - 7 * g3 - 729 * g2 / 32 - 593 * g1 / 160)
                              + lam * (-3 * lam + 3 * g2 / 2 + 3 * g1 / 10)
                              + 81 * g3 ** 2 + 324953 * g2 ** 2 / 1728 - 5597 * g1 ** 2 / 1600
                              + 39 * g3 * g2 - g3 * g1 / 5 + 873 * g2 * g1 / 160)
        b3 += g3 ** 2 * k3 * (yt * (15 * yt - 40 * g3 - 93 * g2 / 8 - 101 * g1 / 40)
                              + 65 * g3 ** 2 / 2 + 109 * g2 ** 2 / 8 - 523 * g1 ** 2 / 120
                              + 21 * g3 * g2 + 77 * g3 * g1 / 15 - 3 * g2 * g1 / 40)
        b3 += g3 ** 5 * K1 ** 4 * (-2472.28)
        byt += yt * k3 * (yt ** 2 * (58.6028 * yt + 198 * lam - 157 * g3 - 1593 * g2 / 16 - 2437 * g1 / 80)
                          + lam * yt * (15 * lam / 4 + 16 * g3 - 135 * g2 / 2 - 127 * g1 / 10)
                          + yt * (363.764 * g3 ** 2 + 16.990 * g2 ** 2 - 24.422 * g1 ** 2
                                  + 48.370 * g3 * g2 + 18.074 * g3 * g1 + 34.829 * g2 * g1)
                          + lam ** 2 * (-36 * lam + 45 * g2 + 9 * g1)
                          + lam * (-171 * g2 ** 2 / 16 - 1089 * g1 ** 2 / 400 + 117 * g2 * g1 / 40)
                          - 619.35 * g3 ** 3 + 169.829 * g2 ** 3 + 16.099 * g1 ** 3
                          + 73.654 * g3 ** 2 * g2 - 15.096 * g3 ** 2 * g1 - 21.072 * g3 * g2 ** 2
                          - 22.319 * g3 * g1 ** 2 - 321 * g3 * g2 * g1 / 20 - 4.743 * g2 ** 2 * g1
                          - 4.442 * g2 * g1 ** 2)
        blam += k3 * (lam ** 3 * (6011.35 * lam + 873 * yt - 387.452 * g2 - 77.490 * g1)
                      + lam ** 2 * yt * (1768.26 * yt + 160.77 * g3 - 359.539 * g2 - 63.869 * g1)
                      + lam ** 2 * (-790.28 * g2 ** 2 - 185.532 * g1 ** 2 - 316.64 * g2 * g1)
                      + lam * yt ** 2 * (-223.382 * yt - 662.866 * g3 - 5.470 * g2 - 21.015 * g1)
                      + lam * yt * (356.968 * g3 ** 2 - 319.664 * g2 ** 2 - 74.8599 * g1 ** 2
                                    + 15.1443 * g3 * g2 + 17.454 * g3 * g1 + 5.615 * g2 * g1)
                      + lam * g2 ** 2 * (-57.144 * g3 + 865.483 * g2 + 79.638 * g1)
                      + lam * g1 ** 2 * (-8.381 * g3 + 61.753 * g2 + 28.168 * g1)
                      + yt ** 3 * (-243.149 * yt + 250.494 * g3 + 74.138 * g2 + 33.930 * g1)
                      + yt ** 2 * (-50.201 * g3 ** 2 + 15.884 * g2 ** 2 + 15.948 * g1 ** 2
                                   + 13.349 * g3 * g2 + 17.570 * g3 * g1 - 70.356 * g2 * g1)
                      + yt * g3 * (16.464 * g2 ** 2 + 1.016 * g1 ** 2 + 11.386 * g2 * g1)
                      + yt * g2 ** 2 * (62.500 * g2 + 13.041 * g1)
                      + yt * g1 ** 2 * (10.627 * g2 + 11.117 * g1)
                      + g3 * (7.536 * g2 ** 3 + 0.663 * g1 ** 3 + 1.507 * g2 ** 2 * g1 + 1.105 * g2 * g1 ** 2)
                      - 114.091 * g2 ** 4 - 1.508 * g1 ** 4 - 37.889 * g2 ** 3 * g1
                      + 6.500 * g2 ** 2 * g1 ** 2 - 1.543 * g2 * g1 ** 3)
    return [2 * b1, 2 * b2, 2 * b3, 2 * byt, 2 * blam]


MSSM_B = np.array([33 / 5, 1.0, -3.0])
MSSM_BIJ = np.array([[199 / 25, 27 / 5, 88 / 5], [9 / 5, 25.0, 24.0], [11 / 5, 9.0, 14.0]])
MSSM_CY = np.array([26 / 5, 6.0, 4.0])          # top-Yukawa column (y_b, y_tau neglected at tan beta ~ 1)


def mssm_beta(t, y):
    g2v = np.array(y[:3])                      # g_i^2
    yt = y[3]                                  # yt^2 (MSSM normalisation)
    two = K1 * (MSSM_BIJ @ g2v - MSSM_CY * yt)
    dg2 = 2 * K1 * g2v ** 2 * (MSSM_B + two)   # d g^2/dt = 2 g dg/dt
    dyt = 2 * K1 * yt * (6 * yt - 16 / 3 * g2v[2] - 3 * g2v[1] - 13 / 15 * g2v[0])
    return [*dg2, dyt]


def run(beta, y0, t0, t1, **kw):
    sol = solve_ivp(beta, (t0, t1), y0, method="DOP853", rtol=1e-11, atol=1e-14, **kw)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[:, -1]


def buttazzo_mt(mt=C.MT, mh=C.MH, alpha_s=C.ALPHA_S, mw=C.MW):
    """NNLO MS-bar couplings at mu = M_t, Buttazzo et al. Eqs. (55), (57)-(60)."""
    dmt = mt - 173.34
    das = (alpha_s - 0.1184) / 0.0007
    dmw = (mw - 80.384) / 0.014
    lam = 0.12604 + 0.00206 * (mh - 125.15) - 0.00004 * dmt
    yt = 0.93690 + 0.00556 * dmt - 0.00042 * das
    g2 = 0.64779 + 0.00004 * dmt + 0.00011 * dmw
    gy = 0.35830 + 0.00011 * dmt - 0.00020 * dmw
    g3 = 1.1666 + 0.00314 * das - 0.00046 * dmt
    g1 = math.sqrt(5 / 3) * gy
    return [g1 ** 2, g2 ** 2, g3 ** 2, yt ** 2, lam]


def qcd5_beta(t, y):
    """Two-loop five-flavour QCD for g3^2: beta0 = 23/3, beta1 = 116/3."""
    g = y[0]
    return [2 * g ** 2 * (-K1 * 23 / 3 - K1 ** 2 * 116 / 3 * g)]


def mz_gauge(alpha_s=C.ALPHA_S):
    """Route A: MS-bar gauge couplings at M_Z from (alpha_em, sin^2, alpha_s) design-gate inputs."""
    a1 = (3 / 5) * C.ALPHA_EM_INV_MZ * (1 - C.SIN2_MZ)
    a2 = C.ALPHA_EM_INV_MZ * C.SIN2_MZ
    a3 = 1 / alpha_s
    return [4 * math.pi / a1, 4 * math.pi / a2, 4 * math.pi / a3]


def sm_at(mu, route="A", loops=2, mt=C.MT, mh=C.MH, alpha_s=C.ALPHA_S):
    """SM couplings at scale mu (> M_t).  Route A: gauge from M_Z inputs; route B: Buttazzo at M_t."""
    yb = buttazzo_mt(mt, mh, alpha_s)
    if route == "A":
        g = mz_gauge(alpha_s)
        # g1, g2: SM running M_Z -> M_t; g3: five-flavour two-loop QCD M_Z -> M_t, continuous at M_t
        y0 = [*g, yb[3], yb[4]]
        ymt = run(lambda t, y: sm_beta(t, y, loops), y0, math.log(C.MZ), math.log(mt))
        g3mt = run(qcd5_beta, [g[2]], math.log(C.MZ), math.log(mt))[0]
        y0 = [ymt[0], ymt[1], g3mt, yb[3], yb[4]]
    else:
        y0 = yb
    return run(lambda t, y: sm_beta(t, y, loops), y0, math.log(mt), math.log(mu))


def ainv(g2):
    return 4 * math.pi / g2


def offsets(ms, g_str=C.G_STR, route="A", loops=2, tan_beta=1.0, alpha_s=C.ALPHA_S, mt=C.MT):
    """alpha_i^-1(M_str) - 4 pi/g_str^2 after SM(ms) -> DR-bar -> MSSM 2-loop -> M_str."""
    y = sm_at(ms, route, loops, mt=mt, alpha_s=alpha_s)
    a_ms = [ainv(y[i]) for i in range(3)]
    a_dr = [a_ms[0], a_ms[1] - 2 / (12 * math.pi), a_ms[2] - 3 / (12 * math.pi)]
    sb2 = tan_beta ** 2 / (1 + tan_beta ** 2)
    gt2 = y[3]
    dreg = K1 * (y[0] / 120 + 3 * y[1] / 8 - 4 * y[2] / 3)       # BGSS Eq. (23)
    yt_mssm2 = gt2 / sb2 * (1 + dreg) ** 2
    y0 = [4 * math.pi / a for a in a_dr] + [yt_mssm2]
    mstr = C.m_str(g_str)
    yS = run(mssm_beta, y0, math.log(ms), math.log(mstr))
    a_str = [ainv(yS[i]) for i in range(3)]
    tree = 4 * math.pi / g_str ** 2
    delta = [a - tree for a in a_str]
    rel = [delta[0] - delta[1], 0.0, delta[2] - delta[1]]
    # M12 and delta3 there (MSSM running from ms)
    def gap(lt):
        yy = run(mssm_beta, y0, math.log(ms), lt)
        return ainv(yy[0]) - ainv(yy[1])
    lo, hi = math.log(ms) + 0.01, math.log(1e19)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if gap(lo) * gap(mid) <= 0:
            hi = mid
        else:
            lo = mid
    y12 = run(mssm_beta, y0, math.log(ms), 0.5 * (lo + hi))
    return {"MS_GeV": ms, "g_str": g_str, "Mstr_GeV": mstr, "route": route, "loops": loops,
            "alpha_inverse_MS_MSbar": a_ms, "alpha_inverse_MS_DR": a_dr,
            "alpha_inverse_Mstr": a_str, "required_delta": delta,
            "relative_SU2": rel, "string_loop_units": [4 * math.pi * rel[0], 4 * math.pi * rel[2]],
            "M12_GeV": math.exp(0.5 * (lo + hi)),
            "delta3_at_M12": ainv(y12[2]) - ainv(y12[0])}


def gauge_probe():
    rows = {}
    for route in ("A", "B"):
        rows[route] = [offsets(ms, route=route) for ms in C.MS_POINTS]
    loops3 = [offsets(ms, route="A", loops=3) for ms in C.MS_POINTS]
    tb = [offsets(1e11, tan_beta=t) for t in (1.0, 2.0, 3.0)]
    gscan = [offsets(1e11, g_str=g) for g in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2)]
    # self-consistent g_str: 4 pi / g^2 = alpha_2^-1(M_str(g)) (zero universal SU(2) threshold)
    lo, hi = 0.3, 1.5
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if offsets(1e11, g_str=mid)["required_delta"][1] > 0:
            lo = mid
        else:
            hi = mid
    self_g = 0.5 * (lo + hi)
    a_s = [offsets(1e11, alpha_s=C.ALPHA_S + s * C.ALPHA_S_SIGMA)["relative_SU2"] for s in (-1, 1)]
    a_t = [offsets(1e11, mt=C.MT + s * C.MT_SIGMA)["relative_SU2"] for s in (-1, 1)]
    return {"route_A": rows["A"], "route_B": rows["B"], "route_A_3loop_SM": loops3,
            "tan_beta_dependence_1e11": tb, "g_str_scan_1e11": gscan,
            "g_str_self_consistent_1e11": self_g,
            "offsets_at_self_consistent_g": offsets(1e11, g_str=self_g)["relative_SU2"],
            "alpha_s_pm1sigma_1e11": a_s, "mt_pm1sigma_1e11": a_t,
            "dRel1_dlnMstr_one_loop": -(33 / 5 - 1) / (2 * math.pi),
            "dRel3_dlnMstr_one_loop": -(-3 - 1) / (2 * math.pi)}


def validate_buttazzo_planck(loops=3):
    """Run Buttazzo's own central inputs to M_Pl and compare with their Eq. (61)."""
    y0 = buttazzo_mt(173.34, 125.15, 0.1184, 80.384)
    y = run(lambda t, yy: sm_beta(t, yy, loops), y0, math.log(173.34), math.log(C.M_PL))
    got = {"g1": math.sqrt(y[0]), "g2": math.sqrt(y[1]), "g3": math.sqrt(y[2]),
           "yt": math.sqrt(y[3]), "lambda": y[4]}
    ref = {"g1": 0.6154, "g2": 0.5055, "g3": 0.4873, "yt": 0.3825, "lambda": -0.0143}
    return {"loops": loops, "computed": got, "reference_Eq61": ref,
            "max_abs_dev": max(abs(got[k] - ref[k]) for k in ref)}


if __name__ == "__main__":
    import json
    print(json.dumps(C.rnd(validate_buttazzo_planck(3)), indent=1))
    print(json.dumps(C.rnd(validate_buttazzo_planck(2)), indent=1))
    for r in C.MS_POINTS:
        o = offsets(r)
        print(r, C.rnd(o["alpha_inverse_Mstr"]), C.rnd(o["relative_SU2"]), C.rnd(o["string_loop_units"]),
              f"{o['M12_GeV']:.4g}", round(o["delta3_at_M12"], 4))
