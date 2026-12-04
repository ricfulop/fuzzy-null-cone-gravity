# Provenance: verbatim copy of X16B x16b_running.py (audit commit dd4807d,
# mirror wave16-audit-x16b-ftheory-p39-moduli-2026-12-03). Used only as the erratum-20 cross-check.
"""Independent two-loop MSSM benchmark for 16B's Delta_3 - Delta_2 (Audit X16B).

Own implementation: classical fixed-step RK4 in t = ln(mu/GeV), with beta coefficients
typed from Machacek-Vaughn (SM) and Martin-Vaughn (MSSM). The crossing of
alpha_1 and alpha_2 is found by bisection on re-integrated segments.
Assumptions match 16B's benchmark so that the comparison is like for like:
two-loop gauge, one-loop third-family Yukawas, a single SUSY threshold, MSbar->DRbar
conversion, tree Yukawa matching with tan(beta). Variants quantify the sensitivity.
"""
from __future__ import annotations

import math

MZ = 91.1876
AEM_INV = 127.930      # PDG MSbar alpha^-1(MZ)
S2W = 0.23122          # PDG MSbar sin^2 theta_W(MZ)
ALPHA_S = 0.1180       # PDG world average
ALPHA_S_ERR = 0.0009
Y_MZ = (0.990, 0.0165, 0.0100)   # y_t, y_b, y_tau at MZ (16B benchmark inputs)

SM_b = (41 / 10, -19 / 6, -7.0)
SM_B = ((199 / 50, 27 / 10, 44 / 5), (9 / 10, 35 / 6, 12.0), (11 / 10, 9 / 2, -26.0))
SM_C = ((17 / 10, 1 / 2, 3 / 2), (3 / 2, 3 / 2, 1 / 2), (2.0, 2.0, 0.0))
MS_b = (33 / 5, 1.0, -3.0)
MS_B = ((199 / 25, 27 / 5, 88 / 5), (9 / 5, 25.0, 24.0), (11 / 5, 9.0, 14.0))
MS_C = ((26 / 5, 14 / 5, 18 / 5), (6.0, 6.0, 2.0), (4.0, 4.0, 0.0))


def beta(state, model, two_loop=True, yukawas=True):
    a = state[:3]          # inverse couplings
    y = state[3:]          # yt, yb, ytau
    al = [1 / x for x in a]
    g2 = [4 * math.pi * x for x in al]
    yt2, yb2, yl2 = (v * v for v in y) if yukawas else (0.0, 0.0, 0.0)
    if model == "SM":
        b, B, C = SM_b, SM_B, SM_C
        dyt = y[0] * (4.5 * yt2 + 1.5 * yb2 + yl2 - (17 / 20 * g2[0] + 9 / 4 * g2[1] + 8 * g2[2]))
        dyb = y[1] * (1.5 * yt2 + 4.5 * yb2 + yl2 - (1 / 4 * g2[0] + 9 / 4 * g2[1] + 8 * g2[2]))
        dyl = y[2] * (3 * yt2 + 3 * yb2 + 2.5 * yl2 - (9 / 4 * g2[0] + 9 / 4 * g2[1]))
    else:
        b, B, C = MS_b, MS_B, MS_C
        dyt = y[0] * (6 * yt2 + yb2 - (13 / 15 * g2[0] + 3 * g2[1] + 16 / 3 * g2[2]))
        dyb = y[1] * (yt2 + 6 * yb2 + yl2 - (7 / 15 * g2[0] + 3 * g2[1] + 16 / 3 * g2[2]))
        dyl = y[2] * (3 * yb2 + 4 * yl2 - (9 / 5 * g2[0] + 3 * g2[1]))
    out = []
    for i in range(3):
        two = 0.0
        if two_loop:
            two = (sum(B[i][j] * g2[j] for j in range(3)) - (C[i][0] * yt2 + C[i][1] * yb2 + C[i][2] * yl2)) / (32 * math.pi ** 3)
        out.append(-b[i] / (2 * math.pi) - two)
    k = 1 / (16 * math.pi ** 2)
    out += [k * dyt, k * dyb, k * dyl] if yukawas else [0.0, 0.0, 0.0]
    return out


def rk4(state, t0, t1, model, steps, **kw):
    h = (t1 - t0) / steps
    s = list(state)
    t = t0
    for _ in range(steps):
        k1 = beta(s, model, **kw)
        k2 = beta([x + h / 2 * d for x, d in zip(s, k1)], model, **kw)
        k3 = beta([x + h / 2 * d for x, d in zip(s, k2)], model, **kw)
        k4 = beta([x + h * d for x, d in zip(s, k3)], model, **kw)
        s = [x + h / 6 * (a + 2 * b + 2 * c + d) for x, a, b, c, d in zip(s, k1, k2, k3, k4)]
        t += h
    return s


def benchmark(alpha_s=ALPHA_S, msusy=2000.0, tan_beta=10.0, two_loop=True, yukawas=True,
              dr_conversion=True, steps_per_unit=400):
    a1 = 3 / 5 * AEM_INV * (1 - S2W)
    a2 = AEM_INV * S2W
    a3 = 1 / alpha_s
    s = [a1, a2, a3, *Y_MZ]
    t0, ts = math.log(MZ), math.log(msusy)
    s = rk4(s, t0, ts, "SM", max(10, int(steps_per_unit * (ts - t0))), two_loop=two_loop, yukawas=yukawas)
    if dr_conversion:
        s[1] -= 2 / (12 * math.pi)
        s[2] -= 3 / (12 * math.pi)
    cb = 1 / math.sqrt(1 + tan_beta ** 2)
    sb = tan_beta * cb
    s[3] /= sb
    s[4] /= cb
    s[5] /= cb
    # integrate to find the alpha1 = alpha2 crossing
    lo_t, lo_s = ts, s
    hi_t = math.log(1e14)
    step_unit = steps_per_unit
    cur_t, cur_s = ts, s
    nxt = rk4(cur_s, cur_t, hi_t, "MSSM", max(10, int(step_unit * (hi_t - cur_t))), two_loop=two_loop, yukawas=yukawas)
    cur_t, cur_s = hi_t, nxt
    dt = 0.05
    while True:
        nt = cur_t + dt
        ns = rk4(cur_s, cur_t, nt, "MSSM", 20, two_loop=two_loop, yukawas=yukawas)
        if (cur_s[0] - cur_s[1]) * (ns[0] - ns[1]) <= 0:
            break
        cur_t, cur_s = nt, ns
        assert cur_t < math.log(1e19)
    a, sa = cur_t, cur_s
    b = nt
    for _ in range(60):
        m = 0.5 * (a + b)
        sm = rk4(sa, a, m, "MSSM", 20, two_loop=two_loop, yukawas=yukawas)
        if (sa[0] - sa[1]) * (sm[0] - sm[1]) <= 0:
            b = m
        else:
            a, sa = m, sm
    M12 = math.exp(a)
    return dict(alpha_s=alpha_s, msusy=msusy, tan_beta=tan_beta, two_loop=two_loop, yukawas=yukawas,
                dr_conversion=dr_conversion, M12_GeV=M12, inv_alpha=[sa[0], sa[1], sa[2]],
                delta3_minus_delta2=sa[2] - sa[1])


def evaluate():
    central = benchmark()
    fine = benchmark(steps_per_unit=1600)
    assert abs(central["delta3_minus_delta2"] - fine["delta3_minus_delta2"]) < 1e-6
    scan = []
    for ms in (1e3, 2e3, 1e4):
        for a_s in (ALPHA_S - ALPHA_S_ERR, ALPHA_S, ALPHA_S + ALPHA_S_ERR):
            r = benchmark(alpha_s=a_s, msusy=ms)
            scan.append(dict(msusy=ms, alpha_s=a_s, d32=r["delta3_minus_delta2"], M12=r["M12_GeV"]))
    variants = dict(
        one_loop=benchmark(two_loop=False),
        no_yukawa=benchmark(yukawas=False),
        no_DR_conversion=benchmark(dr_conversion=False),
        tan_beta_50=benchmark(tan_beta=50.0),
        msusy_5TeV=benchmark(msusy=5e3),
    )
    # alpha_s that gives exact unification at 2 TeV (bisection on alpha_s)
    lo, hi = 0.110, 0.130
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if benchmark(alpha_s=mid)["delta3_minus_delta2"] > 0:
            lo = mid
        else:
            hi = mid
    return dict(central=central, fine_step_check=fine["delta3_minus_delta2"], scan=scan, variants=variants,
                alpha_s_exact_unification_2TeV=0.5 * (lo + hi),
                scan_min=min(x["d32"] for x in scan), scan_max=max(x["d32"] for x in scan))


if __name__ == "__main__":
    out = evaluate()
    print(out["central"])
    print("fine", out["fine_step_check"], "scan", out["scan_min"], out["scan_max"], "as*", out["alpha_s_exact_unification_2TeV"])
    for k, v in out["variants"].items():
        print(k, v["delta3_minus_delta2"], v["M12_GeV"])
