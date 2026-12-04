"""Mass-independent EFT running in log(mu), g1=sqrt(5/3)gY.

SM: Buttazzo et al. Appendix B, third family at one loop and in gauge,
top and quartic two-loop terms. yb and ytau run at one loop.
Split: full two-loop gauge, one-loop split-specific top/quartic/inos plus
SM two-loop top/quartic. Finite quartic matching is a profiled input.
MSSM: two-loop gauge and one-loop third-family Yukawas.
"""
import json
from functools import lru_cache
from math import atan, cos, exp, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root

LOOP = (4 * pi)**2
MZ = 91.1876
MFERMION = 1000.
B = np.array([(41/10, -19/6, -7), (9/2, -7/6, -5), (33/5, 1, -3)])
M = np.array([
    [(199/50, 27/10, 44/5), (9/10, 35/6, 12), (11/10, 9/2, -26)],
    [(104/25, 18/5, 44/5), (6/5, 106/3, 12), (11/10, 9/2, 22)],
    [(199/25, 27/5, 88/5), (9/5, 25, 24), (11/5, 9, 14)],
])
D = np.array([(17/10, 1/2, 3/2), (3/2, 3/2, 1/2), (2, 2, 0)])
D_MSSM = np.array([(26/5, 14/5, 18/5), (6, 6, 2), (4, 4, 0)])
D_INO = np.array([(3/20, 9/20), (1/4, 11/4), (0, 0)])
INPUT = (172.57, 0.1180, 125.10)
SIGMA = (0.58, 0.0009, 0.14)


def low_inputs(mt, alphas, mh):
    """Affine NNLO input map at the pole top mass, holding M_W fixed."""
    dm = mt - 173.34
    da = (alphas - 0.1184) / 0.0007
    return np.array([
        sqrt(5/3) * (0.35830 + 0.00011*dm),
        0.64779 + 0.00004*dm,
        1.1666 + 0.00314*da - 0.00046*dm,
        0.93690 + 0.00556*dm - 0.00042*da,
        0.0156, 0.0100,
        0.12604 + 0.00206*(mh - 125.15) - 0.00004*dm,
    ])


def beta(y, eft):
    gauge = y[:3]
    a, b, c = gauge**2
    yt, yb, ye, lam = y[3:7]
    t, d, e = y[3:6]**2
    gauge_yuk = (D_MSSM if eft == 2 else D) @ np.array([t, d, e])
    ino_top = ino_lam = 0.
    if eft == 1:
        p, q, r, s = y[7:]
        pp, qq, rr, ss = y[7:]**2
        gauge_yuk += D_INO @ np.array([pp+qq, rr+ss])
        ino_top = (pp+qq+3*(rr+ss))/2
        # Eq. (26b) in 1108.6077 uses a quartic twice ours.
        ino_lam = (4*lam*(pp+qq+3*(rr+ss)) - pp**2 - qq**2
                   - 5*(rr**2+ss**2) - 4*p*q*r*s - 2*(pp+ss)*(qq+rr))/2
    dg = gauge**3 / LOOP * (B[eft] + (M[eft] @ (gauge**2) - gauge_yuk) / LOOP)
    if eft == 2:
        return np.r_[dg, np.array([
            yt*(6*t+d-13*a/15-3*b-16*c/3),
            yb*(6*d+t+e-7*a/15-3*b-16*c/3),
            ye*(3*d+4*e-9*a/5-3*b), 0
        ])/LOOP]
    dt1 = 4.5*t+1.5*d+e-17*a/20-9*b/4-8*c
    dt2 = (t*(-12*t-11*d/4-9*e/4-12*lam+36*c+225*b/16+393*a/80)
           + d*(-d/4+5*e/4+4*c+99*b/16+7*a/80)
           + e*(-9*e/4+15*b/8+15*a/8) + 6*lam**2
           -108*c*c-23*b*b/4+1187*a*a/600+9*b*c+19*a*c/15-9*a*b/20)
    dl1 = (24*lam**2 + lam*(12*t+12*d+4*e-9*b-9*a/5)
           - 6*t*t-6*d*d-2*e*e+9*b*b/8+27*a*a/200+9*a*b/20)
    dl2_half = (
        lam**2*(-156*lam-72*t-72*d-24*e+54*b+54*a/5)
        + lam*t*(-1.5*t-21*d+40*c+45*b/4+17*a/4)
        + lam*d*(-1.5*d+40*c+45*b/4+5*a/4)
        + lam*e*(-e/2+15*b/4+15*a/4)
        + lam*(-73*b*b/16+1887*a*a/400+117*a*b/40)
        + t*t*(15*t-3*d-16*c-4*a/5) + t*(-9*b*b/8-171*a*a/200+63*a*b/20)
        + d*d*(-3*t+15*d-16*c+2*a/5) + d*(-9*b*b/8+9*a*a/40+27*a*b/20)
        + e*e*(5*e-6*a/5) + e*(-3*b*b/8-9*a*a/8+33*a*b/20)
        + 305*b**3/32-3411*a**3/4000-289*a*b*b/160-1677*b*a*a/800)
    dy = [
        yt*(dt1+ino_top+dt2/LOOP),
        yb*(4.5*d+1.5*t+e-a/4-9*b/4-8*c+ino_top),
        ye*(2.5*e+3*d+3*t-9*a/4-9*b/4+ino_top),
        dl1+ino_lam+2*dl2_half/LOOP,
    ]
    if eft == 1:
        trace = 3*t+3*d+e
        bino = trace-9*a/20-9*b/4
        wino = trace-9*a/20-33*b/4
        dy += [
            3*q*r*s+p*(2*qq+5*pp/4+1.5*ss+9*rr/4+bino),
            3*p*r*s+q*(2*pp+5*qq/4+1.5*rr+9*ss/4+bino),
            p*q*s+r*(3*pp/4+qq/2+11*rr/4+ss+wino),
            p*q*r+s*(3*qq/4+pp/2+11*ss/4+rr+wino),
        ]
    return np.r_[dg, np.array(dy)/LOOP]


def flow(low, high, y, eft, method="DOP853"):
    result = solve_ivp(lambda _, u: beta(u, eft), (log(low), log(high)), y,
                       method=method, rtol=2e-10, atol=2e-12, dense_output=True)
    if not result.success:
        raise RuntimeError(result.message)
    return lambda mu: result.sol(log(mu))


def sm(inputs=INPUT, method="DOP853"):
    mt = inputs[0]
    at_mz = flow(mt, MZ, low_inputs(*inputs), 0, method)(MZ)
    return flow(MZ, 2.4e18, at_mz, 0, method)


def split(ms, tanbeta, sm_run):
    low = sm_run(MFERMION)
    angle = atan(tanbeta)
    sb, cb = sin(angle), cos(angle)
    factors = np.array([sqrt(3/5)*sb, sqrt(3/5)*cb, sb, cb])

    def end(inos):
        matched = low.copy()
        p, q, r, s = inos
        # Degenerate finite MS-bar thresholds, 1108.6077 Eqs. (24)-(25).
        matched[3] *= 1-( (p*p+q*q)/12+(r*r+s*s)/4+p*q/6+r*s/2 )/LOOP
        matched[6] -= ino_delta(2*low[6], inos)/2
        return flow(MFERMION, ms, np.r_[matched, inos], 1)(ms)

    def target(state):
        return state[[0, 0, 1, 1]]*factors

    starting = root(lambda inos: end(inos)[7:] - target(end(inos)), target(low))
    if not starting.success or np.linalg.norm(starting.fun) > 1e-8:
        raise RuntimeError("Split boundary shooting failed")
    return end(starting.x)[:7]


def quartic_residual(state, tanbeta):
    cos2 = cos(2*atan(tanbeta))
    return 2*state[6] - (state[1]**2+3*state[0]**2/5)*cos2**2/4


def ino_delta(quartic, inos):
    """Degenerate limit of 1407.4081 Eq. (11), in 2*lambda_SM units."""
    p, q, r, s = inos
    pp, qq, rr, ss = inos**2
    return (-7*(pp**2+qq**2)/12-9*(rr**2+ss**2)/4-1.5*pp*qq-3.5*rr*ss
            -8*p*q*r*s/3-7*(qq*ss+pp*rr)/6-(qq*rr+pp*ss)/6
            -4*(q*r+p*s)*(q*s+p*r)/3
            +2*p*q*(quartic-2*(pp+qq))/3+2*r*s*(quartic-2*(rr+ss))
            +quartic*(pp+qq)/3+quartic*(rr+ss))/LOOP


def scalar_match(state, tanbeta, full):
    """1407.4081 Eqs. (9)-(11), degenerate scalars and X_t=0."""
    a,b = state[:2]**2
    angle = atan(tanbeta)
    cos2sq = cos(2*angle)**2
    delta = (-9*a*a/100-3*a*b/10-(3/4-cos2sq/6)*b*b
             -3*(3*a/5+b)**2*sin(4*angle)**2/16)/LOOP
    if full:
        inos = np.array([sqrt(3*a/5)*sin(angle),sqrt(3*a/5)*cos(angle),
                         sqrt(b)*sin(angle),sqrt(b)*cos(angle)])
        delta += ino_delta((3*a/5+b)*cos2sq/4, inos)
    return delta


def gauge_match(ms, tanbeta, state):
    # Equal masses at each common matching scale. MS -> DR conversion.
    inv_alpha = 4*pi/state[:3]**2 - np.array([0, 2, 3])/(12*pi)
    angle = atan(tanbeta)
    y = np.r_[np.sqrt(4*pi/inv_alpha), state[3]/sin(angle),
              state[4:6]/cos(angle), 0.]
    run = flow(ms, 2.4e18, y, 2)
    inverse = lambda mu: 4*pi/run(mu)[:3]**2
    crossing = exp(brentq(lambda t: inverse(exp(t))[0]-inverse(exp(t))[1],
                          log(ms), log(2.4e18)))
    values = inverse(crossing)
    return {"M12_GeV": crossing, "inverse_alpha": values.tolist(),
            "delta_alpha3_inverse": float(values[2]-values[0]),
            "delta_alpha3_inverse_fraction": float((values[2]-values[0])/values[0])}


def sample_root(function, lower, upper):
    points = np.linspace(log(lower), log(upper), 30)
    vals = [function(exp(t)) for t in points]
    return [exp(brentq(lambda t: function(exp(t)), a, b))
            for a, b, fa, fb in zip(points[:-1], points[1:], vals[:-1], vals[1:]) if fa*fb < 0]


def results():
    sm_run = sm()
    other = sm(method="RK45")
    zero = sample_root(lambda mu: sm_run(mu)[6], MZ, 2.4e18)
    checks = [MZ, 1e3, 1e10, 1e16]
    output = {"inputs": list(INPUT), "input_sigmas": list(SIGMA),
              "MZ_matched_MSbar_six_flavor": sm_run(MZ).tolist(),
              "SM_zero_GeV": zero,
              "SM_lambda_min_to_reduced_Planck": min(sm_run(mu)[6] for mu in np.geomspace(MZ, 2.4e18, 300)),
              "solver_max_abs_difference": max(float(np.max(np.abs(sm_run(mu)-other(mu)))) for mu in checks),
              "SM_zero_one_input_sigma": {}, "models": {}}
    for i, label in enumerate(("mt", "alphas", "mh")):
        output["SM_zero_one_input_sigma"][label] = []
        for sign in (-1, 1):
            varied = list(INPUT)
            varied[i] += sign*SIGMA[i]
            run = sm(varied)
            output["SM_zero_one_input_sigma"][label].append(sample_root(lambda mu: run(mu)[6], MZ, 2.4e18))
    for model in ("high", "split"):
        step = sm_run if model == "high" else lambda mu, tb: split(mu, tb, sm_run)
        rows = []
        for tb in (1., 1.5, 2., 3.):
            state = lru_cache(maxsize=None)((lambda mu: step(mu)) if model == "high" else (lambda mu: step(mu, tb)))
            points = np.geomspace(4000, 1e14, 24)
            residual = {float(mu): quartic_residual(state(mu), tb) for mu in points}
            matched = lambda mu: quartic_residual(state(mu), tb)-scalar_match(state(mu), tb, model=="high")
            finite_crossings = [exp(brentq(lambda t: matched(exp(t)), log(a), log(b)))
                                for a,b in zip(points[:-1], points[1:]) if matched(a)*matched(b)<0]
            rows.append({"tan_beta": tb,
                         "degenerate_finite_crossings_GeV": finite_crossings,
                         "gauge_at_finite_crossings": [gauge_match(mu,tb,state(mu)) for mu in finite_crossings],
                         "required_delta_lambda_at_1e9_1e11_1e13": [quartic_residual(state(mu), tb) for mu in (1e9, 1e11, 1e13)],
                         "crossings_GeV_by_delta_lambda": {
                             str(delta): [exp(brentq(lambda t: quartic_residual(state(exp(t)), tb)-delta, log(a), log(b)))
                                          for a, b in zip(points[:-1], points[1:]) if (residual[a]-delta)*(residual[b]-delta) < 0]
                             for delta in (-0.01, -0.005, 0., 0.005, 0.01)},
                         "gauge_at_Ms_1e9_1e11_1e13": [gauge_match(mu, tb, state(mu)) for mu in (1e9, 1e11, 1e13)]})
        output["models"][model] = rows
    return output


if __name__ == "__main__":
    Path(__file__).with_name("rge_results.json").write_text(json.dumps(results(), indent=2, allow_nan=False)+"\n")
