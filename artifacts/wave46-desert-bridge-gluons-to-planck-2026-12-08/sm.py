"""Third-family diagonal MS-bar SM RGEs and threshold-matched pure QCD."""
import math
from functools import partial

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, root

PI = math.pi
LOOP = 16 * PI**2
MZ = 91.1876
MP = 2.43536e18
SMG = 3.29e15
TOP = 172.57
TOP_SIGMA = .29
HIGGS = 125.20
HIGGS_SIGMA = .11
ALPHAS = .1180
AE_INV = 127.95
SIN2 = .23122
RTOL = 2e-10
TIGHT = 2e-12
SM_B = np.array([41/10, -19/6, -7.])
SM_B2 = np.array([[199/50, 27/10, 44/5], [9/10, 35/6, 12], [11/10, 9/2, -26]])
GAUGE_Y = np.array([[17/10, 1/2, 3/2], [3/2, 3/2, 1/2], [2, 2, 0]])
Y_G = np.array([[17/20, 9/4, 8], [1/4, 9/4, 8], [9/4, 9/4, 0]])
PAIRS = ((0, 1), (0, 2), (1, 2))


def sm_rhs(_t, x, shift=None):
    """Luo–Xiao (3)–(10), their lambda equals twice our lambda."""
    gauge, yuk, lam = x[:3], x[3:6], x[6]
    a, b, c = gs = gauge**2
    u, d, e = ys = yuk**2
    y2 = 3*u + 3*d + e
    h = 3*u*u + 3*d*d + e*e
    y4 = (Y_G[0] @ gs)*u + (Y_G[1] @ gs)*d + .75*(a+b)*e
    chi = 9/4*(h - 2/3*u*d)
    g1 = SM_B
    g2 = SM_B2 @ gs - GAUGE_Y @ ys
    y1 = 1.5*np.array([u-d, d-u, e]) + y2 - Y_G @ gs
    y_common = -chi + 6*lam**2 + 2.5*y4
    y2t = (1.5*u*u - 1.25*u*d + 2.75*d*d + y2*(1.25*d-2.25*u) - 12*lam*u
           + (223/80*a+135/16*b+16*c)*u - (43/80*a-9/16*b+16*c)*d
           + (9/200+29/15)*a*a - 9/20*a*b + 19/15*a*c - 23/4*b*b + 9*b*c - 108*c*c)
    y2b = (1.5*d*d - 1.25*u*d + 2.75*u*u + y2*(1.25*u-2.25*d) - 12*lam*d
           + (187/80*a+135/16*b+16*c)*d - (79/80*a-9/16*b+16*c)*u
           - (29/200+1/15)*a*a - 27/20*a*b + 31/15*a*c - 23/4*b*b + 9*b*c - 108*c*c)
    y2e = (1.5*e*e - 2.25*y2*e - 12*lam*e + (387/80*a+135/16*b)*e
           + (51/200+33/5)*a*a + 27/20*a*b - 23/4*b*b)
    yuk2 = y_common + np.array([y2t, y2b, y2e])
    l1 = (24*lam**2 + (4*y2-9/5*a-9*b)*lam - 2*h
          + 27/200*a*a + 9/20*a*b + 9/8*b*b)
    l2 = (-312*lam**3 + (108*b+108/5*a-48*y2)*lam**2
          + (-73/8*b*b+117/20*a*b+1887/200*a*a+10*y4-h-42*u*d)*lam
          + ((497/8-24)*b**3-(97/40+24/5)*b*b*a
             -(717/200+24/5)*b*a*a-(531/1000+72/25)*a**3)/2
          - 32*c*(u*u+d*d) - 4/5*a*(2*u*u-d*d+3*e*e) - 3/4*b*b*y2
          + a/2*((63/5*b-171/50*a)*u+(27/5*b+9/10*a)*d+(33/5*b-9/2*a)*e)
          + 10*(3*u**3+3*d**3+e**3)-6*u*d*(u+d))
    if shift is not None:
        db, db2, dynkin = shift
        g1 = g1 + db
        g2 = g2 + db2 @ gs
        # Gauge-only fermion vacuum-polarization insertions in the SM beta functions.
        yuk2 = yuk2 + np.array([[29/90, 1/2, 40/9], [1/90, 1/2, 40/9],
                                 [11/10, 1/2, 0]]) @ (dynkin * gs**2)
        sa, sb, _ = dynkin
        l2 += (2*a*a*sa + 10*b*b*sb)*lam
        l2 -= ((24/25*a**3+8/5*a*a*b)*sa + (8*b**3+8/5*a*b*b)*sb)/2
    return np.r_[gauge*gs*(g1+g2/LOOP), yuk*(y1+yuk2/LOOP), l1+l2/LOOP]/LOOP


def integrate(rhs, lo, hi, x, rtol=RTOL, stop=False):
    def cutoff(_t, values):
        return 4*PI - max(np.max(values[:6]**2), np.max(np.abs(values[6:])))
    cutoff.terminal = True
    cutoff.direction = -1
    sol = solve_ivp(rhs, (math.log(lo), math.log(hi)), x, method="DOP853",
                    rtol=rtol, atol=rtol/100, max_step=.5, dense_output=True,
                    events=cutoff if stop else None)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def initial(sigma=0, higgs_sigma=0, rtol=RTOL):
    """Fit g1 and g2 at MZ and match yt, g3, lambda at each pole Mt."""
    mt = TOP + TOP_SIGMA*sigma
    mh = HIGGS + HIGGS_SIGMA*higgs_sigma
    delta_as = (ALPHAS-.1184)/.0007
    yt = .93690 + .00556*(mt-173.34) - .00042*delta_as
    lam = .12604 + .00206*(mh-125.15) - .00004*(mt-173.34)
    g3 = 1.1666 + .00314*delta_as - .00046*(mt-173.34)
    target = np.sqrt(4*PI/AE_INV*np.array([5/(3*(1-SIN2)), 1/SIN2]))
    # Representative MS-bar small Yukawas at the top scale.
    tail = [g3, yt, .0156, .0100, lam]

    def residual(at_mt):
        return integrate(sm_rhs, mt, MZ, np.r_[at_mt, tail], rtol).y[:2, -1]-target

    fit = root(residual, target, tol=1e-11)
    if np.max(np.abs(residual(fit.x))) > 1e-12:
        raise RuntimeError(fit.message)
    return mt, np.r_[fit.x, tail]


def sm_flow(sigma=0, higgs_sigma=0, rtol=RTOL):
    mt, state = initial(sigma, higgs_sigma, rtol)
    return integrate(sm_rhs, mt, MP, state, rtol)


def roots(fn, lo, hi, spacing=.25):
    grid = np.linspace(lo, hi, 2+int(abs(hi-lo)/spacing))
    vals = [float(fn(t)) for t in grid]
    return [float(z) for i, (left, right) in enumerate(zip(grid, grid[1:]))
            if (z := left if vals[i] == 0 else
                brentq(fn, left, right, xtol=1e-12) if vals[i]*vals[i+1] < 0 else None)
            is not None]


def summarize(sol, rhs=sm_rhs):
    lo, hi = sol.t[[0, -1]]
    inverse = lambda t: 4*PI/sol.sol(t)[:3]**2
    crossings = {f"{i+1}{j+1}": [math.exp(t) for t in roots(
        lambda t: inverse(t)[i]-inverse(t)[j], lo, hi)] for i, j in PAIRS}
    zeroes = roots(lambda t: sol.sol(t)[6], lo, hi)
    stationary = roots(lambda t: rhs(t, sol.sol(t))[6], lo, hi)
    candidates = [lo, hi, *stationary]
    tmin = min(candidates, key=lambda t: sol.sol(t)[6])
    lam_at = sol.sol(hi)[6]
    return {"crossings_GeV": crossings, "quartic_zeroes_GeV": [math.exp(t) for t in zeroes],
            "quartic_min": float(sol.sol(tmin)[6]), "quartic_min_GeV": math.exp(tmin),
            "quartic_at_endpoint": float(lam_at), "endpoint_GeV": math.exp(hi),
            "perturbative_to_MP": bool(sol.status == 0 and hi == math.log(MP))}


def qcd_coeffs(nf):
    return 11-2*nf/3, 102-38*nf/3, 2857/2-5033*nf/18+325*nf**2/54


def qcd_inverse_rhs(_t, u, nf):
    b0, b1, b2 = qcd_coeffs(nf)
    return b0/(2*PI) + b1/(8*PI**2*u) + b2/(32*PI**3*u*u)


def qcd_run():
    """At m_Q(m_Q) apply alpha_low=alpha_high*(1+11*(alpha_high/pi)^2/72)."""
    def downmatch(alpha):
        return alpha*(1+11/72*(alpha/PI)**2)

    def stage(lo, hi, alpha, nf):
        return integrate(partial(qcd_inverse_rhs, nf=nf), lo, hi, [1/alpha], TIGHT)

    bottom = stage(MZ, 4.18, ALPHAS, 5)
    charm = stage(4.18, 1.27, downmatch(1/bottom.y[0, -1]), 4)
    a3 = downmatch(1/charm.y[0, -1])
    b0, b1, b2 = qcd_coeffs(3)

    def inverse_time(u):
        return u*u/(b0/(2*PI)*u*u+b1/(8*PI**2)*u+b2/(32*PI**3))

    def scale_at_inverse_alpha(u):
        return 1.27*math.exp(quad(inverse_time, 1/a3, u, epsabs=1e-13)[0])

    end = scale_at_inverse_alpha(2.)
    lower = stage(1.27, end, a3, 3)
    top = stage(MZ, 162.5, ALPHAS, 5)
    at_top = brentq(lambda a: downmatch(a)-1/top.y[0, -1], .05, .2, xtol=1e-15)
    upper = stage(162.5, MP, at_top, 6)
    return ([lower, charm, bottom, top, upper],
            {"alpha_s_0p25": None, "validity_marker_alpha_s": .5, "marker_GeV": end,
             "formal_three_loop_singularity_GeV": scale_at_inverse_alpha(0),
             "alpha_s_MP_QCD_only": float(1/upper.y[0, -1]),
             "alpha_G_0p25": (.25/MP)**2/(4*PI), "alpha_G_MP": 1/(4*PI)})
