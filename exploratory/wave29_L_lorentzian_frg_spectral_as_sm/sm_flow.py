"""MS-bar SM running from Buttazzo et al. (1307.3536v4), App. B."""
from math import exp, log, pi

from scipy.integrate import solve_ivp

LOOP = 1/(16*pi*pi)
GUT = (5/3)**0.5
MZ, MP = 91.1876, 1.22e19


def beta(_t, state, order):
    # x,w,s,h,b,e are squared couplings, l is the unscaled quartic.
    g1, g2, g3, yt, lam, yb, ytau = state
    x, w, s, h, b, e = (z*z for z in (g1, g2, g3, yt, yb, ytau))
    l = lam
    one = (
        41/10, -19/6, -7,
        9*h/2 + 3*b/2 + e - 8*s - 9*w/4 - 17*x/20,
        l*(12*l + 6*h + 6*b + 2*e - 9*w/2 - 9*x/10)
        - 3*h*h - 3*b*b - e*e + 9*w*w/16 + 27*x*x/400 + 9*w*x/40,
        3*h/2 + 9*b/2 + e - 8*s - 9*w/4 - x/4,
        3*h + 3*b + 5*e/2 - 9*w/4 - 9*x/4,
    )
    two = (
        44*s/5 + 27*w/10 + 199*x/50 - 17*h/10 - b/2 - 3*e/2,
        12*s + 35*w/6 + 9*x/10 - 3*h/2 - 3*b/2 - e/2,
        -26*s + 9*w/2 + 11*x/10 - 2*h - 2*b,
        h*(-12*h - 11*b/4 - 9*e/4 - 12*l + 36*s + 225*w/16 + 393*x/80)
        + b*(-b/4 + 5*e/4 + 4*s + 99*w/16 + 7*x/80)
        + e*(-9*e/4 + 15*w/8 + 15*x/8)
        + 6*l*l - 108*s*s - 23*w*w/4 + 1187*x*x/600
        + 9*s*w + 19*s*x/15 - 9*w*x/20,
        l*l*(-156*l - 72*h - 72*b - 24*e + 54*w + 54*x/5)
        + l*h*(-3*h/2 - 21*b + 40*s + 45*w/4 + 17*x/4)
        + l*b*(-3*b/2 + 40*s + 45*w/4 + 5*x/4)
        + l*e*(-e/2 + 15*w/4 + 15*x/4)
        + l*(-73*w*w/16 + 1887*x*x/400 + 117*w*x/40)
        + h*h*(15*h - 3*b - 16*s - 4*x/5)
        + h*(-9*w*w/8 - 171*x*x/200 + 63*w*x/20)
        + b*b*(-3*h + 15*b - 16*s + 2*x/5)
        + b*(-9*w*w/8 + 9*x*x/40 + 27*w*x/20)
        + e*e*(5*e - 6*x/5) + e*(-3*w*w/8 - 9*x*x/8 + 33*w*x/20)
        + 305*w**3/32 - 3411*x**3/4000 - 289*w*w*x/160 - 1677*w*x*x/800,
        h*(-h/4 - 11*b/4 + 5*e/4 + 4*s + 99*w/16 + 91*x/80)
        + b*(-12*b - 9*e/4 - 12*l + 36*s + 225*w/16 + 237*x/80)
        + e*(-9*e/4 + 15*w/8 + 15*x/8)
        + 6*l*l - 108*s*s - 23*w*w/4 - 127*x*x/600
        + 9*s*w + 31*s*x/15 - 27*w*x/20,
        6*l*l - 23*w*w/4 + 1371*x*x/200 + 27*w*x/20
        + h*(-27*h/4 + 3*b/2 - 27*e/4 + 20*s + 45*w/8 + 17*x/8)
        + b*(-27*b/4 - 27*e/4 + 20*s + 45*w/8 + 5*x/8)
        + e*(-3*e - 12*l + 165*w/16 + 537*x/80),
    )
    # Appendix B prints three-loop terms in the five sizeable couplings.
    three = (
        h*(189*h/16 - 29*s/5 - 471*w/32 - 2827*x/800)
        + l*(-9*l/5 + 9*w/10 + 27*x/50)
        + 297*s*s/5 + 789*w*w/64 - 388613*x*x/24000
        - 3*s*w/5 - 137*s*x/75 + 123*w*x/160,
        h*(147*h/16 - 7*s - 729*w/32 - 593*x/160)
        + l*(-3*l + 3*w/2 + 3*x/10)
        + 81*s*s + 324953*w*w/1728 - 5597*x*x/1600
        + 39*s*w - s*x/5 + 873*w*x/160,
        h*(15*h - 40*s - 93*w/8 - 101*x/40)
        + 65*s*s/2 + 109*w*w/8 - 523*x*x/120 + 21*s*w + 77*s*x/15 + 3*w*x/40,
        h*h*(58.6028*h + 198*l - 157*s - 1593*w/16 - 2437*x/80)
        + l*h*(15*l/4 + 16*s - 135*w/2 - 127*x/10)
        + h*(363.764*s*s + 16.990*w*w - 24.422*x*x + 48.370*s*w + 18.074*s*x + 34.829*w*x)
        + l*l*(-36*l + 45*w + 9*x)
        + l*(-171*w*w/16 - 1089*x*x/400 - 117*w*x/40)
        - 619.35*s**3 + 169.829*w**3 + 16.099*x**3 + 73.654*s*s*w - 15.096*s*s*x
        - 21.072*s*w*w - 22.319*s*x*x - 321*s*w*x/20 - 4.743*w*w*x - 4.442*w*x*x,
        l**3*(6011.35*l + 873*h - 387.452*w - 77.490*x)
        + l*l*h*(1768.26*h + 160.77*s - 359.539*w - 63.869*x)
        + l*l*(-790.28*w*w - 185.532*x*x - 316.64*w*x)
        + l*h*h*(-223.382*h - 662.866*s - 5.470*w - 21.015*x)
        + l*h*(356.968*s*s - 319.664*w*w - 74.8599*x*x + 15.1443*s*w + 17.454*s*x + 5.615*w*x)
        + l*w*w*(-57.144*s + 865.483*w + 79.638*x)
        + l*x*x*(-8.381*s + 61.753*w + 28.168*x)
        + h**3*(-243.149*h + 250.494*s + 74.138*w + 33.930*x)
        + h*h*(-50.201*s*s + 15.884*w*w + 15.948*x*x + 13.349*s*w + 17.570*s*x - 70.356*w*x)
        + h*s*(16.464*w*w + 1.016*x*x + 11.386*w*x)
        + h*w*w*(62.500*w + 13.041*x) + h*x*x*(10.627*w + 11.117*x)
        + s*(7.536*w**3 + 0.663*x**3 + 1.507*w*w*x + 1.105*w*x*x)
        - 114.091*w**4 - 1.508*x**4 - 37.889*w**3*x + 6.500*w*w*x*x - 1.543*w*x**3,
        0, 0,
    )
    normalizations = (g1**3, g2**3, g3**3, yt, 2, yb, ytau)
    return [
        n * LOOP * (a + LOOP*c + (LOOP**2*d if order == 3 else 0))
        for n, a, c, d in zip(normalizations, one, two, three)
    ]


def match_at_top(mt, mh, alpha_s, mw=80.3625):
    """Published linearized threshold formulas (55), (57)–(60)."""
    dt, ds, dw = mt - 173.34, (alpha_s - 0.1184)/0.0007, (mw - 80.384)/0.014
    return (
        GUT*(0.35830 + 0.00011*dt - 0.00020*dw),
        0.64779 + 0.00004*dt + 0.00011*dw,
        1.1666 + 0.00314*ds - 0.00046*dt,
        0.93690 + 0.00556*dt - 0.00042*ds,
        0.12604 + 0.00206*(mh-125.15) - 0.00004*dt,
        0.0156, 0.0100,
    )


def integrate_sm(mt, mh, alpha_s, order, rtol):
    def zero(_t, state, _order):
        return state[4]

    zero.direction = -1
    start = match_at_top(mt, mh, alpha_s)
    solution = solve_ivp(
        beta, (log(mt), log(MP)), start, args=(order,), method="DOP853",
        atol=rtol/20, rtol=rtol, dense_output=True, max_step=1,
        events=zero,
    )
    if not solution.success:
        raise RuntimeError(solution.message)
    return {
        "at_top": list(start),
        "at_planck": list(solution.sol(log(MP))),
        "curve": {
            "log10_GeV": [float(t/log(10)) for t in solution.t],
            "quartic": solution.y[4].tolist(),
        },
        "quartic_zero_GeV": [exp(float(t)) for t in solution.t_events[0]],
    }


def hypercharge_only(g_y_at_planck, f_g):
    """Exact one-loop constant f_g continuation above MP."""
    b_y = 41/(96*pi*pi)
    threshold = b_y*g_y_at_planck**2
    result = {"local_asymptotic_freedom_threshold": threshold, "f_g": f_g}
    if f_g >= threshold:
        result.update(log10_pole_GeV=None, uv_limit=0 if f_g > threshold else g_y_at_planck)
    else:
        from math import log10, log1p

        pole_t = -log1p(-f_g/threshold)/(2*f_g) if f_g else 1/(2*threshold)
        result.update(log10_pole_GeV=log10(MP)+pole_t/log(10), uv_limit=None)
    return result
