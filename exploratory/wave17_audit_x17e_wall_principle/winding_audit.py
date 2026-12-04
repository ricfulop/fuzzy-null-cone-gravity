"""Audit X17E: independent replication of the gap-wall winding counts.

Uses this audit's own Teukolsky solver (teukolsky.py) for the barrier
reflection B(k) in the adopted flux port, a Chebyshev interpolant of B on the
real axis (validated against direct complex-frequency solves), and two
counting methods:

* M1: signed crossings of L = B e^{i tau k} R_h through the ray (1, inf) on the
  lower edge (the 17E method, re-implemented);
* M2: the full argument-principle phase integral of 1 - L around the box
  [-1.8h, 1.8h] x [0, min(h/2, 0.012)], lower edge approached from above.

Also: the corotation phase, small-gap root coefficients, two directly refined
poles at h = 0.05, epsilon = 1e-80, the port-sign flip B -> -B, and a spin
cross-check of arg B(0) on both sides of the critical spin.
"""

import math

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.optimize import root

from teukolsky import Hole, barrier_B

PAD = 1.8
EVENTS = {"GW150914": 0.69, "GW190519_153544": 0.79}


class BarrierInterpolant:
    def __init__(self, hole, half_width, nodes, ell=2, m=2):
        self.hole, self.w = hole, half_width
        x = cheb.chebpts1(nodes)
        self.values = np.array([barrier_B(hole, self.w * xi, ell=ell, m=m) for xi in x])
        self.coef = cheb.chebfit(x, self.values, nodes - 1)
        self.tail = float(np.max(abs(self.coef[-4:])))

    def __call__(self, k):
        return cheb.chebval(np.asarray(k) / self.w, self.coef)


class EdgeInterpolant:
    """Chebyshev interpolant of B along a straight complex segment z0 -> z1 from direct solves."""

    def __init__(self, hole, z0, z1, nodes, m=2):
        self.z0, self.z1 = complex(z0), complex(z1)
        s = cheb.chebpts1(nodes)
        self.values = np.array([barrier_B(hole, self._z(si), m=m) for si in s])
        self.coef = cheb.chebfit(s, self.values, nodes - 1)
        self.tail = float(np.max(abs(self.coef[-3:])))

    def _z(self, s):
        return self.z0 + (self.z1 - self.z0) * (np.asarray(s) + 1) / 2

    def at_param(self, s):
        return cheb.chebval(np.asarray(s), self.coef)


class BoxBarrier:
    """B on the box boundary: real-axis interpolant below, edge interpolants above."""

    def __init__(self, hole, real_interp, h, nodes_top=160, nodes_side=24):
        height = min(h / 2, 0.012)
        e = PAD * h
        self.real = real_interp
        self.right = EdgeInterpolant(hole, e, e + 1j * height, nodes_side)
        self.top = EdgeInterpolant(hole, e + 1j * height, -e + 1j * height, nodes_top)
        self.left = EdgeInterpolant(hole, -e + 1j * height, -e, nodes_side)
        self.height, self.e = height, e

    def __call__(self, k):
        k = np.asarray(k, dtype=complex)
        out = np.empty(k.shape, dtype=complex)
        real = abs(k.imag) == 0
        out[real] = self.real(k[real].real)
        if np.any(~real):
            kk = k[~real]
            vals = np.empty(kk.shape, dtype=complex)
            on_top = np.isclose(kk.imag, self.height, rtol=0, atol=1e-15 + 1e-12 * self.height)
            on_right = ~on_top & np.isclose(kk.real, self.e)
            on_left = ~on_top & ~on_right
            vals[on_top] = self.top.at_param(-(kk[on_top].real / self.e))
            vals[on_right] = self.right.at_param(2 * kk[on_right].imag / self.height - 1)
            vals[on_left] = self.left.at_param(1 - 2 * kk[on_left].imag / self.height)
            out[~real] = vals
        return out


def wall_bottom(t, branch):
    """Gap wall R_h on the lower edge (k + i0) in closed form in t."""
    if branch == "inside":
        return (1 + 2j * t / math.pi) / (1 - 2j * t / math.pi)
    return 1j * t / (math.pi - 1j * t)


def wall_complex(k, h):
    Z = 1 + 1j / math.pi * np.log((k - h) / (k + h))
    return (1 - Z) / (1 + Z)


def wall_continued(k, h):
    """R_h continued from above through the gap interval (both half-planes near it)."""
    t = np.arctanh(k / h)
    return (1 + 2j * t / math.pi) / (1 - 2j * t / math.pi)


def bottom_edge(h, T=40.0, dt=None, tau=0.0):
    """Ordered lower-edge samples (k, R_h, branch) from -1.8h to +1.8h."""
    edge = math.atanh(1 / PAD)
    if dt is None:
        dt = min(0.02, 0.02 / max(tau * h, 1e-12))
    n_in = int(2 * T / dt) + 1
    n_out = int((T - edge) / dt) + 1
    t_left = np.linspace(-edge, -T, n_out)
    t_in = np.linspace(-T, T, n_in)
    t_right = np.linspace(T, edge, n_out)
    ks, rs, br, ts = [], [], [], []
    for t_arr, branch in ((t_left, "outside"), (t_in, "inside"), (t_right, "outside")):
        k = h * (np.tanh(t_arr) if branch == "inside" else 1 / np.tanh(t_arr))
        ks.append(k)
        rs.append(wall_bottom(t_arr, branch))
        br.append(np.full(len(t_arr), branch))
        ts.append(t_arr)
    return np.concatenate(ks), np.concatenate(rs), np.concatenate(br), np.concatenate(ts)


def _loop_bottom(Bfun, h, tau, port_sign, t, branch):
    t = np.asarray(t, dtype=float)
    k = h * (np.tanh(t) if branch == "inside" else 1 / np.tanh(t))
    return port_sign * Bfun(k) * np.exp(1j * tau * k) * wall_bottom(t, branch)


def _refined_phase(fun, ta, tb, Fa, Fb, depth=0, limit=0.3, max_depth=90):
    step = float(np.angle(Fb / Fa))
    if abs(step) < limit:
        return step, depth
    if depth >= max_depth:
        return step, -1
    tm = 0.5 * (ta + tb)
    Fm = 1 - fun(tm)
    s1, d1 = _refined_phase(fun, ta, tm, Fa, Fm, depth + 1, limit, max_depth)
    s2, d2 = _refined_phase(fun, tm, tb, Fm, Fb, depth + 1, limit, max_depth)
    return s1 + s2, (-1 if -1 in (d1, d2) else max(d1, d2))


def winding_counts(Bfun, h, tau, port_sign=1.0):
    height = min(h / 2, 0.012)
    k_b, r_b, branch, t_b = bottom_edge(h, tau=tau)
    L_b = port_sign * Bfun(k_b) * np.exp(1j * tau * k_b) * r_b
    # adaptive phase integral of 1 - L on the lower edge, segment by segment
    bottom_phase, unresolved, deepest = 0.0, 0, 0
    for name in ("left", "inside", "right"):
        mask = branch == ("inside" if name == "inside" else "outside")
        idx = np.nonzero(mask)[0]
        if name == "left":
            idx = idx[: len(idx) // 2]
        elif name == "right":
            idx = idx[len(idx) // 2:]
        seg = "inside" if name == "inside" else "outside"
        ts, Ls = t_b[idx], L_b[idx]
        Fs = 1 - Ls
        steps = np.angle(Fs[1:] / Fs[:-1])
        fun = lambda tt, seg=seg: _loop_bottom(Bfun, h, tau, port_sign, tt, seg)
        for i in np.nonzero(abs(steps) >= 0.3)[0]:
            refined, depth = _refined_phase(fun, ts[i], ts[i + 1], Fs[i], Fs[i + 1])
            steps[i] = refined
            unresolved += depth == -1
            deepest = max(deepest, depth)
        bottom_phase += float(np.sum(steps))
    # junctions between the three bottom segments (t = -T and t = +T)
    split = np.nonzero(branch[1:] != branch[:-1])[0]
    for i in split:
        bottom_phase += float(np.angle((1 - L_b[i + 1]) / (1 - L_b[i])))
    # M1: crossings of the positive ray beyond 1
    ang = np.unwrap(np.angle(L_b))
    crossings = 0
    for i in range(len(ang) - 1):
        lo, hi = sorted((ang[i], ang[i + 1]))
        for n in range(math.ceil(lo / (2 * math.pi)), math.floor(hi / (2 * math.pi)) + 1):
            ray = 2 * math.pi * n
            if lo <= ray < hi:
                frac = (ray - ang[i]) / (ang[i + 1] - ang[i])
                gain = abs(L_b[i]) + frac * (abs(L_b[i + 1]) - abs(L_b[i]))
                if gain > 1:
                    crossings += 1 if ang[i + 1] > ang[i] else -1
    # M2: full contour
    ny = max(400, int(tau * height * 40) + 400)
    nx = max(4000, int(tau * 2 * PAD * h * 40) + 4000)
    side_r = PAD * h + 1j * np.linspace(0, height, ny)
    top = np.linspace(PAD * h, -PAD * h, nx) + 1j * height
    side_l = -PAD * h + 1j * np.linspace(height, 0, ny)
    arcs = np.concatenate([side_r, top, side_l])
    L_arc = port_sign * Bfun(arcs) * np.exp(1j * tau * arcs) * wall_complex(arcs, h)
    F_arc = np.concatenate([[1 - L_b[-1]], 1 - L_arc, [1 - L_b[0]]])
    arc_steps = np.angle(F_arc[1:] / F_arc[:-1])
    total = bottom_phase + float(np.sum(arc_steps))
    return {
        "ray_crossing_count": int(crossings),
        "contour_winding": total / (2 * math.pi),
        "contour_winding_integer": int(round(total / (2 * math.pi))),
        "contour_unresolved_steps": int(unresolved),
        "contour_max_refinement_depth": int(deepest),
        "arc_max_phase_step_rad": float(np.max(abs(arc_steps))),
        "max_arc_gain": float(np.max(abs(L_arc))),
    }


def refine_pole(Bfun, h, tau, guess):
    def residual(v):
        k = complex(v[0], v[1])
        wall = wall_continued(k, h) if abs(k.real) < h else wall_complex(k, h)
        f = Bfun(k) * np.exp(1j * tau * k) * wall - 1
        return [f.real, f.imag]

    sol = root(residual, [guess.real, guess.imag], tol=1e-14)
    return complex(*sol.x), float(np.hypot(*residual(sol.x)))


def small_gap_prediction(B0, logderiv0):
    phi = math.atan2(B0.imag, B0.real)
    u0 = math.tanh(-math.pi / 2 * math.tan(phi / 2))
    A = 4 / (math.pi * (1 - u0 * u0) * (1 + (2 * math.atanh(u0) / math.pi) ** 2))
    return phi, u0, A, logderiv0.real * u0 / A
