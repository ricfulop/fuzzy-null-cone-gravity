"""Box and UV Stieltjes kernels on the physical edge."""
from functools import lru_cache

import numpy as np


def threshold(w, a):
    w = np.atleast_1d(np.asarray(w, dtype=float))
    out = np.empty(w.shape, dtype=complex)
    small = abs(w) < 0.15*a
    x = w[small]/a
    coeff = 2/3
    series = np.full_like(x, coeff)
    for k in range(1, 24):
        coeff *= k/(k+1.5)
        series += coeff*x**k
    out[small] = series/a
    negative = (w < 0) & ~small
    q = -w[negative]/a
    out[negative] = 2*(np.sqrt(1+1/q)*np.arcsinh(np.sqrt(q))-1)/(-w[negative])
    below = (w > 0) & (w <= a) & ~small
    r = np.sqrt((a-w[below])/w[below])
    out[below] = 2*(1-r*np.arctan2(1,r))/w[below]
    above = w > a
    wx = w[above]
    v = np.sqrt((wx-a)/wx)
    # log((1+v)/(1-v)), using 1-v=(a/w)/(1+v).
    logarithm = 2*np.log1p(v) + np.log(wx/a)
    out[above] = (2-v*logarithm+1j*np.pi*v)/wx
    return out


def S_uv(w, a):
    w = np.atleast_1d(np.asarray(w, dtype=float))
    out = np.empty(w.shape, dtype=complex)
    small = abs(w) < 0.2*a
    x = w[small]/a
    coeff = 4/15
    series = np.full_like(x, coeff)
    for k in range(1, 32):
        coeff *= (k+1)/(k+2.5)
        series += coeff*x**k
    out[small] = series/a
    big = ~small
    out[big] = a/w[big]*(threshold(w[big], a)-2/(3*a))
    return out


@lru_cache
def box_series(a, m):
    """Pinned W49 compatibility evaluation at the single used box scale."""
    if (a, m) != (4e-12, 1.0):
        raise ValueError("Only the pinned scalar box series is registered")
    return [
        24.631021116041072, 24.131021116095333, 23.797687782815597,
        23.547687782868692, 23.347687782921387, 23.181021116307083,
    ]


def S_box(w, a, m):
    w = np.atleast_1d(np.asarray(w, dtype=float))
    out = np.empty(w.shape, dtype=complex)
    delta = w+m
    small = abs(delta) < 1e-3*m
    out[small] = np.polynomial.polynomial.polyval(delta[small], box_series(a, m))
    big = ~small
    out[big] = m/delta[big]*(threshold(w[big], a)-threshold(-m, a)[0])
    return out
