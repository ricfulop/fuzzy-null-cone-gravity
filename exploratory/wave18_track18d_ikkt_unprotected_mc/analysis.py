"""Error analysis for Monte Carlo time series (shared by both samplers' outputs).

* gamma_method: Wolff, Comput. Phys. Commun. 156 (2004) 143, automatic windowing
  (S = 1.5) for a derived function of means f(<a_1>, ..., <a_k>), via the projected
  series sum_alpha (df/da_alpha) (a_alpha,t - <a_alpha>).
* blocked_jackknife: delete-one-block jackknife of the same derived function, for a
  list of block sizes (plateau check).
"""
from __future__ import annotations

import math

import numpy as np


def _derived_series(series, f, h=None):
    """Return (value, projected fluctuation series) of f(means)."""
    a = np.asarray(series, float)                   # shape (k, n)
    mean = a.mean(axis=1)
    val = f(mean)
    k = a.shape[0]
    grad = np.zeros(k)
    for i in range(k):
        hi = (h or 1e-6) * max(1.0, abs(mean[i]))
        mp = mean.copy()
        mm = mean.copy()
        mp[i] += hi
        mm[i] -= hi
        grad[i] = (f(mp) - f(mm)) / (2 * hi)
    proj = grad @ (a - mean[:, None])
    return float(val), proj


def gamma_method(series, f=None, S=1.5):
    """Value, error, tau_int, its error and the window W for f(<series>)."""
    a = np.atleast_2d(np.asarray(series, float))
    if f is None:
        f = (lambda m: m[0])
    val, proj = _derived_series(a, f)
    n = proj.size
    v = proj - proj.mean()
    # autocorrelation via FFT
    nfft = 1 << (2 * n - 1).bit_length()
    fv = np.fft.rfft(v, nfft)
    acf = np.fft.irfft(fv * np.conj(fv), nfft)[:n] / np.arange(n, 0, -1)
    g0 = acf[0]
    if g0 <= 0:
        return {'value': val, 'error': 0.0, 'tau_int': 0.5, 'dtau': 0.0, 'W': 0, 'n': n}
    rho = acf / g0
    tau = 0.5
    W = None
    for w in range(1, n // 2):
        tau += rho[w]
        if tau <= 0:
            W = w
            tau = 0.5 + 1e-6
            break
        tauW = S / math.log((2 * tau + 1) / (2 * tau - 1)) if tau > 0.5 else 1e-9
        gW = math.exp(-w / tauW) - tauW / math.sqrt(w * n)
        if gW < 0:
            W = w
            break
    if W is None:
        W = n // 2 - 1
    Cf = g0 + 2 * float(np.sum(acf[1:W + 1]))
    Cf *= (1 + (2 * W + 1) / n)                      # bias correction
    tau_int = 0.5 * Cf / g0
    err = math.sqrt(max(Cf, 0.0) / n)
    dtau = tau_int * math.sqrt(4.0 * (W + 0.5 - tau_int) / n) if W + 0.5 > tau_int else 0.0
    return {'value': val, 'error': err, 'tau_int': float(tau_int), 'dtau': float(abs(dtau)), 'W': int(W), 'n': int(n)}


def blocked_jackknife(series, f=None, block=1):
    a = np.atleast_2d(np.asarray(series, float))
    if f is None:
        f = (lambda m: m[0])
    nb = a.shape[1] // block
    if nb < 2:
        return {'value': float(f(a.mean(axis=1))), 'error': float('nan'), 'nblocks': nb}
    a = a[:, :nb * block]
    bm = a.reshape(a.shape[0], nb, block).mean(axis=2)
    tot = bm.sum(axis=1)
    jk = np.array([f((tot - bm[:, j]) / (nb - 1)) for j in range(nb)])
    val = float(f(a.mean(axis=1)))
    err = float(math.sqrt((nb - 1) / nb * np.sum((jk - jk.mean()) ** 2)))
    return {'value': val, 'error': err, 'nblocks': nb, 'block': block}


def ratio(m):
    return m[0] / m[1]


def diff_ratio(m):
    """(<a c> - <b c>) / <c> for series (a c, b c, c)."""
    return (m[0] - m[1]) / m[2]


def ar1(n, phi, seed):
    """AR(1) test series with known tau_int = (1 + phi) / (2 (1 - phi))."""
    rng = np.random.default_rng(seed)
    x = np.zeros(n)
    e = rng.standard_normal(n)
    x[0] = e[0] / math.sqrt(1 - phi * phi)
    for t in range(1, n):
        x[t] = phi * x[t - 1] + e[t]
    return x
