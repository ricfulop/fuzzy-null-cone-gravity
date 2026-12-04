"""Bosonic gradient-flow basin labels for SU(N) (generalizes 18D's sectors.py, D14/D28, to any N).

Provenance: the method (LSODA gradient flow of the classical action S_B until |grad| < 1e-4 Omega^3 or
t = 4000, then an L-BFGS polish rejected if it moves the configuration by more than 0.05 x (3 Omega/8),
then the Casimir spectrum of sum_i X_i^2 / (3 Omega/8)^2) is 18D's, commit 6d56f12,
exploratory/wave18_track18d_ikkt_unprotected_mc/sectors.py. Changes here: the spectra templates are built
for every partition of N (block n contributes (n^2 - 1)/4 with multiplicity n), the tolerance is the
same 0.05, and configurations from ladder 2 are converted from sampler B's basis through N x N matrices.

A label is a classical basin of attraction. It is not a localization saddle weight (erratum 52).
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

import ikkt_a as A
import kernels

_MODELS = {}


def model(N, Om):
    key = (int(N), round(float(Om), 10))
    if key not in _MODELS:
        _MODELS[key] = A.Model(int(N), float(Om))
    return _MODELS[key]


def templates(N):
    return {kernels.part_name(p): kernels.casimir_template(p) for p in kernels.PARTITIONS[N]}


def gradient_flow(m, X, gtol=1e-4, tmax=4000.0):
    f = lambda t, y: -m.grad_SB(y.reshape(10, m.D)).ravel()
    y = X.ravel().astype(float).copy()
    t0, dt = 0.0, 20.0
    scale = max(1.0, m.Om ** 3)
    while t0 < tmax:
        sol = solve_ivp(f, (t0, t0 + dt), y, method='LSODA', rtol=1e-7, atol=1e-9)
        y = sol.y[:, -1]
        t0 += dt
        if np.linalg.norm(m.grad_SB(y.reshape(10, m.D))) < gtol * scale:
            break
        dt = min(2 * dt, 400.0)
    return y.reshape(10, m.D), t0


def flow_label(N, Om, X, tol=0.05):
    """Basin label of configuration X (sampler-A coordinates)."""
    m = model(N, Om)
    Y0, _ = gradient_flow(m, X)
    res = minimize(lambda v: m.SB(v.reshape(10, m.D)), Y0.ravel(), jac=lambda v: m.grad_SB(v.reshape(10, m.D)).ravel(),
                   method='L-BFGS-B', options={'maxiter': 2000, 'gtol': 1e-11, 'ftol': 1e-15, 'maxls': 20})
    Y = res.x.reshape(10, m.D)
    if np.linalg.norm(Y - Y0) > 0.05 * (3 * m.Om / 8):
        Y = Y0
    Ym = m.to_mats(Y)
    cas = np.sort(np.linalg.eigvalsh(np.einsum('iab,ibc->ac', Ym[:3], Ym[:3]))) / (3 * m.Om / 8) ** 2
    for k, v in templates(N).items():
        if np.max(np.abs(cas - v)) < tol:
            return k
    return 'other'


def to_a_coords(kind, N, Om, X):
    if kind == 'A':
        return np.asarray(X, float)
    import sampler_c as C
    mc = C.ModelC(N, Om)
    return model(N, Om).from_mats(mc.mats(np.asarray(X, float)))


def casimir_marker(N, cas, Om):
    """Instantaneous (no flow) nearest-template label of a measured Casimir spectrum; a cheap marker only."""
    v = np.sort(np.asarray(cas, float)) / (3 * Om / 8) ** 2
    best, bd = None, None
    for k, t in templates(N).items():
        d = float(np.max(np.abs(v - t)))
        if bd is None or d < bd:
            best, bd = k, d
    return best
