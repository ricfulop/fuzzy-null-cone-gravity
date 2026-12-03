"""Bosonic gradient-flow basin classifier (decisions D14, D28).

Each saved configuration follows the gradient flow of the bosonic potential V_B (the classical
action S_B; scipy LSODA) into its basin, then a guarded L-BFGS polish (rejected if it moves the
configuration by more than 0.05 x (3 Omega/8)). The end point is labelled by the spectrum of
sum_i X_i^2 / (3 Omega/8)^2: (3) = {2,2,2}, (1,2) = {0,3/4,3/4}, (1,1,1) = {0,0,0}.
Configurations from sampler B (B's su(3) basis) are converted through 3x3 matrices.
Occupations are phase-reweighted: P(R) = <1_R cos theta> / <cos theta>.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

import ikkt_a as A
import ikkt_b as B

SPECTRA = {'(3)': np.array([2.0, 2.0, 2.0]), '(1,2)': np.array([0.0, 0.75, 0.75]), '(1,1,1)': np.zeros(3)}


def gradient_flow(m: A.Model, X, gtol=1e-4, tmax=4000.0):
    """Integrate dX/dt = -grad V_B(X) (LSODA) until |grad| < gtol (relative to Omega^3)."""
    f = lambda t, y: -m.grad_SB(y.reshape(10, m.D)).ravel()
    y = X.ravel().copy()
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


def flow_label(m: A.Model, X, tol=0.05):
    Y0, _ = gradient_flow(m, X)
    # polish from inside the basin (gradient already small, so L-BFGS cannot leave it)
    res = minimize(lambda v: m.SB(v.reshape(10, m.D)), Y0.ravel(), jac=lambda v: m.grad_SB(v.reshape(10, m.D)).ravel(),
                   method='L-BFGS-B', options={'maxiter': 2000, 'gtol': 1e-11, 'ftol': 1e-15, 'maxls': 20})
    Y = res.x.reshape(10, m.D)
    if np.linalg.norm(Y - Y0) > 0.05 * (3 * m.Om / 8):
        Y = Y0
    Ym = m.to_mats(Y)
    cas = np.sort(np.linalg.eigvalsh(np.einsum('iab,ibc->ac', Ym[:3], Ym[:3]))) / (3 * m.Om / 8) ** 2
    for k, v in SPECTRA.items():
        if np.max(np.abs(cas - v)) < tol:
            return k, cas, float(res.fun)
    return 'other', cas, float(res.fun)


def to_a_coords(mA: A.Model, confs, sampler):
    if sampler.startswith('A'):
        return confs
    mB = B.ModelB(3, mA.Om)
    return np.array([mA.from_mats(mB.mats(c)) for c in confs])


def occupations(meta, rec, max_confs=None):
    mA = A.Model(3, meta['Omega'])
    confs = to_a_coords(mA, rec['confs'], meta['sampler'])
    se = int(meta['save_every'])
    idx = np.arange(len(confs)) * se
    cosv = rec['phase'].real[idx[idx < len(rec['phase'])]]
    confs = confs[:len(cosv)]
    if max_confs is not None and len(confs) > max_confs:
        sel = np.linspace(0, len(confs) - 1, max_confs).round().astype(int)
        confs, cosv = confs[sel], cosv[sel]
    labels = [flow_label(mA, X)[0] for X in confs]
    out = {}
    for k in list(SPECTRA) + ['other']:
        ind = np.array([l == k for l in labels], float)
        out[k] = {'count': int(ind.sum()), 'frac_pq': float(ind.mean()),
                  'frac_reweighted': float(np.sum(ind * cosv) / np.sum(cosv))}
    out['n'] = len(labels)
    return out, labels
