"""Deterministic one-loop (Gaussian + tadpole) expansion around the irreducible fuzzy sphere.

Gauge-fixed on the slice X = g.(Xbar + x), x orthogonal to the gauge orbit at Xbar,
measure |det Phi(x)| dx (Faddeev-Popov). For a gauge-invariant f,

    <f> = f(Xbar) + grad f . <x> + 1/2 Tr(Hess f . G) + O(Omega^-6),
    <x> = -G (j_F + j_FP + v/2),   G = (Hess S_B restricted to the slice)^-1,

j_F = -grad log Pf M (fermion tadpole), j_FP = -grad log det Phi, v_a = S_B'''_{abc} G_bc.
With X = Omega Y the loop parameter is Omega^-4, so every correction above is
O(Omega^-2) in <Tr X^2> and the next one is O(Omega^-6).

All derivatives of the quartic S_B are taken by finite differences that are exact for a
polynomial of degree 4 (Richardson for the Hessian, symmetric second differences for the
cubic contraction), so the result is exact up to rounding.
"""
from __future__ import annotations

import json
import math
import sys

import numpy as np

import ikkt_a as A


def _hess_apply(m, y, u, h=0.25):
    g = m.grad_SB
    d1 = (g(y + h * u) - g(y - h * u)) / (2 * h)
    d2 = (g(y + 2 * h * u) - g(y - 2 * h * u)) / (4 * h)
    return (4 * d1 - d2) / 3.0          # exact for a cubic gradient


def oneloop(N: int, Omega: float, sizes=None, fermion_mass_factor: float = 1.0):
    if sizes is None:
        sizes = (N,)
    m = A.Model(N, Omega, fermion_mass_factor=fermion_mass_factor)
    D = m.D
    n = 10 * D
    ybar = m.saddle(sizes)
    assert np.max(np.abs(m.grad_SB(ybar))) < 1e-10 * max(1.0, Omega ** 3)
    # gauge tangent vectors t_b = i[T^b, Xbar]
    Xm = m.to_mats(ybar)
    tang = np.array([m.from_mats(1j * (np.einsum('ij,Ijk->Iik', m.T[b], Xm) - np.einsum('Iij,jk->Iik', Xm, m.T[b]))).ravel()
                     for b in range(D)]).T                       # (n, D)
    U, s, _ = np.linalg.svd(tang, full_matrices=True)
    rank = int(np.sum(s > 1e-9 * s[0]))
    ET = U[:, :rank]
    EN = U[:, rank:]
    # Hessian on the full space
    H = np.zeros((n, n))
    for k in range(n):
        e = np.zeros(n)
        e[k] = 1.0
        H[:, k] = _hess_apply(m, ybar, e.reshape(10, D)).ravel()
    H = 0.5 * (H + H.T)
    zero_mode_resid = float(np.max(np.abs(H @ ET))) if rank else 0.0
    HN = EN.T @ H @ EN
    evals = np.linalg.eigvalsh(HN)
    GN = np.linalg.inv(HN)
    G = EN @ GN @ EN.T
    # cubic contraction v_a = S'''_{abc} G_bc via exact second differences along eigvecs of G
    lam, V = np.linalg.eigh(G)
    v = np.zeros(n)
    g0 = m.grad_SB(ybar).ravel()
    hh = 0.5
    for k in range(n):
        if abs(lam[k]) < 1e-14:
            continue
        u = V[:, k].reshape(10, D)
        d2 = (m.grad_SB(ybar + hh * u).ravel() + m.grad_SB(ybar - hh * u).ravel() - 2 * g0) / hh ** 2
        v += lam[k] * d2
    # fermion tadpole
    M = m.fermion_matrix(ybar)
    _, W = m.logabs_pf_and_inv(M)
    jF = -m.grad_logpf(W).ravel()
    # Faddeev-Popov tadpole: Phi(x)_{ab} = ET[:,a] . t_b(Xbar + x), linear in x
    Phi0 = ET.T @ tang
    Phi0inv = np.linalg.inv(Phi0)
    jFP = np.zeros(n)
    for c in range(n):
        e = np.zeros(n)
        e[c] = 1.0
        em = m.to_mats(e.reshape(10, D))
        tc = np.array([m.from_mats(1j * (np.einsum('ij,Ijk->Iik', m.T[b], em) - np.einsum('Iij,jk->Iik', em, m.T[b]))).ravel()
                       for b in range(D)]).T
        jFP[c] = -float(np.trace(Phi0inv @ (ET.T @ tc)))
    jtot = EN.T @ (jF + jFP + 0.5 * v)
    xmean = -(EN @ (GN @ jtot))                                   # complex in general
    out = {}
    yb = ybar.ravel()

    def quad(mask):
        """f = sum over masked coordinates of y^2 (mask: (10,) weights)."""
        w = np.repeat(np.asarray(mask, float), D)
        f0 = float(np.sum(w * yb ** 2))
        lin = complex(np.sum(2 * w * yb * xmean))
        fl = float(np.sum(w * np.diag(G)))
        return f0, lin, fl

    for name, mask in {
        'TrX3sq': [0, 0, 1] + [0] * 7,
        'TrX10sq': [0] * 9 + [1],
        'TrXi_avg': [1 / 3] * 3 + [0] * 7,
        'TrXp_avg': [0] * 3 + [1 / 7] * 7,
        'TrX4sq': [0] * 3 + [1] + [0] * 6,
    }.items():
        f0, lin, fl = quad(mask)
        out[name] = {'classical': f0, 'tadpole': lin.real, 'tadpole_imag': lin.imag, 'fluct': fl,
                     'total': f0 + lin.real + fl}
    out['diff_X3_X10'] = out['TrX3sq']['total'] - out['TrX10sq']['total']
    out['diff_sym'] = out['TrXi_avg']['total'] - out['TrXp_avg']['total']
    out['classical_target'] = (3 * Omega / 8) ** 2 * (N ** 3 - N) / 12 if sizes == (N,) else None
    out['hess_min_eig'] = float(evals.min())
    out['hess_n_modes'] = int(len(evals))
    out['gauge_rank'] = rank
    out['zero_mode_resid'] = zero_mode_resid
    out['jF_imag_max'] = float(np.max(np.abs(jF.imag)))
    out['jF_on_Xp_max'] = float(np.max(np.abs(jF.reshape(10, D)[3:])))
    out['xmean_imag_max'] = float(np.max(np.abs(xmean.imag)))
    return out


def analytic_x10(Omega: float) -> float:
    """<Tr X_p^2> at one loop for SU(3) around the spin-1 fuzzy sphere: (64/Omega^2) sum_l (2l+1)/(9l(l+1)+2)."""
    return 64.0 / Omega ** 2 * (3.0 / 20.0 + 5.0 / 56.0)


if __name__ == '__main__':
    res = {}
    for Om in [float(a) for a in (sys.argv[1:] or ['4.2', '8', '12', '16', '24'])]:
        r = oneloop(3, Om)
        r['analytic_TrX10sq'] = analytic_x10(Om)
        res[str(Om)] = r
        print(json.dumps({'Omega': Om, 'diff': r['diff_X3_X10'], 'target': r['classical_target'],
                          'X3': r['TrX3sq']['total'], 'X10': r['TrX10sq']['total'], 'X10_analytic': r['analytic_TrX10sq']}))
