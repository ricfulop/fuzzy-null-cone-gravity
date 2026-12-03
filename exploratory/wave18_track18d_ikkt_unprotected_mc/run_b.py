"""Sampler B driver: Metropolis-within-Gibbs (bosonic-conditional proposals, exact Pfaffian accept).

Usage: python run_b.py OMEGA START NTHERM NMEAS RHO_I RHO_P SEED OUT.npz [SAVE_EVERY]
START in {fs3, fs12, triv, rand}. RHO_I / RHO_P: proposal memory for X_1..3 / X_4..10;
a negative value means "tune during thermalization to acceptance 0.3-0.6, then freeze".
"""
from __future__ import annotations

import os

for _k, _v in (('OMP_NUM_THREADS', '2'), ('OPENBLAS_NUM_THREADS', '2'), ('MKL_NUM_THREADS', '2'),
               ('TORCH_NUM_THREADS', '4'), ('PYTHONDONTWRITEBYTECODE', '1')):
    os.environ.setdefault(_k, _v)

import cmath
import json
import math
import sys
import time

import numpy as np

import ikkt_b as B


def su2_spin(j2):
    d = j2 + 1
    j = j2 / 2.0
    mvals = [j - a for a in range(d)]
    Lp = np.zeros((d, d), complex)
    for a in range(1, d):
        mm = mvals[a]
        Lp[a - 1, a] = math.sqrt(j * (j + 1) - mm * (mm + 1))
    Lm = Lp.conj().T
    return [(Lp + Lm) / 2.0, (Lp - Lm) / 2.0j, np.diag(mvals).astype(complex)]


def start_mats(m, start, rng):
    N = m.N
    Xm = np.zeros((10, N, N), complex)
    if start in ('fs3', 'fs12'):
        blocks = [N] if start == 'fs3' else [1, 2]
        o = 0
        for s in blocks:
            L = su2_spin(s - 1)
            for i in range(3):
                Xm[i, o:o + s, o:o + s] = 0.375 * m.Om * L[i]
            o += s
    elif start == 'rand':
        c = rng.standard_normal((10, m.D)) / np.sqrt(2.0 * m.mass_coef[:, None])
        Xm = m.mats(c)
    elif start != 'triv':
        raise ValueError(start)
    c = m.coords(Xm) + 1e-3 * rng.standard_normal((10, m.D))
    return c


def tm_by_difference(m, M, lam=1e-4):
    """t_m = 1/2 Tr(M^-1 M_mass) = d/dl log Pf(M + l M_mass) at l = 0, by a central difference."""
    pp, lp = B.pfaffian_parlett_reid(M + lam * m.Mm)
    pm, lm = B.pfaffian_parlett_reid(M - lam * m.Mm)
    dphase = cmath.phase(pp / pm)
    return complex((lp - lm) / (2 * lam), dphase / (2 * lam))


def measure(m, s):
    s.refresh()
    Xm = s.Xm
    s4, s2, s3 = m.bosonic_action(Xm)
    cas = np.linalg.eigvalsh(sum(Xm[i] @ Xm[i] for i in range(3)))
    tr2 = np.array([float(np.real(np.trace(Xm[I] @ Xm[I]))) for I in range(10)])
    return {'tr2': tr2, 'x3x10': float(np.real(np.trace(Xm[2] @ Xm[9]))), 'S4': s4, 'S2': s2, 'S3': s3,
            'logpf': s.pf_log, 'phase': s.pf_phase, 'tm': tm_by_difference(m, s.M), 'cas': cas}


def main(argv):
    Om = float(argv[1])
    start = argv[2]
    ntherm, nmeas = int(argv[3]), int(argv[4])
    rho_i, rho_p = float(argv[5]), float(argv[6])
    seed = int(argv[7])
    out = argv[8]
    save_every = int(argv[9]) if len(argv) > 9 else 10
    rng = np.random.default_rng(seed + 104729)
    m = B.ModelB(3, Om)
    c0 = start_mats(m, start, rng)
    tune = rho_i < 0 or rho_p < 0
    rho = np.array([max(rho_i, 0.0)] * 3 + [max(rho_p, 0.0)] * 7)
    s = B.GibbsSampler(m, c0, rho, seed)
    t0 = time.process_time()
    w0 = time.time()
    chunk = 20
    for k in range(ntherm):
        s.sweep()
        if tune and (k + 1) % chunk == 0 and k < 0.8 * ntherm:
            for grp in (slice(0, 3), slice(3, 10)):
                a = s.acc[grp].sum() / max(1.0, s.tries[grp].sum())
                r = s.rho[grp][0]
                if a < 0.3:
                    r = min(0.98, r + 0.5 * (1 - r) if r > 0 else 0.3)
                elif a > 0.6:
                    r = max(0.0, r - 0.15)
                s.rho[grp] = r
            s.acc[:] = 0
            s.tries[:] = 0
    rho_final = s.rho.copy()
    s.acc[:] = 0
    s.tries[:] = 0
    rec = {k: [] for k in ['tr2', 'x3x10', 'S4', 'S2', 'S3', 'logpf', 'phase', 'tm', 'cas']}
    confs = []
    last_ck = time.time()
    for t in range(nmeas):
        s.sweep()
        for k, v in measure(m, s).items():
            rec[k].append(v)
        if t % save_every == 0:
            confs.append(s.c.copy())
        if time.time() - last_ck > 120 or t == nmeas - 1:
            meta = {'sampler': 'B-Gibbs', 'Omega': Om, 'start': start, 'ntherm': ntherm, 'nmeas_done': t + 1,
                    'nmeas_target': nmeas, 'rho': rho_final.tolist(), 'seed': seed,
                    'acc_per_matrix': (s.acc / np.maximum(1, s.tries)).tolist(),
                    'cpu_s': time.process_time() - t0, 'wall_s': time.time() - w0, 'save_every': save_every,
                    'basis': 'B'}
            tmp = out + '.tmp.npz'
            np.savez_compressed(tmp, meta=json.dumps(meta), **{k: np.array(v) for k, v in rec.items()},
                                confs=np.array(confs))
            os.replace(tmp, out)
            last_ck = time.time()
    print(json.dumps({'out': out, 'acc': (s.acc / np.maximum(1, s.tries)).tolist(), 'rho': rho_final.tolist(),
                      'cpu_s': time.process_time() - t0}))


if __name__ == '__main__':
    main(sys.argv)
