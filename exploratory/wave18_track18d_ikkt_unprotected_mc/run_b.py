"""Sampler B driver: Metropolis-within-Gibbs (bosonic-conditional proposals, exact Pfaffian accept).

Usage: python run_b.py OMEGA START NTHERM NMEAS DELTA SEED OUT.npz [SAVE_EVERY [N [MEAS_EVERY]]]
(N defaults to 3; one measurement every MEAS_EVERY sweeps, default 1; SAVE_EVERY counts measurements)
START in {fs3, fs12, triv, rand}. DELTA: half-width of the log-dilatation proposal.
The proposal memories come from the fixed set ikkt_b.RHO_SET (no adaptive tuning).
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
    delta = float(argv[5])
    seed = int(argv[6])
    out = argv[7]
    save_every = int(argv[8]) if len(argv) > 8 else 10
    N = int(argv[9]) if len(argv) > 9 else 3
    meas_every = int(argv[10]) if len(argv) > 10 else 1
    rng = np.random.default_rng(seed + 104729)
    m = B.ModelB(N, Om)
    c0 = start_mats(m, start, rng)
    s = B.GibbsSampler(m, c0, delta, seed)
    t0 = time.process_time()
    w0 = time.time()
    for _ in range(ntherm):
        s.sweep()
    s.acc[:] = 0
    s.tries[:] = 0
    s.dil_acc = s.dil_tries = 0
    rec = {k: [] for k in ['tr2', 'x3x10', 'S4', 'S2', 'S3', 'logpf', 'phase', 'tm', 'cas']}
    confs = []
    last_ck = time.time()
    for t in range(nmeas):
        for _ in range(meas_every):
            s.sweep()
        for k, v in measure(m, s).items():
            rec[k].append(v)
        if t % save_every == 0:
            confs.append(s.c.copy())
        if time.time() - last_ck > 120 or t == nmeas - 1:
            acc = (s.acc.sum(axis=0) / np.maximum(1, s.tries.sum(axis=0))).tolist()
            meta = {'sampler': 'B-Gibbs', 'N': N, 'Omega': Om, 'start': start, 'ntherm': ntherm, 'nmeas_done': t + 1,
                    'nmeas_target': nmeas, 'meas_every': meas_every, 'rho_set': list(B.RHO_SET), 'delta': delta, 'seed': seed,
                    'acc_per_rho': acc,
                    'acc_per_matrix': (s.acc.sum(axis=1) / np.maximum(1, s.tries.sum(axis=1))).tolist(),
                    'dil_acc': s.dil_acc / max(1, s.dil_tries),
                    'cpu_s': time.process_time() - t0, 'wall_s': time.time() - w0, 'save_every': save_every,
                    'basis': 'B'}
            tmp = out + '.tmp.npz'
            np.savez_compressed(tmp, meta=json.dumps(meta), **{k: np.array(v) for k, v in rec.items()},
                                confs=np.array(confs))
            os.replace(tmp, out)
            last_ck = time.time()
    print(json.dumps({'out': out, 'acc_per_rho': meta['acc_per_rho'], 'dil_acc': meta['dil_acc'],
                      'cpu_s': time.process_time() - t0}))


if __name__ == '__main__':
    main(sys.argv)
