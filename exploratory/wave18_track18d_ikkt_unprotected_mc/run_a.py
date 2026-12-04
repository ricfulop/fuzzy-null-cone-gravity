"""Sampler A driver: phase-quenched HMC run with incremental checkpoints.

Usage: python run_a.py OMEGA START NTHERM NMEAS EPS TRAJLEN SEED OUT.npz [SAVE_EVERY [N]]   (N defaults to 3)
START in {fs3, fs12, triv, rand}.
"""
from __future__ import annotations

import os

for _k, _v in (('OMP_NUM_THREADS', '2'), ('OPENBLAS_NUM_THREADS', '2'), ('MKL_NUM_THREADS', '2'),
               ('TORCH_NUM_THREADS', '4'), ('PYTHONDONTWRITEBYTECODE', '1')):
    os.environ.setdefault(_k, _v)

import json
import sys
import time

import numpy as np

import ikkt_a as A

FIELDS = ['tr2', 'x3x10', 'S4', 'S2', 'S3', 'logpf', 'phase', 'tm', 'cas', 'acc', 'dH']


def start_config(m, start, rng):
    if start == 'fs3':
        X = m.saddle((m.N,))
    elif start == 'fs12':
        X = m.saddle((1, 2))
    elif start == 'triv':
        X = np.zeros((10, m.D))
        X[9] = 0.0
    elif start == 'rand':
        X = rng.standard_normal((10, m.D)) / np.sqrt(2 * m.mass2[:, None])
    else:
        raise ValueError(start)
    return X + 1e-3 * rng.standard_normal(X.shape)


def measure(m, X):
    Mf = m.fermion_matrix(X)
    ph, lg = A.pfaffian_householder(Mf)
    _, W = m.logabs_pf_and_inv(Mf)
    tm = 0.5 * np.trace(W @ m.Mmass)
    S4, S2, S3 = m.action_parts(X)
    Xm = m.to_mats(X)
    cas = np.linalg.eigvalsh(np.einsum('iab,ibc->ac', Xm[:3], Xm[:3]))
    return {'tr2': np.sum(X * X, axis=1), 'x3x10': float(X[2] @ X[9]), 'S4': S4, 'S2': S2, 'S3': S3,
            'logpf': lg, 'phase': ph, 'tm': complex(tm), 'cas': cas}


def main(argv):
    Om = float(argv[1])
    start = argv[2]
    ntherm, nmeas = int(argv[3]), int(argv[4])
    eps, tl = float(argv[5]), float(argv[6])
    seed = int(argv[7])
    out = argv[8]
    save_every = int(argv[9]) if len(argv) > 9 else 10
    N = int(argv[10]) if len(argv) > 10 else 3
    rng = np.random.default_rng(seed + 7919)
    m = A.Model(N, Om)
    X0 = start_config(m, start, rng)
    h = A.HMC(m, X0, eps, tl, seed)
    t0 = time.process_time()
    w0 = time.time()
    for _ in range(ntherm):
        h.trajectory()
    therm_acc = h.n_acc / max(1, h.n_traj)
    rec = {k: [] for k in FIELDS}
    confs = []
    cur = measure(m, h.X)
    last_ck = time.time()
    for t in range(nmeas):
        acc = h.trajectory()
        if acc:
            cur = measure(m, h.X)
        for k, v in cur.items():
            rec[k].append(v)
        rec['acc'].append(acc)
        rec['dH'].append(h.last_dH)
        if t % save_every == 0:
            confs.append(h.X.copy())
        if time.time() - last_ck > 120 or t == nmeas - 1:
            meta = {'sampler': 'A-HMC', 'N': N, 'Omega': Om, 'start': start, 'ntherm': ntherm, 'nmeas_done': t + 1,
                    'nmeas_target': nmeas, 'eps': eps, 'traj_len': tl, 'seed': seed, 'therm_acc': therm_acc,
                    'cpu_s': time.process_time() - t0, 'wall_s': time.time() - w0, 'save_every': save_every}
            tmp = out + '.tmp.npz'
            np.savez_compressed(tmp, meta=json.dumps(meta),
                                **{k: np.array(v) for k, v in rec.items()}, confs=np.array(confs))
            os.replace(tmp, out)
            last_ck = time.time()
    print(json.dumps({'out': out, 'acc': float(np.mean(rec['acc'])), 'cpu_s': time.process_time() - t0}))


if __name__ == '__main__':
    main(sys.argv)
