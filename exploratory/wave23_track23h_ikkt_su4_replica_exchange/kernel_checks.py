"""Exact-kernel checks for ladders 1 (sampler A) and 2 (sampler C), Task 2 of Track 23H.

For N = 3 and 4 at Omega = 4.2 and 8, on fixed random configurations near the irreducible saddle and
near a reducible one:

1. Forces: each kernel's analytic gradient of S_eff against a central finite difference (step 1e-5).
2. Cross-implementation: S_B, log|Pf M| and the Pfaffian phase from A's representation (LU, Householder)
   against C's (Parlett-Reid, B's basis) on the same Hermitian matrices.
3. Reversibility: one trajectory forward, momenta flipped, the same trajectory back; the configuration
   must return to the start.
4. Phase reflection: X10 -> -X10 conjugates Pf M (exact symmetry used by the reweighting).

Writes results/kernel_checks.json. Thresholds are frozen in design_gate.json (criterion K).
"""
from __future__ import annotations

import json
import os
import sys

sys.dont_write_bytecode = True
for _k, _v in (('OMP_NUM_THREADS', '2'), ('OPENBLAS_NUM_THREADS', '2'), ('MKL_NUM_THREADS', '2')):
    os.environ.setdefault(_k, _v)

import numpy as np

import ikkt_a as A
import ikkt_b as Bm
import sampler_c as C

HERE = os.path.dirname(os.path.abspath(__file__))


def fd_check(Sfun, gfun, X, rng, nprobe=12, h=1e-5):
    g = gfun(X)
    worst = 0.0
    for _ in range(nprobe):
        I = int(rng.integers(10))
        a = int(rng.integers(X.shape[1]))
        Xp = X.copy()
        Xm = X.copy()
        Xp[I, a] += h
        Xm[I, a] -= h
        fd = (Sfun(Xp) - Sfun(Xm)) / (2 * h)
        worst = max(worst, abs(fd - g[I, a]) / max(1.0, abs(fd)))
    return worst


def a_traj_reverse(m, X0, eps, nsteps, rng):
    lam = A.LAMBDA_OMELYAN
    P0 = rng.standard_normal(X0.shape)

    def run(X, P):
        X = X.copy()
        P = P.copy()
        _, g = m.S_eff_and_grad(X)
        for _ in range(nsteps):
            P -= lam * eps * g
            X += 0.5 * eps * P
            _, g = m.S_eff_and_grad(X)
            P -= (1.0 - 2.0 * lam) * eps * g
            X += 0.5 * eps * P
            _, g = m.S_eff_and_grad(X)
            P -= lam * eps * g
        return X, P
    X1, P1 = run(X0, P0)
    X2, _ = run(X1, -P1)
    return float(np.max(np.abs(X2 - X0)) / max(1.0, float(np.max(np.abs(X0)))))


def c_traj_reverse(m, X0, eps, nsteps, rng):
    P0 = rng.standard_normal(X0.shape)

    def run(X, P):
        g, _, _ = m.force_parts(X)
        P = P - 0.5 * eps * g
        for k in range(nsteps):
            X = X + eps * P
            g, _, _ = m.force_parts(X)
            if k < nsteps - 1:
                P = P - eps * g
        P = P - 0.5 * eps * g
        return X, P
    X1, P1 = run(X0.copy(), P0)
    X2, _ = run(X1, -P1)
    return float(np.max(np.abs(X2 - X0)) / max(1.0, float(np.max(np.abs(X0)))))


def run_checks():
    out = {'cases': []}
    rng = np.random.default_rng(20261204)
    for N in (3, 4):
        for Om in (4.2, 8.0):
            mA = A.Model(N, Om)
            mC = C.ModelC(N, Om)
            for sizes in ((N,), (N - 1, 1)):
                XA = mA.saddle(sizes) + 0.15 * rng.standard_normal((10, mA.D))
                Xm = mA.to_mats(XA)
                XC = mC.coords(Xm)
                # 1. forces
                fA = fd_check(mA.S_eff, lambda X: mA.S_eff_and_grad(X)[1], XA, rng)
                fC = fd_check(mC.S_eff, lambda X: mC.force_parts(X)[0], XC, rng)
                # 2. cross-implementation
                sbA = mA.SB(XA)
                sbC = mC.SB(XC)
                MA = mA.fermion_matrix(XA)
                MC = mC.fermion_matrix(XC)
                phA, lgA = A.pfaffian_householder(MA)
                phC, lgC = Bm.pfaffian_parlett_reid(MC)
                luA = mA.logabs_pf(MA)
                # 4. reflection X10 -> -X10
                XAr = XA.copy()
                XAr[9] *= -1.0
                phR, lgR = A.pfaffian_householder(mA.fermion_matrix(XAr))
                # 3. reversibility (short trajectories)
                revA = a_traj_reverse(mA, XA, 0.05, 6, rng)
                revC = c_traj_reverse(mC, XC, 0.03, 8, rng)
                out['cases'].append({
                    'N': N, 'Omega': Om, 'saddle': list(sizes),
                    'force_rel_err_A': fA, 'force_rel_err_C': fC,
                    'SB_abs_diff_A_C': abs(sbA - sbC) / max(1.0, abs(sbA)),
                    'logpf_abs_diff_householder_parlett': abs(lgA - lgC),
                    'logpf_abs_diff_lu_parlett': abs(luA - lgC),
                    'phase_abs_diff_A_C': abs(phA - phC),
                    'reflection_conj_err': abs(phR - np.conj(phA)) + abs(lgR - lgA),
                    'reversibility_A': revA, 'reversibility_C': revC,
                    'cos_theta': float(np.real(phA)),
                })
    keys = ['force_rel_err_A', 'force_rel_err_C', 'SB_abs_diff_A_C', 'logpf_abs_diff_householder_parlett',
            'logpf_abs_diff_lu_parlett', 'phase_abs_diff_A_C', 'reflection_conj_err', 'reversibility_A',
            'reversibility_C']
    out['max'] = {k: max(c[k] for c in out['cases']) for k in keys}
    return out


def main():
    import common as CM
    c0 = CM.cpu()
    res = run_checks()
    res['cpu_seconds'] = CM.cpu() - c0
    os.makedirs(os.path.join(HERE, 'results'), exist_ok=True)
    with open(os.path.join(HERE, 'results', 'kernel_checks.json'), 'w') as f:
        json.dump(res, f, indent=1, allow_nan=False)
    CM.ledger('1b:kernel_checks', res['cpu_seconds'], 'kernel_checks')
    print(json.dumps(res['max'], indent=1))


if __name__ == '__main__':
    main()
