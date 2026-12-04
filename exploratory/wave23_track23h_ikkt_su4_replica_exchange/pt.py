"""Replica exchange in Omega for the polarized IKKT model (Track 23H).

One ladder = K slots at couplings Omega_0 < ... < Omega_{K-1}, one kernel per slot (all of one type, A or C),
one ladder-wide numpy Generator (PCG64). One sweep t is:

1. one local HMC trajectory in every slot (slot order 0..K-1);
2. deterministic even/odd (DEO) swaps: every edge (k, k+1) with k = t mod 2 is attempted, in increasing k.
   The swap log-ratio uses the exact phase-quenched action at both adjacent Omega for both configurations,
       r = [S_k(X_k) + S_{k+1}(X_{k+1})] - [S_k(X_{k+1}) + S_{k+1}(X_k)],
   accepted with probability min(1, e^r). A shadow log-ratio r_bad with one deliberately wrong action,
   S_mid(X_k) in place of S_k(X_k) with Omega_mid = (Omega_k + Omega_{k+1})/2, is recorded for the negative
   control and never used;
3. bookkeeping: the walker id held by each slot (walkers are configurations followed through swaps);
4. every m sweeps every slot is measured at its own Omega (phase included, for reweighting within the slot);
5. every s sweeps every slot's configuration is stored (float32) for gradient-flow basin labels.

Every chunk is resumable: the full state (configurations in full precision, walker map, RNG state,
step sizes) is checkpointed at the end of the chunk, and each chunk stops after cpu_limit CPU seconds.
While the 1-minute load average exceeds the back-off threshold the chunk sleeps (logged).
"""
from __future__ import annotations

import json
import math
import os
import resource
import sys
import time

import numpy as np

import kernels

LOAD_BACKOFF = 16.0


def cpu_seconds():
    r = resource.getrusage(resource.RUSAGE_SELF)
    return r.ru_utime + r.ru_stime


def seed_assignment(N, K, cycle_from_top):
    """Partition per slot (slot 0 = lowest Omega), cycling the frozen list from the top slot down."""
    parts = [None] * K
    for j in range(K):
        parts[K - 1 - j] = kernels.part_name(cycle_from_top[j % len(cycle_from_top)])
    return parts


def parse_part(name):
    return tuple(int(x) for x in name.strip('()').split(','))


def swap_logratio(S_a_of_a, S_b_of_b, S_a_of_b, S_b_of_a):
    """Log acceptance ratio of exchanging the configurations of slots a and b: the exact phase-quenched
    actions at both adjacent Omega for both configurations (four evaluations)."""
    return (S_a_of_a + S_b_of_b) - (S_a_of_b + S_b_of_a)


def swap_logratio_misspecified(slot_a, shadow_a, slot_b, Xa, Xb):
    """Negative control only: the first of the four actions is taken at the wrong coupling
    (Omega_mid = (Omega_a + Omega_b)/2 instead of Omega_a). Never used to accept a swap."""
    return swap_logratio(shadow_a.S_eff(Xa), slot_b.S_eff(Xb), slot_a.S_eff(Xb), slot_b.S_eff(Xa))


class Ladder:
    def __init__(self, state):
        self.st = state
        self.kind = state['kind']
        self.N = int(state['N'])
        self.om = [float(x) for x in state['omegas']]
        self.K = len(self.om)
        self.rng = np.random.default_rng()
        self.rng.bit_generator.state = state['rng_state']
        K = kernels.KERNELS[self.kind]
        self.slots = [K(self.N, self.om[k], state['eps'][k], state['traj_len'][k], self.rng) for k in range(self.K)]
        for k in range(self.K):
            self.slots[k].set_config(np.asarray(state['configs'][k], float))
        self.walker_at = np.array(state['walker_at'], int)
        self.shadow = None
        if state.get('shadow', True):
            mk = kernels.KERNELS[self.kind]
            self.shadow = [mk(self.N, 0.5 * (self.om[k] + self.om[k + 1]), 1.0, 1.0, self.rng) for k in range(self.K - 1)]

    def swap_edge(self, k):
        a, b = self.slots[k], self.slots[k + 1]
        Xa, Xb = a.X.copy(), b.X.copy()
        Saa, Sbb = a.S, b.S
        Sab = a.S_eff(Xb)
        Sba = b.S_eff(Xa)
        r = swap_logratio(Saa, Sbb, Sab, Sba)
        rbad = float('nan')
        if self.shadow is not None:
            rbad = swap_logratio(self.shadow[k].S_eff(Xa), Sbb, Sab, Sba)
        acc = bool(r >= 0 or self.rng.random() < math.exp(r))
        if acc:
            a.set_config(Xb)
            b.set_config(Xa)
            self.walker_at[k], self.walker_at[k + 1] = self.walker_at[k + 1], self.walker_at[k]
        return r, rbad, acc

    def sweep(self, t):
        K = self.K
        hacc = np.zeros(K, np.int8)
        dH = np.zeros(K)
        for k in range(K):
            hacc[k] = self.slots[k].trajectory()
            dH[k] = self.slots[k].last_dH
        sr = np.full(K - 1, np.nan)
        sb = np.full(K - 1, np.nan)
        sa = np.full(K - 1, -1, np.int8)
        for k in range(t % 2, K - 1, 2):
            r, rb, ac = self.swap_edge(k)
            sr[k], sb[k], sa[k] = r, rb, ac
        return hacc, dH, sr, sb, sa

    def checkpoint_state(self):
        st = dict(self.st)
        st['configs'] = [s.X.tolist() for s in self.slots]
        st['walker_at'] = self.walker_at.tolist()
        st['rng_state'] = self.rng.bit_generator.state
        st['eps'] = [s.eps for s in self.slots]
        return st


def new_state(kind, N, omegas, eps, traj_len, seed, seed_parts, phase, measure_every, conf_every,
              shadow=True, noise=1e-3, label=''):
    """Fresh ladder: slot k starts at the classical saddle of seed_parts[k] at Omega_k plus Gaussian noise."""
    rng = np.random.default_rng(seed)
    Kc = kernels.KERNELS[kind]
    configs = []
    for k, om in enumerate(omegas):
        ker = Kc(N, om, 1.0, 1.0, rng)
        X = ker.saddle(parse_part(seed_parts[k]))
        configs.append((X + noise * rng.standard_normal(X.shape)).tolist())
    return {
        'label': label, 'kind': kind, 'N': int(N), 'omegas': [float(o) for o in omegas],
        'eps': [float(e) for e in eps], 'traj_len': [float(t) for t in traj_len], 'seed': int(seed),
        'seed_parts': list(seed_parts), 'walker_seed_slot': list(range(len(omegas))),
        'phase': phase, 'sweep': 0, 'chunk': 0, 'measure_every': int(measure_every),
        'conf_every': int(conf_every), 'shadow': bool(shadow),
        'rng_state': rng.bit_generator.state, 'configs': configs, 'walker_at': list(range(len(omegas))),
        'cpu_seconds': 0.0,
    }


def save_json(path, obj):
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(obj, f, allow_nan=False)
    os.replace(tmp, path)


def load_json(path):
    with open(path) as f:
        return json.load(f)


def run_chunk(state_path, out_dir, cpu_limit, max_sweeps, log=None):
    """Run sweeps until cpu_limit CPU seconds or max_sweeps (total in this phase); write data + checkpoint."""
    st = load_json(state_path)
    lad = Ladder(st)
    K, N, D = lad.K, lad.N, lad.slots[0].D
    m_every, c_every = int(st['measure_every']), int(st['conf_every'])
    t0 = int(st['sweep'])
    c0 = cpu_seconds()
    w0 = time.time()
    backoff = 0.0
    rec = {k: [] for k in ('sweeps', 'walker_at', 'hmc_acc', 'dH', 'swap_r', 'swap_rbad', 'swap_acc')}
    meas = {k: [] for k in ('sweep', 'walker', 'tr2', 'x3x10', 'S4', 'S2', 'S3', 'logpf', 'phase_re',
                            'phase_im', 'tm_re', 'tm_im', 'cas', 'g')}
    confs = {'sweep': [], 'walker': [], 'X': []}
    t = t0
    while t < max_sweeps and cpu_seconds() - c0 < cpu_limit:
        while os.getloadavg()[0] > LOAD_BACKOFF:
            time.sleep(30)
            backoff += 30
        hacc, dH, sr, sb, sa = lad.sweep(t)
        rec['sweeps'].append(t)
        rec['walker_at'].append(lad.walker_at.copy())
        rec['hmc_acc'].append(hacc)
        rec['dH'].append(dH)
        rec['swap_r'].append(sr)
        rec['swap_rbad'].append(sb)
        rec['swap_acc'].append(sa)
        if t % m_every == 0:
            row = [lad.slots[k].measure(lad.slots[k].X) for k in range(K)]
            meas['sweep'].append(t)
            meas['walker'].append(lad.walker_at.copy())
            for key in ('x3x10', 'S4', 'S2', 'S3', 'logpf', 'g'):
                meas[key].append([r[key] for r in row])
            meas['tr2'].append([r['tr2'] for r in row])
            meas['cas'].append([r['cas'] for r in row])
            meas['phase_re'].append([r['phase'].real for r in row])
            meas['phase_im'].append([r['phase'].imag for r in row])
            meas['tm_re'].append([r['tm'].real for r in row])
            meas['tm_im'].append([r['tm'].imag for r in row])
        if t % c_every == 0:
            confs['sweep'].append(t)
            confs['walker'].append(lad.walker_at.copy())
            confs['X'].append(np.array([s.X for s in lad.slots], np.float32))
        t += 1
    cpu = cpu_seconds() - c0
    chunk = int(st['chunk'])
    meta = {'label': st.get('label', ''), 'kind': st['kind'], 'N': N, 'omegas': lad.om, 'phase': st['phase'],
            'chunk': chunk, 'sweep_start': t0, 'sweep_end': t, 'cpu_seconds': cpu, 'wall_seconds': time.time() - w0,
            'backoff_seconds': backoff, 'eps': [s.eps for s in lad.slots], 'traj_len': st['traj_len'],
            'measure_every': m_every, 'conf_every': c_every, 'seed': st['seed']}
    arrays = {}
    nrec = len(rec['sweeps'])
    arrays['sweeps'] = np.array(rec['sweeps'], np.int64).reshape(nrec)
    arrays['walker_at'] = np.array(rec['walker_at'], np.int16).reshape(nrec, K)
    arrays['hmc_acc'] = np.array(rec['hmc_acc'], np.int8).reshape(nrec, K)
    arrays['dH'] = np.array(rec['dH'], float).reshape(nrec, K)
    arrays['swap_r'] = np.array(rec['swap_r'], float).reshape(nrec, K - 1)
    arrays['swap_rbad'] = np.array(rec['swap_rbad'], float).reshape(nrec, K - 1)
    arrays['swap_acc'] = np.array(rec['swap_acc'], np.int8).reshape(nrec, K - 1)
    nm = len(meas['sweep'])
    arrays['m_sweep'] = np.array(meas['sweep'], np.int64).reshape(nm)
    arrays['m_walker'] = np.array(meas['walker'], np.int16).reshape(nm, K)
    arrays['m_tr2'] = np.array(meas['tr2'], float).reshape(nm, K, 10)
    arrays['m_cas'] = np.array(meas['cas'], float).reshape(nm, K, N)
    for key in ('x3x10', 'S4', 'S2', 'S3', 'logpf', 'g', 'phase_re', 'phase_im', 'tm_re', 'tm_im'):
        arrays['m_' + key] = np.array(meas[key], float).reshape(nm, K)
    nc = len(confs['sweep'])
    arrays['c_sweep'] = np.array(confs['sweep'], np.int64).reshape(nc)
    arrays['c_walker'] = np.array(confs['walker'], np.int16).reshape(nc, K)
    arrays['c_X'] = np.array(confs['X'], np.float32).reshape(nc, K, 10, D)
    os.makedirs(out_dir, exist_ok=True)
    fn = os.path.join(out_dir, f"{st['phase']}_c{chunk:03d}.npz")
    tmp = fn + '.tmp.npz'
    np.savez_compressed(tmp, meta=json.dumps(meta), **arrays)
    os.replace(tmp, fn)
    new = lad.checkpoint_state()
    new['sweep'] = t
    new['chunk'] = chunk + 1
    new['cpu_seconds'] = float(st.get('cpu_seconds', 0.0)) + cpu
    save_json(state_path, new)
    line = json.dumps({'file': os.path.basename(fn), 'sweeps': [t0, t], 'cpu': round(cpu, 1),
                       'backoff': backoff, 'label': st.get('label', '')})
    if log:
        with open(log, 'a') as f:
            f.write(line + '\n')
    return meta


def main(argv):
    # python pt.py STATE.json OUT_DIR CPU_LIMIT_SECONDS MAX_SWEEPS [LOG]
    state, out_dir, cpu_limit, max_sweeps = argv[1], argv[2], float(argv[3]), int(argv[4])
    log = argv[5] if len(argv) > 5 else None
    meta = run_chunk(state, out_dir, cpu_limit, max_sweeps, log)
    print(json.dumps({'chunk': meta['chunk'], 'sweeps': [meta['sweep_start'], meta['sweep_end']],
                      'cpu': round(meta['cpu_seconds'], 1)}))


if __name__ == '__main__':
    sys.dont_write_bytecode = True
    main(sys.argv)
