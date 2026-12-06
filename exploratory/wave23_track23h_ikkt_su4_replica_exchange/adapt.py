"""Warm-up ladder adaptation and step-size tuning (frozen rule, design_gate.json 'ladder.adaptation').

After warm-up round j on ladder L_j (R sweeps), using the second half of the round:

* per edge e: mu_e = max(0, -<r_e>) (mean swap log-ratio; mu = E[Delta] in the Gaussian overlap model) and
  the Rao-Blackwell acceptance A_e = <min(1, e^r)>;
* thermodynamic length: d_e = sqrt(max(mu_e, 1e-6)), Lambda(Omega) piecewise linear through the rungs;
* proposal: K' = clip(ceil(Lambda_tot / d*) + 1, K_min, K_max) rungs at equal Lambda spacing, endpoints
  fixed, rounded to 3 decimals; d* = 2 erfcinv(A*), A* = 0.40 (Gaussian prediction A = erfc(d/2));
* stop rule: if j >= 1 and every A_e >= 0.25, the final ladder is L_j itself (already measured);
  otherwise L_{j+1} = proposal, up to J_max rounds, after which the last proposal is final;
* lower anchor: only if the bottom slot's Casimir marker never changes during the round, an anchor at
  Omega = 3.6 is prepended (a 4.2 that fails to mix);
* HMC step size per slot: eps' = eps exp(clip(2 (acc - acc*), -0.35, 0.35)), acc* = 0.88 (A) or 0.85 (C);
  for new rungs, log eps is interpolated linearly in Omega; trajectory length is 8.886/Omega (D08 of 18D).

Configurations for the next round: each new rung takes the configuration of the nearest old rung, scaled by
Omega_new/Omega_old (saddles scale with Omega). Warm-up data are never used in any estimate.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.special import erfcinv

import basins
import pt_analysis as PA

A_STAR = 0.40
A_STOP = 0.25
ANCHOR = 3.6
ACC_TARGET = {'A': 0.88, 'C': 0.85}


def d_star(a_star=A_STAR):
    return float(2.0 * erfcinv(a_star))


def propose(omegas, mu, kmin, kmax, a_star=A_STAR):
    om = np.asarray(omegas, float)
    d = np.sqrt(np.maximum(np.asarray(mu, float), 1e-6))
    lam = np.concatenate([[0.0], np.cumsum(d)])
    tot = float(lam[-1])
    K = int(min(kmax, max(kmin, math.ceil(tot / d_star(a_star)) + 1)))
    targets = np.linspace(0.0, tot, K)
    new = np.interp(targets, lam, om)
    new[0], new[-1] = om[0], om[-1]
    new = np.round(new, 3)
    return [float(x) for x in new], {'Lambda_tot': tot, 'd_star': d_star(a_star), 'K': K}


def tune_eps(eps, acc, kind):
    out = []
    for e, a in zip(eps, acc):
        f = math.exp(min(0.35, max(-0.35, 2.0 * (a - ACC_TARGET[kind]))))
        out.append(float(e * f))
    return out


def map_eps(old_om, eps, new_om):
    lo = np.interp(np.asarray(new_om, float), np.asarray(old_om, float), np.log(np.asarray(eps, float)))
    return [float(round(math.exp(x), 5)) for x in lo]


def map_configs(old_om, configs, new_om):
    out = []
    old = np.asarray(old_om, float)
    for o in new_om:
        j = int(np.argmin(np.abs(old - o)))
        out.append((np.asarray(configs[j], float) * (o / old[j])).tolist())
    return out


def evaluate_round(data, kind, N, R):
    """Statistics of one warm-up round from its chunk data (second half of the round only)."""
    sw = data['sweeps']
    half = int(sw[0]) + R // 2
    st = PA.swap_stats(data, half)
    sel = sw >= half
    acc = data['hmc_acc'][sel].mean(axis=0)
    om = data['metas'][0]['omegas']
    msel = data['m_sweep'] >= half
    cas = data['m_cas'][msel, 0, :]
    marks = [basins.casimir_marker(N, c, om[0]) for c in cas]
    bottom_changes = int(sum(1 for i in range(1, len(marks)) if marks[i] != marks[i - 1]))
    return {'omegas': om, 'mu': [s.get('mu', 0.0) for s in st], 'acc_rb': [s.get('acc_rb', 0.0) for s in st],
            'hmc_acc': [float(a) for a in acc], 'bottom_marker_changes': bottom_changes,
            'eps': data['metas'][-1]['eps']}


def decide(round_stats, j, kind, kmin, kmax, jmax):
    """Return (final: bool, new_omegas, new_eps, info) after warm-up round j (0-based)."""
    om = round_stats['omegas']
    eps_t = tune_eps(round_stats['eps'], round_stats['hmc_acc'], kind)
    anchor = round_stats['bottom_marker_changes'] == 0 and om[0] > ANCHOR
    if j >= 1 and min(round_stats['acc_rb']) >= A_STOP and not anchor:
        return True, list(om), [float(round(e, 5)) for e in eps_t], {'rule': 'stop: all edges >= 0.25'}
    new_om, info = propose(om, round_stats['mu'], kmin, kmax)
    if anchor:
        new_om = [ANCHOR] + new_om
        info['anchor'] = ANCHOR
    new_eps = map_eps(om, eps_t, new_om)
    final = j + 1 >= jmax
    info['rule'] = 'proposal' + (' (final after J_max rounds)' if final else '')
    return final, new_om, new_eps, info
