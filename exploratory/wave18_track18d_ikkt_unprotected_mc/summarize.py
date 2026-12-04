"""Estimators for the polarized IKKT SU(3) runs (decisions D06, D07, D11-D13, D17).

load(path) -> per-chain record; estimate(chains, Omega) -> dict of reweighted observables
with Gamma-method tau_int per chain and pooled-block jackknife errors across chains.
"""
from __future__ import annotations

import json
import math

import numpy as np

import analysis as an

TARGET = {2.0: -8.46128485904, 4.2: 2.36040006537, 8.0: 17.9999999852}   # X17D, SU(3) <Tr phi^2>


def load(path):
    d = np.load(path, allow_pickle=False)
    meta = json.loads(str(d['meta']))
    rec = {k: d[k] for k in d.files if k not in ('meta',)}
    return meta, rec


def series(rec, Om):
    """Basic real series used by every estimator (one entry per measurement)."""
    ph = rec['phase']
    c = ph.real
    s = ph.imag
    tr2 = rec['tr2']
    a3 = tr2[:, :3].mean(axis=1)
    a10 = tr2[:, 3:].mean(axis=1)
    SB = rec['S4'] + rec['S2'] + rec['S3']
    vir = 4 * rec['S4'] + 3 * rec['S3'] + 2 * rec['S2']
    tmr = (rec['tm'] * ph).real                      # Re(t_m e^{i theta})
    return {
        'c': c, 's': s,
        'a3': a3, 'a10': a10, 'l3': tr2[:, 2], 'l10': tr2[:, 9],
        'SB': SB, 'vir': vir, 'tmr': tmr, 'x3x10': rec['x3x10'],
        'W1': SB + 3 * Om ** 2 / 128.0 * (a3 - a10),
    }


# Every reweighted observable is <O cos theta> / <cos theta> (decision D07).
OBS = {
    'TrX3sq_sym': lambda q: q['a3'],
    'TrX10sq_sym': lambda q: q['a10'],
    'TrX3sq_lit': lambda q: q['l3'],
    'TrX10sq_lit': lambda q: q['l10'],
    'Trphi2_sym': lambda q: q['a3'] - q['a10'],
    'Trphi2_lit': lambda q: q['l3'] - q['l10'],
    'SB': lambda q: q['SB'],
    'W1_SB_plus_3Om2_128_Trphi2': lambda q: q['W1'],
    'W2_virial_plus_tm': None,        # numerator built in _pairs: (4 S4 + 3 S3 + 2 S2) cos + Re(t_m e^{i theta})
    'TrX3X10_cos': lambda q: q['x3x10'],
}


def _pairs(q, name):
    if name == 'W2_virial_plus_tm':
        num = q['vir'] * q['c'] + q['tmr']
    else:
        num = OBS[name](q) * q['c']
    return np.vstack([num, q['c']])


def pooled_jackknife(blocks_list, f):
    allb = np.concatenate(blocks_list, axis=1)       # (k, nb_total)
    nb = allb.shape[1]
    tot = allb.sum(axis=1)
    jk = np.array([f((tot - allb[:, j]) / (nb - 1)) for j in range(nb)])
    val = float(f(allb.mean(axis=1)))
    err = float(math.sqrt((nb - 1) / nb * np.sum((jk - jk.mean()) ** 2)))
    return val, err, nb


def block_means(a, b):
    nb = a.shape[1] // b
    return a[:, :nb * b].reshape(a.shape[0], nb, b).mean(axis=2)


def estimate(chains, Om, block=None, names=None):
    """chains: list of rec dicts (same sampler, same Omega). Returns per-observable results."""
    qs = [series(r, Om) for r in chains]
    names = names or list(OBS)
    out = {}
    # tau_int per chain for every observable (Gamma method on the ratio)
    taus = {}
    for name in names:
        taus[name] = [an.gamma_method(_pairs(q, name), an.ratio)['tau_int'] for q in qs]
    taus['cos'] = [an.gamma_method(q['c'][None, :])['tau_int'] for q in qs]
    tmax = max(max(v) for v in taus.values())
    capped = False
    if block is None:
        block = int(max(50, math.ceil(20 * tmax)))
        nmin = min(len(q['c']) for q in qs)
        if block > nmin // 8:                       # too short a chain for the rule (pilots only)
            block = max(1, nmin // 8)
            capped = True
    out['_block_capped'] = capped
    # D35: when the block is capped below 20 tau_int and there are >= 4 chains, also form the
    # delete-one-chain jackknife (each chain one block, length >= 20 tau_int) and quote the larger error.
    use_chain_jk = capped and len(qs) >= 4
    out['_chain_jackknife_considered'] = use_chain_jk
    for name in names:
        bl = [block_means(_pairs(q, name), block) for q in qs]
        val, err, nb = pooled_jackknife(bl, an.ratio)
        entry = {'value': val, 'error': err, 'tau_int_per_chain': taus[name], 'nblocks': nb, 'error_capped_block': err}
        if use_chain_jk:
            blc = [block_means(_pairs(q, name), _pairs(q, name).shape[1]) for q in qs]
            _, errc, _ = pooled_jackknife(blc, an.ratio)
            entry['error_chain_jackknife'] = errc
            entry['error'] = max(err, errc)
        out[name] = entry
    def _extra(arrs, f):
        bl = [block_means(a, block) for a in arrs]
        v, e, nb = pooled_jackknife(bl, f)
        d = {'value': v, 'error': e, 'nblocks': nb, 'error_capped_block': e}
        if use_chain_jk:
            _, ec, _ = pooled_jackknife([block_means(a, a.shape[1]) for a in arrs], f)
            d['error_chain_jackknife'] = ec
            d['error'] = max(e, ec)
        return d

    out['cos_theta'] = {**_extra([q['c'][None, :] for q in qs], lambda m: m[0]), 'tau_int_per_chain': taus['cos']}
    out['sin_theta'] = _extra([q['s'][None, :] for q in qs], lambda m: m[0])
    out['Trphi2_sin_over_cos'] = _extra([np.vstack([OBS['Trphi2_sym'](q) * q['s'], q['c']]) for q in qs], an.ratio)
    out['_block'] = block
    out['_n_meas'] = int(sum(len(q['c']) for q in qs))
    out['_tau_max'] = float(tmax)
    return out


def plateau(chains, Om, name, blocks=(1, 2, 4, 8, 16, 32, 64, 128, 256, 512)):
    qs = [series(r, Om) for r in chains]
    res = []
    for b in blocks:
        bl = [block_means(_pairs(q, name), b) for q in qs]
        if sum(x.shape[1] for x in bl) < 20:
            break
        v, e, nb = pooled_jackknife(bl, an.ratio)
        res.append({'block': b, 'error': e, 'nblocks': nb})
    return res


def error_vs_length(chains, Om, name, block, fracs=(1 / 16, 1 / 8, 1 / 4, 1 / 2, 1.0)):
    qs = [series(r, Om) for r in chains]
    res = []
    for fr in fracs:
        bl = []
        n = 0
        for q in qs:
            m = int(len(q['c']) * fr)
            pr = _pairs(q, name)[:, :m]
            n += m
            if m >= 2 * block:
                bl.append(block_means(pr, block))
        if sum(x.shape[1] for x in bl) < 10:
            continue
        v, e, nb = pooled_jackknife(bl, an.ratio)
        res.append({'frac': fr, 'n_meas': n, 'value': v, 'error': e})
    return res


def combine(a, b):
    """Inverse-variance combination and the A-B z-score."""
    wa, wb = 1 / a['error'] ** 2, 1 / b['error'] ** 2
    v = (a['value'] * wa + b['value'] * wb) / (wa + wb)
    e = math.sqrt(1 / (wa + wb))
    z = (a['value'] - b['value']) / math.sqrt(a['error'] ** 2 + b['error'] ** 2)
    return {'value': v, 'error': e, 'z_AB': z}
