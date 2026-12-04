"""Shared helpers for the Track 23H stage analyses: loading a ladder with its labels, mobility metrics and
slot estimates. All rules are those frozen in design_gate.json."""
from __future__ import annotations

import glob
import json
import os
import resource

import numpy as np

import kernels
import pt
import pt_analysis as PA

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, 'runs')


def design():
    with open(os.path.join(HERE, 'design_gate.json')) as f:
        return json.load(f)


def clean(obj):
    """JSON-safe copy: numpy scalars to Python, non-finite floats to None, tuples to lists, keys to str."""
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return [clean(v) for v in obj.tolist()]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return v if np.isfinite(v) else None
    if isinstance(obj, set):
        return sorted(clean(v) for v in obj)
    return obj


def write_json(path, obj):
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(clean(obj), f, indent=1, allow_nan=False)
        f.write('\n')
    os.replace(tmp, path)


def cpu():
    r = resource.getrusage(resource.RUSAGE_SELF)
    return r.ru_utime + r.ru_stime


def ledger(label, seconds, note=''):
    with open(os.path.join(RUNS, 'ledger.jsonl'), 'a') as f:
        f.write(json.dumps({'file': note, 'cpu': round(seconds, 1), 'label': label}) + '\n')


def load_labels(run_dir, phase, c_sweep):
    lab = {}
    for fn in sorted(glob.glob(os.path.join(run_dir, f'labels_{phase}_c*.json'))):
        with open(fn) as f:
            d = json.load(f)
        for s, row in zip(d['c_sweep'], d['labels']):
            lab[int(s)] = row
    missing = [int(s) for s in c_sweep if int(s) not in lab]
    if missing:
        raise ValueError(f'{len(missing)} stored configurations without labels in {run_dir} {phase}')
    return [lab[int(s)] for s in c_sweep]


def concat(datas):
    out = {}
    for k in datas[0]:
        if k in ('metas', 'files'):
            out[k] = sum((d[k] for d in datas), [])
        else:
            out[k] = np.concatenate([d[k] for d in datas], axis=0)
    return out


def ladder_info(lad, phases=('measure',)):
    d = design()
    L = d['ladders'][lad]
    rdir = os.path.join(RUNS, lad)
    datas = [PA.load_phase(rdir, ph) for ph in phases]
    labs = []
    for ph, dd in zip(phases, datas):
        labs += load_labels(rdir, ph, dd['c_sweep'])
    data = concat(datas) if len(datas) > 1 else datas[0]
    om = data['metas'][0]['omegas']
    K = len(om)
    seed_parts = pt.seed_assignment(L['N'], K, L['seed_cycle_from_top'])
    return {'L': L, 'data': data, 'labels': labs, 'omegas': om, 'K': K, 'seed_parts': seed_parts,
            'seed_slot': list(range(K)), 'irr': kernels.irreducible(L['N']),
            'valid': set(kernels.part_name(p) for p in kernels.PARTITIONS[L['N']]), 'rdir': rdir}


def mobility(info, burn_sweep, window_start=None):
    """Pilot criteria P1-P4 for one ladder. Round trips, basin changes and arrivals use every sweep since the
    window start (default: the re-seeding); swap acceptance uses sweeps >= burn."""
    data, K = info['data'], info['K']
    sw = data['sweeps']
    s0 = int(sw[0]) if window_start is None else int(window_start)
    sel = sw >= s0
    rt = PA.round_trips(data['walker_at'][sel], sw[sel])
    st = PA.swap_stats(data, burn_sweep)
    accs = [e['acc_rb'] for e in st]
    csel = data['c_sweep'] >= s0
    labs = [l for l, keep in zip(info['labels'], csel) if keep]
    hist = PA.walker_label_history(data['c_sweep'][csel], data['c_walker'][csel], labs)
    bc = PA.basin_changes(hist, {0, 1}, info['valid'])
    hist_all = PA.walker_label_history(data['c_sweep'], data['c_walker'], info['labels'])
    arr = PA.outside_arrivals(hist_all, info['seed_parts'], info['seed_slot'], info['irr'], data['walker_at'], sw, K)
    n_sweeps = int(sel.sum())
    return {
        'min_edge_acc': float(min(accs)), 'edge_acc': accs, 'edge_mu': [e['mu'] for e in st],
        'n_round_trips': rt['n_round_trips'], 'walkers_with_round_trip': rt['walkers_with_round_trip'],
        'n_down': rt['n_down'], 'n_up': rt['n_up'],
        'first_round_trip_sweep': min([c[0] for c in rt['completions'].values() if c], default=None),
        'per_walker_round_trip_time': PA.per_walker_round_trip_time(n_sweeps, K, rt['n_round_trips']),
        'basin_walkers': int(sum(1 for v in bc.values() if v['n'] > 0)),
        'basin_changes': int(sum(v['n'] for v in bc.values())),
        'basin_change_examples': {str(w): v['events'][:5] for w, v in bc.items() if v['n'] > 0},
        'arrivals': len(arr), 'arrival_sweeps': {str(w): s for w, s in arr.items()},
        'n_sweeps': n_sweeps,
    }


def slot_estimate(info, k, burn_sweep, trt_sweeps, weight=None):
    data = info['data']
    m = int(info['L']['measure_every'])
    ser = PA.slot_series(data, k, burn_sweep, weight)
    trt = trt_sweeps / m if np.isfinite(trt_sweeps) else float('inf')
    est = PA.estimate(ser, trt)
    est['ess'] = {n: est['n'] / (2.0 * max(0.5, est['tau_int'][n])) for n in ('gate', 'X3', 'X10')}
    return est


def occupation(info, k, burn_sweep):
    """Phase-reweighted basin occupation of slot k (labelled configurations after burn); the phase at the
    stored-configuration sweep is that of the measurement at the same sweep."""
    data = info['data']
    msw = data['m_sweep']
    pos = {int(s): i for i, s in enumerate(msw)}
    cnt = {}
    wsum = 0.0
    n = 0
    for i, s in enumerate(data['c_sweep']):
        if s < burn_sweep or int(s) not in pos:
            continue
        c = float(data['m_phase_re'][pos[int(s)], k])
        lab = info['labels'][i][k]
        cnt[lab] = cnt.get(lab, 0.0) + c
        wsum += c
        n += 1
    return {'n': n, 'fractions': {k2: v / wsum for k2, v in sorted(cnt.items())} if wsum else {}}


def ward(info, k, burn_sweep, N, Om):
    """W1 = <S_B> + (3 Omega^2/128) <Tr phi^2> - 4.5 D and W2 = Re<(4S4+3S3+2S2+t_m) e^{i theta}>/<cos> - 18 D,
    phase-reweighted, with blocked jackknife errors (block 200 measurements, capped at n/10)."""
    import analysis as AN
    data = info['data']
    sel = data['m_sweep'] >= burn_sweep
    D = N * N - 1
    tr2 = data['m_tr2'][sel, k, :]
    c = data['m_phase_re'][sel, k]
    s = data['m_phase_im'][sel, k]
    S4, S2, S3 = data['m_S4'][sel, k], data['m_S2'][sel, k], data['m_S3'][sel, k]
    tre, tim = data['m_tm_re'][sel, k], data['m_tm_im'][sel, k]
    gate = tr2[:, :3].mean(axis=1) - tr2[:, 3:].mean(axis=1)
    SB = S4 + S2 + S3
    w2r = 4 * S4 + 3 * S3 + 2 * S2 + tre
    ser = np.vstack([SB * c, gate * c, w2r * c - tim * s, c])
    b = max(1, min(200, ser.shape[1] // 10))
    j1 = AN.blocked_jackknife(ser, lambda m: m[0] / m[3] + 3 * Om * Om / 128 * m[1] / m[3] - 4.5 * D, b)
    j2 = AN.blocked_jackknife(ser, lambda m: m[2] / m[3] - 18.0 * D, b)
    return {'W1_residual': j1['value'], 'W1_error': j1['error'], 'W1_z': j1['value'] / j1['error'] if j1['error'] else 0.0,
            'W2_residual': j2['value'], 'W2_error': j2['error'], 'W2_z': j2['value'] / j2['error'] if j2['error'] else 0.0,
            'W1_target': 4.5 * D, 'W2_target': 18.0 * D}
