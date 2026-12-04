"""Build results/results.json from the runs listed in runs/manifest.json.

Every quoted Monte Carlo number in report.md and the handoff comes from this file. The SU(3)
acceptance gate (decision D11) is evaluated here, once, after the last production pass.
"""
from __future__ import annotations

import os

for _k, _v in (('OMP_NUM_THREADS', '2'), ('OPENBLAS_NUM_THREADS', '2'), ('MKL_NUM_THREADS', '2'),
               ('PYTHONDONTWRITEBYTECODE', '1')):
    os.environ.setdefault(_k, _v)

import glob
import json
import sys

import numpy as np

import oneloop
import sectors
import summarize as sm

HERE = os.path.dirname(os.path.abspath(__file__))
OMEGAS = (8.0, 4.2, 2.0)
REPORTED = ['TrX3sq_sym', 'TrX10sq_sym', 'Trphi2_sym', 'TrX3sq_lit', 'TrX10sq_lit', 'Trphi2_lit', 'SB',
            'W1_SB_plus_3Om2_128_Trphi2', 'W2_virial_plus_tm', 'TrX3X10_cos']
EXACT = {'W1_SB_plus_3Om2_128_Trphi2': 36.0, 'W2_virial_plus_tm': 144.0, 'TrX3X10_cos': 0.0}
COS_BINS = np.linspace(-1.0, 1.0, 41)


def _core():
    sys.path.insert(0, os.path.join(HERE, 'inputs'))
    import x17d_ikkt_core as K
    return K


def x17d_weights():
    rows = {}
    with open(os.path.join(HERE, 'inputs', 'x17d_sector_table.tsv')) as fh:
        hdr = fh.readline().rstrip('\n').split('\t')
        for line in fh:
            r = dict(zip(hdr, line.rstrip('\n').split('\t')))
            if r['N'] != '3':
                continue
            rows.setdefault(float(r['omega']), {})[r['sector']] = (float(r['z_audit']), float(r['trphi2_audit']))
    out = {}
    for Om, d in rows.items():
        Z = sum(z for z, _ in d.values())
        out[Om] = {'weights': {k: z / Z for k, (z, _) in d.items()},
                   'sector_trphi2': {k: t for k, (_, t) in d.items()},
                   'total_trphi2': sum(z * t for z, t in d.values()) / Z}
    return out


def localization_curve(N, omegas):
    K = _core()
    return [{'Omega': float(o), 'Trphi2': float(K.totals(K.sector_table(N, float(o)))[1])} for o in omegas]


def su2_targets():
    K = _core()
    return {f'{Om:g}': float(K.totals(K.sector_table(2, Om))[1]) for Om in (2.0, 4.2)}


def fig8_at(points, Om):
    """2611.03807 Fig. 8 value at Om: the digitized point if present, else log-linear interpolation."""
    for p in points:
        if abs(p['Omega'] - Om) < 0.02:
            return {'value': p['value'], 'rel_unc': p['rel_unc'], 'interpolated': False}
    lo = max((p for p in points if p['Omega'] < Om), key=lambda p: p['Omega'])
    hi = min((p for p in points if p['Omega'] > Om), key=lambda p: p['Omega'])
    f = (Om - lo['Omega']) / (hi['Omega'] - lo['Omega'])
    v = float(np.exp(np.log(lo['value']) + f * (np.log(hi['value']) - np.log(lo['value']))))
    return {'value': v, 'rel_unc': max(lo['rel_unc'], hi['rel_unc']), 'interpolated': True,
            'between': [lo['Omega'], hi['Omega']]}


def load_runs(man, **sel):
    out = []
    for r in man['runs']:
        if all((abs(r[k] - v) < 1e-9) if isinstance(v, float) else r[k] == v for k, v in sel.items()):
            meta, rec = sm.load(os.path.join(HERE, r['file']))
            if meta['nmeas_done'] != meta['nmeas_target']:
                raise SystemExit(f'incomplete run {r["file"]}')
            out.append((r, meta, rec))
    return out


def _conf_cos(meta, rec):
    se = int(meta['save_every'])
    idx = np.arange(len(rec['confs'])) * se
    return rec['phase'].real[idx[idx < len(rec['phase'])]]


def occupation_summary(loaded):
    counts, wnum = {}, {}
    n = 0
    wden = 0.0
    for r, meta, rec in loaded:
        occ, _ = sectors.occupations(meta, rec)
        n += occ.pop('n')
        csum = float(np.sum(_conf_cos(meta, rec)))
        wden += csum
        for k, v in occ.items():
            counts[k] = counts.get(k, 0) + v['count']
            wnum[k] = wnum.get(k, 0.0) + v['frac_reweighted'] * csum
    return {k: {'count': counts[k], 'frac_pq': counts[k] / n, 'frac_reweighted': wnum[k] / wden} for k in counts}, n


def sampler_block(loaded, Om):
    recs = [x[2] for x in loaded]
    metas = [x[1] for x in loaded]
    est = sm.estimate(recs, Om)
    chains = []
    for r, meta, rec in loaded:
        e1 = sm.estimate([rec], Om, block=est['_block'], names=['TrX3sq_sym', 'TrX10sq_sym', 'Trphi2_sym'])
        chains.append({'file': r['file'], 'start': r['start'], 'seed': r['seed'], 'n_meas': int(len(rec['phase'])),
                       'cpu_s': meta['cpu_s'],
                       **{k: {'value': e1[k]['value'], 'error': e1[k]['error']} for k in ('TrX3sq_sym', 'TrX10sq_sym', 'Trphi2_sym')}})
    by_start = {}
    for st in sorted({r['start'] for r, _, _ in loaded}):
        sub = [rec for r, _, rec in loaded if r['start'] == st]
        e = sm.estimate(sub, Om, block=est['_block'], names=['TrX3sq_sym', 'TrX10sq_sym', 'Trphi2_sym'])
        by_start[st] = {k: {'value': e[k]['value'], 'error': e[k]['error']} for k in ('TrX3sq_sym', 'TrX10sq_sym', 'Trphi2_sym')}
    occ, n_occ = occupation_summary(loaded)
    cosv = np.concatenate([rec['phase'].real for rec in recs])
    hist, _ = np.histogram(cosv, bins=COS_BINS)
    return {
        'estimates': {k: est[k] for k in REPORTED + ['cos_theta', 'sin_theta', 'Trphi2_sin_over_cos']},
        'block': est['_block'], 'block_capped': est['_block_capped'], 'n_meas': est['_n_meas'], 'tau_max': est['_tau_max'],
        'n_chains': len(loaded), 'chains': chains, 'by_start': by_start,
        'cpu_s': float(sum(m['cpu_s'] for m in metas)),
        'plateau_Trphi2': sm.plateau(recs, Om, 'Trphi2_sym'),
        'plateau_TrX10sq': sm.plateau(recs, Om, 'TrX10sq_sym'),
        'error_vs_length': {k: sm.error_vs_length(recs, Om, k, est['_block']) for k in ('TrX3sq_sym', 'TrX10sq_sym', 'Trphi2_sym')},
        'basin_occupation': occ, 'basin_n_confs': n_occ,
        'cos_hist': {'bins': COS_BINS.tolist(), 'counts': hist.tolist()},
        'frac_cos_below_0': float(np.mean(cosv < 0)),
        'rel_err_TrX3sq': est['TrX3sq_sym']['error'] / abs(est['TrX3sq_sym']['value']),
        'rel_err_TrX10sq': est['TrX10sq_sym']['error'] / abs(est['TrX10sq_sym']['value']),
        'acceptance': [m.get('acc_per_rho') if m['sampler'].startswith('B') else m.get('therm_acc') for m in metas],
        'acc_rate_A': [float(np.mean(rec['acc'])) for rec in recs] if metas[0]['sampler'].startswith('A') else None,
        'dil_acc_B': [m['dil_acc'] for m in metas] if metas[0]['sampler'].startswith('B') else None,
    }


def validation_su2(man):
    tg = su2_targets()
    out = {'targets_Trphi2': tg, 'samplers': {}}
    for Om in (2.0, 4.2):
        for samp in ('A', 'B'):
            loaded = load_runs(man, role='validation_su2', sampler=samp, Omega=Om)
            recs = [x[2] for x in loaded]
            est = sm.estimate(recs, Om, names=['TrX3sq_sym', 'TrX10sq_sym', 'Trphi2_sym', 'W1_SB_plus_3Om2_128_Trphi2',
                                               'W2_virial_plus_tm'])
            ph = np.concatenate([rec['phase'] for rec in recs])
            v, e = est['Trphi2_sym']['value'], est['Trphi2_sym']['error']
            t = tg[f'{Om:g}']
            out['samplers'][f'{samp}_{Om:g}'] = {
                'Trphi2': v, 'error': e, 'target': t, 'z': (v - t) / e, 'within3': bool(abs(v - t) <= 3 * e),
                'TrX3sq': est['TrX3sq_sym']['value'], 'TrX3sq_err': est['TrX3sq_sym']['error'],
                'TrX10sq': est['TrX10sq_sym']['value'], 'TrX10sq_err': est['TrX10sq_sym']['error'],
                'W1': est['W1_SB_plus_3Om2_128_Trphi2']['value'], 'W1_err': est['W1_SB_plus_3Om2_128_Trphi2']['error'],
                # SU(2): 18 (N^2 - 1) = 54 = bosonic dimension 30 + Pfaffian degree 24
                'W1_exact': 54 / 4, 'W1_z': (est['W1_SB_plus_3Om2_128_Trphi2']['value'] - 13.5) / est['W1_SB_plus_3Om2_128_Trphi2']['error'],
                'W2': est['W2_virial_plus_tm']['value'], 'W2_err': est['W2_virial_plus_tm']['error'],
                'W2_exact': 54.0, 'W2_z': (est['W2_virial_plus_tm']['value'] - 54.0) / est['W2_virial_plus_tm']['error'],
                'max_abs_phase_imag': float(np.max(np.abs(ph.imag))), 'min_phase_real': float(np.min(ph.real)),
                'tau_max': est['_tau_max'], 'n_meas': est['_n_meas'],
                'cpu_s': float(sum(x[1]['cpu_s'] for x in loaded)),
            }
    return out


def sector_start(man):
    diag = []
    for r, meta, rec in load_runs(man, role='sector_start'):
        occ, labels = sectors.occupations(meta, rec)
        first3 = next((i for i, l in enumerate(labels) if l == '(3)'), None)
        stay = labels[first3:] if first3 is not None else []
        q = sm.series(rec, meta['Omega'])
        step = max(1, len(q['a3']) // 600)
        # post-hoc, exploratory (D33): basin-segmented estimates. Each measurement takes the label of the
        # most recent stored configuration; the first 10% of the chain is dropped; a basin needs >= 500
        # measurements. Compared with X17D's per-sector values in report.md, outside the gate.
        se = int(meta['save_every'])
        nm = len(rec['phase'])
        lab_meas = np.array([labels[min(i // se, len(labels) - 1)] for i in range(nm)])
        keep = np.arange(nm) >= nm // 10
        segs = {}
        for L in sorted(set(lab_meas[keep])):
            mask = keep & (lab_meas == L)
            if mask.sum() < 500:
                continue
            sub = {k: (v[mask] if (hasattr(v, 'shape') and v.shape[:1] == (nm,)) else v) for k, v in rec.items()}
            es = sm.estimate([sub], meta['Omega'], names=['TrX3sq_sym', 'TrX10sq_sym', 'Trphi2_sym'])
            segs[L] = {'n_meas': int(mask.sum()), 'tau_max': es['_tau_max'],
                       **{k: {'value': es[k]['value'], 'error': es[k]['error']} for k in ('TrX3sq_sym', 'TrX10sq_sym', 'Trphi2_sym')}}
        switches = [int(i * se) for i in range(1, len(labels)) if labels[i] != labels[i - 1]]
        diag.append({'file': r['file'], 'sampler': r['sampler'], 'Omega': r['Omega'], 'start': r['start'],
                     'ntherm': meta['ntherm'], 'save_every': meta['save_every'], 'n_meas': int(len(q['a3'])),
                     'first_conf_in_(3)': first3,
                     'first_measurement_in_(3)': None if first3 is None else first3 * meta['save_every'],
                     'frac_(3)_after_first': (sum(1 for l in stay if l == '(3)') / len(stay)) if stay else 0.0,
                     'occupation': {k: v for k, v in occ.items() if k != 'n'}, 'n_confs': occ['n'],
                     'labels': labels,
                     'series_index': list(range(0, len(q['a3']), step)),
                     'series_TrX3sq_sym': q['a3'][::step].tolist(), 'series_TrX10sq_sym': q['a10'][::step].tolist(),
                     'segment_estimates': segs, 'label_switch_measurements': switches[:200],
                     'n_label_switches': len(switches),
                     'cpu_s': meta['cpu_s']})
    return diag


def cpu_ledger(man):
    led = {'pilots': 0.0, 'validation_su2': 0.0, 'production': 0.0, 'sector_start': 0.0}
    for p in sorted(glob.glob(os.path.join(HERE, 'pilots', '*.npz'))):
        led['pilots'] += sm.load(p)[0]['cpu_s']
    for r in man['runs']:
        led[r['role']] += sm.load(os.path.join(HERE, r['file']))[0]['cpu_s']
    led['total'] = sum(led.values())
    led['total_core_h'] = led['total'] / 3600.0
    return led


def _json_default(o):
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


def main():
    with open(os.path.join(HERE, 'runs', 'manifest.json')) as fh:
        man = json.load(fh)
    with open(os.path.join(HERE, 'results', 'fig8_digitized.json')) as fh:
        fig8 = json.load(fh)
    loc = x17d_weights()
    res = {'manifest_passes': man['passes'], 'n_runs': len(man['runs']), 'omegas': {}}
    for Om in OMEGAS:
        key = f'{Om:g}'
        ent = {'target_Trphi2_x17d': sm.TARGET[Om], 'x17d_sector_weights': loc[Om]['weights'],
               'x17d_sector_trphi2': loc[Om]['sector_trphi2']}
        per = {samp: sampler_block(load_runs(man, role='production', N=3, sampler=samp, Omega=Om), Om) for samp in ('A', 'B')}
        comb = {k: sm.combine(per['A']['estimates'][k], per['B']['estimates'][k]) for k in REPORTED + ['cos_theta']}
        tgt = sm.TARGET[Om]
        g = comb['Trphi2_sym']
        gate = {'combined': g['value'], 'error': g['error'], 'target': tgt, 'z': (g['value'] - tgt) / g['error']}
        gate['verdict'] = 'PASS' if abs(gate['z']) <= 2.0 else 'FAIL'
        for samp in ('A', 'B'):
            e = per[samp]['estimates']['Trphi2_sym']
            gate[f'z_{samp}'] = (e['value'] - tgt) / e['error']
            gate[f'within3_{samp}'] = bool(abs(gate[f'z_{samp}']) <= 3.0)
            el = per[samp]['estimates']['Trphi2_lit']
            gate[f'z_lit_{samp}'] = (el['value'] - tgt) / el['error']
        ward = {}
        for k, exact in EXACT.items():
            ward[k] = {s: (per[s]['estimates'][k]['value'] - exact) / per[s]['estimates'][k]['error'] for s in ('A', 'B')}
            ward[k]['combined'] = (comb[k]['value'] - exact) / comb[k]['error']
        lit = {}
        if Om <= 6.0:
            for name, pts in fig8['points'].items():
                lit[name] = fig8_at(pts, Om)
            for name, mc in (('TrX3sq', 'TrX3sq_sym'), ('TrX10sq', 'TrX10sq_sym')):
                c = comb[mc]
                unc = lit[name]['value'] * lit[name]['rel_unc']
                lit[name]['z_vs_combined'] = (c['value'] - lit[name]['value']) / float(np.hypot(c['error'], unc))
        ent.update({'samplers': per, 'combined': comb, 'gate': gate, 'ward_z': ward, 'lit_2611': lit,
                    'agreement_flags_gt2': {k: v['z_AB'] for k, v in comb.items() if abs(v['z_AB']) > 2.0},
                    'agreement_disagreements_gt3': {k: v['z_AB'] for k, v in comb.items() if abs(v['z_AB']) > 3.0},
                    'max_abs_z_AB': max(abs(v['z_AB']) for v in comb.values())})
        res['omegas'][key] = ent
    res['validation_su2'] = validation_su2(man)
    res['sector_start_chains'] = sector_start(man)
    res['oneloop'] = {f'{Om:g}': oneloop.oneloop(3, Om) for Om in (8.0, 4.2)}
    res['oneloop_coefficients'] = {'TrX10sq_Omega2': 536 / 35, 'TrX3sq_tadpole_Omega2': 6032 / 945, 'TrX3sq_fluct_Omega2': 1688 / 189}
    grid = np.round(np.exp(np.linspace(np.log(0.7), np.log(10.0), 40)), 4)
    res['localization_curve'] = localization_curve(3, grid)
    res['localization_curve_su2'] = localization_curve(2, grid)
    res['fig8_2611_digitized'] = fig8
    res['cpu_ledger'] = cpu_ledger(man)
    with open(os.path.join(HERE, 'results', 'results.json'), 'w') as fh:
        json.dump(res, fh, indent=1, allow_nan=False, default=_json_default)
    for key, ent in res['omegas'].items():
        g = ent['gate']
        print(key, 'gate', g['verdict'], round(g['combined'], 4), '+-', round(g['error'], 4), 'z', round(g['z'], 2),
              '| max|zAB|', round(ent['max_abs_z_AB'], 2))


if __name__ == '__main__':
    main()
