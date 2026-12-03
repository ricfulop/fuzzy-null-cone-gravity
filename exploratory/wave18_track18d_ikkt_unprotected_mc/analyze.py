"""Build results/results.json from the production runs listed in runs/manifest.json.

Every quoted Monte Carlo number in report.md and the handoff comes from this file.
"""
from __future__ import annotations

import os

for _k, _v in (('OMP_NUM_THREADS', '2'), ('OPENBLAS_NUM_THREADS', '2'), ('MKL_NUM_THREADS', '2'),
               ('PYTHONDONTWRITEBYTECODE', '1')):
    os.environ.setdefault(_k, _v)

import json
import math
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


def localization_curve(omegas):
    sys.path.insert(0, os.path.join(HERE, 'inputs'))
    import x17d_ikkt_core as K
    return [{'Omega': float(o), 'Trphi2': float(K.totals(K.sector_table(3, float(o)))[1])} for o in omegas]


def main(max_confs=300):
    with open(os.path.join(HERE, 'runs', 'manifest.json')) as fh:
        man = json.load(fh)
    loc = x17d_weights()
    res = {'omegas': {}, 'manifest': man}
    cpu_total = 0.0
    for Om in OMEGAS:
        key = f'{Om:g}'
        ent = {'target_Trphi2_x17d': sm.TARGET[Om], 'x17d_sector_weights': loc[Om]['weights'],
               'x17d_sector_trphi2': loc[Om]['sector_trphi2']}
        per = {}
        for samp in ('A', 'B'):
            runs = [r for r in man['runs'] if r['sampler'] == samp and abs(r['Omega'] - Om) < 1e-9 and r['role'] == 'production']
            loaded = [sm.load(os.path.join(HERE, r['file'])) for r in runs]
            recs = [x[1] for x in loaded]
            metas = [x[0] for x in loaded]
            cpu_total += sum(m['cpu_s'] for m in metas)
            est = sm.estimate(recs, Om)
            chains = []
            for r, rec, meta in zip(runs, recs, metas):
                e1 = sm.estimate([rec], Om, block=est['_block'], names=['TrX3sq_sym', 'TrX10sq_sym', 'Trphi2_sym'])
                chains.append({'file': r['file'], 'start': r['start'], 'n_meas': int(len(rec['c']) if 'c' in rec else len(rec['phase'])),
                               'cpu_s': meta['cpu_s'],
                               **{k: {'value': e1[k]['value'], 'error': e1[k]['error']} for k in ('TrX3sq_sym', 'TrX10sq_sym', 'Trphi2_sym')}})
            occ_tot = {}
            for rec, meta in zip(recs, metas):
                occ, _ = sectors.occupations(meta, rec, max_confs=max_confs)
                for k, v in occ.items():
                    if k == 'n':
                        occ_tot['n'] = occ_tot.get('n', 0) + v
                        continue
                    d = occ_tot.setdefault(k, {'count': 0, 'w': 0.0})
                    d['count'] += v['count']
            n_occ = occ_tot.pop('n')
            occ_frac = {k: v['count'] / n_occ for k, v in occ_tot.items()}
            per[samp] = {
                'estimates': {k: est[k] for k in REPORTED + ['cos_theta', 'sin_theta', 'Trphi2_sin_over_cos']},
                'block': est['_block'], 'block_capped': est['_block_capped'], 'n_meas': est['_n_meas'], 'tau_max': est['_tau_max'],
                'chains': chains,
                'cpu_s': float(sum(m['cpu_s'] for m in metas)),
                'plateau_Trphi2': sm.plateau(recs, Om, 'Trphi2_sym'),
                'plateau_TrX10sq': sm.plateau(recs, Om, 'TrX10sq_sym'),
                'error_vs_length': {k: sm.error_vs_length(recs, Om, k, est['_block']) for k in ('TrX3sq_sym', 'TrX10sq_sym', 'Trphi2_sym')},
                'basin_occupation_pq': occ_frac, 'basin_n_confs': n_occ,
                'rel_err_TrX3sq': est['TrX3sq_sym']['error'] / abs(est['TrX3sq_sym']['value']),
                'rel_err_TrX10sq': est['TrX10sq_sym']['error'] / abs(est['TrX10sq_sym']['value']),
            }
        comb = {}
        for k in REPORTED + ['cos_theta']:
            comb[k] = sm.combine(per['A']['estimates'][k], per['B']['estimates'][k])
        tgt = sm.TARGET[Om]
        g = comb['Trphi2_sym']
        gate = {'combined': g['value'], 'error': g['error'], 'target': tgt, 'z': (g['value'] - tgt) / g['error']}
        gate['verdict'] = 'PASS' if abs(gate['z']) <= 2.0 else 'FAIL'
        for samp in ('A', 'B'):
            e = per[samp]['estimates']['Trphi2_sym']
            gate[f'z_{samp}'] = (e['value'] - tgt) / e['error']
            gate[f'within3_{samp}'] = abs(gate[f'z_{samp}']) <= 3.0
            el = per[samp]['estimates']['Trphi2_lit']
            gate[f'z_lit_{samp}'] = (el['value'] - tgt) / el['error']
        ward = {}
        for k, exact in EXACT.items():
            ward[k] = {s: (per[s]['estimates'][k]['value'] - exact) / per[s]['estimates'][k]['error'] for s in ('A', 'B')}
            ward[k]['combined'] = (comb[k]['value'] - exact) / comb[k]['error']
        flags = {k: v['z_AB'] for k, v in comb.items() if abs(v['z_AB']) > 2.0}
        ent.update({'samplers': per, 'combined': comb, 'gate': gate, 'ward_z': ward, 'agreement_flags_gt2': flags,
                    'max_abs_z_AB': max(abs(v['z_AB']) for v in comb.values())})
        res['omegas'][key] = ent
    # sector-resolved diagnostic chains (Omega = 8)
    diag = []
    for r in man['runs']:
        if r['role'] != 'sector_start':
            continue
        meta, rec = sm.load(os.path.join(HERE, r['file']))
        cpu_total += meta['cpu_s']
        occ, labels = sectors.occupations(meta, rec, max_confs=None)
        first3 = next((i for i, l in enumerate(labels) if l == '(3)'), None)
        stay = labels[first3:] if first3 is not None else []
        diag.append({'file': r['file'], 'sampler': r['sampler'], 'Omega': r['Omega'], 'start': r['start'],
                     'ntherm': meta['ntherm'], 'save_every': meta['save_every'],
                     'first_conf_in_(3)': first3,
                     'first_measurement_in_(3)': None if first3 is None else first3 * meta['save_every'],
                     'frac_(3)_after_first': (sum(1 for l in stay if l == '(3)') / len(stay)) if stay else 0.0,
                     'occupation': occ})
    res['sector_start_chains'] = diag
    res['oneloop'] = {f'{Om:g}': oneloop.oneloop(3, Om) for Om in (8.0, 4.2)}
    res['oneloop_coefficients'] = {'TrX10sq_Omega2': 536 / 35, 'TrX3sq_tadpole_Omega2': 6032 / 945, 'TrX3sq_fluct_Omega2': 1688 / 189}
    res['localization_curve'] = localization_curve(np.round(np.exp(np.linspace(np.log(0.7), np.log(10.0), 40)), 4))
    with open(os.path.join(HERE, 'results', 'fig8_digitized.json')) as fh:
        res['fig8_2611_digitized'] = json.load(fh)
    res['cpu_core_s_production'] = cpu_total
    with open(os.path.join(HERE, 'results', 'results.json'), 'w') as fh:
        json.dump(res, fh, indent=1, allow_nan=False, default=float)
    for key, ent in res['omegas'].items():
        g = ent['gate']
        print(key, 'gate', g['verdict'], round(g['combined'], 4), '+-', round(g['error'], 4), 'z', round(g['z'], 2),
              '| max|zAB|', round(ent['max_abs_z_AB'], 2))


if __name__ == '__main__':
    main()
