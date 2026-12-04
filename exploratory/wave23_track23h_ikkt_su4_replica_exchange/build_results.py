"""Assemble results.json from the stage outputs (results/stage1a.json, pilot.json, results/stage2.json if Stage 2
ran), the kernel and Lean checks, the CPU ledger and the chains (walker traces only).

Every verdict is recomputed here from the stored per-item grades by verdicts.py, and every grade is recomputed
from the stored metrics; a mismatch with the stage file raises. Task 4 compares the per-matrix traces with the
classical fuzzy sphere (3 Omega/8)^2 N (N^2 - 1)/12 (Track23H.lean) and the one-loop irreducible-sector values
X10 = c_N/Omega^2, X3 = classical + c_N/Omega^2 (c_3 = 536/35, c_4 = 7464/385; the per-sector gate X3 - X10 is
the classical value), with ratio errors propagated from the measured errors only.
"""
from __future__ import annotations

import glob
import hashlib
import json
import os
import sys
from fractions import Fraction

sys.dont_write_bytecode = True

import numpy as np

import common as CM
import pt_analysis as PA
import verdicts

HERE = CM.HERE
C_N = {3: Fraction(536, 35), 4: Fraction(7464, 385)}
TRACE_STRIDE = 10


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for blk in iter(lambda: f.read(1 << 20), b''):
            h.update(blk)
    return h.hexdigest()


def jload(*p):
    with open(os.path.join(HERE, *p)) as f:
        return json.load(f)


def classical(N, Om):
    return (3.0 * Om / 8.0) ** 2 * N * (N * N - 1) / 12.0


def oneloop(N, Om):
    x10 = float(C_N[N]) / Om ** 2
    return {'X10': x10, 'X3': classical(N, Om) + x10}


def ledger_by_stage():
    out = {}
    with open(os.path.join(CM.RUNS, 'ledger.jsonl')) as f:
        for line in f:
            if line.strip():
                d = json.loads(line)
                st = d['label'].split(':')[0]
                out[st] = out.get(st, 0.0) + float(d['cpu'])
    return {k: v / 3600.0 for k, v in sorted(out.items())}


def walker_trace(lad, phases):
    rdir = os.path.join(CM.RUNS, lad)
    parts = []
    for ph in phases:
        if glob.glob(os.path.join(rdir, f'{ph}_c*.npz')):
            parts.append(PA.load_phase(rdir, ph))
    wa = np.concatenate([p['walker_at'] for p in parts], axis=0)
    sw = np.concatenate([p['sweeps'] for p in parts], axis=0)
    rt = PA.round_trips(wa, sw)
    so = PA.walker_slots(wa)[::TRACE_STRIDE]
    return {'phases': list(phases), 'stride': TRACE_STRIDE, 'sweeps': [int(s) for s in sw[::TRACE_STRIDE]],
            'slot_of_walker': so.astype(int).tolist(), 'n_round_trips': rt['n_round_trips']}


def write_walkers(phases_by_ladder):
    """results/walkers.npz: full walker_at (int16) and sweeps per ladder and phase, for independent round-trip
    counts in the tests (written with npzclean.encode: deterministic and free of the banned token)."""
    import npzclean
    arrays = {}
    for lad, phases in phases_by_ladder.items():
        rdir = os.path.join(CM.RUNS, lad)
        for ph in phases:
            if glob.glob(os.path.join(rdir, f'{ph}_c*.npz')):
                dd = PA.load_phase(rdir, ph)
                arrays[f'{lad}__{ph}__walker_at'] = dd['walker_at'].astype(np.int16)
                arrays[f'{lad}__{ph}__sweeps'] = dd['sweeps'].astype(np.int64)
    data = npzclean.encode(arrays)
    with open(os.path.join(HERE, 'results', 'walkers.npz'), 'wb') as f:
        f.write(data)
    return sha256(os.path.join(HERE, 'results', 'walkers.npz'))


def chain_hashes():
    out = {}
    for lad in sorted(os.listdir(CM.RUNS)):
        d = os.path.join(CM.RUNS, lad)
        if not os.path.isdir(d):
            continue
        for fn in sorted(os.listdir(d)):
            if fn.endswith('.npz'):
                p = os.path.join(d, fn)
                out[f'runs/{lad}/{fn}'] = {'sha256': sha256(p), 'bytes': os.path.getsize(p)}
    return out


def check_equal(a, b, what):
    if a != b:
        raise RuntimeError(f'{what}: recomputed {a!r} != stored {b!r}')


def ratio(v, e, ref):
    return {'value': v / ref, 'error': e / abs(ref)}


def strip_mob(m):
    return {k: v for k, v in m.items() if k not in ('basin_change_examples',)}


def run():
    d = CM.design()
    s1 = jload('results', 'stage1a.json')
    pl = jload('pilot.json')
    kc = jload('results', 'kernel_checks.json')
    lc = jload('results', 'lean_checks.json')
    wp = jload('results', 'ward_pilot.json')
    s2p = os.path.join(HERE, 'results', 'stage2.json')
    s2 = jload('results', 'stage2.json') if os.path.exists(s2p) else None
    # ---- recompute grades and verdicts (erratum 51)
    g1a = verdicts.grade_1a(s1['metrics_1a'])
    check_equal(g1a, s1['grades_1a'], 'grades_1a')
    v1a = verdicts.verdict_1a(g1a)
    check_equal(v1a, s1['verdict_1a'], 'verdict_1a')
    gc = verdicts.grade_controls(s1['controls']['metrics'])
    check_equal(gc, s1['controls']['grades'], 'control grades')
    vc = verdicts.verdict_controls(gc)
    check_equal(vc, s1['controls']['verdicts'], 'control verdicts')
    gk = verdicts.grade_kernels(kc['max'])
    gp = verdicts.grade_pilot(gk, vc, {'A': pl['ladders']['P_A']['mobility'], 'C': pl['ladders']['P_C']['mobility']},
                              pl['projection'])
    check_equal(gp, pl['grades'], 'pilot grades')
    vp = verdicts.verdict_pilot(gp)
    check_equal(vp, pl['verdict'], 'pilot verdict')
    if s2 is not None:
        m2 = {'z_gate': s2['z_gate'], 'rel_err': s2['relative_errors'], 'z_ladders': list(s2['z_ladders'].values()),
              'z_starts': list(s2['z_start_classes'].values()),
              'mobility': {'A': s2['ladders']['P_A']['mobility'], 'C': s2['ladders']['P_C']['mobility']}}
        g2 = verdicts.grade_2(m2)
        check_equal(g2, s2['grades'], 'stage 2 grades')
        v2 = verdicts.verdict_2(g2)
        check_equal(v2, s2['verdict'], 'stage 2 verdict')
    else:
        g2, v2 = None, 'NOT-RUN'
    rt = verdicts.route(v1a, g1a, vp, v2)
    # ---- Task 4
    e52 = d['targets']['erratum52']
    t4 = {'classical': {}, 'oneloop': {}, 'su3': {}, 'su4': {}, 'ratios': {'3': {}, '4': {}}}
    for N in (3, 4):
        for name, Om in (('4.2', 4.2), ('8', 8.0)):
            t4['classical'][f'{N}@{name}'] = classical(N, Om)
            t4['oneloop'][f'{N}@{name}'] = oneloop(N, Om)
    su3 = {'4.2': {'erratum52': {o: {'value': e52['4.2'][o][0], 'error': e52['4.2'][o][1]} for o in ('X3', 'X10')},
                   'stage1a': {o: s1['omega42'][o] for o in ('X3', 'X10')}},
           '8': {'erratum52': {o: {'value': e52['8'][o][0], 'error': e52['8'][o][1]} for o in ('X3', 'X10')},
                 'stage1a_outside_arrived': {o: s1['omega8_outside_arrived'][o] for o in ('X3', 'X10')}}}
    t4['su3'] = su3
    if s2 is not None:
        src = 'Stage 2 production'
        per = {name: {lad: s2['ladders'][lad]['estimates'][name] for lad in ('P_A', 'P_C')} for name in ('4.2', '8')}
        comb = {name: s2['combined'][name] for name in ('4.2', '8')}
    else:
        src = 'Stage 1b pilot (not production)'
        per = {name: {lad: pl['ladders'][lad]['estimates'][name] for lad in ('P_A', 'P_C')} for name in ('4.2', '8')}
        comb = {name: {o: PA.combine([(per[name][lad][o]['value'], per[name][lad][o]['error']) for lad in ('P_A', 'P_C')])
                       for o in ('gate', 'X3', 'X10', 'cos')} for name in ('4.2', '8')}
    t4['su4_source'] = src
    for name, Om in (('4.2', 4.2), ('8', 8.0)):
        ol = oneloop(4, Om)
        t4['su4'][name] = {'per_ladder': {lad: {o: {'value': per[name][lad][o]['value'], 'error': per[name][lad][o]['error']}
                                                for o in ('gate', 'X3', 'X10', 'cos')} for lad in ('P_A', 'P_C')},
                           'combined': {o: {'value': comb[name][o]['value'], 'error': comb[name][o]['error']}
                                        for o in ('gate', 'X3', 'X10', 'cos')},
                           'classical_X3': classical(4, Om), 'oneloop_X3': ol['X3'], 'oneloop_X10': ol['X10']}
        c = t4['su4'][name]['combined']
        t4['ratios']['4'][name] = {'ratio_X3_classical': ratio(c['X3']['value'], c['X3']['error'], classical(4, Om)),
                                   'ratio_X10_oneloop': ratio(c['X10']['value'], c['X10']['error'], ol['X10']),
                                   'ratio_X3_oneloop': ratio(c['X3']['value'], c['X3']['error'], ol['X3'])}
        e = su3[name]['erratum52']
        ol3 = oneloop(3, Om)
        t4['ratios']['3'][name] = {'ratio_X3_classical': ratio(e['X3']['value'], e['X3']['error'], classical(3, Om)),
                                   'ratio_X10_oneloop': ratio(e['X10']['value'], e['X10']['error'], ol3['X10']),
                                   'ratio_X3_oneloop': ratio(e['X3']['value'], e['X3']['error'], ol3['X3'])}
    # ---- traces
    traces = {'S1a_A': walker_trace('S1a_A', ('measure',))}
    for lad in ('P_A', 'P_C'):
        traces[lad] = walker_trace(lad, ('measure', 'prod') if s2 is not None else ('measure',))
    walkers_sha = write_walkers({'S1a_A': ('measure',), 'P_A': ('measure', 'prod'), 'P_C': ('measure', 'prod')})
    ladder_sha = sha256(os.path.join(HERE, 'ladder.json')) if os.path.exists(os.path.join(HERE, 'ladder.json')) else None
    hashes = chain_hashes()
    res = {
        'track': '23H', 'design_gate_sha256': sha256(os.path.join(HERE, 'design_gate.json')), 'ladder_sha256': ladder_sha,
        'inputs': {'erratum52': e52, 'su3_gate': d['targets']['su3_gate'], 'su4_gate': d['targets']['su4_gate'],
                   'x17d_su4_sector_weights': {k: d['targets']['x17d'][f'SU(4) Omega={k}']['sector_weights'] for k in ('4.2', '8.0')}},
        'stage1a': {
            'omegas': s1['omegas'], 'K': s1['K'], 'n_sweeps': s1['n_sweeps'], 'mc_cpu_seconds': s1['mc_cpu_seconds'],
            'mobility': strip_mob(s1['mobility']), 'outside_arrival_sweep': s1['outside_arrival_sweep'],
            'sector_round_trips': s1['sector_round_trips'],
            'omega8_outside_arrived': s1['omega8_outside_arrived'], 'omega8_outside_n': s1['omega8_outside_n'],
            'omega8_all': s1['omega8_all'], 'omega42': s1['omega42'],
            'occupation_top': s1['occupation_top'], 'occupation_bottom': s1['occupation_bottom'],
            'ward_top': s1['ward_top'], 'ward_bottom': s1['ward_bottom'],
            'metrics_1a': s1['metrics_1a'], 'grades_1a': g1a, 'verdict_1a': v1a,
            'controls': {'positive_z': s1['controls']['positive_z'], 'nc1': s1['controls']['nc1'],
                         'nc2': s1['controls']['nc2'], 'metrics': s1['controls']['metrics'], 'grades': gc, 'verdicts': vc},
        },
        'pilot': {
            'ladders': {lad: {k: (strip_mob(v) if k == 'mobility' else v) for k, v in pl['ladders'][lad].items()}
                        for lad in ('P_A', 'P_C')},
            'projection': pl['projection'], 'kernel_checks_max': kc['max'], 'grades': gp, 'verdict': vp,
            'ward_diagnostic': wp['ladders'],
        },
        'stage2': ({k: v for k, v in s2.items() if k != 'ladders'} | {'ladders': {
            lad: {k: (strip_mob(v) if k == 'mobility' else v) for k, v in s2['ladders'][lad].items()}
            for lad in ('P_A', 'P_C')}}) if s2 is not None else {'ran': False, 'verdict': v2,
                                                                  'reason': f'pilot verdict {vp}'},
        'route_recommendation': rt,
        'task4': t4,
        'lean': {k: lc[k] for k in ('exit_code', 'errors', 'warnings', 'theorems', 'sorry', 'native_decide', 'axioms',
                                     'axioms_ok', 'mutations_live')},
        'budget': {'core_hours_by_stage': ledger_by_stage(), 'total_core_hours': sum(ledger_by_stage().values()),
                   'cap_core_hours': d['budget']['total_cap_core_hours'],
                   'stage_caps_core_hours': d['budget']['stage_cap_core_hours'], 'remote_dollars': 0},
        'chains': {'files': hashes, 'total_bytes': int(sum(v['bytes'] for v in hashes.values()))},
        'walkers_npz_sha256': walkers_sha,
        'walker_traces': traces,
    }
    CM.write_json(os.path.join(HERE, 'results.json'), res)
    print(json.dumps({'verdict_1a': v1a, 'controls': vc, 'pilot': vp, 'stage2': v2, 'route': rt,
                      'chain_MB': res['chains']['total_bytes'] / 1e6, 'core_hours': res['budget']['total_core_hours']}, indent=1))


if __name__ == '__main__':
    run()
