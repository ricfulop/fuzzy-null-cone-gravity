"""wave24_handoff.json for Track 23H, recomputed from the stage files (not from results.json).

expected() rebuilds every field from results/stage1a.json, pilot.json, results/stage2.json (if Stage 2 ran),
results/kernel_checks.json, results/lean_checks.json, results/oneloop.json and runs/ledger.jsonl. Every grade is
recomputed from the stored metrics and every verdict from the grades by verdicts.py (erratum 51). validate()
compares a handoff leaf by leaf with expected() and returns the differing paths; the tests mutate every leaf and
check that its path is reported. test_track23h.py also re-derives the verdict logic, the z-scores and the CPU sums
independently of this file.
"""
from __future__ import annotations

import json
import math
import os
import sys

sys.dont_write_bytecode = True

import common as CM
import pt_analysis as PA
import verdicts

HERE = CM.HERE
OUT = os.path.join(HERE, 'wave24_handoff.json')
BRANCH = 'research/wave23-track23h-ikkt-su4-replica-exchange-2026-12-04'
BASE = '35f67a9beda43ede9f3e26620517ffbb4a975e1b'
REL_TOL = 1e-12


def jload(*p):
    with open(os.path.join(HERE, *p)) as f:
        return json.load(f)


def vz(e):
    return {'value': e['value'], 'error': e['error']}


def ledger_hours():
    tot = {}
    with open(os.path.join(CM.RUNS, 'ledger.jsonl')) as f:
        for line in f:
            if line.strip():
                d = json.loads(line)
                st = d['label'].split(':')[0]
                tot[st] = tot.get(st, 0.0) + float(d['cpu'])
    return {k: v / 3600.0 for k, v in sorted(tot.items())}


def mob_summary(m):
    return {k: m[k] for k in ('min_edge_acc', 'n_round_trips', 'walkers_with_round_trip', 'basin_walkers',
                              'basin_changes', 'arrivals', 'per_walker_round_trip_time', 'n_sweeps')}


def next_computation(pl):
    """N = 5 cost model from the measured SU(4) cost per effective draw (see report.md, Task 4):
    per-slot sweep cost x (384/240)^3 (dense Pfaffian and inverse), slots x sqrt(C5/C4) = sqrt(2) (Var g ~ C),
    round-trip time x 2 (diffusive in K), so cost per effective draw x 11.6; the CPU need is scaled from the
    pilot projection for 3.2% on the four traces."""
    proj = pl['projection']
    need4 = 2.0 * max(proj['per_ladder_cpu_seconds_needed'].values()) * (1.0 + proj['label_fraction']) / 3600.0
    f_pf = (16 * 24 / (16 * 15)) ** 3
    f_k = math.sqrt(30.0 / 15.0)
    f_rt = 2.0
    factor = f_pf * f_k * f_rt
    return {'name': 'SU(5) polarized IKKT replica exchange in Omega at 4.2 and 8 (same two-ladder design)',
            'factors': {'pfaffian_dimension': f_pf, 'slots': f_k, 'round_trip': f_rt, 'total': factor},
            'su4_projected_core_hours': need4, 'su5_projected_core_hours': need4 * factor}


WARD_KEYS = ('W1_residual', 'W1_error', 'W1_z', 'W2_residual', 'W2_error', 'W2_z', 'W1_target', 'W2_target')


def expected():
    d = CM.design()
    s1 = jload('results', 'stage1a.json')
    pl = jload('pilot.json')
    kc = jload('results', 'kernel_checks.json')
    lc = jload('results', 'lean_checks.json')
    ol = jload('results', 'oneloop.json')
    wp = jload('results', 'ward_pilot.json')
    s2 = jload('results', 'stage2.json') if os.path.exists(os.path.join(HERE, 'results', 'stage2.json')) else None
    g1a = verdicts.grade_1a(s1['metrics_1a'])
    v1a = verdicts.verdict_1a(g1a)
    gc = verdicts.grade_controls(s1['controls']['metrics'])
    vc = verdicts.verdict_controls(gc)
    gk = verdicts.grade_kernels(kc['max'])
    gp = verdicts.grade_pilot(gk, vc, {'A': pl['ladders']['P_A']['mobility'], 'C': pl['ladders']['P_C']['mobility']},
                              pl['projection'])
    vp = verdicts.verdict_pilot(gp)
    if s2 is not None:
        m2 = {'z_gate': s2['z_gate'], 'rel_err': s2['relative_errors'], 'z_ladders': list(s2['z_ladders'].values()),
              'z_starts': list(s2['z_start_classes'].values()),
              'mobility': {'A': s2['ladders']['P_A']['mobility'], 'C': s2['ladders']['P_C']['mobility']}}
        g2 = verdicts.grade_2(m2)
        v2 = verdicts.verdict_2(g2)
    else:
        g2, v2 = {}, 'NOT-RUN'
    rt = verdicts.route(v1a, g1a, vp, v2)
    e52 = d['targets']['erratum52']
    o8 = s1['omega8_outside_arrived']
    b = s1['omega42']
    hours = ledger_hours()
    if s2 is not None:
        su4 = {'source': 'stage2', 'combined': {n: {o: vz(s2['combined'][n][o]) for o in ('gate', 'X3', 'X10', 'cos')}
                                                for n in ('4.2', '8')},
               'z_gate': s2['z_gate'], 'relative_errors': s2['relative_errors']}
    else:
        comb = {n: {o: PA.combine([(pl['ladders'][l]['estimates'][n][o]['value'], pl['ladders'][l]['estimates'][n][o]['error'])
                                   for l in ('P_A', 'P_C')]) for o in ('gate', 'X3', 'X10', 'cos')} for n in ('4.2', '8')}
        tg = d['targets']['su4_gate']
        su4 = {'source': 'pilot (not production; not a Stage 2 result)',
               'combined': {n: {o: vz(comb[n][o]) for o in ('gate', 'X3', 'X10', 'cos')} for n in ('4.2', '8')},
               'z_gate': {n: (comb[n]['gate']['value'] - float(tg[n])) / comb[n]['gate']['error'] for n in ('4.2', '8')},
               'relative_errors': {f'{o}@{n}': comb[n][o]['error'] / abs(comb[n][o]['value'])
                                   for n in ('4.2', '8') for o in ('X3', 'X10')}}
    h = {
        'track': '23H', 'branch': BRANCH, 'base_commit': BASE,
        'scope': 'Polarized Euclidean IKKT (2411.18678 v2 Eq. 3.4), phase-quenched replica exchange in Omega with '
                 'phase reweighting; SU(3) and SU(4) at finite N. Not the unpolarized model, not dynamical (3+1)D '
                 'emergence, not evidence of gravitational consistency.',
        'core_link': 'Core Link 2 (IKKT emergence): non-perturbative finite-N data beyond localization',
        'verdicts': {'stage1a_M1_SU3': v1a, 'positive_control': vc['positive'], 'negative_control': vc['negative'],
                     'pilot': vp, 'stage2': v2, 'route_recommendation': rt},
        'grades': {'stage1a': g1a, 'controls': gc, 'pilot': gp, 'stage2': g2},
        'su3_omega8_outside_arrived': {'gate': vz(o8['gate']), 'X3': vz(o8['X3']), 'X10': vz(o8['X10']),
                                       'n_measurements': s1['omega8_outside_n'],
                                       'z_gate_vs_18': s1['metrics_1a']['z_gate'],
                                       'z_X3_vs_erratum52': s1['metrics_1a']['z_X3'],
                                       'z_X10_vs_erratum52': s1['metrics_1a']['z_X10']},
        'su3_omega8_all_walkers': {o: vz(s1['omega8_all'][o]) for o in ('gate', 'X3', 'X10', 'cos')},
        'su3_omega42_positive_control': {'gate': vz(b['gate']), 'X3': vz(b['X3']), 'X10': vz(b['X10']),
                                         'z': s1['controls']['positive_z']},
        'erratum52_reference': e52,
        'su4': su4,
        'mobility': {'S1a_A': mob_summary(s1['mobility']), 'P_A': mob_summary(pl['ladders']['P_A']['mobility']),
                     'P_C': mob_summary(pl['ladders']['P_C']['mobility'])},
        'ladders': {'S1a_A': s1['omegas'], 'P_A': pl['ladders']['P_A']['omegas'], 'P_C': pl['ladders']['P_C']['omegas']},
        'projection': {k: pl['projection'][k] for k in ('target_rel_err', 'required_core_hours', 'available_core_hours')},
        'ward_diagnostics': {
            'note': 'diagnostic only; no verdict depends on these. SU(4) Omega 4.2 errors use blocks shorter than three '
                    'round-trip times.',
            'su3': {'8': {k: s1['ward_top'][k] for k in WARD_KEYS}, '4.2': {k: s1['ward_bottom'][k] for k in WARD_KEYS}},
            'su4_pilot': {lad: {n: {k: wp['ladders'][lad][n][k] for k in WARD_KEYS} for n in ('4.2', '8')}
                          for lad in ('P_A', 'P_C')}},
        'oneloop_check': {'max_X10_rel_dev': ol['max_X10_rel_dev'], 'max_diff_rel_dev': ol['max_diff_rel_dev']},
        'kernel_checks_max': kc['max'],
        'lean': {k: lc[k] for k in ('theorems', 'errors', 'warnings', 'sorry', 'native_decide', 'axioms', 'mutations_live')},
        'budget': {'core_hours_by_stage': hours, 'total_core_hours': sum(hours.values()),
                   'cap_core_hours': d['budget']['total_cap_core_hours'], 'remote_dollars': 0},
        'next_computation': next_computation(pl),
        'gpu': {'spend_dollars': 0, 'recommendation': 'spec only (report.md, Task 4); no GPU job was launched'},
    }
    return CM.clean(h)


def leaves(x, path=()):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from leaves(v, path + (k,))
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from leaves(v, path + (i,))
    else:
        yield path, x


def get(x, path):
    for p in path:
        x = x[p]
    return x


def same(a, b):
    if isinstance(a, bool) or isinstance(b, bool):
        return a is b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if a == b:
            return True
        return abs(a - b) <= REL_TOL * max(abs(a), abs(b))
    return a == b


def validate(h, ref=None):
    """Paths whose value differs from the recomputation (missing or extra paths included)."""
    ref = expected() if ref is None else ref
    bad = []
    rl = dict(leaves(ref))
    hl = dict(leaves(h))
    for p, v in rl.items():
        if p not in hl or not same(hl[p], v):
            bad.append(p)
    for p in hl:
        if p not in rl:
            bad.append(p)
    return bad


def validate_file():
    with open(OUT) as f:
        return validate(json.load(f))


def main():
    h = expected()
    CM.write_json(OUT, h)
    print(json.dumps({'verdicts': h['verdicts'], 'fields': sum(1 for _ in leaves(h))}, indent=1))


if __name__ == '__main__':
    main()
