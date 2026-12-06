"""Audit verdicts and handoff computed from per-probe evidence."""
import csv
import json
import math

from recompute import HERE, TIP, FREEZE, DESIGN, dump, sha

BRANCH = 'research/wave24-audit-x23h-ikkt-su4-replica-exchange-2026-12-04'
BASE = '35f67a9beda43ede9f3e26620517ffbb4a975e1b'
SEVERITIES = ('CRITICAL', 'MAJOR', 'MINOR', 'VERIFIED_PASS', 'OPEN')
PILOT_ITEMS = ('kernels', 'positive_control', 'negative_control', 'mobility_A', 'mobility_C', 'p5')


def classify(g):
    if g['m1_archive'] != 'PASS' or g['m1_arrival_measurement'] == 'FAIL':
        m1 = 'NOT-RESOLVED'
    else:
        m1 = 'RESOLVED-CONFIRMED' if g['m1_arrival_measurement'] == 'PASS' else 'RESOLVED-WITH-SCOPE'
    mobility = all(g[k] == 'PASS' for k in PILOT_ITEMS[:-1])
    stop = g['p5'] == 'FAIL' and mobility and g['freeze'] == 'PASS'
    if g['x10_artifact'] == 'FAIL':
        deficit = 'ARTIFACT'
    else:
        deficit = 'EXPECTED' if g['x10_next_order'] == 'PASS' else 'UNEXPLAINED'
    if g['direct_pilot_priority'] == 'PASS':
        recommendation = 'OPTION C: SMALL-N UNPOLARIZED PHASE-OVERLAP PREFLIGHT'
    elif g['stage2_precision_cost'] == 'PASS' and mobility:
        recommendation = 'OPTION A: NEW CPU STAGE 2 FREEZE'
    else:
        recommendation = 'OPTION D: HOLD'
    return {'m1_su3': m1, 'su4_pilot': 'PILOT-STOP CONFIRMED' if stop else 'AMENDED',
            'x10_deficit': deficit, 'stage2': 'NOT RUN' if g['stage2_is_absent'] == 'PASS' else 'AMENDED',
            'polarized_route': 'HOLD' if g['stage2_is_absent'] == 'PASS' else 'REVIEW STAGE 2',
            'link2': 'PARTIAL' if m1 != 'NOT-RESOLVED' and mobility else 'OPEN',
            'recommendation': recommendation}


def z_scores(est, target):
    if not est or not est['gate']['error']:
        return None
    return {key: (est[key]['value']-value)/math.hypot(est[key]['error'], error)
            for key, (value, error) in {'gate': (target, 0), 'X3': (18.2139, .0289), 'X10': (.2361, .0017)}.items()}


def pair_z(first, second):
    return (first['value']-second['value']) / math.hypot(first['error'], second['error'])


def m1_grades(archived, independent, target):
    m = archived['mobility']
    e = archived['frozen_estimates']['8']
    z = z_scores(e, target)
    mz = [abs(z[key]) for key in ('X3', 'X10')]
    archival = (m['round_trips'] >= 4 and m['sector_trips'] >= 2 and m['sector_trip_walkers'] >= 2
                and m['outside_n'] >= 200 and e['gate']['error'] <= .15
                and abs(z['gate']) <= 2 and max(mz) <= 2.24)
    check = independent.get('strict_top')
    zi = z_scores(check, target)
    precision = (zi and independent['mobility']['round_trips'] >= 4
                 and len(independent['mobility']['observed_low_nonirrep_arrivals']) >= 2
                 and independent['strict_n'] >= 200 and check['blocks'] >= 3 and check['gate']['error'] <= .15)
    confirm = 'OPEN'
    if precision:
        confirm = 'PASS' if abs(zi['gate']) <= 2 and max(abs(zi['X3']), abs(zi['X10'])) <= 2.24 else 'FAIL'
    return 'PASS' if archival else 'FAIL', confirm, {'archive': z, 'independent': zi}


def reduced_est(est):
    return {k: est[k] for k in ('gate', 'X3', 'X10', 'cos')} if est else None


def expected():
    def read(name):
        return json.loads((HERE/name).read_text())

    a = read('archive_recomputed.json')
    i = read('independent_summary.json')
    p = read('producer_replay.json')
    t = read('two_loop.json')
    lean = read('lean_replay.json')
    findings = list(csv.DictReader((HERE/'findings.tsv').read_text().splitlines(), delimiter='\t'))
    g1, g2, zs = m1_grades(a['S1a_A'], i.get('su3', {}), a['targets']['3@8'])
    c = a['controls']
    raw = a['P_A'], a['P_C']

    def mobile(ladder):
        m = ladder['mobility']
        return (min(row['rb'] for row in ladder['edges']) > .15 and m['round_trips'] >= 4
                and len(m['arrivals']) >= 2 and m['changing_walkers'] >= 2 and m['changes'] >= 4)

    def ok(criterion):
        return 'PASS' if criterion else 'FAIL'

    archived_high = a['combined']['8']
    high = i.get('su4_high')
    independent_high = None if not high else {
        key: {'value': high['estimate'][key]['value'],
              'error': max(high['estimate'][key]['error'], high['block_200'][key]['error'])}
        for key in ('gate', 'X3', 'X10', 'cos')}
    c4 = t['4']['c2']/8**2
    c3 = t['3']['c2']/8**2
    ratio_pilot = {k: archived_high['X10'][k]/c4 for k in ('value', 'error')}
    ratio_ind = {k: independent_high['X10'][k]/c4 for k in ('value', 'error')} if independent_high else None
    ratio_su3 = {k: a['S1a_A']['frozen_estimates']['8']['X10'][k]/c3 for k in ('value', 'error')}
    comparison = {name: pair_z(independent_high[name], archived_high[name]) for name in ('gate','X10')} if independent_high else None
    z_pert = {'pilot': (ratio_pilot['value']-t['4']['ratio_at_8'])/ratio_pilot['error'],
              'independent': (ratio_ind['value']-t['4']['ratio_at_8'])/ratio_ind['error'] if ratio_ind else None,
              'su3_archive': (ratio_su3['value']-t['3']['ratio_at_8'])/ratio_su3['error']}
    checks = p['n4_max']
    cpu_by_stage = a['ledger']['by_stage_seconds']
    slow = a['measure_cpus']['P_C']
    slow_seconds_per_sweep = slow['total']/slow['intervals'][-1][1]
    checkpoint_floor = (2*30*a['P_C']['mobility']['mean_rate_trip_sweeps']
                        * slow_seconds_per_sweep*(1+a['p5']['label_fraction'])/3600)
    sensitivity = max(v['stage2_sqrt_cpu_sensitivity_h'] for k, v in a['delete_ladder_sensitivity']['4.2'].items()
                      if k in ('X3', 'X10'))
    planning_floor = max(sensitivity, checkpoint_floor)
    grades = {
        'm1_archive': g1, 'm1_arrival_measurement': g2,
        'positive_control': ok(max(map(abs, c['pc_z'].values())) <= 2),
        'negative_control': ok(c['nc1']['correct'] <= 1e-7 and c['nc1']['wrong'] >= 1e-3
                               and max(abs(x['z']) for x in a['S1a_A']['edges']) <= 4
                               and max(abs(x['z']) for x in c['nc2_wrong']) > 4),
        'kernels': ok(p['commands']['kernels']['exit'] == 0 and p['n4_cases'] == 4
                      and max(v for k, v in checks.items() if k.startswith('force')) <= 1e-6
                      and max(v for k, v in checks.items() if not k.startswith('force')) <= 1e-9),
        'mobility_A': ok(mobile(raw[0])), 'mobility_C': ok(mobile(raw[1])),
        'p5': ok(a['p5']['required_h'] <= a['p5']['available_h_at_decision']),
        'freeze': ok(all(a['provenance']['freeze_by_file'].values()) and not a['provenance']['stage2_authorized']),
        'stage2_is_absent': ok(not a['provenance']['stage2_present']),
        'stage2_precision_cost': ok(planning_floor <= 45),
        'su4_independent_high': ok(max(map(abs, comparison.values())) <= 2.5) if comparison else 'OPEN',
        'x10_next_order': ok(t['3']['c6'] < 0 and t['4']['c6'] < 0 and abs(z_pert['pilot']) <= 2.5),
        'x10_artifact': 'OPEN',  # no specific numerical failure has been identified
        'direct_pilot_priority': ok(planning_floor > 45 and a['provenance']['stage2_present'] is False),
    }
    verdicts = classify(grades)
    return {
        'audit': 'X23H', 'branch': BRANCH, 'base': BASE, 'track_tip': TIP, 'track_freeze': FREEZE,
        'brief_sha256': DESIGN['brief_sha256'], 'sampler_commit': DESIGN['sampler_commit'],
        'sampler_sha256': DESIGN['sampler_sha256'], 'grades': grades, 'verdicts': verdicts,
        'scope': 'Polarized Euclidean finite N. M1 tests transport and start independence at SU(3), Ω=8 at resolved precision.',
        'severity_tally': {s: sum(row['severity'] == s for row in findings) for s in SEVERITIES},
        'targets': a['targets'],
        'm1': {'archived': reduced_est(a['S1a_A']['frozen_estimates']['8']), 'z_vs_reference': zs,
               'verified_low_label_arrivals': len(i.get('su3', {}).get('mobility', {}).get('observed_low_nonirrep_arrivals', {})),
               'outside_seeds': i.get('su3', {}).get('mobility', {}).get('outside_seeds', 0),
               'independent_round_trips': i.get('su3', {}).get('mobility', {}).get('round_trips', 0),
               'strict_samples': i.get('su3', {}).get('strict_n', 0),
               'independent': reduced_est(i.get('su3', {}).get('strict_top'))},
        'mobility': {tag: {'edge_minimum': min(v['rb'] for v in a[tag]['edges']),
                           'round_trips': a[tag]['mobility']['round_trips'],
                           'outside_arrivals': len(a[tag]['mobility']['arrivals']),
                           'mobile_basin_changes': a[tag]['mobility']['changes']} for tag in ('S1a_A','P_A','P_C')},
        'controls': {'positive_z': c['pc_z'], 'balance': c['nc1'],
                     'correct_negative_edges': sum(x['T'] < 0 for x in a['S1a_A']['edges']),
                     'blocked_joint': c['joint_correct']},
        'pilot': {'combined_high': reduced_est(archived_high), 'independent_high': reduced_est(independent_high),
                  'comparison_z': comparison, 'x10_ratio': ratio_pilot,
                  'independent_x10_ratio': ratio_ind, 'p5': a['p5']},
        'saddle_expansion': {'su3': t['3'], 'su4': t['4'], 'z_vs_prediction': z_pert},
        'planning': {'delete_ladder_projection_h': sensitivity, 'equal_cpu_block_floor_h': checkpoint_floor,
                     'stage2_checkpoint_fraction': .40, 'kernel_c_cost_per_trip_multiple': a['retune_cost_ratio'],
                     'direct_preflight_hard_cap_h': 8, 'su5_requires_new_gate': True,
                     'stage2_authorized': a['provenance']['stage2_authorized'],
                     'spend_authorized_by_audit': False},
        'verification': {'chain_count': a['provenance']['chains'], 'producer_pytest': p['pytest'],
                         'producer_lean_theorems': p['lean']['theorems'], 'producer_lean_mutations': p['lean']['mutations_live'],
                         'lean_theorems': lean['theorems'], 'lean_mutations': len(lean['mutations'])},
        'budget': {'producer_total_core_h': sum(cpu_by_stage.values())/3600,
                   'independent_core_h': sum(r['cpu_seconds'] for r in i.values())/3600,
                   'remote_dollars': 0},
        'evidence_sha256': {name: sha((HERE/name).read_bytes()) for name in (
            'design.json', 'archive_recomputed.json', 'independent_summary.json', 'producer_replay.json',
            'two_loop.json', 'lean_replay.json', 'findings.tsv', 'decisions.tsv', 'literature.tsv')},
    }


def differences(actual, reference, path=()):
    if type(actual) is not type(reference):
        return [path]
    if isinstance(reference, dict):
        unmatched = [path+(k,) for k in actual.keys() ^ reference.keys()]
        return unmatched + [p for k in actual.keys() & reference.keys()
                            for p in differences(actual[k], reference[k], path+(k,))]
    if isinstance(reference, list):
        if len(actual) != len(reference):
            return [path]
        return [p for j, (a, b) in enumerate(zip(actual, reference)) for p in differences(a, b, path+(j,))]
    return [] if actual == reference else [path]


if __name__ == '__main__':
    dump('wave24_handoff.json', expected())
