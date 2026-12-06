import copy
import csv
import json
import math
import subprocess

import pytest

from recompute import HERE, DESIGN, git, independent_numbers, sha
from verdict import BASE, classify, differences, expected


@pytest.fixture(scope='session', autouse=True)
def remove_bytecode():
    yield
    for f in HERE.rglob('*.pyc'):
        f.unlink()
    for d in sorted(HERE.rglob('__pycache__'), reverse=True):
        d.rmdir()


@pytest.fixture(scope='module')
def evidence():
    return {name: json.loads((HERE/(name+'.json')).read_text()) for name in (
        'archive_recomputed', 'independent_summary', 'producer_replay', 'two_loop',
        'lean_replay', 'wave24_handoff')}


def leaves(value, route=()):
    if isinstance(value, dict) and value:
        for k, v in value.items():
            yield from leaves(v, route+(k,))
    elif isinstance(value, list) and value:
        for j, v in enumerate(value):
            yield from leaves(v, route+(j,))
    else:
        yield route, value


def test_handoff_matches_independent_evidence(evidence):
    assert differences(evidence['wave24_handoff'], expected()) == []


def test_every_handoff_field_mutation(evidence):
    actual = evidence['wave24_handoff']
    reference = expected()
    paths = list(leaves(actual))
    assert len(paths) >= 100
    for route, value in paths:
        mutated = copy.deepcopy(actual)
        parent = mutated
        for k in route[:-1]:
            parent = parent[k]
        parent[route[-1]] = not value if isinstance(value, bool) else '__wrong_value__'
        assert route in differences(mutated, reference), route
    for key in actual:
        assert (key,) in differences({k: v for k, v in actual.items() if k != key}, reference)
    assert ('extra',) in differences(dict(actual, extra='unexpected'), reference)


def test_grade_flips_change_verdict(evidence):
    g = evidence['wave24_handoff']['grades']
    observed = classify(g)
    assert observed['su4_pilot'] == 'PILOT-STOP CONFIRMED'
    assert classify(dict(g, p5='PASS'))['su4_pilot'] == 'AMENDED'
    assert classify(dict(g, mobility_A='FAIL'))['su4_pilot'] == 'AMENDED'
    assert classify(dict(g, m1_archive='FAIL'))['m1_su3'] == 'NOT-RESOLVED'
    assert classify(dict(g, direct_pilot_priority='FAIL'))['recommendation'] != observed['recommendation']
    assert classify(dict(g, x10_artifact='FAIL'))['x10_deficit'] != observed['x10_deficit']


def test_verdict_classes_reachable(evidence):
    g = evidence['wave24_handoff']['grades']
    for item, grade, note in [('m1_arrival_measurement', 'PASS', 'RESOLVED-CONFIRMED'),
                              ('m1_arrival_measurement', 'OPEN', 'RESOLVED-WITH-SCOPE'),
                              ('m1_arrival_measurement', 'FAIL', 'NOT-RESOLVED')]:
        assert classify(dict(g, **{item: grade}))['m1_su3'] == note
    assert classify(dict(g, x10_next_order='PASS', x10_artifact='OPEN'))['x10_deficit'] == 'EXPECTED'
    assert classify(dict(g, x10_next_order='FAIL', x10_artifact='OPEN'))['x10_deficit'] == 'UNEXPLAINED'
    assert classify(dict(g, direct_pilot_priority='FAIL', stage2_precision_cost='PASS'))['recommendation'].startswith('OPTION A')


def test_archive_mobility_and_controls(evidence):
    a = evidence['archive_recomputed']
    assert [a[k]['mobility']['round_trips'] for k in ('S1a_A', 'P_A', 'P_C')] == [670, 88, 15]
    assert [a[k]['mobility']['changes'] for k in ('S1a_A', 'P_A', 'P_C')] == [624, 63, 59]
    assert [len(a[k]['mobility']['arrivals']) for k in ('S1a_A', 'P_A', 'P_C')] == [7, 11, 10]
    assert a['S1a_A']['mobility']['outside_n'] == 10985
    assert a['S1a_A']['mobility']['sector_trips'] == 180
    assert min(x['rb'] for x in a['P_A']['edges']) == pytest.approx(.371, abs=.00051)
    assert min(x['rb'] for x in a['P_C']['edges']) == pytest.approx(.339, abs=.00051)
    for name in ('P_A', 'P_C'):
        assert len(a[name]['label_reflow']['cases']) >= 10
        assert all(r['independent'] == '(4)' for r in a[name]['label_reflow']['cases'] if r['slot'] == 13)
    assert a['controls']['pc_z']['gate'] == pytest.approx(.27273, abs=.00001)
    assert a['controls']['nc1']['n'] == 108
    assert a['controls']['nc1']['correct'] < 1e-12
    assert a['controls']['nc1']['wrong'] == pytest.approx(1.7289077591, abs=1e-9)
    assert sum(row['T'] < 0 for row in a['S1a_A']['edges']) == 7
    assert all(abs(row['z']) > 4 for row in a['controls']['nc2_wrong'])


def test_p5_ledger_and_no_stage2(evidence):
    a = evidence['archive_recomputed']
    assert a['p5']['required_h'] == pytest.approx(32.84813688274)
    assert a['p5']['available_h_at_decision'] == pytest.approx(24.36447524)
    assert max(a['p5']['per_ladder_seconds'], key=a['p5']['per_ladder_seconds'].get) == 'X10@4.2'
    assert sum(a['ledger']['by_stage_seconds'].values()) == pytest.approx(16688.0)
    assert a['retune_cost_ratio'] == pytest.approx(5.87, abs=.02)
    assert all(a['provenance']['freeze_by_file'].values())
    assert not a['provenance']['stage2_authorized'] and not a['provenance']['stage2_present']


def test_pinned_ancestry():
    assert git('show', '-s', '--format=%P', 'c36c968').decode().strip() == BASE
    for ref in ('HEAD', 'c36c968', 'eaab119', DESIGN['sampler_commit']):
        for excluded in ('c3c4dca', 'a0a5f68', '417c8be'):
            assert subprocess.run(['git', 'merge-base', '--is-ancestor', excluded, ref],
                                  cwd=HERE, capture_output=True).returncode == 1


def test_independent_chains_and_cpu(evidence):
    i = evidence['independent_summary']
    assert i == json.loads(json.dumps(independent_numbers(), allow_nan=False))
    assert i['su3']['cpu_seconds'] <= 5400
    assert i['su4_high']['cpu_seconds'] + i['su4_low']['cpu_seconds'] <= 7200
    assert sum(r['cpu_seconds'] for r in i.values()) < 5*3600
    assert i['su4_high']['hmc_acceptance'][0] > .4
    assert abs(i['su4_high']['block_200']['gate']['value'] - 45) < .4
    assert sha((HERE/'sampler.py').read_bytes()) == DESIGN['sampler_sha256']


def test_loop_baselines_and_projection_math(evidence):
    t = evidence['two_loop']
    assert t['3']['c2'] == pytest.approx(536/35, rel=1e-12)
    assert t['4']['c2'] == pytest.approx(7464/385, rel=1e-12)
    for key in ('3', '4'):
        assert t[key]['c6'] == pytest.approx(sum(t[key]['terms'].values()), rel=1e-12)
        assert t[key]['c6'] == pytest.approx(t[key]['source_derivative_c6'], rel=1e-6)
        assert t[key]['ratio_at_8'] == pytest.approx(1+t[key]['c6']/(8**4*t[key]['c2']))
    p = evidence['archive_recomputed']['p5']
    assert p['required_h'] == pytest.approx(2*max(p['per_ladder_seconds'].values())*(1+p['label_fraction'])/3600)


def test_producer_replay_and_font_hygiene(evidence):
    p = evidence['producer_replay']
    assert p['pytest'] == {'passed': 35, 'failed': 0, 'skipped': 0, 'warnings': 0}
    assert all(r['exit'] == 0 for r in p['commands'].values())
    assert p['n4_cases'] == 4
    assert len(p['fonts']) == len(p['png_dpi']) == 5
    assert all(set(n) <= {'ArialMT', 'Arial-BoldMT'} for n in p['fonts'].values())
    assert set(p['png_dpi'].values()) == {300}
    assert p['lean']['theorems'] == 18 and p['lean']['mutations_live'] == 5
    assert len(evidence['lean_replay']['mutations']) >= 3
    assert evidence['lean_replay']['theorems'] == 9


def test_deliverable_hygiene(evidence):
    token = bytes((111, 114, 120))
    assert not evidence['archive_recomputed']['provenance']['banned_files']
    assert evidence['archive_recomputed']['provenance']['chains'] == 15
    if (HERE.parent.parent/'.git').exists():
        for ref in ('HEAD', 'c36c968'):
            assert token not in git('show', '-s', '--format=%B', ref).lower()
    for path in sorted(HERE.rglob('*')):
        if not path.is_file() or path.suffix == '.pyc':
            continue
        data = path.read_bytes()
        assert token not in data.lower() and token not in str(path.relative_to(HERE)).encode().lower(), path
        if path.suffix == '.json':
            def invalid(raw):
                raise ValueError(raw)
            json.loads(data, parse_constant=invalid)
        if path.suffix in {'.md', '.tsv'}:
            assert not any(b in data for b in [*range(0, 9), 11, 12, *range(13, 32), 127]), path
    for name in ('findings', 'decisions', 'literature'):
        rows = list(csv.reader((HERE/(name+'.tsv')).read_text().splitlines(), delimiter='\t'))
        assert len({row[0] for row in rows}) == len(rows)
        assert all(len(row) == len(rows[0]) for row in rows)
    report = (HERE/'report.md').read_text()
    assert report.rsplit('\n## ', 1)[-1].startswith('Honest Open Limits\n')
    assert all(v in report for key, v in evidence['wave24_handoff']['verdicts'].items()
               if key in {'m1_su3', 'su4_pilot', 'x10_deficit'})
    assert all(math.isfinite(v) and v >= 0 for v in evidence['wave24_handoff']['budget'].values())
