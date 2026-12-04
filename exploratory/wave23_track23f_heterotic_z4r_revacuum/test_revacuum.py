from copy import deepcopy
import csv
from fractions import Fraction as Q
import json
from math import prod
import shutil

import pytest

from controls import HUP, HDOWN, ATRIP, TRIP
from model import HERE, QEX, Y, dot, load_model
from reproduce import classify, verify_frozen_class


def read(name):
    def reject(value):
        raise ValueError(value)
    return json.loads((HERE/name).read_text(), parse_constant=reject)


@pytest.fixture(scope='session', autouse=True)
def remove_bytecode():
    yield
    for path in HERE.rglob('*.pyc'):
        path.unlink()
    for path in sorted(HERE.rglob('__pycache__'), key=lambda p:len(p.parts), reverse=True):
        shutil.rmtree(path)


def test_hygiene():
    banned = bytes([111, 114, 120])
    for file in HERE.iterdir():
        if not file.is_file():
            continue
        assert file.suffix in {'.py','.md','.lean','.tsv','.json'}, file
        source = file.read_bytes()
        assert banned not in source.lower(), file
        assert not any(x<32 and x not in (9,10) or x==127 for x in source), file
        if file.suffix == '.json':
            read(file.name)
    rows = list(csv.reader((HERE/'decisions.tsv').read_text().splitlines(), delimiter='\t'))[1:]
    assert len(rows) == len(set(map(tuple,rows))) == len({row[0] for row in rows})
    report = (HERE/'report.md').read_text()
    assert '\n## Honest Open Limits\n' in report
    assert all(f'**{severity}' in report for severity in ('CRITICAL','MAJOR','MINOR','VERIFIED_PASS','OPEN'))


def test_inputs_and_controls():
    gate = read('design_gate.json')
    verify_frozen_class(gate)
    assert gate['extension'] is None and gate['degree'] == 6
    controls = read('controls.json')
    p = controls['positive']
    assert p['status'] == 'PASS' and (p['cartan_rank'],p['abelian_rank']) == (10,7)
    assert (p['higgs']['rows'],p['higgs']['cols']) == (HUP,HDOWN)
    assert (p['triplets']['rows'],p['triplets']['cols']) == (ATRIP,TRIP)
    assert p['triplets']['first_total_degrees'][0][0] == 7
    for name,ranks in [('higgs',(5,5)),('triplets',(2,3))]:
        assert tuple(p[name][k] for k in ('total_degree_6_rank','legacy_dressing_6_rank')) == ranks
        assert [d['prime_ranks'] for d in p[name]['rank_certificates_by_total_degree'].values()] == [
            [rank,rank] for rank in ranks]
    assert controls['negative'] == {'prescribed_deletion':'PASS','prescribed_deletion_abelian_rank':8,
        'published_patch_plus_n1_rank':8,'published_patch_after_deleting_n1_rank':7,'D1':'FAIL'}


def test_exact_certificates_and_independent_phase_contrast():
    fields, roots, trace, _ = load_model()
    assert len(fields) == 92 and len(roots) == 18
    assert 2*dot(Y,Y) == Q(5,3) and dot(Y,trace) == 0
    assert fields['n1']['y'] == 0 and dot(QEX,fields['n1']['mean']) != 0
    witnesses = read('witnesses.json')
    for name, rec in witnesses.items():
        d,s = (rec[k] for k in ('D1_certificate','S1_certificate'))
        assert d['abelian_rank'] == 8
        assert tuple(Q(x) for x in d['FI_target']) == tuple(-x for x in trace)
        coefficients = [Q(x) for x in d['rational_exponents']]
        recomputed = [tuple(sum(fields[n]['mean'][i] for n in inv) for i in range(16))
                      for inv in d['invariants']]
        assert [tuple(map(Q,row)) for row in d['invariant_weights']] == recomputed
        assert all(e > 0 for e in coefficients)
        assert [dot(coefficients,c) for c in zip(*recomputed)] == [-x for x in trace]
        x = [Q(v) for v in s['example_lift_turns_per_4p']]
        for _,row,b in s['constraint_rows']:
            assert (dot(row,x)-Q(b)) % 1 == 0
        for n, proof in s['contrasts'].items():
            w0, wn = fields['x1']['weights'], fields[n]['weights']
            assert all([4*(b-a) for a,b in zip(u,v)] == proof['contrast_4p'] for u,v in zip(w0,wn))
            assert (dot(proof['contrast_4p'],x)+Q(proof['geometric_difference'])) % 1 == Q(proof['phase_turns_mod_1'])
            terms = proof['combination']
            rows = s['constraint_rows']
            assert [sum(k*rows[i][1][j] for i,k in terms) for j in range(16)] == proof['contrast_4p']
            phase = (Q(proof['geometric_difference'])+sum(k*Q(rows[i][2]) for i,k in terms))%1
            assert phase == Q(proof['phase_turns_mod_1'])
        phases = [tuple(map(Q,entry)) for entry in s['relative_baryon_phase_multisets']]
        if name.startswith('parity'):
            assert phases == [(0,0,0),(0,Q(1,2),Q(1,2))]
        elif name == 'z4r-10':
            assert phases == [(0,Q(1,2),Q(1,2)),(0,Q(1,4),Q(3,4))]
        else:
            assert phases == [(0,0,0),(0,Q(1,4),Q(3,4))]
        assert all(Q(v) == 0 for v in s['exact_subgroup_mixed_anomaly'].values())
        assert Q(s['exact_subgroup_gravity_phase']) == 0
        gauge_turns = [4*z for z in x]
        for j, turns in enumerate(s['raw_geometric_mixed_turns'].values()):
            weighted_trace = sum((prod(f['dims']) // f['dims'][j]) * dot(f['mean'],gauge_turns)
                                 for f in fields.values() if f['dims'][j] > 1)
            assert weighted_trace == Q(s['raw_gauge_mixed_turns'])
            assert (Q(turns) + weighted_trace) % 1 == 0


@pytest.mark.parametrize(('changed','verdict'),[(None,'GO-WITNESS'),('F1','HOLD'),('S1','KILL')])
def test_synthetic_reachability(changed,verdict):
    # Integer examples of the gate outcomes. The physical positive control is separate.
    import sympy as sy
    d = sy.eye(8)
    h = sy.Matrix([[1,0],[0,0]])
    e = sy.Matrix([[1]])
    row = dict(D1='PASS' if d.rank()==8 and d*sy.ones(8,1)==sy.ones(8,1) else 'FAIL',
               S1='PASS' if all(x % 2 == 0 for x in (0,2,0,0,2)) else 'FAIL',
               F1='PASS' if sy.diff(sy.Integer(0),sy.Symbol('s'))==0 else 'FAIL',
               M1='PASS' if h.cols-h.rank()==1 else 'FAIL',
               M2='PASS' if e.rank()==e.cols else 'FAIL')
    if changed:
        row[changed] = 'OPEN' if changed == 'F1' else 'FAIL'
    assert classify([row]) == verdict


def test_conditional_deliverables():
    for name in ('mass_matrices.json','superpotential.json'):
        data = read(name)
        assert data['total_degree_cut'] == 6
        assert data['status'] == 'NOT_REACHED' and data['eligible'] == []
    status = read('lean_status.json')
    assert len(status['theorems']) == 4 and len(status['mutations']) >= 3
    assert all(value['rejected'] for value in status['mutations'].values())
    assert status['warnings'] == status['sorry'] == 0
    assert set(status['axioms']) <= {'propext','Classical.choice','Quot.sound'}


EXPECTED = {
    'track':'23F', 'model':'arXiv:1012.4574v1', 'core_link':3, 'degree_cut':6,
    'recommendation':'KILL',
    'scope':'15 frozen X23D active-invariant strata with their recorded discrete parts and prescribed MSSM charges',
    'controls':{'positive':'PASS','negative_D1':'FAIL','published_rank_abelian':7,
                'published_ranks_total_degree_6':[5,2],'published_ranks_historical':[5,3]},
    'counts':{'frozen':15,'D1_pass':15,'S1_fail':15,'task_2_eligible':0},
    'witnesses':{
        **{f'z4r-{i}':['PASS','FAIL','NOT_REACHED','NOT_REACHED','NOT_REACHED'] for i in (8,10,15,19)},
        **{f'parity-{i}':['PASS','FAIL','NOT_REACHED','NOT_REACHED','NOT_REACHED']
           for i in (0,1,2,4,6,7,8,10,12,13,14)}},
    'verdict_order':['D1','S1','F1','M1','M2'],
    'obstruction':'Different forced SU(3)_h eigenphase multisets for x1*x4*x5 and x1*x2*x3',
    'gates':{'C1':'OPEN','C2':'NO_WITNESS_IN_SCOPE','C3':'NOT_REACHED','C4_tier_A':'NO_WITNESS_IN_SCOPE',
             'C4_tier_B':'OPEN','C5':'OPEN'},
    'next':{'action':'If the orchestrator adopts the scoped stop, replay the 1102.3595 vacuum of 0911.4905.',
            'estimated_local_core_hours':2,'handicap':'Published rank-two lepton and down Yukawas, to be verified.'},
    'remote_spend_USD':0,
    'publication':{'push':False,'pull_request':False},
}


def validate_handoff(value):
    # Compare against independent case expectations, with exact JSON types.
    assert json.dumps(value,sort_keys=True) == json.dumps(EXPECTED,sort_keys=True)


def paths(value,path=()):
    if isinstance(value,dict):
        for k,v in value.items():
            yield (*path,k)
            yield from paths(v,(*path,k))
    if isinstance(value,list):
        for i,v in enumerate(value):
            yield (*path,i)
            yield from paths(v,(*path,i))


def test_handoff():
    validate_handoff(read('wave24_handoff.json'))


@pytest.mark.parametrize('path',list(paths(EXPECTED)),ids=lambda path:'.'.join(map(str,path)))
def test_handoff_mutation(path):
    changed = deepcopy(read('wave24_handoff.json'))
    cursor = changed
    for key in path[:-1]:
        cursor = cursor[key]
    cursor[path[-1]] = None
    with pytest.raises(AssertionError):
        validate_handoff(changed)
