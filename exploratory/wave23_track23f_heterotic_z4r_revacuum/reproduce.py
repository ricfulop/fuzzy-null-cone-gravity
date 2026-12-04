"""Reproduce the exact screen and conditional outputs from the pinned inputs."""
import hashlib
import json
import subprocess

from controls import controls, dump
from model import HERE, SOURCE_REPO, charge_lattice, invariant_certificate, load_model, remnant


def classify(rows):
    gates = ('D1','S1','F1','M1','M2')
    if any(all(row[key] == 'PASS' for key in gates) for row in rows):
        return 'GO-WITNESS'
    if any(row['F1'] == 'OPEN' and all(row[key] == 'PASS' for key in ('D1','S1','M1','M2'))
           for row in rows):
        return 'HOLD'
    if rows and all(any(row[key] == 'FAIL' for key in gates) for row in rows):
        return 'KILL'
    return 'UNRESOLVED'


def verify_frozen_class(gate):
    sources = {}
    for w in gate['witnesses']:
        path = w['source_path']
        if path not in sources:
            raw = subprocess.check_output(['git','show',gate['audit_data_commit']+':'+path], cwd=SOURCE_REPO)
            sources[path] = hashlib.sha256(raw).hexdigest(), {
                row['run']:row for row in json.loads(raw)['runs'] if row['full_breaking_dflat']
            }
        sha, rows = sources[path]
        assert sha == w['source_sha256']
        captured = rows.pop(w['run_index'])
        assert (captured['support'],captured['example_element']) == (w['support'],w['element'])
    assert all(not rows for _,rows in sources.values())


def handoff(gate, table, controls):
    return {
        'track': '23F',
        'model': 'arXiv:1012.4574v1',
        'core_link': 3,
        'degree_cut': gate['degree'],
        'recommendation': classify(table),
        'scope': '15 frozen X23D active-invariant strata with their recorded discrete parts and prescribed MSSM charges',
        'controls': {'positive':controls['positive']['status'],'negative_D1':controls['negative']['D1'],
                     'published_rank_abelian':controls['positive']['abelian_rank'],
                     'published_ranks_total_degree_6':[controls['positive'][q]['total_degree_6_rank']
                                                       for q in ('higgs','triplets')],
                     'published_ranks_historical':[controls['positive'][q]['legacy_dressing_6_rank']
                                                  for q in ('higgs','triplets')]},
        'counts': {'frozen':len(table), 'D1_pass':sum(row['D1'] == 'PASS' for row in table),
                   'S1_fail':sum(row['S1'] == 'FAIL' for row in table),
                   'task_2_eligible':sum((row['D1'],row['S1']) == ('PASS','PASS') for row in table)},
        'witnesses': {row['id']:[row[k] for k in ('D1','S1','F1','M1','M2')] for row in table},
        'verdict_order': ['D1','S1','F1','M1','M2'],
        'obstruction': 'Different forced SU(3)_h eigenphase multisets for x1*x4*x5 and x1*x2*x3',
        'gates': {'C1':'OPEN','C2':'NO_WITNESS_IN_SCOPE','C3':'NOT_REACHED',
                  'C4_tier_A':'NO_WITNESS_IN_SCOPE','C4_tier_B':'OPEN','C5':'OPEN'},
        'next': {'action':'If the orchestrator adopts the scoped stop, replay the 1102.3595 vacuum of 0911.4905.',
                 'estimated_local_core_hours':2,'handicap':'Published rank-two lepton and down Yukawas, to be verified.'},
        'remote_spend_USD': 0,
        'publication': {'push':False,'pull_request':False},
    }


def main():
    gate = json.loads((HERE/'design_gate.json').read_text())
    verify_frozen_class(gate)
    fields, roots, trace, spec = load_model()
    basis = charge_lattice(fields,roots)
    c = controls(fields,trace,spec,gate)
    assert (c['positive']['status'], c['negative']['D1']) == ('PASS','FAIL')
    dump('controls.json',c)
    records = {}
    table = []
    for w in gate['witnesses']:
        d = invariant_certificate(w,fields,trace)
        s = remnant(w,fields,roots,trace,basis)
        if d['verdict'] == s['verdict'] == 'PASS':
            raise ValueError("A survivor requires Tasks 2 and 3 before a verdict can be emitted")
        verdicts = dict(D1=d['verdict'],S1=s['verdict'],F1='NOT_REACHED',M1='NOT_REACHED',M2='NOT_REACHED')
        records[w['id']] = {'D1_certificate':d,'S1_certificate':s,'verdicts':verdicts}
        table.append(dict(id=w['id'],**verdicts))
    dump('witnesses.json',records)
    dump('superpotential.json',{'total_degree_cut':gate['degree'], 'eligible':[], 'evaluations':{},
                                'status':'NOT_REACHED', 'reason':'No witness passes D1 and S1.'})
    dump('mass_matrices.json',{'total_degree_cut':gate['degree'], 'eligible':[], 'matrices':{},
                               'status':'NOT_REACHED', 'published_control':c['positive'],
                               'reason':'No witness passes D1 and S1.'})
    dump('wave24_handoff.json',handoff(gate,table,c))


if __name__ == '__main__':
    main()
