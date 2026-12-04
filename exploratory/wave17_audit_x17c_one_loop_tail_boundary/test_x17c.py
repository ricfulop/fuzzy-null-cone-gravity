"""Audit evidence checks, complete handoff mutation coverage, and file hygiene."""
from copy import deepcopy
import csv
from fractions import Fraction
import json
from pathlib import Path

import pytest

from handoff_data import check, read

HERE=Path(__file__).resolve().parent


@pytest.fixture(scope='session',autouse=True)
def clean_bytecode():
    yield
    for p in HERE.rglob('*.pyc'):
        p.unlink()
    for directory in sorted(HERE.rglob('__pycache__'),reverse=True):
        directory.rmdir()


def strict(constant):
    raise ValueError(constant)


def test_hygiene():
    banned=bytes((111,114,120))
    for p in HERE.iterdir():
        if not p.is_file():
            continue
        raw=p.read_bytes()
        assert banned not in raw.lower(),p
        assert not any(c<32 and c not in (9,10) or c==127 for c in raw),p
        if p.suffix=='.json':
            json.loads(raw,parse_constant=strict)
    with (HERE/'decisions.tsv').open() as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    assert len({tuple(r.values()) for r in rows})==len(rows)==len({r['id'] for r in rows})
    assert (HERE/'report.md').read_text().count('## Honest Open Limits')==1


def test_tail_and_outside():
    n=read('numerics.json')
    assert n['manifests']=={'vendor16c':8,'vendor_x16c':4}
    norms=read('tail_audit.json')
    assert len(norms)==39 and len({r['x'] for r in norms})==13
    assert all(v['contains'] for v in norms)
    assert sum(r['archived_upper'] is True for r in norms)==30
    assert n['quadrature']['states']==216 and n['quadrature']['component_rows']==432
    assert n['quadrature']['worst'][0][0]>1e-7 and n['quadrature']['worst'][2][0]<1e-7
    assert all(r['entry_rel']<1e-7 for r in read('cancelled_rows.json'))
    assert len(n['outside'])==15 and all(all(r['original_grid']) for r in n['outside'].values())
    assert all(r['rebuilt_grid'][0] and r['robust_upper_delta']<0 for r in n['outside'].values())


def test_inside_and_reachability():
    n=read('numerics.json')
    assert len(n['witnesses'])==7 and all(v['exact'] for v in n['witnesses'].values())
    for v in n['t6_vertices'].values():
        assert len(v)==5 and all(r['exact'] for r in v)
    r=read('reach.json')['controls']
    bounds=read('exit_scale.json')
    for name in ('T6_p4','T6_p3'):
        assert all(r[name][k]['exact'] for k in (
            'origin','sign_flip','scale_10','scale_100','scale_1000','negative_tree_g0'))
        d=bounds[f'p{name[-1]}_dyadic']
        assert 1000<d['lower']<d['upper']<d['outside_scale']


def test_matching_mass_and_attack():
    g=read('modular.json')
    assert Fraction(g['A4'])==Fraction(4,14175)
    assert 1.00e-5<g['E20_delta']<1.01e-5
    assert g['known_extra_modes']['max_rel_known_omitted_graph_terms']>2e-5
    a=read('attack.json')
    assert a['support_exact']==list(range(57))
    assert 0<Fraction(a['uniform_bound_exact'])<Fraction(733,10**8)
    assert a['T_delta']!=0 and a['min_psd_det4']>0
    mass=read('large_x.json')['continuum_support_upper']
    assert len(mass)==4
    assert max(Fraction(v['p3']['rational']) for v in mass.values())<Fraction(117,100)
    assert max(Fraction(v['p4']['rational']) for v in mass.values())<Fraction(933,10**8)


def test_live_reproduction_status():
    a=read('archive.json')
    assert a['files']==259 and a['mirror_exit']==0 and not a['control_bytes']
    m=read('mutations.json')
    assert [m[k]['returncode'] for k in ('ray0_bracket','T6_verdict','model_cap_exponent',
                                         'certificate_cap_exponent')]==[0,0,0,1]
    lean=read('lean_mutations.json')
    assert len(lean)==6 and all(not m['control'] and m['status']==1 for m in lean.values())
    status=read('verification.json')
    assert status['recheck']=={'files':107,'ok':107}
    assert status['upstream_pytest']=={'passed':102,'failed':1,'skipped':0,'warnings':0}


def leaves(value, path=()):
    if isinstance(value,dict):
        for k,v in value.items():
            yield from leaves(v,(*path,k))
    elif isinstance(value,list):
        for k,v in enumerate(value):
            yield from leaves(v,(*path,k))
    else:
        yield path


def test_every_serialized_handoff_field_is_checked():
    doc=read('handoff.json')
    check(doc)
    for leaf in leaves(doc):
        mutated=deepcopy(doc)
        cursor=mutated
        for key in leaf[:-1]:
            cursor=cursor[key]
        assert cursor[leaf[-1]] is not None
        cursor[leaf[-1]]=None
        with pytest.raises(AssertionError):
            check(mutated)
