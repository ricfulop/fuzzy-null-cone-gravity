import json
import re
import subprocess
from pathlib import Path

import pytest
from sympy import Matrix, Rational

from reproduce import BASE_COMMIT, HERE, SOURCE


@pytest.fixture(scope='session',autouse=True)
def clean_bytecode():
    yield
    for p in HERE.rglob('*.pyc'):
        p.unlink()
    for p in sorted(HERE.rglob('__pycache__'),reverse=True):
        p.rmdir()


def invalid_constant(token):
    raise ValueError(token)


def strict_load(path):
    return json.loads(path.read_text(),parse_constant=invalid_constant)


def area_identity(d):
    row = Matrix([[Rational(x) for x in d['resolved_phase_area_certificate']]])
    gram = Matrix([[Rational(x) for x in r] for r in d['resolved_phase_flux_bilinear']])
    assert row*gram == Matrix([d['resolved_phase_generic_fibre_degrees']])


def test_full_flux():
    d = strict_load(HERE/'flux_result.json')
    assert d['track_commit']==SOURCE
    assert (d['Kbar_cubed'],d['base_c1_c2'],d['ample_point_cube']) == (18,24,319086)
    assert (d['chi_fourfold'],d['hodge']) == (558,[13,4,76,392])
    assert {k for k,v in d['vertical_divisors'].items() if v['h0q']==[1,0,0,0]}=={'D2','D6','D11'}
    assert (d['rank'],d['discriminant'],d['shifted_order'],d['unshifted_order']) == (33,46656000,3,6)
    assert d['dual_pairings'] and d['toric_wu'] and d['enlarged_wu']
    assert d['physical_pairings_vanish'] and d['allowed_vertical_dimension']==1
    assert d['D3']=={'1':'22','3':'12'} and set(d['chi_matter'].values())=={3}
    assert d['shifted_square']=='148' and d['shifted_c2']=='312'
    assert len(d['non_toric_pairings'])==6 and set(d['non_toric_pairings'].values())=={'0'}
    assert d['accepted_n_mod_18_for_lambda_n_over_3']==[9]
    assert d['B7_equals_18G'] and d['B6_printed_max_abs_transversality']=='20'
    assert d['resolved_phase_generic_fibre_area_on_kernel']==['0','0']
    area_identity(d)


def test_area_certificate_mutation():
    d = strict_load(HERE/'flux_result.json')
    d['resolved_phase_flux_bilinear'][1][1]='4'
    with pytest.raises(AssertionError):
        area_identity(d)


def test_geometry_and_cohomology():
    d = strict_load(HERE/'geometry_result.json')
    assert d['source']==SOURCE
    assert d['cox']['h0_h1']=={'0':[6,3],'1':[4,1],'2':[4,1]}
    assert d['normalization_maps']=={
        'H':[['w'],['u','e2','e3','e4']], 'd':[['v','e3'],['u','e1','e4','e4']]
    }
    for prime in ('32003','1000003'):
        a = d[prime]
        assert a['base_charts']==18
        assert all(a[k]==0 for k in ('stack_bad_charts','genus10_bad_charts','genus10_meets_excluded',
                                    'node_on_boundary_charts','bad_discriminant_charts',
                                    'yukawa_nontransverse_charts','yukawa_boundary_charts',
                                    'all_coefficient_zero_charts'))
        assert list(a['yukawa_lengths'].values())==[18,36,18,18,18,18]
        assert a['singular_lengths']=={'H':18,'d':18}
        assert a['fourfold']=={'checked':126,'singular_charts':[]}
        assert all(v==0 for v in a['product_elliptic_bad_charts'].values())
        assert len(a['split_fibres'])==4 and set(a['split_fibres'].values())=={6}


def test_track_replay():
    d = strict_load(HERE/'hygiene_result.json')
    assert d['track_first_parent_chain'][0]==SOURCE and d['track_first_parent_chain'][-1]==BASE_COMMIT
    assert d['quarantine_ancestor'] is False
    assert d['pytest']['passed']==20
    assert all(d['pytest'][k]==0 for k in ('failed','skipped','warnings','returncode'))
    assert [m['caught'] for m in d['json_mutations']]==[True,True,True,False,False]
    lean = d['lean']
    assert lean['n_theorems']==28 and lean['exit_code']==0
    assert '4.36.0' in lean['version'] and not lean['warnings'] and not lean['errors']
    assert not lean['sorry_in_source'] and not lean['native_decide_in_source']
    assert lean['axioms_ok'] and set(lean['axioms'])<= {'propext','Classical.choice','Quot.sound'}
    assert lean['live_mutations']==7 and len(lean['mutations'])==7
    all_theorems = lean['audit_all_axioms']
    assert all_theorems['theorems_checked']==28 and all_theorems['imports']==['Init (implicit)']
    assert set(all_theorems['axioms'])<= {'propext','Classical.choice','Quot.sound'}


def test_decisions_and_format():
    banned = chr(111)+chr(114)+chr(120)
    for p in HERE.rglob('*'):
        if p.is_file() and '__pycache__' not in p.parts:
            assert banned not in p.name.lower()
            assert banned.encode() not in p.read_bytes().lower(),p
            if p.suffix=='.json':
                strict_load(p)
    rows = [line.split('\t') for line in (HERE/'decisions.tsv').read_text().splitlines()]
    assert all(len(row)==4 for row in rows)
    assert len({r[0] for r in rows})==len(rows)
    assert len({tuple(r[1:]) for r in rows})==len(rows)
    report = (HERE/'report.md').read_text()
    assert re.findall(r'^## (.+)$',report,re.M)[-1]=='Honest Open Limits'
    assert all(lab in report for lab in ('CRITICAL','MAJOR','MINOR','VERIFIED_PASS','OPEN'))
    assert not (HERE/'figures').exists()  # This audit emits no figures.


def test_quarantine_ancestry():
    for rev in ('HEAD',SOURCE,BASE_COMMIT,'8b739c2','dd4807d'):
        p = subprocess.run(['git','merge-base','--is-ancestor','c3c4dca',rev],cwd=Path(HERE),check=False)
        assert p.returncode==1
