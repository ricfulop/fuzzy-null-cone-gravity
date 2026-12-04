"""Generate the machine-readable 21G/18C handoff from audited evidence."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import csv
import json
import sys

HERE=Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/name).read_text())


def payload():
    n=read('numerics.json')
    norms=read('tail_audit.json')
    c=read('cancelled_rows.json')
    m=read('modular.json')
    r=read('reach.json')['controls']
    exit_controls=read('exit_scale.json')
    evidence=('archive.json','attack.json','cancelled_rows.json','exit_scale.json','large_x.json','lean_mutations.json',
              'linkage.json','modular.json','mutations.json','numerics.json','reach.json','tail_audit.json',
              'verification.json','findings.tsv')
    with (HERE/'findings.tsv').open() as f:
        counts=Counter(r['severity'] for r in csv.DictReader(f,delimiter='\t'))
    t6={}
    for name, checks in r.items():
        direction=checks.get('direction')
        t6[name]=dict(exact_controls={k:v.get('exact',False) for k,v in checks.items() if k!='direction'})
        if direction:
            exact_lower=[int(k) for k,v in direction['lower_checks'].items() if v.get('exact')]
            t6[name].update(exit_scale_lower=max([1000,*exact_lower]),exit_scale_upper=exit_controls[f'p{name[-1]}_dyadic']['upper'],
                            synthetic_outside=exit_controls[f'p{name[-1]}_dyadic']['outside_scale'])
    return dict(
        target='3b8bac93a5666a33164644b461675fd84a2941f1',
        base='35f67a9beda43ede9f3e26620517ffbb4a975e1b',
        recommendation='HOLD',
        gates=dict(gate3='PARTIAL_METHOD_ONLY',c5='NO_CREDIT_NON_DISCRIMINATING'),
        model=dict(cap_power=3,legacy_cap_power=4,complete_spins=True,continuum_mass_exclusions=False,
                   coordinates=['g0','g2','g3','g4'],gap_powers=[6,10,12,14]),
        tail=dict(status='CONFIRMED',norm_values=len(norms),contained=sum(v['contains'] for v in norms)),
        certificate_counts=dict(outside=len(n['outside']),inside=sum(v['exact'] for v in n['witnesses'].values()),
                                t6_vertices=sum(v['exact'] for vv in n['t6_vertices'].values() for v in vv)),
        row_sample=dict(states=n['quadrature']['states'],component_rows=n['quadrature']['component_rows'],
                        raw_max_relative=n['quadrature']['worst'][0][0],
                        adjudicated_max_relative=max(n['quadrature']['worst'][2][0],*(v['entry_rel'] for v in c))),
        ray0=dict(shallow_inside='10527/32',deep_inside='12331/32',deep_outside='62023297/131072'),
        genus_one=dict(first_mode=m['first_mode']['values'],known_correction=m['E20_delta'],
                       log_coefficients=m['log_coeff_at_gap'],rho_bound_validated=False),
        t6=t6,attack1=dict(margin_upper=read('attack.json')['uniform_bound'],exact_support_count=57),
        severity={k:counts[k] for k in ('CRITICAL','MAJOR','MINOR','VERIFIED_PASS','OPEN')},
        evidence_sha256={name:sha256((HERE/name).read_bytes()).hexdigest() for name in evidence},
    )


def serialized(value):
    return json.dumps(value,allow_nan=False,indent=2)+'\n'


def check(candidate):
    assert serialized(candidate)==serialized(payload())


if __name__=='__main__':
    data=serialized(payload())
    if len(sys.argv)>1:
        Path(sys.argv[1]).write_text(data)
    else:
        print(data,end='')
