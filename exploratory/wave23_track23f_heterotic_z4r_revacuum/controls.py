"""Execute the pre-registered published and deletion controls."""
import json
from random import Random

import sympy as sy

from model import HERE, QEX, dot, invariant_certificate, load_model
from polynomial import controls_catalog, matcher, patch, rank_mod

HUP = [f'hb{i}' for i in range(1,7)]
HDOWN = [f'h{i}' for i in range(1,7)]
TRIP = [f'delta{i}' for i in range(1,4)]
ATRIP = [f'deltab{i}' for i in range(1,4)]


def dump(name, value):
    (HERE/name).write_text(json.dumps(value, indent=2, allow_nan=False, default=str)+'\n')


def controls(fields, trace, spec, gate):
    point = patch(spec)
    control_weights = [fields[n]['weights'][i-1] for n, indices in spec['vev_components'].items()
                       for i in indices]
    cartan_rank = sy.Matrix(control_weights).rank()
    rank = cartan_rank - 3
    assert all(dot(QEX,w) == 0 for w in control_weights)
    results = {}
    for block, rows, cols in [('higgs',HUP,HDOWN), ('triplets',ATRIP,TRIP)]:
        entries = controls_catalog(fields, point, rows, cols, 6)
        first = [[entries[a,b][0][0] if entries[a,b] else None for b in cols] for a in rows]
        all_degrees = {}
        rng = Random(gate['sample_seed'])
        for cut in (6,8):
            pattern = [[d is not None and d <= cut for d in row] for row in first]
            matching = matcher(pattern)
            matrix = [[rng.randint(1, 999999) if hit else 0 for hit in row] for row in pattern]
            block_rank = len(matching)
            samples = [rank_mod(matrix,p) for p in gate['primes']]
            assert samples == [block_rank]*2 and sy.Matrix(matrix).rank() == block_rank
            all_degrees[cut] = {'rank':block_rank, 'matching':matching, 'sample_matrix':matrix, 'prime_ranks':samples}
        results[block] = {
            'rows': rows, 'cols': cols, 'first_total_degrees': first,
            'total_degree_6_rank': all_degrees[6]['rank'],
            'legacy_dressing_6_rank': all_degrees[8]['rank'],
            'rank_certificates_by_total_degree': all_degrees,
        }
    baseline = next(w for w in gate['witnesses'] if w['id']=='z4r-8')
    assert dot(QEX, fields['n1']['weights'][0]) != 0
    cut = {**baseline,'support':[n for n in baseline['support'] if 'n1' not in n.split('*')]}
    deletion = invariant_certificate(cut,fields,trace)
    return {
        'positive': {'status': 'PASS' if (rank,results['higgs']['legacy_dressing_6_rank'],
                                         results['triplets']['legacy_dressing_6_rank']) == (7,5,3) else 'FAIL',
                     'abelian_rank': rank, 'cartan_rank': cartan_rank, **results},
        'negative': {'prescribed_deletion': deletion['verdict'],
                     'prescribed_deletion_abelian_rank': deletion['abelian_rank'],
                     'published_patch_plus_n1_rank': sy.Matrix([*control_weights,fields['n1']['mean']]).rank() - 3,
                     'published_patch_after_deleting_n1_rank':rank,
                     'D1': 'FAIL' if rank == 7 else 'OPEN'},
    }


if __name__ == '__main__':
    g = json.loads((HERE/'design_gate.json').read_text())
    f, _, t, s = load_model()
    result = controls(f,t,s,g)
    dump('controls.json',result)
    print(json.dumps(result))
