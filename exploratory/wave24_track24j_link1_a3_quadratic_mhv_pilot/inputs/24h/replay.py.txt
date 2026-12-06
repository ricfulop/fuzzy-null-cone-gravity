"""Verbatim replay, followed by explicit benchmark attestations."""

from copy import deepcopy

from c5_interface_v2 import Interface, provenance
from exact import load


CRITICAL = {'two_cutoffs_disagree': 'INVALID', 'below_frozen_but_W2_safe': 'INVALID',
            'keyhole_zero_unsubstantiated': 'UNDECIDED'}


def replay():
    interface = Interface()
    previous = load('inputs/24e/c5_runs.json')['runs']
    audit = load('inputs/x24e/adversarial_records.json')
    comparison = load('inputs/x24e/adversarial_comparison.json')

    def evaluate(source, name, raw, v1):
        reviewed = dict(raw, matching_provenance=provenance(source, name))
        expected = v1 if source == '24E' else CRITICAL.get(name, v1)
        if source == 'X24E' and name == 'unknown_scheme':
            expected = 'UNDECIDED'
        return {'v1': v1, 'raw': interface.classify(raw)['class'], 'expected_v2': expected,
                'reviewed_record': reviewed, 'result': interface.classify(reviewed)}

    groups = {'24E': {n: evaluate('24E', n, d['record'], d['got']) for n, d in previous.items()},
              'X24E': {n: evaluate('X24E', n, record, comparison[n]['archived_class'])
                        for n, record in audit.items()}}
    base = groups['24E']['PC4_origin']['reviewed_record']
    adversaries = []

    def add(name, expected, mutation):
        record = deepcopy(base)
        mutation(record)
        adversaries.append({'name': name, 'record': record, 'expected': expected,
                            'result': interface.classify(record)})

    add('digest_forgery', 'UNDECIDED', lambda r: r['matching_provenance'].update(sha256='0'*64))
    add('commit_forgery', 'UNDECIDED', lambda r: r['matching_provenance'].update(commit='0'*40))
    add('path_forgery', 'UNDECIDED', lambda r: r['matching_provenance'].update(path='../evidence'))
    add('source_swap', 'UNDECIDED', lambda r: r['matching_provenance'].update(source='24E:PC3_string_tree_box'))
    add('coefficient_swap', 'UNDECIDED', lambda r: r['coefficients'].__setitem__(0, ['1/9', '1/8']))
    add('domain_swap', 'UNDECIDED', lambda r: r.update(lnE=['-6', '-6']))
    add('tolerance_swap', 'UNDECIDED', lambda r: r['scheme'].update(tolerance=[0, 0, 0, 1]))
    add('keyhole_as_native', 'UNDECIDED', lambda r: r['scheme'].update(name='keyhole_genus_one'))
    add('both_agree', 'INVALID', lambda r: r.update(E=['1/1000', '1/1000']))
    add('missing_cutoff', 'INVALID', lambda r: r.pop('lnE'))
    add('boolean_species', 'INVALID', lambda r: r['light_content'].update(gravitons=True))
    add('boolean_coefficient', 'INVALID', lambda r: r['coefficients'].__setitem__(0, [False, 1]))
    add('reversed_coefficients', 'INVALID', lambda r: r['coefficients'].__setitem__(0, ['1', '0']))
    add('missing_provenance', 'UNDECIDED', lambda r: r.pop('matching_provenance'))
    add('off_slice', 'INVALID', lambda r: r['slice'].update(f0='-1/1000'))
    groups['24H_adversarial'] = adversaries
    return groups
