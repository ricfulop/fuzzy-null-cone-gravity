"""Regenerate exact deliverables, then compile the independent Lean checks."""

import argparse
from collections import Counter
import csv
import hashlib
import time

from exact import ROOT, dump, load
from pilot.controls import run as pilot_run
from replay import CRITICAL, replay
from verdict import interface_grade, link1, pilot
from wilson import observable, widths


def verify_inputs():
    manifest = ROOT / 'inputs/manifest.tsv'
    if hashlib.sha256(manifest.read_bytes()).hexdigest() != '5152a69684dde9fc638dcea90ae24cbd9e05b0679a5fa8354c92e70ccc9d62d0':
        raise ValueError('input manifest changed')
    with manifest.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if hashlib.sha256((ROOT / row['local_path']).read_bytes()).hexdigest() != row['sha256']:
                raise ValueError(f"pinned input mismatch: {row['local_path']}")


def matches(data):
    return all(row['result']['class'] == row['expected_v2'] for row in data.values())


def calculate_a():
    verify_inputs()
    data = replay()
    box = widths()
    mapping = observable(box)
    dump('replay_results.json', data)
    dump('wilson_box_widths.json', box)
    dump('observable_map_v2.json', mapping)
    return data, box, mapping


def summarize(data, box, mapping, stage):
    archived, audit, new = data['24E'], data['X24E'], data['24H_adversarial']
    groups = (archived, audit)
    critical = {key: audit[key]['result']['class'] for key in CRITICAL}
    classes = sorted({row['result']['class'] for group in groups for row in group.values()})
    c5_grades = {k: 'PASS' if check else 'OPEN' for k, check in {
        'replay': len(archived) == 17 and len(audit) == 20 and all(map(matches, groups)),
        'reachability': classes == ['INVALID', 'PASS', 'REJECT', 'UNDECIDED'],
        'critical_guards': critical == CRITICAL,
        'adversarial': len(new) >= 10 and all(row['expected'] == row['result']['class'] for row in new),
    }.items()}
    inherited = load('inputs/24e/results.json')['verdict']['grades']
    current = dict(inherited, **{'L1-e': 'CONDITIONAL', 'L1-f': 'CONDITIONAL', 'L1-g': 'OPEN'})
    coverage = {'nonmaximal_rows': stage['grades']['rank'], 'sm_light_content': 'OPEN',
                'mixed_external_channels': 'OPEN'}
    current['L1-g'] = 'CERTIFIED' if all(v == 'PASS' for v in coverage.values()) else 'OPEN'
    stage2 = {'support': 'NOT_RUN', 'enclosures': 'NOT_RUN'}
    classes_by_source = {key: dict(sorted(Counter(row['result']['class'] for row in group.values()).items()))
                         for key, group in (('24E', archived), ('X24E', audit))}
    with (ROOT/'findings.tsv').open() as stream:
        tally = dict(sorted(Counter(row['severity'] for row in csv.DictReader(stream, delimiter='\t')).items()))
    link1_verdict = link1(current)
    slice_verdict = interface_grade(c5_grades)
    return {'link1': link1_verdict, 'archived_link1_v2': link1(inherited), 'link1_grades': current,
            'coverage_grades': coverage, 'l1_g': current['L1-g'], 'l1_d': current['L1-d'],
            'c5_slice': slice_verdict, 'c5_link3': 'READY' if link1_verdict == 'LINK1-PASS' and
                slice_verdict == 'READY' else 'NOT-READY',
            'c5_grades': c5_grades, 'c5_counts': classes_by_source, 'new_adversaries': len(new),
            'critical_classes': critical, 'pilot': pilot(stage['grades'], stage2),
            'stage1_grades': stage['grades'], 'stage2_grades': stage2,
            'rank': stage['rank']['at_zero_new_couplings'], 'rank_det': stage['rank']['determinant'],
            'coefficient_pieces': len(box['pieces']), 'piece_vertices': sum(len(x['vertices']) for x in box['pieces'].values()),
            'g2_overshoot': box['audit_g2_check'], 'gap_GeV': mapping['gap_GeV'],
            'dimensional_proxy_GeV': mapping['largest_dimensional_proxy_GeV'],
            'link4_finding': mapping['link4_finding'], 'severity_tally': tally}


def handoff(result):
    return {'track': '24H', 'recommendation': 'HOLD Link 1 PARTIAL; admit verified finite-transfer C5 inputs on the frozen slice',
            'verdicts': {k: result[k] for k in ('link1', 'archived_link1_v2', 'l1_d', 'l1_g', 'c5_slice', 'c5_link3', 'pilot')},
            'stage1_grades': result['stage1_grades'], 'stage2_grades': result['stage2_grades'],
            'rank': result['rank'], 'rank_determinant': result['rank_det'], 'critical_c5_cases': result['critical_classes'],
            'new_adversaries': result['new_adversaries'], 'certified_coefficient_pieces': result['coefficient_pieces'],
            'exact_box_vertices': result['piece_vertices'], 'gap_GeV': result['gap_GeV'],
            'dimensional_proxy_GeV': result['dimensional_proxy_GeV'], 'link4_finding': result['link4_finding'],
            'severity_tally': result['severity_tally'],
            'next_computation': {'scope': 'nonmaximal graviton contacts and a3 dressings', 'core_hours': [4, 8]},
            'files': ['link1_pass_definition_v2.json', 'c5_interface_v2.py', 'replay_results.json',
                      'wilson_box_widths.json', 'observable_map_v2.json', 'pilot/certificate.json'],
            'remote_spend_usd': 0}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('task', nargs='?', default='all', choices=('a', 'pilot', 'all', 'figure', 'lean'))
    task = parser.parse_args().task
    start = time.process_time()
    if task in ('a', 'all'):
        calculate_a()
        print(f'Part A CPU seconds: {time.process_time()-start:.4f}', flush=True)
    if task in ('pilot', 'all'):
        data, box, mapping = (load(name) for name in ('replay_results.json', 'wilson_box_widths.json', 'observable_map_v2.json'))
        pilot_start = time.process_time()
        stage = pilot_run(box, data, load('design_gate.json'))
        dump('pilot/certificate.json', stage)
        result = summarize(data, box, mapping, stage)
        dump('results.json', result)
        dump('wave24_handoff.json', handoff(result))
        print(f"Stage 1 CPU seconds: {time.process_time()-pilot_start:.4f}; {result['pilot']}", flush=True)
    if task in ('figure', 'all'):
        from figures.plot_widths import plot
        plot(load('wilson_box_widths.json'))
    if task in ('lean', 'all'):
        from lean.check import verify
        dump('lean/status.json', verify())


if __name__ == '__main__':
    main()
