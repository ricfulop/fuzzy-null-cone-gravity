"""Regenerate every X24H audit output.  `python reproduce.py [all|core]`.

core: exact probes (transcription, rank lemma, boxes, own C5, H10 float probe)
all:  core + the 24H rerun (pytest, reproduce.py, Lean, classifier harnesses)
      + the audit Lean checks + verdicts and the handoff.
"""

import csv
import json
import sys
import tempfile
import time
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

from common import BASE, E24, HERE, TRACK, TRACK_DIR, X24E, git_blob, sha256_bytes, sha256_file, write_json, read_json
import guard

MANIFEST = (
    ('inputs/24e/one_loop_ab.json', E24, 'exploratory/wave24_track24e_link1_one_loop_inclusion_island/certificates/one_loop_ab.json'),
    ('inputs/24e/inner_box.json', E24, 'exploratory/wave24_track24e_link1_one_loop_inclusion_island/certificates/inner_box.json'),
    ('inputs/24e/support.json', E24, 'exploratory/wave24_track24e_link1_one_loop_inclusion_island/certificates/support.json'),
    ('inputs/24e/bounding_boxes.json', E24, 'exploratory/wave24_track24e_link1_one_loop_inclusion_island/certificates/bounding_boxes.json'),
    ('inputs/24e/c5_runs.json', E24, 'exploratory/wave24_track24e_link1_one_loop_inclusion_island/results/c5_runs.json'),
    ('inputs/24e/observable_map.json', E24, 'exploratory/wave24_track24e_link1_one_loop_inclusion_island/observable_map.json'),
    ('inputs/24e/results.json', E24, 'exploratory/wave24_track24e_link1_one_loop_inclusion_island/results.json'),
    ('inputs/x24e/adversarial_records.json', X24E, 'exploratory/wave24_audit_x24e_link1_one_loop_inclusion_island/adversarial_records.json'),
    ('inputs/x24e/adversarial_comparison.json', X24E, 'exploratory/wave24_audit_x24e_link1_one_loop_inclusion_island/adversarial_comparison.json'),
)
CLAIMED_COUNTS = {'24E': {'PASS': 8, 'REJECT': 3, 'UNDECIDED': 1, 'INVALID': 5},
                  'X24E': {'PASS': 3, 'REJECT': 2, 'UNDECIDED': 5, 'INVALID': 10}}
CRITICAL = {'two_cutoffs_disagree': 'INVALID', 'below_frozen_but_W2_safe': 'INVALID',
            'keyhole_zero_unsubstantiated': 'UNDECIDED', 'unknown_scheme': 'UNDECIDED'}


def track_json(path):
    return json.loads(git_blob(TRACK, f'{TRACK_DIR}/{path}'))


def verify_manifest():
    rows = []
    for local, commit, path in MANIFEST:
        blob = git_blob(commit, path)
        if blob is None or sha256_bytes(blob) != sha256_file(HERE / local):
            raise ValueError(f'input does not match its commit: {local}')
        rows.append((local, commit, path, sha256_bytes(blob)))
    with open(HERE / 'inputs/manifest.tsv', 'w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(('local_path', 'commit', 'git_path', 'sha256'))
        writer.writerows(rows)
    return len(rows)


def core(tamper=None):
    import transcription
    import rank_lemma
    import wilson_audit
    import c5_audit
    guard.wait_for_load()
    cert = track_json('pilot/certificate.json')
    hard_bound = [F(x) for x in cert['consistency']['hard_F35_per_lambda_bounds_by_row']]
    hard_numeric = cert['consistency']['hard_integral_per_lambda_numeric']
    results = {
        'transcription': transcription.run(),
        'rank_lemma': rank_lemma.run(),
        'wilson_audit': wilson_audit.run(track_json('wilson_box_widths.json'), track_json('observable_map_v2.json'),
                                         hard_bound, hard_numeric),
    }
    tamper = Path(tamper) if tamper else Path(tempfile.mkdtemp(prefix='x24h-own-tamper-'))
    c5_audit.tamper_copy(HERE, tamper)
    results['c5_own'] = c5_audit.run(tamper)
    guard.wait_for_load()
    import h10_numeric
    results['h10_numeric'] = h10_numeric.run()
    results['track_certificate'] = {'rank_matrix': cert['rank']['matrix'],
                                    'residues_q_1_4': cert['poles'][0]['loop_residues_0_center_q'],
                                    'cap_det': cert['coupled_caps']['infeasible_block_det'],
                                    'hard_numeric': hard_numeric}
    return results


def counts(rows, group, key):
    return dict(sorted(Counter(r[key] for r in rows if r['group'] == group).items()))


def c5_grades(results, rerun):
    own = results['c5_own']
    track = {row['name']: row['class'] for row in rerun['track_archived']}
    track_rows = []
    for row in own['archived']:
        track_rows.append({'group': row['group'], 'name': row['name'],
                           'raw': track[f"{row['group']}:{row['name']}:raw"],
                           'reviewed': track[f"{row['group']}:{row['name']}:reviewed"]})
    track_counts = {g: counts(track_rows, g, 'reviewed') for g in ('24E', 'X24E')}
    own_counts = {g: counts(own['archived'], g, 'reviewed') for g in ('24E', 'X24E')}
    no_raw_pass = not any(r['raw'] == 'PASS' for r in track_rows + own['archived'])
    critical = {r['name']: r['reviewed'] for r in track_rows if r['group'] == 'X24E' and r['name'] in CRITICAL}
    agree = all(a['reviewed'] == b['reviewed'] and a['raw'] == b['raw'] for a, b in zip(own['archived'], track_rows))
    adv_track = {row['name']: row for row in rerun['track_adversarial']}
    from c5_audit import adversaries
    adv_meta = {a['name']: a for a in adversaries()}
    comparison = []
    for row in own['adversarial']:
        t = adv_track[row['name']]
        comparison.append({'name': row['name'], 'expected': row['expected'], 'own': row['own'], 'track': t['class'],
                           'admission': bool(adv_meta[row['name']]['admission'])})
    unreviewed_pass = sum(1 for c in comparison if c['track'] == 'PASS' and not c['admission'])
    grades = {
        'replay': 'PASS' if track_counts == CLAIMED_COUNTS and own_counts == CLAIMED_COUNTS and no_raw_pass else 'FAIL',
        'critical_guards': 'PASS' if critical == CRITICAL else 'FAIL',
        'reachability': 'PASS' if {r['reviewed'] for r in track_rows} == {'PASS', 'REJECT', 'UNDECIDED', 'INVALID'} else 'FAIL',
        'own_classifier_agrees': 'PASS' if agree else 'FAIL',
        'unreviewed_pass': unreviewed_pass,
    }
    detail = {'track_counts': track_counts, 'own_counts': own_counts, 'critical': critical,
              'comparison': comparison,
              'disagreements': [c for c in comparison if c['track'] != c['own']],
              'own_matches_expected': all(c['own'] == c['expected'] for c in comparison),
              'track_crashes': [c['name'] for c in comparison if c['track'] == 'CRASH'],
              'review_dependent_track_pass': [c['name'] for c in comparison
                                              if c['track'] == 'PASS' and c['expected'] != 'PASS']}
    return grades, detail


def pass_definition_grades(rerun):
    definition = track_json('link1_pass_definition_v2.json')
    roles = definition['required_artifacts']
    mapped = (roles.get('spectrum', {}).get('spectrum') == 'Standard Model'
              and set(roles['spectrum'].get('requires_nonempty', [])) >= {'thresholds', 'ir_scheme'}
              and 'conventions' in roles.get('normalization', {}).get('requires_nonempty', [])
              and set(roles.get('mixed_wilson_boxes', {}).get('requires_nonempty', [])) >= {
                  'four-graviton', 'graviton-photon', 'graviton-fermion'}
              and 'certificate' in roles.get('common_certificate', {}).get('requires_nonempty', [])
              and roles.get('rigorous_l1d', {}).get('grade') == 'CERTIFIED'
              and roles.get('sm_positive_control', {}).get('grade') == 'PASS'
              and definition['grades'] == ['L1-a', 'L1-b', 'L1-c', 'L1-d', 'L1-e', 'L1-f', 'L1-g'])
    probe = rerun['verdict_probe']
    unreachable = (probe['production_with_fixture_refs'] == probe['production_grades_only'] == 'LINK1-CONDITIONAL'
                   and probe['approved_registry_size'] == 0 and probe['test_approval_reaches_pass'] == 'LINK1-PASS')
    return {'erratum60_elements_mapped': 'PASS' if mapped else 'FAIL',
            'production_unreachable': 'PASS' if unreachable else 'FAIL',
            'fixtures_test_only': 'PASS' if not rerun['preregistration']['production_files_mentioning_fixtures'] else 'FAIL'}


CANDIDATES = [
    {'id': 'b', 'scope': 'a3-quadratic MHV pilot: insert the BKZ (4.1) term a3^2 su/t into the frozen 24E rows (R3, R4 respond, R1, R2 do not) with the pure-GR F35 source, after making the H10 hard-arc enclosure rigorous',
     'core_hours': [0.5, 1], 'a3_at_tree': True, 'moves_link1': True, 'blocked': False},
    {'id': 'a', 'scope': 'nonmaximal graviton contacts and a3 Born dressings (24H recommendation); a3-linear response only at O(lambda ln E)',
     'core_hours': [4, 8], 'a3_at_tree': False, 'moves_link1': True, 'blocked': False},
    {'id': 'c', 'scope': 'graviton-photon EFT rows (mixed channel required by erratum 60)',
     'core_hours': [6, 12], 'a3_at_tree': False, 'moves_link1': True, 'blocked': False},
    {'id': 'd', 'scope': 'L1-d finite-part bound', 'core_hours': [1, 3], 'a3_at_tree': False, 'moves_link1': True,
     'blocked': True},
]
PILOT_GATE = [
    'Freeze before running: rows, q stencil, a3^2 coefficients, rank/margin rule (factor 100 x 1e-10) and stop rule.',
    'G0: H10 closed - rigorous hard-arc enclosure with the pure-GR origin inside all four pieces (cheap: admissible bound >= 617 per lambda vs triangle integral <= 11.8).',
    'G1: exact transcription of the a3^2 su/t coefficient, reproducing BKZ (6.12) coefficient -1 and the bosonic-string control (6.7) inside (6.13).',
    'G2: nonzero exact a3^2 coefficient in R3 and R4 at frozen q (residue 1/q) with smearing finite; R1, R2 coefficient exactly 0.',
    'G3: a3 = 0 reproduces the archived 24E boxes and 24H widths exactly (N=8 recovery as a separate control).',
    'G4: certified |a3| upper bound on every lambda piece; report any piece where it is not finite as OPEN, not PASS.',
]


def link1_grades():
    return {'L1-a': 'CERTIFIED', 'L1-b': 'CERTIFIED', 'L1-c': 'CERTIFIED', 'L1-d': 'CONDITIONAL',
            'L1-e': 'CONDITIONAL', 'L1-f': 'CONDITIONAL', 'L1-g': 'OPEN'}


def read_findings():
    with open(HERE / 'findings.tsv', encoding='utf-8') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def h09_grades(results):
    lemma = results['rank_lemma']
    own = results['transcription']['response_matrix']['1/4']['matrix']
    reproduced = own == [['0', '2'], ['0', '0']] == results['track_certificate']['rank_matrix']
    in_class_nonzero = any(not v.startswith('identically 0') for k, v in lemma['bk_identity'].items()
                           if not k.endswith('k=1'))
    in_class_nonzero |= any(row['a3_response'] != '0' for row in lemma['generic_kernels'] if row['decay'] >= 5)
    return {'matrix_reproduced': 'PASS' if reproduced else 'FAIL',
            'linear_functional_in_class': 'FOUND' if in_class_nonzero else 'NONE'}


def verdicts(results, rerun):
    import verdict
    h09g = h09_grades(results)
    c5g, c5d = c5_grades(results, rerun)
    pdg = pass_definition_grades(rerun)
    l1g = link1_grades()
    own_link1 = verdict.link1(l1g)
    track_handoff = track_json('wave24_handoff.json')
    return {
        'grades': {'h09': h09g, 'c5': c5g, 'pass_definition': pdg, 'link1': l1g},
        'c5_detail': c5d,
        'h09': verdict.h09(h09g), 'c5_slice': verdict.c5(c5g), 'c5_link3': verdict.c5_link3(c5g, own_link1),
        'pass_definition_v2': verdict.pass_definition(pdg), 'link1': own_link1,
        'link1_confirmation': verdict.link1_confirmation(own_link1, track_handoff['verdicts']['link1']),
        'next_computation': verdict.next_computation(CANDIDATES),
    }


def handoff(results, rerun, decided, lean_status, findings):
    import verdict
    tw = results['wilson_audit']
    lemma = results['rank_lemma']
    h10 = tw['h10_budget']
    chosen = next(c for c in CANDIDATES if c['id'] == decided['next_computation'])
    return {
        'track': 'X24H', 'audits': '24H', 'audited_commit': TRACK, 'base': BASE,
        'recommendation': 'Keep Link 1 PARTIAL (LINK1-CONDITIONAL confirmed); accept C5 v2 on the slice with two hardening fixes; run the a3-quadratic MHV pilot before 24H route (a).',
        'verdicts': {'h09': decided['h09'], 'c5_slice': decided['c5_slice'], 'c5_link3': decided['c5_link3'],
                     'pass_definition_v2': decided['pass_definition_v2'], 'link1': decided['link1'],
                     'link1_confirmation': decided['link1_confirmation'], 'pilot': 'PILOT-FAIL-STRUCTURAL'},
        'finding_grades': {row['id']: row['severity'] for row in findings},
        'severity_tally': verdict.tally(findings),
        'response_matrix': results['transcription']['response_matrix']['1/4']['matrix'],
        'rank': results['transcription']['response_matrix']['1/4']['rank'],
        'lemma': {'class': 'B_k with k >= 2 (BKZ 4.24 under 4.23), crossed poles kept',
                  'bk_a3_identity': lemma['bk_identity'],
                  'dressed_h_z4_per_a3': lemma['ir_dressed_exact']['1/4']['h_row_per_a3'],
                  'dressed_g_z4_per_a3': lemma['ir_dressed_exact']['1/4']['g_row_per_a3'],
                  'mhv_a3_order': 2},
        'c5': {'track_counts': decided['c5_detail']['track_counts'],
               'own_adversaries': len(decided['c5_detail']['comparison']),
               'disagreements': {d['name']: {'track': d['track'], 'own': d['own']}
                                 for d in decided['c5_detail']['disagreements']},
               'unreviewed_pass': decided['grades']['c5']['unreviewed_pass']},
        'boxes_agree_exactly': all(tw['half_widths_agree_with_track'].values()),
        'vertices_checked': tw['track_vertex_count'],
        'g2_overshoot_excess': tw['g2_overshoot']['excess_lower'],
        'dimensional_proxy_GeV': tw['observable_map']['largest_proxy_GeV'],
        'h10': {'min_admissible_per_lambda': min(r['admissible_float'] for rows in h10.values() for r in rows),
                'max_abs_integral': max(r['abs_integral'] for r in results['h10_numeric']),
                'estimated_core_hours': 0.1},
        'next_computation': {'id': chosen['id'], 'scope': chosen['scope'], 'core_hours': chosen['core_hours'],
                             'pilot_gate': PILOT_GATE},
        'ranking': ['b', 'a', 'c', 'd'],
        'rerun_24h': {'pytest': {k: rerun['rerun']['pytest'][k] for k in ('passed', 'failed', 'skipped', 'warnings')},
                      'lean_theorems': rerun['rerun']['lean']['theorems'],
                      'lean_mutations_rejected': sum(v == 'REJECTED' for v in rerun['rerun']['lean']['mutations'].values()),
                      'reproduce_byte_identical': not rerun['rerun']['reproduce']['files_changed_vs_commit'],
                      'figure_fonts': rerun['rerun']['figure_fonts']},
        'lean': {'theorems': lean_status['theorem_count'],
                 'mutations_rejected': sum(v == 'REJECTED' for v in lean_status['mutations'].values())},
        'remote_spend_usd': 0, 'push': False, 'pull_request': False,
    }


def strip_volatile(rerun):
    volatile = {'reproduce_stdout': rerun['rerun']['reproduce'].pop('stdout'),
                'cpu_reported': rerun['rerun'].pop('cpu_reported'),
                'pytest_tail': rerun['rerun']['pytest'].pop('tail')}
    return volatile


def main(mode):
    start = time.process_time()
    verify_manifest()
    results = core()
    for name, value in results.items():
        write_json(HERE / 'results' / f'{name}.json', value)
    if mode == 'core':
        return
    import rerun_24h
    import c5_audit
    rerun, _ = rerun_24h.run(lambda p: (p.mkdir(parents=True), c5_audit.tamper_copy(HERE, p))[1])
    volatile = strip_volatile(rerun)
    write_json(HERE / 'results/rerun_24h.json', rerun)
    import lean_check
    from wilson_audit import RowModel
    guard.wait_for_load()
    lean_status = lean_check.verify(RowModel(), results['wilson_audit']['own_boxes'])
    write_json(HERE / 'lean/status.json', lean_status)
    decided = verdicts(results, rerun)
    write_json(HERE / 'results/verdict.json', decided)
    write_json(HERE / 'wave24_handoff.json', handoff(results, rerun, decided, lean_status, read_findings()))
    write_json(HERE / 'results/cpu_ledger.json', {'jobs': guard.LEDGER, 'parent_cpu_seconds': round(time.process_time() - start, 2),
                                                  'volatile': volatile})


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'all')
