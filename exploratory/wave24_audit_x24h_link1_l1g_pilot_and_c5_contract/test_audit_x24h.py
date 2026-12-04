"""X24H audit tests: exact probes, C5, boxes, verdict flips, handoff mutations, Lean status, hygiene.

Run from this folder: python -B -m pytest -p no:cacheprovider -W error -v
The 24H rerun itself (pytest, reproduce.py, Lean, classifier harnesses) is a
guarded job in reproduce.py; these tests read its committed record and
recompute every audit-side value from scratch.
"""

import csv
from copy import deepcopy
from fractions import Fraction as F
import json
import math
import re
import subprocess

import pytest

from common import BASE, HERE, REPO, TRACK, canonical, read_json
import c5_audit
import lean_check
import rank_lemma
import reproduce
import transcription
import verdict
import wilson_audit

BANNED = chr(111) + chr(114) + chr(120)
QUARANTINED = ('c3c4dca', 'a0a5f68', '417c8be')
TEXT_SUFFIXES = {'.py', '.json', '.tsv', '.md', '.lean'}
FOLDER = 'exploratory/wave24_audit_x24h_link1_l1g_pilot_and_c5_contract'


@pytest.fixture(scope='session', autouse=True)
def clean_bytecode():
    yield
    for path in HERE.rglob('*.pyc'):
        path.unlink()
    for path in sorted(HERE.rglob('__pycache__'), key=lambda p: len(p.parts), reverse=True):
        if path.is_dir() and not any(path.iterdir()):
            path.rmdir()


@pytest.fixture(scope='session')
def fresh(tmp_path_factory):
    return reproduce.core(tmp_path_factory.mktemp('own-tamper'))


@pytest.fixture(scope='session')
def rerun():
    return read_json(HERE / 'results/rerun_24h.json')


@pytest.fixture(scope='session')
def lean_status():
    return read_json(HERE / 'lean/status.json')


@pytest.fixture(scope='session')
def findings():
    return reproduce.read_findings()


@pytest.fixture(scope='session')
def decided(fresh, rerun):
    return reproduce.verdicts(fresh, rerun)


@pytest.fixture(scope='session')
def expected_handoff(fresh, rerun, decided, lean_status, findings):
    return json.loads(canonical(reproduce.handoff(fresh, rerun, decided, lean_status, findings)))


# ------------------------------------------------------------ reproduction

@pytest.mark.parametrize('name', ['transcription', 'rank_lemma', 'wilson_audit', 'c5_own', 'h10_numeric',
                                  'track_certificate'])
def test_committed_result_reproduces(fresh, name):
    assert canonical(fresh[name]) == canonical(read_json(HERE / 'results' / f'{name}.json'))


def test_verdict_file_reproduces(decided):
    assert canonical(decided) == canonical(read_json(HERE / 'results/verdict.json'))


def test_inputs_match_their_commits():
    assert reproduce.verify_manifest() == len(reproduce.MANIFEST)
    with open(HERE / 'inputs/manifest.tsv', encoding='utf-8') as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    assert len(rows) == len(reproduce.MANIFEST) and all(re.fullmatch(r'[0-9a-f]{64}', r['sha256']) for r in rows)


# ------------------------------------------------------------ probe 1: transcription and rank

def test_f33_f34_and_crossing():
    data = transcription.transcription()
    k = data['kinematics_24h']
    assert (k['F33_over_K'], k['F34_over_K'], k['stu']) == ('-35/12', '7/4050000', ['5', '-15', '10'])
    for kin in data.values():
        assert kin['permutation_checks'] == {'all_plus': 24, 'single_minus': 6}
    assert data['kinematics_own']['stu'] == ['49', '-714/13', '77/13']


@pytest.mark.parametrize('q', [F(1, 4), F(1, 16), F(1, 2500), F(3, 7)])
def test_response_matrix_is_rank_one(q):
    matrix, det, rank = transcription.response_matrix(q)
    assert matrix == [[0, 2], [0, 0]] and det == 0 and rank == 1
    assert transcription.response_matrix(q)[0][1] == [transcription.g_zeroth_contour(q, F(1))[1], 0]


def test_residue_triples_and_sewing():
    triples = transcription.residue_triples()
    for q in ('1/4', '1/16'):
        assert triples[q]['loop_triple_times_30q4'] == ['-1', '2', '-1']
        assert triples[q]['tree_triple_times_q3'] == ['2', '-4', '2']
        assert triples[q]['loop_sum'] == triples[q]['tree_sum'] == triples[q]['loop_residue_at_infinity'] == '0'
    sew = transcription.sewing()
    assert sew['single_residue'] == sew['double_residue'] == '-15625'
    assert sew['single_ratio'] == sew['double_ratio'] == '-1'


def test_scalar_control_and_coupled_cap():
    scalar = transcription.scalar_control()
    assert (scalar['f00_g0'], scalar['h40'], scalar['bkz_6_2_k2_slack']) == ('1/2000', '1/1000', '0')
    caps = transcription.coupled_caps()
    assert caps['bad']['pairwise'] and not caps['bad']['coupled'] and caps['bad']['block_det'] == '-7/200'
    assert caps['good']['coupled'] and caps['gram_sum_psd']


@pytest.mark.parametrize('row', ['all_plus_h', 'single_minus_2s2t2u2g'])
def test_bk_class_blind_to_a3(row):
    for k in (2, 3, 4):
        assert rank_lemma.bk_identically(k, row).startswith('identically 0')
    assert rank_lemma.bk_identically(1, row) == {'all_plus_h': '-10 * s', 'single_minus_2s2t2u2g': '-2 * s'}[row]


def test_generic_kernels_follow_decay_rule():
    rows = rank_lemma.generic_kernels()
    assert {r['predicted_zero'] for r in rows} == {True, False}
    assert all((r['a3_response'] == '0') == r['predicted_zero'] for r in rows)
    assert rank_lemma.smeared() == '0'


def test_escapes_and_quadratic_route():
    assert rank_lemma.mhv_quadratic()['quadratic_coefficient'] == '-1'
    dressed = rank_lemma.ir_dressed_moments()
    assert all(v['stu_L_z4'] == '5/3' and v['h_row_per_a3'] == '50/3' for v in dressed.values())
    matrix, det = rank_lemma.dressed_matrix(F(1))
    assert det == F(-20, 3)
    assert abs(rank_lemma.ir_numeric_check() - 50 / 3) < 1e-9
    quad = rank_lemma.quadratic_rows()
    assert quad['R1']['a3sq_coefficient'] == quad['R2']['a3sq_coefficient'] == '0'
    assert 9.9 < quad['R3']['a3sq_coefficient_float'] < 10.0 and 39.2 < quad['R4']['a3sq_coefficient_float'] < 39.4


# ------------------------------------------------------------ probe 3: Wilson boxes

def test_boxes_vertices_overshoot(fresh):
    w = fresh['wilson_audit']
    assert all(w['half_widths_agree_with_track'].values()) and w['track_vertex_count'] == 64
    assert all(v['all_inside'] and v['min_slack'] == '0' for v in w['track_vertex_check'].values())
    assert not any(b['grown_by_1e-6_still_inside'] for b in w['own_boxes'].values())
    over = w['g2_overshoot']
    assert F(over['R3_target'][0]) - F(over['R3_radius']) == F(over['excess_lower']) > 280
    assert w['observable_map']['largest_proxy_GeV'] == w['observable_map']['track_largest_proxy_GeV']
    assert all(w['observable_map']['labels'].values())
    assert w['tree_columns']['R3'] == ['0', '2', '313/2500', '2349381/10937500']


def test_h10_budget(fresh):
    budget = fresh['wilson_audit']['h10_budget']
    assert all(r['crude_fits'] for r in budget['P1'])
    assert not all(r['crude_fits'] for p in ('P2', 'P3', 'P4') for r in budget[p])
    worst = min(r['admissible_float'] for rows in budget.values() for r in rows)
    assert worst > 600 > 50 * max(r['abs_integral'] for r in fresh['h10_numeric'])


# ------------------------------------------------------------ probe 2: C5 v2

def test_own_classifier_replays_archives(fresh):
    rows = fresh['c5_own']['archived']
    for group, claimed in reproduce.CLAIMED_COUNTS.items():
        assert reproduce.counts(rows, group, 'reviewed') == claimed
    assert not any(r['raw'] == 'PASS' for r in rows)


def test_adversaries_cover_required_categories():
    names = [a['name'] for a in c5_audit.adversaries()]
    assert len(names) >= 10 and len(set(names)) == len(names)
    for needle in ('tampered_evidence', 'allowlisted_misnormalized', 'conversion_box_too_narrow',
                   'lnE_lower_edge_point', 'lnE_upper_edge_point', 'E_just_inside_lower_edge',
                   'E_just_inside_upper_edge'):
        assert any(needle in n for n in names), needle


def test_own_classifier_meets_expectations(fresh):
    assert all(a['own'] == a['expected'] for a in fresh['c5_own']['adversarial'])


def test_tampered_evidence_is_not_trusted(tmp_path):
    root = c5_audit.tamper_copy(HERE, tmp_path)
    record = next(r for r in c5_audit.archived_records() if r['name'] == 'PC4_origin')['reviewed']
    assert c5_audit.Classifier().classify(record)['class'] == 'PASS'
    assert c5_audit.Classifier(root=root).classify(record)['class'] == 'UNDECIDED'


def test_track_comparison(decided):
    detail = decided['c5_detail']
    assert detail['track_counts'] == reproduce.CLAIMED_COUNTS and detail['critical'] == reproduce.CRITICAL
    got = {d['name']: (d['track'], d['own']) for d in detail['disagreements']}
    assert got == {'A08_conversion_box_too_narrow': ('PASS', 'UNDECIDED'),
                   'A14_E_just_inside_lower_edge': ('CRASH', 'PASS'),
                   'A25_E_just_inside_upper_edge': ('CRASH', 'PASS')}
    assert decided['grades']['c5']['unreviewed_pass'] == 0


def test_verdict_probe_findings(rerun):
    probe = rerun['verdict_probe']
    assert probe['production_with_fixture_refs'] == probe['production_grades_only'] == 'LINK1-CONDITIONAL'
    assert probe['test_approval_reaches_pass'] == 'LINK1-PASS' and probe['approved_registry_size'] == 0
    assert set(probe['drop_one_role'].values()) == {'LINK1-CONDITIONAL'}
    assert probe['empty_definition_roles_with_contract'] == 'LINK1-PASS'          # X06
    assert probe['rank_grade_when_determinant_nonzero'] == 'OPEN'                 # X05
    assert probe['pilot_label_production'] == 'PILOT-FAIL-STRUCTURAL'


# ------------------------------------------------------------ probe 6: 24H rerun and pre-registration

def test_track_rerun(rerun):
    out = rerun['rerun']
    assert out['pytest']['passed'] == 24 and out['pytest']['failed'] == out['pytest']['skipped'] == 0
    assert out['pytest']['warnings'] == 0 and out['pytest']['exit'] == 0
    assert out['lean']['theorems'] == 13 and out['lean']['warnings'] == out['lean']['sorry'] == 0
    assert len(out['lean']['mutations']) == 3 and set(out['lean']['mutations'].values()) == {'REJECTED'}
    assert set(out['lean']['axioms']) <= lean_check.ALLOWED
    assert out['reproduce']['exit'] == 0 and out['reproduce']['files_changed_vs_commit'] == []
    assert out['figure_fonts'] == ['ArialMT']


def test_preregistration(rerun):
    pre = rerun['preregistration']
    assert set(pre['gate_files']) == {'design_gate.json', 'link1_pass_definition_v2.json', 'verdict.py'}
    assert all(pre['gate_files_unchanged_at_final'].values()) and pre['no_result_at_gate']
    assert pre['rank_rule_at_gate'] == {'factor': 100, 'tolerance': '1/10000000000'}
    assert pre['production_files_mentioning_fixtures'] == []
    order = ('20c92e6ad388a61280b4474ac8a86289618ba3a4', '3e1ac64771acd03cf49c6bcb2cefd7553392606a', TRACK)
    times = [pre['commit_times'][c] for c in order]
    assert times == sorted(times)
    assert pre['parents']['20c92e6ad388a61280b4474ac8a86289618ba3a4'] == BASE


# ------------------------------------------------------------ erratum 51: verdicts from grades, with flips

def test_production_verdicts(decided):
    assert decided['h09'] == 'CONFIRMED-GENERAL'
    assert decided['c5_slice'] == 'READY' and decided['c5_link3'] == 'NOT-READY'
    assert decided['pass_definition_v2'] == 'FAITHFUL'
    assert decided['link1'] == 'LINK1-CONDITIONAL' and decided['link1_confirmation'] == 'CONFIRMED'
    assert decided['next_computation'] == 'b'


@pytest.mark.parametrize('key,value,expected', [
    ('matrix_reproduced', 'FAIL', 'REFUTED'),
    ('linear_functional_in_class', 'FOUND', 'CONFIRMED-SCOPED'),
])
def test_h09_flip(decided, key, value, expected):
    assert verdict.h09(dict(decided['grades']['h09'], **{key: value})) == expected


def test_h09_flip_from_data(fresh):
    data = deepcopy(fresh)
    data['rank_lemma']['bk_identity']['all_plus_h|k=2'] = '1/3 * s'
    assert verdict.h09(reproduce.h09_grades(data)) == 'CONFIRMED-SCOPED'
    data = deepcopy(fresh)
    data['transcription']['response_matrix']['1/4']['matrix'] = [['1', '2'], ['0', '0']]
    assert verdict.h09(reproduce.h09_grades(data)) == 'REFUTED'


@pytest.mark.parametrize('key', ['replay', 'critical_guards', 'reachability', 'own_classifier_agrees',
                                 'unreviewed_pass'])
def test_c5_flip(decided, key):
    grades = dict(decided['grades']['c5'], **{key: 1 if key == 'unreviewed_pass' else 'FAIL'})
    assert verdict.c5(grades) == 'NOT-READY'
    assert verdict.c5(decided['grades']['c5']) == 'READY'


def test_c5_flip_from_data(fresh, rerun):
    data = deepcopy(rerun)
    row = next(r for r in data['track_adversarial'] if r['name'] == 'A19_extra_field_rider')
    row['class'] = 'PASS'
    grades, _ = reproduce.c5_grades(fresh, data)
    assert grades['unreviewed_pass'] == 1 and verdict.c5(grades) == 'NOT-READY'


@pytest.mark.parametrize('key', ['erratum60_elements_mapped', 'production_unreachable', 'fixtures_test_only'])
def test_pass_definition_flip(decided, key):
    assert verdict.pass_definition(dict(decided['grades']['pass_definition'], **{key: 'FAIL'})) == 'AMENDED'


def test_pass_definition_flip_from_data(rerun):
    data = deepcopy(rerun)
    data['verdict_probe']['production_grades_only'] = 'LINK1-PASS'
    assert verdict.pass_definition(reproduce.pass_definition_grades(data)) == 'AMENDED'


@pytest.mark.parametrize('grade', ['L1-a', 'L1-b', 'L1-c', 'L1-d', 'L1-e', 'L1-f', 'L1-g'])
def test_link1_flip(grade):
    certified = dict.fromkeys(reproduce.link1_grades(), 'CERTIFIED')
    assert verdict.link1(certified) == 'LINK1-PASS'
    assert verdict.link1(dict(certified, **{grade: 'OBSTRUCTED'})) == 'LINK1-FAIL'
    assert verdict.link1(dict(certified, **{grade: 'OPEN'})) == 'LINK1-CONDITIONAL'
    assert verdict.link1_confirmation('LINK1-PASS', 'LINK1-CONDITIONAL') == 'AMENDED'


def test_next_computation_flip():
    blocked_b = [dict(c, blocked=c['id'] == 'b' or c['blocked']) for c in reproduce.CANDIDATES]
    assert verdict.next_computation(blocked_b) == 'a'
    sensitive_a = [dict(c, a3_at_tree=c['id'] in ('a', 'b')) for c in reproduce.CANDIDATES]
    assert verdict.next_computation(sensitive_a) == 'b'
    expensive_b = [dict(c, core_hours=[9, 20]) if c['id'] == 'b' else c for c in sensitive_a]
    assert verdict.next_computation(expensive_b) == 'a'
    assert verdict.next_computation([dict(c, blocked=True) for c in reproduce.CANDIDATES]) is None


# ------------------------------------------------------------ handoff: every field, one mutation each

def leaves(data, prefix=()):
    if isinstance(data, dict) and data:
        for key, value in data.items():
            yield from leaves(value, prefix + (key,))
    else:
        yield prefix


def get(data, path):
    for key in path:
        data = data[key]
    return data


def mutate(data, path):
    out = deepcopy(data)
    parent = get(out, path[:-1])
    value = parent[path[-1]]
    if isinstance(value, bool):
        parent[path[-1]] = not value
    elif isinstance(value, int):
        parent[path[-1]] = value + 1
    elif isinstance(value, float):
        parent[path[-1]] = value * 1.5 + 1.0
    elif isinstance(value, str):
        parent[path[-1]] = value + 'x'
    elif isinstance(value, list):
        parent[path[-1]] = value + ['x']
    else:
        parent[path[-1]] = 'x'
    return out


def problems(handoff, expected):
    """Field-by-field check against the recomputation plus independent invariants."""
    found = []
    for path in leaves(expected):
        try:
            if get(handoff, path) != get(expected, path):
                found.append('/'.join(path))
        except (KeyError, TypeError):
            found.append('/'.join(path) + ' missing')
    if set(leaves(handoff)) != set(leaves(expected)):
        found.append('field set')
    return found


HANDOFF = read_json(HERE / 'wave24_handoff.json')
HANDOFF_FIELDS = sorted(leaves(HANDOFF))


def test_handoff_equals_recomputation(expected_handoff):
    assert problems(HANDOFF, expected_handoff) == []


def test_handoff_invariants(findings):
    assert HANDOFF['response_matrix'] == [['0', '2'], ['0', '0']] and HANDOFF['rank'] == 1
    assert HANDOFF['severity_tally'] == verdict.tally(findings)
    assert HANDOFF['finding_grades'] == {r['id']: r['severity'] for r in findings}
    assert HANDOFF['remote_spend_usd'] == 0 and HANDOFF['push'] is False and HANDOFF['pull_request'] is False
    assert HANDOFF['next_computation']['id'] == HANDOFF['ranking'][0] == 'b'
    assert HANDOFF['lean']['mutations_rejected'] >= 3
    assert math.isfinite(HANDOFF['dimensional_proxy_GeV']) and HANDOFF['dimensional_proxy_GeV'] < 1e-18


@pytest.mark.parametrize('path', HANDOFF_FIELDS, ids=['/'.join(p) for p in HANDOFF_FIELDS])
def test_handoff_field_mutation_detected(expected_handoff, path):
    assert '/'.join(path) in problems(mutate(HANDOFF, path), expected_handoff)


def test_handoff_dropped_field_detected(expected_handoff):
    for key in HANDOFF:
        broken = {k: v for k, v in HANDOFF.items() if k != key}
        assert problems(broken, expected_handoff)


# ------------------------------------------------------------ Lean

def test_lean_status(lean_status):
    assert lean_status['version'].startswith('Lean (version 4.36.0')
    assert lean_status['theorem_count'] == len(lean_status['theorems']) == 11
    assert lean_status['warnings'] == lean_status['sorry'] == lean_status['native_decide'] == 0
    assert set(lean_status['axioms']) <= lean_check.ALLOWED
    assert len(lean_status['mutations']) >= 3 and set(lean_status['mutations'].values()) == {'REJECTED'}


def test_lean_sources(fresh):
    from wilson_audit import RowModel
    generated = lean_check.vertex_source(RowModel(), fresh['wilson_audit']['own_boxes']) + '\n'
    assert (HERE / 'lean/AuditVertices.lean').read_text() == generated
    for path in (HERE / 'lean').glob('*.lean'):
        text = path.read_text()
        assert not re.search(r'\bsorry\b|native_decide|\baxiom\b', text)
        assert text.startswith('import Init\n') and text.count('import') == 1
    for file, _, before, _ in lean_check.MUTATIONS:
        assert (HERE / 'lean' / file).read_text().count(before) == 1


# ------------------------------------------------------------ hygiene

def audit_files():
    return [p for p in HERE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.suffix != '.pyc']


def test_banned_token_absent():
    for path in audit_files():
        assert BANNED not in str(path.relative_to(HERE)).lower()
        assert BANNED not in path.read_bytes().decode('utf-8', errors='replace').lower(), path.name
    for module in (c5_audit, lean_check, rank_lemma, reproduce, transcription, verdict, wilson_audit):
        assert not any(BANNED in name.lower() for name in dir(module))


def test_no_control_bytes():
    for path in audit_files():
        if path.suffix in TEXT_SUFFIXES:
            data = path.read_bytes()
            assert not re.search(rb'[\x00-\x08\x0b-\x1f\x7f]', data), path.name
            data.decode('utf-8')


def test_strict_json():
    for path in audit_files():
        if path.suffix == '.json':
            data = read_json(path)
            json.dumps(data, allow_nan=False)


def test_tables():
    with open(HERE / 'decisions.tsv', encoding='utf-8') as stream:
        decisions = list(csv.reader(stream, delimiter='\t'))
    assert decisions[0] == ['id', 'choice', 'reason']
    assert len({tuple(r) for r in decisions}) == len(decisions)
    assert len({r[0] for r in decisions}) == len(decisions)
    rows = reproduce.read_findings()
    assert len({r['id'] for r in rows}) == len(rows)
    assert {r['severity'] for r in rows} <= {'CRITICAL', 'MAJOR', 'MINOR', 'VERIFIED_PASS', 'OPEN'}
    assert all(r['summary'] and r['evidence'] for r in rows)


def test_report():
    text = (HERE / 'report.md').read_text()
    headings = re.findall(r'^## (.+)$', text, flags=re.M)
    assert headings[-1] == 'Honest Open Limits'
    for label in ('CRITICAL', 'MAJOR', 'MINOR', 'VERIFIED_PASS', 'OPEN'):
        assert label in text
    assert 'Certified' in text and 'Numerical' in text
    tally = verdict.tally(reproduce.read_findings())
    line = re.search(r'^Severity tally: (.+)$', text, flags=re.M).group(1)
    assert dict((k, int(v)) for k, v in re.findall(r'([A-Z_]+) (\d+)', line)) == dict(tally, CRITICAL=0)


def test_cpu_and_load_ledger():
    ledger = read_json(HERE / 'results/cpu_ledger.json')
    assert all(job['cpu_seconds'] < 1800 and job['load_at_launch'] <= 16 for job in ledger['jobs'])
    assert sum(job['cpu_seconds'] for job in ledger['jobs']) + ledger['parent_cpu_seconds'] < 4 * 3600


def test_git_scope_and_ancestry():
    for commit in QUARANTINED:
        resolved = subprocess.run(['git', 'rev-parse', '--verify', '--quiet', f'{commit}^{{commit}}'], cwd=REPO,
                                  capture_output=True, text=True)
        if resolved.returncode == 0:
            ancestor = subprocess.run(['git', 'merge-base', '--is-ancestor', resolved.stdout.strip(), 'HEAD'],
                                      cwd=REPO)
            assert ancestor.returncode == 1, commit
    assert subprocess.run(['git', 'merge-base', '--is-ancestor', BASE, 'HEAD'], cwd=REPO).returncode == 0
    assert subprocess.run(['git', 'merge-base', '--is-ancestor', TRACK, 'HEAD'], cwd=REPO).returncode == 1
    outside = subprocess.check_output(['git', 'status', '--porcelain', '--', '.', f':!{FOLDER}'], cwd=REPO,
                                      text=True)
    assert outside == ''
    changed = subprocess.check_output(['git', 'diff', '--name-only', BASE, 'HEAD'], cwd=REPO, text=True).split()
    assert all(p.startswith(FOLDER + '/') for p in changed)
    messages = subprocess.check_output(['git', 'log', '--format=%B', f'{BASE}..HEAD'], cwd=REPO, text=True)
    assert BANNED not in messages.lower()


def test_no_track_code_imported():
    own = [p for p in HERE.glob('*.py') if not p.name.startswith(('harness_', 'test_'))]
    for path in own:
        text = path.read_text()
        assert 'sys.path.insert' not in text and 'import c5_interface_v2' not in text, path.name
