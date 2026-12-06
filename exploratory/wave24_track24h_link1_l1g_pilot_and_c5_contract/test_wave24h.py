from collections import Counter
from copy import deepcopy
import csv
import hashlib
from itertools import product
import json
import re
import struct
import subprocess

import pytest

import c5_interface_v2 as c5
from exact import LOG, ROOT, Interval, Model, Q, fixed, load
from lean.check import vertex_source
from pilot.controls import run as pilot_run
from replay import CRITICAL, replay
from reproduce import handoff, matches, summarize, verify_inputs
import verdict
from wilson import observable, widths


GATE = '20c92e6ad388a61280b4474ac8a86289618ba3a4'
FIXTURES = '3e1ac64771acd03cf49c6bcb2cefd7553392606a'
BASE = '35f67a9beda43ede9f3e26620517ffbb4a975e1b'
REPO = ROOT.parent.parent


@pytest.fixture(scope='session', autouse=True)
def clean_bytecode():
    yield
    for path in ROOT.rglob('*.pyc'):
        path.unlink()
    for path in sorted(ROOT.rglob('__pycache__'), reverse=True):
        path.rmdir()


@pytest.fixture(scope='session')
def recomputed():
    records = replay()
    box = widths()
    mapping = observable(box)
    stage = pilot_run(box, records, load('design_gate.json'))
    return records, box, mapping, stage, summarize(records, box, mapping, stage)


@pytest.fixture(scope='session')
def committed_fixtures():
    refs = {}
    for role in verdict.ARTIFACTS:
        path = str((ROOT/'fixtures'/f'{role}.json').relative_to(REPO))
        blob = verdict.committed_bytes(FIXTURES, path)
        assert blob is not None
        refs[role] = {'path': path, 'sha256': hashlib.sha256(blob).hexdigest(), 'commit': FIXTURES}
    return refs


def canonical(data):
    return json.dumps(data, sort_keys=True, separators=(',', ':'), allow_nan=False)


def test_freeze_and_ancestry():
    gate_parents = subprocess.check_output(['git', 'show', '-s', '--format=%P', GATE], cwd=REPO, text=True).strip()
    assert gate_parents == BASE
    for name in ('design_gate.json', 'link1_pass_definition_v2.json', 'verdict.py'):
        path = ROOT/name
        assert path.read_bytes() == verdict.committed_bytes(GATE, str(path.relative_to(REPO)))
    for sha in ('c3c4dca', 'a0a5f68', '417c8be'):
        for commit in ('HEAD', '1c9930b', 'ebd577c', 'fe79380', '1ac1d37'):
            assert subprocess.run(['git', 'merge-base', '--is-ancestor', sha, commit], cwd=REPO).returncode == 1


def test_exact_input_provenance():
    verify_inputs()
    with (ROOT/'inputs/manifest.tsv').open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            assert (ROOT/row['local_path']).read_bytes() == verdict.committed_bytes(row['commit'], row['git_path'])


def test_link1_reachability_and_grade_flip(committed_fixtures):
    refs = committed_fixtures
    grades = dict.fromkeys(verdict.DEFINITION['grades'], 'CERTIFIED')
    test_rank = lambda g, r=refs: verdict._link1(g, r, 'synthetic-only', refs, verdict.committed_bytes)
    assert test_rank(grades) == 'LINK1-PASS'
    for item in grades:
        assert test_rank(dict(grades, **{item: 'CONDITIONAL'})) == 'LINK1-CONDITIONAL'
        assert test_rank(dict(grades, **{item: 'OBSTRUCTED'})) == 'LINK1-FAIL'
    # Even all-certified grades with all synthetic evidence cannot ship a PASS.
    assert verdict.link1(grades, refs, 'synthetic-only') == 'LINK1-CONDITIONAL'
    assert verdict.link1(grades, dict.fromkeys(refs, True), 'synthetic-only') == 'LINK1-CONDITIONAL'


@pytest.mark.parametrize('role', verdict.ARTIFACTS)
def test_each_link1_artifact_is_essential(committed_fixtures, role):
    refs = committed_fixtures
    grades = dict.fromkeys(verdict.DEFINITION['grades'], 'CERTIFIED')
    for key in ('sha256', 'path', 'commit'):
        bad = deepcopy(refs)
        bad[role][key] += '0'
        assert verdict._link1(grades, bad, 'synthetic-only', refs, verdict.committed_bytes) == 'LINK1-CONDITIONAL'
    assert verdict._link1(grades, refs, 'wrong-contract', refs, verdict.committed_bytes) == 'LINK1-CONDITIONAL'


@pytest.mark.parametrize(('grade', 'result'), [
    ('STRUCTURAL', 'PILOT-FAIL-STRUCTURAL'), ('DATA_FAILURE', 'PILOT-FAIL-DATA-OR-TRANSCRIPTION'),
    ('CONTROL_FAILURE', 'PILOT-FAIL-CONTROL'), ('OPEN', 'INCOMPLETE'),
    ('PASS', 'L1G-STEP1-CERTIFIED'),
])
def test_reachable_pilot_branches(grade, result):
    stage1 = dict.fromkeys(verdict.STAGE1, 'PASS')
    stage2 = dict.fromkeys(verdict.STAGE2, 'PASS')
    assert verdict.pilot(stage1, {}) == 'L1G-STEP1-PILOT-PASS'
    assert verdict.pilot(dict(stage1, rank=grade), stage2) == result


def test_c5_replays(recomputed):
    records, _, _, _, result = recomputed
    assert all(matches(records[name]) for name in ('24E', 'X24E'))
    assert result['critical_classes'] == CRITICAL
    assert result['c5_counts']['24E'] == {'PASS': 8, 'REJECT': 3, 'UNDECIDED': 1, 'INVALID': 5}
    assert result['c5_counts']['X24E'] == {'PASS': 3, 'REJECT': 2, 'UNDECIDED': 5, 'INVALID': 10}
    assert not any(r['raw'] == 'PASS' for name in ('24E', 'X24E') for r in records[name].values())
    assert len(records['24H_adversarial']) == 15
    assert all(row['expected'] == row['result']['class'] for row in records['24H_adversarial'])
    assert result['c5_slice'] == 'READY'
    assert result['c5_link3'] == 'NOT-READY'
    assert verdict.interface_grade(dict(result['c5_grades'], critical_guards='OPEN')) == 'NOT-READY'


def test_reviewed_conversion_uses_matched_box(recomputed, monkeypatch):
    records = recomputed[0]
    keyhole = deepcopy(records['X24E']['keyhole_zero_unsubstantiated']['reviewed_record'])
    interface = c5.Interface()
    assert interface.classify(keyhole)['class'] == 'UNDECIDED'
    # Test-only independent admissions exercise the conversion branch. The
    # input intervals are left untouched; only the reviewed enclosure changes.
    ref = c5.provenance('24E', 'synthetic-conversion-control')
    keyhole['matching_provenance'] = ref
    key = c5.payload_hash(keyhole)
    proof = {'provenance': ref, 'scope': 'synthetic conversion control only',
             'kind': 'conversion', 'target_scheme': c5.NATIVE,
             'finite_transfer_coefficients': [[0, 0]]*4}
    monkeypatch.setitem(c5.APPROVED_MATCHES, key, proof)
    assert interface.classify(keyhole)['class'] == 'PASS'
    proof['finite_transfer_coefficients'] = [[-80000, -80000], *([[0, 0]]*3)]
    assert interface.classify(keyhole)['class'] == 'REJECT'
    keyhole['matching_provenance'] = dict(ref, sha256='0'*64)
    assert interface.classify(keyhole)['class'] == 'UNDECIDED'


def test_cutoff_closed_edges_and_rational_e():
    assert c5.get_cutoff({'lnE': list(map(str, LOG))}) == Interval(*LOG)
    inside = c5.get_cutoff({'E': ['1/1000', '1/100']})
    assert LOG[0] < inside.lo < inside.hi < LOG[1]
    for values in (['1/30000']*2, ['1/60']*2):
        with pytest.raises(ValueError, match='outside frozen rectangle'):
            c5.get_cutoff({'E': values})


def test_wilson_mixed_vertices_and_audit_point(recomputed):
    _, box, mapping, _, _ = recomputed
    model = Model()
    for piece in box['pieces'].values():
        assert len(piece['vertices']) == 16
        assert len({tuple(vertex['point']) for vertex in piece['vertices']}) == 16
        for vertex in piece['vertices']:
            point = [fixed(Q(x)) for x in vertex['point']]
            assert all(target.magnitude <= Q(radius) for x, y in product(map(Q, piece['lambda']), LOG)
                       for target, radius in zip(model.targets(x, y, point), piece['common_row_target_radii']))
    audit = box['audit_g2_check']
    assert Q(audit['false_g2_width']) == Q('171.390944')
    assert Q(audit['R3_inner_radius']) == Q('53.116192')
    assert Q('339.64807') < Q(audit['R3_target'][0]) < Q(audit['R3_target'][1]) < Q('339.64809')
    assert 7.22e-20 < mapping['largest_dimensional_proxy_GeV'] < 7.23e-20
    assert mapping['waveform_operator_match'].startswith('ABSENT')


def test_stage1_structural_stop(recomputed):
    _, _, _, stage, result = recomputed
    assert stage['rank']['matrix'] == [['0', '2'], ['0', '0']]
    assert stage['rank']['at_zero_new_couplings'] == 1 and stage['rank']['determinant'] == '0'
    assert stage['poles'][0]['loop_residues_0_center_q'] == ['-128/15', '256/15', '-128/15']
    assert stage['coupled_caps']['infeasible_block_det'] == '-7/200'
    assert stage['consistency']['pure_gr_origin']['P1']['rigorous_joint_origin']
    assert stage['consistency']['hard_integral_order_48_to_80_max_difference'] < 1e-10
    assert result['pilot'] == 'PILOT-FAIL-STRUCTURAL'
    assert result['link1'] == result['archived_link1_v2'] == 'LINK1-CONDITIONAL'
    assert result['l1_g'] == 'OPEN' and result['l1_d'] == 'CONDITIONAL'
    assert result['stage2_grades'] == dict.fromkeys(verdict.STAGE2, 'NOT_RUN')
    assert not (ROOT/'stage2').exists()


def fields(value, prefix=()):
    children = value.items() if isinstance(value, dict) else enumerate(value) if isinstance(value, list) else ()
    for key, child in children:
        path = (*prefix, key)
        yield path
        yield from fields(child, path)


def verify_handoff(actual, expected):
    assert canonical(actual) == canonical(expected)


def test_every_handoff_field_mutated(recomputed):
    expected = handoff(recomputed[-1])
    actual = load('wave24_handoff.json')
    verify_handoff(actual, expected)
    paths = list(fields(actual))
    assert len(paths) >= 50
    for path in paths:
        bad = deepcopy(actual)
        item = bad
        for key in path[:-1]:
            item = item[key]
        item[path[-1]] = '__mutated__'
        with pytest.raises(AssertionError):
            verify_handoff(bad, expected)


def test_serialized_reproducibility(recomputed):
    paths = ('replay_results.json', 'wilson_box_widths.json', 'observable_map_v2.json',
             'pilot/certificate.json', 'results.json')
    for name, expected in zip(paths, recomputed):
        assert canonical(load(name)) == canonical(expected)


def test_lean_report_and_bound_sources():
    status = load('lean/status.json')
    assert '4.36.0' in status['version']
    assert status['warnings'] == status['sorry'] == 0
    assert set(status['axioms']) <= {'propext', 'Classical.choice', 'Quot.sound'}
    assert len(status['theorems']) == 13 and len(status['mutations']) == 3
    assert set(status['mutations'].values()) == {'REJECTED'}
    assert (ROOT/'lean/Widths.lean').read_text() == vertex_source()


def test_figure_font_dpi_and_format():
    binary = '/opt/homebrew/bin/pdffonts'
    pdf = ROOT/'figures/wilson_widths.pdf'
    text = subprocess.check_output([binary, str(pdf)], text=True)
    fonts = [row.split()[0].rsplit('+', 1)[-1] for row in text.splitlines()[2:]]
    assert fonts and set(fonts) <= {'ArialMT', 'Arial-BoldMT'}
    image = (ROOT/'figures/wilson_widths.png').read_bytes()
    assert image.startswith(b'\x89PNG\r\n\x1a\n')
    start = image.index(b'pHYs') + 4
    assert struct.unpack('>IIB', image[start:start+9]) == (11811, 11811, 1)


def test_hygiene():
    banned = ''.join(map(chr, (111, 114, 120))).encode()
    for path in ROOT.rglob('*'):
        if not path.is_file() or '.mpl-cache' in path.parts:
            continue
        data = path.read_bytes()
        assert banned not in data.lower(), path
        if path.suffix not in ('.pdf', '.png'):
            assert not re.search(rb'[\x00-\x08\x0b-\x1f\x7f]', data), path
        if path.suffix == '.json':
            canonical(load(path.relative_to(ROOT)))
    with (ROOT/'decisions.tsv').open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    assert len(rows) == len({row['id'] for row in rows}) == len({row['choice'] for row in rows})
    with (ROOT/'findings.tsv').open() as f:
        tally = Counter(row['severity'] for row in csv.DictReader(f, delimiter='\t'))
    assert tally == {'VERIFIED_PASS': 8, 'MAJOR': 1, 'OPEN': 3}
    report = (ROOT/'report.md').read_text()
    assert report.split('\n## ')[-1].startswith('Honest Open Limits\n')
    for severity in tally:
        assert severity in report
    logs = subprocess.check_output(['git', 'log', f'{BASE}..HEAD', '--format=%B'], cwd=REPO)
    assert banned not in logs.lower()
