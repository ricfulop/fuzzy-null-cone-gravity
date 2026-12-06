"""Probe 2: an independent C5 v2 classifier written from the frozen contract text.

Contract sources: 24H design_gate.json "c5" block (gate commit 20c92e6) and
erratum 60.  Own choices, stated so the comparison is fair:
  * cutoffs: exactly one of E or lnE; lnE closed inside [-10, -42587/10000];
    E decided by rigorous exp enclosures of e^-10 and e^-4.2587 (bisection on
    exp, not a log series); an endpoint that cannot be separated is INVALID;
  * trust: a verifier-owned allow-list keyed by the canonical payload digest
    (record minus matching_provenance) -> exact provenance; replay attestations
    are built from the pinned archives themselves; evidence bytes are hashed;
  * conversion: an admission must carry the reviewed converted box AND the
    declared conversion uncertainty; the converted box must contain the
    submitted box widened by that uncertainty, else UNDECIDED (hardening
    beyond 24H, which takes the reviewed box without a containment check);
  * geometry: PASS if every corner target magnitude <= r/lambda_hi; REJECT if
    one row and sign clear the outer support N/lambda at all corners; else
    UNDECIDED (corner sufficiency argued in wilson_audit.py).
"""

from copy import deepcopy
from fractions import Fraction as F
import hashlib
import json
import math
from itertools import product
from pathlib import Path, PurePosixPath
import re

from common import Box, E24, HERE, LAMBDA, LOGWIN, X24E, canonical, exact, read_json
from wilson_audit import ROWS, RowModel


NATIVE = 'finite_transfer_mu_E'
LIGHT = {'label': 'N8', 'gravitons': 1, 'gravitinos': 8, 'vectors': 28, 'weyl': 56, 'scalars': 70}
NORM = {'basis': ['1', 's^2+t^2+u^2', 'stu', '(s^2+t^2+u^2)^2'], 'mass_powers': [6, 10, 12, 14],
        'units': 'M_gap = 1, 8 pi G and the MHV spinor factor stripped, lambda = G_N M_gap^2'}
SOURCES = {
    '24E': ('inputs/24e/c5_runs.json', E24, 'da590f9042d5918551d9f33754e938cadd86d4ac6c2a540eda49a3a2bfcf953d'),
    'X24E': ('inputs/x24e/adversarial_records.json', X24E,
             '1f6413791af45323a1318cd6c60b9fe0df49b17dc27a9963690bf22352ca74af'),
}
BITS = 256


# ------------------------------------------------------------- exp enclosures

def _round(lo, hi):
    scale = 2 ** BITS
    return F(math.floor(lo * scale), scale), F(math.ceil(hi * scale), scale)


def exp_enclosure(x):
    x = F(x)
    if x < 0:
        lo, hi = exp_enclosure(-x)
        return 1 / hi, 1 / lo
    k, y = 0, x
    while y > F(1, 2):
        y /= 2
        k += 1
    total, term = F(0), F(1)
    for n in range(60):
        total += term
        term = term * y / (n + 1)
    lo, hi = _round(total, total + 2 * term)       # remainder <= 2 y^60/60!
    for _ in range(k):
        lo, hi = _round(lo * lo, hi * hi)
    return lo, hi


EDGE = {'lower': exp_enclosure(LOGWIN[0]), 'upper': exp_enclosure(LOGWIN[1])}


def log_enclosure(value):
    guess = F(math.log(value.numerator) - math.log(value.denominator))
    delta = F(1, 10 ** 9)
    while True:
        lo, hi = guess - delta, guess + delta
        if exp_enclosure(lo)[1] <= value <= exp_enclosure(hi)[0]:
            return lo, hi
        delta *= 4


def cutoff(record):
    if ('E' in record) == ('lnE' in record):
        raise ValueError('exactly one of E and lnE is required')
    if 'lnE' in record:
        box = Box.of(record['lnE'])
        if box.lo < LOGWIN[0] or box.hi > LOGWIN[1]:
            raise ValueError('lnE outside the closed frozen rectangle')
        return box
    box = Box.of(record['E'])
    if box.lo <= 0:
        raise ValueError('E must be positive')
    lo_edge, hi_edge = EDGE['lower'], EDGE['upper']
    if box.lo < lo_edge[0] or box.hi > hi_edge[1]:
        raise ValueError('E outside the closed frozen rectangle')
    if box.lo < lo_edge[1] or box.hi > hi_edge[0]:
        raise ValueError('E endpoint not separable from the rectangle edge; submit exact lnE')
    lo, _ = log_enclosure(box.lo)
    _, hi = log_enclosure(box.hi)
    return Box(max(lo, LOGWIN[0]), min(hi, LOGWIN[1]))


# ------------------------------------------------------------------ parsing

def payload_digest(record):
    body = {k: v for k, v in record.items() if k != 'matching_provenance'}
    return hashlib.sha256(canonical(body).encode()).hexdigest()


def parse(record):
    if not isinstance(record, dict):
        raise ValueError('record must be an object')
    lam = Box.of(record['lambda'])
    if lam.lo < LAMBDA[0] or lam.hi > LAMBDA[1]:
        raise ValueError('lambda outside the closed frozen rectangle')
    cut = cutoff(record)
    light, norm = record.get('light_content'), record.get('normalization')
    if light != LIGHT or norm != NORM:
        raise ValueError('light content or normalization off the certified N=8 slice')
    if any(type(light[k]) is not int for k in LIGHT if k != 'label'):
        raise ValueError('species counts must be integers')
    if any(type(n) is not int for n in norm['mass_powers']):
        raise ValueError('mass powers must be integers')
    if record.get('cap_normalization') != 'x^-3':
        raise ValueError('cap normalization must be x^-3')
    piece = record['slice']
    if piece.get('susy_slice') != 'maximal' or exact(piece['a3']) != 0 or exact(piece['f0']) != 0:
        raise ValueError('off the maximal MHV slice')
    scheme = record['scheme']
    if not isinstance(scheme, dict) or not isinstance(scheme.get('name'), str) or not scheme['name'].strip():
        raise ValueError('scheme name required')
    tol = scheme.get('tolerance', ['0'] * 4)
    if not isinstance(tol, list) or len(tol) != 4:
        raise ValueError('four tolerances required')
    tol = [exact(t) for t in tol]
    if min(tol) < 0:
        raise ValueError('tolerances must be nonnegative')
    coeffs = record['coefficients']
    if not isinstance(coeffs, list) or len(coeffs) != 4:
        raise ValueError('four coefficient intervals required')
    return lam, cut, scheme['name'], tol, [Box.of(c) for c in coeffs]


# -------------------------------------------------------------------- trust

def replay_allow_list(root):
    """Digest -> [(source, name)] for every native record in the pinned archives."""
    allow = {}
    for source, (path, _, digest) in SOURCES.items():
        data = (root / path).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            continue
        doc = json.loads(data)
        items = ({n: d['record'] for n, d in doc['runs'].items()} if source == '24E' else doc)
        for name, rec in items.items():
            if isinstance(rec, dict) and isinstance(rec.get('scheme'), dict) and rec['scheme'].get('name') == NATIVE:
                allow.setdefault(payload_digest(rec), []).append((source, name))
    return allow


def expected_provenance(source, name):
    path, commit, digest = SOURCES[source]
    return {'source': f'{source}:{name}', 'path': path, 'commit': commit, 'sha256': digest}


def safe_path(path):
    if not isinstance(path, str) or not path:
        return False
    parts = PurePosixPath(path)
    return not parts.is_absolute() and '..' not in parts.parts


class Classifier:
    def __init__(self, root=HERE, admissions=None):
        self.root = Path(root)
        self.model = RowModel()
        self.allow = replay_allow_list(self.root)
        self.admissions = dict(admissions or {})

    def _evidence_ok(self, ref):
        if not safe_path(ref.get('path')) or not isinstance(ref.get('sha256'), str):
            return False
        if not re.fullmatch(r'[0-9a-f]{64}', ref['sha256']):
            return False
        file = self.root / ref['path']
        return file.is_file() and hashlib.sha256(file.read_bytes()).hexdigest() == ref['sha256']

    def _trust(self, record, scheme, tol, box):
        ref = record.get('matching_provenance')
        if not isinstance(ref, dict):
            return None, 'no matching provenance'
        digest = payload_digest(record)
        hits = self.allow.get(digest, [])
        if (any(ref == expected_provenance(*hit) for hit in hits) and scheme == NATIVE
                and self._evidence_ok(ref)):
            return [Box(g.lo - t, g.hi + t) for g, t in zip(box, tol)], 'replay benchmark'
        admission = self.admissions.get(digest)
        if admission is None or ref != admission['provenance'] or not self._evidence_ok(ref):
            return None, 'no verified finite-transfer enclosure'
        if admission['kind'] == 'native' and scheme == NATIVE:
            return [Box(g.lo - t, g.hi + t) for g, t in zip(box, tol)], 'reviewed native'
        if admission['kind'] == 'conversion' and admission.get('target_scheme') == NATIVE:
            if 'conversion_shift' not in admission:
                return None, 'conversion without declared uncertainty'
            converted = [Box.of(x) for x in admission['finite_transfer_coefficients']]
            shift = [Box.of(x) for x in admission['conversion_shift']]
            image = [g + s for g, s in zip(box, shift)]
            if all(c.lo <= i.lo and i.hi <= c.hi for c, i in zip(converted, image)):
                return converted, 'reviewed conversion'
            return None, 'reviewed conversion box narrower than the converted image'
        return None, 'no verified finite-transfer enclosure'

    def classify(self, record):
        try:
            lam, cut, scheme, tol, box = parse(record)
        except (ArithmeticError, AttributeError, KeyError, TypeError, ValueError) as error:
            return {'class': 'INVALID', 'reason': str(error)}
        enclosure, scope = self._trust(record, scheme, tol, box)
        if enclosure is None:
            return {'class': 'UNDECIDED', 'reason': scope}
        return dict(self.geometry(lam, cut, enclosure), scope=scope)

    def geometry(self, lam, cut, box):
        corners = list(product((lam.lo, lam.hi), (cut.lo, cut.hi)))
        targets = {}
        for a, L in corners:
            row_targets = []
            for i, row in enumerate(ROWS):
                total = self.model.source(row, a, L)
                for k, g in enumerate(box):
                    total = total + self.model.column(row, k, a, L).times(g)
                row_targets.append(total)
            targets[(a, L)] = row_targets
        inner = [r / lam.hi for r in self.model.r]
        if all(t.mag <= rad for ts in targets.values() for t, rad in zip(ts, inner)):
            return {'class': 'PASS'}
        for i, sign in product(range(4), (1, -1)):
            margin = min((ts[i].lo if sign == 1 else -ts[i].hi) - self.model.N[i] / a
                         for (a, _), ts in targets.items())
            if margin > 0:
                return {'class': 'REJECT', 'row': ROWS[i], 'sign': sign}
        return {'class': 'UNDECIDED', 'reason': 'between inner and outer sets'}


# ------------------------------------------------------------- record sets

def archived_records(root=HERE):
    runs = read_json(root / 'inputs/24e/c5_runs.json')['runs']
    audit = read_json(root / 'inputs/x24e/adversarial_records.json')
    comparison = read_json(root / 'inputs/x24e/adversarial_comparison.json')
    out = []
    for name, entry in runs.items():
        out.append({'group': '24E', 'name': name, 'raw': entry['record'], 'v1': entry['got'],
                    'reviewed': dict(entry['record'], matching_provenance=expected_provenance('24E', name))})
    for name, rec in audit.items():
        out.append({'group': 'X24E', 'name': name, 'raw': rec, 'v1': comparison[name]['archived_class'],
                    'reviewed': dict(rec, matching_provenance=expected_provenance('X24E', name))})
    return out


def rational_outside(value, direction, gap=F(1, 10 ** 20)):
    return value + gap if direction > 0 else value - gap


def adversaries(root=HERE):
    """At least ten auditor-written records; admissions are test-only and synthetic."""
    base = next(r for r in archived_records(root) if r['name'] == 'PC4_origin')['reviewed']
    pc1 = next(r for r in archived_records(root) if r['name'] == 'PC1_T6')['reviewed']
    keyhole = read_json(root / 'inputs/x24e/adversarial_records.json')['keyhole_zero_unsubstantiated']
    other_sha = SOURCES['X24E'][2]
    records = []

    def add(name, record, expected, admission=None, tamper=False, note=''):
        records.append({'name': name, 'record': record, 'expected': expected,
                        'admission': admission, 'tamper_evidence': tamper, 'note': note})

    def admitted(record, kind='native', **extra):
        ref = expected_provenance('24E', 'audit-synthetic-admission')
        record['matching_provenance'] = ref
        return dict({'provenance': ref, 'scope': 'audit synthetic admission (test only)', 'kind': kind}, **extra)

    add('A01_tampered_evidence_bytes', deepcopy(base), 'UNDECIDED', tamper=True,
        note='right path and declared hash, but the local evidence bytes are altered')
    r = deepcopy(base)
    r['matching_provenance']['sha256'] = other_sha
    add('A02_right_path_wrong_hash', r, 'UNDECIDED', note='hash of the other archive')
    r = deepcopy(base)
    r['matching_provenance']['commit'] = '76e0353ab1bd88a52c881b0d0e2150e3997af03d'
    add('A03_right_path_other_real_commit', r, 'UNDECIDED')
    r = deepcopy(base)
    r['normalization'] = dict(r['normalization'], mass_powers=[6, 10, 12, 16])
    add('A04_attested_but_misnormalized_mass_powers', r, 'INVALID')
    r = deepcopy(base)
    r['normalization'] = dict(r['normalization'], units='M_gap = 1, 8 pi G kept, lambda = G_N M_gap^2')
    add('A05_allowlisted_misnormalized_units', r, 'INVALID', admission=admitted(r))
    r = deepcopy(base)
    r['cap_normalization'] = 'x^-4'
    add('A06_allowlisted_wrong_cap', r, 'INVALID', admission=admitted(r))
    r = deepcopy(base)
    r['coefficients'] = [['-3183', '-3183'], ['0', '0'], ['0', '0'], ['0', '0']]
    add('A07_allowlisted_rescaled_by_8pi', r, 'UNDECIDED', admission=admitted(r),
        note='NC1 g0=-80000 divided by 8 pi: classified on the reviewed numbers; physics is a review dependency')
    r = deepcopy(keyhole)
    shift = [['-1/50', '1/50']] * 4
    add('A08_conversion_box_too_narrow', r, 'UNDECIDED',
        admission=admitted(r, kind='conversion', target_scheme=NATIVE,
                           finite_transfer_coefficients=[['0', '0']] * 4, conversion_shift=shift),
        note='reviewed converted box excludes the submitted keyhole values plus the declared shift')
    r = deepcopy(keyhole)
    image = [[str(F(lo) - F(1, 50)), str(F(hi) + F(1, 50))] for lo, hi in keyhole['coefficients']]
    add('A09_conversion_box_adequate', r, 'PASS',
        admission=admitted(r, kind='conversion', target_scheme=NATIVE,
                           finite_transfer_coefficients=image, conversion_shift=shift))
    r = deepcopy(base)
    r['lnE'] = ['-10', '-10']
    add('A10_lnE_lower_edge_point', r, 'PASS', admission=admitted(r))
    r = deepcopy(base)
    r['lnE'] = ['-42587/10000', '-42587/10000']
    add('A11_lnE_upper_edge_point', r, 'PASS', admission=admitted(r))
    r = deepcopy(base)
    r['lnE'] = [str(F(-10) - F(1, 10 ** 30)), '-10']
    add('A12_lnE_below_lower_edge', r, 'INVALID', admission=admitted(r))
    r = deepcopy(base)
    r['lnE'] = ['-42587/10000', str(F(-42587, 10000) + F(1, 10 ** 30))]
    add('A13_lnE_above_upper_edge', r, 'INVALID', admission=admitted(r))
    r = deepcopy(base)
    r.pop('lnE')
    r['E'] = [str(rational_outside(EDGE['lower'][1], 1)), '1/100']
    add('A14_E_just_inside_lower_edge', r, 'PASS', admission=admitted(r))
    r = deepcopy(base)
    r.pop('lnE')
    r['E'] = [str(rational_outside(EDGE['lower'][0], -1)), '1/100']
    add('A15_E_just_below_lower_edge', r, 'INVALID', admission=admitted(r))
    r = deepcopy(base)
    r.pop('lnE')
    r['E'] = ['1/1000', str(rational_outside(EDGE['upper'][1], 1))]
    add('A16_E_just_above_upper_edge', r, 'INVALID', admission=admitted(r))
    r = deepcopy(base)
    r['lambda'] = ['1/1600', '1/100']
    add('A17_lambda_closed_full_window', r, 'PASS', admission=admitted(r))
    r = deepcopy(base)
    r['lambda'] = [str(F(1, 1600) - F(1, 10 ** 30)), '1/800']
    add('A18_lambda_below_edge', r, 'INVALID', admission=admitted(r))
    r = deepcopy(pc1)
    r['note'] = 'rider field'
    add('A19_extra_field_rider', r, 'UNDECIDED')
    r = deepcopy(pc1)
    r['matching_provenance'] = dict(r['matching_provenance'], arxiv_equation='(3.12)')
    add('A20_provenance_extra_key', r, 'UNDECIDED')
    r = deepcopy(base)
    r['coefficients'][0] = ['0/1', '0']
    add('A21_equivalent_rational_spelling', r, 'UNDECIDED', note='conservative: digest binds spelling')
    r = deepcopy(base)
    r['lambda'] = [0.00125, 0.00125]
    add('A22_float_lambda', r, 'INVALID')
    r = deepcopy(keyhole)
    add('A23_conversion_wrong_target', r, 'UNDECIDED',
        admission=admitted(r, kind='conversion', target_scheme='keyhole_genus_one',
                           finite_transfer_coefficients=[['0', '0']] * 4, conversion_shift=shift))
    r = deepcopy(base)
    r.pop('lnE')
    r['E'] = ['1/1000', str(rational_outside(EDGE['upper'][0], -1))]
    add('A25_E_just_inside_upper_edge', r, 'PASS', admission=admitted(r))
    r = deepcopy(base)
    adm = admitted(r)
    missing = dict(adm['provenance'], path='inputs/24e/missing.json')
    r['matching_provenance'] = missing
    adm['provenance'] = missing
    add('A24_admission_missing_evidence', r, 'UNDECIDED', admission=adm)
    return records


def tamper_copy(root, target):
    """Copy the evidence tree to `target` and alter one byte of the 24E archive."""
    import shutil
    shutil.copytree(root / 'inputs', target / 'inputs')
    path = target / 'inputs/24e/c5_runs.json'
    data = path.read_bytes()
    path.write_bytes(data[:-1] + b' ' + data[-1:])
    return target


def run(tamper_root):
    own = Classifier()
    tampered = Classifier(root=tamper_root)
    out = {'archived': [], 'adversarial': []}
    for item in archived_records():
        out['archived'].append({'group': item['group'], 'name': item['name'], 'v1': item['v1'],
                                'raw': own.classify(item['raw'])['class'],
                                'reviewed': own.classify(item['reviewed'])['class']})
    for item in adversaries():
        admissions = {}
        if item['admission']:
            admissions[payload_digest(item['record'])] = item['admission']
        clf = tampered if item['tamper_evidence'] else own
        clf.admissions = admissions
        got = clf.classify(item['record'])
        clf.admissions = {}
        out['adversarial'].append({'name': item['name'], 'expected': item['expected'], 'own': got['class'],
                                   'reason': got.get('reason', got.get('scope', ''))})
    return out
