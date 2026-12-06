"""Classify approved matching enclosures on the 24E N=8 MHV slice (D5)."""

import hashlib
from itertools import product
import json
from pathlib import PurePosixPath
import re

from exact import COEFFICIENTS, Interval, LAM, LOG, Model, Q, ROOT, ROWS, rational


LIGHT = {'label': 'N8', 'gravitons': 1, 'gravitinos': 8, 'vectors': 28, 'weyl': 56, 'scalars': 70}
NORM = {'basis': ['1', 's^2+t^2+u^2', 'stu', '(s^2+t^2+u^2)^2'],
        'mass_powers': [6, 10, 12, 14],
        'units': 'M_gap = 1, 8 pi G and the MHV spinor factor stripped, lambda = G_N M_gap^2'}
NATIVE = 'finite_transfer_mu_E'
REPLAY_SOURCES = {
    '24E': ('inputs/24e/c5_runs.json', '1c9930b47caa776eb90327209adfadf55d5d1a83',
            'da590f9042d5918551d9f33754e938cadd86d4ac6c2a540eda49a3a2bfcf953d'),
    'X24E': ('inputs/x24e/adversarial_records.json', 'ebd577c5579168e6c66bfb5fcd17f14403fc872f',
             '1f6413791af45323a1318cd6c60b9fe0df49b17dc27a9963690bf22352ca74af'),
}
# Review-owned production registry, keyed by canonical submitted payload digest.
# The shipped inputs below are explicitly tagged benchmark, never vacuum data.
APPROVED_MATCHES = {}


def payload_hash(record):
    payload = {key: value for key, value in record.items() if key != 'matching_provenance'}
    data = json.dumps(payload, sort_keys=True, separators=(',', ':'), allow_nan=False)
    return hashlib.sha256(data.encode()).hexdigest()


def provenance(source, name):
    path, commit, sha256 = REPLAY_SOURCES[source]
    return {'source': f'{source}:{name}', 'path': path, 'commit': commit, 'sha256': sha256}


def _verified_bytes(ref):
    path = ROOT / ref['path']
    if not path.is_file():
        return None
    data = path.read_bytes()
    return data if hashlib.sha256(data).hexdigest() == ref['sha256'] else None


def _matching(record):
    ref = record.get('matching_provenance')
    if not isinstance(ref, dict):
        return None
    locator = ref.get('source')
    if not isinstance(locator, str) or ':' not in locator:
        return None
    path, digest = ref.get('path'), ref.get('sha256')
    if not isinstance(path, str) or not path or PurePosixPath(path).is_absolute() or '..' in PurePosixPath(path).parts:
        return None
    if not isinstance(digest, str) or not re.fullmatch(r'[0-9a-f]{64}', digest):
        return None
    commit, equation = ref.get('commit'), ref.get('arxiv_equation')
    if not ((isinstance(commit, str) and re.fullmatch(r'[0-9a-f]{40}', commit)) or
            (isinstance(equation, str) and equation.strip())):
        return None
    source, name = locator.split(':', 1)
    if source in REPLAY_SOURCES and ref == provenance(source, name):
        content = _verified_bytes(ref)
        if content is not None:
            data = json.loads(content)
            entry = data['runs'].get(name, {}).get('record') if source == '24E' else data.get(name)
            if (isinstance(entry, dict) and entry.get('scheme', {}).get('name') == NATIVE
                    and payload_hash(entry) == payload_hash(record)):
                return {'kind': 'native', 'scope': 'literal benchmark only'}
    admission = APPROVED_MATCHES.get(payload_hash(record))
    if admission is not None and ref == admission['provenance'] and _verified_bytes(ref) is not None:
        return admission
    return None


def _log_series(value, terms):
    z = (value-1)/(value+1)
    square = z*z
    term = z
    total = Q(0)
    for i in range(terms):
        total += 2*term/(2*i+1)
        term *= square
    return Interval(total, total + 2*term/((2*terms+1)*(1-square)))


def _log(value, terms):
    n = 0
    while value < 1:
        value *= 2
        n -= 1
    return _log_series(value, terms) + _log_series(Q(2), terms) * n


def get_cutoff(record):
    if ('lnE' in record) == ('E' in record):
        raise ValueError('supply exactly one of E or lnE')
    if 'lnE' in record:
        cutoff = Interval.pair(record['lnE'])
        if cutoff.lo < LOG[0] or cutoff.hi > LOG[1]:
            raise ValueError('lnE outside frozen rectangle')
        return cutoff
    values = Interval.pair(record['E'])
    if not Q(1, 100000) <= values.lo <= values.hi <= Q(1, 50):
        raise ValueError('E outside frozen rectangle')
    # an interval is accepted only once both endpoints are on the correct side
    # of the rational gates. Finite precision ambiguity never admits PASS.
    for terms in (30, 60, 120, 240):
        lo, hi = _log(values.lo, terms), _log(values.hi, terms)
        if lo.lo >= LOG[0] and hi.hi <= LOG[1]:
            return Interval(lo.lo, hi.hi)
        if lo.hi < LOG[0] or hi.lo > LOG[1]:
            break
    raise ValueError('E outside frozen rectangle or logarithm not separated from endpoint; use exact lnE')


def _parse(record):
    if not isinstance(record, dict):
        raise ValueError('record must be an object')
    coupling = Interval.pair(record['lambda'])
    if not LAM[0] <= coupling.lo <= coupling.hi <= LAM[1]:
        raise ValueError('lambda outside frozen rectangle')
    cutoff = get_cutoff(record)
    if record.get('light_content') != LIGHT or record.get('normalization') != NORM:
        raise ValueError('light content or normalization does not match certified N=8 slice')
    if any(type(record['light_content'][k]) is not int for k in LIGHT if k != 'label'):
        raise ValueError('particle counts must be JSON integers')
    if any(type(n) is not int for n in record['normalization']['mass_powers']):
        raise ValueError('mass powers must be JSON integers')
    if record.get('cap_normalization') != 'x^-3':
        raise ValueError('unsupported cap normalization')
    helicity = record['slice']
    if helicity['susy_slice'] != 'maximal' or rational(helicity['a3']) or rational(helicity['f0']):
        raise ValueError('off the maximal MHV slice')
    scheme = record['scheme']
    if not isinstance(scheme.get('name'), str) or not scheme['name'].strip():
        raise ValueError('scheme name is required')
    tolerance = scheme.get('tolerance', [0]*len(COEFFICIENTS))
    if not isinstance(tolerance, (list, tuple)):
        raise ValueError('scheme tolerance must be an array')
    tolerance = list(map(rational, tolerance))
    if len(tolerance) != len(COEFFICIENTS) or min(tolerance) < 0:
        raise ValueError('need four nonnegative tolerances')
    box = _box(record['coefficients'])
    return coupling, cutoff, scheme['name'], tolerance, box


def _box(values):
    if not isinstance(values, (list, tuple)) or len(values) != len(COEFFICIENTS):
        raise ValueError('need four coefficient intervals')
    return list(map(Interval.pair, values))


class Interface:
    def __init__(self):
        self.model = Model()

    def classify(self, record):
        try:
            coupling, cutoff, scheme, tolerance, box = _parse(record)
            proof = _matching(record)
        except (ArithmeticError, AttributeError, KeyError, TypeError, ValueError) as error:
            return {'class': 'INVALID', 'reason': str(error)}
        if not proof:
            return {'class': 'UNDECIDED', 'reason': 'no verified finite-transfer matching enclosure'}
        if proof['kind'] == 'native' and scheme == NATIVE:
            box = [Interval(g.lo-tol, g.hi+tol) for g, tol in zip(box, tolerance)]
        elif proof['kind'] == 'conversion' and proof.get('target_scheme') == NATIVE:
            # A reviewed output enclosure already includes conversion uncertainty.
            box = _box(proof['finite_transfer_coefficients'])
        else:
            return {'class': 'UNDECIDED', 'reason': 'no verified finite-transfer matching enclosure'}
        result = self._geometry(coupling, cutoff, box)
        return dict(result, evidence_scope=proof['scope'], matching_provenance=record['matching_provenance'])

    def _geometry(self, coupling, cutoff, box):
        corners = [(a, b, self.model.targets(a, b, box))
                   for a, b in product((coupling.lo, coupling.hi), (cutoff.lo, cutoff.hi))]
        inner = [r / coupling.hi for r in self.model.r]
        cert = {'coefficients': [g.strings() for g in box],
                'corners': [{'lambda': str(a), 'lnE': str(b), 'targets': [t.strings() for t in targets]}
                            for a, b, targets in corners],
                'inner_radii': list(map(str, inner))}
        if all(target.magnitude <= radius for _, _, targets in corners
               for target, radius in zip(targets, inner)):
            return {'class': 'PASS', 'certificate': cert}
        for row, sign in product(range(len(ROWS)), (1, -1)):
            margin = min((targets[row].lo if sign == 1 else -targets[row].hi)
                         - self.model.support[row]/a for a, _, targets in corners)
            if margin > 0:
                return {'class': 'REJECT', 'certificate': dict(cert, row=ROWS[row], sign=sign,
                                                              min_margin=str(margin))}
        return {'class': 'UNDECIDED', 'certificate': cert,
                'outer_radii_at_lambda_lo': [str(r/coupling.lo) for r in self.model.support]}
