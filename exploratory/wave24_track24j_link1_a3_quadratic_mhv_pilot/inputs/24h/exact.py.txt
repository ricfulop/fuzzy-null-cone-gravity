"""Rational arithmetic for the archived affine four-row model."""

from dataclasses import dataclass
from fractions import Fraction as Q
import hashlib
from itertools import product
import json
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
ROWS = ('R1', 'R2', 'R3', 'R4')
COEFFICIENTS = ('g0', 'g2', 'g3', 'g4')
LAM = (Q(1, 1600), Q(1, 100))
LOG = (Q(-10), Q(-42587, 10000))
PIECES = tuple((LAM[0] * 2**i, LAM[0] * 2**(i + 1)) for i in range(4))
MODEL_SHA = {
    'one_loop_ab.json': '1adc9a1141d1537e6830ca6ea884fd1c66f9c3f5981ec799ad859bbdba6bfbff',
    'inner_box.json': '0a13204ec302b20802372efc7a8d97944fd47b6ed344bf434135d173e656d5b2',
    'support.json': 'fe59f1618527e4f55eb76f61fb153b774b6a6059b76a10629251cb0265dda6cb',
}


def reject_constant(value):
    raise ValueError(f'non-JSON constant {value}')


def load(path):
    return json.loads((ROOT / path).read_text(), parse_constant=reject_constant)


def dump(path, data):
    (ROOT / path).write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')


def rational(value):
    if type(value) not in (str, int):
        raise ValueError('use exact rational strings or integers')
    return Q(value)


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    @classmethod
    def pair(cls, values):
        if not isinstance(values, (tuple, list)) or len(values) != 2:
            raise ValueError('expected a closed interval [lo, hi]')
        lo, hi = map(rational, values)
        if lo > hi:
            raise ValueError('reversed interval')
        return cls(lo, hi)

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __mul__(self, other):
        if isinstance(other, Interval):
            endpoints = [a*b for a, b in product((self.lo, self.hi), (other.lo, other.hi))]
        else:
            endpoints = [self.lo * other, self.hi * other]
        return Interval(min(endpoints), max(endpoints))

    @property
    def magnitude(self):
        return max(abs(self.lo), abs(self.hi))

    def strings(self):
        return [str(self.lo), str(self.hi)]


def fixed(value):
    return Interval(Q(value), Q(value))


def beta_moment(power, a, b):
    return sum(comb(power, k) * a**(power-k) * (b-a)**k * Q(60, (k+3)*(k+4)*(k+5))
               for k in range(power+1))


def bare_columns(index):
    a, b = Q(1, 2500), Q(1, 4 if index % 2 == 0 else 16)
    m1, m2, m4 = (beta_moment(power, a, b) for power in (1, 2, 4))
    return (1, 2*m2, 0, 4*m4) if index < 2 else (0, 2, m1, 12*m2)


class Model:
    def __init__(self):
        docs = {}
        for name, expected in MODEL_SHA.items():
            data = (ROOT/'inputs'/'24e'/name).read_bytes()
            if hashlib.sha256(data).hexdigest() != expected:
                raise ValueError(f'archived model digest mismatch: {name}')
            docs[name] = json.loads(data, parse_constant=reject_constant)
        bounds = docs['one_loop_ab.json']['rows']
        self.ab = {
            row: {name: tuple(Interval.pair([bounds[row][name][part][key] for key in ('lo', 'hi')])
                              for part in ('A', 'B'))
                  for name in ('source', *COEFFICIENTS)} for row in ROWS
        }
        self.r = list(map(Q, docs['inner_box.json']['r']))
        support = docs['support.json']['rows']
        self.support = [Q(support[row]['N_upper']) for row in ROWS]

    def components(self, coupling, log_cutoff):
        def contribution(row, name):
            intercept, slope = self.ab[row][name]
            return (intercept + slope * (2*log_cutoff)) * coupling

        for index, row in enumerate(ROWS):
            yield contribution(row, 'source'), [fixed(tree) + contribution(row, name)
                                                for tree, name in zip(bare_columns(index), COEFFICIENTS)]

    def targets(self, coupling, log_cutoff, box):
        return [sum_intervals(s, c, box) for s, c in self.components(coupling, log_cutoff)]


def sum_intervals(source, columns, box):
    return sum((col * g for col, g in zip(columns, box)), source)
