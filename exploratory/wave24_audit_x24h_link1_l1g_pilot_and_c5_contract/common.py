"""Shared exact helpers for the X24H audit (independent of Track 24H code)."""

from dataclasses import dataclass
from fractions import Fraction as F
import hashlib
from itertools import product
import json
import os
from pathlib import Path
import subprocess


HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
BASE = '35f67a9beda43ede9f3e26620517ffbb4a975e1b'
TRACK = '76e0353ab1bd88a52c881b0d0e2150e3997af03d'
GATE = '20c92e6ad388a61280b4474ac8a86289618ba3a4'
FIXTURES = '3e1ac64771acd03cf49c6bcb2cefd7553392606a'
TRACK_DIR = 'exploratory/wave24_track24h_link1_l1g_pilot_and_c5_contract'
E24 = '1c9930b47caa776eb90327209adfadf55d5d1a83'
X24E = 'ebd577c5579168e6c66bfb5fcd17f14403fc872f'
LAMBDA = (F(1, 1600), F(1, 100))
LOGWIN = (F(-10), F(-42587, 10000))
PIECES = tuple((LAMBDA[0] * 2**i, LAMBDA[0] * 2**(i + 1)) for i in range(4))


def no_constants(token):
    raise ValueError(f'non-JSON constant {token}')


def read_json(path):
    with open(path, encoding='utf-8') as stream:
        return json.load(stream, parse_constant=no_constants)


def write_json(path, data):
    text = json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + '\n'
    with open(path, 'w', encoding='utf-8') as stream:
        stream.write(text)


def canonical(data):
    return json.dumps(data, sort_keys=True, separators=(',', ':'), allow_nan=False)


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha256_file(path):
    with open(path, 'rb') as stream:
        return sha256_bytes(stream.read())


def git_blob(commit, path):
    """Committed bytes only (git show); None when the object is absent."""
    out = subprocess.run(['git', 'show', f'{commit}:{path}'], cwd=REPO,
                         capture_output=True, check=False)
    return out.stdout if out.returncode == 0 else None


def exact(value):
    if type(value) not in (int, str):
        raise ValueError('exact rationals must be JSON strings or integers')
    return F(value)


@dataclass(frozen=True)
class Box:
    """Closed rational interval with outward-exact endpoint arithmetic."""
    lo: F
    hi: F

    @staticmethod
    def of(pair):
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ValueError('interval must be a two-element array')
        lo, hi = exact(pair[0]), exact(pair[1])
        if lo > hi:
            raise ValueError('interval endpoints reversed')
        return Box(lo, hi)

    @staticmethod
    def point(value):
        value = F(value)
        return Box(value, value)

    def __add__(self, other):
        return Box(self.lo + other.lo, self.hi + other.hi)

    def scale(self, factor):
        a, b = self.lo * factor, self.hi * factor
        return Box(min(a, b), max(a, b))

    def times(self, other):
        ends = [x * y for x, y in product((self.lo, self.hi), (other.lo, other.hi))]
        return Box(min(ends), max(ends))

    @property
    def mag(self):
        return max(abs(self.lo), abs(self.hi))

    def text(self):
        return [str(self.lo), str(self.hi)]


def load_average():
    return os.getloadavg()[0]


def job_env():
    env = dict(os.environ)
    env.update(OMP_NUM_THREADS='2', OPENBLAS_NUM_THREADS='2', MKL_NUM_THREADS='2',
               TORCH_NUM_THREADS='4', ELAN_OFFLINE='1', PYTHONDONTWRITEBYTECODE='1',
               PYTEST_DISABLE_PLUGIN_AUTOLOAD='1')
    return env
