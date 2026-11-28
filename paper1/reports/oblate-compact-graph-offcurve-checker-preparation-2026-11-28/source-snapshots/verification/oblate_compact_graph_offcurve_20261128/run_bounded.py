"""Bounded off-curve graph certificate replay from the authenticated Paper I source snapshot."""

from pathlib import Path
from datetime import datetime, timezone, timedelta
from fractions import Fraction
from math import comb, factorial, gcd, isfinite
from contextvars import ContextVar
from contextlib import contextmanager
from functools import lru_cache
import resource
import hashlib
import json
import os
import re
import signal
import subprocess
import sys
import threading
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE_REPOSITORY = Path("/Users/ricfulop/OpenResearch/fuzzy-null-cone-gravity")
WALL_SECONDS = 300
MEMORY_BYTES = 2 * 1024**3
CERTIFICATE = Path("outputs/graph-offcurve-certificate.json")
SOURCE_NAMES = (
    "run_bounded.py",
    "test_run_bounded.py",
    "run.sh",
    "check_graph_offcurve.py",
    "run-config.json",
    "view-config.json",
    "view.xml",
    "README.md",
)
METHOD = "n3_odd_compact_graph_offcurve_v1"
BASE_COMMIT = "fbd43c264d2c7dad7acd1b5335e7305c990ee0ea"
POINT = {
    "N": 3,
    "m": 0,
    "ell": 1,
    "r_hat": "3/2",
    "tau_hat": "1/2",
    "epsilon": "1/100",
    "delta_hat": "1/225",
    "off_curve": True,
}
DEPENDENCIES = {
    "shift_helper": {
        "path": "verification/oblate_shift_complement_20261128/check_shift_complement.py",
        "commit": BASE_COMMIT,
        "sha256": "d81ad66f224bec9d2301c749c9c2041f72664c159a89e4fb663b87e06caba4c3",
    },
    "odd_helper": {
        "path": "verification/oblate_odd_lapse_sign_20261128/check_odd_lapse.py",
        "commit": BASE_COMMIT,
        "sha256": "ae6e806cfce2aaf0811b85b14929c3886f1cd74f752deface86c4fce0b9ed31f",
    },
    "second_helper": {
        "path": "verification/oblate_compact_second_condition_20261128/check_second_condition.py",
        "commit": BASE_COMMIT,
        "sha256": "bd04c86ef5645a8d421506111a1511c110bb59b2834224a49bb6ca8b4f84a4d9",
    },
    "graph_method": {
        "path": "reports/oblate-compact-graph-identity-preparation-2026-11-28/README.md",
        "commit": BASE_COMMIT,
        "sha256": "160e75c0db4bedd15d63507faed4022ecb7909afc29d7120d8b2a7cbf38c111b",
    },
    "local_projection": {
        "path": "reports/oblate-local-constraint-projection-2026-11-28/README.md",
        "commit": BASE_COMMIT,
        "sha256": "6625bda7f897730a1f7c39ca413105e460ba69a758d83acdcc99d7a563d2fd98",
    },
    "compact_source": {
        "path": "reports/oblate-compact-source-compatibility-preparation-2026-11-28/README.md",
        "commit": BASE_COMMIT,
        "sha256": "fe77943ac631124597fb53776e47f969d36a05f57d2f79c1255196e8c8d098e0",
    },
    "second_method": {
        "path": "reports/oblate-compact-second-condition-preparation-2026-11-28/README.md",
        "commit": BASE_COMMIT,
        "sha256": "f8ba2ea5b8b37d79b5fb04ce866cc852652cf9939ecc7adf5d05306e1b6bd2bf",
    },
    "second_pass": {
        "path": "reports/oblate-compact-second-condition-pass-2026-11-28/README.md",
        "commit": BASE_COMMIT,
        "sha256": "81cce6c95cb052b5ab5b40b6f32151c20ef8913f3ce9b2c3667b45c90fdd741c",
    },
    "shift_method": {
        "path": "reports/oblate-shift-complement-preparation-2026-11-28/README.md",
        "commit": BASE_COMMIT,
        "sha256": "82db1d4721dadfdffeea15ea8e0177d0a484963c23aa5ae685e734a09173f8b2",
    },
    "shift_pass": {
        "path": "reports/oblate-shift-complement-pass-2026-11-28/README.md",
        "commit": BASE_COMMIT,
        "sha256": "870463e76de3fff5b9833582d73cad1d17b51c2bad716028484df1494d366d44",
    },
    "odd_pass": {
        "path": "reports/oblate-odd-lapse-sign-pass-2026-11-28/README.md",
        "commit": BASE_COMMIT,
        "sha256": "a45ba434e17e275a0dfd97cc8cbefd5219b6665b7ccecf7d9a613a61333a4769",
    },
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


_CONSOLE_LOCK = threading.Lock()


def write_console(data):
    """Best-effort, nonblocking forwarding; the archived child log is authoritative."""
    if isinstance(data, str):
        data = data.encode("utf-8", errors="replace")
    if not _CONSOLE_LOCK.acquire(blocking=False):
        return False
    try:
        fd = sys.stdout.fileno()
        blocking = os.get_blocking(fd)
        try:
            os.set_blocking(fd, False)
            pending = memoryview(data)
            for _ in range(64):
                if not pending:
                    return True
                count = os.write(fd, pending[:65536])
                if count <= 0:
                    return False
                pending = pending[count:]
            return not pending
        finally:
            os.set_blocking(fd, blocking)
    except (OSError, ValueError, TypeError, AttributeError):
        return False
    finally:
        _CONSOLE_LOCK.release()


def report(**fields):
    write_console("::orx:: " + json.dumps(fields) + "\n")


def group_members(pgid, timeout=1):
    raw = subprocess.check_output(["ps", "-axo", "pid=,pgid=,rss="], text=True, timeout=timeout)
    if not raw.strip():
        raise ValueError("Empty process table")
    members = []
    for line in raw.splitlines():
        pid, group, rss = map(int, line.split())
        if group == pgid:
            members.append({"pid": pid, "rss_bytes": rss * 1024})
    return members


def group_state(pgid):
    try:
        os.killpg(pgid, 0)
    except ProcessLookupError:
        return {"status": "empty", "probe": "ESRCH"}
    except PermissionError as exc:
        try:
            members = group_members(pgid)
        except Exception as error:
            return {"status": "unknown", "probe": "EPERM", "error": repr(exc), "ps_error": repr(error)}
        return {
            "status": "live" if members else "empty",
            "probe": "EPERM",
            "members": members,
            "error": repr(exc),
        }
    except OSError as error:
        return {"status": "unknown", "probe": "killpg", "error": repr(error)}
    return {"status": "live", "probe": "killpg"}


def stop_group(process, events):
    for sig, grace in [(signal.SIGTERM, 2.0), (signal.SIGKILL, 1.0)]:
        try:
            os.killpg(process.pid, sig)
            events.append({"signal": int(sig), "result": "sent"})
        except OSError as error:
            events.append({"signal": int(sig), "error": repr(error)})
        until = time.monotonic() + grace
        while True:
            process.poll()
            try:
                state = group_state(process.pid)
            except Exception as error:
                state = {"status": "unknown", "error": repr(error)}
            if state["status"] == "empty" or time.monotonic() >= until:
                events.append({"after_signal": int(sig), **state})
                break
            time.sleep(0.05)
        if state["status"] == "empty":
            break


def save_json(path, data, deadline=None):
    temporary = path.with_suffix(".json.tmp")
    with temporary.open("x", encoding="utf-8") as stream:
        try:
            stream.write(json.dumps(data, indent=2, allow_nan=False) + "\n")
            stream.flush()
            os.fsync(stream.fileno())
            if deadline is not None:
                require(time.monotonic() < deadline, "Publication deadline")
            os.link(temporary, path)
        finally:
            temporary.unlink()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def snapshot(data, destination, expected):
    require(hashlib.sha256(data).hexdigest() == expected, f"Input or source pin mismatch: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("xb") as stream:
        stream.write(data)
    require(sha(destination) == expected, f"Snapshot hash mismatch: {destination}")


CHILD_SECONDS = 165
REPLAY_SECONDS = 120
REPLAY_END = 285
GRADE = 16
ORDER = 11
RAW_MAX = 32 << 20
LOG_MAX = 2 << 20
LINE_MAX = 64 << 10
BIT_MAX = 131072
HEX_MAX = 8192
MAX_WORK = 20_000_000
POLY_SIZE = 65536
DEGREE_MAX = 2048
CONTROL_NAMES = (
    "variable_kernel_reconstruction",
    "fixed_epsilon_einstein_and_gram",
    "full_physical_shift_and_adjoint",
    "field_derivation_and_moments",
    "exact_matrix_jet_pivoting",
    "jet_depth_and_factorials",
    "graph_leibniz_and_gauge",
    "witness_and_outcome_semantics",
)
PHASES = (
    ("input_verification", "input"),
    ("manufactured_controls", "control"),
    ("primitive_kernels", "entry"),
    ("field_jets", "jet"),
    ("local_operators", "operator"),
    ("residual_witness", "solve"),
    ("graph_coefficients", "graph"),
    ("defect_probes", "probe"),
    ("final_export", "file"),
)
BLOCKS = ("specs", "field_jets", "matrices", "witness", "graph", "probes", "defect")
SCOPE = dict.fromkeys(
    (
        "graph_identity_established",
        "physical_point_value_established",
        "nonzero_all_orders_data_established",
        "E_infinity_trivial_established",
        "finite_stabilization_established",
        "invariant_domain_established",
        "well_posed_evolution_established",
        "final_Dirac_classification_established",
        "physical_DOF_count_established",
    ),
    False,
)
SCOPE["formal_pair_only"] = True


def exact_object(obj, names):
    require(type(obj) is dict and set(obj) == set(names), "Unexpected object keys")


def sequence(obj, size):
    require(type(obj) is list and len(obj) == size, "Invalid array shape")
    return obj


def unsigned(value, ceiling):
    require(type(value) is int and 0 <= value <= ceiling, "Index or degree outside contract")
    return value


def same(actual, expected, where):
    """Compare complete JSON trees, distinguishing false, zero and exact scalar strings."""
    require(type(actual) is type(expected), f"Wrong type at {where}")
    if type(expected) is dict:
        exact_object(actual, expected)
        for key in expected:
            same(actual[key], expected[key], where + "." + key)
    elif type(expected) is list:
        sequence(actual, len(expected))
        for i, item in enumerate(expected):
            same(actual[i], item, f"{where}[{i}]")
    else:
        require(actual == expected, f"Mismatch at {where}")


def supervisor_rss():
    # Darwin reports bytes, Linux reports KiB. Peak is a conservative bound on current RSS.
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)


class Budget:
    def __init__(self, deadline):
        self.deadline = deadline
        self.remaining = MAX_WORK
        self.next_check = MAX_WORK

    def charge(self, count=1):
        self.remaining -= count
        require(self.remaining >= 0, "Replay operation limit")
        if self.remaining <= self.next_check:
            self.check()
            self.next_check = self.remaining - 1024

    def check(self):
        require(time.monotonic() < self.deadline, "Replay deadline")
        require(supervisor_rss() < MEMORY_BYTES, "Supervisor RSS limit")


CURRENT = ContextVar("replay_budget")


@contextmanager
def bounded_replay(deadline):
    budget = Budget(deadline)
    token = CURRENT.set(budget)
    try:
        budget.check()
        yield budget
        budget.check()
    finally:
        CURRENT.reset(token)


def charge(count=1):
    CURRENT.get().charge(count)


def checked_sum(a, b):
    charge()
    if not a or not b:
        return a or b
    an, ad, bn, bd = bits(a, b)
    require(max(an + bd, bn + ad) + 1 <= BIT_MAX and ad + bd <= BIT_MAX, "Rational sum size")
    return a + b


def bits(a, b):
    return (
        a.numerator.bit_length(),
        a.denominator.bit_length(),
        b.numerator.bit_length(),
        b.denominator.bit_length(),
    )


def product(a, b):
    charge()
    if not a or not b:
        return 0
    an, ad, bn, bd = bits(a, b)
    require(max(an + bn, ad + bd) <= BIT_MAX, "Rational product size")
    return a * b


def quotient(a, b):
    require(b != 0, "Unexpected division by zero")
    return product(a, Fraction(b.denominator, b.numerator))


HEX_Q = re.compile(r"(0|-?[1-9a-f][0-9a-f]*)/([1-9a-f][0-9a-f]*)\Z")


def rational(text):
    require(type(text) is str and len(text) <= 2 * HEX_MAX + 2, "Rational token size")
    match = HEX_Q.fullmatch(text)
    require(match is not None, "Invalid hexadecimal rational")
    num, den = match.groups()
    require(max(len(num.lstrip("-")), len(den)) <= HEX_MAX, "Rational component size")
    a, b = int(num, 16), int(den, 16)
    require(gcd(a, b) == 1, "Rational not in lowest terms")
    return Fraction(a, b)


def wire(value):
    n, d = value.numerator, value.denominator
    require(max(n.bit_length(), d.bit_length()) <= HEX_MAX * 4, "Serialized rational cap")
    return f"{n:x}/{d:x}"


def reject_number(text):
    raise ValueError("Non-exact JSON number")


def distinct(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "Duplicate JSON key")
    return obj


def json_int(text):
    require(len(text.lstrip("-")) <= 9, "Oversized JSON integer")
    return int(text)


# Count tokens before allocating the decoded tree. Quoted punctuation is opaque.
def parse_certificate(raw):
    require(len(raw) <= RAW_MAX, "Certificate size")
    require(raw.isascii() and b"\x00" not in raw, "Expected ASCII JSON")
    depth = nodes = 0
    quoted = escaped = atom = False
    string_start = 0
    # A linear prepass bounds heap use before json.loads allocates objects.
    for pos, ch in enumerate(raw):
        if pos % 65536 == 0:
            CURRENT.get().check()
        if quoted:
            require(pos - string_start <= 6 * (2 * HEX_MAX + 2) + 1, "JSON string token size")
            if escaped:
                escaped = False
            elif ch == 92:
                escaped = True
            elif ch == 34:
                quoted = False
            continue
        if ch == 34:
            quoted = True
            string_start = pos
            nodes += 1
            atom = False
        elif ch in (91, 123):
            depth += 1
            nodes += 1
            atom = False
        elif ch in (93, 125):
            depth -= 1
            atom = False
        elif ch in b" ,:\r\n\t":
            atom = False
        elif not atom:
            nodes += 1
            atom = True
        require(nodes <= 2_000_000 and 0 <= depth <= 24, "JSON node/depth cap")
    require(not quoted and depth == 0, "Incomplete JSON")
    return json.loads(
        raw,
        object_pairs_hook=distinct,
        parse_int=json_int,
        parse_float=reject_number,
        parse_constant=reject_number,
    )


# Bivariate polynomials use (r degree, x degree) keys. Univariate gcd uses the same operations.
ONE = {(0, 0): 1}


def accumulate(poly, key, value):
    if value:
        require(max(key) <= DEGREE_MAX, "Generated polynomial degree cap")
        new = checked_sum(poly.get(key, 0), value)
        if new:
            poly[key] = new
            require(len(poly) <= POLY_SIZE, "Generated polynomial size cap")
        else:
            del poly[key]


def poly_product(a, b):
    result = {}
    charge(len(a) * len(b))
    for (i, j), left in a.items():
        for (k, l), right in b.items():
            accumulate(result, (i + k, j + l), product(left, right))
    return result


def poly_divrem(a, b):
    """Univariate polynomial division over Q, all x exponents zero."""
    require(b, "Zero polynomial divisor")
    rest, out = dict(a), {}
    lead = max(b)
    while rest and max(rest) >= lead:
        degree = max(rest)
        shift = degree[0] - lead[0]
        factor = quotient(rest[degree], b[lead])
        out[shift, 0] = factor
        for (k, _), v in b.items():
            accumulate(rest, (k + shift, 0), -product(factor, v))
    return out, rest


def poly_gcd(a, b):
    while b:
        _, remainder = poly_divrem(a, b)
        a, b = b, remainder
    lead = a[max(a)]
    return {k: quotient(v, lead) for k, v in a.items()}


def dense(raw):
    require(type(raw) is list and 1 <= len(raw) <= 257, "Dense coefficient length")
    p = [rational(x) for x in raw]
    require(p[-1], "Trailing zero polynomial coefficient")
    return {(i, 0): v for i, v in enumerate(p) if v}


def sparse(raw):
    require(type(raw) is list and len(raw) <= 4096, "Sparse polynomial length")
    p = {}
    prev = (-1, -1)
    for row in raw:
        i, j, s = sequence(row, 3)
        key = (unsigned(i, 256), unsigned(j, 128))
        v = rational(s)
        require(v and key > prev, "Zero/duplicate/unordered monomial")
        p[key] = v
        prev = key
    return p


def kernel_spec(raw):
    exact_object(raw, ("num", "den", "terms"))
    num, den = sparse(raw["num"]), sparse(raw["den"])
    require(den and den[max(den)] == 1, "Nonmonic or zero raw denominator")
    terms = raw["terms"]
    require(type(terms) is list and len(terms) <= 128, "Kernel term count")
    if not num:
        require(den == ONE and not terms, "Noncanonical zero kernel")
        return []
    require(terms, "Missing kernel decomposition")
    result = []
    # Common angular k. Combine all radial denominators by polynomial lcm.
    numerator, common = {}, ONE
    previous = -1
    for entry in terms:
        n, k, rn, rd = sequence(entry, 4)
        unsigned(n, 64)
        unsigned(k, 64)
        require(n > previous and (not result or k == result[0][1]), "Noncanonical kernel indices")
        previous = n
        pn, pd = dense(rn), dense(rd)
        require(pd[max(pd)] == 1 and poly_gcd(pn, pd) == ONE, "Unreduced term fraction")
        result.append((n, k, pn, pd))
        divisor = poly_gcd(common, pd)
        left, _ = poly_divrem(pd, divisor)
        right, _ = poly_divrem(common, divisor)
        numerator = poly_product(numerator, left)
        for (i, _), v in poly_product(pn, right).items():
            accumulate(numerator, (i, 2 * n), v)
        common = poly_product(common, left)
    # S=(100r²+x²)/(100r²). Minimal k is checked on the term form, not on raw num/den.
    k = result[0][1]
    if k:
        remainder = {}
        for (i, j), v in numerator.items():
            accumulate(remainder, (i + j, 0), product(v, (-100) ** (j // 2)))
        require(remainder, "Removable angular denominator")
    angular_den = {(2 * (k - i), 2 * i): comb(k, i) * 100 ** (k - i) for i in range(k + 1)}
    left = poly_product(num, poly_product(common, angular_den))
    right = poly_product(den, poly_product(numerator, {(2 * k, 0): 100**k}))
    require(left == right, "Variable-radius kernel reconstruction failed")
    return result


def upper_indices():
    return ((i, j) for i in range(6) for j in range(i, 6))


def primitive_layout(flat):
    return {
        "gram": flat[:21],
        "einstein": [
            [flat[21 + l * 36 + i * 6 : 21 + l * 36 + (i + 1) * 6] for i in range(6)] for l in range(3)
        ],
        "scalar": flat[-4:],
    }


def read_specs(raw):
    exact_object(raw, ("gram", "einstein", "scalar"))
    flat = list(sequence(raw["gram"], 21))
    for l, matrix in enumerate(sequence(raw["einstein"], 3)):
        for i, row in enumerate(sequence(matrix, 6)):
            flat.extend(sequence(row, 6))
            if l == 2 and i in (0, 2):
                require(all(w["num"] == [] for w in row), "Nonzero principal radial row")
    flat.extend(sequence(raw["scalar"], 4))
    require(
        sum(len(w["num"]) + len(w["den"]) for w in flat) <= 65536
        and sum(len(w["terms"]) for w in flat) <= 8192,
        "Total primitive size cap",
    )
    return [kernel_spec(w) for w in flat]


class Jet(tuple):
    """Normalized Taylor coefficients. Constants lift exactly; profiles only truncate."""

    def cut(self, grade):
        require(0 <= grade < len(self), "Taylor precision underflow")
        return Jet(self[: grade + 1])

    def diff(self):
        require(len(self) >= 2, "Missing derivative grade")
        return Jet(product(i, self[i]) for i in range(1, len(self)))

    def __neg__(self):
        return Jet(-v for v in self)

    def __add__(self, other):
        if not isinstance(other, Jet):
            return Jet([checked_sum(self[0], other), *self[1:]])
        return Jet(checked_sum(a, b) for a, b in zip(self, other))

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Jet):
            return Jet(product(v, other) for v in self)
        limit = min(len(self), len(other))
        values = [0] * limit
        for i, a in enumerate(self[:limit]):
            if a:
                for j, b in enumerate(other[: limit - i]):
                    values[i + j] = checked_sum(values[i + j], product(a, b))
        return Jet(values)

    __rmul__ = __mul__

    def reciprocal(self):
        scale = quotient(1, self[0])
        result = [scale]
        for i in range(1, len(self)):
            total = 0
            for j in range(1, i + 1):
                total = checked_sum(total, product(self[j], result[i - j]))
            result.append(product(-scale, total))
        return Jet(result)

    def __truediv__(self, other):
        if not isinstance(other, Jet):
            return self * quotient(1, other)
        return self * other.reciprocal()


def constant(q, grade=GRADE):
    return Jet([q] + [0] * grade)


def encode(value):
    if isinstance(value, Jet):
        return [wire(v) for v in value]
    if isinstance(value, (tuple, list)):
        return [encode(v) for v in value]
    if isinstance(value, dict):
        return {k: encode(v) for k, v in value.items()}
    return value


class Singular(Exception):
    def __init__(self, stage, operand, index=(), pivot=None):
        self.decision = dict(
            stage=stage,
            operand=operand,
            index=list(index),
            zero_value="0/1" if pivot is None else None,
            failed_pivot_col=pivot,
        )
        super().__init__(stage, operand, index, pivot)


def regular(series, stage, operand, index=()):
    if not series[0]:
        raise Singular(stage, operand, index)
    return series


def polynomial_jet(poly, r):
    acc = constant(0)
    for i in range(max(poly)[0], -1, -1):
        acc = acc * r + poly.get((i, 0), 0)
    return acc


def field(specs):
    r = Jet([Fraction(3, 2), 1] + [0] * (GRADE - 1))
    delta = constant(Fraction(1, 100)) / (r * r)
    R = 1 + delta
    inv_R = R.reciprocal()
    values = [Fraction(1, 2)]
    # (r0+t) tau' = tau - 1/R, in normalized Taylor grades.
    for j in range(GRADE):
        values.append(quotient(checked_sum(product(1 - j, values[j]), -inv_R[j]), product(j + 1, r[0])))
    tau = Jet(values)

    @lru_cache(maxsize=None)
    def moment(n, k):
        if k == 0:
            return constant(Fraction(1, 2 * n + 1))
        if n:
            return (moment(n - 1, k - 1) - moment(n - 1, k)) / delta
        if k == 1:
            return tau
        return (r_powers[k - 1] + (2 * k - 3) * moment(0, k - 1)) / (2 * (k - 1))

    pairs = sorted({(n, k) for entries in specs for n, k, _, _ in entries})
    r_powers = [constant(1)]
    for _ in range(max((k for _, k in pairs), default=0)):
        r_powers.append(r_powers[-1] * inv_R)
    try:
        flat = []
        for i, entries in enumerate(specs):
            total = constant(0)
            for j, (n, k, num, den) in enumerate(entries):
                divisor = regular(polynomial_jet(den, r), "field_jets", "term_den", (i, j))
                total += polynomial_jet(num, r) / divisor * moment(n, k)
            flat.append(total)
        moments = [{"n": n, "k": k, "jet": moment(n, k)} for n, k in pairs]
        return dict(r=r, tau=tau, moments=moments, angular=primitive_layout(flat))
    finally:
        moment.cache_clear()


def transpose(matrix):
    return list(map(list, zip(*matrix, strict=True)))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def mv(matrix, vector):
    return [dot(row, vector) for row in matrix]


def mm(a, b):
    cols = transpose(b)
    return [[dot(row, col) for col in cols] for row in a]


def cutv(vector, g):
    return [v.cut(g) for v in vector]


def deriv(vector):
    return [v.diff() for v in vector]


def inverse_series(matrix, name):
    # Freeze pivot decisions on grade zero before constructing any higher coefficient.
    size = len(matrix)
    unit = [[int(i == j) for j in range(size)] for i in range(size)]
    rows = [[v[0] for v in row] + eye[:] for row, eye in zip(matrix, unit, strict=True)]
    for col in range(size):
        pivot = next((i for i in range(col, size) if rows[i][col]), None)
        if pivot is None:
            raise Singular("local_operators", name, pivot=col)
        rows[col], rows[pivot] = rows[pivot], rows[col]
        divisor = rows[col][col]
        rows[col] = [quotient(v, divisor) for v in rows[col]]
        for i in range(size):
            if i != col:
                factor = rows[i][col]
                rows[i] = [
                    checked_sum(a, -product(factor, b)) for a, b in zip(rows[i], rows[col], strict=True)
                ]
    inverse0 = [row[size:] for row in rows]
    grades = [[[v[g] for v in row] for row in matrix] for g in range(GRADE + 1)]

    def multiply_add(acc, left, right):
        for i, row in enumerate(left):
            for k, weight in enumerate(row):
                if weight:
                    for j, value in enumerate(right[k]):
                        acc[i][j] = checked_sum(acc[i][j], product(weight, value))

    def blank():
        return [[0] * size for _ in range(size)]

    inverse = [inverse0]
    for g in range(1, GRADE + 1):
        summed = blank()
        for k in range(1, g + 1):
            multiply_add(summed, grades[k], inverse[g - k])
        coefficient = blank()
        multiply_add(coefficient, inverse0, summed)
        inverse.append([[-v for v in row] for row in coefficient])
    result = [[Jet(level[i][j] for level in inverse) for j in range(size)] for i in range(size)]
    identity = [[constant(v) for v in row] for row in unit]
    require(
        mm(matrix, result) == identity and mm(result, matrix) == identity, "Matrix inverse product failed"
    )
    return result


class Operators:
    def __init__(self, data):
        self.r = r = data["r"]
        angular = data["angular"]
        self.a, self.bl, self.bx, self.bv = angular["scalar"]
        self.stencil = angular["einstein"]
        zero, one = constant(0), constant(1)
        G = [[zero] * 6 for _ in range(6)]
        for (i, j), v in zip(upper_indices(), angular["gram"], strict=True):
            G[i][j] = G[j][i] = v
        self.Ginv = inverse_series(G, "G6")
        r2 = r * r
        self.r2 = r2
        delta = Fraction(1, 100) * r2.reciprocal()
        M = [[r2 * v for v in row] for row in G]
        B = [[zero] * 3 for _ in range(6)]
        B[0][0], B[1][1], B[2][2] = one, r2.reciprocal(), r
        self.B = B
        d0 = transpose(
            [
                [v / r for v in (zero, 2 * one, one, delta, zero, zero)],
                [zero, -2 * one, zero, zero, delta, zero],
            ]
        )
        W = mm(transpose(B), mm(M, B))
        N = mm(transpose(B), mm(M, d0))
        self.Winv = inverse_series(W, "W")
        self.J0 = mm(self.Winv, N)
        raw = mm(transpose(d0), mm(M, d0))
        normal_subtraction = mm(transpose(N), self.J0)
        AR = [[(normal_subtraction[i][j] - raw[i][j]) / 2 for j in range(2)] for i in range(2)]
        self.ARinv = inverse_series(AR, "AR")
        g = regular(self.Ginv[5][5], "local_operators", "Ginv55").reciprocal()
        self.P = regular(-r2 * delta * delta * g / 8, "local_operators", "P")
        regular(self.bv, "local_operators", "betaV")

    def einstein(self, amps):
        vectors = [amps, deriv(amps), deriv(deriv(amps))]
        return [sum(dot(self.stencil[l][i], vectors[l]) for l in range(3)) for i in range(6)]

    def physical(self, f):
        return [v * self.r2 for v in mv(transpose(self.B), f)]

    def H(self, q):
        return self.physical(self.einstein(mv(self.B, q)))

    def Hstar(self, q):
        base = [self.r2 * v for v in mv(self.B, q)]
        result = [constant(0)] * 6
        for l, stencil in enumerate(self.stencil):
            term = mv(transpose(stencil), base)
            for _ in range(l):
                term = [-v.diff() for v in term]
            result = [a + b for a, b in zip(result, term)]
        return mv(transpose(self.B), result)

    def K(self, p, adjoint=False):
        cov = mv(transpose(self.J0), p)
        cov[0] -= 2 * p[0].diff()
        cov[1] -= p[2].diff()
        ai = transpose(self.ARinv) if adjoint else self.ARinv
        wi = transpose(self.Winv) if adjoint else self.Winv
        shift = mv(ai, cov)
        column = mv(self.J0, shift)
        column[0] += 2 * shift[0].diff()
        column[2] += shift[1].diff()
        return [2 * v - c for v, c in zip(mv(wi, p), column)]

    def C(self, q):
        u, x, v = q
        ax = self.a * x
        return (self.r * ax.diff() - ax - self.r * (self.bl * u + self.bx * x + self.bv * v)) / 2

    def Cstar(self, f):
        rf = self.r * f
        return [
            -self.bl * rf / 2,
            -(self.a * (self.r * f.diff() + 2 * f) + self.bx * rf) / 2,
            -self.bv * rf / 2,
        ]

    def param(self, pair):
        u, x = pair
        ax = self.a * x
        return [u, x, (ax.diff() - ax / self.r - self.bl * u - self.bx * x) / self.bv]

    def projection(self, v):
        scalar = self.C(v)
        cov = self.Cstar(scalar / self.P)
        return scalar, cov, [a - b for a, b in zip(v, self.K(cov))]

    def Kc(self, p):
        return self.projection(self.K(p))[2]

    def dense_checks(self):
        """Evaluate every normal coefficient on factorial-normalized component probes."""

        def probe(size, col, j):
            values = [0] * (GRADE + 1)
            values[j] = Fraction(1, factorial(j))
            vector = [constant(0)] * size
            vector[col] = Jet(values)
            return vector

        for j in range(8):
            for col in range(3):
                p = probe(3, col, j)
                if j <= 2:
                    for test, ref in ((self.H(p), self.Hstar(p)), (self.K(p), self.K(p, True))):
                        require(all(x[0] == y[0] for x, y in zip(test, ref)), "Formal adjoint mismatch")
                require(self.C(self.Kc(p))[0] == 0, "C Kc mismatch")
            s = probe(1, 0, j)[0]
            Cs = self.Cstar(s)
            if j <= 4:
                require(self.C(self.K(Cs))[0] == (self.P * s)[0], "C K Cstar mismatch")
            require(all(v[0] == 0 for v in self.Kc(Cs)), "Kc Cstar mismatch")
            if j <= 2:
                for col in range(2):
                    require(self.C(self.param(probe(2, col, j)))[0] == 0, "C param mismatch")
        return dict.fromkeys(
            ("H_symmetric", "K_symmetric", "C_param_zero", "CKCstar_P", "CKc_zero", "KcCstar_zero"), True
        )

    def matrix_record(self):
        return dict(
            Ginv=self.Ginv,
            Winv=self.Winv,
            ARinv=self.ARinv,
            J0=self.J0,
            P=self.P,
            betaV=self.bv,
            operator_checks=self.dense_checks(),
        )

    def residual(self, w):
        u, x, v = w
        h = v / self.bv
        return {
            "f": (u - self.bl * h).cut(12),
            "h": (x - (self.a / self.r + self.bx) * h - self.a * h.diff()).cut(11),
        }

    def witness(self):
        a0 = [v[5] * 400 for v in self.Ginv]
        F0 = cutv(self.einstein(a0), 14)
        a1 = cutv(mv(self.Ginv, [2 * v for v in F0]), 14)
        F1 = cutv(self.einstein(a1), 12)
        w0, w1 = cutv(self.physical(F0), 12), cutv(self.physical(F1), 12)
        return dict(
            a0=a0, F0=F0, a1=a1, F1=F1, w0=w0, w1=w1, rho0=self.residual(w0), rho1=self.residual(w1)
        )


def graph_coefficients(witness):
    first, second = witness["rho0"], witness["rho1"]
    f0, f1, h0, h1 = first["f"], second["f"], first["h"], second["h"]
    W = regular(f0 * f1.diff() - f0.diff() * f1, "graph_coefficients", "wronskian")
    return dict(wronskian=W, d=(f0 * h1 - f1 * h0) / W, e=(h0 * f1.diff() - h1 * f0.diff()) / W)


def graph_action(graph, x):
    return (graph["d"] * x).diff() - graph["e"] * x


def probe_record(ops, graph, j):
    x = Jet([Fraction(1, factorial(j)) if i == j else 0 for i in range(GRADE + 1)])
    pair = cutv([graph_action(graph, x), x], 10)
    q = cutv(ops.param(pair), 9)
    hq = cutv(ops.H(q), 7)
    khq = cutv(ops.K(hq), 5)
    c, cov, projected = ops.projection(khq)
    output = cutv(projected[:2], 1)
    value = (output[0] - graph_action(graph, output[1]))[0]
    return dict(
        j=j,
        graph_input=pair,
        q=q,
        Hq=hq,
        KHq=khq,
        CKHq=c.cut(4),
        correction_covector=cutv(cov, 3),
        projected_pair=output,
        value=wire(value),
    )


def replay(blocks):
    exact_object(blocks, BLOCKS)
    specs = read_specs(blocks["specs"])
    checked = 1

    def compare(key, result):
        nonlocal checked
        same(blocks[key], encode(result), key)
        checked += 1

    try:
        data = field(specs)
        compare("field_jets", data)
        ops = Operators(data)
        compare("matrices", ops.matrix_record())
        witnesses = ops.witness()
        compare("witness", witnesses)
        graph = graph_coefficients(witnesses)
        compare("graph", graph)
        probes = [probe_record(ops, graph, j) for j in range(ORDER + 1)]
        compare("probes", probes)
    except Singular as singular:
        require(all(blocks[k] is None for k in BLOCKS[checked:]), "Evidence beyond failed guard")
        return "singular_formal_specialization", singular.decision
    coefficients = [p["value"] for p in probes]
    index = next((j for j, v in enumerate(coefficients) if v != "0/1"), None)
    compare(
        "defect",
        dict(
            coefficients=coefficients,
            first_nonzero_index=index,
            first_nonzero_value=None if index is None else coefficients[index],
        ),
    )
    reason = "all_coefficients_zero_at_pair" if index is None else None
    return reason, dict(
        stage="defect_probes", operand="dense_vector", index=[], zero_value=None, failed_pivot_col=None
    )


def read_limited(path, limit):
    require(path.is_file() and not path.is_symlink(), "Expected regular evidence file")
    with path.open("rb") as stream:
        raw = stream.read(limit + 1)
    require(len(raw) <= limit, "Evidence file size limit")
    return raw


def check_progress(path, deciding, digest):
    raw = read_limited(path, LOG_MAX)
    stop = next(i for i, (p, _) in enumerate(PHASES) if p == deciding)
    reached = PHASES[: stop + 1] + PHASES[-1:]
    expected = iter((phase, unit, state) for phase, unit in reached for state in ("begin", "end"))
    last_elapsed = 0
    for line in raw.splitlines(keepends=True):
        require(len(line) <= LINE_MAX, "Oversized log line")
        if not line.startswith(b"::orx::"):
            continue
        require(line.startswith(b"::orx:: ") and line.endswith(b"\n"), "Malformed child event")
        want = next(expected, None)
        require(want is not None, "Extra child event")
        phase, unit, state = want
        final = phase == "final_export" and state == "end"
        event = json.loads(
            line[8:], object_pairs_hook=distinct, parse_constant=reject_number, parse_int=json_int
        )
        exact_object(
            event,
            {"phase", "unit", "state", "step", "of", "m", "elapsed_seconds"}
            | ({"output_sha256"} if final else set()),
        )
        for key, val in dict(phase=phase, unit=unit, state=state, step=int(state == "end"), of=1).items():
            same(event[key], val, key)
        elapsed = event["elapsed_seconds"]
        require(
            type(elapsed) in (int, float) and isfinite(elapsed) and elapsed >= last_elapsed,
            "Invalid child elapsed time",
        )
        last_elapsed = elapsed
        metrics = event["m"]
        require(type(metrics) is dict and all(type(v) is int for v in metrics.values()), "Invalid metrics")
        require(
            not (
                {"scientific_unresolved", "graph_nonidentity_certified", "scientific_invocations"}
                & metrics.keys()
            ),
            "Child acceptance headline",
        )
        if final:
            same(event["output_sha256"], digest, "final_export")
    require(next(expected, None) is None, "Missing child event")


def read_certificate(path, expected_hashes, progress_path, deadline):
    with bounded_replay(deadline):
        raw = read_limited(path, RAW_MAX)
        cert = parse_certificate(raw)
        pins = {k: v["sha256"] for k, v in DEPENDENCIES.items()}
        constants = dict(
            method_id=METHOD,
            point=POINT,
            jet_grade=GRADE,
            max_operator_order=ORDER,
            input_sha256=expected_hashes,
            dependency_sha256=pins,
            dependency_commits=dict.fromkeys(pins, BASE_COMMIT),
            scope=SCOPE,
        )
        exact_object(
            cert,
            set(constants)
            | {
                "status",
                "failure_mode",
                "graph_nonidentity_certified",
                "runtime",
                "controls",
                "decision",
                "evidence",
            },
        )
        for key, val in constants.items():
            same(cert[key], val, key)
        exact_object(cert["runtime"], ("python_version", "sympy_version"))
        require(
            re.fullmatch(r"3\.12\.[0-9]+", cert["runtime"]["python_version"])
            and cert["runtime"]["sympy_version"] == "1.14.0",
            "Runtime mismatch",
        )
        cases = [dict(name=name, passed=True) for name in CONTROL_NAMES]
        same(cert["controls"], dict(case_count=len(cases), cases=cases), "controls")
        reason, decision = replay(cert["evidence"])
        passed = reason is None
        status = "passed" if passed else "unresolved"
        same(cert["status"], status, "status")
        same(cert["failure_mode"], reason, "failure_mode")
        same(cert["graph_nonidentity_certified"], passed, "acceptance")
        same(cert["decision"], decision, "decision")
        digest = hashlib.sha256(raw).hexdigest()
        check_progress(progress_path, decision["stage"], digest)
        return (
            digest,
            status,
            dict(
                graph_nonidentity_certified=int(passed),
                scientific_unresolved=int(not passed),
                manufactured_case_count=len(cases),
            ),
        )


def config_contract():
    return dict(
        method_id=METHOD,
        point=POINT,
        jet_grade=GRADE,
        max_operator_order=ORDER,
        dependencies=DEPENDENCIES,
        python_version="3.12",
        sympy_version="1.14.0",
        launch_authorization=None,
        wall_seconds=WALL_SECONDS,
        child_deadline_seconds=CHILD_SECONDS,
        replay_seconds=REPLAY_SECONDS,
        replay_deadline_seconds=REPLAY_END,
        memory_bytes=MEMORY_BYTES,
        threads=1,
    )


def authorized_cutoff(config):
    """This revision has no trusted approved dispatch. Only synthetic tests replace this guard."""
    same(config, config_contract(), "config")
    raise PermissionError("No launch authorization in the frozen preparation config")


def committed_bytes(commit, relative, deadline):
    remaining = deadline - time.monotonic()
    require(remaining > 0, "Preflight deadline")
    return subprocess.check_output(
        ["git", "-C", str(SOURCE_REPOSITORY), "cat-file", "blob", f"{commit}:paper1/{relative}"],
        timeout=remaining,
    )


def prepare(out, record, start):
    commit = record["source_commit"]
    local = HERE.relative_to(ROOT)
    config_path = local / "run-config.json"
    deadline = start + CHILD_SECONDS
    raw = committed_bytes(commit, config_path, deadline)
    require(raw == (ROOT / config_path).read_bytes(), "Owning config differs from launch Git bytes")
    config = json.loads(raw, object_pairs_hook=distinct, parse_constant=reject_number)
    cutoff = authorized_cutoff(config)
    require(
        datetime.now(timezone.utc) + timedelta(seconds=max(0, start + WALL_SECONDS - time.monotonic()))
        < cutoff,
        "Approval window",
    )
    require(
        not sys.flags.optimize and os.environ.get("PYTHONOPTIMIZE") in (None, "", "0"), "Optimized Python"
    )
    paths = [local / n for n in SOURCE_NAMES] + [Path(v["path"]) for v in DEPENDENCIES.values()]
    hashes = record["source_sha256_before"] = {}
    for path in paths:
        blob = committed_bytes(commit, path, deadline)
        digest = hashlib.sha256(blob).hexdigest()
        snapshot((ROOT / path).read_bytes(), out / "sources" / path, digest)
        hashes[str(path)] = digest
    require(
        hashes[str(config_path)] == hashlib.sha256(raw).hexdigest(), "Config changed after authorization"
    )
    for binding in DEPENDENCIES.values():
        path = binding["path"]
        blob = committed_bytes(binding["commit"], path, deadline)
        require(
            hashlib.sha256(blob).hexdigest() == binding["sha256"] == hashes[path], "Historical pin mismatch"
        )
    frozen = out / "sources" / local
    checker = frozen / "check_graph_offcurve.py"
    (out / "outputs").mkdir()
    record.update(
        configuration=config,
        checker_input_sha256={
            **{k: v["sha256"] for k, v in DEPENDENCIES.items()},
            "config": hashes[str(config_path)],
            "checker": hashes[str(local / checker.name)],
        },
        child_cwd=str(out / "sources"),
        command=[
            "uv",
            "run",
            "--offline",
            "--isolated",
            "--no-project",
            "--python",
            "3.12",
            "--with",
            "sympy==1.14.0",
            "python",
            str(checker),
            "--config",
            str(frozen / "run-config.json"),
            "--output",
            str(out / "outputs"),
        ],
    )
    return cutoff


def check_hashes_after(out, record, errors):
    for base, field in ((ROOT, "source_sha256_after"), (out / "sources", "source_snapshot_sha256_after")):
        results = {}
        for key, expected in record["source_sha256_before"].items():
            path = base / key
            try:
                results[key] = sha(path)
                require(results[key] == expected, f"Hash changed: {path}")
            except Exception as error:
                errors.append({"action": "verify_hash", "path": str(path), "error": repr(error)})
        record[field] = results


def archive_log(stream, target, errors):
    """Retain exact child bytes. Forward only typed phase telemetry from the known child surface."""
    try:
        with stream, target:
            size = 0
            while True:
                line = stream.readline(LINE_MAX + 1)
                if not line:
                    break
                size += len(line)
                require(len(line) <= LINE_MAX and size <= LOG_MAX, "Child log cap")
                target.write(line)
                target.flush()
                if line.startswith(b"::orx:: "):
                    event = json.loads(line[8:], object_pairs_hook=distinct, parse_constant=reject_number)
                    require(
                        type(event) is dict
                        and (event.get("phase"), event.get("unit")) in PHASES
                        and event.get("state") in ("begin", "end"),
                        "Unexpected live child phase",
                    )
                    metrics = event.get("m")
                    require(
                        type(metrics) is dict
                        and all(type(v) is int for v in metrics.values())
                        and not (
                            {
                                "graph_nonidentity_certified",
                                "scientific_unresolved",
                                "scientific_invocations",
                                "manufactured_case_count",
                            }
                            & metrics.keys()
                        ),
                        "Unauthorized child headline",
                    )
                    exact_object(
                        event,
                        {"phase", "unit", "state", "step", "of", "m", "elapsed_seconds"}
                        | (
                            {"output_sha256"}
                            if event["phase"] == "final_export" and event["state"] == "end"
                            else set()
                        ),
                    )
                    write_console(line)
    except Exception as error:
        errors.append(repr(error))


def clean_group(process, events):
    try:
        initial = group_state(process.pid)
    except Exception as error:
        initial = {"status": "unknown", "error": repr(error)}
    events.append({"initial": initial})
    if initial["status"] != "empty":
        stop_group(process, events)
    process.wait(timeout=1)
    final = group_state(process.pid)
    require(initial["status"] == "empty" and final["status"] == "empty", "Child group required cleanup")
    return final


def supervise_child(out, record, env, cutoff, start, signals, samples):
    deadline = start + CHILD_SECONDS
    require(time.monotonic() < deadline and not signals, "Child preflight timed out or interrupted")
    remaining = max(0, start + WALL_SECONDS - time.monotonic())
    require(
        datetime.now(timezone.utc) + timedelta(seconds=remaining) < cutoff, "Insufficient approval window"
    )
    errors = record["relay_errors"]
    with (out / "verification.log").open("xb") as log:
        process = subprocess.Popen(
            record["command"],
            cwd=out / "sources",
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
        record.update(pid=process.pid, scientific_invocations=1)
        thread = threading.Thread(target=archive_log, args=(process.stdout, log, errors), daemon=True)
        started = False
        try:
            thread.start()
            started = True
            while process.poll() is None:
                left = deadline - time.monotonic()
                require(left > 0 and not signals and not errors, "Child budget, signal, or relay failure")
                rss = supervisor_rss() + sum(
                    m["rss_bytes"] for m in group_members(process.pid, min(left, 1))
                )
                samples.append(dict(seconds=time.monotonic() - start, rss_bytes=rss))
                require(rss <= MEMORY_BYTES, "Aggregate supervisor/child RSS limit")
                time.sleep(min(left, 0.1))
            require(time.monotonic() < deadline, "Scientific child deadline")
        finally:
            try:
                record["group_disposition"] = clean_group(process, record["cleanup_events"])
            except Exception as exc:
                record["cleanup_errors"].append(repr(exc))
                try:
                    record["group_disposition"] = group_state(process.pid)
                except Exception as probe_error:
                    record["group_disposition"] = {"status": "unknown", "error": repr(probe_error)}
            finally:
                if started:
                    thread.join(timeout=2)
                else:
                    process.stdout.close()
                record["relay_active_after_join"] = thread.is_alive()
                record["exit_code"] = process.poll()
                check_hashes_after(out, record, record["cleanup_errors"])
    require(
        record["exit_code"] == 0
        and record["group_disposition"]["status"] == "empty"
        and not record["cleanup_errors"]
        and not errors
        and not record["relay_active_after_join"]
        and not signals,
        "Child/cleanup/source verification failed",
    )


@contextmanager
def alarm_until(deadline):
    """Interrupt expensive JSON, gcd and replay work on the supervisor main thread."""

    def expired(signum, frame):
        raise TimeoutError("Supervisor deadline expired")

    remaining = deadline - time.monotonic()
    require(remaining > 0, "Deadline already expired")
    previous = signal.signal(signal.SIGALRM, expired)
    signal.setitimer(signal.ITIMER_REAL, remaining)
    try:
        yield
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)


def publish(out, record, samples, start, flags):
    deadline = start + WALL_SECONDS
    status = record["status"]
    require(time.monotonic() < deadline, "Total budget before publication")
    metrics = {"scientific_invocations": record["scientific_invocations"], **flags}
    record.update(
        metrics=metrics,
        elapsed_seconds=time.monotonic() - start,
        end_utc=datetime.now(timezone.utc).isoformat(),
        rss_sample_count=len(samples),
        sampled_max_rss_bytes=max((x["rss_bytes"] for x in samples), default=None),
    )
    save_json(out / "resource-samples.json", samples, deadline)
    save_json(out / "metrics.json", metrics, deadline)
    save_json(out / "execution.json", record, deadline)
    save_json(
        out / "terminal-evidence.json",
        dict(
            status=status,
            execution_sha256=sha(out / "execution.json"),
            metrics_sha256=sha(out / "metrics.json"),
        ),
        deadline,
    )
    if status in ("passed", "unresolved"):
        report(phase="complete", step=1, of=1, unit="certificate", m=metrics)
    else:
        report(m=metrics)


def main():
    start = time.monotonic()
    run_id, commit = os.environ.get("ORX_RUN_ID"), os.environ.get("ORX_COMMIT")
    require(
        run_id and Path(run_id).name == run_id and run_id not in (".", ".."),
        "Missing/invalid tracked run ID",
    )
    require(commit and re.fullmatch("[0-9a-f]{40}", commit), "Missing/invalid tracked revision")
    out = ROOT / "run-output" / run_id
    out.mkdir(parents=True, exist_ok=False)
    signals, samples = [], []
    handlers = {
        s: signal.signal(s, lambda signum, frame: signals.append(int(signum)))
        for s in (signal.SIGINT, signal.SIGTERM)
    }
    overrides = dict.fromkeys(
        (
            "OMP_NUM_THREADS",
            "OPENBLAS_NUM_THREADS",
            "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS",
            "BLIS_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS",
        ),
        "1",
    )
    overrides.update(PYTHONUNBUFFERED="1", PYTHONOPTIMIZE="0", PYTHONDONTWRITEBYTECODE="1")
    record = dict(
        run_id=run_id,
        source_commit=commit,
        source_repository=str(SOURCE_REPOSITORY),
        start_utc=datetime.now(timezone.utc).isoformat(),
        supervisor_python=sys.version,
        scientific_invocations=0,
        remote_jobs=0,
        GPU_jobs=0,
        status="failed",
        exit_code=None,
        stop_reason=None,
        supervisor_error=None,
        group_disposition={"status": "not_spawned"},
        cleanup_events=[],
        cleanup_errors=[],
        relay_errors=[],
        received_signals=signals,
        relay_active_after_join=False,
        environment_overrides=overrides,
        wall_seconds=WALL_SECONDS,
        child_deadline_seconds=CHILD_SECONDS,
        replay_seconds=REPLAY_SECONDS,
        replay_deadline_seconds=REPLAY_END,
        memory_bytes=MEMORY_BYTES,
        rss_measurement="sampled child process-group RSS plus peak supervisor RSS",
        terminal_commit_marker="terminal-evidence.json",
        cancellation_boundary="immediately before terminal evidence publication",
    )
    flags = {"graph_nonidentity_certified": 0}
    try:
        try:
            with alarm_until(start + CHILD_SECONDS):
                cutoff = prepare(out, record, start)
                save_json(out / "launch.json", record)
            report(phase="setup", step=1, of=1, unit="environment")
            supervise_child(out, record, {**os.environ, **overrides}, cutoff, start, signals, samples)
            deadline = min(time.monotonic() + REPLAY_SECONDS, start + REPLAY_END)
            with alarm_until(deadline):
                digest, status, verified = read_certificate(
                    out / CERTIFICATE, record["checker_input_sha256"], out / "verification.log", deadline
                )
                require(not signals, "Signal before terminal publication")
                record.update(certificate_sha256=digest, scientific_status=status, status=status)
                flags = verified
        except Exception as error:
            record.update(
                status="failed", stop_reason="Supervisor rejected operation", supervisor_error=repr(error)
            )
        if signals:
            flags = {"graph_nonidentity_certified": 0}
            record.update(status="failed", stop_reason="Supervisor received signal")
        record["received_signals"] = list(signals)
        if record["status"] == "failed":
            flags = {"graph_nonidentity_certified": 0}
        with alarm_until(start + WALL_SECONDS):
            publish(out, record, samples, start, flags)
        return int(record["status"] == "failed")
    finally:
        for signum, handler in handlers.items():
            signal.signal(signum, handler)


if __name__ == "__main__":
    sys.exit(main())
