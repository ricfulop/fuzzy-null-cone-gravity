"""Bounded compact-source residual check from the authenticated Paper I source snapshot."""

from pathlib import Path
from datetime import datetime, timezone, timedelta
from fractions import Fraction
from math import comb
from dataclasses import dataclass
import hashlib
import json
import os
import platform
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
CUTOFF = datetime.fromisoformat("2026-11-28T16:29:00+00:00")
CERTIFICATE = Path("outputs/compact-residual-certificate.json")
SOURCE_NAMES = ("run_bounded.py", "test_run_bounded.py", "run.sh", "check_compact_residual.py",
                "run-config.json", "view-config.json", "view.xml", "README.md")
METHOD = "n3_odd_compact_residual_point_v1"
BASE_COMMIT = "a15cfd87d6add0c71228e1d541e3b7a3a1ec7a79"
POINT = {"N": 3, "m": 0, "ell": 1, "r": "3/2", "epsilon": "1/100", "delta": "1/225", "a": "1/15"}
LIMITS = {"moment_terms": 24, "entry_rounding_bits": 128}
DEPENDENCIES = {
    "odd_helper": {
        "path": "verification/oblate_odd_lapse_sign_20261128/check_odd_lapse.py",
        "commit": BASE_COMMIT,
        "sha256": "ae6e806cfce2aaf0811b85b14929c3886f1cd74f752deface86c4fce0b9ed31f",
    },
    "shift_helper": {
        "path": "verification/oblate_shift_complement_20261128/check_shift_complement.py",
        "commit": BASE_COMMIT,
        "sha256": "d81ad66f224bec9d2301c749c9c2041f72664c159a89e4fb663b87e06caba4c3",
    },
    "odd_lapse_pass": {
        "path": "reports/oblate-odd-lapse-sign-pass-2026-11-28/README.md",
        "commit": BASE_COMMIT,
        "sha256": "a45ba434e17e275a0dfd97cc8cbefd5219b6665b7ccecf7d9a613a61333a4769",
    },
    "compact_source": {
        "path": "reports/oblate-compact-source-compatibility-preparation-2026-11-28/README.md",
        "commit": BASE_COMMIT,
        "sha256": "fe77943ac631124597fb53776e47f969d36a05f57d2f79c1255196e8c8d098e0",
    },
    "first_tangency": {
        "path": "reports/oblate-odd-dirichlet-first-tangency-preparation-2026-11-28/README.md",
        "commit": BASE_COMMIT,
        "sha256": "74edde7f50a9f0c7b5d6d295ff3a07b9bd7af84e02e90208f52c09f8daf85732",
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
            return {"status": "unknown", "probe": "EPERM", "error": repr(exc),
                    "ps_error": repr(error)}
        return {"status": "live" if members else "empty", "probe": "EPERM",
                "members": members, "error": repr(exc)}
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
            state = group_state(process.pid)
            if state["status"] == "empty" or time.monotonic() >= until:
                events.append({"after_signal": int(sig), **state})
                break
            time.sleep(0.05)
        if state["status"] == "empty":
            break


def save_json(path, data):
    temporary = path.with_suffix(".json.tmp")
    with temporary.open("x", encoding="utf-8") as stream:
        try:
            stream.write(json.dumps(data, indent=2, allow_nan=False) + "\n")
            stream.flush()
            os.fsync(stream.fileno())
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


def prepare(out, record):
    commit = record["source_commit"]
    resolved = subprocess.check_output(
        ["git", "-C", str(SOURCE_REPOSITORY), "rev-parse", commit + "^{commit}"], text=True).strip()
    require(resolved == commit, "Source commit did not resolve to its full immutable revision")
    sources = [HERE / name for name in SOURCE_NAMES] + [ROOT / d["path"] for d in DEPENDENCIES.values()]
    record["source_sha256_before"] = {}
    for path in sources:
        relative = path.relative_to(ROOT).as_posix()
        committed = subprocess.check_output(
            ["git", "-C", str(SOURCE_REPOSITORY), "show", f"{commit}:paper1/{relative}"])
        digest = hashlib.sha256(committed).hexdigest()
        snapshot(path.read_bytes(), out / "sources" / relative, digest)
        record["source_sha256_before"][relative] = digest

    frozen = out / "sources" / HERE.relative_to(ROOT)
    config_path = frozen / "run-config.json"
    config_bytes = config_path.read_bytes()
    config_sha = record["source_sha256_before"][(HERE / "run-config.json").relative_to(ROOT).as_posix()]
    require(hashlib.sha256(config_bytes).hexdigest() == config_sha, "Committed config snapshot changed")
    config = json.loads(config_bytes)
    for key, fixed in (("wall_seconds", WALL_SECONDS), ("memory_bytes", MEMORY_BYTES),
                       ("approval_cutoff_utc", CUTOFF.isoformat()), ("threads", 1),
                       ("python_version", "3.12"), ("sympy_version", "1.14.0")):
        require(type(config.get(key)) is type(fixed) and config[key] == fixed,
                f"Unexpected {key} in committed config")
    match_fields(config, {"method_id": METHOD, "point": POINT, "dependencies": DEPENDENCIES, **LIMITS})
    for binding in DEPENDENCIES.values():
        relative = binding["path"]
        revision = binding["commit"]
        pinned = subprocess.check_output(["git", "-C", str(SOURCE_REPOSITORY), "show",
                                              f"{revision}:paper1/{relative}"])
        require(hashlib.sha256(pinned).hexdigest() == binding["sha256"] ==
                    record["source_sha256_before"][relative], "Historical reference mismatch")
    checker = frozen / "check_compact_residual.py"
    hashes = {key: binding["sha256"] for key, binding in DEPENDENCIES.items()}
    record.update(configuration=config, checker_input_sha256=dict(hashes, config=config_sha,
                  checker=sha(checker)), child_cwd=str(out / "sources"))
    record["command"] = ["uv", "run", "--isolated", "--no-project", "--python", "3.12",
                         "--with", "sympy==1.14.0",
                         "python", str(checker), "--config", str(config_path),
                         "--output", str(out / CERTIFICATE)]


def check_hashes_after(out, record, errors):
    for base, field in ((ROOT, "source_sha256_after"),
                        (out / "sources", "source_snapshot_sha256_after")):
        results = {}
        for key, expected in record["source_sha256_before"].items():
            path = base / key
            try:
                results[key] = sha(path)
                require(results[key] == expected, f"Hash changed: {path}")
            except Exception as error:
                errors.append({"action": "verify_hash", "path": str(path), "error": repr(error)})
        record[field] = results

RATIONAL = re.compile(r"(?:0|-?[1-9][0-9]*)(?:/[1-9][0-9]*)?\Z")


def match_fields(actual, expected):
    """Require the stated values and JSON types, including nested boolean/integer distinctions."""
    require(isinstance(actual, dict), "Expected a JSON object")
    for key, value in expected.items():
        require(key in actual and json.dumps(actual[key], sort_keys=True) == json.dumps(value, sort_keys=True),
                f"Invalid or missing {key}")


def decimal_magnitude(digits):
    value = 0
    for offset in range(0, len(digits), 9):
        part = digits[offset:offset + 9]
        value = value * 10**len(part) + int(part)
    return value


def rational(text):
    require(type(text) is str and RATIONAL.fullmatch(text), "Invalid exact rational")
    num, sep, den = text.partition("/")
    value = decimal_magnitude(num.lstrip("-"))
    numerator = -value if num.startswith("-") else value
    denominator = decimal_magnitude(den) if sep else 1
    result = Fraction(numerator, denominator)
    require(not sep or (denominator > 1 and result.denominator == denominator), "Noncanonical rational")
    return result


def reject_literal(value):
    raise ValueError("Non-exact JSON number")


def unique_fields(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "Duplicate JSON key")
    return obj


CONTROL_NAMES = (
    "covariant_conformal_curvature", "covariant_gauge_curvature", "density_and_mixed_factor",
    "coframe_and_fixed_epsilon_derivative", "gram_jet_and_leading_anchors", "validated_solve_defects",
    "residual_sign_and_straddle", "moment_grid_and_large_rational",
)
LABELS = ["lambda1", "X1", "V_polar1", "scaled_b1", "scaled_W_polar1", "C"]
SCOPE = {"odd_sector_only": True, "single_point_only": True, "automatic_compatibility_established": False,
         "invariant_domain_established": False, "physical_inverse_norm_bound_established": False,
         "final_Dirac_classification_established": False, "physical_DOF_count_established": False}
WEIGHTS = ("lambda_value", "lambda_slope", "V_value", "V_slope")
EVIDENCE_KEYS = ("specs", "moments", "angular", "preconditioner", "solve_p", "solve_p_delta",
                 "schur", "amplitudes", "result")
DELTA = Fraction(1, 225)
RADIUS = Fraction(3, 2)
EPSILON = Fraction(1, 100)
GRID = 2**128


@dataclass(frozen=True)
class Interval:
    lo: Fraction
    hi: Fraction

    def __post_init__(self):
        require(self.lo <= self.hi, "Reversed interval")

    def __add__(self, other):
        other = as_interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = as_interval(other)
        products = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def reciprocal(self):
        require(self.hi < 0 or self.lo > 0, "Interval denominator contains zero")
        return Interval(Fraction(1, self.hi), Fraction(1, self.lo))

    def midpoint(self):
        return (self.lo + self.hi) / 2

    def sup_abs(self):
        return max(abs(self.lo), abs(self.hi))

    def rounded(self):
        return Interval(Fraction(self.lo * GRID // 1, GRID), Fraction(-(-self.hi * GRID // 1), GRID))


def as_interval(value):
    if isinstance(value, Interval):
        return value
    return Interval(Fraction(value), Fraction(value))


def interval(value):
    require(type(value) is list and len(value) == 2, "Expected interval")
    return Interval(rational(value[0]), rational(value[1]))


def keys(value, names):
    require(type(value) is dict and set(value) == set(names), "Unexpected or missing object fields")


def replay_match(record, expected):
    """Compare a serialized subtree against exact, independently assembled values."""
    if isinstance(expected, Interval):
        require(interval(record) == expected, "Interval replay mismatch")
    elif isinstance(expected, Fraction):
        require(rational(record) == expected, "Rational replay mismatch")
    elif isinstance(expected, dict):
        keys(record, expected)
        for key, value in expected.items():
            replay_match(record[key], value)
    elif isinstance(expected, list):
        require(type(record) is list and len(record) == len(expected), "Array size mismatch")
        for item, value in zip(record, expected):
            replay_match(item, value)
    else:
        require(type(record) is type(expected) and record == expected, "Field mismatch")


def index_pair(row):
    pair = (row["n"], row["k"])
    require(all(type(i) is int and i >= 0 for i in pair), "Invalid moment indices")
    return pair


def polynomial(coefficients):
    require(type(coefficients) is list and coefficients, "Missing polynomial coefficients")
    value = slope = Fraction(0)
    for text in coefficients:
        slope = DELTA*slope + value
        value = DELTA*value + rational(text)
    return value, slope


def parse_terms(records, needed, with_jet=False):
    require(type(records) is list, "Expected term list")
    terms = []
    for term in records:
        keys(term, ("n", "k", "numerator", "denominator") if with_jet else ("n", "k", "coefficient"))
        n, k = index_pair(term)
        needed.add((n, k))
        if with_jet:
            numerator, d_num = polynomial(term["numerator"])
            denominator, d_den = polynomial(term["denominator"])
            require(denominator != 0, "Gram coefficient pole at the fixed point")
            value = numerator / denominator
            slope = (d_num - value*d_den) / denominator
            if k:
                needed.add((n+1, k+1))
        else:
            value, slope = rational(term["coefficient"]), Fraction(0)
        terms.append((n, k, value, slope))
    return terms


def parse_specs(specs):
    keys(specs, ("gram", "curvature", "beta"))
    needed = set()
    gram = specs["gram"]
    require(type(gram) is list and len(gram) == 21, "Missing Gram specifications")
    gram_terms = {}
    for row in gram:
        keys(row, ("row", "column", "terms"))
    positions = [(i,j) for i in range(6) for j in range(i,6)]
    for row, (i,j) in zip(gram, positions):
        match_fields(row, {"row": i, "column": j})
        gram_terms[i,j] = parse_terms(row["terms"], needed, with_jet=True)
    rows = specs["curvature"]
    require(type(rows) is list and len(rows) == len(LABELS), "Missing curvature weights")
    weights = []
    for row, label in zip(rows, LABELS):
        keys(row, ("label", *WEIGHTS))
        match_fields(row, {"label": label})
        weights.append({name: parse_terms(row[name], needed) for name in WEIGHTS})
    keys(specs["beta"], ("lambda", "V"))
    beta = {name: parse_terms(terms, needed) for name, terms in specs["beta"].items()}
    return gram_terms, weights, beta, sorted(needed)


def stored_moments(records, needed):
    require(type(records) is list and len(records) == len(needed), "Incomplete moment table")
    table = {}
    for row, (n,k) in zip(records, needed):
        keys(row, ("n", "k", "interval"))
        require(index_pair(row) == (n,k), "Incorrect moment index or order")
        enclosure = interval(row["interval"])
        if k:
            terms = [Fraction((-1)**j * comb(k+j-1,j), 2*n+2*j+1) * DELTA**j
                     for j in range(LIMITS["moment_terms"]+1)]
            lower = sum(terms[:-1])
            expected = Interval(lower, lower+terms[-1])
        else:
            expected = as_interval(Fraction(1, 2*n+1))
        require(enclosure == expected, "Stored finite moment bracket mismatch")
        table[n,k] = enclosure
    return table


def replay_angular(gram_terms, weights, beta_terms, moments):
    def integrate(terms):
        return sum((value*moments[n,k] for n,k,value,_ in terms), as_interval(0)).rounded()

    gram = [[None]*6 for _ in range(6)]
    jet = [[None]*6 for _ in range(6)]
    for (i,j), terms in gram_terms.items():
        gram[i][j] = gram[j][i] = integrate(terms)
        total = as_interval(0)
        for n,k,value,slope in terms:
            total += slope*moments[n,k]
            if k:
                total -= k*value*moments[n+1,k+1]
        jet[i][j] = jet[j][i] = total.rounded()
    curvature = [dict(label=label, **{name: integrate(row[name]) for name in WEIGHTS})
                 for row, label in zip(weights, LABELS)]
    return {"gram": gram, "gram_delta": jet, "curvature": curvature,
            "beta": {name: integrate(terms) for name, terms in beta_terms.items()}}


def dot(left, right):
    return sum((x*y for x,y in zip(left, right)), Fraction(0))


def matvec(matrix, vector):
    return [dot(row, vector) for row in matrix]


def invertible(matrix):
    rows = [row[:] for row in matrix]
    for j in range(len(rows)):
        pivot = next((i for i in range(j,len(rows)) if rows[i][j]), None)
        if pivot is None:
            return False
        rows[j], rows[pivot] = rows[pivot], rows[j]
        for i in range(j+1,len(rows)):
            factor = rows[i][j] / rows[j][j]
            rows[i] = [x-factor*y for x,y in zip(rows[i], rows[j])]
    return True


def preconditioner(record, gram):
    keys(record, ("Q", "Q_inverse", "row_sum_bounds", "eta"))
    q = [[x.midpoint() for x in row] for row in gram]
    replay_match(record["Q"], q)
    if record["Q_inverse"] is None:
        require(not invertible(q), "False singular midpoint")
        match_fields(record, {"row_sum_bounds": None, "eta": None})
        return None, None
    raw = record["Q_inverse"]
    require(type(raw) is list and len(raw) == 5 and all(type(row) is list and len(row) == 5
            for row in raw), "Invalid inverse dimensions")
    inv = [[rational(x) for x in row] for row in raw]
    identity = [[int(i==j) for j in range(5)] for i in range(5)]
    for left, right in ((q,inv), (inv,q)):
        require([[dot(row,col) for col in zip(*right)] for row in left] == identity,
                "Invalid midpoint inverse product")
    bounds = [sum((identity[i][j]-dot(row,col)).sup_abs() for j,col in enumerate(zip(*gram)))
              for i,row in enumerate(inv)]
    eta = max(bounds)
    replay_match(record["row_sum_bounds"], bounds)
    replay_match(record["eta"], eta)
    return inv, eta


def validate_solve(record, rhs, gram, inv, eta):
    center = matvec(inv, [v.midpoint() for v in rhs])
    residual = [b-v for b,v in zip(rhs, matvec(gram, center))]
    defect = matvec(inv, residual)
    radius = max(v.sup_abs() for v in defect) / (1-eta)
    error = Interval(-radius,radius)
    solution = [(v+error).rounded() for v in center]
    replay_match(record, {"rhs": rhs, "center": center, "residual": residual,
                          "preconditioned_residual": defect, "correction_radius": radius,
                          "solution": solution})
    return solution


def replay_point(data):
    """Check the stored finite moment brackets and each downstream enclosure."""
    keys(data, EVIDENCE_KEYS)

    def unresolved(reason, last):
        for key in EVIDENCE_KEYS[EVIDENCE_KEYS.index(last)+1:]:
            require(data[key] is None, "Unexpected evidence after unresolved stage")
        return reason, None

    gram_terms, weights, beta_terms, needed = parse_specs(data["specs"])
    if any(k*DELTA >= 1 for _,k in needed):
        return unresolved("moment_tail_inconclusive", "specs")
    moments = stored_moments(data["moments"], needed)
    angular = replay_angular(gram_terms, weights, beta_terms, moments)
    replay_match(data["angular"], angular)
    beta = angular["beta"]
    if beta["V"].lo <= 0:
        return unresolved("beta_V_unseparated", "angular")

    gram6, jet6 = angular["gram"], angular["gram_delta"]
    gram = [row[:5] for row in gram6[:5]]
    jet = [row[:5] for row in jet6[:5]]
    h = [row[5] for row in gram6[:5]]
    dh = [row[5] for row in jet6[:5]]
    inv, eta = preconditioner(data["preconditioner"], gram)
    if inv is None:
        return unresolved("singular_midpoint", "preconditioner")
    if eta >= 1:
        return unresolved("neumann_bound_not_strict", "preconditioner")

    p = validate_solve(data["solve_p"], h, gram, inv, eta)
    rhs = [(v-product).rounded() for v,product in zip(dh, matvec(jet,p))]
    dp = validate_solve(data["solve_p_delta"], rhs, gram, inv, eta)
    g = (gram6[5][5]-dot(h,p)).rounded()
    dg = (jet6[5][5]-2*dot(dh,p)+dot(p,matvec(jet,p))).rounded()
    replay_match(data["schur"], {"g": g, "g_delta": dg})
    if g.lo <= 0 <= g.hi:
        return unresolved("schur_denominator_unseparated", "schur")
    require(g.hi < 0, "Positive Schur enclosure contradicts authenticated odd-lapse sign")

    v = [-entry for entry in p] + [as_interval(1)]
    dv = [-entry for entry in dp] + [as_interval(0)]
    inverse_g = g.reciprocal()
    scale = (4/EPSILON)*inverse_g
    values = [(scale*x).rounded() for x in v]
    slopes = [((-2*DELTA/RADIUS)*scale*(dx-x*dg*inverse_g)).rounded() for x,dx in zip(v,dv)]
    replay_match(data["amplitudes"], {"value": values, "radial_derivative": slopes})
    result = {"beta_lambda": beta["lambda"], "beta_V": beta["V"]}
    for name in ("lambda", "V"):
        total = as_interval(0)
        for row,value,slope in zip(angular["curvature"], values, slopes):
            total += row[name+"_value"]*value + row[name+"_slope"]*slope
        result["w_"+name] = total.rounded()
    delta = (beta["V"]*result["w_lambda"] - beta["lambda"]*result["w_V"]).rounded()
    result["delta_lambda"] = delta
    replay_match(data["result"], result)
    if delta.lo <= 0 <= delta.hi:
        return unresolved("delta_lambda_unseparated", "result")
    return None, (1 if delta.lo > 0 else -1)


def read_certificate(path, expected_hashes):
    raw = path.read_bytes()
    cert = json.loads(raw, parse_float=reject_literal, parse_constant=reject_literal, object_pairs_hook=unique_fields)
    constants = {"method_id": METHOD, "point": POINT, **LIMITS, "dependencies": DEPENDENCIES,
                 "labels": LABELS, "scope": SCOPE, "input_sha256": expected_hashes}
    keys(cert, (*constants, "runtime", "manufactured_controls", "evidence", "status", "failure_mode",
                "point_residual_nonzero_certified", "delta_lambda_sign"))
    match_fields(cert, constants)
    runtime = cert["runtime"]
    keys(runtime, ("python_version", "sys_version", "python_executable", "python_version_info", "sympy_version"))
    version = re.fullmatch(r"3\.12\.([0-9]+)", runtime["python_version"])
    require(version and type(runtime["sys_version"]) is str and
            runtime["sys_version"].split()[:1] == [runtime["python_version"]] and
            type(runtime["python_executable"]) is str and Path(runtime["python_executable"]).is_absolute(),
            "Invalid Python runtime")
    match_fields(runtime, {"sympy_version": "1.14.0", "python_version_info": {
        "major": 3, "minor": 12, "micro": int(version[1])}})
    cases = [{"name": name, "passed": True} for name in CONTROL_NAMES]
    replay_match(cert["manufactured_controls"], {"case_count": len(cases), "cases": cases})
    failure, sign = replay_point(cert["evidence"])
    passed = failure is None
    status = "passed" if passed else "unresolved"
    match_fields(cert, {"status": status, "failure_mode": failure, "point_residual_nonzero_certified": passed,
                        "delta_lambda_sign": sign})
    metrics = {"point_residual_nonzero_certified": int(passed), "scientific_unresolved": int(not passed),
               "manufactured_case_count": len(cases)}
    if passed:
        metrics["delta_lambda_sign"] = sign
    return hashlib.sha256(raw).hexdigest(), status, metrics


def fallback_metrics(record):
    return {"point_residual_nonzero_certified": 0, "scientific_invocations": record["scientific_invocations"]}


def publish_metrics(metrics):
    numeric = {key: value for key, value in metrics.items() if value is not None}
    if metrics.get("scientific_unresolved") or metrics["point_residual_nonzero_certified"]:
        report(phase="complete", step=1, of=1, unit="certificate", m=numeric)
    else:
        report(m=numeric)


def main():
    run_id = os.environ.get("ORX_RUN_ID")
    commit = os.environ.get("ORX_COMMIT")
    require(run_id and Path(run_id).name == run_id and run_id not in (".", ".."), "Missing or invalid run ID")
    require(commit and re.fullmatch("[0-9a-f]{40}", commit), "Missing or invalid full source commit")
    out = ROOT / "run-output" / run_id
    out.mkdir(parents=True, exist_ok=False)
    overrides = {"PYTHONUNBUFFERED": "1", "PYTHONOPTIMIZE": "0", "PYTHONDONTWRITEBYTECODE": "1",
                 "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
                 "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1", "BLIS_NUM_THREADS": "1",
                 "VECLIB_MAXIMUM_THREADS": "1"}
    record = {"run_id": run_id, "source_commit": commit, "source_repository": str(SOURCE_REPOSITORY),
              "wall_seconds": WALL_SECONDS, "memory_bytes": MEMORY_BYTES, "approval_cutoff_utc": CUTOFF.isoformat(),
              "environment_overrides": overrides, "supervisor_python": sys.version,
              "scientific_invocations": 0, "remote_jobs": 0, "GPU_jobs": 0,
              "rss_measurement": "sampled child process-group RSS; not a hard OS cap",
              "start_utc": datetime.now(timezone.utc).isoformat()}
    try:
        require(not sys.flags.optimize and os.environ.get("PYTHONOPTIMIZE") in (None, "", "0"),
                "Optimized Python would disable scientific assertions")
        require(datetime.now(timezone.utc) + timedelta(seconds=WALL_SECONDS + 10) < CUTOFF,
                "The bounded invocation would exceed the approval cutoff")
        record["platform"] = platform.platform()
        prepare(out, record)
        save_json(out / "launch.json", record)
    except Exception as error:
        metrics = fallback_metrics(record)
        record.update(status="failed", stop_reason="preflight failed", supervisor_error=repr(error),
                      exit_code=None, group_disposition={"status": "not_spawned"},
                      end_utc=datetime.now(timezone.utc).isoformat(), metrics=metrics)
        save_json(out / "execution.json", record)
        save_json(out / "resource-samples.json", [])
        save_json(out / "metrics.json", metrics)
        publish_metrics(metrics)
        return 1
    report(phase="setup", step=1, of=1, unit="environment")
    return supervise(out, record, {**os.environ, **overrides}, CUTOFF)


def supervise(out, record, env, cutoff):
    start = time.monotonic()
    samples = []
    process = None
    thread = None
    relay_started = False
    relay_active = False
    log = None
    stop_reason = None
    relay_errors = []
    received_signals = []
    cleanup_events = []
    cleanup_errors = []
    supervisor_error = None
    disposition = {"status": "not_spawned"}
    old_handlers = {}
    accepting_cancellation = True

    def interrupted(signum, frame):
        if accepting_cancellation:
            received_signals.append(int(signum))

    def relay():
        try:
            with log, process.stdout:
                for line in iter(process.stdout.readline, b""):
                    log.write(line)
                    log.flush()
                    write_console(line)  # A stalled live console cannot stop archival drain.
        except Exception as error:
            relay_errors.append(repr(error))

    try:
        for sig in (signal.SIGTERM, signal.SIGINT):
            old_handlers[sig] = signal.signal(sig, interrupted)
        log = (out / "verification.log").open("xb")
        if datetime.now(timezone.utc) + timedelta(seconds=record["wall_seconds"] + 10) >= cutoff:
            raise RuntimeError("Setup consumed the approved invocation window")
        if received_signals:
            raise InterruptedError("Supervisor signalled before spawning")
        process = subprocess.Popen(record["command"], cwd=out / "sources", env=env, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, start_new_session=True)
        record.update(scientific_invocations=1, pid=process.pid)
        if received_signals:
            stop_reason = "supervisor received signal"
        thread = threading.Thread(target=relay, daemon=True)
        thread.start()
        relay_started = True
        while not stop_reason and process.poll() is None:
            elapsed = time.monotonic() - start
            remaining = record["wall_seconds"] - elapsed
            if remaining <= 0:
                stop_reason = "wall budget reached"
                break
            rss = sum(member["rss_bytes"] for member in
                      group_members(process.pid, timeout=min(1, remaining)))
            samples.append({"seconds": round(elapsed, 3), "rss_bytes": rss})
            if time.monotonic() - start >= record["wall_seconds"]:
                stop_reason = "wall budget reached"
            elif rss > record["memory_bytes"]:
                stop_reason = "sampled process-group RSS exceeded threshold"
            elif relay_errors:
                stop_reason = "log relay failed"
            elif received_signals:
                stop_reason = "supervisor received signal"
            else:
                time.sleep(0.25)
        if stop_reason is None and time.monotonic() - start >= record["wall_seconds"]:
            stop_reason = "wall budget reached"
    except Exception as error:
        supervisor_error = repr(error)
        stop_reason = stop_reason or "supervisor exception"
    finally:
        if process is not None:
            disposition = {"status": "unknown"}
            try:
                initial = group_state(process.pid)
            except Exception as error:
                initial = {"status": "unknown"}
                cleanup_errors.append({"action": "initial_probe", "error": repr(error)})
            cleanup_events.append({"action": "initial_probe", **initial})
            if initial["status"] != "empty":
                stop_reason = stop_reason or "child group required cleanup"
                try:
                    stop_group(process, cleanup_events)
                except Exception as error:
                    cleanup_errors.append({"action": "terminate_group", "error": repr(error)})
            try:
                process.wait(timeout=0.5)
            except Exception as error:
                cleanup_errors.append({"action": "wait_child", "error": repr(error)})
            try:
                disposition = group_state(process.pid)
            except Exception as error:
                cleanup_errors.append({"action": "final_probe", "error": repr(error)})
            if disposition["status"] != "empty":
                stop_reason = stop_reason or "child group " + disposition["status"]

        try:
            if relay_started:
                thread.join(timeout=2)
                relay_active = thread.is_alive()
                if relay_active:
                    stop_reason = stop_reason or "log relay remained active after group cleanup"
            else:
                if log is not None:
                    log.close()
                if process is not None:
                    process.stdout.close()
        except Exception as error:
            cleanup_errors.append({"action": "finish_relay", "error": repr(error)})

        try:
            check_hashes_after(out, record, cleanup_errors)
        except Exception as error:
            cleanup_errors.append({"action": "verify_hashes", "error": repr(error)})
        if cleanup_errors:
            stop_reason = stop_reason or "supervisor cleanup failed"
        if relay_errors:
            stop_reason = stop_reason or "log relay failed"
        try:
            save_json(out / "resource-samples.json", samples)
        except Exception as error:
            cleanup_errors.append({"action": "save_samples", "error": repr(error)})
            stop_reason = stop_reason or "resource evidence write failed"
        finally:
            try:
                if received_signals:
                    stop_reason = stop_reason or "supervisor received signal"
                exit_code = None if process is None else process.returncode
                success = (exit_code == 0 and stop_reason is None and disposition["status"] == "empty")
                metrics = fallback_metrics(record)
                if success:
                    try:
                        digest, status, flags = read_certificate(out / CERTIFICATE, record["checker_input_sha256"])
                        record.update(certificate_sha256=digest, scientific_status=status)
                        metrics.update(flags)
                    except Exception as error:
                        success = False
                        stop_reason = "terminal certificate validation failed"
                        record["certificate_error"] = repr(error)
                # Freeze cancellation before publishing any terminal evidence.
                # A later signal is outside this documented terminal decision.
                accepting_cancellation = False
                terminal_signals = list(received_signals)
                if terminal_signals:
                    success = False
                    stop_reason = stop_reason or "supervisor received signal"
                    metrics = fallback_metrics(record)
                try:
                    save_json(out / "metrics.json", metrics)
                except Exception as error:
                    success = False
                    stop_reason = stop_reason or "metrics evidence write failed"
                    cleanup_errors.append({"action": "save_metrics", "error": repr(error)})
                    metrics = fallback_metrics(record)
                record.update({"status": record["scientific_status"] if success else "failed", "exit_code": exit_code,
                               "elapsed_seconds": time.monotonic() - start,
                               "end_utc": datetime.now(timezone.utc).isoformat(),
                               "stop_reason": stop_reason, "supervisor_error": supervisor_error,
                               "group_disposition": disposition, "cleanup_events": cleanup_events,
                               "cleanup_errors": cleanup_errors, "relay_errors": relay_errors,
                               "relay_active_after_join": relay_active,
                               "received_signals": terminal_signals, "metrics": metrics,
                               "cancellation_boundary": "before terminal evidence publication",
                               "terminal_commit_marker": "terminal-evidence.json",
                               "rss_sample_count": len(samples),
                               "sampled_max_rss_bytes": max((p["rss_bytes"] for p in samples), default=None)})
                save_json(out / "execution.json", record)
                if (out / "metrics.json").exists():
                    # Standalone metrics are provisional until this last marker
                    # authenticates both terminal files. No pass is emitted sooner.
                    save_json(out / "terminal-evidence.json", {
                        "status": record["status"],
                        "execution_sha256": sha(out / "execution.json"),
                        "metrics_sha256": sha(out / "metrics.json"),
                    })
            finally:
                for sig, handler in old_handlers.items():
                    signal.signal(sig, handler)
    if not relay_active:
        publish_metrics(metrics)
        write_console("Saved execution evidence: " + str(out) + "\n")
    return 0 if success else 1


if __name__ == "__main__":
    sys.exit(main())
