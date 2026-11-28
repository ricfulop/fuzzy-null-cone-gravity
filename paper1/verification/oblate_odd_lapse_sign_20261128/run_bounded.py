"""Bounded odd-lapse sign checks from the authenticated Paper I source snapshot."""

from pathlib import Path
from datetime import datetime, timezone, timedelta
from fractions import Fraction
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
CERTIFICATE = Path("outputs/odd-lapse-certificate.json")
SOURCE_NAMES = ("run_bounded.py", "test_run_bounded.py", "run.sh", "check_odd_lapse.py",
                "run-config.json", "view-config.json", "view.xml", "README.md")
METHOD = "n3_odd_lapse_gram_inertia_v1"
BASE_COMMIT = "73b3f744fffb5d978cee5b641dac3388a73705e0"
HELPER_COMMIT = "a4fc1ecaf90ad73a1d93ed052c9f935c41c473ff"
LIMITS = {"max_cells": 256, "max_depth": 16, "moment_terms": 24}
DEPENDENCIES = {
    "shift_helper": {
        "path": "verification/oblate_shift_complement_20261128/check_shift_complement.py",
        "commit": HELPER_COMMIT,
        "sha256": "d81ad66f224bec9d2301c749c9c2041f72664c159a89e4fb663b87e06caba4c3",
    },
    "spatial_gram_W": {
        "path": "reports/oblate-spatial-gram-regularity-2026-11-28/README.md",
        "commit": BASE_COMMIT,
        "sha256": "3a8a6750d998f08727c77d85cc21345c8df6be86369299b158311b35f29f9450",
    },
    "shift_complement_A_R": {
        "path": "reports/oblate-shift-complement-pass-2026-11-28/README.md",
        "commit": BASE_COMMIT,
        "sha256": "870463e76de3fff5b9833582d73cad1d17b51c2bad716028484df1494d366d44",
    },
    "lapse_leading": {
        "path": "reports/oblate-lapse-consistency-2026-11-27/lapse-leading.json",
        "commit": BASE_COMMIT,
        "sha256": "cfe77bfe504506c8198ff977689cb7c253de644a9fd58e5408a1f4a61e86359e",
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
    match_fields(config, {"method_id": METHOD, "dependencies": DEPENDENCIES, **LIMITS})
    for binding in DEPENDENCIES.values():
        relative = binding["path"]
        for revision in {binding["commit"], BASE_COMMIT}:
            pinned = subprocess.check_output(["git", "-C", str(SOURCE_REPOSITORY), "show",
                                              f"{revision}:paper1/{relative}"])
            require(hashlib.sha256(pinned).hexdigest() == binding["sha256"] ==
                    record["source_sha256_before"][relative], "Historical reference mismatch")
    checker = frozen / "check_odd_lapse.py"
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


def interval(record):
    require(type(record) is list and len(record) == 2, "Expected two rational endpoints")
    return tuple(map(rational, record))


CONTROL_NAMES = (
    "hessian_cartesian_affine_zero", "hessian_profile_factor_and_radial_scaling",
    "five_column_reference_and_scaled_extra", "mixed_gram_anchors",
    "leading_schur_minus_64_over_525", "rational_inertia_congruence",
    "neumann_negative_controls", "moment_and_large_rational_controls",
)
UNRESOLVED = {"singular_midpoint", "neumann_bound_not_strict", "cell_budget_exhausted",
              "moment_tail_inconclusive", "scalar_denominator_cell_inconclusive"}
SHELL = ["1/20", "1/10"]
SCOPE = {"odd_sector_only": True, "original_endpoint_traces_established": False,
         "common_invariant_domain_established": False, "final_Dirac_classification_established": False,
         "physical_DOF_count_established": False, "physical_inverse_norm_bound_established": False}


def matrix(entries, size, parse=rational):
    require(type(entries) is list and len(entries) == size, "Invalid matrix height")
    rows = []
    for row in entries:
        require(type(row) is list and len(row) == size, "Invalid matrix width")
        rows.append([parse(entry) for entry in row])
    return rows


def product(left, right):
    cols = list(zip(*right))
    return [[sum(a*b for a, b in zip(row, col)) for col in cols] for row in left]


def symmetric(rows):
    return all(rows[i][j] == rows[j][i] for i in range(len(rows)) for j in range(i))


def check_gram(gram, size):
    match_fields(gram, {"q_inverse_reconstruction_zero": True})
    intervals = matrix(gram["entry_intervals"], size, interval)
    q = matrix(gram["Q"], size)
    inv = matrix(gram["Q_inverse"], size)
    require(symmetric(intervals) and symmetric(q) and symmetric(inv), "Asymmetric Gram evidence")
    radii = []
    for i, row in enumerate(intervals):
        radius_sum = Fraction()
        for j, (lo, hi) in enumerate(row):
            require(lo <= hi and all((1 << 80) % v.denominator == 0 for v in (lo, hi)),
                    "Invalid rounded interval")
            require(q[i][j] == (hi + lo)/2, "Inconsistent Gram midpoint")
            radius_sum += (hi - lo)/2
        radii.append(radius_sum)
    identity = [[int(i == j) for j in range(size)] for i in range(size)]
    # Both factors are symmetric, so transposing this identity also verifies inv * q.
    require(product(q, inv) == identity, "Invalid exact inverse")
    # I - inv * Q = 0. The total interval radius in row i is the
    # sum of |inv[i,k]| times the total entry radius in row k.
    bounds = [sum(abs(a)*b for a, b in zip(row, radii)) for row in inv]
    exported = gram["row_sum_bounds"]
    require(type(exported) is list and list(map(rational, exported)) == bounds, "Invalid residual row bounds")
    require(max(bounds) == rational(gram["strict_infinity_bound"]) < 1, "Residual norm is not strict")
    return q, intervals


def nonsingular(square):
    rows = [row[:] for row in square]
    for i in range(len(rows)):
        pivot = next((j for j in range(i, len(rows)) if rows[j][i]), None)
        if pivot is None:
            return False
        rows[pivot], rows[i] = rows[i], rows[pivot]
        for j in range(i + 1, len(rows)):
            scale = rows[j][i] / rows[i][i]
            rows[j] = [x - scale*y for x, y in zip(rows[j], rows[i])]
    return True


def check_anchor(record, q):
    size = len(q)
    transform = matrix(record["transform"], size)
    diagonal = matrix(record["block_diagonal"], size)
    require(nonsingular(transform) and product(list(zip(*transform)), product(q, transform)) == diagonal,
            "Invalid inertia congruence")
    pivots = record["pivot_sizes"]
    require(type(pivots) is list and all(type(n) is int and n in (1, 2) for n in pivots)
            and sum(pivots) == size, "Invalid pivot partition")
    positive = negative = i = 0
    for n in pivots:
        for row in diagonal[i:i+n]:
            require(not any(row[:i] + row[i+n:]), "Off-block entries in inertia anchor")
        a = diagonal[i][i]
        if n == 1:
            require(a != 0, "Zero inertia pivot")
            positive += int(a > 0)
            negative += int(a < 0)
        else:
            b, c = diagonal[i][i+1], diagonal[i+1][i+1]
            det = a*c - b*b
            require(det != 0, "Singular inertia block")
            if det < 0:
                positive += 1
                negative += 1
            elif a > 0:
                positive += 2
            else:
                negative += 2
        i += n
    match_fields(record, {"congruence_verified": True, "positive": positive, "negative": negative, "zero": 0})
    return positive, negative


def check_specs(entries):
    indices = [(i, j) for i in range(6) for j in range(i, 6)]
    require(type(entries) is list and len(entries) == len(indices), "Incomplete entry specifications")
    for entry, (i, j) in zip(entries, indices):
        match_fields(entry, {"row": i, "column": j})
        require(type(entry["terms"]) is list, "Invalid moment terms")
        for term in entry["terms"]:
            require(type(term["n"]) is int and term["n"] >= 0 and
                    type(term["k"]) is int and 0 <= term["k"] < 100, "Invalid moment indices")
            for key in ("numerator", "denominator"):
                coeffs = term[key]
                require(type(coeffs) is list and coeffs, "Missing polynomial coefficients")
                values = list(map(rational, coeffs))
                if key == "denominator":
                    require(any(values), "Identically zero entry denominator")


def check_cover(cover, passed):
    cells = cover["cells"]
    require(type(cells) is list and len(cells) <= LIMITS["max_cells"], "Invalid number of cover cells")
    match_fields(cover, {"complete": passed, "cell_count": len(cells)})
    start, end = map(rational, SHELL)
    cursor = start
    first = None
    for i, cell in enumerate(cells):
        match_fields(cell, {"cell_index": i})
        lo, hi = interval(cell["a_interval"])
        depth = cell["depth"]
        require(type(depth) is int and 0 <= depth <= LIMITS["max_depth"] and lo == cursor and
                lo < hi <= end and hi-lo == (end-start)/2**depth and ((lo-start)/(hi-lo)).denominator == 1,
                "Invalid dyadic shell prefix")
        require(interval(cell["delta_interval"]) == (lo**2, hi**2), "Wrong squared endpoints")
        q5, entries5 = check_gram(cell["gram5"], 5)
        q6, entries6 = check_gram(cell["gram6"], 6)
        require(entries5 == [row[:5] for row in entries6[:5]], "Gram-5 not nested in Gram-6")
        if i == 0:
            first = (q5, q6)
        cursor = hi
    require((cursor == end) == passed, "Shell coverage disagrees with outcome")
    return first, len(cells)


def read_certificate(path, expected_hashes):
    raw = path.read_bytes()
    cert = json.loads(raw, parse_float=reject_literal, parse_constant=reject_literal, object_pairs_hook=unique_fields)
    status = cert["status"]
    require(status in ("passed", "unresolved"), "Unknown scientific outcome")
    passed = status == "passed"
    match_fields(cert, {"method_id": METHOD, "odd_lapse_certificate_passed": passed,
                        "signed_dirichlet_inverse_certified": passed, "N": 3, "m": 0, "ell": 1,
                        "epsilon": "1/100", "r_shell": ["1","2"], "a_range": SHELL,
                        "delta_range": ["1/400","1/100"], "labels": ["lambda1","X1","V_polar1",
                        "scaled_b1","scaled_W_polar1","C"], "limits": LIMITS, "entry_rounding_bits": 80,
                        "input_sha256": expected_hashes, "dependencies": DEPENDENCIES,
                        "leading_schur_at_zero": "-64/525", "scope": SCOPE})
    runtime = cert["runtime"]
    version = re.fullmatch(r"3\.12\.([0-9]+)", runtime["python_version"])
    require(version and type(runtime["sys_version"]) is str and
            runtime["sys_version"].split()[:1] == [runtime["python_version"]] and
            type(runtime["python_executable"]) is str and Path(runtime["python_executable"]).is_absolute(),
            "Invalid Python runtime")
    match_fields(runtime, {"sympy_version": "1.14.0", "python_version_info": {
        "major": 3, "minor": 12, "micro": int(version[1])}})
    controls = cert["manufactured_controls"]
    match_fields(controls, {"case_count": len(CONTROL_NAMES)})
    cases = controls["cases"]
    require(type(cases) is list and len(cases) == len(CONTROL_NAMES), "Incomplete controls")
    for row, name in zip(cases, CONTROL_NAMES):
        match_fields(row, {"name": name, "passed": True})
    check_specs(cert["entry_specs"])
    first, count = check_cover(cert["cover"], passed)
    metrics = {"odd_lapse_certificate_passed": int(passed), "scientific_unresolved": int(not passed),
               "covered_cell_count": count, "manufactured_case_count": len(cases)}
    if passed:
        anchor = cert["inertia_anchor"]
        match_fields(anchor, {"cell_index": 0})
        pos5, neg5 = check_anchor(anchor["gram5"], first[0])
        pos6, neg6 = check_anchor(anchor["gram6"], first[1])
        change = (pos6-pos5, neg6-neg5)
        require(change in ((0, 1), (1, 0)), "Incompatible nested inertias")
        sign = 1 if change == (1, 0) else -1
        match_fields(cert, {"failure_mode": None, "schur_sign": sign, "positive_bracket_certified": sign < 0})
        metrics["schur_sign"] = sign
    else:
        require(cert["failure_mode"] in UNRESOLVED, "Invalid unresolved reason")
        match_fields(cert, {"schur_sign": None, "positive_bracket_certified": False, "inertia_anchor": None})
    return hashlib.sha256(raw).hexdigest(), status, metrics


def fallback_metrics(record):
    return {"odd_lapse_certificate_passed": 0, "scientific_invocations": record["scientific_invocations"]}


def publish_metrics(metrics):
    numeric = {key: value for key, value in metrics.items() if value is not None}
    if metrics.get("scientific_unresolved") or metrics["odd_lapse_certificate_passed"]:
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
