"""Bounded fixed-shell shift-complement checks from the authenticated Paper I source snapshot."""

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
WALL_SECONDS = 900
MEMORY_BYTES = 2 * 1024**3
CUTOFF = datetime.fromisoformat("2026-11-28T16:29:00+00:00")
CERTIFICATE = Path("outputs/shift-complement-certificate.json")
SOURCE_NAMES = ("run_bounded.py", "test_run_bounded.py", "run.sh", "check_shift_complement.py",
                "run-config.json", "view-config.json", "view.xml", "README.md")
REFERENCE_COMMIT = "ccc882e170c2088bc0ebbe8bb582bcaba8de2756"
REFERENCE_DIR = "reports/oblate-constraint-rank-2026-11-27/"
INPUTS = {
    "exact_leading": {"path": REFERENCE_DIR + "exact-leading.json", "sha256":
                      "16887b6865371e7f14e223ac474f3cc68f87fb7c48881524857ee2fb6a6981f3"},
    "exact_kernel": {"path": REFERENCE_DIR + "exact-kernel.json", "sha256":
                     "6f736ed1d89cccab83c1d843ba5bbc409403af778f3b255d09268d544189c384"},
}
REPORT = "reports/oblate-spatial-gram-regularity-2026-11-28/README.md"
REPORT_SHA256 = "3a8a6750d998f08727c77d85cc21345c8df6be86369299b158311b35f29f9450"
MAX_DEPTH = 16
MAX_CELLS = 256
MOMENT_TERMS = 24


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
    historical = {item["path"]: item["sha256"] for item in INPUTS.values()}
    historical[REPORT] = REPORT_SHA256
    sources = [HERE / name for name in SOURCE_NAMES] + [ROOT / path for path in historical]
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
    require(config["inputs"] == INPUTS and config["dependencies"] == {
        "spatial_gram_W_report_sha256": REPORT_SHA256, "spatial_gram_W_commit": REFERENCE_COMMIT,
    }, "Unexpected reference binding")
    match_fields(config, {"max_bisection_depth": MAX_DEPTH, "max_cells_per_block": MAX_CELLS,
                          "max_moment_terms": MOMENT_TERMS})
    for relative, expected in historical.items():
        pinned = subprocess.check_output(["git", "-C", str(SOURCE_REPOSITORY), "show",
                                          f"{REFERENCE_COMMIT}:paper1/{relative}"])
        require(hashlib.sha256(pinned).hexdigest() == expected and
                record["source_sha256_before"][relative] == expected, "Historical reference mismatch")
    checker = frozen / "check_shift_complement.py"
    hashes = {key: item["sha256"] for key, item in INPUTS.items()}
    record.update(configuration=config, checker_input_sha256=dict(hashes, config=config_sha),
                  child_cwd=str(out / "sources"))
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


METHOD = "n3_shift_augmented_gram_moment_neumann_v1"
CONTROL_NAMES = (
    "indefinite_rational_block_passes", "norm_one_is_unresolved", "singular_midpoint_is_unresolved",
    "gap_in_cover_fails", "interior_scalar_pole_rejected", "interior_matrix_singularity_rejected",
    "wrong_dewitt_trace_sign_rejected", "wrong_xy_phase_rejected", "missing_sigma_density_rejected",
    "missing_radial_tangent_subtraction_rejected", "wrong_gamma_lowering_rejected",
    "kernel_column_replacement_rejected", "k0_moment_exact", "nontrivial_moment_tail",
    "tail_ratio_guard_rejected", "large_rational_writer_reader_roundtrip",
)
UNRESOLVED = {"singular_midpoint", "neumann_bound_not_strict", "cell_budget_exhausted",
              "moment_tail_inconclusive", "scalar_denominator_cell_inconclusive"}
SHELL = ["1/20", "1/10"]
DIMS = [(12, 4, 16), (10, 4, 14), (6, 3, 9)]
KERNEL = [(2, 1), (2, 0), (0, 0)]
PROOF_FLAGS = ("delta_divisibility", "leading_regression", "integrand_normalization", "full_interval_cover",
               "strict_neumann_bounds", "manufactured_controls")
BASE_SCOPE = {"fixed_static_oblate_background": True, "N3_only": True, "fixed_epsilon_shell_only": True,
              "spatial_gram_W_reproved_here": False, "depends_on_spatial_gram_regular": True,
              "common_boundary_domain_established": False, "nonlinear_neighborhood_IFT_established": False,
              "final_Dirac_classification_established": False, "degrees_of_freedom_count_established": False}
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
    return Fraction(-value if num.startswith("-") else value, decimal_magnitude(den) if sep else 1)


def reject_literal(value):
    raise ValueError("Non-exact JSON number")


def unique_fields(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "Duplicate JSON key")
    return obj


def interval(record):
    require(type(record) is list and len(record) == 2, "Expected two rational endpoints")
    return tuple(map(rational, record))


def validate_cover(cover, size):
    match_fields(cover, {"a_domain": SHELL, "covered": True, "gap_free": True})
    cells = cover["cells"]
    require(type(cells) is list and 1 <= len(cells) <= MAX_CELLS, "Invalid cover length")
    start, stop = map(rational, SHELL)
    cursor = start
    for index, cell in enumerate(cells):
        match_fields(cell, {"cell_index": index, "midpoint_rule": "entrywise_rational_interval_midpoint",
                            "moment_term_count": MOMENT_TERMS, "q_inverse_reconstruction_zero": True})
        lo, hi = interval(cell["a_interval"])
        require(lo == cursor and lo < hi <= stop, "Cover gap, overlap or reversed cell")
        require(interval(cell["delta_interval"]) == (lo**2, hi**2), "Wrong squared shell endpoints")
        depth = cell["depth"]
        require(type(depth) is int and 0 <= depth <= MAX_DEPTH and
                hi-lo == (stop-start)/2**depth and ((lo-start)/(hi-lo)).denominator == 1,
                "Inconsistent dyadic refinement depth")
        for key in ("Q", "Q_inverse"):
            matrix = cell[key]
            require(type(matrix) is list and len(matrix) == size, f"Invalid {key} dimension")
            for row in matrix:
                require(type(row) is list and len(row) == size and
                        all(type(v) is str and RATIONAL.fullmatch(v) for v in row), f"Invalid {key} row")
        bounds = cell["row_sum_bounds"]
        require(type(bounds) is list and len(bounds) == size, "Missing row norm bounds")
        values = list(map(rational, bounds))
        require(min(values) >= 0 and max(values) == rational(cell["strict_infinity_bound"]) < 1,
                "Residual norm fails strict acceptance")
        cursor = hi
    require(cursor == stop, "Incomplete shell")
    return len(cells)


def retained_labels(m):
    result = []
    for ell in range(m, 3):
        names = ["lambda", "X"]
        if ell >= 1:
            names.extend(["V_polar", "V_axial"])
        if ell >= 2:
            names.extend(["C_polar", "C_axial"])
        result.extend([name, ell] for name in names)
    return result


def selected_labels(m):
    if m == 2:
        return [["b", 2], ["W_polar", 2], ["W_axial", 2]]
    return [["b", 1], ["W_polar", 1], ["b", 2], ["W_polar", 2]]


def validate_block(block, m):
    tangent, rank, size = DIMS[m]
    angular, radial = KERNEL[m]
    selected = selected_labels(m)
    match_fields(block, {"m": m, "tangent_dim": tangent, "selected_rank": rank, "augmented_dim": size,
                         "retained_labels": retained_labels(m), "selected_shift_labels": selected,
                         "kernel_nullity_from_exact_kernel": {
                             "angular": angular, "radial": radial, "total": angular+radial}})
    proof = block["delta_divisibility"]
    match_fields(proof, {"subtract_retained_columns": True, "all_selected_columns_divisible_by_delta": True,
                         "scale_power_per_column": 1})
    columns = proof["column_records"]
    require(type(columns) is list and len(columns) == rank, "Invalid number of scaled columns")
    for (name, ell), record in zip(selected, columns):
        terms = []
        if name == "b":
            terms = [(["X", ell], "2"), (["V_polar", ell], "1")]
        elif name == "W_polar":
            terms.append((["X", ell], str(-ell*(ell+1))))
            if ell >= 2:
                terms.append((["C_polar", ell], "2"))
        else:
            terms.append((["C_axial", ell], "2"))
        match_fields(record, {"raw_label": [name, ell]})
        actual = record["retained_subtraction_terms"]
        require(type(actual) is list and len(actual) == len(terms), "Invalid tangent subtraction")
        expected = [{"label": label, "coefficient": c} for label, c in terms]
        require(sorted(map(json_key, actual)) == sorted(map(json_key, expected)), "Wrong tangent subtraction")
        require(re.fullmatch("[0-9a-f]{64}", record["scaled_column_sha256"]), "Invalid column digest")
    gram = block["gram_certificate"]
    match_fields(gram, {"k_m": rank, "explicit_W_inverse_used": False, "unit_radius_congruence_recorded": True,
                        "axis_phase_congruence_recorded": True, "tested_to_raw_determinant_factor": f"delta^(-{2*rank})",
                        "raw_augmented_determinant_relation": "det([[W,H],[H*,F]]) = det(W) det(-2 A_R)",
                        "tested_basis_relation": "selected columns are (D_R - T C_R)/delta",
                        "leading_control_compares": "projected Schur complement in the scaled tested basis"})
    require(re.fullmatch("[0-9a-f]{64}", gram["leading_reference_sha256"]), "Invalid leading digest")
    match_fields(block["complex_certification"], {"complex_matrix_dimension": size,
                 "certification_matrix": "real_after_axial_phase", "realification_used": False,
                 "certified_row_count": size, "imaginary_parts_zero": True,
                 "determinant_semantics": "unchanged by real phase congruence"})
    specs = block["entry_specs"]
    match_fields(specs, {"entry_count": size**2, "all_x_denominators_scalarized": True})
    power = specs["max_denominator_power"]
    require(type(power) is int and 0 <= power < 100, "Invalid angular moment power")
    return validate_cover(block["cover"], size), power


def json_key(record):
    return json.dumps(record, sort_keys=True)


def read_certificate(path, expected_hashes):
    raw = path.read_bytes()
    cert = json.loads(raw, parse_float=reject_literal, parse_constant=reject_literal, object_pairs_hook=unique_fields)
    status = cert["status"]
    require(status in ("passed", "unresolved"), "Unknown scientific outcome")
    passed = status == "passed"
    match_fields(cert, {"method_id": METHOD, "N": 3, "L": 2, "epsilon": "1/100", "r_shell": ["1", "2"],
                        "delta_range": ["1/400", "1/100"], "a_range": SHELL,
                        "input_sha256": expected_hashes, "dependency_sha256": {"spatial_gram_W_report": REPORT_SHA256},
                        "dependency_commits": {"spatial_gram_W": REFERENCE_COMMIT},
                        "nonnegative_m_totals": {"tangent_dim": 28, "selected_rank": 11, "augmented_dim": 39},
                        "real_multiplicity_totals": {"tangent_dim": 44, "selected_rank": 18, "augmented_dim": 62},
                        "shift_complement_certificate_passed": passed, "fixed_epsilon_shell_certificate_passed": passed,
                        "proof_flags": dict.fromkeys(PROOF_FLAGS, passed),
                        "scope": dict(BASE_SCOPE, A_R_regular_on_fixed_shell=passed)})
    runtime = cert["runtime"]
    require(re.fullmatch(r"3\.12\.[0-9]+", runtime["python_version"]) and runtime["sympy_version"] == "1.14.0",
            "Unexpected child runtime")
    digest = hashlib.sha256(raw).hexdigest()
    metrics = {"shift_complement_certificate_passed": int(passed)}
    match_fields(cert["physical_rescaling"], {
        "delta": "epsilon/r**2", "a": "sqrt(delta)",
        "differentiate_at_fixed_epsilon_before_delta_reduction": True,
        "A_actual_relation": "A_actual = r**2 S_s^* A_delta S_s, S_s(b)=1/r, S_s(W)=1",
    })
    if not passed:
        require(cert["failure_mode"] in UNRESOLVED, "Invalid inconclusive reason")
        match_fields(cert["manufactured_controls"], {"case_count": 0, "cases": []})
        blocks = cert["blocks"]
        require(type(blocks) is dict and len(blocks) < 3 and
                set(blocks) == {f"m{m}" for m in range(len(blocks))}, "Invalid partial cover")
        partial = [validate_block(blocks[f"m{m}"], m) for m in range(len(blocks))]
        count = sum(cells for cells, _ in partial)
        summary = cert["interval_summary"]
        match_fields(summary, {"covered_cell_count": count, "moment_term_count": MOMENT_TERMS})
        power = summary.get("max_denominator_power")
        completed_max = max((block_power for _, block_power in partial), default=0)
        require(type(power) is int and completed_max <= power < 100,
                "Invalid unresolved max_denominator_power")
        metrics.update(covered_cell_count=count, manufactured_case_count=0)
        return digest, status, metrics
    match_fields(cert, {"failure_mode": None})
    cases = cert["manufactured_controls"]
    match_fields(cases, {"case_count": len(CONTROL_NAMES)})
    rows = cases["cases"]
    require(type(rows) is list and len(rows) == len(CONTROL_NAMES), "Invalid controls")
    for row, name in zip(rows, CONTROL_NAMES):
        match_fields(row, {"name": name, "passed": True})
    blocks = cert["blocks"]
    require(set(blocks) == {"m0", "m1", "m2"}, "Incomplete magnetic blocks")
    evidence = [validate_block(blocks[f"m{m}"], m) for m in range(3)]
    cells = sum(count for count, _ in evidence)
    match_fields(cert["interval_summary"], {"covered_cell_count": cells, "moment_term_count": MOMENT_TERMS,
                                             "max_denominator_power": max(power for _, power in evidence)})
    metrics.update(covered_cell_count=cells, block_count=3, manufactured_case_count=len(rows))
    return digest, status, metrics


def fallback_metrics(record):
    return {"shift_complement_certificate_passed": 0, "scientific_invocations": record["scientific_invocations"]}


def publish_metrics(metrics):
    numeric = {key: value for key, value in metrics.items() if value is not None}
    if metrics["shift_complement_certificate_passed"]:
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
                        if status == "unresolved":
                            success = False
                            stop_reason = "bounded shell proof unresolved"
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
                record.update({"status": "passed" if success else "failed", "exit_code": exit_code,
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
